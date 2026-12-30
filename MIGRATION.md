# Migrating to LibEphemeris 5

## From Python 5.0 and Rust core 2.0

No data migration is needed. The default indexed cache is now 3 MiB; set
`leb_limits.cache_bytes` explicitly to retain a different budget. Rust hosts
that protect a runtime with an additional lock can wrap the entire critical
section in `config::with_deferred_warnings` so logging occurs after unlocking.

## From Python 4 and Rust core 1

- Use `jpl` for the native SPK reader. `skyfield` remains accepted in the
  environment, configuration and setters. The getter preserves the selected
  spelling. `calc`, `calc_ut`, existing ephemeris flags and tuple layouts are
  unchanged. A flag is not proof of the provider; inspect the trace.
- Planetary `auto` now tries stored coefficients, a **local** JPL kernel,
  then the embedded harmonic model. A previously failing call may succeed
  or return different values. Force `leb` or `jpl` to exclude this fallback.
  `strict_precision` still guards minor-body and local-group fallback; even
  when enabled (the default), it does not exclude planetary harmonics.
  Invalid explicit inputs are not ordinary coverage misses. `auto` no longer
  supplies a Horizons client; select `horizons` explicitly for remote calls.
- `analytical` is independent of installed data. It reports `DE441-H1` for
  harmonic states, not the existing `Analytical` trace of model points. Do
  not assume direct JPL accuracy, planet-centre offsets or event coverage.
  `calc_pctr` is unsupported in `analytical`: choose `leb` or `jpl` explicitly.
- External LEB files now default to `indexed` on Unix, including `leb` mode
  and explicitly selected paths. Keep each open file immutable. Windows keeps
  `owned` to allow live pathname replacement; `indexed` is opt-in there.
  Use `LIBEPHEMERIS_LEB_READER=owned` or Rust `LebReadPolicy::Owned` for
  snapshots, mutable sources or legacy frames exceeding the indexed limits.
  `LebFile::open` remains an explicit snapshot constructor. Review the
  [storage and replacement rules](docs/data.md#large-leb-files) before upgrading.
- Rust: add `ProviderMode::Analytical` and `BackendLeg::Analytical` to
  exhaustive matches. Enable `analytical` for embedded series independently
  of `bundled-data`. Python wheels include both; the data-v4 files are unchanged.

See [data and configuration](docs/data.md) for precise domains and the
[offline chart](docs/offline-chart.md) for an explicit base calculation.

## Migrating from v3 to v4

See the [v4 release notes](RELEASE_NOTES.md) for the Rust rewrite,
independent implementation and published data-v4 inventory.

The import remains `import libephemeris`. Calculations now run in Rust through
PyO3; Python names, argument order, flags and ordinary result layouts remain
familiar. Python requires 3.12+. Use [installation](docs/installation.md) to
build from source or select the intended release explicitly.

| Previous assumption | v4 behavior / action |
| --- | --- |
| Skyfield/PyERFA Python calculation backend | Native Rust; `skyfield` remains a mode name for JPL/SPK |
| REBOUND/ASSIST dependencies | Independent Rust integration under compatibility names; external force files remain separate inputs |
| Python loader, timescale or LEB/SPK object internals | Retained native handles; use their public methods, not dependency-specific attributes |
| Arbitrary Python numeric-object arithmetic | Typed numeric/string/sequence conversion; values must fit declared widths and shapes |
| Dataclass/enum reflection on integration records | Native named values, not reconstructed Python class internals |
| Dependency-specific exceptions | Documented classes and useful fields, not dependency exception graphs or warning order |
| Mutating environment after configuration capture | Call `reload_configuration()` to reacquire settings; dotenv loading does not mutate `os.environ` |
| `close()` as per-request cleanup | Resource lifecycle operation; use independent observing contexts and bounded workers |
| Async cancellation interrupts calculation | Calls are synchronous even when the GIL is released |
| Filename establishes reviewed data identity | Inventory review requires an actual immutable-image SHA-256 match |
| Bit-for-bit equality with v3 | Compare physical quantities under aligned data/models; independently justified corrections remain |

`calc` takes TT; `calc_ut` takes UT1. `utc_to_jd` returns TT first, UT1 second.
Module-level `calc_pctr` takes TT, whereas the context method takes UT1.
House cusps remain zero-indexed. See [Python conventions](docs/python.md).

Explicit missing/corrupt LEB files are errors in forced LEB mode. In `auto`,
an unavailable optional image permits normal provider routing, not an arbitrary
replacement LEB. Resource-budget refusals and invalid reader settings remain
errors. Mutable catalog snapshots do not edit the compiled tables.

Spica's static Johnson V magnitude is corrected from 1.04 to Hipparcos H5 0.98.
Other model comparisons must align frame, clock, observer and actual input data;
see [precision and limitations](docs/limitations.md). The compatibility baseline
is v3.2.1 (`37ffb0555b7a9f5083b4f1b6dc1a0f10feeb85fa`), not a new audit of every
later v3 release.

## Rust callers

The package is `libephemeris-core`, imported as `libephemeris_core`.
`api` is the primary typed interface: pure functions and `Session` methods
return named records and `api::Error`. For example, `julday(...)?` returns a
record with `.value`, not a bare float.

The former broad SDK Session is now `native::Session`. Configuration and
acquisition remain in `context`/`config`; attach resources before building an
explicit primary Session. `nbody` enables native integration (`native-nbody`
is an alias); `python-internals` is not an application API. The C ABI/ctypes
package is retired. See [Rust](docs/rust.md) and the
[consumer contract](core/tests/common_api_contract.rs).
