# Changelog

## 5.1.0 (Python) · 2.1.0 (Rust core)

- Add `config::with_deferred_warnings()` so adapters can deliver acquisition
  warnings after releasing their own locks, even if a logger reenters them.

- Remove work that was computed and then discarded or repeated in positions,
  houses, stars, eclipses, rise/set and stored-coefficient reads. Positions,
  speeds, errors and warnings keep the same bits.
- Retain decoded LEB2 chunks of the bundled image and of indexed files in a
  compact lossless form. The bundled image keeps at most 512 KiB, and
  `leb_limits.cache_bytes` now defaults to 3 MiB instead of 8 MiB; an explicit
  value is still honored. A chunk is retained from its second use.
- Apply those shortcuts only when every service they skip is native and cannot
  refuse a request. A custom calculator, clock, observer, `fallible` trace sink
  or a session with a single-use Delta T keeps its complete call sequence.
- Add `LebFile::frames_fit_limits()`, which reports whether an indexed file can
  serve all of its stored rows, frames and directories within its limits.
- Add `LebFile::serves_every_read()`, which tells whether no read of an image can
  fail: a published LEB2 file with limits at least as wide as the defaults. Add
  `trace::records_operations()`, which tells whether calls are being recorded.
- Leave out the reads of an eclipse, occultation or heliacal search only when the
  files serve every read. A damaged, unpublished or tightly limited file runs the
  complete search, so an unreadable frame is reported as before.
- Apply the same rule to the rate samples of topocentric, rise/set, occultation
  and local eclipse positions: a gap between the nutation of two files is reported
  as before. A heliacal search over JPL kernels, or without files, is complete too.
- Include every file with a nutation table in that rule, also one without bodies,
  and ask the table that is really read whether it covers the whole interval.
- Let `frames_fit_limits()` count the rows and frames that stay retained while the
  next one is read, so an accepted file never exhausts its working budget.
- Do not let readers of one busy allocation domain use up the decode permits of
  independent files, and keep the retained data after a request above a fixed limit.
- Keep every read of a heliacal or solar eclipse search while calls are being
  recorded or IERS rows are acquired on demand, so an observer or a resolver
  receives them all.
- Let `frames_fit_limits()` refuse a blob made of several zstd frames, whose later
  windows its first header does not show, and a nutation, Delta-T or star record
  larger than one permitted read.
- Report the overflow of extreme stored coefficients as before, and build again
  with the declared Rust 1.86.
- Add `config::inspect_available_data()`, which looks at the selected data without
  reporting an unreadable optional LEB; every calculation still reports it.
- Do not deliver a data warning again from inside its own delivery, so a logger
  that uses the same runtime cannot recurse.

## 5.0.0 (Python) · 2.0.0 (Rust core)

- Add the optional DE441-H1 harmonic model and enable it in the Python wheel.
- Route automatic planetary position misses to local JPL then embedded harmonics.
  Require explicit Horizons selection and reject invalid explicit LEB primaries.
- Accept `jpl` alongside the `skyfield` alias. Default external runtime LEB
  reads to `indexed` on Unix, including explicit primaries. Windows retains
  `owned` by default so open readers do not block inventory replacement.
  Keep `owned` snapshots available and expose `LebReader.indexed` in Python.
  Preserve the existing base image and data-v4 distribution.
- Document the C1 and belt opt-in decisions and add independent scientific
  replay tools for node rates, cold rollback and ASSIST fast arcs.

## 4.2.0 (Python) · 1.2.0 (Rust core)

- Include the IERS complementary terms at model TT in apparent sidereal time, even for supplied angles. This affects sidtime, sidtime0, sidereal_longterm, houses and Gauquelin sectors, horizontal transforms, rise/set, stored transits, local eclipses and occultations, sol_eclipse_where, lun_occult_where, visibility, time_equ and LMT/LAT conversions. Native transits already included the series. Rust time, Session and horizon calculations share the correction. Mean time is unchanged.
- Differentiate the true lunar node in its moving output frame. Rust `lunar::TRUE_NODE_HALF_STEP_DAYS` changes from 0.05 to 1/4096 for native rates, with boundary-aware sampling. Descending true and mean nodes now preserve a SPEED3-only request in both TT and UT.
- Keep the legacy 0.05-day node stencil (`lunar::STORED_TRUE_NODE_HALF_STEP_DAYS`). The node and osculating apogee use compatible samples across LEB tiers. Where a neighboring C1 curve would mix mean and true angles, differentiate the central legacy curve within its own coverage, using a one-sided derivative at the join if needed. A genuinely unavailable legacy node stencil still returns zero nonsidereal rates. Sidereal output can retain the ayanamsha rate.
- Align ASSIST target and observer clocks in TDB, converting catalogue epochs from TT. Correct light-time range and its TT derivative, barycentric origin, site parallax and apparent deflection. NOGDEFL retains the Earth-surface correction. TRUEPOS suppresses both deflections. A failed rate refinement can leave a valid position-only request.
- Rust ASSIST projections from a supplied position and velocity also change. The low-level no-site primitive resolves TOPOCTR first and uses the geocenter. Topocentric session calculations require a configured site. Held and integrated suppliers now both apply the final ecliptic J2000 transformation after the sidereal correction for SIDEREAL|J2000.
- Heliocentric crossings respect stored emission support for named bodies and aliases, validate the angular residual and propagate observer errors. An unsupported root can raise a range or convergence error.
- Add [optional authenticated LEB groups](docs/local-leb-groups.md) for C1 true-node curves and extended main-belt coverage. The C1 curve stores the osculating node in the mean ecliptic. Rust GeometricState::coord_type() reports the channel selected for the requested epoch. Strict requests outside an explicit C1 curve cannot substitute the legacy node. Published data-v4 and bundled data 1.0.0 are unchanged.

## 4.1.0 (Python) · 1.1.0 (Rust core) — 2026-12-03

- Reduce memory used by SPK records and improve LEB2 coefficient decoding on existing files. Resource usage depends on the reader, cache budget and workload.
- Preserve automatic SPK planet-center registrations when a kernel image is replaced. This corrects process-dependent results in `auto` for bodies with automatic center offsets.
- Interpolate stored Delta-T directly from an owned image, read fixed-star records in bounded groups, and search the built-in catalog using its stable name order.
- Offer opt-in storage for the pinned, automatically discovered medium core in LEB mode. macOS uses a private APFS clone and Linux can share a kernel-sealed image across workers.
- Automatically discovered copies of the bundled base core can use the embedded bytes. `allocated_image_bytes()` reports zero heap bytes for these images.
- Use the existing data-v4 files and the 1.0.0 bundled data crate.

## 4.0.0 (Python) · 1.0.0 (Rust core/data) — Stable preparation

- Promote the qualified Python b4 implementation without changing numerical formulas, data-v4 coefficient bytes, scientific references or tolerances.
- Align the Python binding, core/data manifests and exact internal pins with the stable identities; preserve all external dependency records.
- Pin stable source documentation to `python-v4.0.0`, set the Python stable classifier and refresh release/install/migration instructions.
- Require exact stable identities in the native/Python CLI and release-layout regressions. Optional offline tools retain their independent version.
- Registry publication remains a separate maintainer action; Python preparation does not upload packages to PyPI or crates.io.

## 4.0.0b4 (Python) · 1.0.0-beta.4 (Rust core) — Candidate

- Normalize an empty explicit ephemeris path to `.` in the Rust runtime, preserving the historic Python current-directory behavior. `None` restores default discovery. Repeated empty/dot selections preserve readers.
- Cover lookup, cache release, default restoration and reader-generation identity in both Rust and Python.
- Supersede the prepared b3 empty-as-default interpretation without moving its source tag. Data bytes, numerical formulas and the data crate version remain unchanged.

## 4.0.0b3 (Python) · 1.0.0-beta.3 (Rust core) — Candidate

- Release completed file pages after checksum verification on Linux. Explicit reader cooling preserves decoded coefficient caches and never changes the reader strategy.
- Deduplicate owned readers by shared image identity without comparing entire file contents.
- Expose an opaque reader-generation token for consumers to invalidate coverage caches after configuration changes or provisioning.
- Bind historical numeric regression inputs to their original data-v3 image and digest; expected values and tolerances are unchanged.
- Retain the unchanged data crate at `1.0.0-beta.2`. No scientific model or data-v4 coefficient changes.

## 4.0.0b2 (Python) — Candidate

- Give the public IERS cache-age constant a concrete integer type in the Python
  stub, with regression checks against duplicate import bindings.
- Keep UTC test-reference ticks as integers until conversion to seconds. An
  exact-rational regression demonstrates the false one-ULP Julian-day bound
  caused by a premature float cast; the strict live-clock assertion is unchanged.
- Retry unsettled GitHub job-conclusion metadata before final release checks,
  while continuing to reject failures and unfinished matrices.
- Advance only the Python distribution and binding identity. Rust core/data
  remain `1.0.0-beta.2`; scientific models and data-v4 coefficient bytes are
  unchanged. Previously published package files and source tags stay immutable.

## 4.0.0b1 (Python) · 1.0.0-beta.2 (Rust crates) — Candidate

- Discover the native user profile when `HOME` is absent, including Windows
  `USERPROFILE`, while preserving an explicit nonempty `HOME` override.
- Runtime coverage queries no longer label an out-of-range date with a serving
  file; explicit reader inspection still identifies its input image.
- Keep the Unix-only optional fingerprint capture out of Windows test builds,
  and use portable timeout cleanup for the threaded minor-body subprocess test.
- Check Windows Rust test-target compilation in CI without executing Rust tests.
- Test the live UTC clock against the precise Windows clock, rather than the
  coarser clock in CPython 3.12, keeping strict before/after bounds.
- Preserve Python's unused PyPI version `4.0.0b1`, pin its source links to the
  new `python-v4.0.0b1` tag, and prepare Rust package versions `1.0.0-beta.2`.
  Existing tags, registry artifacts, scientific models and coefficient bytes
  are unchanged.


## Native rewrite baseline · 1.0.0-beta.1 (Rust crates)

See the [beta release notes](RELEASE_NOTES.md) for the full rewrite and migration overview.

### Native engine

- Rust owns calculations, configuration, data acquisition and the CLI.
  Python contains native bindings, re-exports and type stubs.
- Local LEB1/LEB2, native JPL/SPK and explicit Horizons calculation routes retain
  tiered data selection and actual per-body coverage checks.
- Planetary/lunar/stellar and minor-body calculations, houses, sidereal frames,
  events, photometry and visibility use the native engine.
- Independent Rust Solar and prescribed-ephemeris N-body integration preserves
  historical compatibility API names without REBOUND/ASSIST implementation
  dependencies. Force datasets remain external inputs.
- Canonical sidereal time separates UT1 rotation from the continuous TT mean
  celestial origin. Primary ayanamsha getters retain the public observation
  clock, dynamic-anchor, flag and error semantics.

### Interfaces and resources

- `libephemeris_core::api` provides concrete Sessions, typed errors, closed enums
  and complete named result records. Native data/provider integration remains
  in `context`, `config` and `native`.
- Python retains the pinned v3.2.1 public calculation surface, with documented
  native input, error and handle differences. Numerical precision, not cross-
  engine binary identity, is required; see [migration](MIGRATION.md).
- Shared immutable resources, bounded coefficient caches and optional indexed
  LEB access support retained contexts. Global close/reset semantics remain
  application lifecycle concerns.
- Native work releases the Python GIL but remains synchronous; bounded whole-job
  offload is documented for asynchronous services.

### Tools and documentation

- The bundled base and all twelve LEB2 download descriptors use the published
  data-v4 inventory from v3.2.2. Base stored coverage is JD
  2396757.5–2506332.5, extending the previous core interval by one day per side.

- One native CLI supports configuration, inspection, explicit provisioning,
  lossless conversion and maintenance products.
- Optional standalone LEB fitting/generation tools use native sources and do not
  add Python astronomy to the runtime package.
- Scientific comparisons and reference environments live in a separate
  qualification repository; product builds and tests do not require it.
- Documentation is organized into guides, reference, data, sources and
  development; release tools and generators have separate directories.
- Clarified the distinction between project-owned code, third-party material and
  historical N-body implementations; corrected the ERFA three-clause attribution.
  Private licensing inquiries are evaluated case by case; public license terms
  remain unchanged.
- Project license metadata consistently uses `AGPL-3.0`; upstream grants remain
  unchanged. Rust and Python distribution versions are independent.
- The Python package carries its README and upstream license texts. The
  binding Cargo package is not intended for separate crates.io publication.
- Stack-specific source, tests and examples live under `core/` and `python/`;
  common project metadata, sources, documentation and tools remain at the root.
- An optional data-only package preserves static, zero-copy embedding of the
  unchanged base image while keeping both Rust archives within registry limits.
- Published-manifest/golden-value regressions use their exact identified data;
  current-data tests verify real digest-based trust instead of trusting filenames.
- The beginner guide explains sky coordinates, clocks and runnable first examples;
  documentation navigation separates learning, API use, models and development.

### Release boundaries

The [known limitations](docs/limitations.md) remain applicable.
Model domains, optional data coverage and unqualified platforms are not waived
by preparation work or a future beta label.
