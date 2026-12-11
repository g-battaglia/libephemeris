# Changelog

## 4.2.0 (Python) · 1.2.0 (Rust core) — Unreleased

- Include the IERS complementary equation-of-the-equinoxes series at observation TT, retaining the continuous mean sidereal model. Affected apparent-rotation APIs include sidereal time (`sidtime`, `sidtime0`), houses/angles, Gauquelin sectors, horizontal transforms (`azalt`, `azalt_rev`), rise/set and transit calculations, local eclipse circumstances and `sol_eclipse_where`, heliacal/visibility calculations, `time_equ`, and LMT/LAT conversions. Evaluate the existing series without heap allocations.
- Improve native geometric TRUE_NODE rates with a shorter, dyadic TT stencil (`TRUE_NODE_HALF_STEP_DAYS` changes from 0.05 to 1/4096). Add explicitly selected, locally generated C1 curves of the **true osculating node in the mean ecliptic**, for all three tiers; position and derivative come from the same curve. The immutable data-v4 angular channel and the LEB-vector geometric fallback retain the historical ordinary 0.05-day stencil; the latter is traced as LEB (#101). Native TOPOCTR no longer selects the legacy decimal step unless SPEED3 is explicit. Native and stored TRUE_NODE equatorial/J2000 rates include the moving frame derivative without changing central positions.
- Correct ASSIST minor-body topocentric parallax and apparent gravitational bending, including observer motion, derivative support and center-flag precedence. Differentiate the retained finite-emission ray along its reception tangent and use converging same-branch apparent-rate samples, including rapid arcs and conjunctions (#104). A topocentric request requires a configured observer.
- ASSIST SPEED requests may return a convergence error if a qualified derivative cannot be established; a separate no-speed request can retrieve the available central place. Geometric TRUEPOS requests use the relative-ray tangent and complete sidereal frame derivative. In apparent topocentric calculations, NOGDEFL suppresses planetary bending but retains the Earth-surface term, consistently with the ordinary vector provider; TRUEPOS suppresses both.
- Heliocentric crossings validate the actual angular residual and applicable stored trajectory support, including emission support and numbered aliases. A failed search can return a range or crossing-not-converged error rather than a substituted model event.
- Honor the barycentric origin for ASSIST minor-body places. Retained apparent barycentric trajectories can serve without an unnecessary main observer kernel; preserve acquisition for paths that require it. The Rust held-state projection primitives also change apparent places/rates; the no-site primitive resolves TOPOCTR before other center flags but uses the geocentric observer, while site-bound Session calculations apply the selected observer.
- Add offline independent scientific qualification, reproducible four-body main-belt trajectories and explicitly pinned local group construction/selection (#102). Existing data-v4 and the bundled data crate 1.0.0 remain unchanged; no new hosted data assets or automatic download selection are implied.
- Rust raw geometric states expose their exact stored channel through `GeometricState::coord_type()`. The five existing `StateFrame` variants remain source-compatible; the callback-free lunar node/apse reducer distinguishes the C1 mean-ecliptic node by its channel code. Explicit strict C1 requests cannot substitute the legacy node when their configured TT is outside the curve. When the legacy stored node's speed stencil is unavailable at an edge, nonsidereal equatorial and J2000 outputs report zero rates. In J2000 this replaces the previous frame-only drift. Sidereal output can still include the ayanamsha rate.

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
