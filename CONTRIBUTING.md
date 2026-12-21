# Contributing

Use small, well-commented changes with tests and identified scientific sources.
Read the [independent implementation policy](docs/sources.md#independent-implementation-policy)
before changing a numerical model. Contributions follow the [CLA](CLA.md);
project code is [AGPL-3.0](COPYING).

## Workspace

- `core/`: Rust engine, tests, examples and optional `data/` and `harmonics/` crates.
- `python/`: PyO3 argument/result conversion, imports, stubs and Python tests.
- `tools/generators/`: reproducible numerical tables and retained snapshots.
- `tools/leb_generation/`: optional offline ephemeris tools.
- `tools/release/`: packaging, license and documentation checks.

A call enters the Python binding or Rust `api::Session`, uses retained resources
and native models, and returns owned results/errors. Keep computation and
configuration in Rust; Python is not a second engine. Public contracts document
clocks, units, domains and errors. Use rustfmt and the
[Rust API Guidelines](https://rust-lang.github.io/api-guidelines/).

## Build and test locally

Follow [installation](docs/installation.md#build-from-source). Use an installed
wheel, not a stale extension in the checkout. Install pytest and the relevant
docs/examples/catalog dependencies with `uv`; select the interpreter explicitly.
Keep the standalone generator test group in its separate environment below.

```sh
export PYO3_PYTHON="$PWD/.venv/bin/python"
cargo fmt --all --check
cargo test --locked --workspace --all-features --no-fail-fast
cargo test --locked --workspace --all-features --release --no-fail-fast
cargo clippy --locked --workspace --all-targets --all-features -- -D warnings
RUSTDOCFLAGS='-D warnings' cargo doc --locked --workspace --all-features --no-deps
.venv/bin/python -m pytest -q -ra python/tests python/examples/tests
uv pip install --python .venv/bin/python --group qualification zstandard==0.25.0
.venv/bin/python -m pytest -q -ra tools/tests \
  --ignore-glob='*/test_leb_generation*.py' \
  --ignore=tools/tests/test_leb_source_generation.py
.venv/bin/python tools/release/check_minimal.py
.venv/bin/python tools/release/package_licenses.py --check
```

The source-only local group recipes live in tools/local_leb. Run those tests
and the qualification checks in the current wheel environment above.
The unchanged standalone LEB tools pin `libephemeris==4.0.0b1` and deliberately
reject another native version. Do not install that test group into the stable
wheel environment or relax its producer guard to make a release check pass.
Run its version-bound CLI/source tests separately:

```sh
uv venv --python 3.12 .venv-tools
uv pip install --python .venv-tools/bin/python --group test
.venv-tools/bin/python -m pytest -q -ra \
  tools/tests/test_leb_generation*.py tools/tests/test_leb_source_generation.py
```

Source-generator high-precision reference tests also require an existing mpmath
validation installation. Supply explicit local JPL/LEB inputs for additional-data
manual examples; do not treat unavailable-input skips as stable runtime coverage.

Check Rust 1.86 MSRV, default/no-default features and `bundled-data,nbody`
consumer builds when changing the Rust surface. Repeat wheel checks in clean
Python 3.12 and 3.14 environments. Local checks remain the reference. The only
remote pipeline is [wheels.yml](https://github.com/g-battaglia/libephemeris/actions/workflows/wheels.yml): it builds and
tests Linux/Windows wheels, without publishing. Other remote pipelines remain
forbidden by `tools/release/check_minimal.py`.

Tests can discover existing assets in `~/.libephemeris`;
`LIBEPHEMERIS_TEST_DATA_DIR` and `LIBEPHEMERIS_TEST_LEB2` select explicit test
inputs. The historical topocentric-photometry regression retains its data-v3
reference words and requires the exact data-v3 base image via
`LIBEPHEMERIS_TEST_DATA_V3_LEB2` (SHA-256
`5d708bdbe3e799e0802ba575984e57a3c5e44720dbfa1b4a01cf826640e0cb82`).
Provision that published asset separately; do not substitute the data-v4 bundle.
The separate data-v4 regression checks observer and TT/UT contracts without
replacing historical expected values. Report optional-data skips with `-ra`.
Do not repin hashes, replace
production datasets, weaken tolerances, enable fast-math or fit outputs to make
a test pass. Preserve generator identities and upstream notices. Numerical
qualification remains separate from product build/tests.

## Documentation

The manuals are maintained in parallel under `beginners-manual/it` and `en`.
Preserve their teaching depth; update examples and translations together.
Run the beginner path with the bundled data and no network. Advanced examples
must identify their data prerequisites; never call missing-data skips a pass.

```sh
.venv/bin/python tools/release/check_docs.py
.venv/bin/python -m pytest -q -ra tools/tests/test_check_docs.py \
  tools/tests/test_documentation_build.py tools/tests/test_manual_examples.py
.venv/bin/python -m sphinx -E -W --keep-going -b html -c docs . docs/_build/html
```

`tools/release/check_manual.py --data-dir /path/to/data --report /tmp/manual.json`
runs the books with explicit local assets; `--refresh-output` refreshes only
successfully executed adjacent transcripts. For pytest, set
`LIBEPHEMERIS_MANUAL_DATA_DIR=/path/to/data` to include those cases. Online
acquisition examples are syntax/signature checked, not downloaded by these
checks.

Sphinx reads the installed wheel, and includes only docs and manuals from the
repository root. Build output is not source. For table regeneration, use the
relevant script under `tools/generators/` and its focused tests; generation is
not a prerequisite for installing the shipped assets.

## Release checklist

PyPI releases follow [Releasing to PyPI](docs/releasing.md). The commands below
package and check every registry artifact locally.

Use a clean committed revision, lockfile and explicit interpreter. Rust crates
and the Python package have independent versions; the binding's Cargo version
`4.0.0` becomes Python `4.0.0` (and `4.0.0-beta.1` becomes `4.0.0b1` for
historical prereleases). Package versions are independent of scientific model
identifiers. Never move a tag or replace a published version.

**Before running `--compile-core-tests`**, verify that the registry used by
Cargo can resolve both `libephemeris-core-data = 1.0.0` and
`libephemeris-harmonics = 1.0.0`. The extracted core uses its packaged
lockfile outside the workspace: adjacent `.crate` archives do not satisfy
registry dependencies, even for `--no-default-features`. For `--offline`,
prepopulate the index and archive cache for all locked dependencies or use a
staged source replacement with the exact registry checksums. Without staging,
run the archive check without `--compile-core-tests` first, then repeat with
that flag after the separately approved data-crate publication and before
publishing the core. These checks do not publish anything.

```sh
cargo package --locked -p libephemeris-core-data
cargo package --locked --all-features -p libephemeris-harmonics -p libephemeris-core
.venv/bin/maturin build --release --locked --interpreter .venv/bin/python --out dist
.venv/bin/maturin sdist --out dist
uv build --out-dir dist/offline-tools tools/leb_generation
.venv/bin/python -m twine check --strict dist/*.whl dist/*.tar.gz dist/offline-tools/*
.venv/bin/python tools/release/check_archives.py --compile-core-tests dist/*.whl dist/*.tar.gz target/package/*.crate
```

Each compressed crate must be below 10,485,760 bytes. Do not remove data or add
runtime downloads to fit this limit. Extract archives outside the checkout;
the archive checker compiles the extracted core's unit-test target with no
features and with all features. Rebuild a wheel from the sdist. Verify licenses,
notices, stubs, entry points, bundled data and beginner manuals. Caches, local
repositories and scientific comparison environments must not ship.

Publication needs explicit maintainer approval. For a coordinated registry
release, make sure both pinned data crates are available before publishing
the core, then Python and optional tools. Do not republish unchanged versions. Python wheels/sdist contain the Rust sources or
compiled engine and can be released independently without uploading crates.
Verify registry installs separately; dry runs do not establish acceptance. Use distinct
Rust/Python tags and new prerelease versions for corrections, never overwrite
published artifacts. Do not expose credentials in logs.

### Linux and Windows wheels

The [wheel workflow](https://github.com/g-battaglia/libephemeris/actions/workflows/wheels.yml) runs on pushes to `main`,
`beta-v4` and `release/*`. Manual dispatch becomes available when the workflow is present on
GitHub's default branch; until v4 is promoted, trigger it by pushing `beta-v4`.
It runs three native jobs: Ubuntu 24.04 x86_64, Ubuntu 24.04 aarch64 and Windows
x86_64. Linux builds use manylinux2014 (glibc 2.17); Windows builds use MSVC.
If the Linux toolchain cannot build in that image, review an explicit change
to manylinux_2_28 and document the higher glibc floor. Never just rename a
wheel to claim compatibility.

Each job builds one ABI3 wheel with Maturin 1.9.4, installs it in separate
Python 3.12 and 3.14 virtual environments, and runs `python/tests`. Tests use
SHA-verified data-v4 base groups through the product CLI and the pinned JPL
DE440 image. The latter is 119,799,808 bytes, SHA-256
`a4ce9bf9b3282becc9f4b2ac3cebe03a2ae7599981aabd7265fd8482fff7c4b5`.
No private harness or local scientific data directory is required. On Windows,
Git Bash's `HOME` is removed from child processes so discovery problems seen
by ordinary PowerShell/cmd users are not hidden.

The workflow has read-only repository permissions. Linux runs focused native
tests for the sealed LEB registry. Windows additionally type-checks all core
targets, including ignored native tests, to catch Unix-only compilation
assumptions. macOS builds, source-install checks and native Rust numerical
qualification stay local. The workflow guard is a review aid for the
build-and-test scope.

## Issues and pull requests

Provide a minimal public-API reproduction, versions, OS/architecture, data
identity and configuration. Explain significant numerical differences with
independent sources or physical invariants. Keep API changes in
[MIGRATION.md](MIGRATION.md), not in a running refactoring diary. Preserve
unrelated work, consumer repositories and production data.
