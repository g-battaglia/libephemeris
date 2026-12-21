# Releasing to PyPI

A PyPI release is five files built from **one commit**:

| Files | Built by |
|---|---|
| Linux x86_64, Linux aarch64 and Windows x86_64 wheels | CI, on every push to `main`, `beta-v4` and `release/*` |
| macOS arm64 wheel and sdist | a maintainer's Mac |

`tools/release/prepare_pypi_release.py` collects, tests and checks all five
files and writes a separate `publish.sh`. Preparation never tags or uploads;
the final publication command is an explicit maintainer action.

## Once per machine

```bash
gh auth login
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python --group release
```

You also need the Rust toolchain ([installation](installation.md#build-from-source))
and a PyPI API token scoped to the `libephemeris` project. Local tests read
data from `~/.libephemeris` or `LIBEPHEMERIS_TEST_DATA_DIR`, as usual.

## 1. Prepare the release commit

1. This preparation targets Python `5.0.0` and Rust core `2.0.0`. The new
   `libephemeris-harmonics` crate is version `1.0.0`; its archive must be
   checked separately. Both it and the existing bundled data crate `1.0.0`
   must resolve from the registry or an exact staged source **before** the
   [extracted-core test build](../CONTRIBUTING.md#release-checklist), not
   just before core publication. Keep the internal dependency pins
   and workspace records in `Cargo.lock` aligned with the manifests.
2. Pin the new Python and Rust core source links to `python-v5.0.0`.
   The data crate and optional tools keep their respective source tags.
   The script and Sphinx read the source tag from the `Documentation` URL in
   `pyproject.toml`; release-link tests must agree.
3. Update the stable classifiers, `CHANGELOG.md`, release notes and migration
   instructions. Run the [local checks](../CONTRIBUTING.md#build-and-test-locally),
   commit and push the reviewed preparation. The push starts the existing wheel CI.
   Never substitute a local dirty build for the committed release candidate.

## 2. Prepare the files

Set `LIBEPHEMERIS_TEST_DATA_DIR` to the directory containing the complete
released data-v4 base set and the medium core and apogee images under `leb/`,
`de440.bsp`, `de440s.bsp` and the two [ASSIST inputs](../tools/bench/scientific-qualification.md)
under `assist/`. The macOS and rebuilt wheels must pass the production
regressions, including analytical endpoints, stored and native node rates,
ASSIST and belt crossings. Both readers must reject missing or unauthenticated
group members and recover the original reviewed inventory. A missing or
skipped production regression blocks preparation.

The [historical research groups](local-leb-groups.md) are not distributed.
Leave `LIBEPHEMERIS_TEST_LOCAL_GROUPS` unset for a product release without
those images. The six research tests remain in the reports as skips, and
`release.json` records `research_groups_verified: false`. To qualify the
research inputs too, set the variable to the parent directory containing
`base_v4_node_c1_v1/` and `extended_v4_node_c1_belt_v1/`. Both groups and all
six additional tests are then mandatory. Never substitute unregistered images.

```bash
.venv/bin/python tools/release/prepare_pypi_release.py
```

To prepare from an existing pull request branch, dispatch the wheel workflow
on the pushed commit and pass its run ID with `--ci-run`. The preparer
checks the selected workflow and commit before it builds the local files.
The installed wheel and archive checks apply on either branch.

The script stops at the first problem. It:

1. requires a clean, pushed HEAD and a source tag that does not identify another commit;
2. builds macOS/sdist, checks the staged numerical fixtures and runs
   `python/tests` on Python 3.12/3.14 and on a locked, offline sdist rebuild;
3. waits for the CI run of HEAD and accepts each CI wheel only if its report has
   the same commit, version and checksum, and passing tests;
4. runs `twine check --strict` and `tools/release/check_archives.py`;
5. writes five files to `target/pypi-release/<commit>/upload/`, plus checksums,
   provenance, JUnit reports and a separate `publish.sh`.

If CI or a test fails, fix it, commit, push and prepare the new candidate.
Preserve earlier artifacts and reports. Nothing has been published.

## 3. Publish (manual)

After every check passes, the maintainer freezes the **new** source tag on
that exact SHA. Never move an earlier tag. Publication then uses only the
verified upload directory, for example:

```bash
bash target/pypi-release/0123456789ab/publish.sh
```

The generated publisher verifies HEAD, the remote annotated tag and all five
file checksums, prompts for the PyPI token **locally without echoing it**, and
invokes `uv publish`. No token is stored. If the maintainer instead invokes
`uv publish` directly, first complete those same checks and name only the five
frozen files; never select a general `dist/` directory containing old versions.

The same files can resume a partial upload with `--check-url`; never rebuild
them after any file is published. Verify the installed release separately:

```bash
uv run --isolated --no-project --refresh --python 3.12 \
  --with libephemeris==5.0.0 python -I -c 'import libephemeris; print(libephemeris.__version__)'
```

Do not claim that a source preparation, tag or local wheel establishes registry
publication or availability of every platform artifact.

## From `main` or from a dedicated branch

The steps are the same; only the branch changes.

| | From `main` | From a dedicated branch |
|---|---|---|
| Use for | regular releases | preparation before merging or an older release line |
| Start | merge the qualified release PR, then `git switch main && git pull --ff-only` | create and push `release/5.0.0` from the commit to release |
| Afterwards | nothing | merge the qualified branch into `main` if its changes belong there |

Do not rebuild already published files after a merge. The immutable source tag
keeps the exact released commit reachable.

## Rules

- A published version is final. PyPI rejects a previously uploaded filename;
  a correction needs a new version. Never move source tags.
- After a partial upload, publish the same `upload/` files: the preparation
  script refuses to rebuild a version that is already on PyPI.
- Intel Macs have no wheel; pip builds from the sdist, which needs Rust.
- Rust crates have independent versions and registry publication. The Python
  wheel embeds its compiled engine and the sdist ships the Rust sources: neither
  requires stable crates to have been uploaded. See the separate
  [release checklist](../CONTRIBUTING.md#release-checklist) for crates.io.
