# Data and configuration

For optional C1 lunar-node curves and extended main-belt coverage, see
[building and selecting local LEB groups](local-leb-groups.md).

## Choose a calculation route

| Mode | Uses |
| --- | --- |
| `leb` | Local polynomial coefficients and supported local models; no implicit JPL/Horizons substitution |
| `jpl` | Native Rust JPL/SPK reader; `skyfield` is its compatibility alias |
| `analytical` | Embedded DE441-H1 planetary model, without any kernel or LEB file |
| `auto` | Planetary positions: LEB, then local JPL, then DE441-H1; no implicit Horizons vectors |
| `horizons` | Explicit JPL Horizons network requests and supported routing |

Set Python defaults before creating contexts. A mode selects a route, not a
precision guarantee. Missing or corrupt explicit LEB files are errors in both
stored modes; automatic routing does not make every body available.

For `calc` and `calc_ut`, the harmonic model spans JD TT −3100015.5 to
8000016.5, inclusive. It returns system barycentres for Mars through Pluto;
`FLG_CENTER_BODY` for those bodies requires another provider. Geometric lunar
points use harmonic Moon/Earth states. Mean and interpolated points retain
their models and limits. Neither events nor minor bodies inherit the planetary
domain. `get_leb_inventory()` describes files, not these embedded series.
Use `start_tracing()` and `get_trace_results()` to identify `DE441-H1`;
`Analytical` still denotes existing models. For numerical comparisons consult
[the source register](sources.md).

## Included and optional data

The wheel includes the data-v4 base core LEB2 image for modern dates, with
stored core coverage JD 2396757.5–2506332.5. Additional body groups and tiers
use the same published data-v4 inventory; see the
[authenticated release manifest](../core/data/leb2/data-v4-manifest.json).
JPL kernels, IERS updates and N-body force files are separate. Planet-center
SPK downloads retain their independent data-v2rc1 release.

| Tier | Default JPL kernel | Nominal years |
| --- | --- | --- |
| `base` | `de440s.bsp` | 1850–2150 |
| `medium` | `de440.bsp` | 1550–2650 |
| `extended` | `de441.bsp` | −13200–17191 |

Check **actual per-file/body coverage**, especially for satellites, minor
bodies and event searches needing samples around the requested epoch.
Provision only the data you need:

```sh
libephemeris init
libephemeris download auto
libephemeris status --json
libephemeris leb info /path/to/base_core.leb2 --json
```

Downloads are explicit operations; `download all --yes` can be large. See
[CLI](cli.md) for targeted acquisition. JPL SPK segments also define their own
centres and frames; system-barycentre data are not automatically planet-centre
positions. A LEB image stores its own coordinates and model choices; see the
[binary format](data-format.md).

## Configuration

Precedence: explicit settings → environment → `.env` → TOML → defaults.
`reload_configuration()` reacquires captured settings. Existing Sessions and
retained handles keep their selected resources.

The conventional data root is `.libephemeris` under an explicit nonempty
`HOME`, or under the native user profile when `HOME` is absent. On Windows,
this uses `USERPROFILE` and the native profile API, not the working directory.
`LIBEPHEMERIS_DATA_DIR` remains the explicit data-directory override.

| Variable | Selects |
| --- | --- |
| `LIBEPHEMERIS_DATA_DIR` | Data root |
| `LIBEPHEMERIS_MODE` | `leb`, `jpl` (alias `skyfield`), `analytical`, `auto`, `horizons` |
| `LIBEPHEMERIS_PRECISION` | `base`, `medium`, `extended` |
| `LIBEPHEMERIS_LEB` | Explicit LEB path |
| `LIBEPHEMERIS_EPHEMERIS` | JPL kernel |
| `LIBEPHEMERIS_NETWORK_POLICY` | `auto`, `allow`, `sealed` |
| `LIBEPHEMERIS_IERS_DELTA_T` | IERS clock selection |
| `LIBEPHEMERIS_AUTO_SPK` | Automatic minor-body SPK acquisition |
| `LIBEPHEMERIS_STRICT_PRECISION` | Refuse approximate fallback |
| `LIBEPHEMERIS_LEB_READER` | `owned` or `indexed` storage |
| `LIBEPHEMERIS_LEB_APFS_SNAPSHOT` | Set to `1` on macOS to opt into a private snapshot of the pinned medium core |
| `LIBEPHEMERIS_LEB_SHARED_DIR` | Linux opt-in directory for sharing the pinned medium core across processes |

For deterministic offline work, set the network policy to `sealed`, select
local resources and choose whether to use local IERS data. The
[installation example](installation.md#first-python-calculation) uses only the
bundled core and disables optional IERS acquisition. An explicit path is
validated when consumed, not necessarily when set.

`sealed` controls calculation-time acquisition; deliberately invoking a
provisioning command requests a download. `allow` permits acquisition but does
not itself start it. Avoid global configuration changes during concurrent work.

## Large LEB files

`base_core.leb2` discovered at the configured data root can share the
immutable base data built into the wheel. The runtime checks every byte
against the bundled file and uses the shared bytes when they match. This
preserves the discovered path and gives each admitted image a fresh
coefficient cache. Explicit paths and indexed readers use their
configured acquisition policy.

On macOS, set `LIBEPHEMERIS_LEB_APFS_SNAPSHOT=1` to hold the automatically
discovered pinned medium core as a private APFS clone in LEB mode with the
`owned` reader. The process temporary directory must allow cloning on the
same filesystem as the ephemeris data. The runtime
unlinks the clone, verifies its digest, and reads through the retained
descriptor. Failed clone creation or verification falls back to the
ordinary owned image. Explicit paths and indexed readers use their
configured acquisition policy. A Rust caller borrowing the complete
image materializes verified contiguous bytes on demand.

On Apple Silicon, eight processes running 100,000 full-coverage medium
charts each reduced the sampled footprint from 526 to 198 MB compared
with the published 4.0.0 wheel. In a same-wheel comparison with the
ordinary owned path, median random chart time rose from 597 to 626 µs
and the warm-page first call from 3.7 to 16.2 ms.
[Benchmark setup and input selection](../tools/bench/README.md#time-and-memory).

On Linux, set `LIBEPHEMERIS_LEB_SHARED_DIR` in the environment or `.env`
to the same existing absolute directory in every worker. Use a dedicated
local runtime directory owned by the worker UID with permissions `0700`.
Workers need a shared PID namespace and permission to open peers' file
descriptors through `/proc`. This applies to the automatically discovered,
pinned `medium_core.leb2` in sealed LEB mode using the ordinary `owned`
cache. Explicit input files and indexed readers use their configured
acquisition policy. Each worker verifies its source against the pinned
image before using the immutable kernel-sealed copy. Workers unregister their
own descriptors when they release the image. Later acquisitions can remove
stale records and search for another peer within a 256-entry directory scan.
The image digest identifies the lock and records, so workers using different
image versions can use the same directory. Waiting for the acquisition lock
can take up to two seconds. Unavailable coordination or failed source
verification falls back to ordinary acquisition.

Automatic discovery in `auto` defaults to `indexed`. A selected primary or
forced `leb` defaults to `owned`; an explicit reader setting wins. The bundled
image does not require either disk policy. `owned` retains a complete immutable snapshot. `indexed` keeps a read-only file
descriptor, indexes and bounded decoded chunks:

```sh
export LIBEPHEMERIS_LEB_READER=indexed
```

Optional TOML limits (defaults shown):

```toml
[libephemeris]
leb_reader = "indexed"

[libephemeris.leb_limits]
metadata_bytes = 8388608
cache_bytes = 8388608
working_bytes = 67108864
compressed_bytes = 4194304
frame_bytes = 8388608
window_log_max = 23
```

The limits bound admitted metadata, retained coefficients, live decode work,
compressed buffers, decoded frames and zstd window size respectively. Window
logarithms must be 10–30. Zero cache bytes disables retention, not evaluation.
An insufficient limit raises a resource/configuration error; it does not
silently switch data or reduce precision. Legacy monolithic LEB2 v1 bodies can
need larger frame limits than chunked v2.

Keep an acquired inode immutable: replace a pathname atomically instead of
rewriting or truncating its open file. Use `owned` if in-place edits cannot be
excluded. Clones share ownership; the last owner releases the descriptor.
Indexed `bytes()`/borrowed contiguous reads are unavailable rather than
materializing the entire image. `cool()` releases retained coefficients, not
active borrowers; `warm()` does not load the whole indexed file.

Related runtime images share allocation-domain counters; do not sum them once
per image. Independent opens need not share a budget. These limits do **not**
bound process RSS, Python/SPK allocations or the OS cache. The static bundled
image is already zero-copy and is not converted into an indexed file.

### Measured multi-process LEB memory

In sealed LEB mode on Linux, eight processes each calculated 100,000
random charts with speeds over the covered portion of 1550–2650. The
same wheel and released companion files were used for both readers.
The indexed reader used `leb_limits.cache_bytes = 6291456` (6 MiB).
The table reports steady proportional set size summed across all workers.

| Tier | Linux ARM64, owned → indexed | Linux x86-64, owned → indexed |
| --- | ---: | ---: |
| Base | 254.3 → 229.8 MB | 257.4 → 232.2 MB |
| Medium | 560.4 → 229.1 MB | 563.5 → 231.8 MB |

PSS apportions shared resident pages across processes. The comparable
macOS base run recorded summed RSS of 455.1 → 515.7 MB. Raw Linux
artifacts include the 1/2/4/8-worker cases, opening peaks and the
separate anonymous and file-backed counters.
[Paired Linux reports](https://github.com/g-battaglia/libephemeris/actions/runs/43879751526).

To run the same comparison from a source checkout, pass `--workload memory
--window 1550-2650 --companions` to the benchmark driver. Use
`--leb-reader owned` for one run and `--leb-reader indexed
--indexed-cache-mib 6` for the other.
[Benchmark setup](../tools/bench/README.md).
