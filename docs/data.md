# Data and configuration

The Python wheel can calculate planetary positions offline without additional
files. Use the default mode for a first calculation. For reproducible work,
choose a source explicitly and record the data version, epoch, time scale,
observer and reference frame with your results.

## Choose a calculation route

| Mode | Uses |
| --- | --- |
| `leb` | Local polynomial coefficients and supported local models; no implicit JPL/Horizons substitution |
| `jpl` | Native Rust JPL/SPK reader; `skyfield` is its compatibility alias |
| `analytical` | Embedded DE441-H1 planetary model, without any kernel or LEB file |
| `auto` | Planetary positions: LEB, then local JPL, then DE441-H1; no implicit Horizons vectors |
| `horizons` | Explicit JPL Horizons network requests and supported routing |

In `auto`, a coverage miss for a planet or a supporting body retries the
whole position calculation with the next source. Missing or corrupt explicitly
selected LEB files remain errors. If an optional, automatically discovered
inventory cannot be opened because a file is missing or structurally invalid,
`auto` warns with the path and drops that composite rather than using a
partial set. The data-v4 manifest guard still skips unverified companions of
a recognized core. Reader configuration, resource limits and local-group
integrity errors remain fatal. No Python Skyfield installation is required.

Set Python defaults before creating contexts. For example, to restrict
calculations to local LEB data and prohibit network access:

```python
import libephemeris as ephe

ephe.set_network_policy("sealed")
ephe.set_calc_mode("leb")
```

Use `ephe.set_calc_mode("jpl")` to evaluate a local JPL kernel directly or
`ephe.set_calc_mode("analytical")` to use one model across the full planetary
interval. A mode selects a route, not a precision guarantee.

For `calc` and `calc_ut`, the harmonic model spans JD TT −3100015.5 to
8000016.5, inclusive. It returns system barycentres for Mars through Pluto;
`FLG_CENTER_BODY` for those bodies requires another provider. Geometric lunar
points use harmonic Moon/Earth states. Mean and interpolated points retain
their models and limits. In `analytical`, `validate_jd_range` checks TT
against the chosen model without acquiring a kernel. Dynamic sidereal anchors
such as True Citra use the embedded states for positions, ayanamsha and houses.
`calc_pctr`, fixed-star positions, eclipse searches and rise/set calculations
are not supported in this mode. Select `leb` or `jpl` for those operations.
Neither events nor minor bodies inherit the planetary domain.
`get_leb_inventory()` describes files, not these embedded series.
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

| Tier | Nominal years | Included in the Python wheel | Default JPL kernel (optional) |
| --- | --- | --- | --- |
| `base` | 1850–2150 | Base LEB2 and DE441-H1 | `de440s.bsp` |
| `medium` | 1550–2650 | DE441-H1 plus base LEB2 where covered | `de440.bsp` |
| `extended` | −13200–17191 | DE441-H1 plus base LEB2 where covered | `de441.bsp` |

Medium and extended LEB2 images are optional. The [local group study](local-leb-groups.md)
explains why the experimental C1 node and extended main-belt fits are not distributed.

Rust applications can enable `analytical` and `bundled-data` independently
in `libephemeris-core`. The engine shares the 2.9 MiB of harmonic coefficients
across calculations and reads them in place. The harmonic sample cache is
limited to 5 KiB per thread, not counting other runtime state. See
[Rust features and concurrency](rust.md#features-and-concurrency).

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

## Validation against JPL ephemerides

The table compares the bundled base ephemeris and DE441-H1, an analytical
approximation of DE441, with separate evaluations of the corresponding JPL
kernels. Values are the largest absolute differences in **geometric geocentric
longitude** in the fixed J2000 ecliptic frame, rounded up. Each row samples
10,000 TT epochs with the Python 5.0.0 wheel on macOS arm64.

| Embedded model | JPL reference | Years sampled | Sun | Moon |
| --- | --- | --- | ---: | ---: |
| Base LEB2 | DE440s | 1850 to 2150 | 0.000025″ | 0.000250″ |
| DE441-H1 | DE441 | −13200 to +17191 | 0.0171″ | 0.3620″ |

The base comparison used the [planetary state sampler](../tools/bench/planetary_states.py)
(seed 5502295) and the [DE441 longitude calculation](../tools/bench/qualify_analytical.py).
The full DE441-H1 comparison (seed 501441) covered 403,920 positions across
four date ranges and 392 transition and endpoint probes. Among the planets
tested from Mercury through Neptune, Jupiter had the largest difference
(0.123″). For Pluto the maximum was 0.155″.

These sample maxima measure agreement with the reference orbits, not
observational uncertainty or the accuracy of apparent positions, velocities
or event times. See [interpreting precision](limitations.md#interpreting-precision).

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
| `LIBEPHEMERIS_STRICT_PRECISION` | Guard minor-body and local-group fallback; use `leb` or `jpl` to exclude planetary harmonics |
| `LIBEPHEMERIS_LEB_READER` | `indexed` (default on Unix) or `owned` (default elsewhere) |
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

**Version 5 defaults to `indexed` for external files on Unix, including Linux and macOS.**
This applies to both `auto` and forced `leb`, discovered inventories and
explicit primaries, including Python contexts. The Rust runtime and the
bindings use the same policy. It changes how bytes are acquired, not the
polynomials, dates, source priority or integrity checks. The embedded base
image already uses read-only program bytes and needs neither disk reader.

| Reader | Best for | Cost and contract |
| --- | --- | --- |
| `indexed` | Immutable local inventories, especially `medium` and `extended` | Retains a descriptor and bounded decoded chunks. Cold lookups can require extra I/O and decompression. |
| `owned` | Files that might change after opening, repeated random reads on slow storage, or contiguous Rust byte access | Reads a complete snapshot. Memory can approach the sum of all acquired files per process. The source must still be stable during acquisition. |

For a busy service, benchmark the date range and concurrency you actually
serve. Threads sharing an indexed inventory can reuse decoded chunks, but
cache misses are decoded one at a time within a shared resource budget.
When dates move between tiers, smaller caches can reclaim space from larger
ones by discarding idle chunks. Each file keeps its own coefficients; this
does not increase the shared limit or invalidate a running calculation.
Random dates centuries apart can still cost more than nearby dates,
especially with several threads. Select `owned` when sustained throughput
matters more than the extra memory. Neither choice changes the fitted data.

**Do not rewrite or truncate an indexed file while any handle, context or
session retains it.** A read-only descriptor does not prevent other writers.
Size and modification-time checks catch some mutations, not all. Publish a
new immutable directory or atomically replace a pathname with a new inode;
reload configuration or start new workers, and let old sessions finish.
Use `owned` if this cannot be guaranteed. Never update a multi-file group
one member at a time.

Windows keeps `owned` by default: an open descriptor can block replacement
of the file or a rename of its parent directory. For an immutable installation,
Windows users can opt into `LIBEPHEMERIS_LEB_READER=indexed`. Close all
readers before updating the installation or switch to a new versioned directory.

To opt into snapshots, set the variable before Python imports the library or
before Rust captures the environment:

```sh
export LIBEPHEMERIS_LEB_READER=owned
```

Alternatively set `leb_reader = "owned"` in `[libephemeris]`. A Rust caller
can use `runtime.set_leb_read_policy(Some(LebReadPolicy::Owned))?`.
A complete explicit Rust policy takes precedence over configured values.
In Python `reader = ephe.get_leb_reader()` returns the first active image or
`None`; `reader.indexed` identifies actual positional backing, not the
configured preference. Handle acquisition may open additional partitions.

### Optional snapshot optimizations

With `owned`, `base_core.leb2` discovered at the configured data root can share the
immutable base data built into the wheel. The runtime checks every byte
against the bundled file and uses the shared bytes when they match. This
preserves the discovered path and gives each admitted image a fresh
coefficient cache. Explicit paths and indexed readers use their
configured acquisition policy.

The bundled base image and indexed files retain whole decoded chunks in a
compact lossless form. One decade of every body takes about 0.3 MiB. The
bundled image keeps at most 512 KiB; indexed files keep at most 3 MiB per
runtime by default, which holds the last hundred years. A service that needs
less memory can set a smaller `cache_bytes`; scattered dates are then slower.
A chunk is retained from its second use; the first use keeps only a few rows.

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

An explicit platform snapshot request keeps the `owned` policy for automatic
medium discovery in `leb` mode unless a reader or indexed budget was specified.
Other tiers, explicit primaries and `auto` do not implicitly opt into these
snapshot mechanisms. Platforms without positional reads default to `owned`.

### Indexed resource limits

Optional TOML limits (defaults shown). A limits table alone selects `indexed`;
an explicit `owned` choice ignores these indexed-only limits.

```toml
[libephemeris]
leb_reader = "indexed"

[libephemeris.leb_limits]
metadata_bytes = 8388608
cache_bytes = 3145728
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

Clones share ownership; the last owner releases the descriptor.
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
