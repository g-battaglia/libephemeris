# Explicit local LEB groups

**Research datasets, not an upgrade to data-v4.** Only a byte-identical group
from `core/data/leb2/local-groups-v1.json` can be selected explicitly. The
[5.0 investigation](#reproduction-and-delivery-verdict) did not recover those
historical bytes. The recipes below are verification procedures, not a way to
provision a supported download. Do not edit the registry to admit a new fit.
The bundled base, public data-v4 downloads and automatic discovery are unchanged.

## Scientific contract

**True node.** Each eight-day segment stores a lossless degree-14 Chebyshev
curve in the mean ecliptic of date with longitude, zero latitude and conic
radius. Adjacent segments share value and tangent. Rates are derivatives per
TT day. The model retains the stored gravitational parameter and uses
DE440s, DE440 or DE441, Vondrák precession and the Circular 179 clock. See
`tools/bench/node_curve_generate.py` and `tools/bench/node_tier_reference_trial.py`.
The extended curve uses inward TT endpoints of the geometric source.

Rust exposes `COORD_NODE_MEAN` (5) through `GeometricState::coord_type()`.
`frame()` still returns `StateFrame::EclipticDirect`, preserving exhaustive
matches over the five variants. The lunar node/apse reducer applies the
selected group's nutation and derivative only for true-frame requests.

**Main belt.** The extended companion combines SB441-N16 and the DE441 Sun
for Ceres, Pallas, Juno and Vesta over TT JD 1721424.5–2817154.5. Chiron
retains its coefficients and domain. Apparent places and rates also require
emission and derivative support. After group admission, forced `leb` allows
Keplerian fallback only with strict precision disabled. Strict mode preserves
the support error. A stored heliocentric crossing must stay in bounds and
meet the angular residual criterion. A different provider in `auto` does
not extend stored coverage. DE441-H1 does not supply these asteroids.

## Construction and selection

Use the documented local generation environments and authenticated source
kernels. For example, with locally prepared data-v4 and DE440s:

```sh
python tools/bench/node_curve_generate.py --data /path/to/data \
    --tier base --output /path/to/new-curve
python -m tools.local_leb.local_groups node-image \
    --directory /path/to/new-curve --tier base --output /path/to/node.leb2
python -m tools.local_leb.local_groups stage \
    --group base_v4_node_c1_v1 --data /path/to/data \
    --node /path/to/node.leb2 --output /path/to/new-group
```

The writer verifies the image identity. Staging copies and validates every
member before exposing the directory. Select the staged core explicitly.

```python
import libephemeris as eph

eph.set_network_policy("sealed")
eph.set_calc_mode("leb")
eph.set_precision_tier("base")
eph.set_leb_file("/path/to/new-group/base_v4_node_c1_v1_core.leb2")
```

Use the matching tier and group name for medium and extended. The extended
belt group requires the [main-belt image](../tools/local_leb/main-belt-study.md)
via `--belt`. The combined group takes both `--node` and `--belt`.

## Verify and replace a group

In `get_leb_inventory()`, `ready` means at least one index is readable.
Check that every expected member is present and `reviewed`, with no admission
error. Mixed sets or a non-core primary fail even in Auto. The node overlay
comes first and owns body 11. Only the belt companion can replace another
owner. Check `get_body_coverage()` and the call trace for each body and epoch.

Each process hashes all members on first admission. Keep indexed files
immutable while open and stage replacements in a new directory. To roll
back, point a **new process** at the original immutable data-v4 core. Do not
replace files beneath retained readers. An existing session keeps its owners;
a successful cold rollback is not evidence that live replacement is safe.

## Decision: keep both changes opt-in

### True-node rate (#101)

`SPEED` on the C1 overlay means the instantaneous derivative of the same
interpolated position, **not** an independently fitted rate. A separate rate
fit can follow the physical model more closely while changing the sign at a
station of the returned longitude. Reconstructing from a direct Moon state
would introduce another orbit source and acquisition cost. Neither changes
the derivative of the existing polynomial. Shortening the legacy stencil
alone failed at JD TT 2467981.507718939 (0.000234117 arcsec/day); a longer
reconstruction passed joins but missed a separate holdout (~0.00007029).
Keep the old 0.05-day estimator on ordinary data-v4. Do not claim C1 limits
for it, a geometric fallback, or DE441-H1.

Differentiate the unwrapped mean angle and conic radius per TT day; mean
latitude and its tangent are zero. Add nutation and its derivative for the
true frame before transforming the vector and its tangent. Wrap the final
angle, not the difference across 0°. UT1 input selects TT via the configured
clock; the reference converts TDB velocities to TT. Test `SPEED3` separately
as a sampled position estimator, and omit rates without moving the center.
The comparison limits remain 0.000020 at p95 and 0.000060 at maximum in
arcsec/TT day, relative to the selected orbit and moving frame. They are
not a physical error budget. Station timing is checked independently.

The companion adds 2,918,120 / 10,699,397 / 295,570,804 bytes for base /
medium / extended. Reject embedding it in the released cores: doing so would
force all users to acquire that cost and would invalidate core identities.
Generation covers all joins, adjacent floats and clipped endpoints; reader
admission and station checks are separate. See the [replay matrix](../tools/bench/scientific-qualification.md).

### Main-belt delivery (#102)

Use the single five-channel, 161,621,804-byte replacement **only** inside
an explicitly named local group. A four-channel sidecar would overlap the
existing first owner of four IDs. Replacing the default companion in place
would invalidate data-v4. An independent revision would need a new immutable
manifest and matching runtime support. Retain the SB441 perturber solution
for this experiment, not as a substitute for an individual target fit; the
[orbit comparison](../tools/local_leb/main-belt-study.md) reports differences
of kilometres to thousands of kilometres even for small interpolation errors.

| IDs | Stored inclusive TT JD | Corresponding TDB interval |
| --- | --- | --- |
| 17–20 | 1721424.5 … 2817154.5 | TDB(1721424.5) … TDB(2817154.5) |
| 15, unchanged Chiron | 2305447.5 … 2634166.5 | TDB(2305447.5) … TDB(2634166.5) |

Here TDB(t) = t + `dtdb(floor(t), t−floor(t), 0, 0, 0, 0)` / 86400
for the independent geocentric ERFA check, not a relabeling of TT. The
full closed interval is for raw vectors only. For apparent requests require
both retarded epochs inside the interval; for sampled rates also require
each displaced reception and emission epoch. A crossing needs every search
and refinement sample. There is no single constant margin for these APIs.
A strict request missing support must fail, not extrapolate a stored root.

| Runtime and staged files | Decision |
| --- | --- |
| Old runtime + data-v4 | Retain existing supported pair |
| Old runtime + local revision | Unsupported; never give local members ordinary filenames |
| Group-aware runtime + data-v4 | Legacy channels, no new ownership |
| Matching explicit group | Authenticate every member before serving |
| Mixed, corrupt, missing, interrupted or non-primary selection | Reject the group, including in `auto` |
| Restart with the original pair | Require original controls, flags, sources and state words |

The runtime owns the compatibility pins. No download endpoint or automatic
upgrade is authorized. Before distribution require the cold matrix for both
readers and module/context calls on each target OS, exact retained Chiron
words, unchanged unrelated files, the existing independent seam gates, and
separate evidence for every advertised apparent or event domain. A macOS
result does not establish Linux or Windows support.

## Reproduction and delivery verdict

**Keep data-v4. Do not publish either regenerated dataset.** The rate study
supports differentiating a continuous position curve, but the complete
position and radius checks do not pass. The belt fit clears its numerical
gates, not the historical identity or cross-platform delivery requirements.
Neither investigation changes the standard rate estimator, body ownership,
downloads or supported coverage.

The following measurements used macOS arm64, CPython 3.12, NumPy 2.5.5,
jplephem 2.24 and PyERFA 2.0.1.5. See the [replay commands](../tools/bench/scientific-qualification.md).
The ordinary wheel rejected the unregistered data. For **admission tests only**,
a separate, non-distributable build pinned the four new images below instead of
the historical research images. It enforced complete-group authentication;
none of those identities is accepted by the public build. The original
registered images were unavailable for a decoded comparison.

| Private test image | Bytes | SHA-256, not a distribution pin |
| --- | ---: | --- |
| Base node | 2,918,130 | `421aa36e346f0ab85c4f6f68eadd0df13cc99c73776354a1e85574b268e8fd9f` |
| Medium node | 10,699,339 | `4a9266de8ceaa3fe35e5d068bd9cb522d512f809a40f06cc1d42cf72ec5ed866` |
| Extended node | 295,570,926 | `185ed355ccf8bbace4507d49d9241c06561a95bbfb907b68c515f4964c096c9e` |
| Extended asteroids | 161,624,222 | `ff1339a9e62b854956030a5e69ce6978241bfb1243a8f6fe8d7aa3a34ef00090` |

### Node investigation (#101)

Each tier used 10,000 random TT dates (seed 101104, eight-day interior
margin) and the two difficult dates 2467981.507718939 and 2462224.2879203795.
The table compares the served mean-ecliptic longitude rate against the
corresponding DE440s, DE440 or DE441 moving-frame reference. Percentiles
and maxima are absolute arcsec per TT day; bias is signed, served minus
reference. The extended legacy disagreement includes different position
models and is **not** a measurement of stencil error alone.

| Tier / image | p50 | p95 | p99 | Max | Bias | Worst JD TT |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Base v4 | 0.01136 | 0.02990 | 0.03337 | 0.03678 | −2.492e−4 | 2450102.7486635237 |
| Base C1 | 1.663e−8 | 3.770e−7 | 9.833e−7 | 2.782e−6 | −1.570e−9 | 2432576.744134501 |
| Medium v4 | 0.01142 | 0.02984 | 0.03341 | 0.03700 | −4.470e−4 | 2637444.843291239 |
| Medium C1 | 2.781e−8 | 4.421e−7 | 1.108e−6 | 3.014e−6 | −3.230e−9 | 2333985.293719734 |
| Extended v4 | 1.339 | 169.55 | 434.30 | 9325.89 | +2.052 | −2937713.566192371 |
| Extended C1 | 2.757e−8 | 4.697e−7 | 1.050e−6 | 2.438e−6 | −9.203e−10 | 1041792.3594131611 |

The raw curve sweeps (51,090 / 160,665 / 4,172,511 evaluations, including
joins, adjacent floats and ends) had maximum rate errors of 2.512e−6 /
2.985e−6 / 3.112e−6 arcsec/day. The independent 1990–2020 station census
found 1,609 reversals at both 90 and 45 minutes. Maximum timing differences
were 696.365 s for base v4, 0.02913 s for direct DE440s and 0.02414 /
0.01207 / 0.01191 s for the three served C1 overlays.

**A passing rate is not a passing six-component result.** Comparing the same
C1 dates with independent `nut06a` nutation and a polar-conic radius gave:

| Tier | Mean longitude max (″) | True longitude max (″) | True rate p95 / max (″/day) | Radius max (AU) | Radial rate max (AU/day) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Base | 2.528e−6 | 3.472e−6 | 2.755e−6 / 5.052e−5 | 2.312e−12 | 4.361e−12 |
| Medium | 2.861e−6 | 3.433e−6 | 2.685e−6 / 4.695e−5 | 1.284e−11 | 7.930e−12 |
| Extended | 2.768e−6 | 3.568e−6 | 2.666e−6 / 4.661e−5 | 1.328e−11 | 1.057e−11 |
| Required | 3e−6 | 3e−6 | 2e−5 / 6e−5 | 1.3e−11 | 1.5e−11 |

All three true-longitude checks fail; extended also misses the radius gate
at JD TT −805777.6399896421. The true-frame comparison includes the retained
nutation feed. Latitude and its rate were zero and removing speed preserved
central positions. No relaxation of the independent limits is warranted.

### Belt investigation (#102) and operational costs

The four-body intermediate reproduced every byte except its generation epoch
(header bytes 32–39, zero-based). Reassembly uses the unchanged released
header and Chiron coefficients. Two fits produced **identical final bytes**
on this machine, as did two fits of each node image. This is not historical
or cross-platform reproducibility. A change of NumPy BLAS backend alone
changed base-node coefficient words. Keep the complete producer environment
and the actual immutable images, not just version strings and a recipe.

The four-body generator checked 4,930,812 off-grid positions and rates each.
The independent reader checked 40,040 samples, 1,643,608 seam/edge samples
and 10,002 unchanged Chiron vectors. Maximum seam errors were below 2.36e−12
and 1.07e−9 relative to SB441-N16 plus the DE441 Sun (gates 1e−8 and 1e−6).
At the two TT endpoints the geocentric ERFA TDB−TT offsets in seconds are
+0.000908613 and −0.000477108 for IDs 17–20, +0.000132692 and −0.000311117
for Chiron. The formula above, not the rounded offsets, defines the comparison.

All **20 cold comparisons** (five test groups × two readers × `leb`/`auto`)
restored data-v4 results, flags and controls. The 13 installed-API tests
included context calls, invalid groups and strict/non-strict Ceres crossings
in TT and UT1. Both unmodified 4.2 and 5.0 rejected the unregistered belt
group with indexed reads; 5.0 also rejected it with owned reads. Restarting
on data-v4 restored all eight controls. This does not certify live updates.

Repeat fits took 1.80 / 3.22 / 131.99 s for the nodes and 747.58 s for the
four asteroids, under concurrent load. In the combined test, cold admission
took 3.56–10.19 s. Traced C1 calls took 92–307 µs on average per run. Peak
RSS of the comparison process tree, including the independent orbit reader,
was up to 334 MiB indexed and 3,138 MiB owned. These are not measurements of
the embedded planetary provider or of individual heap allocations.
