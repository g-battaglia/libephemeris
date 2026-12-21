# Explicit local LEB groups

Choose a group from `core/data/leb2/local-groups-v1.json` and select its core
explicitly. The bundled base, public data-v4 downloads and automatic discovery
are unchanged. Older runtimes cannot authenticate these groups or read C1 nodes.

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
meet the angular residual criterion. `auto` may try another provider and
raise `NetworkSealedError` if no local provider can serve the request.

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

The [qualification procedures](../tools/bench/scientific-qualification.md)
measure numerical agreement with the models. Physical uncertainty at remote
epochs remains outside their scope.
