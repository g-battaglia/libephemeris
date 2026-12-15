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
back, select the original data-v4 core in the same process.

The [qualification procedures](../tools/bench/scientific-qualification.md)
measure numerical agreement with the models. Physical uncertainty at remote
epochs remains outside their scope.
