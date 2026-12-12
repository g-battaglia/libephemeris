# Explicit local LEB groups

The bundled base image and the data-v4 download manifest remain immutable.
This release adds a local construction and selection path; it does not publish
new data assets or change automatic discovery. The separate
`core/data/leb2/local-groups-v1.json` identifies compatible local groups.

## Scientific contract

The C1 node image contains a degree-14, eight-day, lossless Chebyshev curve
of the osculating ascending node in the mean ecliptic of date (longitude,
zero latitude and conic radius). Its speed is the derivative of that same
curve per TT day. The reference uses DE440s / DE440 / DE441, the Vondrák
long-term precession frame, and the declared Circular 179 clock. The existing
stored conic gravitational-parameter convention is retained. It is not an
independent fit of speed to a different position. Shared endpoints constrain
value and tangent. See `tools/bench/node_curve_generate.py` and
`tools/bench/node_tier_reference_trial.py`.

Coordinate type 5 is specific to the true osculating node in the mean ecliptic;
old readers cannot serve it as the previous true-ecliptic channel. Rust raw
geometric states retain the exact channel via `GeometricState::coord_type()`:
`COORD_NODE_MEAN` (5) identifies this mean-ecliptic curve, while `frame()`
continues to return the existing `StateFrame::EclipticDirect` coordinate
family. Existing exhaustive matches over the five `StateFrame` variants
remain valid. The callback-free lunar node/apse reducer converts to true
ecliptic only when requested. The selected group's original
nutation series supplies the true-frame correction and its derivative.
The radius is from the same C1 curve. The original data-v4 channel remains
unchanged when no local group is selected. All accuracy statements here
concern numerical fidelity to the specified model, not physical uncertainties
of the lunar orbit at remote epochs.

The optional extended main-belt image contains Ceres, Pallas, Juno and Vesta
from SB441-N16 plus the corresponding DE441 Sun on TT JD 1721424.5 to
2817154.5. Chiron's original coefficients and domain are retained. This is
geometric coverage, not a promise of a valid apparent place or event at the
edge. Apparent places and rates also require emission and derivative support.
Forced `leb` permits the Keplerian fallback
only with strict precision disabled for explicit local groups; strict mode
preserves the original support failure. `auto` may attempt another provider
and report `NetworkSealedError` when no usable local support is available. Check actual trace and not only geometric coverage.
A heliocentric crossing in the selected main-belt group must remain
within its stored bounds and satisfy the angular residual criterion.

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

The writer verifies the declared image identity; staging copies and validates
every member before making the complete directory available. Unsupported
outputs are not silently admitted. Select the staged primary explicitly:

```python
import libephemeris as eph

eph.set_network_policy("sealed")
eph.set_calc_mode("leb")
eph.set_precision_tier("base")
eph.set_leb_file("/path/to/new-group/base_v4_node_c1_v1_core.leb2")
```

In `get_leb_inventory()`, `ready` means the inventory contains at least one
image with a readable index; `reviewed` is a per-file identity check. Neither field
on its own proves that a particular local group was admitted. After selecting
its primary, check the live inventory for the complete expected set of
reviewed members and no admission error. Use `get_body_coverage()` and call
traces to verify which file actually serves the body and epoch. The node
overlay is attached first and owns body 11; all other bodies retain their
original file owner except for the explicitly replaced belt companion. Selecting a named member
instead of the group's primary or mixing old and new members is rejected.
A failure to admit the declared group is a configuration/data error, even in
Auto: no partial group is served in its place. After successful admission,
a single request outside the selected body's apparent support follows the
ordinary provider and strict-precision policies described above.
An older runtime does not authenticate these group identities or recognize
the C1 overlay; copying the images to it does not enable the new node
accuracy. Select the original data-v4 core to restore the legacy group in the
same process. Each process hashes all members on first admission. Budget for
a full sequential read of the group. The indexed reader requires immutable
file contents for the lifetime of the open inode. Stage replacements in a
new directory and select the new primary instead of editing files in place.

For medium and extended, use the matching tier and group name from the local
manifest. The main-belt-only extended group requires `--belt` with the image
constructed by the [main-belt recipe](../tools/local_leb/main-belt-study.md); the combined
extended group requires both `--node` and `--belt`. Neither implies a hosted
asset or a change to the existing download service.

The extended curve uses inward TT endpoints of the geometric source.
See the [qualification procedures](../tools/bench/scientific-qualification.md)
for holdout, join and installed-wheel checks.
