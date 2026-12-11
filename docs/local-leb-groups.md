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
edge. In the local sealed indexed-reader edge census, all 32 geometric
probes per configuration used LEB; 21 of 96 apparent probes per configuration
needed unavailable support. Forced `leb` permits the Keplerian fallback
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
python -m tools.leb_generation.local_groups node-image \
    --directory /path/to/new-curve --tier base --output /path/to/node.leb2
python -m tools.leb_generation.local_groups stage \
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

Use `get_leb_inventory()`, `get_body_coverage()` and actual call traces to
verify the active file and per-body interval. New local groups admit all
pinned members together. The node overlay is attached first and owns body 11;
all other bodies retain their original file owner. Selecting a named member
instead of the group's primary or mixing old and new members is rejected.
A failure to admit the declared group is a configuration/data error, even in
Auto: no partial group is served in its place. After successful admission,
a single request outside the selected body's apparent support follows the
ordinary provider and strict-precision policies described above.
Older software does not recognize the new group as reviewed data. In the
compatibility probe, the previous integrated runtime read the explicitly
named belt companion as unreviewed data, but selected the original node
channel in the primary rather than the C1 overlay. The new runtime selected
and authenticated both intended owners. Thus merely copying the group to an
older runtime does not enable the new node accuracy. Re-selecting the original
data-v4 core and restarting restores the original behavior.

For medium and extended, use the matching tier and group name from the local
manifest. The main-belt-only extended group requires `--belt` with the image
constructed by `tools/leb_generation/main_belt_companion.py`; the combined
extended group requires both `--node` and `--belt`. Neither implies a hosted
asset or a change to the existing download service.

## Qualification scope

The curve generator reports independent holdouts, every internal join and
adjacent represented epochs, and both endpoints. The extended endpoints are
inward TT limits of the geometric source, not extrapolations to the old TDB
bounds. Separate installed-wheel checks establish codec fidelity, selected
file coverage, public positions/rates, stations and compatibility. Do not
infer platform or physical-orbit qualification from these local construction
instructions.
