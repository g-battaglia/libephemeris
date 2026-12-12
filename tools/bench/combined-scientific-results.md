# Scientific qualification of the 4.2.0 models

The numerical checks below measure fidelity to declared models and the
selected data. They do not establish observational uncertainty or a
universal error bound. See [reproduction](scientific-qualification.md)
for the independent references and [local groups](../../docs/local-leb-groups.md)
for explicit data selection.

## Apparent rotation and lunar node

The apparent time model includes the IERS complementary equation-of-the-
equinoxes terms at observation TT. The epoch-independent principal-term
API is unchanged. The native geometric true-node rate uses a dyadic TT
stencil; the ordinary stored data-v4 rate and geometry reconstructed from
interpolated legacy LEB vectors retain the historical 0.05-day stencil.

An optional local C1 curve represents the true osculating node in the mean
ecliptic of date, with its radius and derivative derived from the same
polynomial. It is not the analytical MEAN_NODE (body 10). The selected
nutation feed supplies both its value and derivative. Numerical qualifications
include every curve join and adjacent binary64 epoch, the codec in both
reader modes, 10,000 independent true-frame epochs per tier and modern
reversal brackets. The requested rate limits are p95 2e-5 and maximum
6e-5 arcsec/TT day. The old data-v4 angular channel does not inherit these
accuracy statements.

## Numerical minor-body projection

The apparent-place pipeline differentiates a finite-emission ray in a common
inertial frame, then evaluates deflection, aberration and the requested frame
on its local tangent. The geometric TRUEPOS path differentiates the relative
held ray directly without differencing AU-sized absolute positions. The
reference `check_fast_arc_projection.py` reconstructs continuous relative
motion from an independently discretized local IVP and evaluates the
reception geometry and apparent projection. Its common reception anchor
distinguishes projection error from whole-orbit error. The derivative of
a smooth support branch is not the derivative of a deflection-policy jump.
`check_pallas_projection.py` uses the directly evaluated archived JPL
polynomials for the two solar-conjunction cases. `check_fast_arc_forces.py`
checks selected force equations on common authenticated source states.

The fast-arc projection gates are 0.00025 arcsec/day for independent reference
resolution and 0.001 arcsec/day for the two angular-rate residuals. Use actual
provider traces, both speed and no-speed centers, and retain the original
scalar-integration controls. An orbit discretization comparison with the
same force terms is not an independent observational orbit fit.

## Expanded main-belt trajectories and delivery

The optional extended companion follows SB441-N16 heliocentric trajectories
plus the DE441 Sun, retaining Chiron's original coefficients and bounds.
Independent raw-vector tests enforce relative errors of 1e-8 in position and
1e-6 in rate; seam, endpoint and nextafter samples exercise the actual stored
representation. Geometric coverage is distinct from the support required by
light time, derivatives and events. A sealed crossing within a stored body's
coverage cannot use a Keplerian fallback as an event root.

The explicit local group validates the full ordered set before attaching
images, and can share indexed-reader resources across its members. Admission
hashes every member; large groups therefore incur a first-use I/O cost.
No updated binary asset or automatic data-selection rule is implied by
these local construction instructions.

## Differential comparison

The published 4.0.0 archive is a fixed control for rotation qualification.
Strict bitwise capture and numerical attribution are distinct receipts. The
canonical corpus reuses identical requests and records actual provider,
flags, warnings and result types. Full numerical minor-body profiles
explicitly stage the authenticated ASSIST force files. Local data-group
comparisons select the complete group and check alias equality, outcome
kind, row count and terminal trailer. A successful capture or sampled
numeric gate is not evidence for all other configurations or platforms.
