# Scientific qualification of the 4.2.0 models

These limits measure agreement with the specified models and data. They do
not quantify observational uncertainty. See the [reproduction commands](scientific-qualification.md)
and [local group selection](../../docs/local-leb-groups.md).

## Apparent rotation and lunar node

Apparent time uses IERS complementary terms at observation TT. The principal
term API is unchanged. Native true-node rates use a dyadic TT stencil.
Both legacy LEB angular channels and reconstructed legacy vectors retain
the 0.05-day stencil.

The C1 limits apply only to the mean-ecliptic curve of the osculating node
(body 11). The analytical mean node is body 10. Check all joins and adjacent
binary64 epochs, both readers, 10,000 independent true-frame epochs per tier
and modern reversals. The rate limits in arcsec/TT day are 2e-5 at p95 and
6e-5 at maximum.

## Numerical minor-body projection

The apparent path differentiates the finite-emission ray, then applies
deflection, aberration and frame motion on its smooth branch. A policy jump
has no smooth derivative. TRUEPOS uses the relative held ray directly.

| Reference | Scope |
| --- | --- |
| `check_fast_arc_projection.py` | Independent local integration with a shared reception anchor. The resolution limit is 0.00025 arcsec/day and both angular-rate residuals must stay within 0.001 arcsec/day. |
| `check_pallas_projection.py` | Direct JPL polynomial evaluation at two solar-conjunction epochs. |
| `check_fast_arc_forces.py` | Selected force equations at common authenticated states. |

Keep the scalar integration controls, provider traces and centers with and
without speed. The shared anchor isolates projection error from orbit error.

## Expanded main-belt trajectories and delivery

Test raw vectors against SB441-N16 plus the DE441 Sun at endpoints, seams
and adjacent epochs. Relative limits are 1e-8 for position and 1e-6 for rate.
Check Chiron against its released coefficients and bounds. Forced stored
crossings must reject Keplerian roots. Verify ordered group admission and
indexed resource sharing, including the initial cost of hashing every member.

## Differential comparison

Keep the fixed 4.0.0 control, strict bitwise capture and numerical attribution
receipts separately. Authenticate the ASSIST force files and retain the
canonical requests, providers, flags, warnings and result types. For local
groups check membership, aliases, outcomes, row counts and trailers.
Report each tested configuration and platform separately.
