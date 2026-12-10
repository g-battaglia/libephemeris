# Combined scientific qualification — local research checkpoint

The expanded 4.2.0 changes are in one integration branch. The bundled data
and the data-v4 manifest are unchanged. The optional data groups are locally
constructible artifacts; this is not a data release or platform certification.
The results below are measurements on macOS arm64, at the stated inputs and
models, not general bounds on physical ephemeris accuracy.

## Numerical minor-body rates (#104)

The reported Apophis cases at TT 2462240.45 and 2462240.4534800546 use the
finite-emission ray derivative, then differentiate the apparent projection
on its selected support branch. The previous declination sign at the second
case was positive; the continuous local reference is negative. An independent
RK4 relative IVP with a shared reception PV, split DE440 Earth reconstruction,
and independent finite-source deflection/aberration provides the projection
reference. Its maximum grid spread is 0.0000286 arcsec/day for the original
83 cases (including the two reported epochs); the candidate maximum residual
is 0.000227 arcsec/day. The separate 81-point, 24-hour holdout with a southern
observer has maximum spread 0.0000336 and residual 0.000144 arcsec/day. The
reversal is bracketed at TT 2462240.4534498528 to 2462240.4534499682 in the
local reference and candidate (width 9.98 ms).

Independent initial-to-reception propagation using extrapolated RK4 and the
same selected force evaluator was also measured at four times. At the first
reported epoch, the finest solution differs from the numerical orbit by
1.36 mm; the two finest independent solutions differ by 0.633 mm. This is
separate from the much more tightly resolved shared-anchor projection test;
it must not be interpreted as a sub-millimetre independent absolute orbit bound.
The force model and catalogue initial elements are common, not independently
fitted physical truth. A separate exact-state force snapshot at both reported
TT epochs was checked with `check_fast_arc_forces.py`: Newtonian, solar EIH,
solar and terrestrial zonal potential gradients, and their combined total.
All ten comparisons passed, with maximum residual 1.53e-18 AU/day².
The source ephemeris states, masses, coefficients and poles are shared; the
force equation evaluation is independent. The noisy, independently restarted scalar position
comparison remains a diagnostic rather than a precise continuous-reference
rate. No rate tolerance is waived for Apophis.

The archived Pallas reference (`check_pallas_projection.py`) uses direct
SB441-N16/DE440 polynomials, two light-time iterations and independent
finite-source bending. At TT 2488141.77625 and 2488141.83625, residuals are
below 0.0000113 arcsec/day. The separate frame holdout (`check_fast_arc_frames.py`)
found a remaining half-day J2000 ecliptic frame stencil and motivated an
additional correction. On the corrected installed wheel, 166 geo/topocentric
cases have maximum fixed-frame Cartesian tangent residual of 0.0000707
arcsec/day and maximum sidereal frame tangent residual of 0.0000541
arcsec/day. The latter uses the actual historical operation order. The original
0.001 arcsec/day gate and central speed/no-speed identity remain in effect.

## Explicit C1 lunar-node group (#101)

The original stored-node channel and its legacy rates remain available when
selecting immutable data-v4. The new channel integrates a local degree-13
rate fit into a degree-14 position curve, constraining the position and
first derivative at each eight-day join. Its longitude is in the mean
ecliptic, with the selected stored nutation and its rate applied at runtime.
Reference hashes, serialized images and explicit group identities are in
`core/data/leb2/local-groups-v1.json`; see `docs/local-leb-groups.md` for construction.

| Tier | Independent true-frame holdouts | Max rate error (arcsec/TT day) |
|---|---:|---:|
| Base | 10,000 | 0.00004835 |
| Medium | 10,000 | 0.00004519 |
| Extended | 10,000 | 0.00004190 |

All three p95 values are below 0.0000027 arcsec/day. All tiers retain the
0.00002/0.00006 p95/max rate goals. The serialized-coefficient comparison
covers 8,768,532 checks across the three tiers and both reader modes.
Re-serializing the generated coefficient arrays for all three tiers produced
byte-identical images with the SHA-256 values in the local group manifest. A
separate 1,609-reversal modern census per tier measures maximum root-time
residuals of 24.14/12.07/11.91 ms (base/medium/extended), and the extended
historical holdout contains 531 reversals with maximum error of 6.28 ms.

## Explicit expanded asteroid group (#102)

Ceres, Pallas, Juno and Vesta follow SB441-N16 heliocentric plus DE441 Sun;
Chiron's coefficients and narrower coverage are kept intact. The independent
geometric comparison includes 40,040 raw states and 1,643,608 seam/neighbor
checks, plus 10,002 unchanged Chiron states. Geometric bounds do not certify
all apparent-place or event searches at the endpoints. The explicit group
verifies every member and records the actual serving owner. A partial, mixed
or modified group is not a substitute. The original core selection remains
the rollback path. No host URL is added.

Local warm-cache resource measurements (one fresh process per group/reader;
not a universal performance promise): the extended original, belt-only, and
combined groups occupy respectively 2742, 2890, and 3172 MiB. Indexed
peak RSS was approximately 29 MiB for all three. Full group authentication
on this host takes about 1.0–1.3 seconds for the new groups. Owned-reader
peak RSS scales with the decoded image sizes. The local tool
`local_group_resources.py` reports admission, RSS, I/O counters and warmed
per-body call latency.

## Differential and delivery scope

Keep published 4.0.0 as the fixed strict comparison baseline and the previous
integrated wheel as a separate control. The combined data-v4 capture preceding
the final frame follow-up had 1,350 changes in 2,100,000 calls: 184 rotation,
102 native node and 1,064 ASSIST positions, of which 112 included new rate
changes. Each was replayed by encoded request, selected provider, flags,
warnings, and numerical oracle; the rotation-only checker correctly retained
1,166 nonrotation failures. The exact-corpus receipts and strict comparison
are distinct outputs, not a generic expected-difference whitelist. See
`scientific-qualification.md` for their reproduction. The corrected frame wheel (SHA-256
`15ec064554d79495f09e8c0245c90e7ccfaef276babedbc9e6e5a05e5cf8981f`)
was then independently recaptured. The local replay checked all 2,520,000
encoded rows in both roles across full, smoke, auto-edge, and extended
indexed profiles, not just difference counts. Each row was exactly identical
to the respective already-qualified capture, including the full nonrotation
rows. The final full candidate's uncompressed row SHA-256 (excluding header
and trailer) is `1684fce50fec61cfb20ec7adc880b159ce6c3880266ceb3690bededba36673eb`.
The final artifact also passed 3,421 Rust tests (29 ignored in the default
suite after adding the explicit force snapshot diagnostic), Clippy 1.98.1,
MSRV 1.86 no-default-features, and 1,491 installed-wheel Python tests per
version on 3.12 and 3.14, including explicit local groups.

The separate same-wheel local-group replay uses `capture_local_group_profile.py`
and `compare_local_group_profiles.py`. It reuses the old canonical request
sequence rather than generating different requests from each new inventory.
Across eight indexed captures of 350,000 requests each, the base/medium/extended
node-only groups differed from their respective original data in 535/535/499
rows; belt-only differed in 230 rows, combined in 729. Separate `auto-edge`
replays of the old and new base/medium groups (60,000 requests per role)
also found 535/535 changed rows, all on the node. Every difference was
limited to the intended node or asteroid owner, with unchanged flags and
warnings. The 46 changed numbered-Ceres alias rows match the named Ceres
request exactly in both roles. Independent geometric follow-up on the changed
node epochs (457/457/461 distinct TT per tier) measured maximum mean-node rate
residuals of 2.54e-6, 1.05e-6, and 1.60e-6 arcsec/day respectively. For the
four main-belt bodies, both changed request epochs pass the independent
SB441-N16/DE441 geometric state gates. These geometric reference checks are complemented by separate derivative
consistency checks on the actual served coordinates: 228/228/235 node-speed
rows (base/medium/extended), using two fourth-order TT grids in their requested
frames, with maximum residual 1.57e-6 arcsec/day. Speed/no-speed central words
match. The asteroid apparent-speed subset contains ten rows including Ceres
aliases, all with identical central position words and maximum sampled rate
residual 6.17e-5 arcsec/day (measurement). These are derivative consistency
checks, not an independent absolute apparent-place oracle for every field.

## Independent-review follow-up to `36ad49ab`

The Codex/Claude review reproduced a false crossing for numbered Ceres,
a missed valid crossing near the upper bound, an inherited-group tier mismatch,
and a stale LEB selection interfering with an explicit Horizons request.
The crossing path now uses the canonical body identity for coverage and speed
selection, retries a bounded stored search after a range failure, and tests
the actual returned angular residual. Explicit Horizons and native JPL are
not constrained by a retained LEB selection; Auto may continue on another
provider. The exact false event is rejected for both Ceres spellings, while
TT 2817154.0 and the upper endpoint are recovered with the original angular
gate. UT and backward edge probes also pass. Strict precision refuses an
approximate fallback for explicit local groups.

The geometric node fallback on interpolated LEB vectors retains the ordinary
0.05-day step and reports LEB, not Skyfield. On 58 actual legacy LEB1 Moon
record joins, the public ordinary true-frame rate matches an independent
0.05-day no-speed sampling exactly; the mean-frame difference is below
8.4e-10 arcsec/day. The comparison with the native JPL public rate is not the
native accuracy gate: the measured maximum on this sample was 0.03605
arcsec/day (previous short-step maximum 0.07362). The C1 path differentiates
its selected nutation feed, including replaced callbacks. Local group size
prechecks precede file acquisition/hash and the Rust/JSON pin and size
mapping is tested. The canonical comparator rejects truncated equal captures
and requires the expected row count and terminal trailer. Explicit fast-arc
capture tests exit before computation when their output paths are not supplied.

The follow-up wheel SHA-256 is
`8089e65a679672c6e1e0703fcbd250d3b59c3dedc9c128d3caa6ff27e62b0e35`.
The macOS arm64 suite passed 3,424 Rust tests (29 default ignored), Clippy,
MSRV, 1,491 Python tests on each of 3.12 and 3.14, and the 15 focused tool
checks. All four disabled-capture probes return immediately; they are not
scientific captures in this configuration. The final sdist includes the four
archived Horizons JSON inputs, their URLs and SHA256SUMS; both Horizons tests
pass from the extracted archive. Repeated captures on the same fixed
published baseline have exactly the previous encoded results on all 2,520,000
requests across the four profiles (zero new row changes). The strict receipts
remain distinct from the prior scientific attribution.

## CodeRabbit follow-up to `7dc209bb`

Crossing bounds now come from the actual bound provider's eligible union;
individual samples also refuse uncovered gaps. The regression includes a
medium Ceres epoch outside the attached base interval. Explicit group reuse
validates the ordered full set, paths, sizes and cached immutable-image
hashes; manually attached partial groups fail. A grandchild Runtime retains
its authenticated images after the source directory is moved. NaN coverage
queries keep the node overlay's bounds without claiming a serving owner.
The local comparator checks unchanged aliases as well as changed rows and
rejects unclassified result/error transitions. Staged group publication uses
the platform's exclusive directory rename (fails closed if unavailable).

Full/auto-edge captures now stage the two pinned ASSIST force inputs and
record their SHA-256 and byte lengths separately from the LEB/SPK inventory.
The route, position and rate replays select this private directory explicitly;
full receipt qualification requires the same force identities. Independent
Pallas projection clears inherited engine configuration. The refreshed full
receipt qualifies all 1,350 changed rows (184 rotation, 102 native node,
1,064 ASSIST, including 112 new rate changes) with the existing numerical
thresholds. Maximum ASSIST rate residual is 7.388e-5 arcsec/day and maximum
angular position residual is 1.500e-8 arcsec. The captured and replayed wheel
is the same archive (`e9beeef22b67135416a2483ab46c41f97f2971315bb17314e1f4239273128063`).

Local final validation: 3,427 Rust tests (29 default ignored), Clippy,
MSRV, and 1,491 Python tests per version on 3.12/3.14 pass. The focused
scientific-tool run passes 43 tests with one skip, the local-group tool tests
pass three, and ten tests from the extracted sdist pass. The stricter
comparator also accepts the retained five canonical local-group capture pairs,
including exact Ceres alias equality. No thresholds were relaxed.

The existing release workflow and downloadable data-v4 identities are unchanged.
The local source distribution includes the new manifest, scripts and docs,
not the generated large coefficient images. Results are local: no packaging
publication, CI run, data upload, or release is implied.
