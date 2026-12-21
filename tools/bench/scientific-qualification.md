# Independent, offline qualification

Run each installed wheel in a separate CPython 3.12 environment with
NumPy 2.5.5, jplephem 2.24 and PyERFA 2.0.1.5. The `qualification` group
includes mpmath for high-precision GMST. Keep the LEB generator and its
tests in the pinned 4.0.0b1 environment. Set `WHEEL` to the exact candidate
archive installed in the active environment. `qualify_analytical.py`,
`qualify_fast_arc.py` and `qualify_local_groups.py` require `--wheel` and
compare its native extension with the installed bytes before measuring.
The report records both hashes and the qualification checkout's Git HEAD;
keep the build log to establish which revision produced the wheel.

Set `D` to the local data directory. In a fresh process, `scientific_check.py`
stages and authenticates DE440s and the data-v4 base core before importing
the wheel. It clears inherited configuration and checks the selected kernel
or LEB reader and node channel. All checks run offline.

```sh
python tools/bench/scientific_check.py --data "$D" --mode leb > leb.json
python tools/bench/scientific_check.py --data "$D" --mode skyfield > native.json
```

Default runs report measurements only. Enable `--require-complement` for
apparent time or `--mode skyfield --require-improved-node` for native rates.
The latter rejects immutable LEB data-v4. Both gates require at least 10,000
epochs and fail on any missed bound. Check all six components for finiteness,
the requested frame flags and bitwise equality of positions with and without
speed. Match seeds across builds and reserve other seeds and whole record
intervals for holdout.

The node reference differentiates the Type 2 polynomial Moon/Earth states
from [JPL DE440](https://ssd.jpl.nasa.gov/doc/Park.2021.AJ.DE440.pdf). It
rotates the geocentric angular momentum with ERFA `ecm06` and differentiates
the node orientation, including the frame derivative and d(TDB)/d(TT).
Derivatives of frame and TDB offset use a symmetric 0.01-day displacement.
The reference is geometric on the moving mean ecliptic; it does not certify
apparent or topocentric flags. The speed limits (arcsec/TT day) apply to the
modern base configuration only. Inspect the worst epoch, not just the median.

The sidereal test supplies ERFA `nut06a` nutation and `obl06` mean obliquity
to the supplied-angle API and compares with `gst06a` over 1900–2049 with a
synthetic 64-second TT−UT1. The angle is wrapped before computing residuals.
This tests the equation of the equinoxes and a continuous mean-angle model,
not historic Earth-rotation accuracy. See [IERS Conventions, Chapter 5](https://iers-conventions.obspm.fr/chapter5.php).

Fix tolerances in advance and retain failures. These checks supplement
provider, contract, boundary, minor-body, memory and event suites.

## Local-group comparison and rollback (#101, #102)

Use a new private directory `G` with the [explicit groups](../../docs/local-leb-groups.md)
in subdirectories named for the five entries in `local-groups-v1.json`.
Without `--groups`, the same command measures data-v4 only. Never copy these
artifacts into a download directory. Repeat for `leb` and `auto`, `owned` and
`indexed`, retaining each JSON receipt and the peak resident size of its
worker (`/usr/bin/time -l` on macOS, `-v` on Linux).

```sh
python tools/bench/qualify_local_groups.py --wheel "$WHEEL" --data "$D" --groups "$G" \
  --group extended_v4_node_c1_belt_v1 --reader indexed --mode leb
LIBEPHEMERIS_TEST_LOCAL_GROUPS="$G" python -m pytest python/tests/test_local_leb_groups.py
```

For each node group repeat with `--check-frames` to compare mean and true
longitude, conic radius and their derivatives on the same dates. Retain stderr:
the checker prints both distributions before enforcing `check_curve` and
exits nonzero on any missed bound. The [5.0 investigation](../../docs/local-leb-groups.md#reproduction-and-delivery-verdict)
reports failed delivery gates separately from the cold admission rehearsal.

Compare distributions and signed biases on the same 10,000 random dates and
two difficult epochs. Admission time includes cold inventory access; traced
call time excludes the independent oracle and coverage lookup. A process
restart must reproduce deterministic data-v4 fields, not elapsed times. Use
the independent generation sweeps for every join, the station census below
for sign changes, and the separate main-belt seam and Chiron checks. A
failing legacy rate comparison is evidence against shortening its stencil,
not permission to relax the C1 criteria.

## Thirty years of geometric node reversals

```sh
python tools/bench/node_stations.py --mode leb --data "$D" --ledger stations-leb.jsonl
python tools/bench/node_stations.py --mode skyfield --data "$D" --ledger stations-direct.jsonl
```

This opt-in check searches 1990-01-01 through 2020-01-01 TT independently in
the pinned DE440s reference and in the installed wheel. It reports the counts
on four nested grids. The two finest (90 and 45 minutes) must agree on count,
direction and bracketing interval. Reference and wheel roots must pair uniquely.
Bisection retains both edges of an interior zero plateau rather than assigning
an exact time to a rounded zero. A zero on the initial grid stops the check.
The optional new ledger records each pair, direction, time difference and both
numerical bracket widths. Its SHA-256 is included in the summary.

For a local C1 curve add --c1-primary with the selected group core to the
LEB command. This selects the corresponding pinned kernel and the long-term
pole model. The test requires 1,609 reversals. The maximum allowed time
residual is 0.03 s for native and C1 data, and 697 s for the legacy stored
curve. These are regression limits for the selected models and interval.
The census cannot exclude additional crossings between sample times.

## Apparent rotation in downstream calls

Run the 32 base smoke probes in separate installed-wheel environments on
the same host and Python build. Use a fresh output file for the control.

```sh
"$PUBLISHED_PYTHON" tools/bench/check_apparent_rotation.py --data "$D" \
  --wheel "$PUBLISHED_WHEEL" --write-control rotation.json
"$CANDIDATE_PYTHON" tools/bench/check_apparent_rotation.py --data "$D" \
  --wheel "$CANDIDATE_WHEEL" --check-control rotation.json
```

The control authenticates the published 4.0.0 wheel and uses ERFA eect00 at
model TT. House rates include the moving meridian. Shadow-center calculations
move the observer before evaluating the disk geometry. Rise/set applies the
rotation at the event time. The orbital solution, solvers and refraction are
shared with the baseline. This measures frame-induced changes.

For a capture pair, check_rotation_capture.py reconstructs the requests from
the staged inventory and seed, verifies the archive digests and repeats the
affected baseline calls. Its candidate results come from the capture. The
strict comparison retains all changes. The rotation-only receipt identifies
changes outside that model. The combined gate includes the stored node frame
derivative from ERFA long-term poles and, when requested, native node rates.
Positions, flags, range and outcome metadata remain exact for stored nodes.

### Combined full data-v4 differential replay

Keep the original 4.0.0 and candidate captures and strict comparison
in $R/final-full. Use the same authenticated data and interpreter build
for both roles. Both partial checks can exit 1 with unexplained changes.
Require a valid receipt for each, then run the final attribution gate.

```sh
B=tools/bench
"$PUBLISHED_PYTHON" "$B/check_rotation_capture.py" --data "$D" \
  --wheel "$PUBLISHED_WHEEL" --candidate-wheel "$CANDIDATE_WHEEL" \
  --baseline "$R/final-full/baseline.jsonl.gz" --candidate "$R/final-full/candidate.jsonl.gz" \
  > "$R/final-full/rotation-qualification.json"
"$PUBLISHED_PYTHON" "$B/check_rotation_capture.py" --stored-node-frames --native-node-rates \
  --data "$D" --wheel "$PUBLISHED_WHEEL" --candidate-wheel "$CANDIDATE_WHEEL" \
  --baseline "$R/final-full/baseline.jsonl.gz" --candidate "$R/final-full/candidate.jsonl.gz" \
  > "$R/final-full/all-node-qualification.json"
# The preceding narrower replay exits 1 for ASSIST rows, which require the
# separate position/rate oracles below. Other failures remain disqualifying.
python "$B/extract_full_changed_rows.py" "$R/final-full"
# In each role's separate, installed wheel environment:
"$PUBLISHED_PYTHON" "$B/replay_changed_routes.py" --data "$D" \
  --capture "$R/final-full" --wheel "$PUBLISHED_WHEEL" --role baseline > "$R/routes-baseline.json"
"$CANDIDATE_PYTHON" "$B/replay_changed_routes.py" --data "$D" \
  --capture "$R/final-full" --wheel "$CANDIDATE_WHEEL" --role candidate > "$R/routes-candidate.json"
"$CANDIDATE_PYTHON" "$B/replay_rate_oracle.py" --data "$D" \
  --capture "$R/final-full" --wheel "$CANDIDATE_WHEEL" --kind assist > "$R/rates-assist-full.json"
"$CANDIDATE_PYTHON" "$B/replay_assist_position_oracle.py" --data "$D" \
  --capture "$R/final-full" --wheel "$CANDIDATE_WHEEL" > "$R/assist-position-full.json"
python "$B/qualify_full_receipts.py" "$R" --output "$R/full-attribution-qualified.json"
```

This exact-corpus gate matches the encoded requests, returned words,
flags, warnings and traced providers. The native node check reconstructs
both the geometric stencil change and the varying-frame tangent through
independent pole rotations. It does not qualify the absolute orbital model.
The ASSIST position oracle reconstructs the main-belt targets in TDB from
SB441-N16 and the Sun. For other targets it shares the geometric barycentric
orbit. The apparent corrections are checked relative to the uncorrected
frame and four no-speed TT grids check angular and radial rates.
Keep both captures and their distinct rotation-only and combined receipts.
Optimized Python disables assertions and is rejected.

### Explicit local-group profiles

The local group replay is separate from the published-wheel differential.
Use the same installed wheel and old canonical request capture for both
data selections; do not regenerate the requests from the new inventory.
For each tier and reader, select the complete authenticated primary:

```sh
set -e
READER=indexed  # or owned
OUT="$R/$TIER/$READER/$GROUP"
mkdir -p "$OUT"
python tools/bench/capture_local_group_profile.py --requests "$CAPTURE" \
  --primary "$OLD_PRIMARY" --tier "$TIER" --wheel "$CANDIDATE_WHEEL" \
  --reader "$READER" --output "$OUT/old.jsonl.gz"
python tools/bench/capture_local_group_profile.py --requests "$CAPTURE" \
  --primary "$NEW_PRIMARY" --tier "$TIER" --wheel "$CANDIDATE_WHEEL" \
  --reader "$READER" --output "$OUT/new.jsonl.gz"
python tools/bench/compare_local_group_profiles.py "$OUT/old.jsonl.gz" "$OUT/new.jsonl.gz" \
  --node --output "$OUT/qualification.json"
python tools/bench/check_local_group_rates.py --receipt "$OUT/qualification.json" \
  --primary "$NEW_PRIMARY" --tier "$TIER"
# Only groups containing --node need the additional independent orbit check.
python tools/bench/check_local_node_changed_epochs.py --receipt "$OUT/qualification.json" \
  --primary "$NEW_PRIMARY" --data "$D" --tier "$TIER" --wheel "$CANDIDATE_WHEEL"
```

Use `--belt` for the belt-only group and both switches for the combined group.
The rate checker first repeats every changed request on the installed wheel,
including position-only and main-belt calls. It compares the complete result
and trace before differentiating any requested node velocities. Use a fresh
directory for each group/tier/reader/run, because captures refuse overwrite.
The workers authenticate the original inventory and replay its canonical
request stream. Both outputs must identify the same compressed source.
The comparator regenerates all requests and checks group members, body
owners, coverage, flags, warning lists and complete provider maps. A belt
body may switch from Keplerian to LEB. An Auto node may switch from Skyfield
to LEB. Auxiliary providers must remain unchanged. The Ceres alias must
agree with the named body. Node checks use independent SPK states in the
mean and true frames and differentiate the actual position for SPEED and
SPEED3. Use the main-belt reader and seam tests for the asteroid channels.

### Historical geometric measurement

```sh
python tools/bench/historical_states.py --data "$D"
```

This authenticates DE441 and the extended core, uses the applicable ICRF
SPK descriptor, checks the serving reader and returned state flags, and
measures ten body vectors at 1,000 TT epochs per era (seed 901864). Output
has `kind: measurement`, not PASS: model-relative vector residuals do not
establish historical orbit accuracy and no historical accuracy budget is
asserted. Optional outer-planet center and apparent/event paths are outside
this measurement.

## ASSIST fast-arc decision and reproduction (#104)

Keep the analytic reception tangent through the two finite-emission updates
and differentiate the smooth correction and frame branch. Do not use a
fixed broad angular stencil or a refusal-based convergence filter. Earlier
nested trials refused 50/81 epochs; scalar grids disagreed by up to 0.10748
arcsec/day in RA. Repeated catalogue-to-epoch integrations do not define a
sub-milliarcsecond/day scalar oracle. The common reception anchor isolates
projection fidelity; the separate catalogue integration and force checks
test different errors. Do not interpret either as observational accuracy.

Set `LIBEPHEMERIS_TEST_DATA_DIR` to the authenticated data root, `ASSIST_DIR`
to its `assist` directory, and `R` to a new scratch directory. Run the
catalogue-origin check once, separately from the site-specific relative IVP.
The output file must not already exist. Compare the three step scales at the
four fixed TT epochs against one another and the recorded production states.

```sh
export LIBEPHEMERIS_ORBIT_REFERENCE="$R/catalogue.json"
cargo test --locked --release --all-features -p libephemeris-core --lib fast_arc_catalogue_orbit_reference -- --ignored
```

For the projection diagnostics select `LIBEPHEMERIS_FAST_ARC_GRID=1`,
then repeat with `LIBEPHEMERIS_FAST_ARC_HOLDOUT=1`
instead and add `--holdout` to both projection commands for the second site.
Use fresh output paths in every pass. The force snapshot and its checker
apply **only to the two regression epochs in the first grid**. Do not compare
the shifted holdout against those force epochs.

```sh
export LIBEPHEMERIS_FAST_ARC_REFERENCE="$R/ivp.json"
export LIBEPHEMERIS_FAST_ARC_PROJECTION="$R/inputs.json"
export LIBEPHEMERIS_FAST_ARC_FORCE_OUTPUT="$R/forces.json"
cargo test --locked --release --all-features -p libephemeris-core fast_arc_relative_ivp_reference -- --ignored
cargo test --locked --release --all-features -p libephemeris-core capture_fast_arc_projection_inputs -- --ignored
cargo test --locked --release --all-features -p libephemeris-core fast_arc_force_snapshot -- --ignored
python tools/bench/check_fast_arc_forces.py "$R/forces.json"
python tools/bench/check_fast_arc_projection.py --ivp "$R/ivp.json" --capture "$R/inputs.json" \
  --kernel "$D/de440.bsp" --output "$R/independent.json"
python tools/bench/qualify_fast_arc.py --wheel "$WHEEL" --projection "$R/independent.json" --data "$D"
python tools/bench/check_fast_arc_frames.py --data "$D"
python tools/bench/check_fast_arc_frames.py --data "$D" --truepos
python tools/bench/check_pallas_projection.py --data "$D"
```

Repeat the capture and projection with `LIBEPHEMERIS_FAST_ARC_NOGDEFL=1`
and `--nogdefl` on `check_fast_arc_projection.py` for each site. The qualifier
reads the deflection choice from the projection. Reuse the same site's IVP,
not its previous projection. Run the separate frame and Pallas checks once.

Require all eight IVP/fit/grid combinations at every epoch, both frames,
identical position words with and without speed, ASSIST trace, flags,
angular spread ≤0.00025 and residual ≤0.001 arcsec/day and radial residual
<0.01 km/day. Keep the Pallas floor transition and same-branch conjunction
separate. A discontinuity has no two-sided derivative: use only the retained
branch at its edge and do not manufacture a station from a policy jump.

## Planetary states: separate the orbit target from the file format

`planetary_states.py` measures six-component geometric geocentric ICRS states
for Sun, Moon, Mercury through Pluto. It uses DE440s and the base-tier optional
planet-center image (existing pins and source URLs in `common.py` and
`wheel_check.py`); see the [NAIF SPK format](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/req/spk.html).
No SPK is redistributed by this check. Use the same independent Python packages
as above. Start a fresh interpreter for each of the four combinations:

```sh
for mode in skyfield leb; do
  python tools/bench/planetary_states.py --mode "$mode" --data "$D" > "$mode-present.json"
  python tools/bench/planetary_states.py --mode "$mode" --data "$D" --without-center-file > "$mode-absent.json"
  python tools/bench/center_availability.py "$mode-present.json" "$mode-absent.json"
done
```

The reference always retains the optional center image, even when it is hidden
from the runtime. On the same 10,000 TT epochs per body, the Type 2 reference
differentiates the fitted positions; Type 3 evaluates the separate velocity
coefficients and converts km/s to km/day. The Cartesian velocities include
`dTDB/dTT`. Reference coordinates are relative to target 399 (Earth's center),
not target 3. Mars is target 4, not 499, in this inventory. For Jupiter to
Pluto, the report explicitly compares *both* the system barycenter and the
planet center where the latter has coverage; it does not select whichever
residual is smaller. Outside that coverage there is no center reference.

`center_availability.py` checks the effect of image availability: exact public
state digests must match for the forced-LEB configuration and for every direct
group outside offset coverage. Within coverage, the direct outer-planet group
digest must change. This proves an effect on those groups, not that every
individual offset is correct. The numerical report retains tail errors,
worst epochs and signed component means separately. These comparisons do not
set a new accuracy threshold, test apparent positions, or establish absolute
observational accuracy.
