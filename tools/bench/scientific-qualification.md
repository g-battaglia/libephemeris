# Independent, offline qualification

`scientific_check.py` compares an installed Python wheel with a reference
computed outside its runtime. It does not import the application, regenerate
release fixtures, download files or configure an observer on a network.

Use a new CPython 3.12 environment per wheel with NumPy 2.5.5, jplephem 2.24
and PyERFA 2.0.1.5 (the `qualification` dependency group also includes mpmath
for the high-precision GMST reference). Keep the standalone LEB generator
and its tests in their explicitly pinned 4.0.0b1 runtime environment; installing
that generator's runtime dependency over the candidate invalidates a wheel
qualification. Provision the named DE440s and data-v4 base core in the
standard local data directory. The CLI stages just these two inputs in a
temporary directory, verifies the staged hashes, and discards inherited engine
configuration before importing the candidate. It explicitly selects the
kernel or checks the active reader and the node channel. Run in a new process:

```sh
python tools/bench/scientific_check.py --data "$D" --mode leb > leb.json
python tools/bench/scientific_check.py --data "$D" --mode skyfield > native.json
```

The default is **measurement**, not a pass/fail for the accuracy of a release.
For the improved native lunar-node speed use `--mode skyfield --require-improved-node`;
`--mode leb` deliberately selects immutable data-v4 and rejects that gate.
For the complementary apparent-time correction use `--require-complement`.
Either gate requires at least 10,000 epochs and exits nonzero when its bounds
fail. Every sampled node is queried with and without speed: the central
components must match bit for bit, all six components must be finite, and
the flags must agree with the requested geometric frame. A result from the default
mode must not be reported as a successful gate. Use the same seed across
builds, and reserve additional seeds and entire record intervals for holdout.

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

Define tolerances before evaluating the candidate. A changed input hash, a
nonfinite value, or a failed criterion must not be silently ignored. This
modern two-observable test complements rather than replaces complete
provider, contract, boundary, minor-body, memory and event suites.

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
