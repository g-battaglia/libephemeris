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
for the complementary apparent-time correction use `--require-complement`.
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

The original experiment shortened the stencil on both routes, with maximum
station residuals of 1.546 seconds (stored) and 0.0292 seconds (direct).
Those stored results belong to a rejected experimental implementation, not
this release candidate. The native-only correction retains the established stored sampling interval.
The integrated 4.2.0 candidate measured 1,609 reversals on each of the two
finest meshes in both routes. At the three-hour mesh the stored route found
1,607 and the direct route found 1,609; the six-hour mesh found 1,585 in both.
Maximum station residuals were 696.365 seconds (stored) and 0.029129 seconds
(direct), with p95 values of 144.539 and 0.006277 seconds respectively
(rounded upwards). The direct improvement does not qualify the original stored rates.
The separate, explicitly selected C¹ true-node overlay in the mean ecliptic
uses a single differentiable curve; see [local LEB groups](../../docs/local-leb-groups.md).
Report counts from the actual installed wheel rather than assuming
the same count for every sampling grid or route. This counts
*bracketed* sign changes, not all mathematical extrema, and does not replace
the independent test of the instantaneous rate.

## Apparent rotation in downstream calls

For the 32 affected geometric probes of the base smoke corpus, run the two
commands below on the **same host and Python build**, with separate environments
for the published and candidate wheels. The control file must not already exist.
Generate it locally; a receipt from an unverified source is not evidence.

```sh
"$PUBLISHED_PYTHON" tools/bench/check_apparent_rotation.py --data "$D" \
  --wheel "$PUBLISHED_WHEEL" --write-control rotation.json
"$CANDIDATE_PYTHON" tools/bench/check_apparent_rotation.py --data "$D" \
  --wheel "$CANDIDATE_WHEEL" --check-control rotation.json
```

The published archive digest must match the pinned PyPI 4.0.0 artifact and the
installed extension must match the supplied wheel. The control uses PyERFA
2.0.1.5 `eect00` at TT. House rates sample the moving meridian at each coarse
and fine UT1 stencil epoch. For a shadow-center location the correction moves
the observer before re-evaluating the disk geometry; at a fixed observer only
the horizontal direction is rotated. Rise/set uses the correction at the event
rather than the search start. The unchanged orbital solution, event solvers and
refraction remain those of the published runtime: this explains frame-induced
differences, **not absolute eclipse accuracy**.

Unpredicted field changes, warnings, changed types and a nonfinite result
fail the replay. Other than roundoff in angular projection and finite-difference
rates, predicted changes must reproduce the result (including the represented
event JD). A successful replay is **additional evidence**, not permission to
ignore a difference elsewhere in the bitwise corpus, turn off the strict gate,
or extrapolate to other frame or visibility conditions.

For an existing `full` pair of local captures, the optional full-corpus replay
uses the published interpreter and pinned staged inputs:

```sh
"$PUBLISHED_PYTHON" tools/bench/check_rotation_capture.py --data "$D" \
  --wheel "$PUBLISHED_WHEEL" --candidate-wheel "$CANDIDATE_WHEEL" \
  --baseline baseline.jsonl.gz --candidate candidate.jsonl.gz
```

Both archives are mandatory. The candidate archive digest must match the
capture header; this does not execute the candidate anew. The receipt records
`compared_rows`, `baseline_reexecuted_rows` (distinct captured requests invoked
on the installed published wheel), `baseline_reexecuted_by_api` and
`candidate_reexecuted_rows` (zero here). Additional oracle evaluations are not
counted as reexecuted corpus rows. A fresh candidate capture or the separate
changed-route replay is needed to demonstrate actual candidate execution.

This checks all aligned request indices, metadata and trailers; it predicts
all successful rotation-sensitive corpus calls, even when the captured words
are equal. Native Sun upper/lower transit probes retain exact identity: their
split-clock GAST already includes the complementary terms. Failures are
reported and return a nonzero status. This replay accepts `smoke`, `leb-medium`, `full`, `auto-edge` and `leb-extended-indexed` without
IERS and requires matching acquisition policies. For the stored-only smoke
profile against the pinned published 4.0.0 wheel, `wheel_check.py` retains the
strict `comparison.json` and `rotation-qualification.json`. The combined
`stored-frame-qualification.json` uses the additional `--stored-node-frames`
check: the published stored node's unframed tangent is projected by independent
ERFA long-term poles with the selected nutation derivative, and compared with
each changed rate. Position words, flags, range derivative and outcome metadata
must remain invariant. This does not qualify the legacy angular curve as an
osculating orbit. The gate is tied to the authenticated baseline and request
scope, not the candidate version; other differences or profiles are not
automatically accepted. It regenerates every request
from the authenticated inventory and canonical seed, rather than relying on
matching captures or counts alone. Exact comparisons preserve encoded types
(including booleans versus integers). It is not a replacement for
bitdiff or a general acceptance rule for arbitrary event inputs.

### Combined full data-v4 differential replay

The following is an additional investigation of the particular combined
4.2.0 full capture, not a general release waiver. Preserve both compressed
captures, the strict comparison and the rotation report (which deliberately
fails on the non-rotation changes). Use the same authenticated inventory,
canonical seed, host and interpreter build for the published 4.0.0 and
candidate captures and the previous integrated control wheel. Place the
captures and rotation report in `$R/final-full`, with receipts in `$R`.

```sh
B=tools/bench
"$PUBLISHED_PYTHON" "$B/check_rotation_capture.py" --stored-node-frames --native-node-rates \
  --data "$D" --wheel "$PUBLISHED_WHEEL" --candidate-wheel "$CANDIDATE_WHEEL" \
  --baseline "$R/final-full/baseline.jsonl.gz" --candidate "$R/final-full/candidate.jsonl.gz" \
  > "$R/final-full/all-node-qualification.json"
# The preceding narrower replay exits 1 for ASSIST rows, which require the
# separate position/rate oracles below. Other failures remain disqualifying.
python "$B/extract_full_changed_rows.py" "$R/final-full"
# In each role's separate, installed wheel environment:
"$PUBLISHED_PYTHON" "$B/replay_changed_routes.py" --bench "$B" --data "$D" \
  --capture "$R/final-full" --wheel "$PUBLISHED_WHEEL" --role baseline > "$R/routes-baseline.json"
"$PREVIOUS_PYTHON" "$B/replay_changed_routes.py" --bench "$B" --data "$D" \
  --capture "$R/final-full" --wheel "$PREVIOUS_WHEEL" --role previous > "$R/routes-previous.json"
"$CANDIDATE_PYTHON" "$B/replay_changed_routes.py" --bench "$B" --data "$D" \
  --capture "$R/final-full" --wheel "$CANDIDATE_WHEEL" --role candidate > "$R/routes-candidate.json"
"$PREVIOUS_PYTHON" "$B/replay_rate_oracle.py" --bench "$B" --data "$D" \
  --capture "$R/final-full" --kind assist > "$R/rates-assist-full.json"
# NOGDEFL now retains the Earth-surface term. Obtain the unbent
# topocentric anchors using an explicitly installed pre-change control wheel
# (same numerical trajectory and observer model, no Earth term under NOGDEFL).
"$UNBENT_PYTHON" "$B/replay_assist_position_oracle.py" --bench "$B" --data "$D" \
  --capture "$R/final-full" --wheel "$UNBENT_WHEEL" --write-unbent-control "$R/unbent.json"
"$CANDIDATE_PYTHON" "$B/replay_assist_position_oracle.py" --bench "$B" --data "$D" \
  --capture "$R/final-full" --wheel "$CANDIDATE_WHEEL" --unbent-control "$R/unbent.json" \
  > "$R/assist-position-full.json"
python "$B/qualify_full_receipts.py" "$R" --output "$R/full-attribution-qualified.json"
```

This exact-corpus gate matches the encoded requests, returned words,
flags, warnings and traced providers. The native node check reconstructs
both the geometric stencil change and the varying-frame tangent through
independent pole rotations. It does not qualify the absolute orbital model.
The ASSIST position oracle
shares the unbent finite-light-time ray and independently evaluates the
corrections; it does not measure absolute orbit uncertainty. The additional
rate oracle uses multiple fourth-order no-speed grids. Inputs and output
receipts remain local; the strict bitwise report is not replaced. For an
unchanged ASSIST result, `--assist-evidence` may point to a prior set of
numerical receipts. The aggregator requires the exact request, full returned
words, provider trace and authenticated force inputs to match. Run without
Python's `-O`; the diagnostic scripts reject optimized execution.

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
# Run these two checks only for groups containing --node.
python tools/bench/check_local_node_changed_epochs.py --receipt "$OUT/qualification.json" \
  --primary "$NEW_PRIMARY" --data "$D" --tier "$TIER" --wheel "$CANDIDATE_WHEEL"
python tools/bench/check_local_group_rates.py --receipt "$OUT/qualification.json" \
  --primary "$NEW_PRIMARY" --tier "$TIER"
```

For the belt-only group use `--belt` instead of `--node` and omit the two
node checks; for the combined group use both switches. Use a fresh output
directory for each group/tier/reader/run, because captures refuse overwrite.
The comparator verifies the exact control/candidate primary names, complete
reviewed inventory, pinned sizes and per-body TT domains, and the actual
selected body-owner receipts at J2000. Comparing data-v4 with itself is not
an expanded-group qualification. Older captures without owner receipts must
be regenerated. The comparator records every changed result and
checks that unrelated requests, flags, warnings, and the entire serving trace
map are preserved. The only admitted provider transitions are the requested
belt body's `Keplerian` to `LEB`, or the requested true node's `Skyfield` to
`LEB` in Auto, with successful outcomes on both sides. All other provider
changes (including auxiliary trace key additions/removals) require a separate
explicit policy and cannot pass this comparator implicitly.
The numbered Ceres alias must match its named-body request in
both captures. The node reference and rate-consistency tools have distinct
scientific contracts; neither is an absolute apparent-place reference.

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
