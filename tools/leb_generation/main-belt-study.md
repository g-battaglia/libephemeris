# Four main-belt trajectories, years 1 through 3000

The four-body generation step builds a standalone LEB2 image for Ceres,
Pallas, Juno and Vesta. Do not rename that intermediate to a standard
companion filename. The separate companion assembly preserves the original
Chiron channel and is admitted only as part of an explicit authenticated
[local group](../../docs/local-leb-groups.md). Neither step publishes assets,
overwrites data-v4, or changes automatic discovery.

## Inputs and provenance

Use the JPL [SB441 perturber solution](https://ssd.jpl.nasa.gov/ftp/eph/small_bodies/asteroids_de441/)
with the corresponding [DE441 planetary solution](https://ssd.jpl.nasa.gov/doc/Park.2021.AJ.DE440.pdf).
The heliocentric trajectories are read from the N16 subset, not reintegrated
as a closed sixteen-body system. The Sun's barycentric state comes from DE441.
The two SHA-256 identities are recorded in the existing data-v4 manifest and
checked by the independent reader below. These are models; an accurately
fit polynomial does not establish historical astrometric accuracy. No orbit
coefficients or third-party files are included here. See the [SSD data-use
notes](https://ssd.jpl.nasa.gov/faq.html) before distributing derived data.

## Reproduction (offline after provisioning)

Use the standalone producer environment documented in `README.md`
(native library 4.0.0b1, Python 3.12, NumPy 2.5.5, zstandard 0.25.0).
`D` points to the local input directory. Use a new output directory.

```sh
libephemeris-generate-leb2 generate --tier extended --kernel "$D/de441.bsp" \
  --data-dir "$D" --start-jd 1721424.5 --end-jd 2817154.5 \
  --bodies CERES PALLAS JUNO VESTA \
  --spk 17 "$D/assist/sb441-n16.bsp" 2000001 \
  --spk 18 "$D/assist/sb441-n16.bsp" 2000002 \
  --spk 19 "$D/assist/sb441-n16.bsp" 2000003 \
  --spk 20 "$D/assist/sb441-n16.bsp" 2000004 \
  --skip-aux --verify-samples 10000 --workers 2 -o main-belt.leb2
```

In a **separate** reader environment (4.1.0, PyERFA 2.0.1.5, jplephem 2.24,
NumPy 2.5.5) from the repository root:

```sh
python tools/bench/check_main_belt.py --kernel "$D/de441.bsp" \
  --asteroids "$D/assist/sb441-n16.bsp" --image main-belt.leb2
```

The producer checked 4,930,812 off-grid positions and as many Cartesian
rates. The independent evaluator checks the final reader's barycentric ICRS
AU and AU per TT day against separate SPK polynomial evaluation, including
the TT-to-TDB velocity scale. It samples 10,010 epochs per body (seed 89171,
boundaries and joins). Maximum relative vector errors in the measured image:

| Body | Position | Rate |
|---|---:|---:|
| Ceres | 1.44e-12 | 3.66e-10 |
| Pallas | 2.25e-12 | 3.69e-10 |
| Juno | 2.24e-12 | 3.61e-10 |
| Vesta | 1.77e-12 | 3.57e-10 |

These are rounded upper values on this sample, not global bounds. The
verifier enforces the existing raw-format criteria (1e-8 and 1e-6). It
prints the image digest and measured results. Apparent-coordinate and
standard companion admission are separate release gates.

### Exhaustive stored-grid seam check

`tools/bench/main_belt_seams.py` checks the *stored* TT grid rather than just
kernel descriptor seams or random off-grid samples. Run in the reader
environment on the assembled companion:

```sh
python tools/bench/main_belt_seams.py --kernel "$D/de441.bsp" \
  --asteroids "$D/assist/sb441-n16.bsp" --image scratch/extended_asteroids.leb2 \
  --image-sha256 895756198dfeb889960f9a94b0e0813e8eae578e1c59c1dfab0b6fdd085debce
```

Each channel has 136,966 internal joins. Check each join and its immediate
binary64 TT neighbors, both endpoints and their inside neighbors. The raw
reader must reject the first representable date outside each endpoint with a
range error. In 410,902 in-range evaluations per body (1,643,608 total), the
largest relative position and rate errors were below 2.36e-12 and 1.07e-9
respectively. The original source-relative gates remain 1e-8 and 1e-6. This
does not certify a light-time or event stencil that extends past an endpoint.

## Orbit-solution spread, distinct from interpolation error

The four perturber trajectories were also compared to individually selected
small-body solutions from [NASA/JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html),
retrieved 2026-12-09. Both sides use heliocentric geometric ICRF vectors at the
same 18 specified TDB epochs (approximately 1612–2461). No Earth rotation,
light time, topocentric observer, or LEB interpolation enters this comparison.
The Horizons headers identify DE441 and SB441-N16 perturbers: these are
*different target fits*, not wholly independent dynamical models or observations.

| Body | Horizons solution | Position difference at J2000 (km) | Largest sampled position difference (km) | Largest sampled speed-vector difference (m/s) |
|---|---|---:|---:|---:|
| Ceres | JPL#48 | 8.03 | 4,186 | 0.1910 |
| Pallas | JPL#74 | 30.20 | 771 | 0.0438 |
| Juno | JPL#144 | 59.22 | 1,557 | 0.0644 |
| Vesta | JPL#36 | 7.42 | 1,976 | 0.1120 |

Velocity differences in the table are expressed in m/s (the JSON report's
`velocity_km_s` values multiplied by 1,000). The original public Horizons
responses, request URLs and SHA-256 checksums are archived in
`tools/bench/fixtures/horizons-main-belt/` (retrieved 2026-12-09).

These are Euclidean distances between solutions, **not** uncertainties,
confidence intervals, upper bounds between samples, or instructions to pick
the trajectory with the smaller residual. The numerical fit of the four LEB
channels cannot be interpreted as physical accuracy in years 1–3000.

Print the four exact request URLs with `python tools/bench/main_belt_orbit_spread.py --urls`.
If provisioning the source manually, cache the JSON responses as `1.json`
through `4.json`; follow the [SSD fair-use policy](https://ssd-api.jpl.nasa.gov/doc/index.php).
In the reader environment above, run offline:

```sh
python tools/bench/main_belt_orbit_spread.py --responses tools/bench/fixtures/horizons-main-belt \
  --asteroids "$D/assist/sb441-n16.bsp"
```

The checker pins the actual API response version, orbit numbers, frame, units,
epochs, kernel and vector-table hashes. A new Horizons solution will stop it,
not rewrite the baseline. A response timestamp alone can change the raw JSON
hash without changing the table. The output reports both hashes and every
sample difference. The [SSD FAQ](https://ssd.jpl.nasa.gov/faq.html) describes
the site's data as public domain and requests attribution without implying
endorsement. This is a derived comparison, not a release of the source data.

## Staging the complete five-body image

After the independent four-body check passes, use its reported SHA explicitly.
Run from the checkout in the producer environment. The recipe decodes the
**released** Chiron coefficients, preserves their grid, and uses the existing
lossless writer. It refuses to overwrite an existing destination.

```sh
python -m tools.leb_generation.main_belt_companion \
  --released "$D/leb/extended_asteroids.leb2" --qualified-four main-belt.leb2 \
  --qualified-sha256 "$QUALIFIED_SHA" --output scratch/extended_asteroids.leb2
```

Repeat the independent reader check with `--released-chiron
"$D/leb/extended_asteroids.leb2"`. Pass either the standalone assembled
image or the staged group's actual `*_asteroids.leb2` path as `--image`.
For a recognized belt-group filename, the raw position and seam verifiers
check the pinned companion size and digest on a private copy and open only
that copy as a standalone image. They do not rename the source or test group
admission. This checks the same
40,040 main-belt states and all six raw components of 10,002 Chiron states,
including both domain endpoints, **bit for bit** against data-v4. The assembly
retains the released global header domain, not a claim that every body covers
it. Component coverage remains per body.

**Do not install this image next to a reviewed data-v4 core.** In an isolated
serving test, copying the unregistered image next to that core did not
reproduce the released in-range Chiron result through `calc`, even though the
raw Chiron channel was identical. A successful status/finite vector is not
proof that the intended channel served a request. Distribution needs a distinct
reviewed inventory, explicit routing evidence, and regression testing of the
complete bundle. Do not bypass identity checks or overwrite the old manifest.

### Rehearsing a cold rollback (not a release)

`tools/bench/main_belt_inventory.py` stages fresh copies of the four extended
files in an isolated root for each process, authenticates the bytes and requires
each active inventory entry to be reviewed and point at that exact staged path.
For covered minor bodies it checks the actual serving file and bounds, traces
the geometric barycentric ICRS calculation and compares its position words
with an explicitly opened raw companion. It does not declare equal raw and
public speed algorithms. Dates outside a stored interval must not name a
serving file, even when some other calculation model can return a result.

Use two separate installations: the unchanged wheel and an **unpublished test
build** that admits exactly the candidate companion digest. The experiment
changed the companion digest and size in the temporary runtime admission table;
this is not a new distribution manifest or a change to this branch's runtime.
Do not treat a stock wheel paired with the candidate image as valid. Given those
installations and their corresponding wheel archives:

```sh
probe=tools/bench/main_belt_inventory.py
"$OLD_PYTHON" "$probe" --wheel "$OLD_WHEEL" --data "$D" > before.json
"$STAGED_PYTHON" "$probe" --wheel "$STAGED_WHEEL" --data "$D" \
  --candidate-companion scratch/extended_asteroids.leb2 > during.json
"$OLD_PYTHON" "$probe" --wheel "$OLD_WHEEL" --data "$D" > restored.json
python "$probe" --compare before.json during.json restored.json
```

On macOS arm64, 284 distinct TT epochs included the endpoints of both domains.
All 1,310 old and 1,398 candidate covered minor-body positions matched their
raw channel **bit for bit**. Each new main-belt channel covered 22 more sample
epochs; Sun, Moon, true-node and in-range Chiron six-component controls were
unchanged. Both mixed wheel/image combinations failed inventory preflight. The
old-wheel/old-image receipt after restart matched the original byte for byte.
This verifies a cold rollback of both components on this platform; it does not
certify hot reload, other platforms, automatic distribution, or a data release.
