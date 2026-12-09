# Independent, offline qualification

`scientific_check.py` compares an installed Python wheel with a reference
computed outside its runtime. It does not import the application, regenerate
release fixtures, download files or configure an observer on a network.

Use a new CPython 3.12 environment per wheel with NumPy 2.5.5, jplephem 2.24
and PyERFA 2.0.1.5. Provision the named DE440s and data-v4 base core in the
standard local data directory. The CLI stages just these two inputs in a
temporary directory, verifies the staged hashes, and discards inherited engine
configuration before importing the candidate. It explicitly selects the
kernel or checks the active reader and the node channel. Run in a new process:

```sh
python tools/bench/scientific_check.py --data "$D" --mode leb > leb.json
python tools/bench/scientific_check.py --data "$D" --mode skyfield > native.json
```

The default is **measurement**, not a pass/fail for the accuracy of a release.
For a change to the ordinary lunar-node speed use `--require-improved-node`;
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
