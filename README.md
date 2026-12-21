# LibEphemeris

<p>
  <a href="https://pypi.org/project/libephemeris/"><img src="https://img.shields.io/pypi/v/libephemeris.svg" alt="PyPI version"></a>
  <a href="https://pypi.org/project/libephemeris/"><img src="https://img.shields.io/pypi/pyversions/libephemeris.svg" alt="Python versions"></a>
  <a href="https://pepy.tech/project/libephemeris"><img src="https://static.pepy.tech/badge/libephemeris/month" alt="Monthly downloads"></a>
  <a href="https://pepy.tech/project/libephemeris"><img src="https://static.pepy.tech/personalized-badge/libephemeris?period=total&units=INTERNATIONAL_SYSTEM&left_color=GREY&right_color=BLUE&left_text=downloads/total" alt="Total downloads"></a>
  <a href="https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/COPYING"><img src="https://img.shields.io/badge/License-AGPL--3.0-blue.svg" alt="License: AGPL-3.0"></a>
</p>

**Astronomical and astrological ephemerides for Python and Rust.**

LibEphemeris calculates planetary positions and speeds, lunar nodes, astrological
houses and chart angles offline. The Python wheel includes a high-precision
ephemeris for modern charts and a compact approximation to NASA/JPL DE441
for dates far outside that window.
You don't need to install a multi-gigabyte kernel to calculate a historical
planetary position.

**Python 5.0.0 · Rust core 2.0.0** · [Migration from v4](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/MIGRATION.md) · [Documentation](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/README.md) · [License](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/COPYING)

## First calculation

Install with Python 3.12 or newer. The command installs the latest published
wheel; for an unreleased checkout, [build from source](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/installation.md#build-from-source).

```sh
python -m pip install libephemeris
```

Where was the Moon at noon UTC on 8 April 2024?

```python
import libephemeris as ephe

ephe.set_network_policy("sealed")
jd_tt, jd_ut1 = ephe.utc_to_jd(2024, 4, 8, 12, 0, 0.0)
moon, flags = ephe.calc_ut(jd_ut1, ephe.MOON, ephe.FLG_SPEED)
print(f"Moon: {moon[0]:.4f}°; speed: {moon[3]:+.4f}°/day")
```

`calc_ut` takes UT1; `calc` takes TT. By default the six values are apparent
geocentric longitude, latitude, distance and their daily rates. Angles are in
degrees and distance is in AU. A negative longitude rate indicates retrograde
motion. The second return value records the flags used.

For the same instant in Rome, pass latitude first, then east-positive
longitude. `b"P"` selects Placidus houses.

```python
cusps, angles = ephe.houses(jd_ut1, 41.9028, 12.4964, b"P")
print(f"Ascendant: {angles[0]:.4f}°; Midheaven: {angles[1]:.4f}°")
```

[Build the full chart](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/offline-chart.md) with zodiac signs, Mercury's motion and a separate Lahiri sidereal context.

## Choose the data behind a position

The default `auto` mode prefers local precision data. For planetary `calc`
and `calc_ut`, an ordinary coverage miss can move the **whole calculation**
to the next source. It does not silently request a Horizons vector. Use
`ephe.set_calc_mode("analytical")` to keep one model across all dates, or
force a precision source if a missing file should stop the calculation.

| Mode | What supplies planetary positions | When to use it |
| --- | --- | --- |
| `auto` | LEB → local JPL → embedded harmonics | Charts that must work without extra downloads |
| `leb` | Local LEB coefficients | Fast repeated work within a known inventory |
| `jpl` | Native Rust SPK reader | Direct evaluation of a selected JPL kernel |
| `analytical` | Embedded DE441-H1 series | Small offline installations and long time spans |
| `horizons` | Explicit JPL Horizons service | Supported remote queries when network policy permits |

`skyfield` is still accepted as an alias for `jpl`. No Python Skyfield
installation is required. Set `sealed` to prohibit network access across the
library, including optional resources outside this planetary route.

## Coverage and precision

| Dates (approximate) | Included in the wheel | Optional precision data |
| --- | --- | --- |
| 1850–2150 | Base LEB2 and DE441-H1 | DE440s and companion files |
| 1550–2650 | DE441-H1 throughout, base LEB2 where covered | Medium LEB2 or DE440 |
| −13200 to +17191 | DE441-H1 throughout the extended core interval | Extended LEB2 or DE441 |

The extended interval is **JD TT −3100015.5 through 8000016.5**, not every
day of the boundary years. The harmonic provider supplies Sun, Moon, Earth
and Mercury through Pluto. Mars through Pluto use **system barycentres**,
not separate planet-centre kernels. Geometric lunar points can use the
harmonic Moon and Earth. Interpolated apsides have their own validity limits.
These dates are not a promise of asteroid, satellite or event coverage.

**The harmonic model is an approximation, not a smaller lossless JPL file.**
Use an identified LEB image or direct JPL kernel for precision work. Record
the actual provider, epoch, centre, frame and clock settings when comparing
results. Historical Earth rotation and orbit uncertainties are distinct from
numerical error relative to a chosen solution.

[Data setup](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/data.md) · [Scientific sources](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/sources.md) · [Limitations](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/limitations.md)

## Memory and deployment

The Rust engine reads the embedded harmonic tables in place. It doesn't
expand the entire model into a heap allocation for each chart or context.
Automatic discovery uses indexed access for installed LEB files; keep them
immutable while open. Use `EphemerisContext` for separate observers and
sidereal settings, and configure shared resources before starting workers.

Rust users can enable `analytical` independently of `bundled-data` in
`libephemeris-core`. The first includes the harmonic model; the second
includes the modern base image. Neither requires Python.

## Explore the library

- [Python conventions](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/python.md) and [Rust API](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/rust.md): flags, frames, contexts and time scales.
- [English manual](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/beginners-manual/en/README.md) · [Manuale italiano](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/beginners-manual/it/README.md): houses, nodes, sidereal zodiacs, fixed stars, eclipses and local sky events.
- [Cookbook](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/beginners-manual/en/15-cookbook.md) · [CLI](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/cli.md) · [Benchmarks](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/tools/bench/README.md) · [Changelog](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/CHANGELOG.md).

## Ecosystem and hosted API

[Kerykeion](https://github.com/g-battaglia/kerykeion) builds charts, aspects,
reports and SVGs on LibEphemeris. [Astrologer Studio](https://www.astrologerstudio.com/)
is professional astrology software built on the same engine.

For commercial, SaaS, mobile or closed-source applications that prefer a
hosted service, [Astrologer API](https://www.kerykeion.net/astrologer-api)
provides calculations over HTTP. [Subscribe](https://www.kerykeion.net/astrologer-api/subscribe)
· [Service licensing](https://kerykeion.net/astrologer-api/licensing)
· [Coding-agent skill](https://github.com/g-battaglia/Astrologer-API/tree/v5/skills/astrologer-api).

## License

LibEphemeris is distributed under the [AGPL-3.0](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/COPYING).
See [third-party notices](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/THIRD_PARTY_NOTICES.md),
[manual licensing](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/beginners-manual/README.md#provenance-and-license),
[contributing](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/CONTRIBUTING.md) and the
[CLA](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/CLA.md).
For private licensing, contact [Giacomo Battaglia](mailto:kerykeion.astrology@gmail.com).
