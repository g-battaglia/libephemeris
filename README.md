# LibEphemeris

<p>
  <a href="https://pypi.org/project/libephemeris/"><img src="https://img.shields.io/pypi/v/libephemeris.svg" alt="PyPI version"></a>
  <a href="https://pypi.org/project/libephemeris/"><img src="https://img.shields.io/pypi/pyversions/libephemeris.svg" alt="Python versions"></a>
  <a href="https://pepy.tech/project/libephemeris"><img src="https://static.pepy.tech/badge/libephemeris/month" alt="Monthly downloads"></a>
  <a href="https://pepy.tech/project/libephemeris"><img src="https://static.pepy.tech/personalized-badge/libephemeris?period=total&units=INTERNATIONAL_SYSTEM&left_color=GREY&right_color=BLUE&left_text=downloads/total" alt="Total downloads"></a>
  <a href="https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/COPYING"><img src="https://img.shields.io/badge/License-AGPL--3.0-blue.svg" alt="License: AGPL-3.0"></a>
</p>

**High-precision astronomical and astrological ephemerides for Python and Rust.**

LibEphemeris calculates the positions and velocities of the Sun, Moon and
planets offline. Its native Rust engine supports **NASA JPL DE440 and DE441**
and computes both geometric and apparent positions.

Find the Moon’s ecliptic longitude, track a planet’s motion in right ascension
and declination, or calculate sunrise and sunset for a specific location.

[Python quick start](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/installation.md#first-python-calculation) · [Rust API](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/rust.md#first-calculation) · [Documentation](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/README.md) · [Migrating to Python 5.0 / Rust 2.0](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/MIGRATION.md)

## Calculate planetary positions in Python

Install with Python 3.12 or newer:

```sh
python -m pip install libephemeris
```

**How close were the Sun and Moon in longitude during the April 8, 2024 solar eclipse?**
At 18:00 UTC, their apparent geocentric longitudes differed by about **0.203°**.
Here’s how to calculate that difference offline:

```python
import libephemeris as ephe

jd_tt, jd_ut1 = ephe.utc_to_jd(2024, 4, 8, 18, 0, 0.0)
sun, _ = ephe.calc_ut(jd_ut1, ephe.SUN, ephe.FLG_SPEED)
moon, flags = ephe.calc_ut(jd_ut1, ephe.MOON, ephe.FLG_SPEED)

# Take the shorter arc, even when the longitudes straddle 0°.
gap = abs((moon[0] - sun[0] + 180) % 360 - 180)
print(f"Sun: {sun[0]:.4f}°   Moon: {moon[0]:.4f}°   Difference: {gap:.4f}°")
```

```text
Sun: 19.3862°   Moon: 19.1832°   Difference: 0.2030°
```

This is the difference in apparent ecliptic longitude. To find the angular
separation on the sky, you also need the ecliptic latitudes.

`calc_ut` takes UT1; `calc` takes Terrestrial Time (TT). Both return a
six-component vector and the flags used. With `FLG_SPEED`, `moon[:3]` gives
longitude (°), latitude (°) and distance (AU); `moon[3:]` gives their daily
rates of change.

### From UT1 and geographic coordinates to local angles

At the same instant, the Ascendant and Midheaven depend on the observer’s
location. For Rome, pass latitude first, then east-positive longitude.
`b"P"` selects Placidus house cusps.

```python
cusps, angles = ephe.houses(jd_ut1, 41.9028, 12.4964, b"P")
print(f"Ascendant: {angles[0]:.4f}°   Midheaven: {angles[1]:.4f}°")
```

[Compare tropical and Lahiri sidereal longitudes](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/offline-chart.md)
using separate calculation contexts.

## Astronomy and astrology guides

- [Python API](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/python.md) · [Rust API](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/rust.md) · [Scientific references](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/sources.md) · [Precision and coverage](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/data.md#validation-against-jpl-ephemerides) · [Benchmarks](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/tools/bench/README.md)
- [English manual](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/beginners-manual/en/README.md) · [Manuale italiano](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/beginners-manual/it/README.md) — houses, lunar nodes, fixed stars, eclipses and local sky events.
- [Python cookbook](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/beginners-manual/en/15-cookbook.md) · [Command-line tools](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/docs/cli.md) · [Changelog](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/CHANGELOG.md)

## How Kerykeion uses LibEphemeris

Use **LibEphemeris** when you need numerical ephemeris data: coordinates,
velocities, lunar nodes, house cusps or event times.

Use **[Kerykeion](https://github.com/g-battaglia/kerykeion)** to turn those
calculations into natal charts, aspects, synastry, reports and SVGs.
Kerykeion uses LibEphemeris as its default ephemeris engine.
[Astrologer Studio](https://www.astrologerstudio.com/) is professional
astrology software built on the same engine.

Prefer an HTTP API for a mobile app, SaaS product or closed-source application?
[Astrologer API](https://www.kerykeion.net/astrologer-api) provides hosted calculations.
[Subscribe](https://www.kerykeion.net/astrologer-api/subscribe) · [Service licensing](https://kerykeion.net/astrologer-api/licensing) · [Coding-agent skill](https://github.com/g-battaglia/Astrologer-API/tree/v5/skills/astrologer-api)

## License

LibEphemeris is distributed under the [AGPL-3.0](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/COPYING).
See [third-party notices](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/THIRD_PARTY_NOTICES.md),
[manual licensing](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/beginners-manual/README.md#provenance-and-license),
[contributing](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/CONTRIBUTING.md) and the
[CLA](https://github.com/g-battaglia/libephemeris/blob/python-v5.0.0/CLA.md).
For private licensing, contact [Giacomo Battaglia](mailto:kerykeion.astrology@gmail.com).
