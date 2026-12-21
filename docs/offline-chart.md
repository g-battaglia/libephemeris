# An offline chart for Rome

This example pins the bundled base route for 8 April 2024 at 12:00 UTC.
Before starting a fresh process, unset `LIBEPHEMERIS_LEB` (including in
`.env`), remove any configured `leb_file` and point `LIBEPHEMERIS_DATA_DIR`
at an empty directory. An explicit selection takes precedence over discovery.
A separate context allows the sidereal comparison without changing the
module's tropical chart. Mercury's negative longitude rate means retrograde
motion in this frame, not a reversal of its heliocentric orbit.

```python
import libephemeris as ephe

ephe.set_calc_mode("leb")
ephe.set_precision_tier("base")
ephe.set_network_policy("sealed")
ephe.set_iers_delta_t_enabled(False)
ephe.set_auto_spk_download(False)

# utc_to_jd returns TT first, UT1 second. calc_ut and houses need UT1.
jd_tt, jd_ut1 = ephe.utc_to_jd(2024, 4, 8, 12, 0, 0.0)
signs = (
    "Aries", "Taurus", "Gemini", "Cancer", "Leo", "Virgo",
    "Libra", "Scorpio", "Sagittarius", "Capricorn", "Aquarius", "Pisces",
)
positions = {}
for body, name in ((ephe.SUN, "Sun"), (ephe.MOON, "Moon"), (ephe.MERCURY, "Mercury")):
    values, returned_flags = ephe.calc_ut(jd_ut1, body, ephe.FLG_SPEED)
    positions[name] = values
    longitude, speed = values[0], values[3]
    sign = signs[int(longitude // 30)]
    motion = "retrograde" if speed < 0 else "direct"
    print(f"{name}: {longitude % 30:.4f}° {sign}, {speed:+.4f}°/day ({motion})")

# Latitude first, east-positive longitude second. Index zero is house one.
cusps, angles = ephe.houses(jd_ut1, 41.9028, 12.4964, b"P")
print(f"Ascendant: {angles[0]:.4f}°; Midheaven: {angles[1]:.4f}°")

sidereal = ephe.EphemerisContext()
sidereal.set_sid_mode(ephe.SIDM_LAHIRI)
moon_sidereal, _ = sidereal.calc_ut(jd_ut1, ephe.MOON, ephe.FLG_SIDEREAL)
print(f"Moon, Lahiri sidereal longitude: {moon_sidereal[0]:.4f}°")
```

For a date outside the installed core, choose [a data route](data.md) before
creating contexts. Use `analytical` to compare dates on one harmonic model
without a provider change at the ends of the bundled image.
