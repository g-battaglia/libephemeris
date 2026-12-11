"""Check the complete ASSIST J2000 frame tangent on the fast-arc holdout.

The equatorial state is a shared anchor for the fixed ecliptic rotation;
this is a frame consistency test, not a second independent orbit reference.
The sidereal branch preserves its historical operation order (ayanamsha
before precession); verify that final moving-frame derivative independently.
"""
from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path

import erfa
import numpy as np

from check_fast_arc_projection import derive, spherical
from check_pallas_projection import PINS
from scientific_check import digest


def obliquity(tt: float) -> float:
    year = 2000.0 + (tt - 2451545.0) / 365.25
    return math.acos(np.clip(np.dot(erfa.ltpecl(year), erfa.ltpequ(year)), -1.0, 1.0))


def sidereal_frame(state: np.ndarray, tt: float, offset: float) -> np.ndarray:
    epoch = tt + offset
    year = 2000.0 + (epoch - 2451545.0) / 365.25
    # Vondrak bias-free ecliptic-date to ecliptic-J2000 rotation.
    rotation = erfa.rx(
        obliquity(2451545.0),
        erfa.ltp(2000.0) @ erfa.ltp(year).T @ erfa.rx(-obliquity(epoch), np.eye(3)),
    )
    longitude, latitude = np.radians(state[:2] + state[3:5] * offset)
    vector = np.array([math.cos(latitude) * math.cos(longitude),
                       math.cos(latitude) * math.sin(longitude), math.sin(latitude)])
    return spherical(rotation @ vector * state[2])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--truepos", action="store_true", help="qualify the geometric rather than apparent ray")
    args = parser.parse_args()
    root = args.data.resolve(strict=True)
    for name, sha in PINS.items():
        if digest(root / name) != sha:
            raise ValueError(f"unexpected input identity: {name}")
    from common import clear_engine_environment
    clear_engine_environment()
    os.environ.update(LIBEPHEMERIS_DATA_DIR=str(root), ASSIST_DIR=str(root / "assist"),
                      LIBEPHEMERIS_CONFIG=str(root / "absent.toml"), LIBEPHEMERIS_ENV_FILE=str(root / "absent.env"))
    import libephemeris as eph

    eph.set_network_policy("sealed")
    eph.set_auto_spk_download(False)
    eph.set_calc_mode("skyfield")
    eph.set_precision_tier("medium")
    eph.set_iers_delta_t_enabled(False)
    eph.set_topo(151.2, -33.9, 42.0)
    rotation = erfa.rx(math.radians(84381.406 / 3600.0), np.eye(3))
    epochs = [2462240.0 + i / 80 for i in range(81)] + [2462240.45, 2462240.4534800546]
    rows = []
    def state(tt, flags):
        token = eph.start_tracing()
        try:
            x, returned = eph.calc(tt, eph.APOPHIS, flags)
            assert eph.get_trace_results().get(eph.APOPHIS) == "ASSIST"
            assert returned & flags == flags and np.isfinite(x).all()
            assert eph.calc(tt, eph.APOPHIS, flags & ~eph.FLG_SPEED)[0][:3] == x[:3]
            return np.array(x)
        finally:
            token.reset()
    for center in (0, eph.FLG_TOPOCTR):
        for tt in epochs:
            base = eph.FLG_SPEED | center | (eph.FLG_TRUEPOS if args.truepos else 0)
            equatorial = state(tt, base | eph.FLG_J2000 | eph.FLG_XYZ | eph.FLG_EQUATORIAL)
            ecliptic = state(tt, base | eph.FLG_J2000 | eph.FLG_XYZ)
            radius = np.linalg.norm(equatorial[:3])
            rotation_position_error = np.linalg.norm(rotation @ equatorial[:3] - ecliptic[:3])
            rotation_rate_error = np.linalg.norm(rotation @ equatorial[3:] - ecliptic[3:]) / radius * 206264.806247
            sidereal = state(tt, base | eph.FLG_SIDEREAL)
            sidereal_j2000 = state(tt, base | eph.FLG_SIDEREAL | eph.FLG_J2000)
            rates = [derive(lambda offset: sidereal_frame(sidereal, tt, offset), h, order) for h, order in ((1/4096, 6), (1/8192, 8))]
            spread = max(np.ptp(rates, axis=0)[:2]) * 3600
            residual = max(np.max(np.abs(rate[:2] - sidereal_j2000[3:5])) * 3600 for rate in rates)
            rows.append(dict(tt=tt, topocentric=bool(center), rotation_position_au=float(rotation_position_error),
                             rotation_rate_arcsec_day=float(rotation_rate_error), sidereal_reference_spread_arcsec_day=float(spread),
                             sidereal_rate_arcsec_day=float(residual)))
    print(json.dumps(dict(inputs=PINS, truepos=args.truepos, rows=rows), indent=2, allow_nan=False))
    assert all(r["rotation_position_au"] < 1e-15 and r["rotation_rate_arcsec_day"] < .001
               and r["sidereal_reference_spread_arcsec_day"] < .00025 and r["sidereal_rate_arcsec_day"] < .001 for r in rows)


if __name__ == "__main__":
    main()
