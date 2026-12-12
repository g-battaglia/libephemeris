"""Independent archived Pallas apparent-rate reference at the reported epochs.

Evaluate SB441-N16 Type 2 coefficients and DE440 Sun/Earth directly, then
iterate finite light time and apply finite-source deflection in ICRF. No
candidate ray or returned rate enters the reference. Use an isolated sealed
ASSIST data root with the numerical planet file and the same SB441-N16.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from jplephem.spk import SPK
import numpy as np

from check_fast_arc_projection import AU, C, PPN, deflector_state, derive, norm, spherical
from node_tier_reference_trial import clock
from scientific_check import digest

PINS = {
    "de440.bsp": "a4ce9bf9b3282becc9f4b2ac3cebe03a2ae7599981aabd7265fd8482fff7c4b5",
    "assist/sb441-n16.bsp": "919d612ce3c72a78fc7158f9120156542d0f21e6b8b052e4c1339c759747fd90",
    "assist/linux_p1550p2650.440": "29915576d0a6555766b99485ac3056ee415e86df4fce282611c31afb329ad062",
}


def tdb_parts(tt, offset):
    whole = math.floor(tt)
    fraction = tt - whole + offset
    correction, _ = clock(np.array([whole]), np.array([fraction]))
    return whole, fraction + float(correction[0])


def apparent(planet, segment, tt, offset):
    whole, fraction = tdb_parts(tt, offset)
    earth = (planet[0, 3].compute(whole, fraction) + planet[3, 399].compute(whole, fraction)) * 1000 / AU

    def target(emission_offset):
        t, f = tdb_parts(tt, emission_offset)
        return (planet[0, 10].compute(t, f) + segment.compute(t, f)) * 1000 / AU

    ray = target(offset) - earth
    for _ in range(2):
        ray = target(offset - norm(ray) / C) - earth
    radius = norm(ray)
    for body, mass_ratio in ((10, 1.0), (5, 1047.3486), (6, 3497.898)):
        direction = ray / radius
        closest = np.clip(np.dot(direction, deflector_state(planet, body, tt, offset) - earth) / C, 0.0, radius / C)
        pe = earth - deflector_state(planet, body, tt, offset - float(closest))
        pq = ray + pe
        em, qm = norm(pe), norm(pq)
        if qm == 0 or em < 0.01:
            continue
        ehat, qhat = pe / em, pq / qm
        dot = np.dot(ehat, direction)
        if abs(dot) > 0.99999999999:
            continue
        denominator = max(1 + np.dot(qhat, ehat), 1e-6 / max(1.0, em**2))
        ray = ray + radius * PPN / mass_ratio / em / denominator * (np.dot(direction, qhat) * ehat - dot * qhat)
    return spherical(ray * (radius / norm(ray)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    args = parser.parse_args()
    root = args.data.resolve(strict=True)
    for name, sha in PINS.items():
        if digest(root / name) != sha:
            raise ValueError(f"unexpected input identity: {name}")
    from common import select_data
    select_data(root, assist=True)
    import libephemeris as eph
    eph.set_network_policy("sealed")
    eph.set_auto_spk_download(False)
    eph.set_precision_tier("medium")
    eph.set_iers_delta_t_enabled(False)
    eph.set_calc_mode("skyfield")
    flags = eph.FLG_EQUATORIAL | eph.FLG_J2000 | eph.FLG_NOABERR | eph.FLG_SPEED
    report = []
    with SPK.open(root / "de440.bsp") as planet, SPK.open(root / "assist/sb441-n16.bsp") as asteroid:
        for tt in (2488141.77625, 2488141.83625):
            segment, = [s for s in asteroid.segments if s.center == 10 and s.target == 2000002 and s.start_jd < tt - 1 and tt + 1 < s.end_jd]
            token = eph.start_tracing()
            try:
                candidate, returned = eph.calc(tt, eph.PALLAS, flags)
                assert eph.get_trace_results().get(eph.PALLAS) == "ASSIST"
                assert returned & flags == flags
                assert eph.calc(tt, eph.PALLAS, flags & ~eph.FLG_SPEED)[0][:3] == candidate[:3]
            finally:
                token.reset()
            def place(offset):
                return apparent(planet, segment, tt, offset)
            center = place(0.0)
            rates = [derive(place, h, order) for h, order in ((1/2048, 6), (1/4096, 8), (1/8192, 4))]
            spread = max(np.ptp(rates, axis=0)[:2]) * 3600
            error = max(np.max(np.abs(r[:2] - candidate[3:5])) * 3600 for r in rates)
            radial = max(abs(r[2] - candidate[5]) for r in rates) * AU / 1000
            assert max(abs(center[:2] - candidate[:2])) * 3600 < 2e-5
            assert abs(center[2] - candidate[2]) < 1e-12
            report.append({"tt": tt, "radial_km_day": radial, "candidate": list(candidate), "reference": center.tolist(),
                           "reference_rates": [r.tolist() for r in rates], "spread_arcsec_day": float(spread),
                           "residual_arcsec_day": float(error)})
    print(json.dumps({"inputs": PINS, "rows": report}, indent=2, allow_nan=False))
    assert all(r["radial_km_day"] < .01 and r["spread_arcsec_day"] < 0.00025 and r["residual_arcsec_day"] < 0.001 for r in report)


if __name__ == "__main__":
    main()
