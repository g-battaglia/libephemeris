"""Check the selected fast-arc force equations on shared authenticated states.

The snapshot records the exact source positions, velocities, masses, source
accelerations, orientation poles and selected zonal coefficients. Evaluate
Newton, solar EIH (major-body inner potentials), and zonal potential gradients
in decimal arithmetic. This isolates equation evaluation from source-data
and initial-condition selection; it does not qualify a different orbit fit.
"""

from __future__ import annotations

import argparse
from decimal import Decimal as D, localcontext
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError('scientific qualification requires Python without -O')


def vec(values):
    return tuple(D(x) for x in values)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def scale(k, a):
    return tuple(k * x for x in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def norm(a):
    return dot(a, a).sqrt()


def check(row):
    target, velocity = vec(row["position"]), vec(row["velocity"])
    sources = {s["body"]: (D(s["gm"]), vec(s["position"]), vec(s["velocity"]), None if s["acceleration"] is None else vec(s["acceleration"])) for s in row["sources"]}
    newton = (D(0),) * 3
    for gm, position, _, _ in sources.values():
        difference = sub(position, target)
        newton = add(newton, scale(gm / norm(difference) ** 3, difference))
    sun_gm, sun, sun_v, sun_a = sources[10]
    major = {body: s for body, s in sources.items() if s[3] is not None}
    target_potential = sum(gm / norm(sub(target, p)) for gm, p, _, _ in major.values())
    sun_potential = sum(q[0] / norm(sub(q[1], sun)) for b, q in major.items() if b != 10)
    difference = sub(target, sun)
    radius = norm(difference)
    # Test-particle EIH, beta=gamma=1, solar outer sum with all selected
    # massive sources in the inner potentials. See Holman et al. (2023), III.2.
    radial_factor = (
        -4 * target_potential
        - sun_potential
        + dot(velocity, velocity)
        + 2 * dot(sun_v, sun_v)
        - 4 * dot(velocity, sun_v)
        - D("1.5") * (dot(difference, sun_v) / radius) ** 2
        - dot(difference, sun_a) / 2
    )
    solar_rel = scale(-sun_gm * radial_factor / radius**3, difference)
    solar_rel = add(solar_rel, scale(sun_gm * dot(difference, sub(scale(4, velocity), scale(3, sun_v))) / radius**3, sub(velocity, sun_v)))
    solar_rel = scale(1 / D(row["c"]) ** 2, add(solar_rel, scale(D("3.5") * sun_gm / radius, sun_a)))
    zonals = {}
    for body, reference, pole, coefficients in row["zonals"]:
        gm, source, _, _ = sources[body]
        pole = vec(pole)
        pole = scale(1 / norm(pole), pole)
        local = sub(target, source)

        # Differentiate the potential itself rather than transcribing the
        # production acceleration formula. Fourth-order gradient, 60 digits.
        def potential(position):
            r = norm(position)
            s = dot(position, pole) / r
            polynomials = ((3 * s * s - 1) / 2, (5 * s**3 - 3 * s) / 2, (35 * s**4 - 30 * s * s + 3) / 8)
            return gm / r * sum(D(j) * (D(reference) / r) ** n * p for n, (j, p) in enumerate(zip(coefficients, polynomials, strict=True), 2))

        h = norm(local) * D("1e-8")
        result = []
        for axis in range(3):
            delta = tuple(h if i == axis else D(0) for i in range(3))
            inner = potential(add(local, delta)) - potential(sub(local, delta))
            outer = potential(add(local, scale(2, delta))) - potential(sub(local, scale(2, delta)))
            derivative = (8 * inner - outer) / (12 * h)
            result.append(-derivative)
        zonals[body] = tuple(result)
    expected = {
        "newton": newton,
        "eih": add(newton, solar_rel),
        "sun_zonal": add(newton, zonals[10]),
        "earth_zonal": add(newton, zonals[399]),
        "total": add(add(add(newton, solar_rel), zonals[10]), zonals[399]),
    }
    actual = {s["family"]: vec(s["acceleration"]) for s in row["families"]}
    assert actual.keys() == expected.keys()
    report = []
    # Absolute subtraction tolerance accounts for the f64 total, not a
    # percentage of a potentially vanishing small perturbation.
    budget = D(64) * D(2) ** -52 * norm(newton)
    for family, a in expected.items():
        error = norm(sub(a, actual[family]))
        report.append({"family": family, "residual_au_day2": float(error), "budget_au_day2": float(budget), "pass": error <= budget})
    return {"tt": row["tt"], "families": report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    args = parser.parse_args()
    packet = json.loads(args.snapshot.read_text())
    assert [r["tt"] for r in packet["records"]] == [2462240.45, 2462240.4534800546]
    with localcontext() as ctx:
        ctx.prec = 60
        report = [check(r) for r in packet["records"]]
    print(json.dumps({"records": report}, indent=2, allow_nan=False))
    assert all(f["pass"] for r in report for f in r["families"])


if __name__ == "__main__":
    main()
