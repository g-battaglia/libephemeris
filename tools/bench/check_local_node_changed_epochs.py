"""Independent geometric-node reference at every changed canonical request epoch."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import erfa
import numpy as np
from jplephem.spk import SPK

from check_rotation_capture import decode
from common import configure, identity
from node_curve_generate import check_curve
from node_tier_reference_trial import PINS, reference, chain, clock, long_frame
from scientific_check import digest, summary


def node_radius(kernel, tt):
    """Evaluate the polar conic from radial speed and argument of latitude in ICRF."""
    whole = np.floor(tt)
    part = tt - whole
    fraction = part + clock(whole, part)[0]
    r, v, _ = ((m-e) / 149597870.7 for m, e in zip(
        chain(kernel, 301, whole, fraction), chain(kernel, 399, whole, fraction), strict=True))
    mu = .01720209895**2 / 328900.5596
    dot = lambda a, b: (a*b).sum(axis=1)
    norm = lambda a: np.linalg.norm(a, axis=1)
    h = np.cross(r, v)
    node = np.cross(long_frame(whole, part)[:, 2], h)
    node /= norm(node)[:, None]
    p = dot(h, h) / mu
    cos_u = dot(r, node) / norm(r)
    sin_u = dot(np.cross(node, r), h) / (norm(r)*norm(h))
    return p / (1 + (p/norm(r)-1)*cos_u + dot(r, v)*norm(h)/(mu*norm(r))*sin_u)


def derivative(fn, t):
    h = 1/512
    return (8*(fn(t+h)-fn(t-h))-(fn(t+2*h)-fn(t-2*h))) / (12*h)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--receipt', type=Path, required=True)
    parser.add_argument('--primary', type=Path, required=True)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--tier', choices=PINS, required=True)
    parser.add_argument('--wheel', type=Path, required=True)
    args = parser.parse_args()
    from common import local_primary
    packet = json.loads(args.receipt.read_text())
    if packet['failures'] or packet['tier'] != args.tier or packet['primary'] != args.primary.name:
        raise ValueError('invalid receipt or selected group')
    primary = local_primary(args.primary, packet['reader'])
    name, pin, _ = PINS[args.tier]
    kernel = args.data / name
    assert digest(kernel) == pin
    import libephemeris as eph

    configure(eph, packet['mode'], args.tier)
    eph.set_leb_file(str(primary))
    dates = []
    flags = eph.FLG_NONUT | eph.FLG_SPEED
    for old, new in packet['rows']:
        epoch, body, modifier = decode(old[4])
        if body != eph.TRUE_NODE:
            continue
        tt = epoch + eph.deltat(epoch) if old[3].endswith('_ut') else epoch
        dates.append(tt)
    dates = np.array(sorted(set(dates)))
    assert len(dates)
    with SPK.open(kernel) as reader:
        longitude, rate = reference(reader, dates)
        radius = node_radius(reader, dates)
        radial = derivative(lambda t: node_radius(reader, t), dates)
    psi = lambda t: np.rad2deg(erfa.nut06a(np.floor(t), t-np.floor(t))[0])
    nutation = psi(dates)
    nutation_rate = derivative(psi, dates)
    actual, apparent = [], []
    for tt in dates:
        token = eph.start_tracing()
        try:
            x, returned = eph.calc(float(tt), eph.TRUE_NODE, flags)
            assert returned & flags == flags and eph.get_trace_results().get(eph.TRUE_NODE) == 'LEB'
            owner = eph.get_body_coverage(eph.TRUE_NODE, float(tt))
            assert owner.reviewed and owner.contains(tt) and owner.group == 'node'
            actual.append(x)
            apparent.append(eph.calc(float(tt), eph.TRUE_NODE, eph.FLG_SPEED)[0])
        finally:
            token.reset()
    actual = np.asarray(actual)
    apparent = np.asarray(apparent)
    build = identity(args.wheel)
    if build['wheel'] != packet['build']['wheel'] or build['leb_reader'] != packet['reader']:
        raise ValueError('replay build differs')
    report = dict(wheel=build['wheel'], count=len(dates), tier=args.tier)
    for key, values, lon, speed in (('mean', actual, longitude, rate),
                                    ('true', apparent, longitude+nutation, rate+nutation_rate)):
        metrics = dict(rate_arcsec_day=summary((values[:,3]-speed)*3600, dates),
                       position_arcsec=summary(((values[:,0]-lon+180)%360-180)*3600, dates),
                       radius_au=summary(values[:,2]-radius, dates),
                       radial_rate_au_day=summary(values[:,5]-radial, dates))
        check_curve(metrics)
        report[key] = metrics
    print(json.dumps(report, allow_nan=False))


if __name__ == '__main__':
    main()
