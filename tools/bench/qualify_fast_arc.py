# SPDX-License-Identifier: AGPL-3.0
"""Replay the independent Apophis projection against both public J2000 frames.

Rotate each reference tangent, not the public coordinates. Require every
resolved sign change to have the same bracket. This is a grid comparison,
not a claim about a station's exact time or the initial orbital elements.
"""

import argparse
import json
from pathlib import Path

import erfa
import numpy as np

from common import SITE, assist_reference, assist_state, command, digest, identity


def ecliptic(position, rate):
    """Rotate the ICRS-aligned equatorial unit vector and its tangent together."""
    lon, lat = np.radians(position[:2])
    dl, db = np.radians(rate[:2])
    pv = erfa.s2pv(lon, lat, position[2], dl, db, rate[2])
    rotation = erfa.rx(np.radians(84381.406 / 3600), np.eye(3))
    _, _, _, dl, db, dr = erfa.pv2s(erfa.rxpv(rotation, pv))
    return [np.degrees(dl), np.degrees(db), dr]


def qualify(eph, records, flags):
    """Compare all IVP step sizes, fit orders and differentiation grids."""
    results = {}
    for frame, extra in [('equator', eph.FLG_EQUATORIAL), ('ecliptic', 0)]:
        errors, spreads, radial, brackets = [], [], [], []
        previous = None
        for row in sorted(records, key=lambda x: x['tt']):
            tt = row['tt']
            state = assist_state(eph, tt, eph.APOPHIS, flags | extra)
            if extra and tuple(state) != tuple(row['original']):
                raise ValueError(f'public and captured trajectories differ at {tt}')
            cases = row['cases']
            if len(cases) != 8:
                raise ValueError('incomplete independent reference family')
            rates = np.array([c['rate'] if extra else ecliptic(c['position'], c['rate'])
                              for c in cases])
            if not np.isfinite(rates).all():
                raise ValueError('nonfinite projection')
            errors.append(np.max(abs(rates[:, :2] - state[3:5])) * 3600)
            spreads.append(np.max(np.ptp(rates[:, :2], axis=0)) * 3600)
            radial.append(np.max(abs(rates[:, 2] - state[5])) * 149597870.7)
            signs = np.sign(rates[:, :2])
            if not np.all(signs == signs[0]) or not np.all(signs[0] == np.sign(state[3:5])):
                raise ValueError(f'ambiguous or reversed {frame} rate at {tt}')
            if previous is not None:
                for axis in np.flatnonzero(previous[1] != signs[0]):
                    brackets.append([int(axis), previous[0], tt])
            previous = tt, signs[0]
        if max(errors) > .001 or max(spreads) > .00025 or max(radial) >= .01:
            raise ValueError((frame, max(errors), max(spreads), max(radial)))
        results[frame] = dict(count=len(errors), max_arcsec_day=max(errors),
                              spread_arcsec_day=max(spreads), radial_km_day=max(radial),
                              brackets=brackets)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', required=True, type=Path)
    parser.add_argument('--wheel', type=Path, required=True, help='wheel installed for this run')
    parser.add_argument('--projection', required=True, type=Path)
    parser.add_argument('--holdout', action='store_true')
    args = parser.parse_args()
    eph, inputs = assist_reference(args.data.resolve(strict=True))
    build = identity(args.wheel, command('git', 'rev-parse', 'HEAD'))
    packet = json.loads(args.projection.read_text())
    for name, pin in packet['inputs'].items():
        if digest(Path(name)) != pin:
            raise ValueError('projection inputs changed')
    eph.set_calc_mode('jpl')
    eph.set_topo(*((151.2, -33.9, 42.) if args.holdout else SITE))
    flags = eph.FLG_SPEED | eph.FLG_J2000 | eph.FLG_TOPOCTR
    if packet['nogdefl']:
        flags |= eph.FLG_NOGDEFL
    epochs = ([2462240. + i / 80 for i in range(81)] if args.holdout else
              [2462240.45, 2462240.4534800546] + [2462240.25 + i / 160 for i in range(81)])
    if [r['tt'] for r in packet['records']] != epochs:
        raise ValueError('noncanonical arc')
    results = qualify(eph, packet['records'], flags)
    if not args.holdout and not any(axis == 1 and lo <= 2462240.4534800546 <= hi
                                    for axis, lo, hi in results['equator']['brackets']):
        raise ValueError('reported declination reversal not bracketed')
    print(json.dumps(dict(build=build, inputs=inputs, projection=digest(args.projection), results=results),
                     indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
