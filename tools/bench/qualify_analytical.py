# SPDX-License-Identifier: AGPL-3.0
"""Compare geometric geocentric states against a separate DE441 evaluator.

No interpolation samples or runtime provider are used to make the reference.
The orbit solution is shared: this measures approximation, not physical error.
"""

import argparse
import json
from pathlib import Path
import tempfile

import erfa
import numpy as np
from jplephem.spk import SPK

from common import DE441_SHA256, command, digest, identity, select_data
from historical_states import states
from planetary_states import AU_KM, CHAINS, clocks, residuals
from scientific_check import summary

START, END = -3100015.5, 8000016.5


def samples(count):
    """Keep era samples separate and stress both edges of every blend."""
    rng = np.random.default_rng(501441)
    yield '1500-2500', rng.uniform(2268923.5, 2634531.5, count)
    yield 'medium', rng.uniform(2287184.5, 2688953.5, count)
    yield 'original-target', rng.uniform(625332.5, 2817152.5, count)
    yield 'extended', rng.uniform(START, END, count)
    seam = [START + .00001, END - .00001]
    for level in range(13):
        period = (END - START) / 3**level
        for fraction in (.22, .235, .25):
            for t in (START + fraction * period, END - fraction * period):
                seam.extend([np.nextafter(t, -np.inf), t, np.nextafter(t, np.inf), t-.001, t+.001])
    yield 'transitions', np.asarray(seam)


def longitude(vectors):
    """Fixed ecliptic of J2000, with the same basis on both inputs."""
    x, y, _ = erfa.ecm06(2451545., 0.) @ vectors[:, :3].T
    return np.degrees(np.arctan2(y, x))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kernel', type=Path, required=True)
    parser.add_argument('--wheel', type=Path, required=True, help='wheel installed for this run')
    parser.add_argument('--count', type=int, default=10000)
    args = parser.parse_args()
    if args.count < 10000 or digest(args.kernel) != DE441_SHA256:
        parser.error('require pinned DE441 and at least 10000 random epochs per era')
    rows = []
    with tempfile.TemporaryDirectory() as empty, SPK.open(args.kernel) as kernel:
        select_data(Path(empty))
        import libephemeris as eph
        build = identity(args.wheel, command('git', 'rev-parse', 'HEAD'))
        eph.set_calc_mode('analytical')
        eph.set_network_policy('sealed')
        eph.set_iers_delta_t_enabled(False)
        flags = (eph.FLG_TRUEPOS | eph.FLG_J2000 | eph.FLG_NONUT | eph.FLG_EQUATORIAL |
                 eph.FLG_XYZ | eph.FLG_ICRS | eph.FLG_SPEED)
        for name, tt in samples(args.count):
            day, fraction, rate = clocks(tt)
            earth = states(kernel, (0, 3), day, fraction) + states(kernel, (3, 399), day, fraction)
            # Visit each epoch once so all ten calls share the expensive
            # Earth/Moon observer state. Reset tracing between charts to
            # prevent a previous successful request from masking a miss.
            chart = np.empty((len(CHAINS), len(tt), 6))
            for i, epoch in enumerate(tt):
                token = eph.start_tracing()
                try:
                    for body in range(len(CHAINS)):
                        chart[body, i], returned = eph.calc(float(epoch), body, flags)
                        if returned != flags | eph.FLG_NOABERR | eph.FLG_NOGDEFL:
                            raise ValueError(f'wrong flags at {epoch} for {body}')
                    trace = eph.get_trace_results()
                    if any(trace.get(b) != 'DE441-H1' for b in range(len(CHAINS))):
                        raise ValueError(f'unexpected provider at {epoch}: {trace}')
                finally:
                    token.reset()
            for body, chain in enumerate(CHAINS):
                expected = sum(states(kernel, pair, day, fraction) for pair in chain) - earth
                expected[:, 3:] *= rate[:, None]
                actual = chart[body] * AU_KM
                delta = (longitude(actual) - longitude(expected) + 180) % 360 - 180
                limit = {eph.MOON: 3., eph.PLUTO: 5.}.get(body, 1.)
                angular = summary(delta * 3600, tt)
                rows.append(dict(build=build, era=name, body=body, count=len(tt), limit_arcsec=limit,
                                 longitude_arcsec=angular, **residuals(actual, expected, tt)))
                print(json.dumps(rows[-1], allow_nan=False), flush=True)
    if any(row['longitude_arcsec']['max'] > row['limit_arcsec'] for row in rows):
        raise SystemExit('sampled longitude limit exceeded')


if __name__ == '__main__':
    main()
