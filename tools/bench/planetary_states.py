# SPDX-License-Identifier: AGPL-3.0
"""Measure geocentric ICRS Cartesian states at TT; no numerical acceptance gate."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile

from common import KERNEL_PINS, MANIFEST, configure, digest, identity
from scientific_check import summary

AU_KM = 149597870.7  # IAU 2012 resolution B2 (exact)
BASE = 'de440s.bsp'
CENTERS = 'planet_centers_base.bsp'
CORE = 'leb/base_core.leb2'
# Each pair is NAIF (center, target). Mars is the *system barycenter* in
# DE440s, not an SPK segment for target 499. Earth's center is 399, not 3.
CHAINS = (((0, 10),), ((0, 3), (3, 301)), ((0, 1), (1, 199)),
          ((0, 2), (2, 299)), *(((0, n),) for n in range(4, 10)))


def spk_state(segment, day, fraction):
    """Six-vector in km and km/TDB day, preserving the split epoch."""
    import numpy as np
    if segment.data_type == 2:
        xyz, velocity = segment.compute_and_differentiate(day, fraction)
        state = np.concatenate((xyz, velocity)).T
    elif segment.data_type == 3:
        # Stored velocities are km/s; differentiating all six components gives
        # twelve values, including accelerations that are not public speeds.
        state = segment.compute(day, fraction).T.copy()
        state[:, 3:] *= 86400.
    else:
        raise ValueError(f'unsupported reference SPK type {segment.data_type}')
    if state.shape != (len(day), 6) or not np.isfinite(state).all():
        raise ValueError('invalid orbital reference')
    return state


def clocks(tt):
    import erfa
    import numpy as np
    day = np.floor(tt)
    fraction = tt - day
    def offset(h):
        return erfa.dtdb(day, fraction+h, 0., 0., 0., 0.)
    return day, fraction + offset(0.)/86400., 1 + (offset(.01)-offset(-.01))/(.02*86400.)


def residuals(actual, reference, tt):
    import numpy as np
    error = actual-reference
    def stats(i):
        vector = error[:, i:i+3]
        result = summary(np.linalg.norm(vector, axis=1), tt)
        # These are positive norms; preserve signed component bias separately.
        result['mean_norm'] = result.pop('signed_mean')
        result['mean_xyz'] = vector.mean(axis=0).tolist()
        return result
    return {'position_km': stats(0), 'velocity_km_per_tt_day': stats(3)}


def state_digest(values):
    """Fingerprint unrounded public AU, AU/day words (canonical little endian)."""
    return hashlib.sha256(values.astype('<f8', copy=False).tobytes()).hexdigest()


def observed_calls(lib, tt, body, flags, mode):
    import numpy as np
    data = np.empty((len(tt), 6))
    expected_flags = flags | lib.FLG_NOABERR | lib.FLG_NOGDEFL
    wanted = 'LEB' if mode == 'leb' else 'Skyfield'
    token = lib.start_tracing()
    try:
        for i, t in enumerate(tt):
            value, returned = lib.calc(t, body, flags)
            if returned != expected_flags or lib.get_trace_results().get(body) != wanted:
                raise ValueError(f'unexpected flags or route for body {body} at TT {t}')
            if len(value) != 6:
                raise ValueError('invalid public state arity')
            data[i] = value
    finally:
        token.reset()
    if not np.isfinite(data).all():
        raise ValueError('nonfinite public state')
    return data


def measure(lib, args, data, reference_centers):
    import numpy as np
    from jplephem.spk import SPK
    tt = np.random.default_rng(args.seed).uniform(2396758.5, 2506331.5, args.count)
    day, fraction, rate = clocks(tt)
    flags = lib.FLG_TRUEPOS | lib.FLG_J2000 | lib.FLG_NONUT | lib.FLG_EQUATORIAL | lib.FLG_XYZ | lib.FLG_ICRS | lib.FLG_SPEED
    rows = []
    with SPK.open(data/BASE) as base, SPK.open(reference_centers) as centers:
        earth = spk_state(base[0, 3], day, fraction) + spk_state(base[3, 399], day, fraction)
        for body, chain in enumerate(CHAINS):
            target = chain[-1][1]
            ref = sum(spk_state(base[pair], day, fraction) for pair in chain) - earth
            ref[:, 3:] *= rate[:, None]  # km/TDB day -> km/TT day
            words = observed_calls(lib, tt, body, flags, args.mode)
            actual = words * AU_KM
            if body < 5:
                rows.append(dict(body=body, target=target, count=len(tt), state_sha256=state_digest(words),
                                 **residuals(actual, ref, tt)))
                continue
            # Compare BOTH hypotheses where the independent center kernel has
            # coverage. Do not select or relabel results by smallest residual.
            physical_center = 100*body+99
            matches = [s for s in centers.segments if (s.center, s.target) == (target, physical_center)]
            if len(matches) != 1:
                raise ValueError('unexpected pinned center descriptor inventory')
            seg, = matches
            inside = ((day-seg.start_jd + fraction >= 0) & (day-seg.end_jd + fraction <= 0))
            for covered, mask in ((True, inside), (False, ~inside)):
                if not mask.any():
                    raise ValueError('corpus did not exercise both sides of center coverage')
                row = dict(body=body, target=target, center_target=physical_center, count=int(mask.sum()),
                           center_covered=covered, state_sha256=state_digest(words[mask]),
                           system_barycenter=residuals(actual[mask], ref[mask], tt[mask]))
                if covered:
                    offset = spk_state(seg, day[mask], fraction[mask])
                    offset[:, 3:] *= rate[mask, None]
                    row['planet_center'] = residuals(actual[mask], ref[mask]+offset, tt[mask])
                rows.append(row)
    return flags, rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode', choices=('leb', 'skyfield'), required=True)
    p.add_argument('--data', type=Path, required=True)
    p.add_argument('--without-center-file', action='store_true', help='withhold offsets from runtime only')
    p.add_argument('--seed', type=int, default=5502295)
    p.add_argument('--count', type=int, default=10000)
    args = p.parse_args()
    if args.count < 1000:
        p.error('at least 1000 samples required; use 10000 or more for qualification reports')
    with tempfile.TemporaryDirectory(prefix='geocentric-check-') as name:
        work = Path(name)
        data = work/'runtime'
        (data/'leb').mkdir(parents=True)
        hashes = {k: KERNEL_PINS[k] for k in (BASE, CENTERS)}
        hashes[CORE] = json.loads(MANIFEST.read_text())['files']['base_core.leb2']['sha256']
        for key, sha in hashes.items():
            # Even in the negative availability control, the reference must
            # retain the same authenticated orbit in a separate directory.
            dest = work/CENTERS if key == CENTERS else data/key
            shutil.copyfile(args.data/key, dest)
            if digest(dest) != sha:
                raise ValueError(f'unexpected digest: {key}')
        if not args.without_center_file:
            shutil.copyfile(work/CENTERS, data/CENTERS)
            if digest(data/CENTERS) != hashes[CENTERS]:
                raise ValueError('unexpected staged center digest')
        for key in list(os.environ):
            if key.startswith('LIBEPHEMERIS_'):
                del os.environ[key]
        os.environ.update(LIBEPHEMERIS_DATA_DIR=str(data), LIBEPHEMERIS_CONFIG=str(work/'absent.toml'),
                          LIBEPHEMERIS_ENV_FILE=str(work/'absent.env'))
        import libephemeris as lib
        import erfa
        import jplephem
        import numpy as np
        configure(lib, args.mode, 'base')
        if args.mode == 'leb':
            lib.set_leb_file(str(data/CORE))
            reader = lib.get_leb_reader()
            if reader is None or Path(reader.path).resolve() != (data/CORE).resolve():
                raise ValueError('base core not acquired')
            reader.close()
        else:
            lib.set_ephemeris_file(str(data/BASE))
        flags, rows = measure(lib, args, data, work/CENTERS)
        build = identity()
        result = dict(kind='measurement', mode=args.mode, center_file=not args.without_center_file,
                      count=args.count, seed=args.seed, requested_flags=flags, hashes=hashes,
                      extension_sha256=build['extension_sha256'], versions=[lib.__version__, erfa.__version__,
                      jplephem.__version__, np.__version__], rows=rows)
        print(json.dumps(result, allow_nan=False))


if __name__ == '__main__':
    main()
