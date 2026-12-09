# SPDX-License-Identifier: AGPL-3.0
"""Offline inventory admission and cold rollback check; never modifies installed data."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import struct
import tempfile

from common import MANIFEST, digest, identity

COMPANION = 'extended_asteroids.leb2'
CANDIDATE = '895756198dfeb889960f9a94b0e0813e8eae578e1c59c1dfab0b6fdd085debce'
OLD = (2305447.5, 2634166.5)
EXTENDED = (1721424.5, 2817154.5)
MAIN_BELT = (17, 18, 19, 20)
CONTROLS = (0, 1, 11, 15)


def require_reviewed(files, staged):
    if len(files) != len(staged) or {row['name'] for row in files} != set(staged):
        raise ValueError('active inventory differs from the staged group')
    for row in files:
        if row['reviewed'] is not True or Path(row['path']).resolve() != staged[row['name']].resolve():
            raise ValueError('active inventory is unreviewed or not from the staged directory')


def require_uncovered_record(rec, domain, tt):
    """A known channel outside its range is not a missing channel."""
    if (rec is None or (rec.jd_start, rec.jd_end) != domain
            or rec.contains(tt) or rec.data_file is not None):
        raise ValueError(f'wrong uncovered stored channel at TT {tt}')


def words(values):
    return struct.pack('>'+'d'*len(values), *values).hex()


def capture(lib, staged, hashes, candidate, wheel):
    import numpy as np
    lib.set_network_policy('sealed')
    lib.set_auto_spk_download(False)
    lib.set_calc_mode('leb')
    lib.set_precision_tier('extended')
    lib.set_iers_delta_t_enabled(False)
    inv = lib.get_leb_inventory()
    if not inv['ready'] or inv['network_policy_effective'] != 'sealed':
        raise ValueError('inventory not ready or not sealed')
    require_reviewed(inv['files'], staged)
    expected_file = staged[COMPANION].resolve(strict=True)
    flags = (lib.FLG_ICRS | lib.FLG_BARYCTR | lib.FLG_EQUATORIAL | lib.FLG_XYZ |
             lib.FLG_NONUT | lib.FLG_J2000 | lib.FLG_TRUEPOS | lib.FLG_SPEED)
    expected_flags = flags | lib.FLG_NOABERR | lib.FLG_NOGDEFL
    epochs = sorted({*OLD, *EXTENDED, 2451545., *np.linspace(*EXTENDED, 31),
                     *np.random.default_rng(591).uniform(*OLD, 250)})
    records, positions = {}, {}
    for body in (*CONTROLS, *MAIN_BELT):
        records[body] = []
        domain = EXTENDED if body in MAIN_BELT and candidate else OLD
        for tt in epochs:
            covered = domain[0] <= tt <= domain[1]
            # Uncovered minor-body calls may use other models. Do not treat
            # a successful fallback as data coverage or numerical evidence.
            if body == 15 or body in MAIN_BELT:
                rec = lib.get_body_coverage(body, tt)
                if covered:
                    if (rec is None or rec.reviewed is not True or rec.group != 'asteroids'
                            or not rec.data_file or Path(rec.data_file).resolve() != expected_file
                            or (rec.jd_start, rec.jd_end) != domain or not rec.contains(tt)):
                        raise ValueError(f'wrong stored coverage for {body} at TT {tt}')
                else:
                    require_uncovered_record(rec, domain, tt)
                    records[body].append(None)
                    continue
            token = lib.start_tracing()
            try:
                value, returned = lib.calc(tt, body, flags)
                route = lib.get_trace_results().get(body)
            finally:
                token.reset()
            if len(value) != 6 or not all(map(math.isfinite, value)) or returned != expected_flags or route != 'LEB':
                raise ValueError(f'unexpected public state, flags or route for {body} at TT {tt}')
            records[body].append(words(value))
            if body == 15 or body in MAIN_BELT:
                positions[body, tt] = words(value[:3])
    # Only after the public discovery run: compare independently exposed raw
    # position words in this inertial frame. Public speeds are *not* asserted
    # to use exactly the same numerical derivative as the reader.
    lib.set_leb_file(str(expected_file))
    reader = lib.get_leb_reader()
    if reader is None or Path(reader.path).resolve() != expected_file:
        raise ValueError('explicit companion reader not acquired')
    try:
        for (body, tt), pos in positions.items():
            if words(reader.eval_body(body, tt)[0]) != pos:
                raise ValueError(f'public position differs from staged raw channel: {body} TT {tt}')
    finally:
        reader.close()
    build = identity(wheel)
    return dict(schema=1, candidate=candidate, wheel=build['wheel']['sha256'],
                extension=build['extension_sha256'], inventory=hashes, epochs=epochs, flags=expected_flags,
                controls=CONTROLS, main_belt=MAIN_BELT, states=records, raw_matches=len(positions))


def compare(before, during, restored):
    """Cold rollback restores both old wheel and old inventory, not only the data."""
    if before != restored or before['candidate'] is not False or during['candidate'] is not True:
        raise ValueError('rollback did not restore the complete released receipt')
    for key in ('wheel', 'extension'):
        if not before.get(key) or not during.get(key) or before[key] == during[key]:
            raise ValueError(f'rollback requires distinct binary identities: {key}')
    for key in ('schema', 'epochs', 'flags', 'controls', 'main_belt'):
        if before[key] != during[key]:
            raise ValueError(f'not a matched capture: {key}')
    if (before['inventory'] | {COMPANION: CANDIDATE}) != during['inventory']:
        raise ValueError('unexpected candidate inventory')
    epochs = before['epochs']
    if not epochs or not all(t in epochs for t in (*OLD, *EXTENDED)):
        raise ValueError('missing domain edges')
    for b in CONTROLS:
        key = str(b)
        if before['states'][key] != during['states'][key] or len(before['states'][key]) != len(epochs):
            raise ValueError(f'control body {b} changed')
    for b in MAIN_BELT:
        key = str(b)
        for tt, a, z in zip(epochs, before['states'][key], during['states'][key], strict=True):
            if z is None or (a is None) != (not OLD[0] <= tt <= OLD[1]):
                raise ValueError(f'wrong stored-state transition for {b} at {tt}')
        if before['states'][key] == during['states'][key]:
            raise ValueError(f'body {b} did not gain coverage')
    return dict(epochs=len(epochs), control_bodies=len(CONTROLS), new_channels=len(MAIN_BELT),
                matched_raw_positions=[before['raw_matches'], during['raw_matches']], restored=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--compare', type=Path, nargs=3, metavar=('BEFORE', 'DURING', 'RESTORED'))
    p.add_argument('--data', type=Path, help='unchanged data-v4 root')
    p.add_argument('--candidate-companion', type=Path, help='stage the separately pinned review image')
    p.add_argument('--wheel', type=Path, help='archive installed in this interpreter')
    args = p.parse_args()
    if args.compare:
        print(json.dumps(compare(*(json.loads(path.read_bytes()) for path in args.compare))))
        return
    if not args.wheel or not args.data:
        p.error('supply the installed wheel and data root')
    pins = json.loads(MANIFEST.read_text())['files']
    with tempfile.TemporaryDirectory(prefix='belt-inventory-') as name:
        data = Path(name)
        (data/'leb').mkdir()
        staged, hashes = {}, {}
        for group in ('core', 'asteroids', 'exotics', 'apogee'):
            filename = f'extended_{group}.leb2'
            source, sha = args.data/'leb'/filename, pins[filename]['sha256']
            if filename == COMPANION and args.candidate_companion:
                source, sha = args.candidate_companion, CANDIDATE
            path = data/'leb'/filename
            shutil.copyfile(source, path)
            if digest(path) != sha:
                raise ValueError(f'wrong staged data: {filename}')
            staged[filename], hashes[filename] = path, sha
        for key in list(os.environ):
            if key.startswith('LIBEPHEMERIS_'):
                del os.environ[key]
        os.environ.update(LIBEPHEMERIS_DATA_DIR=str(data), LIBEPHEMERIS_CONFIG=str(data/'absent.toml'),
                          LIBEPHEMERIS_ENV_FILE=str(data/'absent.env'))
        import libephemeris as lib
        result = capture(lib, staged, hashes, bool(args.candidate_companion), args.wheel)
        print(json.dumps(result, allow_nan=False))


if __name__ == '__main__':
    main()
