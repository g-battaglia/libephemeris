# SPDX-License-Identifier: AGPL-3.0
"""Measure differences between SB441-N16 and four frozen Horizons orbit fits.

Print public request URLs or read manually provisioned JSON; never contact the
service during qualification. Nothing in this study certifies ancient positions.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import struct
import shutil
import tempfile
from urllib.parse import urlencode

EPOCHS = (2310000.25, 2340000.25, 2370000.25, 2400000.25, 2420000.25, 2430000.25,
          2440000.25, 2450000.25, 2451545., 2455000.25, 2460000.25, 2462500.25,
          2470000.25, 2480000.25, 2500000.25, 2540000.25, 2580000.25, 2620000.25)
# Hash the scientific table separately from the service's mutable timestamp.
# Each row contains seven big-endian binary64 words: JDTDB, xyz, vx/vy/vz.
ORBITS = {
    1: ('Ceres', 48, 'c983267fcaea141e61f23fb4db1043e97d10f3884e0bdc61f9c397eda0c267fa'),
    2: ('Pallas', 74, '543c1e2d4b74341f8cba2dc416f9bdc77f0db33594309f40ac3e483d00f912b6'),
    3: ('Juno', 144, '8217e601294e8f68603d3501e0e33ff1de9e0eb894d49e94b2a89cb36a1a1349'),
    4: ('Vesta', 36, 'f3546601e2044e416a59812eaecbae62de76a8041ff6aa7f4b98209e01946e46'),
}


def url(number):
    params = dict(COMMAND=f'{number};', OBJ_DATA='YES', MAKE_EPHEM='YES', EPHEM_TYPE='VECTORS',
                  CENTER='500@10', TLIST=' '.join(map(str, EPOCHS)), TIME_TYPE='TDB', REF_PLANE='FRAME',
                  REF_SYSTEM='ICRF', OUT_UNITS='KM-S', VEC_TABLE='2', VEC_CORR='NONE', CSV_FORMAT='YES')
    return 'https://ssd.jpl.nasa.gov/api/horizons.api?' + urlencode(
        {'format': 'json', **{k: f"'{v}'" for k, v in params.items()}})


def parse(raw, number):
    obj = json.loads(raw)
    if 'error' in obj or obj.get('signature') != {'source': 'NASA/JPL Horizons API', 'version': '1.2'}:
        raise ValueError('unexpected Horizons service response')
    name, solution, expected_hash = ORBITS[number]
    text = obj['result']
    header, table = text.split('$$SOE')
    table, _ = table.split('$$EOE')
    required = (rf'Target body name:\s+{number} {name} \([^\n]+\)\s+\{{source: JPL#{solution}\}}',
                r'Center body name:\s+Sun \(10\)\s+\{source: DE441\}',
                r'Small perturbers:\s+Yes\s+\{source: SB441-N16\}',
                r'Output units\s+: KM-S', r'Output type\s+: GEOMETRIC cartesian states',
                r'Reference frame\s+: ICRF',
                r'[ \t]*JDTDB,\s+Calendar Date \(TDB\),\s+X,\s+Y,\s+Z,\s+VX,\s+VY,\s+VZ,')
    for pattern in required:
        if not re.search('^' + pattern + r'[ \t]*$', header, re.MULTILINE):
            raise ValueError('changed orbit identity, metadata or vector convention')
    values = []
    for row in csv.reader(table.strip().splitlines()):
        if len(row) != 9 or row[-1].strip():
            raise ValueError('unexpected vector columns')
        values.append((float(row[0]), *map(float, row[2:8])))
    if tuple(v[0] for v in values) != EPOCHS:
        raise ValueError('different or missing TDB epochs')
    words = b''.join(struct.pack('>7d', *row) for row in values)
    if hashlib.sha256(words).hexdigest() != expected_hash:
        raise ValueError('orbit table no longer matches the frozen comparison')
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--urls', action='store_true', help='print request URLs; do not download')
    parser.add_argument('--responses', type=Path, help='local 1.json through 4.json')
    parser.add_argument('--asteroids', type=Path, help='pinned SB441-N16 kernel')
    args = parser.parse_args()
    if args.urls:
        for number in ORBITS:
            print(url(number))
        return
    if not args.responses or not args.asteroids:
        parser.error('supply the raw responses and the orbital kernel')
    with tempfile.TemporaryDirectory(prefix='belt-orbit-spread-') as directory:
        snapshot = Path(directory) / args.asteroids.name
        shutil.copyfile(args.asteroids, snapshot)
        evaluate(snapshot, args.responses)


def evaluate(snapshot, responses):
    import numpy as np
    from jplephem.spk import SPK
    from check_main_belt import N16, digest, state
    kernel_sha = digest(snapshot)
    if kernel_sha != N16:
        raise ValueError('unexpected asteroid kernel')
    results = {}
    with SPK.open(snapshot) as kernel:
        for number, (name, solution, table_hash) in ORBITS.items():
            raw = (responses/f'{number}.json').read_bytes()
            rows = np.array(parse(raw, number))
            times = rows[:, 0]
            day = np.floor(times)
            pos, rate = state(kernel, 10, 2000000+number, day, times-day)
            delta = np.stack((pos.T-rows[:, 1:4], rate.T/86400.-rows[:, 4:7]), axis=1)
            spread = np.linalg.norm(delta, axis=2)
            results[name] = dict(solution=f'JPL#{solution}', table_sha256=table_hash,
                                 response_sha256=hashlib.sha256(raw).hexdigest(),
                                 position_km=spread[:, 0].tolist(), velocity_km_s=spread[:, 1].tolist())
    if digest(snapshot) != kernel_sha:
        raise ValueError('staged kernel changed during evaluation')
    print(json.dumps(dict(jd_tdb=EPOCHS, kernel_sha256=kernel_sha, orbit_spread=results), allow_nan=False))


if __name__ == '__main__':
    main()
