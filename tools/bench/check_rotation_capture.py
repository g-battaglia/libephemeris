# SPDX-License-Identifier: AGPL-3.0
"""Replay the full published/candidate bitwise corpus with independent rotation.

Run in the pinned published wheel interpreter against local captures. The
numerical oracle is invoked for every affected API call, not only changed rows.
Unrelated results, including errors and warnings, retain exact encoded identity.
"""
import argparse
from collections import Counter
import gzip
import itertools
import json
import os
from pathlib import Path
import struct
import tempfile

from bitdiff import outcome, PROFILES, SEED, requests, encode, dump
from check_apparent_rotation import PUBLISHED, check
from common import configure, identity, prepare, prepare_assist, digest
from horizon_rotation import APIS, expected


def decode(value):
    if isinstance(value, dict):
        if set(value) == {'f64'}:
            return struct.unpack('>d', bytes.fromhex(value['f64']))[0]
        if set(value) == {'tuple'}:
            return tuple(map(decode, value['tuple']))
        if set(value) == {'list'}:
            return list(map(decode, value['list']))
        raise ValueError('unsupported encoded replay value')
    return value


def shape(value):
    """Preserve the original wire types and arity, including tuple versus list."""
    if isinstance(value, dict):
        if set(value) == {'f64'}:
            return 'f64'
        if set(value) in ({'tuple'}, {'list'}):
            kind, values = next(iter(value.items()))
            return kind, tuple(map(shape, values))
        raise ValueError('unsupported encoded replay shape')
    return type(value)


def canonical_requests(spec):
    count = PROFILES[spec['profile']][2]
    for mode, tier in spec['matrix']:
        cases = requests(mode, tier, spec['data'], count, SEED,
                         with_context=spec['profile'] != 'leb-extended-indexed')
        for index, (api, args) in enumerate(itertools.islice(cases, count)):
            yield [mode, tier, index, api, encode(args)]


def replay(lib, left, right, canonical=None):
    coverage, changed, successes = Counter(), Counter(), Counter()
    request_counts = Counter()
    configuration = None
    failures = []
    total = 0
    for a, b in itertools.zip_longest(left, right):
        if a is None or b is None:
            raise ValueError('different capture lengths')
        if isinstance(a, dict) or isinstance(b, dict):
            if dump(a) != dump(b) or dump(a) != dump({'count': total, 'coverage': dict(coverage)}):
                raise ValueError('bad capture trailer')
            if canonical is not None and next(canonical, None) is not None:
                raise ValueError('incomplete canonical corpus')
            if next(left, None) is not None or next(right, None) is not None:
                raise ValueError('data after trailer')
            return dict(count=total, changes=dict(changed), replayed=dict(successes), failures=failures,
                        configurations=dict(request_counts))
        if dump(a[:5]) != dump(b[:5]):
            raise ValueError('request identity differs')
        if canonical is not None and dump(a[:5]) != dump(next(canonical, None)):
            raise ValueError('request differs from canonical corpus')
        mode, tier, index, api, params, old = a
        group = f'{mode}/{tier}'
        if index != request_counts[group]:
            raise ValueError('missing or repeated request index')
        request_counts[group] += 1
        new = b[-1]
        key = f'{mode}/{tier}/{api}'
        coverage[key] += 1
        total += 1
        different = dump(old) != dump(new)
        if different:
            changed[key] += 1
        # The native transit tail already used the complete equation of the
        # equinoxes before the correction (runtime/api/rise.rs: gast_at_parts).
        # For these explicit native Sun transits, compare exact words rather
        # than adding a second complementary rotation. The LEB transit tail
        # is different. Scope this distinction to the declared corpus modes.
        native_transit = (mode == 'skyfield' and api in ('rise_trans', 'rise_trans_true_hor')
                          and decode(params)[2] in (4, 8))
        if api not in APIS or 'value' not in old or native_transit:
            if different:
                failures.append(dict(case=key, index=index, message='unexpected result change'))
            continue
        if set(old) != set(new) or dump(old['warnings']) != dump(new['warnings']):
            raise ValueError(f'changed outcome metadata: {key} #{index}')
        if configuration != (mode, tier):
            configure(lib, mode, tier)
            configuration = mode, tier
        args = decode(params)
        if dump(outcome(getattr(lib, api), args)) != dump(old):
            raise ValueError(f'published wheel cannot reproduce captured call: {key} #{index}')
        before = decode(old['value'])
        prediction = expected(lib, api, args, before)
        # Preserve the original tuple/list shape in the actual encoded result.
        # The checker consumes JSON-array-shaped control values.
        # Check the exact encoded structure before the numerical comparison:
        # JSON round trips alone cannot distinguish a list from a tuple.
        try:
            if shape(old['value']) != shape(new['value']):
                raise ValueError('encoded shape differs')
            check(api, json.loads(json.dumps(before)), json.loads(json.dumps(prediction)), decode(new['value']))
        except ValueError as error:
            failures.append(dict(case=key, index=index, message=str(error)))
        else:
            successes[key] += 1
    raise ValueError('missing capture trailer')


def profile_configuration(left, right):
    """Return only the declared supported profile and acquisition policy."""
    if dump(left['spec']) != dump(right['spec']) or dump(left['schema']) != '1' or dump(right['schema']) != '1':
        raise ValueError('incompatible capture specs')
    spec = left['spec']
    profile = spec['profile']
    if profile not in ('smoke', 'leb-medium', 'full', 'auto-edge', 'leb-extended-indexed') or spec['iers']:
        raise ValueError('unsupported rotation corpus or IERS configuration')
    modes, tiers, count = PROFILES[profile]
    matrix = spec['matrix']
    if matrix != [list(pair) for pair in itertools.product(modes, tiers)] or spec['expected_count'] != count * len(matrix):
        raise ValueError('unexpected profile matrix')
    if type(spec.get('seed')) is not int or spec['seed'] != SEED:
        raise ValueError('unexpected corpus seed')
    reader = left['build']['leb_reader']
    if reader != right['build']['leb_reader'] or reader not in (None, 'owned', 'indexed'):
        raise ValueError('reader policy differs')
    extended = profile == 'leb-extended-indexed'
    if extended and reader != 'indexed':
        raise ValueError('extended corpus must use indexed reader')
    for key in ('shared_leb_medium', 'apfs_leb_medium'):
        if left['build'][key] or right['build'][key]:
            raise ValueError(f'unsupported acquisition policy: {key}')
    return modes, ('base', 'medium', 'extended') if extended else tiers, reader


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline', type=Path, required=True)
    p.add_argument('--candidate', type=Path, required=True)
    p.add_argument('--wheel', type=Path, required=True)
    p.add_argument('--candidate-wheel', type=Path, help='authenticate the captured candidate archive')
    p.add_argument('--data', type=Path, required=True)
    args = p.parse_args()
    with gzip.open(args.baseline, 'rt') as a, gzip.open(args.candidate, 'rt') as b, tempfile.TemporaryDirectory() as tmp:
        left, right = json.loads(next(a)), json.loads(next(b))
        modes, tiers, reader = profile_configuration(left, right)
        spec = left['spec']
        if args.candidate_wheel is not None:
            record = right['build'].get('wheel') or {}
            if record.get('sha256') != digest(args.candidate_wheel):
                raise ValueError('candidate archive differs from capture')
        matrix = spec['matrix']
        data = Path(tmp)
        inv = prepare(args.data, data, modes, tiers,
                      companions=spec['profile'] in ('full', 'auto-edge', 'leb-extended-indexed'))
        normalize = lambda rows: {k: {x:v for x,v in row.items() if x != 'path'} for k,row in rows.items()}
        if dump(normalize(inv)) != dump(normalize(spec['data'])):
            raise ValueError('staged inventory differs from capture')
        for key in list(os.environ):
            if key.startswith('LIBEPHEMERIS_') or key == 'ASSIST_DIR':
                del os.environ[key]
        if spec.get('assist') is not None:
            prepare_assist(args.data, data, spec['assist'])
            os.environ['ASSIST_DIR'] = str(data / 'assist')
        os.environ.update(LIBEPHEMERIS_DATA_DIR=str(data), LIBEPHEMERIS_CONFIG=str(data/'absent.toml'),
                          LIBEPHEMERIS_ENV_FILE=str(data/'absent.env'))
        if reader is not None:
            os.environ['LIBEPHEMERIS_LEB_READER'] = reader
        import libephemeris as lib
        import erfa
        build = identity(args.wheel)
        if build['wheel']['sha256'] not in PUBLISHED or erfa.__version__ != '2.0.1.5':
            raise ValueError('wrong published wheel or ERFA')
        for key in ('extension_sha256', 'platform', 'machine', 'python', 'release', 'cpu'):
            if build[key] != left['build'][key]:
                raise ValueError(f'control mismatch: {key}')
        for key in ('platform', 'machine', 'python', 'release', 'cpu', 'libc'):
            if left['build'][key] != right['build'][key]:
                raise ValueError(f'candidate platform mismatch: {key}')
        result = replay(lib, map(json.loads, a), map(json.loads, b), canonical_requests(dict(spec, data=inv)))
        expected_configs = {f'{mode}/{tier}': spec['expected_count']//len(matrix) for mode, tier in matrix}
        if result['count'] != spec['expected_count'] or result['configurations'] != expected_configs:
            raise ValueError('incomplete corpus')
        print(json.dumps(dict(result, baseline_sha256=digest(args.baseline), candidate_sha256=digest(args.candidate))))
        if result['failures']:
            raise SystemExit(1)


if __name__ == '__main__':
    main()
