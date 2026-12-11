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
import math
import os
from pathlib import Path
import struct
import tempfile

from bitdiff import outcome, PROFILES, SEED, requests, encode, dump
from check_apparent_rotation import PUBLISHED, check
from common import configure, identity, prepare, prepare_assist, digest, SITE, KERNELS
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


def stored_node_frame_delta(lib, source, tt, flags, before, after, *, native=False):
    """Predict the change of the legacy stored tangent's output frame.

    The unframed state and selected nutation come from the authenticated
    published wheel. ERFA supplies independent long-term pole rotations.
    This is a differential frame check, not a qualification of the old
    angular polynomial as an osculating orbit.
    """
    import erfa
    import numpy as np

    def unit(lon, lat):
        l, b = map(math.radians, (lon, lat))
        return np.array([math.cos(b)*math.cos(l), math.cos(b)*math.sin(l), math.sin(b)])

    def angles(vector):
        x, y, z = vector
        return np.array([math.degrees(math.atan2(y, x)) % 360,
                         math.degrees(math.atan2(z, math.hypot(x, y)))])

    def eps(epoch):
        year = 2000 + (epoch-2451545.)/365.25
        return math.acos(np.clip(np.dot(erfa.ltpequ(year), erfa.ltpecl(year)), -1, 1))

    def spherical_rate(state):
        if flags & lib.FLG_XYZ:
            lon, lat = map(math.radians, angles(state[:3]))
            east = np.array([-math.sin(lon), math.cos(lon), 0.])
            north = np.array([-math.sin(lat)*math.cos(lon), -math.sin(lat)*math.sin(lon), math.cos(lat)])
            radius = math.hypot(*state[:3])
            if radius <= 0.0 or abs(math.cos(lat)) < 1e-12:
                raise ValueError('singular stored node direction')
            return np.array([math.degrees(np.dot(state[3:], east)/(radius*math.cos(lat))),
                             math.degrees(np.dot(state[3:], north)/radius),
                             np.dot(state[:3], state[3:])/radius])
        rate = np.array(state[3:])
        if flags & lib.FLG_RADIANS:
            rate[:2] = np.degrees(rate[:2])
        return rate

    nonut = bool(flags & (lib.FLG_NONUT | lib.FLG_J2000)) or bool(flags & lib.FLG_SIDEREAL and flags & lib.FLG_EQUATORIAL)
    raw = flags & ~(lib.FLG_EQUATORIAL | lib.FLG_J2000 | lib.FLG_RADIANS | lib.FLG_XYZ | lib.FLG_SIDEREAL | lib.FLG_NONUT)
    if nonut:
        raw |= lib.FLG_NONUT
    token = lib.start_tracing()
    try:
        base, _ = source.calc(tt, lib.TRUE_NODE, raw)
        provider = lib.get_trace_results().get(lib.TRUE_NODE)
    finally:
        token.reset()
    if provider != ('Skyfield' if native else 'LEB'):
        return None
    if not np.isfinite([base, before, after]).all():
        raise ValueError('nonfinite stored node state')

    def mapped(offset, moving, state=base, *, precess=True, equatorial=True):
        epoch = tt + offset
        ray = unit(state[0]+offset*state[3], state[1]+offset*state[4])
        if precess and flags & lib.FLG_J2000:
            year = 2000 + (epoch-2451545.)/365.25
            rotation = erfa.ltp(2000.) @ erfa.ltp(year).T @ erfa.rx(-eps(epoch), np.eye(3))
            ray = erfa.rx(eps(2451545.), rotation) @ ray
        if equatorial and flags & lib.FLG_EQUATORIAL:
            if flags & lib.FLG_J2000:
                obliquity = math.radians(84381.406/3600)
            else:
                time = epoch if moving else tt
                deps = 0. if nonut else source.calc(time, lib.ECL_NUT, 0)[0][3]
                obliquity = eps(time) + math.radians(deps)
            ray = erfa.rx(-obliquity, np.eye(3)) @ ray
        return angles(ray)

    def delta(a, b):
        return np.array([math.remainder(a[0]-b[0], 360.), a[1]-b[1]])

    new_state = np.array(base)
    if native:
        # Reconstruct the new ordinary native stencil from the published
        # no-speed geometric place. Explicit SPEED3 keeps its old stencil.
        if not raw & lib.FLG_SPEED3:
            step = 1/4096
            plain = raw & ~lib.FLG_SPEED
            samples = []
            for offset in (-step, step):
                token = lib.start_tracing()
                try:
                    sample = source.calc(tt+offset, lib.TRUE_NODE, plain)[0]
                    if lib.get_trace_results().get(lib.TRUE_NODE) != 'Skyfield':
                        raise ValueError('native node stencil changed provider')
                    samples.append(sample)
                finally:
                    token.reset()
            new_state[3:5] = delta(samples[1], samples[0])/(2*step)
            new_state[5] = (samples[1][2]-samples[0][2])/(2*step)
        # The published native map uses a half-day precession derivative
        # followed by a fixed-obliquity spherical Jacobian.
        old_state = np.array(base)
        if flags & lib.FLG_J2000:
            old_state[:2] = mapped(0., False, equatorial=False)
            old_state[3:5] = delta(mapped(.5, False, equatorial=False),
                                   mapped(-.5, False, equatorial=False))
        if flags & lib.FLG_EQUATORIAL:
            h = 1/4096
            old_rate = delta(mapped(h, False, old_state, precess=False),
                             mapped(-h, False, old_state, precess=False))/(2*h)
        else:
            old_rate = old_state[3:5]
    else:
        old_rate = delta(mapped(.001, False), mapped(-.001, False))/.002
    # Independent smaller-grid projection of the varying frame.
    h = 1/512
    new_rate = (8*delta(mapped(h, True, new_state), mapped(-h, True, new_state))
                - delta(mapped(2*h, True, new_state), mapped(-2*h, True, new_state)))/(12*h)
    actual_delta = spherical_rate(after) - spherical_rate(before)
    residual = float(np.max(np.abs(new_rate-old_rate-actual_delta[:2]))*3600)
    radial_error = abs(actual_delta[2]-(new_state[5]-base[5]))
    if not math.isfinite(residual) or residual > (6e-5 if native else 2e-5) or radial_error > (1e-12 if native else 1e-15):
        raise ValueError(f'stored node frame delta mismatch: {residual:.9g} arcsec/day')
    return residual


def replay(lib, left, right, canonical=None, *, node_data=None, native_nodes=False):
    coverage, changed, successes = Counter(), Counter(), Counter()
    baseline_calls = Counter()
    request_counts = Counter()
    configuration = None
    node_context = None
    node_rows = []
    native_rows = []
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
            result = dict(count=total, changes=dict(changed), replayed=dict(successes), failures=failures,
                          configurations=dict(request_counts), compared_rows=total,
                          baseline_reexecuted_rows=sum(baseline_calls.values()),
                          baseline_reexecuted_by_api=dict(baseline_calls), candidate_reexecuted_rows=0)
            if node_data is not None:
                result['stored_node_frames'] = node_rows
            if native_nodes:
                result['native_node_rates'] = native_rows
            return result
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
        # This optional oracle has a separate scope from rotation-only
        # replay. The legacy unframed tangent and angular place are required
        # to stay unchanged; only its two projected angular rates may differ.
        if (node_data is not None and (mode in ('leb', 'auto') or native_nodes)
                and api in ('calc', 'calc_ut', 'context.calc', 'context.calc_ut')
                and 'value' in old):
            epoch, body, flags = decode(params)
            if (body == lib.TRUE_NODE and flags & lib.FLG_SPEED
                    and (flags & (lib.FLG_J2000 | lib.FLG_EQUATORIAL) or native_nodes)
                    and any(decode(old['value'])[0])):
                if configuration != (mode, tier):
                    configure(lib, mode, tier)
                    configuration = mode, tier
                    node_context = None
                if api.startswith('context.'):
                    if node_context is None:
                        node_context = lib.EphemerisContext(str(node_data), KERNELS[tier])
                        node_context.set_topo(*SITE)
                    source = node_context
                else:
                    source = lib
                tt = sum(source.get_timescale().ut1_jd(epoch)) if api.endswith('_ut') else epoch
                name = api.removeprefix('context.')
                baseline_calls[key] += 1
                if dump(outcome(getattr(source, name), decode(params))) != dump(old):
                    raise ValueError(f'published node call differs: {key} #{index}')
                try:
                    if (set(old) != set(new) or dump(old['warnings']) != dump(new['warnings'])
                            or shape(old['value']) != shape(new['value'])):
                        raise ValueError('stored node outcome metadata changed')
                    before, returned = decode(old['value'])
                    after, actual = decode(new['value'])
                    if dump(encode(before[:3])) != dump(encode(after[:3])) or returned != actual:
                        raise ValueError('stored node place or flags changed')
                    residual = None
                    ledger = node_rows
                    if flags & (lib.FLG_J2000 | lib.FLG_EQUATORIAL):
                        residual = stored_node_frame_delta(lib, source, tt, flags, before, after)
                    if residual is None and native_nodes:
                        residual = stored_node_frame_delta(lib, source, tt, flags, before, after, native=True)
                        ledger = native_rows
                    if residual is not None:
                        ledger.append(dict(case=key, index=index, tt=tt, flags=flags,
                                           residual_arcsec_day=residual))
                        successes[key] += 1
                        continue
                except ValueError as error:
                    failures.append(dict(case=key, index=index, message=str(error)))
                    continue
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
            node_context = None
        args = decode(params)
        baseline_calls[key] += 1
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


def authenticate_candidate_archive(header, archive):
    """Bind the candidate capture to the supplied archive; do not claim a replay."""
    actual = digest(archive)
    record = header['build'].get('wheel') or {}
    if record.get('sha256') != actual:
        raise ValueError('candidate archive differs from capture')
    return actual


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline', type=Path, required=True)
    p.add_argument('--candidate', type=Path, required=True)
    p.add_argument('--wheel', type=Path, required=True)
    p.add_argument('--candidate-wheel', type=Path, required=True,
                   help='authenticate the captured candidate archive (not a candidate execution)')
    p.add_argument('--data', type=Path, required=True)
    p.add_argument('--stored-node-frames', action='store_true',
                   help='also qualify the legacy stored true-node frame derivative')
    p.add_argument('--native-node-rates', action='store_true',
                   help='also qualify native geometric node stencils and output rates')
    args = p.parse_args()
    with gzip.open(args.baseline, 'rt') as a, gzip.open(args.candidate, 'rt') as b, tempfile.TemporaryDirectory() as tmp:
        left, right = json.loads(next(a)), json.loads(next(b))
        modes, tiers, reader = profile_configuration(left, right)
        spec = left['spec']
        candidate_sha = authenticate_candidate_archive(right, args.candidate_wheel)
        matrix = spec['matrix']
        data = Path(tmp)
        inv = prepare(args.data, data, modes, tiers,
                      companions=spec['profile'] in ('full', 'auto-edge', 'leb-extended-indexed'))
        normalize = lambda rows: {k: {x:v for x,v in row.items() if x != 'path'} for k,row in rows.items()}
        if dump(normalize(inv)) != dump(normalize(spec['data'])):
            raise ValueError('staged inventory differs from capture')
        from common import clear_engine_environment
        clear_engine_environment()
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
        result = replay(lib, map(json.loads, a), map(json.loads, b), canonical_requests(dict(spec, data=inv)),
                        node_data=data if args.stored_node_frames or args.native_node_rates else None,
                        native_nodes=args.native_node_rates)
        expected_configs = {f'{mode}/{tier}': spec['expected_count']//len(matrix) for mode, tier in matrix}
        if result['count'] != spec['expected_count'] or result['configurations'] != expected_configs:
            raise ValueError('incomplete corpus')
        print(json.dumps(dict(result, baseline_sha256=digest(args.baseline),
                              candidate_sha256=digest(args.candidate),
                              baseline_wheel_sha256=build['wheel']['sha256'],
                              candidate_wheel_sha256=candidate_sha), allow_nan=False))
        if result['failures']:
            raise SystemExit(1)


if __name__ == '__main__':
    main()
