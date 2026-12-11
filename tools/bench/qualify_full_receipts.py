"""Combine exact full-corpus science receipts without relaxing bitwise comparison.

Generate all-node-qualification.json with check_rotation_capture's opt-in
node gates. Generate changed-route packets from the rotation-only failure
ledger. ASSIST numerical evidence may be reused only when both captured
outcomes and actual serving providers match its authenticated input rows.
"""
import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path

from check_rotation_capture import decode
from common import digest, dump

PUBLISHED = "2fa6c48ca52446d8dd9c3009d91f58faac1851efd50bd19b1ae6fd0122c02bf1"


def indexed(rows, key):
    out = {}
    for row in rows:
        k = key(row)
        if k in out:
            raise ValueError('duplicate evidence row')
        out[k] = row
    return out


def case_key(row):
    return row['case'], row['index']


def request_key(row):
    return dump(row['request'])


def qualify(root, capture, evidence):
    inputs = {}

    def load(path):
        inputs[str(path)] = digest(path)
        return json.loads(path.read_text())

    receipt = load(capture / 'all-node-qualification.json')
    strict_rotation = load(capture / 'rotation-qualification.json')
    for role in ('baseline', 'candidate'):
        path = capture / f'{role}.jsonl.gz'
        inputs[str(path)] = digest(path)
        assert receipt[f'{role}_sha256'] == strict_rotation[f'{role}_sha256'] == inputs[str(path)]
    assert receipt['count'] == strict_rotation['count'] == 2100000
    assert receipt['changes'] == strict_rotation['changes']
    native = indexed(receipt['native_node_rates'], case_key)
    stored = indexed(receipt['stored_node_frames'], case_key)
    failed = indexed(receipt['failures'], case_key)
    rotation_failed = indexed(strict_rotation['failures'], case_key)
    assert not (set(native) & set(stored) or set(native) & set(failed) or set(stored) & set(failed))
    assert set(failed) <= set(rotation_failed)
    assert all(row['message'] == 'unexpected result change' for row in failed.values())
    route_packets = {role: load(root / f'routes-{role}.json') for role in ('baseline', 'candidate')}
    routes = {role: indexed(packet['rows'], request_key) for role, packet in route_packets.items()}
    original_packets = {role: load(evidence / f'routes-{role}.json') for role in ('baseline', 'previous', 'candidate')}
    original = {role: indexed(packet['rows'], request_key) for role, packet in original_packets.items()}
    position_packet = load(evidence / 'assist-position-full.json')
    rate_packet = load(evidence / 'rates-assist-full.json')
    assist_position = indexed(position_packet['rows'], request_key)
    assist_rate = indexed(rate_packet['rows'], request_key)
    assert set(assist_rate) <= set(assist_position)
    seen = set()
    used_assist = set()
    used_cases = set()
    count = Counter()
    worst = Counter()
    with gzip.open(capture / 'baseline.jsonl.gz', 'rt') as a, gzip.open(capture / 'candidate.jsonl.gz', 'rt') as b:
        ah, bh = json.loads(next(a)), json.loads(next(b))
        assert ah['spec'] == bh['spec'] and ah['spec']['profile'] == 'full'
        assist = ah['spec'].get('assist')
        assert assist, 'full capture must authenticate ASSIST force data'
        assert all(packet.get('assist') == assist for packet in (*route_packets.values(), *original_packets.values(), position_packet, rate_packet))
        assert ah['build']['wheel']['sha256'] == PUBLISHED
        for packet in (receipt, strict_rotation):
            # A capture-only receipt cannot qualify release artifacts.
            assert packet['baseline_wheel_sha256'] == ah['build']['wheel']['sha256']
            assert packet['candidate_wheel_sha256'] == bh['build']['wheel']['sha256']
            assert packet['compared_rows'] == packet['count']
            assert packet['candidate_reexecuted_rows'] == 0
        for role, header in (('baseline', ah), ('candidate', bh)):
            assert all(route_packets[role]['build'][field] == header['build'][field]
                       for field in ('wheel', 'extension_sha256', 'platform', 'machine', 'python'))
        assert original_packets['baseline']['build']['wheel']['sha256'] == PUBLISHED
        for left, right in zip(a, b, strict=True):
            if left == right:
                continue
            x, y = map(json.loads, (left, right))
            assert not isinstance(x, dict) and x[:5] == y[:5]
            request = x[:5]
            k = dump(request)
            case = (f'{x[0]}/{x[1]}/{x[3]}', x[2])
            count['changed'] += 1
            if case not in rotation_failed:
                assert case not in failed
                count['rotation'] += 1
                continue
            assert k not in seen and case not in used_cases
            seen.add(k)
            used_cases.add(case)
            a0, a1 = x[-1], y[-1]
            assert set(a0) == set(a1) == {'value', 'warnings'} and a0['warnings'] == a1['warnings']
            assert routes['baseline'][k]['result'] == a0 and routes['candidate'][k]['result'] == a1
            v0, f0 = decode(a0['value'])
            v1, f1 = decode(a1['value'])
            assert f0 == f1 and len(v0) == len(v1) == 6 and all(math.isfinite(v) for v in v0 + v1)
            body = request[4]['tuple'][1]
            if body == 11:
                is_native = case in native
                assert is_native or case in stored
                provider = 'Skyfield' if is_native else 'LEB'
                assert all(r[k]['trace'].get(str(body)) == provider for r in routes.values())
                row = (native if is_native else stored)[case]
                residual = row['residual_arcsec_day']
                assert 0 <= residual <= (6e-5 if is_native else 2e-5)
                assert v0[:3] == v1[:3]
                name = 'native_node' if is_native else 'stored_node_frame'
                worst[f'{name}_arcsec_day'] = max(worst[f'{name}_arcsec_day'], residual)
                count[name] += 1
                continue
            # No general exception for ASSIST. Every otherwise unexplained
            # row must match an independently checked numerical result.
            assert case in failed and k in assist_position
            assert all(r[k]['trace'].get(str(body)) == 'ASSIST' for r in (*routes.values(), *original.values()))
            assert original['baseline'][k]['result'] == a0 and original['candidate'][k]['result'] == a1
            used_assist.add(k)
            r = assist_position[k]
            assert tuple(r['actual']) == v1[:3]
            if r['metric'] == 'angle_arcsec':
                assert 0 <= r['residual'] <= 2e-5 and 0 <= r['radius_error_au'] <= 1e-12
            else:
                assert r['metric'] == 'vector_km' and 0 <= r['residual'] <= .0001
            if r['site_error_m'] is not None:
                assert 0 <= r['site_error_m'] < 5.
            if r['barycentric_origin_error_km'] is not None:
                assert 0 <= r['barycentric_origin_error_km'] < .3
            worst[r['metric']] = max(worst[r['metric']], r['residual'])
            prev = original['previous'][k]['result']
            pv, pf = decode(prev['value'])
            assert pf == f1 and prev['warnings'] == a1['warnings']
            if k in assist_rate:
                rr = assist_rate[k]
                assert tuple(rr['candidate']) == v1 and tuple(rr['control']) == pv and pv[:3] == v1[:3] and pv[5] == v1[5]
                assert all(z == 0 for z in rr['center_error'])
                residuals = [abs(v)*3600 for ref in rr['references'] for v in ref['residual'][:2]]
                assert residuals and all(math.isfinite(v) and v < .001 for v in residuals)
                worst['assist_rate_arcsec_day'] = max(worst['assist_rate_arcsec_day'], max(residuals))
                count['assist_rate'] += 1
            else:
                assert prev == a1 and v0[3:] == v1[3:]
            count['assist_position'] += 1
    assert used_cases == set(rotation_failed)
    assert all(set(r) == seen for r in routes.values())
    assert used_assist == set(assist_position) and count['assist_rate'] == len(assist_rate)
    assert count['changed'] == sum(receipt['changes'].values())
    assert count['changed'] == sum(count[name] for name in ('rotation', 'native_node', 'stored_node_frame', 'assist_position'))
    return dict(status='scientifically_attributed',
                scope='exact full data-v4 capture, model-relative checks; not physical uncertainty or release approval',
                calls=receipt['count'], counts=dict(count), max_residuals=dict(worst),
                inputs=inputs, captured_wheel=bh['build']['wheel'],
                replayed_candidate_wheel=route_packets['candidate']['build']['wheel'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path, help='directory with the actual changed-route packets')
    parser.add_argument('--capture', type=Path, help='full capture directory (default ROOT/final-full)')
    parser.add_argument('--assist-evidence', type=Path, help='ASSIST oracles and exact route packets (default ROOT)')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = qualify(args.root, args.capture or args.root/'final-full', args.assist_evidence or args.root)
    with args.output.open('x', encoding='utf-8') as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(json.dumps({k: v for k, v in result.items() if k != 'inputs'}))


if __name__ == '__main__':
    main()
