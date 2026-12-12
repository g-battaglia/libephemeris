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
from pathlib import Path

from check_rotation_capture import check_rates, position_result, verified_profile, profile_configuration
from extract_full_changed_rows import rotation_only, changed_rows
from horizon_rotation import APIS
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


def partition(receipt, strict):
    rotation_only(strict)
    if receipt.get('scope') != 'native+stored':
        raise ValueError('combined node receipt required')
    native = indexed(receipt['native_node_rates'], case_key)
    stored = indexed(receipt['stored_node_frames'], case_key)
    failed = indexed(receipt['failures'], case_key)
    unexplained = indexed(strict['failures'], case_key)
    if (len(unexplained) != len(native) + len(stored) + len(failed)
            or set(unexplained) != native.keys() | stored.keys() | failed.keys()):
        raise ValueError('incomplete or overlapping node attribution')
    if any(row['message'] != 'unexpected result change' for row in (*unexplained.values(), *failed.values())):
        raise ValueError('unexpected qualification failure')
    return native, stored, failed, unexplained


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
    native, stored, failed, rotation_failed = partition(receipt, strict_rotation)
    route_packets = {role: load(root / f'routes-{role}.json') for role in ('baseline', 'candidate')}
    routes = {role: indexed(packet['rows'], request_key) for role, packet in route_packets.items()}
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
        profile_configuration(ah, bh)
        spec = verified_profile(ah)
        assert spec['profile'] == 'full'
        assist = ah['spec'].get('assist')
        assert assist, 'full capture must authenticate ASSIST force data'
        assert all(packet.get('assist') == assist for packet in (*route_packets.values(), position_packet, rate_packet))
        assert ah['build']['wheel']['sha256'] == PUBLISHED
        for packet in (receipt, strict_rotation):
            # A capture-only receipt cannot qualify release artifacts.
            assert packet['baseline_wheel_sha256'] == ah['build']['wheel']['sha256']
            assert packet['candidate_wheel_sha256'] == bh['build']['wheel']['sha256']
            assert packet['compared_rows'] == packet['count']
            assert packet['candidate_reexecuted_rows'] == 0
        for role, header in (('baseline', ah), ('candidate', bh)):
            assert route_packets[role]['role'] == role
            assert all(route_packets[role]['build'][field] == header['build'][field]
                       for field in ('wheel', 'extension_sha256', 'platform', 'machine', 'python', 'leb_reader'))
        for packet in (position_packet, rate_packet):
            assert packet['build']['wheel'] == bh['build']['wheel']
            assert packet['build']['leb_reader'] == bh['build']['leb_reader']
        for x, y in changed_rows(a, b, spec, strict_rotation):
            request = x[:5]
            k = dump(request)
            case = (f'{x[0]}/{x[1]}/{x[3]}', x[2])
            count['changed'] += 1
            if case not in rotation_failed:
                assert x[3] in APIS
                count['rotation'] += 1
                continue
            assert k not in seen and case not in used_cases
            seen.add(k)
            used_cases.add(case)
            a0, a1 = x[-1], y[-1]
            assert set(a0) == set(a1) == {'value', 'warnings'} and a0['warnings'] == a1['warnings']
            assert routes['baseline'][k]['result'] == a0 and routes['candidate'][k]['result'] == a1
            v0, f0 = position_result(a0)
            v1, f1 = position_result(a1)
            assert f0 == f1
            assert routes['candidate'][k]['trace'] == routes['baseline'][k]['trace']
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
            assert all(r[k]['trace'].get(str(body)) == 'ASSIST' for r in routes.values())
            used_assist.add(k)
            r = assist_position[k]
            assert tuple(r['actual']) == v1[:3]
            if r['metric'] == 'angle_arcsec':
                assert 0 <= r['residual'] <= 2e-5 and 0 <= r['radius_error_au'] <= 1e-12
            else:
                assert r['metric'] == 'vector_km' and 0 <= r['residual'] <= .0001
            if f1 & 32768:
                assert 0 <= r['site_error_m'] < 5.
            limit = .005 if f1 & 32768 else .0001 if body in (17, 18, 19, 20, 10001) else .3
            assert 0 <= r['origin_error_km'] < limit
            worst[r['metric']] = max(worst[r['metric']], r['residual'])
            if f1 & (128 | 256):  # SPEED3 or SPEED
                rr = assist_rate[k]
                assert tuple(rr['candidate']) == v1 and tuple(rr['control']) == v0
                assert rr['center_error'] == [0., 0., 0.]
                assert rr["flags"] == f1 and rr["source"] == "ASSIST"
                angular, radial = check_rates(rr)
                worst['assist_rate_arcsec_day'] = max(worst['assist_rate_arcsec_day'], angular)
                worst['assist_rate_km_day'] = max(worst['assist_rate_km_day'], radial)
                count['assist_rate'] += 1
            else:
                assert v0[3:] == v1[3:] == (0., 0., 0.)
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
