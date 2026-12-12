"""Strictly compare aligned same-wheel local group profiles.

Only the independently declared node and asteroid channels may differ.
This gate identifies scope and retains every changed row; it is not a
numerical oracle for the changed channels or a generic bitwise waiver.
"""
from __future__ import annotations

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path, PureWindowsPath
import re

from check_rotation_capture import canonical_requests, decode, position_result, verified_profile
from common import ROOT, dump


def expected_group(tier, *, node=False, belt=False):
    """Pinned membership and body ranges, not a group inferred from results."""
    data = ROOT / 'core/data/leb2'
    local = json.loads((data / 'local-groups-v1.json').read_text())
    v4 = json.loads((data / 'data-v4-manifest.json').read_text())['files']
    prefix = tier
    if node or belt:
        names = [name for name, spec in local['groups'].items()
                 if spec == {'tier': tier, 'node': node, 'belt': belt}]
        if len(names) != 1:
            raise ValueError('no unique pinned group for requested comparison')
        prefix = names[0]
    files = {}
    if node:
        spec = local['nodes'][tier]
        files[f'{prefix}_node.leb2'] = (spec['bytes'], {'11': spec['domain_tt']})
    for kind in ('core', 'apogee', 'asteroids', 'exotics'):
        original = v4[f'{tier}_{kind}.leb2']
        ranges = dict(original['body_ranges'])
        size = original['size']
        if kind == 'asteroids' and belt:
            spec = local['belt']
            size = spec['bytes']
            ranges.update({str(body): spec['domain_tt'] for body in spec['bodies']})
        files[f'{prefix}_{kind}.leb2'] = (size, ranges)
    owners = {}
    for name, (_, ranges) in files.items():
        for body, domain in ranges.items():
            if body in ('11', '17', '18', '19', '20'):
                owners.setdefault(body, {'name': name, 'domain_tt': domain})
    return f'{prefix}_core.leb2', files, owners


def validate_group_header(header, *, node=False, belt=False):
    primary, files, owners = expected_group(header['tier'], node=node, belt=belt)
    if header.get('primary') != primary:
        raise ValueError('capture primary is not the requested pinned group')
    inventory = header.get('inventory') or {}
    if (inventory.get('ready') is not True or inventory.get('precision_tier') != header['tier']
            or inventory.get('mode') != header['mode'] or inventory.get('network_policy_effective') != 'sealed'):
        raise ValueError('capture has no ready sealed inventory for its configuration')
    actual = {}
    for row in inventory['files']:
        name = row['name']
        if name in actual or name != PureWindowsPath(row['path']).name or row.get('reviewed') is not True:
            raise ValueError('duplicate or unreviewed inventory member')
        ranges = {str(b['body_id']): [b['jd_start'], b['jd_end']] for b in row['bodies']}
        if len(ranges) != len(row['bodies']):
            raise ValueError('duplicate inventory body')
        actual[name] = (row['size_bytes'], ranges)
    if actual != files:
        raise ValueError('inventory does not match the pinned group members and ranges')
    if node and next(iter(actual)) != next(iter(files)):
        raise ValueError('C1 node overlay is not first in the serving inventory')
    if header.get('owners') != owners:
        raise ValueError('body-owner receipt does not match the expected group')


def expected_requests(header):
    spec = verified_profile({'schema': 1, 'spec': header['input_spec'], 'build': header['source_build']})
    pair = [header['mode'], header['tier']]
    if pair not in spec['matrix'] or not re.fullmatch('[a-f0-9]{64}', header['source_sha256']):
        raise ValueError('invalid source profile')
    return canonical_requests(dict(spec, matrix=[pair]))


def compare(old: Path, new: Path, *, node: bool, belt: bool) -> dict:
    affected = ({11} if node else set()) | ({17, 18, 19, 20} if belt else set())
    changed = []
    failures = []
    count = 0
    kinds = Counter()
    # The public numbered-asteroid spelling 10001 is Ceres. Require exact
    # equality to the matching named-body request in both captures.
    ceres = {}
    with gzip.open(old, 'rt') as left, gzip.open(new, 'rt') as right:
        first, second = json.loads(next(left)), json.loads(next(right))
        if not (node or belt):
            raise ValueError('declare the specific node and/or belt comparison')
        validate_group_header(first)
        validate_group_header(second, node=node, belt=belt)
        for key in ('tier', 'mode', 'reader', 'input_spec', 'source_sha256', 'source_build'):
            if dump(first.get(key)) != dump(second.get(key)):
                raise ValueError(f'incompatible group captures: {key}')
        if first['reader'] not in ('indexed', 'owned') or any(
                h['build'].get('leb_reader') != first['reader'] for h in (first, second)):
            raise ValueError('reader differs from acquisition policy')
        for key in ('wheel', 'extension_sha256', 'platform', 'machine', 'python'):
            if not first['build'].get(key) or first['build'][key] != second['build'].get(key):
                raise ValueError(f'different builds: {key}')
        requests = expected_requests(first)
        trailer = False
        for a, b in zip(left, right, strict=True):
            x, y = map(json.loads, (a, b))
            if trailer:
                raise ValueError('rows after capture trailer')
            if isinstance(x, dict):
                if not count or dump(x) != dump(y) or dump(x) != dump({'count': count}) or next(requests, None) is not None:
                    raise ValueError('invalid capture trailer or count')
                trailer = True
                continue
            if len(x) != 7 or len(y) != 7 or dump(x[:5]) != dump(y[:5]) or dump(x[:5]) != dump(next(requests, None)):
                raise ValueError('noncanonical request')
            count += 1
            api = x[3]
            params = decode(x[4])
            body = params[1] if api in ('calc', 'calc_ut', 'context.calc', 'context.calc_ut') else None
            if body is not None:
                for row in (x, y):
                    if 'value' in row[5]:
                        position_result(row[5])
            if belt and body == 17:
                ceres[(api, params[0], params[2])] = (x[5], y[5], x[6].get('17'), y[6].get('17'))
            alias = belt and body == 10001
            if alias and ceres.get((api, params[0], params[2])) != (x[5], y[5], x[6].get('10001'), y[6].get('10001')):
                failures.append({'index': x[2], 'api': api, 'reason': 'alias differs from named Ceres'})
            if dump(x[5:]) == dump(y[5:]):
                continue
            changed.append((x, y))
            kinds[f'{api}:{body}'] += 1
            if (body not in affected and not alias) or x[5]['warnings'] != y[5]['warnings']:
                failures.append({'index': x[2], 'api': api, 'reason': 'unexpected body/api/warning change'})
                continue
            if ('value' in x[5]) != ('value' in y[5]) or ('error' in x[5]) != ('error' in y[5]):
                failures.append({'index': x[2], 'api': api, 'reason': 'unclassified outcome change'})
                continue
            if 'error' in x[5] and x[5] != y[5]:
                failures.append({'index': x[2], 'api': api, 'reason': 'unclassified error change'})
                continue
            if 'value' in x[5] and 'value' in y[5]:
                before, old_flags = decode(x[5]['value'])
                after, new_flags = decode(y[5]['value'])
                if len(before) != 6 or len(after) != 6 or old_flags != new_flags:
                    failures.append({'index': x[2], 'api': api, 'reason': 'unexpected result shape/flags'})
            # A new stored channel may replace the requested body's old
            # fallback, not the source of any auxiliary calculation. Compare
            # presence as well as values; deleting or adding a trace key is
            # not evidence of a legitimate provider transition.
            key = str(body)
            allowed_before = {'Keplerian'} if body in (17, 18, 19, 20, 10001) else set()
            if first['mode'] == 'auto' and body == 11:
                allowed_before.add('Skyfield')
            allowed = ('value' in x[5] and 'value' in y[5]
                       and x[6].get(key) in allowed_before and y[6].get(key) == 'LEB')
            expected_trace = dict(x[6])
            if allowed:
                expected_trace[key] = 'LEB'
            if expected_trace != y[6]:
                failures.append({'index': x[2], 'api': api, 'reason': 'unexpected provider transition'})
            if 'value' in y[5] and y[6].get(key) != 'LEB':
                failures.append({'index': x[2], 'api': api, 'reason': 'changed success not served by LEB'})
        if not trailer:
            raise ValueError('incomplete capture: missing trailer or rows')
    return {**{k: second[k] for k in ('reader', 'tier', 'mode', 'primary', 'build', 'source_sha256')},
            'count': count, 'changes': len(changed), 'kinds': dict(kinds), 'failures': failures, 'rows': changed}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('old', type=Path)
    parser.add_argument('new', type=Path)
    parser.add_argument('--node', action='store_true')
    parser.add_argument('--belt', action='store_true')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    report = compare(args.old, args.new, node=args.node, belt=args.belt)
    with args.output.open('x', encoding='utf-8') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
    print(json.dumps({k:v for k,v in report.items() if k != 'rows'}, allow_nan=False))
    if report['failures']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
