# SPDX-License-Identifier: AGPL-3.0
"""Check a paired center-file availability experiment, not absolute accuracy."""
import argparse
import json
from pathlib import Path
import re


def compare(present, absent):
    if present.get('center_file') is not True or absent.get('center_file') is not False:
        raise ValueError('expected present/absent controls in that order')
    for key in ('mode', 'count', 'seed', 'requested_flags', 'hashes', 'versions', 'extension_sha256'):
        if present[key] != absent[key]:
            raise ValueError(f'not a matched pair: {key}')
    mode, count = present['mode'], present['count']
    if mode not in ('skyfield', 'leb') or count < 10000:
        raise ValueError('expected a qualified corpus size and known mode')
    groups = [(body, covered) for body in range(10) for covered in ((None,) if body < 5 else (True, False))]
    totals = [0]*10
    for a, b, (body, covered) in zip(present['rows'], absent['rows'], groups, strict=True):
        if (a['body'] != body or b['body'] != body or a.get('center_covered') is not covered or
                b.get('center_covered') is not covered or a['count'] != b['count'] or a['count'] <= 0):
            raise ValueError('unpaired or missing body/coverage group')
        for row in (a, b):
            if not re.fullmatch('[a-f0-9]{64}', row['state_sha256']):
                raise ValueError('invalid state digest')
        totals[body] += a['count']
        # Every component of every epoch must keep its bits in invariant
        # groups. A changing digest proves some change, not that every center
        # correction is right: inspect both reference residuals independently.
        changed = a['state_sha256'] != b['state_sha256']
        if changed != (mode == 'skyfield' and covered is True):
            raise ValueError(f'{mode} body {body}: unexpected response to optional center image')
    if totals != [count]*10:
        raise ValueError('incomplete epoch counts')
    return dict(mode=mode, availability_groups=len(groups), states_per_configuration=sum(totals))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('present', type=Path)
    parser.add_argument('absent', type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(json.loads(args.present.read_bytes()), json.loads(args.absent.read_bytes()))))
