"""Replay a canonical captured request sequence against an explicit local LEB group.

Use a fresh process per group, same installed wheel, tier, acquisition policy,
and exact original requests. The old and new data profiles must not generate
separate request sequences from their different coverage inventories.
"""
from __future__ import annotations

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

from bitdiff import outcome, POSITION
from check_rotation_capture import canonical_requests, decode, verified_profile
from common import configure, dump, identity, SITE, digest


def source_requests(source, spec, mode, tier):
    coverage = Counter()
    for expected in canonical_requests(spec):
        row = json.loads(next(source, 'null'))
        if not isinstance(row, list) or len(row) != 6 or dump(row[:5]) != dump(expected):
            raise ValueError('request differs from canonical source corpus')
        coverage[f'{row[0]}/{row[1]}/{row[3]}'] += 1
        if row[:2] == [mode, tier]:
            yield row
    trailer = {'count': spec['expected_count'], 'coverage': dict(coverage)}
    if dump(json.loads(next(source, 'null'))) != dump(trailer) or next(source, None) is not None:
        raise ValueError('invalid source trailer')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--requests", type=Path, required=True)
    parser.add_argument("--primary", type=Path, required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--tier", choices=("base", "medium", "extended"), required=True)
    parser.add_argument("--mode", choices=("leb", "auto"), default="leb")
    parser.add_argument("--reader", choices=("owned", "indexed"), default="indexed")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    from common import local_primary
    primary = local_primary(args.primary, args.reader)
    import libephemeris as eph

    configure(eph, args.mode, args.tier)
    eph.set_leb_file(str(primary))
    inventory = eph.get_leb_inventory()
    if not inventory['ready'] or not all(row['reviewed'] for row in inventory['files']):
        raise ValueError('selected group inventory is not authenticated and ready')
    # Bind the selected owner to the actual coverage API, not just a name
    # inferred from the path supplied by the caller.
    owners = {}
    for body in (11, 17, 18, 19, 20):
        coverage = eph.get_body_coverage(body, 2451545.0)
        if not coverage.reviewed or not coverage.data_file or not coverage.contains(2451545.0):
            raise ValueError(f'no reviewed selected LEB owner for body {body}')
        owners[str(body)] = {'name': Path(coverage.data_file).name,
                             'domain_tt': [coverage.jd_start, coverage.jd_end]}
    ctx = eph.EphemerisContext(ephe_path=str(primary.parent))
    ctx.set_leb_file(str(primary)); ctx.set_topo(*SITE)
    context_apis = {api:getattr(ctx, api.removeprefix('context.')) for api in POSITION if api.startswith('context.')}
    count=0
    with gzip.open(args.requests, 'rt') as source, args.output.open('xb') as raw, gzip.open(raw, 'wt') as output:
        header = json.loads(next(source))
        spec = verified_profile(header)
        if [args.mode, args.tier] not in spec['matrix']:
            raise ValueError('requested configuration absent from source')
        print(dump({'scope':'same-wheel explicit local group canonical-request replay', 'tier':args.tier,
                    'mode':args.mode,'reader':args.reader,'primary':primary.name,'build':identity(args.wheel),
                    'source_sha256':digest(args.requests), 'source_build':header['build'],
                    'input_spec':spec,'inventory':inventory,'owners':owners}), file=output)
        for row in source_requests(source, spec, args.mode, args.tier):
            api=row[3]; params=decode(row[4]); assert row[2]==count
            fn=context_apis[api] if api.startswith('context.') else getattr(eph,api)
            token=eph.start_tracing()
            try:
                result=outcome(fn,params)
                trace=eph.get_trace_results()
            finally:
                token.reset()
            print(dump([*row[:5],result,trace]), file=output)
            count+=1
        expected=header['spec']['expected_count']//len(header['spec']['matrix'])
        assert count==expected,(count,expected)
        print(dump({'count':count}), file=output)
    print(primary.name,args.mode,args.tier,args.reader,count)


if __name__=='__main__':
    main()
