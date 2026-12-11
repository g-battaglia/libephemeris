"""Replay a canonical captured request sequence against an explicit local LEB group.

Use a fresh process per group, same installed wheel, tier, acquisition policy,
and exact original requests. The old and new data profiles must not generate
separate request sequences from their different coverage inventories.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
from pathlib import Path

from bitdiff import outcome, POSITION
from check_rotation_capture import decode
from common import configure, dump, identity, SITE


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
    primary = args.primary.resolve(strict=True)
    from common import clear_engine_environment
    clear_engine_environment()
    os.environ.update(LIBEPHEMERIS_DATA_DIR=str(primary.parent),
                      LIBEPHEMERIS_CONFIG=str(primary.parent / "absent.toml"),
                      LIBEPHEMERIS_ENV_FILE=str(primary.parent / "absent.env"),
                      LIBEPHEMERIS_LEB_READER=args.reader)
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
        header=json.loads(next(source))
        print(dump({'scope':'same-wheel explicit local group canonical-request replay', 'tier':args.tier,
                    'mode':args.mode,'reader':args.reader,'primary':primary.name,'build':identity(args.wheel),
                    'input_spec':header['spec'],'inventory':inventory,'owners':owners}), file=output)
        for line in source:
            row=json.loads(line)
            if not isinstance(row,list) or row[:2] != [args.mode,args.tier]:
                continue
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
