"""Differentiate the actual served node coordinates at changed canonical rows.

This is the position/rate consistency check, complementary to the independent
DE440/441 geometric reference. Sample at TT, even for original UT requests,
and preserve the original frame, units, and center flags.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from check_rotation_capture import decode
from common import configure, SITE, identity


def speed_requested(eph, ret, value):
    if ret & (eph.FLG_SPEED | eph.FLG_SPEED3):
        return True
    if any(value[3:]):
        raise ValueError('node velocity without a speed request')
    return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--receipt', type=Path, required=True)
    parser.add_argument('--primary', type=Path, required=True)
    parser.add_argument('--tier', choices=('base','medium','extended'), required=True)
    args = parser.parse_args()
    from common import local_primary
    packet = json.loads(args.receipt.read_text())
    if packet['failures'] or packet['tier'] != args.tier or packet['primary'] != args.primary.name:
        raise ValueError('invalid receipt or selected group')
    primary = local_primary(args.primary, packet['reader'])
    import libephemeris as eph

    build = identity()
    if build['extension_sha256'] != packet['build']['extension_sha256'] or build['leb_reader'] != packet['reader']:
        raise ValueError('replay build differs')
    configure(eph, packet['mode'], args.tier)
    eph.set_leb_file(str(primary))
    context = eph.EphemerisContext(ephe_path=str(primary.parent))
    context.set_leb_file(str(primary)); context.set_topo(*SITE)
    report=[]
    for old,new in packet['rows']:
        epoch,body,flags=decode(old[4]); value,ret=decode(new[5]['value'])
        if body != eph.TRUE_NODE:
            continue
        source=context if old[3].startswith('context.') else eph
        tt=epoch+eph.deltat(epoch) if old[3].endswith('_ut') else epoch
        if not speed_requested(eph, ret, value):
            continue
        plain=flags&~(eph.FLG_SPEED|eph.FLG_SPEED3)
        def sample(t):
            token=eph.start_tracing()
            try:
                x,_=source.calc(t,body,plain)
                assert eph.get_trace_results().get(body)=='LEB'
                return np.array(x[:3])
            finally:
                token.reset()
        center=sample(tt)
        assert tuple(center)==tuple(value[:3])
        period=2*math.pi if ret&eph.FLG_RADIANS else 360.
        def delta(a,b):
            d=a-b
            if not ret&eph.FLG_XYZ:
                d[0]=math.remainder(d[0],period)
            return d
        errors=[]
        for h in (1/128,1/256):
            a,b,c,d=[sample(tt+i*h) for i in (-2,-1,1,2)]
            numerical=(8*delta(c,b)-delta(d,a))/(12*h)
            residual=numerical-np.array(value[3:])
            if ret&eph.FLG_XYZ:
                angular=np.linalg.norm(residual)/np.linalg.norm(center)*206264.806247
            else:
                angular=max(abs(residual[:2]))*(206264.806247 if ret&eph.FLG_RADIANS else 3600)
                assert abs(residual[2]) < 1e-10
            errors.append(float(angular))
        report.append(dict(index=old[2],tt=tt,flags=flags,residual_arcsec_day=max(errors)))
    assert report
    maximum=max(r['residual_arcsec_day'] for r in report)
    print(json.dumps(dict(tier=args.tier,count=len(report),max_residual_arcsec_day=maximum,rows=report),allow_nan=False))
    assert maximum<=6e-5


if __name__=='__main__':
    main()
