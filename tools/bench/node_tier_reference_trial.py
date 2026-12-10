# SPDX-License-Identifier: AGPL-3.0
"""Compare stored longitude with two independent frame/clock reference models.

The Vondrak/Circular179 reference matches the documented producer convention;
IAU 2006/ERFA TDB is a modern cross-check, not a long-term precession model.
No replacement coefficients or runtime changes are made here.
"""
import argparse
import json
from pathlib import Path

import erfa
import numpy as np
from jplephem.spk import SPK
from scientific_check import digest, orbit, summary


PINS = {
    'base': ('de440s.bsp', 'c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2', (2396757.5,2506332.5)),
    'medium': ('de440.bsp', 'a4ce9bf9b3282becc9f4b2ac3cebe03a2ae7599981aabd7265fd8482fff7c4b5', (2287184.5,2688953.5)),
    'extended': ('de441.bsp', '9a824e6a8ce3d39f8a513b17278ff7b7ad226f964c76d2019b0a51d8808d6ff5', (-3100015.5,8000016.5)),
}


def clock(whole, fraction):
    """USNO Circular 179, equation 2.6, and its analytic TT derivative."""
    t = ((whole-2451545.)+fraction)/36525.
    seconds=np.zeros_like(t); slope=np.zeros_like(t)
    for a,b,c in ((.001657,628.3076,6.2401),(.000022,575.3385,4.2970),
                  (.000014,1256.6152,6.1969),(.000005,606.9777,4.0212),
                  (.000005,52.9691,.4444),(.000002,21.3299,5.5431)):
        seconds+=a*np.sin(b*t+c);slope+=a*b*np.cos(b*t+c)
    phase=628.3076*t+4.2490
    seconds+=.000010*t*np.sin(phase)
    slope+=.000010*(np.sin(phase)+628.3076*t*np.cos(phase))
    return seconds/86400., 1+slope/(36525.*86400.)


def long_frame(whole,fraction):
    year=2000.+((whole-2451545.)+fraction)/365.25
    ecliptic=erfa.ltpecl(year); equator=erfa.ltpequ(year)
    obliquity=np.arccos(np.clip(np.sum(ecliptic*equator,axis=-1),-1,1))
    return erfa.rx(obliquity,erfa.ltpb(year))


def chain(kernel,target,whole,fraction):
    """Select the declared SPK descriptor per epoch, including DE441's join."""
    states=[np.empty((len(whole),3)) for _ in range(3)]
    covered=np.zeros(len(whole),dtype=bool)
    for segment in reversed(kernel.segments):
        if (segment.center,segment.target)!=(3,target):continue
        mask=((whole-segment.start_jd)+fraction>=0)&((whole-segment.end_jd)+fraction<=0)&~covered
        if np.any(mask):
            for out,data in zip(states,orbit(segment,whole[mask],fraction[mask]),strict=True):out[mask]=data
            covered[mask]=True
    if not covered.all():raise ValueError('epoch outside selected SPK descriptor chain')
    return states


def reference(kernel,tt):
    whole=np.floor(tt); fraction=tt-whole
    offset,clock_rate=clock(whole,fraction)
    r,v,a=(m-e for m,e in zip(chain(kernel,301,whole,fraction+offset),chain(kernel,399,whole,fraction+offset),strict=True))
    frame=long_frame(whole,fraction)
    # Long-term poles vary slowly. A half-day derivative avoids subtracting
    # almost identical matrices at subsecond resolution.
    frame_rate=long_frame(whole,fraction+.5)-long_frame(whole,fraction-.5)
    h=np.cross(r,v); dh=np.cross(r,a)*clock_rate[:,None]
    rotate=lambda m,x:np.einsum('nij,nj->ni',m,x)
    j=rotate(frame,h); dj=rotate(frame_rate,h)+rotate(frame,dh)
    lon=np.rad2deg(np.arctan2(j[:,0],-j[:,1])); rate=np.rad2deg((j[:,0]*dj[:,1]-j[:,1]*dj[:,0])/(j[:,0]**2+j[:,1]**2))
    return lon,rate


def main():
    import libephemeris as e
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--data',type=Path,required=True);p.add_argument('--tier',choices=PINS,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    name,pin,(start,end)=PINS[args.tier];spk=args.data/name; core=args.data/f'leb/{args.tier}_core.leb2'
    manifest=json.loads((Path(__file__).resolve().parents[2]/'core/data/leb2/data-v4-manifest.json').read_text())['files'];assert digest(spk)==pin and digest(core)==manifest[core.name]['sha256']
    e.set_network_policy('sealed');e.set_auto_spk_download(False);e.set_calc_mode('leb');e.set_precision_tier(args.tier);e.set_leb_file(str(core));e.set_iers_delta_t_enabled(False)
    reader=e.get_leb_reader();assert Path(reader.path).resolve()==core.resolve()
    rng=np.random.default_rng(101104);tt=rng.uniform(start+8,end-8,10000)
    with SPK.open(spk) as kernel:
        lon,rate=reference(kernel,tt)
    raw=np.array([reader.eval_body(e.TRUE_NODE,float(t))[0] for t in tt]);nut=np.array([reader.eval_nutation(float(t))[0] for t in tt]);speeds=[]
    for t in tt:
        token=e.start_tracing()
        try:
            state,flags=e.calc(float(t),e.TRUE_NODE,e.FLG_SPEED|e.FLG_NONUT)
            assert e.get_trace_results().get(e.TRUE_NODE)=='LEB';speeds.append(state[3])
        finally:token.reset()
    residual=((raw[:,0]-np.rad2deg(nut)-lon+180)%360-180)*3600
    report=dict(tier=args.tier,domain=[start,end],sample_domain=[start+8,end-8],count=len(tt),core=manifest[core.name]['sha256'],kernel=pin,position_arcsec=summary(residual,tt),rate_arcsec_day=summary((np.array(speeds)-rate)*3600,tt))
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False));print(json.dumps(report));reader.close()


if __name__=='__main__': main()
