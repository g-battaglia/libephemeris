# SPDX-License-Identifier: AGPL-3.0
"""Model-relative projection of an independent local IVP.

Uses the authenticated force-model IVP anchored at the common reception PV,
raw Earth/site samples, and independent DE440 deflector states. No served
angular velocity is used in construction. This is not absolute orbit truth.
"""
import argparse
import json
import math
from decimal import Decimal as D, localcontext
from pathlib import Path

import numpy as np
from jplephem.spk import SPK
from numpy.polynomial import chebyshev as cheb

from node_tier_reference_trial import clock
from common import SITE, digest

AU = 149597870700.
C = 173.1446326846693
PPN = 2*1.32712440017987e20/(299792458.**2*AU)


def norm(v):
    return float(np.linalg.norm(v))


def deflector_state(kernel, target, tt, offset):
    whole = math.floor(tt)
    fraction = tt-whole+offset
    tdb_offset, _ = clock(np.array([whole]),np.array([fraction]))
    return kernel[0,target].compute(whole, fraction+float(tdb_offset[0]))*1000/AU


def split_spk_position(kernel, target, center, tt, offset):
    """Evaluate SPK position in Decimal before taking local differences.

    This avoids the multiple ~AU-scale binary64 sums in a reconstructed
    reception Earth position; coefficient values themselves remain exact f64.
    """
    segment=kernel[center,target]
    start,span,coefficients=segment.load_array()
    whole=math.floor(tt); fraction=tt-whole+offset
    correction,_=clock(np.array([whole]),np.array([fraction]))
    with localcontext() as ctx:
        ctx.prec=45
        elapsed=D(whole)-D(float(start))+D(tt-whole)+D(offset)+D(float(correction[0]))
        record=int(elapsed//D(float(span)))
        assert 0<=record<coefficients.shape[1]
        x=2*(elapsed-D(record)*D(float(span)))/D(float(span))-1
        out=[]
        for component in range(3):
            b1=b2=D(0)
            col=coefficients[component,record,:]
            for word in reversed(col[1:]):
                b0=D(float(word))+2*x*b1-b2;b2,b1=b1,b0
            out.append((D(float(col[0]))+x*b1-b2)*D(1000)/D(AU))
        return out


def earth_decimal(kernel,tt,offset):
    with localcontext() as ctx:
        ctx.prec=45
        return [a+b for a,b in zip(split_spk_position(kernel,3,0,tt,offset),split_spk_position(kernel,399,3,tt,offset),strict=True)]


def spherical(v):
    x,y,z = v
    return np.array([math.degrees(math.atan2(y,x))%360, math.degrees(math.atan2(z,math.hypot(x,y))), norm(v)])


def planetary_deflection(kernel, ray, observer, tt, offset):
    """Finite-distance deflection by the Sun, Jupiter and Saturn in ICRF."""
    radius = norm(ray)
    delay = radius / C
    apparent = ray.copy()
    for target, mass_ratio in ((10, 1.), (5, 1047.3486), (6, 3497.898)):
        direction = apparent / radius
        relative = deflector_state(kernel, target, tt, offset) - observer
        closest = np.clip(np.dot(direction, relative) / C, 0., delay)
        pe = observer - deflector_state(kernel, target, tt, offset - float(closest))
        pq = apparent + pe
        em, qm = norm(pe), norm(pq)
        if qm == 0 or em < .01:
            continue
        e, q = pe / em, pq / qm
        dot = np.dot(e, direction)
        if abs(dot) > .99999999999:
            continue
        scale = PPN / mass_ratio / em / max(1 + np.dot(q, e), 1e-6 / max(1., em**2))
        apparent = apparent + radius * scale * (np.dot(direction, q) * e - dot * q)
    return apparent


def bend(kernel, ray, observer, site, tt, offset, limb_branch, branch_log, *, planets=True):
    distance = norm(ray)
    apparent = planetary_deflection(kernel, ray, observer, tt, offset) if planets else ray
    if site is None:
        return apparent * (distance/norm(apparent))
    radius=norm(apparent);p=apparent/radius
    emag=norm(site);e=site/emag;q=(apparent+site)/norm(apparent+site);edotp=np.dot(e,p)
    limb=math.asin(min(1.,6378136.6/AU/emag))
    fresh=(math.pi-math.acos(np.clip(edotp,-1.,1.)))/limb>=.8
    if offset==0.:
        limb_branch[0]=fresh
    assert limb_branch[0] is not None
    branch_log[offset]=bool(fresh)
    # Differentiate the selected central smooth branch, not the finite
    # jump in the limb mask. Retain the unconditioned grid separately.
    if limb_branch[0] and abs(edotp)<=.99999999999 and 1+np.dot(q,e)>0:
        apparent=apparent+radius*PPN/332946.050895/emag/(1+np.dot(q,e))*(np.dot(p,q)*e-edotp*q)
    return apparent * (distance/norm(apparent))


def unwrap_delta(a,b):
    d=a-b; d[0]=math.remainder(d[0],360.); return d


def derive(sample,h,order):
    # Independent polynomial-exact central finite-difference weights. Solve
    # in dimensionless coordinates; no candidate rate or fitting of its output.
    n=order//2;x=np.arange(-n,n+1,dtype=float)
    rhs=np.zeros(len(x));rhs[1]=1.
    w=np.linalg.solve(np.vander(x,len(x),increasing=True).T,rhs)
    y=sample(0.)
    return sum(weight*unwrap_delta(sample(float(i*h)),y) for weight,i in zip(w,x,strict=True))/h


def site_state(site, tt, ut):
    import erfa
    lon, lat, height = site
    itrs = erfa.gd2gce(6378136.6, 1/298.25642, math.radians(lon), math.radians(lat), height)
    rot = erfa.c2t06a(math.floor(tt), tt%1, math.floor(ut), ut%1, 0., 0.).T
    return rot @ itrs / AU, rot @ np.cross([0., 0., 7.292115e-5*86400], itrs) / AU


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ivp',type=Path,required=True)
    parser.add_argument('--capture',type=Path,required=True)
    parser.add_argument('--kernel',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--nogdefl',action='store_true',help='planetary deflectors disabled, Earth-surface term retained')
    shapes=parser.add_mutually_exclusive_group()
    shapes.add_argument('--points-only',action='store_true',help='two reported epochs instead of the 81-point arc')
    shapes.add_argument('--holdout',action='store_true',help='independent 24-hour arc at a different surface site')
    args=parser.parse_args()
    ivp=json.loads(args.ivp.read_text()); capture=json.loads(args.capture.read_text())
    spk=args.kernel
    if digest(spk)!='a4ce9bf9b3282becc9f4b2ac3cebe03a2ae7599981aabd7265fd8482fff7c4b5':
        raise ValueError('unexpected DE440 identity')
    epochs=[2462240.45,2462240.4534800546]
    if args.holdout:
        epochs=[2462240.0+i/80 for i in range(81)]
    elif not args.points_only:
        epochs.extend(2462240.25+i/160 for i in range(81))
    if ivp['body']!=109942 or any([r['tt'] for r in packet['records']]!=epochs for packet in (ivp,capture)):
        raise ValueError('incomplete or noncanonical Apophis arc')
    before={str(path):digest(path) for path in (args.ivp,args.capture,spk)}
    report=[]
    import libephemeris as eph
    eph.set_network_policy('sealed')
    with SPK.open(spk) as kernel:
        for traj, observed in zip(ivp['records'],capture['records'],strict=True):
            t=traj['tt'];assert t==observed['tt']; raw=observed['observer_inputs']
            if observed['flags']!=(34848 | (512 if args.nogdefl else 0)) or len(observed['original'])!=6 or not np.isfinite(observed['original']).all():
                raise ValueError('wrong apparent frame or nonfinite capture')
            if [q['offset'] for q in raw]!=[i/8192 for i in range(-16,17)] or [q['offset'] for q in traj['samples']]!=[i/8192 for i in (-16,-8,-4,-2,-1,1,2,4,8,16)]:
                raise ValueError('noncanonical raw input sampling grid')
            # Ensure that the independently initialized central orbit is the
            # model actually selected in the captured production path.
            source=next(x for x in observed['events'] if x['kind']=='reception_source')
            source_p=np.array(source['target_ssb_icrf']['values'][:3]);anchor=np.array(traj['anchor_position_au'])
            source_error=norm(source_p-anchor)*AU
            if source_error!=0 or source['target_ssb_icrf']['values'][3:]!=traj['anchor_velocity_au_day']:
                raise ValueError('projection and independent local IVP have different reception states')
            if max(norm(np.asarray(q['coarse'][:3])-q['fine'][:3])*AU for q in traj['samples'])>1e-7:
                raise ValueError('unresolved relative propagation')
            # Shared state anchor: explicitly isolate local derivative from
            # any roundoff in the full initial-to-reception integration.
            x=np.array([0.,*[q['offset'] for q in traj['samples']]])*512
            observer_inputs={q['offset']:q for q in raw}
            earth_anchor=np.array(observer_inputs[0.]['earth_position'])
            independent_earth=earth_decimal(kernel,t,0.)
            earth_displacements={off:np.array([float(a-b) for a,b in zip(earth_decimal(kernel,t,off),independent_earth,strict=True)]) for off in observer_inputs}
            independent_center_delta=norm(np.array([float(a) for a in independent_earth])-earth_anchor)*AU
            # Check the reception observer separately from the derivative,
            # which needs the unrounded site grid on the model clock.
            center = observer_inputs[0.]
            geo = (151.2, -33.9, 42.) if args.holdout else SITE
            site0, velocity0 = site_state(geo, t, t-eph.deltat(t))
            site_error = norm(site0-center['site_position'])*AU
            whole = math.floor(t)
            frac = t-whole+float(clock(np.array([whole]), np.array([t-whole]))[0][0])
            velocity = sum(kernel[pair].compute_and_differentiate(whole, frac)[1]
                           for pair in ((0,3),(3,399))) * 1000/AU
            if not (independent_center_delta < .01 and site_error < 5.
                    and norm(velocity-center['earth_velocity'])*AU/86400 < .001
                    and norm(velocity0-center['site_velocity'])*AU/86400 < .001):
                raise ValueError(f'observer mismatch at {t}: {independent_center_delta}, {site_error}')
            cases=[]
            for resolution in ('coarse','fine'):
                for degree in (5,7):
                    deltas=np.array([[0.,0.,0.],*[q[resolution][:3] for q in traj['samples']]])
                    c=cheb.chebfit(x,deltas,degree)
                    def displacement(offset):return cheb.chebval(offset*512,c)-cheb.chebval(0.,c)
                    limb_branch=[None]
                    branch_log={}
                    def place(offset):
                        row=observer_inputs[offset];site=np.array(row['site_position'])
                        # Use the declared central Earth geometry, with an
                        # independently reconstructed continuous polynomial
                        # displacement over the small TT interval.
                        dr=earth_displacements[offset]
                        observer=earth_anchor+dr+site
                        base=((source_p-earth_anchor)-dr)-site
                        ray=base+displacement(offset)
                        for _ in range(2):ray=base+displacement(offset-norm(ray)/C)
                        apparent=bend(kernel,ray,observer,site,t,offset,limb_branch,branch_log,planets=not args.nogdefl)
                        beta=(np.array(row['earth_velocity'])+np.array(row['site_velocity']))/C
                        r=norm(apparent);p=apparent/r;u=p+beta-np.dot(p,beta)*p
                        return spherical(u/norm(u)*r)
                    pos=place(0.)
                    for h,order in ((1/2048,6),(1/4096,8)):
                        rate=derive(place,h,order)
                        cases.append(dict(resolution=resolution,degree=degree,h=h,order=order,position=pos.tolist(),rate=rate.tolist(),position_delta_arcsec=(unwrap_delta(pos,np.array(observed['original'][:3]))[:2]*3600).tolist(),central_limb_branch=limb_branch[0],fresh_limb_branches=branch_log.copy()))
            report.append(dict(tt=t,site_error_m=site_error,initial_state_disagreement_m=source_error,independent_earth_center_delta_m=independent_center_delta,original=observed['original'],cases=cases))
    spreads=[]; residuals=[]
    for row in report:
        readings=[case['rate'] for case in row['cases']]
        if not np.isfinite(readings).all():
            raise ValueError('nonfinite reference rate')
        spreads.append(max((max(r[i] for r in readings)-min(r[i] for r in readings))*3600 for i in range(2)))
        residuals.append(max(abs(r[i]-row['original'][i+3])*3600 for r in readings for i in range(2)))
        if any(abs(r[2]-row['original'][5])*AU/1000 >= .01 for r in readings):
            raise ValueError('radial rate mismatch')
    if any(digest(Path(path))!=sha for path,sha in before.items()):
        raise ValueError('reference input changed during evaluation')
    position_max = max(abs(v) for row in report for case in row['cases'] for v in case['position_delta_arcsec'])
    result=dict(records=report,inputs=before,nogdefl=args.nogdefl,position_residual_max_arcsec=position_max,
                reference_spread_max_arcsec_day=max(spreads),candidate_residual_max_arcsec_day=max(residuals),worst_tt=report[residuals.index(max(residuals))]['tt'])
    with args.output.open('x',encoding='utf-8') as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
    print(json.dumps({k:v for k,v in result.items() if k!='records'}))
    if max(spreads)>.00025 or max(residuals)>.001 or position_max > 2e-5:
        raise SystemExit(1)

if __name__=='__main__':main()
