# SPDX-License-Identifier: AGPL-3.0
"""Generate a C1 mean osculating-node longitude/radius trial.

Mean frame avoids fitting the nutation series a second time. All polynomial
components and derivatives describe the same curve. File admission, adding
nutation, and final public-frame qualification are separate steps.
"""
import argparse
import json
from pathlib import Path
import math

import numpy as np
from numpy.polynomial import chebyshev as cheb
from jplephem.spk import SPK
from node_tier_reference_trial import PINS, clock, long_frame, chain
from scientific_check import digest, summary

AU_KM = 149597870.7
# Preserve the existing stored-node conic convention (not a new orbit fit).
GM = .01720209895**2/328900.5596


def check_curve(metrics):
    if not (metrics['rate_arcsec_day']['p95'] <= 2e-5 and metrics['rate_arcsec_day']['max'] <= 6e-5
            and metrics['position_arcsec']['max'] <= 3e-6 and metrics['radius_au']['max'] <= 1.3e-11
            and metrics['radial_rate_au_day']['max'] <= 1.5e-11):
        raise ValueError('node fit exceeds the declared position or rate budget')


def geometry(kernel, tt):
    whole=np.floor(tt);fraction=tt-whole;offset,clock_rate=clock(whole,fraction)
    r,v,a=((m-e)/AU_KM for m,e in zip(chain(kernel,301,whole,fraction+offset),chain(kernel,399,whole,fraction+offset),strict=True))
    rotate=lambda frame,vector:np.einsum('nij,nj->ni',frame,vector)
    frame=long_frame(whole,fraction); frame_rate=long_frame(whole,fraction+.5)-long_frame(whole,fraction-.5)
    rd=v*clock_rate[:,None];vd=a*clock_rate[:,None]
    R=rotate(frame,r);V=rotate(frame,v);dR=rotate(frame,rd)+rotate(frame_rate,r);dV=rotate(frame,vd)+rotate(frame_rate,v)
    h=np.cross(R,V); dh=np.cross(dR,V)+np.cross(R,dV)
    dot=lambda x,y:np.einsum('ni,ni->n',x,y)
    n=np.column_stack((-h[:,1],h[:,0],np.zeros(len(tt)))); dn=np.column_stack((-dh[:,1],dh[:,0],np.zeros(len(tt))))
    length=np.sqrt(dot(n,n)); unit=n/length[:,None];unit_rate=(dn-unit*dot(unit,dn)[:,None])/length[:,None]
    lon=np.rad2deg(np.arctan2(n[:,1],n[:,0]))%360
    rate=np.rad2deg((n[:,0]*dn[:,1]-n[:,1]*dn[:,0])/length**2)
    # Osculating conic at the ascending node, and its TT derivative.
    radius=np.sqrt(dot(R,R));e=np.cross(V,h)/GM-R/radius[:,None]
    de=(np.cross(dV,h)+np.cross(V,dh))/GM-(dR-R*(dot(R,dR)/radius**2)[:,None])/radius[:,None]
    p=dot(h,h)/GM;dp=2*dot(h,dh)/GM;den=1+dot(e,unit);dden=dot(de,unit)+dot(e,unit_rate)
    values=np.column_stack((lon,np.zeros(len(tt)),p/den));rates=np.column_stack((rate,np.zeros(len(tt)),dp/den-p*dden/den**2))
    if not np.isfinite(values).all() or not np.isfinite(rates).all() or np.any(values[:,2]<=0):raise ValueError('singular or invalid osculating node')
    return values,rates


def supported_endpoints(kernel,start,end):
    """Use representable TT endpoints inside the actual SPK source chain."""
    for which in (0,1):
        epoch=(start,end)[which]; direction=(np.inf,-np.inf)[which]
        for _ in range(64):
            try:geometry(kernel,np.array([epoch]));break
            except ValueError:epoch=np.nextafter(epoch,direction)
        else:raise ValueError('could not derive a valid TT endpoint')
        if which==0:start=epoch
        else:end=epoch
    return start,end


def fit(kernel,left,width,interval):
    z=np.cos(np.pi*(np.arange(14)+.5)/14)
    tt=left[:,None]+(z+1)*width[:,None]/2
    actual=2*(tt-left[:,None])/width[:,None]-1
    _,reference_rates=geometry(kernel,tt.ravel())
    vel=np.linalg.solve(cheb.chebvander(actual,13),reference_rates.reshape(-1,14,3))
    # (segment,component,coefficient)
    vel=vel.transpose(0,2,1); pos=cheb.chebint(vel,axis=2)*width[:,None,None]/2
    e0,v0=geometry(kernel,left);e1,v1=geometry(kernel,left+width)
    model=lambda x:cheb.chebval(x,pos.transpose(2,0,1))
    pos[:,:,0]+=e0-model(-1.)
    delta=e1-model(1.);delta[:,0]=(delta[:,0]+180)%360-180
    model_v=lambda x:cheb.chebval(x,vel.transpose(2,0,1))
    for change,basis in zip((delta,(v0-model_v(-1.))*width[:,None],(v1-model_v(1.))*width[:,None]),
                             hermite_bases(),strict=True):
        pos[:,:,:len(basis)]+=change[:,:,None]*basis
    # Last interval can be partial; express its polynomial in the reader's
    # nominal fixed-width coordinate without sampling outside source coverage.
    for row,w in enumerate(width):
        if w==interval:continue
        ratio=interval/w
        transform=np.polynomial.Polynomial([ratio-1,ratio])
        for axis in range(3):
            poly=np.polynomial.Polynomial(cheb.cheb2poly(pos[row,axis]))
            c=cheb.poly2cheb(poly(transform).coef)
            pos[row,axis,:]=0;pos[row,axis,:len(c)]=c
    return pos


def hermite_bases():
    s=np.polynomial.Polynomial([.5,.5])
    return [cheb.poly2cheb(q.coef) for q in (3*s*s-2*s**3,s**3-2*s*s+s,s**3-s*s)]


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--data',type=Path,required=True);p.add_argument('--tier',choices=PINS,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--interval',type=float,default=8.);args=p.parse_args()
    name,pin,domain=PINS[args.tier];src=args.data/name;assert digest(src)==pin
    out=args.output;out.mkdir(parents=True,exist_ok=False);interval=args.interval
    with SPK.open(src) as kernel:
        start,end=supported_endpoints(kernel,*domain);n=math.ceil((end-start)/interval)
        file=out/'mean-node.npy';coeff=np.lib.format.open_memmap(file,mode='w+',dtype='<f8',shape=(n,3,15))
        for i in range(0,n,1024):
            left=start+interval*np.arange(i,min(n,i+1024));width=np.minimum(interval,end-left)
            coeff[i:i+len(left)]=fit(kernel,left,width,interval)
            if i%32768==0:print(f'{args.tier}: generated {i+len(left)}/{n}',flush=True)
        coeff.flush();del coeff
        # Evaluate only from bytes already written, including the partial end.
        coeff=np.load(file,mmap_mode='r',allow_pickle=False)
        rng=np.random.default_rng(101702);random=rng.uniform(start,end,10000)
        joins=start+interval*np.arange(1,n)
        sets={'holdout':random,'join':joins,'near_left':np.nextafter(joins,-np.inf),'near_right':np.nextafter(joins,np.inf),'endpoint':np.array([start,end])}
        results={}
        for label,dates in sets.items():
            res=[]
            for i in range(0,len(dates),16384):
                t=dates[i:i+16384];idx=np.minimum(((t-start)//interval).astype(int),n-1);phase=2*(t-(start+interval*idx))/interval-1
                c=coeff[idx].transpose(2,1,0);pos=cheb.chebval(phase,c,tensor=False).T;rate=cheb.chebval(phase,cheb.chebder(c,scl=2/interval),tensor=False).T
                rp,rv=geometry(kernel,t);dp=pos-rp;dp[:,0]=(dp[:,0]+180)%360-180
                res.append(np.column_stack((dp[:,0]*3600,(rate[:,0]-rv[:,0])*3600,dp[:,2],rate[:,2]-rv[:,2])))
            a=np.concatenate(res);results[label]={'count':len(dates),'position_arcsec':summary(a[:,0],dates),'rate_arcsec_day':summary(a[:,1],dates),'radius_au':summary(a[:,2],dates),'radial_rate_au_day':summary(a[:,3],dates)}
    result=dict(scope='C1 mean angle and radius fit, not runtime group admission',tier=args.tier,kernel_sha256=pin,domain=[start,end],interval=interval,segments=n,sha256=digest(file),results=results)
    (out/'report.json').write_text(json.dumps(result,indent=2,allow_nan=False));print(json.dumps(result))
    for metrics in results.values():
        check_curve(metrics)

if __name__=='__main__': main()
