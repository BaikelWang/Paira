"""Screen a residual next to a dominant peak with known rectangular Q window.
Local translated, band-limited Gaussian approximation. A smooth baseline
absorbs slow terms. This is not an atom-pair assignment or deconvolution.
"""
import math
import numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks

N=48


def _model(z,t,low):
    q=math.pi*(low+(1-low)*(np.arange(N)+.5)/N)
    q2=q*q
    def evaluate(p,gradient=False):
        v=p[0]+p[1]*z-t
        deriv=[np.ones_like(z),z]
        for h,c,s in zip(p[2::3],p[3::3],p[4::3]):
            w=np.exp(-.5*q2*s*s)
            w/=w.sum()
            phase=(z[:,None]-c)*q
            basis=np.cos(phase)
            mode=basis@w
            v+=h*mode
            if gradient:
                deriv.extend([mode,h*(np.sin(phase)@(w*q)),h*s*(basis@(w*(w@q2-q2)))])
        return np.stack(deriv,axis=1) if gradient else v
    def fit(p,lb,ub):
        return least_squares(evaluate,p,jac=lambda v:evaluate(v,True),bounds=(lb,ub),max_nfev=42)
    return fit


def _trial(x,y,origin,res,qratio,noise):
    coords=(x-origin)/res
    points=[]
    init=None
    for radius in (4.85,4.50,5.18):
        use=abs(coords)<=radius
        z=coords[use];raw=y[use]
        if len(z)<28 or z[0]>-radius+.32 or z[-1]<radius-.32:return
        stride=max(1,len(z)//160)
        z=z[::stride];raw=raw[::stride]
        base=np.min(raw);scale=np.ptp(raw)
        if scale<max(1e-70,noise*16):return
        t=(raw-base)/scale
        fit=_model(z,t,qratio)
        lb=[-1.,-.26,.15,-.72,.235];ub=[1.,.26,2.,.72,1.40]
        if init is None:
            single=fit([0.,0.,1.,0.,.64],lb,ub)
            if not single.success or any(single.active_mask):return
            excess=-single.fun
            indexes=[i for i in find_peaks(excess)[0] if 1.08<=abs(z[i])<=3.75]
            if not indexes:return
            k=max(indexes,key=lambda i:excess[i])
            if excess[k]<max(.032,4*noise/scale):return
            side=1 if z[k]>0 else -1
            seed=z[k]
            init=[*single.x,min(.60,max(.1,excess[k]*1.4)),seed,.64]
        lo,hi=sorted([side*1.0,side*3.98])
        sol=fit(init,lb+[.015,lo,.25],ub+[1.8,hi,1.35])
        if not sol.success or any(sol.active_mask):return
        b,m,a,c,s,d,e,w=sol.x
        if abs(c-e)<max(1.28,1.7*max(s,w)) or not .53<w/s<1.85:return
        if not .068<d/a<.80 or d*scale<7*noise:return
        rms=np.sqrt(np.mean(sol.fun**2))
        if rms>.058 or d<4.1*rms:return
        cond=np.linalg.cond(sol.jac)
        if not np.isfinite(cond) or cond>500:return
        if not points:
            ratio=float(np.linalg.norm(sol.fun)/np.linalg.norm(single.fun))
            if ratio>.53:return
            init=sol.x
            out=dict(origin=float(origin),interval=[float(origin+z[0]*res),float(origin+z[-1]*res)],
                     intercept=float(base+scale*b),slope=float(m*scale/res),
                     heights=[float(a*scale),float(d*scale)],sigma=[float(s*res),float(w*res)],
                     side=side,rms=float(rms*scale),relative_rms=ratio,condition=float(cond),
                     qratio=float(qratio),qmax=math.pi/res,knots=N)
        points.append([float(origin+c*res),float(origin+e*res)])
    drift=np.ptp(points,axis=0)
    if max(drift)>.12*res:return
    out.update(centers=points[0],variants=points,spread=drift.tolist())
    return out


def find(sample,noise):
    info=sample['conditions'];q=info['qmax']
    if info['window']!='none' or info['qmin'] is None or not q or info['qmin']/q>.2:return []
    x,y=np.asarray(sample['profile']).T;res=math.pi/q
    strong=sorted([r for r in sample['peaks'] if r['r'] is not None],
                  key=lambda r:r['prominence'],reverse=True)
    out=[]
    for peak in strong[:12]:
        if peak['prominence']<.15*np.ptp(y) or peak['height']<=0:continue
        # An additional strong neighbour contaminates the baseline.
        if any(v!=peak and abs(v['r']-peak['r'])<5.75*res and v['prominence']>.48*peak['prominence'] for v in strong):continue
        try:trial=_trial(x,y,peak['r'],res,info['qmin']/q,noise)
        except (ValueError,ArithmeticError,np.linalg.LinAlgError):continue
        if trial:out.append(trial)
    return out
