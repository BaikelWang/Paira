"""Paired X-ray scans. Profile-free diagnostics are never an absolute calibration."""
from __future__ import annotations

import numpy as np
from scipy.signal import find_peaks
from .common import InputError
from .background import integration_weights
from .reduction import _number, _parse_composition, _finite_sine_transform


def dose(c):
    """A declared intensity ratio already includes any blank normalization."""
    fields=('sample_monitor','background_monitor','sample_transmission','background_transmission')
    supplied=[k in c for k in fields]
    if not any(supplied):
        return c,None
    if 'background_scale' in c or 'scale_tolerance' in c:
        raise InputError('double_scale','请只选一种空白处理方式，给定倍率已包含曝光等修正。')
    if supplied[0]!=supplied[1] or supplied[2]!=supplied[3]:
        raise InputError('incomplete_dose','每种校正均需同时给出样品与空白的记录。')
    if supplied[0] and c.get('count_basis')!='counts':
        raise InputError('count_basis','只有未归一的原始计数才能使用监视器比值。')
    if supplied[2] and c.get('blank_geometry')!='downstream':
        raise InputError('blank_geometry','透射率比只用于已确认的后置散射体。整根空管不能套用。')
    ms,mb,ts,tb=[_number(c,k,k,1.) for k in fields]
    if min(ms,mb,ts,tb)<=0 or max(ts,tb)>1:
        raise InputError('invalid_dose','监视器读数应为正，透射率应在 (0,1] 内。')
    scale=(ms/mb)*(ts/tb)
    return dict(c,background_scale=scale),dict(monitor_ratio=ms/mb,transmission_ratio=ts/tb,scale=scale)


def ceiling(q,s,b,free,prior,margin,cfg):
    # I_sample >= k I_blank is only an upper bound on k. Do not infer
    # transmission from that inequality. Never change an explicit lock.
    if not (free and margin>0 and 'scale_tolerance' not in cfg and len(q)>=120):
        return prior,None
    if np.array_equal(s,b):
        raise InputError('identical_sample_background','样品与空白在所用区间完全相同。')
    positive=(b>0)&(s>0)
    if positive.mean()<.93:
        return prior,None
    fraction=float(np.mean(s<prior*b))
    if fraction<=.005:
        return prior,None
    ratio=s[positive]/b[positive]
    low=ratio[q[positive]<=q[0]+min(1.5,.14*np.ptp(q))]
    if len(low)<12 or not np.isfinite(ratio).all():
        return prior,None
    bound=float(np.quantile(ratio,.002))
    location=float(np.quantile(low,.05))
    if not 0<bound<1.0 or location>1.35*bound:
        return prior,None
    # Near-proportional duplicate scans must not produce a surrogate PDF.
    if np.std(ratio)<.015*np.mean(ratio):
        raise InputError('proportional_blank','两份曲线近乎成比例，请核实独立样品和空白。')
    k=.985*bound
    return k,dict(quantile=.002,ceiling=bound,negative_before=fraction,
                  low_ratio=location,provisional=bool(k<.80),trial_range=[.90*k,bound])


def check_features(q,raw,new,window):
    # Real peaks live outside the fit range. Compare the strongest
    # independently supported short-distance features with the raw projection.
    r=np.arange(1.20,5.01,.01)
    a,b=[_finite_sine_transform(q,y,r,window) for y in (raw,new)]
    peak=max(float(np.max(a)),1e-9)
    pk=find_peaks(a,prominence=.12*peak,distance=max(2,int(120/q[-1])))[0]
    checks=[]
    for i in pk:
        if a[i]<.22*peak or r[i]<1.32 or r[i]>4.85:continue
        mask=np.flatnonzero(abs(r-r[i])<=.12)
        j=mask[np.argmax(b[mask])]
        checks.append((abs(float(r[i]-r[j])),float(b[j]/a[i])))
    return dict(tested=len(checks),shift=max((t[0] for t in checks),default=0.),
                retained=min((t[1] for t in checks),default=1.))


def constrained(a,rho,composition,window):
    """Low-frequency additive correction only. Keep a disjoint validation interval.

    Fit the projected error in G(r), not individual peaks. Coefficients are
    Legendre in the scaled Q coordinate and apply to S(Q) - 1, before taper.
    """
    from .adaptive import diagnostic
    q,i,s,f=a.T
    base=diagnostic(a,rho)
    info={'applied':False,'basis':'legendre','estimate_A':[.03,.78],
          'check_A':[.84,1.20],'before':base}
    def skip(reason):
        info['reason']=reason
        return a,info
    sensitive=bool({'H','He','F','N','Li','Be','B','C'} & set(_parse_composition(composition)[1]))
    if sensitive:return skip('可能含极短键，未启用低 r 平滑校正。')
    if q[-1]<12 or q[0]>1.5 or len(q)<160 or np.max(np.diff(q))>.16:
        return skip('Q 覆盖不足，不能分离慢变项。')
    if max(base['near'],base['check'])<.55 and abs(base['mean']-1)<.03:
        return skip('未发现足够大的低 r 偏差。')
    deg=min(9,int(.92*q[-1]/np.pi)-1)
    r=np.arange(1,41)*.03
    fit=r<=.780001
    hold=r>=.839999
    kernel=(2/np.pi)*np.sin(np.outer(r,q))*(integration_weights(q)*q)
    gap=kernel@(s-1.)+4*np.pi*r*rho
    rms=lambda x:float(np.sqrt(np.mean(x*x)))
    err0=rms(gap[hold]);train0=rms(gap[fit])
    info.update(hold_before=err0,fit_before=train0)
    basis=np.polynomial.legendre.legvander(2*(q-q[0])/np.ptp(q)-1,deg)
    mat=kernel@basis
    # The coherent intensity <f²> + <f>²(S-1) must be nonnegative.
    # S itself need not be positive for a compound. Use an active set on
    # the smooth polynomial, never clip individual experimental points.
    from .reduction import calculate_f_mean_squared,calculate_f_squared_mean,SCATTERING_SOURCE
    from scipy.optimize import minimize
    elements=_parse_composition(composition)[1]
    lower=1-calculate_f_squared_mean(elements,q,SCATTERING_SOURCE)/calculate_f_mean_squared(elements,q,SCATTERING_SOURCE)
    upper=s-lower
    info.update(worst_before=float(np.min(upper)))
    candidates=[]
    for order in range(max(1,deg-2),deg+1):
        # Model selection uses only the estimation region; no holdout tuning.
        design=mat[fit,:order+1]
        co,_,rank,_=np.linalg.lstsq(design,gap[fit],rcond=.01)
        design2=basis[:,:order+1]
        drift=design2@co
        if np.max(drift-upper)>1.e-5:
            normal=design.T@design+np.eye(order+1)*1.e-6
            rhs=design.T@gap[fit]
            active=[]
            for _ in range(14):
                violation=drift-upper
                if np.max(violation)<1.e-6:break
                j=int(violation.argmax())
                if j in active:break
                active.append(j)
                constraints=design2[active]
                limits=upper[active]
                sol=minimize(lambda x:float(x@normal@x*.5-rhs@x),co,
                             jac=lambda x:normal@x-rhs,method='SLSQP',options={'ftol':1.e-10,'maxiter':70},
                             constraints=[dict(type='ineq',fun=lambda x:limits-constraints@x,
                                               jac=lambda x:-constraints)])
                if not sol.success:break
                co=sol.x;drift=design2@co
            if np.max(drift-upper)>1.e-5:continue
        residual=gap-mat[:,:order+1]@co
        train=rms(residual[fit]);size=float(np.max(abs(drift)))
        if rank<2 or size>1.5 or train>.65*train0:continue
        candidates.append((train+.04*size+.006*order,order,co,drift,residual,train))
    if not candidates:return skip('平滑项不足以解释偏差，保留原始尺度。')
    _,order,co,drift,residual,train=min(candidates,key=lambda x:x[0])
    err=rms(residual[hold])
    info.update(order=order,fit_after=train,hold_after=err,
                r_extent=float((order+1)*np.pi/q[-1]),max_abs=float(np.max(abs(drift))))
    if err>err0*.93 or err>=2.0:return skip('留出区改善不足，保留原曲线。')
    trial=a.copy()
    trial[:,2]=s-drift
    trial[:,3]=q*(trial[:,2]-1.)
    diag=diagnostic(trial,rho)
    if (abs(diag['mean']-1)>max(.055,abs(base['mean']-1)) or
        diag['check']>base['check']*1.02 or diag['near']>base['near']):
        return skip('高 Q 或低 r 复查未通过。')
    peaks=check_features(q,f,trial[:,3],window)
    info['features']=peaks
    if peaks['shift']>.080001 or peaks['retained']<.5 or not peaks['tested']:
        return skip('短程峰发生明显变化，未自动采用。')
    info.update(applied=True,coefficients=co.tolist(),domain=[float(q[0]),float(q[-1])],
                after=diag,worst_after=float(np.min(upper-drift)),reason='在保留强短程峰的条件下修正倒空间慢变项。')
    return trial,info


def sensitivities(q,sample,empty,prior,scale,corrected,window,summary,model):
    """Small counterfactual k perturbations; project through the same response.

    Return empirical first-peak sensitivity only, not a confidence interval.
    """
    from .reduction import calculate_f_mean_squared,SCATTERING_SOURCE
    structured=_parse_composition(model['composition'])[1]
    f2=calculate_f_mean_squared(structured,q,SCATTERING_SOURCE)
    high=q>=q[-1]*.8
    ratio=np.mean(abs(scale*empty[high]))/max(np.mean(abs(sample[high])),1.e-15)
    stats=dict(blank_share_high=float(ratio),reference=scale)
    if scale==0 or len(q)<100 or np.min(f2)<=0:return stats
    r=np.arange(1.26,4.001,.01)
    f=corrected[:,3]
    y=_finite_sine_transform(q,f,r,window)
    ids=find_peaks(y,prominence=max(.10*float(np.max(y)),1.e-12))[0]
    ids=[j for j in ids if y[j]>.08*np.max(y) and 1.38<=r[j]<=3.85]
    if not ids:return stats
    j=ids[0]
    factor=summary['normalization_scale']/model.get('s_divisor',1.)
    # Exact derivative at frozen normalization, smooth correction and window.
    slope=_finite_sine_transform(q,-q*empty*factor/f2,r,window)
    displacements=[];heights=[]
    for sign in (-1,1):
        g=y+sign*.025*scale*slope
        ix=np.flatnonzero(abs(r-r[j])<=.12)
        k=ix[np.argmax(g[ix])]
        displacements.append(abs(float(r[j]-r[k])))
        heights.append(abs(float(g[k]-y[j]))/max(abs(y[j]),1e-10))
    stats.update(peak=float(r[j]),perturbation=.025,peak_shift=max(displacements),height_change=max(heights))
    return stats
