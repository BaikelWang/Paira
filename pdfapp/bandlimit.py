"""Effective bandwidth estimate for already reduced, evenly sampled G(r).

An edge in a tapered spectrum is not a calibration.  The range passed to the
nuisance model is a stress interval, never a statistical confidence interval.
"""
def estimate(a):
    if a.get('errors') or a.get('qmax') is not None or a.get('quantity') not in ('G',None) or a.get('probe') not in ('xray',None):
        return None
    from .refinement import read_observation
    from .common import InputError
    try:
        data,step,_=read_observation(a['text'],max_rows=100000)
        x,y=data[:,:2].T
        return infer(x,y,a.get('qmin'),a.get('qmaxinst'))
    except (ValueError,IndexError,InputError,ArithmeticError,TypeError):
        return dict(accepted=False,reason='缺少可核验的均匀实空间网格')

def infer(x,y,qmin=None,qinst=None):
    import numpy as np
    out=dict(accepted=False,method='tapered-edge-v1',tests=[])
    def stop(s):
        out['reason']=s
        return out
    if x[0]>2 or np.ptp(x)<8.99 or len(x)<350 or np.max(np.diff(x))>.05 or not np.isfinite(y).all() or np.ptp(y)<1.e-10:
        return stop('可用区间不足 9 Å、网格太粗或没有足够信号')
    y=y/max(np.max(abs(y)),1.e-12)
    if np.count_nonzero((x<=min(x[-1],60))&(abs(y)>1.e-4))<100:
        return stop('有效信号点太少')
    if np.ptp(x)<35.:
        trial=short_edge(x,y,qmin,qinst)
        if np.ptp(x)<24.9 or trial['accepted']:return trial
    qs=[]
    for end,a in [(160,.50),(120,.33),(90,.42)]:
        val,snr=cutoff(x,y,end,a)
        out['tests'].append(dict(end=float(min(x[-1],end)),taper=a,value=val,contrast=snr))
        if val is not None and snr>=7.5:qs.append(val)
    if len(qs)!=3:return stop('频谱末端没有可重复的锐利截断')
    drift=float(np.ptp(qs));span=min(x[-1],90.)-x[0]
    if drift>max(.36,16./span):return stop('三种取窗给出的频谱边界不一致')
    # A finite record broadens the detected edge. Use the common centre,
    # not a lookup table of instrument or sample-specific cutoffs.
    centre=float(np.median(qs))
    width=max(.28,17/span,drift+.09)
    if not 8.5<centre<39.5 or (qinst and centre>qinst+width) or qmin and centre-width<=qmin:
        return stop('估计边界与可用 Q 范围不符')
    value=round(min(centre,qinst or 60.),1)
    out.update(accepted=True,value=value,range=[round(value-width,2),round(min(value+width,qinst or 60),2)],
               reason='多种取窗下观察到相近的频谱边界，仅作有效带宽试算')
    return out

import numpy as np
from scipy.fft import rfft,next_fast_len


def cutoff(x,y,end,a=.5):
    take=x<=end
    r=x[take];y=y[take];step=(r[-1]-r[0])/(len(r)-1)
    span=np.ptp(r)
    # Smooth tapers on both edges prevent the long tails of a rectangular gate.
    N=next_fast_len(12*len(r))
    q=np.arange(N//2+1)*(2*np.pi/(step*N))
    stop=np.searchsorted(q,62.)
    q=q[:stop]
    t=(r-r[0])/span
    win=np.sin(np.pi*np.minimum(np.minimum(t,1-t)/a,1)/2)**4
    b=abs(rfft(win*y,N)[:stop]);b/=max(max(b),1e-14)
    L=max(2,round(max(.18,8/span)/q[1]))
    p=np.sqrt(np.maximum(0,np.convolve(b*b,np.ones(L)/L,mode='same')))
    floor=max(1e-8,np.median(p[(q>44)&(q<55)])*3)
    # Detect a persistent edge and prefer the last high S/N band.
    ratio=np.roll(p,L)/np.maximum(np.roll(p,-L),floor)
    tail=np.maximum.accumulate(p[::-1])[::-1]
    elig=(q>=8)&(q<=40)&(np.roll(p,L)>max(floor*6,1e-5))&(np.roll(tail,-3*L)<np.maximum(floor*3,np.roll(p,L)*.16))
    if not elig.any():return (None,0)
    # Reject narrow spectral lines (e.g. a single sine) and band-limited
    # baselines with little distributed scattering below the putative edge.
    k=np.argmax(np.where(elig,ratio,0))
    mid=p[(q>1.)&(q<q[k]-.8)]
    if len(mid)<10 or np.mean(mid>max(floor*4,1.e-3))<.25:return (None,0)
    rank=np.where(elig,ratio,0)
    j=np.argmax(rank)
    return (float(q[j]-L*q[1]*1.28),round(float(ratio[j]),1))

def short_edge(x,y,qmin,qinst):
    """Finite-window support check. Never interpret this as measured metadata."""
    import numpy as np
    from scipy.fft import rfft, rfftfreq, next_fast_len
    L=float(np.ptp(x))
    ans=dict(accepted=False,method='short-kaiser-v1',span=L,tests=[])
    def stop(s):
        return dict(ans,reason=s)
    if L<8.99 or len(x)<350 or x[0]>1.55 or np.max(np.diff(x))>.035:
        return stop('短谱需覆盖至少 9 Å，且有足够的均匀采样点')
    dr=L/(len(x)-1)
    if np.max(np.abs(x-np.linspace(x[0],x[-1],len(x))))>.025*dr:
        return stop('短谱的实验网格不均匀')
    # rFFT uses angular spatial frequency in inverse Angstrom. Use the same
    # discrete window transform on a unit line to account for leakage.
    n=next_fast_len(len(x)*16)
    fq=2*np.pi*rfftfreq(n,dr)
    fq=fq[:np.searchsorted(fq,60.)]
    u=2*(x-x[0])/L-1
    vals=[]
    for b,cut in [(13,.001),(17,.0007),(21,.0005)]:
        w=np.kaiser(len(x),b)
        # Even taper plus its odd companion reduce dependence on phase.
        a=np.array([w,w*u*np.sqrt(b)])
        def spectrum(z):
            v=np.linalg.norm(rfft(a*z,n=n,axis=1)[:,:len(fq)],axis=0)
            return v/max(1.e-14,float(max(v)))
        p=spectrum(y)
        floor=float(np.median(p[fq>46]))
        if floor>cut/5 or max(p[fq>=45])>.003:
            return stop('短谱高频噪声过大')
        ix=np.flatnonzero((p>cut)&(fq<45))
        if not len(ix):return stop('短谱无有效频带')
        right=fq[ix[-1]]
        # Empirical terminal amplitude assumption; propagate uncertainty by
        # testing both sides, never force the estimate to round to an integer.
        line=spectrum(1.)
        shift=fq[np.flatnonzero(line>cut/.045)[-1]]
        edge=float(right-shift)
        if not 8.5<edge<39.5:return stop('短谱截止位置超出可估计范围')
        mid=p[(fq>1)&(fq<edge-.8)]
        body=max(p[(fq>edge-.65)&(fq<edge+.3)])
        modes=(mid@mid)**2/max(1.e-20,sum(mid**4))*fq[1]*L/(2*np.pi)
        left=fq[np.flatnonzero(p>cut*6)[-1]]
        if (right-left)*L>10 or body<.018 or modes<5 or np.mean(mid>.01)<.48:
            return stop('缺少宽带散射或明确的频谱截断')
        ans['tests'].append(dict(value=edge,contrast=round(float(body/max(floor,1e-10)),1),
                                 end=float(x[-1]),beta=b,taper=b,leakage=float(shift)))
        vals.append(edge)
    if np.ptp(vals)*L>4.5:return stop('短谱的三种估计不一致')
    q=float(np.median(vals))
    radius=max(.32,8./L,2*float(np.ptp(vals)))
    if (qinst and q>qinst+radius) or (qmin and q-radius<=qmin):
        return stop('与记录的 Q 区间不相容')
    value=min(round(q,1),qinst or 60.)
    return dict(ans,accepted=True,value=value,
                range=[round(value-radius,3),min(round(value+radius,3),qinst or 60.)],
                reason='已扣除短谱窗造成的频谱展宽。仅作试算，范围用于敏感性检验。')
