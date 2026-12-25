"""Auditable finite-Q choices. No crystal model, fitted Rw or reference curve."""
import re
import numpy as np
from scipy.signal import find_peaks
from scipy.ndimage import percentile_filter
from .common import InputError
from .background import integration_weights
from .reduction import _finite_sine_transform as sine, _parse_pattern, _to_q, _number, _standard


def rms(x):
    return float(np.sqrt(np.mean(x*x)))


def validate_grid(x,lo,hi,role):
    d=np.diff(x)
    local=percentile_filter(d,75,size=13,mode='nearest')
    bad=np.flatnonzero((x[:-1]<hi)&(x[1:]>lo)&(d>1.8*local))
    if bad.size:
        j=bad[0]
        raise InputError("internal_gap",f"{role}在 {x[j]:.5g}–{x[j+1]:.5g} Å⁻¹ 缺测。请检查积分、缩窄 Q 区间或重测，未跨缺口插值。")


def usable(q,y):
    inds=np.flatnonzero(y)
    if not len(inds):raise InputError("empty_signal","强度为全零，无法确认测量范围。")
    return float(q[inds[-1]] if len(q)-inds[-1]>8 else q[-1])


def edge(q,intensity):
    # Second differences discount linear baseline. Require a sustained noise jump.
    if len(q)<240 or q[-1]-q[0]<6:return float(q[-1]),[]
    cuts=np.linspace(q[0]+.55*np.ptp(q),q[-1],10)
    if min(np.count_nonzero((q>=a)&(q<=b)) for a,b in zip(cuts,cuts[1:]))<4:return float(q[-1]),[]
    noise=[float(np.median(abs(np.diff(intensity[(q>=a)&(q<=b)],2)))) for a,b in zip(cuts,cuts[1:])]
    if not np.isfinite(noise).all():return float(q[-1]),[]
    ref=max(float(np.median(noise[:5])),np.max(abs(intensity))*1e-9)
    j=len(noise)
    while j>5 and noise[j-1]>5*ref:j-=1
    return float(q[np.searchsorted(q,cuts[j],side='right')-1]),noise


def calibrated(q,i,ff2,f2,inc,wave,width,start):
    # Ruland convention of GSAS-II CalcPDF. Brown–Hubbell factors and
    # Faber–Ziman normalization retained; no hidden scale fitted to G(r).
    if not (0<wave and wave*q[-1]<=4*np.pi and width>0 and q[0]<=start<q[-1]):
        raise InputError('bad_response','请核对 X 射线波长、正的 Ruland 宽度与高 Q 标定起点。')
    mask=q>=start
    if mask.sum()<30 or q[-1]-start<1:
        raise InputError('short_reference','高 Q 定标区间至少需 30 点且宽度不小于 1 Å⁻¹。')
    w=integration_weights(q[mask]);w/=w.sum()
    avg=lambda v: float(w@v[mask])
    broad=wave**2*inc*q/2.9978e8
    shift=.048525469374*(q*wave/(4*np.pi))**2-.0015*wave**2
    inc=inc/((1.+broad/width)*(1.+(np.pi*shift/(width+broad))**2))
    if avg(i)<=0:raise InputError('bad_reference','高 Q 定标区的平均强度须为正。')
    factor=avg(ff2+inc)/avg(i)
    sq=1+(factor*i-ff2-inc)/f2
    divisor=avg(sq)
    if not .5<divisor<1.5:raise InputError('bad_reference','高 Q 再归一化超出安全范围，请检查仪器设置。')
    return sq/divisor,factor,dict(applied=False,method='ruland_high_q',ruland=width,
        wavelength=wave,high_from=start,s_divisor=divisor,reason='已按指定波长、Ruland 宽度和高 Q 区间修正康普顿项。仅用于对应仪器条件。')


def diagnostic(a,rho):
    q,i,s,f=a.T
    h=q>=q[-1]-.2*np.ptp(q)
    if h.sum()<3:raise InputError("sparse_grid","高 Q 采样点不足，无法估计稳定性。")
    w=integration_weights(q[h]);w/=w.sum()
    x=q[h]-w@q[h]
    r=np.arange(.06,1.201,.03)
    g=sine(q,f,r,'none')+4*np.pi*r*rho
    return dict(mean=float(w@s[h]),slope=float((w*x)@s[h]/(w@(x*x))),
        noise=float(np.median(abs(np.diff(f[h],2)))/np.sqrt(6)) if h.sum()>2 else 0.,
        near=rms(g[r<=.65]),check=rms(g[r>.65]),negative=float(np.mean(i<0)))


def interval(q,f,window,locked,cut):
    # Compare truncations using exactly the same normalized F. Resolve ties
    # in favor of higher resolution. Dominant peaks cannot disappear or shift.
    tail=min(.10*np.ptp(q),2.)
    ids={len(q)-1}
    for u in np.linspace(.25,1,4):ids.add(int(np.searchsorted(q,q[-1]-u*tail)))
    if cut is not None:ids.add(len(cut[0])-1)
    r=np.arange(.5,5.51,.02)
    ref=sine(q,f,r,window)
    alt=sine(q,f,r,'lorch' if window=='none' else 'none')
    norm=max(rms(ref),1e-12)
    pk=find_peaks(ref,prominence=.6*norm,distance=max(1,int(1.5/q[-1]/.02)))[0]
    pk=[j for j in pk if ref[j]>.6*norm and .65<=r[j]<=5.3]
    spread=max(.04,np.pi/q[-1]*.4)
    tests=[]
    for j in sorted(ids,reverse=True):
        if j<2:continue
        q1,f1=(cut if cut is not None and j==len(cut[0])-1 else (q[:j+1],f[:j+1]))
        y=sine(q1,f1,r,window) if j!=len(q)-1 or cut is not None else ref
        delta=rms(ref-y)/norm
        drift=0.;kept=True
        for k in pk:
            b=np.flatnonzero(abs(r-r[k])<2*spread)
            m=b[np.argmax(y[b])]
            drift=max(drift,abs(float(r[m]-r[k])))
            kept=kept and y[m]>=.65*ref[k] and drift<=spread
        tailf=f1[q1>=q1[-1]-.15*np.ptp(q1)]
        edge_cost=abs(float(f1[-1]))/max(rms(tailf),1e-10)
        cost=(0 if window=='lorch' else .07*min(5.,edge_cost))+delta+1.25*(q[-1]/q1[-1]-1)
        tests.append(dict(qmax=float(q1[-1]),index=j,relative_change=delta,
            peak_shift=drift,stable=bool(kept and delta<=.15),score=float(cost)))
    valid=[t for t in tests if t['stable']]
    best=min(valid or tests[:1],key=lambda t:t['score'])
    if locked:best=min(tests,key=lambda t:abs(t['qmax']-cut[0][-1]))
    elif tests[0]['score']-best['score']<.02:best=tests[0]
    return best,tests,dict(strong_peaks=len(pk),other_window_relative_change=rms(alt-ref)/norm,
        stable_qmax=[t['qmax'] for t in valid])



def _retry_response(sample,blank,cfg,lo,cap,window,st):
    """Shorten an unusable tail only with two convergent reductions.

    Recompute normalization for each trial at fixed blank scale. No library,
    known crystal distances or reported experimental peaks used as targets.
    Each trial must pass the same low-r, mean S and spectral stability tests.
    """
    from . import balance
    info=dict(applied=False,initial=cap,original_check=st['check'],
              original_near=st['near'],original_mean=st['mean'],trials=[])
    r=np.arange(1.4,5.51,.02)
    prev=None
    floor=max(12.,lo+9.,cap*.5)
    for limit in np.arange(cap-.5,floor-1.e-8,-.5)[:26]:
        row=dict(limit=float(limit))
        info['trials'].append(row)
        try:
            options=dict(cfg,qmin=lo,qmax=float(limit),background_scale=st['scale'],
                         rmax=.02,rstep=.02,reduction_method='auto')
            out=_standard(sample,blank,options)
            a=np.array(out['curves']['reciprocal'])
            a,drift=balance.constrained(a,out['summary']['atomic_density'],cfg['composition'],window)
        except InputError as e:
            row['error']=e.code
            prev=None
            continue
        check=diagnostic(a,out['summary']['atomic_density'])
        row.update(check)
        enhanced=(check['check']<min(1.2,.6*st['check']) and check['near']<min(2.1,.6*st['near'])
            and abs(check['mean']-1)<.06 and check['negative']<=max(st['negative'],.005)
            and (not drift['applied'] or drift['max_abs']<=.4))
        if not enhanced:
            prev=None
            continue
        q,_,_,f=a.T
        _,_,evidence=interval(q,f,window,False,None)
        row['stable_cuts']=len(evidence['stable_qmax'])
        if row['stable_cuts']<2 or not evidence['strong_peaks']:
            prev=None
            continue
        g=sine(q,f,r,window)
        if prev is not None:
            previous,choice=prev
            difference=2*rms(g-previous)/max(1.e-10,rms(g)+rms(previous))
            row['relative_change']=difference
            if difference<.22:
                info.update(applied=True,alternative=float(limit),chosen=choice[0],relative_change=difference)
                return info,choice
        prev=(g,(float(limit),out,a,drift,check))
    return info,None


def choose(sample,blank,cfg):
    from . import balance
    plus=cfg.get('reduction_method','balanced')=='balanced'
    cfg,dose=balance.dose(cfg) if plus else (cfg,None)
    mode=cfg.get('axis')
    if mode not in ('q','two_theta') or cfg.get('axis_unit')!=('degrees' if mode=='two_theta' else '1/angstrom'):
        raise InputError('invalid_axis_unit','请确认 Q（Å⁻¹）或 2θ（°）。')
    wave=_number(cfg,'wavelength','波长') if mode=='two_theta' else None
    if wave is not None and wave<=0:raise InputError('invalid_wavelength','波长须为正。')
    x,y,_=_parse_pattern(sample,'样品');u,v,_=_parse_pattern(blank,'本底')
    q=_to_q(x,mode,wave,'样品');b=_to_q(u,mode,wave,'本底')
    common=min(usable(q,y),usable(b,v))
    lo=_number(cfg,'qmin','Qmin',max(.5,q[0],b[0]))
    upper=_number(cfg,'qmaxinst','Qmaxinst',common)
    pinned=cfg.get('qmax') is not None
    if 'scale_from' in cfg and 'ruland' not in cfg:raise InputError('profile','给定高 Q 定标起点时请同时指定 Ruland 宽度。')
    mx=_number(cfg,'qmax','Qmax',min(common,upper))
    # A user transform cutoff must not silently change the intensity scale.
    separate=plus and 'ruland' not in cfg and 'qmaxinst' not in cfg
    cap=min(upper,common) if separate or not pinned or 'qmaxinst' in cfg else mx
    if not (max(q[0],b[0])<=lo<mx<=cap+1e-9 and cap<=common+1e-9):
        raise InputError('q_coverage',f'Q 范围须落在实测交集内，且 Qmax 不得超过 Qmaxinst。共同有效上限 {common:.6g} Å⁻¹。')
    for a,label in [(q,'样品'),(b,'空白')]:validate_grid(a,lo,cap,label)
    prior=_number(cfg,'background_scale','空白倍率',1.)
    free='background_scale' not in cfg
    margin=_number(cfg,'scale_tolerance','倍率相对容差',.05 if free else 0.)
    if prior<0 or not 0<=margin<=.2:raise InputError('scale_range','背景倍率非负，相对容差须在 0–0.20 内。')
    mask=(q>=lo)&(q<=cap)
    if mask.sum()<12:raise InputError('few_points','联合策略至少需要 12 个共同范围内的样品点。')
    anchor=None
    if plus:
        prior,anchor=balance.ceiling(q[mask],y[mask],np.interp(q[mask],b,v),free,prior,margin,cfg)
    # Block mismatched exposure/units before normalization can mask their cause.
    net=y[mask]-prior*np.interp(q[mask],b,v)
    upper_band=net[q[mask]>lo+.80*(cap-lo)]
    if len(upper_band)>=10 and np.mean(upper_band<0)>.5 and np.mean(net<0)>.1:
        raise InputError('incompatible_background_scale',f'以空白倍率 {prior:g} 扣除后，高 Q 段有 {np.mean(upper_band<0):.1%} 为负。请核对两文件的计数单位、曝光、通量与透射率，补充有效空白倍率后重试。')
    safe,noises=edge(q[mask],net)
    noisy=safe<q[mask][-1]-1e-9
    if noisy and (separate or not pinned) and not (plus and 'qmaxinst' in cfg):cap=max(mx,safe) if pinned else safe
    rmax=_number(cfg,'rmax','rmax',20.);step=_number(cfg,'rstep','rstep',.02)
    if not 0<step<=rmax or rmax/step>=1e4:raise InputError('invalid_r_grid','请核对 r 网格，最多 10000 点。')
    r=np.arange(int(np.floor(rmax/step+8*np.finfo(float).eps*max(1,rmax/step)))+1)*step
    if mask.sum()*len(r)>100_000_000 or mask.sum()>100000:
        raise InputError('transform_grid_too_large','请缩小 Q 和 r 网格。')
    window=cfg.get('window','none')
    # This re-reduction compares instrument bounds only. Later truncations
    # never refit the normalization. Do not reinterpret measured Ruland settings.
    bounds=[]
    if (separate or not pinned) and not (plus and 'qmaxinst' in cfg) and 'ruland' not in cfg and cap-lo>8 and mask.sum()>200:
        fractions=[1,.975,.95,.925,.9,.875,.85,.825,.8]
        if anchor:fractions+=[.775,.75,.725,.7]
        for frac in fractions:
            limit=float(cap*frac)
            try:
                probe=_standard(sample,blank,dict(cfg,qmin=lo,qmax=limit,background_scale=prior,
                        rstep=.02,rmax=.02,reduction_method='auto'))
                points=np.array(probe['curves']['reciprocal'])
                quality=diagnostic(points,probe['summary']['atomic_density'])
                # Compare actual negative points on the shared grid only. A
                # cropped range has fewer total bins, even for identical counts.
                if frac==1:full=points
                same=points[:-1]
                ref=np.interp(same[:,0],full[:,0],full[:,1])
                quality['added_negative']=int(np.count_nonzero((ref>=0)&(same[:,1]<0)))
            except InputError:
                if frac==1:raise
                continue
            quality.update(limit=limit,cost=quality['check']+quality['near']*.25+
                    12*abs(quality['mean']-1)+10*abs(quality['slope'])+18*(1-frac))
            bounds.append(quality)
            if frac==1 and (quality['check']<2. or (abs(quality['slope'])<.08 and abs(quality['mean']-1)<.1)):
                break
        pick=min(bounds,key=lambda z:z['cost'])
        if (pick['cost']<.7*bounds[0]['cost'] and pick['check']<.65*bounds[0]['check']
                and pick['near']<bounds[0]['near'] and pick['added_negative']==0 and pick['negative']<=.02):
            cap=max(mx,pick['limit']) if pinned else pick['limit']
    trials=[];runs=[]
    for delta in ([0,-.5,.5,-1,1] if margin and prior else [0]):
        k=prior*(1+delta*margin)
        options=dict(cfg,qmin=lo,qmax=cap,background_scale=k,rmax=.02,rstep=.02,reduction_method='auto')
        try:
            out=_standard(sample,blank,options)
        except InputError as e:
            if not delta:raise
            trials.append(dict(scale=k,rejected=str(e)));continue
        a=np.array(out['curves']['reciprocal'])
        stats=diagnostic(a,out['summary']['atomic_density'])
        stats.update(scale=k,trial=delta)
        # RMS of the linear trend about unity in the high-Q interval.
        stats['trend']=float(np.hypot(stats['mean']-1,stats['slope']*.2*(cap-lo)/np.sqrt(12)))
        stats['loss']=stats['near']+stats['check']+6*stats['trend']+100*stats['negative']
        trials.append(stats);runs.append((stats,out,a))
    old,_,_=runs[0]
    accepted=[z for z in runs if abs(z[0]['trial'])<1 and z[0]['near']<old['near']*.95
        and z[0]['check']<old['check']*.95 and z[0]['trend']<=old['trend']+.002
        and z[0]['negative']<=min(.01,old['negative']) and z[0]['noise']<=1.20*old['noise']
        and z[0]['loss']<old['loss']*.90]
    winner=min(runs,key=lambda z:z[0]['loss'])
    chosen=winner if any(winner is z for z in accepted) else runs[0]
    if chosen is not runs[0]:
        # Check short-distance peak preservation before accepting a multiplier.
        a0=runs[0][2];a1=chosen[2]
        rr=np.arange(.6,4.,.01)
        g0,g1=[sine(z[:,0],z[:,3],rr,window) for z in (a0,a1)]
        for j in find_peaks(g0,prominence=.5*rms(g0))[0]:
            # Low-r oscillations used to diagnose the baseline are not
            # independent evidence of a bond. If H is present do not skip them.
            if rr[j]<=1.20 and not re.search('H(?![a-z])',cfg['composition']):continue
            if g0[j]<.8*rms(g0):continue
            idx=np.flatnonzero(abs(rr-rr[j])<=.12)
            u=idx[np.argmax(g1[idx])]
            if abs(rr[u]-rr[j])>.06 or g1[u]<.55*g0[j]:
                chosen=runs[0];break
    st,out,a=chosen
    if st['negative']>.10:raise InputError('over_subtraction','超过 10% 的点为负强度，请核实空白、单位和曝光。')
    drift=None
    if plus and 'ruland' not in cfg and cfg.get('smooth','auto')!='off':
        a,drift=balance.constrained(a,out['summary']['atomic_density'],cfg['composition'],window)
        if drift['applied']:
            st=dict(st,**diagnostic(a,out['summary']['atomic_density']))
    retry=None
    if (plus and not pinned and 'qmaxinst' not in cfg and 'ruland' not in cfg
            and cfg.get('smooth','auto')!='off' and cap>=13. and len(a)<=20000
            and (st['check']>2 or st['near']>4) and st['check']>.5 and st['near']>.5):
        retry,choice=_retry_response(sample,blank,cfg,lo,cap,window,st)
        if choice is not None:
            cap,out,a,drift,check=choice
            st=dict(st,**check)
    cut=None
    if pinned:
        j=np.searchsorted(a[:,0],mx-1.e-10)
        cut=(np.r_[a[:j,0],mx],np.r_[a[:j,3],np.interp(mx,a[:,0],a[:,3])])
    best,tests,evidence=interval(a[:,0],a[:,3],window,pinned,cut)
    end=best['qmax']
    if end<cap-1.e-10:
        j=best['index']
        a=np.vstack([a[:j],[end,np.interp(end,a[:,0],a[:,1]),1+np.interp(end,a[:,0],a[:,3])/end,np.interp(end,a[:,0],a[:,3])]])
    qt,i,s,f=a.T
    gr=sine(qt,f,r,window)
    if not np.isfinite(gr).all():raise InputError('transform_failed','变换值溢出。')
    raw=np.interp(qt,q,y)
    empty=st['scale']*np.interp(qt,b,v)
    original=np.column_stack([qt,raw,empty,raw-empty]).tolist()
    settings=out['settings'];summary=out['summary'];warnings=out['warnings']
    out['curves']=dict(reciprocal=a.tolist(),pdf=np.column_stack([r,gr]).tolist())
    if plus:out['curves']['intensities']=original
    settings.update(qmax=end,qmaxinst=cap,background_scale=st['scale'],reduction_method='joint',
        rmax=float(r[-1]),rstep=step,scale_tolerance=margin)
    summary.update(qmax=end,q_points=len(qt),rmax=float(r[-1]),r_points=len(r),radial_resolution=float(np.pi/end))
    if plus:
        settings['reduction_method']='balanced'
        settings['smooth']=cfg.get('smooth','auto')
        if dose:settings['dose_correction']=dose
        if drift and drift['applied']:
            settings['low_r_method']='legendre'
            settings['correction_coefficients']=drift['coefficients']
            settings['correction_domain']=drift['domain']
            warnings[:]=[w for w in warnings if not w.startswith('高 Q 端 S(Q) 均值偏离')]
            warnings.append('已校正 S(Q) 慢变项。0.03–0.78 Å 为估计区，不用于结构解释。')
        h=qt>lo+.8*(end-lo)
        if np.count_nonzero(h)>2:
            weights=integration_weights(qt[h]);weights/=weights.sum()
            summary.update(high_q_min=float(qt[h][0]),high_q_mean_s=float(weights@s[h]),
                           high_q_rms_s_minus_one=float(np.sqrt(weights@(s[h]-1)**2)))
        summary['negative_intensity_fraction']=float(np.mean(i<0))
    if len(bounds)>1 and cap<bounds[0]['limit']:warnings.append('实测尾段漂移，已比较不同归一化上限，并缩短有效范围。')
    if noisy:warnings.append('高 Q 尾端噪声突增。'+('按指定值保留，请复核。' if pinned or (plus and 'qmaxinst' in cfg) else '已缩短归一化范围。'))
    if step*end>np.pi or r[-1]*np.max(np.diff(qt))>np.pi:warnings.append('Q 或 r 步长可能欠采样，请检查网格。')
    if free and st['negative']>.01:warnings.append('空白倍率未确认且负强度超过 1%，请核对曝光与透射率，暂不自动判相。')
    if anchor:
        warnings.append('空白倍率按非负强度约束估计。它不是独立曝光或透射率记录，禁止据此报告绝对配位数。')
    elif free:warnings.append('未提供独立空白倍率，假设样品和空白已按曝光及通量归一。请核实后再做定量。')
    if len(evidence['stable_qmax'])<2:warnings.append('只有一个截断点通过自洽检查，峰形对截断敏感。')
    if not best['stable']:warnings.append('指定的截断与邻近结果差异明显，请核对峰形。')
    if st['check']>2 or st['near']>4:warnings.append('低 r 偏离明显，可能有背景或仪器响应残差。短程峰和幅值需复核。')
    profile=settings['normalization']=='ruland_high_q'
    why='明确给定仪器响应 · 仍需外标' if profile else '缺少独立尺度标定 · 仅作相对比较'
    note=('实测倍率附近试选' if chosen is not runs[0] and not free else
          '等曝光假设附近试选' if chosen is not runs[0] else '等曝光假设，未找到可靠改进' if free else '保留给定值')
    if dose:note='按采集记录换算'
    if anchor:note='空白强度上界约束' if chosen is runs[0] else '空白上界附近试选'
    out['selection']=dict(policy='balanced-v1' if plus else 'joint-b1',review=bool((free and st['negative']>.01) or st['negative']>.02 or abs(st['mean']-1)>.12 or (st['check']>3. and abs(st['slope'])>.08)),common_max=common,qmaxinst=cap,qmax=end,
        cutoff_source='指定' if pinned else '自动',scale_source=note,prior=prior,scale=st['scale'],
        amplitude=why,absolute_verified=False,bounds=bounds,noise_bins=noises,background_trials=trials,
        q_trials=tests,diagnostics=st,**evidence)
    if plus:
        selection=out['selection']
        sensitivity=balance.sensitivities(qt,raw,empty/st['scale'] if st['scale'] else np.interp(qt,b,v),prior,st['scale'],a,window,summary,settings)
        selection.update(background_bound=anchor,dose=dose,drift=drift,sensitivity=sensitivity)
        if retry:
            selection['response_retry']=retry
            if retry['applied']:
                warnings.append(f"实测尾段不稳定。相邻上限复算后采用 {cap:.2f} Å⁻¹，分辨率降低，弱峰可能未分开。")
            else:
                warnings.append('缩短范围后未找到两次一致的归约，当前曲线只供排查，不能据此认定短键。')
        if st['check']>2. or st['near']>4.:
            selection['review']=True
        if len(evidence['stable_qmax'])<2 and not pinned:
            selection['review']=True
            warnings.append('截断稳定性证据不足，暂不自动判相。')
        if anchor and anchor['provisional']:
            selection['review']=True
            warnings.append('样品与空白量级不匹配，仅作谱形预览，请补充实测倍率。')
        if drift and drift['applied'] and drift['max_abs']>.4:
            warnings.append('平滑修正量较大，仅保留峰位线索，请复核非相干散射及样品容器。')
            selection['review']=True
        if sensitivity.get('peak_shift',0)>.06 or sensitivity.get('height_change',0)>.35:
            selection['review']=True
            warnings.append('短程峰对空白倍率敏感，请复核扣除条件。')
    return out
