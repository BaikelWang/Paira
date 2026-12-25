"""Profile one PDFfit2 short-distance width ratio without moving atomic sites.

Only for explicit ordered single-phase X-ray CIFs. The cutoff is a gap in the
heavy-atom distance table, never optimized against measured intensities.
Each fold profiles the parameter on its training data only. No new information
about chemistry or site order is inferred from the width scale.
"""
import numpy as np
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d

def _loss(y,f,mask,weight):
    w=weight[mask]
    den=np.dot(w,y[mask]**2)
    if den<=1e-24 or not np.isfinite(den):return None
    return float(np.sqrt(np.dot(w,(y[mask]-f[mask])**2)/den))

def _window(x,y,res):
    step=x[1]-x[0]
    smooth=gaussian_filter1d(y,float(np.clip(.14*res/step,.52,5.)))
    band=(x>=x[0])&(x<=min(5,x[-1]))
    if band.sum()<12:return
    ampl=np.ptp(smooth[band])
    noise=np.median(np.abs(np.diff(y[band],n=2)))*.61
    idx,_=find_peaks(smooth,prominence=max(6*noise,.084*ampl),
                       width=max(1.55,.54*res/step),height=max(2*noise,.02*ampl))
    for i in idx:
        if x[i]>3.5:break
        if x[i]-x[0]<.2 or x[-1]-x[i]<.2:continue
        # Sub-grid vertex. This is a diagnostic window, not the peak detector.
        a,b,c=smooth[i-1:i+2]
        shift=np.clip(.5*(a-c)/(a-2*b+c),-.5,.5) if 2*b>a+c else 0.
        return float(x[i]+step*shift)

def metrics(curve,center,w):
    x,y,f=curve[:,:3].T
    return dict(rw=_loss(y,f,np.ones(len(x),bool),w),
                low=_loss(y,f,x<=5.,w),
                peak=_loss(y,f,np.abs(x-center)<=.2,w))

def _gap(base,xyz,atoms,center,res):
    from .pair_model import _translations
    cutoff=center+.95
    tr=_translations(base,cutoff,len(atoms))
    heavy=xyz[[k for k,a in enumerate(atoms) if a not in ("H","D")]]
    distances=[]
    for p in heavy:
        d=np.linalg.norm(((heavy-p)[:,None,:]+tr)@base,axis=2)
        distances.extend(d[(d>.4)&(d<cutoff)])
    if not distances:return
    d=np.unique(np.round(distances,6))
    if abs(d[0]-center)>max(1.4*res,.19):return
    # Never cut through the unresolved first group or a continuous distribution.
    for a,b in zip(d,np.r_[d[1:],cutoff]):
        if a>center+.36:return
        if b-a>=max(1.4*res,.20) and b>center+max(1.2*res,.16):
            return float(min((a+b)/2,a+.32))

def _profile(result,summary,text,grid,curve,w,target,res,train,full):
    from .pair_model import _replay
    engine,base,xyz,atoms,_=_replay(text,dict(result,summary=summary),dict(model_grid=grid),curve)
    if engine.getvar(engine.delta1) or engine.getvar(engine.delta2) or engine.getvar(engine.rcut):return
    cut=_gap(base,xyz,atoms,target,res)
    if not cut:return
    x,y=curve[:,:2].T
    engine.calc()
    orig=np.array(engine.getpdf_fit())
    if full and not np.allclose(orig,curve[:,2],atol=1.e-7,rtol=1.e-6):return
    near=np.abs(x-target)<=.20
    low=x<=5.
    def eval_curve(f):
        values=[_loss(y,f,train&mask,w) for mask in [np.ones(len(x),bool),low,near]]
        if None in values or not np.all(np.isfinite(values)):return
        return values
    start=eval_curve(orig)
    if not start or start[2]<.18:return
    # Freeze cell, coordinates, Uij, instrument, and scale. Search a small
    # bounded set. Evaluate the original weighted Rw on exactly the same grid.
    engine.setvar(engine.rcut,cut)
    candidates=[]
    for sr in (.9,.8,.7,.65,.6,.55,.5,.45,.4,.35,.3):
        engine.setvar(engine.sratio,sr)
        engine.calc()
        f=np.array(engine.getpdf_fit())
        scores=eval_curve(f)
        if scores is None:continue
        if any(b>=a for a,b in zip(start,scores)):continue
        loss=float(np.mean(np.asarray(scores)/np.maximum(start,1.e-12)))
        candidates.append((loss,sr,scores,f))
    if not candidates:return
    _,sr,scores,f=min(candidates,key=lambda c:c[0])
    # A shorter profile must help both sides of the peak. Never compensate
    # a displaced centre by sharpening just one side of a strong maximum.
    for zone in (near&(x<=target),near&(x>target)):
        m=train&zone
        if m.sum()<3 or np.sum(w[m]*(f[m]-y[m])**2)>1.02*np.sum(w[m]*(orig[m]-y[m])**2):
            return
    if scores[2]>.92*start[2] or scores[1]>.99*start[1] or scores[0]>.997*start[0]:return
    entry=dict(cut=cut,sratio=sr,values=scores,initial=start)
    if full:
        engine.setvar(engine.sratio,sr)
        engine.calc()
        entry["structure"]=engine.save_struct_string(1)
    return entry,orig,f

def refine(result,text,data,weighted,folds,seeds,reference):
    plan=result['fit_strategy']
    cfg,s=result['settings'],result['summary']
    curve=np.asarray(result['curves']['fit'])
    x,y,f=curve[:,:3].T
    if cfg['qmax']<=0 or cfg['rmin']>2.5 or x[-1]<5 or len(x)<24:return
    res=np.pi/cfg['qmax']
    step=cfg['rstep']
    if step>.5*res:return
    center=_window(x,y,res)
    if center is None:return
    ids=np.rint((x-data[0,0])/step).astype(int)
    if not np.allclose(data[ids,0],x,atol=1.e-6):return
    w=1/data[ids,3]**2 if weighted else np.ones(len(x))
    before=metrics(curve,center,w)
    if any(v is None or not np.isfinite(v) for v in before.values()):return
    note=dict(center=center,low_start=float(x[0]),low_stop=5.,half_window=.2,
              before=before,after=before.copy(),accepted=False,reason='沿用全谱参数。')
    plan['low_r']=note
    if reference is not None and np.allclose(reference[:,0],x):
        note["scale_only"]=metrics(reference,center,w)
    if not folds or len(seeds)!=len(folds)+1:
        note['reason']='没有足够的留出区间，未追加短程参数。';return
    if s['delta2']>0:
        note['reason']='沿用已验证的 δ₂，不叠加短程峰宽修正。';return
    if before['peak']<.18:
        note['reason']='短程峰偏差较小，保持原参数。';return
    if s['atom_count']>96 or cfg['source_format']!='cif':return
    r=data[data[:,0]>0,0]
    grid=[float(r[0]),float(r[-1]),len(r)]
    try:
        candidate=_profile(result,s,text,grid,curve,w,center,res,np.ones(len(x),bool),True)
        if not candidate:
            note['reason']='未找到能同时改善全谱、低 r 和峰两侧的独立近邻组。';return
        best,original,final=candidate
        stats=[]
        for (_,train,val),seed in zip(folds,seeds[1:]):
            train=train[ids];val=val[ids]
            # Choose the peak window from the training prefix alone.
            z=_window(x[train],y[train],res)
            if z is None:break
            fit=_profile(result,seed,text,grid,curve,w,z,res,train,False)
            if not fit:break
            row,a,b=fit
            row['old_cv']=_loss(y,a,val,w)
            row['new_cv']=_loss(y,b,val,w)
            row['test_norm']=float(np.dot(w[val],y[val]**2))
            stats.append(row)
        note['trials']=stats
        if len(stats)!=len(folds) or any(abs(t['sratio']-best['sratio'])>.20+1e-8 for t in stats):
            note['reason']='不同训练区间下修正不稳定，已回退。';return
        denom=sum(t['test_norm'] for t in stats)
        cv=lambda key:float(np.sqrt(sum(t[key]**2*t['test_norm'] for t in stats)/denom))
        if (not np.isclose(cv('old_cv'),plan['cv_rw'],rtol=2.e-5,atol=1.e-6)
            or cv('new_cv')>1.01*cv('old_cv')
            or any(t['new_cv']>1.03*t['old_cv'] for t in stats)):
            note['reason']='远端留出验证未通过，已回退。';return
        note.update(accepted=True,reason='短程峰宽修正通过。远端留出只检查有无退化，未独立测定第一峰。',
                    cut=best['cut'],sratio=best['sratio'],base_cv=plan['cv_rw'])
        s.update(rcut=best['cut'],sratio=best['sratio'],rw=best['values'][0])
        cfg.update(rcut=s['rcut'],sratio=s['sratio'],refine_sratio=True)
        result['refined_structure']=best['structure']
        curve[:,2]=final;curve[:,3]=y-final
        result['curves']['fit']=curve.tolist()
        note['after']=metrics(curve,center,w)
        if best['sratio']<=.30:
            note['reason']+=' 峰宽比例在试算下界，需复核。'
            result['warnings'].append('短程峰宽比例触及试算下界，不宜据此推断热振动或有序程度。')
        plan['cv_rw']=cv('new_cv')
        for name in ('release_order','fit_parameters','release_stages'):plan[name].append('sratio')
        plan['constraints'].append('按非氢近邻间隙固定 rcut=%.4f Å，短程宽度乘 %.2f。该步不动坐标和占位。'%(s['rcut'],s['sratio']))
        plan['checks'].append(dict(step='sratio',accepted=True,full_rw=s['rw'],holdout_rw=plan['cv_rw'],
                                   fold_rw=[t['new_cv'] for t in stats],reason=note['reason']))
    except (RuntimeError,ValueError,ArithmeticError,IndexError,KeyError) as exc:
        note['reason']='短程校验不可用，保留全谱解。'
        note['diagnostic']=type(exc).__name__
