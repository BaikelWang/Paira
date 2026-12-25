"""Optional final step after width and scale selection, single X-ray CIF.
Band fits are conditional diagnostics. Forward validation re-creates each
prefix model on its own nuisance parameters. No piecewise output curves.
"""
import hashlib, time, re, copy
import numpy as np
from .pair_model import _replay
from .short_range import _loss,metrics,_window
from .site_motion import Skip,require,prepare,check

def ranges(x,y,w,f,res):
    out=[]
    for lo,hi in [(0.,5.),(5.,10.),(10.,np.inf)]:
        m=(x>lo+1e-8)&(x<=hi+1e-8)
        if m.sum()<8 or np.ptp(x[m])<max(1.,7*res):continue
        v=_loss(y,f,m,w)
        if v is not None:
            out.append((m,dict(lo=float(x[m][0]),hi=float(x[m][-1]),before=v,final=v)))
    return out

def grade(note,result):
    plan=result['fit_strategy']
    vals=[p['final']for p in note['bands']]
    peak=plan.get('low_r',{}).get('after',{}).get('peak')
    rw=result['summary']['rw']
    if note.get('proxy'):state,title='review','替代模型，仅供对照'
    elif rw>.45 or (vals and min(vals)>.35):state,title='poor','当前模型解释不足'
    elif len(vals)<2 or peak is None or not plan.get('cv_rw'):
        state,title='review','验证范围不足'
    elif max(vals)>.35 or peak>.35 or rw>.35 or plan['cv_rw']>.35:
        state,title='partial','仅部分区间吻合'
    elif result['summary'].get('sratio',1)<=.30 or note.get('limited'):
        state,title='review','接近约束边界，需复核'
    else:state,title='compatible','各段与模型相容'
    note.update(state=state,title=title,final_rw=rw,final_cv=plan.get('cv_rw'))
    note['interpretation']='只评价当前 CIF 与本次拟合条件。残差也可能来自仪器、峰宽、无序或多相，不能单凭它认定物相。'

def _solve(engine,base,xyz,links,modes,y,w,train,extra,bound,deadline,joint=False,anchor=None,local_masks=(),short_prior=False):
    # A damped Gauss-Newton step in real-space modes. Recompute exact PDFfit2
    # predictions on every proposal; the finite-difference curve is never saved.
    inv=np.linalg.inv(base)
    dim=modes.shape[2]
    p=dim+2*int(joint)
    scale=engine.getvar(engine.pscale)
    if joint:
        tensors=[(v(i),engine.getvar(v(i))) for i in range(1,len(xyz)+1)
                 for v in (engine.u11,engine.u22,engine.u33,engine.u12,engine.u13,engine.u23)]
    def allowed(q):
        return not joint or (abs(q[-2])<=.22 and abs(q[-1])<=.42 and
                             max(abs(v)for _,v in tensors)*np.exp(q[-1])<=.2)
    origin=np.zeros_like(xyz) if anchor is None else anchor
    def displacement(q):return origin+modes@q[:dim]
    args=[(var(j+1),j,k)for j in range(len(xyz))for k,var in enumerate((engine.x,engine.y,engine.z))]
    def calc(q):
        require(time.monotonic()<deadline,'坐标试配到达时间上限，保留原解。')
        delta=displacement(q)
        if joint:
            require(allowed(q),'尺度或位移张量越界。')
            engine.setvar(engine.pscale,scale*np.exp(q[-2]))
            u=np.exp(q[-1])
            for v,a in tensors:engine.setvar(v,float(a*u))
        ok,_=check(delta,links,bound)
        require(ok,'试配超出近邻约束。')
        trial=xyz+delta@inv
        for v,j,k in args:engine.setvar(v,float(trial[j,k]))
        engine.calc()
        f=np.array(engine.getpdf_fit())
        require(np.isfinite(f).all() and len(f)==len(y),'坐标试配未生成有效曲线。')
        return f
    def step(q,J,f,m):
        # Scale penalty by observed energy so rescaling an experiment does
        # not alter coordinate regularization. Penalize displacement from CIF.
        root=np.sqrt(w[m]/np.dot(w[m],y[m]**2))
        A=J[m]*root[:,None]
        b=(y[m]-f[m])*root
        H=A.T@A
        amp=float(np.clip((_loss(y,orig,m,w)/.35)**2,.04,1.))
        ridge=max(4.*amp,.018*np.trace(H[:dim,:dim])/dim)
        prior=ridge*np.eye(p)
        prior[:dim,:dim]+=6.25*amp*chemical
        if joint:
            # Weak Gaussian penalties on log scale and a common log U factor.
            # Preserve positivity, anisotropy and equality of all tied sites.
            prior[-2,-2]=.06
            prior[-1,-1]=.045
        if short_prior:
            # Small local perturbations relative to a pre-fitted global model.
            prior[:dim,:dim]*=2.5
            prior[-2,-2]=.65
            prior[-1,-1]=.30
        dq=np.linalg.solve(H+prior,A.T@b-prior@q)
        # Backtrack in the admissible region, no projection onto a boundary.
        for k in range(8):
            c=q+dq*(.5**k)
            if not allowed(c):continue
            ok,g=check(displacement(c),links,bound)
            if ok and g['max_move']<=.062:
                if joint and (g['max_move']>=.0599 or g['max_bond_change']>=.0769 or
                              abs(c[-1])>=.405 or abs(c[-2])>=.21):continue
                return c
        return q
    q=np.zeros(p)
    orig=f=calc(q)
    guards=[]
    for mask,weight,tolerance in local_masks:
        score=_loss(y,orig,mask,weight)
        if score is not None:guards.append((mask,weight,score*tolerance))
    ii,jj,dr,rr,_=links
    near=rr<2.85
    stretch=np.einsum('ijk,ij->ik',(modes[jj]-modes[ii])[near],(dr/rr[:,None])[near])
    chemical=(stretch.T@stretch)/max(1,len(stretch))
    for it in range(3):
        J=np.empty((len(f),p))
        h=.0006
        for i,unit in enumerate(np.eye(p)):
            if joint and i==dim:
                J[:,i]=f
            elif it==0:
                J[:,i]=(calc(q+h*unit)-calc(q-h*unit))/(2*h)
            else:
                sign=1 if allowed(q+h*unit) and check(displacement(q+h*unit),links,bound)[0] else -1
                J[:,i]=(calc(q+sign*h*unit)-f)/(sign*h)
        if not it:
            for m,row in extra:
                if (row['hi']-row['lo'])/row['resolution']<3*p:continue
                t=step(q,J,f,m)
                pred=calc(t)
                loss=_loss(y,pred,m,w)
                if loss<row['before']:
                    row.update(conditional=loss,move=float(np.max(np.linalg.norm(displacement(t),axis=1))),
                               coefficients=t.tolist())
                else:row.update(conditional=row['before'],move=0.,coefficients=q.tolist())
        nxt=step(q,J,f,train)
        if np.linalg.norm(nxt-q)<.00008:break
        # Search only along this training step. Use the identical schedule
        # for independent prefixes, never inspect a future band here.
        for attempt in range(4 if joint else 1):
            trial=q+(nxt-q)*(.5**attempt)
            pred=calc(trial)
            if _loss(y,pred,train,w)>=_loss(y,f,train,w):continue
            if joint and any(_loss(y,pred,region,weight)>limit
                             for region,weight,limit in guards):continue
            q,f=trial,pred
            break
        else:break
    f=calc(q)
    factors=np.exp(q[-2:]).tolist() if joint else [1.,1.]
    return orig,f,displacement(q),factors

def _trial(note,result,structure,text,data,folds,seeds,curve,ids,w,bands,res,deadline,joint=False,anchors=None):
    if anchors is None:anchors=[]
    plan=result['fit_strategy']
    low=plan.get('low_r',{})
    require(not note['proxy'],'替代结构不用于坐标精修。')
    require(len(folds)==3 and len(seeds)==4 and len(bands)>=2,'缺少三个可验证的远端区间。')
    require(len(structure)<=192,'超过 192 个位点，仅给出分段诊断。')
    require(all(a.occupancy==1 for a in structure),'部分占位或混位，保留原位。')
    require(result['settings']['rmax']<=30,'超过 30 Å，仅给出分段诊断。')
    x,y,f=curve[:,:3].T
    r=data[data[:,0]>0,0];grid=dict(model_grid=[r[0],r[-1],len(r)])
    cap=min(6,int(np.ptp(x[folds[0][1][ids]])/(5*res)))
    if joint:cap=min(cap, int(np.ptp(x[folds[0][1][ids]])/(5*res))-2)
    require(cap>0,'近端独立分辨单元不足。')
    def solve(s,m,full,index=0):
        engine,base,xyz,atoms,_=_replay(text,dict(result,summary=s),grid,curve)
        rec=note if full else {}
        modes,links=prepare(structure,base,xyz,atoms,cap,rec)
        bound=max(.5,np.sqrt(s['delta2']),engine.getvar(engine.delta1))
        # Protect nearby peaks from long-range signal dominance. Re-detect
        # the window on each prefix, without reference to held-out values.
        wt=w.copy()
        center=_window(x[m],y[m],res)
        if center is not None:
            z=m&(np.abs(x-center)<=.20);short=m&(x<=5.)
            E=lambda mask:float(np.dot(w[mask],y[mask]**2))
            if E(z)>0 and E(short)>0:
                wt=w*(.65+.20*short*(E(m)/E(short))+.15*z*min(200.,E(m)/E(z)))
        anchor=anchors[index] if joint and anchors else None
        masks=[]
        if joint:
            if center is not None:masks.append((m&(abs(x-center)<=.20),w,1.))
            for l,h,ratio in [(0.,5.,1.),(5.,10.,1.018),(10.,np.inf,1.018)]:
                cut=m&(x>l+1e-8)&(x<=h+1e-8)
                if cut.sum()>=8 and np.ptp(x[cut])>=max(1.,7*res):masks.append((cut,w,ratio))
        a,b,d,factors=_solve(engine,base,xyz,links,modes,y,wt,m,bands if full and not joint else [],bound,deadline,joint,anchor,masks)
        if not joint:anchors.append(d.copy())
        return a,b,d,engine,base,xyz,atoms,links,factors
    orig,pred,d,engine,base,xyz,atoms,links,factors=solve(result['summary'],np.ones(len(x),bool),True)
    require(np.allclose(orig,f,rtol=1.e-6,atol=1.e-7),'原坐标复算未闭合，保持原位。')
    if joint:
        note.update(scale_ratio=factors[0],u_ratio=factors[1])
    g=check(d,links,.5)[1]
    note.update(**g,trial_rw=_loss(y,pred,x>0,w))
    cand=curve.copy();cand[:,2]=pred;cand[:,3]=y-pred
    for m,row in bands:row['trial']=_loss(y,pred,m,w)
    if low:
        a=low['after']
        b=metrics(cand,low['center'],w)
        note.update(peak_before=a['peak'],peak_trial=b['peak'])
    require(note['trial_rw']<note['initial_rw']*.998,'全窗误差未降低 0.2%，保持原位。')
    require(all(t['trial']<=1.02*t['before'] for _,t in bands),'有区间误差相对增加超过 2%，已回退。')
    if low:require(b['peak']<=a['peak']+1.e-8 and b['low']<=a['low']+1.e-8,'低 r 或首峰误差增大，已回退。')
    require(low or x[0]>2.5,'未识别到可核验的完整首峰，保持原位。')
    note['limited']=g['max_move']>.060 or g['max_bond_change']>.077
    require(not note['limited'],'位移或近邻变化接近约束上限，已回退。')
    if joint:require(abs(np.log(factors[0]))<.215 and abs(np.log(factors[1]))<.41,'联合参数接近上限，已回退。')
    trials=note['validation']=[]
    for j,(_,u,v) in enumerate(folds):
        seed=dict(seeds[j+1])
        if low.get('accepted'):
            old=low['trials'][j]
            seed.update(sratio=old['sratio'],rcut=old['cut'])
        u=u[ids];v=v[ids]
        old,cur,dt,*fold_result=solve(seed,u,False,j+1)
        if joint:
            drift=np.abs(np.log(np.asarray(fold_result[-1])/factors))
            require(drift[0]<.15 and drift[1]<.28,'不同训练段的尺度或展宽不一致。')
        trials.append(dict(factors=fold_result[-1],before=_loss(y,old,v,w),after=_loss(y,cur,v,w),
                           norm=float(np.dot(w[v],y[v]**2)),
                           drift=float(np.max(np.linalg.norm(dt-d,axis=1)))))
    def cv(k):return float(np.sqrt(sum(z[k]**2*z['norm'] for z in trials)/sum(z['norm'] for z in trials)))
    note.update(cv_before=cv('before'),cv_trial=cv('after'))
    require(np.isclose(plan['cv_rw'],cv('before'),rtol=2.e-5,atol=1.e-6),'分段起点未复现，已回退。')
    require(max(t['drift'] for t in trials)<=.035,'换训练区间后原子位置不稳定，已回退。')
    require(cv('after')<cv('before') and all(t['after']<=1.025*t['before'] for t in trials),
            '分段留出误差未稳定改善，已回退。')
    shift=d@np.linalg.inv(base)
    rows=[dict(index=i+1,element=atoms[i],initial=v.tolist(),final=(v+shift[i]).tolist(),
               move=float(np.linalg.norm(d[i]))) for i,v in enumerate(xyz)]
    stru=engine.save_struct_string(1)
    change=dict(fractional=shift.tolist(),sites=rows,source=hashlib.sha256(text.encode()).hexdigest(),
                structure_hash=hashlib.sha256(stru.encode()).hexdigest())
    # Require an exact replay using the same path that feeds the partial PDFs.
    summary=dict(result['summary'])
    if joint:
        summary['scale']*=factors[0]
        if 'u_iso_groups' in summary:summary['u_iso_groups']=[u*factors[1] for u in summary['u_iso_groups']]
        elif 'u_iso' in summary:summary['u_iso']*=factors[1]
        else:summary['tensor_factor']=factors[1]
    trial=dict(result,site_refinement=change,summary=summary)
    e,*_=_replay(text,trial,grid,curve);e.calc()
    require(np.allclose(e.getpdf_fit(),pred,rtol=1e-7,atol=1e-8),'精修坐标复算未闭合，已回退。')
    result.update(refined_structure=stru,site_refinement=change,summary=summary)
    result['curves']['fit']=cand.tolist()
    result['summary']['rw']=note['trial_rw']
    result['settings']['refine_coordinates']=True
    if low:low.update(after=b)
    for _,row in bands:row['final']=row['trial']
    note.update(accepted=True,reason='全窗和留出段同时改善，采用一套共享坐标。',
                largest=sorted(rows,key=lambda v:-v['move'])[:3])
    plan['cv_rw']=cv('after')
    for name in ('release_order','fit_parameters','release_stages'):plan[name].append('coordinates')
    plan['constraints'].append('最后按 %s 的等价关系联动位点，固定占位和前序参数。单原子移动 ≤ 0.065 Å。'%note['group'])

def refine(result,structure,text,data,weighted,folds,seeds,start):
    if result['settings']['qmax']<=0:return
    curve=np.asarray(result['curves']['fit'])
    x,y,f=curve[:,:3].T
    res=max(result['settings']['rstep'],np.pi/result['settings']['qmax'])
    ids=np.rint((x-data[0,0])/result['settings']['rstep']).astype(int)
    if ids.max()>=len(data) or not np.allclose(data[ids,0],x,atol=1.e-6):return
    w=1/data[ids,3]**2 if weighted else np.ones(len(x))
    bands=ranges(x,y,w,f,res)
    for _,row in bands:row['resolution']=float(res)
    plan=result['fit_strategy']
    note=plan['coordinate_fit']=dict(accepted=False,initial_rw=result['summary']['rw'],
        proxy=bool(re.search(r'(?im)^\s*#\s*PAIRA_MODEL_ROLE\s*:\s*proxy\b',text)),
        bands=[b for _,b in bands],source='conditional_single_step',initial_cv=plan.get('cv_rw'))
    original=copy.deepcopy(result)
    anchors=[]
    try:
        _trial(note,result,structure,text,data,folds,seeds,curve,ids,w,bands,res,min(start+99,time.monotonic()+34),anchors=anchors)
    except Skip as ex:note['reason']=str(ex)
    except (ValueError,TypeError,RuntimeError,IndexError,KeyError,ArithmeticError) as ex:
        import traceback
        traceback.print_exc()
        note.update(diagnostic=type(ex).__name__,reason='坐标试配未完成，保留原解。')
    grade(note,result)
    plan['checks'].append(dict(step='coordinates',accepted=note['accepted'],full_rw=note.get('trial_rw'),
                         holdout_rw=note.get('cv_trial'),fold_rw=[t['after']for t in note.get('validation',[])],
                         reason=note['reason']))
    if note.get('modes') and not note.get('diagnostic') and not note.get('proxy'):
        from .joint import compare
        compare(original,result,structure,text,data,folds,seeds,curve,ids,w,bands,res,start,anchors if note["accepted"] else [])
