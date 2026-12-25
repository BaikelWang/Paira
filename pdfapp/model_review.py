"""Conditional model checks for the supplied CIF. No phase fractions or atom insertion."""
from itertools import combinations
from collections import Counter
import hashlib, re, traceback
import numpy as np
from scipy.signal import find_peaks
from .refinement import read_structure, read_observation, PdfFit
from .short_range import _loss, _window
from .pair_model import _replay

def splits(x,q):
    gap=max(np.pi/q,2*(x[1]-x[0]))
    for t in np.array_split(np.arange(len(x)),3):
        yield (x<x[t[0]]-gap)|(x>x[t[-1]]+gap),t

def scaled(y,vec,w,train):
    gain=max(0.,float((y[train]*w[train])@vec[train])/max(1e-20,float(w[train]@vec[train]**2)))
    return gain,vec*gain

def audit_cif(text,st,exp,missing):
    els=sorted(set(a.element.capitalize()for a in st if a.occupancy>0))
    hint=set(exp.get('elements_hint') or [])
    notes=[]
    gap=sorted(hint-set(els))
    if gap:notes.append('实验表头另含 '+'、'.join(gap)+'，请核对缺失组分或补充第二相 CIF。')
    if hint and set(els)-hint:notes.append('结构与表头元素不完全一致，请检查样品组成。')
    if 'C' in els and 'H' not in els and ('N' in els or 'P' in els):
        notes.append('含碳且含氮或磷，未列氢。若有有机组分，请核对氢位点与溶剂。')
    if missing:notes.append('%d 个位点未提供有效位移参数，需补充同温度结构或核对展宽。'%missing)
    if getattr(st,'_paira_site_types',None):
        notes.append('按整胞计数、化学式和 Z 核对位点标签。'+'、'.join(k+' → '+v for k,v in st._paira_site_types.items())+'。')
    partial=sum(0<a.occupancy<.9999 for a in st)
    if partial:notes.append('%d 个位点部分占位，请核对无序与占位模型。'%partial)
    return dict(elements=els,extra=gap,missing_adp=missing,partial_sites=partial,notes=notes)

def adapt(result,text,cfg,curve,st,w,note):
    """Select one additional constrained width degree of freedom with a band gap.
    Fixed base fit used all observations. The checks validate only the increment.
    """
    x,y,f=curve[:,:3].T
    q=result['settings']['qmax']
    plan=result['fit_strategy']
    a=note['width']=dict(accepted=False,reason='保留原解',before=result['summary']['rw'])
    if (a['before']<.12 or result['settings']['refine_adp'] or len(st)>128 or x[-1]>24 or
        result['summary'].get('sratio') or note['audit']['partial_sites'] or note['audit']['missing_adp']):
        a.update(reason='无须追加展宽，或位点和位移约束不足')
        return
    cen=_window(x,y,np.pi/q)
    if cen is None:
        a.update(reason='首峰区间不完整')
        return
    eng,_,_,labels,_=_replay(text,result,cfg,curve)
    values=[(v(i),eng.getvar(v(i))) for i in range(1,len(st)+1)
            for v in (eng.u11,eng.u22,eng.u33,eng.u12,eng.u13,eng.u23)]
    # Positive scaling of all six tensor entries preserves the site symmetry.
    factors=[1.,.8,1.25,.6,1.6,.45,2.,.32,2.6,.24]
    obs=[]
    for u in factors:
        for var,val in values: eng.setvar(var,val*u)
        eng.calc()
        obs.append(np.array(eng.getpdf_fit()))
    if not np.allclose(f,obs[0],rtol=1.e-6,atol=1.e-7):raise ValueError('baseline replay')
    whole=x>0
    low=x<=5.000001
    peak=np.abs(x-cen)<=.2
    def select(mask):
        gain=np.maximum(0,(np.array(obs)[:,mask]@(w[mask]*y[mask]))/np.maximum(1.e-18,np.array(obs)[:,mask]**2@w[mask]))
        preds=np.array(obs)*gain[:,None]
        err=(preds[:,mask]-y[mask])**2@w[mask]
        i=int(np.argmin(err))
        return i,float(gain[i]),preds[i],preds[0]
    idx,gain,pred,_=select(whole)
    u=factors[idx]
    folds=[];orig=f.copy();out=f.copy()
    for train,t in splits(x,q):
        k,b,h,h0=select(train)
        orig[t]=h0[t];out[t]=h[t]
        folds.append(dict(lo=float(x[t[0]]),hi=float(x[t[-1]]),u=factors[k],before=_loss(y,h0,t,w),after=_loss(y,h,t,w)))
    before,after=_loss(y,orig,whole,w),_loss(y,out,whole,w)
    a.update(u=u,gain=gain,after=_loss(y,pred,whole,w),check=[before,after],folds=folds,
             low=[_loss(y,h,low,w) for h in (f,pred)],peak=[_loss(y,h,peak,w)for h in(f,pred)],center=cen)
    if not idx or a['after']>.98*a['before'] or gain<.35 or gain>2.5 or u in (.24,2.6):
        a.update(reason='收益不足或参数触界')
    elif a['peak'][1]>a['peak'][0] or a['low'][1]>a['low'][0]:
        a.update(reason='首峰或低 r 变差，保留原解')
    elif (after>.98*before or sum(t['after']<t['before'] for t in folds)<2 or
          any(t['after']>t['before']+.06 or abs(np.log(t['u']/u))>.85 for t in folds)):
        a.update(reason='分段复核不稳定，保留原解')
    else:
        for var,val in values:eng.setvar(var,val*u)
        eng.setvar(eng.pscale,result['summary']['scale']*gain)
        eng.calc()
        if not np.allclose(np.asarray(eng.getpdf_fit()),pred,rtol=1.e-6,atol=1.e-7):raise ValueError('scale replay')
        a.update(accepted=True,reason='全窗、首峰、低 r 与分段复核通过',
                 points=np.column_stack((x,y,f,pred)).tolist())
        result['refined_structure']=eng.save_struct_string(1)
        result['summary'].update(rw=a['after'],scale=result['summary']['scale']*gain,profile_U=u)
        result['curves']['fit']=np.column_stack((x,y,pred,y-pred)).tolist()
        plan['constraints'].append('位移张量统一乘以 %.3g，保持各向异性和占位。仅为有效展宽。'%u)
        plan['release_stages'].append('profile_U')
        result['warnings'].append('末步按分段复核调整有效展宽。先前坐标和分段诊断对应调整前模型，位移参数不能用于测温。')
        if 'low_r' in plan:note['prior_low_r']=plan.pop('low_r')

def catalogue(elements,x,y,f,report):
    from .theory import Snapshot
    snap=Snapshot()
    try:
        combos=['-'.join(c)for size in range(1,len(elements)+1)for c in combinations(elements,size)]
        rows=snap.db.execute('select row_id,formula,sg from entries where elements in ('+
                          ','.join('?'*len(combos))+') order by row_id',combos).fetchall()
        report['eligible']=len(rows)
        if not rows:return []
        ids=np.array([r[0]for r in rows])
        mask=(snap.r>=x[0])&(snap.r<=x[-1])
        r=snap.r[mask]
        if len(r)<120:return []
        def unit(v):
            v=v-np.mean(v,axis=-1,keepdims=True)
            return v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1.e-12)
        target=unit(np.array([np.interp(r,x,g)for g in (y-f,y)]))
        scores=np.vstack([unit(snap.v[ids[i:i+512]][:,mask])@target.T for i in range(0,len(rows),512)])
        shortlist=[]
        seen=set()
        for col in [0,1]:
            n=0
            for j in np.argsort(-scores[:,col],kind='stable')[:80]:
                rid,formula,sg=rows[j]
                if (formula,sg) in seen or scores[j,col]<.13:continue
                info,t=snap.model(rid,float(scores[j,col]),n+1)
                if info['atom_count']>110:continue
                seen.add((formula,sg))
                shortlist.append((dict(name=formula+' · COD '+str(info['id']),source=info['source_url'],
                                       hash=info['model_sha256'],origin='COD',sg=sg,assumed=info['assumed_U_count']),t))
                n+=1
                if n>=4:break
        return shortlist
    finally:snap.db.close()

def compare(y,x,f,h,w,q):
    """Compare A+B with A and B separately. All scales nonnegative."""
    def solve(m):
        a,first=scaled(y,f,w,m)
        b,second=scaled(y,h,w,m)
        ok=_loss(y,first,m,w)<=_loss(y,second,m,w)
        single=first if ok else second
        A=np.stack([f[m],h[m]],axis=1)*np.sqrt(w[m,None])
        u,v=np.linalg.lstsq(A,y[m]*np.sqrt(w[m]),rcond=1e-9)[0]
        if u<=0 or v<=0:return single,single,0.
        contribution=v*np.linalg.norm(h[m]*np.sqrt(w[m]))
        portion=contribution/(contribution+u*np.linalg.norm(f[m]*np.sqrt(w[m])))
        return single,u*f+v*h,float(portion)
    allx=x>0
    single,pred,portion=solve(allx)
    base,alt=single.copy(),pred.copy()
    folds=[]
    for tr,t in splits(x,q):
        c,g,b=solve(tr)
        base[t]=c[t];alt[t]=g[t]
        folds.append(dict(lo=float(x[t[0]]),hi=float(x[t[-1]]),portion=b,before=_loss(y,c,t,w),after=_loss(y,g,t,w)))
    cv0,cv1=(_loss(y,z,allx,w) for z in (base,alt))
    s0,s1=(_loss(y,z,allx,w) for z in (single,pred))
    pure=_loss(y,scaled(y,h,w,allx)[1],allx,w)
    cos=float((w*f)@h/np.sqrt((w@f**2)*(w@h**2)))
    # Distinct, resolution-separated positive residual features improved by B.
    res=np.pi/q
    peaks=find_peaks(h,prominence=.18*np.ptp(h),height=.13*max(h),distance=max(1,int(2*res/(x[1]-x[0]))))[0]
    sites=[]
    for i in peaks:
        m=np.abs(x-x[i])<res
        if (min(x[i]-x[0],x[-1]-x[i])>res and y[i]-f[i]>.07*np.ptp(y)
          and np.linalg.norm((y-pred)[m])<.75*np.linalg.norm((y-f)[m])):
            sites.append(float(x[i]))
    stable=bool(all(.07<t['portion']<.93 for t in folds) and
                max(abs(t['portion']-portion) for t in folds)<.18 and
                sum(t['after']<t['before']-.025 for t in folds)>=2 and
                all(t['after']<=t['before']+.015 for t in folds))
    significant=bool(s0-s1>.045 and s1<.86*s0 and cv0-cv1>.04 and cv1<.88*cv0)
    ok=bool(stable and significant and s1<.40 and abs(cos)<.85 and .10<portion<.90 and len(sites)>=2)
    return dict(other=pure,best_single=s0,both=s1,cv=[cv0,cv1],folds=folds,portion=portion,cos=cos,
                sites=sites,stable=stable,gain=significant,support=ok),pred

def screen(result,extra,grid,curve,w,note,safe,secondary):
    cfg=result['settings'];s=result['summary'];q=cfg['qmax']
    x,y,f=curve[:,:3].T
    report=note['phase']=dict(status='limited',title='第二相证据不足',tested=0,failed=0,models=[])
    source=[]
    if extra:
        source.append((dict(origin='input',name='上传的第二份 CIF',hash=hashlib.sha256(extra.encode()).hexdigest()),extra))
    else:
        elements=note.get('allowed') or sorted(set(note['audit']['elements']+note['audit']['extra']))
        if not 1<=len(elements)<=6 or x[-1]>24:
            report['title']='当前范围未检索第二相'
            return
        from .theory import configured
        if not configured():
            report['title']='未配置 COD 理论谱库，需上传第二份 CIF 才能比较第二相'
            return
        source=catalogue(elements,x,y,f,report)
    if not source:
        report['title']='没有可比较的候选，不能排除第二相'
        return
    trials=[]
    for info,t in source:
        try:
            st,encoded,fmt,_,n=read_structure(t,cfg['rmax'],assume_missing_adp=True)
            if extra:
                if fmt!='cif':raise ValueError('secondary must be a CIF')
                info['assumed']=n
                info['name']=('第一份 CIF · ' if result.get('reversed_primary') else '第二份 CIF · ')+' / '.join(sorted({a.element.capitalize()for a in st}))
            if any(a.occupancy<=0 or np.linalg.eigvalsh(a.U).min()<=0 for a in st):
                raise ValueError('invalid displacement or occupancy')
            engine=PdfFit(create_intro=False)
            engine.read_struct_string(encoded,'test')
            origin,end,count=grid
            engine.alloc('X',q,s['qdamp'],float(origin),float(end),int(count))
            engine.setvar(engine.qbroad,s['qbroad'])
            engine.setvar(engine.pscale,1.)
            engine.pdfrange(1,max(float(origin),cfg['effective_rmin']),min(float(end),cfg['rmax']))
            engine.calc()
            h=np.asarray(engine.getpdf_fit())
            if not np.allclose(engine.getR(),x,atol=1.e-7) or not np.isfinite(h).all() or np.linalg.norm(h)<1.e-8:raise ValueError('grid')
            if extra:secondary.append((h,dict(kind='secondary',name=info['name'],family='second',hash=info['hash'])))
            rec,g=compare(y,x,f,h,w,q)
            rec.update(info)
            trials.append((rec,g))
            report['models'].append(rec)
        except Exception as error:
            report['failed']+=1
            report.setdefault('errors',[]).append([info['name'],type(error).__name__])
    report['tested']=len(trials)
    if not trials:
        report['title']='候选结构无法复算，请核对第二相文件'
        return
    best=min([s['rw']]+[v['other']for v,g in trials])
    report['best_single']=best
    rec,g=min(trials,key=lambda t:t[0]['both'])
    report['best']=rec
    separation=best-rec['both']>.045 and rec['both']<.86*best
    if rec['support'] and separation and safe and not report['failed'] and (extra or (not rec.get('assumed') and rec.get('sg')!=note['audit'].get('sg'))):
        report.update(status='supported',title='双相模型获得支持，需独立核实')
    elif best<s['rw']-.07 and best<.82*s['rw']:
        report.update(status='alternative',title='另一单相解释更好，请复核主相',
                      alternative=min(report['models'],key=lambda z:z['other'])['name'])
    elif rec['gain'] and separation:
        report.update(status='review',title='存在额外成分线索，证据不足')
    else:report.update(status='no_gain',title='所试第二相未获充分支持')
    if report['status']=='supported' or rec['gain']:
        report['points']=np.column_stack((x,y,f,g)).tolist()

def run(req,result,record):
    cfg=result['settings']
    if cfg['source_format']!='cif' or not req.get('automatic_fit'):return
    text=req['structure_text']
    data,_,weighted=read_observation(req['pdf_text'],max_rows=100000)
    st=read_structure(text,cfg['rmax'],assume_missing_adp=True)[0]
    info=result['model_review']=dict(version='model-guard-1',audit=audit_cif(text,st,record,cfg['missing_adp_assumption_count']),
        title='有效测量范围不足',status='limited',phase=dict(status='limited',title='暂不判断第二相',tested=0))
    info['audit']['sg']=getattr(getattr(st,'_pdfapp_spacegroup',None),'number',None)
    from .joint_fit import declared
    info['allowed']=declared(req)
    notes=info['audit']['notes']
    q=cfg['qmax']
    curve=np.asarray(result['curves']['fit']);x,y,f=curve[:,:3].T
    if not q or len(x)<60 or np.ptp(x)<max(6,26*np.pi/q) or cfg['rstep']>np.pi/(3*q) or x[-1]>30:
        notes.append('请增加有效 r 范围或核对采样步长及 Qmax。')
        return
    r=data[data[:,0]>0,0]
    grid=cfg.get('model_grid') or [float(r[0]),float(r[-1]),len(r)]
    w=1/np.interp(x,data[:,0],data[:,3])**2 if weighted else np.ones_like(x)
    known=bool(record.get('probe')=='xray' and record.get('quantity')=='G' and record.get('distance_unit') and record.get('signal_unit'))
    safe=bool(known and not record.get('bandwidth') and record.get('window')=='none' and record.get('qmax'))
    info.update(identified=known,verified=safe)
    if req.get('_excluded') or req.get('_swap')==2:notes.append('主模型来自候选 '+(req.get('_roles')or 'ABC')[req.get('_swap',0)]+'。')
    elif result.get('reversed_primary'):notes.append('第一份 CIF 无法稳定精修。下列主模型与精修文件对应第二份 CIF。')
    if not safe:notes.append('请核对探针、单位、Qmax 和变换窗。当前比较只供探索。')
    if known and x[0]<2 and len(st)<=176:
        try:adapt(result,text,dict(model_grid=grid),curve,st,w,info)
        except Exception as ex:
            traceback.print_exc()
            info['width']=dict(accepted=False,reason='位移模型未通过复算',error=type(ex).__name__)
    curve=np.asarray(result['curves']['fit']);x,y,f=curve[:,:3].T
    rw=result['summary']['rw']
    masks=[x<=5.00001,x>5.00001]
    low,far=[_loss(y,f,m,w) if m.sum()>6 else None for m in masks]
    info.update(rw=rw,low=low,far=far)
    secondary=[]
    try:screen(result,req.get('secondary_text'),grid,curve,w,info,safe,secondary)
    except Exception as ex:
        traceback.print_exc()
        info['phase']=dict(status='limited',title='第二相复算未完成',tested=0,error=type(ex).__name__)
    phase=info['phase']['status']
    if phase=='supported':
        status,title='mixture','单相解释不足'
        notes.append('请用独立衍射或标准样验证第二相。双相尺度不等于质量分数。')
    elif phase=='alternative' or rw>=.50 or min(low or 1.,far or 1.)>.55:
        status,title='poor','当前 CIF 拟合不足'
        notes.append('优先核对晶型、化学计量、温度与杂相。高残差不能单独证明混相。')
    elif (low or 0)>.42 and (far or 1)<.35:
        status,title='local_gap','远处吻合，近邻失配'
        notes.append('请检查近邻畸变、局部无序及低 r 归约伪峰。')
    elif (far or 0)>.48 and (low or 1)<.32:
        status,title='short_only','仅近邻吻合'
        notes.append('请检查有限尺寸、堆垛无序和仪器阻尼。')
    elif safe and not info['audit']['extra'] and rw<=.28 and max(v or 0 for v in (low,far))<=.36 and phase!='review' and low is not None and far is not None:
        status,title='compatible','当前范围内相容'
    else:status,title='review','模型仍需复核'
    try:
        from .components import review
        multi=review(req,result,curve,w,record,info,secondary)
        if multi and multi.get('components'):
            status,title='component_review',multi['title']
        elif multi and multi.get('diffuse',{}).get('suspected') and status=='compatible':
            status,title='review','存在短程宽残差'
    except Exception as exc:
        traceback.print_exc()
        info['multi']=dict(status='error',title='组分试算未完成',error=type(exc).__name__,components=[])
        notes.append('组分复核未完成，请复核原曲线。')
    try:
        from .joint_fit import run as refine_phases
        refine_phases(req,result,record,curve,w,info)
        z=info.get('joint',{})
        if z.get('status')=='supported':status,title='mixture','联合精修支持多相'
        elif z.get('status')=='single':status,title='one_phase','联合比较支持单一候选'
        elif z.get('status')=='partial':status,title='review','部分结构获得支持'
        elif z.get('models'):status,title='review','联合比较仍需复核'
        if z.get('rejected'):notes.append('有结构与已确认的元素清单冲突，已排除。')
    except Exception as e:
        traceback.print_exc()
        info['joint']=dict(status='error',selected=[],models=[],parameters=[],peaks=[],reason='联合复核无法完成',diagnostic=str(e)[:160])
    info.update(status=status,title=title)
    if status!='compatible':
        final=info.get('joint',{})
        tail=final.get('reason') if final.get('models') else info['phase']['title']
        result['warnings'].append(title+'。'+(tail or '').rstrip('。')+'。')

def gate(attribution,review):
    """Withhold single-phase interpretation where a rival model is supported."""
    from .parameter_check import called,demote,update
    if not review or not attribution.get('peaks'):return
    phase=review['phase']
    multi=review.get('multi') or {}
    z=review.get('joint')or{}
    conflict=(z.get('status') in ('supported','partial','error') or
        (z.get('status')=='single' and z['selected']!=[z['candidates'][0]['role']]) or
        (z.get('status')=='review' and bool(z.get('models'))))
    veto=conflict or bool(review.get('audit',{}).get('partial_sites')) or bool(multi.get('components')) or multi.get('status')=='error' or (phase['status']=='supported' or (phase['status']=='alternative' and not attribution.get('alternative'))) or not review.get('identified')
    n=0
    for p in attribution['peaks']:
        if not called(p):continue
        if veto:
            demote(attribution,p,'结构或实验定义待复核，暂不作单相归属')
            n+=1
    if n:
        review['withheld']=n
        update(attribution)

def refit_other(req,result,record):
    """Cross-check a same-composition alternative in its original asymmetric CIF.
    Keep uploaded structure, fitted structure and residuals as the primary result.
    """
    info=result.get('model_review',{})
    p=info.get('phase',{})
    if (p.get('status')!='alternative' or not info.get('identified') or req.get('secondary_text')
        or re.search(r'(?im)^\s*#\s*PAIRA_MODEL_ROLE\s*:\s*proxy\b',req['structure_text'])):return
    best=min(p['models'],key=lambda z:z['other'])
    if best['other']>.44 or best['origin']!='COD':return
    import zlib
    from .theory import Snapshot
    from .refinement import fit_automatic
    snap=Snapshot()
    try:
        row=snap.db.execute('select raw_sha256,cif_zlib from entries join files using(cod_id) join sources using(cod_id) where model_sha256=? limit 1',(best['hash'],)).fetchone()
        raw=zlib.decompress(row['cif_zlib'])
        if hashlib.sha256(raw).hexdigest()!=row['raw_sha256']:return
        t=raw.decode('utf-8-sig')
    finally:snap.db.close()
    def formula(txt):
        st=read_structure(txt,result['settings']['rmax'],assume_missing_adp=True)[0]
        if len(st)>96 or any(abs(v.occupancy-1.)>1.e-6 for v in st):return None
        counts=Counter(v.element.capitalize()for v in st)
        return {k:round(v/len(st),6)for k,v in counts.items()}
    el=formula(t)
    if not el or el!=formula(req['structure_text']):return
    alt=fit_automatic(req['pdf_text'],t,req['config'],estimate_qdamp=req.get('estimate_qdamp') is True)
    alt['experiment']=record
    data,_,weighted=read_observation(req['pdf_text'],max_rows=100000)
    r=data[data[:,0]>0,0]
    alt_curve=np.asarray(alt['curves']['fit'])
    cfg=dict(model_grid=alt['settings'].get('model_grid') or [float(r[0]),float(r[-1]),len(r)])
    st=read_structure(t,alt['settings']['rmax'],assume_missing_adp=True)[0]
    prior=dict(audit=audit_cif(t,st,record,alt['settings']['missing_adp_assumption_count']))
    weight=1/np.interp(alt_curve[:,0],data[:,0],data[:,3])**2 if weighted else np.ones(len(alt_curve))
    adapt(alt,t,cfg,alt_curve,st,weight,prior)
    x,y,f= np.asarray(result['curves']['fit'])[:,:3].T
    xx,yy,g=np.asarray(alt['curves']['fit'])[:,:3].T
    if not (np.array_equal(x,xx) and np.array_equal(y,yy)):return
    w=weight
    first=_window(x,y,np.pi/result['settings']['qmax'])
    checks=[_loss(y,h,x<=5,w) for h in (f,g)]
    wings=[_loss(y,h,np.abs(x-first)<=.2,w) for h in (f,g)] if first else []
    folds=[]
    for tr,tst in splits(x,result['settings']['qmax']):
        folds.append([_loss(y,scaled(y,h,w,tr)[1],tst,w) for h in(f,g)])
    accepted=bool(alt['summary']['rw']<min(.42,.8*info['rw']) and checks[1]<checks[0] and wings and
                  wings[1]<=wings[0] and all(b<a for a,b in folds))
    info['challenger']=dict(accepted=accepted,name=best['name'],source=best['source'],low=checks,peak=wings,
          rw=alt['summary']['rw'],folds=folds,hash=row['raw_sha256'],center=first,
          points=np.column_stack((x,y,f,g)).tolist(),structure=alt['refined_structure'],
          strategy=alt['fit_strategy'],summary=alt['summary'],width={k:v for k,v in prior['width'].items() if k!='points'})
    if accepted:
        info['title']='发现更合适的同组成模型'
        result['warnings'].append('原 CIF 与精修文件保留。局部峰表以更匹配的 '+best['name']+' 为条件，不能单独确认晶相。')
        return t,alt
