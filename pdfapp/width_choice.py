"""Select a local width family using only observed pairs on the fitted grid."""
import numpy as np
from .site_motion import require, Skip
from .local_model import _stats
from .short_range import _window
from .contact_width import profiles
from .pair_model import _replay

def choose(note,profiles0,curve,w,res):
    x,y,f=curve[:,:3].T
    roi=x<=6.5000001;low=x<=5.0000001
    first=_window(x,y,res)
    require(first is not None,'缺少完整首峰')
    core=abs(x-first)<=.2
    params=[];mats=[]
    for opts,mat in profiles0:
        params.append(opts);mats.append(mat)
    models=np.array([m.sum(0) for m in mats])
    costs=np.array([len(u)for u in params])
    def fit(rows):
        a=models[:,rows];b=y[rows];weight=w[rows]
        scales=np.clip((a@(weight*b))/np.maximum(a**2@weight,1e-16),.85,1.15)
        err=np.sqrt(((a*scales[:,None]-b)**2@weight)/max(1e-14,weight@b**2))
        rank=err*(1+.012*costs)
        k=int(np.argmin(rank))
        return k,scales,err
    k,g,loss=fit(roi)
    win=params[k]
    val=models[k]*g[k]
    stats=lambda m:_stats(y,f,val,m,w)
    note.update(region=[float(x[0]),float(x[roi][-1])],center=first,options=win,scale=float(g[k]),
        short=stats(roi),peak=stats(core),low=stats(low),all_range=stats(x>0),
        fixed_score=float(loss[0]),trials=len(params))
    scores={}
    for u,l in zip(params,loss):
        name='+'.join(sorted(u)) or 'control'
        if name not in scores or scores[name]['rw']>l:
            scores[name]=dict(rw=float(l),options=u)
    note['families']=scores
    require(k!=0,'同尺度对照足以解释')
    checks=note['checks']=[]
    yy=[];fy=[];cy=[];py=[];ww=[]
    for seg in np.array_split(np.flatnonzero(roi),3):
        hold=np.zeros_like(roi);hold[seg]=True
        train=roi&((x<x[seg[0]]-res)|(x>x[seg[-1]]+res))
        require(train.sum()*(x[1]-x[0])>=12*res,'分段分辨单元不足')
        h,gs,_=fit(train)
        ctrl=gs[0]*models[0];pred=gs[h]*models[h]
        checks.append(dict(lo=float(x[seg[0]]),hi=float(x[seg[-1]]),options=params[h],
                   scale=float(gs[h]),control=_stats(y,f,ctrl,hold,w)['after'],**_stats(y,f,pred,hold,w)))
        for arr,ls in [(y,yy),(f,fy),(ctrl,cy),(pred,py),(w,ww)]:ls.extend(arr[seg])
    y0=np.array(yy);ww=np.array(ww)
    def cv(v):return float(np.sqrt(ww@(y0-v)**2/(ww@y0**2)))
    note['validation']=dict(before=cv(fy),control=cv(cy),after=cv(py))
    note['stable']=sum(bool(set(t['options'])&set(win))for t in checks)
    require(loss[k]<=.975*min(loss[0],note['short']['before']),'相对原解和同尺度对照收益不足')
    require(note['peak']['after']<=note['peak']['before'] and note['low']['after']<=note['low']['before'],'首峰或低 r 变差')
    require(note['stable']>=2 and cv(py)<.985*min(cv(fy),cv(cy)) and
            sum(t['after']<t['before'] for t in checks)>=2 and
            all(t['after']<=1.05*t['before'] for t in checks),'分段重选模型不稳定')
    require(.85<g[k]<1.15,'局部尺度触界')
    note['grid_edge']=any(value in (.72,1.42,.34,.84,1.45,.82,1.52,.18,.045) for value in win.values())
    return val,mats[k]*g[k]

def trial(a,v,result,text,config,curve,parts,weight):
    note=a['width_choice']=dict(accepted=False)
    try:
        cfg=result['settings']
        require(not a.get('proxy') and cfg['source_format']=='cif' and cfg['radiation']=='X'
                and 'coordinate_fit' in result.get('fit_strategy',{}),'仅适用自动单相 X 射线 CIF')
        require(v.get('window')=='none' and v.get('qmax') and a.get('resolution'),'变换窗或 Q 上限不明确')
        require(not cfg.get('missing_adp_assumption_count'),'缺失位移参数，不能区分展宽来源')
        require(result['summary']['atom_count']<=256 and cfg['rmax']<=30,'结构或计算范围过大')
        x=curve[:,0];res=a['resolution']
        require(x[0]<2 and x[-1]>=6.5-1.e-7 and 6.5-x[0]>=22*res and v['step']<=res/4,'独立分辨单元不足')
        w=np.ones(len(x)) if weight is None else weight
        require(w.shape==x.shape and np.isfinite(w).all() and min(w)>0,'误差列未对齐')
        replay=_replay(text,result,config,curve)
        gen=profiles(replay,result,curve,v,parts,note)
        pred,mat=choose(note,gen,curve,w,res)
        other=a.get('adaptation',{})
        if other.get('accepted'):
            require(note['short']['after']<.99*other['short']['after'] and
                    note['peak']['after']<=other['peak']['after'] and
                    note['validation']['after']<=other['check']['after'],'原局部坐标解更稳')
        roi=x<=6.5000001
        note['points']=np.column_stack((x[roi],curve[roi,1],curve[roi,2],pred[roi])).tolist()
        note.update(accepted=True,reason='通过分段复核，仅用于解释短程展宽')
        return pred,{p['pair']:u for p,u in zip(parts,mat)}
    except Skip as e:note['reason']=str(e)
    except Exception as e:
        import traceback
        traceback.print_exc()
        note.update(reason='展宽试算失败，保留原解',exception=type(e).__name__)


def verify(a,v,result,text,geometry,curve,choice,wider):
    """Check local interpretations independently. Don't overwrite reference shares."""
    from .attribution import assign
    from .groups import assess
    note=a['width_choice']
    pred,mat=choice
    try:
        compare=curve.copy()
        compare[:,2]=pred
        compare[:,3]=compare[:,1]-pred
        temp={**result,'curves':{'fit':compare}}
        parts=[dict(pair=k,y=w) for k,w in mat.items()]
        closure=float(np.linalg.norm(sum(mat.values())-pred)/np.linalg.norm(pred))
        require(closure<1.e-5,'短程分波未闭合')
        model=dict(partials=parts,relative_l2=closure)
        note['closure']=closure
        b=assign(v,model,geometry,temp,text,a['domain'][1])
        assess(b,v,temp,geometry,compare,parts,None,wider)
        note['agreement']=[]
        conflicts=[]
        def names(peak):
            if peak.get('primary'):return [peak['primary']]
            group=peak.get('group',{})
            return sorted(group['pairs']) if group.get('accepted') else []
        for p,q in zip(a['peaks'],b['peaks']):
            if p.get('observed') is None or p['observed']>5:continue
            orig=names(p);current=names(q)
            if not orig and not current:continue
            require(p['id']==q['id'],'峰编号不一致')
            ok=bool(orig and current==orig)
            if orig and not ok:conflicts.append(p['id'])
            note['agreement'].append(dict(id=p['id'],r=p['observed'],reference=orig,local=current,same=ok))
        require(not conflicts,'短程模型不能复核已确认峰，保留原解')
        note['partials']=[dict(pair=k,y=w[curve[:,0]<=6.5000001].tolist())for k,w in mat.items()]
    except Exception as e:
        note.update(accepted=False,reason=str(e) if isinstance(e,Skip) else '无法复核短程归属，保留原解')
        if not isinstance(e,Skip):
            import traceback
            traceback.print_exc()
            note['exception']=type(e).__name__
    if not note['accepted']:note.pop('points',None)
