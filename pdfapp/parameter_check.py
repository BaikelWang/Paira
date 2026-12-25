"""Check missing metadata against a shared, frozen crystal model.

All changes of window or instrumental broadening are forward projections.
Do not invert a Lorch window, infer a beamline calibration or overwrite CIFs.
"""
from itertools import product
from collections import Counter
import numpy as np
from .site_motion import require,Skip
from .pair_model import _replay
from .short_range import _window
from .contact_width import profiles

def score(y,f,m,w):
    den=w[m]@(y[m]**2)
    require(den>1.e-16,'区间内信号不足')
    return float(np.sqrt((w[m]@((y[m]-f[m])**2))/den))

def compare(curve,grid,params,w,res):
    x,y,ref=curve[:,:3].T
    n=len(x)
    allpts=np.ones(n,bool)
    low=x<=6.5000001
    r0=_window(x,y,res)
    first=abs(x-r0)<=.20 if r0 else None
    def fit(train):
        a=grid[:,train];u=w[train];b=y[train]
        den=a**2@u
        scale=np.clip((a@(u*b))/np.maximum(den,1.e-15),.8,1.2)
        loss=np.sqrt((((scale[:,None]*a-b)**2)@u)/max(u@b**2,1.e-18))
        degrees=np.sum(np.abs(np.array(params)-params[0])>1.e-6,axis=1)
        k=int(np.argmin(loss*(1+.008*degrees)))
        return k,scale,loss
    win,scale,loss=fit(allpts)
    pred=grid[win]*scale[win]
    held=ref.copy();control=ref.copy()
    tests=[]
    for ids in np.array_split(np.arange(n),3):
        mask=np.zeros(n,bool);mask[ids]=True
        train=(x<x[ids[0]]-res)|(x>x[ids[-1]]+res)
        require(train.sum()*(x[1]-x[0])>14*res,'可用分辨单元不足')
        k,ratio,_=fit(train)
        held[ids]=grid[k,ids]*ratio[k]
        control[ids]=grid[0,ids]*ratio[0]
        tests.append(dict(lo=float(x[ids[0]]),hi=float(x[ids[-1]]),index=k,
                          before=score(y,ref,mask,w),after=score(y,held,mask,w),control=score(y,control,mask,w)))
    def base(m):return dict(before=score(y,ref,m,w),after=score(y,pred,m,w))
    diag=dict(winner=win,full=base(allpts),short=base(low),peak=base(first) if first is not None else None,
              folds=tests,check=dict(before=score(y,ref,allpts,w),after=score(y,held,allpts,w),control=score(y,control,allpts,w)))
    diag['rows']=[dict(lorch=bool(l),qdamp=d,qbroad=b,rw=float(loss[h]),scale=float(scale[h])) for h,(l,d,b)in enumerate(params)]
    reason='通过分段复核'
    if not win or loss[win]>.98*loss[0]:reason='相对同尺度对照收益不足'
    elif not .801<scale[win]<1.199:reason='强度补偿触界'
    elif first is None or diag['peak']['after']>diag['peak']['before'] or diag['short']['after']>diag['short']['before']:reason='首峰或短程不支持'
    elif (diag['check']['after']>.99*min(diag['check']['control'],diag['full']['before']) or
          any(t['after']>1.035*t['before']for t in tests) or sum(t['after']<t['before']for t in tests)<2):
        reason='分段重选后改善不稳定'
    diag.update(accepted=reason=='通过分段复核',reason=reason)
    return diag,loss,scale,pred

def called(p):
    if p.get('primary'):return [p['primary']]
    z=p.get('group')or{}
    return sorted(z['pairs']) if z.get('accepted')else []


def elsewhere(curve,candidates,r,res,w):
    """Compare plausible transfer functions without using the tested peak.
    Keep the reference. Predictions use a common fixed structural model."""
    x,y=curve[:,:2].T
    ix=np.flatnonzero(abs(x-r)>max(.85,4*res))
    if len(ix)<60 or len(ix)*(x[1]-x[0])<22*res:return None
    z=np.array([v.sum(0)/meta['scale'] for meta,v in candidates])
    hold=[];pred=np.empty_like(z)
    for test in np.array_split(ix,3):
        train=ix[(x[ix]<x[test[0]]-res)|(x[ix]>x[test[-1]]+res)]
        if len(train)*(x[1]-x[0])<10*res:return None
        scale=np.clip((z[:,train]@(w[train]*y[train]))/np.maximum(1e-14,(z[:,train]**2)@w[train]),.8,1.2)
        pred[:,test]=z[:,test]*scale[:,None]
        den=(y[test]**2)@w[test]
        if den<1.e-12:return None
        hold.append(np.sqrt(((pred[:,test]-y[test])**2@w[test])/den))
    err=np.sqrt(((pred[:,ix]-y[ix])**2@w[ix])/((y[ix]**2)@w[ix]))
    H=np.array(hold)
    if not np.isfinite(err).all():return None
    best=int(np.argmin(err));loss=err[best]
    # Discard only hypotheses contradicted by out-of-peak predictions
    # in at least two disjoint blocks. No selection on the group verdict.
    drop=(err>np.maximum(1.22*loss,loss+.03))&(np.sum(H>H[:,best:best+1]+.02,axis=0)>=2)
    drop[0]=False
    if loss>.26:drop[:]=False
    return dict(best=best,kept=np.flatnonzero(~drop).tolist(),outside=err.tolist(),
                folds=H.T.tolist(),gap=max(.85,4*res))


def robust(a,v,result,text,curve,parts,geometry,candidates,note,w):
    """Re-run the peak tests with every retained transfer, at fixed observed IDs."""
    from .attribution import assign
    from .groups import assess
    trials=[]
    for desc,mat in candidates:
        cc=curve.copy()
        cc[:,2]=mat.sum(0);cc[:,3]=cc[:,1]-cc[:,2]
        # Window has been applied explicitly to each calculated partial.
        view=dict(v,adp_stress=bool(note.get('adp')),transfer_evaluated=True,resolution=float(np.pi/desc['q']))
        temp=dict(result,curves=dict(fit=cc))
        pp=[dict(pair=p['pair'],y=row)for p,row in zip(parts,mat)]
        h=assign(view,dict(relative_l2=note['replay_error'],partials=pp),geometry,temp,text,min(a['domain'][1],6.5))
        assess(h,view,temp,geometry,cc,pp)
        trials.append(h)
    records=[]
    for i,p in enumerate(a['peaks']):
        if not p.get('observed') or p['observed']>5 or not p.get('contributions'):continue
        q=[t['peaks'][i]for t in trials]
        require(all(t['id']==p['id']for t in q),'实验峰编号不一致')
        names=[called(t) if t.get('support') in ('group','local') else [] for t in q]
        if not (any(names) or called(p) or note.get('adp') or p.get('group')):continue
        validate=bool(note.get('adp') or note.get('band') or note.get('window_unknown'))
        check=elsewhere(curve,candidates,p['observed'],a['resolution'],w) if validate else None
        kept=check['kept'] if check else list(range(len(q)))
        if validate and (len(kept)<3 or (note.get('adp') and not all(any(candidates[i][0].get('adp')==a0 for i in kept) for a0 in (.60,1.60)))):
            kept=list(range(len(q)))
        common=names[0]if names and all(names[u]==names[0]for u in kept)else []
        if note.get('band') and len({candidates[h][0]['q'] for h in kept})<2:common=[]

        # New calls must have matching original physical distances and strong
        # original shares. Do not transfer a numerical fraction across fits.
        weights={t['pair']:t['window_low'] for t in p['contributions']}
        dom={a['distances'][j]['pair'] for j in p['distances']}
        ok=bool(common and all(name in dom and weights.get(name,0)>=(.9 if len(common)==1 else .08)for name in common))
        if len(common)>1:
            ok=ok and all(t['group']['min_weight']>=.12 and (len(common)<3 or t['group']['weakest_removal']>=.025) for t in (q[h]for h in kept))
        row=dict(id=p['id'],r=p['observed'],original=called(p),pairs=common,consistent=ok,votes=names,kept=kept,external=check)
        # A reproducible model grouping is useful even if a member can be
        # removed without loss. Keep this separate from confirmed groups.
        if not ok and not called(p):
            sets=[sorted(t.get('group',{}).get('pairs',[]))for t in (q[h] for h in kept)]
            if (2<=len(sets[0])<=4 and all(g==sets[0]for g in sets) and all(
                q[h]['group'].get('min_weight',0)>=.10 and q[h]['group'].get('other_weight',1)<=.13 and
                q[h]['group'].get('cross',1)<=.39 and q[h]['group'].get('shape',1)<=.26 and
                q[h]['group'].get('omission',0)>=.4 and q[h]['group'].get('raw',1)<=.5 and
                q[h]['group'].get('reason') in ('去掉某个成员后明显改善','多种窗口与展宽下支持同一组，不能独立量化各对')
                for h in kept)):
                row.update(shortlist=sets[0],passed=sum(bool(names[h]) for h in kept))

        row['failures']=dict(Counter(t.get('group',{}).get('reason') or '/'.join(t.get('independent',{}).get('blocks',[])[:2]) or '未匹配' for t,m in zip(q,names) if not m))
        if not ok and not called(p):
            row['calibrated']=calibrated(p,q,kept,candidates,parts,curve,w,a['resolution'],note.get('band'))
        records.append(row)
    note['votes']=records
    return records,trials

def demote(a,p,why):
    p.update(primary=None,support='review',status='review',reasons=[why]+p.get('reasons',[]))
    if p.get('group'):p['group'].update(accepted=False,reason=why)
    if p.get('independent'):p['independent']['confirmed']=False
    for j in p['distances']:a['distances'][j]['status']='review'

def update(a):
    a['local_confirmed']=[p['id']for p in a['peaks']if p.get('support')=='local']
    a['group_confirmed']=[p['id']for p in a['peaks']if p.get('support')=='group']
    a['support_counts']=dict(Counter(p['support']for p in a['peaks']))
    a['counts']=dict(Counter(p['status']for p in a['peaks']))
    a['shell_counts']=dict(Counter(s['status']for s in a['distances']))

def run(a,v,result,text,config,curve,parts,geometry,weight):
    exp=result.get('experiment') or {}
    if not exp or result['settings'].get('source_format')!='cif':return
    plan=result.get('fit_strategy',{})
    # A one-element automatic fit does not enter the coordinate-fit branch.
    # It still has a transfer function. Leave manual fits untouched.
    if 'coordinate_fit' not in plan and not (plan.get('mode')=='automatic' and len(parts)==1):return
    band=exp.get('bandwidth')
    manual=exp.get('manual_fields') or []
    unknown=exp.get('effective',{}).get('window') is None
    missing=[t for t in ('qdamp','qbroad') if exp.get(t) is None and t not in manual]
    count=result['settings'].get('missing_adp_assumption_count',0)
    if not(missing or unknown or band or count):return
    note=a['parameter_check']=dict(accepted=False,band=band,missing=missing,window_unknown=unknown,add=[],withdraw=[])
    s=result['summary'];cfg=result['settings']
    q=cfg['qmax'];x,y,ref=curve[:,:3].T
    safe=exp.get('probe')=='xray' and exp.get('quantity')=='G' and bool(exp.get('distance_unit') and exp.get('signal_unit'))
    note['identified']=safe
    pending=bool(band or unknown or not safe or count)
    verified=False
    try:
        require(not a.get('proxy'),'替代结构，保留初步试配')
        require(q>0 and x[0]<2 and 6.5<=x[-1]+1.e-6 and cfg['rmax']<=30 and s['atom_count']<=256,'区间或晶胞超限')
        require(v.get('resolution') and v['step']<=v['resolution']/4,'分辨率不足')
        w=np.ones(len(x)) if weight is None else weight
        replay=_replay(text,result,config,curve)
        provider={}
        if count:
            from .refinement import read_structure
            st=read_structure(text,cfg['rmax'])[0]
            mask=np.array([np.allclose(site.U,0.,atol=1.e-12) for site in st])
            require(mask.sum()==count and [a.element.capitalize() for a in st]==replay[3],'无法还原缺失位移的位点')
            elements=sorted(set(np.array(replay[3])[mask]))
            provider['unknown']=mask
            note['adp']=dict(count=int(count),elements=elements,refined=cfg.get('refine_adp',False),base=None if cfg.get('refine_adp') else .005,
                             factors=[.60,1.,1.60],mode='variance')

        list(profiles(replay,result,curve,v,parts,note,forward=provider))
        simulate=provider['simulate']
        d0=s['qdamp'];b0=s['qbroad']
        ds=[d0];bs=[b0]
        if 'qdamp' in missing:ds+= [max(0.,d0-.025),min(.4,d0+.025),min(.4,d0+.06),0.]
        if 'qbroad' in missing:bs+= [.025,.055,.09]
        opts=list(dict.fromkeys(product([0.,1.]if unknown else [0.],ds,bs)))
        grid=np.array([simulate(q,*u).sum(0) for u in opts])
        require(np.isfinite(grid).all() and np.linalg.norm(grid[0]-ref)<1.e-5*np.linalg.norm(ref),'原模型回放失败')
        note['qmax']=q
        stats,loss,g,pred=compare(curve,grid,opts,w,v['resolution'])
        note.update(stats)
        note['boundary']=bool((note['rows'][note['winner']]['qbroad']>=.09 and 'qbroad' in missing) or
                              ('qdamp' in missing and note['rows'][note['winner']]['qdamp']==max(ds) and max(ds)>d0))
        if a.get('width_choice',{}).get('accepted') or a.get('adaptation',{}).get('accepted'):
            note.update(accepted=False,reason='已有局部模型，避免重复补偿')
        if note['accepted'] and not safe:
            note.update(accepted=False,reason='数据定义未确认，保留探索性试算')
        if note['accepted']:
            note['points']=np.column_stack((x,y,ref,pred)).tolist()
        if not pending:
            if note['accepted']:
                # A proposed effective resolution must preserve the fitted
                # assignments. Check at the selected profile and held-out winners.
                ix=sorted({note['winner'],*(z['index']for z in note['folds'])})
                mats=[(dict(q=q,index=i,scale=float(g[i])),g[i]*simulate(q,*opts[i]))for i in ix]
                note['stress']=[z[0]for z in mats]
                records,tests=robust(a,v,result,text,curve,parts,geometry,mats,note,w)
                if any(z['original'] and (z['pairs']!=z['original']) for z in records):
                    note.update(accepted=False,reason='备选分辨率不能复核已确认近程峰')
                    note.pop('points',None)
            return
        require(safe,'探针、曲线定义或单位缺失，仅供探索')
        require(not a.get('proxy'),'替代结构不确认')
        # Fit ranking does not establish the instrument. Even the less likely
        # window is a stress test. Each end of a bandwidth interval is checked.
        keep={0,note['winner']}
        for l in ([0.,1.] if unknown else [0.]):
            ids=[i for i,u in enumerate(opts) if u[0]==l]
            best=min(ids,key=lambda i:loss[i])
            keep.add(best)
            near=[i for i in ids if loss[i]<=loss[best]*1.05]
            if near:
                for field in (1,2):
                    keep.update([min(near,key=lambda i:opts[i][field]),max(near,key=lambda i:opts[i][field])])
        candidates=[]
        for i in sorted(keep):
            for edge in ([q]+band['range'] if band and (i==0 or i==note['winner'] or opts[i][0] and i==min([h for h,u in enumerate(opts) if u[0]],key=lambda z:loss[z]))else [q]):
                mat=simulate(edge,*opts[i])
                f=mat.sum(0)
                factor=float(np.clip((w*y)@f/max(1.e-12,(w*f)@f),.8,1.2))
                candidates.append((dict(q=edge,index=i,scale=factor),factor*mat))
        if count:
            # Test all missing sites together and perturb each element separately.
            # Never optimize individual U against the target peak.
            anchors={0,note['winner']}
            for l in ([0.,1.] if unknown else [0.]):
                anchors.add(min((h for h,u in enumerate(opts) if u[0]==l),key=lambda h:loss[h]))
            require(len(elements)<=5 and len(parts)*len(x)*(len(candidates)+len(anchors)*2*(1+len(elements)))<2200000,'位移复核矩阵过大')
            for i in sorted(anchors):
                for element in ([None]+elements if len(elements)>1 else [None]):
                    for alpha in (.60,1.60):
                        mat=simulate(q,*opts[i],alpha,element)
                        f=mat.sum(0)
                        factor=float(np.clip((w*y)@f/max(1.e-12,(w*f)@f),.8,1.2))
                        candidates.append((dict(q=q,index=i,scale=factor,adp=alpha,element=element),factor*mat))
            note['adp']['trials']=sum('adp'in z[0]for z in candidates)
            if note.get('accepted'):
                note.update(accepted=False,reason='位移与仪器效应可能互相补偿，保留参考解')
                note.pop('points',None)
        note['stress']=[z[0]for z in candidates]
        if band and band.get('method')=='short-kaiser-v1':
            for edge in band['range']:
                mid=round((3*q+edge)/4,4)
                if mid==q:continue
                for i in sorted({0,note['winner']}):
                    mat=simulate(mid,*opts[i]);f=mat.sum(0)
                    factor=float(np.clip((w*y)@f/max(1.e-12,(w*f)@f),.8,1.2))
                    candidates.append((dict(q=mid,index=i,scale=factor),factor*mat))
            note['stress']=[z[0]for z in candidates]
        records,tests=robust(a,v,result,text,curve,parts,geometry,candidates,note,w)
        for p in a['peaks']:
            z=next((row for row in records if p['id']==row['id']),None)
            if z and z.get('calibrated') and not called(p):
                g=z['calibrated']
                if not g['accepted']:
                    p['group']=g
                    p['shortlist']=g['pairs']
                    p['reasons']=[g['reason']]+p['reasons']
                    continue
                p.update(group=g,support='group',status='mixed',primary=None,reasons=[g['reason']],transfer_checked=len(z['kept']))
                for j in p['distances']:
                    u=a['distances'][j]
                    u['status']='shared' if u['pair']in g['pairs']else'review'
                note['add'].append(p['id'])
                continue
            if z and z.get('shortlist'):
                p['shortlist']=z['shortlist']
                p['reasons']=['联合候选 '+' + '.join(z['shortlist'])+'。部分条件下移除组员仍能解释峰形，暂不确认']+p['reasons']
            if called(p) and (not z or not z['consistent'] or z['pairs']!=called(p)):
                note['withdraw'].append(p['id'])
                demote(a,p,'参数变化下证据不足，暂留候选')
            if z and z['consistent'] and count:
                p['adp_checked']=len(candidates)
            if not z or not z['consistent'] or called(p) or z['original']:continue
            h=next(t for t in tests[0]['peaks'] if t['id']==p['id'])
            if len(z['pairs'])==1 and h.get('independent',{}).get('confirmed'):
                p.update(independent=h['independent'],primary=z['pairs'][0],support='local',status=h['status'])
            elif len(z['pairs'])>1 and h.get('group',{}).get('accepted'):
                p.update(group=h['group'],support='group',status='mixed',primary=None)
            else:continue
            p['reasons']=['多种实验参数假设均支持，仅在给定结构下成立']
            p['transfer_checked']=len(z['kept'])
            for j in p['distances']:
                u=a['distances'][j]
                u['status']=('visible' if p['status']=='single' else 'shared')if u['pair'] in z['pairs'] else 'review'
            note['add'].append(p['id'])
        if note['withdraw'] and note['accepted']:
            note.update(accepted=False,reason='实验参数假设改变已有归属，保留参考解')
            note.pop('points',None)
        update(a)
        verified=True
    except Skip as exc:
        note['limit']=str(exc)
        if not note.get('rows'):note['reason']=str(exc)
    except Exception as exc:
        import traceback
        traceback.print_exc()
        note.update(accepted=False,reason='无法独立核对假设，保留原解',exception=type(exc).__name__)
        note.pop('points',None)
    if pending and not verified:
        for p in a['peaks']:
            if called(p):
                note['withdraw'].append(p['id'])
                demote(a,p,'参数未完成交叉核查，仅列候选')
    if pending:
        update(a)
        a['method']+=' 排除待检峰及两翼后，在其余区间分三段复核。仅剔除至少两段明显失配的条件，所有保留条件须支持相同归属。联合候选不计为确认。'


def calibrated(p, q, kept, candidates, parts, curve, w, res, band):
    """Scale calibrated away from the tested peak. Conditional group only."""
    from .peak_support import _chord
    from .groups import _spectrum
    from scipy.ndimage import gaussian_filter1d
    base=p.get('group') or {}
    names=sorted(base.get('pairs',[]))
    if len(names) not in (2,3) or len(kept)<3 or base.get('alternative') or base.get('bounded_width'):return
    if band and len({candidates[i][0]['q'] for i in kept})<2:return
    x,y=curve[:,:2].T
    u=p['observed']
    order=[a['pair'] for a in parts]
    if any(t['window_low']<.12 for t in p['contributions'] if t['pair'] in names):return
    runs=[]
    for i in kept:
        h=q[i];z=h.get('group') or {}
        if sorted(z.get('pairs',[]))!=names or z.get('reason') not in ('两翼或峰形不一致','去掉某个成员后明显改善','多种窗口与展宽下支持同一组，不能独立量化各对'):return
        if (z.get('bounded_width') or z['min_weight']<.14 or z['other_weight']>.075 or z['raw']>.35 or
            z['shape']>.30 or z['cross']>.36 or z['omission']<.58 or z['weakest_removal']<-.06):return
        if any(t['window_low']<.12 for t in h['contributions'] if t['pair'] in names):return
        d,mat=candidates[i];r=h['model'];rr=np.pi/d['q']
        half=max(1.5*rr,1.15*h['flank'])
        outside=abs(x-u)>1.15*half+max(res,rr)
        total=mat.sum(0)
        gain=(w[outside]*total[outside])@y[outside]/max(1.e-20,(w[outside]*total[outside])@total[outside])
        if outside.sum()<60 or not .78<=gain<=1.25:return
        blur=dict(zip(order,gaussian_filter1d(mat,.28*rr/(x[1]-x[0]),axis=1)))
        for c in (.8,1.,1.2):
            small,whole,extra=_spectrum(x,blur,names,r,h['flank']*c)
            if small<.105 or whole<.92 or extra>.065:return
        margins=[]
        for k in (.85,1.,1.15):
            mask=abs(x-r)<=half*k+1.e-8
            yy=_chord(x[mask],y[mask])
            def err(vec):
                return float(np.linalg.norm(yy-gain*_chord(x[mask],vec[mask]))/max(1.e-14,np.linalg.norm(yy)))
            margins.append(min(err(total-mat[order.index(n)])for n in names)-err(total))
        runs.append(dict(index=i,gain=float(gain),margin=float(min(margins)),shape=z['shape'],free=z['weakest_removal']))

    if np.median([t['shape']for t in runs])>.18:return
    ref=q[kept[0]]['group']
    if min(t['margin']for t in runs)<.025:
        return dict(ref,accepted=False,calibrated=runs,reason='组员稳定，但更换参数后逐项移除的结论不一致，仅列候选')
    return dict(ref,accepted=True,calibrated=runs,reason='峰外定尺度，逐项移除后预测变差。仅支持给定结构下的联合归属。')
