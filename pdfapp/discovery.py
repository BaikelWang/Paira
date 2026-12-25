"""Residual search against the immutable COD snapshot, followed by joint PDFfit2.
Scores are conditional cosines, not probabilities. One addition at a time.
"""
import time
import numpy as np
from .model_review import splits

def search(snap,x,y,w,q,fit,allowed):
    rows=snap.db.execute("select row_id,formula,elements,sg,family,cod_id from entries order by row_id").fetchall()
    pool=set(allowed)
    ids=np.array([r[0]for r in rows if not pool or set(r[2].split('-'))<=pool],int)
    use=(snap.r>=x[0])&(snap.r<=x[-1])
    grid=snap.r[use]
    report=dict(count=len(ids),library=len(rows),version=snap.root.parent.name,range=[float(grid[0]),float(grid[-1])] if len(grid) else [],ranked=[],trials=[],accepted=False)
    if not len(ids) or len(grid)<140:
        report['limited_reason']='元素范围内无可用结构' if not len(ids) else '与理论谱的公共区间不足'
        return report
    # Each search uses its own fit to the available range. Project both the
    # query and all candidates off fitted phases, reference shapes and drift.
    togrid=lambda v:np.interp(grid,x,v)
    weight=np.sqrt(togrid(w))
    center=(grid-grid.mean())/np.ptp(grid)
    scores=[]
    for v,mask in zip([fit]+fit['held'],[np.ones(len(x),bool)]+[m for m,t in splits(x,q)]):
        keep=togrid(mask.astype(float))>.999
        h=weight*keep
        A=np.stack([np.ones_like(grid),center]+[togrid(a) for a in v['profiles'].T],axis=1)*h[:,None]
        u,s,_=np.linalg.svd(A,full_matrices=False)
        u=u[:,s>s[0]*1e-7]
        res=togrid(y-v['pred'])*h
        res-=u@(u.T@res)
        target=res/max(1.e-12,np.linalg.norm(res))
        scores.append((target*h,u*h[:,None],h*h))
    # Dense chunks cap memory even for an unconstrained chemistry.
    stacked=np.column_stack([np.column_stack([t,u])for t,u,h in scores]).astype('f')
    wt=np.column_stack([h for t,u,h in scores]).astype('f')
    results=[]
    for i in range(0,len(ids),512):
        V=np.ascontiguousarray(snap.v[ids[i:i+512]][:,use],dtype='f')
        vals=V@stacked
        sq=(V*V)@wt
        offset=0;parts=[]
        for j,(_,u,_)in enumerate(scores):
            n=u.shape[1]
            ns=sq[:,j]-np.sum(vals[:,offset+1:offset+n+1]**2,axis=1)
            a=vals[:,offset]/np.sqrt(np.maximum(ns,1.e-10))
            a[ns<.05*sq[:,j]]=0
            parts.append(np.clip(a,-1.,1.))
            offset+=n+1
        results.append(np.stack(parts,axis=1))
    a=np.concatenate(results,axis=0)
    # Suppress duplicate refinements of the same crystal, retain the strongest
    # representative for each split. A near competitor counts against release.
    def families(col):
        ordered={}
        for ix in np.argsort(-col,kind='stable'):
            row=rows[ids[ix]]
            fam=row[4]
            if fam not in ordered:ordered[fam]=(int(ix),len(ordered)+1)
        return ordered
    order=[families(col) for col in a.T]
    report['families']=len(order[0])
    for f,(i,pos) in list(order[0].items())[:10]:
        rid,form,e,sg,_,cod=rows[ids[i]]
        ranks=[o[f][1]for o in order[1:]]
        scores=[float(a[o[f][0],j])for j,o in enumerate(order[1:],1)]
        report['ranked'].append(dict(rank=pos,row=rid,family=f,cod=cod,formula=form,elements=e.split('-'),sg=sg,
            score=float(a[i,0]),folds=scores,ranks=ranks,own=a[i,1:].tolist()))
    return report

def mark_rival(rep,extra,fit,x,q,peaks):
    # A failed phase call is not proof of absence. Block exclusive
    # assignments only for compatible shells of a predictive competitor.
    from .joint_fit import distance_support
    if not hasattr(extra,'radii'):distance_support(extra)
    params=fit['p'][-1]
    terms=extra.parts(params)
    amp=max(np.max(abs(v)) for v in terms.values())
    overlaps=[]
    for peak in peaks:
        names=[]
        r=peak['r']
        band=abs(x-r)<np.pi/q
        for name,v in terms.items():
            shells=np.r_[extra.radii[name],extra.mixed[name]]*(1+.01*params[0])
            if np.any(abs(shells-r)<=np.pi/q) and band.any() and np.max(v[band])>.04*amp:
                names.append('COD '+str(extra.meta['cod'])+' · '+name.split(' · ')[-1])
        if names:overlaps.append(dict(r=r,names=names))
    if overlaps:rep.setdefault('overlap_checks',[]).extend(overlaps)


def discover(ph,base,cache,evaluate,x,y,w,q,size,calibrated,refs,allowed):
    from .theory import Snapshot
    from .joint_fit import Crystal
    # Keep independent uploads primary. Compare supplements on the original
    # experiment and preserve prior evidence if the extra hypothesis fails.
    if not 1<=len(ph)<3 or q<10 or any(c.meta['origin']!='upload'for c in ph):return None
    selected=tuple(c for c in ph if c.role in base['possible'])
    if not selected or any(c.large for c in selected):return None
    known=set().union(*(set(c.elements)for c in selected))
    fit=cache[selected]
    from .theory import configured
    if not configured():
        base['discovery']=dict(state='limited', why='未配置 COD 理论谱库，未检索缺失物相',
                               accepted=False, ranked=[], trials=[])
        return None
    snap=Snapshot()
    try:
        rep=search(snap,x,y,w,q,fit,allowed)
        rep.update(baseline=base['rw'],baseline_cv=base['cv'],basis=base['possible'],role='ABC'[len(ph)],
            state='screen',why='残差未找到跨区间稳定的新增候选')
        base['discovery']=rep
        ranked=rep['ranked']
        if not ranked:
            rep.update(state='limited',why=rep.get('limited_reason','缺少可评估的候选'))
            return None
        if base['rw']<.042 or max(base['cv'],base['rw'])<.075:
            rep.update(state='small',why='剩余信号过小，保留输入结构');return None
        deadline=min(c.deadline for c in ph)
        confirmed=[];attempts=[]
        for m in ranked[:5]:
            if m['score']<.27 or m['score']<ranked[0]['score']-.11:break
            if len(rep['trials'])>=2 or (len(ph)==2 and len(rep['trials'])>=1):break
            if not allowed and m['rank']>1 and m['score']<.56:break
            if min(m['folds'])<.12 or np.median(m['ranks'])>12:continue
            if any(set(m['elements'])==set(c.elements) and len(c.elements)==1 for c in ph):continue
            if time.monotonic()>deadline-5:
                rep.update(state='limited',why='已达到复算预算，仅列检索结果');break
            detail=dict(cod=m['cod'],rank=m['rank'],formula=m['formula'],issues=[])
            reasons=detail['issues']
            try:
                meta,txt=snap.model(m['row'],m['score'],m['rank'])
                if meta['atom_count']>128:continue
                detail.update(sha256=meta['model_sha256'],raw=meta['sha256'],url=meta['source_url'],revision=meta['revision'])
                extra=Crystal(rep['role'],txt,x,q,ph[0].damp,ph[0].broad,deadline,'COD '+str(m['cod']))
                if set(extra.elements)!=set(m['elements'])or (allowed and not set(extra.elements)<=set(allowed)):continue
                if extra.partial or extra.meta.get('disorder'):continue
                if any(extra.meta['sha256']==c.meta['sha256']for c in ph):continue
                extra.meta.update(cod=m['cod'],formula=m['formula'],sg=m['sg'],family=m['family'],screen=m['score'])
                candidate=ph+[extra]
                # Existing joint solver re-fits every subset on the common grid.
                # Passing the data-quality gate here does not certify chemistry.
                z=evaluate(candidate,x,y,w,q,size,calibrated,refs,True,cache)
            except Exception as err:
                detail['error']=type(err).__name__+' '+str(err)[:90]
                reasons.append('结构未通过数值检查')
                rep['trials'].append(detail);continue
            rep['trials'].append(detail)
            row=next(a for a in z['models'] if set(a['roles'])==set(base['possible']+[extra.role]))
            detail.update(rw=row['rw'],cv=row['cv'],combo=row['roles'],fit_issues=row.get('issues',[]))
            if (allowed and m['score']>=.34 and max(m['ranks'])<=5 and min(m['own'])>.17
                    and row['rw']<base['rw'] and row['cv']<base['cv'] and row['scales'][len(selected)]>0):
                try:
                    subset=tuple(c for c in candidate if c.role in row['roles'])
                    mark_rival(rep,extra,cache[subset],x,q,base['peaks'])
                except Exception as ex:
                    rep['overlap_limited']=type(ex).__name__
            if set(z['possible'])!=set(row['roles']):
                reasons.append('新增组合未优于少相或替代模型');continue
            tests={u['role']:u for u in z['audit']['removal']}
            d=tests[extra.role]
            sep=z.get('isolation')or{}
            detail.update(sites=d['sites'],gain=d['refit_gain'],fold_gain=d['fold_gain'],span=d['cell_span'],
                          strength=d['strength'],regions=d['regions'])
            if not allowed:reasons.append('请补充允许元素，无法单凭距离确定元素身份')
            if z['audit']['reference_conflict'] or z['audit']['diffuse']:reasons.append('实测参考冲突或存在宽残差')
            if z.get('peak_error') or z.get('replay') is None or z['replay']>2.e-5:reasons.append('分波重建未通过')
            if not z['selected'] or z.get('weak_rivals') or z['rival']:reasons.append('联合精修或竞争检查未通过')
            if any(t.partial or t.meta.get('c1_cell')for t in selected):reasons.append('主体结构占位或晶胞存疑')
            if not set(extra.elements)-known:reasons.append('同元素的结构替代尚不能排除')
            if not (max(m['ranks'])<=5 and np.median(m['ranks'])<=2 and min(m['own'])>.17 and m['score']>=.34):
                reasons.append('检索排名或留段匹配不稳定')
            if z['cv']>.45 or z['rw']>.39:reasons.append('整体误差仍高')
            if not (len(d['sites'])>=3 and d['regions']>=2 and d['cell_span']<.75 and
                    min(d['fold_gain'])>-.008 and sum(t>.002 for t in d['fold_gain'])>=2 and
                    (d['stable'] or (sep.get('passes') and sep['weak']==extra.role))):
                reasons.append('新相独立峰或尺度不稳')
            if not (min(d['gain'],d['refit_gain'])>.018 and min(d['sharp_gains'])>.009 and
                    all(len(tests[r]['sites'])>=2 and tests[r]['regions']>=2 for r in base['possible'])):
                reasons.append('移除检验或已知相保留不足')
            if sep and (sep['held_cosine']-sep['shifted']<.1 or min(sep['by_region'])<.12):reasons.append('错位对照或留段相似度不足')
            attempts.append((z,candidate,m,detail))
        if not rep['trials']:return None
        for z,candidate,m,d in attempts:
            rivals=[r for r in ranked if r['family']!=m['family'] and r['score']>=m['score']-.036]
            for r in rivals:
                t=next((t for t in rep['trials'] if t['cod']==r['cod']),{})
                if t.get('cv',0)<d['cv']+.025:
                    d['issues'].append('其他结构族检索接近，复算未拉开');break
            for alt in rep['trials']:
                if alt==d or alt.get('cv',2)>=d['cv']+.02:continue
                # Only resolve a close competitor when every omitted segment
                # improves, both full and held errors improve, and the same
                # chemistry has independent structural discrimination.
                val=ranked[alt['rank']-1]
                consistent=(alt['formula']==d['formula'] and m['score']>val['score']+.05 and
                    d['cv']+.01<alt['cv'] and d['rw']+.003<alt['rw'] and
                    all(b>a for a,b in zip(val['folds'],m['folds'])) and
                    all(b>a for a,b in zip(alt.get('fold_gain',[1]),d['fold_gain'])))
                if not consistent:d['issues'].append('有其他候选拟合同样好');break
            if not d['issues']:confirmed.append((z,candidate,m,d))
        if rep['state']!='limited':
            rep.update(state='review',why='库内候选未通过联合验证，未加入结论')
        else:
            confirmed.clear()
        if len(confirmed)==1:
            z,candidate,m,d=confirmed[0]
            rep.update(state='supported',why='原谱联合精修及分段移除检验通过',chosen=m['cod'],accepted=True)
            rep['preview']=[[row[0],row[1]-old[3],row[3]-old[3]] for row,old in zip(z['curves'],base['curves'])]
            z['discovery']=rep
            return z,candidate
        if attempts:
            z,trial,m,d=min(attempts,key=lambda t:t[0]['cv'])
            if rep['state']!='limited':rep['why']='、'.join(dict.fromkeys(d['issues'])) or rep['why']
            rep.update(trial_cod=m['cod'],trial_peaks=[dict(r=p['r'],pairs=p['pairs'])for p in z['peaks']])
            rep['preview']=[[row[0],row[1]-old[3],row[3]-old[3]] for row,old in zip(z['curves'],base['curves'])]
            # Preserve an exploratory fit as such when it improves both errors.
            # Never convert this into confirmed peaks of a library phase.
            if z['cv']+.012<base['cv'] and z['rw']+.01<base['rw'] and not z.get('peak_error'):
                z.update(discovery=rep,selected=[],status='review')
                z['anchors']=[r for r in z['anchors'] if r in (base['selected'] or base['anchors'])]
                return z,trial
        return None
    finally:snap.db.close()

def recover(req,record):
    """For a nonpositive single-phase scale, search against a null start.
    The trial probe supplies only the measured grid. Do not export a negative
    scale, a fictitious fitted CIF or an unvalidated replacement structure.
    """
    from .refinement import fit,read_observation,fit_automatic
    from .joint_fit import declared,run
    import hashlib,zlib
    from .theory import Snapshot, configured
    if not configured():
        return
    if not declared(req) or req.get('_excluded') or req.get('secondary_text') or record.get('probe')!='xray' or record.get('quantity')!='G' or not record.get('qmax') or not record.get('distance_unit') or not record.get('signal_unit'):return
    cfg=dict(req['config'],refine_scale=True,refine_lattice=False,refine_adp=False,refine_delta2=False,refine_qdamp=False)
    probe=fit(req['pdf_text'],req['structure_text'],cfg,assume_missing_adp=True)
    curve=np.asarray(probe['curves']['fit']);x=curve[:,0]
    if probe['summary']['scale']>0 or len(x)<60 or x[1]-x[0]>np.pi/(3*cfg['qmax']) or np.ptp(x)<max(6,26*np.pi/cfg['qmax']):return
    curve[:,2]=0.
    data,_,weighted=read_observation(req['pdf_text'],max_rows=100000)
    w=1/np.interp(x,data[:,0],data[:,3])**2 if weighted else np.ones_like(x)
    guard=dict(verified=record.get('window')=='none',identified=True,audit={})
    run(req,probe,record,curve,w,guard)
    z=guard.get('joint',{})
    d=z.get('discovery',{})
    if not d.get('accepted') or sorted(z['selected'])!=['A','B']:return
    cod=d['chosen']
    db=Snapshot().db
    try:
        row=db.execute('select raw_sha256,cif_zlib from files join sources using(cod_id) where cod_id=?',(cod,)).fetchone()
        raw=zlib.decompress(row['cif_zlib'])
        if hashlib.sha256(raw).hexdigest()!=row['raw_sha256']:return
        # Preserve the COD reference hash. Neutral CIF symbols such as
        # Fe0+ are the same element for the X-ray model, but PDFfit2 rejects
        # the literal ion name. Do not rewrite any nonzero ionic charge.
        import re
        text,neutral=re.subn(r"(?<![\w.])([A-Z][a-z]?)0[+-](?!\w)",r"\1",raw.decode('utf-8-sig'))
    finally:db.close()
    result=fit_automatic(req['pdf_text'],text,req['config'],estimate_qdamp=req.get('estimate_qdamp') is True)
    if result['summary']['scale']<=0 or result['summary']['rw']>.42:return
    note='输入 CIF 单独尺度非正。主图与导出结构采用残差检索的 B · COD '+str(cod)+'，原输入 A 仅在联合精修中获支持'
    result['warnings'].insert(0,note+'。')
    z['reason']=note+'。'+z['reason']
    result['recovery']=dict(cod=cod,primary='B',neutral_tokens=neutral,model_cif_sha256=hashlib.sha256(text.encode()).hexdigest(),message=note,raw_sha256=row['raw_sha256'])
    return result,text,z
