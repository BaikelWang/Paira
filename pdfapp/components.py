"""Non-negative component screening. The single-CIF refinement stays immutable."""
from itertools import combinations
import numpy as np
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d
from .model_review import splits
from .refinement import PdfFit, read_observation

def sheets(x,q,window):
    """In-plane honeycomb distances with asymptote 2 pi rho_2D.
    Empirical finite coherence and width. Not a 3D graphite refinement."""
    from scipy.fft import dst,idst
    from itertools import product
    end=40.
    r=np.arange(.005,end,.005)
    freq=np.arange(1,len(r)+1)*np.pi/end
    filt=(freq<=q)* (np.sinc(freq/q) if window=='lorch' else 1.)
    u,v,b=np.mgrid[-28:29,-28:29,0:2].reshape(3,-1)
    d,m=np.unique(3*(2*u+v)**2+(3*v+2*b)**2,return_counts=True)
    for bond in (1.410,1.420,1.430):
        dist=.5*bond*np.sqrt(d)
        for width,slope in product((.050,.075,.105),(.004,.012)):
            g=np.full_like(r,-4*np.pi/(1.5*np.sqrt(3)*bond*bond))
            for rr,n in zip(dist[1:],m[1:]):
                if rr>end+4:break
                sig=np.hypot(width,rr*slope)
                ix=slice(max(0,int((rr-5*sig)*200)-1),int((rr+5*sig)*200))
                g[ix]+=n/(rr*np.sqrt(2*np.pi)*sig)*np.exp(-.5*((r[ix]-rr)/sig)**2)
            for length in (6.,14.,40.):
                out=idst(dst(g*np.exp(-.5*(r/length)**2),1)*filt,1)
                yield np.interp(x,r,out),dict(bond=bond,sigma=width,slope=slope,coherence=length)


def references(req, record):
    from .experiment import inspect_curve,problem
    tests=[]
    for k in ('substrate_text','amorphous_text'):
        if k not in req:continue
        txt=req[k]
        if (req.get('automatic_fit') is not True or not isinstance(txt,str) or len(txt)>4000000
            or not __import__('re').search(r'(?im)^\s*data_\S+',req.get('structure_text',''))):
            problem('参考曲线需要 G(r)、一份 CIF 和自动精修。')
        z=inspect_curve(txt)
        if z['errors'] or any(z.get(u)!=record.get(u) for u in ('qmin','qmax','window','probe','distance_unit','signal_unit','quantity','soper_lorch_width')) or any(
           z.get(u) is None for u in ('qmax','window','probe','distance_unit','signal_unit','quantity')) or z['probe']!='xray' or z['quantity']!='G' or z['window']!='none' or not z['qmax']:
            problem('参考谱需与样品同为 X 射线 G(r)，明确 Å、Å⁻²、Qmax 和无窗，Qmin 记录需一致。')
        tests.append((k,z['text']))
    if not tests:return
    cfg=req['config']
    grid=read_observation(record['text'],max_rows=100000)[0]
    sub=grid[(grid[:,0]>=float(cfg['rmin']))&(grid[:,0]<=float(cfg['rmax']))]
    seen=[sub[:,1]]
    for k,txt in tests:
        src=read_observation(txt,max_rows=100000)[0]
        if (len(sub)<60 or np.ptp(sub[:,0])<max(6,26*np.pi/record['qmax']) or sub[-1,0]>30 or src[0,0]>sub[0,0]+1e-7 or src[-1,0]<sub[-1,0]-1e-7 or
            max(src[1,0]-src[0,0],sub[1,0]-sub[0,0])>np.pi/(3*record['qmax'])):problem('参考与样品需覆盖同一拟合区间，检查步长与距离范围。')
        t=np.interp(sub[:,0],src[:,0],src[:,1])
        if np.std(t)<1.e-12 or any(np.std(a)<1.e-12 or abs(np.corrcoef(a,t)[0,1])>.998 for a in seen):problem('参考谱与样品或另一参考近乎相同，无法区分。')
        req[k]=txt
        seen.append(t)

def bank(x,y,f,config,s,note):
    """Chemical identity outside supplied chemistry is only a hypothesis."""
    from .theory import Snapshot, configured
    if not configured():
        return []
    snap=Snapshot()
    try:
        mask=(snap.r>=x[0])&(snap.r<=x[-1])
        def norm(a):
            a=a-a.mean(axis=-1,keepdims=True)
            return a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1.e-10)
        target=norm(np.stack([np.interp(snap.r[mask],x,g)for g in [y,y-f]]))
        sc=np.vstack([norm(snap.v[i:i+512,mask])@target.T for i in range(0,len(snap.v),512)])
        note['library']=len(sc)
        allowed=set(note.get('allowed',[]))
        if allowed:
            invalid=[i for i,els in snap.db.execute('select row_id,elements from entries') if not set(els.split('-'))<=allowed]
            sc[invalid,:]=-np.inf
            note['excluded_by_elements']=len(invalid)
        # Include the best match in each common support family even if
        # an unrelated high-Z crystal ranks higher in the open search.
        ids=[]
        for elem,sg in [('C',194),('Si',227),('Al',225),('Cu',225),('Ni',225),('Ag',225),
                        ('Au',225),('Fe',229),('Ti',194),('Mg-O',225),('Al-O',167),('O-Si',152)]:
            opts=[r[0]for r in snap.db.execute('select row_id from entries where elements=? and sg=? order by row_id',(elem,sg))]
            if opts:
                j=max(opts,key=lambda i:max(sc[i]))
                if max(sc[j])>.15:ids.append(j)
        supported_ids=set(ids)
        for col in sc.T:
            fam=set()
            for j in np.argsort(-col,kind='stable')[:50]:
                if col[j]<.38 or len(fam)>=5:break
                formula,sg=snap.db.execute('select formula,sg from entries where row_id=?',(int(j),)).fetchone()
                if (formula,sg)in fam:continue
                fam.add((formula,sg));ids.append(int(j))
        for i in dict.fromkeys(ids):
            try:
                item,t=snap.model(i,float(max(sc[i])),1)
                if item['atom_count']>100:continue
                pdf=PdfFit(create_intro=False)
                pdf.read_struct_string(t,'COD')
                step=min(.01,x[1]-x[0])
                n=int((x[-1]+5)/step)+2
                pdf.alloc('X',config['qmax'],s['qdamp'],float(step),float(step*n),n)
                pdf.setvar(pdf.qbroad,s['qbroad'])
                pdf.setvar(pdf.pscale,1.)
                pdf.calc()
                v=np.interp(x,pdf.getR(),pdf.getpdf_fit())
                if not np.isfinite(v).all():raise ValueError('nonfinite')
                yield v,dict(spacegroup=item['sg'],outside=i not in supported_ids,kind='crystal',name=item['formula']+' · COD '+str(item['id']),formula=item['formula'],
                    family='cod-'+item['formula'],origin=item['source_url'],assumed=item['assumed_U_count'],hash=item['model_sha256'])
            except Exception as ex:note['errors'].append([int(i),type(ex).__name__])
    finally:snap.db.close()

def scan(x,y,w,q,bank):
    """Full and blocked fits over a fixed shortlist. Scales nonnegative.
    Retune sheet nuisance grid per training split. Reject unstable additions."""
    root=np.sqrt(w)
    size=np.linalg.norm(root*y)
    V=np.column_stack([t for t,m in bank])
    length=np.linalg.norm(root[:,None]*V,axis=0)
    X=root[:,None]*V/np.maximum(1.e-14,length)
    b=root*y/size
    bad=np.abs(X.T@X)>.92
    fam=[m['family']for v,m in bank]
    by=list(dict.fromkeys(fam))
    # Enumerate physical component sets, never combinations of variants of a family.
    opts={k:[i for i,f in enumerate(fam) if f==k and length[i]>1e-12] for k in by}
    from itertools import product
    idx=[np.array([list(g)for keys in combinations(by,n) for g in product(*(opts[k]for k in keys))
         if not any(bad[i,j]for i,j in combinations(g,2))],dtype=int)
         for n in range(1,min(4,len(by))+1)]
    folds=[(np.ones(len(x),bool),np.arange(len(x)))]+list(splits(x,q))
    fits=[]
    for train,test in folds:
        H=X[train].T@X[train];v=X[train].T@b[train]
        out={}
        for sel in idx:
            if not len(sel):continue
            mat=H[sel[:,:,None],sel[:,None,:]]
            scales=np.linalg.solve(mat+1.e-10*np.eye(sel.shape[1]),v[sel][...,None])[...,0]
            gains=np.sum(scales*v[sel],axis=1)
            ok=(scales>.045).all(axis=1)
            for j in np.flatnonzero(ok):
                key=tuple(fam[i] for i in sel[j])
                if key not in out or gains[j]>out[key][0]:out[key]=(float(gains[j]),sel[j],scales[j])
        fits.append(out)
    def calc(key):
        pred=np.zeros(len(x));cv=np.zeros(len(x));spans=[]
        for l,(train,test) in enumerate(folds):
            v= fits[l].get(key)
            if not v:return
            _,ids,scale=v
            p=X[:,ids]@scale
            if l==0:pred=p;first=(ids,scale)
            else:cv[test]=p[test];spans.append(scale)
        ids,scale=first
        return dict(ids=ids,strength=scale,scale=size*scale/np.maximum(1.e-14,length[ids]),pred=pred,
                    cv=cv,err=float(np.linalg.norm(pred-b)),check=float(np.linalg.norm(cv-b)),spans=np.array(spans))
    cache={}
    def get(key):
        if key not in cache:cache[key]=calc(key)
        return cache[key]
    primary=get(('input',))
    if not primary:
        primary=dict(err=float(np.linalg.norm(root*(y-V[:,0]))/size),check=1.,pred=root*V[:,0]/size,cv=np.zeros(len(x)))
    pos=find_peaks(y,prominence=max(1e-12,.04*np.ptp(y)),distance=max(1,int(np.pi/q/(x[1]-x[0]))))[0]
    def supported(z,i):
        c=V[:,z['ids'][i]]*z['scale'][i]
        residual=y-(z['pred']*size/root-c)
        pick=find_peaks(c,prominence=.085*np.ptp(c))[0]
        sites=[round(float(x[k]),3)for k in pick if c[k]>0 and residual[k]>.22*c[k] and len(pos) and np.min(abs(x[pos]-x[k]))<=.85*np.pi/q]
        return sites
    candidates=[]
    for key in fits[0]:
        if key==('input',):continue
        # Do not invent multiple components after dropping every supplied
        # structure/reference. Keep a single replacement diagnosis instead.
        if len(key)>1 and not set(key).intersection({'input','second','substrate','amorphous'}):continue
        z=get(key)
        if not z or z['err']>.70 or z['check']>.78:continue
        if min(z['strength'])<.105 or np.max(z['spans'].max(axis=0)/z['spans'].min(axis=0))>2.3:continue
        # Compare against the original and every available proper subset.
        rivals=[primary]+[get(k)for n in range(1,len(key))for k in combinations(key,n)]
        rivals=[r for r in rivals if r is not None]
        best=min(r['err']for r in rivals);hold=min(r['check']for r in rivals)
        if best-z['err']<max(.035,.10*best) or hold-z['check']<max(.022,.07*hold):continue
        # Guard against coincidental correlations in open-chemistry search.
        if any(bank[i][1].get('outside') for i in z['ids']) and (best-z['err']<.13 or hold-z['check']<.10):continue
        if any(bank[i][1]['kind']=='crystal' for i in z['ids']) and (best-z['err']<.08 or hold-z['check']<.06):continue
        checks=[]
        for r in rivals:
            wins=[float(np.linalg.norm(b[t]-r['cv'][t])-np.linalg.norm(b[t]-z['cv'][t]))for _,t in folds[1:]]
            if sum(v>.005 for v in wins)<2 or min(wins)<-.025:break
            checks.append(wins)
        else:
            sites=[supported(z,i)for i in range(len(key))]
            if min(map(len,sites))<3:continue
            candidates.append((z['check']+.015*len(key),key,z,sites,checks))
    if not candidates:return None
    candidates.sort(key=lambda t:t[0])
    near=[t for t in candidates if t[0]<=candidates[0][0]+.035]
    score,key,z,sites,checks=next((t for t in near if 'input' in t[1]),near[0])
    components=[]
    for j,i in enumerate(z['ids']):
        components.append(dict(bank[i][1],scale=float(z['scale'][j]),signal=float(z['strength'][j]),
           sites=sites[j],spread=[float(t)for t in z['spans'][:,j]]))
    components.sort(key=lambda t:-t['signal'])
    others=[[bank[i][1]['name']for i in zz['ids']]for s,k,zz,_,_ in near if k!=key]
    return dict(components=components,alternative=others[:4],trial=z['err'],cv=z['check'],baseline=primary['check'],wins=checks,
                points=np.column_stack([x,y,V[:,0],z['pred']*size/root]).tolist())

def review(req,result,curve,w,record,info,secondary):
    x,y,f=curve[:,:3].T
    cfg=result['settings'];q=cfg['qmax']
    panel=info['multi']=dict(errors=[],version='component-1',title='缺少可核验的实验定义',status='limited',
        verified=info['verified'],rw=info['rw'],components=[],tested=0)
    if not info['identified'] or record.get('window') not in (None,'none'):return
    from .joint_fit import declared
    panel['allowed']=declared(req)
    models=[(f,dict(kind='primary',name='输入 CIF · '+' / '.join(info['audit']['elements']),family='input'))]
    for key,label in [('substrate','基底实测参考'),('amorphous','非晶实测参考')]:
        if key+'_text' in req:
            data=read_observation(req[key+'_text'],max_rows=100000)[0]
            models.append((np.interp(x,data[:,0],data[:,1]),dict(kind=key,name=label,family=key)))
    if secondary:
        models.extend(secondary)
    extra=len(models)>1
    if info['rw']>.18 or extra:
        try:
            for g,m in bank(x,y,f,cfg,result['summary'],panel):
                if m['formula'] in info['audit']['elements'] and len(info['audit']['elements'])==1:continue
                if not any(abs(np.dot(g,v))>.96*np.linalg.norm(g)*np.linalg.norm(v) for v,_ in models):
                    models.append((g,m))
        except Exception as e:panel['errors'].append(['catalogue',type(e).__name__])
        for shape,pars in (sheets(x,q,record.get('window')) if not panel['allowed'] or 'C' in panel['allowed'] else ()):
            models.append((shape,dict(kind='layer',name='层状碳样',family='sheet',params=pars)))
    panel.update(status='unresolved' if info['rw']>.42 else 'single',title='暂未分出可靠附加组分' if info['rw']>.42 else '输入模型为主要解释',
                 tested=len(models),references=[m['name']for _,m in models if m['kind']in ('substrate','amorphous')])
    best=scan(x,y,w,q,models) if len(models)>1 else None
    residual=y-f
    if best:
        panel.update(best)
        items=best['components']
        for component in items:
            if component['kind']=='crystal':
                component['template']=component['name']
                group=component['spacegroup']
                component['name']='晶体模板 · 空间群 '+str(group)
                import re
                known=set(panel.get('allowed') or record.get('elements_hint') or []) | set(info['audit']['elements'])
                component['unsupported_elements']=sorted(set(re.findall(r'[A-Z][a-z]?',component['formula']))-known)
                if not best['alternative'] and not component['outside'] and not component['unsupported_elements']:
                    component['name']=component['formula']+' 型候选（需核对成分）'
        residual=y-np.asarray(best['points'])[:,3]
        panel.update(status='ambiguous' if best['alternative'] else 'composite' if len(items)>1 else 'replacement',
                     title='多个解释接近' if best['alternative'] else '多组分候选' if len(items)>1 else '替代信号占主导')
        if any(k['kind']=='layer' for k in items) and not record.get('window'):
            # Cross-check the sheet signature under Lorch without fitting a local peak.
            target=next(k for k in items if k['kind']=='layer')
            g=next(g for g,m in models if m['kind']=='layer' and m['params']==target['params'])
            t=residual+target['scale']*g
            panel['lorch_check']=float(max((w*t)@v/np.sqrt((w*t)@t*((w*v)@v))for v,_ in sheets(x,q,'lorch')))
    if not best and panel['status']=='single' and info['rw']>.32:
        panel.update(status='unresolved',title='尚有残差，组分未定')
    # Descriptive residual test only. A broad residual can also arise from
    # instrument damping, finite size, interface pairs or reduction artefacts.
    near=x<5;far=x>6
    if near.sum()>15 and far.sum()>15:
        sm=gaussian_filter1d(residual,.12/(x[1]-x[0]))
        rms=lambda t:float(np.sqrt(np.mean(t*t)))
        decay=rms(sm[near])/max(1.e-10,rms(sm[far]))
        broad=rms(sm)/max(1.e-10,rms(residual))
        amp=rms(sm[near])/max(1.e-10,rms(y[near]))
        panel['diffuse']=dict(decay=decay,broad=broad,relative=amp,suspected=bool(decay>2.2 and broad>.5 and amp>.16))
    return panel

def boundary(req,record):
    from .refinement import fit,read_structure
    cfg=req['config']
    if not (record.get('probe')=='xray' and record.get('quantity')=='G' and record.get('qmax') and record.get('distance_unit') and record.get('signal_unit') and cfg['rmax']<=30):return
    settings=dict(cfg,refine_scale=True,refine_lattice=False,refine_adp=False,refine_delta2=False,refine_qdamp=False)
    j=fit(req['pdf_text'],req['structure_text'],settings,assume_missing_adp=True)
    st=read_structure(req['structure_text'],cfg['rmax'],assume_missing_adp=True)[0]
    curve=np.asarray(j['curves']['fit'])
    x=curve[:,0]
    if j['summary']['scale']>0 or len(x)<60 or np.ptp(x)<max(6,26*np.pi/cfg['qmax']) or x[1]-x[0]>np.pi/(3*cfg['qmax']):return
    data,_,weighted=read_observation(req['pdf_text'],max_rows=100000)
    w=1/np.interp(x,data[:,0],data[:,3])**2 if weighted else np.ones_like(x)
    curve[:,2]=0.
    note=dict(verified=False,identified=True,rw=1.,audit=dict(elements=sorted(set(a.element.capitalize()for a in st))))
    panel=review(req,j,curve,w,record,note,[])
    if panel and panel.get('points'):
        panel['boundary']=True
        return panel
