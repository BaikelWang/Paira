"""Constrained co-refinement of up to three X-ray PDF phases.
Independent PDFfit2 engines share the experimental resolution. Every training
fold starts from the supplied cells, never from a full-data single-phase fit.
"""
import hashlib, itertools, time, re
from functools import lru_cache
import numpy as np
from scipy.optimize import least_squares,nnls
from scipy.signal import find_peaks
from .refinement import read_structure,read_observation,PdfFit
from .model_review import splits
from .common import InputError

class Limit(Exception):pass

def norm(a):return float(np.linalg.norm(a))
def ratio(a,b):return norm(a)/max(1.e-14,norm(b))

def declared(req):
    from .experiment import element_hint
    elements=set("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og".split())
    raw=req['config'].get('phase_elements','')
    header=re.findall(r'(?im)^\s*#\s*confirmed_elements\s*=\s*([^#\r\n]+)',req['pdf_text'])
    sets=[]
    for item in [raw]+header:
        if item in (None,''):continue
        if not isinstance(item,str) or len(item)>256:raise InputError('phase_elements','请填写完整的允许元素清单。')
        tokens=element_hint(item.replace('，',','))
        if not tokens or not set(tokens)<=elements:raise InputError('phase_elements','元素清单无法识别，请使用如 Si,Ni 的元素符号。')
        sets.append(set(tokens))
    if len(sets)>1 and any(s!=sets[0]for s in sets):raise InputError('phase_elements','允许元素清单与文件中的明确约束冲突。')
    return sorted(sets[0])if sets else []

def prepare(req):
    if not req.get('automatic_fit'):return
    from . import crystal_input
    crystal_input.joint_legacy=True
    allowed=declared(req)
    if req.get('tertiary_text') is not None:
        c=req['tertiary_text']
        if (not req.get('secondary_text') or not isinstance(c,str) or len(c)>1000000 or len(re.findall(r'(?im)^\s*data_\S+',c))!=1
            or c.strip() in [str(req.get(k)).strip() for k in ['structure_text','secondary_text']]):
            raise InputError('third_structure','第三相比较需要三份独立 CIF。')
    if not allowed:return
    kept=[]
    for role in ('structure_text','secondary_text','tertiary_text'):
        if not req.get(role):continue
        st=read_structure(req[role],float(req['config'].get('rmax')or 20.),assume_missing_adp=True)[0]
        els=set(re.sub(r'(?:[0-9]?[+-]|[+-][0-9]?)$', '',a.element.capitalize()) for a in st if a.occupancy>0)
        unknown=sorted(els-set(allowed))
        if not unknown:
            kept.append((role,req[role]));continue
        req.setdefault('_excluded',[]).append(dict(role=role,elements=unknown,hash=hashlib.sha256(req[role].encode()).hexdigest()))
        del req[role]
    if not kept:raise InputError('chemistry_conflict','全部结构与允许的元素清单不符，请复核。')
    keys=['structure_text','secondary_text','tertiary_text']
    req['_roles']=['ABC'[keys.index(k)]for k,t in kept]
    for k in keys:req.pop(k,None)
    for k,(role,value) in zip(keys,kept):req[k]=value

class Crystal:
    def __init__(self,role,text,x,q,damp,broad,deadline,origin='upload'):
        from .automatic import _nearest
        st,enc,fmt,_,n=read_structure(text,float(x[-1]),assume_missing_adp=True)
        self.partial=any(abs(a.occupancy-1.)>1.e-6 for a in st)
        if any(a.occupancy<=0 for a in st):raise Limit('存在空位点，请先核实占位')
        if len(st)>384 or (len(st)>176 and x[-1]>10.001):raise Limit('晶胞位点超出联合复算预算')
        self.st=st;self.role=role;self.x=x;self.deadline=deadline;self.q=q;self.enc=enc
        self.damp=damp;self.broad=broad
        self.cell=np.array(st.lattice.abcABG(),float)
        self.atoms=[a.element.capitalize() for a in st]
        self.elements=sorted(set(self.atoms))
        if len(self.elements)>5:raise Limit('单相元素过多')
        self.types=list(itertools.combinations_with_replacement(self.elements,2))
        self.label=role+' · '+' / '.join(self.elements)
        self.meta=dict(label=self.label,role=role,elements=self.elements,unit_cell=self.cell[:3].tolist(),missing_u=n,
          sha256=hashlib.sha256(text.encode()).hexdigest(),origin=origin)
        self.meta['disorder']=getattr(st,'_joint_disorder',None)
        self.meta['xray_ions']=bool(getattr(st,'_paira_charged',False))
        self.meta['partial_sites']=int(sum(abs(a.occupancy-1.)>1.e-6 for a in st))
        if getattr(st,'_paira_centered',False):
            self.meta['c1_cell']=True
            self.meta['explicit_iso']=bool(getattr(st,'_paira_iso_column',False))
        self.large=len(st)>176
        self.meta['grid_only']=self.large
        self.e=self.engine()
        self.vars=[]
        for i in range(1,len(st)+1):
            for fn in [self.e.u11,self.e.u22,self.e.u33,self.e.u12,self.e.u13,self.e.u23]:
                a=fn(i);u=float(self.e.getvar(a))
                if u:self.vars.append((a,u))
        if any(np.linalg.eigvalsh(a.U).min()<=0 or a.Uisoequiv>(.50 if self.meta['disorder'] else .15) for a in st):raise Limit('位移张量无效，不释放位移参数')
        near=_nearest(st)
        if not near and self.partial:
            groups={}
            for i,a in enumerate(st):
                key=tuple((np.round(np.array(a.xyz)%1.,7))%1.)
                groups.setdefault(key,[]).append(i)
            if all(sum(st[i].occupancy for i in g)<=1.000001 for g in groups.values()):
                near=_nearest(st[np.array([g[0]for g in groups.values()])])
        if not near or near<.55:raise Limit('近邻距离或占位异常')
        self.maxdelta=min(4.,.72*(.975*near)**2)
        self.u0=float(np.mean([a.Uisoequiv for a in st]))
        self.maxu=min(3.,max(1.,.16/max(a.Uisoequiv for a in st)))
        self.run=lru_cache(maxsize=192)(self._calc)
    def engine(self):
        e=PdfFit(create_intro=False)
        e.read_struct_string(self.enc,'phase')
        # Register the measured grid exactly; include finite-Q guards on both sides.
        dr=float(self.x[1]-self.x[0])
        n=max(0,int(round(self.x[0]/dr))-1)
        start=float(self.x[0]-n*dr)
        count=n+len(self.x)+int(5./dr)+2
        if count>16000 or start<0:raise Limit('超出原生网格预算')
        e.alloc('X',self.q,self.damp,start,start+dr*(count-1),count)
        e.pdfrange(1,max(start,float(self.x[0])-dr*.1),float(self.x[-1])+dr*.1)
        e.setvar(e.pscale,1.)
        return e
    def apply(self,e,z):
        if time.monotonic()>self.deadline:raise Limit('联合复算超时，保留原结果')
        cell,u,delta,k,b=z
        for i in range(3):e.setvar(e.lat(i+1),float(self.cell[i]*(1+.01*cell)))
        for a,v in self.vars:e.setvar(a,float(v*np.exp(u)))
        e.setvar(e.delta2,float(delta*self.maxdelta))
        e.setvar(e.qbroad,float(np.sqrt(self.broad**2+.0025*b)))
        e.setvar(e.spdiameter,float(20/k)if k>.0001 else 0.)
    def _calc(self,z):
        self.apply(self.e,z);self.e.calc()
        p=np.array(self.e.getpdf_fit())
        if p.shape!=self.x.shape or not np.isfinite(p).all() or not np.allclose(self.e.getR(),self.x,atol=2.e-6,rtol=0):
            raise Limit('相曲线和实验网格不一致')
        return p
    def parts(self,z):
        e=self.engine();self.apply(e,z)
        m={}
        for a,b in self.types:
            for axis,symbol in [('i',a),('j',b)]:
                e.selectNone(1,axis);e.selectAtomType(1,axis,symbol,True)
            e.calc()
            m[self.role+' · '+a+'–'+b]=np.array(e.getpdf_fit())
        whole=self.run(tuple(z))
        if ratio(sum(m.values())-whole,whole)>2.e-5:raise Limit('相内分波无法重建总谱')
        return m
    def shells(self,z):
        from .pair_model import _shells
        e=self.engine()
        base=self.st.lattice.base*(1+.01*z[0])
        return [(self.role+' · '+s['pair'],s['r'])for s in _shells(e,base,np.array(self.st.xyz)%1.,self.atoms,self.types,6.1,unique=True)]

def solve(A,b):
    if A.shape[1]==1:return np.array([max(0.,float(A[:,0]@b)/max(1.e-20,float(A[:,0]@A[:,0])))])
    return nnls(A,b)[0]

def refine(phases,x,y,w,mask,q,can_size,references=()):
    """Three nested models. AIC-like cost on resolution elements, not pixel count."""
    root=np.sqrt(w)
    b=y[mask]*root[mask]
    neff=max(8.,min(mask.sum(),mask.sum()*(x[1]-x[0])*q/np.pi))
    N=len(phases);p=np.zeros((N,5));bscale=max(norm(b),1.e-10)
    def predict(t):
        V=np.column_stack([ph.run(tuple(row))for ph,row in zip(phases,t)]+list(references))
        a=solve(V[mask]*root[mask,None],b)
        return V,a,V@a
    def score(t):
        V,a,model=predict(t)
        return ratio((model[mask]-y[mask])*root[mask],b)
    raw=score(p)
    for i in range(N):
        candidates=[]
        for v in (0.,-.8,.8,-1.6,1.6):
            trial=p.copy();trial[i,0]=v
            candidates.append((score(trial),trial))
        p=min(candidates,key=lambda t:t[0])[1]
    if any(c.large for c in phases):
        for i,c in enumerate(phases):
            choices=[]
            for scale in (.55,.78,1.,min(1.4,c.maxu)):
                trial=p.copy();trial[i,1]=np.log(scale)
                choices.append((score(trial),trial))
            p=min(choices,key=lambda z:z[0])[1]
        V,a,g=predict(p);s=np.linalg.norm(V[mask]*root[mask,None],axis=0)*a/bscale
        return dict(p=p,scale=a,strength=s,pred=g,raw=raw,profiles=V,train=score(p),
                    stages=[dict(step='受限网格',accepted=True,rw=score(p))])
    low=np.tile([-2.2,np.log(.35),0.,0.,0.],(N,1))
    high=np.array([[2.2,np.log(t.maxu),1.,1.,1.] for t in phases])
    path=[]
    active=[];before=score(p)
    for label,idx in [('晶格与位移',[0,1]),('近邻峰宽',[2]),('尺寸与远端展宽',([3]if can_size else [])+[4])]:
        used=active+idx
        if neff<2.0*(len(used)+1)*N:continue
        keys=np.array([i*5+j for i in range(N) for j in used])
        def embed(vals):
            t=p.copy()
            t.flat[keys]=vals
            return t
        def cost(vals):
            t=embed(vals)
            V,a,g=predict(t)
            return np.r_[(g[mask]-y[mask])*root[mask]/bscale,vals*.009]
        def jac(vals):
            base=cost(vals)
            cols=[]
            for j,k in enumerate(keys):
                h=.002 if k%5!=3 else .001
                v=vals.copy();v[j]+=h
                cols.append((cost(v)-base)/h)
            return np.stack(cols,axis=1)
        seed=p.ravel()[keys].copy()
        fit=least_squares(cost,seed,bounds=(low.ravel()[keys],high.ravel()[keys]),jac=jac,
          max_nfev=10 if N<3 else 8,ftol=2.e-5,xtol=5.e-5,gtol=1e-6)
        new=embed(fit.x);err=score(new)
        penalty=0. if not active else max(.0015,before*len(idx)*N/neff)
        accept=bool(before-err>penalty)
        path.append(dict(step=label,rw=err,accepted=accept,nfev=int(fit.nfev),converged=bool(fit.success)))
        if accept:p=new;before=err;active=used
    V,a,g=predict(p)
    s=np.linalg.norm(V[mask]*root[mask,None],axis=0)*a/bscale
    return dict(p=p,scale=a,strength=s,pred=g,raw=raw,stages=path,profiles=V,train=before)
def damp_check(fit,folds,n,x,y,w,calibrated):
    """Additional finite-coherence envelope, common to crystal columns only.
    Does not assign a material diameter or overwrite a calibrated Qdamp.
    """
    fit['raw_cv']=fit['cv'];fit['no_decay']=fit['train']
    if calibrated or np.ptp(x)>12 or fit['train']<.16:return
    def best(z,mask):
        root=np.sqrt(w[mask]);b=y[mask]*root
        bestscore=z['train'];picked=None
        for beta in [.04,.06,.08,.10,.12,.14,.16,.18]:
            v=z['profiles'].copy();env=np.exp(-.5*(beta*x)**2)
            v[:,:n]*=env[:,None]
            mat=v[mask]*root[:,None];s=solve(mat,b);p=v@s
            score=ratio((p-y)[mask]*root,b)
            if score<bestscore:
                bestscore=score
                picked=dict(z,train=score,env=env,damping=beta,pred=p,profiles=v,scale=s,
                    strength=np.linalg.norm(mat,axis=0)*s/max(norm(b),1e-12))
        return picked or z
    p=best(fit,np.ones(len(x),bool))
    if p['train']>fit['train']-.007:return
    oof=y.copy();hh=[];gains=[]
    for (mask,t),z in zip(folds,fit['held']):
        i=best(z,mask);hh.append(i);oof[t]=i['pred'][t]
        gains.append((norm(((y-z['pred'])*np.sqrt(w))[t])-norm(((y-oof)*np.sqrt(w))[t]))/max(norm(y*np.sqrt(w)),1.e-14))
    v=ratio((oof-y)*np.sqrt(w),y*np.sqrt(w))
    values=[t.get('damping',0.)for t in [p]+hh]
    if v<fit['cv']-.007 and sum(g>.002 for g in gains)>=2 and min(gains)>-.025 and np.ptp(values)<=.08:
        fit.update(p,cv=v,held=hh,oof=oof)
        fit['stages']=fit['stages']+[dict(step='共用衰减复核',accepted=True,rw=p['train'],folds=values,cv=v)]

def distance_support(c):
    """Explicit periodic neighbours, retaining occupied and mixed shells independently."""
    from scipy.spatial import cKDTree
    base=c.st.lattice.base;xyz=np.asarray(c.st.xyz)%1.
    extent=np.ceil(6.4*np.linalg.norm(np.linalg.inv(base),axis=0)+1.e-8).astype(int)
    shifts=np.array(list(itertools.product(*[range(-n,n+1)for n in extent])))
    if len(shifts)*len(xyz)>160000:raise Limit('局部展开超出预算')
    tree=cKDTree(((xyz[None,:,:]+shifts[:,None,:])@base).reshape(-1,3))
    main=cKDTree(xyz@base)
    edges=main.sparse_distance_matrix(tree,6.4,output_type='coo_matrix')
    left=edges.row;right=edges.col%len(xyz);d=edges.data
    occ=np.array(c.st.occupancy,dtype=float); typ=np.array(c.atoms)
    full=(occ[left]>.999999)&(occ[right]>.999999)
    c.radii={};c.mixed={}
    for a,b in c.types:
        ix=(d>.40)&(typ[left]==a)&(typ[right]==b)
        label=c.role+' · '+a+'–'+b
        c.radii[label]=np.unique(np.round(d[ix&full],5))
        c.mixed[label]=np.unique(np.round(d[ix&~full],5))
def draw_diagnostic(z,x,y,w,q,ph,ids,models,refs,source_ok):
    """Reprofile all remaining amplitudes on each training block without one column.
    Evaluate predictions on held-out observations, never on a locally rescaled target.
    """
    from scipy.ndimage import gaussian_filter1d
    folds=[(m,np.isin(np.arange(len(x)),t))for m,t in splits(x,q)];root=np.sqrt(w)
    n=len(ids);tri=z['held'];full_norm=max(norm(y*root),1.e-12)
    base=z['oof'];out=[];end=len(z['scale'])
    for k in range(end):
        missing=np.zeros_like(y);alone=np.zeros_like(y);a=[]
        for (mask,t),fit in zip(folds,tri):
            A=fit['profiles']
            left=np.delete(A,k,axis=1)
            if left.shape[1]:
                co=solve(left[mask]*root[mask,None],(y*root)[mask])
                missing[t]=left[t]@co
            alone[t]=A[t,k]*fit['scale'][k];a.append(float(fit['strength'][k]))
        split=[float((norm(((y-missing)*root)[t])-norm(((y-base)*root)[t]))/full_norm)for _,t in folds]
        gap=(norm((y-missing)*root)-norm((y-base)*root))/full_norm
        v=z['profiles'][:,k]*z['scale'][k]
        sites=find_peaks(v,prominence=.12*np.ptp(v),distance=max(2,int(2.25*np.pi/q/(x[1]-x[0]))))[0]
        good=[];regions=set()
        for i in sites:
            band=abs(x-x[i])<1.15*np.pi/q
            if not any(t[i] and np.all(t[band])for _,t in folds):continue
            u=y-base+alone
            if (v[i]>.10*np.ptp(v) and alone[i]>.35*v[i] and u[i]>.4*alone[i] and
                norm((y-base)[band])<.72*norm((y-missing)[band]) and
                abs(x[band][np.argmax(u[band])]-x[i])<.75*np.pi/q):
                good.append(round(float(x[i]),3));regions.add(next(i for i,(_,t) in enumerate(folds)if t[band].all()))
        col=z['profiles']*root[:,None]
        cross=max([abs(float(col[:,k]@col[:,i]))/max(1e-15,norm(col[:,k])*norm(col[:,i]))for i in range(end) if i!=k]+[0.])
        role=ph[ids[k]].role if k<n else 'ref'+str(k-n)
        stable=(min(a)>.08 and np.ptp(a)<.27 and min(split)>-.027 and sum(g>.006 for g in split)>=2 and cross<.87)
        hp=[]
        # Post-fit sensitivity test only. Never subtract a fitted background
        # from the data to produce the reported Rw or infer diffuse fractions.
        for width in (.16,.32):
            def sharp(arr):
                return (arr-gaussian_filter1d(arr,width/(x[1]-x[0])))*root
            hp.append(float((norm(sharp(y-missing))-norm(sharp(y-base)))/max(norm(sharp(y)),1.e-12)))
        out.append(dict(role=role,sharp_gains=hp,gain=float(gap),fold_gain=split,strength=a,sites=good,regions=len(regions),
            correlation=cross,stable=bool(stable),scale=float(z['scale'][k])))
    profile=base-y;sm=gaussian_filter1d(profile,max(1.,.16/(x[1]-x[0])))
    short=x<=4.8;far=x>=6.
    def rms(t):return float(np.mean(t*t)**.5) if len(t)>5 else 0.
    broad=ratio(sm[short],y[short]);decay=rms(sm[short])/max(1.e-8,rms(sm[far]))
    flag=bool(broad>.18 and decay>1.6 and rms(sm[far])>0)
    audit=dict(removal=out,broad=broad,decay=decay,diffuse=flag,
        reference_conflict=any(r['correlation']>.90 for r in out[n:]))
    # Extra crystal evidence must survive independent fits after each complete phase deletion.
    anchors=[]
    for idx,d in zip(ids,out):
        options=[fit for iv,fit,item in models if idx not in iv]
        cv_margin=(min(r['cv']for r in options) if options else 1.)-z['cv']
        d['refit_gain']=float(cv_margin)
        cell=[f['p'][ids.index(idx),0]for f in [z]+tri]
        d['cell_span']=float(np.ptp(cell))
        # A second route for sparse frameworks. Two distinct regions plus
        # >=10 percentage points of loss under BOTH removal tests.
        resolved=(len(d['sites'])>=3 or (len(d['sites'])>=2 and min(d['gain'],cv_margin)>.10))
        strong=d['stable'] and d['gain']>.055 and cv_margin>.065 and resolved and d['regions']>=2 and d['cell_span']<.72 and max(abs(v)for v in cell)<2.15
        if (strong and z['cv']<.59 and z['train']<.47 and not audit['reference_conflict']
                and (not flag or (min(d['sharp_gains'])>.08 and min(d['gain'],cv_margin)>.10)) and ph[idx].meta['origin']=='upload' and source_ok):anchors.append(d['role'])
    return audit,anchors

def occupancy_test(comp,z,x,y,w,folds,q):
    """Fixed ordered framework versus average structure with minor split sites.
    Test sensitivity only, never refine or report an occupancy from this ablation.
    """
    uncertain=[i+1 for i,a in enumerate(comp.st) if a.occupancy<.999999]
    fraction=sum(comp.st[i-1].occupancy for i in uncertain)/sum(a.occupancy for a in comp.st)
    if not uncertain or fraction>.16 or len(comp.st)>96 or comp.meta.get('disorder') or z.get('local_width'):return None
    if any(a.occupancy<.99999 and a.element not in [b.element for b in comp.st if b.occupancy>.99999] and a.element!='H' for a in comp.st):return None
    out=[];root=np.sqrt(w)
    for keep in (0.,.5):
        e=comp.engine()
        for i in uncertain:e.setvar(e.occ(i),float(comp.st[i-1].occupancy*keep))
        pred=y.copy()
        for (mask,t),u in zip(folds,z['held']):
            comp.apply(e,u['p'][0]);e.calc()
            v=np.asarray(e.getpdf_fit())*u.get('env',1.)
            b=v[mask]*root[mask]
            s=float(b@(y[mask]*root[mask]))/max(norm(b)**2,1.e-15)
            pred[t]=v[t]*max(0.,s)
        out.append(ratio((pred-y)*root,y*root))
    return dict(site_fraction=float(fraction),ordered_cv=out[0],half_cv=out[1],
                stable=bool(max(out)<.395 and max(out)<z['cv']+.06))

def isolated_profile(r,y,x,q,names,profiles,shells,item):
    """Independent flank test around one isolated, fully occupied shell.
    A local Gaussian distribution of distances is Fourier limited at Qmax.
    Retain only identity. This check does not replace the structural Rw.
    """
    if len(names)!=1 or item.get('mixed_close') or item.get('competition') or item.get('min_drop',0)<.30:return
    k=names[0];res=np.pi/q
    if r>4. or r<1.35 or x[1]-x[0]>res/5:return
    if any({u for u,v in g.items() if np.any(abs(v-r)<1.20*res)}!={k} for g in shells):return
    test=item.get('check',{})
    if not test or test['share']<.955 or test['removal']<.56 or test['shift']>.033 or test['error']>.34:return
    if any(min(abs(g[k]-r))>min(.036,.31*res) for g in shells):return
    i=int(np.argmin(abs(x-r)))
    if i==0 or i+1==len(x):return
    v=y[i-1]-2*y[i]+y[i+1]
    dx=float(np.clip(.5*(y[i-1]-y[i+1])/v,-.5,.5)*(x[1]-x[0])) if v<0 else 0.
    center=r+dx
    freqs=np.linspace(0,q,181)
    widths=np.arange(.025,.126,.005)
    shape=np.exp(-.5*(widths[:,None]*freqs)**2)
    shape[:,[0,-1]]*=.5
    results=[]
    for frac in (1.72,1.92,2.12):
        w=frac*res
        if x[0]>r-w or x[-1]<r+w:return
        ix=abs(x-r)<w;xx=x[ix];b=y[ix];u=(xx-xx[0])/np.ptp(xx)
        # Sine-transform kernel, including the image at negative r.
        kernel=(np.cos(np.outer(xx-center,freqs))-np.cos(np.outer(xx+center,freqs)))@shape.T
        V=kernel-(1-u[:,None])*kernel[:1,:]-u[:,None]*kernel[-1:,:]
        b=b-(1-u)*b[0]-u*b[-1]
        if max(b)<.08*np.ptp(y[x<6]):return
        for wing in (-1.,1.):
            train=(xx-r)*wing>1.e-8;check=(xx-r)*wing<-1.e-8
            a=V[train,:];v=b[train];s=(v@a)/np.maximum(np.sum(a*a,axis=0),1.e-15)
            errors=np.linalg.norm(a*s-v[:,None],axis=0)/max(norm(v),1.e-15)
            j=np.argmin(errors)
            if s[j]<=0:return
            results.append([widths[j],errors[j],ratio(V[check,j]*s[j]-b[check],b[check])])
    t=np.asarray(results)
    ok=bool(t[:,1].max()<.15 and t[:,2].max()<.20 and np.ptp(t[:,0])<=.0251 and t[:,0].max()<.121)
    item['registration']=dict(passed=ok,center=center,sigma=[float(t[:,0].min()),float(t[:,0].max())],
             train=float(t[:,1].max()),validation=float(t[:,2].max()))
    if ok:
        test['passed']=True;item['isolated']=True

def protect_weak(peaks,selected,z,x,q,isolation):
    """Suppress exclusive claims when a weaker in-phase distance competes."""
    i=next(i for i,c in enumerate(selected)if c.role==isolation['weak'])
    c=selected[i];radii=c.radii
    terms=c.parts(z['p'][i]);amp=max(np.max(abs(v))for v in terms.values())
    for p in peaks:
        if not p['pairs']:continue
        r=p['r'];res=np.pi/q
        possible=[]
        for k,v in terms.items():
            if k in p['pairs']:continue
            if np.any(abs(radii[k]*(1+.01*z['p'][i,0])-r)<res) and np.max(v[abs(x-r)<res])>.04*amp:possible.append(k)
        if possible:
            p.update(unresolved=possible,confirmed=False)

def peak_proof(r,y,x,q,phase_set,fit,profiles,shells,item):
    """Independent left/right contrast, deletion, geometry and split stability.
    Do not infer intensities, oxidation states or occupancies from local scaling.
    """
    res=np.pi/q
    half=max(.21,1.42*res)
    names=item['pairs']
    if not names or len(names)>3 or any(k.startswith('参考')for k in names):return
    full=fit['p'];mixed=set()
    # If a strong competing shell from a different phase is close, do not
    # promote a singleton solely on the fitted amplitude of the leading term.
    rivals=[]
    for i,c in enumerate(phase_set):
        factor=1.+.01*full[i,0]
        if c.partial:
            for k,ds in c.mixed.items():
                if np.any(abs(ds*factor-r)<res):mixed.add(k)
        if len(phase_set)>1 and not any(k.startswith(c.role+' ·')for k in names):
            if fit['strength'][i]>.115:
                for k,ds in c.radii.items():
                    if np.any(abs(ds*factor-r)<res):rivals.append(k)
    item['mixed_close']=sorted(mixed)
    item['competition']=sorted(rivals)
    if mixed.intersection(names):return
    def contrast(v):return v-np.linspace(v[0],v[-1],len(v))
    # Four sets of profiles (full and held-out fits), three spatial apertures.
    data=[]
    for ix,parts in enumerate(profiles):
        if any(not np.any(np.abs(np.asarray(shells[ix].get(k,[]))-r)<min(.165,max(.085,res*(1.12 if len(names)>1 else .85))))for k in names):return
        for width in (.88,1.,1.12):
            mask=abs(x-r)<half*width+1.e-8;xx=x[mask]
            if len(xx)<9:return
            peak=int(np.argmin(abs(xx-r)))
            v={k:contrast(a[mask])for k,a in parts.items()}
            A=contrast(y[mask]);B=sum(v.values())
            scale=max(norm(A),1.e-10)
            if B[peak]<=0 or A[peak]<=0:return
            positive={k:max(0.,float(u[peak]))for k,u in v.items()}
            total=max(sum(positive.values()),1.e-10)
            share={k:t/total for k,t in positive.items()}
            mass=sum(share[k]for k in names)
            if mass<.875 or min(share[k]for k in names)<.075:return
            if any(s>.118 and k not in names for k,s in share.items()):return
            if B[peak]<.75*total or sum(share[k]for k in mixed)>.055:return
            def factor(sl):return float(A[sl]@B[sl])/max(float(B[sl]@B[sl]),1.e-12)
            f=factor(slice(None));l=factor(slice(0,peak+1));h=factor(slice(peak,None))
            if min(f,l,h)<=0:return
            cross=norm(np.r_[A[:peak]-h*B[:peak],A[peak:]-l*B[peak:]])/scale
            err=norm(A-f*B)/scale
            drop=min(norm(A-f*(B-v[k]))/scale-err for k in names)
            shift=abs(float(xx[np.argmax(B)])-r)
            data.append([err,cross,drop,shift,f,mass])
    if len(data)!=12:return
    a=np.array(data);err,cross,_,shift,hi,_=map(float,a.max(axis=0))
    _,_,drop,_,lo,mass=map(float,a.min(axis=0))
    strength=bool(.47<=lo and hi<=2.15 and hi/lo<1.95 and err<=.235 and cross<=.30 and
        shift<=max(.036,.32*res) and drop>=(.045 if len(names)>1 else .42))
    # Isolated ordered pairs may be sharper than the mean-structure PDF.
    # Their position and identity alone can be robust even when the local
    # multiplier is unstable. Require every aperture and fold to identify
    # one geometric shell species, without unresolved or mixed alternatives.
    isolated=False
    if len(names)==1 and not mixed and not rivals and mass>.97 and err<.16 and cross<.21 and shift<=.025 and drop>.78:
        isolated=all({k for k,ds in geo.items() if np.any(abs(ds-r)<max(.115,1.12*res))}==set(names) for geo in shells)
        if isolated and lo>.33 and hi<3.5 and hi/lo<2.45:strength=True
    if item.get('min_drop',-1.)<=0:strength=False
    if len(names)==1 and rivals:strength=False
    item['isolated']=isolated
    if mixed and (err>.175 or mass<.94):strength=False
    item['check']=dict(error=err,wings=cross,removal=drop,shift=shift,low=lo,high=hi,share=mass,passed=strength)
def lock_dominant(pair,z,previous,folds,x,y,w):
    """Compare a constrained model retaining the strong single-phase shape.
    Each training split takes its own independent dominant-phase estimate.
    The observed residual is never used as an additional observation.
    """
    if len(pair)!=2 or z['profiles'].shape[1]!=2 or z['strength'].min()>.25:return
    if max(len(c.st) for c in pair)>110:return
    main=int(np.argmax(z['strength']));weak=1-main
    h=next((a for ids,a,row in previous if row['roles']==[pair[main].role]),None)
    if h is None or h['train']>.41 or 'local_width'in h or 'local_width'in z or 'damping'in h or 'damping'in z:return
    root=np.sqrt(w)
    def solve_locked(full,base,mask):
        p=full['p'].copy();p[main]=base['p'][0]
        mat=full['profiles'].copy();mat[:,main]=base['profiles'][:,0]
        A=mat[mask]*root[mask,None];b=y[mask]*root[mask];s=solve(A,b)
        return dict(full,p=p,profiles=mat,scale=s,strength=np.linalg.norm(A,axis=0)*s/max(norm(b),1e-15),
                    pred=mat@s,train=ratio(A@s-b,b))
    v=solve_locked(z,h,np.ones(len(x),bool))
    if v['train']-z['train']>.009 or v['train']>=h['train']-.003:return
    ho=[];oof=y.copy();gains=[]
    for (mask,t),a,b in zip(folds,z['held'],h['held']):
        f=solve_locked(a,b,mask);ho.append(f);oof[t]=f['pred'][t]
        gains.append(float((norm((y-h['oof'])[t]*root[t])-norm((y-oof)[t]*root[t]))/norm(y*root)))
    cv=ratio((y-oof)*root,y*root)
    if cv<z['cv']-.004 and cv<h['cv']-.005 and min(gains)>0. and min(t['strength'][weak]for t in ho)>.024:
        z['stages']=z['stages']+[dict(step='固定强相峰形',accepted=True,rw=v['train'],cv=cv)]
        v['stages']=z['stages']
        z.update(v,held=ho,oof=oof,locked=dict(role=pair[main].role,before=z['cv'],after=cv,gains=gains))

def residual_check(ids,z,ph,other,folds,x,y,w,q):
    """Conditional component detection. Project both curves off the dominant
    model, and an affine baseline, score only protected blocks.
    A shifted template is a sensitivity check, not a calibrated p-value.
    """
    if len(ids)!=2 or z['profiles'].shape[1]!=2:return None
    weak=int(np.argmin(z['strength'])); main=1-weak
    if z['strength'][main]<.6 or z['strength'][weak]>.47:return None
    small,strong=ph[ids[weak]],ph[ids[main]]
    if other[0]!=(ids[main],):return None
    root=np.sqrt(w);normy=norm(y*root)
    cvgain=other[1]['cv']-z['cv'];drop=other[1]['train']-z['train']
    joint_check=[];projection=[];held=np.zeros_like(y);weakpred=np.zeros_like(y)
    loss=[];stable=[];centers=[];cross=[]
    for (mask,t),u,h in zip(folds,z['held'],other[1]['held']):
        col=u['profiles'][:,weak];base=h['pred']
        cm=(x-np.mean(x))/max(np.ptp(x),1.)
        X=np.stack([base,np.ones_like(x),cm],axis=1)
        def remove(b):
            coeff=np.linalg.lstsq(X[mask]*root[mask,None],b[mask]*root[mask],rcond=1e-7)[0]
            return (b-X@coeff)*root
        v=remove(col);r=remove(y)
        s=max(0.,float(r[mask]@v[mask])/max(norm(v[mask])**2,1.e-16))
        held[t]=r[t];weakpred[t]=v[t]*s
        stable.append(float(norm(v[mask]*s)/max(norm(y[mask]*root[mask]),1.e-12)))
        loss.append(float((norm(r[t])-norm(r[t]-s*v[t]))/normy))
        def corr(a,b):return float(a@b/max(norm(a)*norm(b),1.e-15))
        projection.append(corr(r[t],v[t]))
        basis=u['profiles'][:,main]*root
        def project(v):
            return v-basis*float(v[mask]@basis[mask])/max(1.e-16,norm(basis[mask])**2)
        joint_check.append(corr(project(y*root)[t],project(col*root)[t]))
        cross.append(abs(corr(base[t],col[t])))
    def cosine(a,b):return float(a@b/max(norm(a)*norm(b),1.e-15))
    band=max(.10,np.pi/q)
    sep=int(np.ceil(2.6*band/(x[1]-x[0])))
    amp=np.ptp(weakpred)
    where=find_peaks(weakpred,distance=sep,prominence=.15*amp)[0]
    regions=set()
    for i in where:
        if weakpred[i]<.12*amp or held[i]<=.4*weakpred[i]:continue
        m=abs(x-x[i])<=band
        region=next((k for k,(_,t) in enumerate(folds) if t[0]<=i<=t[-1]and x[t[0]]<=x[i]-band and x[t[-1]]>=x[i]+band),None)
        if region is None:continue
        if (cosine(held[m],weakpred[m])>.66 and norm(held[m]-weakpred[m])<.82*norm(held[m])
             and abs(x[m][np.argmax(held[m])]-x[i])<=.72*band):
            centers.append(round(float(x[i]),3));regions.add(region)
    def shifted(d):return cosine(held,np.interp(x+d,x,weakpred,left=0.,right=0.))
    placebo=max(shifted(d*h*band) for d in (-1,1)for h in (2.,3.,4.,6.,8.,10.))
    co=cosine(held,weakpred)
    ss=[float(t['strength'][weak]) for t in [z]+z['held']]
    strain=[float(t['p'][weak,0])for t in [z]+z['held']]
    eligible=bool(any(a.meta['origin']=='upload' for a in (small,strong)) and not small.partial and not strong.partial
         and set(strong.elements)!=set(small.elements) and not any(c.meta.get('c1_cell')for c in [strong,small]))
    convincing=bool(eligible and min(ss)>.025 and np.ptp(ss)<.09 and min(stable)>.022 and max(stable)<2.6*min(stable)
      and max(map(abs,strain))<1.85 and np.ptp(strain)<.60 and min(joint_check)>.12 and min(projection)>.17 and min(loss)>0.
      and co>.34 and co-placebo>.13 and max(cross)<.80 and len(centers)>=3 and len(regions)>=2
      and cvgain>max(.006,.055*other[1]['cv']) and drop>max(.008,.07*other[1]['train'])
      and z['cv']<.34 and z['train']<.30)
    return dict(main=strong.role,weak=small.role,held_cosine=co,joint_check=joint_check,by_region=projection,
        shifted=placebo,signal=stable,loss=loss,sites=centers,regions=len(regions),gain=float(cvgain),
        eligible=eligible,passes=convincing,curves=np.column_stack([x,held,weakpred]).tolist())

def adapt_width(phases,z,folds,x,y,w,q,refs):
    """Compare common displacements to a smooth two-range effective profile.
    One common local-width multiplier. Re-estimate scales in training only.
    Never turn effective widths into atom-specific refined U values.
    """
    if (z['train']<.14 or np.ptp(x)>12.1 or len(refs) or len(phases)>2 or
        any(len(c.st)>110 for c in phases) or not any(len(c.elements)>1 for c in phases)):return
    mix=1./(1.+np.exp((x-3.8)/.65))
    root=np.sqrt(w)
    def choose(v,mask):
        b=y[mask]*root[mask];orig=v['profiles'];best=v;u=v['train']
        for f in (.42,.65,1.45,1.95):
            rows=v['p'].copy()
            cols=[]
            for i,(c,t)in enumerate(zip(phases,rows)):
                if len(c.elements)>=2:
                    fmin=max(.002/c.u0,.075)
                    t[1]=np.log(np.clip(np.exp(t[1])*f,fmin,c.maxu))
                    cols.append(orig[:,i]*(1-mix)+mix*c.run(tuple(t)))
                else:cols.append(orig[:,i])
            V=np.column_stack(cols);a=solve(V[mask]*root[mask,None],b);pred=V@a
            score=ratio((pred-y)[mask]*root[mask],b)
            if score+.00001<u:
                u=score;best=dict(v,train=score,profiles=V,pred=pred,scale=a,
                   strength=np.linalg.norm(V[mask]*root[mask,None],axis=0)*a/max(norm(b),1.e-12),
                   inner=rows,near_factor=f,mix=mix)
        return best
    full=choose(z,np.ones(len(x),bool))
    if z['train']-full['train']<.004:return
    train=[];oof=y.copy();delta=[]
    for (mask,t),v in zip(folds,z['held']):
        a=choose(v,mask);train.append(a);oof[t]=a['pred'][t]
        delta.append(float((norm((y-z['oof'])[t]*root[t])-norm((y-oof)[t]*root[t]))/norm(y*root)))
    cv=ratio((y-oof)*root,y*root)
    ff=[v.get('near_factor',1.) for v in [full]+train]
    if (z['cv']-cv>.004 and min(delta)>-.015 and sum(d>.001 for d in delta)>=2
       and (max(ff)<=1. or min(ff)>=1.)):
        old=z['train'];oldcv=z['cv']
        z.update(full,held=train,cv=cv,oof=oof)
        z['local_width']=dict(previous=old,prior_cv=oldcv,cv=cv,folds=ff,delta=delta,
            effective_u=[float(c.u0*np.exp(t[1]))for c,t in zip(phases,z['inner'])])
        z['stages']=z['stages']+[dict(step='近程宽度复核',accepted=True,rw=z['train'],cv=cv)]

def fit_model(phases,x,y,w,q,size,refs,folds):
    root=np.sqrt(w)
    allx=np.ones(len(x),bool)
    full=refine(phases,x,y,w,allx,q,size,refs)
    held=[];pred=y.copy()
    for m,t in folds:
        z=refine(phases,x,y,w,m,q,size,refs)
        held.append(z);pred[t]=z['pred'][t]
    full.update(held=held,oof=pred,cv=ratio(root*(y-pred),root*y))
    return full

def report_params(selected,z,calibrated):
    rows=[]
    for i,c in enumerate(selected):
        row=z['p'][i]
        variants=np.stack([h['p'][i] for h in [z]+z['held']])
        cell,u,d,k,b=map(float,row)
        diams=[float(20/v)if v>.001 else None for v in variants[:,3]]
        valid=bool(calibrated and all(diams) and max(diams)<2*min(diams) and max(variants[:,3])<.99)
        rows.append(dict(c.meta,cell=(c.cell[:3]*(1+.01*cell)).tolist(),strain_pct=cell,
            strain_range=[float(min(variants[:,0])),float(max(variants[:,0]))],
            mean_u=float(c.u0*np.exp(u)),u_ratio=float(np.exp(u)),delta2=d*c.maxdelta,extra_broad=float(.05*np.sqrt(b)),
            trial_diameter=diams[0],size_stable=valid,diameter_A=diams[0] if valid else None,
            boundary=bool(abs(cell)>2.16 or np.exp(u)<.36 or np.exp(u)>.99*c.maxu or d>.99 or k>.99 or b>.99),
            scale=float(z['scale'][i]),strength=float(z['strength'][i]),folds=variants.tolist()))
    return rows

def contributions(phase_set,fit,x,y,q,w):
    """Per phase -> pair profiles, geometry check, then whole-set validation.
    Strength is a positive local contrast, never an experimental atom count."""
    res=np.pi/q
    profiles=[];shells=[];largest=0.
    for trial in [fit]+fit['held']:
        parts={};geo={}
        for i,c in enumerate(phase_set):
            pieces=c.parts(trial['p'][i])
            if 'inner' in trial and not np.array_equal(trial['inner'][i],trial['p'][i]):
                inner=c.parts(trial['inner'][i])
                pieces={k:v*(1.-trial['mix'])+inner[k]*trial['mix']for k,v in pieces.items()}
            for name,v in pieces.items():parts[name]=trial['scale'][i]*v*trial.get('env',1.)
            if not hasattr(c,'radii'):distance_support(c)
            for name,ds in c.radii.items():geo[name]=ds*(1.+.01*trial['p'][i,0])
        for i in range(len(phase_set),len(trial['scale'])):
            parts['参考'+str(i-len(phase_set)+1)]=trial['profiles'][:,i]*trial['scale'][i]
        largest=max(largest,ratio(sum(parts.values())-trial['pred'],trial['pred']))
        profiles.append(parts);shells.append(geo)
    if largest>2.e-5:raise Limit('相间叠加不闭合')
    n=(x<=6.05)
    if n.sum()<20:return [],largest,[]
    prom=.05*np.ptp(y[n])
    peaks,_=find_peaks(y,prominence=prom,height=0.,distance=max(2,int(.9*res/(x[1]-x[0]))))
    records=[]
    def chord(z):
        return z-np.linspace(z[0],z[-1],len(z))
    for ii in peaks:
        r=float(x[ii])
        if r>6.0001:continue
        item=dict(r=r,confirmed=False,pairs=[],why='峰翼不完整',terms=[])
        records.append(item)
        half=max(.21,1.42*res)
        if r-half*1.12<x[0] or r+half*1.12>x[-1]:continue
        tests=[];reasons=[]
        for ix,parts in enumerate(profiles):
            for width in (1.,.88,1.12):
                m=abs(x-r)<=half*width
                yy=chord(y[m]);tot=chord(sum(parts.values())[m])
                if len(yy)<8 or norm(yy)<1.e-8:reasons.append('峰翼采样不足');continue
                mid=np.flatnonzero(m);center=int(ii-mid[0])
                terms={name:chord(v[m]) for name,v in parts.items()}
                raw={name:max(0.,float(v[center]))for name,v in terms.items()}
                denom=max(sum(raw.values()),1.e-12)
                weight={name:v/denom for name,v in raw.items()}
                names=sorted(k for k,v in weight.items() if v>=.12)
                if not ix and width==1.:
                    item.update(pairs=names,terms=[dict(label=name,share=weight[name])for name in sorted(weight,key=weight.get,reverse=True)if weight[name]>=.04])
                if not 1<=len(names)<=4:reasons.append('主贡献不清');continue
                near_limit=max(.095,.85*res) if len(names)==1 else min(.17,1.20*res)
                if any(not any(abs(d-r)<near_limit for d in shells[ix].get(k,[]))for k in names):
                    reasons.append('近邻距离或参考信号有竞争')
                if min(weight[k] for k in names)<.14 or sum(weight[k]for k in names)<.89 or tot[center]<.71*denom:
                    reasons.append('分波不集中或抵消')
                shift=abs(float(x[mid[np.argmax(tot)]])-r)
                shape=ratio(yy-tot,yy)
                omit=ratio(yy-tot+sum(terms[k]for k in names),yy)-shape
                drop=min(ratio(yy-tot+terms[k],yy)-shape for k in names)
                # A broad unresolved envelope can move the summit between
                # its members. In that case require both stronger deletion
                # margins and agreement after a single local amplitude check.
                factor=float(yy@tot)/max(1.e-12,float(tot@tot))
                robust=(len(names)>1 and .72<=factor<=1.36 and shape<=.40 and
                    ratio(yy-factor*tot,yy)<.20 and drop>.12 and omit>.55)
                if shift>max(.045,.40*res) or (shape>.32 and not robust) or omit<.43 or drop<.025:reasons.append('峰形或逐项移除未通过')
                tests.append((names,shape,omit,drop))
        if not tests:continue
        if any(n!=item['pairs'] for n,*_ in tests):reasons.insert(0,'留段或改窗后组员改变')
        if any(c.partial for c in phase_set):reasons.append('部分占位，局部相关未知')
        item.update(confirmed=not reasons,why=reasons[0] if reasons else '各折及三种取窗下支持同一组',
          worst_shape=max(t[1]for t in tests),min_drop=min(t[-1]for t in tests),min_group=min(t[2] for t in tests))
        peak_proof(r,y,x,q,phase_set,fit,profiles,shells,item)
        if not item.get('check',{}).get('passed') and not item['confirmed']:
            isolated_profile(r,y,x,q,item['pairs'],profiles,shells,item)
    return records,largest,[dict(label=k,y=v.tolist()) for k,v in profiles[0].items()]

def unresolved_shells(models,ids,z,ph,x,q,peaks):
    """Hold back exclusive assignments near an unresolved, predictive competitor.
    This veto can never add a phase or an atom pair to the reported identities.
    """
    warnings=[]
    for iv,h,row in models:
        extra=set(iv)-set(ids)
        if len(extra)!=1 or not set(ids)<set(iv):continue
        i=next(iter(extra));column=iv.index(i);c=ph[i]
        if c.meta['origin']!='upload':continue
        delta=z['cv']-h['cv']
        if (delta<.008 or z['train']-h['train']<.01 or min(row.get('gains',[-1]))<-.003
                or row['minimum']<.035 or len(row['sites'][column])<2 or row['cosine']>.89):continue
        warnings.append(c.role)
        if not hasattr(c,'radii'):distance_support(c)
        parameters=h['p'][column]
        terms=c.parts(parameters)
        amp=max(np.max(abs(v)) for v in terms.values())
        for p in peaks:
            r=p['r'];names=set()
            for name,v in terms.items():
                shells=np.r_[c.radii[name],c.mixed[name]]
                if not np.any(abs(shells*(1.+.01*parameters[0])-r)<=np.pi/q):continue
                band=abs(x-r)<np.pi/q
                if band.any() and np.max(v[band])>.04*amp:names.add(name)
            if names:
                p['unresolved']=sorted(set(p.get('unresolved',[]))|names)
                p['confirmed']=False
    return warnings

def evaluate(ph,x,y,w,q,size,calibrated,refs,source_ok,cache=None):
    folds=list(splits(x,q));root=np.sqrt(w);energy=norm(root*y)
    models=[];records=[]
    for n in range(1,len(ph)+1):
        for indices in itertools.combinations(range(len(ph)),n):
            subset=[ph[i] for i in indices]
            key=tuple(subset)
            if cache is not None and key in cache:
                fit=cache[key]
            else:
                fit=fit_model(subset,x,y,w,q,size,refs,folds)
                adapt_width(subset,fit,folds,x,y,w,q,refs)
                damp_check(fit,folds,len(subset),x,y,w,calibrated)
                lock_dominant(subset,fit,models,folds,x,y,w)
                if cache is not None:cache[key]=fit
            full=fit['pred']
            score=fit['cv']
            item=dict(roles=[t.role for t in subset],raw=fit['raw'],rw=fit['train'],cv=score,stages=fit['stages'],
              scales=fit['scale'].tolist(),used=False,damping=fit.get('damping'),unadjusted=fit['no_decay'],raw_cv=fit['raw_cv'])
            models.append((indices,fit,item));records.append(item)
    def metric(v):return v[1]['cv']+.005*len(v[0])
    best=min((v for v in models if len(v[0])==1),key=metric)
    winner=best
    order=sorted(models,key=metric)
    for ids,z,row in order:
        if len(ids)==1:continue
        rivals=[m for m in models if len(m[0])<len(ids)]
        other=min(rivals,key=metric)
        rw0=min(m[1]['train'] for m in rivals)
        cv0=other[1]['cv']
        held=np.array([c['strength'][:len(ids)]for c in [z]+z['held']])
        phi=z['profiles'][:,:len(ids)]*root[:,None]
        unit=phi/np.maximum(np.linalg.norm(phi,axis=0),1.e-12)
        corr=float(np.max(np.abs(unit.T@unit-np.eye(len(ids)))))
        gains=[float((norm(((y-other[1]['oof'])*root)[t])-norm(((y-z['oof'])*root)[t]))/energy) for _,t in folds]
        sites=[]
        for j,i in enumerate(ids):
            component=z['profiles'][:,j]*z['scale'][j]
            res=y-z['pred']+component
            pick=find_peaks(component,prominence=.14*np.ptp(component),distance=max(1,int(2*np.pi/q/(x[1]-x[0]))))[0]
            supported=[]
            for k in pick:
                mask=abs(x-x[k])<np.pi/q
                if component[k]>.08*np.ptp(component) and res[k]>.3*component[k] and norm((res-component)[mask])<.82*norm(res[mask]):
                    supported.append(round(float(x[k]),3))
            sites.append(supported)
        row.update(gains=gains,sites=sites,cosine=corr,minimum=float(held.min()),spread=float(np.ptp(held,axis=0).max()))
        reasons=[]
        if rw0-z['train']<max(.026,.08*rw0) or cv0-z['cv']<max(.021,.075*cv0):reasons.append('优于少相模型的幅度不足')
        if min(gains)<-.025 or sum(v>.004 for v in gains)<2:reasons.append('分段改善不一致')
        if held.min()<.08 or np.ptp(held,axis=0).max()>.25 or corr>.89:reasons.append('共线或分量不稳定')
        if min(map(len,sites))<2:reasons.append('独立峰证据不足')
        if z['train']>.42 or z['cv']>.49:reasons.append('剩余误差较大')
        sep=residual_check(ids,z,ph,other,folds,x,y,w,q)
        if sep:
            row['separation']=sep
            if sep['passes'] and len(ph)==2 and source_ok and corr<.80 and (min(gains)>0 or (min(gains)>-.02 and min(sep['loss'])>.012 and min(sep['by_region'])>.5 and sum(g>.01 for g in gains)>=2)) and min(map(len,sites))>=2:
                row['standard_issues']=reasons
                row['protected_weak']=True
                reasons=[]
        row['issues']=reasons
        if not reasons and metric((ids,z,row))<metric(winner):winner=(ids,z,row)
    ids,z,row=winner
    row['used']=True
    selected=[ph[i]for i in ids]
    rival=any(len(iv)==len(ids) and iv!=ids and h['cv']<=z['cv']+.023 and h['train']<=z['train']+.026 for iv,h,r in models)
    ok=z['train']<=.36 and z['cv']<=.42 and not rival and source_ok and all(t['strength'][:len(ids)].min()>.08 for t in [z]+z['held'])
    if len(ids)==1 and any(t.get('issues') and t['cv']<z['cv']-.03 for t in records):ok=False
    audit,anchors=draw_diagnostic(z,x,y,w,q,ph,ids,models,refs,source_ok)
    if row.get('protected_weak') and not rival and not audit['diffuse']:
        ok=True
    if audit['reference_conflict']:ok=False
    if rival:anchors=[]
    if not ok and len(ids)>=2 and len(anchors)==len(ids) and z['cv']<.46 and z['train']<.40 and not row['issues']:
        ok=True
    decision='supported'if ok and len(ids)>1 else 'single' if ok else 'review'
    out=dict(status=decision,audit=audit,anchors=anchors,possible=row['roles'],selected=row['roles']if ok else [],models=records,
        single=best[1]['train'],single_cv=best[1]['cv'],rw=row['rw'],cv=row['cv'],rival=bool(rival),
        damping=z.get('damping'),parameters=report_params(selected,z,calibrated),peaks=[],replay=None)
    if len(selected)==1 and selected[0].partial and not refs and ok and len(ph)>=2 and z['cv']<=.35 and len(anchors)==1 and not audit['diffuse']:
        d=audit['removal'][0]
        if len(d['sites'])>=5 and d['regions']==3 and d['cell_span']<.5 and d['refit_gain']>.15:
            out['occupancy_test']=occupancy_test(selected[0],z,x,y,w,folds,q)
    if z.get('locked'):out['locked']=z['locked']
    if 'local_width' in z:out['local_width']=z['local_width']
    alt=next((m for m in records if m.get('separation') and (m['used'] or len(ph)==2)),None)
    if alt:
        out['isolation']=dict(alt['separation'],adopted=bool(alt['used']),weak_route=bool(alt.get('protected_weak')))
    if selected:
        out['curves']=np.column_stack([x,y,best[1]['pred'],z['pred'],y-z['pred']]).tolist()
        try:
            out['peaks'],out['replay'],out['partials']=contributions(selected,z,x,y,q,w)

            if out.get('isolation',{}).get('weak_route') and alt['used']:
                protect_weak(out['peaks'],selected,z,x,q,out['isolation'])
            out['weak_rivals']=unresolved_shells(models,ids,z,ph,x,q,out['peaks'])
        except Exception as e:
            out['peak_error']=str(e)[:110]
            out['peaks']=[]
    return out
def run(req,result,record,curve,w,info):
    x,y,f=curve[:,:3].T
    q=result['settings']['qmax']
    allowed=declared(req)
    rejected=req.get('_excluded',[])
    keys=['structure_text','secondary_text','tertiary_text']
    roles=list(req.get('_roles') or 'ABC')
    if result.get('reversed_primary'):
        idx=req.get('_swap',1)
        roles[0],roles[idx]=roles[idx],roles[0]
    sources=[(r,req[k],'upload')for k,r in zip(keys,roles)if req.get(k)]
    auto=False
    multi=info.get('multi',{})
    measured=any(req.get(key)for key in ('substrate_text','amorphous_text'))
    # Run a constrained single-phase baseline before any retrieval.
    out=info['joint']=dict(version=3,status='limited',selected=[],allowed=allowed,rejected=rejected,peaks=[],models=[],parameters=[],reason='实验定义、Qmax 或区间不足')
    if not info['identified'] or not record.get('qmax') or record.get('window') not in ('none',None) or record.get('bandwidth') or x[-1]>25 or not 6<=np.ptp(x) or len(x)>5000:return
    start=time.monotonic()
    try:
        damp=float(record.get('qdamp') if record.get('qdamp') is not None else req['config'].get('qdamp') or 0.)
        broad=float(record.get('qbroad') if record.get('qbroad') is not None else req['config'].get('qbroad') or 0.)
        calibrated=record.get('qdamp') is not None and bool(info.get('verified'))
        size=bool(np.ptp(x)>=12 or (calibrated and np.ptp(x)>=8))
        out.update(qdamp=damp,qbroad=broad,size_enabled=size,calibrated=calibrated,auto=auto,window=record.get('window'))
        phases=[];invalid=[]
        for role,txt,origin in sources:
            try:phases.append(Crystal(role,txt,x,q,damp,broad,start+82,origin))
            except Limit as ex:
                if len(sources)<2 or str(ex)!='近邻距离或占位异常':raise
                invalid.append(role)
        out['unusable']=invalid
        if not phases:raise Limit('全部候选的近邻距离或占位异常')
        out['candidates']=[t.meta for t in phases]
        known=all(t.meta['origin']=='upload' or (allowed and set(t.elements)<=set(allowed)) for t in phases)
        refs=[]
        for key in ['substrate_text','amorphous_text']:
            if key in req:
                mat=read_observation(req[key],max_rows=100000)[0]
                refs.append(np.interp(x,mat[:,0],mat[:,1]))
        cache={}
        z=evaluate(phases,x,y,w,q,size,calibrated,refs,bool(known),cache)
        if not rejected and not invalid and len(phases)<3:
            from .discovery import discover
            try:
                found=discover(phases,z,cache,evaluate,x,y,w,q,size,calibrated,refs,allowed)
                if found:
                    z,phases=found
                    out['auto']=True
                    out['candidates']=[c.meta for c in phases]
            except Exception as exc:
                import traceback
                traceback.print_exc()
                z['discovery']=dict(state='error',why='检索未完成，保留上传模型',error=type(exc).__name__+' '+str(exc)[:120],accepted=False,ranked=[],trials=[])
        out.update(z)
        out['provisional']=not calibrated or not info.get('verified')
        out['refs']=[k for k in ['substrate_text','amorphous_text'] if k in req]
        out['unmodelled']=sorted(set(allowed)-set().union(*(set(t.elements) for t in phases if t.role in out['possible'])))
        out['supplements']=[t.meta for t in phases if t.meta['origin']!='upload']
        partial=any(t.partial for t in phases if t.role in out['possible'])
        blocked=False
        if out['audit']['reference_conflict']:
            blocked=True;out['reason']='实测参考与结构信号过于相似，无法判别来源'
        elif any(t['kind']=='layer' for t in multi.get('components',[])) and multi.get('trial',1)<=out['rw']+.03:
            blocked=True;out['reason']='层状碳模型也能解释信号'
        elif not known:
            blocked=True;out['reason']='缺少元素证据，自动库匹配仅作模板'
        elif out['rival']:
            blocked=True;out['reason']='多个结构的预测接近'
        elif out['audit']['diffuse'] and not measured:
            out.update(selected=[],status='review',reason='宽残差来源未明，请补充同条件参考谱')
        elif partial and (out.get('occupancy_test')or{}).get('stable') and out['selected'] and not out['unmodelled'] and not out['supplements'] and not invalid:
            out['reason']='移除及减半部分占位后仍支持该物相，仅识别晶相，不判定精确占位'
        elif partial:
            out.update(selected=[],status='review',reason='部分占位，限于有证据的平均骨架')
        elif out.get('discovery',{}).get('accepted'):
            out['reason']='残差检索补充 '+out['supplements'][0]['origin']+'，联合精修与逐相移除通过，仅支持给定候选内的结构族'
        elif any(t['role'] in out['possible']for t in out['supplements']):
            out.update(selected=[],status='review',reason='增加库内模板后复算，新增相或基底仍需核对')
        elif out['unmodelled'] and len(out['selected'])==1 and any(t.role in out['selected'] and len(t.elements)==1 for t in phases):
            out.update(selected=[],status='review',reason='仍有未解释元素，请排查强基底或缺少的物相')
        elif out.get('isolation',{}).get('weak_route') and out['selected']:out['reason']='扣除强分量后，弱相信号通过分段、错位对照与独立峰检验'
        elif out['status']=='supported':out['reason']='通过少相模型比较、逐相移除及分段预测'
        elif out['status']=='single':out['reason']='当前候选中仅一个结构获得支持'
        else:out['reason']='完整组合证据不足'
        if not blocked and (out.get('weak_rivals') or invalid):
            note=('候选 '+'、'.join(invalid)+' 近邻或占位异常，保留可用骨架，暂停确认局部峰' if invalid else
                  '候选 '+'、'.join(out['weak_rivals'])+' 留段改善但不足以确相，共享距离待核')
            out.update(selected=[],status='review',reason=note+'。'+out['reason'] if out['status']=='review' else note)
        if blocked:out.update(selected=[],anchors=[],status='review')
        c1=[t.meta for t in phases if t.meta.get('c1_cell')]
        if c1:
            label='、'.join(t['role']for t in c1)+' 为 C 心三斜设置，已核验平移及整胞计数'
            if any(t['explicit_iso']for t in c1):
                label+='。位移张量非正定，使用文件中的等效各向同性位移，暂停自动确峰'
            out.update(selected=[],status='review',reason=label+'。'+out['reason'] if out['status']=='review' else label)
        if out.get('discovery',{}).get('accepted') and not out['selected']:
            out['discovery'].update(accepted=False,state='review',why=out['reason'])
        if out.get('supplements') and not out.get('discovery',{}).get('accepted'):
            # A provisional template cannot certify itself via the backbone fallback.
            added={m['role'] for m in out['supplements']}
            out['anchors']=[r for r in out['anchors'] if r not in added]
            explained=set().union(*(set(t.elements) for t in phases if t.role in out['anchors']))
            out['unmodelled']=sorted(set(allowed)-explained)
        out['supported_slots']=out['selected'] or out['anchors']
        if not out['selected'] and out['anchors']:
            out['status']='partial'
            out['reason']='支持 '+' + '.join(out['anchors'])+' 的骨架。'+out['reason']
        screening=out.get('discovery') or {}
        for p in out['peaks']:
            if not screening.get('accepted'):
                other={name for test in screening.get('overlap_checks',[])
                       if abs(test['r']-p['r'])<1.e-6 for name in test['names']}
                if other:
                    p['unresolved']=sorted(set(p.get('unresolved',[]))|other)
                if screening.get('overlap_limited'):
                    p.update(confirmed=False,why='竞争结构局部复核未完成')
                    continue
            test=p.get('check',{})
            allowed_peak=bool(p['pairs'] and all(k.split(' · ')[0]in out['supported_slots']for k in p['pairs']))
            if c1:
                p.update(confirmed=False,why='非标准晶胞，需复核位移模型')
                continue
            if invalid or p.get('unresolved'):
                p.update(confirmed=False,why='候选不完整，需补结构' if invalid else '也可能有 '+'、'.join(p['unresolved'])+' 贡献')
                continue
            if blocked or not allowed_peak:
                p.update(confirmed=False,why='物相或贡献来源待核')
                continue
            if not out['selected'] or partial:
                p['confirmed']=False
                if not test.get('passed'):
                    p['why']='局部证据不足'
                    continue
            if test.get('passed') and not p['confirmed']:
                p.update(confirmed=True,why=('孤立满占位距离，仅确认身份' if p.get('isolated') else '两翼互验及逐项移除通过'))
            if p['confirmed'] and p.get('registration',{}).get('passed'):p['why']='孤立壳层两侧交叉定位通过，仅确认原子对'
            if p['confirmed']:p['scope']='candidate' if out['selected'] else 'backbone'
    except Limit as ex:out.update(status='limited',selected=[],peaks=[],reason=str(ex))
    except Exception as ex:
        import traceback
        traceback.print_exc()
        out.update(status='error',selected=[],peaks=[],reason='复算未完成，保留原模型',diagnostic=type(ex).__name__+': '+str(ex)[:180])
