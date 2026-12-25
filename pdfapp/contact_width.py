"""Conditional MSRD models on a periodic, explicitly occupied X-ray CIF.

The reference must regenerate every PDFfit2 partial at the fitted grid.
Unwrap finite components before distinguishing two images of the same molecule.
No peak picking, shifts, site substitution, hydration counts or water fitting.
"""
from itertools import product
import numpy as np
from scipy.spatial import cKDTree
from scipy.fft import rfft,irfft
from .site_motion import require, RADII

def components(labels,xyz,cell,i,j,d,image):
    names=np.asarray(labels)
    radii=np.asarray([RADII.get(a,0) for a in names])
    # Covalent fragments only. Do not join metal contacts or H-bonds.
    edge=(radii[i]>0)&(radii[j]>0)&(d<=1.16*(radii[i]+radii[j]))
    edge&=(np.isin(names[i],['C','N','B','P','S','Si','H'])|np.isin(names[j],['C','N','B','P','S','Si','H']))
    graph=[[] for _ in labels]
    for t in np.flatnonzero(edge):
        graph[i[t]].append((j[t],image[t]))
    n=len(labels)
    offsets=np.zeros((n,3),int)
    group=np.full(n,-1)
    water=np.zeros(n,bool)
    organic=np.zeros(n,bool)
    seen=set()
    nm=nw=extended=ambig=0
    for h in range(n):
        if h in seen:continue
        stack=[h];seen.add(h);cycle=False
        for a in stack:
            group[a]=h
            for b,delta in graph[a]:
                new=offsets[a]+delta
                if b in seen:
                    cycle|=not np.array_equal(offsets[b],new)
                else:
                    offsets[b]=new;seen.add(b);stack.append(b)
        if cycle:
            extended+=1
            continue
        if any(names[u]=='H' and len(graph[u])!=1 for u in stack):
            ambig+=1
            continue
        comp=names[stack]
        if sorted(comp)==['H','H','O']:
            pts=(xyz[stack]+offsets[stack])@cell
            v=pts[comp=='H']-pts[comp=='O']
            l=np.linalg.norm(v,axis=1)
            angle=np.degrees(np.arccos(np.clip(v[0]@v[1]/np.prod(l),-1,1)))
            if min(l)>=.69 and max(l)<=1.16 and 84<=angle<=125:
                water[stack]=True;nw+=1
            else:ambig+=1
        elif 'C' in comp and sum(comp!='H')>=2:
            organic[stack]=True;nm+=1
    internal=(group[i]==group[j])&(offsets[j]-offsets[i]==image).all(axis=1)
    # A water internal distance is kept fixed even if the external width varies.
    masks={'intra':internal&organic[i],'aqua':(~internal)&(water[i]|water[j]),
           'fixed':internal&water[i]}
    masks['other']=~(masks['intra']|masks['aqua']|masks['fixed'])
    return masks,dict(fragments=nm,water=nw,periodic=extended,ambiguous=ambig)

def profiles(replay,result,curve,view,parts,note,forward=None):
    engine,cell,xyz,labels,pairs=replay
    n=len(xyz)
    cfg=result['settings'];s=result['summary']
    dr=cfg['rstep'];q=cfg['qmax']
    first=(cfg.get('model_grid')or [dr if cfg['removed_origin_point'] else view['coverage'][0]])[0]
    start=max(first,cfg['effective_rmin']-12*np.pi/q)
    end=cfg['rmax']+12*np.pi/q
    x=first+dr*np.arange(round((start-first)/dr),round((end-first)/dr)+1)
    sl=np.rint((curve[:,0]-x[0])/dr).astype(int)
    require(len(x)<=12500 and x[0]>0 and np.min(sl)>=0 and np.max(sl)<len(x) and
            np.allclose(x[sl],curve[:,0],atol=1e-6,rtol=0),'网格无法对齐')
    require(all(engine.getvar(engine.occ(a+1))==1 for a in range(n)),'占位无序需提供显式构型')
    inv=np.linalg.norm(np.linalg.inv(cell),axis=0)
    radius=end+1.
    span=np.ceil(radius*inv).astype(int)
    require(n*np.prod(2*span+1)<300000 and n*n*4.19*radius**3/abs(np.linalg.det(cell))<350000,'近邻表过大')
    shifts=np.array(list(product(*(range(-s,s+1)for s in span))))
    pos=xyz@cell; cloud=(xyz[None,:,:]+shifts[:,None,:]).reshape(-1,3)@cell
    near=cKDTree(pos).sparse_distance_matrix(cKDTree(cloud),radius,output_type='coo_matrix')
    ok=near.data>.1
    d=near.data[ok];i=near.row[ok];idx=near.col[ok];j=idx%n
    require(len(i)<=380000 and min(d)>.4,'近邻数或最小间距越界')
    masks,info=components(labels,xyz,cell,i,j,d,shifts[idx//n])
    note['topology']=info
    tensors=[]
    for a in range(1,n+1):
        p,b,c,h,k,l=[engine.getvar(v(a)) for v in (engine.u11,engine.u22,engine.u33,engine.u12,engine.u13,engine.u23)]
        tensors.append([[p,h,k],[h,b,l],[k,l,c]])
    U=np.asarray(tensors)
    uv=((cloud[idx]-pos[i])/d[:,None])@cell.T*inv
    msd=np.einsum('ij,ijk,ik->i',uv,U[i]+U[j],uv)
    bare=np.sqrt(msd)
    factor=1-engine.getvar(engine.delta1)/d-s['delta2']/d**2+(s['qbroad']*d)**2
    require(min(factor)>0 and min(msd)>0,'位移或相关展宽非正')
    mult=np.where(d<s.get('rcut',0.),s.get('sratio',1.),1.)
    sigma=bare*np.sqrt(factor)*mult
    Z=np.array([engine.get_scat('X',a) for a in labels])
    zmean=np.mean(Z)
    types=list(dict.fromkeys(labels))
    ranks=np.array([types.index(t)for t in labels])
    tab=np.zeros((len(types),len(types)),int)
    weights=[];rates=[]
    for t,(a,b) in enumerate(pairs):
        l=types.index(a);r=types.index(b)
        tab[l,r]=tab[r,l]=t
        weights.append(engine.get_scat('X',a)*engine.get_scat('X',b)/zmean**2)
        rates.append((1 if a==b else 2)*labels.count(a)*labels.count(b)/n**2)
    pair=tab[ranks[i],ranks[j]]
    npair=len(pairs)
    # Collapse only equal distances, tensor projections, type and topology.
    codes=sum(k*m for k,m in enumerate(masks.values()))
    # Distinguish the projections from missing sites before aggregating
    # distances. Equal total width need not mean equal sensitivity to U.
    missing=forward.get('unknown') if forward else None
    cols=[codes,pair,d,sigma,bare]
    if missing is not None:
        projected=np.einsum('ij,ijk,ik->i',uv,U[i],uv)
        cols.extend([np.where(missing[i],projected,0.),np.where(missing[j],msd-projected,0.),ranks[i],ranks[j]])
    data,count=np.unique(np.column_stack(cols).round(9),axis=0,return_counts=True)
    require(len(data)<65000,'不等价近邻数过多')
    g,t,r,w0,unc=data.T[:5]
    length=1<<(2*len(x)-1).bit_length()
    band=np.arange(length//2+1)*2*np.pi/((length-1)*dr)<q
    damp=s['scale']*np.exp(-.5*(s['qdamp']*x)**2)*np.array(weights)[:,None]
    def filt(amp):
        return irfft(rfft(damp*amp,n=length)*band,n=length)[:,sl]
    def shape(mask,width):
        ids=np.flatnonzero(mask)
        y=np.zeros(npair*len(x))
        # Same +/- 5 sigma and endpoint rounding as PDFfit2.
        for off in range(0,len(ids),1800):
            z=ids[off:off+1800]
            sig=width[z]
            lo=np.maximum(0,np.rint((r[z]-5*sig-x[0])/dr).astype(int))
            hi=np.minimum(len(x),np.rint((r[z]+5*sig-x[0])/dr).astype(int)+1)
            sizes=np.maximum(0,hi-lo)
            require(sizes.sum()<3000000,'卷积预算不足')
            index=np.repeat(z,sizes)
            m=np.arange(len(index))+np.repeat(lo-np.cumsum(sizes)+sizes,sizes)
            v=width[index]
            values=count[index]*np.exp(-.5*((x[m]-r[index])/v)**2)/(v*np.sqrt(2*np.pi))
            y+=np.bincount(t[index].astype(int)*len(x)+m,values,minlength=len(y))
        return y.reshape(npair,-1)/(n*x)
    all0=shape(g>=0,w0)
    base=filt(all0-4*np.pi*x*n/abs(np.linalg.det(cell))*np.asarray(rates)[:,None])
    reference=np.array([p['y']for p in parts])
    err=np.linalg.norm(base-reference,axis=1)/np.maximum(np.linalg.norm(reference,axis=1),1.e-9)
    note['replay_error']=float(err.max())
    require(np.isfinite(err).all() and err.max()<1.e-5,'与原分波不一致，保留原解')
    if forward is not None:
        # Project the same pair amplitudes onto alternative recorded Q ranges
        # and instrument widths, before the common finite bandwidth filter.
        density=4*np.pi*x*n/abs(np.linalg.det(cell))*np.asarray(rates)[:,None]
        qgrid=np.arange(length//2+1)*2*np.pi/((length-1)*dr)
        stack={}
        def simulate(qhi,lorch,qd,qb,uscale=1.,element=None):
            key=(qb,uscale,element)
            if key not in stack:
                sig=np.sqrt(np.maximum(0,w0**2+(qb**2-s["qbroad"]**2)*unc**2*r**2*np.where(r<s.get("rcut",0.),s.get("sratio",1.),1.)**2))
                require(sig.min()>0,'非物理峰宽')
                if uscale!=1.:
                    require(missing is not None,'缺位移位点未定位')
                    left,right,ia,ib=data.T[5:]
                    if element is None: affected=left+right
                    else: affected=left*(ia==types.index(element))+right*(ib==types.index(element))
                    ratio=affected/unc**2
                    require(min(ratio)>-.0001 and max(ratio)<1.0001,'位移分解不稳定')
                    sig*=np.sqrt(1.+(uscale-1.)*np.clip(ratio,0.,1.))
                if len(stack)>12:stack.clear()
                stack[key]=(shape(g>=0,sig) if qb!=s['qbroad'] or uscale!=1. else all0)-density
            amp=s["scale"]*np.exp(-.5*(qd*x)**2)*np.array(weights)[:,None]
            transfer=(qgrid<qhi)*np.sinc(qgrid*lorch/qhi)
            return irfft(rfft(amp*stack[key],n=length)*transfer,n=length)[:,sl]
        forward['simulate']=simulate
        return
    names=list(masks)
    eligible=g!=names.index('fixed')
    # Leave long range unchanged, taper MSRD changes from 7 to 9 A.
    taper=.5+.5*np.cos(np.pi*np.clip((r-7.)/2.,0.,1.))
    cache={}
    def delta(group,value):
        if (group,value) not in cache:
            mask=(eligible if group in ('extra','common') else g==names.index(group))&(r<9)
            if group=='extra':
                variance=w0**2+value**2*(1-np.exp(-(r/2.5)**2))
            elif group=='intra':
                variance=(unc*value)**2+(unc*s['qbroad']*r)**2
            else:
                # Preserve the known instrument variance.
                variance=w0**2+(value**2-1)*np.maximum(0,w0**2-(unc*s['qbroad']*r)**2)
            sig=np.sqrt(w0**2+taper*(variance-w0**2))
            require(np.isfinite(sig).all() and min(sig[mask],default=1.)>=.5*dr,'分辨率不足')
            cache[group,value]=filt(shape(mask,sig)-shape(mask,w0))
        return cache[group,value]
    require(len(parts)*len(sl)*(46 if info['water'] and info['fragments'] else 26)<2600000,'候选矩阵过大')
    yield {},reference
    # A single shared factor competes with class-specific factors.
    for common in (.72,.84,1.18,1.42):
        yield dict(common=common),reference+delta('common',common)
    for extra in (.045,.085,.13,.18):
        yield dict(extra=extra),reference+delta('extra',extra)
    wm=[1.,.82,1.22,1.52] if info['water'] else [1.]
    intra=[None,.34,.5,.68,.84] if info['fragments'] else [None]
    external=[1.,.84,1.2,1.45] if info['fragments'] or info['water'] else [1.]
    for m,h,e in product(intra,wm,external):
        opts={}
        if m:opts.update(intra=m)
        if h!=1.:opts.update(aqua=h)
        if e!=1.:opts.update(other=e)
        if not opts or len(opts)>2:continue
        yield opts,reference+sum(delta(k,u) for k,u in opts.items())
