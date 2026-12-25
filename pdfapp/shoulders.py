"""Supplemental G(r) observations. Never rewrite or shift the measured peak list."""
import math
import numpy as np
from scipy.ndimage import gaussian_filter1d
from . import finite_peaks
from scipy.optimize import least_squares
from scipy.signal import find_peaks

FWHM=math.sqrt(8*math.log(2))
MAX_TRIALS=12


def _gauss(x,c,s):
    return np.exp(-.5*((x-c)/s)**2)


def _two(z,t,sep,wmin,wmax):
    # Work in resolution units. Disjoint centre bounds keep left/right identities.
    half=min(.90,.42*sep)
    def error(p):
        b,m,a,u,v,d,r,s=p
        return b+m*z+a*_gauss(z,u,v)+d*_gauss(z,r,s)-t
    def jac(p):
        b,m,a,u,v,d,r,s=p
        g,h=_gauss(z,u,v),_gauss(z,r,s)
        l=a*g*(z-u)/(v*v)
        q=d*h*(z-r)/(s*s)
        return np.stack((np.ones_like(z),z,g,l,l*(z-u)/v,h,q,q*(z-r)/s),axis=1)
    return least_squares(error,[.0,0,max(.15,np.interp(0,z,t)),0,.66,
                                max(.15,np.interp(sep,z,t)),sep,.66],jac=jac,
                 bounds=([-1.,-.55,.01,-half,wmin,.01,sep-half,wmin],
                         [1.,.55,2.8,half,wmax,2.8,sep+half,wmax]),max_nfev=48)


def _single(z,t,sep):
    # Permit unequal widths to avoid mistaking a skew single peak for two peaks.
    def err(p):
        b,m,a,c,s,q=p
        return b+m*z+a*_gauss(z,c,np.where(z<c,s,q))-t
    peak=z[t.argmax()]
    sol=least_squares(err,[0.,0.,1.,peak,.8,.8],
            bounds=([-1.,-.55,.01,z.min(),.30,.30],[1.,.55,3.,z.max(),4.,4.]),max_nfev=60)
    return np.linalg.norm(sol.fun) if sol.success else 0.


def _test(x,y,seeds,res,noise,common=None):
    first,second=seeds
    sep=(second-first)/res
    fits=[]
    for radius in (1.85,1.60,2.10):
        if common is not None:
            extra=(radius-1.85)*res
            chosen=(x>=common[0]-extra-1.e-8)&(x<=common[1]+extra+1.e-8)
        else:chosen=(x>=first-radius*res)&(x<=second+radius*res)
        u=x[chosen];v=y[chosen]
        if len(u)<19 or first-u[0]<.98*res or u[-1]-second<.98*res:
            return None,'边界截断'
        # Bound cost for very fine meshes, always sample the native coordinates.
        stride=max(1,len(u)//160)
        u=u[::stride];v=v[::stride]
        z=(u-first)/res;scale=np.ptp(v)
        if scale<=max(10*noise,1.e-80):return None,'局部对比不足'
        t=(v-v.min())/scale
        fit=_two(z,t,sep,.34,1.55)
        if not fit.success or any(fit.active_mask):return None,'参数触界或未收敛'
        b,m,a,c,s,d,e,w=fit.x
        if e-c<max(1.12,1.62*max(s,w)) or max(s,w)>2.05*min(s,w):
            return None,'两分量不能分辨'
        if min(a,d)<max(.105*max(a,d),7*noise/scale):
            return None,'弱分量过小'
        rms=float(np.sqrt(np.mean(fit.fun**2)))
        if rms>.058 or min(a,d)<4.5*rms:return None,'局部残差偏大'
        cond=np.linalg.cond(fit.jac)
        if not np.isfinite(cond) or cond>750:return None,'参数强相关'
        if not fits:
            base=_single(z,t,sep)
            if base<=0:return None,'单峰对照未收敛'
            ratio=float(np.linalg.norm(fit.fun)/base)
            if ratio>.50:return None,'不优于非对称单峰'
            summary=dict(interval=[float(u[0]),float(u[-1])],origin=float(first),
                   intercept=float(v.min()+scale*b),slope=float(m*scale/res),
                   heights=[float(a*scale),float(d*scale)],sigma=[float(s*res),float(w*res)],
                   rms=float(rms*scale),relative_rms=ratio,condition=float(cond))
        fits.append([float(first+c*res),float(first+e*res)])
    centers=np.asarray(fits)
    drift=np.ptp(centers,axis=0)
    if max(drift)>.16*res:return None,'窗口敏感'
    summary.update(centers=fits[0],variants=fits,spread=drift.tolist())
    return summary,None


def _near(v,rows,gate):
    return any(p['r'] is not None and abs(p['r']-v)<gate for p in rows)


def scan(sample,noise=0.):
    """Curvature at two scales seeds local fits. No use of material identifiers."""
    ans=dict(finite=[],fits=[],weak=[],discard={},examined=0,truncated=False)
    c=sample['conditions'];q=c['qmax']
    if c['probe']!='xray' or c['quantity']!='G' or not q or not 5<=q<=60 or not c['distance_unit']:
        ans['skip']='需确认 X 射线、G(r)、距离单位和有效 Qmax。'
        return ans
    res=math.pi/q;step=sample['step'];rows=sample['peaks']
    if step>.30*res or not rows:
        ans['skip']='采样或可辨主峰不足。'
        return ans
    x,y=np.asarray(sample['profile']).T
    d=np.diff(y,2)
    noise=max(noise,float(1.4826*np.median(abs(d-np.median(d)))/math.sqrt(6)))
    strength=np.quantile(y,.995)-np.quantile(y,.05)
    if not strength>1.e-80:return ans
    ans["finite"]=finite_peaks.find(sample,noise)
    def curv(factor):
        sd=max(1.15,factor*res/step)
        dy=-gaussian_filter1d(y,sd,order=2)*sd**2
        j=find_peaks(dy,prominence=max(.0018*strength,noise*.75),distance=max(1,.76*res/step))[0]
        return [(int(k),float(dy[k])) for k in j if dy[k]>.002*strength and y[k]>max(.008*strength,2*noise)]
    candidates=curv(.30);coarse=curv(.43)
    coarse=np.asarray([x[k] for k,_ in coarse])
    stable=[(k,w) for k,w in candidates if np.any(abs(coarse-x[k])<=max(.26*res,2*step))]
    pairs=[]
    for (i,wi),(j,wj) in zip(stable,stable[1:]):
        gap=x[j]-x[i]
        if gap<1.12*res or gap>min(.62,3.85*res):continue
        if min(wi,wj)<.068*max(wi,wj):continue
        detected=[_near(v,rows,.55*res) for v in (x[i],x[j])]
        if not any(detected):continue
        if min(y[i],y[j])<max(.055*max(y[i],y[j]),3*noise):continue
        if y[i:j].min() < -.045*strength:continue
        if all(detected) and y[i:j].min()<.20*min(y[i],y[j]):continue
        pairs.append((min(wi,wj),i,j))
    ans['truncated']=len(pairs)>MAX_TRIALS
    used=set()
    for _,i,j in sorted(pairs,reverse=True)[:MAX_TRIALS]:
        if {i,j}&used:continue
        ans['examined']+=1
        try:fit,why=_test(x,y,(x[i],x[j]),res,noise)
        except (ValueError,ArithmeticError,np.linalg.LinAlgError):
            fit,why=None,'数值异常'
        if fit:
            # Keep independently observed flanking troughs for common-window comparison.
            side=gaussian_filter1d(y,max(.65,.12*res/step))
            minima=x[find_peaks(-side)[0]]
            l=minima[(minima<x[i]-1.26*res)&(minima>x[i]-2.15*res)]
            h=minima[(minima>x[j]+1.26*res)&(minima<x[j]+2.15*res)]
            fit.update(seeds=[float(x[i]),float(x[j])],noise=noise,
                       valleys=[float(l[-1]) if len(l) else float(x[i]-1.85*res),
                               float(h[0]) if len(h) else float(x[j]+1.85*res)])
            used.update([i,j]);ans['fits'].append(fit)
        else:
            ans['discard'][why]=ans['discard'].get(why,0)+1
    # A small, well-isolated maximum below the global prominence cut is a
    # separate observation, never a fallback fit at a requested model distance.
    smooth=gaussian_filter1d(y,max(.7,.14*res/step))
    other=gaussian_filter1d(y,max(1.,.30*res/step))
    alt=find_peaks(other)[0]
    ix,props=find_peaks(smooth,prominence=max(7*noise,.026*strength),height=max(4*noise,.016*strength),
                        width=max(3.,.94*res/step))
    for i,prom,width in zip(ix,props['prominences'],props['widths']):
        if width*step>2.8*res or _near(x[i],rows,3*res):continue
        if any(abs(x[i]-v)<1.2*res for f in ans['fits'] for v in f['centers']):continue
        if any(p['span'][0]-.5*res<=x[i]<=p['span'][1]+.5*res for p in rows):continue
        matches=alt[abs(x[alt]-x[i])<.23*res]
        if len(matches)!=1:continue
        # Reject a regular, decaying train of sidelobes around a much taller peak.
        if any(p['r'] and 3*res<abs(p['r']-x[i])<6*res and p['height']>6*y[i] for p in rows):continue
        a,b,c=smooth[i-1:i+2]
        pos=float(x[i]+.5*step*(a-c)/(a-2*b+c)) if b>max(a,c) else float(x[i])
        ans['weak'].append(dict(r=pos,drift=float(abs(x[matches[0]]-pos)),width=float(width*step),prominence=float(prom)))
    return ans


def relate(a,b,pair,repeat):
    items=[]; reasons=[]
    ca,cb=a['conditions'],b['conditions'];aa=a['secondary'];bb=b['secondary']
    if not pair['events'] or aa.get('skip') or bb.get('skip'):
        reasons=[s['skip'] for s in (aa,bb) if s.get('skip')] or ['缺少可比的主峰。']
    elif pair['duplicate'] or pair['scale_factor'] is not None:
        reasons=['重复或倍率异常，跳过弱峰追踪。']
    elif any(ca[k]!=cb[k] for k in ('qmin','qmax','window','soper_lorch_width','normalization','qdamp','qbroad')):
        reasons=['归约或仪器条件不一致，跳过弱峰追踪。']
    if reasons:return dict(rows=[],notes=list(dict.fromkeys(reasons)))
    res=math.pi/ca['qmax'];step=pair['step']
    gate=max(.85*res,3*step)
    lower,upper=pair['limits']
    old=[e for e in pair['events'] if e['kind']=='match']
    def add(kind,x,y,values,bound,meta):
        if min(x,y)<lower or max(x,y)>upper:return
        if any(abs(e['r0'][0]-x)<.58*res and abs(e['r1'][0]-y)<.58*res for e in old):return
        if any(abs(v['r0']-x)<.60*res or abs(v['r1']-y)<.60*res for v in items):return
        # All variants must agree on the sign. The interval is a sensitivity
        # diagnostic and has no confidence-level interpretation.
        z=y-x;lim=max(.01,1.5*step,.12*res,repeat,bound)
        trend='right' if z>lim and min(values)>0 else 'left' if z< -lim and max(values)<0 else 'stable'
        items.append(dict(kind=kind,r0=x,r1=y,delta=z,threshold=lim,trend=trend,
                          span=[min(values),max(values)],**meta))
    def connect(k,compatible):
        for i,x in enumerate(aa[k]):
            js=[j for j,y in enumerate(bb[k]) if compatible(x,y)]
            if len(js)!=1:continue
            j=js[0];y=bb[k][j]
            if sum(compatible(u,y) for u in aa[k])==1:yield i,j,x,y
    def similar(x,y):
        return all(abs(u-v)<gate for u,v in zip(x['centers'],y['centers'])) and all(
                  .55<w/z<1.82 for w,z in zip(x['sigma'],y['sigma']))
    def like_minor(u,v):
        return (u['side']==v['side'] and abs(u['centers'][0]-v['centers'][0])<.55*res
                and abs(u['centers'][1]-v['centers'][1])<gate
                and .6<u['sigma'][1]/v['sigma'][1]<1.65)
    for i,j,x,y in connect('finite',like_minor):
        values=[q[1]-z[1] for q,z in zip(y['variants'],x['variants'])]
        add('finite',x['centers'][1],y['centers'][1],values,2*max(abs(t-values[0]) for t in values),
            dict(i=i,j=j,component=1,reference_fit=x,target_fit=y))
    for i,j,x,y in connect('fits',similar):
        low=max(x['valleys'][0],y['valleys'][0],lower)
        high=min(x['valleys'][1],y['valleys'][1],upper)
        refx,refy=np.asarray(a['profile']).T
        tarx,tary=np.asarray(b['profile']).T
        try:
            left,_=_test(refx,refy,x['seeds'],res,x['noise'],(low,high))
            right,_=_test(tarx,tary,y['seeds'],res,y['noise'],(low,high))
        except (ValueError,ArithmeticError,np.linalg.LinAlgError):
            continue
        if not left or not right or not similar(left,right):continue
        x,y=left,right
        for k in (0,1):
            values=[q[k]-z[k] for q,z in zip(y['variants'],x['variants'])]
            add('shoulder',x['centers'][k],y['centers'][k],values,2*max(abs(t-values[0]) for t in values),
                dict(i=i,j=j,component=k,reference_fit=x,target_fit=y))
    for i,j,x,y in connect('weak',lambda u,v: abs(u['r']-v['r'])<gate and .6<u['width']/v['width']<1.67):
        dr=y['r']-x['r'];sens=x['drift']+y['drift']
        add('weak',x['r'],y['r'],[dr-sens,dr+sens],2*sens,dict(i=i,j=j))
    items.sort(key=lambda row:row['r0'])
    if aa['truncated'] or bb['truncated']:reasons.append('仅复核曲率最强的 12 组。')
    if any(ca[k] is None for k in ('window','qmin')):reasons.append('变换条件未完整记录，分峰仅供探索。')
    if not items:reasons.append('未找到两端都稳定的补充对应。')
    return dict(rows=items,notes=reasons)
