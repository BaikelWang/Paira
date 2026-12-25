"""Descriptive X-ray G(r) peaks, independent of database choice and fit parameters."""
import math
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.signal import find_peaks
from .common import InputError, number

FWHM = math.sqrt(8 * math.log(2))
AREA = math.sqrt(2 * math.pi)


def _vertex(x, y, j):
    a, b, c = y[j-1:j+2]
    offset = .5*(a-c)/(a-2*b+c) if b > a and b >= c else 0.
    return float(x[j] + offset*(x[j+1]-x[j])), float(b-.25*(a-c)*offset)


def _fit(x, y, j, width, left, right, step, noise, resolution):
    """Fit only a prominent isolated maximum. Report apparent, not deconvolved, width."""
    radius = min(.95, max(1.28*width, 6*step))
    lo, hi = max(left, x[j]-radius), min(right, x[j]+radius)
    sl = slice(np.searchsorted(x,lo), np.searchsorted(x,hi,'right'))
    xx = x[sl]-x[j]
    yy = y[sl]
    if len(xx)<9 or min(-xx[0],xx[-1])<.58*width:
        return None, '峰两侧覆盖不足'
    scale = np.ptp(yy)
    if scale <= 0:
        return None, '局部起伏过小'
    base = yy.min()
    yy = (yy-base)/scale
    def err(p):
        return p[0]+p[1]*xx + p[2]*np.exp(-.5*((xx-p[3])/p[4])**2)-yy
    # Compare a linear background and local peak on precisely the same samples.
    initial = [0., 0., 1., 0., max(.9*step,width/FWHM)]
    sol = least_squares(err, initial, bounds=([-1.5,-5,0,-width*.35,.7*step],
                           [1.5,5,3,width*.35,1.05*width]),max_nfev=36)
    b, m, amp, off, sigma = sol.x
    linear = np.polyval(np.polyfit(xx,yy,1),xx)-yy
    rms = float(np.sqrt(np.mean(sol.fun**2)))
    if not sol.success or any(sol.active_mask) or rms > .085 or (
            np.sum(linear**2) < 4 * np.sum(sol.fun**2)) or amp*scale < 5*noise:
        return None, '单峰与线性基线不足以解释峰形'
    if FWHM*sigma < max(3*step,.80*resolution):
        return None, '接近分辨极限'
    if min(xx[-1]-off,off-xx[0]) < 1.45*sigma:
        return None, '半高附近覆盖不足'
    return dict(fwhm=float(sigma*FWHM), area=float(amp*scale*sigma*AREA),
                center=float(x[j]+off), baseline=float(base+scale*(b+m*off)),
                fit_rms=rms, fit_range=[float(xx[0]+x[j]),float(xx[-1]+x[j])]), ''


def _variants(fq,x,window):
    from .reduction import _finite_sine_transform
    if fq is None or window not in ('none','lorch'):
        return {}
    f = np.asarray(fq,float)
    if f.ndim!=2 or len(f)<15 or f.shape[1]<2 or f[-1,0]<=0 or not np.all(np.diff(f[:,0])>0):
        return {}
    if len(f)*len(x)>28_000_000:
        return {}
    i = np.searchsorted(f[:,0], f[-1,0]*.97, 'right')
    if not 8<=i<len(f):
        return {}
    return {'Qmax 降低约 3%':_finite_sine_transform(f[:i,0],f[:i,-1],x,window),
            '切换 Lorch 窗':_finite_sine_transform(f[:,0],f[:,-1],x,'none' if window=='lorch' else 'lorch')}


def describe(data, qmax=None, window=None, lower=None, upper=None, fq=None, sensitivity=None,
             extra=None, weighted=False, short_review=False):
    arr=np.asarray(data,dtype=float)
    if arr.ndim!=2 or len(arr)<20 or arr.shape[1]<2 or not np.isfinite(arr).all():
        raise InputError('local_shape','峰表需要有效的实测 r 和 G(r)。')
    r,g=arr[:,0],arr[:,1]
    step=float(np.median(np.diff(r)))
    if step<=0 or r[0]<0 or not np.allclose(np.diff(r),step,rtol=.003,atol=2e-6):
        raise InputError('local_mesh','峰表需要递增、等间距的 r 轴。')
    lo=max(r[0],1. if lower is None else lower)
    hi=min(r[-1],max(20.,lo+5) if upper is None else upper)
    mask=(r>=lo-1e-8)&(r<=hi+1e-8)
    if mask.sum()<15 or hi-lo<.12 or mask.sum()>24000:
        raise InputError('local_span','请在实测范围内选择至少 15 点且不超过 24000 点的读峰区间。')
    x,y=r[mask],g[mask]
    if not np.max(np.abs(y)) or np.max(np.abs(y))>1.e60:
        raise InputError('local_signal','该区间缺少有效起伏。')
    qmax=float(qmax) if qmax is not None and 0<float(qmax)<=60 else None
    resolution=math.pi/qmax if qmax else 0.
    blur=float(np.clip((resolution or .07)/step*.14,.52,5.))
    smooth=gaussian_filter1d(y,blur)
    d2=np.diff(y,n=2)
    noise=float(1.4826*np.median(np.abs(d2-np.median(d2)))/math.sqrt(6))
    if weighted:noise=max(noise,float(np.median(arr[mask,-1])))
    # Use an amplitude floor as well as noise. Do not promote each Fourier side lobe.
    strength=float(np.quantile(smooth,.995)-np.quantile(smooth,.05))
    threshold=max(6*noise,.084*strength,.025*np.ptp(smooth),np.finfo(float).tiny)
    idx,info=find_peaks(smooth,prominence=threshold,height=max(2*noise,.02*strength),
                          width=max(1.55,.54*resolution/step),rel_height=.5)
    # When the first strong maximum lies beyond 3 Å, search independently
    # for weak positive features in the preceding short-range region.
    # No predicted coordinates enter this check. Keep the original maxima
    # and require independent smoothing stability, bilateral signal and width.
    extra_weak=set()
    if (short_review and resolution and step<=.25*resolution and lo<=1.5 and hi>=4
            and (not len(idx) or x[idx[0]]>3)):
        sel=(x>=1.15)&(x<=3)
        band=smooth[sel]
        floor=max(8*noise,.10*np.ptp(band),.30*threshold)
        points,props=find_peaks(smooth,prominence=floor,height=max(5*noise,.04*np.ptp(band)),
                                width=max(2,.84*resolution/step),rel_height=.5)
        alt=gaussian_filter1d(y,1.8*blur)
        alt_pos=x[find_peaks(alt,prominence=.75*floor,height=3*noise)[0]]
        rad=int(np.ceil(1.6*resolution/step))
        good=[]
        for u,j in enumerate(points):
            if (x[j]<1.2 or x[j]>2.8 or j<rad or j+rad>=len(x) or y[j]<=0 or
                not np.any(abs(alt_pos-x[j])<.20*resolution) or
                np.any(abs(x[idx]-x[j])<2*resolution)):
                continue
            depth=smooth[j]-max(min(smooth[j-rad:j]),min(smooth[j+1:j+rad+1]))
            if depth>=floor:
                good.append(u)
        if good:
            good=sorted(good,key=lambda u:-props["prominences"][u])[:2]
            extra_weak=set(points[good].tolist())
            idx=np.r_[idx,points[good]]
            order=np.argsort(idx)
            idx=idx[order]
            info={key:np.r_[vals,props[key][good]][order] for key,vals in info.items()}
    widths=info['widths']*step
    if len(idx)>96:
        keep=np.sort(np.argsort(-info['prominences'])[:96])
    else:keep=np.arange(len(idx))
    groups=[]
    for k in keep:
        j=idx[k]
        if groups:
            h=groups[-1][-1]; prev=idx[h]
            gap=x[j]-x[prev]
            depth=min(smooth[prev],smooth[j])-smooth[prev:j+1].min()
            if gap<max(3*step,resolution) or (gap<1.5*max(widths[h],widths[k]) and
                      depth<.18*max(info['prominences'][h],info['prominences'][k])):
                groups[-1].append(k)
                continue
        groups.append([k])
    checks={'加宽平滑核':gaussian_filter1d(y,blur*1.8)}
    checks.update(_variants(fq,x,window))
    if extra:checks.update(extra(x))
    check_centers={}
    for name,v in checks.items():
        peaks=find_peaks(v,prominence=threshold*.55,height=0)[0]
        check_centers[name]=np.array([_vertex(x,v,j)[0] for j in peaks])
    rows=[]
    for gi,group in enumerate(groups):
        k=group[0]
        j=idx[k]
        j2=idx[group[-1]]
        prev=idx[groups[gi-1][-1]] if gi else None
        nxt=idx[groups[gi+1][0]] if gi+1<len(groups) else None
        left=x[0] if prev is None else x[prev+np.argmin(smooth[prev:j+1])]
        right=x[-1] if nxt is None else x[j2+np.argmin(smooth[j2:nxt+1])]
        pos,ht=_vertex(x,smooth,j)
        # Raw value shown on the experimental trace. Smoothing only selects the neighborhood.
        ht=float(np.interp(pos,x,y))
        span=[float(x[j]-.5*widths[k]),float(x[j2]+.5*widths[group[-1]])]
        row=dict(id=gi+1,r=pos,height=ht,fwhm=None,area=None,span=span,checks={},
                 prominence=float(info['prominences'][k]),flags=[],state='isolated')
        if len(group)>1:
            row.update(state='group',r=None,height=None,flags=['分辨不足，仅给峰组范围'])
        else:
            fit,reason=_fit(x,y,j,widths[k],left,right,step,noise,resolution)
            if fit:row.update(fit)
            else:row['flags'].append(reason)
            tol=max(1.6*step,.2*resolution,.045*widths[k])
            for name,centers in check_centers.items():
                near=centers[abs(centers-pos)<=max(.5*resolution,widths[k]*.48,2.2*step)]
                drift=float(abs(near[0]-pos)) if len(near)==1 else None
                row['checks'][name]=drift
                if drift is None or drift>tol:row['flags'].append(name+'后需复核')
            if j in extra_weak:
                row['flags'].append('短程弱峰，仅供复核')
                row['supplemental']=True
                row.update(fwhm=None,area=None)
            if not qmax:row['flags'].append('未核实 Qmax')
            elif step>resolution:row['flags'].append('采样不足')
            if resolution and widths[k]<.84*resolution:row['flags'].append('与截断尺度相近')
            if row['flags']:row['state']='review'
            if any('后需复核' in s or s=='采样不足' for s in row['flags']):
                row.update(fwhm=None,area=None)
        rows.append(row)
    _ripple(rows,resolution,window)
    # RMS of equal distance bands. This quantity alone does not give a phase or diameter.
    bands=[]
    for a,b in ((1,5),(5,10),(10,15),(15,20)):
        v=y[(x>=a)&(x<b)]
        if len(v)>=8 and x[0]<=a+step and x[-1]>=b-step:
            bands.append([a,b,float(np.std(v))])
    notes=['峰位取轻度平滑后的局部极大值。峰高取该处原始 G(r)。半高宽和表观面积来自单高斯与线性基线，未扣仪器展宽。']
    if extra_weak:notes.append('3 Å 内未检出常规强峰，补查了双重平滑下稳定的正峰。补充项仅供复核。')
    if not qmax:notes.append('缺少已核实的 Qmax，仅列候选峰，无法核实分辨尺度。')
    if not any('Lorch' in k for k in checks):notes.append('没有可复算的完整 F(Q) 或超出计算范围，未做截断和窗对照。')
    if len(checks)<4:
        if sensitivity and 'peak_shift' in sensitivity:
            notes.append('本底倍率 ±2.5% 的原归约检查只覆盖 %.2f Å 附近，最大变化 %.3f Å。'%(sensitivity['peak'],sensitivity['peak_shift']))
        else:notes.append('缺少可独立扰动的本底，未做本底倍率对照。')
    if len(idx)>len(keep):notes.append('仅展示显著度最高的 96 个候选。')
    notes.append('幅值衰减同时受仪器、尺寸和无序影响。未据此判断非晶、粒径或实验配位数。')
    return dict(schema='local-gr/1',rows=rows,profile=np.column_stack([x,y]).tolist(),
                limits=[float(x[0]),float(x[-1])],coverage=[float(r[0]),float(r[-1])],
                step=step,qmax=qmax,window=window,resolution=resolution or None,
                threshold=float(threshold),smoothing=blur*step,noise=noise,notes=notes,
                checks=list(checks),bands=bands,coordination=None,size=None,phase=None)


def read_curve(request):
    from .experiment import inspect_curve
    from .refinement import read_observation
    a=inspect_curve(request.get('gr_text'))
    if a['errors'] or a['quantity'] not in (None,'G') or a['probe'] not in (None,'xray'):
        raise InputError('local_definition',' '.join(a['errors']) or '请核对实测 X 射线 G(r) 定义。')
    c=request.get('config',{})
    if not a['quantity'] and c.get('confirm_gr') is not True:
        raise InputError('local_definition','请确认两列数据代表 r (Å) 和 G(r) (Å⁻²)。')
    q=a['qmax']
    if c.get('qmax') is not None:
        v=number(c,'qmax',0,60)
        if q is not None and abs(v-q)>1e-6:raise InputError('local_qmax','Qmax 与实测记录冲突。')
        q=v
    lower=number(c,'low',0,500) if 'low' in c else max(1.,a.get('rpoly') or 0.)
    upper=number(c,'high',.01,500) if 'high' in c else None
    data,_,weighted=read_observation(a['text'],max_rows=100000)
    ans=describe(data,q,a['window'],lower,upper,weighted=weighted)
    ans['source']=a['raw_sha256']
    ans['missing']=a['missing']
    if a['missing']:ans['notes'].insert(0,'需核对原始记录中的'+'、'.join(a['missing'])+'。')
    return ans


def _ripple(rows,resolution,window):
    if not resolution or window not in ('none',None):return
    for row in rows:
        if row['r'] is None:continue
        for strong in rows:
            if not strong.get('r') or strong['height']<3.6*row['height']:continue
            spacing=abs(strong['r']-row['r'])/resolution
            order=round((spacing-.5)/2)
            # Positive sidelobes of an isolated rectangular cutoff. Flag, never delete.
            if not 1<=order<=6 or abs(spacing-2*order-.48)>.22:continue
            if row['height']/strong['height']>2.1/(math.pi*spacing):continue
            if (row['span'][1]-row['span'][0])>1.55*resolution:continue
            row.update(state='review',area=None,fwhm=None)
            row['flags'].append('与强峰截断旁瓣位置相近')
            break


def _background(result,req):
    curves=result['curves']
    if 'reciprocal' not in curves:return None
    a=np.asarray(curves['reciprocal'])
    s=result['settings']
    if 'intensities' in curves:
        original=np.asarray(curves['intensities'])
    elif s.get('background_scale') and s.get('reduction_method') in ('kmn','auto') and req.get('background_text'):
        from .reduction import _parse_pattern,_to_q
        bx,by,_=_parse_pattern(req['background_text'],'本底')
        bq=_to_q(bx,s['axis'],s['wavelength'],'本底')
        empty=s['background_scale']*np.interp(a[:,0],bq,by)
        original=np.column_stack([a[:,0],a[:,1]+empty,empty])
    else:return None
    if len(a)!=len(original) or len(a)>16000 or not np.any(original[:,2]):return None
    s=result['settings']
    def vary(r):
        if len(r)*len(a)>28_000_000:return {}
        from .reduction import (_finite_sine_transform,_parse_composition,
                               calculate_f_mean_squared,SCATTERING_SOURCE)
        q=a[:,0]
        if not np.allclose(original[:,0],q):return {}
        den=calculate_f_mean_squared(_parse_composition(s['composition'])[1],q,SCATTERING_SOURCE)
        if np.min(den)<=0:return {}
        scale=result['summary']['normalization_scale']/s.get('s_divisor',1.)
        perturb=_finite_sine_transform(q,-.025*q*original[:,2]*scale/den,r,s['window'])
        obs=np.asarray(curves['pdf'])
        y=np.interp(r,obs[:,0],obs[:,1])
        return {'本底 +2.5%':y+perturb,'本底 −2.5%':y-perturb}
    return vary


def attach(op,req,result,record):
    """Attach only to the measured trace. Never adjust any previous scientific decision."""
    if op not in ('fit','search','mixture','reduce','analyze','transform'):return
    target=result.get('reduction',result)
    try:
        if op in ('fit','search','mixture'):
            if record['quantity']=='d' or record['probe']=='neutron':return
            from .refinement import read_observation
            data,_,weighted=read_observation(req['pdf_text' if op=='fit' else 'gr_text'],max_rows=100000)
            cfg=record['effective']
            view=describe(data,cfg.get('qmax'),cfg.get('window'),max(1.,record.get('rpoly') or 0.),weighted=weighted,short_review=op=='fit')
            view['source']=record['raw_sha256']
            if record['missing']:view['notes'].insert(0,'文件未确认'+'、'.join(record['missing'])+'。')
            target['local']=view
            if op=='fit':
                model_text=req['structure_text']
                fitted=result
                if result.get('model_review'):
                    try:
                        from .model_review import refit_other
                        switch=refit_other(req,result,record)
                        if switch:model_text,fitted=switch
                    except Exception as ex:
                        import traceback
                        traceback.print_exc()
                        result['model_review']['alternative_error']=type(ex).__name__
                cr=fitted.get('fit_strategy',{}).get('coordinate_fit')
                if fitted.get('site_refinement'):view['coordinate_sites']=fitted['site_refinement']['sites']
                if cr:view['coordinate_fit']=cr
                low=fitted.get("fit_strategy",{}).get("low_r")
                if low:
                    view["short_fit"]=dict(low,points=[p[:4] for p in fitted["curves"]["fit"] if p[0]<=5.0])
                from .pair_model import model_evidence
                grid=data[data[:,0]>0,0]
                view['model']=model_evidence(model_text,fitted,dict(model_grid=[float(grid[0]),float(grid[-1]),len(grid)]),view,observation=data if weighted else None)
                if result.get('model_review'):
                    from .model_review import gate
                    view['model']['review']=result['model_review']
                    attr=view['model'].get('attribution',{})
                    if fitted is not result:
                        attr['alternative']=result['model_review']['challenger']['name']
                        view['model']['note']='采用 '+attr['alternative']+' 的复核结果。'+view['model'].get('note','')
                    gate(attr,result['model_review'])
                view['model']['r_grid']=[v[0] for v in result['curves']['fit']]
        else:
            s=target['settings']
            curves=target['curves']
            sens=target.get('selection',{}).get('sensitivity')
            view=describe(curves['pdf'],s.get('qmax'),s.get('window'),fq=curves.get('reciprocal',curves.get('fq')),
                          sensitivity=sens,extra=_background(target,req))
            view['source']=target.get('experiment',{}).get('raw_sha256')
            if len(view['checks'])>=4:
                view['notes'].insert(0,'本底对照固定归一化和校正量，只调整本底倍率。')
            if target.get('selection',{}).get('review'):
                view['notes'].insert(0,'归约需复核，峰表仅供探索。')
            target['local']=view
    except (ArithmeticError,ValueError,KeyError,IndexError,TypeError,RuntimeError,InputError) as e:
        target['local_warning']=e.message if isinstance(e,InputError) else '局部分析未通过检查，保留原始结果。'
        import traceback
        traceback.print_exc()
