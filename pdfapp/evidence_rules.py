"""Measurements used to test periodic explanations; amplitudes are never interpreted as phase fractions."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

BANDS=((1.5,4.5),(8.,12.),(12.,16.),(16.,20.))
def observation_evidence(data, qmax, qdamp, is_gr=True):
    r,y=data[:,:2].T
    def unavailable(reason):
        return {"status":"insufficient_measurement","message":reason,"bands_A":BANDS}
    if not is_gr or len(r)<60 or r[0]>1.5 or r[-1]<20 or (qmax and qmax<8):
        return unavailable("实空间范围、Q 分辨率或 PDF 定义不足以比较至 20 Å 的有序性。")
    step=float(np.median(np.diff(r)))
    if step>0.12:return unavailable("采样过稀，无法比较近邻与远端的峰形。")
    # Fixed, physical-length filters act only on this shape diagnostic, never on the fitted observations.
    mask=(r>=0.) & (r<=22.)
    r,y=r[mask],y[mask]
    band=gaussian_filter1d(y,.065/step)-gaussian_filter1d(y,.48/step)
    rms=lambda a:float(np.sqrt(np.mean(a*a)))
    near=(r>=1.5)&(r<4.5)
    ref=rms(band[near])
    rough=rms(y[near]-gaussian_filter1d(y,.065/step)[near])
    peaks,_=find_peaks(band[near],prominence=max(ref,1e-12))
    if ref<1e-10 or ref<0.65*rough or not len(peaks):
        return unavailable("近邻区缺少稳定峰或高频噪声较大，无法依据衰减评价有序性。")
    ratios=[]; corrected=[];damping=[]
    for lo,hi in BANDS[1:]:
        rel=rms(band[(r>=lo)&(r<hi)])/ref
        inst=float(np.exp(-.5*qdamp**2*((.5*(lo+hi))**2-3.**2)))
        ratios.append(rel);damping.append(inst);corrected.append(rel/max(inst,1e-12))
    if min(damping)<.25:
        st='insufficient_measurement'; msg="已知仪器阻尼过强，远端峰衰减不能单独用于判断无序。"
    elif corrected[0]<=.40 and max(corrected[1:])<=.22:
        st='short_range_or_disordered';msg="实测近邻峰清楚，8–20 Å 的峰形持续衰减，符合短程有序或无序特征。粒径与仪器阻尼也可能造成衰减。"
    else:
        st='unresolved';msg="已检查实测 G(r) 的近邻和远端信号，峰形衰减未达到短程有序提示条件；单凭曲线不能确定是否为玻璃。"
    return dict(status=st,message=msg,bands_A=BANDS,feature_rms_ratios=ratios,corrected_ratios=corrected,
                damping_factors=damping,known_qdamp=qdamp,qmax=qmax,filter_sigmas_A=[.065,.48],near_peaks=len(peaks),
                near_feature_rms=ref,near_roughness=rough,thresholds=[.40,.22,.22])
def combine(adequacy, evidence, curves):
    measured=evidence['status']
    if measured=='short_range_or_disordered':
        if curves and adequacy['status']=='periodic_model_comparable' and adequacy.get('weighted_rw',1)<.40:
            adequacy.update(status='conflicting_length_scales',restrict_crystalline_claim=True,
                            message="近邻区可用周期结构拟合，但实测远程峰明显衰减；需要区分纳米晶、有限结构域与无序。")
        else:
            adequacy.update(status=measured,restrict_crystalline_claim=True,message=evidence['message'])
    elif not curves:
        adequacy.update(status='no_model',message=evidence['message']+" 当前没有可比周期结构。")
    adequacy['observation_evidence']=evidence
    return adequacy

def component_features(row,qmax):
    a=np.asarray(row['curves']['fit']);c=np.asarray(row['curves']['contributions'])
    r,y=a[:,:2].T
    dr=float(np.median(np.diff(r))); sigma=(np.pi/qmax) if qmax>0 else None
    if sigma is None:return dict(status='unavailable',reason='实验 Qmax 未知，不能标定独占峰间距。',phases=[])
    width=max(sigma,2*dr)
    residual_rms=float(np.sqrt(np.mean(a[:,3]**2)))
    peaks,_=find_peaks(y,prominence=max(.045*np.ptp(y),1e-12),distance=max(1,int(width/dr)))
    phases=[]
    for i in (1,2):
        v,other=c[:,i],c[:,3-i]
        ps,_=find_peaks(v,prominence=max(.12*np.ptp(v),1e-12),distance=max(1,int(2*width/dr)))
        competing,_=find_peaks(other,prominence=max(.07*np.ptp(other),1e-12))
        evidence=[]
        for k in ps:
            if not len(peaks):continue
            observed=int(peaks[np.argmin(abs(r[peaks]-r[k]))])
            if v[k]<1.5*max(residual_rms,1e-12) or abs(r[k]-r[observed])>max(1.5*dr,.6*width):continue
            if len(competing) and float(min(abs(r[k]-r[competing])))<1.2*width:continue
            if evidence and r[k]-evidence[-1]['calculated_r_A']<2*width:continue
            evidence.append(dict(calculated_r_A=float(r[k]),observed_r_A=float(r[observed]),component_amplitude=float(v[k])))
        phases.append(dict(id=row['phases'][i-1]['id'],count=len(evidence),features=evidence))
    return dict(status='passed' if all(p['count']>=2 for p in phases) else 'insufficient',phases=phases,
                resolution_A=width,minimum_features_per_component=2,rms_residual=residual_rms)

def curve_signature(data, *, lower=1.5, upper=10., check_noise=False):
    r, y = np.asarray(data, dtype=float)[:, :2].T
    if r[0] > lower or r[-1] < upper or np.max(np.diff(r)) > .15:
        return None
    if check_noise:
        band = (r >= lower) & (r <= upper)
        observed = y[band]
        step = np.median(np.diff(r[band]))
        smoothed = gaussian_filter1d(observed, .065 / step)
        feature = np.linalg.norm(smoothed - np.mean(smoothed))
        roughness = np.linalg.norm(observed - smoothed)
        if feature < 3 * roughness:
            return None
    sampled = np.interp(np.linspace(lower, upper, 1 + round(10 * (upper - lower))), r, y)
    sampled -= np.mean(sampled)
    norm = np.linalg.norm(sampled)
    return (sampled / norm).tolist() if norm > 1e-10 else None


def shape_rate_cutoff(rate):
    median = np.median(rate)
    mad = np.median(abs(rate - median))
    return max(2.5 * median, median + 3.5 * 1.4826 * mad, 1e-10)


def sparse_shape_change(intervals, rows, rate, effective_step):
    """Require a unique, pronounced rate outlier in two r windows of the same data."""
    long_signatures = [row.get("long_curve_signature") for row in rows]
    if not all(long_signatures):
        return None
    long_distances = np.linalg.norm(np.diff(long_signatures, axis=0), axis=1)
    long_rate = long_distances / effective_step
    jump = int(np.argmax(rate))
    threshold = max(shape_rate_cutoff(rate), 4 * max(np.delete(rate, jump)))
    long_threshold = max(shape_rate_cutoff(long_rate), 4 * max(np.delete(long_rate, jump)))
    interval = intervals[jump]
    if (interval["shape_distance"] < .15 or long_distances[jump] < .25 or
        rate[jump] <= threshold or long_rate[jump] <= long_threshold):
        return None
    return {**interval, "method": "sparse_two_windows",
            "rate_per_K": float(rate[jump]), "rate_threshold": float(threshold),
            "long_shape_distance": float(long_distances[jump]),
            "long_rate_per_K": float(long_rate[jump]), "long_rate_threshold": float(long_threshold)}

def shape_changes(rows,recipe,forbidden):
    if recipe.get('axis')!='temperature_K':return []
    # A separate monotonically acquired segment is required on each side of gaps or reversals.
    segments=[];segment=[];direction=0
    for a,b in zip(rows,rows[1:]):
        dt=b['axis_value']-a['axis_value'];sign=int(np.sign(dt))
        valid=(a.get('curve_signature') and b.get('curve_signature') and sign and
               (a['order'],b['order']) not in forbidden and
               not a.get('exploratory_geometry') and not b.get('exploratory_geometry') and a['order']+1==b['order'])
        if not valid or sign!=direction:
            if segment:segments.append(segment)
            segment=[]
        direction=sign
        if valid:
            distance=float(np.linalg.norm(np.array(a['curve_signature'])-np.array(b['curve_signature'])))
            segment.append(dict(left=a['order'],right=b['order'],lo=a['axis_value'],hi=b['axis_value'],shape_distance=distance,step_K=abs(dt)))
    if segment:segments.append(segment)
    findings=[]
    for s in segments:
        sparse = len(rows) == 5 and len(s) == 4
        if len(s) < 5 and not sparse:
            continue
        distances = np.array([x["shape_distance"] for x in s])
        steps = np.array([x["step_K"] for x in s])
        effective_step = np.maximum(steps, .5 * np.median(steps))
        rate = distances / effective_step
        if sparse:
            candidate = sparse_shape_change(s, rows, rate, effective_step)
            if candidate:
                findings.append(candidate)
            continue
        cutoff = shape_rate_cutoff(rate)
        for v,k in zip(s,rate):
            if k>cutoff and v['shape_distance']>=.075:findings.append({**v,'rate_per_K':float(k),'rate_threshold':float(cutoff)})
    return findings
