"""Direct transform only for explicitly defined X-ray reduced input."""
from hashlib import sha256
import re
import numpy as np
from .common import InputError
from .reduction import _parse_pattern, _number, _finite_sine_transform
from .adaptive import validate_grid
from .experiment import gr_text


def transform(req):
    c=req['config'];text=req.get('sample_text')
    kind=c.get('signal')
    if not isinstance(text,str) or kind not in ('fq','sq') or c.get('axis')!='q' or c.get('axis_unit')!='1/angstrom':
        raise InputError('transform_input','请明确 F(Q) 或 S(Q) 及 Q 单位 Å⁻¹。')
    head=re.split(r'(?m)^\s*[+-]?(?:\d|\.\d)',text,1)[0]
    declared=re.findall(r'(?im)^\s*#?\s*outputtype\s*=\s*(\w+)',head)
    declared+=[v+'q' for v in re.findall(r'(?im)^\s*#L\s+Q\S*\s+([SFI])\(Q\)',head)]
    if (req.get('background_text') or any(k in c for k in ('background_scale','ruland')) or
            any(v.lower()!=kind for v in declared) or
            re.search(r'(?i)neutron|qnm|nm\^?-?1|1/nm|nm⁻¹|#L\s+r\b|electron|lorch|ashcroft',head) or
            c.get('mode')!='xray' or c.get('definition')!='faber_ziman' or c.get('input_window')!='none'):
        raise InputError('transform_definition','只接受已确认的 X 射线 F(Q)=Q[S(Q)−1] 或 Faber–Ziman S(Q)，不重复加窗、定标或扣本底。')
    q,y,n=_parse_pattern(text,kind)
    lo=_number(c,'qmin','Qmin',float(q[0]));hi=_number(c,'qmax','Qmax',float(q[-1]))
    end=_number(c,'rmax','rmax',20.);step=_number(c,'rstep','rstep',.02)
    win=c.get('window','none')
    if (not 0<=q[0]<=lo<hi<=q[-1] or not 0<step<=end or end/step>=10000 or
        win not in ('lorch','none') or len(q)*(1+end/step)>1e8):
        raise InputError('transform_range','请核对实际 Q 覆盖、窗函数和 r 网格。')
    validate_grid(q,lo,hi,kind)
    f=y.copy() if kind=='fq' else q*(y-1.)
    x=np.r_[lo,q[(q>lo)&(q<hi)],hi]
    if len(x)<3 or not np.any(f) or (kind=='fq' and q[0]==0 and abs(f[0])>1.e-8):
        raise InputError('transform_range','核对定义、零点和有效点数。')
    f=np.interp(x,q,f)
    r=step*np.arange(int(np.floor(end/step+1.e-10))+1)
    g=_finite_sine_transform(x,f,r,win)
    if not np.isfinite(g).all(): raise InputError('transform_failed','变换结果非有限。')
    notes=['直接变换，没有再扣本底、归一化或推测幅值。']
    if n==3:notes.append('未传播第三列误差。')
    if np.diff(x).max()*end>np.pi or hi*step>np.pi:notes.append('Q 或 r 步长可能欠采样。')
    setting=dict(signal=kind,axis='q',axis_unit='1/angstrom',qmin=lo,qmax=hi,rmax=float(r[-1]),
        rstep=step,window=win,normalization='upstream',transform='finite_q_sine_trapezoid')
    result=dict(settings=setting,engine='Paira · direct F(Q)',curves=dict(fq=np.column_stack([x,f]).tolist(),
        pdf=np.column_stack([r,g]).tolist()),warnings=notes,origin_hashes={kind+'_text':sha256(text.encode()).hexdigest()})
    result['gr_text']=gr_text(result)
    return result
