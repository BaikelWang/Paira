"""Pairwise observations from independent total-scattering PDFs on native grids."""
from __future__ import annotations
import math
import re
from functools import lru_cache
import numpy as np

from .common import InputError, number
from . import shoulders
from .experiment import inspect_curve
from .local_pdf import describe
from .refinement import read_observation


def _parse(item, low, high, manual):
    name = item.get('name')
    text = item.get('text')
    if not isinstance(name,str) or not name.strip() or len(name)>255 or not isinstance(text,str) or len(text.encode())>4194304:
        raise InputError('sample_file','每份曲线应有名称，且不超过 4 MiB。')
    a = inspect_curve(text)
    # Permit a labelled neutron trace for viewing only; never use it as X-ray evidence.
    errors=[e for e in a['errors'] if not (a['probe']=='neutron' and e.startswith('检测到中子散射数据'))]
    if a['quantity'] not in ('G',None) or errors:
        raise InputError('sample_type',name+' · '+(' '.join(errors) or '信号不是约化 G(r)，请核实定义。'))
    if a['quantity'] is None and not name.lower().endswith('.gr'):
        raise InputError('sample_type',name+' · 缺少 r 与 G(r) 列定义，请核对原件。')
    data,step,weighted=read_observation(a['text'],max_rows=100000)
    if np.max(np.abs(data[:,1]))>1e60:raise InputError('sample_scale','幅值越界，请检查单位。')
    x=data[:,0]
    floor=max(low,a.get('rpoly') or 0.)
    use=(x>=floor-1e-9)&(x<=high+1e-9)
    if use.sum()<15 or use.sum()>24000:
        raise InputError('sample_range',name+' · 当前区间需覆盖 15–24000 个实测点，请调节读峰范围。')
    settings={k:a.get(k) for k in ('qmin','qmax','window','soper_lorch_width','probe','quantity','composition',
                                     'distance_unit','signal_unit','qdamp','qbroad','rpoly','q_unit')}
    supplied=[]
    for k in ('window','qmin','qmax'):
        if k in manual:
            if settings[k] is not None and settings[k]!=manual[k]:
                raise InputError('sample_conflict',name+' · 补充的 '+k+' 与表头冲突。')
            if settings[k] is None:
                supplied.append(k)
                settings[k]=manual[k]
    if settings['qmax'] and (settings['qmin'] or 0)>=settings['qmax']:
        raise InputError('sample_cut',name+' · Q 范围有误。')
    head=re.split(r'(?m)^\s*[+-]?(?:\d|\.\d)',text,maxsplit=1)[0]
    normal=re.findall(r'(?im)^[#;\s]*(?:normalization|normalisation|norm_method)\s*[:=]\s*([^\r\n#;]+)',head)
    normal={re.sub(r'[\s_-]','',n.lower())[:60] for n in normal if n.strip()}
    if len(normal)>1:raise InputError('normalization_conflict',name+' · 归一化声明冲突。')
    settings['normalization']=next(iter(normal),None)
    notes=list(a['changes'])
    # Complete the peak calculation separately on each original sampling grid.
    if not np.ptp(data[use,1]):
        rows=[]
        notes.append('当前区间无可识别起伏。')
    else:
        local=describe(data,settings['qmax'],settings['window'],floor,high,weighted=weighted)
        rows=local['rows']
        # A shallow secondary maximum can fall below the global prominence
        # cut. Check both flanks before reporting motion of an unresolved pair.
        from scipy.signal import find_peaks
        from scipy.ndimage import gaussian_filter1d
        r,g=np.asarray(local['profile']).T
        blurred=gaussian_filter1d(g,local['smoothing']/step)
        sub=find_peaks(blurred,prominence=max(.23*local['threshold'],4*local['noise']),height=0)[0]
        dist=max(local['resolution'] or 0.,step*3)
        for row in rows:
            if row['r'] is None or row['fwhm'] is not None:continue
            near=[j for j in sub if abs(r[j]-row['r'])<dist and blurred[j]>.35*row['height']]
            if len(near)>1:
                row.update(r=None,height=None,state='group',area=None,fwhm=None,
                           span=[min(row['span'][0],float(r[near[0]])),max(row['span'][1],float(r[near[-1]]))])
                row['flags'].append('局部有未分辨的副峰')
        if '仅展示显著度' in ''.join(local['notes']):notes.append('保留显著度最高的 96 个候选。')
    if a['probe']=='neutron':notes.append('中子曲线仅作原始显示，未进行跨探针对应。')
    if supplied:notes.append('手动补齐 '+'、'.join(supplied))
    sample=dict(name=name,sha256=a['raw_sha256'],points=len(data),step=step,conditions=settings,
                profile=data[use,:2].tolist(),peaks=rows,notes=notes,manual=supplied,
                source_range=[float(x[0]),float(x[-1])])
    sigma=float(np.median(data[use,-1])) if weighted else 0.
    sample['secondary']=shoulders.scan(sample,sigma)
    return sample


def _pos(row):
    return row['r'] if row['r'] is not None else sum(row['span'])/2


def _width(row):
    return row['fwhm'] or row['span'][1]-row['span'][0]


def _limit(a,b,res,step):
    # Restrict possible displacements by peak breadth. Never use the height rank.
    return min(.46,max(4*step,1.12*res,.105,.86*min(_width(a),_width(b))))


def _cost(a,b,res,step):
    dr=abs(_pos(a)-_pos(b))
    cap=_limit(a,b,res,step)
    if dr>cap:return 1e6
    broad=abs(math.log(max(step,_width(a))/max(step,_width(b))))
    return 1.15*dr/cap+.23*min(2,broad)+(.14 if None in (a['r'],b['r']) else 0)


def _join(one,two,res,step):
    # Bracket a common center. A split/merge requires a sufficiently close pair
    # and support on both sides; the original peak need not be broadened.
    m,n=two
    x,y,z=_pos(m),_pos(one),_pos(n)
    gap=z-x
    if not (x+.18*gap<=y<=z-.18*gap and gap<=min(.65,max(.30,2.45*res,1.9*_width(one)))):return None
    if gap<max(res,3*step) or m['r'] is None or n['r'] is None:return None
    if min(y-x,z-y)<max(.025,.14*res,step):return None
    return .65+.42*abs(y-(x+z)/2)/gap


def _path(left,right,res,step):
    """Ordered minimum cost path, explicit gaps, one-to-two and two-to-one transitions."""
    n,m=len(left),len(right)
    @lru_cache(None)
    def best(i,j):
        if i==n and j==m:return (0.,0,0)
        choices=[]
        def add(p,q,cost):
            if cost is not None:choices.append((cost+best(i+p,j+q)[0],p,q))
        if i<n:add(1,0,.86)
        if j<m:add(0,1,.86)
        if i<n and j<m:
            add(1,1,_cost(left[i],right[j],res,step))
            if j+1<m:add(1,2,_join(left[i],right[j:j+2],res,step))
            if i+1<n:add(2,1,_join(right[j],left[i:i+2],res,step))
        return min(choices)
    i=j=0
    while i<n or j<m:
        _,p,q=best(i,j)
        yield left[i:i+p],right[j:j+q]
        i+=p;j+=q


def _assign(left,right,res,step,repeat,limitations):
    events=[]
    for a,b in _path(left,right,res,step):
        kind={(0,1):'added',(1,0):'lost',(2,1):'merge',(1,2):'split',(1,1):'match'}[len(a),len(b)]
        msg={'added':'只在对比样中检出，需排除噪声或检出限变化。','lost':'在对比样中未匹配到，不能认定原子对消失。',
             'split':'一个峰对应两个候选，需核对分辨率。','merge':'两个峰对应一个候选，需核对分辨率。','match':''}[kind]
        e=dict(left=[p['id'] for p in a],right=[p['id'] for p in b],
               r0=[p['r'] for p in a],r1=[p['r'] for p in b],span0=[p['span'] for p in a],span1=[p['span'] for p in b],
               kind=kind,delta=None,delta_width=None,trend=None,width_trend=None,threshold=None,note=msg,review=True)
        events.append(e)
        if not a or not b or kind!='match':continue
        x,y=a[0],b[0]
        if x['r'] is None or y['r'] is None:
            e.update(kind='group',note='存在未分辨峰组，保留范围。')
            continue
        cost=_cost(x,y,res,step)
        alt=min([_cost(x,r,res,step) for r in right if r!=y]+
                [_cost(r,y,res,step) for r in left if r!=x]+[1e6])
        if alt-cost<.19:
            e.update(kind='ambiguous',note='有相近的替代峰，不能唯一对应。')
            continue
        flags=set(x['flags']+y['flags'])
        severe=any(any(k in f for k in ['旁瓣','后需复核','采样不足']) for f in flags)
        shift=y['r']-x['r']
        perturb=sum(p['checks'].get('加宽平滑核') or 0 for p in (x,y))
        threshold=max(.01,step*1.5,res*.12,2*perturb,repeat)
        e.update(delta=shift,threshold=threshold)
        # Width uncertainty alone need not suppress robust peak positions.
        # Reject lobes, multiple traces too close to separate and poorly sampled peaks.
        if severe:
            e.update(kind='ambiguous',delta=None,note='峰受分辨率、平滑或截断影响，暂不报位移。')
            continue
        trend='right' if shift>threshold else 'left' if shift < -threshold else 'stable'
        e.update(trend=trend,review=bool(limitations or flags))
        if x['fwhm'] and y['fwhm']:
            change=y['fwhm']-x['fwhm']
            floor=max(.02,step*2,.12*min(x['fwhm'],y['fwhm']),.15*res)
            e.update(delta_width=change,width_threshold=floor,
                     width_trend='broader' if change>floor else 'narrower' if change < -floor else 'stable')
        e['note']='；'.join(sorted(flags)) if flags else ('仅作观测对照，请核实处理条件。' if limitations else '按距离、宽度和相邻顺序匹配。')
    return events


def _conditions(a,b):
    ca,cb=a['conditions'],b['conditions']
    hard=[];soft=[]
    if 'neutron' in (ca['probe'],cb['probe']):hard.append('中子数据不与 X 射线 G(r) 做差。')
    if None in (ca['quantity'],cb['quantity']):soft.append('曲线定义未确认，暂按 G(r) 预览。')
    if None in (ca['distance_unit'],cb['distance_unit']):soft.append('横轴单位未完整记录，暂按 Å 读取。')
    if None in (ca['signal_unit'],cb['signal_unit']):soft.append('纵轴单位未完整记录，保留原幅值。')
    if None in (ca['probe'],cb['probe']):soft.append('探针未确认。')
    for k,desc in [('qmin','Qmin'),('qmax','Qmax'),('window','变换窗'),('soper_lorch_width','窗宽'),('qdamp','Qdamp'),('qbroad','Qbroad'),('normalization','归一化')]:
        v,w=ca[k],cb[k]
        if v is None or w is None:
            if k in ('qmin','qmax','window') or (v is None)!=(w is None):soft.append(desc+'未完整记录。')
        elif v!=w and not (isinstance(v,(float,int)) and math.isclose(v,w,abs_tol=1e-6)):
            soft.append(desc+'不同。')
    if not ca['qmax'] or not cb['qmax']:soft.append('实际截断尺度不确定。')
    if ca['composition'] or cb['composition']:
        if re.sub(r'\s+','',ca['composition'] or '')!=re.sub(r'\s+','',cb['composition'] or ''):
            soft.append('组成不同或未同时提供，散射权重可能不同。')
    return hard,soft


def ca_compatible(a,b):
    def elements(s):
        return set(re.findall('[A-Z][a-z]?',s['conditions']['composition'] or ''))
    x,y=elements(a),elements(b)
    return not (x and y and x.isdisjoint(y))


def _compare(a,b,idx,repeat):
    hard,soft=_conditions(a,b)
    xa,ya=np.asarray(a['profile']).T
    xb,yb=np.asarray(b['profile']).T
    lo,hi=max(xa[0],xb[0]),min(xa[-1],xb[-1])
    if hi<=lo:hard.append('无共同距离区间。')
    step=max(a['step'],b['step'])
    c=dict(target=idx,issues=hard+soft,mode='blocked',grid=None,difference=[],events=[],limits=None,
           counts={},match_rate=None,step=step,duplicate=False,scale_factor=None)
    if hard:return c
    grid=xa if (a['step'],xa[0],xa[-1],a['sha256'])>=(b['step'],xb[0],xb[-1],b['sha256']) else xb
    grid=grid[(grid>=lo)&(grid<=hi)]
    if len(grid)<10:
        c['issues'].append('共同区间不足 10 个点。')
        return c
    def sample(x,y):
        mask=(x>=lo)&(x<=hi)
        if np.array_equal(x[mask],grid):return y[mask]
        return np.interp(grid,x,y)
    x0,x1=sample(xa,ya),sample(xb,yb)
    interp=not (np.array_equal(xa[(xa>=lo)&(xa<=hi)],grid) and np.array_equal(xb[(xb>=lo)&(xb<=hi)],grid))
    difference=x1-x0
    c.update(limits=[float(grid[0]),float(grid[-1])],grid='linear' if interp else 'native',
             difference=np.column_stack([grid,difference]).tolist(),rms=float(np.sqrt(np.mean(difference**2))))
    norm=np.linalg.norm(x0)
    if norm>1.e-18:
        ratio=float(np.dot(x0,x1)/(norm**2))
        rel=float(np.linalg.norm(x1-ratio*x0)/max(1.e-16,np.linalg.norm(x1)))
        if rel<1e-7 and abs(ratio-1)<1e-7:
            c['duplicate']=True
            soft.append('共同区间数值相同，不能作为独立重复的证据。')
        elif ratio<=0 or (abs(ratio-1)>.05 and rel<.06):
            c['scale_factor']=ratio
            soft.append('可能存在幅值倍率或符号差异，未做缩放。')
    if not np.ptp(x0) or not np.ptp(x1):soft.append('至少一条曲线没有有效起伏。')
    if max(a['step'],b['step'])>min(a['step'],b['step'])*2.01:soft.append('采样间隔相差超过两倍。')
    qa,qb=[s['conditions']['qmax'] for s in (a,b)]
    res=max([math.pi/q for q in (qa,qb) if q]+[0.])
    if res and step>res:soft.append('实空间采样不足。')
    if not ca_compatible(a,b):
        soft.append('元素集合无交集，停止原子对关联，仅展示曲线。')
        c.update(mode='review',issues=soft)
        return c
    left,right=([r for r in s['peaks'] if lo<=_pos(r)<=hi] for s in (a,b))
    ev=_assign(left,right,res,step,repeat,soft)
    def count(k):return sum(r['kind']==k for r in ev)
    n=count('match')
    counts={k:count(k) for k in ['match','group','ambiguous','lost','added','split','merge']}
    counts.update(left=len(left),right=len(right),unmatched_left=len(left)-n,unmatched_right=len(right)-n,
                  shift=sum(e['trend'] in ('left','right') for e in ev),
                  width=sum(e['width_trend'] in ('broader','narrower') for e in ev),
                  review=sum(e['review'] for e in ev))
    c.update(mode='review' if soft else 'observed',events=ev,issues=soft,counts=counts,
             match_rate=n/len(left) if left else None)
    return c


def compare(req):
    files=req.get('samples')
    if not isinstance(files,list) or not 2<=len(files)<=12 or not all(isinstance(s,dict) for s in files):
        raise InputError('sample_count','请选择 2–12 条独立实测曲线。')
    cfg=req.get('config',{})
    if not isinstance(cfg,dict):raise InputError('sample_config','对比参数格式错误。')
    ref=cfg.get('reference',0)
    if type(ref)!=int or not 0<=ref<len(files):raise InputError('sample_ref','请指定有效参照样。')
    low=number(cfg,'low',0,200,1)
    high=number(cfg,'high',.1,220,20)
    repeat=number(cfg,'repeat_limit',0,1,0)
    if high<=low:raise InputError('comparison_bounds','上限应大于下限。')
    manual={k:number(cfg,k,0,60) for k in ('qmin','qmax') if k in cfg}
    if cfg.get('window') is not None:
        if cfg['window'] not in ('lorch','none'):raise InputError('comparison_window','请核对变换窗。')
        manual['window']=cfg['window']
    samples=[_parse(f,low,high,manual) for f in files]
    if len(set(i['name'] for i in samples))!=len(samples):
        raise InputError('sample_label','样品名称需要唯一。')
    pairs=[_compare(samples[ref],s,i,repeat) for i,s in enumerate(samples) if i!=ref]
    for p in pairs:
        p['supplement']=shoulders.relate(samples[ref],samples[p['target']],p,repeat)
    return dict(schema='paira-compare/1',reference=ref,samples=samples,
                settings=dict(low=low,high=high,repeat_limit=repeat,manual=manual),
                pairs=pairs,
                method='原网格读峰 · 按峰位与宽度做保序匹配 · 原幅值线性插值 · 对比样减参照样')
