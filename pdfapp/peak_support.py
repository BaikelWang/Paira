"""Local conditional X-ray assignments. Never identifies a phase or site order.

Only matched, resolved maxima in the short-range window can qualify without
global fit support. No local translations, width fits or element relabelling.
"""
from collections import Counter
import numpy as np

def _chord(x,v):
    # Subtract the chord shared by the two outer endpoints, not a free
    # polynomial background fitted to the peak core.
    return v-(v[0]+(v[-1]-v[0])*(x-x[0])/(x[-1]-x[0]))

def _shapes(x,y,model,lead,r,h):
    use=abs(x-r)<=h+1e-8
    xx=x[use]
    if len(xx)<13:return
    a,b,c=[_chord(xx,v[use]) for v in (y,model,lead)]
    sides=[xx<r-1.e-8,xx>r+1.e-8]
    norm=lambda v:float(np.linalg.norm(v))
    if min(norm(a),norm(b),*(norm(v[q])for q in sides for v in [a,b]))<1.e-10:return
    scale=float((a@b)/(b@b))
    # Use left amplitude to predict the opposite wing, then reverse.
    # The two wings are correlated, so this is a consistency check only.
    cross=[]
    for m,t in [sides,sides[::-1]]:
        ratio=float((a[m]@b[m])/(b[m]@b[m]))
        cross.append(norm(a[t]-ratio*b[t])/norm(a[t]))
    # Permit the strongest alternative (remaining model with bounded gain).
    rest=b-c
    k=float(np.clip(a@rest/max(rest@rest,1.e-20),.55,1.8))
    loss=norm(a-scale*b)/norm(a)
    return dict(half_width=float(h),gain=scale,shape=loss,cross=max(cross),
                omission=norm(a-k*rest)/norm(a)-loss,
                raw=norm((y-model)[use])/max(norm(y[use]),1.e-10))

def _crowd(geometry,r,res,lead):
    # Multiplicity * elemental X-ray weight / r. Stress several resolutions;
    # this is a veto only, not an extra measurement or an observed fraction.
    out=[]
    for radius in [1.,1.4,1.8]:
        d=Counter()
        for row in geometry:
            gap=abs(row['r']-r)
            if gap<=radius*res:
                weight=row.get('x_weight')
                if not weight or not np.isfinite(weight):return
                d[row['pair']]+=weight*np.exp(-.5*(gap/(.72*radius*res))**2)
        if not d.get(lead):return
        out.append(float(1-d[lead]/sum(d.values())))
    return max(out)

def adjudicate(report,curve,partials,view,result,geometry):
    x,y,total=curve[:,:3].T
    mat={p['pair']:np.asarray(p['y']) for p in partials}
    res=report['resolution']
    step=view['step']
    lo,hi=report['domain']
    noise=float(view.get('noise') or 0.)
    record=result.get('settings',{})
    active=record.get('source_format')=='cif' and record.get('radiation')=='X'
    if not active:return
    chosen=[]
    for obs,p in zip(view['rows'],report['peaks']):
        if not p['contributions'] or not p.get('radius') or p['observed']>5.:continue
        if obs['id']!=p['id']:raise ValueError('peak order')
        r=p['model'];u=p['observed'];lead=p['contributions'][0]
        name=lead['pair']
        prev=p.get('primary')
        reasons=[]
        info=p['independent']=dict(confirmed=False,original=p['status'],previous=prev,
                                   pair=name,blocks=reasons)
        terms=p['contributions']
        if report['proxy']:reasons.append('替代结构')
        if (view.get('window')!='none' and not view.get('transfer_evaluated')) or step>res/4 or not view.get('qmax'):
            reasons.append('窗函数或采样未通过')
        if obs['state']!='isolated' or obs.get('flags') or obs.get('supplemental') or not obs.get('fwhm'):
            reasons.append('实测峰未独立分开')
        snr=obs['prominence']/max(noise,1.e-12)
        info['snr']=float(snr)
        if snr<10 or obs['prominence']<view['threshold']:reasons.append('峰不够显著')
        if any(v is None or abs(v)>.28*res for v in obs.get('checks',{}).values()) or not obs.get('checks'):
            reasons.append('平滑改变峰位')
        if abs(u-r)>.40*res:reasons.append('峰位偏离')
        if p['local_error']>.50:reasons.append('局部幅值失配')
        if result['summary'].get('sratio',1)<=.30 and r-p['flank']<=result['summary'].get('rcut',0):
            reasons.append('峰宽触底')
        if not p['stable'] or lead['window_low']<.90 or any(v['window_high']>=.08 for v in terms[1:]):
            reasons.append('分波竞争或取窗不稳')
        if p['net']<.70*sum(max(0,t['contrast'])for t in terms):reasons.append('正负分波抵消')
        matches=[i for i in p['distances'] if report['distances'][i]['pair']==name and
                 abs(report['distances'][i]['r']-u)<=report['tolerance']]
        if not matches:reasons.append('缺少同距主项')
        crowd=_crowd(geometry,u,res,name)
        info['other_weight']=crowd
        if crowd is None or crowd>.13:reasons.append('附近还有竞争距离')
        h=max(1.5*res,1.15*p['flank'])
        if r-1.15*h<lo or r+1.15*h>hi:
            reasons.append('两翼数据不足')
        else:
            trials=[_shapes(x,y,total,mat[name],r,h*a) for a in (.85,1.,1.15)]
            if any(t is None for t in trials):reasons.append('缺少可比峰形')
            else:
                info['trials']=trials
                for key in ('shape','cross','raw'):info[key]=max(t[key] for t in trials)
                info['omission']=min(t['omission'] for t in trials)
                info['gain']=[min(t['gain'] for t in trials),max(t['gain'] for t in trials)]
                if info['gain'][0]<.55 or info['gain'][1]>1.8:reasons.append('强度补偿过大')
                if info['shape']>.26 or info['cross']>.38:reasons.append('左右峰形不一致')
                if info['omission']<.40:reasons.append('移除主项后仍可解释')
        if not reasons:
            info['confirmed']=True
            chosen.append(p['id'])
            p.update(primary=name,status='single' if len(matches)==1 else 'mixed',support='local')
            p['reasons']=['局部核验通过，仅确认所给结构下的主元素对']
            if report['rw']>.35:p['reasons'].append('全谱偏差较大，不据此确认物相或占位')
            for i in p['distances']:
                row=report['distances'][i]
                row['status']=('visible' if len(matches)==1 else 'shared') if i in matches else 'review'
        elif prev and (report['proxy'] or (crowd is not None and crowd>.13) or
                       any(t['window_high']>=.08 for t in terms[1:])):
            # A strong unresolved competitor vetoes a legacy single-pair call too.
            p.update(primary=None,status='review',support='review')
            p['reasons'].append('原判据有主项，但邻近竞争未排除')
            for i in p['distances']:report['distances'][i]['status']='review'
    report['local_confirmed']=chosen
    report['support_counts']=dict(Counter(p['support']for p in report['peaks']))
    report['schema']='pair-attribution/3'
    report['method']+=' 5 Å 内附加峰位、两翼、竞争距离和移除主分波检验。只评估当前模型下的元素对，不证明晶相。'
