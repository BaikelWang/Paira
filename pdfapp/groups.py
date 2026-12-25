"""Short-range conditional set attribution. Components are not experimental fractions."""
from collections import Counter
import numpy as np
from scipy.ndimage import gaussian_filter1d
from .peak_support import _chord,_shapes
from .attribution import _contrast
from .site_motion import require,Skip

def geometry_check(rows,center,res,names):
    # Independent of fitted ADPs, but based on the same structure.
    # Multiplicity, calculated scattering weights and 1/r enter only as a veto.
    checks=[]
    for scale in (.88,1.15,1.45):
        weights=Counter()
        for d in rows:
            sep=abs(d['r']-center)/(scale*res)
            if sep<=1.35:
                w=d.get('x_weight',0.)
                require(np.isfinite(w) and w>0,'缺少完整的散射权重')
                weights[d['pair']]+=w*np.exp(-.5*(sep/.71)**2)
        total=sum(weights.values())
        require(total>0,'缺少几何距离')
        checks.append((min(weights[k]for k in names)/total,1-sum(weights[k]for k in names)/total))
    return dict(min_weight=float(min(v for v,o in checks)),other_weight=float(max(0.,max(o for v,o in checks))))

def _profile(x,y,total,terms,r,h,keys):
    jointly=sum(terms[n]for n in keys)
    trial=_shapes(x,y,total,jointly,r,h)
    require(trial is not None,'缺少有效的左右峰翼')
    use=abs(x-r)<=h+1.e-8
    yy=_chord(x[use],y[use])
    def loss(values):
        z=_chord(x[use],values[use])
        # Let a competing explanation adjust its scale; a fixed scale can
        # falsely "prove" both members of a pair of coincident profiles.
        ratio=max(0.,float(yy@z)/max(float(z@z),1.e-20))
        return float(np.linalg.norm(yy-z*ratio)/max(np.linalg.norm(yy),1.e-14))
    trial['weakest_removal']=min(loss(total-terms[n])for n in keys)-trial['shape']
    trial['single_gap']=min(loss(total-jointly+terms[n])for n in keys)-trial['shape']
    return trial

def _evidence(x,y,total,parts,keys,r,h):
    trials=[_profile(x,y,total,parts,r,h*a,keys) for a in (.85,1.,1.15)]
    out={k:max(t[k]for t in trials) for k in ('shape','cross','raw')}
    out.update({k:min(t[k]for t in trials)for k in ('omission','single_gap','weakest_removal')})
    out.update(gain=[min(t['gain']for t in trials),max(t['gain']for t in trials)],trials=trials)
    return out

def _spectrum(x,parts,names,r,w):
    # Width stress is a common convolution of the calculated partials. Never
    # adjust one partial independently to force a match to an observed peak.
    mat=np.array(list(parts.values()))
    pos=np.maximum(0,_contrast(x,mat,r,w))
    require(pos.sum()>0,'无正向起伏')
    fractions=dict(zip(parts,pos/pos.sum()))
    return [float(min(fractions[n]for n in names)),
            float(sum(fractions[n]for n in names)),
            float(max([v for k,v in fractions.items() if k not in names]+[0.]))]

def _validate(a,p,z,obs,v,result,x,y,f,mat,geo,alternative,width_models):
    names=z['pairs'];res=a['resolution'];rad=p['radius']
    u,r=p['observed'],p['model']
    require(not a.get('proxy') and (not a.get('assumed_adp') or v.get('adp_stress')),'代理结构或位移参数缺失')
    require((v.get('window')=='none' or v.get('transfer_evaluated')) and v.get('qmax') and v['step']<=res/4,'实验条件或网格不足')
    require(obs['state']=='isolated' and not obs.get('flags') and obs.get('fwhm') and not obs.get('supplemental'),'实测峰未独立分开')
    require(2<=len(names)<=4,'候选过多')
    require(obs['prominence']>=max(10*(v.get('noise')or 0),v['threshold']),'信号较弱')
    require(obs.get('checks') and all(c is not None and abs(c)<=.28*res for c in obs['checks'].values()),'平滑改变峰位')
    require(abs(u-r)<=.40*res,'实验与模型峰位偏离')
    matches=[a['distances'][i]for i in p['distances']]
    require(all(any(t['pair']==n and abs(t['r']-u)<=rad and abs(t['r']-r)<=rad for t in matches) for n in names),'组内元素对缺少对应距离')
    z.update(geometry_check(geo,u,res,names))
    require(z['min_weight']>=.07 and z['other_weight']<=.13,'几何权重不稳或另有竞争距离')
    cs=p['contributions']
    require(p['net']>=.72*sum(max(t['contrast'],0)for t in cs),'正负项抵消')
    require(all((t['window_low']>=.082 and t['window_high']-t['window_low']<=.12) if t['pair'] in names else t['window_high']<.075 for t in cs),'改变窗口后组员不稳定')
    h=max(1.5*res,1.15*p['flank'])
    require(r-1.15*h>=a['domain'][0] and r+1.15*h<=a['domain'][1],'两翼数据不足')
    z.update(_evidence(x,y,f,mat,names,r,h))
    require(z['gain'][0]>=.58 and z['gain'][1]<=1.75 and z['raw']<=.50,'局部幅值不符')
    require(z['cross']<=.39 and z['shape']<=.26,'两翼或峰形不一致')
    require(z['omission']>=.40,'移除整组后仍可解释')
    require(z['weakest_removal']>=-.045,'去掉某个成员后明显改善')

    # Co-distinct maxima can be insensitive to exchanges. Keep this explicit.
    blur={k:gaussian_filter1d(val,.28*res/v['step'])for k,val in mat.items()}
    stress=[_spectrum(x,blur,names,r,p['flank']*k)for k in (.8,1.,1.2)]
    require(all(a1>=.075 and b>=.9 and c<=.08 for a1,b,c in stress),'改变展宽后组员不稳')
    z['width_test']=stress
    if alternative is not None:
        pred,other,shells=alternative
        g=geometry_check(shells,u,res,names)
        profile=_evidence(x,y,pred,other,names,r,h)
        z['alternative']=dict(**g,shape=profile['shape'],raw=profile['raw'],omission=profile['omission'])
        require(g['min_weight']>=.07 and g['other_weight']<=.13 and profile['shape']<=.29 and profile['raw']<=.50
                and profile['omission']>=.38 and profile['weakest_removal']>=-.045,'局部结构不能复现峰组')
        for k in (.8,1.,1.2):
            lo,group,other_max=_spectrum(x,other,names,r,p['flank']*k)
            require(lo>=.075 and group>=.90 and other_max<=.08,'局部结构改变候选组')
    z['bounded_width']=bool(result['summary'].get('sratio',1)<=.30 and r-p['flank']<=result['summary'].get('rcut',0))
    if z['bounded_width']:
        # A boundary cannot support a precise width. Permit a group only
        # if its membership and shape survive both wider physical profiles.
        require(width_models is not None,'首峰展宽触界，缺少替代模型')
        z['width_models']=[]
        for sr,pred,other in width_models():
            stats=_evidence(x,y,pred,other,names,r,h)
            lo,group,extra=_spectrum(x,other,names,r,p['flank'])
            z['width_models'].append(dict(sratio=sr,raw=stats['raw'],shape=stats['shape'],
                   cross=stats['cross'],omission=stats['omission'],min_share=lo))
            require(lo>=.08 and group>=.90 and extra<=.08 and stats['shape']<=.26
                    and stats['cross']<=.39 and stats['raw']<=.50 and stats['omission']>=.40
                    and stats['weakest_removal']>=-.045,'峰宽触界且替代展宽不稳定')
        require(len(z['width_models'])==2,'峰宽触界，替代模型不足')
    z['accepted']=True
    z['reason']='多种窗口与展宽下支持同一组，不能独立量化各对'
    p.update(primary=None,status='mixed',support='group',reasons=[z['reason']])
    for i in p['distances']:
        row=a['distances'][i]
        if row['pair'] in names:row['status']='shared' if p.get('pair_gap')==0 else 'merged'
        else:row['status']='review'

def assess(a,view,result,geometry,curve,partials,alternative=None,width_models=None):
    if not a.get('resolution') or not a.get('peaks') or result['settings'].get('source_format')!='cif' or result['settings'].get('radiation')!='X':return
    x,y,f=curve[:,:3].T
    mat={p['pair']:np.asarray(p['y']) for p in partials}
    ids=[]
    for p,obs in zip(a['peaks'],view['rows']):
        if not p.get('radius') or p['observed']>5. or p.get('primary') or obs['id']!=p['id']:continue
        names=[t['pair']for t in p['contributions'] if t['share']>=.10]
        if len(names)<2:continue
        z=p['group']=dict(accepted=False,pairs=names,prior=p['support'])
        try:
            _validate(a,p,z,obs,view,result,x,y,f,mat,geometry,alternative,width_models)
        except Skip as err:z['reason']=str(err)
        if z['accepted']:ids.append(p['id'])
    a['schema']='pair-attribution/4'
    a['group_confirmed']=ids
    a['counts']=dict(Counter(p['status'] for p in a['peaks']))
    a['support_counts']=dict(Counter(p['support'] for p in a['peaks']))
    a['shell_counts']=dict(Counter(p['status']for p in a['distances']))
    a['method']+=' 峰组指给定模型下共同解释一个峰的元素对，不能由此证明每个组员必需。'
