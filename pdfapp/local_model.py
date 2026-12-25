"""Conditional short-range model. Never replace the full-range fitted structure."""
import time
import numpy as np
from .coordinates import _solve
from .site_motion import prepare,check,require,Skip
from .short_range import _window
from .pair_model import _replay,read_structure,_shells

def _stats(y,ref,f,m,w):
    den=float(w[m]@y[m]**2)
    require(den>1e-14,'信号过弱')
    return dict(before=float(np.sqrt(w[m]@(y[m]-ref[m])**2/den)),
                after=float(np.sqrt(w[m]@(y[m]-f[m])**2/den)),norm=den)

def _partial(eng,pairs,reference):
    values={}
    for a,b in pairs:
        for axis,sym in (('i',a),('j',b)):
            eng.selectNone(1,axis)
            eng.selectAtomType(1,axis,sym,True)
        eng.calc()
        values[a+'–'+b]=np.array(eng.getpdf_fit())
    err=float(np.linalg.norm(sum(values.values())-reference)/np.linalg.norm(reference))
    require(err<1.e-5,'短程分波加和不闭合')
    return values,err

def trial(a,view,result,text,config,curve,weight):
    s=result['summary'];config0=result['settings']
    note=a['adaptation']=dict(accepted=False,reason='保留原解')
    try:
        require(not a['proxy'] and config0['source_format']=='cif' and config0.get('radiation')=='X'
                and view.get('window')=='none' and view.get('qmax') and a.get('resolution')
                and 'coordinate_fit' in result.get('fit_strategy',{}),'仅支持变换条件明确的自动单相 X 射线 CIF')
        require(s['atom_count']<=160 and config0['rmax']<=30,'晶胞或计算区间超出局部适配范围')
        x,y,f=curve[:,:3].T
        if weight is None:w=np.ones(len(x))
        else:w=weight
        require(w.shape==x.shape and np.isfinite(w).all() and (w>0).all(),'原始误差列未对齐')
        res=a['resolution'];roi=(x<=6.5+1.e-7)
        require(x[0]<2 and x[-1]>=6.5-1e-7 and np.ptp(x[roi])>=22*res and view['step']<=res/4,'短程独立分辨单元不足')
        peak=_window(x,y,res)
        require(peak is not None,'首峰区间不完整')
        core=abs(x-peak)<=.2;low=x<=5.+1.e-7
        lim=min(2,int(np.ptp(x[roi])/(6*res))-2)
        require(lim>=1,'无法稳定拟合局部坐标')
        st=read_structure(text,config0['rmax'],assume_missing_adp=bool(config0.get('missing_adp_assumption_count')))[0]
        deadline=time.monotonic()+15.
        eng,base,xyz,labels,pairs=_replay(text,result,config,curve)
        modes,links=prepare(st,base,xyz,labels,lim,note)
        bound=max(.50,np.sqrt(s['delta2']),eng.getvar(eng.delta1))
        original_shift=np.asarray(result.get('site_refinement',{}).get('fractional',np.zeros_like(xyz)))@base
        def run(train,machine):
            weights=w.copy()
            if x[train][0]<=x[0]+1e-7:
                # Guard the first peak on training rows only.
                first=_window(x[train],y[train],res)
                if first is not None:
                    mask=train&(abs(x-first)<=.2)
                    ratio=(w[train]@y[train]**2)/max(w[mask]@y[mask]**2,1.e-15)
                    weights[mask]*=1.+.65*min(40.,ratio)
            start,pred,d,ratios=_solve(machine,base,xyz,links,modes,y,weights,train,[],bound,deadline,True,short_prior=True)
            require(np.allclose(start,f,atol=1e-7,rtol=1e-6),'原模型复算不一致')
            ok,g=check(d,links,bound)
            require(ok and g['max_move']<=.05 and g['max_bond_change']<=.07 and
                    np.linalg.norm(d+original_shift,axis=1).max()<=.065,'局部原子位移或键长变化过大')
            require(abs(np.log(ratios[0]))<.209 and abs(np.log(ratios[1]))<.403,'局部尺度或展宽触界')
            return pred,d,ratios,g
        pred,d,ratios,g=run(roi,eng)
        note.update(region=[float(x[0]),float(x[roi][-1])],center=peak,scale_ratio=ratios[0],u_ratio=ratios[1],
                    short=_stats(y,f,pred,roi,w),low=_stats(y,f,pred,low,w),peak=_stats(y,f,pred,core,w),**g)
        for field,ratio,msg in [('short',.99,'短程收益不足 1%'),('low',1.,'低 r 未改善'),('peak',1.,'首峰变差')]:
            require(note[field]['after']<=ratio*note[field]['before'],msg)
        # The reference already used this scan. These are guarded checks of
        # the incremental correction only, not external cross-validation.
        tests=note['tests']=[]
        for seg in np.array_split(np.flatnonzero(roi),3):
            test=np.zeros_like(roi);test[seg]=True
            train=roi&((x<x[seg[0]]-res)|(x>x[seg[-1]]+res))
            require(train.sum()*view['step']>=3.5*(modes.shape[-1]+2)*res,'分段样本不足')
            machine=_replay(text,result,config,curve)[0]
            alt,dd,rr,_=run(train,machine)
            tests.append(dict(lo=float(x[seg[0]]),hi=float(x[seg[-1]]),
                             drift=float(np.linalg.norm(dd-d,axis=1).max()),factors=rr,**_stats(y,f,alt,test,w)))
        def cv(k):
            return float(np.sqrt(sum(t['norm']*t[k]**2 for t in tests)/sum(t['norm']for t in tests)))
        note['check']=dict(before=cv('before'),after=cv('after'))
        require(cv('after')<.998*cv('before') and sum(t['after']<t['before'] for t in tests)>=2
                and all(t['after']<=t['before']*1.03 for t in tests),'分段复核不稳定')
        require(all(t['drift']<=.032 and np.max(abs(np.log(np.array(t['factors'])/ratios)))<.20 for t in tests),'换区间后局部解不稳定')
        pos=(xyz+d@np.linalg.inv(base))%1.
        shells=_shells(eng,base,pos,labels,pairs,5.85,unique=True)
        parts,err=_partial(eng,pairs,pred)
        note.update(accepted=True,reason='局部解通过分段复核，仅用于核对峰组',closure=err,
                    extra_fractional=(d@np.linalg.inv(base)).tolist(),points=np.column_stack((x[roi],y[roi],f[roi],pred[roi])).tolist())
        return pred,parts,shells
    except (Skip,ValueError,RuntimeError,ArithmeticError,IndexError,KeyError,TypeError) as exc:
        note['reason']=str(exc) if isinstance(exc,Skip) else '无法复算短程解'
        if not isinstance(exc,Skip):note['exception']=type(exc).__name__+': '+str(exc)[:90]


def augment(a,v,result,text,config,curve,parts,geometry,observation):
    from copy import deepcopy
    from .groups import assess
    draft=deepcopy(a)
    try:
        weight=None
        if observation is not None:
            idx=np.rint((curve[:,0]-observation[0,0])/result['settings']['rstep']).astype(int)
            require(np.min(idx)>=0 and np.max(idx)<len(observation) and np.allclose(observation[idx,0],curve[:,0],atol=1.e-6,rtol=0),'原始误差列未对齐')
            weight=1./observation[idx,3]**2
        alt=trial(draft,v,result,text,config,curve,weight)
        def wider():
            for sr in (.4,.5):
                eng,_,_,_,pairs=_replay(text,result,config,curve)
                eng.setvar(eng.sratio,sr)
                eng.calc()
                f=np.asarray(eng.getpdf_fit())
                values,_=_partial(eng,pairs,f)
                yield sr,f,values
        assess(draft,v,result,geometry,curve,parts,alt,wider)
        a.update(draft)
        from .width_choice import trial as fit_width, verify
        choice=fit_width(a,v,result,text,config,curve,parts,weight)
        if choice:
            verify(a,v,result,text,geometry,curve,choice,wider)
        from .parameter_check import run as check_parameters
        check_parameters(a,v,result,text,config,curve,parts,geometry,weight)
    except Exception as ex:
        import traceback
        traceback.print_exc()
        a['adaptation']=dict(accepted=False,reason='未能核对峰组，原单峰判断保留',exception=type(ex).__name__)
