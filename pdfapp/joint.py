"""Competing refinement, from the same pre-coordinate seed in every fold."""
import copy,time
from .coordinates import _trial,grade
from .site_motion import Skip,require

def compare(original,chosen,structure,text,data,folds,seeds,curve,ids,w,bands,res,start,anchors):
    plan=chosen['fit_strategy']
    first=plan['coordinate_fit']
    prior_cv=plan.get('cv_rw')
    prior=plan.get('low_r',{}).get('after',{})
    info=dict(accepted=False,baseline_rw=chosen['summary']['rw'],baseline_cv=prior_cv)
    candidate=original['fit_strategy']
    note=candidate['coordinate_fit']
    if anchors:
        # Start each train fold ONLY from its own earlier accepted displacement.
        # No full-data coordinates are inserted into a prefix model.
        require(len(anchors)==4,'缺失前序分段坐标。')
        import numpy as np
        curve=np.asarray(chosen['curves']['fit'])
        candidate['cv_rw']=prior_cv
        candidate['low_r']['after']=copy.deepcopy(prior)
    other=copy.deepcopy(bands)
    note['bands']=[row for mask,row in other]
    for prev,current in zip(first['bands'],note['bands']):
        if anchors:
            current['before']=current['final']=prev['final']
        for k in ('conditional','move','coefficients'):
            if k in prev:current[k]=prev[k]
    try:
        require(bool(prior) and prior_cv is not None,'没有可核验的首峰或留出段。')
        _trial(note,original,structure,text,data,folds,seeds,curve,ids,w,other,res,
               min(start+97,time.monotonic()+30),joint=True,anchors=anchors)
        target=candidate['low_r']['after']
        require(target['rw']<=.998*prior['rw'] and candidate['cv_rw']<prior_cv,
                '与前一解比较，整体或留出收益不足。')
        require(target['peak']<=prior['peak'] and target['low']<=prior['low'],'首峰或低 r 误差回升。')
        require(all(t['final']<=1.02*p['final'] for t,p in zip(note['bands'],first['bands'])),
                '个别区间误差回升。')
        if first['accepted']:
            require(all(t['after']<=1.025*p['after'] for t,p in zip(note['validation'],first['validation'])),
                    '个别留出段误差回升。')
        info.update(accepted=True,reason='采用联合解，首峰、全谱和留出段均通过检查。')
    except Skip as ex:info['reason']=str(ex)
    except (RuntimeError,ValueError,KeyError,TypeError,IndexError,ArithmeticError) as ex:
        import traceback
        traceback.print_exc()
        info.update(reason='联合解不可复算，保留原解。',diagnostic=type(ex).__name__)
    for k in ['scale_ratio','u_ratio','trial_rw','cv_trial','peak_trial','max_move','validation']:
        if k in note:info[k]=note[k]
    if info['accepted']:
        # Keep displayed band and holdout baselines aligned with the original fit.
        for prev,current in zip(first['bands'],note['bands']):
            current['before']=prev['before']
        note.update(reason=info['reason'])
        note['separate']=dict(accepted=first['accepted'],rw=info['baseline_rw'],cv=prior_cv)
        candidate['checks']=plan['checks']
        candidate['checks'][-1].update(accepted=False,reason='已比较单独调坐标与联合解，后者通过验证。')
        for name in ('release_order','fit_parameters','release_stages'):
            candidate[name][-1]='joint_sites'
        candidate['constraints'][-1]='按 %s 联动坐标，同时精修尺度和位移张量公共倍率。固定仪器展宽、占位与晶胞。'%note['group']
        original['settings']['joint_sites']=True
        grade(note,original)
        chosen.clear();chosen.update(original)
        plan=chosen['fit_strategy']
    plan['coordinate_fit']['joint']=info
    plan['checks'].append(dict(step='joint_sites',accepted=info['accepted'],full_rw=info.get('trial_rw'),
                     holdout_rw=info.get('cv_trial'),reason=info['reason']))
