"""Conditional overlap diagnostics. Nothing here infers site occupancies from G(r)."""
from itertools import combinations
import numpy as np


def _rms(a):
    return float(np.sqrt(np.mean(a*a)))


def _remove_line(mesh, signals):
    """Project out one intercept and one slope from each column of a local trace."""
    t=mesh-mesh.mean()
    return signals-signals.mean(axis=0)-np.outer(t,t@signals/(t@t))


def _stress(x,obs,calc,parts,p,noise,res):
    # Reallocate the same amount of peak contrast between two calculated
    # profiles while keeping their combined positive contrast fixed. Compare
    # the change of shape with the original fit residual in this same window.
    r,w=p["model"],p["flank"]
    s=(abs(x-r)<=w*1.2+1.e-10)
    if s.sum()<7:
        return []
    names=[t["pair"] for t in p["contributions"] if t["share"]>=.05]
    if len(names)<2:
        return []
    c={t["pair"]:t["contrast"] for t in p["contributions"]}
    pos=sum(max(0.,v) for v in c.values())
    signals=np.column_stack([obs[s],calc[s]]+[parts[k][s]*pos/c[k] for k in names])
    profiles=_remove_line(x[s],signals)
    error=_rms(profiles[:,0]-profiles[:,1])
    floor=max(.02*_rms(profiles[:,1]),noise,1.e-12)
    budget=max(error,floor)
    tests=[]
    for i,j in combinations(range(len(names)),2):
        a,b=names[i],names[j]
        y,z=profiles[:,2+i],profiles[:,2+j]
        separation=_rms(y-z)
        moved=min(.10,c[a]/pos)
        diff=moved*separation
        corr=float(np.clip(y@z/max(np.linalg.norm(y)*np.linalg.norm(z),1.e-30),-1,1))
        bound=budget/max(separation,1.e-15)
        # A sensitivity range, not a fit, not a confidence interval.
        tests.append(dict(donor=a,receiver=b,moved=moved,change=diff,residual=error,
                          budget=budget,noise_floor=floor,ratio=diff/budget,correlation=corr,
                          low=max(0.,c[a]/pos-bound),high=min((c[a]+c[b])/pos,c[a]/pos+bound),
                          limited=bool(diff<=budget or abs(corr)>.985 or np.ptp(x[s])<3*res)))
    return sorted(tests,key=lambda t:(t["donor"]!=names[0],t["receiver"]!=names[1],t["ratio"]))


def evaluate(report,curve,partials,view,result):
    from .attribution import _contrast
    report["schema"]="pair-attribution/2"
    report["occupancy"]="输入模型满占位，未独立验证有序度"
    report["assumed_adp"]=int(result.get("settings",{}).get("missing_adp_assumption_count",0))
    report["pooled_metric"]=bool(result.get("fit_strategy",{}).get("pooled_metric"))
    report["method"]=("按同一结构对比取窗 ±20% 的模型正向份额。局部交换保持总起伏不变，"
                      "扣除常数及线性斜率，比较峰形变化与实测拟合残差、噪声及模型形状 RMS 的 2% 中的最大值。"
                      "只检验敏感性，不代表置信区间、占位率或实验分波。")
    x,y,total=curve[:,0],curve[:,1],curve[:,2]
    names=[t["pair"] for t in partials]
    mat=np.array([t["y"] for t in partials])
    parts=dict(zip(names,mat))
    resolution=report["resolution"]
    for p in report["peaks"]:
        p["support"]="unassigned"
        if not p["contributions"]:
            # A purely geometric neighbour may be useful when the local
            # model fails. Never give it a fitted percentage or change status.
            if p["observed"] is not None and p["status"]=="unmatched":
                nearest=[s for s in report["distances"] if abs(s["r"]-p["observed"])<=resolution]
                p["geometry_candidates"]=sorted({s["pair"] for s in nearest})
                if p["geometry_candidates"]:
                    p["reasons"].append("仅几何邻近，不能归属或分配比例（"+"、".join(p["geometry_candidates"])+"）")
            continue
        r,w=p["model"],p["flank"]
        shares=[]
        for factor in (.8,.9,1.,1.1,1.2):
            vec=np.maximum(_contrast(x,mat,r,w*factor),0.)
            if vec.sum()>0:
                shares.append(vec/vec.sum())
        for term in p["contributions"]:
            col=names.index(term["pair"])
            vals=[float(v[col]) for v in shares] or [0.]
            term.update(window_low=min(vals),window_high=max(vals))
        shells=[report["distances"][j] for j in p["distances"]]
        relevant=[t for t in p["contributions"] if t["share"]>=.05]
        labels={t["pair"] for t in relevant}
        neighbors=[s for s in shells if s["pair"] in labels]
        spacing=min((abs(a["r"]-b["r"]) for a,b in combinations(neighbors,2)
                     if a["pair"]!=b["pair"]),default=None)
        tests=_stress(x,y,total,parts,p,float(view.get("noise") or 0),resolution)
        p["exchange"]=tests
        p["pair_gap"]=spacing
        missing=bool(labels-{s["pair"] for s in neighbors})
        unstable=any(t["window_high"]-t["window_low"]>.15 for t in relevant)
        mixed=len(relevant)>1
        bound=(result.get("summary",{}).get("sratio",1)<=.30 and
               p["model"]-p["flank"]<=result["summary"].get("rcut",0))
        guard=(bound or missing or unstable or p["status"]=="review" or report["proxy"])
        if bound:
            p["reasons"].append("短程峰宽比例触及试算下界，需复核")
        if guard:
            p["support"]="review"
            if missing:
                p["reasons"].append("部分正向分波缺少近旁的结构距离")
            if unstable:
                p["reasons"].append("取窗改变份额超过 15 个百分点")
        elif mixed:
            unresolved=(spacing is None or spacing<resolution or not tests
                        or any(t["limited"] for t in tests))
            p["support"]="inseparable" if unresolved else "sensitive"
        else:
            p["support"]="conditional"
        if mixed or guard:
            if not guard and p["status"]=="single":
                p["status"]="mixed"
            if guard:
                p["status"]="review"
            p["primary"]=None
            for s in shells:
                if s["status"] in ("visible","proxy"):
                    s["status"]="review" if guard else "merged"
        if p["support"]=="inseparable":
            p["reasons"].append("只支持合并判读，不能从该峰独立定量各对")
        if p["support"]=="sensitive":
            p["reasons"].append("局部形状对比例敏感，仍需独立对比验证")
    from collections import Counter
    report["support_counts"]=dict(Counter(p["support"] for p in report["peaks"]))
