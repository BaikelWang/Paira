"""Model selection for an explicitly supplied, single-phase X-ray structure.

All selection fits are nested by *training* split. The reference spectrum, file
name and manual result never enter the selection. The guards here are development
defaults (see docs/automatic-0.5.3.md), not experimental uncertainties.
"""
from __future__ import annotations

import math
from itertools import product
import numpy as np
from scipy.spatial import cKDTree
from diffpy.structure.spacegroups import get_space_group
from diffpy.structure.symmetryutilities import SymmetryConstraints

from .common import InputError
from .folds import independent
from .refinement import _fit_inputs, _lattice_groups, read_structure, fit

_KEYS = ("scale", "lattice", "adp", "qdamp", "delta2")


def _nearest(structure):
    """Shortest positive pair under periodic boundaries, including self images."""
    pos = np.asarray([a.xyz for a in structure if a.occupancy>0]) % 1.
    if not pos.size:
        return None
    cell = np.asarray(structure.lattice.base)
    bound = min(np.linalg.norm(cell,axis=1))
    # Any shorter image has |fractional component| <= bound*|reciprocal vector|.
    limits = np.ceil(bound*np.linalg.norm(np.linalg.inv(cell),axis=0)-1.e-10).astype(int)
    if np.max(limits)>5:
        return None
    shifts = np.array(list(product(*(range(-n,n+1) for n in limits))))
    pts = ((pos[None,:,:]+shifts[:,None,:])@cell).reshape(-1,3)
    d = float(cKDTree(pts).query(pos@cell,k=2)[0][:,1].min())
    return d if d>.4 else None


def _constraints(structure, system):
    cell = np.array(structure.lattice.abcABG())
    orthogonal = np.allclose(cell[3:],90.,atol=1.e-5,rtol=0)
    uniform = False
    if system == "CUBIC" and (not orthogonal or not np.allclose(cell[:3],cell[0],rtol=1e-5)):
        raise InputError("inconsistent_cell","立方空间群与输入晶胞矛盾，请核对结构文件。")
    if system in {"CUBIC","TETRAGONAL","HEXAGONAL","TRIGONAL"}:
        axes = _lattice_groups(cell,system)
    elif system in {"ORTHORHOMBIC","MONOCLINIC","TRICLINIC"}:
        axes = ((1,),(2,),(3,))
    else:
        axes,uniform = ((1,2,3),),True
    # A full tensor transformation is needed for nonorthogonal settings.
    # Do not approximate those by an equal diagonal constraint.
    groups = []
    if orthogonal and len(structure)<=96 and all(
        np.allclose(a.U,np.eye(3)*a.Uisoequiv,atol=1.e-7) for a in structure):
        name = (getattr(structure,"pdffit",None) or {}).get("spcgr")
        try:
            sg = getattr(structure,"_pdfapp_spacegroup",None)
            if sg is None and name:
                sg = get_space_group(name)
            if sg is not None:
                sym = SymmetryConstraints(sg,structure.xyz,eps=1.e-5)
                for orbit in sym.coremap.values():
                    # Sites with mixed species/occupancy are not merged.
                    same = {(structure[i].element,round(structure[i].occupancy,6)) for i in orbit}
                    if len(same)!=1 or any(structure[i].occupancy<=0 for i in orbit):
                        return axes, uniform, []
                    groups.append([i+1 for i in sorted(orbit)])
        except (ValueError,TypeError,IndexError,KeyError,ArithmeticError):
            groups=[]
    if (len(groups)>3 or sorted(j for g in groups for j in g)!=list(range(1,len(structure)+1))):
        groups=[]
    return axes,uniform,groups


def _folds(data, settings):
    """Train on expanding prefixes and score *disjoint* subsequent bands.

    Held-out intensities, their uncertainties, and the guard points are removed
    before calling the optimizer. A dummy signal with negligible weight keeps
    the exact same uniformly spaced PDFfit2 calculation grid in every trial.
    """
    r=data[:,0]
    lo,hi=settings["rmin"],settings["rmax"]
    stop = (r>=lo-1.e-7)&(r<=hi+1.e-7)&(r>0)
    res = np.pi/settings["qmax"] if settings["qmax"]>0 else 0.
    gap = max(2*settings["rstep"],res)
    folds=[]
    if not res or hi-lo < max(6.,30*gap):
        return [],gap
    for k in (2,3,4):
        cut = lo+(hi-lo)*k/5
        upper = lo+(hi-lo)*(k+1)/5
        use = stop & (r<=cut+1.e-9)
        test = stop & (r>=cut+gap-1.e-9) & (r<=upper+1.e-9)
        if use.sum()<20 or test.sum()<8 or not np.any(data[test,1]) or not np.any(data[use,1]):
            return [],gap
        # Normalize the training weights by a common factor only.
        x=np.zeros((len(data),4))
        x[:,0]=r
        x[use,1]=data[use,1]
        x[:,3]=1.e12
        x[use,3]=1.
        if data.shape[1]==4 and np.any(data[:,3]):
            x[use,3]=data[use,3]/np.median(data[use,3])
        folds.append((x,use,test))
    return folds,gap


def _physical(result, nearest):
    s=result["summary"]
    ratios=[s[v]/a for v,a in zip("abc",result["initial_cell"][:3])]
    if not (0<s["scale"] and 0<=s["qdamp"]<=.4 and 0<=s["delta2"]<=15 and
            min(ratios)>=.9 and max(ratios)<=1.1):
        raise InputError("physical","比例、晶轴、阻尼或相关运动参数越界。")
    values=s.get("u_iso_groups",[s["u_iso"]] if "u_iso" in s else [])
    if any(not (0<u<=.2) for u in values):
        raise InputError("physical","位移参数不在自动试配允许的正值范围内。")
    if s["delta2"]>0 and nearest and s["delta2"]>=(nearest*min(ratios))**2:
        raise InputError("width","最近邻峰宽不满足正值条件。")


def select_model(pdf_text, structure_text, config, *, estimate_qdamp, expanded_catalog=False):
    import time
    started=time.monotonic()
    data,weighted,settings,requested = _fit_inputs(pdf_text,config)
    # A nonzero number can be the demo's refinable seed. A value from
    # the instrument header (estimate_qdamp=False) always takes priority.
    try_damping = estimate_qdamp and (settings["qdamp"]==0 or requested["qdamp"])
    parsed=read_structure(structure_text,settings["rmax"],assume_missing_adp=True)
    structure,_,_,system,_ = parsed
    if expanded_catalog:
        # The frozen fully expanded STRU uses P1. Never infer independent axes
        # or sites from that placeholder. Tie all equivalent atoms conservatively.
        axes,uniform,groups=((1,2,3),),True,[]
        by_species={}
        for index,atom in enumerate(structure,1):
            by_species.setdefault(atom.element,[]).append(index)
        if (len(by_species)<=3 and len(structure)<=96 and
            np.allclose(structure.lattice.abcABG()[3:],90.,atol=1.e-5,rtol=0) and
            all(np.allclose(a.U,np.eye(3)*a.Uisoequiv,atol=1.e-7) for a in structure) and
            all(np.ptp([structure[i-1].Uisoequiv for i in indices])<1e-7
                for indices in by_species.values())):
            groups=list(by_species.values())
    else:
        axes,uniform,groups=_constraints(structure,system)
    # Fully expanded structures lacking reliable displacement data are a
    # special case. Preserve metric ratios, without asserting a space group.
    pooled=False
    if (not expanded_catalog and system=="TRICLINIC" and parsed[2]=="cif"
            and getattr(getattr(structure,"_pdfapp_spacegroup",None),"number",None)==1
            and 4<=len(structure)<=96 and parsed[4]==len(structure)
            and all(a.occupancy==1 for a in structure)):
        sites={}
        for i,atom in enumerate(structure,1):
            sites.setdefault(atom.element,[]).append(i)
        cell=np.array(structure.lattice.abcABG())
        equal=any(abs(cell[i]-cell[j])<1.e-6 for i,j in [(0,1),(1,2),(0,2)])
        if equal and 2<=len(sites)<=3:
            axes,uniform,groups=((1,2,3),),True,list(sites.values())
            pooled=True
    elements={str(a.element).capitalize() for a in structure}
    rb=structure.lattice.recbase
    metric=(rb.T@rb)/np.outer(np.linalg.norm(rb,axis=0),np.linalg.norm(rb,axis=0))
    # Even if a molecular CIF holds anisotropic U tensors, keep the cell fixed.
    molecular=(not expanded_catalog and parsed[2]=="cif" and 8<=len(structure)<=96
               and {"C","H"}<=elements and elements<={"C","H","N","O","S","P","F","Cl","Br"}
               and all(a.occupancy==1 for a in structure))
    if molecular and not all(a.Uisoequiv>0 and np.allclose(a.U,a.Uisoequiv*metric,atol=1.e-7) for a in structure):
        groups=[]
    elif molecular:
        # No unrestricted strain of molecules at fixed fractional coordinates.
        # Test a pooled isotropic width under the existing held-out criterion.
        groups=[list(range(1,len(structure)+1))]
        pooled=True
    nearest=_nearest(structure)
    meta=getattr(structure,"pdffit",{}) or {}
    if meta.get("delta2",0) and not settings["delta2"]:
        settings["delta2"]=float(meta["delta2"])
    if meta.get("delta1",0) and settings["delta2"]:
        raise InputError("overlap_delta","结构中同时给出 δ₁ 和 δ₂，请先选择一种相关运动模型。")
    if not all(np.all(np.isfinite(a.U)) and np.linalg.eigvalsh(a.U).min()>=-1.e-8 for a in structure):
        raise InputError("invalid_adp","位移张量存在负特征值或非有限值，请检查结构。")
    if not any(a.occupancy>0 for a in structure):
        raise InputError("empty_phase","所有原子占位均为零。")
    folds,gap=_folds(data,settings)
    r=data[:,0]
    dr=settings["rstep"]
    uncertainty=data[:,3] if weighted else np.ones(len(data))
    checks=[]
    release=["scale"]
    intervals=[[float(r[test][0]),float(r[test][-1])] for _,_,test in folds]
    def run(keys,obs,prev):
        flags={key:key in keys for key in _KEYS}
        def one(params,model,seed):
            return fit(pdf_text,structure_text,config,
                       _prepared=(obs,weighted if obs is data else True,model,params),
                       uniform_lattice=uniform,assume_missing_adp=True,
                       _auto={"structure":parsed,"seed":seed,"groups":groups,"axes":axes,"pooled":pooled})
        try:
            return one(flags,settings,prev)
        except InputError as exc:
            # A short train fold can be insensitive to the damping derivative
            # near zero. Keep the fold's own previous Qdamp, solve the width
            # first, then re-release Qdamp. No full-scan values enter a fold.
            if not (not expanded_catalog and pooled and flags["delta2"] and flags["qdamp"]
                    and "singular" in str(exc.__cause__).lower() and prev.get("qdamp",0)>0):
                raise
            locked=one(dict(flags,qdamp=False),dict(settings,qdamp=prev["qdamp"]),prev)
            _physical(locked,nearest)
            try:
                refined=one(flags,settings,locked["summary"])
                _physical(refined,nearest)
                refined["summary"]["damping_retry"]="reopened"
                return refined
            except InputError:
                locked["summary"]["damping_retry"]="kept"
                return locked
    def skip(step,reason):
        checks.append(dict(step=step,accepted=False,reason=reason))
    def evaluate(keys,parent,step):
        entry=dict(step=step,accepted=False)
        checks.append(entry)
        prev=parent["seeds"] if parent else [{} for _ in range(len(folds)+1)]
        dof=1+(len(axes) if "lattice" in keys else 0)+(len(groups) if "adp" in keys else 0)
        dof+=int("qdamp" in keys)+int("delta2" in keys)
        entry["free_count"]=dof
        if parent and folds and (r[folds[0][1]][-1]-r[folds[0][1]][0]) < 4*dof*max(dr,np.pi/settings["qmax"]):
            entry["reason"]="训练区的有效分辨单元过少，保留较简模型。"
            return None
        # For long data or many sites the HTTP fit worker is an isolated process group.
        parallel = expanded_catalog or len(structure) >= 32 or len(data) >= 8000
        trials=independent(run,keys,data,folds,prev,parallel)
        try:
            full=next(trials)
            _physical(full,nearest)
            entry["full_rw"]=full["summary"]["rw"]
            if parent and entry["full_rw"]>=parent["entry"]["full_rw"]-1.e-10:
                entry["reason"]="全窗 Rw 未改善。"
                return None
            seeds=[full["summary"]]
            sums=np.zeros((2,2))
            scores=[]
            for j,(x,use,test) in enumerate(folds):
                trained=next(trials)
                _physical(trained,nearest)
                seeds.append(trained["summary"])
                if trained["summary"].get("damping_retry"):
                    entry.setdefault("retry_folds",[]).append([j+1,trained["summary"]["damping_retry"]])
                curve=np.asarray(trained["curves"]["fit"])
                ids=np.rint((curve[:,0]-r[0])/dr).astype(int)
                if not np.allclose(r[ids],curve[:,0],atol=1.e-6):
                    raise InputError("grid","训练和验证网格无法对齐。")
                for side,mask in enumerate((use,test)):
                    m=mask[ids]
                    pick=ids[m]
                    if len(pick)!=mask.sum():
                        raise InputError("grid","训练或验证区间缺少网格点。")
                    obs=data[pick,1]
                    dy=uncertainty[pick]
                    err=(obs-curve[m,2])/dy
                    num,den=err@err,(obs/dy)@(obs/dy)
                    if den<=0 or not np.isfinite(num+den):
                        raise InputError("weight","验证区信号或权重无效。")
                    sums[side]+=(num,den)
                    if side: scores.append(float(np.sqrt(num/den)))
            if folds:
                entry.update(training_rw=float(math.sqrt(sums[0,0]/sums[0,1])),
                             holdout_rw=float(math.sqrt(sums[1,0]/sums[1,1])),fold_rw=scores)
            if parent:
                p=parent["entry"]
                if entry["training_rw"]>p["training_rw"]+1.e-8:
                    entry["reason"]="训练区合并 Rw 上升。"
                elif entry["holdout_rw"]>=.98*p["holdout_rw"]:
                    entry["reason"]="合并留出 Rw 的相对改善不足 2%。"
                elif sum(b<a for a,b in zip(p["fold_rw"],scores))<2 or scores[-1]>p["fold_rw"][-1]*1.05:
                    entry["reason"]="改善区段少于两段或最远段恶化超过 5%。"
                if entry.get("reason"):
                    return None
            return dict(keys=keys,full=full,seeds=seeds,entry=entry)
        except InputError as e:
            entry["reason"]=e.message
            if not parent: raise
            return None
        finally:
            trials.close()
    def choose(best,attempts):
        valid=[row for row in attempts if row is not None]
        if not valid:return best
        win=min(valid,key=lambda a:a["entry"]["holdout_rw"])
        for row in valid:
            entry=row["entry"]
            if row is win:
                entry.update(accepted=True,reason="全窗和分段验证通过。")
                release.extend(k for k in row["keys"] if k not in release)
            else:
                entry.update(reason="优先释放合并留出 Rw 更低的参数，再复试本项。")
        return win

    try:
        best=evaluate(["scale"],None,"baseline")
    except InputError:
        if not folds:raise
        folds=[]; intervals=[]; checks.clear()
        best=evaluate(["scale"],None,"baseline")
    best["entry"].update(accepted=True,reason="先校正整体强度比例。")
    reference=np.asarray(best["full"]["curves"]["fit"])
    baseline=best["entry"]["full_rw"]
    if folds:
        if molecular:
            skip("lattice","分子结构固定输入晶胞，避免任意伸缩分子内键长。")
        else:
            best=choose(best,[evaluate(best["keys"]+["lattice"],best,"lattice")])
        pool=[]
        if groups:pool.append("adp")
        else:skip("adp","缺乏安全的等价位移分组，保留结构中的位移张量。")
        if try_damping:pool.append("qdamp")
        else:skip("qdamp","沿用已有 Qdamp，不重复估计。")
        while pool:
            options=[evaluate(best["keys"]+[key],best,key) for key in pool]
            winner=choose(best,options)
            if winner is best:
                if len(pool)==2:
                    best=choose(best,[evaluate(best["keys"]+pool,best,"adp+qdamp")])
                break
            best=winner
            pool=[k for k in pool if k not in release]
        if not molecular and "lattice" not in release and len(release)>1:
            best=choose(best,[evaluate(best["keys"]+["lattice"],best,"lattice")])
        if not groups:
            skip("delta2","缺乏安全的位移分组，不单独放开 δ₂。")
        elif meta.get("delta1",0)!=0 or settings["delta2"]!=0:
            skip("delta2","已有相关运动设定，不叠加自动相关运动项。")
        elif not nearest or not settings["rmin"]+gap<nearest<r[folds[0][1]][-1]-gap:
            skip("delta2","首个近邻峰不完整，固定 δ₂。")
        elif "adp" not in release:
            # A CIF placeholder U can mask the benefit of refining U alone.
            # Test the coupled width model against the accepted simpler one.
            best=choose(best,[evaluate(best["keys"]+["adp","delta2"],best,"adp+delta2")])
        else:
            best=choose(best,[evaluate(best["keys"]+["delta2"],best,"delta2")])
    result=best["full"]
    names=["=".join("abc"[i-1] for i in group) for group in axes]
    reasons=["前序试配固定坐标，全程固定占位、晶胞角和 Qbroad。",
             ("等比缩放三轴。" if uniform else "晶轴约束为 "+"、".join(names)+"。")
             if "lattice" in release else "固定输入晶格。"]
    if "adp" in release and molecular:
        reasons.append("分子内各位点共用一个有效各向同性位移参数，仅作为峰宽近似。")
    elif "adp" in release:
        desc=["U%d 对应 %s 位点 %s"%(i+1,structure[g[0]-1].element,",".join(map(str,g))) for i,g in enumerate(groups)]
        reasons.append(("同元素共用各向同性位移，" if expanded_catalog or pooled else "等价位点共用各向同性位移，")+"，".join(desc)+"。")
    else:reasons.append("固定位移参数。")
    if "delta2" in release:
        joint=best["entry"]["step"]=="adp+delta2"
        reasons.append(("Uiso 与 δ₂ 联合试配通过，" if joint else "δ₂ 在位移参数之后释放，")+"检查最近邻峰宽为正。")
        result["warnings"].append("δ₂ 依赖低 r 近邻峰，只在当前模型和区间内解释。")
    if not folds:result["warnings"].append("缺少足够的分段验证范围或 Qmax，保守地只调整比例。")
    if try_damping and "qdamp" not in release:
        result["warnings"].append("未获得可靠的仪器阻尼估计，请用同几何标样校验。")
    if molecular:
        reasons.append("按含碳氢的分子结构试配，固定输入晶胞、键几何及占位。")
    elif pooled:
        reasons.append("P1 展开坐标且全部位移参数缺失。保留输入轴比，按元素试配各向同性位移，以分段留出结果决定是否采用。此阶段未推断新空间群。")
    result["fit_strategy"]=dict(pooled_metric=pooled,molecular=molecular,mode="automatic",policy="blocked_v1",fit_parameters=list(release),
        checks=checks,baseline_rw=baseline,release_order=release,
        release_stages=["scale" if check["step"]=="baseline" else check["step"] for check in checks if check["accepted"]],
        fold_ranges=intervals,gap=float(gap),
        cv_rw=best["entry"].get("holdout_rw"),nearest_pair=nearest,constraints=reasons,
        adp_groups=groups if "adp" in release else [],system=system,heldout_origin="same_scan_forward")
    if not expanded_catalog and parsed[2]=="cif" and len(elements)>1:
        from .short_range import refine
        if any(t.get("retry_folds") for t in checks) or result["summary"].get("damping_retry"):
            reasons.append("联合试配出现奇异矩阵，先固定本段的 Qdamp 求解相关运动，再尝试联合释放。")
        refine(result,structure_text,data,weighted,folds,best["seeds"],reference)
        from .coordinates import refine as refine_sites
        refine_sites(result,structure,structure_text,data,weighted,folds,best["seeds"],started)
    return result
