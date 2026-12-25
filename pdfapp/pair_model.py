"""Model-only evidence for an already completed, single-phase X-ray fit."""

from itertools import combinations_with_replacement, product
import math
import re

import numpy as np
from diffpy.pdffit2 import PdfFit
from diffpy.structure import Lattice

from .refinement import read_structure


_L2_LIMIT = 1e-5
_MERGE = 1e-4  # Å, geometric shell tolerance, unrelated to peak resolution


class _Unavailable(ValueError):
    pass


def _require(ok, message):
    if not ok:
        raise _Unavailable(message)


def _replay(structure_text, result, config, curve):
    """Restore full-precision fit variables; save_struct_string rounds them."""
    s, cfg = result["summary"], result["settings"]
    _require(cfg["radiation"] == "X", "仅支持单相 X 射线模型。")
    lo, hi, q = cfg["effective_rmin"], cfg["rmax"], cfg["qmax"]
    _require(0 < lo < hi <= 60 and 0 <= q <= 60 and s["scale"] > 0
             and 0 <= s["qdamp"] <= .4 and 0 <= s["qbroad"] <= .4
             and 0 <= s["delta2"] <= 15, "模型参数越界。")
    # Termination ripples depend on the original grid outside pdfrange.
    grid = cfg.get("model_grid") or config.get("model_grid")
    first, last, n = grid if grid is not None else (curve[0, 0], curve[-1, 0], len(curve))
    _require(0 < first < last <= 200 and 20 <= len(curve) <= n <= 20000
             and int(n) == n and first <= lo + 1e-7 and hi <= last + 1e-7
             and np.isclose((last-first)/(n-1), cfg["rstep"], rtol=.004, atol=2e-6),
             "原始计算网格缺失或超出范围。")
    structure, encoded, _, _, assumed = read_structure(
        structure_text, hi, assume_missing_adp=bool(cfg.get("missing_adp_assumption_count")))
    _require(assumed == cfg.get("missing_adp_assumption_count", 0) and
             len(structure) == s["atom_count"], "结构与精修记录不符。")
    meta = getattr(structure, "pdffit", None) or {}
    _require(list(meta.get("ncell", [1]*3)[:3]) == [1]*3, "暂不处理 STRU 多晶胞设置。")
    cell = [s[k] for k in ("a", "b", "c", "alpha", "beta", "gamma")]
    _require(min(cell[:3]) >= 1 and np.isfinite(cell).all(), "精修晶胞无效。")
    base = Lattice(*cell).base
    types = list(dict.fromkeys(str(a.element).capitalize() for a in structure))
    pairs = list(combinations_with_replacement(types, 2))
    cost = (len(structure)**2 * (4*math.pi/3) * (hi+min(cell[:3]))**3
            / abs(np.linalg.det(base)) * len(pairs))
    _require(len(types) <= 6 and len(pairs)*len(curve) <= 100000
             and np.linalg.cond(base) < 100 and cost <= 19000000,
             "暂支持最多 6 种元素且计算量受限，请缩短拟合区间或简化结构。")
    engine = PdfFit(create_intro=False)
    engine.read_struct_string(encoded, "input")
    engine.alloc("X", q, s["qdamp"], float(first), float(last), int(n))
    atoms = [x.capitalize() for x in engine.get_atoms()]
    _require(engine.num_phases() == 1 and atoms == [a.element.capitalize() for a in structure]
             and all(re.fullmatch("[A-Z][a-z]?", t) and
                     0 < engine.get_scat("X", t) < math.inf for t in types),
             "原子类型或 X 射线散射权重无法确认。")
    for i, value in enumerate(cell, 1):
        engine.setvar(engine.lat(i), value)
    for var, key in ((engine.pscale, "scale"), (engine.delta2, "delta2"),
                     (engine.qbroad, "qbroad")):
        engine.setvar(var, s[key])
    if "sratio" in s:
        _require(.3<=s["sratio"]<=1 and 0<s["rcut"]<hi and not s["delta2"],"短程参数不在核查范围内。")
        engine.setvar(engine.rcut,s["rcut"])
        engine.setvar(engine.sratio,s["sratio"])
    indices = list(range(1, len(atoms)+1))
    if cfg["refine_adp"]:
        groups = result.get("fit_strategy", {}).get("adp_groups") or [indices]
        us = s["u_iso_groups"] if "u_iso_groups" in s else [s["u_iso"]]
        _require(len(groups) == len(us) and sorted(i for g in groups for i in g) == indices
                 and all(0 < u < math.inf for u in us), "位移参数或位点分组不完整。")
        for group, u in zip(groups, us):
            for i in group:
                for var in (engine.u11, engine.u22, engine.u33):
                    engine.setvar(var(i), u)
                if result.get("fit_strategy",{}).get("pooled_metric"):
                    tensor=structure[i-1].U/structure[i-1].Uisoequiv
                    for k,l,var in [(0,1,engine.u12),(0,2,engine.u13),(1,2,engine.u23)]:
                        engine.setvar(var(i),float(u*tensor[k,l]))
    if "tensor_factor" in s:
        factor=s["tensor_factor"]
        _require(not cfg["refine_adp"] and .65<=factor<=1.55,"联合位移缩放无效。")
        for i in indices:
            for v in (engine.u11,engine.u22,engine.u33,engine.u12,engine.u13,engine.u23):
                engine.setvar(v(i),engine.getvar(v(i))*factor)
    if "profile_U" in s:
        u=s["profile_U"]
        _require(.24<u<2.6 and not cfg["refine_adp"],"位移展宽复核失败")
        for i in indices:
            for var in (engine.u11,engine.u22,engine.u33,engine.u12,engine.u13,engine.u23):
                engine.setvar(var(i),engine.getvar(var(i))*u)
    # A vanished peak can leave a perfectly additive baseline. Require
    # positive displacement tensors as read back from the replayed model.
    for i in indices:
        a, b, c, d, e, f = [engine.getvar(var(i)) for var in (
            engine.u11, engine.u22, engine.u33, engine.u12, engine.u13, engine.u23)]
        _require(np.linalg.eigvalsh([[a,d,e], [d,b,f], [e,f,c]]).min() > 0,
                 "位移张量非正定，请核对缺失或为零的 ADP。")
    xyz = np.array([[engine.getvar(f(i)) for f in (engine.x, engine.y, engine.z)]
                    for i in indices]) % 1.
    change=result.get("site_refinement")
    if change:
        import hashlib
        delta=np.asarray(change['fractional'],float)
        _require(change['source']==hashlib.sha256(structure_text.encode()).hexdigest() and
                 delta.shape==xyz.shape and np.isfinite(delta).all() and
                 np.max(np.linalg.norm(delta@base,axis=1))<=.0651,'坐标与原始模型不匹配。')
        xyz=xyz+delta
        for j,row in enumerate(xyz,1):
            for var,val in zip((engine.x,engine.y,engine.z),row):engine.setvar(var(j),float(val))
        xyz=xyz%1.
    d1, d2 = engine.getvar(engine.delta1), s["delta2"]
    _require(0 <= d1 <= 15 and not (d1 and d2), "δ₁、δ₂ 设定超出核查范围。")
    # Follow the automatic fit's conservative width criterion, without
    # relying on Qbroad compensation for a nonpositive intrinsic width.
    bound = max(.4, d1, math.sqrt(d2))
    shifts = _translations(base, bound, len(atoms))
    for point in xyz:
        delta = (xyz-point)[:, None, :] + shifts
        d = np.linalg.norm(delta @ base, axis=2)
        _require(np.count_nonzero(d <= bound) == 1,
                 "存在重合、过近位点或近邻峰宽不满足正值条件，需核对结构和相关运动参数。")
    # getR may round the upper endpoint down by an ulp. PDFfit2 rejects
    # even that tiny excursion beyond the interval allocated above.
    engine.pdfrange(1, max(float(first), lo), min(float(last), hi))
    return engine, base, xyz, atoms, pairs


def _translations(base, cutoff, n):
    # Each fractional difference lies in (-1,1). A Cartesian displacement
    # within cutoff has |fractional component k| <= cutoff * |reciprocal k|.
    limits = np.ceil(cutoff*np.linalg.norm(np.linalg.inv(base), axis=0)).astype(int)
    _require(np.max(limits) <= 12 and np.prod(2*limits+1)*n**2 <= 2000000,
             "周期近邻枚举超出上限。")
    return np.array(list(product(*(range(-k, k+1) for k in limits))))


def _shells(engine, base, xyz, atoms, pairs, cutoff, *, unique=False):
    """Directed neighbors per central atom, averaged over all sites of its type."""
    sites = range(1, len(atoms)+1)
    _require(all(engine.getvar(engine.occ(i)) == 1.0 for i in sites),
             "存在非满占位，未推定局部占位关联。")
    _require(not engine.getvar(engine.spdiameter) and not engine.getvar(engine.stepcut),
             "有限尺寸包络不能确定表面配位。")
    shifts = _translations(base, cutoff, len(atoms))
    kinds = np.asarray(atoms)
    rows = []
    for a, b in pairs:
        left, right = xyz[kinds == a], xyz[kinds == b]
        delta = right[None, :, :] - left[:, None, :]
        d = np.linalg.norm((delta.reshape(-1, 1, 3) + shifts) @ base, axis=2)
        d = np.sort(d[(d >= .4) & (d <= cutoff+1e-9)])
        # Anchor at the first member to prevent chaining nearby shells.
        i = 0
        while i < len(d):
            j = int(np.searchsorted(d, d[i]+_MERGE, side="right"))
            radius = float(d[i:j].mean())
            rows.append(dict(pair=f"{a}–{b}", r=radius, count=(j-i)/len(left)))
            if unique:
                rows[-1]['x_weight']=float((j-i)*(2 if a!=b else 1)*engine.get_scat("X",a)*engine.get_scat("X",b)/radius)
            if not unique and a != b:
                rows.append(dict(pair=f"{b}–{a}", r=radius, count=(j-i)/len(right)))
            _require(len(rows) <= (8192 if unique else 500), "壳层过密，无法简明展示。")
            i = j
    return sorted(rows, key=lambda row: row["r"])


def model_evidence(structure_text, result, config, view=None, observation=None):
    """Optional evidence. No fit mutation, rescaling, interpolation or residual partial."""
    out = dict(shells=[], partials=[], relative_l2=None, note="")
    try:
        curve = np.asarray(result["curves"]["fit"], dtype=float)
        _require(curve.ndim == 2 and curve.shape[1] == 4 and np.isfinite(curve).all(),
                 "精修网格或模型曲线无效。")
        norm = float(np.linalg.norm(curve[:, 2]))
        _require(0 < norm < math.inf, "模型总曲线为零或无效。")
        engine, base, xyz, atoms, pairs = _replay(structure_text, result, config, curve)
        total = np.zeros(len(curve))
        parts = []
        for a, b in pairs:
            # PDFfit2 includes both orders of a cross term with a single selection.
            for axis, symbol in (("i", a), ("j", b)):
                engine.selectNone(1, axis)
                engine.selectAtomType(1, axis, symbol, True)
            engine.calc()
            r = np.asarray(engine.getR())
            y = np.asarray(engine.getpdf_fit())
            _require(r.shape == y.shape == total.shape and np.isfinite(y).all()
                     and np.allclose(r, curve[:, 0], atol=1e-9, rtol=0),
                     "分波与精修网格不符或出现非有限值。")
            parts.append(dict(pair=f"{a}–{b}", y=y.tolist()))
            total += y
        error = float(np.linalg.norm(total-curve[:, 2])/norm)
        _require(math.isfinite(error), "分波重构误差无效。")
        out["relative_l2"] = error
        _require(error <= _L2_LIMIT, "分波之和与精修模型相对 L2 差超过 10⁻⁵，请核对原始网格与模型参数。")
        out["partials"] = parts
        out["note"] = ("PDFfit2 单相 X 射线模型分波沿用精修散射权重和网格，异种对含正反两向、只计一次。"
                       "重构检验只核对加和，不确认物相。")
        if view is not None:
            try:
                from .attribution import assign
                radius = min(20., float(curve[-1, 0]), view["limits"][1])
                # A dense tail must not discard the entire first-shell result.
                # Retry only complete, shorter ranges. Never truncate an element pair list.
                for limit in dict.fromkeys(min(radius,h) for h in (20.,16.,12.,8.,6.,4.)):
                    try:
                        distances = _shells(engine, base, xyz, atoms, pairs, limit, unique=True)
                    except _Unavailable as exc:
                        if "上限" in str(exc) or "过密" in str(exc):
                            continue
                        raise
                    if limit <= curve[0,0]:
                        break
                    report = assign(view, out, distances, result, structure_text, limit)
                    if limit < radius:
                        report["range_note"] = "距离表过密，完整核查至 %g Å，后段不作归属。" % limit
                    out["attribution"] = report
                    if report.get('peaks') and limit>=5.85:
                        from .local_model import augment
                        augment(report,view,result,structure_text,config,curve,parts,distances,observation)
                    break
                else:
                    raise _Unavailable("距离表过密，请缩短拟合区间。")
                if "attribution" not in out:
                    raise _Unavailable("距离表与精修区间没有可用交集。")
            except _Unavailable as exc:
                out["attribution"] = dict(reason=str(exc))
            except Exception as exc:
                import traceback
                traceback.print_exc()
                out["attribution"] = dict(reason="未完成逐峰核查（%s）。" % type(exc).__name__)
        cutoff = min(8., float(curve[-1, 0]))
        try:
            out["shells"] = _shells(engine, base, xyz, atoms, pairs, cutoff)
            out["note"] += (f"周期模型 {cutoff:g} Å 内按距离差 ≤10⁻⁴ Å 合并壳层，左侧元素为中心，"
                            "按同种中心取平均。邻居数仅为模型值，实验配位数未定。")
        except _Unavailable as exc:
            out["note"] += f"未列模型壳层。{exc}"
    except _Unavailable as exc:
        out["note"] = f"未显示模型分波。{exc}"
    except Exception as exc:
        out["note"] += f"模型复算未完成（{type(exc).__name__}），请核对结构和精修输入。"
    return out
