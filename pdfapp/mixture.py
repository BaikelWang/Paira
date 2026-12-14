"""Bounded one- and two-phase model comparison on identical PDF measurements."""

from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import ceil
from pathlib import Path
import re
from time import monotonic

import numpy as np
from diffpy.pdffit2 import PdfFit

from .common import InputError, number
from .adequacy import assess
from .evidence_rules import observation_evidence, combine, component_features
from .search import _preview
from .refinement import read_observation, read_structure
from .search import _candidate_metadata, _manifest, _read_entry, parse_elements


EXTENSION = Path(__file__).with_name("catalog_m2")
LATTICE_LIMITS = (0.97, 1.03)
GRID = (0.97, 0.985, 1.0, 1.015, 1.03)
GRID_STEPS = (0.0075, 0.0025, 0.001)
HEURISTICS = {
    "minimum_delta_rw": 0.025, "minimum_relative_weighted_sse_gain": 0.12,
    "minimum_component_signal_share": 0.08, "max_abs_basis_cosine": 0.96,
    "minimum_component_omission_delta_rw": 0.020, "max_pair_rw": 0.40, "pair_tie_rw": 0.015,
}
LIMITS = (
    "比较以冻结库中的周期性一相和二相为范围；未知结构、非晶、多于二相和跨相原子相关没有显式建模。",
    "同一 d(r) 或 G(r) 以相同的仪器参数、改良窗、r 网格与残差权重进行比较。两种表示的绝对归一化未校准。",
    "相尺度与相贡献大小属于本次谱图模型参数。分数换算尚无独立测量、校准和组成验证。",
    "双相拟合偏好只描述限定候选集和预设模型比较准则下的拟合表现，不等同于物相唯一鉴定或统计置信度。",
)


def _library():
    base, base_sha = _manifest()
    try:
        raw = (EXTENSION / "manifest.json").read_bytes()
        ext = json.loads(raw)
        if ext["schema"] != 1 or not isinstance(ext["entries"], list):
            raise ValueError("unsupported catalog")
    except (OSError, ValueError, TypeError, KeyError) as exc:
        raise InputError("mixture_catalog_unavailable", "无法读取双相扩展候选库。") from exc
    ext_sha = sha256(raw).hexdigest()
    catalog_sha = sha256(f"{base_sha}\n{ext_sha}\n".encode("ascii")).hexdigest()
    roots = [(entry, None) for entry in base["entries"]] + [(entry, EXTENSION) for entry in ext["entries"]]
    return roots, {"catalog_version": ext["version"], "catalog_sha256": catalog_sha,
                   "m1_catalog_sha256": base_sha, "extension_sha256": ext_sha}


def _structure_text(entry, directory):
    if directory is None:
        return _read_entry(entry)
    try:
        name = entry["file"]
        if not re.fullmatch(r"[a-z0-9_-]+\.cif", name):
            raise ValueError("invalid asset path")
        raw = (directory / name).read_bytes()
        if sha256(raw).hexdigest() != entry["sha256"]:
            raise ValueError("digest mismatch")
        return raw.decode("utf-8-sig")
    except (OSError, ValueError, TypeError, KeyError) as exc:
        raise InputError("catalog_asset_invalid", "候选结构缺失或未通过完整性校验。") from exc


def _run_settings(settings, r, dr):
    if not isinstance(settings, dict):
        raise InputError("invalid_settings", "请提供共同的双相比较参数。")
    rmin = number(settings, "rmin", 0, 59, max(1.5, r[0]))
    rmax = number(settings, "rmax", 0.5, 60, min(10.0, r[-1]))
    if not r[0] - 1e-7 <= rmin < rmax <= r[-1] + 1e-7:
        raise InputError("r_range", "比较范围需位于实验曲线覆盖内。")
    if "rstep" in settings:
        requested = number(settings, "rstep", 0.001, 2)
        if not np.isclose(requested, dr, rtol=0.003, atol=2e-6):
            raise InputError("rstep_mismatch", "比较使用实验原网格，请将 r 步长改为原始网格。")
    qmax = number(settings, "qmax", 0, 60, 0)
    window = settings.get("window", "none")
    convention = settings.get("pdf_convention", "gr")
    if window not in ("none", "lorch", "soper-lorch"):
        raise InputError("invalid_mixture_window", "支持无额外窗、Lorch 或 Soper–Lorch。")
    if convention not in ("gr", "gudrunx-dofr"):
        raise InputError("invalid_mixture_convention", "请选择 G(r) 或 GudrunX d(r)。")
    if window == "lorch" and qmax <= 0:
        raise InputError("invalid_mixture_window", "Lorch 模型需要给出正的实验 Qmax。")
    width = None
    if window == "soper-lorch":
        width = number(settings, "soper_lorch_width", 0.005, 0.8)
    refine = settings.get("refine_lattice", True)
    if not isinstance(refine, bool):
        raise InputError("invalid_parameter", "refine_lattice 应为布尔值。")
    return {
        "rmin": float(rmin), "rmax": float(rmax), "rstep": float(dr), "qmax": qmax,
        "qdamp": number(settings, "qdamp", 0, 0.4, 0), "qbroad": number(settings, "qbroad", 0, 0.4, 0),
        "delta2": number(settings, "delta2", 0, 15, 0), "window": window, "pdf_convention": convention,
        "soper_lorch_width": width, "refine_lattice": refine,
    }


def _observation(text, settings):
    if not isinstance(settings, dict):
        raise InputError("invalid_settings", "请提供共同的双相比较参数。")
    preference = settings.get("weighting", "auto")
    if preference not in ("auto", "uniform"):
        raise InputError("invalid_mixture_weighting", "权重可选自动或等权。")
    uniform = preference == "uniform" or settings.get("pdf_convention") == "gudrunx-dofr"
    if not uniform or not isinstance(text, str):
        return (*read_observation(text, max_rows=100000), False)
    # Durham GudrunX XYE files contain mixed zero and positive uncertainty entries.
    # Keep the measured r and signal unchanged; dropping the uncertainty column is explicit.
    marker = re.search(r"(?im)^\s*#+\s*start\s+data\s*$", text)
    body = text[marker.end():] if marker else text
    rows = []
    removed = False
    for line in body.lstrip("\ufeff").splitlines():
        parts = re.split(r"[\s,;]+", line.partition("#")[0].strip())
        if len(parts) in (3, 4):
            try:
                numeric = np.isfinite([float(token) for token in parts]).all()
            except ValueError:
                numeric = False
            if numeric:
                rows.append(" ".join(parts[:2]))
                removed = True
                continue
        rows.append(line)
    return (*read_observation("\n".join(rows), max_rows=100000), removed)


def _termination_kernel(settings):
    window = settings["window"]
    if window == "none":
        return np.array([1.0])
    width = np.pi / settings["qmax"] if window == "lorch" else settings["soper_lorch_width"]
    step = settings["rstep"]
    extent = ceil(width / step - 0.5)
    centers = np.arange(-extent, extent + 1) * step
    left = np.clip(centers - 0.5 * step, -width, width)
    right = np.clip(centers + 0.5 * step, -width, width)
    if window == "lorch":
        weights = right - left
    else:
        weights = right - left - (right ** 3 - left ** 3) / (3 * width ** 2)
    return weights / weights.sum()


class _Basis:
    """A native single-phase PDF calculator with an exact forward-curve cache."""

    def __init__(self, entry, text, settings, r, kernel):
        self.entry = entry
        self.r = r
        self.kernel = kernel
        step = settings["rstep"]
        n = max(20, ceil((float(r[-1]) + (len(kernel) // 2 + 3) * step) / step))
        if n > 20000:
            raise InputError("mixture_model_grid", "正向模型网格过密；请缩短拟合窗口或使用适合模型的实验网格。")
        self.grid = np.arange(1, n + 1) * step
        structure, encoded, _, _, self.adp_assumptions = read_structure(
            text, float(self.grid[-1]) / LATTICE_LIMITS[0], assume_missing_adp=True
        )
        composition = {}
        for atom in structure:
            composition[atom.element] = composition.get(atom.element,0.) + float(atom.occupancy)
        total = sum(composition.values())
        self.composition = {k:v/total for k,v in composition.items()}
        self.cell = tuple(map(float, structure.lattice.cell_parms()))
        self.cache = {}
        self.engine = PdfFit(create_intro=False)
        self.engine.alloc("X", settings["qmax"], settings["qdamp"], step, float(self.grid[-1]), n)
        self.engine.read_struct_string(encoded, entry["id"])
        self.engine.setvar(self.engine.qbroad, settings["qbroad"])
        self.engine.setvar(self.engine.delta2, settings["delta2"])
        self.atoms = len(structure)

    def curve(self, factor):
        factor = round(float(factor), 6)
        if factor not in self.cache:
            for index, length in enumerate(self.cell[:3], start=1):
                self.engine.setvar(self.engine.lat(index), length * factor)
            self.engine.calc()
            signal = np.asarray(self.engine.getpdf_fit(), dtype=float)
            if len(signal) != len(self.grid) or not np.isfinite(signal).all():
                raise InputError("mixture_forward_nonfinite", "正向模型未返回有限的逐点曲线。")
            if len(self.kernel) > 1:
                odd = np.concatenate((-signal[::-1], [0.0], signal))
                signal = np.convolve(odd, self.kernel, mode="same")[len(signal) + 1:]
            self.cache[factor] = np.interp(self.r, self.grid, signal)
        return self.cache[factor]


@dataclass(frozen=True)
class _Window:
    label: str
    rmin: float
    rmax: float
    mask: np.ndarray
    weight: np.ndarray
    target: np.ndarray
    norm: float


def _window(label, r, y, dg, bounds):
    left, right = bounds
    mask = (r >= left - 1e-7) & (r <= right + 1e-7)
    if np.count_nonzero(mask) < 20:
        raise InputError("short_mixture_window", "每个比较窗口至少需要 20 个正 r 采样点。")
    weights = np.ones(mask.sum()) if dg is None else 1.0 / dg[mask]
    target = y[mask] * weights
    norm = float(np.linalg.norm(target))
    if not np.isfinite(norm) or norm <= 0:
        raise InputError("empty_mixture_window", "该比较窗口需有有限的非零 PDF 信号和权重。")
    return _Window(label, float(left), float(right), mask, weights, target / norm, norm)


def _project(window, bases, factors):
    basis = np.column_stack([model.curve(scale)[window.mask] * window.weight
                             for model, scale in zip(bases, factors)])
    norms = np.linalg.norm(basis, axis=0)
    if not np.isfinite(norms).all() or np.min(norms) <= 1e-12:
        raise InputError("mixture_basis_empty", "候选在当前窗口没有可用于拟合的信号。")
    units = basis / norms
    c = np.maximum(0.0, units.T @ window.target)
    # With one or two columns the nonnegative solution is either interior or on one axis.
    if len(bases) == 1:
        coeff = c
        cosine = None
    else:
        cosine = float(np.clip(units[:, 0] @ units[:, 1], -1, 1))
        dots = units.T @ window.target
        coeff = np.array([c[0], 0.0]) if c[0] >= c[1] else np.array([0.0, c[1]])
        if 1 - abs(cosine) > 1e-10:
            interior = (dots - cosine * dots[::-1]) / (1 - cosine ** 2)
            if np.min(interior) > 0:
                coeff = interior
    rw = float(np.linalg.norm(window.target - units @ coeff))
    strength = coeff / coeff.sum() if coeff.sum() else np.zeros_like(coeff)
    return rw, coeff * window.norm / norms, strength, cosine


def _optimize(window, bases, refine, anchors):
    grid = GRID if refine else (1.0,)
    grids = tuple(tuple(sorted(set(grid) | {anchors[basis.entry["id"]]}))
                  if basis.entry["id"] in anchors else grid for basis in bases)
    visited = set()
    best = None
    for delta in (None, *GRID_STEPS) if refine else (None,):
        if delta is not None:
            grids = tuple(tuple(sorted({round(float(np.clip(center + offset, *LATTICE_LIMITS)), 6)
                                        for offset in (-delta, 0.0, delta)}))
                          for center in best[1])
        for factors in product(*grids):
            if factors in visited:
                continue
            visited.add(factors)
            result = _project(window, bases, factors)
            if best is None or result[0] < best[0]:
                best = result[0], factors, result[1], result[2], result[3]
    return (*best, len(visited))


def _model(window, bases, settings, r, y, include_curves, anchors):
    rw, factors, coefficients, strength, cosine, trials = _optimize(window, bases, settings["refine_lattice"], anchors)
    phases = [{**_candidate_metadata(basis.entry), "elements": basis.entry["elements"], "scale": float(coefficient),
               "lattice_scale": float(factor), "signal_share": float(share),
               "cell_angstrom_degrees": [*(x * factor for x in basis.cell[:3]), *basis.cell[3:]],
               "assumed_adp_sites": basis.adp_assumptions}
              for basis, factor, coefficient, share in zip(bases, factors, coefficients, strength)]
    row = {
        "id": "+".join(phase["id"] for phase in phases), "phases": phases, "rw": rw,
        "lattice_grid_trials": trials, "basis_cosine": cosine,
        "near_lattice_bound": bool(settings["refine_lattice"] and any(
            share >= HEURISTICS["minimum_component_signal_share"]
            and min(abs(f - bound) for bound in LATTICE_LIMITS) < 0.00101
            for f, share in zip(factors, strength)
        )),
    }
    if len(bases) == 1:
        row.update(phases[0])
    if include_curves:
        contributions = np.column_stack([basis.curve(factor)[window.mask] * coefficient
                                         for basis, factor, coefficient in zip(bases, factors, coefficients)])
        total = contributions.sum(axis=1)
        row["curves"] = {
            "fit": np.column_stack((r[window.mask], y[window.mask], total, y[window.mask] - total)).tolist(),
            "contributions": np.column_stack((r[window.mask], contributions)).tolist(),
        }
    return row


def _omissions(pair, single_by_id, window, include_curves):
    entries = []
    for removed, retained in permutations(pair["phases"], 2):
        other = single_by_id.get(retained["id"])
        if other is None:
            entries.append({"removed_id": removed["id"], "retained_id": retained["id"], "status": "unavailable"})
            continue
        loss = other["rw"] ** 2 - pair["rw"] ** 2
        row = {"removed_id": removed["id"], "retained_id": retained["id"], "status": "evaluated",
               "rw_omitted_refitted": other["rw"], "delta_rw_omitted": other["rw"] - pair["rw"],
               "weighted_sse_change_normalized": loss, "sse_improvement_by_r": []}
        if include_curves:
            without = np.asarray(other["curves"]["fit"], dtype=float)
            both = np.asarray(pair["curves"]["fit"], dtype=float)
            improvement = (without[:, 3] ** 2 - both[:, 3] ** 2) * (window.weight / window.norm) ** 2
            for block in np.array_split(np.arange(len(improvement)), 4):
                row["sse_improvement_by_r"].append({
                    "rmin": float(both[block[0], 0]), "rmax": float(both[block[-1], 0]),
                    "weighted_sse_change_normalized": float(improvement[block].sum()),
                })
        entries.append(row)
    return entries


def _compare_window(window, singles, pairs, settings, r, y, failures, include_curves=False):
    results = []
    anchors = {}
    for models in (singles, pairs):
        rows = []
        for group in models:
            try:
                row = _model(window, group, settings, r, y, include_curves, anchors)
                rows.append(row)
                if len(group) == 1:
                    anchors[row["id"]] = row["lattice_scale"]
            except Exception as exc:
                failures.append({"stage": "fit", "window": window.label, "ids": [g.entry["id"] for g in group],
                                 "code": getattr(exc, "code", "mixture_model_error"), "message": str(exc)[:250]})
        results.append(sorted(rows, key=lambda row: (row["rw"], row["id"])))
    single_rows, pair_rows = results
    if single_rows:
        single_by_id = {row["id"]: row for row in single_rows}
        for row in pair_rows:
            row["delta_rw"] = single_rows[0]["rw"] - row["rw"]
            row["component_support"] = _omissions(row, single_by_id, window, include_curves)
    return single_rows, pair_rows


def _support(single, pairs, sensitivity):
    pair = pairs[0]
    h = HEURISTICS
    reasons = []
    delta = single["rw"] - pair["rw"]
    gain = (single["rw"] ** 2 - pair["rw"] ** 2) / max(single["rw"] ** 2, 1e-16)
    if delta < h["minimum_delta_rw"] or gain < h["minimum_relative_weighted_sse_gain"]:
        reasons.append("双相新增自由度带来的残差改善未达预设筛查阈值。")
    if min(phase["signal_share"] for phase in pair["phases"]) < h["minimum_component_signal_share"]:
        reasons.append("至少一相的加权拟合信号贡献过小，当前数据无法稳定支持第二相。")
    if any(row.get("delta_rw_omitted", -1) < h["minimum_component_omission_delta_rw"]
           for row in pair.get("component_support", [])):
        reasons.append("至少一相的独立支持不足；去掉它后重新拟合另一相，残差没有明显上升。")
    if abs(pair["basis_cosine"]) >= h["max_abs_basis_cosine"]:
        reasons.append("两个相的加权基函数接近共线，相尺度难以独立辨别。")
    if pair["rw"] > h["max_pair_rw"]:
        reasons.append("双相拟合仍有较大残差，可能存在缺相、非晶或未覆盖的结构差异。")
    if len(pairs) >= 2 and pairs[1]["rw"] - pair["rw"] <= h["pair_tie_rw"]:
        reasons.append("存在得分接近的另一候选对。")
    if pair["near_lattice_bound"]:
        reasons.append("至少一个晶胞尺度触及搜索边界。")
    if len(sensitivity) != 2 or any(
        row.get("best_pair") != pair["id"]
        or row.get("delta_rw", -1) < h["minimum_delta_rw"]
        or row.get("min_component_signal_share", 0) < h["minimum_component_signal_share"]
        for row in sensitivity
    ):
        reasons.append("更换预设窗口后，候选对、残差改善或第二相贡献不稳定。")
    return reasons, gain


def _flexible_holdout(basis,factor,r,y,w,mask,idx,step):
    from scipy.ndimage import gaussian_filter1d
    # Train scale, broadening and a spherical finite-size envelope on the training segment.
    best=None
    for stretch in sorted({round(float(np.clip(factor+delta,*LATTICE_LIMITS)),6) for delta in (-.005,0,.005)}):
        raw=basis.curve(stretch)
        for width in (0.,.045,.09,.14):
            line=gaussian_filter1d(raw,width/step,mode="nearest") if width else raw
            for diameter in (0.,25.,50.,100.):
                t=r/diameter if diameter else None
                g=line * (np.where(t<1,1.-1.5*t+.5*t**3,0.) if diameter else 1.)
                x=g[mask]*w[mask];target=y[mask]*w[mask];den=float(x@x)
                if den<=1e-12:continue
                scale=max(0.,float(x@target)/den);res=target-scale*x
                loss=float(res@res)
                if best is None or loss<best[0]:
                    err=(y[idx]-scale*g[idx])*w[idx]
                    best=(loss,float(err@err),width,diameter,stretch)
    return best

def _predict_blocks(r, observed, dg, singles, pair_bases, settings, same_stoichiometry=False):
    """Test the selected pair on three contiguous held-out r blocks, refitting on the rest."""
    split = np.array_split(np.arange(len(r)), 3)
    gap = max(0.15, np.pi / settings["qmax"]) if settings["qmax"] > 0 else 0.30
    folds = []
    weights = np.ones_like(r) if dg is None else 1.0 / dg
    for indices in split:
        mask = (r < r[indices[0]] - gap) | (r > r[indices[-1]] + gap)
        target = observed[mask] * weights[mask]
        norm = float(np.linalg.norm(target))
        if len(indices)<10 or mask.sum()<20 or norm<=0:
            return {"status":"unavailable","folds":folds,"guard_A":gap}
        train = _Window("training",float(r[mask][0]),float(r[mask][-1]),mask,weights[mask],target/norm,norm)
        try:
            trained = [(_optimize(train, group, settings["refine_lattice"], {}),group) for group in singles]
            best, sg = min(trained,key=lambda rec:(rec[0][0],rec[1][0].entry["id"]))
            anchors = {g[0].entry["id"]:out[1][0] for out,g in trained}
            joint = _optimize(train, pair_bases, settings["refine_lattice"], anchors)
        except (InputError, ValueError, FloatingPointError):
            return {"status":"unavailable","folds":folds,"guard_A":gap}
        def sse(group, outcome):
            pred = sum(basis.curve(factor)[indices]*coef for basis,factor,coef in zip(group,outcome[1],outcome[2]))
            err = (observed[indices]-pred)*weights[indices]
            return float(np.dot(err,err))
        one, two = sse(sg,best), sse(pair_bases,joint)
        folds.append({"rmin":float(r[indices[0]]),"rmax":float(r[indices[-1]]),"single":sg[0].entry["id"],
                      "sse_single":one,"sse_pair":two,"gain":(one-two)/one if one>0 else None})
        if same_stoichiometry:
            relaxed = min((v for (fit,group) in trained
                           if (v:=_flexible_holdout(group[0],fit[1][0],r,observed,weights,mask,indices,settings["rstep"])) is not None),
                          key=lambda v:v[0],default=None)
            if relaxed is not None:
                folds[-1].update(flexible_single_sse=relaxed[1],broadening_A=relaxed[2],sphere_diameter_A=relaxed[3])
    a=sum(x["sse_single"] for x in folds)
    gain=(a-sum(x["sse_pair"] for x in folds))/a if a>0 else None
    gains=[x["gain"] for x in folds if x["gain"] is not None]
    passed=gain is not None and gain>=0.08 and len(gains)==3 and min(gains)>=-0.02 and sum(x>=0.03 for x in gains)>=2
    flexible=[(f["flexible_single_sse"],f["sse_pair"]) for f in folds if f.get("flexible_single_sse",0)>0]
    relative=1-sum(p for _,p in flexible)/sum(s for s,_ in flexible) if len(flexible)==3 else None
    beats=relative is not None and relative>=.08 and sum(p<=.97*s for s,p in flexible)>=2 and all(p<=1.02*s for s,p in flexible)
    return {"status":"passed" if passed else "insufficient","folds":folds,"relative_gain":gain,"guard_A":gap,
            "beats_flexible_single":beats if same_stoichiometry else None,"relative_gain_vs_flexible_single":relative,
            "minimum_total_gain":0.08,"minimum_fold_gain":-0.02,"minimum_positive_folds":2,"positive_fold_gain":0.03}


def comparison_adequacy(row, requested, shape):
    covered = bool(row) and set().union(*(set(p["elements"]) for p in row["phases"])) == requested
    check = assess(row["curves"]["fit"], row["rw"]) if covered else assess([], None)
    return {**combine(check, shape, covered), "complete_element_coverage": covered,
            "evaluated_model_id": row["id"] if row else None}


def comparison_decision(status, single, pair, single_adequacy):
    if status == "candidate_pair_supported":
        return {"classification": "pair_supported", "preferred_model_id": pair["id"]}
    if single and not single_adequacy["restrict_crystalline_claim"] and single_adequacy["complete_element_coverage"]:
        classification = "single_reference" if pair else "single_only"
        return {"classification": classification, "preferred_model_id": single["id"]}
    return {"classification": "insufficient", "preferred_model_id": None}


def compare(request, *, _exclude_ids=frozenset(), library=None):
    start = monotonic()
    if not isinstance(request, dict):
        raise InputError("invalid_mixture", "请输入同一条实验 PDF 和参与比较的元素。")
    requested = frozenset(parse_elements(request.get("elements")))
    requested_settings = request.get("settings", {})
    data, dr, weighted, uncertainty_ignored = _observation(request.get("gr_text"), requested_settings)
    settings = _run_settings(requested_settings, data[:, 0], dr)
    origin = bool(data[0, 0] == 0)
    if origin:
        data = data[1:]
    r, observed = data[:, 0], data[:, 1]
    dg = data[:, 3] if weighted else None
    lower = max(settings["rmin"], float(r[0]))
    upper = settings["rmax"]
    candidate_range = (r >= lower - 1e-7) & (r <= upper + 1e-7)
    r, observed = r[candidate_range], observed[candidate_range]
    if dg is not None:
        dg = dg[candidate_range]
    window = _window("primary", r, observed, dg, (lower, upper))
    kernel = _termination_kernel(settings)
    records, catalog = _library() if library is None else library
    eligible = []
    failures, equivalents = [], []
    families = set()
    for entry, directory in records:
        if not set(entry["elements"]) <= requested:
            continue
        if entry["id"] in _exclude_ids:
            continue
        if entry["family"] in families:
            equivalents.append({"id": entry["id"], "family": entry["family"]})
            continue
        families.add(entry["family"])
        eligible.append((entry, directory))
    planned_pairs = sum(set(a["elements"]) | set(b["elements"]) == requested
                        for (a, _), (b, _) in combinations(eligible, 2))
    bases = []
    for entry, directory in eligible:
        try:
            basis = _Basis(entry, _structure_text(entry, directory), settings, r, kernel)
            basis.curve(1.0)
            bases.append(basis)
        except Exception as exc:
            failures.append({"stage": "candidate", "ids": [entry["id"]],
                             "code": getattr(exc, "code", "mixture_candidate_error"), "message": str(exc)[:250]})
    singles = [(basis,) for basis in bases]
    pairs = [pair for pair in combinations(bases, 2)
             if set(pair[0].entry["elements"]) | set(pair[1].entry["elements"]) == requested]
    single_rows, pair_rows = _compare_window(window, singles, pairs, settings, r, observed, failures, True)
    for single in single_rows:
        single["missing_requested_elements"] = sorted(requested - set(single["elements"]))

    sensitivity = []
    if pair_rows and single_rows:
        shift = 0.20 * (upper - lower)
        for label, bounds in (("lower_range", (lower, upper - shift)), ("upper_range", (lower + shift, upper))):
            try:
                alternate = _window(label, r, observed, dg, bounds)
            except InputError as exc:
                sensitivity.append({"window": label, "rmin": bounds[0], "rmax": bounds[1],
                                    "code": exc.code, "message": exc.message})
                continue
            s, p = _compare_window(alternate, singles, pairs, settings, r, observed, failures)
            result = {"window": label, "rmin": bounds[0], "rmax": bounds[1]}
            if s and p:
                result.update(best_single=s[0]["id"], rw_single=s[0]["rw"], best_pair=p[0]["id"],
                              rw_pair=p[0]["rw"], delta_rw=p[0]["delta_rw"],
                              min_component_signal_share=min(x["signal_share"] for x in p[0]["phases"]),
                              component_support=p[0].get("component_support", []))
            sensitivity.append(result)

    if not eligible or not planned_pairs:
        status = "no_candidate"
        reasons = ["冻结库缺少元素集合完全匹配的有效候选对。"]
        gain = None
    elif not single_rows or not pair_rows:
        status = "no_valid_comparison"
        reasons = ["当前设置下无法获得可比较的单相和双相拟合。"]
        gain = None
    else:
        reasons, gain = _support(single_rows[0], pair_rows, sensitivity)
        status = "evidence_insufficient" if reasons else "candidate_pair_supported"
    adequate_row = min(single_rows[:1]+pair_rows[:1], key=lambda row:row["rw"], default=None)
    shape = observation_evidence(data,settings["qmax"],settings["qdamp"],settings["pdf_convention"]=="gr")
    single = single_rows[0] if single_rows else None
    pair = pair_rows[0] if pair_rows else None
    adequacy = comparison_adequacy(adequate_row, requested, shape)
    single_adequacy = adequacy if adequate_row is single else comparison_adequacy(single, requested, shape)
    selective = {"status":"not_applicable","phases":[]}
    blocked = {"status":"not_eligible","folds":[]}
    if status == "candidate_pair_supported":
        leading = pair_rows[0]
        candidate_ids = [p["id"] for p in leading["phases"]]
        paired = tuple(next(b for b in bases if b.entry["id"]==s) for s in candidate_ids)
        same_stoichiometry = (paired[0].composition.keys()==paired[1].composition.keys() and
                              max(abs(v-paired[1].composition[k]) for k,v in paired[0].composition.items())<.01)
        blocked = _predict_blocks(r,observed,dg,singles,paired,settings,same_stoichiometry)
        if same_stoichiometry:
            selective=component_features(leading,settings["qmax"])
            if selective["status"]!="passed":
                reasons.append("同化学计量多晶型缺少各自至少两处由实测峰支持、在实验分辨率下可分开的特征。")
            if not blocked.get("beats_flexible_single",False):
                reasons.append("双相相对允许峰展宽和有限粒径的单相对照，未通过留出区预测改善要求。")
        if blocked["status"] != "passed":
            reasons.append("双相模型在分段留出的 r 区间缺少一致的预测改善。")
        # Displacive polymorphs share a framework. A PDF-only scale decomposition can mimic one distorted phase.
        groups = [b.entry.get("displacive_group") for b in paired]
        if groups[0] and groups[0]==groups[1]:
            reasons.append("两模型属于同一位移型转变结构族，当前 PDF 无独立对称性证据区分真正共存与单相畸变。")
        if adequacy["restrict_crystalline_claim"]:
            reasons.append(adequacy["message"])
        if reasons:
            status="evidence_insufficient"
    return {
        "adequacy":adequacy, "blocked_prediction":blocked, "component_features":selective,
        "single_adequacy":single_adequacy, "decision":comparison_decision(status,single,pair,single_adequacy),
        "observed_preview":_preview(data) if not single_rows else None,
        "status": status, "assignment_status": "not_determined", "elements": sorted(requested), **catalog,
        "single": single_rows, "pairs": pair_rows,
        "best_single": single_rows[0]["id"] if single_rows else None,
        "best_pair": pair_rows[0]["id"] if pair_rows else None,
        "weight_fraction": {"status": "withheld", "values": None,
                            "reason": "仅提供拟合尺度。当前表示和候选域没有经过独立质量分数校准和验证。"},
        "coverage": {"catalog_size": len(records), "eligible_candidates": len(eligible), "single_count": len(singles),
                     "pair_count": len(pairs), "planned_pair_count": planned_pairs,
                     "valid_single_count": len(single_rows), "valid_pair_count": len(pair_rows),
                     "element_rule": "单相使用子集，双相的元素并集须与用户输入完全相同。"},
        "diagnostics": {
            "summary_cn": "限定候选库内双相拟合优于单相，仍需独立证据确认。" if not reasons else "；".join(reasons),
            "reasons": reasons, "failures": failures, "limits": list(LIMITS), "equivalents_excluded": equivalents,
            "settings": {**settings, "effective_rmin": lower, "weighting": "1/dG²" if weighted else "等权"},
            "relative_weighted_sse_gain": gain, "window_sensitivity": sensitivity, "heuristic_thresholds": HEURISTICS,
            "heuristic_validation": "预设开发筛查阈值，尚非独立校准的置信度或相含量检出限。",
            "removed_origin_point": origin, "missing_adp_u_iso_angstrom2": 0.005,
            "lattice_scale_bounds": list(LATTICE_LIMITS), "provenance_used_for_selection": False,
            "no_additional_q_cutoff": settings["qmax"] == 0,
            "uncertainty_ignored": uncertainty_ignored,
            "elapsed_seconds": round(monotonic() - start, 4),
            "signal_model": {
                "formula": "y_model(r) = Σ sᵢ K ⊛ Gᵢ(r; kᵢ aᵢ, kᵢ bᵢ, kᵢ cᵢ)",
                "details": "K 依窗参数取恒等、归一化门形或抛物形卷积；sᵢ 非负，kᵢ 逐相有界。"
                           "GudrunX d(r) 在其观察幅度中拟合，没有用固定因子转换成 G(r)；只有同一曲线及权重下的拟合形状比较可直接解释。",
            },
        },
    }
