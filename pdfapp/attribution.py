"""Conditional X-ray peak assignments, with independent observation and model gates."""
import hashlib
import math
import re
from collections import Counter

import numpy as np
from scipy.signal import find_peaks


def _contrast(x, parts, r, width):
    # Apply exactly the same linear functional to every partial. A local
    # affine baseline has zero contrast. Preserve destructively interfering terms.
    points = np.array([r-width, r, r+width])
    return np.array([np.interp(points, x, p) @ [-.5, 1., -.5] for p in parts])


def _rank(x, parts, names, r, width):
    c = _contrast(x, parts, r, width)
    pos = np.maximum(0., c)
    denom = float(pos.sum())
    order = np.argsort(-c, kind="stable")
    rows = [dict(pair=names[i], contrast=float(c[i]),
                 share=float(pos[i]/denom) if denom else 0.) for i in order]
    stable = denom > 0
    for factor in (.8, 1.2):
        trial = _contrast(x, parts, r, width*factor)
        frac = np.maximum(0., trial)
        stable &= bool(trial.sum() > 0 and np.argmax(trial) == order[0]
                       and frac[order[0]] >= .60 * frac.sum())
    return rows, bool(stable), float(c.sum()), float(denom)


def _reason(z, obs, proxy, rw, mismatch, ambiguous, step, delta):
    notes = []
    if proxy:
        notes.append("代理结构，实际占位待核实")
    if z.get("window") is None:
        notes.append("变换窗未记录")
    if rw > .35 or mismatch > .35:
        notes.append("模型与实测偏差较大")
    if ambiguous:
        notes.append("多个峰竞争同一匹配")
    if step > delta/2:
        notes.append("采样较疏")
    if obs["state"] != "isolated":
        notes.extend(obs["flags"] or ["实测峰需复核"])
    return notes


def assign(view, model, geometry, result, text, limit=20.):
    """One experimental maximum at most once, then test *all* nearby distances."""
    curve = np.asarray(result["curves"]["fit"])
    x, y, total = curve[:, 0], curve[:, 1], curve[:, 2]
    step = view["step"]
    rw = float(result["summary"]["rw"])
    proxy = bool(re.search(r"(?im)^\s*#\s*PAIRA_MODEL_ROLE\s*:\s*proxy\b", text))
    parts = np.asarray([p["y"] for p in model["partials"]])
    names = [p["pair"] for p in model["partials"]]
    res = view.get("resolution")
    low = max(float(x[0]), view["limits"][0])
    high = min(float(x[-1]), view["limits"][1], limit)
    out = dict(schema="pair-attribution/1", proxy=proxy, rw=rw,
               model_sha256=result.get('site_refinement',{}).get('structure_hash') or hashlib.sha256(text.encode()).hexdigest(),
               input_cif_sha256=hashlib.sha256(text.encode()).hexdigest(),
               domain=[low, high], resolution=res, peaks=[], distances=[], counts={})
    if not res or high-low < 4*res or model["relative_l2"] > 1e-5:
        out["reason"] = "需要有效的 Qmax、足够的拟合区间和通过重构检查的分波。"
        return out
    delta = float(res)
    tol = max(1.51*step, .68*delta)
    out.update(tolerance=tol, note="比例是同一模型峰相对两侧的正向起伏份额。负项保留在明细中。"
               "单峰可见不等于能独立区分元素对，份额不代表配位数或含量。")
    shell = [dict(pair=t["pair"], r=t["r"]) for t in geometry
             if low <= t["r"] <= high]
    out["distances"] = shell
    # Never promote a shoulder, a negative maximum or a noise fluctuation.
    floor = max(view["threshold"]*.45, .018*float(np.ptp(total)))
    maxima, info = find_peaks(total, prominence=floor, height=0,
                              width=max(1.3, .48*delta/step))
    top = x[maxima]
    candidates = {}
    users = Counter()
    for row in view["rows"]:
        r = row["r"]
        if r is not None and low <= r <= high:
            idx = np.flatnonzero(abs(top-r) <= tol)
            candidates[row["id"]] = idx
            users.update(idx)
    linked = {}
    groups = []
    for obs in view["rows"]:
        r = obs["r"]
        p = dict(id=obs["id"], observed=r, model=None, status="unmatched",
                 contributions=[], primary=None, reasons=[], distances=[])
        out["peaks"].append(p)
        if r is None:
            groups.append(obs["span"])
            p.update(status="merged", reasons=["实测峰组未分开"])
            continue
        if r < low or r > high:
            p.update(status="outside", reasons=["超出共同分析范围"])
            continue
        ii = candidates[obs["id"]]
        if not len(ii):
            p["reasons"].append("容差内无显著模型正峰")
            continue
        if len(ii) != 1 or users[ii[0]] != 1:
            p.update(status="merged", reasons=["实测与模型峰无法一一对应"])
            continue
        i = int(ii[0])
        anchor = float(top[i])
        width = max(3*step, min(.32, max(delta, .70*info["widths"][i]*step)))
        if anchor-1.2*width < low or anchor+1.2*width > high:
            p.update(status="edge", reasons=["峰两侧数据不足"])
            continue
        terms, stable, net, pos = _rank(x, parts, names, anchor, width)
        mask = abs(x-anchor) <= width
        norm = np.linalg.norm(y[mask])
        mismatch = float(np.linalg.norm((y-total)[mask])/max(norm, 1e-12))
        p.update(model=anchor, shift=r-anchor, flank=width, contributions=terms,
                 local_error=mismatch, stable=stable, net=net)
        p["reasons"] = _reason(view, obs, proxy, rw, mismatch, False, step, delta)
        if net <= max(.45*pos, .25*floor):
            p["reasons"].append("分波抵消或净起伏过弱")
            p["status"] = "review"
            continue
        # Candidate shell must be in the core of this maximum, not just
        # within a fixed broad nearest-neighbour search around the observation.
        radius = max(tol, min(1.35*delta, .52*float(info["widths"][i])*step))
        p["radius"] = radius
        linked[i] = p
    for j, s in enumerate(shell):
        d = s["r"]
        ids = [i for i,p in linked.items()
               if abs(d-top[i]) <= p["radius"] and abs(d-p["observed"]) <= p["radius"]+step]
        if len(ids) == 1:
            p = linked[ids[0]]
            p["distances"].append(j)
            s.update(peak=p["id"], observed=p["observed"], model=p["model"])
        elif len(ids) > 1 or any(l <= d <= h for l,h in groups):
            s.update(status="merged")
        elif d-low < delta or high-d < delta:
            s.update(status="edge")
        elif any(row["r"] is not None and abs(row["r"]-d) <= tol for row in view["rows"]):
            s.update(status="review")
        elif np.any(abs(top-d) <= tol):
            s.update(status="absent")
        else:
            s.update(status="unresolved")
    for p in linked.values():
        associated = [shell[j] for j in p["distances"]]
        terms = p["contributions"]
        lead = terms[0]
        plausible = [s for s in associated if s["pair"] == lead["pair"]]
        if not plausible:
            p["reasons"].append("主分波附近无对应几何距离")
        if p["local_error"] > .6 or rw > .6:
            p["reasons"].append("仅展示计算值，不作归属")
        elif plausible and p["stable"] and lead["share"] >= .65:
            p["primary"] = lead["pair"]
        if not p["primary"] and plausible:
            p["reasons"].append("分波重叠或取窗敏感")
        # Distinguish a coincident radius (e.g. two pairs at a/sqrt(2))
        # from several distances contributing to a single feature.
        spread = np.ptp([s["r"] for s in associated]) if associated else 0
        p["overlap"] = len(associated) > 1
        p["status"] = ("review" if not plausible or p["local_error"] > .35 or rw > .35
                       else "mixed" if not p["primary"] or p["overlap"] else "single")
        if any("旁瓣" in t or "采样" in t or "复核" in t for t in p["reasons"]):
            p["status"] = "review"
        if p["status"] == "single" and abs(associated[0]["r"]-p["observed"]) > tol:
            p["status"] = "review"
            p["reasons"].append("几何距离与实测峰位偏差过大")
        p["model_primary"] = p["primary"]
        if p["status"] == "review":
            p["primary"] = None
        for s in associated:
            if p["status"] == "review":
                s["status"] = "review"
            elif p["overlap"]:
                s["status"] = "shared" if spread <= 1.e-4 else "merged"
            elif not p["primary"] or abs(s["r"]-p["observed"]) > tol:
                s["status"] = "review"
            else:
                s["status"] = "visible"
            if proxy and s["status"] == "visible":
                s["status"] = "proxy"
            if (view["step"] > delta/2 or any(v in reason for reason in p["reasons"]
                    for v in ("截断", "复核", "采样", "旁瓣"))) and s["status"] == "visible":
                s["status"] = "review"
    from .overlap import evaluate
    evaluate(out,curve,model["partials"],view,result)
    from .peak_support import adjudicate
    adjudicate(out,curve,model["partials"],view,result,geometry)
    out["counts"] = dict(Counter(p["status"] for p in out["peaks"]))
    out["shell_counts"] = dict(Counter(s["status"] for s in shell))
    return out
