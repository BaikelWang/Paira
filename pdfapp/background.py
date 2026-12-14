"""Conservative intensity background test for high-Q single-element X-ray data.

Calibration uses only the measured reciprocal-space grid, scattering factors and
number density. No phase, calculated PDF, fit score or stored reference is used.
See docs/reduction-0.5.2.md for the validation domain and engineering gates.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize_scalar


def integration_weights(x):
    dx = np.diff(x)
    return 0.5 * (np.r_[0., dx] + np.r_[dx, 0.])


def auto_background(q, intensity, kmn, ff2, f2, incoherent, number_density, elements, window):
    """Return S, intensity scale and serializable calibration diagnostics.

    Keep the exact previous normalization on any eligibility/quality failure.
    The net flat offset subsumes an additive residual. Separate flat and
    minimum-based terms are not identifiable without angular corrections.
    """
    info = {"applied": False, "method": "kmn", "policy": "high_q_low_r_v1"}
    def keep(reason):
        info["reason"] = reason
        return kmn, None, info

    if len(elements) != 1 or next(iter(elements)) in {"H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne"}:
        return keep("轻元素或多元素组成沿用原归一化，避免把真实短键当成本底。")
    if window != "none" or q[0] > 1.0 or q[-1] < 18 or len(q) < 300 or np.max(np.diff(q)) > .15:
        return keep("Q 范围、采样或变换窗不适合自动估算平坦本底。")
    if len(q) > 100000 or np.min(intensity) <= 0 or np.min(f2) <= 0:
        return keep("扣本底后存在非正强度、网格过大或散射因子异常，跳过额外扣除。")
    # Only measured points within the transform range, never the padded tail.
    mask = q >= .75*q[-1]
    if np.sum(mask) < 60:
        return keep("高 Q 有效点不足。")
    wh = integration_weights(q[mask])
    wh /= wh.sum()
    def high(a):
        return float(wh @ a[mask])
    def rms(a):
        return float(np.sqrt(np.mean(np.square(a))))
    baseline_bias = abs(high(kmn)-1)
    if baseline_bias < .04:
        return keep("高 Q 均值偏差小于 4%，保留原归一化。")

    # The first interval is used for background estimation, the next only
    # for checking deterioration. Both are diagnostics from the same scan.
    r = np.arange(1, 59, dtype=float)*.02
    train = r <= .800001
    goal = -4*np.pi*number_density*r
    kernel = (2/np.pi)*np.sin(np.outer(r, q))*(integration_weights(q)*q)
    def gap(s):
        return kernel @ (s-1.) - goal
    def quality(s):
        residual = gap(s)
        return dict(train_rmse=rms(residual[train]), check_rmse=rms(residual[~train]),
                    high_mean=high(s), high_rms=high((s-1)**2)**.5)
    old = info["before"] = quality(kmn)
    info.update(high_from=float(q[mask][0]), train_max=.8, check_max=1.16)
    if old["train_rmse"] < 1.0:
        return keep("低 r 偏离有限，保留原归一化。")
    # Normalize incoherent + self scattering over a high-Q interval.
    # Compute scalar-offset candidates from two preprojected vectors.
    self_term = ff2 + incoherent
    target, mean_intensity = high(self_term), high(intensity)
    if not (np.isfinite(target) and target > 0 and np.isfinite(mean_intensity) and mean_intensity > 0):
        return keep("高 Q 自散射尺度无效。")
    base = 1. + (intensity*target - mean_intensity*self_term) / (mean_intensity*f2)
    direction = (intensity/mean_intensity-1.) * (target/f2)
    b0, b1 = high(base), high(direction)
    p0, p1 = kernel @ base, kernel @ direction
    offset = kernel @ np.ones_like(q) + goal
    limit = .90*float(np.min(intensity))
    def model(u):
        flat = u*limit
        alpha = flat/(mean_intensity-flat)
        return flat, alpha, b0 + alpha*b1
    def loss(u):
        _, alpha, mean = model(u)
        if not .7 < mean < 1.3:
            return 1.e30
        delta = ((p0+alpha*p1)/mean-offset)[train]
        return float(delta @ delta)
    fit = minimize_scalar(loss, bounds=(0.,1.), method="bounded",
                          options={"xatol":1.e-7, "maxiter":50})
    if not fit.success or fit.fun >= 1.e29 or fit.x > .998:
        return keep("本底估计触及安全上限或没有收敛。")
    flat, alpha, renorm = model(float(fit.x))
    if fit.x < .002:
        flat, alpha, renorm = model(0.)
    scale = target/(mean_intensity-flat)
    s = (base+alpha*direction)/renorm
    raw = info["offset_only"] = quality(s)
    if (not np.all(np.isfinite(s)) or np.min(s)<-1.e-6 or
            raw["train_rmse"] > .85*old["train_rmse"] or
            raw["check_rmse"] > 1.05*old["check_rmse"] or
            raw["high_rms"] > old["high_rms"]):
        return keep("试扣未同时通过低 r 和高 Q 检查，保留原归一化。")
    # Smooth, even residual with zero intercept. Use a low degree constrained
    # by r_poly = degree*pi/Qmax. Do not overwrite any real-space samples.
    powers = [p for p in (2,4,6) if p*np.pi/q[-1] <= .8]
    used = []
    if len(powers)>=2:
        basis=(q[:,None]/q[-1])**np.array(powers)
        design=(kernel@basis)[train]
        try:
            coeff, _, rank, _=np.linalg.lstsq(design, gap(s)[train], rcond=1.e-6)
        except np.linalg.LinAlgError:
            rank=0
        if rank==len(powers):
            drift=basis@coeff
            trial=s-drift
            score=quality(trial)
            if (np.max(abs(drift))<=.15 and np.min(trial)>=0 and
                    score["train_rmse"] < .85*raw["train_rmse"] and
                    score["check_rmse"] < raw["check_rmse"] and
                    score["high_rms"] <= raw["high_rms"] and
                    abs(score["high_mean"]-1.) < .03):
                s=trial
                used=list(map(float,coeff))
    final = quality(s)
    if not np.all(np.isfinite(list(final.values()))) or not np.isfinite(scale):
        return keep("背景试算出现非有限值。")
    info.update(applied=True, method="high_q_low_r", flat=float(flat),
                intensity_scale=float(scale), s_divisor=float(renorm),
                polynomial_powers=powers if used else [], polynomial_coefficients=used,
                after=final, reason="高 Q 尺度和低 r 本底试算通过。")
    return s, scale, info
