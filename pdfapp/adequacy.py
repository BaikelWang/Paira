"""Conservative interpretation of a periodic fit over a finite real-space window."""
import numpy as np

RULE = {"version": "r-space-adequacy-v1", "minimum_span_A": 6.0, "minimum_last_r_A": 8.0,
        "weak_tail_ratio": 0.30, "poor_weighted_rw": 0.55, "poor_tail_rw": 0.85,
        "poor_fit_rw": 0.60}

def assess(curves, rw):
    if not curves:
        return {"status": "no_model", "rule": RULE["version"], "restrict_crystalline_claim": True,
                "message": "缺少可比较的周期结构，无法评估晶体模型。"}
    data = np.asarray(curves, dtype=float)
    r, y, _, residual = data.T
    sufficient = len(r) >= 60 and r[-1]-r[0] >= RULE["minimum_span_A"] and r[-1] >= RULE["minimum_last_r_A"]
    near, _, far = np.array_split(np.arange(len(r)),3)
    rms = lambda v: float(np.linalg.norm(v) / np.sqrt(len(v)))
    local, distant = rms(y[near]), rms(y[far])
    ratio = distant/local if local>0 else None
    tail_rw = rms(residual[far])/distant if distant>0 else None
    weak = ratio is not None and ratio < RULE["weak_tail_ratio"]
    poor_tail = tail_rw is None or tail_rw >= RULE["poor_tail_rw"]
    if sufficient and weak and poor_tail and rw >= RULE["poor_weighted_rw"]:
        status = "short_range_or_disordered"
        message = "长程信号相对较弱，周期模型在远端失配。可考虑非晶、短程有序、纳米尺寸或仪器阻尼；当前曲线不足以指认晶相。"
    elif rw >= RULE["poor_fit_rw"]:
        status = "poor_periodic_fit"
        message = "周期模型仍有明显残差，请检查库缺相、处理条件及无序；候选仅供查看。"
    elif not sufficient:
        status = "limited_r_window"
        message = "有效 r 范围或采样点不足以评价远程有序性；保留拟合供比较。"
    else:
        status = "periodic_model_comparable"
        message = "该周期模型可用于比较，晶相身份仍待独立证据确认。"
    return {"status":status,"rule":RULE["version"],"restrict_crystalline_claim":status!="periodic_model_comparable",
            "message":message,"weighted_rw":float(rw),"tail_to_near_rms":ratio,"tail_unweighted_rw":tail_rw,
            "near_range_A":[float(r[near[0]]),float(r[near[-1]])],"tail_range_A":[float(r[far[0]]),float(r[far[-1]])],
            "thresholds":RULE}
