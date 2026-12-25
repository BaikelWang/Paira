"""Finite-Q X-ray total scattering reduction using the Glassure 2.2.1 convention."""

from __future__ import annotations

from importlib.metadata import version
import math
import re

import numpy as np
from scipy.integrate import trapezoid

from glassure.normalization import normalize
from glassure.pattern import Pattern
from glassure.scattering_factors import ElementNotImplementedException
from glassure.transform import calculate_sq
from glassure.utility import (
    calculate_f_mean_squared,
    calculate_f_squared_mean,
    calculate_incoherent_scattering,
    convert_density_to_atoms_per_cubic_angstrom,
)

from .common import InputError
from .background import auto_background


SCATTERING_SOURCE = "brown_hubbell"
ATTENUATION = 0.001
FORMULA_TOKEN = re.compile(
    r"(?P<symbol>[A-Z][a-z]?|[()\[\]])(?P<amount>\d+(?:\.\d+)?|\.\d+)?"
)


def _number(config: dict, key: str, label: str, default: float | None = None) -> float:
    value = config.get(key, default)
    try:
        if isinstance(value, bool):
            raise ValueError
        number = float(value)
    except (TypeError, ValueError, OverflowError) as error:
        raise InputError(f"invalid_{key}", f"请输入有效的{label}。") from error
    if not math.isfinite(number):
        raise InputError(f"invalid_{key}", f"{label}必须是有限数值。")
    return number


def _parse_composition(value: object) -> tuple[str, dict[str, float]]:
    message = "请输入有效的化学式，例如 SiO2、Ni、Ca(OH)2 或 Li0.5FePO4。"
    if not isinstance(value, str):
        raise InputError("invalid_composition", message)
    formula = "".join(value.split())
    if not formula or len(formula) > 256:
        raise InputError("invalid_composition", message)

    groups: list[dict[str, float]] = [{}]
    closers: list[str] = []
    next_position = 0
    for token in FORMULA_TOKEN.finditer(formula):
        if token.start() != next_position:
            raise InputError("invalid_composition", message)
        next_position = token.end()
        symbol, amount_text = token.groups()
        amount = float(amount_text) if amount_text else 1.0
        if not math.isfinite(amount) or amount <= 0:
            raise InputError("invalid_composition", message)

        if symbol in "([":
            if amount_text:
                raise InputError("invalid_composition", message)
            closers.append(")" if symbol == "(" else "]")
            groups.append({})
            continue
        if symbol in ")]":
            if not closers or closers.pop() != symbol or not groups[-1]:
                raise InputError("invalid_composition", message)
            group = groups.pop()
        else:
            group = {symbol: 1.0}
        for element, count in group.items():
            groups[-1][element] = groups[-1].get(element, 0.0) + amount * count

    composition = groups[0]
    total = sum(composition.values())
    if closers or next_position != len(formula) or not math.isfinite(total) or total <= 0:
        raise InputError("invalid_composition", message)
    return formula, composition


def _parse_pattern(raw: str, label: str) -> tuple[np.ndarray, np.ndarray, int]:
    if not isinstance(raw, str) or not raw.strip():
        raise InputError("missing_pattern", f"请提供{label}强度数据。")
    rows = []
    width = 0
    chi_header = False
    declared_points = None
    for line_number, raw_line in enumerate(raw.lstrip("\ufeff").splitlines(), start=1):
        line = raw_line.partition("#")[0].strip()
        if not line or line.startswith((";", "//", "!")):
            continue
        if not rows and re.fullmatch(r"2[- ]?theta\s+angle\s+\(degrees?\)", line, re.I):
            chi_header = True
            continue
        if chi_header and not rows and declared_points is None and re.fullmatch(r"[1-9][0-9]{0,7}", line):
            declared_points = int(line)
            continue
        fields = [field.strip() for field in line.split(",")] if "," in line else line.split()
        try:
            x_value = float(fields[0].replace("D", "E").replace("d", "e"))
        except ValueError:
            if not rows:
                continue  # Leading textual headers are retained in the original input.
            raise InputError("invalid_pattern_row", f"{label}第 {line_number} 行的横轴不是数值。") from None
        if len(fields) not in (2, 3) or (width and len(fields) != width):
            raise InputError("invalid_pattern_row", f"{label}第 {line_number} 行须与其他数据行一样包含两列或三列。")
        width = len(fields)
        try:
            values = [x_value] + [float(field.replace("D", "E").replace("d", "e")) for field in fields[1:]]
        except ValueError as error:
            raise InputError("invalid_pattern_row", f"{label}第 {line_number} 行的强度或不确定度不是数值。") from error
        if not all(map(math.isfinite, values)) or (width == 3 and values[2] < 0):
            raise InputError("invalid_pattern_row", f"{label}第 {line_number} 行须为有限数值，且不确定度须非负。")
        rows.append(values[:2])

    if declared_points is not None and declared_points != len(rows):
        raise InputError("chi_count_mismatch", f"{label} CHI 声明 {declared_points} 个数据点，实读 {len(rows)} 个。请检查文件是否完整。")
    if len(rows) < 3:
        raise InputError("too_few_points", f"{label}至少需要 3 个数据点。")
    x, intensity = np.asarray(rows, dtype=float).T
    steps = np.diff(x)
    if np.all(steps < 0):
        return x[::-1], intensity[::-1], width
    if np.any(steps <= 0):
        raise InputError("invalid_pattern_grid", f"{label}横轴必须严格单调且没有重复点。")
    return x, intensity, width


def _to_q(x: np.ndarray, axis: str, wavelength: float | None, label: str) -> np.ndarray:
    if x[0] < 0 or (axis == "two_theta" and x[-1] > 180):
        raise InputError("invalid_pattern_axis", f"{label}的 Q 须非负，或 2θ 须位于 0 到 180°。")
    if axis == "q":
        return x
    with np.errstate(over="ignore", invalid="ignore"):
        q = (4.0 * np.pi * np.sin(np.deg2rad(x / 2.0))) / wavelength
    if not np.all(np.isfinite(q)) or np.any(np.diff(q) <= 0):
        raise InputError("invalid_pattern_axis", f"{label}无法转换为严格递增的有限 Q 值，请检查 2θ 和波长。")
    return q


def _check_coverage(q: np.ndarray, qmin: float, qmax: float, label: str) -> None:
    tolerance = 32 * np.finfo(float).eps * max(1.0, qmax)
    if qmin < q[0] - tolerance or qmax > q[-1] + tolerance:
        raise InputError(
            "q_coverage",
            f"{label}的 Q 范围 [{q[0]:.5g}, {q[-1]:.5g}] Å⁻¹ 无法覆盖"
            f"所选 [{qmin:.5g}, {qmax:.5g}] Å⁻¹，请缩小 Q 范围或提供覆盖完整的数据。",
        )


def _finite_sine_transform(q: np.ndarray, fq: np.ndarray, r: np.ndarray, window: str) -> np.ndarray:
    # np.sinc(x) is sin(pi*x)/(pi*x), including the continuous limit at zero.
    signal = fq * np.sinc(q / q[-1]) if window == "lorch" else fq
    result = np.empty_like(r)
    block_size = max(1, min(len(r), 1_000_000 // len(q)))
    for start in range(0, len(r), block_size):
        block = slice(start, start + block_size)
        kernel = np.sin(np.outer(r[block], q))
        kernel *= signal
        result[block] = (2.0 / np.pi) * trapezoid(kernel, x=q, axis=1)
    return result


def reduce(sample_text,background_text,config):
    if isinstance(config,dict) and (config.get("reduction_method") in ("joint","balanced") or
            ("reduction_method" not in config and ("qmax" not in config or "background_scale" not in config or "ruland" in config or "qmaxinst" in config or "sample_monitor" in config or "sample_transmission" in config))):
        from .adaptive import choose
        return choose(sample_text,background_text,config)
    if isinstance(config,dict) and 'ruland' in config:
        raise InputError('profile','仪器响应需使用联合归约。')
    return _standard(sample_text,background_text,config)


def _standard(sample_text: str, background_text: str, config: dict) -> dict:
    """Reduce paired intensity measurements to Faber–Ziman S(Q), F(Q), and G(r)."""
    if (isinstance(sample_text, str) and isinstance(background_text, str)
            and sample_text.strip() and sample_text == background_text):
        raise InputError("identical_sample_background", "样品和背景内容完全相同。请提供对应的独立背景数据。")
    if not isinstance(config, dict):
        raise InputError("invalid_settings", "请提供归约设置。")

    method = config.get("reduction_method", "auto")
    if method not in ("kmn", "auto"):
        raise InputError("invalid_reduction_method", "请选择自动归约或原始 KMN。")
    axis = config.get("axis")
    unit = config.get("axis_unit")
    if axis not in ("q", "two_theta") or unit not in ("1/angstrom", "degrees"):
        raise InputError("invalid_axis_unit", "请明确选择横轴及单位：Q（Å⁻¹）或 2θ（°）。")
    if (axis, unit) not in (("q", "1/angstrom"), ("two_theta", "degrees")):
        raise InputError("invalid_axis_unit", "横轴与单位不匹配。Q 使用 Å⁻¹，2θ 使用 °。")
    wavelength = None
    if axis == "two_theta":
        wavelength = _number(config, "wavelength", "X 射线波长（Å）")
        if wavelength <= 0:
            raise InputError("invalid_wavelength", "将 2θ 转换为 Q 时，X 射线波长（Å）须大于零。")

    formula, composition = _parse_composition(config.get("composition"))
    density = _number(config, "density", "质量密度（g/cm³）")
    scale = _number(config, "background_scale", "背景比例", 1.0)
    qmin = _number(config, "qmin", "Qmin（Å⁻¹）")
    qmax = _number(config, "qmax", "Qmax（Å⁻¹）")
    rmax = _number(config, "rmax", "rmax（Å）", 20.0)
    rstep = _number(config, "rstep", "r 步长（Å）", 0.02)
    window = config.get("window", "none")
    if density <= 0:
        raise InputError("invalid_density", "质量密度（g/cm³）须大于零。")
    if scale < 0:
        raise InputError("invalid_background_scale", "背景比例须为非负数。")
    if not 0 <= qmin < qmax:
        raise InputError("invalid_q_range", "归约范围须满足 0 ≤ Qmin < Qmax。")
    if not 0 < rstep <= rmax:
        raise InputError("invalid_r_grid", "实空间范围须满足 0 < r 步长 ≤ rmax。")
    if window not in ("none", "lorch"):
        raise InputError("invalid_window", "请选择无窗或 Lorch 窗。")
    ratio = rmax / rstep
    adjusted_ratio = ratio + 8 * np.finfo(float).eps * max(ratio, 1.0)
    if adjusted_ratio >= 10_000:
        raise InputError("invalid_r_grid", "实空间网格最多支持 10,000 个点，请增加 r 步长或减小 rmax。")
    # Retain r = 0 and a uniform grid, snapping an exact endpoint through roundoff.
    intervals = math.floor(adjusted_ratio)
    r = rstep * np.arange(intervals + 1)

    sample_x, sample, sample_columns = _parse_pattern(sample_text, "样品")
    background_x, background, background_columns = _parse_pattern(background_text, "背景")
    if np.array_equal(sample_x, background_x) and np.array_equal(sample, background):
        raise InputError("identical_sample_background", "样品和背景的横轴与强度完全相同。请提供对应的独立背景数据。")
    sample_q = _to_q(sample_x, axis, wavelength, "样品")
    background_q = _to_q(background_x, axis, wavelength, "背景")
    from .adaptive import validate_grid
    for x,label in [(sample_q,"样品"),(background_q,"本底")]:
        validate_grid(x,qmin,qmax,label)
    # A contiguous zero tail is padding, not usable high-Q coverage.
    usable = []
    for xq, signal, label in ((sample_q, sample, "样品"), (background_q, background, "本底")):
        nz = np.flatnonzero(signal)
        padding = len(nz) and len(xq)-1-nz[-1] >= 8
        usable.append(float(xq[nz[-1]]) if padding else float(xq[-1]))
        if padding and qmax > usable[-1]+1.e-8 and (label=="样品" or scale>0):
            raise InputError("zero_tail", f"{label}末端连续补零，有效上限为 {xq[nz[-1]]:.6g} Å⁻¹。请核对 Q 上限。")
    _check_coverage(sample_q, qmin, qmax, "样品")
    _check_coverage(background_q, qmin, qmax, "背景")
    tolerance = 32 * np.finfo(float).eps * max(1.0, qmax)
    selected = (sample_q > qmin + tolerance) & (sample_q < qmax - tolerance)
    if not np.any(selected):
        raise InputError("too_few_q_points", "所选 Q 范围内没有足够的实测采样点，请扩大 Q 范围。")
    q = np.r_[qmin, sample_q[selected], qmax]
    if len(q) * len(r) > 100_000_000:
        raise InputError("transform_grid_too_large", "Q 与 r 网格组合超过直接积分的规模上限，请缩小范围或增加 r 步长。")
    with np.errstate(over="ignore", invalid="ignore"):
        intensity = np.interp(q, sample_q, sample) - scale * np.interp(q, background_q, background)
    if not np.all(np.isfinite(intensity)) or not np.any(intensity > 0):
        raise InputError("degenerate_intensity", "扣除背景后出现非有限值或没有正强度，请检查数据和背景比例。")

    # Krogh–Moe–Norman normalization and Faber–Ziman S(Q) use distinct
    # composition-weighted <f²> and <f>² and include incoherent scattering.
    # https://glassure.readthedocs.io/en/stable/theory.html
    try:
        atomic_density = convert_density_to_atoms_per_cubic_angstrom(composition, density)
        incoherent = calculate_incoherent_scattering(composition, q, SCATTERING_SOURCE)
        f_squared_mean = calculate_f_squared_mean(composition, q, SCATTERING_SOURCE)
        f_mean_squared = calculate_f_mean_squared(composition, q, SCATTERING_SOURCE)
    except (ElementNotImplementedException, KeyError) as error:
        raise InputError("unsupported_element", f"化学式 {formula} 包含当前散射因子数据未覆盖的元素。") from error
    except ValueError as error:
        raise InputError("scattering_factor_q_range", "所选 Q 范围超出 Brown–Hubbell 散射因子表的覆盖范围。") from error
    if not math.isfinite(atomic_density) or atomic_density <= 0:
        raise InputError("invalid_density", "质量密度无法转换为有效的原子数密度，请检查化学式和质量密度。")

    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        normalization_scale, coherent = normalize(
            Pattern(q, intensity), atomic_density, f_squared_mean, f_mean_squared, incoherent, ATTENUATION
        )
        sq = calculate_sq(coherent, f_squared_mean, f_mean_squared).y
        fq = q * (sq - 1.0)
    if not math.isfinite(normalization_scale) or normalization_scale <= 0 or not np.all(np.isfinite(fq)):
        raise InputError("normalization_failed", "归一化未得到有效的正比例，请检查密度、Q 范围和背景比例。")

    with np.errstate(over="ignore", invalid="ignore"):
        calibration = {"applied":False, "method":"kmn", "reason":"用户选择原始 KMN。"}
        original_scale = float(normalization_scale)
        if "ruland" in config:
            from .adaptive import calibrated
            wavelength=_number(config,"wavelength","Ruland 修正所需波长（Å）")
            sq,normalization_scale,calibration=calibrated(q,intensity,f_squared_mean,
                f_mean_squared,incoherent,wavelength,_number(config,"ruland","Ruland"),
                _number(config,"scale_from","高 Q 定标起点",5*qmax/6))
            fq=q*(sq-1.)
        elif method == "auto":
            sq, new_scale, calibration = auto_background(
                q, intensity, sq, f_squared_mean, f_mean_squared, incoherent,
                atomic_density, composition, window)
            if calibration["applied"]:
                # Export the intensity actually used to reconstruct S(Q).
                intensity = intensity - calibration["flat"]
                normalization_scale = new_scale
                fq = q * (sq - 1.)
        gr = _finite_sine_transform(q, fq, r, window)
    if not np.all(np.isfinite(gr)):
        raise InputError("transform_failed", "积分得到非有限结果，请检查强度和归约参数。")

    max_q_step = float(np.max(np.diff(q)))
    negative_fraction = float(np.mean(intensity < 0))
    high_q_cutoff = qmax - 0.2 * (qmax - qmin)
    high_q_mask = q > high_q_cutoff
    high_q = np.r_[high_q_cutoff, q[high_q_mask]]
    high_sq = np.r_[np.interp(high_q_cutoff, q, sq), sq[high_q_mask]]
    high_q_fraction = (high_q - high_q_cutoff) / (qmax - high_q_cutoff)
    high_q_deviation = high_sq - 1.0
    deviation_scale = max(1.0, float(np.max(np.abs(high_q_deviation))))
    scaled_deviation = high_q_deviation / deviation_scale
    high_q_mean_s = 1 + deviation_scale * float(trapezoid(scaled_deviation, x=high_q_fraction))
    high_q_rms = deviation_scale * math.sqrt(float(trapezoid(scaled_deviation**2, x=high_q_fraction)))

    warnings = []
    aligned = sample_q.shape == background_q.shape and np.allclose(sample_q, background_q, rtol=1e-9, atol=1e-9)
    if not aligned:
        warnings.append("样品与背景的采样坐标不一致，已在共同覆盖范围内插值。请核对实验几何、波长与本底身份。")
    if negative_fraction:
        warnings.append(f"扣背景后有 {negative_fraction:.1%} 的采样点为负强度。")
    if r[-1] * max_q_step > np.pi:
        warnings.append(f"最大 Q 间隔为 {max_q_step:.3g} Å⁻¹，实空间高 r 端可能欠采样。")
    if rstep * qmax > np.pi:
        warnings.append("r 步长超过 π/Qmax，可能漏掉实空间振荡。")
    if abs(high_q_mean_s-1.) > .05:
        warnings.append("高 Q 端 S(Q) 均值偏离 1 超过 5%，请复核归一化、仪器修正与样品本底。")
    if "ruland" in config:
        warnings.append("采用指定的 Ruland 修正。未补做吸收和偏振校正，勿与已扣康普顿项的数据叠用。")
    if calibration["applied"]:
        warnings.append("自动扣除额外平坦本底。低 r 估计区不作结构解释，未假定仪器几何或吸收参数。")
    if sample_columns == 3 or background_columns == 3:
        warnings.append("输入的第三列为逐点不确定度；本次归约未进行误差传播。")

    engine = f"Glassure {version('glassure')}"
    return {
        "engine": engine,
        "calibration": calibration,
        "curves": {
            "reciprocal": np.column_stack((q, intensity, sq, fq)).tolist(),
            "pdf": np.column_stack((r, gr)).tolist(),
        },
        "summary": {
            "q_points": len(q),
            "r_points": len(r),
            "qmin": qmin,
            "qmax": qmax,
            "rmax": float(r[-1]),
            "normalization_scale": float(normalization_scale),
            "atomic_density": float(atomic_density),
            "high_q_mean_s": high_q_mean_s,
            "high_q_rms_s_minus_one": high_q_rms,
            "high_q_min": float(high_q_cutoff),
            "radial_resolution": float(np.pi / qmax),
            "negative_intensity_fraction": negative_fraction,
            "sample_q_min": float(sample_q[0]),
            "sample_q_max": usable[0],
            "background_q_min": float(background_q[0]),
            "background_q_max": usable[1],
            "background_grid_aligned": bool(aligned),
        },
        "settings": {
            "axis": axis,
            "axis_unit": unit,
            "wavelength": wavelength,
            "composition": formula,
            "density": density,
            "background_scale": scale,
            "qmin": qmin,
            "qmax": qmax,
            "rmax": float(r[-1]),
            "rstep": rstep,
            "window": window,
            "reduction_method": method,
            **({"ruland":calibration["ruland"],"scale_from":calibration["high_from"]} if "ruland" in config else {}),
            "normalization": "ruland_high_q" if "ruland" in config else "high_q_low_r" if calibration["applied"] else "krogh_moe_norman",
            "normalization_attenuation": None if "ruland" in config or calibration["applied"] else ATTENUATION,
            "kmn_scale": original_scale,
            "flat_background": calibration.get("flat", 0.0),
            "s_divisor": calibration.get("s_divisor", 1.0),
            "residual_polynomial": calibration.get("polynomial_coefficients", []),
            "structure_factor": "faber_ziman",
            "scattering_factors": SCATTERING_SOURCE,
            "scattering_reference": engine,
            "low_q_extrapolation": "none",
            "transform": "finite_q_sine_trapezoid",
        },
        "warnings": warnings,
    }
