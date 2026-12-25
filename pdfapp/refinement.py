"""Constrained single-phase X-ray PDF refinement using DiffPy PDFfit2."""

import re
from importlib.metadata import version

import numpy as np
from diffpy.pdffit2 import PdfFit
from diffpy.structure.parsers import getParser
from diffpy.structure.spacegroups import get_space_group

from .common import InputError, number


def read_observation(text, *, max_rows=20000):
    if not isinstance(text, str):
        raise InputError("missing_pdf", "请提供实验 G(r) 文本。")
    data_marker = re.search(r"(?im)^\s*#+\s*start\s+data\s*$", text)
    if data_marker:
        text = text[data_marker.end():]
    rows = []
    for line in text.lstrip("\ufeff").splitlines():
        clean = line.partition("#")[0].strip()
        columns = re.split(r"[\s,;]+", clean)
        try:
            float(columns[0])
        except ValueError:
            if rows and clean:
                raise InputError("invalid_pdf_row", "G(r) 数据区出现无法解析的内容。")
            continue
        try:
            values = list(map(float, columns))
        except ValueError as exc:
            raise InputError("invalid_pdf_row", "G(r) 数据区包含无效数值。") from exc
        if len(values) not in (2, 3, 4) or not np.isfinite(values).all():
            raise InputError("invalid_pdf_row", "G(r) 每行应包含 r、G，以及可选的 dG 或 dr、dG。")
        rows.append(values)
    if not 20 <= len(rows) <= max_rows or len({len(row) for row in rows}) != 1:
        raise InputError("invalid_pdf_shape", f"G(r) 需要 20–{max_rows} 行有效数据，且每行列数一致。")
    data = np.asarray(rows)
    steps = np.diff(data[:, 0])
    step = float(np.median(steps))
    if data[0, 0] < 0 or step < 0.001 or not np.allclose(steps, step, rtol=0.003, atol=2e-6):
        raise InputError("invalid_r_grid", "r 需要以 Å 为单位，且为严格递增的等间距网格。")
    if np.max(np.abs(data[:, 1])) == 0:
        raise InputError("empty_signal", "实验 G(r) 全为零，无法精修。")
    if data.shape[1] == 3:
        data = np.column_stack((data[:, :2], np.zeros(len(data)), data[:, 2]))
    weighted = data.shape[1] == 4 and np.any(data[:, 3] != 0)
    if weighted and np.any(data[:, 3] <= 0):
        raise InputError("invalid_uncertainty", "提供 dG 时，每个点都需要正的 dG，或整列用 0 表示等权。")
    return data, step, weighted


def read_structure(text, rmax, *, assume_missing_adp=False):
    if not isinstance(text, str) or not text.strip():
        raise InputError("missing_structure", "请提供 CIF 或 PDFfit2 STRU 结构。")
    text = text.lstrip("\ufeff")
    source_format = "cif" if re.search(r"(?im)^\s*data_", text) else "pdffit"
    try:
        from .crystal_input import CifParser
        parser = CifParser() if source_format == "cif" else getParser(source_format)
        structure = parser.parse(text)
    except InputError:
        raise
    except Exception as exc:
        if isinstance(exc.__context__,InputError):
            raise exc.__context__ from exc
        raise InputError("invalid_structure", "结构解析失败。请检查 CIF/STRU 的晶胞、原子坐标及空间群。") from exc
    lattice = structure.lattice
    lengths = np.asarray(lattice.abcABG()[:3])
    volume = float(lattice.volume)
    images = (4.0 * np.pi / 3.0) * (rmax + float(min(lengths))) ** 3 / max(volume, 1e-12)
    from . import crystal_input
    limited=source_format=='cif' and crystal_input.joint_legacy and rmax<=10.001 and getattr(structure,'_joint_disorder',None) and volume>=1000.
    if not (
        1 <= len(structure) <= (384 if limited else 256 if source_format=="cif" and rmax<=10
                               and all(a.occupancy==1 for a in structure) else 192)
        and np.isfinite(lengths).all()
        and np.isfinite(volume)
        and min(lengths) >= 1
        and len(structure) ** 2 * images <= 18_000_000
    ):
        raise InputError("structure_size", "该晶胞或拟合区间超出工作台计算范围，请缩短 r 上限或使用较小晶胞。")
    if not np.isfinite(structure.xyz).all() or any(not 0 <= a.occupancy <= 1 for a in structure):
        raise InputError("invalid_atoms", "原子坐标应为有限数值，占位率应在 0 到 1 之间。")
    adp_assumptions = 0
    if assume_missing_adp and source_format == "cif":
        for atom in structure:
            if np.allclose(atom.U, 0, atol=1e-12):
                atom.Uisoequiv = 0.005
                adp_assumptions += 1
    encoded = structure.writeStr("pdffit") if source_format == "cif" else text
    spacegroup = getattr(parser, "spacegroup", None)
    if spacegroup is None:
        metadata = getattr(structure, "pdffit", {}) or {}
        try:
            spacegroup = get_space_group(metadata.get("spcgr", ""))
        except ValueError:
            pass
    # CIF parsing returns a Structure without PDFFit metadata. Keep the actual
    # parser group, including a non-default setting, for site-equivalence tests.
    structure._pdfapp_spacegroup = spacegroup
    return structure, encoded, source_format, getattr(spacegroup, "crystal_system", "").upper(), adp_assumptions


def _fit_inputs(pdf_text, config):
    if not isinstance(config, dict):
        raise InputError("invalid_settings", "请提供当前工作流的参数。")
    data, actual_step, weighted = read_observation(pdf_text, max_rows=100000)
    n_raw = len(data)
    rmin = number(config, "rmin", 0, 59)
    rmax = number(config, "rmax", 0.5, 60)
    if rmin >= rmax or rmin < data[0, 0] - 1e-7 or rmax > data[-1, 0] + 1e-7:
        raise InputError("r_range", f"拟合区间须在实验覆盖 {data[0, 0]:g}–{data[-1, 0]:g} Å 内。")
    # Validate the whole measurement first. Only remove the distant tail,
    # retaining the original origin and a 10 A buffer for termination ripples.
    # Never decimate, extrapolate, or crop through a requested fit interval.
    if n_raw - int(data[0, 0] == 0) > 20000:
        stop = np.searchsorted(data[:, 0], rmax + 10. + 1.e-7, side="right")
        if stop - int(data[0, 0] == 0) > 20000:
            raise InputError("invalid_pdf_shape", "保留拟合区间及右侧缓冲后仍超过 20,000 个非零点，请缩短 r 上限。")
        data = data[:stop].copy()
        if not np.any(data[:, 1]):
            raise InputError("empty_signal", "当前计算段没有有效信号。")
    if config.get("rstep") not in (None, ""):
        requested = number(config, "rstep", 0.001, 2)
        if not np.isclose(requested, actual_step, rtol=0.003, atol=2e-6):
            raise InputError("rstep_mismatch", f"实验网格的 r 步长为 {actual_step:g} Å，请按原网格填写。")
    qmax = number(config, "qmax", 0, 60)
    qdamp = number(config, "qdamp", 0, 0.4)
    qbroad = number(config, "qbroad", 0, 0.4, 0)
    scale = number(config, "scale", 0.001, 50, 1)
    delta2 = number(config, "delta2", 0, 15, 0)
    enabled = {}
    for key in ("scale", "lattice", "adp", "delta2", "qdamp"):
        value = config.get(f"refine_{key}", key == "scale")
        if not isinstance(value, bool):
            raise InputError("invalid_parameter", f"refine_{key} 应为布尔值。")
        enabled[key] = value
    if np.count_nonzero((data[:, 0] >= rmin - 1e-7) & (data[:, 0] <= rmax + 1e-7)) < 20:
        raise InputError("short_fit_window", "拟合区间需要至少 20 个实验网格点。")
    settings = {
        "rmin": rmin, "rmax": rmax, "rstep": actual_step, "qmax": qmax,
        "qdamp": qdamp, "qbroad": qbroad, "scale": scale, "delta2": delta2,
    }
    if len(data) < n_raw:
        grid = data[data[:,0]>0,0]
        settings.update(input_points=n_raw, model_grid=[float(grid[0]), float(grid[-1]), len(grid)])
    return data, weighted, settings, enabled


def _lattice_groups(cell, system):
    lengths_equal = np.allclose(cell[:3], cell[0], rtol=1e-5)
    # Preserve the earlier cubic-metric behavior for STRU without a useful space group.
    if system == "CUBIC" or (lengths_equal and np.allclose(cell[3:], 90)):
        return ((1, 2, 3),)
    if system == "TRIGONAL" and lengths_equal and np.allclose(cell[3:], cell[3]):
        return ((1, 2, 3),)
    if system in {"TETRAGONAL", "HEXAGONAL", "TRIGONAL"}:
        if not np.isclose(cell[0], cell[1], rtol=1e-5):
            raise InputError("unsupported_lattice_setting", "该非标准晶胞不能安全建立 a=b 约束，请固定晶格。")
        return ((1, 2), (3,))
    return ((1,), (2,), (3,))


def fit(pdf_text, structure_text, config, *, _prepared=None, uniform_lattice=False,
        assume_missing_adp=False, _auto=None):
    data, weighted, settings, enabled = _prepared if _prepared is not None else _fit_inputs(pdf_text, config)
    rmin, rmax, qmax, qdamp, qbroad, scale, delta2 = (
        settings[k] for k in ("rmin", "rmax", "qmax", "qdamp", "qbroad", "scale", "delta2")
    )
    # A plan is internal, never taken from the request. Its seed for each split
    # is the preceding accepted model on exactly that training split.
    structure, structure_data, source_format, system, adp_assumptions = (
        _auto["structure"] if _auto else
        read_structure(structure_text, rmax, assume_missing_adp=assume_missing_adp))
    seed = _auto["seed"] if _auto else {}
    groups = _auto["groups"] if _auto else None
    cell = structure.lattice.abcABG()
    warnings = []
    if "input_points" in settings:
        warnings.append("长谱已核验全部 %d 点。保留原始步长，模型计算至 %.3f Å，共 %d 个非零点。拟合区间不变。" %
                        (settings["input_points"], settings["model_grid"][1], settings["model_grid"][2]))
    if getattr(structure,'_paira_site_types',None):
        warnings.append('按整胞计数、化学式与 Z 核对位点后缀，元素映射为 '+ '、'.join(k+' → '+v for k,v in structure._paira_site_types.items())+'。未改写原始 CIF。')
    if getattr(structure,'_paira_charged',False):
        warnings.append('按 CIF 的氧化数表核对离子标签与整胞电中性，PDFfit2 计算沿用元素散射权重，未做离子散射因子修正。')
    if getattr(structure,'_paira_rounded_thirds',False):
        warnings.append("CIF 将特殊位置的 1/3 和 2/3 写成有限小数。按精确分数恢复，已核对所有位点重数和整胞化学式。原文件保留。")
    if getattr(structure,"_paira_site_order",False):
        warnings.append("CIF 的旧式重数字段按位点对称群阶解释。已核对每个轨道与整胞化学式，沿用原坐标和占位。")
    if len(structure)>192:
        warnings.append("大晶胞仅在 10 Å 内核验，当前结果不检验远程有序性。")
    if getattr(structure,"_paira_explicit_origin",False):
        warnings.append("按 CIF 明列的对称操作展开，原点与默认空间群设置不同。")
    removed_origin = bool(data[0, 0] == 0)
    if removed_origin:
        data = data[1:]
        warnings.append("PDFfit2 计算时排除 r=0 的原点；原始实验及导出保持完整。")
    fit_rmin = max(rmin, float(data[0, 0]))
    if fit_rmin >= rmax or np.count_nonzero((data[:, 0] >= fit_rmin - 1e-7) & (data[:, 0] <= rmax + 1e-7)) < 20:
        raise InputError("short_fit_window", "排除 r=0 后拟合区间至少需包含 20 个点，请扩大 r 窗。")
    if getattr(structure,'_paira_centered',False):
        warnings.append('显式 C 心三斜晶胞按平移展开，已检查化学式与 Z。')
        if getattr(structure,'_paira_iso_column',False):
            warnings.append('位移张量非正定，该晶胞使用 CIF 中的等效各向同性位移列。')
    if adp_assumptions:
        warnings.append("冻结候选缺失或全零的位移参数以 Uiso=0.005 Å² 作为模型假设，不代表测定值。")
    if enabled["adp"] and not groups and (
        len({a.element for a in structure}) > 1
        or any(not np.allclose(a.U, np.eye(3) * a.Uisoequiv, atol=1e-7) for a in structure)
    ):
        raise InputError("adp_constraint", "统一各向同性 ADP 选项适用于单元素且 ADP 各向同性的结构。请固定此模型的 ADP。")
    signal = "\n".join(" ".join(f"{value:.17g}" for value in row) for row in data) + "\n"
    engine = PdfFit(create_intro=False)
    try:
        engine.read_data_string(signal, "X", qmax, qdamp, "experiment")
        engine.read_struct_string(structure_data, "input")
        engine.setvar(engine.qbroad, qbroad)
        engine.setvar(engine.pscale, scale)
        engine.setvar(engine.delta2, delta2)
        if enabled["lattice"]:
            if uniform_lattice:
                # A single scale for all cell axes gives every ranked phase the same DOF.
                for i in (1, 2, 3):
                    engine.constrain(engine.lat(i), f"@1 * {float(cell[i-1]):.12g}")
                engine.setpar(1, seed["a"]/cell[0] if _auto and _auto.get("pooled") and "a" in seed else 1.0)
            else:
                axes = _auto["axes"] if _auto else _lattice_groups(cell, system)
                for parameter, group in enumerate(axes, start=1):
                    for i in group:
                        engine.constrain(engine.lat(i), f"@{parameter}")
                    engine.setpar(parameter, seed.get("abc"[group[0]-1], engine.lat(group[0])))
        if enabled["scale"]:
            engine.constrain(engine.pscale, "@20 * 2")
            engine.setpar(20, seed.get("scale",scale) / 2)
        if enabled["qdamp"]:
            engine.constrain(engine.qdamp, "@21")
            engine.setpar(21, seed["qdamp"] if seed.get("qdamp",0)>0 else max(qdamp, 0.03))
            warnings.append("本次从样品曲线联合精修 Qdamp，请以同几何标样核对仪器参数。")
        if enabled["delta2"]:
            engine.constrain(engine.delta2, 22)
            engine.setpar(22, max(seed.get("delta2",delta2), 0.0003))
        if enabled["adp"]:
            adp_groups = groups or [list(range(1,len(structure)+1))]
            prior_u = seed.get("u_iso_groups") or ([seed["u_iso"]] if "u_iso" in seed else [])
            for offset, sites in enumerate(adp_groups):
                for i in sites:
                    for var in (engine.u11, engine.u22, engine.u33):
                        engine.constrain(var(i), "@%d" % (4+offset))
                    if _auto and _auto.get("pooled"):
                        # In CIF Uij axes an isotropic tensor carries reciprocal
                        # angle cosines. The angle constraints are fixed throughout.
                        tensor = structure[i-1].U / structure[i-1].Uisoequiv
                        for row,col,var in [(0,1,engine.u12),(0,2,engine.u13),(1,2,engine.u23)]:
                            coeff=float(tensor[row,col])
                            if abs(coeff)>1.e-10:
                                engine.constrain(var(i), "@%d * %.15f" % (4+offset,coeff))
                u = prior_u[offset] if offset < len(prior_u) else engine.getvar(engine.u11(sites[0]))
                engine.setpar(4+offset, max(float(u),.0001) if _auto else float(u))
        engine.pdfrange(1, fit_rmin, rmax)
        if any(enabled.values()):
            engine.refine()
        else:
            engine.calc()
        r, measured, calculated = map(np.asarray, (engine.getR(), engine.getpdf_obs(), engine.getpdf_fit()))
        cell_result = [float(engine.getvar(engine.lat(i))) for i in range(1, 7)]
        summary = {
            "r_points": len(r), "scale": float(engine.getvar(engine.pscale)),
            "a": cell_result[0], "b": cell_result[1], "c": cell_result[2],
            "alpha": cell_result[3], "beta": cell_result[4], "gamma": cell_result[5],
            "qdamp": float(engine.getvar(engine.qdamp)), "qbroad": float(engine.getvar(engine.qbroad)),
            "delta2": float(engine.getvar(engine.delta2)), "atom_count": len(structure),
            "weighting": "1/dG²" if weighted else "等权",
        }
        if enabled["adp"]:
            u_values = [float(engine.getvar(engine.u11(indices[0]))) for indices in adp_groups]
            if not np.all(np.isfinite(u_values)):
                raise InputError("fit_nonfinite", "位移参数产生非有限值。")
            if len(u_values) == 1:
                summary["u_iso"] = u_values[0]
            else:
                summary["u_iso_groups"] = u_values
        residual = measured - calculated
        fit_curves = np.column_stack((r, measured, calculated, residual))
        if weighted:
            weights = 1.0 / np.interp(r, data[:, 0], data[:, 3]) ** 2
        else:
            weights = np.ones(len(r))
        summary["rw"] = float(np.sqrt(np.dot(weights, residual**2) / np.dot(weights, measured**2)))
        fitted_structure = engine.save_struct_string(1)
    except InputError:
        raise
    except Exception as exc:
        raise InputError("fit_engine_error", "PDFfit2 无法完成计算。请检查晶胞、元素、拟合窗和约束。") from exc
    summary_values = [v for v in summary.values() if isinstance(v, (int, float))]
    if not np.isfinite(fit_curves).all() or not np.isfinite(summary_values).all():
        raise InputError("fit_nonfinite", "精修产生无效数值，请检查输入和约束。")
    if min(cell_result[:3]) <= 0 or summary["scale"] <= 0 or summary.get("u_iso", 0.0) < 0:
        warnings.append("拟合结果出现非物理参数，请调整模型或约束后复核。")
    if qmax == 0:
        warnings.append("Q 上限设为 0，模型此次未启用有限 Q 截断。")
    settings = {**settings, "source_format": source_format, "radiation": "X",
                "effective_rmin": fit_rmin, "removed_origin_point": removed_origin,
                "missing_adp_assumption_count": adp_assumptions}
    if enabled["lattice"]:
        settings["lattice_constraint"] = "uniform_scale" if uniform_lattice else "symmetry_axis_lengths_fixed_angles"
    settings.update({f"refine_{key}": value for key, value in enabled.items()})
    return {
        "engine": f"DiffPy PDFfit2 {version('diffpy.pdffit2')}", "initial_cell": list(map(float, cell)),
        "settings": settings, "summary": summary, "warnings": warnings,
        "curves": {"fit": fit_curves.tolist()}, "refined_structure": fitted_structure,
    }


def fit_automatic(pdf_text, structure_text, config, *, estimate_qdamp):
    from .automatic import select_model
    return select_model(pdf_text, structure_text, config, estimate_qdamp=estimate_qdamp)
