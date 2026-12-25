"""Search a frozen collection by element set, then fit every matching candidate."""

from hashlib import sha256
import json
from pathlib import Path
import re

from .common import InputError
from .adequacy import assess
from .evidence_rules import observation_evidence, combine
from .refinement import _fit_inputs, fit, read_observation


CATALOG = Path(__file__).with_name("catalog")
SYMBOLS = frozenset("""
H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr
Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm
Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No
Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og
""".split())
LIMITS = (
    "仅比较冻结候选库中与所给元素集合完全相同的周期性单相结构；库内不覆盖所有材料、无序或多相模型。",
    "候选排序只反映当前 r 窗、Q 范围、权重和精修约束下的 Rw，不是物相概率或唯一鉴定。",
    "玻璃、局部有序或混相可与某个晶态候选有相似峰；需要额外数据或合适的模型才能判定。",
)


def parse_elements(text):
    if not isinstance(text, str) or not 1 <= len(text) <= 128:
        raise InputError("invalid_elements", "请输入元素列表，例如 Ni 或 Ca,Si,O。")
    parts = [token.title() for token in re.split(r"[,，、\s]+", text.strip()) if token]
    if not parts or any(token not in SYMBOLS for token in parts):
        raise InputError("invalid_elements", "仅接受元素符号列表，例如 Ni 或 Ca,Si,O。")
    return tuple(sorted(set(parts)))


def _manifest():
    try:
        raw = (CATALOG / "manifest.json").read_bytes()
        catalog = json.loads(raw)
        if catalog["schema"] != 1 or not isinstance(catalog["entries"], list):
            raise ValueError("unsupported catalog")
        return catalog, sha256(raw).hexdigest()
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise InputError("catalog_unavailable", "无法读取或校验冻结候选库版本。") from exc


def _read_entry(entry):
    try:
        filename = entry["file"]
        if not re.fullmatch(r"[a-z0-9_-]+\.cif", filename):
            raise ValueError("invalid catalog path")
        data = (CATALOG / filename).read_bytes()
        if sha256(data).hexdigest() != entry["sha256"]:
            raise ValueError("digest mismatch")
        return data.decode("utf-8-sig")
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise InputError("catalog_asset_invalid", "候选结构文件缺失或者完整性校验失败。") from exc


def _candidate_metadata(entry):
    return {key: entry[key] for key in (
        "id", "name", "formula", "spacegroup", "family", "source_url", "source_kind",
        "license", "license_url", "sha256", "upstream_sha256", "equivalent_ids", "notes",
        "download_url", "supplementary_sources",
    ) if key in entry}


def _config_for_data(gr_text, settings):
    if not isinstance(settings, dict):
        raise InputError("invalid_settings", "请提供当前工作流的参数。")
    data, _, _ = read_observation(gr_text)
    r = data[:, 0]
    rmin, rmax = max(1.5, float(r[0])), min(10.0, float(r[-1]))
    if not any(key in settings for key in ("rmin", "rmax")) and sum((r >= rmin) & (r <= rmax)) < 20:
        rmin, rmax = float(r[0]), float(r[-1])
    defaults = {"rmin": rmin, "rmax": rmax, "qmax": 0, "qdamp": 0, "refine_scale": True, "refine_lattice": True}
    settings = {**defaults, **settings}
    prepared = _fit_inputs(gr_text, settings)
    return settings, prepared


def _check_physical(result):
    stats = result["summary"]
    if stats["scale"] <= 0 or stats.get("u_iso", 0.0) < 0 or not 0 <= stats["qdamp"] <= 0.4:
        raise InputError("nonphysical_fit", "拟合产生非物理比例因子、ADP 或仪器阻尼值。")
    if any(not 0.9 <= stats[key] / starting <= 1.1
           for key, starting in zip(("a", "b", "c"), result["initial_cell"][:3])):
        raise InputError("large_lattice_change", "拟合晶轴偏离来源结构超过 10%，该解不参与候选排序。")


def _failed(entry, stage, exc):
    result = {**_candidate_metadata(entry), "stage": stage, "code": exc.code, "message": exc.message}
    if exc.code == "fit_engine_error" and exc.__cause__:
        result["engine_detail"] = str(exc.__cause__).strip()[:200]
    return result


def _preview(data):
    view = data[(data[:,0] >= 1.) & (data[:,0] <= 20.)]
    return view[::max(1,(len(view)+1199)//1200),:2].tolist()

def search(request):
    import os
    if os.environ.get("PAIRA_THEORY_DIR"):
        from .theory import search_theory
        return search_theory(request)
    return _legacy_search(request)


def _legacy_search(request):
    if not isinstance(request, dict):
        raise InputError("invalid_search", "请输入 G(r)、元素和拟合参数。")
    gr_text = request.get("gr_text")
    elements = parse_elements(request.get("elements"))
    settings, prepared = _config_for_data(gr_text, request.get("settings", {}))
    data, weighted, numeric, enabled = prepared
    screen_settings = {key: key == "scale" and active for key, active in enabled.items()}
    manifest, digest = _manifest()
    ranked, failures, screens, equivalents = [], [], [], []
    eligible = [entry for entry in manifest["entries"] if sorted(entry["elements"]) == list(elements)]
    tested = []
    families = set()
    fitting_notes = []
    if enabled["adp"] and len(elements) > 1:
        # A common isotropic ADP for unlike species can bias model comparison.
        enabled = {**enabled, "adp": False}
        prepared = data, weighted, numeric, enabled
        fitting_notes.append("多元素检索对所有候选统一固定 ADP；原单元素 ADP 精修选项未用于排序。")
    if enabled["qdamp"]:
        fitting_notes.append("本次候选分别精修 Qdamp，候选得分可能受仪器与结构参数相关性影响。")

    for entry in eligible:
        metadata = _candidate_metadata(entry)
        if entry["family"] in families:
            equivalents.append({**metadata, "reason": "与已入选项同属一个 PDF 等价结构家族。"})
            continue
        families.add(entry["family"])
        tested.append(metadata)
        try:
            structure = _read_entry(entry)
        except InputError as exc:
            failures.append(_failed(entry, "integrity", exc))
            continue
        screen = None
        try:
            screened = fit(gr_text, structure, settings, _prepared=(data, weighted, numeric, screen_settings),
                           assume_missing_adp=True)
            screen = screened["summary"]["rw"]
            screens.append({"id": entry["id"], "rw": screen})
        except InputError as exc:
            failures.append(_failed(entry, "screen", exc))
        try:
            refined = fit(gr_text, structure, settings, _prepared=prepared, uniform_lattice=True,
                          assume_missing_adp=True)
            _check_physical(refined)
        except InputError as exc:
            failures.append(_failed(entry, "refinement", exc))
            continue
        ranked.append({**metadata, "rw": refined["summary"]["rw"], "screen_rw": screen, "fit": refined})

    ranked.sort(key=lambda row: (row["rw"], row["id"]))
    for rank, row in enumerate(ranked, start=1):
        row["rank"] = rank
    status = "ranked_candidates"
    if not eligible:
        status = "no_candidate"
    elif not ranked:
        status = "no_valid_fit"
    elif len(ranked) == 1:
        status = "insufficient_candidate_families"
    adequacy = assess(ranked[0]["fit"]["curves"]["fit"], ranked[0]["rw"]) if ranked else assess([], None)
    shape = observation_evidence(data, numeric["qmax"], numeric["qdamp"])
    adequacy = combine(adequacy,shape,bool(ranked))
    if ranked and adequacy["restrict_crystalline_claim"]:
        status = "crystalline_evidence_insufficient"
    return {
        "adequacy": adequacy, "status": status,
        "observed_preview": _preview(data) if not ranked else None,
        "assignment_status": "not_determined",
        "elements": list(elements),
        "catalog_version": manifest["version"],
        "catalog_sha256": digest,
        "ranked": ranked,
        "failures": failures,
        "coverage": {
            "catalog_size": len(manifest["entries"]),
            "covered_element_sets": sorted({",".join(sorted(entry["elements"])) for entry in manifest["entries"]}),
            "entries_matched": len(eligible), "family_count": len(families), "valid_fit_count": len(ranked),
            "completeness": "bounded_frozen_catalog",
        },
        "diagnostics": {
            "limits": list(LIMITS), "warnings": fitting_notes,
            "candidates": tested, "equivalents_excluded": equivalents, "quick_screen": screens,
            "rw_gap": ranked[1]["rw"] - ranked[0]["rw"] if len(ranked) >= 2 else None,
            "weighting": "1/dG²" if weighted else "等权",
            "settings": {**numeric, **{f"refine_{key}": value for key, value in enabled.items()}},
            "lattice_constraint": "uniform_scale" if enabled["lattice"] else "fixed",
            "removed_origin_point": bool(data[0, 0] == 0),
            "missing_adp_u_iso_angstrom2": 0.005,
            "provenance_used_for_selection": False,
        },
    }
