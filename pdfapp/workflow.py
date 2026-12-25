"""Bind each single-phase search to the exact experimental PDF it received."""

from hashlib import sha256
import re

from . import __version__
from .common import InputError
from .reduction import reduce
from .search import search


def digest(text):
    return sha256(text.encode("utf-8")).hexdigest()


def find_candidates(request, upstream=None):
    config = request.get("settings", request.get("config", {}))
    if not isinstance(config, dict):
        raise InputError("invalid_settings", "检索参数应为 JSON 对象。")
    config = dict(config)
    elements = config.pop("elements", request.get("elements"))
    observation = request.get("gr_text")
    if not isinstance(observation, str):
        raise InputError("missing_pdf", "请提供实验 G(r)。")
    lineage = {"gr_sha256": digest(observation), "app_version": __version__,
               "input_role": "reduced_xray_pdf", "units": {"r": "Å", "G": "Å⁻²"},
               "origin": "uploaded_gr"}
    if upstream:
        lineage.update(upstream)
    elif isinstance(request.get("provenance"),dict):
        lineage["submitted_provenance"]=request["provenance"]
    result = search({"gr_text": observation, "elements": elements, "settings": config, "provenance": lineage})
    result["lineage"] = lineage
    return result


def analyze(request):
    sample, background = request.get("sample_text"), request.get("background_text")
    reduced = reduce(sample, background, request["config"])
    config = reduced["settings"]
    # Round-trip all coordinates and ordinates without display rounding.
    from .experiment import gr_text
    reduced['origin_hashes']={k:digest(request[k]) for k in ('sample_text','background_text')}
    reduced['geometry_review']=isinstance(request.get('provenance'),dict) and request['provenance'].get('background_geometry_basis')=='exploratory'
    observation = gr_text(reduced)
    elements = ",".join(dict.fromkeys(re.findall(r"[A-Z][a-z]?", config["composition"])))
    hashes = {"sample_text": digest(sample), "background_text": digest(background)}
    reduced.update({"input_hashes": hashes, "app_version": __version__})
    lineage = {"origin": "native_reduction", "input_hashes": hashes, "reduction_settings": config,
               "reduction_engine": reduced["engine"], "reduction_warnings": reduced["warnings"],
               "input_roles": {"sample_text": "sample_intensity", "background_text": "background_intensity"},
               "intensity_axis": config["axis"], "intensity_axis_unit": config["axis_unit"]}
    search_config = {"elements": elements, "qmax": config["qmax"], "window": config["window"]}
    answer = {"reduction": reduced, "gr_text": observation, "search_config": search_config}
    try:
        ranked = find_candidates({"gr_text": observation, "config": search_config}, lineage)
    except InputError as exc:
        answer.update({"status": "partial", "search_error": {"code": exc.code, "message": exc.message}})
        return answer
    cautions = ["本次归约使用有限 Qmin，拟合使用相同 Qmax；低 Q 截断未单独建模。"]
    if config["window"] == "lorch":
        cautions.append("本次 G(r) 使用 Lorch 窗，候选正演未应用同一窗函数；排序仅供探索，建议用无窗数据复核。")
    ranked["workflow_warnings"] = cautions
    answer.update({"status": "complete", "search": ranked})
    return answer
