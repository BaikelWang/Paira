"""Calculate one measured sequence frame independently of its neighbours."""
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

from .common import InputError
from .mixture import compare, _observation
from .sequence import GR_FIELDS, gr_record


def tutorial_library():
    base = Path(__file__).resolve().parent.parent / "example_cache/m3-sequence/models"
    records = []
    refs = json.loads((base / "references.json").read_bytes())
    for name in ("orthorhombic", "tetragonal"):
        ref = refs[name]
        file = base / ("srfe_" + name + ".cif")
        if sha256(file.read_bytes()).hexdigest() != ref["sha256"]:
            raise InputError("model_hash", "结构参考文件与冻结记录不符。")
        entry = {**ref, "id": name, "family": name, "file": file.name, "name": ref["spacegroup"],
                 "formula": "SrFe2As2", "elements": ["Sr", "Fe", "As"],
                 "source_kind": "literature_reference_models"}
        records.append((entry, base))
    version = sha256("".join(row["sha256"] for row, _ in records).encode()).hexdigest()
    return records, {"catalog_version": "SrFe2As2-literature-references", "catalog_sha256": version}


def run(payload):
    frame, recipe = payload["frame"], payload["recipe"]
    text = frame["text"]
    settings = recipe["settings"].copy()
    reduction = None
    integrated = None
    experiment = None
    if recipe["input_kind"] == "gr":
        text, experiment = gr_record(text, settings, frame["id"], has_elements=bool(recipe.get("elements")))
        for field in GR_FIELDS:
            if experiment[field] is None:
                settings.pop(field, None)
            else:
                settings[field] = experiment[field]
    elif recipe["input_kind"] in ("intensity","detector"):
        from .reduction import reduce
        from .workflow import digest
        cfg = recipe["reductions"][frame["reduction_id"]]
        if recipe["input_kind"] == "detector":
            from .sequence_images import integrate_frame
            integrated=integrate_frame(recipe,frame)
            curves=integrated["curves"]
            text,bg=("".join(f"{q:.17g} {i:.17g}\n" for q,i,_ in curves[role]) for role in ("sample","background"))
        else:
            bg = recipe["backgrounds"][frame["background"]]
        reduced = reduce(text, bg, cfg)
        used = reduced["settings"]
        text = "".join(f"{r:.17g} {g:.17g}\n" for r, g in reduced["curves"]["pdf"])
        settings.update(qmax=used["qmax"], window=used["window"])
        # Integration/reduction supplies numerical settings, not an independent
        # check of the source metadata or detector/background geometry.
        experiment = {"level":"explore","skip_fit":None,"probe":"xray",
                      "qmax":used["qmax"],"window":used["window"],"changes":[],
                      "warnings":["该帧按序列配方归约，保留拟合趋势，实验条件未独立核实。"]}
        reduction = {"settings": used, "engine": reduced["engine"], "warnings": reduced["warnings"],
                     "background_sha256": digest(bg), "gr_sha256": digest(text),
                     "curves": reduced["curves"]}
    data, _, _, _ = _observation(text, settings)
    if experiment and experiment["skip_fit"]:
        reason = experiment["skip_fit"]
        comparison = {"status":"not_run", "assignment_status":"not_determined",
                      "single":[], "pairs":[], "best_single":None, "best_pair":None,
                      "catalog_sha256":None, "diagnostics":{"summary_cn":reason,"failures":[]},
                      "weight_fraction":{"status":"withheld","values":None,"reason":reason}}
        return {"observed":data[:, :2].tolist(), "fits":{}, "comparison":comparison,
                "experiment":experiment, "integration":None, "reduction":None}
    library = tutorial_library() if recipe["models"] == "srfe_tutorial" else None
    result = compare({"gr_text": text, "elements": recipe["elements"], "settings": settings}, library=library)
    if experiment and experiment["level"] == "explore":
        # Keep the numerical fits and residuals, withhold phase-level conclusions.
        result["status"] = "exploratory"
        result["assignment_status"]="not_determined"
        result["weight_fraction"]={"status":"withheld","values":None,"reason":"实验条件未独立核实"}
        result["decision"] = {"classification":"insufficient", "preferred_model_id":None}
        result["diagnostics"]["summary_cn"] = "仅供探索，不能据此判定物相或含量。"
    rows = result["single"] + result["pairs"]
    fits = {}
    chosens = {result["best_single"], result["best_pair"]}
    for row in rows:
        curves = row.pop("curves", None)
        if curves and row["id"] in chosens:
            fits[row["id"]] = curves["fit"]
    return {"observed": data[:, :2].tolist(), "fits": fits, "comparison": result, "reduction": reduction,
            "integration":integrated, "experiment":experiment}


if __name__ == "__main__":
    # The native PDFfit2 library writes to stdout.
    with os.fdopen(os.dup(1), "w", encoding="utf-8") as channel:
        os.dup2(2, 1)
        try:
            out = {"result": run(json.load(sys.stdin))}
        except InputError as exc:
            out = {"error": {"code": exc.code, "message": exc.message}}
        print(json.dumps(out, allow_nan=False), file=channel)
