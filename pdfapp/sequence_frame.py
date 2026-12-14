"""Calculate one measured sequence frame independently of its neighbours."""
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

from .common import InputError
from .mixture import compare, _observation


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
    if recipe["input_kind"] in ("intensity","detector"):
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
        reduction = {"settings": used, "engine": reduced["engine"], "warnings": reduced["warnings"],
                     "background_sha256": digest(bg), "gr_sha256": digest(text),
                     "curves": reduced["curves"]}
    data, _, _, _ = _observation(text, settings)
    library = tutorial_library() if recipe["models"] == "srfe_tutorial" else None
    result = compare({"gr_text": text, "elements": recipe["elements"], "settings": settings}, library=library)
    rows = result["single"] + result["pairs"]
    fits = {}
    chosens = {result["best_single"], result["best_pair"]}
    for row in rows:
        curves = row.pop("curves", None)
        if curves and row["id"] in chosens:
            fits[row["id"]] = curves["fit"]
    return {"observed": data[:, :2].tolist(), "fits": fits, "comparison": result, "reduction": reduction,
            "integration":integrated}


if __name__ == "__main__":
    # The native PDFfit2 library writes to stdout.
    with os.fdopen(os.dup(1), "w", encoding="utf-8") as channel:
        os.dup2(2, 1)
        try:
            out = {"result": run(json.load(sys.stdin))}
        except InputError as exc:
            out = {"error": {"code": exc.code, "message": exc.message}}
        print(json.dumps(out, allow_nan=False), file=channel)
