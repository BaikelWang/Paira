"""Persistent single-worker queue for ex-situ sequence replay. One transaction per frame."""
from contextlib import closing, contextmanager
from hashlib import sha256
import io
import csv
import json
import math
import os
from pathlib import Path
import re
import secrets
import sqlite3
import subprocess
import sys
from threading import Event, Thread
import time
import zipfile
import zlib

from . import __version__
from .common import InputError

ROOT = Path(__file__).resolve().parent.parent
HOME = Path(os.environ.get("PDFAPP_SEQUENCE_HOME", ROOT / ".runtime/sequence"))
DATA = ROOT / "example_cache/m3-sequence"
WAKE = Event()
AXES = {"temperature_K": "K", "time_s": "s", "exposure_s": "s（曝光）", "potential_V": "V", "scan": "scan"}
MAX_REQUEST = 32 * 1024 * 1024
DEFAULT_SETTINGS = {"rmin": 2, "rmax": 15}


def encode(value):
    return json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()


def pack(value):
    return zlib.compress(encode(value), 1)


def unpack(blob):
    return json.loads(zlib.decompress(blob))


@contextmanager
def db():
    with closing(sqlite3.connect(HOME / "jobs.sqlite", timeout=30)) as conn:
        conn.row_factory = sqlite3.Row
        with conn:
            yield conn


def check(ok, message):
    if not ok:
        raise InputError("sequence_input", message)


def finite(x):
    return type(x) in (int, float) and math.isfinite(x)


GR_FIELDS = ("qmax", "window", "soper_lorch_width", "qdamp", "qbroad")


def gr_record(text, settings, label, *, has_elements=True):
    """Re-read the original text, never trust a saved or client-supplied assessment."""
    from .experiment import inspect_curve
    prefix = f"帧 {label}："
    try:
        info = inspect_curve(text)
    except InputError as exc:
        raise InputError(exc.code, prefix + exc.message) from exc
    check(not info["errors"] and info["level"] != "blocked",
          prefix + ("；".join(info["errors"]) or "实验条件不适用。"))
    check(info["quantity"] in (None, "G") and settings.get("pdf_convention", "gr") == "gr",
          prefix + "序列热图仅接受 G(r)，不能混入 g(r) 或 d(r)。")
    check(info["probe"] in (None, "xray") and all(settings.get(k) in (None, "xray", "x-ray")
          for k in ("probe","radiation","mode")),
          prefix + "只支持 X 射线序列。")
    check(settings.get("quantity") in (None,"G","G(r)"), prefix + "序列输入需为约化 G(r)。")
    actual = {}
    for name in GR_FIELDS:
        source, given = info.get(name), settings.get(name)
        if name == "window":
            check(given in (None, "none", "lorch", "soper-lorch"), prefix + "未知窗函数。")
        else:
            ceiling = {"qmax":60, "qdamp":.4, "qbroad":.4, "soper_lorch_width":.8}[name]
            floor = .005 if name == "soper_lorch_width" else 0
            for value in (given, source):
                check(value is None or finite(value) and floor <= value <= ceiling,
                      prefix + f"{name} 需在 {floor}–{ceiling} 范围内。")
        check(source is None or given is None or source == given or
              name != "window" and math.isclose(source, given, rel_tol=1e-10),
              prefix + f"{name} 的表头值 {source} 与项目值 {given} 冲突。")
        actual[name] = source if source is not None else given
    width = actual["soper_lorch_width"]
    check(width is None or actual["window"] == "soper-lorch", prefix + "窗宽只能与 Soper–Lorch 窗一起使用。")
    warnings = list(info["warnings"])
    skip = None
    if actual["qmax"] is None:
        skip = "缺少 Qmax，仅保留实测曲线，未运行模型比较。"
    elif actual["qmax"] == 0:
        skip = "Qmax=0 表示关闭附加截断，仅保留实测曲线，未运行模型比较。"
    elif actual["window"] == "soper-lorch" and width is None:
        skip = "缺少 Soper–Lorch 窗宽，仅保留实测曲线，未运行模型比较。"
    elif not has_elements:
        skip = "缺少元素清单，仅保留实测曲线，未运行模型比较。"
    if skip:
        warnings.append(skip)
    elif actual["window"] is None:
        warnings.append("未记录窗函数，暂按无附加窗作探索性对照。")
    level = "explore" if skip or info["level"] != "ready" or None in (
        info["probe"], info["quantity"], actual["window"]) else "ready"
    if level == "explore":
        warnings.append("仅供探索，不能据此判定物相或含量。")
    record = {k:v for k,v in info.items() if k != "text"}
    record.update(actual, level=level, warnings=list(dict.fromkeys(warnings)), skip_fit=skip,
                  header={k:info.get(k) for k in GR_FIELDS})
    return info["text"], record


def check_group(shared, record, label):
    for name in GR_FIELDS:
        value = record[name]
        if value is not None:
            known = shared.setdefault(name, value)
            check(value == known or name != "window" and math.isclose(value, known, rel_tol=1e-10),
                  f"帧 {label}：{name} 为 {value}，与其他帧的 {known} 冲突，请按实验条件分组。")


def preview_gr(req):
    """Preview the normalized grid without storing the input or starting a fit."""
    from .mixture import _observation
    frames = req.get("frames") if isinstance(req, dict) else None
    check(isinstance(frames, list) and 1 <= len(frames) <= 128, "需提供 1–128 帧。")
    settings = req.get("settings", {})
    check(isinstance(settings, dict), "请核对序列设置。")
    shared, records = {}, []
    for row in frames:
        check(isinstance(row, dict) and isinstance(row.get("text"), str) and
              len(row["text"].encode()) <= 4*1024*1024, "请提供每帧不超过 4 MiB 的曲线文本。")
        label = row.get("id", len(records)+1)
        text, record = gr_record(row["text"], settings, label)
        check_group(shared, record, label)
        try:
            data, step, _, _ = _observation(text, settings)
        except InputError as exc:
            raise InputError(exc.code, f"帧 {label}：{exc.message}") from exc
        records.append({**record, "lower":float(data[0,0]), "upper":float(data[-1,0]), "step":step})
    return {"records":records}


def validate(req):
    check(isinstance(req, dict), "请输入序列项目。")
    if "version" in req:
        check(req["version"] == 1, "序列项目版本无法识别。")
    frames = req.get("frames")
    check(isinstance(frames, list) and 1 <= len(frames) <= 128, "每组需含 1–128 条帧记录。")
    recipe = {k: req.get(k, default) for k, default in
              [("axis", "temperature_K"), ("input_kind", "gr"), ("elements", ""), ("models", "catalog"),
               ("settings", DEFAULT_SETTINGS), ("nominal_step", None), ("reductions", {}), ("backgrounds", {}),
               ("image_inputs",{}),("integrations",{})]}
    check(recipe["axis"] in AXES and recipe["input_kind"] in ("gr", "intensity","detector"), "请核对输入类型与条件单位。")
    check(isinstance(recipe["elements"], str) and len(recipe["elements"]) < 180, "请输入元素清单。")
    recipe["elements"] = recipe["elements"].strip()
    check(recipe["elements"] or recipe["input_kind"] == "gr" and recipe["models"] == "catalog", "请输入元素清单。")
    from .search import parse_elements
    elements = set(parse_elements(recipe["elements"])) if recipe["elements"] else set()
    check(recipe["models"] in ("srfe_tutorial", "catalog"), "未知模型库。")
    if recipe["models"] == "srfe_tutorial":
        check(elements == {"Sr", "Fe", "As"}, "锶铁砷双模型对照仅适用于 Sr、Fe、As。")
    check(isinstance(recipe["settings"], dict) and recipe["settings"].get("pdf_convention", "gr") == "gr",
          "整组热图要求使用同一定义的 G(r)。")
    for key in ("reductions", "backgrounds","image_inputs","integrations"):
        check(isinstance(recipe[key], dict), "归约配方和本底字典格式不正确。")
    step = recipe["nominal_step"]
    check(step is None or finite(step) and step > 0, "预期采集步长须为正数。")
    ids, orders = set(), set()
    shared = {}
    records = []
    for f in frames:
        check(isinstance(f, dict), "无法读取帧记录。")
        key, order = f.get("id"), f.get("order")
        check(isinstance(key, str) and 0 < len(key) <= 120 and key not in ids, "帧标识须唯一且非空。")
        check(type(order) is int and 0 <= order < 100000000 and order not in orders, "采集序号须为唯一非负整数。")
        ids.add(key)
        orders.add(order)
        check(finite(f.get("axis_value")), "每一帧都需提供数值温度、时间、电位或扫描号。")
        frame = {k: f.get(k) for k in ("id", "order", "axis_value", "file", "time_start", "time_end",
                                             "geometry", "background", "reduction_id","mask","frame_index","hdf5_dataset",
                                             "background_frame_index","background_hdf5_dataset")}
        for k in ("file", "time_start", "time_end", "geometry", "background", "reduction_id","mask","hdf5_dataset","background_hdf5_dataset"):
            check(frame[k] is None or isinstance(frame[k], str) and len(frame[k]) <= 512, "帧元数据格式无效。")
        content = f.get("text")
        check(content is None or isinstance(content, str) and len(content.encode()) <= 4*1024*1024,
              "每份文本曲线应在 4 MiB 以内。")
        frame["sha256"] = sha256(content.encode()).hexdigest() if content is not None else None
        if recipe["input_kind"] == "gr" and content is not None:
            _, record = gr_record(content, recipe["settings"], key, has_elements=bool(elements))
            check_group(shared, record, key)
            frame["experiment"] = record
        if recipe["input_kind"]=="detector":
            from .sequence_images import asset
            check(content is None,"二维帧从二进制文件读取。")
            images=recipe["image_inputs"]
            content=images.get(frame["file"])
            if content is not None:
                frame["sha256"]=asset(content).name.split(".")[0]
                asset(images.get(frame["background"]))
                if frame["mask"]:
                    asset(images.get(frame["mask"]))
                integ=recipe["integrations"].get(frame["geometry"])
                check(isinstance(integ,dict) and integ.get("background_geometry_basis") in ("experiment_record","exploratory"),
                      "请选择积分几何，并在配方中明确样品与本底是否有同几何实验记录。")
                check(isinstance(integ.get("geometry"),dict) or isinstance(integ.get("poni_text"),str),"积分配方缺少标定后的几何 JSON 或 PONI。")
                check(integ.get("unit","q_inv_a")=="q_inv_a" and integ.get("background_scale",1)==1,
                      "系列积分输出样品与本底两条 Q 曲线，实际扣除倍率请填在归约配方里。")
            for k in ("frame_index","background_frame_index"):
                check(frame[k] is None or type(frame[k]) is int and frame[k]>=0,"帧索引须为非负整数。")
        check(not f.get("sha256") or f["sha256"] == frame["sha256"], "输入哈希与帧表记录不符。")
        if recipe["input_kind"] in ("intensity","detector") and content is not None:
            cfg=recipe["reductions"].get(frame["reduction_id"])
            check(isinstance(cfg,dict),"缺少对应归约配方。")
            if recipe["input_kind"]=="intensity":
                check(isinstance(recipe["backgrounds"].get(frame["background"]), str),"强度帧缺少对应本底。")
            else:
                check(cfg.get("axis")=="q" and cfg.get("axis_unit")=="1/angstrom","二维积分后的横轴为 Q / Å⁻¹。")
            formula = recipe["reductions"][frame["reduction_id"]].get("composition", "")
            check(isinstance(formula,str) and set(re.findall(r"[A-Z][a-z]?", formula)) == elements,
                  "归约配方的元素须与序列检索元素相符。")
        records.append((frame, content))
    return recipe, sorted(records, key=lambda rec: rec[0]["order"])


def create(req):
    recipe, records = validate(req)
    key = secrets.token_hex(16)
    with db() as conn:
        conn.execute("INSERT INTO jobs VALUES(?,?,?,?,?)", (key, time.time(), "queued", __version__, pack(recipe)))
        for meta, text in records:
            conn.execute("INSERT INTO frames(job,ord,meta,source,status,attempts) VALUES(?,?,?,?,?,0)",
                         (key, meta["order"], pack(meta), pack(text) if text is not None else None,
                          "queued" if text is not None else "missing"))
    WAKE.set()
    return {"id": key}


def getjob(conn, key):
    row = conn.execute("SELECT * FROM jobs WHERE id=?", (key,)).fetchone()
    if row is None:
        raise InputError("unknown_sequence", "服务器上没有这个序列任务。")
    return row


def state(key):
    with db() as conn:
        job = getjob(conn, key)
        recipe = unpack(job["recipe"])
        rows = conn.execute("SELECT meta,status,attempts,summary FROM frames WHERE job=? ORDER BY ord", (key,))
        frames = [{**unpack(r["meta"]), "status": r["status"], "attempts": r["attempts"],
                   **(unpack(r["summary"]) if r["summary"] else {})} for r in rows]
    return {"id": key, "version": job["version"], "status": job["status"], "frames": frames,
            "recipe": {k:v for k,v in recipe.items() if k != "backgrounds"},
            "unit": AXES[recipe["axis"]], **timeline(frames, recipe)}


def timeline(frames, recipe):
    gaps, changes, switches, ranks = [], [], [], []
    for a,b in zip(frames, frames[1:]):
        interval = {"left": a["order"], "right": b["order"], "from": a["axis_value"], "to": b["axis_value"]}
        diff = abs(interval["to"]-interval["from"])
        reasons = []
        if b["order"] != a["order"] + 1:
            reasons.append("采集序号间断")
        if recipe["nominal_step"] and diff > recipe["nominal_step"] * 1.5:
            reasons.append("超过预期步长")
        if any(f["status"] in ("missing", "failed", "cancelled") for f in (a,b)):
            reasons.append("缺少有效帧")
        if reasons:
            gaps.append({**interval, "reason": "、".join(reasons)})
        different = [k for k in ("geometry","background","reduction_id","mask","background_frame_index","background_hdf5_dataset") if a.get(k) != b.get(k)]
        if different:
            switches.append({**interval,"fields": different})
        if reasons or different or not all(f["status"] == "done" and not f.get("exploratory_geometry") for f in (a,b)) or a.get("catalog_sha256") != b.get("catalog_sha256"):
            continue
        if a.get("restricted_periodicity") or b.get("restricted_periodicity"):
            continue
        if a.get("best_single") and b.get("best_single") and a["best_single"] != b["best_single"]:
            ranks.append({**interval,"previous":a["best_single"],"current":b["best_single"]})
        if not all(f.get("pair_eligible") for f in (a,b)):
            continue
        old, new = a.get("supported_pair"), b.get("supported_pair")
        if old != new:
            changes.append({**interval, "previous": old, "current": new, "meaning":"限定候选库内的双相支持状态改变"})
    measured={}
    if any("curve_signature" in f for f in frames):
        from .evidence_rules import shape_changes
        forbidden={(g["left"],g["right"]) for g in gaps+switches}
        measured["observed_change_intervals"]=shape_changes(frames,recipe,forbidden)
    return {**measured,"gaps":gaps, "context_changes":switches, "candidate_intervals":changes, "rank_switches":ranks, "mass_fraction":None}


def control(key, action):
    with db() as conn:
        conn.execute("BEGIN IMMEDIATE")
        job = getjob(conn,key)
        if action == "cancel":
            if job["status"] in ("queued","running"):
                conn.execute("UPDATE jobs SET status='cancelled' WHERE id=?", (key,))
                conn.execute("UPDATE frames SET status='cancelled' WHERE job=? AND status='queued'",(key,))
        else:
            check(job["version"] == __version__, "运行版本已更新，请重新提交为新任务。")
            check(job["status"] in ("finished","cancelled","interrupted") and not conn.execute(
                "SELECT 1 FROM frames WHERE job=? AND status='running'",(key,)).fetchone(), "请等待当前帧保存后再恢复。")
            n = conn.execute("UPDATE frames SET status='queued',summary=NULL WHERE job=? AND status IN ('cancelled','failed','queued')",(key,)).rowcount
            if n:
                conn.execute("UPDATE jobs SET status='queued' WHERE id=?", (key,))
    WAKE.set()
    return state(key)


def frame_result(key, order):
    with db() as conn:
        r = conn.execute("SELECT result FROM frames WHERE job=? AND ord=? AND status='done'",(key,order)).fetchone()
    if not r or not r["result"]:
        raise InputError("frame_unavailable","该帧还没有可读取的结果。")
    return unpack(r["result"])


def run_one():
    with db() as conn:
        conn.execute("BEGIN IMMEDIATE")
        job = conn.execute("SELECT * FROM jobs WHERE status IN ('queued','running') AND version=? ORDER BY created LIMIT 1",(__version__,)).fetchone()
        if job is None:
            return False
        key = job["id"]
        row = conn.execute("SELECT * FROM frames WHERE job=? AND status='queued' ORDER BY ord LIMIT 1",(key,)).fetchone()
        if not row:
            # Single runner. A leftover running flag indicates an interrupted
            # write. Keep the frame retryable instead of publishing completion.
            orphan = conn.execute("UPDATE frames SET status='failed',summary=? WHERE job=? AND status='running'",
                                  (pack({"error":{"code":"frame_interrupted","message":"逐帧保存未完成，请重试。"}}),key)).rowcount
            conn.execute("UPDATE jobs SET status=? WHERE id=?", ("interrupted" if orphan else "finished",key))
            return True
        conn.execute("UPDATE jobs SET status='running' WHERE id=?", (key,))
        conn.execute("UPDATE frames SET status='running', attempts=attempts+1 WHERE job=? AND ord=?", (key,row["ord"]))
    try:
        recipe = unpack(job["recipe"])
        meta = unpack(row["meta"])
        text = unpack(row["source"])
        if recipe["input_kind"] != "detector" and sha256(text.encode()).hexdigest() != meta["sha256"]:
            raise InputError("hash_mismatch","帧原始内容与提交哈希不符。")
        child = subprocess.run([sys.executable,"-m","pdfapp.sequence_frame"], input=encode({"recipe":recipe,"frame":{**meta,"text":text}}),
                               capture_output=True, timeout=360, cwd=ROOT)
        if child.returncode:
            print("sequence worker:",child.stderr.decode(errors="replace")[-1200:],file=sys.stderr,flush=True)
            raise InputError("frame_engine","单帧引擎未完成，服务器日志保留诊断。")
        response = json.loads(child.stdout)
        if "error" in response:
            raise InputError(**response["error"])
        result = response["result"]
        comparison = result["comparison"]
        singles = comparison["single"]
        pairs = comparison["pairs"]
        from .evidence_rules import curve_signature
        observed = result["observed"]
        verified=(result.get("experiment") or {}).get("level")=="ready"
        summary = {"curve_signature":curve_signature(observed),
                   "long_curve_signature":curve_signature(observed, lower=10., upper=20., check_noise=True),
                   "best_single":comparison["best_single"], "rw_single":singles[0]["rw"] if singles else None,
                   "exploratory_geometry":bool(result.get("integration") and result["integration"]["settings"]["background_geometry_basis"]=="exploratory"),
                   "best_pair":comparison["best_pair"], "rw_pair":pairs[0]["rw"] if pairs else None,
                   "pair_eligible":bool(pairs) and not comparison["diagnostics"]["failures"]
                                   and verified,
                   "restricted_periodicity":(comparison.get("adequacy") or {}).get("restrict_crystalline_claim"),
                   "model_status":comparison["status"], "catalog_sha256":comparison["catalog_sha256"],
                   "supported_pair": comparison["best_pair"] if verified and comparison["status"]=="candidate_pair_supported" else None,
                   "mass_fraction":None}
        if result.get("experiment"):
            summary["experiment"] = result["experiment"]
        status, blob = "done", pack(result)
        packed_summary=pack(summary)
    except (InputError, subprocess.TimeoutExpired, ValueError, OSError, KeyError) as exc:
        summary = {"error": {"code": getattr(exc,"code","frame_execution"),"message":getattr(exc,"message",str(exc))[:400]}}
        status, blob, packed_summary = "failed", None, pack(summary)
    except Exception:
        import traceback
        traceback.print_exc()
        status, blob = "failed", None
        packed_summary=pack({"error":{"code":"frame_exception","message":"帧处理异常，已保留诊断，请核查后重试。"}})
    with db() as conn:
        conn.execute("UPDATE frames SET status=?,summary=?,result=? WHERE job=? AND ord=?",
                     (status, packed_summary, blob, key, row["ord"]))
    return True


def loop():
    while True:
        try:
            if run_one():
                continue
        except Exception:
            import traceback
            traceback.print_exc()
        WAKE.wait(1)
        WAKE.clear()


def start():
    HOME.mkdir(mode=0o700,parents=True,exist_ok=True)
    with db() as conn:
        conn.execute("PRAGMA journal_mode=WAL")
        conn.execute("CREATE TABLE IF NOT EXISTS jobs(id TEXT PRIMARY KEY,created REAL,status TEXT,version TEXT,recipe BLOB)")
        conn.execute("CREATE TABLE IF NOT EXISTS frames(job TEXT,ord INTEGER,meta BLOB,source BLOB,status TEXT,attempts INTEGER,summary BLOB,result BLOB,PRIMARY KEY(job,ord))")
        conn.execute("UPDATE jobs SET status='interrupted' WHERE version<>? AND status IN ('running','queued')",(__version__,))
        conn.execute("UPDATE frames SET status='queued' WHERE status='running' AND job IN (SELECT id FROM jobs WHERE status IN ('queued','running','interrupted'))")
        conn.execute("UPDATE frames SET status='cancelled' WHERE status='running' AND job IN (SELECT id FROM jobs WHERE status='cancelled')")
    Thread(target=loop, name="sequence-runner",daemon=True).start()


def heatmap(key):
    import numpy as np
    with db() as conn:
        getjob(conn,key)
        rows = conn.execute("SELECT ord,result FROM frames WHERE job=? AND status='done' ORDER BY ord",(key,))
        arrays = [(r["ord"], np.asarray(unpack(r["result"])["observed"])) for r in rows]
    if not arrays:
        return {"r":[], "rows":{}, "limit":0}
    lower = max(a[0,0] for _,a in arrays)
    upper = min(a[-1,0] for _,a in arrays)
    if lower >= upper:
        return {"r":[], "rows":{}, "limit":0, "reason":"各帧没有共同的有效 r 区间。"}
    # Display sampling only. Fit and export retain the original experimental grid.
    delta = max(float(np.median(np.diff(a[:,0]))) for _,a in arrays)
    r = np.linspace(lower,upper,min(1000,max(2,int((upper-lower)/delta)+1)))
    values = {str(i):np.interp(r,a[:,0],a[:,1]).tolist() for i,a in arrays}
    return {"r":r.tolist(),"rows":values,"limit":max(max(map(abs,v)) for v in values.values()),
            "units":"Å⁻²","common_r_A":[float(lower),float(upper)],"interpolation":"display only; linear"}


def example():
    manifest = json.loads((DATA / "manifest.json").read_bytes())
    out = []
    for row in manifest:
        text = (DATA / row["file"]).read_bytes().decode()
        def header(name):
            m = re.search(r"(?m)^"+name+r"\s*=\s*(.*)$",text)
            return m.group(1).strip() if m else None
        input_name = header("inputfile") or ""
        stamp = re.search(r"(\d{8})-(\d{6})",input_name)
        # Preserve source timestamp string; no timezone or exposure interval was supplied.
        out.append({**row,"text":text, "background":header("backgroundfile"),
                    "time_start": stamp.group(0) if stamp else None, "geometry":None})
    return {"version":1,"axis":"temperature_K","nominal_step":6,"elements":"Sr,Fe,As","models":"srfe_tutorial",
            "input_kind":"gr","settings":{"rmin":1.5,"rmax":20,"qmax":25,"qdamp":0.0349,"qbroad":0.0176,"delta2":1.6}, "frames":out}


def archive(key):
    buf = io.BytesIO()
    with db() as conn, zipfile.ZipFile(buf,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=3) as z:
        conn.execute("BEGIN")
        job = getjob(conn,key)
        counts = conn.execute("SELECT count(*) FROM frames WHERE job=? AND status IN ('queued','running')",(key,)).fetchone()[0]
        check(not counts and job["status"] in ("finished","cancelled"),"请等各帧保存结果后导出。")
        recipe = unpack(job["recipe"])
        rows = []
        observations = []
        csvfile = io.StringIO(newline="")
        writer = csv.writer(csvfile)
        writer.writerow(["order","frame_id","axis_value","axis_unit","status","sha256","best_single","Rw_single",
                         "best_pair","Rw_pair","model_status","mass_fraction_wt_pct","error_code",
                         "experiment_level","Qmax_A^-1","window","soper_lorch_width_A","unit_changes","limitations","error_message"])
        for row in conn.execute("SELECT * FROM frames WHERE job=? ORDER BY ord",(key,)):
            meta = unpack(row["meta"])
            source = unpack(row["source"]) if row["source"] else None
            observations.append({**meta,"text":None if recipe["input_kind"]=="detector" else source})
            frame = {**meta,"status":row["status"], "attempts":row["attempts"],
                     **(unpack(row["summary"]) if row["summary"] else {})}
            rows.append(frame)
            info = frame.get("experiment", {})
            writer.writerow([meta["order"],meta["id"],meta["axis_value"],AXES[recipe["axis"]],frame["status"],meta["sha256"],
                             frame.get("best_single"),frame.get("rw_single"),frame.get("best_pair"),frame.get("rw_pair"),
                             frame.get("model_status"),None,frame.get("error",{}).get("code"),
                             info.get("level"),info.get("qmax"),info.get("window"),info.get("soper_lorch_width"),
                             " ".join(info.get("changes", [])), " ".join(info.get("warnings", [])),
                             frame.get("error",{}).get("message")])
            if row["result"]:
                z.writestr(f"frames/{meta['order']}.json", zlib.decompress(row["result"]))
        z.writestr("frames.csv",csvfile.getvalue().encode("utf-8-sig"))
        z.writestr("report.json",encode({"id":key,"app_version":job["version"],"status":job["status"],"frames":rows,
                                        "axis": recipe["axis"],**timeline(rows,recipe)}))
        z.writestr("project.json",encode({"version":1,**recipe,"frames":observations}))
    return buf.getvalue()


def handle(handler, path, method):
    try:
        if path.startswith("/api/sequence/assets/") and method=="POST":
            from .sequence_images import store_blob
            check(handler.headers.get_content_type()=="application/octet-stream","请上传二进制探测器文件。")
            size=int(handler.headers.get("Content-Length","0"))
            return handler.send_json(201,store_blob(handler.rfile,size,path.rsplit("/",1)[-1]))
        if path == "/api/sequence/example" and method == "GET":
            return handler.send_json(200,example())
        if path in ("/api/sequence", "/api/sequence/inspect") and method == "POST":
            try:
                n = int(handler.headers.get("Content-Length","0"))
            except ValueError:
                n = 0
            check(handler.headers.get_content_type()=="application/json" and 0 < n <= MAX_REQUEST,"请上传不超过 32 MiB 的序列 JSON。")
            try:
                req = json.loads(handler.rfile.read(n),parse_constant=lambda v: (_ for _ in ()).throw(ValueError(v)))
            except (UnicodeError,ValueError,RecursionError) as exc:
                raise InputError("invalid_json","序列 JSON 无法解析。") from exc
            if path == "/api/sequence/inspect":
                return handler.send_json(200,preview_gr(req))
            return handler.send_json(201,create(req))
        m = re.fullmatch(r"/api/sequence/([0-9a-f]{32})(?:/(heatmap|zip|cancel|resume|frames/\d{1,8}))?",path)
        if not m:
            return handler.error(404,"not_found","未知序列接口。")
        key, op = m.groups()
        if method == "POST" and op in ("cancel","resume"):
            return handler.send_json(200,control(key,op))
        if method == "GET":
            if op is None:
                return handler.send_json(200,state(key))
            if op == "heatmap":
                return handler.send_json(200,heatmap(key))
            if op == "zip":
                return handler.send_body(200,archive(key),"application/zip")
            if op and op.startswith("frames/"):
                return handler.send_json(200,frame_result(key,int(op.split("/")[1])))
        return handler.error(405,"method","请求方法不支持。")
    except InputError as exc:
        return handler.error(404 if exc.code=="unknown_sequence" else 422,exc.code,exc.message)
    except (OSError,KeyError,TypeError,ValueError) as exc:
        handler.log_error("sequence: %s", exc)
        return handler.error(422,"sequence_data","序列数据或结构资料暂无法读取，请检查输入。")
