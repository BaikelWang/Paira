"""Local-only HTTP workbench. Reach the server through SSH port forwarding."""

import argparse
from hashlib import sha256
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import subprocess
import signal
import sys
from tempfile import TemporaryDirectory
from threading import BoundedSemaphore
from urllib.parse import urlsplit

from .common import InputError
from . import __version__
from .examples import installed_examples, load_example


STATIC = Path(__file__).resolve().parent / "static"
ROOT = STATIC.parent.parent
PAGES = {
    "/sequence": ("sequence.html", "text/html; charset=utf-8"),
    "/static/sequence.js": ("sequence.js", "text/javascript; charset=utf-8"),
    "/static/sequence.css": ("sequence.css", "text/css; charset=utf-8"),
    "/": ("index.html", "text/html; charset=utf-8"),
    "/static/style.css": ("style.css", "text/css; charset=utf-8"),
    "/static/local.js": ("local.js", "text/javascript; charset=utf-8"),
    "/static/local.css": ("local.css", "text/css; charset=utf-8"),
    "/static/comparison.js": ("comparison.js", "text/javascript; charset=utf-8"),
    "/static/comparison.css": ("comparison.css", "text/css; charset=utf-8"),
    "/static/app.js": ("app.js", "text/javascript; charset=utf-8"),
    "/static/imaging.js": ("imaging.js", "text/javascript; charset=utf-8"),
    "/static/imaging.css": ("imaging.css", "text/css; charset=utf-8"),
    "/static/mixture.js": ("mixture.js", "text/javascript; charset=utf-8"),
    "/static/report.js": ("report.js", "text/javascript; charset=utf-8"),
    "/static/report.css": ("report.css", "text/css; charset=utf-8"),
    "/static/report-workbench.js": ("report-workbench.js", "text/javascript; charset=utf-8"),
}
ESRF_DEMO_FILE = "SRM660a_31p8keV_3500mm_p900kw_0001_0000_0270.edf"
ESRF_DEMO_SHA256 = "5ffacd4535cfb7acefe938a76b07c45bcede61fb33edd8002f96271ca2ed0910"
MAX_BODY = 4 * 1024 * 1024
SLOTS = BoundedSemaphore(2)


def _run_worker(args, *, input, capture_output, timeout, cwd, env):
    """Own the numerical subprocess group so fold workers cannot outlive timeouts."""
    if os.name != "posix" or args[-1] != "fit":
        return subprocess.run(args, input=input, capture_output=capture_output,
                              timeout=timeout, cwd=cwd, env=env)
    with subprocess.Popen(args, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, start_new_session=True, cwd=cwd, env=env) as proc:
        try:
            out, err = proc.communicate(input, timeout=timeout)
        except BaseException:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.communicate()
            raise
        return subprocess.CompletedProcess(args, proc.returncode, out, err)


class Handler(BaseHTTPRequestHandler):
    server_version = "PDF-APP/" + __version__

    def send_body(self, status, data, content_type):
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Content-Security-Policy", "default-src 'self'; img-src 'self' data:; script-src 'self'; style-src 'self'; object-src 'none'; frame-ancestors 'none'; base-uri 'none'")
        self.end_headers()
        try:
            self.wfile.write(data)
        except (BrokenPipeError, ConnectionResetError):
            pass

    def send_json(self, status, data):
        self.send_body(status, json.dumps(data, ensure_ascii=False, allow_nan=False).encode(), "application/json; charset=utf-8")

    def error(self, status, code, message):
        self.send_json(status, {"error": {"code": code, "message": message}})

    def do_GET(self):
        path = urlsplit(self.path).path
        if path.startswith("/api/sequence"):
            from .sequence import handle
            return handle(self, path, "GET")
        if path in PAGES:
            filename, content_type = PAGES[path]
            self.send_body(200, (STATIC / filename).read_bytes(), content_type)
        elif path == "/api/examples":
            self.send_json(200, {"optional": installed_examples()})
        elif path == "/api/health":
            self.send_json(200, {"status": "ok", "version": __version__, "theory":getattr(self,"theory",None)})
        elif path == "/api/examples/esrf-lab6.edf":
            self.send_esrf_demo()
        elif path.startswith("/api/examples/"):
            try:
                self.send_json(200, load_example(path.removeprefix("/api/examples/")))
            except InputError as exc:
                self.error(404 if exc.code == "unknown_example" else 503, exc.code, exc.message)
        else:
            self.error(404, "not_found", "该页面不存在。")

    def send_esrf_demo(self):
        try:
            data = (ROOT / "demo_inputs" / ESRF_DEMO_FILE).read_bytes()
        except OSError:
            return self.error(503, "example_unavailable", "ESRF 二维示例文件未就绪。")
        if sha256(data).hexdigest() != ESRF_DEMO_SHA256:
            return self.error(503, "example_hash", "ESRF 二维示例文件校验失败。")
        self.send_body(200, data, "application/octet-stream")

    def do_POST(self):
        path = urlsplit(self.path).path
        if path.startswith("/api/sequence"):
            from .sequence import handle
            return handle(self, path, "POST")
        if path in ("/api/preview", "/api/calibrate", "/api/integrate"):
            self.image_request(path.rsplit("/", 1)[1])
            return
        if path not in ("/api/fit", "/api/reduce", "/api/search", "/api/analyze", "/api/mixture", "/api/inspect", "/api/transform", "/api/peaks", "/api/compare"):
            self.error(404, "not_found", "该计算接口不存在。")
            return
        if self.headers.get_content_type() != "application/json":
            self.error(415, "content_type", "请按 JSON 提交计算。")
            return
        try:
            size = int(self.headers.get("Content-Length", "0"))
        except ValueError:
            size = 0
        if path == "/api/compare" and not 0 < size <= 24*1024*1024:
            self.error(413, "request_size", "多样品曲线请求合计不能超过 24 MiB。")
            return
        if path != "/api/compare" and not 0 < size <= MAX_BODY:
            self.error(413, "request_size", "请提交小于 4 MiB 的文本数据和参数。")
            return
        try:
            raw = self.rfile.read(size)
            request = json.loads(raw)
        except (UnicodeError, ValueError, RecursionError):
            self.error(400, "invalid_json", "无法读取该计算请求。")
            return
        if not isinstance(request, dict):
            self.error(400, "invalid_request", "计算请求应是一个 JSON 对象。")
            return
        if path == "/api/inspect":
            from .experiment import inspect_curve
            try:
                answer = inspect_curve(request.get("text"))
                if request.get('bandwidth') is True and answer.get('qmax') is None and not answer.get('errors'):
                    from .bandlimit import estimate
                    answer['bandwidth']=estimate(answer)
                if not answer["changes"]:answer.pop("text",None)
                return self.send_json(200, answer)
            except InputError as exc:
                return self.error(422,exc.code,exc.message)
        if not SLOTS.acquire(blocking=False):
            self.error(503, "busy", "工作台正在计算，请稍后重试。")
            return
        try:
            child = _run_worker(
                [sys.executable, "-m", "pdfapp.worker", path.rsplit("/", 1)[-1]],
                input=raw, capture_output=True,
                timeout={"/api/search":180, "/api/analyze":180, "/api/mixture":360,
                         "/api/fit":180 if request.get("automatic_fit") is True else 45}.get(path,45), cwd=ROOT,
                env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
            )
        except subprocess.TimeoutExpired:
            self.error(504, "calculation_timeout", "计算超时。可缩短拟合或变换区间后重试。")
            return
        finally:
            SLOTS.release()
        if child.returncode:
            self.log_error("worker exited %d", child.returncode)
            self.error(500, "engine_failed", "计算引擎异常，请核对结构和参数后重试。")
            return
        outcome = json.loads(child.stdout)
        if "error" in outcome:
            self.send_json(422, outcome)
            return
        result = outcome["result"]
        result["app_version"] = __version__
        result["input_hashes"] = {
            key: sha256(value.encode()).hexdigest()
            for key, value in request.items()
            if key.endswith("_text") and isinstance(value, str)
        }
        if path == "/api/fit":
            result["input_roles"] = {"pdf_text": "experimental_G(r)", "structure_text": "candidate_structure"}
            for role in ("substrate","amorphous"):
                if request.get(role+"_text"):result["input_roles"][role+"_text"]=role+"_reference"
            if request.get("tertiary_text"):result["input_roles"]["tertiary_text"]="candidate_C"
            if request.get("secondary_text"):
                result["input_roles"].update(structure_text="candidate_A",secondary_text="candidate_B")
            result["units"] = {"r": "Å", "G": "Å⁻²"}
        elif path in ("/api/reduce", "/api/analyze"):
            record = result.get("reduction", result)
            record["input_roles"] = {"sample_text": "sample_intensity", "background_text": "background_intensity"}
            record["units"] = {"input_axis": record["settings"]["axis_unit"], "Q": "Å⁻¹", "r": "Å", "G": "Å⁻²"}
            upstream = request.get("provenance")
            if isinstance(upstream, dict):
                record["submitted_2d_provenance"] = upstream
                ranked = result.get("search")
                if ranked:
                    ranked["lineage"]["submitted_2d_provenance"] = upstream
                if upstream.get("background_geometry_basis") == "exploratory":
                    note = ("本次归约的背景倍率为 0，二维本底未参与扣除。" if record["settings"]["background_scale"] == 0
                            else "二维本底的采集几何未经独立核实，本次归约与后续拟合属于探索性对照。")
                    record["warnings"].append(note)
                    if ranked:
                        ranked["workflow_warnings"].append(note)
        self.send_json(200, result)

    def image_request(self, operation):
        from .uploads import receive_images, MAX_MULTIPART
        if self.headers.get_content_type() != "multipart/form-data":
            self.error(415, "content_type", "请以表单上传探测器文件。")
            return
        try:
            size = int(self.headers.get("Content-Length", "0"))
        except ValueError:
            size = 0
        if not 0 < size <= MAX_MULTIPART:
            self.error(413, "request_size", "一次二维上传的总大小上限为 128 MiB。")
            return
        if not SLOTS.acquire(blocking=False):
            self.error(503, "busy", "工作台正在计算，请稍后重试。")
            return
        try:
            with TemporaryDirectory(prefix="pdfapp-image-") as work:
                request, files = receive_images(self.rfile, self.headers, size, Path(work))
                runtime = os.environ.get("PDFAPP_IMAGING_PYTHON", ROOT / ".runtime/m2-imaging-env/bin/python")
                child = subprocess.run([str(runtime), "-m", "pdfapp.worker", operation],
                    input=json.dumps(request).encode(), cwd=ROOT, capture_output=True, timeout=240,
                    env={**os.environ, "OPENBLAS_NUM_THREADS":"1", "OMP_NUM_THREADS":"1", "MPLBACKEND":"Agg"})
                if child.returncode:
                    self.log_error("image worker %s exited %d", operation, child.returncode)
                    self.error(500, "image_engine_failed", "二维计算未完成，请核对探测器布局和输入配置。")
                    return
                outcome = json.loads(child.stdout)
            if "error" in outcome:
                self.send_json(422, outcome)
                return
            result = outcome["result"]
            result.update(app_version=__version__, input_files=files)
            if operation == "integrate" and "background" in files:
                basis=request["config"].get("background_geometry_basis")
                if basis not in ("experiment_record","exploratory"):
                    basis="unrecorded"
                result["settings"]["background_geometry_basis"]=basis
                if basis != "experiment_record":
                    result["warnings"].append("此样品与本底的同几何身份尚未独立核实。所得曲线用于探索性对照。")
            self.send_json(200, result)
        except InputError as exc:
            self.error(422, exc.code, exc.message)
        except subprocess.TimeoutExpired:
            self.error(504, "calculation_timeout", "二维计算超时。可减少积分点数或选择单帧。")
        except FileNotFoundError:
            self.error(503, "imaging_runtime", "二维计算环境暂不可用。")
        finally:
            SLOTS.release()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--port", type=int, default=8789)
    args = parser.parse_args()
    if os.environ.get("PAIRA_THEORY_DIR"):
        from .theory import verify_on_start
        Handler.theory=verify_on_start()
    with ThreadingHTTPServer(("127.0.0.1", args.port), Handler) as server:
        from .sequence import start
        start()
        print(f"Paira listening at http://127.0.0.1:{server.server_port}", flush=True)
        server.serve_forever()


if __name__ == "__main__":
    main()
