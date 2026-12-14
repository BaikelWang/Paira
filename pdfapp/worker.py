"""Execute one numerical request in an isolated process."""

import json
import os
import sys
import traceback

from .common import InputError


def main(channel):
    request = json.load(sys.stdin)
    operation = sys.argv[1]
    try:
        config = request.get("config", {} if operation in ("search", "mixture") else None)
        if not isinstance(config, dict):
            raise InputError("invalid_settings", "请提供当前工作流的参数。")
        if operation == "fit":
            from .refinement import fit, fit_automatic

            pdf_text, structure_text = request.get("pdf_text"), request.get("structure_text")
            if request.get("automatic_fit") is True:
                result = fit_automatic(pdf_text, structure_text, config,
                                       estimate_qdamp=request.get("estimate_qdamp") is True)
            else:
                result = fit(pdf_text, structure_text, config)
        elif operation == "reduce":
            from .reduction import reduce

            result = reduce(request.get("sample_text"), request.get("background_text"), config)
        elif operation == "analyze":
            from .workflow import analyze

            result = analyze(request)
        elif operation == "search":
            from .workflow import find_candidates

            result = find_candidates(request)
        elif operation == "mixture":
            from .mixture import compare
            settings = request.get("settings", config)
            if not isinstance(settings, dict):
                raise InputError("invalid_settings", "单相与双相比较参数需要 JSON 对象。")
            settings = dict(settings)
            elements = settings.pop("elements", request.get("elements"))
            result = compare({"gr_text":request.get("gr_text"), "elements":elements, "settings":settings,
                              "provenance":request.get("provenance")})
        elif operation in ("preview", "calibrate", "integrate"):
            from . import imaging
            params = {"mask_path": request.get("mask")}
            if operation == "integrate":
                params["background_path"] = request.get("background")
            result = getattr(imaging, operation)(request["image"], config, **params)
        else:
            raise ValueError("unknown numerical operation")
        print(json.dumps({"result": result}, ensure_ascii=True, allow_nan=False), file=channel)
    except InputError as exc:
        print(json.dumps({"error": {"code": exc.code, "message": exc.message}}, ensure_ascii=True), file=channel)
    except Exception:
        traceback.print_exc(file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    # PDFfit2 writes to native stdout. Reserve a separate descriptor for JSON.
    with os.fdopen(os.dup(sys.stdout.fileno()), "w", encoding="utf-8") as channel:
        os.dup2(sys.stderr.fileno(), sys.stdout.fileno())
        main(channel)
