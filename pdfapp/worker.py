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
        config = request.get("config", {} if operation in ("search", "mixture", "peaks", "compare") else None)
        if not isinstance(config, dict):
            raise InputError("invalid_settings", "请提供当前工作流的参数。")
        from .experiment import prepare, finish
        request.pop('_excluded',None)
        request.pop('_roles',None)
        request.pop('_swap',None)
        record = prepare(operation,request)
        if operation=='fit' and request.get('automatic_fit') is True:
            from .joint_fit import prepare as phase_plan
            phase_plan(request)
        config = request.get("config", config)
        recovered=None
        if operation == "fit":
            from .refinement import fit, fit_automatic

            pdf_text, structure_text = request.get("pdf_text"), request.get("structure_text")
            if request.get("automatic_fit") is True:
                def primary(t):
                    if request.get('secondary_text') or (isinstance(t,str) and len(t)<1000001 and 'data_' in t.lower()[:25000]):
                        from .refinement import read_structure
                        st=read_structure(t,config['rmax'],assume_missing_adp=True)[0]
                        if len(st)>176:
                            z=fit(pdf_text,t,dict(config,refine_scale=True,refine_adp=False,refine_lattice=False,refine_delta2=False,refine_qdamp=False),assume_missing_adp=True)
                            if z['summary']['scale']<=0:raise InputError("physical","晶体尺度非正。")
                            z['warnings'].append('大晶胞主图仅精修比例，联合结果采用受限网格。')
                            return z
                    return fit_automatic(pdf_text,t,config,estimate_qdamp=request.get("estimate_qdamp") is True)
                try:result=primary(structure_text)
                except InputError as err:
                    if err.code=='physical' and not request.get('secondary_text'):
                        try:
                            from .discovery import recover
                            recovered=recover(request,record)
                        except Exception:traceback.print_exc()
                        if not recovered:raise err
                        result,model,accepted=recovered
                        request=dict(request,structure_text=model)
                    else:
                        if not request.get('secondary_text') or err.code not in ('physical','fit_engine_error','fit_nonphysical'):raise
                        for idx,key in enumerate(['secondary_text','tertiary_text'],1):
                            if not request.get(key):raise err
                            try:result=primary(request[key])
                            except InputError as suberror:
                                if suberror.code in ('physical','fit_engine_error','fit_nonphysical'):continue
                                raise
                            request['structure_text'],request[key]=request[key],structure_text
                            request['_swap']=idx
                            result['reversed_primary']=True
                            result['warnings'].append('首选结构未能稳定精修，切换至候选 '+(request.get('_roles')or 'ABC')[idx]+'。')
                            break
                        else:raise err
            else:
                result = fit(pdf_text, structure_text, config)
        elif operation == "compare":
            from .comparison import compare
            result = compare(request)
        elif operation == "peaks":
            from .local_pdf import read_curve
            result = dict(local=read_curve(request))
        elif operation == "transform":
            from .direct import transform
            result=transform(request)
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
        finish(operation,request,result,record)
        if operation=="fit" and request.get("automatic_fit") is True:
            from .model_review import run
            try:
                run(request,result,record)
                if recovered:
                    review=result['model_review']
                    review.update(joint=accepted,status='mixture',title='更换主图结构，联合精修支持多相',
                        phase=dict(status='supported',tested=len(accepted['discovery']['trials']),title=result['recovery']['message']))
                    review.pop('multi',None)
                    result['warnings']=[v for v in result['warnings'] if not v.startswith(('联合','部分结构','单相解释'))]
                    if result['recovery']['message']+'。' not in result['warnings']:result['warnings'].insert(0,result['recovery']['message']+'。')
            except Exception as exc:
                traceback.print_exc()
                if recovered:raise InputError('physical','候选结构复核失败。')
                result["warnings"].append("结构适配未完成，仅保留已有精修结果。")
                result["review_error"]=type(exc).__name__
        if operation in ("reduce","analyze","transform","search","mixture","fit"):
            from .local_pdf import attach
            attach(operation,request,result,record)
        if operation=='fit':
            from .export_model import append_model
            append_model(request,result)
        print(json.dumps({"result": result}, ensure_ascii=True, allow_nan=False), file=channel)
    except InputError as exc:
        error={"code":exc.code,"message":exc.message}
        if operation=='fit' and exc.code=='physical' and request.get('automatic_fit') and not request.get('secondary_text'):
            try:
                from .components import boundary
                panel=boundary(request,record)
                if panel:
                    error.update(component_diagnostic=panel,message='输入结构的最优尺度非正，未生成精修结果。另列候选信号，请核对基底和结构。')
            except Exception:
                traceback.print_exc()
        print(json.dumps({"error":error},ensure_ascii=True,allow_nan=False),file=channel)
    except Exception:
        traceback.print_exc(file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    # PDFfit2 writes to native stdout. Reserve a separate descriptor for JSON.
    with os.fdopen(os.dup(sys.stdout.fileno()), "w", encoding="utf-8") as channel:
        os.dup2(sys.stderr.fileno(), sys.stdout.fileno())
        main(channel)
