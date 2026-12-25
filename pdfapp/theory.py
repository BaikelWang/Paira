"""Single-profile X-ray PDF retrieval. A rank is never a phase assignment by itself."""
from hashlib import sha256
import json
import multiprocessing
import os
from pathlib import Path
import re
import sqlite3
import signal
import time
from .challengers import ratio,decide_group
from .competition import shortlist, contrasts
from .projected import solve
import zlib
import numpy as np

from .common import InputError
from .refinement import fit, read_observation
from .automatic import select_model
from .search import parse_elements, _config_for_data, _check_physical, _preview
from .adequacy import assess
from .evidence_rules import observation_evidence, combine

MANIFEST = "737ab3fcc9deca1ea83101170ab5abe5ab85c9d3e51429ef4ff03dca5b36d360"
# Engineering guardrails fixed before holdout. Never map these values to probabilities.
RULE = dict(version="p5-x25-v1", shortlist=6, ordinary_budget=8, max_candidates=10,
            stable_wins=6, stable_min_gap=.020, stable_removed_gap=.010, neighbor_floor=.50, challenger_floor=.22, drop_one_reversal=.005, stable_floor=.008, proxy_drop=.32, probe_U=[.008,.020,.035,.050],
            proxy_min_gain=.025, inspect_gap=.065, band_win=.005, max_reverse=.015, test_win=.025,
            repeat_min_gap=.015, width_guard=.05, min_pearson=.70, max_common_rw=.47,
            max_rw=.36, max_tail_rw=.48, min_tail_correlation=.78,
            min_gap=.035, min_tail_ratio=.24, max_axis_change=.045,
            min_qmax=12., min_last_r=19.97, max_first_r=1.51, min_fit_end=17.9,
            max_fit_start=2.1, max_step=.1, min_single_pearson=.84, comparison_floor=.50, max_drop=.24, timeout_s=14, extra_timeout_s=42)


def _check(test):
    if not test:
        raise ValueError("theory snapshot mismatch")


def _stamp(base,meta):
    fields=[]
    for name in sorted(meta["files"]):
        st=(base/name).stat()
        fields.append((name,st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns,st.st_ctime_ns))
    return sha256(repr((MANIFEST,str(base),fields)).encode()).hexdigest()


def configured():
    return bool(os.environ.get("PAIRA_THEORY_DIR"))


class Snapshot:
    """Read immutable files, never import code from the data directory."""
    def __init__(self):
        base = Path(os.environ["PAIRA_THEORY_DIR"]).resolve()
        raw = (base / "manifest.json").read_bytes()
        _check(sha256(raw).hexdigest() == MANIFEST)
        self.meta = json.loads(raw)
        self.root=base
        n = self.meta["active_count"]
        previous=_stamp(base,self.meta)
        for name, spec in self.meta["files"].items():
            f = base / name
            _check(f.is_file() and f.stat().st_size == spec["bytes"])
            if previous==os.environ.get("PAIRA_VALIDATED_SNAPSHOT"):
                continue
            digest = sha256()
            with f.open("rb") as stream:
                for block in iter(lambda: stream.read(2**20), b""):
                    digest.update(block)
            _check(digest.hexdigest() == spec["sha256"])
        _check(previous==_stamp(base,self.meta))
        self.stamp=previous
        self.r = np.load(base / "r_A.npy", mmap_mode="r", allow_pickle=False)[74:999]
        self.v = np.load(base / "pearson.npy", mmap_mode="r", allow_pickle=False)
        _check(self.v.shape == (n,925) and self.r.shape == (925,))
        self.db = sqlite3.connect((base / "references.sqlite").as_uri()+"?mode=ro&immutable=1", uri=True)
        self.db.row_factory = sqlite3.Row

    def screen(self, data, elements, broaden=True):
        use = (self.r >= data[0,0]-1e-7) & (self.r <= data[-1,0]+1e-7)
        if use.sum() < 100:
            raise InputError("short_search","与理论谱的公共区间不足 2 Å，请补充实测 G(r)。")
        r = self.r[use]
        y = np.interp(r,data[:,0],data[:,1])
        y -= y.mean()
        if y.std() <= 1e-7:
            raise InputError("flat_signal","公共区间没有有效峰形，请检查实验 G(r)。")
        y /= np.linalg.norm(y)
        query = "select row_id,family,formula,sg from entries"
        where = (" where elements=?", ["-".join(elements)]) if elements else ("",[])
        rows = self.db.execute(query+where[0]+" order by row_id",where[1]).fetchall()
        ids = np.array([row[0] for row in rows],dtype=int)
        if use.all():
            scores = (self.v[ids] if elements else self.v) @ y
        else:
            scores = np.empty(len(ids))
            for offset in range(0,len(ids),512):
                z = self.v[ids[offset:offset+512]][:,use]
                z -= z.mean(axis=1,keepdims=True)
                scores[offset:offset+len(z)] = z @ y / np.maximum(np.linalg.norm(z,axis=1),1e-12)
        _check(len(scores)==len(rows) and np.isfinite(scores).all())
        chosen=shortlist(self.db,self.root,r,y,ids,rows,scores,elements if broaden else (),RULE)
        return chosen, len(rows), len({x[1] for x in rows}), [float(r[0]),float(r[-1])]

    def model(self, row_id, score, pos, probe=None, gain=0., challenger=None):
        a = self.db.execute("""select e.*,s.hm,s.url,s.revision,s.raw_sha256,s.license,s.audit_json,s.atom_count,
            f.stru_zlib,f.cif_zlib from entries e join sources s using(cod_id)
            join files f using(cod_id) where row_id=? and s.state='active'""",(row_id,)).fetchone()
        _check(a is not None)
        blob = zlib.decompress(a["stru_zlib"])
        _check(sha256(blob).hexdigest()==a["model_sha256"] and
               sha256(zlib.decompress(a["cif_zlib"])).hexdigest()==a["raw_sha256"])
        assumed = json.loads(a["audit_json"])["assumed_U_count"]
        text=blob.decode("utf8")
        item = dict(stoichiometry=ratio(text,a["atom_count"]),challenger=challenger,atom_count=a["atom_count"],probe_gain=gain,
                    screen_score=score if probe is None else probe,id=a["cod_id"],name=a["formula"],formula=a["formula"],spacegroup=a["hm"],
                    sg=a["sg"],family=a["family"],source_kind="COD",source_url=a["url"],
                    license=a["license"],revision=a["revision"],sha256=a["raw_sha256"],
                    model_sha256=a["model_sha256"],spectrum_id=a["spectrum_id"],
                    assumed_U_count=assumed,pearson=score,screen_rank=pos,
                    notes=f"COD {a['cod_id']} · 版本 {a['revision']} · {assumed} 个位点采用默认 Uiso。")
        return item,blob.decode("utf8")


def _solve(chan,kind,text,model,settings,prepared,estimate):
    try:
        if kind=="common":
            answer=solve(model,prepared,width_probe=estimate)
        else:
            if os.name=="posix":os.setsid()
            answer=select_model(text,model,settings,estimate_qdamp=estimate,expanded_catalog=True)
        _check_physical(answer)
        chan.send((answer,None))
    except InputError as e:
        chan.send((None,(e.code,e.message)))
    except Exception:
        import traceback
        traceback.print_exc()
        chan.send((None,("solver_error","该候选的精修计算失败，已保留诊断。")))
    finally:
        chan.close()


def _limited(kind,text,model,settings,prepared,estimate=False):
    # The server runs each request in a dedicated, single-threaded worker.
    ctx=multiprocessing.get_context("fork" if os.name=="posix" else "spawn")
    read,write=ctx.Pipe(False)
    child=ctx.Process(target=_solve,args=(write,kind,text,model,settings,prepared,estimate))
    child.start()
    write.close()
    try:
        if not read.poll(RULE["timeout_s"] if kind=="common" else RULE["extra_timeout_s"]):
            raise InputError("candidate_timeout","单个模型超出计算时限，未计入该项结果。")
        result,error=read.recv()
        if error:
            raise InputError(*error)
        return result
    except EOFError as exc:
        raise InputError("candidate_exit","候选模型的引擎未能返回有效结构。") from exc
    finally:
        read.close()
        child.join(timeout=.1)
        if child.is_alive():
            # An extra trial owns an isolated process group with up to three
            # training workers. Never signal a group shared with the server.
            try:
                if kind=="extra" and os.name=="posix" and os.getpgid(child.pid)==child.pid:
                    os.killpg(child.pid,signal.SIGKILL)
                else:child.kill()
            except ProcessLookupError:
                pass
            child.join()


def _evidence(rows, shape, numeric, data, elements, assumed_q, count, failures, window, screen_gap):
    best = rows[0] if rows else None
    blocks, values = [], {}
    pairs=contrasts(rows,RULE)
    group=None
    close=[]
    if best:
        arr = np.array(best["fit"]["curves"]["fit"])
        tail = arr[(arr[:,0]>=12.) & (arr[:,0]<=20.)]
        near = arr[(arr[:,0]>=1.5) & (arr[:,0]<4.5)]
        if len(tail)>=20 and len(near)>=15:
            y,z = tail[:,1],tail[:,2]
            if np.std(y)>1e-10 and np.std(z)>1e-10 and np.linalg.norm(near[:,1])>1e-10:
                values.update(tail_pearson=float(np.corrcoef(y,z)[0,1]),
                              tail_rw=float(np.linalg.norm(y-z)/np.linalg.norm(y)),
                              tail_ratio=float(np.sqrt(np.mean(y*y)/np.mean(near[:,1]**2))))
        ax = max(abs(best["fit"]["summary"][k]/v-1.) for k,v in zip("abc",best["fit"]["initial_cell"]))
        gap = rows[1]["common_rw"]-best["common_rw"] if len(rows)>1 else None
        values.update(screen_gap=screen_gap,axis_change=ax, common_rw_gap=gap, rw=best["rw"],
                      common_rw=best["common_rw"],pearson=best["pearson"])
        screened_pearson=best["screen_score"] if best["comparison"]["delta_U"] else best["pearson"]
        values["screen_pearson"]=screened_pearson
        # The approximate screen can add hypotheses, never unlock assignment.
        if best["pearson"]<RULE["min_pearson"] and best["comparison"]["delta_U"]:
            blocks.append("原谱相关性不足，展宽只用于召回和试拟合")
        elif best["pearson"]<RULE["min_pearson"] or best["common_rw"]>RULE["max_common_rw"] or best["rw"]>RULE["max_rw"]:
            blocks.append("整体谱形或拟合残差未过线")
        if (values.get("tail_rw",1)>RULE["max_tail_rw"] or values.get("tail_pearson",-1)<RULE["min_tail_correlation"]
                or values.get("tail_ratio",0)<RULE["min_tail_ratio"]):
            blocks.append("远端峰形或振幅缺乏支持")
        if ax>RULE["max_axis_change"]:
            blocks.append("晶格偏移过大")
        close=[q for q in pairs if (q["common_gap"]<RULE["min_gap"] and not q["consistent_advantage"])
               or q["contradiction"] or (q["width_adjusted"] and not q["same_formula"]
                                         and q["common_gap"]<RULE["width_guard"])]
        group=decide_group(rows,pairs,close)
        if close:
            if group["sg"] is not None:
                blocks.append("领先模型具有相同配比和空间群，暂不能选定唯一结构记录")
            elif all(q["same_formula"] for q in close):
                blocks.append("相同配比的不同晶型或结构模型仍难区分")
            else:
                blocks.append("不同化学计量模型仍有竞争，建议核对元素比例")
        if gap is None and (best["pearson"]<RULE["min_single_pearson"] or (count>1 and (screen_gap is None or screen_gap<.15))):
            blocks.append("有效竞争模型不足")
        if failures and any(f["stage"]=="compare" and
                (f["screen_score"]>=best["screen_score"]-.15 or (f.get("challenger") or {}).get("library_correlation",0)>=.70)
                for f in failures):
            blocks.append("相近候选计算未完成")
    if data[0,0]>RULE["max_first_r"] or data[-1,0]<RULE["min_last_r"] or numeric["rmax"]<RULE["min_fit_end"] or numeric["rmin"]>RULE["max_fit_start"] or numeric["rstep"]>RULE["max_step"]:
        blocks.append("近邻或远端范围、采样密度不足")
    if shape["status"]=="insufficient_measurement":
        blocks.append("有序性证据不足")
    if assumed_q or numeric["qmax"]<RULE["min_qmax"]:
        blocks.append("实验 Qmax 未确认或过低")
    if window not in (None,"none",""):
        blocks.append("模型未复现实验窗函数")
    if not elements:
        blocks.append("元素未确认，谱形相似不能确定成分")
    if shape["status"]=="short_range_or_disordered":
        state="short_range"
        title="远端峰衰减，暂不指认晶相" if count else "库内无同元素候选，远端峰衰减"
        blocks.insert(0,"衰减可见于非晶、纳米晶、分子晶体或仪器阻尼，不能单凭衰减判为非晶")
    elif not count:
        state,title="outside_coverage","库内未覆盖该元素组合"
        blocks.insert(0,"无法据此推断非晶或排除晶相")
    elif not best:
        state,title="no_fit","没有可靠的周期结构拟合"
    elif len(blocks)==1 and close and group["sg"] is not None:
        state,title="shared_symmetry",f"领先模型均为 {best['formula']} · {best['spacegroup']}，具体结构待定"
    elif len(blocks)==1 and close and all(q["same_formula"] for q in close):
        state,title="composition_only",f"候选集中于 {best['formula']}，晶型待定"
    elif blocks:
        state,title="unresolved","证据不足，暂不指认晶相"
    else:
        state="supported_family"
        title=f"支持 {best['formula']} · {best['spacegroup']} 结构族"
    supported=state=="supported_family"
    limited=any(q.get("robust_advantage") and q["common_gap"]<RULE["min_gap"] for q in pairs)
    if supported and limited:
        title+="（优势较小）"
    text=title+"。"+("、".join(blocks)+"。" if blocks else
            "近邻和远距离峰均有支持。"+("只覆盖一个结构族。" if count==1 else "")+"仍需独立证据确认物相。")
    return dict(group=group,comparisons=pairs,classification=state,title=title,message=text,blockers=blocks,metrics=values,
                thresholds=RULE,assigned_id=best["id"] if supported else None,
                assigned_family=best["family"] if supported else None)


def verify_on_start():
    os.environ.pop("PAIRA_VALIDATED_SNAPSHOT",None)
    reader=Snapshot()
    reader.db.close()
    os.environ["PAIRA_VALIDATED_SNAPSHOT"]=reader.stamp
    return {"version":reader.meta["version"],"spectra":reader.meta["active_count"],"manifest_sha256":MANIFEST}


def search_theory(request):
    if not isinstance(request, dict) or not isinstance(request.get("settings",{}),dict):
        raise InputError("invalid_search","请提供实测 X 射线 G(r) 和检索条件。")
    text = request.get("gr_text")
    raw = request.get("elements")
    elements = () if raw is None or isinstance(raw,str) and not raw.strip() else parse_elements(raw)
    config = {k:v for k,v in request.get("settings",{}).items() if v not in ("",None)}
    head = (text or "")[:10000] if isinstance(text,str) else ""
    if re.search(r"(?im)^\s*#?\s*(?:mode\s*=\s*(?:neutron|electron|saxs)|outputtype\s*=\s*(?:iq|sq|fq)|L\s+(?:Q\b|2theta))",head) or config.get("pdf_convention","gr")!="gr":
        raise InputError("wrong_probe","本库仅适用于 X 射线 G(r)，请检查谱型与辐射源。")
    data,_,_ = read_observation(text,max_rows=100000)
    original_points=len(data)
    if original_points>20000:
        # Validate the whole upload first. Preserve its digest and original step.
        # Only remove the unused high-r suffix; do not resample or extrapolate.
        try:
            limit=max(40.,float(config.get("rmax",20.))+5.)
        except (TypeError,ValueError,OverflowError) as exc:
            raise InputError("r_range","请核实 r 上限。") from exc
        data=data[:min(int(np.searchsorted(data[:,0],limit,side="right")),20000)]
        text="".join(" ".join(format(v,".17g") for v in row)+"\n" for row in data)
    assumed_q = "qmax" not in config
    config.setdefault("qmax",25.)
    config.setdefault("rmax",min(20.,float(data[-1,0])))
    config.setdefault("rmin",max(1.5,float(data[0,0])))
    settings, prepared = _config_for_data(text,config)
    data, weighted, numeric, enabled = prepared
    enabled = {k:active and k in ("scale","lattice") for k,active in enabled.items()}
    shape = observation_evidence(data,numeric["qmax"],numeric["qdamp"])
    try:
        cat = Snapshot()
        try:
            chosen,n,families,span = cat.screen(data,elements,shape['status']!='short_range_or_disordered' and not assumed_q)
            items=[cat.model(i,s,pos,v,g,c) for pos,(i,s,v,g,c) in enumerate(chosen,1)]
        finally:
            cat.db.close()
    except InputError:
        raise
    except (KeyError,OSError,ValueError,sqlite3.Error,zlib.error,TypeError) as exc:
        raise InputError("theory_unavailable","P2 理论库缺失或校验未通过。未切换到其他结构库。") from exc
    warnings, ranked, failures = [],[],[]
    if original_points>len(data):
        warnings.append(f"原始 {original_points} 点均保留。按原步长取前 {len(data)} 点用于计算，至 {data[-1,0]:g} Å。")
    if assumed_q:
        warnings.append("实验 Qmax 缺失，暂用 25 Å⁻¹ 作探索性拟合。填入实际值再判读。")
    if families>1 and len(items)>1:
        warnings.append("检索会保留近似晶型和不同配比对照。展宽可辅助筛选和试拟合，不能替代原谱证据。")
    if not elements:
        warnings.append("本次全库检索未限定元素。补充元素可排除异成分的相似结构。")
    # Prune distant alternatives before nonlinear refinement. Retain all
    # scores and diagnostics. For very weak matches only compare a scale.
    screened=[item for item,_ in items]
    screen_gap=screened[0]["screen_score"]-screened[1]["screen_score"] if len(items)>1 else None
    if items and items[0][0]["screen_score"]<RULE["comparison_floor"]:
        enabled["lattice"]=False
        warnings.append("谱形相关性低于初筛线，仅校正首位对照的尺度，未放开晶格。")
    attempts=0
    drop=RULE["proxy_drop"] if screened and screened[0]["probe_gain"] else RULE["max_drop"]
    for item,model in items:
        if item["screen_rank"]>1 and not item.get("challenger") and item["screen_score"]<max(RULE["comparison_floor"],screened[0]["screen_score"]-drop):
            item["skipped"]="outside_refinement_band"
            continue
        attempts+=1
        try:
            t0=time.monotonic()
            check_width=(bool(elements) and not assumed_q and item["probe_gain"]>=RULE["proxy_min_gain"]
                         and shape["status"]!="short_range_or_disordered" and enabled["scale"])
            result=_limited("common",text,model,settings,(data,weighted,numeric,enabled),check_width)
            result["projection"]["seconds"]=time.monotonic()-t0
            _check_physical(result)
            rw=result["summary"]["rw"]
            ranked.append(dict(**item,rw=rw,common_rw=rw,comparison=result["projection"],screen_rw=None,fit=result))
        except InputError as exc:
            failures.append(dict(**item,stage="compare",seconds=time.monotonic()-t0,code=exc.code,message=exc.message))
    ranked.sort(key=lambda x:(x["common_rw"],-x["pearson"],x["id"]))
    for rank,row in enumerate(ranked,1):
        row["rank"]=rank
    if ranked:
        best=ranked[0]
        # Preserve the matched-width comparison if it already selected a
        # validated broadening. It cannot be compared to new free site ADPs.
        # Never use extra flexibility to change which family wins.
        if (best["common_rw"]<=.60 and best["pearson"]>=.50 and not best["comparison"]["delta_U"] and all(enabled[k] for k in ("scale","lattice"))
                and numeric["qmax"]>=8 and not assumed_q and shape["status"]!="short_range_or_disordered"):
            try:
                model=next(m for item,m in items if item["id"]==best["id"])
                final=_limited("extra",text,model,settings,None,"qdamp" not in config)
                _check_physical(final)
                if final["summary"]["rw"]<=best["rw"]+1e-10:
                    best.update(fit=final,rw=final["summary"]["rw"])
                else:
                    best["trial_strategy"]=final["fit_strategy"]
            except InputError as exc:
                failures.append(dict(id=best["id"],stage="advanced",code=exc.code,message=exc.message))
                warnings.append("追加参数验证未通过，保留共同约束拟合。")
    for row in ranked:
        row["fit"]["settings"]["missing_adp_assumption_count"]=row["assumed_U_count"]
    decision=_evidence(ranked,shape,numeric,data,elements,assumed_q,families,failures,config.get("window"),screen_gap)
    adequacy=combine(assess(ranked[0]["fit"]["curves"]["fit"],ranked[0]["rw"]) if ranked else assess([],None),shape,bool(ranked))
    status=("ranked_candidates" if decision["assigned_id"] else "no_candidate" if not n else
            "no_valid_fit" if not ranked else "crystalline_evidence_insufficient")
    adequacy.update(message=decision["message"],restrict_crystalline_claim=not bool(decision["assigned_id"]))
    if decision["classification"]=="shared_symmetry":
        warnings.append("空间群仅表示当前领先模型的共同属性，不能据此确认唯一晶相。")
    return dict(decision=decision,adequacy=adequacy,status=status,assignment_status=decision["classification"],
        elements=list(elements),observed_preview=None if ranked else _preview(data),
        catalog_version=cat.meta["version"],catalog_sha256=MANIFEST,ranked=ranked,failures=failures,
        coverage=dict(catalog_size=cat.meta["active_count"],entries_matched=n,family_count=families,
                      screened_count=len(items),tested_count=attempts,valid_fit_count=len(ranked),completeness="top_families_only"),
        diagnostics=dict(original_points=original_points,solver_input_points=len(data),solver_input_end_A=float(data[-1,0]),settings={**numeric,**{"refine_"+k:v for k,v in enabled.items()}},weighting="1/dG²" if weighted else "等权",
            warnings=warnings,limits=["单相周期模型初筛。未检验混相、非晶结构或含量。","得分和残差不能换算为物相概率。"],
            quick_screen=[a for a,_ in items],search_range_A=span,ranking="common_rw",qmax_assumed=assumed_q,
            search_qmax=25.,rw_gap=decision["metrics"].get("common_rw_gap"),provenance_used_for_selection=False))
