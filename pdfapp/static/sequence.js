"use strict";

const $ = id => document.getElementById(id);
const sequenceReport = PdfReport.mount($("analysis-report"), {prefix: "sequence-report"});
const base = "/api/sequence";
const units = {temperature_K: "K", time_s: "s", exposure_s: "s（曝光）", potential_V: "V", scan: "scan"};
const kinds = {gr: "一维 G(r)", intensity: "一维强度", detector: "二维探测器"};
const names = {queued: "排队", running: "计算中", done: "已计算", failed: "失败", cancelled: "已取消", finished: "已结束", missing: "缺帧", interrupted: "已中断"};
const modelNames = {catalog: "冻结结构库", srfe_tutorial: "SrFe₂As₂ 文献结构"};
const phaseNames = {orthorhombic: "正交", tetragonal: "四方"};
const fitSettings = {rmin: 2, rmax: 15, qmax: 0, qdamp: 0, qbroad: 0, delta2: 0};
const chemicalSymbols = new Set(("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split(" "));
const contextNames = {geometry: "几何", background: "本底", reduction_id: "归约配方", mask: "掩膜", background_frame_index: "本底帧索引", background_hdf5_dataset: "本底 HDF5 数据集"};
const phase = id => id ? id.split("+").map(part => phaseNames[part] || part).join(" + ") : "—";
const rwLabel = value => Number.isFinite(value) ? value.toFixed(4) : "—";
const finished = new Set(["done", "failed", "missing", "cancelled"]);
const active = new Set(["queued", "running"]);
let project = null, job = null, status = null, field = null, selected = null, frame = null;
let timer, view = 0, resultToken = 0, plottedRows = [], tableKey = "", intervalKey = "";
let reportRevision = "";
let loading = false, submitting = false, actionPending = false;
let importKind = null, importIssue = "", analysisSetup = null, uploadMethod = "";
const manualFields = new Set();
const curveMetadata = new Map();

function el(tag, content, className) {
  const node = document.createElement(tag);
  if (content !== undefined) node.textContent = content;
  if (className) node.className = className;
  return node;
}

function note(message = "") { $("error").textContent = message; }
function current(id = job) { return `${base}/${id}`; }

async function request(path, opts) {
  const response = await fetch(path, opts);
  const payload = await response.json();
  if (!response.ok) throw Error(payload.error?.message || response.statusText);
  return payload;
}

function save(name, data) {
  const url = URL.createObjectURL(new Blob([JSON.stringify(data, null, 2)], {type: "application/json"}));
  const a = el("a");
  a.href = url;
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function button(id, fn) {
  $(id).onclick = async () => {
    note();
    try { await fn(); }
    catch (error) { note(error.message); }
  };
}

function normalizeProject(payload) {
  const p = Array.isArray(payload) ? {frames: payload} : payload;
  if (!p || !Array.isArray(p.frames) || !p.frames.length || p.frames.length > 128) throw Error("帧表须含 1–128 条帧记录。");
  if (p.version !== undefined && p.version !== 1) throw Error("序列项目版本无法识别。");
  const axis = p.axis ?? "temperature_K", inputKind = p.input_kind ?? "gr";
  if (!Object.hasOwn(units, axis) || !Object.hasOwn(kinds, inputKind)) throw Error("请核对帧表中的实验条件单位与输入类型。");
  if (p.nominal_step != null && (!Number.isFinite(p.nominal_step) || p.nominal_step <= 0)) throw Error("帧表中的预期采集步长须为正数。");
  for (const key of ["settings", "backgrounds", "image_inputs", "integrations", "reductions"]) {
    if (key in p && (!p[key] || typeof p[key] !== "object" || Array.isArray(p[key]))) throw Error(`请核对帧表的 ${key} 配置。`);
  }
  if (p.settings?.pdf_convention && p.settings.pdf_convention !== "gr") throw Error("整组热图要求使用同一定义的 G(r)。");
  const ids = new Set(), orders = new Set();
  p.frames.forEach((row, index) => {
    const label = `第 ${index + 1} 条帧记录`;
    if (typeof row?.id !== "string" || !row.id.trim() || row.id.length > 120 || ids.has(row.id)) throw Error(`${label}的帧标识须唯一且非空。`);
    if (!Number.isInteger(row.order) || row.order < 0 || row.order >= 1e8 || orders.has(row.order)) throw Error(`${label}的采集序号须为唯一非负整数。`);
    if (!Number.isFinite(row.axis_value)) throw Error(`${label}须提供数值实验条件。`);
    if (row.file != null && (typeof row.file !== "string" || row.file.length > 512)) throw Error(`${label}的文件名格式无效。`);
    if (row.text != null && typeof row.text !== "string") throw Error(`${label}的曲线内容须为文本。`);
    ids.add(row.id);
    orders.add(row.order);
  });
  return {...p, axis, input_kind: inputKind, frames: [...p.frames].sort((a, b) => a.order - b.order)};
}

function frameInput(p, row) {
  const detector = p.input_kind === "detector";
  const hasSource = detector ? Boolean(p.image_inputs?.[row.file]) : typeof row.text === "string";
  if (!hasSource) return {ready: false, blocked: false, label: "待补文件"};
  const missing = [];
  if (detector) {
    const geometry = p.integrations?.[row.geometry];
    if (!p.image_inputs?.[row.background]) missing.push("本底原图");
    if (row.mask && !p.image_inputs?.[row.mask]) missing.push("掩膜");
    if (!geometry?.geometry && typeof geometry?.poni_text !== "string") missing.push("标定几何");
    if (!["experiment_record", "exploratory"].includes(geometry?.background_geometry_basis)) missing.push("本底同几何依据");
  }
  if (p.input_kind !== "gr" && !p.reductions?.[row.reduction_id]) missing.push("归约配方");
  if (p.input_kind === "intensity" && typeof p.backgrounds?.[row.background] !== "string") missing.push("本底曲线");
  return {ready: !missing.length, blocked: Boolean(missing.length), label: missing.length ? `缺少${missing.join("、")}` : "已就绪"};
}

function elementKey(text) {
  const symbols = text.trim().split(/[,，、\s]+/).filter(Boolean).map(term =>
    term[0].toUpperCase() + term.slice(1).toLowerCase());
  return symbols.length && symbols.every(symbol => chemicalSymbols.has(symbol))
    ? [...new Set(symbols)].sort().join(",") : "";
}

async function prepareCurves(rows, settings = {}) {
  const frames = rows.filter(row => typeof row.text === "string")
    .map(row => ({id: row.id || row.name, text: row.text}));
  if (!frames.length) return;
  const {records} = await request(`${base}/inspect`, {method:"POST", headers:{"Content-Type":"application/json"},
    body:JSON.stringify({frames, settings})});
  curveMetadata.clear();
  frames.forEach(({text}, index) => curveMetadata.set(text, inspectCurve(text, records[index])));
}

function experimentLabel(record) {
  if (!record) return "";
  const q = record.qmax == null ? "Qmax 未知" : record.qmax === 0 ? "Qmax 0（关闭附加截断）" : `Qmax ${record.qmax} Å⁻¹`;
  const window = {none:"无附加窗", lorch:"Lorch", "soper-lorch":"Soper–Lorch"}[record.window] || "窗未知";
  const width = record.soper_lorch_width == null ? "" : ` ${record.soper_lorch_width} Å`;
  return [record.level === "explore" ? "探索级" : "条件已核对", q, window + width,
    record.recipe, ...(record.changes || []), ...(record.warnings || [])].filter(Boolean).join(" · ");
}

function inspectCurve(text, record) {
  if (!record) return curveMetadata.get(text);
  const lines = text.replace(/^\uFEFF/, "").split(/\r?\n/);
  const marker = lines.findIndex(line => /^\s*#+\s*start\s+data\s*$/i.test(line));
  const firstRow = lines.findIndex(line => /^\s*[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?[\s,;]/i.test(line));
  const header = lines.slice(0, marker >= 0 ? marker : Math.max(0, firstRow)).join("\n");
  const raw = key => [...new Set([...header.matchAll(new RegExp(
    `^[ \\t]*(?:#[ \\t]*)?${key}[ \\t]*=[ \\t]*([^#;\\r\\n]+)`, "gim"))].map(match => match[1].trim()))];
  const one = key => raw(key).length === 1 ? raw(key)[0] : "";
  const numeric = (key, min, max, positive = false) => {
    const values = raw(key);
    if (!values.length) return undefined;
    const parsed = values.map(value => {
      const match = value.match(/^([+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?)\s*(?:(?:1\/(?:Å|A)|(?:Å|A)(?:\^-?\d+|⁻¹|²)))?$/i);
      return match ? Number(match[1]) : NaN;
    });
    return parsed.every(value => Number.isFinite(value) && value >= min && value <= max &&
      (!positive || value > 0) && value === parsed[0]) ? parsed[0] : null;
  };
  const formula = (record.composition || "").replace(/\s/g, "");
  const atoms = [...formula.matchAll(/([A-Z][a-z]?)(?:\d+\.?\d*|\.\d+)?/g)];
  const elements = formula && atoms.map(part => part[0]).join("") === formula
    ? elementKey(atoms.map(part => part[1]).join(",")) : elementKey(formula);
  return {...record, elements, formula, badComposition: Boolean(formula && !elements),
    inputfile: one("inputfile"), background: one("backgroundfile"),
    delta2: numeric("delta2", 0, 15)};
}

function sequenceSetup(p) {
  const settings = {...p.settings};
  const missing = p.frames.filter(row => !frameInput(p, row).ready).length;
  const review = [];
  if (missing) review.push(`有 ${missing} 帧缺文件或处理配方。`);
  if (p.input_kind !== "gr") {
    if (p.input_kind === "detector" && p.frames.some(row =>
      p.integrations?.[row.geometry]?.background_geometry_basis === "exploratory")) {
      review.push("二维本底与样品的同几何条件待核对。");
    }
    return {settings, elements:p.elements, review, method:"帧表和逐帧归约配方"};
  }
  const info = p.frames.filter(row => typeof row.text === "string").map(row => inspectCurve(row.text));
  if (!info.length) return {settings, elements:p.elements, review, method:"帧表"};
  const axisConflict = ["temperature_K", "time_s", "potential_V"].includes(p.axis) && p.frames.some(row => {
    if (typeof row.text !== "string") return false;
    try {
      return [row.file || "", inspectCurve(row.text).inputfile].some(name => {
        const condition = fileCondition(name.replace(/\.[A-Za-z0-9]+$/, ""));
        return condition?.axis === p.axis && Math.abs(condition.value - row.axis_value) > 1e-6;
      });
    } catch {
      return false;
    }
  });
  if (axisConflict) review.push("帧表中的实验条件与文件记录冲突。");
  const exploratory = info.filter(item => item.level === "explore");
  if (exploratory.length) review.push(`${exploratory.length} 帧仅供探索，不能判定物相或含量。详见帧清单。`);
  const compositions = [...new Set(info.map(item => item.elements).filter(Boolean))];
  const formulas = [...new Set(info.map(item => item.formula).filter(Boolean))];
  const headerElements = compositions.length === 1 && info.every(item => item.elements) ? compositions[0] : "";
  const elements = p.elements || headerElements;
  if (!elements) review.push("未填写元素清单，仅显示实测曲线，不运行模型比较。");
  if (info.some(item => item.badComposition) || compositions.length > 1 || formulas.length > 1 ||
      (p.elements && compositions.some(key => key !== elementKey(p.elements)))) review.push("各帧元素或化学式记录有冲突。");
  for (const key of ["qmax", "qdamp", "qbroad", "delta2", "window", "soper_lorch_width"]) {
    const values = [...new Set(info.map(item => item[key]).filter(value => value != null))];
    if ((key === "delta2" && info.some(item => item[key] === null)) || values.length > 1 ||
        (values.length && settings[key] != null && settings[key] !== values[0]) ||
        (values.length && info.some(item => item[key] == null))) {
      review.push(`${key} 的帧间记录缺失或冲突。`);
    } else if (values.length === 1) {
      settings[key] ??= values[0];
    }
  }
  if (settings.qmax == null) review.push("共同 Qmax 未填写，缺值帧只显示实测曲线。");
  if (info.some(item => !item.skip_fit)) {
    const lower = Math.max(...info.map(item => item.lower));
    const upper = Math.min(...info.map(item => item.upper));
    const rpoly = Math.max(0, ...info.map(item => item.rpoly || 0));
    settings.rmin ??= Math.max(lower, rpoly, 1.5);
    settings.rmax ??= Math.min(upper, 10);
    const step = Math.max(...info.map(item => item.step));
    if (settings.rmin < Math.max(lower, rpoly) - 1e-7 || settings.rmax > upper + 1e-7 ||
        settings.rmax - settings.rmin < Math.max(2, 20 * step) - 1e-7) {
      review.push("拟合区间须位于全部有效帧的共同覆盖，并高于本底校正下限。");
    }
    if (settings.rstep && info.some(item => Math.abs(item.step - settings.rstep) > 2e-6 + .003 * item.step)) {
      review.push("帧表中的 r 步长与实验网格不一致。");
    }
  }
  const fallback = ["qdamp", "qbroad"].filter(key => !Object.hasOwn(settings, key));
  return {settings, elements, review, method:importKind === "files" ? "曲线表头与文件名" : "帧表与曲线表头", fallback};
}

function fileCondition(name) {
  const matches = [...name.matchAll(/(?:^|[_\s])([+-]?(?:\d+(?:\.\d+)?|\.\d+))\s*(K|°?C|s|V)(?=$|[_\s.])/gi)];
  if (matches.length > 1) throw Error(`${name} 包含多个条件值，请使用帧表。`);
  if (!matches.length) return null;
  const [, number, unit] = matches[0];
  const kind = unit.toLowerCase().replace("°", "");
  const axis = {k:"temperature_K", c:"temperature_K", s:"time_s", v:"potential_V"}[kind];
  const value = Number(number) + (kind === "c" ? 273.15 : 0);
  if ((axis === "temperature_K" && value <= 0) || (axis === "time_s" && value < 0)) throw Error(`${name} 的实验条件超出物理范围。`);
  return {axis, value};
}

async function projectFromCurves(files) {
  if (files.length < 2 || files.length > 128) throw Error("直接导入需要 2–128 份 G(r) 曲线，其他输入请提供帧表。");
  if (new Set(files.map(file => file.name)).size !== files.length) throw Error("曲线文件名须唯一。");
  if (files.reduce((sum, file) => sum + file.size, 0) >= 30 * 1024 * 1024) throw Error("整组曲线接近任务体积上限，请分组上传。");
  const curves = await Promise.all(files.map(async file => ({name:file.name, text:await readText(file)})));
  if (curves.length === 17 && curves.every(curve => /^SrFe2As2_\d+(?:\.\d+)?K\.gr$/.test(curve.name))) {
    const example = normalizeProject(await request(`${base}/example`));
    const clean = text => text.replace(/^\uFEFF/, "").replace(/\r\n/g, "\n").trimEnd();
    const byFile = new Map(curves.map(curve => [curve.name, curve.text]));
    if (example.frames.every(row => byFile.has(row.file) && clean(row.text) === clean(byFile.get(row.file)))) {
      return {project:{...example, frames:example.frames.map(row => ({...row, text:byFile.get(row.file)}))},
        method:"匹配已核对的 SrFe₂As₂ 实测数据与文献配方"};
    }
  }
  await prepareCurves(curves);
  const rows = curves.map(({name, text}) => {
    const info = inspectCurve(text);
    if (info.quantity !== "G") throw Error(`${name} 未能确认是一维 G(r) 曲线，请使用帧表注明输入类型。`);
    const stem = name.replace(/\.[^.]+$/, "");
    const orderToken = /(?:^|[_-])(?:scan|frame|seq)[_-]?(\d{1,8})(?=$|[_-])/i;
    const order = stem.match(orderToken)?.[1];
    const time = info.inputfile.match(/(?:^|[^\d])(\d{8}-\d{6})(?=[^\d]|$)/)?.[1] || null;
    const named = fileCondition(stem), recorded = fileCondition(info.inputfile.replace(/\.[^.]+$/, ""));
    if (named && recorded && (named.axis !== recorded.axis || Math.abs(named.value - recorded.value) > 1e-6)) {
      throw Error(`${name} 的文件名与原始采集记录条件冲突，请用帧表确认。`);
    }
    const family = stem.replace(orderToken, "_").replace(/[_\s][+-]?(?:\d+(?:\.\d+)?|\.\d+)\s*(?:K|°?C|s|V)(?=$|[_\s.])/gi, "")
      .replace(/^[_-]+|[_-]+$/g, "").toLowerCase();
    return {id:stem, file:name, text, order:order === undefined ? null : Number(order), time_start:time,
      background:info.background || undefined, condition:named || recorded, family};
  });
  if (new Set(rows.map(row => row.family)).size > 1) throw Error("检测到多个文件名前缀，请用帧表确认它们属于同一序列。");
  const indices = rows.every(row => row.order !== null);
  if (indices) {
    rows.sort((a,b) => a.order - b.order);
    const orderedTimes = rows.filter(row => row.time_start).map(row => row.time_start);
    if (orderedTimes.some((value,i) => i > 0 && value < orderedTimes[i-1])) throw Error("采集时间与文件序号的顺序冲突，请提供帧表。");
  } else if (rows.every(row => row.order === null && row.time_start) && new Set(rows.map(row => row.time_start)).size === rows.length) {
    rows.sort((a,b) => a.time_start.localeCompare(b.time_start));
    rows.forEach((row,index) => { row.order = index; });
  } else {
    throw Error("请提供采集序号或唯一的采集时间。温度和电位不能用来推定采集顺序。");
  }
  const axes = new Set(rows.map(row => row.condition?.axis || "scan"));
  if (axes.size !== 1 || (!indices && axes.has("scan"))) throw Error("实验条件或单位未能统一，请使用帧表。");
  const [axis] = axes;
  const frames = rows.map(({condition,family,...row}) => ({...row, axis_value:condition?.value ?? row.order}));
  return {project:normalizeProject({version:1,input_kind:"gr",axis,frames}),
    method:`曲线表头与文件名 · 按${indices ? "采集序号" : "原始采集时间"}排列`};
}

function previewRow(row, input) {
  $("input-selected").textContent = `${row.id} · ${row.axis_value} ${units[project.axis]} · ${input.label}`;
  $("input-text").textContent = project.input_kind === "detector"
    ? [`原图 ${row.file || "—"}`, `帧索引 ${row.frame_index ?? 0}`, `本底 ${row.background || "—"}`, `掩膜 ${row.mask || "—"}`, `积分几何 ${row.geometry || "—"}`, `归约配方 ${row.reduction_id || "—"}`].join("\n")
    : typeof row.text === "string" ? row.text.split(/\r?\n/, 16).map(line => line.slice(0, 200)).join("\n") : "当前未读取此帧文件。";
  $("input-preview").hidden = false;
}

function renderImport() {
  const rows = project?.frames || [];
  const inputs = rows.map(row => frameInput(project, row));
  const ready = inputs.filter(input => input.ready).length;
  $("preview").textContent = project ? `${kinds[project.input_kind]} · ${ready}/${rows.length} 帧已读入 · ${units[project.axis]}` : "等待上传实验数据。";
  $("import-details").hidden = !rows.length;
  $("input-preview").hidden = true;
  const tr = rows.map((row, index) => {
    const step = el("tr");
    const name = el("td");
    const b = el("button", `${row.id} · ${row.axis_value}`, "seq-frame-button");
    b.onclick = () => previewRow(row, inputs[index]);
    name.append(b, el("small", row.file || "帧表内嵌数据", "seq-file-name"));
    const state = el("td", inputs[index].label);
    if (project.input_kind === "gr" && row.text) state.append(el("small", experimentLabel(inspectCurve(row.text)), "seq-file-name"));
    step.append(el("td", row.order), name, state);
    return step;
  });
  $("input-rows").replaceChildren(...tr);
  validateReady();
}

function validateReady() {
  const issues = [];
  const mark = (ids, message) => {
    ids.forEach(id => $(id).setAttribute("aria-invalid", "true"));
    issues.push(message);
  };
  for (const id of ["elements", ...Object.keys(fitSettings)]) $(id).removeAttribute("aria-invalid");
  const elements = elementKey($("elements").value);
  if (project) {
    if (!elements && (project.input_kind !== "gr" || $("elements").value.trim())) mark(["elements"], "请核对已知元素。");
    else if ($("models").value === "srfe_tutorial" && elements !== "As,Fe,Sr") {
      mark(["elements"], "SrFe₂As₂ 双模型仅适用于 Sr、Fe、As。");
    }
    const lower = $("rmin"), upper = $("rmax");
    if ((project.input_kind !== "gr" || elements) && (!lower.validity.valid || !upper.validity.valid || lower.valueAsNumber >= upper.valueAsNumber)) mark(["rmin", "rmax"], "r 上限须大于下限，范围为 0–60 Å。");
    const badAdvanced = ["qmax", "qdamp", "qbroad", "delta2"].filter(id => !$(id).disabled && !$(id).validity.valid);
    if (badAdvanced.length) mark(badAdvanced, "请核对 Q 范围与峰形参数的允许范围。");
    if (!$("models").value) issues.push("请选择候选模型。");
  }
  const inputs = project?.frames.map(row => frameInput(project, row)) || [];
  const ready = inputs.filter(input => input.ready).length;
  const missing = inputs.length - ready;
  if (!project) issues.unshift(importIssue || "上传整组曲线，或添加帧表与对应文件。");
  else if (inputs.some(input => input.blocked)) issues.unshift("请补齐已上传帧的归约、本底或积分依赖。缺项见帧清单。");
  else if (!ready) issues.unshift("请至少提供一个有效帧的实验文件。");
  const review = analysisSetup?.review?.[0];
  const busy = submitting || active.has(status?.status);
  $("readiness").textContent = loading ? "正在读取输入…" :
    issues.join(" ") || (missing ? `可手动运行 ${ready} 帧，另有 ${missing} 帧将保留缺口。` :
      review && !job ? `请复核后运行。${review}` : `已就绪 · ${ready} 帧`);
  $("run").disabled = loading || busy || Boolean(issues.length);
  $("example").disabled = $("manifest").disabled = $("sources").disabled = loading || busy;
  return !issues.length;
}

for (const id of ["elements", "models", ...Object.keys(fitSettings)]) $(id).addEventListener("input", () => {
  manualFields.add(id);
  renderSetup();
  validateReady();
});

function renderSetup() {
  const box = $("setup-summary");
  box.hidden = !project;
  if (!project) return;
  const q = $("qmax").value;
  const range = $("rmin").value && $("rmax").value ? `r ${$("rmin").value}–${$("rmax").value} Å` : "";
  const qLabel = project.input_kind !== "gr" ? "Qmax 随归约配方" : q === "0" ? "Qmax 0 · 无附加截断" : q ? `Qmax ${q} Å⁻¹` : "Qmax 待确认";
  const details = [$("elements").value, range, qLabel, modelNames[$("models").value]].filter(Boolean);
  box.replaceChildren(el("strong", manualFields.size ? "含手动设置" : uploadMethod || analysisSetup.method),
    el("p", details.join(" · ")));
  const fallback = analysisSetup.fallback?.filter(key => !manualFields.has(key)) || [];
  if (fallback.length) box.append(el("p", `${fallback.join(" / ")} 无标定值，按 0 初筛。`, "seq-setup-note"));
  if (analysisSetup.review.length) box.append(el("p", analysisSetup.review.join(" "), "seq-setup-note"));
}

function useProject(p) {
  project = p;
  analysisSetup = sequenceSetup(p);
  if (!manualFields.has("elements")) $("elements").value = analysisSetup.elements || "";
  if (!manualFields.has("models")) $("models").value = p.models ?? "catalog";
  for (const [key, fallback] of Object.entries(fitSettings)) {
    if (!manualFields.has(key)) $(key).value = analysisSetup.settings[key] ?? (key === "qmax" && p.input_kind === "gr" ? "" : fallback);
  }
  const reduced = p.input_kind !== "gr";
  $("qmax").disabled = reduced;
  $("q-note").textContent = reduced ? "各帧采用归约配方里的 Qmax。" : "留空沿用各帧表头，缺值或填 0 时仅显示实测曲线。0 表示关闭附加截断。";
  renderSetup();
  renderImport();
}

function load(p, kind, method = "") {
  importKind = kind;
  uploadMethod = method;
  importIssue = "";
  manualFields.clear();
  $("advanced-settings").open = false;
  useProject(p);
}

function openDraft(message) {
  resetResult(message);
  if (location.hash) history.replaceState(null, "", location.pathname + location.search);
}

async function withInput(fn, autosubmit = false) {
  if (loading || submitting || active.has(status?.status)) return;
  note();
  loading = true;
  validateReady();
  let changed = false;
  try { changed = await fn(); }
  catch (error) {
    note(error.message);
    if (!project) {
      importIssue = "请添加帧表，确认采集顺序或补充实验配置。";
      $("manifest-options").open = true;
    }
  } finally {
    loading = false;
  }
  const ready = validateReady();
  if (changed && !ready && project && ["elements", "qmax", "rmin", "rmax"].some(id => $(id).hasAttribute("aria-invalid"))) {
    $("advanced-settings").open = true;
  }
  if (changed && autosubmit && ready && $("auto-run").checked && !analysisSetup.review.length && !manualFields.size) {
    try { await submitSequence("自动识别后提交"); }
    catch (error) { note(error.message); }
  }
}

function loadSequenceExample() {
  return withInput(async () => {
    const data = normalizeProject(await request(`${base}/example`));
    await prepareCurves(data.frames, data.settings);
    $("sources").value = $("manifest").value = "";
    delete $("sources").dataset.attached;
    $("source-meta").textContent = "17 帧实验 G(r) 已随示例载入。";
    $("manifest-meta").textContent = "SrFe₂As₂ 实测序列 · 17 帧";
    openDraft("示例已载入。选择「运行整组」开始计算。");
    load(data, "demo", "SrFe₂As₂ 文献示例配方");
    return true;
  });
}

function readText(file) {
  if (file.size > 4 * 1024 * 1024) throw Error(`${file.name} 超过单份文本曲线的 4 MiB 上限。`);
  return file.arrayBuffer().then(buf => new TextDecoder("utf-8", {fatal: true, ignoreBOM: true}).decode(buf));
}

function takeSequenceUpload(token) {
  if (!/^[a-f0-9]{32}$/.test(token)) throw Error("上传链接无效，请重新选择文件。");
  return new Promise((resolve, reject) => {
    const failed = () => reject(Error("浏览器无法读取这次上传。请在此页重新选择文件。"));
    const opening = indexedDB.open("pdf-app-upload", 1);
    let blocked = false;
    opening.onupgradeneeded = () => opening.result.createObjectStore("sequence");
    opening.onerror = failed;
    opening.onblocked = () => {
      blocked = true;
      failed();
    };
    opening.onsuccess = () => {
      const db = opening.result;
      if (blocked || !db.objectStoreNames.contains("sequence")) {
        db.close();
        failed();
        return;
      }
      const transaction = db.transaction("sequence", "readwrite");
      const store = transaction.objectStore("sequence");
      const reading = store.get(token);
      let upload;
      reading.onsuccess = () => {
        const data = reading.result;
        const files = data?.files;
        // Each of 128 frames may reference an image, background, mask and geometry.
        if (!Array.isArray(files) || files.length < 1 || files.length > 513 ||
            ![...files].every(file => file instanceof File && file.name) ||
            (data.manifestName !== undefined && !files.some(file => file.name === data.manifestName))) return;
        upload = data;
        store.delete(token);
      };
      transaction.oncomplete = () => {
        db.close();
        if (upload) resolve(upload);
        else reject(Error("这次上传已读取或已失效。请重新选择文件。"));
      };
      transaction.onabort = () => {
        db.close();
        failed();
      };
    };
  });
}

async function findSequenceManifest(files, manifestName) {
  if (manifestName) {
    const file = files.find(candidate => candidate.name === manifestName);
    if (file.size > 32 * 1024 * 1024) throw Error(`${file.name} 超过 32 MiB 的序列项目上限。`);
    return {file};
  }
  const candidates = [];
  for (const file of files) {
    if (file.size > 4 * 1024 * 1024 ||
        !(/\.json$/i.test(file.name) || /(?:[/+]json)$/i.test(file.type))) continue;
    let payload;
    try { payload = JSON.parse(await file.text()); }
    catch { continue; }
    if (Array.isArray(payload?.frames) || (Array.isArray(payload) && payload.some(row =>
      row && typeof row === "object" && "id" in row && "order" in row && "axis_value" in row))) {
      candidates.push({file, payload});
    }
  }
  if (candidates.length > 1) throw Error("检测到多份帧表，请选择一份帧表及对应的实验文件。");
  return candidates[0];
}

function selectUploadFiles(id, files) {
  const selection = new DataTransfer();
  for (const file of files) selection.items.add(file);
  $(id).files = selection.files;
}

async function attach(p, files) {
  if (!files.length) return p;
  const target = structuredClone(p);
  const byName = new Map(files.map(file => [file.name, file]));
  if (byName.size !== files.length) throw Error("多份文件同名，请先给它们唯一名称。");
  const frames = target.frames;
  if (target.input_kind === "detector") {
    const refs = new Set(frames.flatMap(row => [row.file, row.background, row.mask]).filter(Boolean));
    const geometries = Object.values(target.integrations || {});
    geometries.forEach(g => { if (g?.geometry_file) refs.add(g.geometry_file); });
    const unknown = files.find(file => !refs.has(file.name));
    if (unknown) throw Error(`${unknown.name} 未在帧表、积分几何或掩膜中登记。`);
    target.image_inputs ??= {};
    for (const file of files) {
      const matches = geometries.filter(g => g?.geometry_file === file.name);
      if (matches.length) {
        const parsed = JSON.parse(await file.text());
        const geometry = parsed?.geometry || parsed;
        if (!geometry || typeof geometry !== "object" || Array.isArray(geometry)) throw Error(`${file.name} 未包含几何 JSON 对象。`);
        matches.forEach(match => { match.geometry = geometry; });
      } else {
        const suffix = file.name.split(".").at(-1).toLowerCase();
        const result = await request(`${base}/assets/${suffix}`, {method: "POST", headers: {"Content-Type": "application/octet-stream"}, body: file});
        target.image_inputs[file.name] = result.asset;
      }
    }
    return target;
  }
  const refs = new Set(frames.map(row => row.file).filter(Boolean));
  const backgrounds = new Set(target.input_kind === "intensity" ? frames.map(row => row.background).filter(Boolean) : []);
  const unknown = files.find(file => !refs.has(file.name) && !backgrounds.has(file.name));
  if (unknown) throw Error(`${unknown.name} 未在帧表中引用。`);
  const texts = new Map(await Promise.all(files.map(async file => [file.name, await readText(file)])));
  for (const row of frames) if (texts.has(row.file)) row.text = texts.get(row.file);
  for (const name of backgrounds) if (texts.has(name)) (target.backgrounds ??= {})[name] = texts.get(name);
  return target;
}

button("example", loadSequenceExample);

async function loadManifestFile(file, files, payload) {
  const p = normalizeProject(payload ?? JSON.parse((await file.text()).replace(/^\uFEFF/, "")));
  let attached = p;
  let matched = true;
  $("manifest-meta").textContent = file.name;
  if (files.length) {
    try {
      attached = await attach(p, files);
      $("sources").dataset.attached = "true";
      $("source-meta").textContent = `已匹配 ${files.length} 个所选文件。`;
    } catch (error) {
      note(error.message);
      matched = false;
    }
  } else {
    $("sources").value = "";
    $("source-meta").textContent = "可多选曲线、原图、几何文件和掩膜。";
  }
  if (attached.input_kind === "gr") await prepareCurves(attached.frames, attached.settings);
  openDraft("已读取帧表。");
  load(attached, "manifest");
  return matched;
}

async function loadCurveFiles(files) {
  if (!project) $("source-meta").textContent = `已选择 ${files.length} 个文件。`;
  const inferred = await projectFromCurves(files);
  if (inferred.project.models === "srfe_tutorial") await prepareCurves(inferred.project.frames, inferred.project.settings);
  openDraft("已识别整组实空间曲线。");
  load(inferred.project, "files", inferred.method);
  $("source-meta").textContent = `已读取 ${files.length} 个曲线文件。`;
  return true;
}

$("manifest").onchange = () => withInput(async () => {
  const file = $("manifest").files[0];
  if (!file) return;
  const files = !$("sources").dataset.attached ? [...$("sources").files] : [];
  return loadManifestFile(file, files);
}, true);
$("sources").onchange = () => withInput(async () => {
  const files = [...$("sources").files];
  delete $("sources").dataset.attached;
  if (!files.length) return;
  if (importKind !== "manifest") return loadCurveFiles(files);
  const attached = await attach(project, files);
  if (attached.input_kind === "gr") await prepareCurves(attached.frames, attached.settings);
  $("sources").dataset.attached = "true";
  $("source-meta").textContent = `已匹配本次选择的 ${files.length} 个文件。`;
  if (job) openDraft("已更新帧文件。");
  useProject(attached);
  return true;
}, true);

async function loadSequenceUpload(token) {
  await withInput(async () => {
    let upload;
    try { upload = await takeSequenceUpload(token); }
    finally {
      const url = new URL(location.href);
      url.searchParams.delete("upload");
      history.replaceState(null, "", url);
    }
    const files = upload.files;
    selectUploadFiles("sources", files);
    $("source-meta").textContent = `已从首页接收 ${files.length} 个文件。`;
    if (new Set(files.map(file => file.name)).size !== files.length) throw Error("多份文件同名，请先给它们唯一名称。");

    const manifest = await findSequenceManifest(files, upload.manifestName);
    if (!manifest) return loadCurveFiles(files);
    $("manifest-options").open = true;
    selectUploadFiles("manifest", [manifest.file]);
    const sources = files.filter(file => file !== manifest.file);
    selectUploadFiles("sources", sources);
    return loadManifestFile(manifest.file, sources, manifest.payload);
  }, true);
  if (analysisSetup?.review.length || ["models", ...Object.keys(fitSettings)].some(id => $(id).hasAttribute("aria-invalid"))) {
    $("advanced-settings").open = true;
  }
  if (project?.frames.some(row => !frameInput(project, row).ready)) $("import-details").open = true;
}

button("template", () => save("sequence-manifest.json", {
  version: 1, axis: "temperature_K", elements: "Ni", input_kind: "gr", models: "catalog", nominal_step: 10,
  settings: {rmin: 2, rmax: 15}, frames: [
    {id: "scan_001", file: "scan_001.gr", order: 0, axis_value: 300},
    {id: "scan_002", file: "scan_002.gr", order: 1, axis_value: 310},
  ],
}));
button("image-template", () => save("detector-sequence-manifest.json", {
  version: 1, axis: "scan", elements: "Ni", input_kind: "detector", models: "catalog", settings: {rmin: 1.5, rmax: 10},
  integrations: {setup: {geometry_file: "geometry.json", background_geometry_basis: "exploratory", unit: "q_inv_a", npt: 1800, normalization_factor: 1, background_normalization_factor: 1}},
  reductions: {Ni: {axis: "q", axis_unit: "1/angstrom", composition: "Ni", density: 8.9, background_scale: 1, qmin: 1, qmax: 24, rmax: 20, rstep: 0.01, window: "none"}},
  frames: [{id: "scan_001", file: "sample.tif", order: 0, axis_value: 1, background: "blank.tif", geometry: "setup", reduction_id: "Ni", frame_index: 0}],
}));

async function submitSequence(method) {
  if (loading || submitting || active.has(status?.status) || !validateReady()) return;
  const settings = {...analysisSetup.settings, sequence_setup:{
    method, source:manualFields.size ? "含手动设置" : uploadMethod || analysisSetup.method,
    review:analysisSetup.review, peak_shape_defaults:analysisSetup.fallback?.filter(key => !manualFields.has(key)) || []}};
  for (const id of Object.keys(fitSettings)) if (!$(id).disabled) {
    if (!$(id).value || (["qdamp", "qbroad"].includes(id) && !manualFields.has(id) && analysisSetup.fallback?.includes(id))) delete settings[id];
    else settings[id] = $(id).valueAsNumber;
  }
  const payload = {...project, elements: $("elements").value.trim(), models: $("models").value, settings};
  submitting = true;
  validateReady();
  clearTimeout(timer);
  $("state").textContent = "正在提交新任务…";
  try {
    const response = await request(base, {method: "POST", headers: {"Content-Type": "application/json"}, body: JSON.stringify(payload)});
    await showJob(response.id);
  } catch (error) {
    if (job) poll(view).catch(failure => note(failure.message));
    else $("state").textContent = "任务尚未提交。";
    throw error;
  } finally {
    submitting = false;
    validateReady();
  }
}
button("run", () => submitSequence("手动提交"));

async function action(kind) {
  const key = job, token = view;
  if (!key || actionPending) return;
  actionPending = true;
  renderTask();
  try {
    await request(`${current(key)}/${kind}`, {method: "POST"});
    if (token === view) await poll(token);
  } finally {
    actionPending = false;
    if (token === view && status) renderTask();
  }
}

button("cancel", () => action("cancel"));
button("resume", () => action("resume"));

function resetResult(message) {
  view++;
  resultToken++;
  clearTimeout(timer);
  job = status = field = selected = frame = null;
  reportRevision = "";
  sequenceReport.clear();
  tableKey = intervalKey = "";
  $("state").textContent = message;
  $("rows-note").textContent = "任务提交后显示逐帧状态。";
  $("rows").replaceChildren();
  $("intervals").replaceChildren(el("p", "完成计算后汇总相邻帧的实测变化和拟合证据。", "section-help"));
  for (const id of ["progress", "job-recipe", "job-actions", "exports", "download", "qa-report", "zip-note", "results-table", "jump-results"]) $(id).hidden = true;
  $("cancel").disabled = $("resume").disabled = true;
  $("heat-mode").value = "raw";
  $("heat-range").value = "fit";
  $("frame-choice").replaceChildren(el("option", "无可用帧"));
  $("frame-choice").disabled = true;
  resetFit("单帧曲线与残差", "完成计算后选择实验帧。");
  drawHeat();
}

function resetFit(title, message) {
  frame = null;
  $("fit-title").textContent = title;
  $("fit-empty").textContent = message;
  $("model-choice").replaceChildren();
  $("model-choice").disabled = true;
  $("detail").textContent = "";
  $("frame-controls").hidden = $("frame-provenance").hidden = true;
  $("frame-provenance").open = false;
  drawFit();
}

function renderTask() {
  const rows = status.frames;
  const busy = active.has(status.status) || rows.some(row => active.has(row.status));
  const count = key => rows.filter(row => row.status === key).length;
  const state = `${names[status.status] || status.status} · 已计算 ${count("done")} / ${rows.length} · 失败 ${count("failed")} · 缺帧 ${count("missing")}`;
  const running = rows.find(row => row.status === "running");
  const message = running ? `${state} · 正在计算 ${running.id}` : state;
  if ($("state").textContent !== message) $("state").textContent = message;
  $("progress").hidden = false;
  $("progress").max = rows.length;
  $("progress").value = rows.filter(row => finished.has(row.status)).length;
  $("jump-results").hidden = false;
  $("job-actions").hidden = false;
  $("cancel").disabled = actionPending || !active.has(status.status);
  $("resume").disabled = actionPending || rows.some(row => row.status === "running") || active.has(status.status) ||
    !rows.some(row => ["failed", "cancelled", "queued"].includes(row.status));
  const recipe = status.recipe;
  const used = recipe?.settings;
  const setupMethod = used?.sequence_setup?.method;
  $("job-recipe").hidden = !recipe;
  $("job-recipe").textContent = recipe ? [setupMethod, recipe.elements, modelNames[recipe.models],
    used && `r ${used.rmin ?? "自动"}–${used.rmax ?? "自动"} Å`, used?.qmax > 0 && `Qmax ${used.qmax} Å⁻¹`].filter(Boolean).join(" · ") : "";
  const canExport = !busy && ["finished", "cancelled"].includes(status.status);
  $("download").hidden = $("zip-note").hidden = !canExport;
  $("download").href = `${current()}/zip`;
  $("download").download = `PDF-APP-sequence-${job.slice(0, 8)}.zip`;
  $("exports").hidden = $("qa-report").hidden = false;
  $("qa-report").href = current();
  $("qa-report").target = "_blank";
  $("qa-report").rel = "noopener";
  validateReady();
}

function rowLabel(row) { return `${row.id} · ${row.axis_value} ${status.unit}`; }

function selectFrame(order, focus = false) {
  if (focus) $("fit-title").focus({preventScroll: false});
  pick(order).catch(error => note(error.message));
}

function renderRows() {
  const rows = status.frames;
  const key = JSON.stringify(rows.map(row => [row.order, row.status, row.attempts, row.best_single, row.best_pair, row.error]));
  if (key !== tableKey) {
    tableKey = key;
    const nodes = rows.map(row => {
      const tr = el("tr");
      tr.dataset.order = row.order;
      const cell = el("td");
      if (row.status === "done") {
        const b = el("button", rowLabel(row), "seq-frame-button");
        b.onclick = () => selectFrame(row.order, true);
        cell.append(b);
      } else cell.textContent = rowLabel(row);
      const state = el("td", names[row.status] || row.status);
      if (row.error) state.append(el("small", row.error.message || row.error.code, "seq-frame-error"));
      if (row.experiment) state.append(el("small", experimentLabel(row.experiment), "seq-file-name"));
      const single = row.best_single ? `${phase(row.best_single)} / ${rwLabel(row.rw_single)}` : "—";
      const pair = row.best_pair ? `${phase(row.best_pair)} / ${rwLabel(row.rw_pair)}` : "—";
      tr.append(el("td", row.order), cell, state, el("td", single), el("td", pair));
      return tr;
    });
    $("rows").replaceChildren(...nodes);
    const done = rows.filter(row => row.status === "done");
    const opts = done.map(row => new Option(rowLabel(row), row.order));
    $("frame-choice").replaceChildren(...(opts.length ? opts : [new Option("无可用帧", "")]));
    $("frame-choice").disabled = !done.length;
  }
  for (const row of $("rows").rows) row.setAttribute("aria-selected", String(Number(row.dataset.order) === selected));
  if (selected !== null) $("frame-choice").value = selected;
  $("results-table").hidden = !rows.length;
  $("rows-note").textContent = "Rw 仅用于比较同一帧、同拟合条件下的模型。探索级排名不能用于判定物相或含量。";
}

function renderIntervals() {
  const {gaps = [], context_changes: contexts = [], observed_change_intervals: observed = [], rank_switches: ranks = [], candidate_intervals: candidates = []} = status;
  const validOrders = new Set(status.frames.filter(row => row.status === "done").map(row => row.order));
  const key = JSON.stringify([gaps, contexts, observed, ranks, candidates, [...validOrders], status.status]);
  if (intervalKey === key) return;
  intervalKey = key;
  const box = $("intervals");
  box.replaceChildren();
  const add = (interval, kind, label, details) => {
    const {left, right, from = interval.lo, to = interval.hi} = interval;
    const card = el("article", undefined, "seq-interval");
    card.dataset.kind = kind;
    const head = el("div", undefined, "seq-charthead");
    head.append(el("strong", label), el("span", `${from}–${to} ${status.unit}`));
    card.append(head, el("p", details, "section-help"));
    const links = el("div", undefined, "seq-actions");
    for (const order of [left, right]) {
      if (!validOrders.has(order)) continue;
      const button = el("button", `查看序号 ${order}`, "secondary");
      button.onclick = () => selectFrame(order, true);
      links.append(button);
    }
    if (links.childElementCount) card.append(links);
    box.append(card);
  };
  for (const item of observed) {
    const metric = Number.isFinite(item.rate_per_K) && Number.isFinite(item.rate_threshold)
      ? `形状变化率 ${item.rate_per_K.toPrecision(3)} 1/K，筛查阈值 ${item.rate_threshold.toPrecision(3)} 1/K。` : "";
    if (item.method === "sparse_two_windows") {
      add(item, "measured", "五帧序列的实测 PDF 形状变化候选",
        `${sparseShapeEvidence(item)}需结合衍射或热学证据确认相变。`);
    } else {
      add(item, "measured", "实测 PDF 形状变化加快", `${metric}需结合衍射或热学证据确认相变。`);
    }
  }
  for (const item of ranks) add(item, "model", "单相拟合排名改变", `${phase(item.previous)} → ${phase(item.current)}。依据相邻帧的最佳单相 Rw。`);
  for (const item of candidates) add(item, "model", "双相拟合支持改变", `${phase(item.previous) === "—" ? "证据不足" : phase(item.previous)} → ${phase(item.current) === "—" ? "证据不足" : phase(item.current)}。仅限当前候选库。`);
  for (const item of contexts) add(item, "context", "采集或处理条件改变", item.fields.map(key => contextNames[key] || key).join("、") + "。跨配置差分已停用。");
  for (const item of gaps) add(item, "gap", "采集间断", `${item.reason}，保留间断。`);
  if (!box.childElementCount) box.append(el("p", active.has(status.status) ? "任务进行中，暂未发现可报告区间。" : "当前数据和配置下无可报告区间。实测形状筛查用于符合采样要求的温度序列。", "section-help"));
  else if (!observed.length && !active.has(status.status)) box.append(el("p",
    status.recipe?.axis === "temperature_K" ? "实测 PDF 形状筛查未报告区间。" : "当前条件轴未执行自动实测形状变化筛查。可从热图核查变化。", "section-help"));
  for (const warning of status.recipe?.settings?.sequence_setup?.review || []) {
    box.append(el("p", warning, "section-help"));
  }
  box.append(el("p", "各帧独立计算。探索级排名不能用于判定物相或含量。拟合支持和排名取决于给定模型库与拟合范围，质量分数尚无独立校准。", "section-help"));
}

const reportNumber = value => Number.isFinite(value) ? String(Number(value.toPrecision(7))) : "—";
function sparseShapeEvidence(item) {
  return `1.5–10 Å 与 10–20 Å 的形状变化率分别为 ${reportNumber(item.rate_per_K)} 和 ${reportNumber(item.long_rate_per_K)} K⁻¹，筛查阈值分别为 ${reportNumber(item.rate_threshold)} 和 ${reportNumber(item.long_rate_threshold)} K⁻¹。`;
}

const reportPairs = pairs => pairs.filter(([, value]) => value != null && value !== "");
const reportCondition = (row, unit) => `${row.axis_value} ${unit}`;
const reportInterval = (item, unit) => `${item.from ?? item.lo}–${item.to ?? item.hi} ${unit}`;

function reportFitParameters(settings, prefix = "") {
  const qmax = settings.qmax;
  return reportPairs([
    [`${prefix}拟合区间（Å）`, Number.isFinite(settings.effective_rmin ?? settings.rmin) && Number.isFinite(settings.rmax)
      ? `${reportNumber(settings.effective_rmin ?? settings.rmin)}–${reportNumber(settings.rmax)}` : null],
    ["r 网格步长（Å）", Number.isFinite(settings.rstep) ? reportNumber(settings.rstep) : null],
    ["Qmax（Å⁻¹）", qmax === 0 ? "0（无附加截断）" : qmax],
    ["Qdamp（Å⁻¹）", settings.qdamp], ["Qbroad（Å⁻¹）", settings.qbroad], ["δ₂（Å²）", settings.delta2],
    ["加权", settings.weighting], ["窗函数", settings.window],
    ["Soper–Lorch 窗宽（Å）", settings.soper_lorch_width],
    ["PDF 定义", settings.pdf_convention === "gr" ? "G(r)" : settings.pdf_convention],
  ]);
}

function sequenceHeatFigure(data, heatmap) {
  if (!heatmap?.r?.length) return null;
  const {rmin, rmax} = data.recipe?.settings || {};
  const start = heatmap.r.findIndex(value => value >= rmin);
  const beyond = heatmap.r.findIndex(value => value > rmax);
  const end = beyond < 0 && Number.isFinite(rmax) ? heatmap.r.length : beyond;
  const focused = start >= 0 && end - start >= 20;
  const first = focused ? start : 0;
  const stop = focused ? end : heatmap.r.length;
  const gaps = new Set((data.gaps || []).filter(item => /采集序号间断|超过预期步长/.test(item.reason))
    .map(item => `${item.left}:${item.right}`));
  const rows = [];
  data.frames.forEach((row, index) => {
    const previous = data.frames[index - 1];
    if (previous && gaps.has(`${previous.order}:${row.order}`)) rows.push({label: "采集间断", values: null});
    const values = row.status === "done" ? heatmap.rows?.[row.order] : null;
    rows.push({label: reportCondition(row, data.unit), values: values?.slice(first, stop) || null});
  });
  const r = heatmap.r.slice(first, stop);
  const range = `${reportNumber(r[0])}–${reportNumber(r.at(-1))} Å`;
  return PdfReport.heat({
    title: "实测 G(r) 序列热图", r, rows, unit: heatmap.units || "Å⁻²",
    caption: `${focused ? "共同实测网格内的任务拟合窗口" : "共同实测全程"} ${range}。从上到下为采集顺序，灰色表示没有有效帧或采集间断。线性插值仅用于显示。`,
  });
}

function sequenceFrameStage(data, row, result, error) {
  const title = `代表帧 · ${reportCondition(row, data.unit)} · ${row.id}`;
  if (!result) return {title, evidence: [`帧详情读取失败。 ${error || "当前无可读曲线。"}`]};
  const comparison = result.comparison || {};
  const diagnostic = comparison.diagnostics || {};
  const modelId = comparison.best_single;
  const fit = result.fits?.[modelId];
  const single = comparison.single?.find(item => item.id === modelId);
  const rows = fit?.length ? fit : result.observed;
  const columns = [[1, "实验 G(r)", "#245447"]];
  if (fit?.length) columns.push([2, "最佳单相拟合", "#bb542b"], [3, "残差（实验 − 拟合）", "#506caa"]);
  const figures = rows?.length ? [PdfReport.line({
    title: fit?.length ? "实验、拟合与残差" : "实验 G(r)",
    x: "r（Å）", y: "G(r)（Å⁻²）", zeroLine: true,
    series: columns.map(([column, label, color]) => ({label, color,
      points: rows.filter(point => Number.isFinite(point[0]) && Number.isFinite(point[column]))
        .map(point => [point[0], point[column]])})),
    caption: fit?.length ? `最佳单相候选 ${phase(modelId)}，加权 Rw ${rwLabel(single?.rw ?? row.rw_single)}。曲线使用该帧的实际拟合网格。`
      : "该帧当前仅有实验曲线。",
  })] : [];
  const reduction = result.reduction;
  const integration = result.integration?.settings;
  const geometry = integration?.background_geometry_basis;
  return {
    title, figures,
    parameters: reportPairs([
      ["原始文件", row.file], ["原始文件 SHA-256", row.sha256], ["采集开始", row.time_start],
      ["输入条件与限制", experimentLabel(result.experiment)],
      ["单相模型", single && `${phase(single.id)} · ${single.spacegroup || single.name || single.id}`],
      ["结构来源", single?.source_url], ["结构 SHA-256", single?.sha256],
      ["候选库版本", comparison.catalog_version], ["候选库 SHA-256", comparison.catalog_sha256 || row.catalog_sha256],
      ...reportFitParameters(diagnostic.settings || {}, "实际"),
      ["积分几何标识", row.geometry], ["积分分箱数", integration?.npt],
      ["本底同几何依据", geometry === "experiment_record" ? "实验记录" : geometry === "exploratory" ? "探索性假设" : null],
      ["本底文件", row.background], ["本底倍率", reduction?.settings?.background_scale],
      ["归约配方标识", row.reduction_id], ["归约引擎", reduction?.engine],
      ["归约 G(r) SHA-256", reduction?.gr_sha256],
    ]),
    evidence: [...new Set([comparison.adequacy?.message, diagnostic.summary_cn, comparison.weight_fraction?.reason].filter(Boolean))],
  };
}

function sequenceEvidenceStages(data, heatmap) {
  const {observed_change_intervals: observed = [], rank_switches: ranks = [], candidate_intervals: pairs = [],
    gaps = [], context_changes: contexts = [], recipe = {}, unit, frames} = data;
  const visual = sequenceHeatFigure(data, heatmap);
  const measured = observed.map(item => {
    const metric = Number.isFinite(item.rate_per_K) && Number.isFinite(item.rate_threshold)
      ? ` · 形状变化率 ${reportNumber(item.rate_per_K)} K⁻¹，阈值 ${reportNumber(item.rate_threshold)} K⁻¹` : "";
    return item.method === "sparse_two_windows"
      ? `${reportInterval(item, unit)} 出现五帧序列的实测 PDF 形状变化候选。${sparseShapeEvidence(item)}`
      : `${reportInterval(item, unit)} 的实测 PDF 形状变化加快${metric}。`;
  });
  if (!measured.length) measured.push(recipe.axis === "temperature_K"
    ? "本次任务未报告达到筛查阈值的实测 PDF 形状变化区间。筛查要求连续单向温度采样及有效 r 覆盖。"
    : "当前条件轴未执行实测 PDF 形状变化率筛查。热图和代表帧可用于独立核查。");
  if (!visual) measured.push(heatmap?.reason || "共同实测热图当前无法读取，可核查代表帧曲线。");
  const modelEvidence = ranks.map(item => `${reportInterval(item, unit)} 单相最佳 Rw 排名由${phase(item.previous)}变为${phase(item.current)}。`);
  if (!ranks.length) modelEvidence.push("本次任务未报告相邻有效帧的单相拟合排名改变。");
  const supported = frames.filter(row => row.status === "done" && row.supported_pair).length;
  const eligible = frames.filter(row => row.status === "done" && row.pair_eligible).length;
  modelEvidence.push(`${supported} 帧通过当前候选库内的双相支持筛查，${eligible} 帧具备双相对照资格。`);
  for (const item of pairs) modelEvidence.push(`${reportInterval(item, unit)} 双相筛查由${item.previous ? phase(item.previous) : "证据不足"}变为${item.current ? phase(item.current) : "证据不足"}。`);
  return [
    {title: "实测 G(r) 与采集连续性", figures: visual ? [visual] : [], evidence: measured,
      findings: [
        ...gaps.map(item => `${reportInterval(item, unit)} · ${item.reason}。`),
        ...contexts.map(item => `${reportInterval(item, unit)} · ${item.fields.map(key => contextNames[key] || key).join("、")}改变，停用跨配置差分。`),
      ]},
    {title: "候选拟合与逐帧结果", evidence: modelEvidence,
      findings: ["各帧独立拟合。排名及双相支持取决于候选模型、拟合范围和筛查阈值。"],
      tables: [{
        title: "按采集序号排列的逐帧结果",
        columns: ["序号", `实验条件（${unit}）`, "帧", "状态", "最佳单相 / Rw", "最佳双相对照 / Rw", "通过筛查的双相"],
        rows: frames.map(row => [
          row.order, row.axis_value, row.id,
          [names[row.status] || row.status, row.error?.message || row.error?.code].filter(Boolean).join(" · "),
          row.status === "done" && row.best_single ? `${phase(row.best_single)} / ${rwLabel(row.rw_single)}` : "—",
          row.status === "done" && row.best_pair ? `${phase(row.best_pair)} / ${rwLabel(row.rw_pair)}` : "—",
          row.status === "done" && row.supported_pair ? phase(row.supported_pair) : "—",
        ]),
      }]},
  ];
}

function sequenceReportRevision(data, done, busy) {
  if (busy || !done.length || !["finished", "cancelled"].includes(data.status)) return "";
  return JSON.stringify([data.id || job, data.status, data.frames.map(row => [row.order, row.status, row.attempts])]);
}

function publishSequenceReport(data, done, revision) {
  if (!revision || reportRevision === revision) return;
  reportRevision = revision;
  const key = job;
  const cachedHeat = field?.doneCount === done.length ? field : null;
  const valid = new Map(done.map(row => [row.order, row]));
  const firstSwitch = data.rank_switches?.find(item => valid.has(item.left) && valid.has(item.right));
  const firstMeasured = data.observed_change_intervals?.find(item => valid.has(item.left) && valid.has(item.right));
  const representativeInterval = firstSwitch || firstMeasured;
  const representatives = representativeInterval
    ? [valid.get(representativeInterval.left), valid.get(representativeInterval.right)]
    : [done.find(row => row.best_single && !row.restricted_periodicity) || done.find(row => row.best_single) || done[0]];
  const count = state => data.frames.filter(row => row.status === state).length;
  const completed = `已计算 ${done.length}/${data.frames.length} 帧`;
  const counts = `${completed}，失败 ${count("failed")} 帧，缺帧 ${count("missing")} 帧，取消 ${count("cancelled")} 帧。`;
  const restricted = done.filter(row => row.experiment?.level === "explore");
  const observedOnly = restricted.filter(row => row.experiment.skip_fit);
  const overview = firstSwitch
    ? `${completed}，在 ${reportInterval(firstSwitch, data.unit)} 记录到单相拟合排名改变。`
    : firstMeasured
      ? `${completed}，在 ${reportInterval(firstMeasured, data.unit)} 发现实测 PDF 形状变化候选。`
      : observedOnly.length === done.length ? `${completed}，仅展示实测曲线，未运行模型比较。`
      : `${completed}，可查看实测序列及逐帧拟合证据。`;
  const relevant = () => job === key && reportRevision === revision;
  sequenceReport.publish({
    overview,
    build: async () => {
      if (!relevant()) throw Error("当前任务已切换，请重新查看分析报告。");
      const heatRequest = cachedHeat ? Promise.resolve(cachedHeat)
        : request(`${current(key)}/heatmap`).catch(error => ({reason: `热图读取失败。 ${error.message}`}));
      const frameRequests = Promise.allSettled(representatives.map(row =>
        selected === row.order && frame ? Promise.resolve(frame) : request(`${current(key)}/frames/${row.order}`)));
      const [heatmap, details] = await Promise.all([heatRequest, frameRequests]);
      if (!relevant()) throw Error("任务结果已更新，请重新查看分析报告。");
      const recipe = data.recipe || {};
      const settings = recipe.settings || {};
      const setup = settings.sequence_setup;
      return {
        title: "原位序列 PDF 分析报告",
        downloadName: `PDF-APP-序列-${key.slice(0,8)}-分析报告`,
        meta: reportPairs([["任务编号", key], ["任务状态", names[data.status]], ["软件版本", data.version],
          ["输入", kinds[recipe.input_kind]], ["实验条件单位", data.unit], ["元素", recipe.elements]]),
        summary: [counts,
          ...(restricted.length ? [`${restricted.length} 帧仅供探索，不能判定物相或含量。其中 ${observedOnly.length} 帧只展示实测曲线，未运行模型比较。`] : []),
          ...(firstSwitch ? [`${reportInterval(firstSwitch, data.unit)} 出现单相拟合排名变化。`] : []),
          "候选晶相身份仍需独立结构证据。相变需结合独立衍射或热学证据核实，质量分数尚无独立校准。"],
        stages: [
          {title: "序列数据与任务配方",
            parameters: reportPairs([
              ["任务提交方式", setup?.method], ["设置来源", setup?.source], ["候选模型范围", modelNames[recipe.models]],
              ["预期采集步长", Number.isFinite(recipe.nominal_step) ? `${recipe.nominal_step} ${data.unit}` : null],
              ...reportFitParameters(settings, "提交"),
            ]),
            evidence: Array.isArray(setup?.review) ? setup.review.filter(message => typeof message === "string") : [],
            findings: [
              ...restricted.map(row => `${row.id} · ${experimentLabel(row.experiment)}`),
              ...(recipe.input_kind === "gr" ? [] : ["逐帧归约的 Qmax 与窗函数会进入对应帧拟合，实际值见代表帧。"]),
              ...(Array.isArray(setup?.peak_shape_defaults) && setup.peak_shape_defaults.length
                ? [`${setup.peak_shape_defaults.join("、")} 使用初筛默认值。`] : []),
            ]},
          ...sequenceEvidenceStages(data, heatmap),
          ...representatives.map((row, index) => {
            const item = details[index];
            return item.status === "fulfilled" ? sequenceFrameStage(data, row, item.value)
              : sequenceFrameStage(data, row, null, item.reason?.message);
          }),
        ],
      };
    },
  });
}

async function showJob(key) {
  resetResult("正在读取任务…");
  job = key;
  history.replaceState(null, "", `${location.pathname}${location.search}#${key}`);
  await poll(view);
}

async function poll(token) {
  clearTimeout(timer);
  if (token !== view) return;
  const data = await request(current());
  if (token !== view) return;
  status = data;
  renderTask();
  renderRows();
  renderIntervals();
  const done = data.frames.filter(row => row.status === "done");
  const busy = active.has(data.status) || data.frames.some(row => row.status === "running");
  const revision = sequenceReportRevision(data, done, busy);
  if (reportRevision && reportRevision !== revision) {
    reportRevision = "";
    sequenceReport.clear();
  }
  try {
    if (done.length && (!field || field.doneCount !== done.length)) {
      const heatmap = await request(`${current()}/heatmap`);
      if (token !== view) return;
      field = {...heatmap, doneCount: done.length};
    }
    drawHeat();
    if (done.length && selected === null) await pick(done[0].order);
  } finally {
    if (token === view && status === data) {
      publishSequenceReport(data, done, revision);
      if (busy) timer = setTimeout(() => poll(token).catch(error => note(error.message)), 1100);
    }
  }
}

function choiceOptions(result) {
  const options = [new Option("仅实验 G(r)", "")];
  for (const id of Object.keys(result.fits || {})) {
    const kind = id === result.comparison.best_single ? "最佳单相" : "双相对照";
    options.push(new Option(`${kind} · ${phase(id)}`, id));
  }
  $("model-choice").replaceChildren(...options);
  $("model-choice").disabled = options.length === 1;
  $("model-choice").value = result.fits?.[result.comparison.best_single] ? result.comparison.best_single : options[1]?.value || "";
}

function frameMeta() {
  const row = status.frames.find(item => item.order === selected);
  const comparison = frame.comparison;
  const used = comparison.diagnostics?.settings;
  const chosen = [...(comparison.single || []), ...(comparison.pairs || [])].find(item => item.id === $("model-choice").value);
  $("fit-rw").textContent = Number.isFinite(chosen?.rw) ? `Rw ${rwLabel(chosen.rw)}` : "实验曲线";
  const entries = [
    ["输入文件", row.file], ["原始文件 SHA-256", row.sha256],
    ["输入条件与限制", experimentLabel(frame.experiment)],
    ["模型库", comparison.catalog_version], ["候选库 SHA-256", comparison.catalog_sha256],
    ["当前模型标识", chosen?.id],
    ["实际拟合设置", used && `r ${used.effective_rmin ?? used.rmin}–${used.rmax} Å · Qmax ${used.qmax} 1/Å · ${used.weighting}`],
    ["质量分数限制", comparison.weight_fraction?.reason],
  ];
  if (frame.integration?.settings) {
    const {npt, background_geometry_basis: basis} = frame.integration.settings;
    entries.push(["积分几何", `实际积分 ${npt} 个分箱 · 同几何依据为${basis === "experiment_record" ? "实验记录" : "探索性假设"}`]);
  }
  if (frame.reduction?.settings) entries.push(["归约本底", `本底倍率 ${frame.reduction.settings.background_scale}`]);
  $("frame-meta").replaceChildren(...entries.filter(([, value]) => value).map(([key, value]) => {
    const item = el("div");
    item.append(el("dt", key), el("dd", value));
    return item;
  }));
  $("frame-qa").href = `${current()}/frames/${selected}`;
  $("frame-qa").target = "_blank";
  $("frame-qa").rel = "noopener";
}

async function pick(order) {
  const ticket = ++resultToken, key = job;
  selected = order;
  resetFit("正在载入所选帧…", "正在读取实验曲线…");
  renderRows();
  drawHeat();
  let result;
  try { result = await request(`${current(key)}/frames/${order}`); }
  catch (error) {
    if (ticket !== resultToken || key !== job) return;
    resetFit("所选帧加载失败", "可重新选择帧以重试。");
    throw error;
  }
  if (ticket !== resultToken || key !== job) return;
  frame = result;
  $("fit-title").textContent = rowLabel(status.frames.find(row => row.order === order));
  choiceOptions(result);
  const {adequacy, diagnostics} = result.comparison;
  $("detail").textContent = [...new Set([...(result.experiment?.warnings || []), adequacy?.message, diagnostics?.summary_cn].filter(Boolean))].join("\n");
  $("frame-controls").hidden = $("frame-provenance").hidden = false;
  frameMeta();
  drawFit();
}

const chartInset = {left: 56, right: 15, top: 24, bottom: 43};

function setup(id) {
  const canvas = $(id), width = canvas.clientWidth, height = canvas.clientHeight;
  const ratio = window.devicePixelRatio || 1;
  canvas.width = Math.round(width * ratio);
  canvas.height = Math.round(height * ratio);
  const ctx = canvas.getContext("2d");
  ctx.scale(ratio, ratio);
  ctx.font = "12px sans-serif";
  const {left, right, top, bottom} = chartInset;
  return {ctx, left, top, width: width - left - right, height: height - top - bottom};
}

function horizontalAxis(ctx, left, width, bottom, lower, upper) {
  ctx.textAlign = "center";
  ctx.fillStyle = "#365246";
  ctx.strokeStyle = "#a8bcb0";
  ctx.beginPath();
  ctx.moveTo(left, bottom);
  ctx.lineTo(left + width, bottom);
  const ticks = width >= 360 ? 5 : 3;
  for (let i = 0; i <= ticks; i++) {
    const x = left + (width * i) / ticks;
    ctx.moveTo(x, bottom);
    ctx.lineTo(x, bottom + 5);
    ctx.fillText((lower + ((upper - lower) * i) / ticks).toFixed(1), x, bottom + 19);
  }
  ctx.stroke();
  ctx.fillText("r / Å", left + width / 2, bottom + 36);
  ctx.textAlign = "left";
}

function drawHeat() {
  const ready = Boolean(field?.r?.length && status);
  $("heat").hidden = $("heat-scale").hidden = !ready;
  $("heat-empty").hidden = ready;
  $("heat-mode").disabled = $("heat-range").disabled = !ready;
  plottedRows = [];
  if (!ready) {
    $("heat-empty").textContent = field?.reason || (status && !active.has(status.status) ? "本次任务没有有效热图。可在逐帧结果中检查状态。" : "整组计算后显示热图。");
    $("heatnote").textContent = "热图色标在整组内共享。";
    return;
  }
  const {ctx, left, top, width, height} = setup("heat");
  const {gaps = [], context_changes: contexts = []} = status;
  for (const row of status.frames) {
    const last = plottedRows.at(-1);
    if (last && (row.order !== last.order + 1 || gaps.some(g => g.left === last.order && g.right === row.order && g.reason.includes("超过")))) plottedRows.push({gap: true});
    plottedRows.push(row);
  }
  const diffOption = $("heat-mode").querySelector('[value="diff"]');
  diffOption.disabled = contexts.length > 0;
  if (diffOption.disabled) $("heat-mode").value = "raw";
  const diff = $("heat-mode").value === "diff";
  const first = status.frames.find(row => field.rows[row.order]);
  const ref = first ? field.rows[first.order] : null;
  const used = status.recipe?.settings || {};
  const lower = field.r.findIndex(r => r >= used.rmin);
  const upper = field.r.findIndex(r => r > used.rmax);
  const end = upper === -1 && Number.isFinite(used.rmax) ? field.r.length : upper;
  const canFocus = lower >= 0 && end - lower >= 20;
  $("heat-range").querySelector('[value="fit"]').disabled = !canFocus;
  if (!canFocus) $("heat-range").value = "full";
  const focus = $("heat-range").value === "fit";
  const start = focus ? lower : 0, stop = focus ? end : field.r.length;
  const grid = Object.fromEntries(Object.entries(field.rows).map(([key, values]) => {
    const slice = values.slice(start, stop);
    return [key, diff && ref ? slice.map((value, index) => value - ref[start + index]) : slice];
  }));
  const limit = Math.max(0, ...Object.values(grid).map(values => Math.max(...values.map(Math.abs))));
  const rowHeight = height / plottedRows.length;
  const labelStep = Math.max(1, Math.ceil(plottedRows.length / 8));
  ctx.fillStyle = "#26483d";
  ctx.fillText(status.unit, 6, 17);
  plottedRows.forEach((row, i) => {
    const y = top + i * rowHeight, values = grid[row.order];
    if (values) {
      for (let x = 0; x < Math.ceil(width); x++) {
        const value = values[Math.min(values.length - 1, Math.floor(x / width * values.length))] / (limit || 1);
        const magnitude = Math.min(1, Math.abs(value)), endpoint = value < 0 ? [42, 87, 153] : [179, 61, 41];
        ctx.fillStyle = `rgb(${endpoint.map(color => Math.round(248 + (color - 248) * magnitude)).join(",")})`;
        ctx.fillRect(left + x, y, 1, rowHeight + .25);
      }
    } else {
      ctx.fillStyle = active.has(row.status) ? "#e3eae6" : "#bcc5c0";
      ctx.fillRect(left, y, width, rowHeight);
      ctx.fillStyle = "#304d43";
      if (rowHeight >= 13) ctx.fillText(row.gap ? "采集间断" : names[row.status] || "缺口", left + 5, y + Math.min(rowHeight, 12));
    }
    if (!row.gap && i % labelStep === 0) {
      ctx.fillStyle = "#26483d";
      ctx.fillText(String(row.axis_value), 4, y + Math.min(rowHeight, 12), left - 9);
    }
    if (row.order === selected) {
      ctx.strokeStyle = "#153b29";
      ctx.lineWidth = 1.5;
      ctx.strokeRect(left, y, width, rowHeight);
      ctx.lineWidth = 1;
    }
  });
  horizontalAxis(ctx, left, width, top + height, field.r[start], field.r[stop - 1]);
  $("limits").textContent = `蓝 −${limit.toFixed(2)} / 0 / 红 +${limit.toFixed(2)} 1/Å²`;
  const detail = diff && first ? ` ΔG(r) 逐点减去 ${first.id} 的实验信号。` : "";
  $("heatnote").textContent = `${focus ? "显示共同拟合区间。" : "显示共同实测全程。"}从上到下为采集顺序（${status.unit}），点击热图可核查单帧。${detail}${diffOption.disabled ? " 采集或处理条件改变，已停用跨配置差分。" : ""}`;
}

function drawFit() {
  const key = $("model-choice").value;
  const rows = frame?.fits?.[key] || frame?.observed;
  $("fit").hidden = !rows?.length;
  $("fit-empty").hidden = Boolean(rows?.length);
  if (!rows?.length) return;
  const {ctx, left, top, width, height} = setup("fit");
  const columns = rows[0].length === 4 ? [[1, "#163b33", "实验"], [2, "#be5229", "拟合"], [3, "#526eaf", "残差"]] : [[1, "#163b33", "实验"]];
  let lower = 0, upper = 0;
  for (const row of rows) for (const [col] of columns) {
    lower = Math.min(lower, row[col]);
    upper = Math.max(upper, row[col]);
  }
  const firstR = rows[0][0], lastR = rows.at(-1)[0], bottom = top + height;
  const y = value => bottom - ((value - lower) / (upper - lower || 1)) * height;
  ctx.fillStyle = "#365246";
  ctx.fillText("G(r) (1/Å²)", 5, 16);
  for (const level of new Set([lower, 0, upper])) {
    const yy = y(level);
    ctx.strokeStyle = "#d3dfd7";
    ctx.beginPath();
    ctx.moveTo(left, yy);
    ctx.lineTo(left + width, yy);
    ctx.stroke();
    ctx.fillText(level.toFixed(1), 5, yy + 4);
  }
  columns.forEach(([col, color, label], index) => {
    ctx.strokeStyle = ctx.fillStyle = color;
    const labelX = left + 22 + index * 51;
    ctx.fillRect(labelX, 12, 10, 2);
    ctx.fillText(label, labelX + 13, 16);
    ctx.beginPath();
    rows.forEach((row, i) => {
      const x = left + ((row[0] - firstR) / (lastR - firstR || 1)) * width;
      if (i === 0) ctx.moveTo(x, y(row[col]));
      else ctx.lineTo(x, y(row[col]));
    });
    ctx.stroke();
  });
  horizontalAxis(ctx, left, width, bottom, firstR, lastR);
}

$("heat").onclick = event => {
  if (!plottedRows.length) return;
  const bounds = event.currentTarget.getBoundingClientRect();
  const {left, right, top, bottom} = chartInset;
  const x = event.clientX - bounds.left, y = event.clientY - bounds.top;
  if (x < left || x > bounds.width - right || y < top || y >= bounds.height - bottom) return;
  const index = Math.floor(((y - top) / (bounds.height - top - bottom)) * plottedRows.length);
  const row = plottedRows[index];
  if (row?.status === "done" && field?.rows[row.order]) selectFrame(row.order);
};
$("heat-mode").onchange = drawHeat;
$("heat-range").onchange = drawHeat;
$("jump-results").onclick = () => {
  $("heat-heading").scrollIntoView({block: "start"});
  $("heat-heading").focus({preventScroll: true});
};
$("frame-choice").onchange = () => selectFrame(Number($("frame-choice").value));
$("model-choice").onchange = () => { if (frame) { frameMeta(); drawFit(); } };
new ResizeObserver(() => { drawHeat(); drawFit(); }).observe($("results"));

function readJobLink() {
  const key = location.hash.slice(1);
  if (!/^[a-f0-9]{32}$/.test(key)) return false;
  if (job !== key) {
    note();
    showJob(key).catch(error => {
      if (job !== key) return;
      $("state").textContent = "任务暂无法读取。";
      note(error.message);
    });
  }
  return true;
}
window.addEventListener("hashchange", readJobLink);
if (!readJobLink()) {
  const params = new URLSearchParams(location.search);
  if (params.has("upload")) loadSequenceUpload(params.get("upload"));
  else if (params.get("demo") === "srfe") loadSequenceExample();
}
