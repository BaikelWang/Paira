'use strict';

// These recipes were replayed against the original paired measurements.
// A recipe only applies when both normalized file hashes match.
const REDUCTION_RECIPES = [
  {
    id: 'ni-raw', label: '镍 · SPring-8 BL04B2',
    sample: '1c731c69bda13213552e803cd8fef504dcedcca65e38859d360214cb8fe56fda',
    background: 'bcadef6bf122e04bf95b6a29bad43381eed0b6d90d3a7163120913f317c0a276',
    config: { axis: 'two_theta', axis_unit: 'degrees', wavelength: 0.10991506953297896,
      composition: 'Ni', density: 8.900292274138076, background_scale: 1,
      qmin: 1, qmax: 22.7, rmax: 20, rstep: 0.01, window: 'none' }
  },
  {
    id: 'glass', label: '硅玻璃 · Glassure',
    sample: 'bd9261bffb3f42cc9190f62c3c9f79dcd46ec12a014e79f77804064f638f5a24',
    background: '66c32b59626fbb04f4b8446c7227a3d2b64a7376319a372400407a98bf576e90',
    config: { axis: 'q', axis_unit: '1/angstrom', composition: 'SiO2', density: 2.9,
      background_scale: 1, qmin: 1, qmax: 17, rmax: 20, rstep: 0.02, window: 'none' }
  }
];

const patternCache = new WeakMap();

function readPatternMetadata(file) {
  if (patternCache.has(file)) return patternCache.get(file);
  const rows = [];
  const fields = new Map();
  let columns = '';
  let invalid = false;
  let chiDegrees = false;
  let declaredPoints = null;
  for (const line of file.text.split(/\r?\n/)) {
    if (!rows.length) {
      const assignment = line.match(/^\s*(?:(?:#+|;|!)\s*)?([a-z][a-z_0-9]*)\s*=\s*([^#;\r\n]+)/i);
      if (assignment) {
        const key = assignment[1].toLowerCase();
        if (!fields.has(key)) fields.set(key,new Set());
        fields.get(key).add(assignment[2].trim());
      }
      columns = line.match(/^\s*#+\s*L\s+(.+)$/i)?.[1] || columns;
    }
    const data = line.split('#',1)[0].trim();
    if (!data || /^(?:;|\/\/|!)/.test(data)) continue;
    if (!rows.length && /^2[- ]?theta\s+angle\s+\(degrees?\)$/i.test(data)) {
      chiDegrees = true;
      continue;
    }
    if (!rows.length && chiDegrees && declaredPoints===null && /^[1-9][0-9]{0,7}$/.test(data)) {
      declaredPoints = Number(data);
      continue;
    }
    const tokens = data.includes(',') ? data.split(',').map(token => token.trim()) : data.split(/\s+/);
    const numbers = tokens.map(token => /^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[ed][+-]?\d+)?$/i.test(token)
      ? Number(token.replace(/[dD]/,'e')) : NaN);
    if (!Number.isFinite(numbers[0]) && !rows.length) continue;
    if (numbers.length < 2 || numbers.length > 3 || !numbers.every(Number.isFinite) ||
        numbers[2] < 0 || (rows.length && rows[0].length !== numbers.length)) {
      invalid = true;
      continue;
    }
    rows.push(numbers);
  }
  if (rows.length > 1 && rows[0][0] > rows.at(-1)[0]) rows.reverse();
  const countMismatch = declaredPoints !== null && declaredPoints !== rows.length;
  const valid = !invalid && !countMismatch && rows.length >= 3 && rows.every((row, i) => i === 0 || row[0] > rows[i-1][0])
    && rows[0][0] >= 0 && rows.some(row => row[1] > 0);
  const value = key => fields.get(key)?.size === 1 ? fields.get(key).values().next().value : '';
  const number = key => {
    const input = value(key);
    return /^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i.test(input) &&
      Number.isFinite(Number(input)) ? Number(input) : null;
  };
  const format = value('dataformat').toLowerCase();
  const unit = value('axis_unit').replace(/\s+/g,'').toLowerCase();
  const axisName = value('axis').toLowerCase();
  const header = columns.replace(/\s+/g,'').toLowerCase();
  const q = format === 'qa' || (axisName === 'q' && ['1/angstrom','1/å','å^-1','a^-1'].includes(unit))
    || /^q\((?:1\/[aå]|[aå]\^-1|[aå]⁻¹)\)/i.test(header);
  const tt = chiDegrees || format === 'twotheta' || (axisName === 'two_theta' && ['degrees','deg','°'].includes(unit))
    || /^(?:2theta|2θ)\((?:deg|degrees|°)\)/i.test(header);
  const output = value('outputtype').toLowerCase();
  const mode = value('mode').toLowerCase();
  const energy = number('energy_kev');
  const declaredWavelength = number('wavelength');
  const energyWavelength = energy > 0 ? 12.398419843320026/energy : null;
  const wavelength = declaredWavelength ?? energyWavelength;
  const conflict = q && tt || ['dataformat','axis','axis_unit','wavelength','energy_kev','mode','outputtype',
    'composition','density','density_g_cm3','mass_density_g_cm3','qmin','qmax','qmaxinst','bgscale',
    'background_scale','backgroundfile','ruland','scale_from','transmission','blank_geometry','monitor_counts','exposure_s','incident_flux','count_unit'].some(key => (fields.get(key)?.size || 0) > 1) ||
    (declaredWavelength > 0 && energyWavelength > 0 &&
      Math.abs(declaredWavelength-energyWavelength) > 0.0001*declaredWavelength);
  const result = {
    rows, valid, conflict, countMismatch, axis: q !== tt ? (q ? 'q' : 'two_theta') : '',
    wavelength, composition: value('composition'),
    density: number('mass_density_g_cm3') ?? number('density_g_cm3') ??
      (['g/cm3','g/cm^3','g/cm³'].includes(value('density_unit').toLowerCase()) ? number('density') : null),
    qmin: number('qmin'), qmax: number('qmax'), qmaxinst: number('qmaxinst'),
    ruland:number('ruland'),scaleFrom:number('scale_from'),
    transmission:number('transmission'),blankGeometry:value('blank_geometry').toLowerCase(),monitor:number('monitor_counts'),exposure:number('exposure_s'),flux:number('incident_flux'),countUnit:value('count_unit').toLowerCase(),
    backgroundScale: number('background_scale') ?? number('bgscale'),
    backgroundName: value('backgroundfile').replace(/^["']|["']$/g,'').split(/[\\/]/).at(-1),
    unsupported: format === 'qnm' || ['nm^-1','1/nm','nm⁻¹'].includes(unit) ||
      /^q\((?:1\/nm|nm\^-1|nm⁻¹)\)/i.test(header) ||
      ['neutron','saxs','electron'].includes(mode) || ['iq','sq','fq','gr'].includes(output) ||
      /^(?:r\(|[qs]\([^)]*\)[sf]\()/i.test(header)
  };
  patternCache.set(file,result);
  return result;
}

function planReduction(sampleFile, backgroundFile) {
  const empty = { axis:'', axis_unit:'', wavelength:'', composition:'', density:'',
    background_scale:'', qmaxinst:'', ruland:'',scale_from:'',scale_tolerance:'', qmin:0.5, qmax:'', rmax:20, rstep:0.02, window:'none' };
  if (!sampleFile || !backgroundFile) return null;
  const sample = readPatternMetadata(sampleFile);
  const background = readPatternMetadata(backgroundFile);
  const bad = message => ({ config: empty, error: message, source: null, coverage: null, automatic: false });
  if (sample.countMismatch || background.countMismatch) return bad('CHI 声明点数与实际行数不符，请检查文件是否完整。');
  if (!sample.valid || !background.valid) return bad('请检查样品和本底的数据列、点数及横轴顺序。');
  if (sample.rows.length === background.rows.length && sample.rows.every((row, i) =>
    row[0] === background.rows[i][0] && row[1] === background.rows[i][1])) {
    return bad('样品与本底的横轴和强度相同，请换用独立测量的本底。');
  }
  if (sample.unsupported || background.unsupported) {
    return bad('表头标明了当前一维归约不适用的数据类型或单位。请选择 Q（1/Å）或 2θ（°）的 X 射线强度。');
  }
  if (sample.conflict || background.conflict || (sample.axis && background.axis && sample.axis !== background.axis)
      || (sample.wavelength > 0 && background.wavelength > 0 &&
        Math.abs(sample.wavelength-background.wavelength) > 0.0001 * sample.wavelength)) {
    return bad('样品或本底的表头存在冲突，请使用相同测量条件下的配对文件。');
  }
  const recipe = REDUCTION_RECIPES.find(row => row.sample === sampleFile.normalized_sha256 &&
    row.background === backgroundFile.normalized_sha256);
  const axis = recipe?.config.axis || sample.axis || background.axis;
  const wavelength = recipe?.config.wavelength ?? sample.wavelength ?? background.wavelength;
  const coverage = pairedCoverage(sample,background,axis,wavelength);
  if (recipe) return { config: {...recipe.config}, source: recipe.label+' · 已核对的原文件配方',
    profile: recipe.id, coverage, automatic: true };
  const pairedByHeader = sample.backgroundName === backgroundFile.name;
  const upper = sample.qmax ?? '';
  const dose = x => x.countUnit!=='counts' ? null : x.monitor>0 ? x.monitor :
     x.exposure>0 && x.flux>0 ? x.exposure*x.flux : null;
  const matchedDose = (sample.monitor>0)===(background.monitor>0) && dose(sample)>0 && dose(background)>0;
  const downstream=sample.blankGeometry==='downstream' && background.blankGeometry==='downstream';
  if (sample.countUnit && background.countUnit && sample.countUnit!==background.countUnit)return bad('两份文件的计数单位不同，请先统一曝光和通量处理。');
  if ((sample.blankGeometry==='downstream')!==(background.blankGeometry==='downstream'))return bad('后置空白声明不一致，请确认两次采集的几何。');
  if (downstream && ![sample.transmission,background.transmission].every(v=>v>0 && v<=1))return bad('后置空白修正需要两份透射率记录。');
  const transmissionRatio=downstream?sample.transmission/background.transmission:1;
  const ratio=matchedDose?dose(sample)/dose(background)*transmissionRatio:null;
  const doseNote=matchedDose?'监视器或曝光通量比 '+formatValue(dose(sample)/dose(background))+(downstream?' × 后置透射比 '+formatValue(transmissionRatio):''):'';
  if ((sample.countUnit==='counts'||background.countUnit==='counts') && !matchedDose &&
      sample.backgroundScale==null && (sample.monitor || background.monitor || sample.exposure!==background.exposure))
    return bad('原始计数的监视器或剂量记录不完整，请补充两侧记录或提供已校正的倍率。');
  if ((sample.qmax!=null && sample.qmax<=0) || (sample.qmaxinst!=null && sample.qmaxinst<=0))return bad('请核对空白、Q 范围或响应参数。');
  if (sample.ruland!=null && !(wavelength>0)) return bad('使用 Ruland 修正需提供波长（Å）。');
  if (sample.scaleFrom!=null && sample.ruland==null) return bad('请先确认 Ruland 修正条件。');
  if (sample.backgroundScale!=null && sample.backgroundScale<0) return bad('背景倍率不得为负。');
  const config = {...empty,axis,axis_unit: axis === 'q' ? '1/angstrom' : axis === 'two_theta' ? 'degrees' : '',
    wavelength: wavelength > 0 ? wavelength : '', composition: sample.composition,
    density: sample.density > 0 ? sample.density : '',
    qmaxinst:sample.qmaxinst ?? '',ruland:sample.ruland ?? '',scale_from:sample.scaleFrom ?? '',
    background_scale: pairedByHeader ? (sample.backgroundScale ?? ratio ?? '') : '',
    qmin: coverage ? Math.max(sample.qmin ?? 0.5, coverage[0]) : (sample.qmin ?? 0.5), qmax: upper };
  const automatic = Boolean(pairedByHeader && sample.axis && coverage && !requiredReductionFields(config).length);
  return {config,doseRatio:ratio,doseNote,source: automatic ? '文件表头 · 已核对本底文件名'+(matchedDose && sample.backgroundScale==null?' · '+doseNote:'') :
    (axis || sample.composition ? '文件表头 · 待补齐条件' : null), coverage, automatic};
}

function pairedCoverage(sample,background,axis,wavelength) {
  if (!axis || (axis === 'two_theta' && (!(wavelength > 0) ||
      sample.rows.at(-1)[0] > 180 || background.rows.at(-1)[0] > 180))) return null;
  const toQ = x => axis === 'q' ? x : 4 * Math.PI * Math.sin(x * Math.PI / 360) / wavelength;
  // Trailing zero intensities carry no evidence for raising the transform cutoff.
  const maxQ = pattern => toQ((pattern.rows.findLast(row => row[1] !== 0) || pattern.rows.at(-1))[0]);
  const min = Math.max(toQ(sample.rows[0][0]),toQ(background.rows[0][0]));
  const max = Math.min(maxQ(sample),maxQ(background));
  return max > min ? [min,max] : null;
}

function requiredReductionFields(config) {
  const fields = [];
  if (!config.axis) fields.push('axis');
  if (!config.axis_unit) fields.push('axis_unit');
  if (config.axis === 'two_theta' && !(config.wavelength > 0)) fields.push('wavelength');
  if (!config.composition?.trim()) fields.push('composition');
  if (!(config.density > 0)) fields.push('density');
  const joint = !config.reduction_method || ['joint','balanced'].includes(config.reduction_method);
  if (!(joint && config.background_scale==='') && (!Number.isFinite(config.background_scale) || config.background_scale<0)) fields.push('background_scale');
  if (!(joint && config.qmax==='') && !(config.qmax>config.qmin)) fields.push('qmax');
  if (config.ruland && !(config.wavelength>0) && config.axis==='q') fields.push('wavelength');
  return fields;
}

const $ = id => document.getElementById(id);
const ui = Object.fromEntries([
  'status', 'run-form', 'run-button', 'file-controls', 'input-description', 'config-fields', 'provenance',
  'result-title', 'run-engine', 'empty-state', 'result-content', 'stale-results', 'summary', 'warnings',
  'charts', 'settings-details', 'run-settings', 'compare-form', 'variant-type', 'variant-fields',
  'compare-button', 'compare-status', 'comparison-output', 'comparison-caption', 'comparison-metrics', 'comparison-warnings',
  'peak-comparison', 'peak-rmin', 'peak-rmax', 'peak-message', 'peak-metrics',
  'open-project', 'save-project', 'project-file', 'mode-reduce', 'mode-fit', 'mode-search',
  'analyze-button', 'rank-panel', 'compare-section', 'mode-imaging','mode-mixture'
].map(id => [id, $(id)]));

const numeric = (key, label, initial, options = {}) => ({ key, label, initial, type: 'number', ...options });
const checkbox = (key, label, initial = false) => ({ key, label, initial, type: 'checkbox' });
const choices = (key, label, initial, options) => ({ key, label, initial, options, type: 'select' });
let hasTheoryLibrary = false;
const needsElements = mode => mode === 'mixture' || (mode === 'search' && !hasTheoryLibrary);
const MODES = {
  search: {
    action: '检索并自动精修', title: '单相候选比较', description: '上传 X 射线 G(r) 并提供元素种类。加载 COD 理论谱库后，也可以不限定元素检索。',
    files: [{ key: 'gr_text', label: '实测曲线', accept: '.gr,.dat,.txt,.csv,.tsv,.xy,.xye,.dofr' }],
    fields: [
      { key: 'elements', label: '元素种类', required: false, type: 'text', initial: '', placeholder: '例如 Ni 或 Si,O' },
      numeric('qmax', '实验 Qmax（1/Å）', '', { required: false, min: 0, placeholder: '未知可留空' }),
      numeric('rmin', '拟合 r 下限（Å）', '', { required: false, min: 0, placeholder: '自动' }),
      numeric('rmax', '拟合 r 上限（Å）', '', { required: false, min: 0, placeholder: '自动' }),
      numeric('qdamp', '仪器 Qdamp（1/Å）', '', { required: false, min: 0, placeholder: '可选' })
    ], variants: []
  },
  reduce: {
    action: '运行归约', title: '归约结果', description: '载入样品与背景的一维 X 射线散射数据。',
    files: [
      { key: 'sample_text', label: '样品散射数据', accept: '.chi,.xy,.xye,.dat,.txt,.csv' },
      { key: 'background_text', label: '背景散射数据', accept: '.chi,.xy,.xye,.dat,.txt,.csv' }
    ],
    fields: [
      choices('axis', '横轴类型', '', [['', '请选择'], ['q', 'Q'], ['two_theta', '2θ']]),
      choices('axis_unit', '横轴单位', '', [['', '请先选择横轴']]),
      numeric('wavelength', '波长（Å）', '', { min: 0, required: false }),
      { key: 'composition', type: 'text', label: '化学组成', initial: '', placeholder: '例如 SiO2' },
      numeric('density', '质量密度（g/cm³）', '', { min: 0 }),
      numeric('background_scale', '空白倍率', '', { min:0,required:false,placeholder:'自动试算，优先用实验记录' }),
      choices('smooth','慢变项校正','auto',[['auto','物理与短峰检查通过后采用'],['off','关闭，保留原归一化']]),
      numeric('scale_tolerance','倍率相对容差（0–0.2）','',{min:0,max:0.2,required:false,placeholder:'给定倍率默认锁定'}),
      numeric('qmaxinst','可信测量上限（1/Å）','',{min:0,required:false,placeholder:'自动检查有效尾段'}),
      numeric('ruland','Ruland 宽度（Å）','',{min:0,required:false,placeholder:'仅按对应仪器记录填写'}),
      numeric('scale_from','Ruland 定标起点（1/Å）','',{min:0,required:false,placeholder:'默认取上限的 5/6'}),
      choices('reduction_method', '本底与归一化', 'balanced', [['balanced','自动 · 空白、测量范围与慢变项'],['joint','B 版 · 空白与 Q 截断'],['auto','旧版 · 高 Q 与低 r 检查'],['kmn','原始 KMN · 不追加校正']]),
      numeric('qmin', 'Q 下限（1/Å）', 0.5, { min: 0 }),
      numeric('qmax','变换 Qmax（1/Å）','',{min:0,required:false,placeholder:'自动比较相邻截断'}),
      numeric('rmax', 'r 上限（Å）', 30, { min: 0 }),
      numeric('rstep', 'r 步长（Å）', 0.02, { min: 0 }),
      choices('window', '变换窗函数', 'none', [['none', '无'], ['lorch', 'Lorch']])
    ],
    variants: [['background_scale', '背景倍率'], ['qmax', 'Q 上限']]
  },
  fit: {
    action: '运行拟合', title: '拟合结果', description: '载入实验 G(r) 和 CIF 或 PDFfit 结构文件。',
    files: [
      { key: 'pdf_text', label: '实验 G(r)', accept: '.gr,.dat,.txt,.csv,.xy' },
      { key: 'structure_text', label: '结构文件', accept: '.cif,.stru,.str,.txt' }
    ],
    fields: [
      {key:'phase_elements',label:'允许元素（完整清单）',type:'text',initial:'',required:false,placeholder:'如 Si,Ni，不确定请留空'},
      numeric('rmin', '拟合 r 下限（Å）', 1.5, { min: 0 }),
      numeric('rmax', '拟合 r 上限（Å）', 20, { min: 0 }),
      numeric('rstep', '原始 r 步长（Å）', '', { min: 0, required: false, placeholder: '从数据读取' }),
      numeric('qmax', 'Q 上限（1/Å）', '', { min: 0, help: '设为 0 时关闭截断建模。' }),
      numeric('qdamp', 'Qdamp（1/Å）', 0.03, { min: 0 }),
      numeric('qbroad', 'Qbroad（1/Å）', 0, { min: 0 }),
      numeric('scale', '初始比例因子', 1, { min: 0 }),
      numeric('delta2', '初始 δ₂（Å²）', 0, { min: 0 }),
      checkbox('refine_scale', '精修比例因子', true),
      checkbox('refine_lattice', '精修晶格参数'),
      checkbox('refine_adp', '精修热位移'),
      checkbox('refine_delta2', '精修 δ₂'),
      checkbox('refine_qdamp', '精修 Qdamp')
    ],
    variants: [['r_window', '拟合 r 区间'], ['structure_text', '结构模型']]
  }
};

MODES.imaging = { files:[], fields:[], variants:[] };
MODES.mixture = {
  action:'比较单相与双相', title:'单相与双相证据', description:'上传实验曲线和所有已知元素。对同一组测量条件拟合单相及可能的双相组合。',
  files:MODES.search.files, variants:[], fields:[...MODES.search.fields,
    numeric('qbroad','仪器 Qbroad（1/Å）','',{required:false,min:0}),
    choices('pdf_convention','实验曲线定义','gr',[['gr','约化 G(r)'],['gudrunx-dofr','Gudrun d(r)']]),
    choices('window','实验变换窗','',[['','未知 · 仅探索'],['none','无附加窗'],['lorch','Lorch'],['soper-lorch','Soper–Lorch']]),
    numeric('soper_lorch_width','Soper–Lorch 宽度（Å）','',{required:false,min:0})
  ]
};

MODES.search.fields.push(numeric('qbroad','仪器 Qbroad（1/Å）','',{required:false,min:0}),
  choices('window','实验变换窗','',[['','未知 · 仅探索'],['none','无附加窗'],['lorch','Lorch'],['soper-lorch','Soper–Lorch']]));
const NUMBER_FORMAT = new Intl.NumberFormat('en-US', {
  maximumSignificantDigits: 7,
  useGrouping: false
});
const PROJECT_FORMAT = 'pdf-app-project';
const CURVE_INPUTS = { search: 'gr_text', mixture: 'gr_text', fit: 'pdf_text' };
const QMAX_SOURCES = {
  header: '文件表头', inferred:'频谱边界估计 · 仅供探索', legacy: '旧表头 · 已确认', manual: '手动设置',
  example: '示例配方', reduction: '归约记录', saved: '项目原设置', recipe: '已核对配方'
};
async function reviewed(file) {
  const a=await requestApi('/api/inspect',{text:file.text,bandwidth:true});
  const normalized=a.text;
  delete a.text;
  return {...file,experiment:a,normalized};
}

function curveIssue(file,target) {
  const a=file?.experiment;
  if(!a) return '';
  if(a.errors.length) return a.errors.join(' ');
  if(a.quantity==='d' && target!=='mixture')return 'GudrunX d(r) 请在单相与双相比较中使用。';
  if(target==='fit' && a.window && a.window!=='none')return '当前 PDFfit2 无法复现此窗。请使用未额外加窗的 G(r)。';
  return '';
}

function receiptText(a) {
  const w={none:'无附加窗',lorch:'Lorch','soper-lorch':'Soper–Lorch'}[a.window] || '窗未知';
  return [a.recipe?'已核对配方 · '+a.recipe:'',a.probe==='xray'?'X 射线':a.probe==='neutron'?'中子':a.probe==='electron'?'电子':'探针未确认',
    a.quantity ? a.quantity+'(r)' : '定义待核',w+(a.soper_lorch_width?' '+a.soper_lorch_width+' Å':''),
    a.qmin!=null?'Qmin '+a.qmin+' 1/Å':'',a.qmax===0?'明确关闭截断':a.qmax==null?(a.bandwidth?.accepted?'Qmax 估计 '+a.bandwidth.value+' 1/Å':'Qmax 未确认'):'Qmax '+a.qmax+(a.q_unit?' 1/Å':'（原值，单位未注明）'),
    a.weighting==='dG'?'dG 加权':a.weighting==='unconfirmed'?'权重未确认':'等权'].filter(Boolean).join(' · ');
}

function receiptPanel(a,problem) {
  const panel=node('div','exp-check');
  panel.dataset.level=problem?'blocked':a.level;
  const heading=problem?'暂停 · 核对输入':a.claim || (a.level==='ready'?'实验条件已核对':'仅供探索 · 暂不判相');
  panel.append(node('strong','',heading),node('div','',receiptText(a)));
  for (const msg of (problem?[problem]:[...a.changes,...a.warnings]))panel.append(node('div','',msg.replaceAll('Å⁻¹','1/Å')));
  const lib=a.library;
  if(lib)panel.append(node('div','',[lib.id,'全库 '+lib.total,'符合条件 '+lib.eligible,'已比较 '+lib.evaluated,
    lib.pairs!=null?'双相组合 '+lib.pairs:''].filter(Boolean).join(' · ')));
  return panel;
}

const curveCache = new WeakMap();
const pendingCurveUploads = new WeakMap();
const uploadedCurves = new WeakSet();
const automaticRuns = new WeakSet();
const AUTO_CURVE_FIELDS = ['elements', 'rmin', 'rmax', 'rstep', 'qdamp', 'qbroad', 'refine_lattice',
  'pdf_convention', 'window', 'soper_lorch_width'];
const ELEMENT_NAMES = new Set(('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn ' +
  'Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm ' +
  'Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split(' '));

function node(tag, className, value) {
  const element = document.createElement(tag);
  if (className) element.className = className;
  if (value !== undefined) element.textContent = value;
  return element;
}

function newWorkspace(mode) {
  return {
    mode,
    files: {},
    config: Object.fromEntries(MODES[mode].fields.map(field => [field.key, field.initial])),
    qmaxSource: null,
    curveOverrides: [],
    reductionOverrides: [],
    reductionSetup: null,
    autoRunOnUpload: true,
    example: null,
    run: null,
    comparison: null,
    peakWindow: [null, null],
    variant: null
  };
}

let mode = 'search';
let workspaces = Object.fromEntries(Object.keys(MODES).map(key => [key, newWorkspace(key)]));
let busy = false;
let quickRunning = false;
let quickSession = null;
const current = () => workspaces[mode];

const chartObserver = new ResizeObserver(entries => {
  for (const entry of entries) {
    if (entry.target.isConnected) drawChart(entry.target);
  }
});
const chartModels = new WeakMap();

function setStatus(message, kind = 'info', target = ui.status) {
  target.textContent = message;
  target.dataset.kind = kind;
  target.hidden = !message;
}

function setBusy(next) {
  busy = next;
  for (const button of [$('auto-refit-button'), ui['run-button'], ui['analyze-button'], ui['compare-button'], ui['open-project'], $('demo-open'), $('demo-close'), $('demo-gr-mode'), ...document.querySelectorAll('[data-example], .mode-switch button')]) {
    button.disabled = next || quickRunning;
  }
  $('quick-files').disabled = next || quickRunning;
  $('quick-demo-toggle').disabled = next || quickRunning;
  for (const button of document.querySelectorAll('[data-quick-demo]')) button.disabled = next || quickRunning;
  ui['result-content'].setAttribute('aria-busy', String(next));
}

function fillOptions(select, options) {
  select.replaceChildren();
  for (const [value, label] of options) {
    const item = node('option', '', label);
    item.value = value;
    select.append(item);
  }
}

function buildField(definition, value, id, update) {
  const field = node('label', 'field');
  field.htmlFor = id;
  if (definition.type === 'checkbox') field.classList.add('checkbox');
  if (definition.help) field.classList.add('wide');
  const title = node('span', '', definition.label);
  const input = node(definition.type === 'select' ? 'select' : 'input');
  input.id = id;
  if (definition.type === 'select') {
    fillOptions(input, definition.options);
  } else {
    input.type = definition.type;
    if (definition.type === 'number') {
      input.step = 'any';
      if (definition.min !== undefined) input.min = String(definition.min);
    }
    if (definition.placeholder) input.placeholder = definition.placeholder;
  }
  input.required = definition.type !== 'checkbox' && definition.required !== false && !(definition.key==='window' && definition.initial==='');
  if (definition.type === 'checkbox') {
    input.checked = value === true;
    field.append(input, title);
  } else {
    input.value = value ?? '';
    field.append(title, input);
  }
  if (definition.help) {
    const help = node('small', '', definition.help);
    help.id = `${id}-help`;
    input.setAttribute('aria-describedby', help.id);
    field.append(help);
  }
  input.addEventListener('input', () => {
    let next = input.value;
    if (definition.type === 'checkbox') next = input.checked;
    if (definition.type === 'number' && input.value !== '') next = input.valueAsNumber;
    update(next);
  });
  return field;
}

function renderAxisControls(workspace) {
  if (workspace.mode !== 'reduce') return;
  const axis = workspace.config.axis;
  const unitInput = $('config-axis_unit');
  const wavelengthInput = $('config-wavelength');
  if ($('config-smooth')) $('config-smooth').closest('label').hidden=workspace.config.reduction_method!=='balanced';
  const unitOptions = { q: [['1/angstrom', '1/Å']], two_theta: [['degrees', '度']] };
  fillOptions(unitInput, [['', '请选择'], ...(unitOptions[axis] || [])]);
  unitInput.value = workspace.config.axis_unit || '';
  const needsWavelength = axis === 'two_theta';
  wavelengthInput.required = needsWavelength && !sameReductionText(
    workspace.files.sample_text?.text, workspace.files.background_text?.text
  );
  wavelengthInput.closest('label').hidden = !needsWavelength && axis!=='q';
}

function sameReductionText(sample, background) {
  return !!sample && sample === background;
}

const ADVANCED_INPUTS = {
  search: ['qdamp'],
  mixture: ['qdamp', 'qbroad', 'window', 'soper_lorch_width'],
  reduce: ['background_scale', 'rmax', 'rstep', 'window'],
  fit: ['phase_elements','rstep', 'qdamp', 'qbroad', 'scale', 'delta2', 'refine_scale', 'refine_lattice',
    'refine_adp', 'refine_delta2', 'refine_qdamp']
};
const PARAMETER_HELP = {
  reduce: '先确认散射横轴、单位和样品组成。横轴为 2θ 时需要实验波长。'
};

function renderInputReadiness(workspace) {
  const status = $('input-readiness');
  const missing = MODES[workspace.mode].files.filter(({key}) => !workspace.files[key]).map(({label}) => label);
  const config = workspace.config;
  let message = missing.length ? '待导入：' + missing.join('、') : '';
  const curve = workspace.files[CURVE_INPUTS[workspace.mode]];
  const info = curve && curveMetadata(curve);
  if (curveIssue(curve,workspace.mode)) message=curveIssue(curve,workspace.mode);
  if (info?.reciprocal) message = '表头为倒易空间坐标。请上传归约后的实空间曲线。';
  if (info?.nonXray) message = '表头标明非 X 射线数据，请选择适用的分析方法。';
  const usable = workspace.mode === 'mixture' && config.pdf_convention === 'gudrunx-dofr'
    ? info?.usableGrid : info?.usable;
  if (!message && info?.rows>100000 && workspace.mode==='fit') {
    message = '当前模块最多读取 100,000 行原始数据。可用单相与双相比较分析较长曲线，或按实验范围选取子区间。';
  }
  if (!message && info && !usable) message = '请检查实空间网格、数据列和有效点数。';
  if (!message && needsElements(workspace.mode) && !config.elements?.trim()) {
    message = '请填写已知元素。';
  }
  if (!message && workspace.mode === 'reduce') {
    if (workspace.reductionSetup?.error) {
      message = workspace.reductionSetup.error;
    } else if (sameReductionText(workspace.files.sample_text.text, workspace.files.background_text.text)) {
      message = '两份文件内容相同。请确认样品与本底的选择。';
    } else {
      const missing = requiredReductionFields(config);
      if (missing.length) {
        const names = MODES.reduce.fields.filter(field => missing.includes(field.key));
        message = '请补充：' + names.map(field => field.label).join('、') + '。';
      } else if (workspace.reductionSetup?.metadata) {
        const {coverage,metadata} = workspace.reductionSetup;
        message = reductionRangeIssue(config,coverage,metadata.cfg?.qmaxinst ??
          readPatternMetadata(workspace.files.sample_text).qmaxinst);
      }
    }
  }
  if (!message && config.rmin !== '' && config.rmax !== '' && config.rmax != null &&
      config.rmin != null && config.rmax <= config.rmin) message = '拟合 r 上限须大于下限。';
  status.textContent = message || '输入已就绪，可以运行。';
  status.dataset.ready = String(!message);
  if (workspace.mode==='reduce' && quickSession?.state==='review' && quickSession.resume?.workspace===workspace) {
    quickSession.message = message || '归约条件已齐。核对后可继续生成报告。';
    $('quick-status').textContent = quickSession.message;
  }
}

function renderMixtureWindow(workspace) {
  if (workspace.mode !== 'mixture') return;
  const width = $('config-soper_lorch_width');
  const used = workspace.config.window === 'soper-lorch';
  width.closest('label').hidden = !used;
}

function renderConfig(workspace) {
  const curveMode = Boolean(CURVE_INPUTS[workspace.mode]);
  const reduction = workspace.mode === 'reduce';
  const missingReduction = reduction && workspace.files.sample_text && workspace.files.background_text
    ? requiredReductionFields(workspace.config) : [];
  const advancedKeys = ADVANCED_INPUTS[workspace.mode];
  const fields = [];
  const advanced = [];
  for (const field of MODES[workspace.mode].fields) {
    const control = buildField(field, workspace.config[field.key], `config-${field.key}`, value => {
      workspace.config[field.key] = value;
      if (reduction && !workspace.reductionOverrides.includes(field.key)) workspace.reductionOverrides.push(field.key);
      if (curveMode && AUTO_CURVE_FIELDS.includes(field.key) && !workspace.curveOverrides.includes(field.key)) {
        workspace.curveOverrides.push(field.key);
      }
      if (curveMode && (field.key === 'qmax' || AUTO_CURVE_FIELDS.includes(field.key))) {
        if (field.key === 'qmax') workspace.qmaxSource = 'manual';
        const summary = ui['file-controls'].querySelector('.gr-import');
        if (summary) renderCurveMetadata(workspace, summary);
      }
      if(reduction && field.key==='reduction_method') $('config-smooth').closest('label').hidden=value!=='balanced';
      if (field.key === 'axis') {
        workspace.config.axis_unit = value === 'q' ? '1/angstrom' : value === 'two_theta' ? 'degrees' : '';
        renderAxisControls(workspace);
        if (reduction && value === 'two_theta' && !(workspace.config.wavelength > 0)) {
          ui['config-fields'].append($('config-wavelength').closest('label'));
        }
      } else if (field.key === 'window') {
        renderMixtureWindow(workspace);
      }
      if (reduction) renderReductionSetup(workspace);
      renderInputReadiness(workspace);
      renderStale(workspace);
    });
    const isRequiredMissingInput = field.key === 'elements' && needsElements(workspace.mode) && !workspace.config.elements &&
      Boolean(workspace.files[CURVE_INPUTS[workspace.mode]]);
    (reduction ? (missingReduction.includes(field.key) ? fields : advanced) :
      curveMode ? (isRequiredMissingInput ? fields : advanced) :
      (advancedKeys.includes(field.key) ? advanced : fields)).push(control);
  }
  $('parameter-title').textContent = '分析设置';
  $('config-hint').textContent = reduction ? '上传一对样品和本底后，自动匹配归约条件。' :
    curveMode ? '上传曲线后自动选择分析条件。' : PARAMETER_HELP[workspace.mode];
  if (curveMode || reduction) {
    advanced.push(buildField(checkbox('auto_run_upload', '完整输入上传后自动运行'), workspace.autoRunOnUpload,
      'config-auto-run-upload', value => { workspace.autoRunOnUpload = value; }));
  }
  const disclosure = $('advanced-settings');
  if (disclosure.dataset.mode !== workspace.mode) disclosure.open = false;
  disclosure.dataset.mode = workspace.mode;
  disclosure.hidden = !advanced.length;
  $('advanced-fields').replaceChildren(...advanced);
  ui['config-fields'].replaceChildren(...fields);
  renderAxisControls(workspace);
  renderMixtureWindow(workspace);
  renderReductionSetup(workspace);
  renderInputReadiness(workspace);
}

function fileCard(definition, storedFile, onLoad, prefix, beginUpload) {
  const card = node('div', 'file-card');
  const main = node('div', 'file-main');
  const description = node('div');
  const title = node('div', 'file-title', definition.label);
  const label = node('label', 'file-label', storedFile ? '替换' : '选择文件');
  const input = node('input', 'visually-hidden');
  input.type = 'file';
  input.accept = definition.accept;
  input.id = `${prefix}-${definition.key}`;
  input.setAttribute('aria-label', `${storedFile ? '替换' : '选择'}${definition.label}`);
  let selectionVersion = 0;
  async function readFile(file) {
    const version = ++selectionVersion;
    if (!file || busy) return;
    const finishUpload = beginUpload?.();
    try {
      if (file.size > 4 * 1024 * 1024) throw new Error('文件超过 4 MiB，请导出所需数据区间。');
      const bytes = await file.arrayBuffer();
      const fileText = new TextDecoder('utf-8', { fatal: true }).decode(bytes);
      if (!fileText.trim() || fileText.includes('\0')) throw new Error('请选择非空 UTF-8 文本文件。');
      const rawHash = await crypto.subtle.digest('SHA-256', bytes);
      const hex = value => Array.from(new Uint8Array(value), byte => byte.toString(16).padStart(2, '0')).join('');
      const normalizedHash = ['sample_text','background_text','gr_text'].includes(definition.key) && prefix === 'input'
        ? hex(await crypto.subtle.digest('SHA-256', new TextEncoder().encode(fileText.replace(/\r\n?/g,'\n').trim())))
        : undefined;
      if (!input.isConnected || version !== selectionVersion || busy) return;
      let candidate={ name: file.name, text: fileText, raw_sha256: hex(rawHash), normalized_sha256: normalizedHash };
      if (['gr_text','pdf_text'].includes(definition.key)) candidate=await reviewed(candidate);
      if (!input.isConnected || version !== selectionVersion || busy) return;
      onLoad(candidate);
      if (prefix === 'input') setStatus('文件已载入。', 'info');
    } catch (error) {
      if (!input.isConnected || version !== selectionVersion) return;
      input.value = '';
      setStatus(`${definition.label} · ${error.message}`, 'error');
    } finally {
      finishUpload?.();
    }
  }
  input.addEventListener('change', () => readFile(input.files[0]));
  card.addEventListener('dragover', event => {
    if (!event.dataTransfer.types.includes('Files')) return;
    event.preventDefault();
    if (!busy) card.classList.add('is-drop-target');
  });
  card.addEventListener('dragleave', event => {
    if (!card.contains(event.relatedTarget)) card.classList.remove('is-drop-target');
  });
  card.addEventListener('drop', event => {
    if (!event.dataTransfer.files.length) return;
    event.preventDefault();
    card.classList.remove('is-drop-target');
    if (event.dataTransfer.files.length !== 1) {
      setStatus(`请为「${definition.label}」选择一份文件。`, 'error');
      return;
    }
    readFile(event.dataTransfer.files[0]);
  });
  const names = node('div', 'file-meta', storedFile?.name || '可拖入该文件');
  description.append(title, names);
  if (storedFile) {
    const size = new Blob([storedFile.text]).size;
    const text = size >= 1024 ? `${(size / 1024).toFixed(1)} KiB` : `${size} B`;
    description.append(node('p', 'file-facts', text));
  }
  label.append(input);
  main.append(description, label);
  card.append(main);
  if (storedFile) {
    const details = node('details', 'file-details');
    const excerpt = storedFile.text.slice(0, 2200).split(/\r?\n/).slice(0, 10).join('\n');
    const suffix = excerpt.length < storedFile.text.trimEnd().length ? '\n…' : '';
    details.append(node('summary', '', '预览文件'), node('pre', '', excerpt + suffix));
    card.append(details);
  }
  return card;
}

function headerElements(header) {
  const compositions = new Set(Array.from(
    header.matchAll(/^[ \t]*(?:#[ \t]*)?composition[ \t]*=[ \t]*([^#;\r\n]+)/gim),
    match => match[1].replace(/[\s,]+/g, '')
  ));
  if (compositions.size !== 1) return '';
  const formula = compositions.values().next().value;
  const parts = Array.from(formula.matchAll(/([A-Z][a-z]?)((?:\d+(?:\.\d*)?|\.\d+)(?:\/\d+)?)?/g));
  if (parts.map(part => part[0]).join('') !== formula) return '';
  const elements = [];
  for (const [, symbol, count] of parts) {
    const [a, b = '1'] = (count || '1').split('/');
    if (!ELEMENT_NAMES.has(symbol) || !(Number(b) > 0)) return '';
    if (Number(a) > 0) elements.push(symbol);
  }
  return [...new Set(elements)].join(', ');
}

function curveMetadata(file) {
  const cached = curveCache.get(file);
  if (cached) return cached;
  const text=file.normalized || file.text;
  const marker = /^\s*#+\s*start\s+data\s*$/im.exec(text);
  const leading = content => content.split(/^[ \t]*[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?(?=[ \t,;])/im, 1)[0];
  const header = marker ? text.slice(0, marker.index) : leading(text);
  const dataHeader = marker ? leading(text.slice(marker.index + marker[0].length)) : '';
  const columns = (dataHeader + '\n' + header).match(/^[ \t]*#L[ \t]+([^\r\n]+)$/im)?.[1] || '';
  const reciprocal = /^\s*(?:#\s*)?outputtype\s*=\s*(?:iq|sq|fq)\s*(?:[#;].*)?$/im.test(header)
    || /^(?:q|2theta|2θ)(?=\s|\(|\[|$)/i.test(columns);
  const radiation = header.match(/^[ \t]*(?:#[ \t]*)?mode[ \t]*=[ \t]*([a-z-]+)/im)?.[1]?.toLowerCase();
  const nonXray = ['neutron', 'saxs', 'electron'].includes(radiation);
  const labeled = /^r(?=\s|\(|\[|$)/i.test(columns);
  const grColumn = /^r(?:\([^)]*\)|\[[^\]]*\])?[ \t]+g(?=\s|\(|\[|$)/i.test(columns);
  const trustedGR = !nonXray && (grColumn ||
    (['xray', 'x-ray'].includes(radiation) && /^\s*outputtype\s*=\s*gr\s*$/im.test(header)));
  const trustedDofr = !nonXray && !reciprocal && /\.dofr$/i.test(file.name || '') &&
    /^[ \t]*#[ \t]+i15-1-\d+_tth_det\d+_\d+\.dofr[ \t]*$/im.test(header);
  const limits = { qmax: [0, 60], qdamp: [0, 0.4], qbroad: [0, 0.4], rpoly: [0, 60] };
  const values = Object.fromEntries(Object.keys(limits).map(key => [key, new Set()]));
  const invalid = new Set();
  for (const line of header.split(/\r?\n/)) {
    const field = line.match(/^\s*(?:[#;!]\s*)?(q[\s_-]*max|qdamp|qbroad|rpoly)\s*[:=]\s*(.*)$/i);
    if (!field) continue;
    const key = field[1].toLowerCase().replace(/[\s_-]/g, '');
    const parsed = field[2].match(/^([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)\s*([^#;]*?)(?:[#;].*)?$/i);
    const units = key === 'rpoly' ? ['', 'a', 'å', 'angstrom'] :
      ['', 'a^-1', 'å^-1', 'a-1', 'å-1', 'a⁻¹', 'å⁻¹', '1/a', '1/å', 'angstrom^-1'];
    const unit = parsed?.[2].toLowerCase().replace(/[\s()[\]]/g, '').replace(/−/g, '-');
    const value = Number(parsed?.[1]);
    if (!units.includes(unit) || !Number.isFinite(value) || value < limits[key][0] ||
        value > limits[key][1] || (key === 'qmax' && value === 0)) invalid.add(key);
    else values[key].add(value);
  }
  const numeric = key => !invalid.has(key) && values[key].size === 1 ? values[key].values().next().value : null;
  const qmax = reciprocal || nonXray ? null : numeric('qmax');
  const legacy = header.includes('Get_XPDF') && /^\s*##\s+G\(r\)/im.test(header)
    ? Number(header.match(/^\s*##\s+S\(q\)[^\r\n]*?\bqmax=(\d+(?:\.\d+)?)\b/im)?.[1]) : NaN;
  const checks = { malformed: false };
  const rows = observationRows(text, true, checks);
  const width = rows[0]?.length;
  const step = rows.length > 1 ? (rows.at(-1)[0] - rows[0][0]) / (rows.length - 1) : 0;
  const regular = step >= 0.001 - 1e-10 && rows.every((row, i) => row.length === width &&
    (i === 0 || Math.abs(row[0] - rows[i - 1][0] - step) <= 2e-6 + step * 0.003));
  const weighted = width >= 3 && rows.every(row => row.length === width && row[width - 1] > 0);
  const usableGrid = !checks.malformed && regular && rows.length >= 20 && rows.length <= 100000 &&
    rows[0][0] >= 0 && rows.some(row => row[1] !== 0);
  const usable = usableGrid && (width === 2 || weighted || rows.every(row => row[width - 1] === 0));
  const result = {
    qmax, uncertain: invalid.has('qmax') || values.qmax.size > 1, reciprocal, nonXray, trustedGR, trustedDofr, usable, usableGrid,
    qdamp: numeric('qdamp'), qbroad: numeric('qbroad'), rpoly: numeric('rpoly'),
    elements: trustedGR || trustedDofr ? headerElements(header) : '',
    legacy: legacy > 0 && legacy <= 60 ? legacy : null,
    rows: rows.length, start: rows[0]?.[0], end: rows.at(-1)?.[0],
    step: regular ? step : null, weighted, labeled
  };
  const a=file.experiment;
  if(a) {
    Object.assign(result,{uncertain:a.level==='blocked',qmax:a.qmax,qdamp:a.qdamp,qbroad:a.qbroad,rpoly:a.rpoly,
      trustedGR:a.quantity==='G' && a.level!=='blocked',trustedDofr:a.quantity==='d' && a.level!=='blocked',
      elements:a.elements_hint?.length && a.elements_hint.every(e=>ELEMENT_NAMES.has(e))?a.elements_hint.join(', '):a.composition?headerElements('# composition = '+a.composition):'',
      usable:usable && a.level!=='blocked',usableGrid:usableGrid && a.level!=='blocked'});
  }
  curveCache.set(file, result);
  return result;
}

// Used for import previews and result plots. Validation and fitting remain in the engine.
function observationRows(text, keepUncertainty = false, checks = null) {
  const marker = /^\s*#+\s*start\s+data\s*$/im.exec(text);
  const rows = [];
  for (const line of (marker ? text.slice(marker.index + marker[0].length) : text).split(/\r?\n/)) {
    const data = line.split('#', 1)[0].trim();
    if (!data) continue;
    const columns = data.split(/[\s,;]+/);
    const finiteNumber = token => Number.isFinite(Number(token)) && (!checks ||
      /^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i.test(token));
    if (columns.length >= 2 && columns.length <= 4 && columns.every(finiteNumber)) {
      rows.push((keepUncertainty ? columns : columns.slice(0,2)).map(Number));
    } else if (checks && (rows.length || finiteNumber(columns[0]))) {
      checks.malformed = true;
    }
  }
  return rows;
}

function observedUnit(workspace) {
  return workspace.run.request.config.pdf_convention === 'gudrunx-dofr' ? 'd(r)（原始幅度）' : 'G(r) (1/Å²)';
}

function renderObserved(workspace) {
  const rows = observationRows(workspace.run.result.normalized_gr_text || workspace.run.request.gr_text);
  const unit = observedUnit(workspace);
  if (!rows.length) {
    chartObserver.disconnect();
    ui.charts.replaceChildren(node('p','notice','项目未包含可读取的实测点，无法显示曲线。'));
    return;
  }
  renderCharts('observed', { signal: rows }, null, [{
    key:'signal', title:'完整实测曲线 · '+rows.length+' 点', x:'r (Å)', y:unit, columns:[[1,'实测']]
  }]);
}

function downloadStem(name) {
  return (name || 'sample').replace(/\.[^.]+$/, '').replace(/[^\p{L}\p{N}_.+-]+/gu, '_').slice(0, 100) || 'sample';
}

function renderCandidateSelection(workspace, model, entries) {
  const selection = $('candidate-selection');
  const result = workspace.run.result;
  const caption = result.decision?.title || {no_candidate:'库内无匹配候选',no_valid_comparison:'缺少有效的单／双相比较',no_valid_fit:'没有有效拟合',
    evidence_insufficient:'双相证据不足',crystalline_evidence_insufficient:'晶相证据不足',
    insufficient_candidate_families:'仅有一个有效结构家族',candidate_pair_supported:'库内双相候选获得支持',
    ranked_candidates:'单相候选已排序'}[result.status] || result.status;
  selection.hidden = false;
  selection.replaceChildren();
  const isMixture = workspace.mode === 'mixture';
  if (!isMixture) selection.append(node('p','section-help',caption + (model ? '' : ' · 仅显示实测曲线，计算与残差不可用。')));
  if (!model) {
    if (!isMixture && result.adequacy?.message) selection.append(node('p', 'section-help', result.adequacy.message));
    return;
  }
  const label = node('label','field',result.decision && !result.decision.assigned_id ? '对照模型（未指认）' : '当前模型');
  const select = node('select');
  select.id = 'current-model';
  for (const row of entries) {
    const name = isMixture ? mixtureName(row) : row.name || row.id;
    const option = node('option','',name+' ['+row.id+'] · Rw '+row.rw.toFixed(4));
    option.value = row.id;
    select.append(option);
  }
  select.value = model.id;
  select.addEventListener('change', () => {
    if (workspace.mode === 'search') {
      workspace.selectedCandidate = select.value;
      renderSearch(workspace);
    } else {
      workspace.selectedModel = select.value;
      renderMixture(workspace);
    }
    $('current-model')?.focus({preventScroll:true});
  });
  label.append(select);
  selection.append(label);
}

function renderCandidateExports(workspace, model, entries) {
  renderCandidateSelection(workspace, model, entries);
  resultOverview(model
    ? {'当前模型 Rw': formatValue(model.rw), '可比较模型': entries.length}
    : {'可比较模型': 0}, '');
  $('metrics-details').hidden = !model;
  const box = $('candidate-exports');
  const {request, result, names} = workspace.run;
  const stem = downloadStem(names.gr_text);
  const isMixture = workspace.mode === 'mixture';
  const branch = isMixture ? 'M2' : 'M1';
  const dOfR = request.config.pdf_convention === 'gudrunx-dofr';
  box.hidden = false;
  box.replaceChildren();
  const jump = node('a','chart-link','候选与判据 ↓');
  jump.href = '#rank-panel';
  box.append(jump);
  function button(id, label, save) {
    const btn = node('button', 'secondary', label);
    btn.id = id;
    btn.type = 'button';
    btn.addEventListener('click', save);
    box.append(btn);
  }
  button('export-observed', dOfR ? '下载实验 d(r)' : '下载实验 G(r)', () =>
    downloadText(stem+'-observed.'+(dOfR ? 'dofr' : 'gr'), request.gr_text, 'text/plain'));
  button('export-observed-csv', '导出实测 CSV', () => {
    const rows = observationRows(result.normalized_gr_text || request.gr_text, true);
    const signal = dOfR ? 'd_obs_input_units' : 'G_obs_A^-2';
    const sigma = dOfR ? 'sigma_d_input_units' : 'sigma_G_A^-2';
    const columns = ['r_A', signal];
    if (rows[0]?.length === 4) columns.push('dr_A');
    if (rows[0]?.length >= 3) columns.push(sigma);
    downloadText(stem+'-observed.csv', [columns.join(','), ...rows.map(row => row.join(','))].join('\n')+'\n', 'text/csv');
  });
  if (model) {
    button('export-fit', isMixture ? '下载当前模型逐点结果' : '下载当前候选拟合与残差', () => {
      const curves = isMixture ? model.curves : model.fit.curves;
      const parts = curves.contributions;
      const withParts = model.phases?.length === 2 && parts?.length === curves.fit.length
        && parts.every((row, i) => row.length >= 3 && row[0] === curves.fit[i][0]);
      const columns = dOfR ? ['r_A','d_obs_input_units','d_calc_input_units','residual_input_units']
        : ['r_A','G_obs_A^-2','G_calc_A^-2','residual_A^-2'];
      if (withParts) columns.push(...model.phases.map(p => p.id+'_contribution'));
      const data = curves.fit.map((row,i) => [...row.slice(0,4), ...(withParts ? parts[i].slice(1,3) : [])].join(','));
      downloadText(stem+'-'+branch+'-'+downloadStem(model.id)+'-fit.csv', [columns.join(','), ...data].join('\n')+'\n', 'text/csv');
    });
  }
  button('export-candidates', '导出比较记录', () => {
    const report = {
      workflow:branch, ui_version:result.app_version || '0.6.25', engine_version:result.app_version || result.lineage?.app_version || null,
      source_name:names.gr_text, input_hashes:result.input_hashes || (result.lineage?.gr_sha256 ? {gr_text:result.lineage.gr_sha256} : null),
      catalog_version:result.catalog_version, catalog_sha256:result.catalog_sha256, requested_settings:request.config,
      effective_settings:result.diagnostics?.settings, status:result.status, assignment_status:result.assignment_status,
      decision:result.decision, search_range_A:result.diagnostics?.search_range_A, quick_screen:result.diagnostics?.quick_screen,
      adequacy:result.adequacy, coverage:result.coverage, reasons:result.diagnostics?.reasons || [],
      warnings:[...(result.diagnostics?.warnings || []), ...(result.workflow_warnings || [])],
      failures:result.failures || result.diagnostics?.failures || [], weight_fraction:result.weight_fraction,
      selected_model_id:model?.id || null, candidates:entries.map(row => ({
        id:row.id, name:row.name || row.phases?.map(phase => phase.name).join(' + '), rw:row.rw,
        phase_ids:row.phases?.map(phase => phase.id) || [row.id],
        source_url:row.source_url, stoichiometry:row.stoichiometry, atom_count:row.atom_count, comparison:row.comparison, challenger:row.challenger, screen_score:row.screen_score, pearson:row.pearson, common_rw:row.common_rw, fit_strategy:row.fit?.fit_strategy,
        family:row.family, spacegroup:row.spacegroup, sha256:row.sha256, model_sha256:row.model_sha256, delta_rw:row.delta_rw
      }))
    };
    if (isMixture) {
      Object.assign(report, {
        decision:mixtureDecision(result), single_adequacy:result.single_adequacy,
        blocked_prediction:result.blocked_prediction, component_features:result.component_features,
        window_sensitivity:result.diagnostics?.window_sensitivity,
        best_pair_component_support:result.pairs[0]?.component_support
      });
    }
    downloadText(stem+'-'+branch+'-comparison.json', JSON.stringify(report,null,2)+'\n', 'application/json');
  });
}

function renderCurveMetadata(workspace, summary) {
  const file=workspace.files[CURVE_INPUTS[workspace.mode]];
  const info=curveMetadata(file);
  const problem=curveIssue(file,workspace.mode);
  if(problem){summary.replaceChildren(receiptPanel(file.experiment,problem));return;}
  if (info.reciprocal) {
    summary.replaceChildren(node('p', 'gr-import-warning', '检测到倒易空间表头。这里需要归约后的实空间曲线。'));
    return;
  }
  if (info.nonXray) {
    summary.replaceChildren(node('p', 'gr-import-warning', '文件表头标明非 X 射线数据，当前工作台使用 X 射线模型。'));
    return;
  }
  const source = workspace.qmaxSource;
  const recipe = workspace.mode === 'mixture' && workspace.mixtureRecipe;
  const active = workspace.config.qmax;
  const facts = [];
  if (info.rows) facts.push(info.rows + ' 个数值点');
  if (info.step !== null) {
    facts.push('r ' + formatValue(info.start) + '–' + formatValue(info.end) + ' Å',
      '步长 ' + formatValue(info.step) + ' Å');
  }
  if (info.weighted && workspace.mode !== 'mixture') facts.push('有正值 dG，可按误差加权');
  const title = node('p', 'gr-import-title', info.trustedDofr ? 'Diamond I15-1 · GudrunX d(r)' :
    info.labeled ? '实空间曲线' : '按实空间曲线读取');
  const details = node('p', 'gr-import-facts', facts.join(' · '));
  const line = node('div', 'gr-import-qmax gr-header-qmax');
  const current = info.qmax===0 && active===0 ? 'Qmax 0 · 明确关闭附加截断' : recipe && source === 'recipe' && active === 0
    ? 'GudrunX d(r) · 按原配方不追加 Q 截断'
    : Number.isFinite(active) && active > 0
    ? 'Qmax ' + formatValue(active) + ' 1/Å · ' + (QMAX_SOURCES[source] || '当前设置')
    : source === 'manual' && active === 0 ? 'Qmax 0 · 手动关闭截断建模' : 'Qmax 待确认';
  line.append(node('span', '', current));
  const suggested = recipe ? null : (info.qmax ?? (!info.uncertain ? info.legacy : null));
  if (suggested !== null && active !== suggested) {
    const legacy = info.qmax === null;
    const use = node('button', 'secondary', (legacy ? '采用旧表头 ' : '采用表头 ') + formatValue(suggested));
    use.type = 'button';
    use.addEventListener('click', () => {
      if (busy) return;
      workspace.config.qmax = suggested;
      workspace.qmaxSource = legacy ? 'legacy' : 'header';
      renderConfig(workspace);
      renderCurveMetadata(workspace, summary);
      renderStale(workspace);
    });
    line.append(use);
  }
  summary.replaceChildren(title, details, line);
  if(file.experiment)summary.prepend(receiptPanel(file.experiment));
  if (recipe) summary.append(node('p','gr-import-facts','Diamond I15-1 · 匹配已核对的实测文件与归约配方'));
  if (Number.isFinite(workspace.config.rmin) && Number.isFinite(workspace.config.rmax)) {
    summary.append(node('p', 'gr-import-facts', '拟合范围 ' + formatValue(workspace.config.rmin) + '–' +
      formatValue(workspace.config.rmax) + ' Å' + (info.rpoly && workspace.config.rmin >= info.rpoly
        ? ' · 下限符合文件 rpoly' : '')));
  }
  if (info.elements && workspace.config.elements) {
    summary.append(node('p', 'gr-import-facts', '元素 ' + workspace.config.elements +
      (workspace.config.elements === info.elements ? ' · 文件组成' : ' · 当前设置')));
  }
  if (uploadedCurves.has(workspace.files[CURVE_INPUTS[workspace.mode]]) && workspace.mode === 'fit' &&
      info.qdamp === null && !workspace.curveOverrides.includes('qdamp')) {
    summary.append(node('p', 'gr-import-facts', '文件未提供仪器阻尼 · 运行时分步试配'));
  }
  if (info.uncertain && !recipe) {
    summary.append(node('p', 'gr-import-warning', '表头 Qmax 冲突、单位不受支持或超出计算范围，请查归约记录。'));
  } else if (info.qmax === null && info.legacy !== null && active !== info.legacy) {
    summary.append(node('p', 'gr-import-warning', '旧格式记录了 S(Q) 范围，请确认它适用于本次 G(r)。'));
  } else if(source==='inferred'&&file.experiment?.bandwidth){
    summary.append(node('p','gr-import-warning','暂按 X 射线 G(r)、Å 解释。Qmax 为频谱边界估计，可在高级参数中覆盖。'));
  } else if (info.qmax === null && !active && source !== 'manual' && !recipe) {
    summary.append(node('p', 'gr-import-warning', '文件未提供变换 Qmax，可查归约记录补填。'));
  }
}

function applyCurveSetup(workspace, file) {
  const { mode, config, curveOverrides } = workspace;
  const info = curveMetadata(file);
  if (workspace.files[CURVE_INPUTS[mode]]===file && uploadedCurves.has(file)) {
    workspace.curveOverrides=[];
    workspace.qmaxSource=null;
  }
  const setAuto = (key, value) => {
    if (Object.hasOwn(config, key) && !curveOverrides.includes(key)) config[key] = value;
  };
  const recipe = mode === 'mixture' ? verifiedMixtureRecipe(file) : null;
  workspace.mixtureRecipe = recipe?.id;
  if (!['manual', 'saved'].includes(workspace.qmaxSource)) {
    const defaultQmax = MODES[mode].fields.find(field => field.key === 'qmax').initial;
    config.qmax = recipe?.config.qmax ?? info.qmax ?? defaultQmax;
    workspace.qmaxSource = recipe ? 'recipe' : info.qmax === null ? null : 'header';
    if(mode==='fit' && info.qmax===null && file.experiment?.bandwidth?.accepted && (info.trustedGR||(!info.labeled&&/\.gr$/i.test(file.name)))) {
      config.qmax=file.experiment.bandwidth.value;workspace.qmaxSource='inferred';
    }
  }
  if (recipe) {
    for (const [key, value] of Object.entries(recipe.config)) if (key !== 'qmax') setAuto(key, value);
    return;
  }
  setAuto('pdf_convention', info.trustedDofr ? 'gudrunx-dofr' : 'gr');
  setAuto('window',quickWindow(file).window || '');
  setAuto('soper_lorch_width',quickWindow(file).soper_lorch_width ?? '');
  setAuto('elements', info.elements);
  setAuto('qdamp', info.qdamp ?? (mode === 'fit' ? 0 : ''));
  setAuto('qbroad', info.qbroad ?? (mode === 'fit' ? 0 : ''));
  setAuto('rstep', info.step === null ? '' : Number(info.step.toPrecision(10)));
  if (!info.usable || info.reciprocal || info.nonXray) return;
  const lower = Math.max(info.start, 1.5, info.rpoly ?? 0);
  const preferredUpper = mode === 'mixture' ? 10 : 20;
  const upper = Math.min(info.end, 60, Math.max(preferredUpper, lower + 2));
  if (lower <= 59 && upper >= 0.5 && upper > lower) {
    setAuto('rmin', lower);
    setAuto('rmax', upper);
    setAuto('refine_lattice', true);
  }
}

function beginCurveUpload(workspace) {
  const tracker = pendingCurveUploads.get(workspace) || { active: 0, revision: 0, timer: null };
  pendingCurveUploads.set(workspace, tracker);
  clearTimeout(tracker.timer);
  tracker.active += 1;
  tracker.revision += 1;
  return () => { tracker.active -= 1; };
}

function queueCurveAnalysis(workspace) {
  const tracker = pendingCurveUploads.get(workspace);
  if (!tracker) return;
  clearTimeout(tracker.timer);
  const revision = tracker.revision;
  tracker.timer = setTimeout(() => {
    const { config, files, mode: target } = workspace;
    const curve = files[CURVE_INPUTS[target]];
    const trustedRecipe = target === 'mixture' && workspace.qmaxSource === 'recipe' && verifiedMixtureRecipe(curve);
    if (!curve || !uploadedCurves.has(curve) || !workspace.autoRunOnUpload || workspace.curveOverrides.length ||
        (target!=='search' && !trustedRecipe && !['header','inferred'].includes(workspace.qmaxSource)) || current() !== workspace || busy ||
        tracker.active || tracker.revision !== revision || $('input-readiness').dataset.ready !== 'true') return;
    const info = curveMetadata(curve);
    const { rmin, rmax } = config;
    const plainGR = target==='search' && /\.gr$/i.test(curve.name) && !info.labeled && !info.reciprocal && !info.nonXray;
    if (curveIssue(curve,target) || info.uncertain || (trustedRecipe ? !info.usableGrid : ((!info.trustedGR && !plainGR) || !info.usable)) ||
        rmin < Math.max(info.start, trustedRecipe ? 0 : (info.rpoly ?? 0)) ||
        rmax > info.end || (rmax - rmin) / info.step < 20 || rmax - rmin < 2 ||
        (target === 'mixture' && config.pdf_convention !== (trustedRecipe ? 'gudrunx-dofr' : 'gr'))) return;
    automaticRuns.add(workspace);
    try {
      ui['run-form'].requestSubmit(ui['run-button']);
    } finally {
      automaticRuns.delete(workspace);
    }
  }, 250);
}

function renderReductionSetup(workspace) {
  const target = $('reduction-setup-summary');
  target.hidden = workspace.mode !== 'reduce' || !workspace.reductionSetup;
  if (target.hidden) return;
  const setup = workspace.reductionSetup;
  if (setup.error) {
    target.replaceChildren(node('p','gr-import-warning',setup.error));
    return;
  }
  const config = workspace.config;
  setup.coverage = pairedCoverage(readPatternMetadata(workspace.files.sample_text),
    readPatternMetadata(workspace.files.background_text), config.axis, config.wavelength);
  const facts = [
    config.axis === 'two_theta' ? '2θ · °' : config.axis === 'q' ? 'Q · 1/Å' : '',
    config.axis === 'two_theta' && config.wavelength > 0 ? 'λ ' + formatValue(config.wavelength) + ' Å' : '',
    config.composition, config.density > 0 ? '密度 ' + formatValue(config.density) + ' g/cm³' : '',
    Number.isFinite(config.background_scale) ? '本底倍率 ' + formatValue(config.background_scale) : ''
  ].filter(Boolean);
  const lines = [node('p','gr-import-title',setup.source || '等待实验条件')];
  const instrument = setup.metadata?.instrument;
  if (instrument && (Number.isFinite(instrument.polarization) || Number.isFinite(instrument.azimuth))) {
    const values = [Number.isFinite(instrument.polarization) ? 'Polariz. ' + instrument.polarization : '',
      Number.isFinite(instrument.azimuth) ? 'Azimuth ' + instrument.azimuth + '°' : ''].filter(Boolean);
    lines.push(node('p','gr-import-facts','仪器记录 · ' + values.join(' · ') + '（仅记录，未用于校正）'));
  }
  if (facts.length) lines.push(node('p','gr-import-facts',facts.join(' · ')));
  if (config.qmax > config.qmin) lines.push(node('p','gr-import-qmax',
    '变换 Q ' + formatValue(config.qmin) + '–' + formatValue(config.qmax) + ' 1/Å'));
  if(['joint','balanced'].includes(config.reduction_method) && (!config.qmax || config.background_scale==='')) lines.push(node('p','gr-import-qmax',
    [!config.qmax?'自动选择 Qmax':'',config.background_scale===''?'自动试算空白倍率':''].filter(Boolean).join(' · ')));
  if (setup.coverage) lines.push(node('p','gr-import-facts','共同实测范围 ' +
    setup.coverage.map(formatValue).join('–') + ' 1/Å'));
  if (workspace.reductionOverrides.length) lines.push(node('p','gr-import-facts','含手动设置'));
  target.replaceChildren(...lines);
}

function applyReductionSetup(workspace) {
  const setup = planReduction(workspace.files.sample_text, workspace.files.background_text);
  if (!setup) return;
  const {config, ...evidence} = setup;
  for (const [key, value] of Object.entries(config)) {
    if (!workspace.reductionOverrides.includes(key)) workspace.config[key] = value;
  }
  workspace.reductionSetup = evidence;
  const tracker = pendingCurveUploads.get(workspace);
  clearTimeout(tracker.timer);
  const revision = tracker.revision;
  if (!evidence.automatic || evidence.error) return;
  tracker.timer = setTimeout(() => {
    if (current() === workspace && !busy && !tracker.active && tracker.revision === revision &&
        workspace.autoRunOnUpload && !workspace.reductionOverrides.length &&
        $('input-readiness').dataset.ready === 'true') {
      ui['run-form'].requestSubmit(ui['run-button']);
    }
  }, 250);
}

function workspaceFileCard(workspace, definition) {
  const curveKey = CURVE_INPUTS[workspace.mode];
  const reduction = workspace.mode === 'reduce';
  const card = fileCard(definition, workspace.files[definition.key], file => {
    workspace.files[definition.key] = file;
    if (definition.key === curveKey) {
      uploadedCurves.add(file);
      applyCurveSetup(workspace, file);
      renderConfig(workspace);
    }
    if (reduction) {
      applyReductionSetup(workspace);
      renderConfig(workspace);
    }
    workspace.example = null;
    workspace.upstream = null;
    card.replaceWith(workspaceFileCard(workspace, definition));
    renderProvenance(workspace);
    renderAxisControls(workspace);
    renderInputReadiness(workspace);
    renderStale(workspace);
    if (!busy) setStatus('');
    if (curveKey && !curveIssue(file,workspace.mode)) queueCurveAnalysis(workspace);
  }, 'input', curveKey || reduction ? () => beginCurveUpload(workspace) : null);
  const file = workspace.files[definition.key];
  if (file && definition.key === CURVE_INPUTS[workspace.mode]) {
    const summary = node('div', 'gr-import');
    renderCurveMetadata(workspace, summary);
    card.append(summary);
  }
  return card;
}

function renderFiles(workspace) {
  const controls = MODES[workspace.mode].files.map(definition => workspaceFileCard(workspace, definition));
  if(workspace.mode==='fit')for(const key of ['substrate_text','amorphous_text','tertiary_text'])if(workspace.files[key]){
    const label=key==='tertiary_text'?'第三相候选':key==='substrate_text'?'基底':'非晶';
    const item=node('div','gr-import',label+'参考 · '+workspace.files[key].name+'　');
    const clear=node('button','secondary','移除');clear.type='button';
    clear.onclick=()=>{if(busy)return;delete workspace.files[key];renderFiles(workspace);renderStale(workspace)};
    item.append(clear);controls.push(item);
  }
  if(workspace.mode==='fit' && workspace.files.secondary_text){
    const second=node('div','gr-import','第二相候选 · '+workspace.files.secondary_text.name+'　');
    const clear=node('button','secondary','移除');clear.type='button';
    clear.onclick=()=>{if(busy)return;delete workspace.files.secondary_text;delete workspace.files.tertiary_text;renderFiles(workspace);renderStale(workspace)};
    second.append(clear);controls.push(second);
  }
  ui['file-controls'].replaceChildren(...controls);
}

function renderProvenance(workspace) {
  const example = workspace.example;
  const message = [example?.title, example?.provenance].filter(Boolean).join(' · ');
  ui.provenance.textContent = message;
  ui.provenance.hidden = !message;
  const alternative = example?.gr_id && workspace.files.gr_text
    ? ({ search: 'mixture', mixture: 'search' })[workspace.mode] : null;
  const source = example?.sources?.dataset;
  if (!alternative && !source) return;
  const actions = node('span', 'button-row demo-input-actions');
  if (typeof source === 'string' && /^https:\/\/app\.momentum-transfer\.com\/database\/entries\/[a-f0-9-]+\/$/.test(source)) {
    const link = node('a', '', '数据来源');
    link.href = source;
    link.target = '_blank';
    link.rel = 'noopener noreferrer';
    actions.append(link);
  }
  if (alternative) {
    const label = alternative === 'search' ? '用这份数据做单相检索' : '用这份数据比较单相与双相';
    const button = node('button', 'secondary', label);
    button.type = 'button';
    button.addEventListener('click', () => loadExample(example.gr_id, alternative));
    actions.append(button);
  }
  ui.provenance.append(actions);
}

function collectRequest(workspace, checkFiles = true) {
  const config = { ...workspace.config };
  for (const [key, value] of Object.entries(config)) {
    if (value === '' || value === null) delete config[key];
  }
  if (workspace.mode === 'reduce' && config.axis !== 'two_theta' && config.ruland==null) delete config.wavelength;
  if (workspace.mode === 'mixture' && config.window !== 'soper-lorch') delete config.soper_lorch_width;
  if (typeof config.composition === 'string') config.composition = config.composition.trim();
  const request = {config,manual_fields:workspace.mode==='reduce'?workspace.reductionOverrides:
    [...(workspace.curveOverrides||[]),...(workspace.qmaxSource==='manual'?['qmax']:[])]};
  if(workspace.mode==='fit'&&workspace.qmaxSource==='inferred')request.estimate_qmax=true;
  if (workspace.upstream && ['fit','mixture','reduce','search'].includes(workspace.mode)) request.provenance = workspace.upstream;
  const setup = workspace.mode === 'reduce' ? workspace.reductionSetup : null;
  const reductionSetup = setup && !setup.error ? {
    source: setup.source,
    profile: setup.profile,
    metadata: setup.metadata,
    common_q_coverage: setup.coverage,
    manual_fields: [...workspace.reductionOverrides]
  } : undefined;
  for (const definition of MODES[workspace.mode].files) {
    const file = workspace.files[definition.key];
    if (!file && checkFiles) throw new Error(`请载入${definition.label}。`);
    request[definition.key] = file?.text;
  }
  if(workspace.mode==='fit')for(const key of ['substrate_text','amorphous_text','tertiary_text'])if(workspace.files[key])request[key]=workspace.files[key].text;
  if (workspace.mode==='fit' && workspace.files.secondary_text)request.secondary_text=workspace.files.secondary_text.text;
  const names = Object.fromEntries(Object.entries(workspace.files).map(([key, file]) => [key, file.name]));
  return { request, names, qmaxSource: workspace.qmaxSource, reductionSetup };
}

function matchesRun(workspace, draft) {
  const previous = workspace.run.request;
  const configKeys = new Set([...Object.keys(draft.config), ...Object.keys(previous.config)]);
  const sameConfig = [...configKeys].every(key => draft.config[key] === previous.config[key]);
  const sameFiles = MODES[workspace.mode].files.every(({ key }) => draft[key] === previous[key]);
  return sameConfig && sameFiles && draft.secondary_text===previous.secondary_text && ['substrate_text','amorphous_text','tertiary_text'].every(k=>draft[k]===previous[k]);
}

function invalidateLinked(workspace) {
  if(workspace.mode==='reduce')for(const next of Object.values(workspaces)){
    if(next!==workspace && next.run && (next.upstream?.origin==='native_reduction' ||
       next.run.result.lineage?.origin==='native_reduction'||next.qmaxSource==='reduction'))next.needsReview=true;
  }
}
function renderStale(workspace) {
  if (!workspace.run) return;
  const match=matchesRun(workspace,collectRequest(workspace,false).request);
  if (!match)invalidateLinked(workspace);
  ui['stale-results'].hidden=match && !workspace.needsReview;
  if(!ui['stale-results'].hidden && workbenchReportData?.stages.some(s=>s.mode===workspace.mode || workspaces[s.mode]?.needsReview)){
    clearWorkbenchReport();
    if (quickSession && !quickRunning) {quickSession.message='输入已变化，请重新运行。';quickSession.steps=[];quickSession.views=[];quickSession.state='review';renderQuick();}
  }
}

function renderMode() {
  const workspace = current();
  const definition = MODES[mode];
  quickWorkspaceVisibility();
  for (const key of Object.keys(MODES)) ui['mode-' + key].setAttribute('aria-pressed', String(mode === key));
  $('curve-workspace').hidden = mode === 'imaging';
  $('imaging-workspace').hidden = mode !== 'imaging';
  if (mode === 'imaging') {
    chartObserver.disconnect();
    showImaging();
    return;
  }
  ui['analyze-button'].hidden = mode !== 'reduce';
  ui['input-description'].textContent = definition.description;
  $('auto-refit-button').hidden=mode!=='fit';
  ui['run-button'].textContent = quickSession?.resume?.workspace===workspace && quickSession.state==='review'
    ? '确认条件并继续' : definition.action;
  ui['result-title'].textContent = definition.title;
  renderFiles(workspace);
  renderConfig(workspace);
  renderProvenance(workspace);
  renderResult(workspace);
}

async function requestApi(path, payload) {
  let response;
  try {
    response = await fetch(path, payload ? {
      method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(payload)
    } : { headers: { Accept: 'application/json' } });
  } catch {
    throw new Error('连接服务失败。请确认工作台服务正在运行。');
  }
  const result = await response.json().catch(() => null);
  if (result?.error) {
    if(result.error.component_diagnostic){
      const err=new Error(result.error.message);
      err.diagnosis=result.error.component_diagnostic;
      throw err;
    }
    const { message, code } = result.error;
    throw new Error([message, code ? `(${code})` : ''].filter(Boolean).join(' '));
  }
  if (!response.ok || !result) throw new Error(`服务返回异常（HTTP ${response.status}）。`);
  return result;
}

function validateRequest(workspaceMode, { config, sample_text, background_text }) {
  const curve = workspaces[workspaceMode].files[CURVE_INPUTS[workspaceMode]];
  const info = curve && curveMetadata(curve);
  if (curveIssue(curve,workspaceMode)) throw new Error(curveIssue(curve,workspaceMode));
  if (info?.reciprocal) throw new Error('请上传实空间曲线，或先把一维强度归约为 G(r)。');
  if (info?.nonXray) throw new Error('文件为非 X 射线数据，当前工作台使用 X 射线模型。');
  if (info?.rows>100000 && workspaceMode==='fit') throw new Error('当前模块最多读取 100,000 行原始数据。');
  if (workspaceMode === 'search' || workspaceMode === 'mixture') {
    if (needsElements(workspaceMode) && !config.elements?.trim()) throw new Error('请填写元素种类。');
    if (config.rmin != null && config.rmax != null && config.rmax <= config.rmin) {
      throw new Error('拟合 r 上限必须大于下限。');
    }
    return;
  }
  if (workspaceMode === 'fit') {
    if (config.rmax <= config.rmin) throw new Error('拟合 r 上限必须大于下限。');
    if (config.rstep === 0) throw new Error('原始 r 步长必须为正值，亦可留空从文件读取。');
    return;
  }
  // The engine reports duplicate inputs before trying to interpret their axis or wavelength.
  if (sameReductionText(sample_text, background_text)) return;
  if (workspaces[workspaceMode].reductionSetup?.error) {
    throw new Error(workspaces[workspaceMode].reductionSetup.error);
  }
  if (!config.axis || !config.axis_unit) throw new Error('请确认散射横轴及其单位。');
  if (!['joint','balanced'].includes(config.reduction_method) && (!(config.qmax>config.qmin)|| config.background_scale==null)) throw new Error('旧版归约需要明确的 Qmax 与空白倍率。');
  if (config.scale_from!=null && config.ruland==null) throw new Error('高 Q 定标起点仅与 Ruland 修正配合使用。');
  if (config.qmax <= config.qmin) throw new Error('Q 上限必须大于下限。');
  if (!config.composition) throw new Error('请填写化学组成。');
  if (config.density <= 0) throw new Error('质量密度必须为正值。');
  if (config.axis === 'two_theta' && config.wavelength <= 0) throw new Error('波长必须为正值。');
  if (config.rmax <= 0 || config.rstep <= 0) throw new Error('r 上限与步长必须为正值。');
}

async function runBaseline(event) {
  event.preventDefault();
  if (busy) return;
  const workspace = current();
  const tracker = pendingCurveUploads.get(workspace);
  if (tracker) clearTimeout(tracker.timer);
  if (tracker?.active) {
    setStatus('正在读取文件，完成后可运行。');
    return;
  }
  try {
    const snapshot = collectRequest(workspace);
    const repeatAutomatic = workspace.run?.request.automatic_fit === true &&
      matchesRun(workspace, snapshot.request);
    if (mode === 'fit' && (event.submitter === $('auto-refit-button') || automaticRuns.has(workspace) || repeatAutomatic || ['substrate_text','amorphous_text','tertiary_text'].some(k=>snapshot.request[k]) || snapshot.request.secondary_text)) {
      snapshot.request.automatic_fit = true;
      snapshot.request.estimate_qdamp = curveMetadata(workspace.files.pdf_text).qdamp === null;
    }
    validateRequest(mode, snapshot.request);
    setBusy(true);
    if (mode === 'reduce' && event.submitter === ui['analyze-button']) {
      setStatus('正在归约并逐个拟合单相候选…');
      const pair = await requestApi('/api/analyze', snapshot.request);
      validateResult('reduce', pair.reduction);
      if (snapshot.reductionSetup) pair.reduction.reduction_setup = snapshot.reductionSetup;
      workspace.run = { ...snapshot, result: pair.reduction };
      workspace.comparison = null;
      workspace.variant = null;
      if (pair.status === 'partial') {
        renderResult(workspace);
        setStatus('归约已保存。检索未完成：' + pair.search_error.message, 'error');
        return;
      }
      validateResult('search', pair.search);
      if (snapshot.reductionSetup) pair.search.lineage.reduction_setup = snapshot.reductionSetup;
      const next = newWorkspace('search');
      next.config = { ...next.config, ...pair.search_config };
      next.qmaxSource = 'reduction';
      next.files.gr_text = { name: 'reduced.gr', text: pair.gr_text,experiment:pair.reduction.experiment };
      next.example = { title: '本项目归约得到的 G(r)', provenance: workspace.example?.title || snapshot.names.sample_text };
      next.run = { ...collectRequest(next), result: pair.search };
      workspaces.search = next;
      mode = 'search';
      renderMode();
      if(!quickRunning) publishWorkbenchReport({files:Object.values(snapshot.names),steps:[],stages:['reduce','search'].map(workbenchReportStage),state:'done',message:'归约与单相比较完成。'});
      setStatus('归约与单相比较完成。');
      return;
    }
    setStatus('正在运行…');
    const result = await requestApi('/api/'+mode, snapshot.request);
    if(workspace.mode==='reduce' && workspace.run && workspace.run.result.gr_text!==result.gr_text)invalidateLinked(workspace);
    validateResult(mode, result);
    if (mode === 'mixture') workspace.selectedModel = null;
    if (snapshot.reductionSetup) result.reduction_setup = snapshot.reductionSetup;
    if (mode === 'search' && workspace.run?.result.lineage.origin === 'native_reduction' &&
        result.lineage.gr_sha256 === workspace.run.result.lineage.gr_sha256) {
      result.lineage = { ...workspace.run.result.lineage, ...result.lineage, origin: 'native_reduction' };
      result.workflow_warnings = [...(workspace.run.result.workflow_warnings || [])];
      if (result.diagnostics?.settings.qmax !== result.lineage.reduction_settings.qmax) {
        result.workflow_warnings = result.workflow_warnings.filter(message => !message.includes('相同 Qmax'));
        result.workflow_warnings.push('当前拟合 Qmax 与生成该 G(r) 的归约 Qmax 不同。');
      }
    }
    workspace.needsReview=false;
    workspace.run = { ...snapshot, result };
    workspace.comparison = null;
    workspace.variant = null;
    renderResult(workspace);
    if (!quickRunning) refreshManualReport(workspace);
    if (['search','mixture'].includes(mode)) {
      const label = result.decision?.title || {no_candidate:'冻结库内无匹配候选',no_valid_comparison:'缺少有效的单／双相比较',no_valid_fit:'没有有效的拟合',
        evidence_insufficient:'双相证据不足',crystalline_evidence_insufficient:'晶相证据不足',
        insufficient_candidate_families:'仅有一个有效结构家族',ranked_candidates:'单相候选已排序',
        candidate_pair_supported:'库内双相候选获得支持'}[result.status];
      setStatus(label ? '运行完成 · '+label : '运行完成。');
    } else if (result.fit_strategy?.mode === 'automatic') {
      setStatus('自动拟合完成。');
    } else setStatus('运行完成。');
  } catch (error) {
    if(error.diagnosis){
      if(quickRunning && quickSession.local)quickSession.local.boundary=error.diagnosis;
      else LocalPDF.diagnose(error.diagnosis);
    }
    setStatus(error.message, 'error');
  } finally {
    setBusy(false);
  }
}

function exampleFileName(example, key, fileText) {
  if (key === 'structure_text') return /^\s*data_/mi.test(fileText) ? 'Ni.cif' : 'Ni.stru';
  if (key === 'pdf_text') return 'Ni.gr';
  if (example === 'duplicate') return key === 'sample_text' ? 'duplicate-sample.xy' : 'duplicate-background.xy';
  return key === 'sample_text' ? 'glass-sample.xy' : 'glass-background.xy';
}

const demoDialog = $('demo-dialog');
const demoStatus = $('demo-status');

// Keep the bundled examples usable without optional research data.
requestApi('/api/examples').then(({optional}) => {
  for (const node of document.querySelectorAll('[data-optional]')) {
    node.hidden = !optional.includes(node.dataset.optional);
  }
}).catch(() => { /* The optional index does not gate user uploads. */ });

async function loadExample(example, requestedMode) {
  if (busy) return;
  const statusTarget = demoDialog.open ? demoStatus : ui.status;
  setBusy(true);
  setStatus('正在加载示例数据…', 'info', statusTarget);
  try {
    if (example === 'esrf-lab6') {
      if (!await loadImagingDemo()) {
        setStatus('', 'info', statusTarget);
        return;
      }
      mode = 'imaging';
      renderMode();
      demoDialog.close();
      setStatus('示例已载入。可以手动预览图像或开始标定。', 'info', $('image-status'));
      return;
    }
    const data = await requestApi(`/api/examples/${encodeURIComponent(example)}`);
    const target = requestedMode || data.mode;
    if (!Object.hasOwn(MODES, target) || !isRecord(data.config)
        || (data.mode !== target && !data.modes?.includes(target))) {
      throw new Error('该示例与所选分析方式不兼容。');
    }
    const workspace = newWorkspace(target);
    if (example === 'glass') workspace.peakWindow = [1.4, 1.9];
    workspace.config = { ...workspace.config, ...data.config };
    if (CURVE_INPUTS[target] && Object.hasOwn(data.config, 'qmax')) workspace.qmaxSource = 'example';
    for (const { key } of MODES[target].files) {
      if (typeof data[key] !== 'string' || !data[key].trim()) throw new Error('示例输入不完整。');
      workspace.files[key] = { text: data[key], name: data.names?.[key] || exampleFileName(example, key, data[key]) };
    }
    if(CURVE_INPUTS[target]) {
      const key=CURVE_INPUTS[target];
      workspace.files[key]=await reviewed(workspace.files[key]);
    }
    if(CURVE_INPUTS[target]){
      applyCurveSetup(workspace,workspace.files[CURVE_INPUTS[target]]);
      Object.assign(workspace.config,data.config);
    }
    workspace.example = { title: data.title, provenance: data.provenance, sources: data.sources };
    if (data.modes?.length > 1) {
      workspace.example.gr_id = example;
      workspace.example.qmax = data.config.qmax;
    }

    const previous = workspaces[target];
    if ((previous.run || Object.keys(previous.files).length)
        && !window.confirm(`加载示例将替换「${ui[`mode-${target}`].textContent}」中现有的数据与结果。继续吗？`)) {
      setStatus('', 'info', statusTarget);
      return;
    }
    workspaces[target] = workspace;
    mode = target;
    renderMode();
    if (demoDialog.open) demoDialog.close();
    setStatus('示例已载入。检查文件和条件后，可调整参数并运行分析。');
  } catch (error) {
    setStatus(error.message, 'error', statusTarget);
  } finally {
    setBusy(false);
  }
}

const LABELS = {
  background_grid_aligned: '样品与本底坐标一致',
  grid_peak_r: '网格峰位（Å）', grid_peak_height: '峰高（1/Å²）',
  rw: 'Rw', rwp: 'Rwp', scale: '比例因子', qdamp: 'Qdamp（1/Å）', qbroad: 'Qbroad（1/Å）',
  delta2: 'δ₂（Å²）', lattice_a: 'a（Å）', lattice_b: 'b（Å）', lattice_c: 'c（Å）',
  density: '质量密度（g/cm³）', number_density: '原子数密度（1/Å³）', composition: '化学组成',
  wavelength: '波长（Å）', qmin: 'Q 下限（1/Å）', qmax: 'Q 上限（1/Å）',
  rmin: 'r 下限（Å）', rmax: 'r 上限（Å）', rstep: 'r 步长（Å）', background_scale: '背景倍率',
  axis: '横轴类型', axis_unit: '横轴单位', window: '变换窗函数',
  sample_points: '样品数据点', background_points: '背景数据点', points: '数据点',
  q_points: 'Q 点数', r_points: 'r 点数', n_points: '数据点', fit_points: '拟合点数',
  refine_adp: '精修热位移', refine_delta2: '精修 δ₂', refine_lattice: '精修晶格参数',
  refine_qdamp: '精修 Qdamp', refine_scale: '精修比例因子',
  a: 'a（Å）', b: 'b（Å）', c: 'c（Å）', alpha: 'α（°）', beta: 'β（°）', gamma: 'γ（°）',
  uiso: 'Uiso（Å²）', u_iso: 'Uiso（Å²）', u_iso_groups: '各组 Uiso（Å²）', u11: 'U₁₁（Å²）', u22: 'U₂₂（Å²）', u33: 'U₃₃（Å²）',
  atom_count: '结构原子数', weighting: '拟合权重', atomic_density: '原子数密度（1/Å³）',
  normalization_scale: '归一化因子', high_q_mean_s: '高 Q 端 S(Q) 均值',
  smooth:'慢变校正',low_r_method:'基函数',correction_domain:'校正域',correction_coefficients:'慢变项系数',qmaxinst:'归一化上限（1/Å）',scale_tolerance:'倍率相对容差',ruland:'Ruland（Å）',scale_from:'定标起点（1/Å）',
  reduction_method:'归约设置', flat_background:'额外平坦本底', kmn_scale:'原始 KMN 因子',
  s_divisor:'S(Q) 归一化除数', residual_polynomial:'平滑校正系数（偶次幂）',
  high_q_rms_s_minus_one: '高 Q 端 S(Q) − 1 均方根', high_q_min: '高 Q 区间起点（1/Å）',
  radial_resolution: 'π / Qmax（Å）', negative_intensity_fraction: '扣除背景后负强度比例',
  sample_q_min: '样品最小 Q（1/Å）', sample_q_max: '样品最大 Q（1/Å）',
  background_q_min: '背景最小 Q（1/Å）', background_q_max: '背景最大 Q（1/Å）',
  source_format: '结构文件格式', radiation: '辐射类型', normalization: '归一化方法',
  normalization_attenuation: '归一化衰减', structure_factor: '结构因子定义',
  scattering_factors: '散射因子来源', scattering_reference: '散射计算引擎',
  low_q_extrapolation: '低 Q 外推', transform: '变换方法'
};

function isRecord(value) {
  return value !== null && typeof value === 'object' && !Array.isArray(value);
}

function validateResult(resultMode, result) {
  if (resultMode === 'mixture') {
    validateMixture(result);
    return;
  }
  if (resultMode === 'search') {
    if (!isRecord(result) || !Array.isArray(result.ranked) || !isRecord(result.lineage)) {
      throw new Error('项目缺少候选记录或数据来源。');
    }
    for (const model of result.ranked) {
      if (!isRecord(model) || typeof model.id !== 'string' || !Number.isFinite(model.rw)) throw new Error('候选模型格式异常。');
      validateResult('fit', model.fit);
    }
    return;
  }
  const curves = resultMode === 'fit' ? [['fit', 4]] : [['reciprocal', 4], ['pdf', 2]];
  if (!isRecord(result) || typeof result.engine !== 'string' || !isRecord(result.curves) || !isRecord(result.summary)) {
    throw new Error('计算结果格式异常。');
  }
  for (const [key, minimumColumns] of curves) {
    const rows = result.curves[key];
    if (!Array.isArray(rows) || rows.length < 2 || rows.some(row =>
      !Array.isArray(row) || row.length < minimumColumns || !row.slice(0, minimumColumns).every(Number.isFinite)
    )) {
      throw new Error(`计算结果缺少有效的 ${key} 曲线。`);
    }
  }
}

function formatValue(value) {
  if (typeof value === 'number') {
    const magnitude = Math.abs(value);
    return magnitude && (magnitude <= 1e-5 || magnitude >= 1e7) ? value.toExponential(4) : NUMBER_FORMAT.format(value);
  }
  if (value === true) return '是';
  if (value === false) return '否';
  if (value === null || value === undefined) return '—';
  if (Array.isArray(value)) return value.map(formatValue).join(', ');
  if (isRecord(value)) return JSON.stringify(value);
  const translated = { '1/angstrom': '1/Å', degrees: '度', two_theta: '2θ', q: 'Q', lorch: 'Lorch', none: '无',
    auto:'自动评估',kmn:'原始 KMN', high_q_low_r:'高 Q 定标与低 r 校正',krogh_moe_norman:'Krogh–Moe–Norman' };
  return Object.hasOwn(translated, value) ? translated[value] : String(value);
}

function flattenEntries(record, path = []) {
  const entries = [];
  for (const [key, value] of Object.entries(record || {})) {
    if (isRecord(value)) entries.push(...flattenEntries(value, [...path, key]));
    else entries.push([[...path, key], value]);
  }
  return entries;
}

function metricName(path) {
  const key = path.at(-1);
  const leaf = LABELS[key.toLowerCase()] || key.replaceAll('_', ' ');
  if (path.length === 1 || ['parameters', 'params', 'lattice', 'lattice_parameters'].includes(path[0])) return leaf;
  return `${path[0]} · ${leaf}`;
}

function renderMetrics(container, object) {
  container.replaceChildren(...flattenEntries(object).map(([path, value]) => {
    const item = node('div');
    item.append(node('dt', '', metricName(path)), node('dd', '', formatValue(value)));
    return item;
  }));
}

function renderWarnings(container, warnings) {
  const list = Array.isArray(warnings) ? warnings : [];
  container.replaceChildren(...list.map(warning => node('li', '', warning?.message ?? formatValue(warning))));
  container.hidden = !list.length;
}


function resultOverview(metrics, interpretation) {
  const el = $('result-overview');
  el.replaceChildren();
  if (Object.keys(metrics).length) {
    const row = node('dl', 'result-metrics');
    for (const [label, value] of Object.entries(metrics)) {
      const item = node('div');
      item.append(node('dt', '', label), node('dd', '', String(value)));
      row.append(item);
    }
    el.append(row);
  }
  if (interpretation) el.append(node('p', 'result-reading', interpretation));
  el.hidden = !el.childElementCount;
}

function renderFitOverview(summary, plan, joint, model) {
  const metrics = {[plan ? '最终全窗 Rw' : 'Rw']: formatValue(summary.rw)};
  if(joint?.models?.length){
    delete metrics[plan?'最终全窗 Rw':'Rw'];
    metrics['主图单结构 Rw']=formatValue(summary.rw);
    metrics[(joint.selected.length?joint.selected.join('+'):joint.anchors?.length?'骨架':'待核')+' 试算 Rw']=formatValue(joint.rw);
    metrics['试算留段 Rw']=formatValue(joint.cv);
  }
  if (plan?.baseline&&!joint?.models?.length) metrics['仅比例 Rw'] = plan.baseline;
  if (plan?.cv&&!joint?.models?.length) metrics['合并留出 Rw'] = plan.cv;
  metrics['拟合点'] = summary.r_points;
  resultOverview(metrics, joint?.models?.length?(model?.description || '主图显示单结构精修。多相判读见联合精修。'):plan?.selected ? '自动精修保留参数 · ' + plan.selected
    : '查看残差是否在特定 r 区间持续偏离。Rw 适合在同一数据、区间和权重下比较。');
  if (!plan) return;
  const fitted = [['a', summary.a, 'Å'], ['b', summary.b, 'Å'], ['c', summary.c, 'Å'],
    ['Uiso', summary.u_iso, 'Å²'], ...(summary.u_iso_groups || []).map((u, i) => ['U'+(i+1), u, 'Å²']),
    ['Qdamp', summary.qdamp, '1/Å'], ['δ₂', summary.delta2, 'Å²'], ['比例', summary.scale, '']];
  const equal = summary.a === summary.b && summary.a === summary.c;
  if (equal) fitted.splice(0, 3, ['a=b=c', summary.a, 'Å']);
  $('result-overview').append(node('p', 'section-help', '模型终值　' +
    fitted.filter(([, value]) => Number.isFinite(value)).map(([name, value, unit]) =>
      name + ' ' + formatValue(value) + ' ' + unit).join('　')));
  const details = node('details', 'fit-plan');
  details.append(node('summary', '', plan.folds.length
    ? `参数约束、试配与 ${plan.folds.length} 段留出验证` : '自动拟合依据与试配记录'));
  for (const [name, value] of plan.parameters) details.append(node('p', '', name + ' · ' + value));
  if (plan.constraints.length) {
    const constraints = node('ul');
    for (const text of plan.constraints) constraints.append(node('li', '', text));
    details.append(constraints);
  }
  details.append(node('p', 'section-help', plan.note));
  const steps = node('ol');
  for (const check of plan.checks) {
    const step = node('li');
    step.append(node('strong', '', check.step + ' · ' + check.decision));
    if (check.reason) step.append(node('p', '', check.reason));
    const scores = [['训练', check.training], ['留出', check.holdout], ['全窗', check.full]]
      .filter(([, value]) => value).map(([name, value]) => name + ' Rw ' + value);
    if (scores.length) step.append(node('p', 'section-help', scores.join('　')));
    if (check.folds.length) step.append(node('p', 'section-help', '逐段 Rw · ' + check.folds.map(v => v || '—').join('、')));
    steps.append(step);
  }
  if (steps.childElementCount) details.append(steps);
  $('result-overview').append(details);
}

function outputButton(box, id, label, action) {
  const button = node('button', 'secondary', label);
  button.type = 'button';
  button.id = id;
  button.addEventListener('click', action);
  box.append(button);
}

function writeCsv(name, columns, rows) {
  downloadText(name + '.csv', [columns.join(','), ...rows.map(row => row.join(','))].join('\n') + '\n', 'text/csv');
}

function prepareReducedCurve(workspace, target) {
  const old = workspaces[target];
  if ((old.run || Object.keys(old.files).length)
      && !window.confirm('该分析方式已有输入与结果。用本次归约的 G(r) 替换？')) return;
  workspaces[target] = reducedCurveWorkspace(workspace, target);
  mode = target;
  renderMode();
  setStatus('已载入归约曲线。确认拟合条件后可运行。');
}

function exportedCurve(result) {
  if(result.gr_text)return result.gr_text;
  const s=result.settings;
  const header=['# mode = xray',...['qmin','qmax','composition','window'].filter(k=>s[k]!=null).map(k=>'# '+k+' = '+s[k]),'#L r(Å) G(Å^-2)'];
  return header.join('\n')+'\n'+result.curves.pdf.map(row=>row.join(' ')).join('\n')+'\n';
}
function reducedCurveWorkspace(workspace, target) {
  const {result, names} = workspace.run;
  const next = newWorkspace(target);
  const qmax = result.settings.qmax;
  const text = exportedCurve(result);
  next.files.gr_text = { name: downloadStem(names.sample_text) + '-reduced.gr', text,experiment:result.experiment };
  applyCurveSetup(next,next.files.gr_text);
  next.config.elements = headerElements('# composition = '+result.settings.composition);
  next.config.qmax = qmax;
  next.qmaxSource = 'reduction';
  next.example = { title: '归约输出的 G(r)', provenance: `来自 ${names.sample_text} 与 ${names.background_text}` };
  if (target === 'mixture' || target === 'search') {
    next.config.window = result.settings.window;
    next.upstream = {
      origin: 'native_reduction', input_hashes: result.input_hashes, reduction_settings: result.settings,
      reduction_engine: result.engine, reduction_warnings: result.warnings,
      input_roles: { sample_text: 'sample_intensity', background_text: 'background_intensity' },
      intensity_axis: result.settings.axis, intensity_axis_unit: result.settings.axis_unit,
      reduction_setup: workspace.run.reductionSetup,
      submitted_2d_provenance: workspace.upstream
    };
  } else if (result.settings.window !== 'none') {
    next.example.provenance += ' · 归约加窗与单相候选计算的处理条件可能有差别。';
  }
  return next;
}

function renderRunExports(workspace) {
  const {result, request, names} = workspace.run;
  const box = $('run-exports');
  const fit = workspace.mode === 'fit';
  const stem = downloadStem(names[fit ? 'pdf_text' : 'sample_text']);
  const curves = result.curves;
  box.replaceChildren();
  box.hidden = false;
  if (fit) {
    outputButton(box, 'export-fit-result', '拟合与残差 CSV', () =>
      writeCsv(stem + '-fit', ['r_A','G_obs_A^-2','G_calc_A^-2','residual_A^-2'], curves.fit));
    if (result.model_export) box.append(node('p','section-help',result.model_export.description));
    if (result.refined_cif) {
      outputButton(box,'export-refined-cif','主图结构 .cif (P1)',()=>
        downloadText(stem+'-primary-'+result.model_export.role+'.cif',result.refined_cif,'text/plain'));
    }
    if (typeof result.refined_structure === 'string' && result.refined_structure.trim()) {
      outputButton(box, 'export-refined-structure', '精修结构 .stru', () =>
        downloadText(stem + '-refined.stru', result.refined_structure, 'text/plain'));
    }
  } else {
    outputButton(box, 'export-reduced-gr', '下载 G(r)', () =>
      downloadText(stem + '-reduced.gr', exportedCurve(result), 'text/plain'));
    outputButton(box, 'export-reduced-reciprocal', 'Q 空间 CSV', () =>
      writeCsv(stem + '-reciprocal', ['Q_A^-1','I_corrected_au','S_Q','F_Q_A^-1'], curves.reciprocal));
    outputButton(box, 'export-reduced-pdf-csv', 'G(r) CSV', () =>
      writeCsv(stem + '-pdf', ['r_A','G_A^-2'], curves.pdf));
    const next = node('select', 'next-analysis');
    next.id = 'reduced-next';
    next.setAttribute('aria-label', '用本次生成的 G(r) 开始分析');
    fillOptions(next, [['','用此 G(r) 继续分析…'], ['search','单相检索'], ['mixture','单相与双相比较']]);
    next.addEventListener('change', () => {
      const target = next.value;
      next.value = '';
      if (target) prepareReducedCurve(workspace, target);
    });
    box.append(next);
  }
  outputButton(box, 'export-run-record', '运行记录 JSON', () =>
    downloadText(stem + '-run.json', JSON.stringify({
      mode: workspace.mode, inputs: names, requested_settings: request.config, result,
      ...(workspace.upstream ? {input_provenance:workspace.upstream} : {}),
      ...(workspace.comparison ? {comparison:workspace.comparison} : {})
    }, null, 2), 'application/json'));
}

function renderResult(workspace) {
  const run = workspace.run;
  ui['result-content'].hidden = !run;
  ui['empty-state'].hidden = !!run;
  ui['run-engine'].hidden = !run;
  setStatus('', 'info', ui['compare-status']);
  chartObserver.disconnect();
  ui.charts.replaceChildren();
  const candidateMode = ['search','mixture'].includes(workspace.mode);
  $('candidate-selection').hidden = true;
  $('candidate-selection').replaceChildren();
  if (workspace.mode === 'search') ui['rank-panel'].before(ui.charts);
  else ui['settings-details'].before(ui.charts);
  $('candidate-exports').hidden = true;
  $('candidate-exports').replaceChildren();
  $('run-exports').replaceChildren();
  $('run-exports').hidden = true;
  $('result-inputs').hidden = !run;
  $('result-inputs').textContent = run ? Object.values(run.names).join(' · ') : '';
  $('metrics-details').hidden = false;
  resultOverview({}, '');
  ui['rank-panel'].hidden = !run || !candidateMode;
  ui['compare-section'].hidden = candidateMode;
  $('experiment-card')?.remove();
  if(run?.result.experiment) {
    const card=receiptPanel(run.result.experiment);
    card.id='experiment-card';ui.summary.before(card);
  }
  if (!run) { ui['stale-results'].hidden = true; return; }

  const result = run.result;
  if (workspace.mode === 'mixture') {
    renderStale(workspace);
    renderMixture(workspace);
    return;
  }
  if (workspace.mode === 'search') {
    renderStale(workspace);
    renderSearch(workspace);
    return;
  }
  ui['run-engine'].textContent = result.engine;
  renderStale(workspace);
  const summary = result.summary;
  const plan = result.fit_strategy && PdfWorkbenchReport.fitPlan(result.fit_strategy);
  if (workspace.mode === 'fit') {
    renderFitOverview(summary, plan, result.model_review?.joint, result.model_export);
  } else {
    const qRange = `${formatValue(summary.qmin)}–${formatValue(summary.qmax)} 1/Å`;
    const pick=result.selection;
    if (pick) {
      resultOverview({'空白倍率':formatValue(pick.scale),'归一化上限':formatValue(pick.qmaxinst)+' 1/Å',
         ['变换 Qmax · '+pick.cutoff_source]:formatValue(pick.qmax)+' 1/Å'},
        pick.scale_source+'。'+(result.settings.ruland?'Ruland '+formatValue(result.settings.ruland)+' Å。':'')+pick.amplitude+'。');
      const box=$('result-overview'),d=pick.diagnostics,detail=node('details','');
      box.append(node('p','result-reading','高 Q 平均 S(Q) '+formatValue(d.mean)+'　·　低 r 复查 RMS '+formatValue(d.check)+' 1/Å²　·　稳定截断点 '+
        (pick.stable_qmax.map(x=>x.toFixed(2)).join(' / ')||'未通过')+' 1/Å'));
      detail.append(node('summary','','查看空白与截断试算依据'));
      if(pick.policy==='balanced-v1'){
        const f=v=>Number(v).toFixed(3), b=pick.background_bound, m=pick.drift, t=pick.sensitivity;
        const hint=b?'默认倍率下负强度 '+(100*b.negative_before).toFixed(1)+'%，试算上界 '+f(b.ceiling)+'。':'';
        const retry=pick.response_retry;
        if(retry?.applied)box.append(node('p','result-reading','高 Q 尾段复查 · 从 '+f(retry.initial)+' 缩至 '+f(retry.chosen)+' 1/Å。相邻上限复算的短程谱差 '+f(retry.relative_change*100)+'%。'));
        const change=m?.applied?'慢变项校正后，留出 RMS 从 '+f(m.hold_before)+' 降至 '+f(m.hold_after)+' 1/Å²。':'';
        box.append(node('p','result-reading',(pick.review?'需复核 · ':'相对谱形 · ')+hint+change+
          (t?.peak?'空白倍率 ±2.5% 时，'+t.peak.toFixed(2)+' Å 附近峰位最大移动 '+t.peak_shift.toFixed(2)+' Å。':'')));
        if(m)detail.append(node('p','result-reading',m.reason+(m.applied?' 估计 0.03–0.78 Å，留出 0.84–1.20 Å。':'') ));
        if(t?.peak)detail.append(node('p','result-reading','固定归一化和窗，局部峰高变化上限 '+(100*t.height_change).toFixed(1)+'%。该值仅描述扰动敏感性。'));
        detail.append(node('p','result-reading','空白试算先于慢变项校正。归一化使用有效测量范围，最终变换仅使用选定的 Q 区间。'));
      }
      detail.append(node('p','result-reading',result.calibration.reason));
      for(const item of pick.background_trials) detail.append(node('p','result-reading','倍率 '+formatValue(item.scale)+'　'+
        (item.rejected || '低 r 估计 / 复查 RMS　'+formatValue(item.near)+' / '+formatValue(item.check)+' 1/Å²　高 Q 斜率 '+formatValue(item.slope)+' Å')));
      for(const item of pick.q_trials) detail.append(node('p','result-reading','Qmax '+formatValue(item.qmax)+' 1/Å　曲线变化 '+
           (100*item.relative_change).toFixed(1)+'%　强峰位移 '+formatValue(item.peak_shift)+' Å　'+(item.stable?'稳定':'需核对')));
      detail.append(node('p','result-reading','同一 F(Q) 切换窗函数后，0.5–5.5 Å 曲线相对变化 '+(100*pick.other_window_relative_change).toFixed(1)+'%。'));
      box.append(detail);
    } else resultOverview({'变换 Q 区间':qRange, 'G(r) 点数':summary.r_points, '高 Q 平均 S(Q)':formatValue(summary.high_q_mean_s)},
      result.calibration?.applied ? '自动归约 · 额外平坦本底 '+formatValue(result.calibration.flat)+
        '，0.82–1.16 Å 检查区均方根偏差由 '+formatValue(result.calibration.before.check_rmse)+
        ' 变为 '+formatValue(result.calibration.after.check_rmse)+' 1/Å²。' :
        result.calibration?.reason || '检查高 Q 段的 S(Q) 是否接近 1，并对照背景扣除和 F(Q) 后再解释 G(r) 峰。');
  }
  renderRunExports(workspace);
  renderMetrics(ui.summary, summary);
  ui['settings-details'].hidden = !Object.keys(result.settings || run.request.config).length;
  const settings = result.settings || run.request.config;
  renderMetrics(ui['run-settings'], plan ? {
    ...settings, '自动拟合步骤': plan.checks.map(check => check.step + ' ' + check.decision).join(' · '),
    '自动拟合保留参数': plan.selected
  } : settings);
  renderWarnings(ui.warnings, result.warnings);
  fillOptions(ui['variant-type'], MODES[workspace.mode].variants);
  if (!workspace.variant) workspace.variant = newVariant(workspace.mode, MODES[workspace.mode].variants[0][0]);
  ui['variant-type'].value = workspace.variant.type;
  renderVariantFields(workspace);
  renderComparison(workspace);
}

function renderSearch(workspace) {
  const result = workspace.run.result;
  const items = result.ranked;
  const model = items.find(item => item.id === workspace.selectedCandidate) || items[0];
  const panel = ui['rank-panel'];
  panel.replaceChildren(node('h3', '', result.decision ? '理论谱检索与自动精修' : '冻结库内的单相比较'));
  if (result.decision) {
    const d=result.decision;
    const band=node('div', 'theory-decision'+(d.assigned_id?' supported':''));
    band.append(node('strong','',d.title));
    const label = value => Number.isFinite(value) ? value.toFixed(3) : '—';
    const metrics=d.metrics || {};
    const steps = {scale:'尺度', lattice:'晶格', qdamp:'阻尼', adp:'位移', delta2:'δ₂'};
    if (items.length) {
      band.append(node('p','', '首位候选 · 相关系数 '+label(metrics.pearson)+'　共同约束 Rw '+label(metrics.common_rw)+
          '　最终 Rw '+label(metrics.rw)+'　远端 Rw '+label(metrics.tail_rw)));
      const pair=d.comparisons?.[0], check=items[0].comparison;
      if (pair) {
        const delta=(pair.common_gap*100).toFixed(2);
        const lead=items[0].formula+' · '+items[0].spacegroup;
        const rival=pair.formula+' · '+pair.spacegroup;
        const bands=pair.band_gaps.length===4 ? '。首位在 '+pair.band_wins+'/4 个距离段占优' : '';
        band.append(node('p','',lead+' 与 '+rival+' 的共同 Rw 相差 '+delta+' 个百分点'+bands+'。'));
      }
      if (d.group && items.length>1) {
        const lines=[];
        if(d.comparisons.some(x=>x.robust_advantage)) lines.push('首位优势较小。双向预测同向，轮流去掉任一距离段后仍领先，建议用独立测量复核。');
        for (const [type,title] of [['symmetry','同配比 · 其他空间群'],['ratio','同元素 · 其他配比']]) {
          const other=d.comparisons.find(x=>x.relation===type);
          if(!other)continue;
          const change=other.stability;
          const note=change ? (change.min_gap<0?'，逐段剔除后排名可逆转':'，逐段剔除后最小差 '+(100*change.min_gap).toFixed(2)+' 个百分点') : '';
          lines.push(title+'　'+other.formula+' '+other.spacegroup+'，ΔRw '+(100*other.common_gap).toFixed(2)+' 个百分点'+note+'。');
        }
        for (const line of lines) band.append(node('p','',line));
        if (!lines.length) band.append(node('p','','已拟合模型的配比和空间群相同，未直接比较其他晶型或配比。'));
      }
      if (check?.delta_U) band.append(node('p','', '附加展宽 ΔU '+check.delta_U+' Å² 已通过分段复核，仅用于拟合。'));
      const order=items[0].fit.fit_strategy?.release_order;
      band.append(node('span','section-help',order ? '实际释放顺序　'+order.map(key=>steps[key]||key).join(' → ') : '采用共同约束拟合'));
    }
    panel.append(band);
  }
  if (result.adequacy) panel.append(node('p', 'section-help', result.decision
    ? result.adequacy.message.slice(result.decision.title.length+1) : result.adequacy.message));
  const coverage = result.coverage || {};
  if (result.decision) panel.append(node('p','', 'P2 · '+coverage.catalog_size.toLocaleString('en-US')+' 条理论谱　'+(result.elements.length ? '元素匹配 ' : '全库搜索 ')+coverage.entries_matched+' 条　'+coverage.family_count+' 个结构族　'+items.length+' 个有效拟合'));
  else panel.append(node('p', '', '库版本 ' + result.catalog_version + ' · 元素匹配 ' + coverage.entries_matched +
    ' 条 · 进入比较 ' + items.length + ' 个结构家族'));
  if (items.length) panel.append(node('p','section-help', '按共同约束 Rw 排序。首位可追加自动精修。点击候选查看拟合与残差。'));
  for (const [index, item] of items.entries()) {
    const row = node('div', 'candidate-row');
    const button = node('button', 'secondary', (index + 1) + '. ' + item.name + ' · ' + (item.spacegroup || item.formula) + ' · Rw ' + item.rw.toFixed(4));
    button.type = 'button';
    button.setAttribute('aria-pressed', String(item === model));
    button.dataset.modelId = item.id;
    button.addEventListener('click', () => { workspace.selectedCandidate = item.id; renderSearch(workspace); });
    row.append(button);
    row.append(node('span', 'section-help', item.pearson!=null ? '相关系数 '+item.pearson.toFixed(3)+' · 共同 Rw '+item.common_rw.toFixed(3) : item.source_kind || item.formula));
    if (typeof item.source_url === 'string' && /^https?:\/\//i.test(item.source_url)) {
      const link = node('a', 'chart-link', item.id + ' 原始结构');
      link.href = item.source_url;
      link.target = '_blank';
      link.rel = 'noopener noreferrer';
      row.append(link);
    }
    panel.append(row);
  }
  if (!model) panel.append(node('p', 'notice', result.status === 'no_candidate'
    ? '当前元素组合超出冻结库覆盖，没有可报告的单相拟合。' : '当前输入没有可报告的单相拟合。'));
  if ((coverage.family_count ?? items.length) === 1) panel.append(node('p', 'notice', '仅有一个可用结构家族，缺少竞争模型。'));
  if (result.failures?.length) {
    panel.append(node('p', 'notice', result.failures.map(failure => failure.id + '（' + failure.stage + '）' + failure.message).join('；')));
  }
  if (model) panel.append(node('p','section-help', model.notes || model.formula));
  const lineage = result.lineage;
  const info = node('details', 'candidate-evidence');
  info.append(node('summary', '', '数据来源、候选覆盖与运行记录'));
  const record = node('pre');
  const { ranked, ...metadata } = result;
  record.textContent = JSON.stringify(metadata, null, 2);
  info.append(record);
  panel.append(info);
  renderCandidateExports(workspace, model, items);
  if (result.decision && model?.fit?.refined_structure) {
    const getModel=node('button','secondary','导出当前精修结构 · STRU');
    getModel.type='button';
    getModel.addEventListener('click',()=>downloadText('COD-'+model.id+'-refined.stru',model.fit.refined_structure,'text/plain'));
    panel.append(getModel);
  }
  const comparePhases = node('button', 'secondary', '另用双相专用库比较单相与双相');
  comparePhases.type = 'button';
  comparePhases.addEventListener('click', () => startMixture(workspace));
  panel.append(comparePhases);
  ui['run-engine'].textContent = [model?.fit.engine, lineage.origin === 'native_reduction' ? '同一次实验归约' : '上传 G(r)'].filter(Boolean).join(' · ');
  renderMetrics(ui.summary, model ? { rw: model.rw, a: model.fit.summary.a, r_points: model.fit.summary.r_points, weighting: model.fit.summary.weighting } : {});
  renderWarnings(ui.warnings, [
    ...(result.diagnostics?.limits || []).slice(0, 2), ...(result.workflow_warnings || []),
    ...(result.diagnostics?.warnings || []), ...(model?.fit.warnings || [])
  ]);
  ui['settings-details'].hidden = false;
  renderMetrics(ui['run-settings'], model?.fit.settings || result.diagnostics?.settings || workspace.run.request.config);
  if (model) {
    renderCharts('fit', model.fit.curves, null);
  } else {
    renderObserved(workspace);
  }
}

function newVariant(variantMode, type) {
  const fields = type === 'r_window' ? ['rmin', 'rmax'] : [type];
  const defaults = Object.fromEntries(fields.map(key => [key, key === 'structure_text' ? null : '']));
  return { type, values: defaults, mode: variantMode };
}

function renderVariantFields(workspace) {
  const { type, values } = workspace.variant;
  const fields = ui['variant-fields'];
  fields.replaceChildren();
  if (type === 'structure_text') {
    const definition = { ...MODES.fit.files[1], label: '对照结构文件' };
    fields.append(fileCard(definition, values[type], file => {
      workspace.variant.values[type] = file;
      renderVariantFields(workspace);
    }, 'compare'));
    return;
  }
  const keys = type === 'r_window' ? ['rmin', 'rmax'] : [type];
  for (const key of keys) {
    const baseline = workspace.run.request.config[key];
    const definition = {
      ...MODES[workspace.mode].fields.find(field => field.key === key),
      help: undefined, placeholder: baseline === undefined ? '' : `基线 ${formatValue(baseline)}`
    };
    fields.append(buildField(definition, values[key], `variant-${key}`, value => { workspace.variant.values[key] = value; }));
  }
}

function makeComparison(workspace) {
  const { type, values } = workspace.variant;
  const snapshot = structuredClone({ request: workspace.run.request, names: workspace.run.names });
  const original = workspace.run.request;
  let label;
  if (type === 'structure_text') {
    const model = values.structure_text;
    if (!model) throw new Error('请载入对照结构文件。');
    if (model.text === original.structure_text) throw new Error('对照结构文件内容与基线相同。');
    snapshot.request.structure_text = model.text;
    snapshot.names.structure_text = model.name;
    label = `结构模型 · ${workspace.run.names.structure_text} → ${model.name}`;
  } else if (type === 'r_window') {
    snapshot.request.config.rmin = values.rmin;
    snapshot.request.config.rmax = values.rmax;
    if (values.rmin === original.config.rmin && values.rmax === original.config.rmax) {
      throw new Error('对照拟合区间与基线相同。');
    }
    label = `拟合 r 区间 · ${original.config.rmin}–${original.config.rmax} Å → ${values.rmin}–${values.rmax} Å`;
  } else {
    if (values[type] === original.config[type]) throw new Error('对照参数与基线相同。');
    snapshot.request.config[type] = values[type];
    label = `${LABELS[type]} · ${formatValue(original.config[type])} → ${formatValue(values[type])}`;
  }
  return { ...snapshot, label };
}

async function runComparison(event) {
  event.preventDefault();
  if (busy) return;
  const workspace = current();
  if (!workspace.run) return;
  const status = ui['compare-status'];
  try {
    const snapshot = makeComparison(workspace);
    validateRequest(mode, snapshot.request);
    setBusy(true);
    setStatus('正在运行对照…', 'info', status);
    const result = await requestApi(`/api/${mode}`, snapshot.request);
    validateResult(mode, result);
    workspace.comparison = { ...snapshot, result };
    renderComparison(workspace);
    setStatus('对照运行完成。', 'info', status);
  } catch (error) {
    setStatus(error.message, 'error', status);
  } finally {
    setBusy(false);
  }
}

function compareMetrics(container, baseline, variant) {
  const baseValues = new Map(flattenEntries(baseline).map(([path, value]) => [JSON.stringify(path), value]));
  const rows = flattenEntries(variant)
    .map(([path, value]) => [path, baseValues.get(JSON.stringify(path)), value])
    .filter(([, original, value]) => typeof original === 'number' && typeof value === 'number');
  container.replaceChildren();
  if (!rows.length) return;
  const table = node('table');
  const header = table.createTHead().insertRow();
  for (const title of ['指标', '基线', '对照', '差值']) {
    const heading = node('th', '', title);
    heading.scope = 'col';
    header.append(heading);
  }
  const body = table.createTBody();
  for (const [path, original, value] of rows) {
    const row = body.insertRow();
    const heading = node('th', '', metricName(path));
    heading.scope = 'row';
    row.append(heading);
    for (const val of [original, value, value - original]) row.append(node('td', '', formatValue(val)));
  }
  container.append(table);
}

function renderComparison(workspace) {
  const { comparison } = workspace;
  renderCharts(workspace.mode, workspace.run.result.curves, comparison?.result.curves);
  ui['comparison-output'].hidden = !comparison;
  if (!comparison) return;
  ui['comparison-caption'].textContent = comparison.label;
  renderWarnings(ui['comparison-warnings'], comparison.result.warnings);
  ui['peak-comparison'].hidden = workspace.mode !== 'reduce';
  if (workspace.mode === 'reduce') {
    ui['peak-rmin'].value = workspace.peakWindow[0] ?? '';
    ui['peak-rmax'].value = workspace.peakWindow[1] ?? '';
    renderPeakMetrics(workspace);
  }
  compareMetrics(ui['comparison-metrics'], workspace.run.result.summary, comparison.result.summary);
}

function localPeak(curve, lower, upper) {
  // Never identify a peak by rank. A compound window has no unique grid peak.
  const peaks=[];
  for(let i=1;i<curve.length-1;i++){
    const [r,h]=curve[i];
    if(r>lower && r<upper && h>0 && h>curve[i-1][1] && h>=curve[i+1][1])
      peaks.push({grid_peak_r:r,grid_peak_height:h});
  }
  return peaks.length===1?peaks[0]:null;
}

function renderPeakMetrics(workspace) {
  const [lower, upper] = workspace.peakWindow;
  const baseline = workspace.run.result.curves.pdf;
  const comparison = workspace.comparison.result.curves.pdf;
  const coveredMax = Math.min(baseline.at(-1)[0], comparison.at(-1)[0]);
  ui['peak-metrics'].replaceChildren();
  if (lower === null || upper === null || lower < 0 || upper <= lower || upper > coveredMax) {
    ui['peak-message'].textContent = `请输入共同覆盖 0–${formatValue(coveredMax)} Å 内的峰区间。`;
    return;
  }
  const basePeak = localPeak(baseline, lower, upper);
  const variantPeak = localPeak(comparison, lower, upper);
  if (!basePeak || !variantPeak) {
    ui['peak-message'].textContent = '该区间存在多个峰或缺少可对应的峰。请缩小范围，暂不计算位移。';
    return;
  }
  ui['peak-message'].textContent = '该区间各有一个正局部峰，请核对是否对应同一峰。峰位精度受 r 网格及 Q 窗限制。';
  compareMetrics(ui['peak-metrics'], basePeak, variantPeak);
}

const PLOT_SPECS = {
  observed: [{key:'signal',title:'实测 PDF',x:'r (Å)',y:'实测 PDF（原输入单位）',columns:[[1,'实验值']],variant:[]}],
  fit: [
    { key: 'fit', title: 'G(r) 拟合', x: 'r (Å)', y: 'G(r) (1/Å²)', columns: [[1, '实验值'], [2, '计算值']], variant: [[1, '对照实验值'], [2, '对照计算值']] },
    { key: 'fit', title: '拟合残差', x: 'r (Å)', y: 'Gobs − Gcalc (1/Å²)', columns: [[3, '残差']], variant: [[3, '对照残差']] }
  ],
  reduce: [
    { key: 'pdf', title: '对分布函数 G(r)', x: 'r (Å)', y: 'G(r) (1/Å²)', columns: [[1, 'G(r)']], variant: [[1, '对照 G(r)']] },
    { key: 'reciprocal', title: '约化结构函数 F(Q)', x: 'Q (1/Å)', y: 'F(Q) (1/Å)', columns: [[3, 'F(Q)']], variant: [[3, '对照 F(Q)']] },
    { key: 'reciprocal', title: '结构因子 S(Q)', x: 'Q (1/Å)', y: 'S(Q)', columns: [[2, 'S(Q)']], variant: [[2, '对照 S(Q)']] },
    { key: 'reciprocal', title: '背景扣除后的强度', x: 'Q (1/Å)', y: '强度（任意单位）', columns: [[1, '扣除背景后']], variant: [[1, '对照强度']] }
  ]
};
const BASE_COLORS = ['#08715a', '#b05521', '#2366a6'];
const VARIANT_COLORS = ['#2366a6', '#7649a6'];

function series(rows, fields, colors, dashed = false) {
  return fields.map(([column, label], index) => ({
    rows, column, label, color: colors[index], dashed
  }));
}

function curveBounds(allSeries) {
  let minX = Infinity;
  let maxX = -Infinity;
  let minY = Infinity;
  let maxY = -Infinity;
  for (const line of allSeries) {
    for (const row of line.rows) {
      const x = row[0];
      const y = row[line.column];
      minX = Math.min(x, minX);
      maxX = Math.max(x, maxX);
      minY = Math.min(y, minY);
      maxY = Math.max(y, maxY);
    }
  }
  return { minX, maxX, minY, maxY };
}


function saveChartPng(canvas, title, lines, index) {
  if (!canvas.width || !canvas.height) return;
  const padding = 18;
  const ribbon = 38 + lines.length * 23;
  const output = document.createElement('canvas');
  output.width = Math.max(canvas.width, 430) + padding * 2;
  output.height = canvas.height + ribbon + padding;
  const ctx = output.getContext('2d');
  ctx.fillStyle = '#fff';
  ctx.fillRect(0, 0, output.width, output.height);
  ctx.fillStyle = '#172723';
  ctx.font = 'bold 16px sans-serif';
  ctx.fillText(title, padding, 23);
  ctx.font = '13px sans-serif';
  lines.forEach((line, i) => {
    const y = 40 + i * 23;
    ctx.beginPath();
    ctx.strokeStyle = line.color;
    ctx.setLineDash(line.dashed ? [5, 3] : []);
    ctx.moveTo(padding, y);
    ctx.lineTo(padding + 22, y);
    ctx.stroke();
    ctx.fillText(line.label, padding + 30, y + 4);
  });
  ctx.drawImage(canvas, padding, ribbon);
  output.toBlob(blob => {
    if (blob) downloadBlob(`PDF-APP-plot-${index+1}.png`, blob);
  });
}

function renderCharts(plotMode, curves, comparison, specs = PLOT_SPECS[plotMode]) {
  chartObserver.disconnect();
  if(plotMode==='reduce' && curves.intensities)specs=[...specs.slice(0,3),{
    key:'intensities',title:'原始样品与空白',x:'Q (1/Å)',y:'原始强度',columns:[[1,'样品'],[2,'倍率 × 空白'],[3,'差值']],variant:[]},...specs.slice(3)];
  const canvases = [];
  const cards = specs.map((spec, index) => {
    const lines = series(curves[spec.key], spec.columns, spec.colors || BASE_COLORS);
    if (comparison) {
      const sameObservations = spec.key === 'fit' && curves.fit.length === comparison.fit.length && curves.fit.every(
        (row, index) => row[0] === comparison.fit[index][0] && row[1] === comparison.fit[index][1]
      );
      let variantFields = spec.variant;
      let colors = VARIANT_COLORS;
      if (sameObservations && spec.variant.length > 1) {
        variantFields = spec.variant.slice(1);
        colors = VARIANT_COLORS.slice(1);
      }
      lines.push(...series(comparison[spec.key], variantFields, colors, true));
    }
    const card = node('figure', 'chart-card');
    const caption = node('figcaption');
    const legend = node('div', 'legend');
    for (const line of lines) {
      const item = node('span', 'legend-item');
      const stroke = node('span', `legend-line${line.dashed ? ' dash' : ''}`);
      stroke.style.color = line.color;
      stroke.setAttribute('aria-hidden', 'true');
      item.append(stroke, document.createTextNode(line.label));
      legend.append(item);
    }
    const bounds = curveBounds(lines);
    const xText = `${spec.x} 范围 ${formatValue(bounds.minX)} 至 ${formatValue(bounds.maxX)}`;
    const yText = `${spec.y} 范围 ${formatValue(bounds.minY)} 至 ${formatValue(bounds.maxY)}`;
    const info = node('p', 'chart-info', `${xText} · ${yText}`);
    const canvas = node('canvas');
    canvas.setAttribute('role', 'img');
    canvas.setAttribute('aria-label', `${spec.title}。${lines.map(line => line.label).join('、')}。${xText}，${yText}。`);
    chartModels.set(canvas, { spec, lines, bounds });
    canvases.push(canvas);
    caption.append(node('h3', '', spec.title), legend);
    const png = node('button', 'secondary chart-download', 'PNG');
    png.type = 'button';
    png.setAttribute('aria-label', '下载' + spec.title + ' PNG');
    png.addEventListener('click', () => saveChartPng(canvas, spec.title, lines, index));
    caption.append(png);
    card.append(caption, canvas, info);
    return card;
  });
  ui.charts.replaceChildren(...cards);
  for (const canvas of canvases) chartObserver.observe(canvas);
}

function ticks(low, high, targetCount) {
  const unit = (high - low) / targetCount;
  if (!Number.isFinite(unit) || unit <= 0) return [];
  const power = 10 ** Math.floor(Math.log10(unit));
  const fraction = unit / power;
  const step = [1, 2, 2.5, 5, 10].find(value => value >= fraction) * power;
  const tolerance = step * 1e-8;
  const first = Math.ceil((low - tolerance) / step) * step;
  const values = [];
  for (let index = 0; index <= targetCount + 2; index += 1) {
    const value = first + index * step;
    if (value > high + tolerance) break;
    values.push(Math.abs(value) < tolerance ? 0 : value);
  }
  return values;
}

function paddedBounds(low, high, relativePadding) {
  const padding = high > low ? (high - low) * relativePadding : (0.05 * Math.abs(low) || 1);
  return [low - padding, high + padding];
}

function drawChart(canvas) {
  const { clientWidth: width, clientHeight: height } = canvas;
  if (!width || !height) return;
  const ratio = window.devicePixelRatio || 1;
  canvas.width = Math.round(width * ratio);
  canvas.height = Math.round(height * ratio);
  const context = canvas.getContext('2d');
  if (!context) return;
  context.scale(ratio, ratio);
  context.font = '12px system-ui, sans-serif';
  const { spec, bounds, lines } = chartModels.get(canvas);
  const [minX, maxX] = paddedBounds(bounds.minX, bounds.maxX, 0.018);
  const [minY, maxY] = paddedBounds(bounds.minY, bounds.maxY, 0.055);
  const xs = ticks(minX, maxX, Math.max(2, Math.floor(width / 100)));
  const ys = ticks(minY, maxY, 4);
  const tickWidth = Math.max(19, ...ys.map(value => context.measureText(formatValue(value)).width));
  const left = tickWidth + 31;
  const right = width - 13;
  const top = 12;
  const bottom = height - 38;
  if (right - left < 15 || bottom - top < 15) return;
  const toX = x => left + (x - minX) / (maxX - minX) * (right - left);
  const toY = y => bottom - (y - minY) / (maxY - minY) * (bottom - top);

  context.textBaseline = 'middle';
  context.fillStyle = '#42564e';
  context.strokeStyle = '#e0e8e2';
  context.textAlign = 'right';
  for (const y of ys) {
    context.beginPath();
    context.moveTo(left, toY(y));
    context.lineTo(right, toY(y));
    context.stroke();
    context.fillText(formatValue(y), left - 7, toY(y));
  }
  context.textAlign = 'center';
  for (const x of xs) {
    context.beginPath();
    context.moveTo(toX(x), top);
    context.lineTo(toX(x), bottom + 3);
    context.stroke();
    context.fillText(formatValue(x), toX(x), bottom + 12);
  }

  context.strokeStyle = '#9baeaa';
  context.beginPath();
  context.moveTo(left, top);
  context.lineTo(left, bottom);
  context.lineTo(right, bottom);
  context.stroke();
  context.fillText(spec.x, (left + right) / 2, height - 8);
  context.save();
  context.translate(9, (top + bottom) / 2);
  context.rotate(-Math.PI / 2);
  context.fillText(spec.y, 0, 0);
  context.restore();

  context.save();
  context.beginPath();
  context.rect(left, top, right - left, bottom - top);
  context.clip();
  if (minY < 0 && maxY > 0) {
    context.strokeStyle = '#a9bbb1';
    context.setLineDash([3, 3]);
    context.beginPath();
    context.moveTo(left, toY(0));
    context.lineTo(right, toY(0));
    context.stroke();
  }
  for (const { color, dashed, rows, column } of lines) {
    context.lineWidth = 1.65;
    context.strokeStyle = color;
    context.setLineDash(dashed ? [6, 4] : []);
    context.beginPath();
    const first = rows[0];
    context.moveTo(toX(first[0]), toY(first[column]));
    for (let index = 1; index < rows.length; index += 1) {
      context.lineTo(toX(rows[index][0]), toY(rows[index][column]));
    }
    context.stroke();
  }
  context.restore();
}

function validFile(value) {
  return isRecord(value) && typeof value.name === 'string' && typeof value.text === 'string' && !!value.text.trim();
}

function validConfig(config) {
  return isRecord(config) && Object.values(config).every(value =>
    typeof value === 'string' || typeof value === 'boolean' || Number.isFinite(value) || value === null
  );
}

function restoreRun(savedMode, run) {
  if (run === null || run === undefined) return null;
  if (!isRecord(run) || !isRecord(run.request) || !isRecord(run.names) || !validConfig(run.request.config)) {
    throw new Error('项目的计算记录格式异常。');
  }
  for (const { key } of MODES[savedMode].files) {
    if (typeof run.request[key] !== 'string' || typeof run.names[key] !== 'string') {
      throw new Error('项目的计算记录缺少输入文件。');
    }
  }
  validateResult(savedMode, run.result);
  return run;
}

function restoreWorkspace(savedMode, saved) {
  if (!isRecord(saved) || !isRecord(saved.files) || !validConfig(saved.config)) {
    throw new Error('项目的输入或参数格式异常。');
  }
  const workspace = newWorkspace(savedMode);
  workspace.needsReview=!!saved.needsReview || !!(saved.run && !saved.run.result?.experiment && savedMode!=='imaging');
  workspace.config = { ...workspace.config, ...saved.config };
  if (savedMode === 'reduce') {
    if (!Object.hasOwn(saved.config,'reduction_method')) workspace.config.reduction_method='kmn';
    workspace.reductionOverrides = Array.isArray(saved.reductionOverrides)
      ? MODES.reduce.fields.map(field => field.key).filter(key => saved.reductionOverrides.includes(key))
      : MODES.reduce.fields.map(field => field.key).filter(key => Object.hasOwn(saved.config,key));
    const setup = saved.reductionSetup;
    if (isRecord(setup) && validFile(saved.files.sample_text) && validFile(saved.files.background_text)) {
      workspace.reductionSetup = {
        source: typeof setup.source === 'string' ? setup.source : null,
        metadata: isRecord(setup.metadata) ? setup.metadata : undefined,
        profile: typeof setup.profile === 'string' ? setup.profile : undefined,
        error: typeof setup.error === 'string' ? setup.error : undefined,
        coverage: null
      };
    }
    workspace.autoRunOnUpload = saved.autoRunOnUpload !== false;
  }
  if (CURVE_INPUTS[savedMode]) {
    workspace.qmaxSource = saved.qmaxSource === null || Object.hasOwn(QMAX_SOURCES, saved.qmaxSource)
      ? saved.qmaxSource : 'saved';
    workspace.curveOverrides = Array.isArray(saved.curveOverrides)
      ? AUTO_CURVE_FIELDS.filter(key => saved.curveOverrides.includes(key))
      : AUTO_CURVE_FIELDS.filter(key => Object.hasOwn(saved.config, key));
    workspace.autoRunOnUpload = saved.autoRunOnUpload !== false;
  }
  for (const { key } of MODES[savedMode].files) {
    if (!Object.hasOwn(saved.files, key)) continue;
    if (!validFile(saved.files[key])) throw new Error('项目含有无效的输入文件。');
    if (savedMode === 'reduce') {
      const { normalized_sha256: ignored, ...stored } = saved.files[key];
      workspace.files[key] = stored;
    } else workspace.files[key] = saved.files[key];
  }
  if(savedMode==='fit')for(const key of ['substrate_text','amorphous_text','tertiary_text'])if(validFile(saved.files[key]))workspace.files[key]=saved.files[key];
  if(savedMode==='fit' && validFile(saved.files.secondary_text))workspace.files.secondary_text=saved.files.secondary_text;
  if (isRecord(saved.example)) {
    workspace.example = {
      title: typeof saved.example.title === 'string' ? saved.example.title : '',
      provenance: typeof saved.example.provenance === 'string' ? saved.example.provenance : '',
      sources: isRecord(saved.example.sources) ? saved.example.sources : undefined,
      gr_id: ['gr-ni', 'gr-cu2o', 'gr-phosphate-glass'].includes(saved.example.gr_id) ? saved.example.gr_id : undefined,
      qmax: Number.isFinite(saved.example.qmax) ? saved.example.qmax : undefined
    };
  }
  workspace.run = restoreRun(savedMode, saved.run);
  if (savedMode === 'imaging' && saved.imagingState) {
    workspace.imagingState = restoreImageState(saved.imagingState);
  }
  if (savedMode === 'mixture' && typeof saved.selectedModel === 'string') workspace.selectedModel = saved.selectedModel;
  if (savedMode === 'mixture' && saved.mixtureRecipe === 'diamond-sno2-moo3') workspace.mixtureRecipe = saved.mixtureRecipe;
  if (isRecord(saved.upstream)) workspace.upstream = saved.upstream;
  if (savedMode === 'search' && workspace.run?.result.ranked.some(item => item.id === saved.selectedCandidate)) {
    workspace.selectedCandidate = saved.selectedCandidate;
  }
  if (Array.isArray(saved.peakWindow) && saved.peakWindow.length === 2 &&
      saved.peakWindow.every(value => value === null || Number.isFinite(value))) {
    workspace.peakWindow = saved.peakWindow;
  }
  if (workspace.run && saved.comparison) {
    if (typeof saved.comparison.label !== 'string') throw new Error('项目的对照记录格式异常。');
    workspace.comparison = restoreRun(savedMode, saved.comparison);
  }
  if (workspace.run && isRecord(saved.variant) && MODES[savedMode].variants.some(([key]) => key === saved.variant.type)) {
    const variant = newVariant(savedMode, saved.variant.type);
    for (const key of Object.keys(variant.values)) {
      const value = saved.variant.values?.[key];
      if (key === 'structure_text' && validFile(value)) variant.values[key] = value;
      if (key !== 'structure_text' && Number.isFinite(value)) variant.values[key] = value;
    }
    workspace.variant = variant;
  }
  return workspace;
}

function downloadText(filename, contents, type) {
  downloadBlob(filename, new Blob([contents], { type }));
}

function downloadBlob(filename, blob) {
  const link = node('a');
  const url = URL.createObjectURL(blob);
  link.href = url;
  link.download = filename;
  document.body.append(link);
  link.click();
  link.remove();
  window.setTimeout(() => URL.revokeObjectURL(url), 1000);
}

async function recordDigest(project) {
  const raw=new TextEncoder().encode(JSON.stringify(project));
  const hash=await crypto.subtle.digest('SHA-256',raw);
  return Array.from(new Uint8Array(hash),x=>x.toString(16).padStart(2,'0')).join('');
}

async function downloadProject() {
  if(ComparePDF.active()) return ComparePDF.save();
  const m2 = ['imaging','mixture'].includes(mode) || workspaces.imaging.imagingState ||
    workspaces.mixture.run || Object.keys(workspaces.mixture.files).length;
  const saved = m2 ? workspaces : Object.fromEntries(['reduce','fit','search'].map(key => [key,workspaces[key]]));
  const project = structuredClone({format:PROJECT_FORMAT,version:m2?3:2,activeMode:mode,workspaces:saved,report_recipe:savedWorkbenchReport()});
  project.integrity=await recordDigest(project);
  downloadText(`pdf-app-${new Date().toISOString().slice(0, 10)}.json`, JSON.stringify(project, null, 2), 'application/json');
}

async function openProject(event) {
  const file = event.target.files[0];
  event.target.value = '';
  if (!file || busy || ComparePDF.waiting()) return;
  setBusy(true);
  try {
    const project = JSON.parse(await file.text());
    if (project?.format === 'paira-gr-comparison') {
      const {integrity,...body}=project;
      if(!integrity || (await recordDigest(body))!==integrity || !Array.isArray(project.samples) || project.samples.length>12 ||
         !project.samples.every(validFile))throw new Error('对比项目不完整或记录已修改。');
      await ComparePDF.restore(body);
      return;
    }
    if (project?.format !== PROJECT_FORMAT || ![1, 2, 3].includes(project.version) || !Object.hasOwn(MODES, project.activeMode)) {
      throw new Error('请选择 PDF-APP 工作台导出的项目。');
    }
    if(project.integrity){
      const {integrity,...body}=project;
      if(await recordDigest(body)!==integrity)throw new Error('项目内容有变化，无法按原证据重开。请重新导入数据。');
    }
    const restored = Object.fromEntries(Object.keys(MODES).map(
      savedMode => [savedMode, !project.workspaces?.[savedMode] &&
        ((savedMode === 'search' && project.version === 1) || (['imaging','mixture'].includes(savedMode) && project.version < 3))
        ? newWorkspace(savedMode) : restoreWorkspace(savedMode, project.workspaces?.[savedMode])]
    ));
    for(const [key,w] of Object.entries(restored)){
      if(key==='reduce') for(const id of ['sample_text','background_text']){
        const file=w.files[id];
        if(!file)continue;
        const bytes=new TextEncoder().encode(file.text.replace(/\r\n?/g,'\n').trim());
        const hash=await crypto.subtle.digest('SHA-256',bytes);
        file.normalized_sha256=Array.from(new Uint8Array(hash),x=>x.toString(16).padStart(2,'0')).join('');
        const prior=project.workspaces[key].files[id]?.normalized_sha256;
        if(prior && prior!==file.normalized_sha256) throw new Error('归约输入的指纹与保存时不同，请检查原文件。');
      }
      const field=CURVE_INPUTS[key];
      if(field && w.files[field]){
        const checked=await reviewed(w.files[field]);
        // Raw curve inspection has no record of the upstream reduction.
        // Preserve only provenance of an identical, checked saved run.
        const reduction=restored.reduce?.run?.result;
        const recorded=reduction?.experiment && exportedCurve(reduction)===checked.text
          ? reduction.experiment : w.run?.result?.experiment;
        const prior=w.files[field].experiment;
        if(project.integrity && prior?.raw_sha256 && prior.raw_sha256===checked.experiment.raw_sha256 &&
           prior.raw_sha256===recorded?.raw_sha256 && w.run.request?.[field]===checked.text) {
          for(const label of ['manual_fields','roles','sources','engine','effective','claim']){
            if(Object.hasOwn(prior,label) && !Object.hasOwn(checked.experiment,label) &&
               JSON.stringify(prior[label])===JSON.stringify(recorded[label]))
              checked.experiment[label]=prior[label];
          }
        }
        w.files[field]=checked;
        if(w.run && (curveIssue(w.files[field],key) || w.run.result.experiment?.raw_sha256!==w.files[field].experiment.raw_sha256))w.needsReview=true;
      }
      if(w.run && !project.integrity && key!=='imaging')w.needsReview=true;
    }
    workspaces = restored;
    resetImageFiles();
    mode = project.activeMode;
    renderMode();
    publishSavedWorkbenchReport(project.report_recipe);
    setStatus(`已打开项目 ${file.name}。`);
  } catch (error) {
    const message = error instanceof SyntaxError ? '项目文件无法解析为 JSON。' : error.message;
    setStatus(message, 'error');
  } finally {
    setBusy(false);
  }
}

for (const tabMode of Object.keys(MODES)) {
  ui[`mode-${tabMode}`].addEventListener('click', () => {
    if (mode === tabMode || busy) return;
    mode = tabMode;
    setStatus('');
    renderMode();
  });
}
$('demo-open').addEventListener('click', () => {
  $('demo-gr-mode').value = mode === 'mixture' ? 'mixture' : 'search';
  setStatus('', 'info', demoStatus);
  demoDialog.showModal();
});
demoDialog.addEventListener('cancel', event => { if (busy) event.preventDefault(); });
for (const button of demoDialog.querySelectorAll('[data-example]')) {
  button.addEventListener('click', () => {
    const target = button.hasAttribute('data-gr-example') ? $('demo-gr-mode').value : undefined;
    loadExample(button.dataset.example, target);
  });
}
demoDialog.querySelector('a').addEventListener('click', event => {
  if (busy) event.preventDefault();
});
ui['run-form'].addEventListener('submit', event => {
  const pending = quickSession?.state==='review' && quickSession.resume;
  if (!quickRunning && pending?.workspace === current() && event.submitter === ui['run-button']) {
    event.preventDefault();
    if (!busy) continueQuick(pending);
  } else {
    runBaseline(event);
  }
});
ui['compare-form'].addEventListener('submit', runComparison);
ui['variant-type'].addEventListener('change', event => {
  const workspace = current();
  workspace.variant = newVariant(workspace.mode, event.target.value);
  renderVariantFields(workspace);
});
ui['save-project'].addEventListener('click', downloadProject);
for (const [index, id] of ['peak-rmin', 'peak-rmax'].entries()) {
  ui[id].addEventListener('change', event => {
    const workspace = current();
    workspace.peakWindow[index] = Number.isFinite(event.target.valueAsNumber) ? event.target.valueAsNumber : null;
    renderPeakMetrics(workspace);
  });
}
ui['open-project'].addEventListener('click', () => ui['project-file'].click());
ui['project-file'].addEventListener('change', openProject);

const quickStepNames = {
  compare: '多样品对比', calibrate: '几何标定', integrate: '二维积分', reduce: '归约为 G(r)',
  search: '理论谱检索与自动精修', mixture: '单相与双相比较', fit: '结构拟合与精修', sequence: '整组序列逐帧分析'
};
const quickViewNames = {
  imaging: '标定与积分', reduce: '归约图', search: '候选结构与物相证据', mixture: '结构候选与残差', fit: '实验与精修叠图'
};
const workbenchReport = PdfReport.mount($('analysis-report'),{prefix:'workbench-report'});
let workbenchReportData = null;

function workbenchReportStage(target) {
  const workspace = workspaces[target];
  if(workspace?.needsReview || (workspace?.run && !matchesRun(workspace,collectRequest(workspace,false).request)))return null;
  if (!(workspace?.run || workspace?.imagingState?.receipt || workspace?.imagingState?.calibrationReceipt)) return null;
  return {mode:target, workspace:{...workspace, imagingState:workspace.imagingState && {...workspace.imagingState}}};
}

function publishWorkbenchReport({files,steps,stages,state,message,createdAt}) {
  if (!stages.length) return;
  const data = {files,steps,stages,state,message,createdAt};
  ComparePDF.clear();
  workbenchReportData = data;
  LocalPDF.show(LocalPDF.choose(stages));
  const scope = stages.map(stage=>quickViewNames[stage.mode] || '结构候选').join('、');
  workbenchReport.publish({
    overview:scope+' · 含判断依据与生效参数',
    build:()=>PdfWorkbenchReport.build(data)
  });
}

// Manual reruns replace the snapshot used by the HTML exporter. A changed
// reduction invalidates all downstream stages until they have actually rerun.
function refreshManualReport(workspace) {
  const target = workspace.mode;
  const previous = workbenchReportData;
  const last = previous?.stages.at(-1);
  const sameInput = target==='fit' && last?.mode===target &&
    last.workspace.run.request.pdf_text===workspace.run.request.pdf_text &&
    last.workspace.run.request.structure_text===workspace.run.request.structure_text &&
    ['substrate_text','amorphous_text','tertiary_text'].every(k=>last.workspace.run.request[k]===workspace.run.request[k]) &&
    last.workspace.run.request.secondary_text===workspace.run.request.secondary_text &&
    previous.stages.slice(0,-1).every(stage=>stage.workspace.run===workspaces[stage.mode].run);
  const stages = [...(sameInput ? previous.stages.slice(0,-1) : []),workbenchReportStage(target)];
  const files = sameInput ? previous.files : Object.values(workspace.run.names);
  const message = target==='fit' ? '已按当前设置重新拟合。' : target==='reduce' ? '已按当前设置归约。后续结构分析需用新曲线重新运行。' :
    workspace.run.result.decision?.title || workspace.run.result.experiment?.claim || '已更新候选比较。';
  if (quickSession && quickSession.state==='done') {
    quickSession.views = stages.map(stage=>stage.mode);
    quickSession.steps = quickSession.views.map(id=>({id,state:'done'}));
    quickSession.message=message;
    quickSession.files=files;
    renderQuick();
  }
  publishWorkbenchReport({files,stages,steps:stages.map(s=>({id:s.mode,state:'done'})),
    state:'done',message,createdAt:new Date().toISOString()});
}

function clearWorkbenchReport() {
  ComparePDF.clear();
  workbenchReportData = null;
  workbenchReport.clear();
  LocalPDF.show(null);
}

function savedWorkbenchReport() {
  if (!workbenchReportData) return undefined;
  const {stages,...recipe} = workbenchReportData;
  if (stages.some(({mode,workspace}) => {
    const current = workspaces[mode];
    return workspace.run!==current.run ||
      workspace.imagingState?.receipt!==current.imagingState?.receipt ||
      workspace.imagingState?.calibrationReceipt!==current.imagingState?.calibrationReceipt;
  })) return undefined;
  return {...recipe,modes:stages.map(stage=>stage.mode)};
}

function publishSavedWorkbenchReport(recipe) {
  clearWorkbenchReport();
  const targets = recipe?.modes;
  const stages = Array.isArray(targets) && targets.length && targets.length<=Object.keys(MODES).length &&
    new Set(targets).size===targets.length && targets.every(target=>typeof target==="string" && Object.hasOwn(MODES,target))
    ? targets.map(workbenchReportStage) : [];
  if (stages.length && stages.every(Boolean)) {
    const files = Array.isArray(recipe.files) ? recipe.files.filter(file=>typeof file==="string").slice(0,128) : [];
    const steps = Array.isArray(recipe.steps) ? recipe.steps.filter(step=>Object.hasOwn(quickStepNames,step?.id) &&
      ["done","pending","review","active"].includes(step.state)) : [];
    const message = typeof recipe.message==="string" ? recipe.message : "已从保存的项目重建分析报告。";
    publishWorkbenchReport({stages,files,steps,message,state:recipe.state==="review" ? "review" : "done",
      createdAt:typeof recipe.createdAt==="string" ? recipe.createdAt : ""});
    return;
  }
  const stage = workbenchReportStage(mode);
  if (stage) publishWorkbenchReport({
    stages:[stage], files:Object.values(stage.workspace.run?.names || {}), steps:[],
    state:"restored", message:"已从保存的项目读取当前结果。",createdAt:""
  });
}

function quickWorkspaceVisibility() {
  const advanced = $('quick-advanced').open;
  const workspace = current();
  const hasWork = quickSession ? quickSession.views.includes(mode) || quickSession.prepared === mode :
    workspace.run || Object.keys(workspace.files).length || workspace.imagingState?.receipt;
  document.body.classList.toggle('quick-workspace-visible', Boolean(advanced || hasWork));
  document.body.classList.toggle('quick-result-only', !advanced && Boolean(quickSession?.views.includes(mode) ||
    (quickRunning && quickSession?.prepared===mode)));
  LocalPDF.dock();
}

function renderQuick() {
  const panel = $('quick-progress');
  panel.hidden = !quickSession;
  if (!quickSession) return;
  panel.dataset.state = quickSession.state;
  $('quick-status').textContent = quickSession.message;
  const rows = quickSession.steps.map(({id,state}) => {
    const label = {pending:'待处理',active:'计算中',done:'完成',review:'待复核'}[state];
    const item = node('li','',quickStepNames[id]+' · '+label);
    item.dataset.step = state;
    return item;
  });
  $('quick-steps').replaceChildren(...rows);
  renderQuickRoles();
  const views = $('quick-views');
  views.hidden = !quickSession.views.length;
  views.replaceChildren(...quickSession.views.map(view => {
    const button = node('button','secondary',quickViewNames[view]);
    button.type = 'button';
    button.disabled = quickRunning;
    button.dataset.quickView = view;
    button.setAttribute('aria-pressed',String(mode===view));
    button.addEventListener('click', () => {
      mode = view;
      setStatus('');
      renderMode();
      renderQuick();
    });
    return button;
  }));
  quickWorkspaceVisibility();
}

function renderQuickRoles() {
  const roles = $('quick-pair-roles');
  const pending = quickSession.roles;
  roles.hidden = !pending;
  roles.replaceChildren();
  if (!pending) return;
  if (pending.kind === 'detector') {
    const selects = ['样品图像','标样图像'].map((caption,index) => {
      const label = node('label','field',caption);
      const select = node('select');
      select.id = index ? 'quick-calibrant-role' : 'quick-detector-sample-role';
      fillOptions(select,[['','请选择'],...pending.files.map(file=>[file.name,file.name])]);
      label.append(select);
      roles.append(label);
      return select;
    });
    const [sample,calibrant] = selects;
    const confirm = node('button','secondary','确认图像角色');
    confirm.id = 'quick-confirm-detector';
    confirm.type = 'button';
    confirm.disabled = true;
    const background = node('span','section-help');
    const remaining = () => pending.files.find(file=>![sample.value,calibrant.value].includes(file.name));
    const update = () => {
      confirm.disabled = !sample.value || !calibrant.value || sample.value===calibrant.value || quickRunning;
      background.textContent = confirm.disabled ? '' : '本底图像 · '+remaining().name;
    };
    selects.forEach(select=>select.addEventListener('change',update));
    confirm.addEventListener('click',()=>{
      if (confirm.disabled || busy || quickRunning) return;
      const inputs = [calibrant.value,sample.value,remaining().name].map(name=>pending.files.find(file=>file.name===name).input);
      quickSession.roles = null;
      resetImageFiles();
      quickActivate(newWorkspace('imaging'));
      quickSession.detectorWorkspace = current();
      quickSession.detectorStructure = pending.structure;
      ['i-calibrant-image','i-image','i-background'].forEach((id,index)=>setQuickFiles($(id),[inputs[index]]));
      if (pending.mask) setQuickFiles($('i-mask'),[pending.mask.input]);
      showImaging();
      quickOpenAdvanced();
      $('i-advanced').open = true;
      quickSession.message = '三张原图已载入。请按采集记录确认标定和积分条件。';
      renderQuick();
    });
    roles.append(background,confirm);
    return;
  }
  const label = node('label','field','选择样品文件');
  const select = node('select');
  select.id='quick-sample-role';
  fillOptions(select,[['','请选择'],...pending.files.map(file=>[file.name,file.name])]);
  label.append(select);
  const confirm = node('button','secondary','确认样品与本底');
  confirm.id='quick-confirm-pair';
  confirm.type='button';
  confirm.disabled=true;
  select.addEventListener('change',()=>{ confirm.disabled = !select.value || quickRunning; });
  confirm.addEventListener('click',()=>{
    const sample = pending.files.find(file=>file.name===select.value);
    if (!sample || busy || quickRunning) return;
    const background = pending.files.find(file=>file!==sample);
    quickSession.roles = null;
    quickSession.state = 'running';
    executeQuick(()=>runQuickPatterns(pending.files,pending.structure,pending.metadata,[sample,background]));
  });
  roles.append(label,confirm);
}

function quickPlan(ids, message) {
  quickSession.steps = ids.map(id => ({id,state:'pending'}));
  quickSession.message = message;
  renderQuick();
}

function quickStep(id, state) {
  const step = quickSession.steps.find(step => step.id === id);
  if (step) step.state = state;
  if (state === 'active') quickSession.message = '正在'+quickStepNames[id]+'…';
  renderQuick();
}

function quickView(target) {
  if (!quickSession.views.includes(target)) quickSession.views.push(target);
  renderQuick();
}

function quickReview(message) {
  quickSession.state = 'review';
  const step = quickSession.steps.find(step => step.state === 'active') ||
    quickSession.steps.find(step => step.state === 'pending');
  if (step) step.state = 'review';
  quickSession.message = message;
}

function quickOpenAdvanced() {
  $('quick-advanced').open = true;
  $('advanced-settings').open = true;
  quickWorkspaceVisibility();
}

function quickActivate(workspace) {
  workspaces[workspace.mode] = workspace;
  mode = workspace.mode;
  quickSession.prepared = mode;
  setStatus('');
  renderMode();
}

async function runQuickWorkspace(workspace) {
  quickActivate(workspace);
  quickStep(workspace.mode,'active');
  if (workspace.mode === 'fit') automaticRuns.add(workspace);
  try {
    await runBaseline({preventDefault(){}, submitter:null});
  } finally {
    automaticRuns.delete(workspace);
  }
  if (!workspace.run) throw new Error(ui.status.textContent || '当前分析步骤未完成。');
  quickStep(workspace.mode,'done');
  quickView(workspace.mode);
  return workspace.run.result;
}

function quickPreview(file, info) {
  if (!(info.trustedGR || info.trustedDofr) || info.reciprocal || info.nonXray || !info.usableGrid) return;
  const rows = observationRows(file.normalized || file.text);
  ui['result-content'].hidden = false;
  ui['empty-state'].hidden = true;
  ui['settings-details'].hidden = ui['compare-section'].hidden = $('metrics-details').hidden = true;
  renderCharts('observed',{signal:rows},null,[{
    key:'signal', title:info.trustedDofr ? '实验 d(r) 预览' : '实验 G(r) 预览', x:'r (Å)',
    y:info.trustedDofr ? 'd(r)（原始幅度）' : 'G(r) (1/Å²)', columns:[[1,'实验']]
  }]);
}

function setQuickFiles(input, files) {
  const transfer = new DataTransfer();
  for (const file of files) transfer.items.add(file);
  input.files = transfer.files;
}

function quickDetectorFormat(bytes, prefix) {
  const match = signature => signature.every((byte,i) => byte === bytes[i]);
  if (match([0x49,0x49,42,0]) || match([0x4d,0x4d,0,42]) ||
      match([0x49,0x49,43,0]) || match([0x4d,0x4d,0,43])) return 'detector';
  if (match([0x89,0x48,0x44,0x46,0x0d,0x0a,0x1a,0x0a]) ||
      (/^\s*\{/.test(prefix) && /\bDim_1\s*=/.test(prefix) && /\bDataType\s*=/.test(prefix))) return 'detector';
  return match([0x93,0x4e,0x55,0x4d,0x50,0x59]) ? 'mask' : '';
}

async function quickFile(input, allowDemoCurve = false) {
  const bytes = new Uint8Array(await input.slice(0,4096).arrayBuffer());
  const prefix = new TextDecoder().decode(bytes);
  const binary = quickDetectorFormat(bytes,prefix);
  if (binary) return {input, name:input.name, kind:binary};
  const sidecar = /\.cfg$/i.test(input.name) ? 'cfg' : /\.instprm$/i.test(input.name) ? 'instrument' : null;
  if (sidecar && input.size > 128*1024) throw new Error('归约配置或仪器文件超过 128 KiB，请核对上传内容。');
  if (input.size > 4*1024*1024 || bytes.includes(0)) return {input, name:input.name, kind:'unknown'};
  let text;
  try { text = new TextDecoder('utf-8',{fatal:true}).decode(await input.arrayBuffer()); }
  catch (error) {
    if (!(error instanceof TypeError)) throw error;
    return {input, name:input.name, kind:'unknown'};
  }
  const name = input.name;
  const hash = await crypto.subtle.digest('SHA-256',new TextEncoder().encode(text.replace(/\r\n?/g,'\n').trim()));
  const normalized_sha256 = Array.from(new Uint8Array(hash),byte=>byte.toString(16).padStart(2,'0')).join('');
  let file = {input,name,text,normalized_sha256};
  if (sidecar) return {...file,kind:sidecar};
  if (/^\s*#\s*(?:comment\s*:\s*)?(?:neutrons?|electron diffraction)\b/im.test(text)) {
    const checked=await reviewed(file);
    return {...checked,kind:'gr',info:curveMetadata(checked)};
  }
  if (verifiedMixtureRecipe(file)) return {...await reviewed(file),kind:'dofr'};
  const reducedSignal = prefix.match(/^\s*#(?:L\s+|\s*)Q\s*\([^)]*\)\s+([FS])\s*\(Q\)/im)?.[1] ||
    prefix.match(/^\s*(?:#\s*)?outputtype\s*=\s*([fs])q\s*$/im)?.[1]?.toUpperCase();
  if (reducedSignal) return {...file,kind:'reciprocal',reducedSignal};
  if (/^\s*#.*\bneutron\b.*\bGudrun\b.*\bDCS\b/im.test(prefix)) return {...file,kind:'neutron'};
  if (/^\s*data_\S+/mi.test(text) && /^\s*_cell_length_a\s+/mi.test(text) && /_atom_site_/i.test(text)) {
    return {...file,kind:'structure'};
  }
  if (/^\s*format\s+pdffit\b/mi.test(text) && /^\s*atoms\b/mi.test(text)) return {...file,kind:'structure'};
  if (allowDemoCurve || /\.(gr|dofr)$/i.test(name) ||
      /^(?:#\s*)?(?:quantity|probe|mode|window|qmax)\s*[:=]/im.test(text) && !readPatternMetadata(file).axis ||
      /^\s*(?:#L\s+|#\s+)?r(?:\b|_A).{0,28}[\s,;][GgDdR](?:\b|_)/mi.test(text) ||
      /^\s*#?\s*outputtype\s*=\s*gr\b/im.test(text) || /Get_XPDF/.test(text)) {
    file=await reviewed(file);
    const info=curveMetadata(file);
    return {...file,kind:info.trustedDofr?'dofr':'gr',info};
  }
  const info = curveMetadata(file);
  if (info.trustedDofr) return {...file,kind:'dofr',info};
  if (allowDemoCurve || (info.trustedGR && !info.reciprocal && !info.nonXray) ||
      (/\.gr$/i.test(name) && info.usableGrid && !info.reciprocal)) return Object.assign(file,{kind:'gr',info});
  if (/\.(?:txt|dat|xye|xy|csv|tsv)$/i.test(name) && !readPatternMetadata(file).axis && (info.usableGrid || info.rows>=20)){
    const checked=await reviewed(file);
    if(checked.experiment.recipe || checked.experiment.quantity) return {...checked,kind:checked.experiment.quantity==='d'?'dofr':'gr',info:curveMetadata(checked)};
  }
  if (/\.(?:poni|json)$/i.test(name)) return {...file,kind:'geometry'};
  const pattern = readPatternMetadata(file);
  if (pattern.valid || pattern.countMismatch) return Object.assign(file,{kind:'pattern',info});
  return Object.assign(file,{kind:'unknown',info});
}

function quickWindow(file) {
  if(file.experiment){
    const a=file.experiment;
    if(a.errors.length)return {error:a.errors.join(' ')};
    if(!a.window)return {};
    return a.soper_lorch_width?{window:a.window,soper_lorch_width:a.soper_lorch_width}:{window:a.window};
  }
  const header = file.text.split(/^[ \t]*[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?[ \t,;]/im,1)[0];
  const declared = [...new Set([...header.matchAll(/^[ \t]*(?:#[ \t]*)?window[ \t]*[:=][ \t]*([^#;\r\n]+)/gim)]
    .map(match=>match[1].trim().toLowerCase()))];
  if (!declared.length) return {};
  if (declared.length !== 1 || !['none','lorch','soper-lorch'].includes(declared[0])) {
    return {error:'曲线记录的变换窗有冲突或当前无法恢复，请在高级参数中复核。'};
  }
  const [window] = declared;
  if (window !== 'soper-lorch') return {window};
  const widths = [...new Set([...header.matchAll(/^[ \t]*(?:#[ \t]*)?soper_lorch_width[ \t]*[:=][ \t]*([^#;\r\n]+)/gim)]
    .map(match=>Number(match[1].trim())))];
  return widths.length === 1 && widths[0] >= .005 && widths[0] <= .8 ? {window,soper_lorch_width:widths[0]} :
    {error:'Soper–Lorch 窗缺少有效宽度，请在高级参数中补充。'};
}

// Import data only. Never resolve filenames, evaluate expressions or apply output directives.
function reductionSidecar(file) {
  const instrument = file.kind === 'instrument';
  const fields = new Map();
  for (const row of file.text.split(/\r?\n/)) {
    const line = row.split('#',1)[0].trim();
    if (!line || line.startsWith(';')) continue;
    if (!instrument && /^\[default\]$/i.test(line)) continue;
    if (!instrument && line.startsWith('[')) throw new Error('配置含其他分组。请仅提供本次测量的 [DEFAULT] 配置。');
    for (const token of instrument ? line.split(';') : [line.split(';',1)[0]]) {
      if (!token.trim()) continue;
      const item = token.match(/^\s*([^:=]+?)\s*[:=]\s*(.*?)\s*$/);
      if (!item) throw new Error('无法读取 ' + file.name + '，请检查参数格式。');
      const key = item[1].toLowerCase();
      const value = item[2].replace(/^(['"])(.*)\1$/,'$2').trim();
      if (fields.has(key) && fields.get(key)!==value) throw new Error(file.name + ' 中同一参数有多个值。');
      fields.set(key,value);
    }
  }
  const number = (key,min=Number.MIN_VALUE,max=Infinity) => {
    const value = fields.get(key);
    if (!value) return undefined;
    if (!/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i.test(value) ||
        !Number.isFinite(Number(value)) || Number(value)<min || Number(value)>max) {
      throw new Error(file.name + ' 中的 ' + key + ' 数值无效。');
    }
    return Number(value);
  };
  if (instrument) {
    if (fields.get('type')?.toUpperCase()!=='PXC' || !fields.get('lam') || fields.has('lam1') || fields.has('lam2')) {
      throw new Error('仅支持 GSAS-II 单波长 X 射线仪器记录（Type PXC、Lam）。');
    }
    return {type:'PXC',wavelength:number('lam'),polarization:number('polariz.',0,1),
      azimuth:number('azimuth',-Infinity)};
  }
  const format = fields.get('dataformat')?.toLowerCase();
  if ((format && !['twotheta','qa'].includes(format)) ||
      (fields.get('mode') && fields.get('mode').toLowerCase()!=='xray')) {
    throw new Error('配置必须对应 X 射线 2θ（°）或 Q（1/Å）强度。');
  }
  const composition = fields.get('composition')?.replace(/\s+/g,'');
  if (composition && (composition.length>256 || !/^[A-Za-z0-9.()[\]]+$/.test(composition))) {
    throw new Error('请核对配置中的化学式。分数计量请换成小数。');
  }
  const record = {
    axis:format==='twotheta' ? 'two_theta' : format==='qa' ? 'q' : undefined,
    wavelength:number('wavelength'), composition,
    backgroundName:fields.get('backgroundfile')?.split(/[\\/]/).at(-1),
    backgroundScale:agreedValue('本底倍率',number('bgscale',0),number('background_scale',0)),
    density:agreedValue('密度',number('density_g_cm3'),number('mass_density_g_cm3')),
    qmin:number('qmin',0), qmax:number('qmax'), qmaxinst:number('qmaxinst'),
    rmin:number('rmin',0), rmax:number('rmax'), rstep:number('rstep')
  };
  if (!Object.values(record).some(value=>value!==undefined && value!=='')) {
    throw new Error('配置中没有可识别的归约条件，请检查 pdfgetx3.cfg。');
  }
  return record;
}

function agreedValue(label,...values) {
  const present = values.filter(value=>value!=null && value!=='');
  const first = present[0];
  if (present.some(value=>value!==first && !(label==='波长' && Math.abs(value-first)<=first*0.0001))) {
    throw new Error(label + '记录冲突，请核对同一组测量的表头、配置和结构文件。');
  }
  return first;
}

function reductionMetadata(sidecars,structure) {
  const metadata = {inputs:[]};
  for (const file of sidecars) {
    if (metadata[file.kind]) throw new Error('每组只能使用一份 .cfg 和一份 .instprm。');
    metadata[file.kind] = reductionSidecar(file);
    metadata.inputs.push({name:file.name,normalized_sha256:file.normalized_sha256});
  }
  // A PDFfit structure lists every site. Require the complete declared atom count
  // and a single element before treating it as composition evidence.
  if (structure && /^\s*format\s+pdffit\b/im.test(structure.text)) {
    const count = structure.text.match(/^\s*ncell\s+1\s*,\s*1\s*,\s*1\s*,\s*(\d+)\s*$/im)?.[1];
    const lines = structure.text.split(/^\s*atoms\s*$/im)[1]?.trim().split(/\r?\n/).filter(line=>line.trim());
    if (count && lines?.length===6*Number(count)) {
      const symbols = new Set();
      for (let i=0; i<lines.length; i+=6) {
        const [atom,...coords] = lines[i].trim().split(/\s+/);
        const symbol = atom[0].toUpperCase()+atom.slice(1).toLowerCase();
        if (!ELEMENT_NAMES.has(symbol) || coords.length!==4 || !coords.every(x=>Number.isFinite(Number(x))) ||
            !(Number(coords[3])>0 && Number(coords[3])<=1)) return metadata;
        symbols.add(symbol);
      }
      if (symbols.size===1) {
        metadata.element = [...symbols][0];
        metadata.inputs.push({name:structure.name,normalized_sha256:structure.normalized_sha256});
      }
    }
  }
  return metadata;
}

function quickPair(files,metadata) {
  const records = files.map(readPatternMetadata);
  const cfgName = metadata.cfg?.backgroundName;
  const matches = new Set();
  const key = name=>name.toLowerCase();
  if (cfgName) {
    const selected = files.filter(file=>key(file.name)===key(cfgName));
    if (selected.length!==1) throw new Error('配置指定的本底与上传文件不匹配，请选择对应本底或核对配置。');
    matches.add(selected[0]);
  }
  files.forEach((sample,index)=>{
    const background = files[1-index];
    if (records[index].backgroundName) {
      if (key(records[index].backgroundName)!==key(background.name)) throw new Error('样品表头指定的本底与上传文件不符。');
      matches.add(background);
    }
    if (REDUCTION_RECIPES.some(row=>row.sample===sample.normalized_sha256 &&
        row.background===background.normalized_sha256)) matches.add(background);
  });
  const named = files.filter(file=>/(?:^|[-_. ])(?:bgrd|bkgd?|bg|background|blank|empty)(?:[-_. ]|$)|本底|空白/i.test(file.name));
  if (named.length===1) matches.add(named[0]);
  if (matches.size>1) throw new Error('样品与本底的配对记录冲突，请核对文件名、表头和配置。');
  if (!matches.size) return null;
  const [background] = matches;
  return [files.find(file=>file!==background),background];
}

// xraylib 4.3.0 ElementDensity, ambient single-element reference, 3 significant figures.
const ELEMENTAL_DENSITIES = Object.freeze({
  Mg:1.74,Al:2.70,Si:2.33,Ti:4.54,V:6.11,Cr:7.18,Mn:7.44,Fe:7.87,Co:8.90,Ni:8.90,
  Cu:8.96,Zn:7.13,Zr:6.51,Nb:8.57,Mo:10.2,Ru:12.4,Rh:12.4,Pd:12.0,Ag:10.5,Cd:8.65,
  Sn:7.31,Ta:16.7,W:19.3,Re:21.0,Os:22.6,Ir:22.4,Pt:21.4,Au:19.3,Pb:11.3
});

function planQuickReduction(sampleFile,backgroundFile,metadata,confirmed) {
  const base = planReduction(sampleFile,backgroundFile);
  if (base.error) return base;
  if (base.profile && !metadata.inputs.length) return base;
  const sample = readPatternMetadata(sampleFile);
  const cfg = metadata.cfg || {};
  const instrument = metadata.instrument;
  const config = base.config;
  const recipe = base.profile ? config : {};
  const sources = [confirmed ? '手动配对' : base.profile ? base.source : cfg.backgroundName ?
    '配置匹配本底' : sample.backgroundName ? '表头匹配本底' : '文件名标记本底'];
  if (metadata.cfg) sources.push('PDFgetX3 配置');
  if (instrument) sources.push('GSAS-II 单波长');
  if (metadata.element) sources.push('STRU 单元素 ' + metadata.element);
  const element = metadata.element;
  const formula = agreedValue('化学组成',config.composition?.replace(/\s+/g,''),cfg.composition);
  if (sample.composition || sample.axis || sample.wavelength || sample.qmax) sources.push('样品表头');
  if (element && formula && headerElements('composition = ' + formula)!==element) {
    throw new Error('结构中的单元素与样品化学组成不一致，请核对对应的结构和配置。');
  }
  const axis = agreedValue('横轴单位',config.axis,cfg.axis) || '';
  const wavelength = agreedValue('波长',config.wavelength,cfg.wavelength,instrument?.wavelength) ?? '';
  const coverage = pairedCoverage(sample,readPatternMetadata(backgroundFile),axis,wavelength);
  const composition = formula || element || '';
  let density = agreedValue('质量密度',config.density,cfg.density);
  if (!density && Object.hasOwn(ELEMENTAL_DENSITIES,composition)) {
    density = ELEMENTAL_DENSITIES[composition];
    sources.push(composition+' 单质参考密度 '+density.toPrecision(3)+' g/cm³（xraylib 4.3.0）');
  }
  const scale = agreedValue('本底倍率',recipe.background_scale,sample.backgroundScale,cfg.backgroundScale);
  if (scale==null) sources.push(base.doseRatio!=null?base.doseNote:'由配对数据检查空白倍率');
  const qmaxinst = agreedValue('仪器 Qmax',sample.qmaxinst,cfg.qmaxinst);
  const qmax = agreedValue('Qmax',recipe.qmax,sample.qmax,cfg.qmax);
  const qmin = agreedValue('Qmin',recipe.qmin,sample.qmin,cfg.qmin);
  if (qmaxinst && qmax>qmaxinst) throw new Error('配置的 Qmax 超出 Qmaxinst，请核对实验截断值。');
  if (qmaxinst) sources.push('Qmaxinst ' + formatValue(qmaxinst) + ' 1/Å');
  if (cfg.rmin>0) sources.push('归约网格从 0 Å 开始，未应用配置的 rmin');
  Object.assign(config,{
    axis,axis_unit:axis==='two_theta' ? 'degrees' : axis==='q' ? '1/angstrom' : '',
    wavelength,composition,density:density ?? '',background_scale:scale ?? base.doseRatio ?? '',qmaxinst:qmaxinst ?? '',
    qmin:Math.max(qmin ?? 0.5,coverage?.[0] ?? 0),qmax:qmax ?? '',
    rmax:cfg.rmax ?? config.rmax,rstep:cfg.rstep ?? config.rstep
  });
  if (qmin==null) sources.push('默认 Qmin ' + formatValue(config.qmin) + ' 1/Å');
  else if (qmin<config.qmin) sources.push('Qmin 已限于共同实测范围');
  const issue = reductionRangeIssue(config,coverage,qmaxinst);
  metadata.pair = {sample:sampleFile.name,background:backgroundFile.name};
  metadata.initial = {...config};
  return {...base,coverage,metadata,source:sources.join(' · '),
    automatic:Boolean(coverage && !issue && !requiredReductionFields(config).length)};
}

function reductionRangeIssue(config,coverage,qmaxinst) {
  if (qmaxinst && config.qmax>qmaxinst) return 'Q 上限不能超过配置中的 Qmaxinst。';
  if (!coverage) return '请核对横轴、波长及两份数据的共同实测范围。';
  if (config.qmin<coverage[0]-1e-8 || config.qmax>coverage[1]+1e-8) return '请将 Q 范围限制在样品和本底的共同实测范围内。';
  if (!(config.rstep>0 && config.rmax>=config.rstep && config.rmax/config.rstep<10000)) {
    return '请核对 r 上限与步长，归约网格最多支持 10,000 点。';
  }
  return '';
}

function quickStoredFile({name,text,normalized_sha256,normalized,experiment}) {
  return {name,text,normalized_sha256,normalized,experiment};
}

async function quickManifest(files) {
  const manifests = [];
  for (const file of files.filter(file=>/\.json$/i.test(file.name) && file.size<=32*1024*1024)) {
    let data;
    try { data = JSON.parse((await file.text()).replace(/^\uFEFF/,'')); }
    catch (error) { if (!(error instanceof SyntaxError)) throw error; }
    if (Array.isArray(data) || Array.isArray(data?.frames)) manifests.push({name:file.name, kind:'sequence'});
    else if (data?.format === PROJECT_FORMAT || data?.format === 'paira-gr-comparison') manifests.push({name:file.name, kind:'project', file});
  }
  if (manifests.length>1) throw new Error('一次请上传一个帧表或项目，以及与它对应的实验文件。');
  return manifests[0];
}

async function handoffQuickSequence(files, manifestName) {
  quickPlan(['sequence'],'已识别序列。正在转交帧文件并检查共同条件…');
  quickStep('sequence','active');
  const token = Array.from(crypto.getRandomValues(new Uint8Array(16)),byte=>byte.toString(16).padStart(2,'0')).join('');
  const db = await new Promise((resolve,reject) => {
    const open = indexedDB.open('pdf-app-upload',1);
    open.onupgradeneeded = () => open.result.createObjectStore('sequence');
    open.onsuccess = () => resolve(open.result);
    open.onerror = () => reject(new Error('无法转交文件。请从「整组序列分析」上传该组数据。'));
  });
  try {
    await new Promise((resolve,reject) => {
      const transaction = db.transaction('sequence','readwrite');
      transaction.oncomplete = resolve;
      transaction.onabort = () => reject(new Error('文件转交未完成。请从「整组序列分析」上传该组数据。'));
      transaction.objectStore('sequence').put({files,manifestName},token);
    });
  } finally {
    db.close();
  }
  location.assign('/sequence?upload='+token);
}

async function runQuickCurve(curve, structure, demo, upstreamLocal=null) {
  const target = structure ? 'fit' : (curve.kind === 'dofr' || verifiedMixtureRecipe(curve)) ? 'mixture' : 'search';
  const workspace = newWorkspace(target);
  const info = curve.info || curveMetadata(curve);
  const recipe = verifiedMixtureRecipe(curve);
  const dOfR = curve.kind === 'dofr';
  const verifiedExample = demo?.files?.[CURVE_INPUTS[target]] === curve.input ||
    (!structure && demo?.files?.gr_text === curve.input);
  quickPlan([target], dOfR ? '已识别 GudrunX d(r)。' :
    structure ? '已识别实验 G(r) 和结构模型。' : '已识别实空间曲线。');
  workspace.files[CURVE_INPUTS[target]] = quickStoredFile(curve);
  if (structure) workspace.files.structure_text = quickStoredFile(structure);
  for(const key of ['substrate_text','amorphous_text','tertiary_text'])if(structure?.[key])workspace.files[key]=quickStoredFile(structure[key]);
  if(structure?.secondary)workspace.files.secondary_text=quickStoredFile(structure.secondary);
  applyCurveSetup(workspace,curve);
  if (!demo) {
    const field = $('quick-chemistry');
    if (field?.value.trim()) {
      workspace.config[structure ? 'phase_elements' : 'elements'] = field.value.trim();
      field.value = '';
    }
  }
  // Preserve low-r data for short bonds in molecular and oxyanion CIFs.
  // Only set defaults on first upload. Retain the measured and rpoly bounds.
  if(structure && !demo && /^\s*_atom_site_fract_x\s*$/im.test(structure.text)){
    const symbols=new Set();
    // CIF columns are named. Quoted labels and column order vary across archives.
    for(const block of structure.text.split(/^\s*loop_\s*(?:#.*)?$/im).slice(1)){
      const fields=[];
      for(const raw of block.split(/\r?\n/)){
        const line=raw.trim();
        if(!line || line.startsWith('#'))continue;
        if(line.startsWith('_')){
          if(fields.includes('_atom_site_fract_x')&&symbols.size)break;
          fields.push(line.split(/\s/)[0].toLowerCase());continue;
        }
        const i=fields.indexOf('_atom_site_type_symbol');
        if(i<0 || !fields.includes('_atom_site_fract_x') || /^(?:data_|stop_|;)/i.test(line))break;
        const tokens=line.match(/'[^']*'|"[^"]*"|[^\s]+/g)||[];
        const m=(tokens[i]||'').replace(/["']/g,'').match(/^([A-Za-z]{1,2})(?:[0-9+-]+)?$/);
        if(m && tokens.length>=fields.length)symbols.add(m[1].toLowerCase());
      }
    }
    // For legacy label-only structures, use a plain, unambiguous formula sum.
    // Used only for the initial window. Structural interpretation stays server-side.
    if(!symbols.size && !/^\s*_atom_site_type_symbol\s*$/im.test(structure.text)){
      const formulas=[...structure.text.matchAll(/^[ \t]*_chemical_formula_sum[ \t]+['"]?([A-Z][A-Za-z0-9 \t.]*)['"]?[ \t]*\r?$/gim)];
      if(formulas.length===1 && /^(?:[A-Z][a-z]?[0-9.]*[ \t]*)+$/.test(formulas[0][1]))
        for(const e of formulas[0][1].match(/[A-Z][a-z]?/g))symbols.add(e.toLowerCase());
    }
    const has=symbol=>symbols.has(symbol.toLowerCase());
    const organic=has('C') && has('H');
    const oxyanion=has('O') && ['B','C','N','P','S','Si'].some(has);
    if(organic || oxyanion)workspace.config.rmin=Math.max(1,info.start,info.rpoly??0);
    if(organic && workspace.config.rmin<=4)workspace.config.rmax=Math.min(10,info.end);
  }
  const windowSettings = recipe ? {} : quickWindow(curve);
  if (verifiedExample && !recipe) {
    const config = Object.fromEntries(Object.entries(demo.config).filter(([key])=>Object.hasOwn(workspace.config,key)));
    Object.assign(workspace.config,config);
    workspace.qmaxSource = 'example';
    workspace.example = {title:'示例的实验条件',provenance:demo.provenance};
  }
  if (!structure && !windowSettings.error) Object.assign(workspace.config,windowSettings);
  const {qmax,elements,rmin,rmax} = workspace.config;
  if(!dOfR && !curveIssue(curve,target) && info.usable && !info.nonXray && !info.reciprocal &&
     (info.trustedGR || verifiedExample || (!info.labeled && /\.gr$/i.test(curve.name)))) {
    // Let the observation stand even when refinement, catalog lookup or its metadata fails.
    try {
      const first=upstreamLocal || (await requestApi('/api/peaks',{gr_text:curve.text,config:{confirm_gr:true}})).local;
      if(first) {
        quickSession.local=first;
        LocalPDF.show(first);
        quickSession.message='已读出实测峰表，继续核对结构与实验条件。';
        renderQuick();
      }
    } catch (err) {quickSession.localError=err.message;}
  }
  const issue = curveIssue(curve,target) || (info.nonXray || info.reciprocal ? '当前入口自动分析 X 射线实空间曲线。请核对文件的信号类型。'
    : structure && dOfR ? '该实验曲线是 GudrunX d(r)。已知结构精修需要同定义的 G(r)。'
    : !dOfR && !verifiedExample && !info.trustedGR && !((target==='search'||(structure&&workspace.qmaxSource==='inferred')) && /\.gr$/i.test(curve.name) && !info.labeled) ? '尚无法从表头确认曲线定义。请在高级参数中核对 G(r) 的来源与实验条件。'
    : !(dOfR ? info.usableGrid : info.usable) ? '曲线网格或误差列需复核。'
    : structure && info.rows>100000 ? '已知结构精修目前最多读取 100,000 行原始数据，请提供保留原步长的所需 r 区间。'
    : windowSettings.error ? windowSettings.error
    : structure && windowSettings.window && windowSettings.window !== 'none' ? '该 G(r) 使用了额外变换窗。当前自动精修无法复现此窗口。'
    : target==='search' && info.uncertain ? '表头 Qmax 有冲突，请核对实验设置。'
    : target!=='search' && !recipe && !(qmax > 0) ? (dOfR ? '已识别 GudrunX d(r)。请从归约记录补充实验 Qmax。' : target==='fit' && curve.experiment?.bandwidth?.reason ? 'Qmax 无法可靠估计。'+curve.experiment.bandwidth.reason+'，请提供归约记录。' : '请从归约记录补充实验 Qmax。')
    : needsElements(target) && !elements?.trim() ? '请补充样品的元素种类。'
    : rmin < Math.max(info.start,verifiedExample || recipe ? 0 : (info.rpoly ?? 0)) - 1e-7 ||
      rmax > info.end + 1e-7 || rmax-rmin < Math.max(2,20*info.step) - 1e-7
      ? '当前拟合区间与实测范围不匹配，请检查 r 范围。' : '');
  if (issue) {
    const canContinue = !curveIssue(curve,target) && !info.nonXray && !info.reciprocal &&
      (dOfR ? !structure && info.usableGrid : info.usable) && (!structure || info.rows<=100000) &&
      !windowSettings.error && (!structure || !windowSettings.window || windowSettings.window==='none');
    if (canContinue) quickSession.resume = {workspace};
    quickActivate(workspace);
    quickOpenAdvanced();
    quickPreview(curve,info);
    quickReview(issue);
    if (canContinue) ui['run-button'].textContent='确认条件并继续';
    return;
  }
  const res=await runQuickWorkspace(workspace);
  if(upstreamLocal && res.local && LocalPDF.compatible(upstreamLocal,res.local)){
    res.local={...upstreamLocal,model:res.local.model,source:res.local.source};
  }
}

function quickReducedFit(reduction, structure) {
  const curve = reducedCurveWorkspace(reduction,'mixture');
  const workspace = newWorkspace('fit');
  const {qmax,rmin,rmax} = reduction.run.result.settings;
  const values = reduction.run.result.curves.pdf;
  const pdf = curve.files.gr_text;
  workspace.files = {pdf_text:pdf,structure_text:quickStoredFile(structure)};
  applyCurveSetup(workspace,pdf);
  Object.assign(workspace.config,{qmax, rmin:rmin ?? workspace.config.rmin, rmax:Math.min(20,rmax ?? 20,values.at(-1)[0])});
  workspace.qmaxSource = 'reduction';
  workspace.upstream = curve.upstream;
  workspace.example = curve.example;
  return workspace;
}

async function runQuickReduction(workspace, structure) {
  const reduced = await runQuickWorkspace(workspace);
  if (structure && reduced.settings.window !== 'none') {
    quickReview('G(r) 已生成。当前自动结构精修无法复现这次归约使用的变换窗。');
    return;
  }
  if(reduced.selection?.review) {
    quickReview('归约已完成。请复核空白、校正量与峰位稳定性，暂不自动判相。');
    return;
  }
  const curve = structure ? quickReducedFit(workspace,structure) : reducedCurveWorkspace(workspace,'search');
  if (!structure) {
    const rows = reduced.curves.pdf;
    curve.config.rmin = Math.max(rows[0][0],1.5);
    curve.config.rmax = Math.min(rows.at(-1)[0],20);
    if (curve.config.rmax-curve.config.rmin < Math.max(2,20*(rows[1][0]-rows[0][0])) - 1e-7) {
      quickReview('已保留归约图。实空间有效范围过短，结构比较需要复核。');
      return;
    }
  }
  await runQuickWorkspace(curve);
}

async function runQuickPatterns(patterns, structure, metadata, assignedPair) {
  const pair = assignedPair || quickPair(patterns,metadata);
  if (!pair) {
    const [a,b] = patterns.map(readPatternMetadata);
    if (a.countMismatch || b.countMismatch) {
      quickReview('CHI 声明点数与实际行数不符，请检查文件是否完整。');
      return;
    }
    const same = a.valid && b.valid && a.rows.length===b.rows.length &&
      a.rows.every((row,index)=>row[0]===b.rows[index][0] && row[1]===b.rows[index][1]);
    if (!same && !a.unsupported && !b.unsupported && (!a.axis || !b.axis || a.axis===b.axis)) {
      quickSession.roles = {files:patterns,structure,metadata};
    }
    quickReview(same ? '两份曲线的横轴和强度相同。请上传独立测量的本底。' :
      quickSession.roles ? '已读到两份强度曲线。请根据实验记录确认样品和本底。' :
        '两份曲线的物理量或横轴条件不一致，请核对实验文件。');
    return;
  }
  const [sample,background] = pair;
  const plan = planQuickReduction(sample,background,metadata,Boolean(assignedPair));
  quickPlan(['reduce',structure ? 'fit' : 'search'],'已识别一维散射样品和本底。');
  const workspace = newWorkspace('reduce');
  workspace.files = {sample_text:quickStoredFile(sample),background_text:quickStoredFile(background)};
  Object.assign(workspace.config,plan.config);
  const {config,...proof} = plan;
  workspace.reductionSetup = proof;
  if (!proof.automatic) {
    if (!proof.error) quickSession.resume = {workspace,structure};
    quickActivate(workspace);
    quickOpenAdvanced();
    quickReview(proof.error || $('input-readiness').textContent || '请核对归约所需的条件。');
    if (!proof.error) ui['run-button'].textContent='确认条件并继续';
    return;
  }
  await runQuickReduction(workspace,structure);
}

async function runQuickDetector(files, structure) {
  quickPlan(['calibrate','integrate','reduce',structure ? 'fit' : 'search'],'已识别探测器文件，正在核对采集组。');
  if (files.some(file=>file.input.size>128*1024*1024)) {
    quickReview('探测器文件超出自动核对范围。请在二维工作台指定帧和已标定几何。');
    return;
  }
  const hashes = await Promise.all(files.map(file=>digestImage(file.input)));
  const profile = apsImageProfiles.find(candidate=>candidate.hashes.every(hash=>hashes.includes(hash)));
  if (!profile) {
    const groups = new Set(hashes.map(hash=>apsImageProfiles.find(group=>group.hashes.includes(hash))?.id).filter(Boolean));
    const frames = files.filter(file=>file.kind==='detector');
    const masks = files.filter(file=>file.kind==='mask');
    if (groups.size>1) {
      quickReview('原图来自不同采集距离。请上传同组标样、样品和本底。');
    } else if (frames.length===3 && masks.length<=1 && frames.length+masks.length===files.length) {
      if (new Set(hashes.filter((hash,index)=>files[index].kind==='detector')).size!==3) {
        quickReview('三份原图中有内容相同的文件。请核对标样、样品和本底。');
        return;
      }
      quickSession.roles = {kind:'detector',files:frames,mask:masks[0],structure};
      quickReview('已识别三张探测器图像。请按采集记录确认样品、标样和本底。');
    } else {
      quickReview('尚未核对这组原图的几何及角色。请上传同组标样、样品和本底，或在高级参数中核对采集条件。');
    }
    return;
  }
  const extra = files.filter((file,index)=>!profile.hashes.includes(hashes[index]));
  const mask = extra.find(file=>hashes[files.indexOf(file)]===apsReferenceMask);
  if (extra.length > (mask ? 1 : 0)) {
    quickReview('另有文件未纳入已核对的几何或掩膜，请确认这组原图的配置。');
    return;
  }
  const ordered = profile.hashes.map(hash=>files[hashes.indexOf(hash)].input);
  resetImageFiles();
  quickActivate(newWorkspace('imaging'));
  $('i-auto-run').checked = true;
  ['i-calibrant-image','i-image','i-background'].forEach((id,index)=>setQuickFiles($(id),[ordered[index]]));
  if (mask) setQuickFiles($('i-mask'),[mask.input]);
  const receipt = await runMatchedImages(ordered,++autoImageRevision,(id,state)=>{
    quickStep(id,state);
    if (id==='calibrate' && state==='done') quickView('imaging');
  });
  if (!receipt) {
    if (imageState().receipt) quickView('imaging');
    quickReview($('image-status').textContent || '二维处理需要复核。');
    return;
  }
  quickView('imaging');
  const workspace = integratedReductionWorkspace(receipt);
  if (!workspace.reductionSetup?.profile) {
    quickReview('二维积分结果已保存。共同 Q 覆盖或归约配方还需核对。');
    return;
  }
  await runQuickReduction(workspace,structure);
}

function prepareQuickDetectorReduction(receipt) {
  if (quickSession?.state!=='review' || quickSession.detectorWorkspace!==current()) return false;
  const state = imageState();
  if (receipt!==state.receipt || state.resultStale || receipt.geometrySource!=='calibration' ||
      !state.calibrationReceipt || receipt.config.background_geometry_basis!=='experiment_record') {
    imageStatus('一键任务需使用本组通过标定且按采集记录匹配的当前积分结果。');
    return true;
  }
  const workspace = integratedReductionWorkspace(receipt);
  workspace.reductionSetup = {source:'由本组二维积分生成，按实验记录确认归约条件'};
  quickSession.resume = {workspace,structure:quickSession.detectorStructure};
  quickStep('calibrate','done');
  quickStep('integrate','done');
  quickView('imaging');
  quickActivate(workspace);
  quickOpenAdvanced();
  quickReview($('input-readiness').textContent || '请核对归约所需的条件。');
  renderQuick();
  return true;
}

async function routeQuickGroup(files, demo) {
  if (!files.length || files.length>513) throw new Error('请选择一组实验文件。');
  if (new Set(files.map(file=>file.name)).size!==files.length) throw new Error('文件同名。请先区分文件名。');
  const metaFiles=files.filter(f=>/^paira-gr\.json$/i.test(f.name));
  if(metaFiles.length){
    const gr=files.filter(f=>/\.gr$/i.test(f.name));
    if(metaFiles.length!==1||metaFiles[0].size>131072||gr.length!==1||gr[0].size>4000000)throw new Error('实验清单需要一份无表头 .gr 和一份 paira-gr.json。');
    const spec=JSON.parse(await metaFiles[0].text());
    const bytes=await gr[0].arrayBuffer();
    const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',bytes)),n=>n.toString(16).padStart(2,'0')).join('');
    const rows=spec?.files?.filter?.(r=>r.gr_sha256===hash);
    const q=rows?.[0]?.qmax_invA;
    const text=new TextDecoder('utf-8',{fatal:true}).decode(bytes);
    if(spec?.probe!=='xray'||spec.quantity!=='G'||spec.r_unit!=='A'||spec.g_unit!=='A^-2'||rows?.length!==1||!Number.isFinite(q)||q<=0||q>60||bytes.byteLength>4000000||text.split(/\r?\n/).some(l=>l.trim()&&!/^[+\-.\d]/.test(l.trim())))throw new Error('实验清单需为 X 射线 G(r)，单位 A、A^-2。请核对文件哈希、Qmax 和裸数据。');
    const head='# probe = xray\n# q_unit = A^-1\n# quantity = G\n# qmax = '+q+'\n# r (A) G(r) (A^-2)\n# source_gr_sha256 = '+hash+'\n';
    files=files.filter(f=>f!==metaFiles[0]).map(f=>f===gr[0]?new File([head,text],f.name,{type:'text/plain'}):f);
  }

  const manifest = await quickManifest(files);
  if (manifest?.kind === 'sequence') {
    await handoffQuickSequence(files,manifest.name);
    return;
  }
  if (manifest?.kind === 'project') {
    if (files.length!==1) throw new Error('打开已有项目时请只选择项目 JSON。');
    const input = ui['project-file'];
    setQuickFiles(input,[manifest.file]);
    await openProject({target:input});
    if (ui.status.dataset.kind==='error') throw new Error(ui.status.textContent);
    if (ComparePDF.active())return;
    quickSession.prepared = mode;
    quickSession.message = '已打开保存的 PDF-APP 项目。';
    return;
  }
  if (files.length>128) throw new Error('没有检测到帧表，最多可直接识别 128 份曲线。');
  const entries = await Promise.all(files.map(file=>quickFile(file,
    file===demo?.files.gr_text || file===demo?.files.pdf_text)));
  const structures = entries.filter(file=>file.kind==='structure');
  if (structures.length>3) throw new Error('一次最多提供三份 CIF。');
  const [structure] = structures;
  const sidecars = entries.filter(file=>['cfg','instrument'].includes(file.kind));
  const references=structure ? entries.filter(f=>/^(substrate|amorphous)\.gr$/i.test(f.name) && f.kind==='gr' && entries.filter(v=>v.kind==='gr').length>1):[];
  const inputs = entries.filter(file=>!structures.includes(file) && !sidecars.includes(file) && !references.includes(file));
  for(const f of references){
    const key=f.name.split('.')[0].toLowerCase()+'_text';
    if(inputs.length!==1 || inputs[0].kind!=='gr'||structure[key])throw new Error('需要一条样品 G(r)，每种参考只选一条。');
    structure[key]=f;
  }
  if(structures.length>=2){
    if(inputs.length!==1 || inputs[0].kind!=='gr'||!structures.every(v=>/^\s*data_/im.test(v.text)))throw new Error('多相比较需要一条 G(r) 和两至三份 CIF。');
    structure.secondary=structures[1];if(structures[2])structure.tertiary_text=structures[2];
  }
  if (sidecars.length && !(inputs.length===2 && inputs.every(file=>file.kind==='pattern'))) {
    quickReview('配置和仪器记录请与一份样品、一份本底强度同时上传，可附一份结构文件。');
    return;
  }
  if (inputs.some(file=>file.kind==='neutron')) {
    quickReview('检测到 Gudrun 中子 DCS。当前分析内核适用于 X 射线总散射。');
    return;
  }
  const reciprocal = inputs.find(file=>file.kind==='reciprocal');
  if (reciprocal) {
    const head=reciprocal.text.split(/^\s*[+-]?(?:\d|\.\d)/m)[0];
    const field=key=>head.match(new RegExp('^\\s*#?\\s*'+key+'\\s*=\\s*([^\\s#]+)','im'))?.[1]?.toLowerCase();
    if (inputs.length===1 && field('mode')==='xray' && field('definition')==='faber_ziman' &&
        field('input_window')==='none' && (field('axis_unit')==='1/angstrom'|| /#L\s+Q\((?:Å|A)\^-1\)/i.test(head))) {
      const config={mode:'xray',signal:reciprocal.reducedSignal.toLowerCase()+'q',definition:'faber_ziman',input_window:'none',axis:'q',axis_unit:'1/angstrom'};
      for(const k of ['qmin','qmax','rstep','rmax']) if(field(k))config[k]=Number(field(k));
      const data=await requestApi('/api/transform',{sample_text:reciprocal.text,config});
      const converted=await quickFile(new File([data.gr_text],reciprocal.name+'-direct.gr'));
      await runQuickCurve(converted,structure,null,data.local);
      quickSession.message='直接从 '+reciprocal.reducedSignal+'(Q) 变换，未重复扣空白。'+quickSession.message;
      return;
    }
    quickReview(`检测到已归约的 ${reciprocal.reducedSignal}(Q)。请提供 G(r)，或单独上传含 mode=xray、axis_unit=1/angstrom、definition=faber_ziman、input_window=none 的已核实曲线。`);
    return;
  }
  const gr = inputs.filter(file=>['gr','dofr'].includes(file.kind));
  if (gr.length===inputs.length && gr.length===1) {
    await runQuickCurve(gr[0],structure,demo);
  } else if (!structure && gr.length===inputs.length && gr.length>=2 && gr.every(file=>file.kind==='gr')) {
    if (gr.length>12) await handoffQuickSequence(files);
    else await ComparePDF.start(gr.map(({name,text})=>({name,text})));
  } else if (inputs.some(file=>file.kind==='detector') && inputs.every(file=>['detector','mask','geometry'].includes(file.kind))) {
    await runQuickDetector(inputs,structure);
  } else if (inputs.length===2 && inputs.every(file=>file.kind==='pattern')) {
    await runQuickPatterns(inputs,structure,reductionMetadata(sidecars,structure));
  } else if (inputs.length===1 && inputs[0].kind==='pattern' && readPatternMetadata(inputs[0]).axis) {
    quickReview('已读取散射强度。请同时上传对应本底，以便核对配对和归约条件。');
  } else {
    quickReview('尚未确认这一组文件的用途。请核对文件表头，或在高级参数中选择分析模块。');
  }
}

async function quickDemo(name) {
  if (name==='sequence') {
    const manifest = await requestApi('/api/sequence/example');
    return {files:[new File([JSON.stringify(manifest)],'SrFe2As2-sequence.json',{type:'application/json'})]};
  }
  const example = await requestApi('/api/examples/'+encodeURIComponent(name));
  const files = Object.fromEntries(MODES[example.mode].files.map(({key})=>
    [key,new File([example[key]],example.names?.[key] || exampleFileName(name,key,example[key]))]));
  return {files:Object.values(files),demo:{files,config:example.config,provenance:example.provenance}};
}

async function startQuick(readGroup) {
  if (quickRunning || busy || ComparePDF.waiting()) return;
  quickSession = {state:'running',message:'正在识别输入文件与实验条件…',steps:[],views:[],prepared:null,files:[]};
  clearWorkbenchReport();
  $('quick-advanced').open = false;
  showExamples(false);
  await executeQuick(async()=>{
    const {files,demo} = await readGroup();
    quickSession.files = files.map(file=>file.name);
    const fileList = files.slice(0,4).map(file=>file.name).join(' · ');
    $('quick-file-summary').textContent = (files.length>4 ? `${files.length} 个文件 · ` : '') +
      fileList + (files.length>4 ? ' 等' : '');
    await routeQuickGroup(files,demo);
  });
}

async function continueQuick({workspace,structure}) {
  if (workspace.mode!=='reduce' && !(workspace.config.qmax>0 || workspace.qmaxSource==='recipe')) {
    quickReview('请从归约记录补充实验 Qmax。');
    renderQuick();
    return;
  }
  if ($('input-readiness').dataset.ready!=='true') {
    quickReview($('input-readiness').textContent);
    renderQuick();
    return;
  }
  quickSession.state = 'running';
  quickSession.confirmed = true;
  $('quick-advanced').open = false;
  await executeQuick(()=>workspace.mode==='reduce' ? runQuickReduction(workspace,structure) : runQuickWorkspace(workspace));
}

async function executeQuick(action) {
  quickRunning = true;
  setBusy(false);
  renderQuick();
  try {
    await action();
    if (quickSession.state === 'running' && !quickSession.steps.some(step=>step.id==='sequence')) {
      quickSession.state = 'done';
      if (quickSession.views.length) {
        const result = current().run.result;
        quickSession.message = result.decision?.title || (mode==='mixture' ? ({
          pair_supported:'分析完成。当前数据支持库内双相候选。',
          single_reference:'分析完成。保留单相参照，第二相证据不足。',
          single_only:'分析完成。当前库内有可比单相模型。',
          insufficient:'分析完成。当前结构证据不足，已保留实测曲线。'
        }[mixtureDecision(result).classification] || '分析完成。请查看结果。') :
          '分析完成。可查看实验、精修和残差曲线。');
      }
      if(quickSession.views.length && current().run?.result.experiment?.level==='explore'){
        const alerts=current().run.result.experiment.warnings;
        quickSession.message=alerts.find(v=>v.includes('仅供探索') || v.includes('暂不判相')) || '缺少完整实验条件，仅供探索。';
      }
      if (quickSession.confirmed) quickSession.message = '已按确认的实验条件继续。' + quickSession.message;
      quickSession.resume = null;
    }
  } catch (error) {
    quickReview(error.message);

    if (quickSession.resume) quickOpenAdvanced();
  } finally {
    quickRunning = false;
    setBusy(false);
    renderQuick();
    const stages = quickSession.views.map(workbenchReportStage).filter(Boolean);
    if (stages.length) publishWorkbenchReport({
      stages, files:quickSession.files, steps:quickSession.steps.map(step=>({...step})),
      state:quickSession.state, message:quickSession.message, createdAt:new Date().toISOString()
    });
    else if(quickSession.local){
      const z=quickSession.local;
      const msg=quickSession.message;
      LocalPDF.show(z);
      workbenchReport.publish({overview:'实测峰表 · 结构分析待复核',
        build:()=>({title:'Paira 实测峰表',downloadName:'Paira-局部结构',meta:[['输入',quickSession.files.join('、')],['原始 SHA-256',z.source||'—']],
        summary:['仅完成实测峰分析。',msg],stages:[LocalPDF.stage(z)]})});
    }
  }
}

$('quick-advanced').addEventListener('toggle',quickWorkspaceVisibility);
function showExamples(visible) {
  const toggle = $('quick-demo-toggle');
  $('quick-demos').hidden = !visible;
  toggle.setAttribute('aria-expanded',String(visible));
  toggle.textContent = visible ? '收起示例' : '运行示例';
}
$('quick-demo-toggle').addEventListener('click',()=>showExamples($('quick-demos').hidden));
$('quick-advanced').addEventListener('toggle',()=>{
  if ($('quick-advanced').open) showExamples(false);
});
for (const button of document.querySelectorAll('[data-quick-demo]')) {
  button.addEventListener('click',()=>startQuick(()=>quickDemo(button.dataset.quickDemo)));
}
$('quick-files').addEventListener('change',event=>{
  const files = [...event.target.files];
  event.target.value = '';
  if (files.length) startQuick(()=>({files}));
});
const quickDrop = $('quick-upload-zone');
quickDrop.addEventListener('dragover',event=>{
  if (!event.dataTransfer.types.includes('Files')) return;
  event.preventDefault();
  if (!busy && !quickRunning) quickDrop.classList.add('is-dragging');
});
quickDrop.addEventListener('dragleave',event=>{
  if (!quickDrop.contains(event.relatedTarget)) quickDrop.classList.remove('is-dragging');
});
quickDrop.addEventListener('drop',event=>{
  event.preventDefault();
  quickDrop.classList.remove('is-dragging');
  const files = [...event.dataTransfer.files];
  if (files.length) startQuick(()=>({files}));
});

renderMode();

(async function showBuild(){
  const el=document.querySelector('.build-info');
  if (!el) return;
  try{
    const response=await fetch('/api/health',{cache:'no-store'});
    if(!response.ok)throw Error();
    const h=await response.json();
    hasTheoryLibrary = Boolean(h.theory?.spectra);
    el.textContent='Paira · '+h.version+' · R1'+(h.theory?.spectra?' · COD '+h.theory.spectra.toLocaleString('en-US')+' 条 · X 射线 Q25':' · 使用内置参考结构库');
  }catch{el.textContent='Paira · 计算服务暂时无法连接'}
})();
