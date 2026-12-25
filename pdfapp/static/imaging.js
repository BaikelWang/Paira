'use strict';

const imageFieldGroups = {
  'image-reader-fields': [
    ['hdf5_dataset','HDF5 数据集路径','text',''], ['frame_index','帧号（从 0 起）','number',0],
    ['background_hdf5_dataset','本底数据集路径','text',''], ['background_frame_index','本底帧号','number',0],
    ['mask_hdf5_dataset','掩膜数据集路径','text',''], ['mask_frame_index','掩膜帧号','number',0],
    ['saturation_limit','线性上限（原图数值，可选）','number',''],
    ['prior_wavelength_angstrom','采集记录波长（Å，可选）','number',''],
    ['prior_distance_mm','独立记录的有效距离（mm）','number',''],
    ['distance_tolerance_mm','有效距离允许偏差（±mm）','number','']
  ],
  'image-calibration-fields': [
    ['calibrant','标样','text','LaB6'], ['detector','pyFAI 探测器名或 generic','text','generic'],
    ['pixel1_mm','行像素尺寸（mm）','number',''], ['pixel2_mm','列像素尺寸（mm）','number',''],
    ['wavelength_angstrom','波长（Å）','number',''], ['distance_mm','距离初估（mm）','number',''],
    ['center_x_px','束心列初估（px）','number',''], ['center_y_px','束心行初估（px）','number',''],
    ['rot1','rot1 初估（rad）','number',''], ['rot2','rot2 初估（rad）','number',''],
    ['rot3','rot3 初估（rad）','number',''],['orientation','探测器方向编号（1–4）','number',3],
    ['ring_strategy','自动选环方式','select','generic'],
    ['holdout_rings','整环留出编号（逗号分隔，可选）','text',''],
    ['fit_profile','可调几何参数','select','center_distance'],['max_holdout_rms_q','留出 RMS 上限（1/Å）','number',0.025]
  ],
  'image-integration-fields': [
    ['unit','一维横轴','select','q_inv_a'], ['npt','积分点数','number',1600],
    ['pixel_split','像素分割','select','no'],
    ['background_scale','本底倍率','number',1], ['polarization_factor','偏振因子（可选）','number',''],
    ['solid_angle','应用立体角校正','checkbox',true],
    ['normalization_factor','样品入射束流或曝光归一因子','number',1],
    ['background_normalization_factor','本底归一因子','number',1],
    ['radial_low','积分轴起点（所选横轴单位）','number',''],['radial_high','积分轴终点','number',''],
    ['azimuth_low','方位角起点（度）','number',''],['azimuth_high','方位角终点（度）','number','']
  ]
};
const esrfImageDemo = {
  fileName: 'SRM660a_31p8keV_3500mm_p900kw_0001_0000_0270.edf',
  fileSize: 3463444,
  title: 'ESRF LaB₆ 两维标样',
  provenance: 'Wilson A. Crichton、Jérôme Kieffer、Pierre Wattecamps、Valentin Valls、Gilles Berruyer、Marie Ruat、Vincent Favre-Nicolin（ESRF，2023）',
  sources: {
    dataset: 'https://doi.org/10.5281/zenodo.7957395',
    license: 'https://creativecommons.org/licenses/by/4.0/'
  },
  fields: {
    detector: 'PilatusCdTe900kw',
    calibrant: 'LaB6',
    wavelength_angstrom: 0.3898874164559748,
    distance_mm: 3500,
    center_x_px: 4950,
    center_y_px: 97,
    fit_profile: 'narrow_arc',
    max_holdout_rms_q: 0.01
  }
};
const imageFileIds = ['i-image','i-calibrant-image','i-mask','i-background','i-geometry'];
const apsReferenceMask = '94dc9de622b97727f1a8b81f56ac6344ea2b9540b4407ef58523f08d2cb917ef';
const apsImageProfiles = [
  {
    id: 'aps_11idb_170', nominalDistance: 170, backgroundNorm: 1.0041024921439676,
    hashes: [
      '929b03b649fa14758c79fee8a91f9f2b7f100fb2f59e242ef2d05e3a7c4c8f49',
      '9c41cfff27fb16326163be154ba834d54b071603a48c331b67a936f59dea28b3',
      'c5fd63de524373e5dfa574e4bd160b36e8ca6be946a5561abaca7e7246da9f48'
    ]
  },
  {
    id: 'aps_11idb_180', nominalDistance: 180, backgroundNorm: 0.9959521063327291,
    hashes: [
      'c8dc4d14f0a7396288c49c6c9c908e3f02e94d52fdf438afb74f4f32ab9eb0a9',
      '94c2d3c3c90503916bc8700a2a71af7aefdb1e1c76c0e6d70fc5c690967e9d90',
      '4528ba2619209881c14885e953630715f303b68f17b0803d5af1a3c4eefe87a1'
    ]
  }
];
const imageDigestCache = new WeakMap();
let autoImageRevision = 0;
let autoImageTimer;
const imageRoles = {
  'i-image': {key:'image', label:'样品', help:'用于积分。支持 TIFF、EDF 或 HDF5/NeXus。'},
  'i-calibrant-image': {key:'calibrant', label:'标样', help:'用于标定探测器几何。'},
  'i-background': {key:'background', label:'本底', help:'与样品使用同一采集几何的独立空管图像。'},
  'i-mask': {key:'mask', label:'掩膜', help:'可选。须与图像尺寸一致，非零像素排除，0 保留。'},
  'i-geometry': {key:'geometry', label:'几何文件', help:'使用已有 PONI 或几何 JSON，可直接进入积分。'}
};
const imageRoleStatus = {};
for (const [id, role] of Object.entries(imageRoles)) {
  const input = $(id);
  const help = node('small','image-role-help',role.help);
  const detail = node('small','image-role-detail');
  help.id = id+'-help';
  detail.id = id+'-selected';
  input.setAttribute('aria-describedby',help.id+' '+detail.id);
  input.closest('label').append(help,detail);
  imageRoleStatus[id] = detail;
}
const imageCalibrationStatus = node('p','section-help image-stage-help');
const imageIntegrationStatus = node('p','section-help image-stage-help');
$('i-advanced').append(imageCalibrationStatus,imageIntegrationStatus);
const imageAttribution = node('p','section-help');
imageAttribution.hidden = true;
$('i-image').closest('label').after(imageAttribution);
let imageDrawSequence = 0;
let imageCalibrationView = false;
let selectedImageCurve = 'sample';
const imageWorkspace = () => workspaces.imaging;

function imageState() {
  return imageWorkspace().imagingState ||= { fields:{}, points:[], geometry:null, receipt:null };
}

function restoreImageState(saved) {
  if(!isRecord(saved) || !validConfig(saved.fields) || !Array.isArray(saved.points) ||
     saved.points.some(p=>!isRecord(p)||![p.x,p.y,p.ring].every(Number.isFinite))) throw new Error('二维设置或环点记录异常。');
  for(const record of [saved.receipt,saved.calibrationReceipt]){
    if(!record)continue;
    if(!isRecord(record.config)||!isRecord(record.result)||!['preview','calibrate','integrate'].includes(record.operation)){
      throw new Error('二维运行记录不完整。');
    }
    const {preview,curves}=record.result;
    if(!isRecord(preview)||!Number.isFinite(preview.source_width)||!Number.isFinite(preview.source_height)||
       typeof preview.data_url!=='string'||!/^data:image\/(png|jpeg);base64,/.test(preview.data_url))throw new Error('二维预览格式异常。');
    if(curves && (!Array.isArray(curves.sample) || ['sample','background','corrected'].some(key=>
      curves[key] != null && (!Array.isArray(curves[key]) || curves[key].some(row=>!Array.isArray(row)||row.length<2||!row.every(Number.isFinite)))))){
      throw new Error('二维积分曲线格式异常。');
    }
  }
  return saved;
}

function imageStatus(message) { $('image-status').textContent = message; }

function resetImageFiles({keepImage = false} = {}) {
  autoImageRevision += 1;
  clearTimeout(autoImageTimer);
  for (const id of keepImage ? imageFileIds.slice(1) : imageFileIds) $(id).value='';
  $('i-same').value='';
  $('i-auto-setup').textContent='上传同次采集的原图，匹配到已核对的条件后自动标定和积分。';
  imageCalibrationView = false;
  selectedImageCurve = 'sample';
  imageStatus('');
}

function showImageAttribution() {
  const example = imageWorkspace().example;
  imageAttribution.hidden = example?.sources?.dataset !== esrfImageDemo.sources.dataset;
  imageAttribution.replaceChildren();
  if (imageAttribution.hidden) return;
  const source = node('a','','Crichton 等（ESRF，2023）');
  source.href = esrfImageDemo.sources.dataset;
  const license = node('a','','CC BY 4.0');
  license.href = esrfImageDemo.sources.license;
  for (const link of [source,license]) {
    link.target = '_blank';
    link.rel = 'noopener noreferrer';
  }
  imageAttribution.append(source,' · ',license);
}

function ingestDetectorImage() {
  const state = imageState();
  state.points = [];
  state.receipt = null;
  state.resultStale = false;
  state.previewStale = false;
  imageCalibrationView = false;
  selectedImageCurve = 'sample';
  $('i-same').value = '';
  showImageAttribution();
  drawImageResult();
}

async function loadImagingDemo() {
  const response = await fetch('/api/examples/esrf-lab6.edf');
  if (!response.ok) {
    const error = await response.json().catch(() => null);
    throw new Error(error?.error?.message || '无法载入 ESRF 二维示例。');
  }
  const bytes = await response.arrayBuffer();
  if (bytes.byteLength !== esrfImageDemo.fileSize) throw new Error('ESRF 二维示例文件不完整。');

  const image = new File([bytes],esrfImageDemo.fileName,{type:'application/octet-stream'});
  const transfer = new DataTransfer();
  transfer.items.add(image);
  const previous = imageWorkspace().imagingState;
  const hasInputs = imageFileIds.some(id => $(id).files.length)
    || previous?.geometry || previous?.receipt || previous?.calibrationReceipt
    || previous?.points?.length || Object.keys(previous?.fields || {}).length;
  if (hasInputs && !window.confirm('载入示例会替换二维工作区的当前文件、设置与结果。继续载入？')) {
    return false;
  }

  const workspace = newWorkspace('imaging');
  workspace.example = {
    title: esrfImageDemo.title,
    provenance: esrfImageDemo.provenance,
    sources: esrfImageDemo.sources
  };
  workspace.imagingState = {
    fields: {...esrfImageDemo.fields},
    points: [],
    geometry: null,
    receipt: null
  };
  $('i-image').files = transfer.files;
  resetImageFiles({keepImage:true});
  workspaces.imaging = workspace;
  ingestDetectorImage();
  imageStatus('ESRF LaB₆ 原图已载入。可点击预览或标定。');
  return true;
}

function showImaging() {
  const state = imageState();
  $('i-auto-run').checked = state.autoRunOnUpload !== false;
  for (const [id, defs] of Object.entries(imageFieldGroups)) {
    const fields = [];
    for (const [key,label,type,initial] of defs) {
      const options = key==='unit' ? [['q_inv_a','Q（1/Å）'],['two_theta_deg','2θ（度）']] :
        key==='pixel_split' ? [['no','不分割'],['bbox','像素边界框']] :
        key==='fit_profile' ? [['center_distance','距离、水平和垂直束心'],['narrow_arc','距离和水平束心（窄弧）'],['with_tilts','距离、两向束心、rot1 和 rot2']] :
        key==='ring_strategy' ? [['generic','通用选环'],['aps_11idb_radial','APS 11-ID-B · 2048 × 2048 CeO₂ 分段选环']] : undefined;
      const def = {key,label,type,initial,options,required:false};
      const field = buildField(def, state.fields[key] ?? initial, 'image-'+key, value => {
        state.fields[key] = value;
        state.manualImageSettings = true;
        if (id === 'image-calibration-fields' || ['mask_hdf5_dataset','mask_frame_index','saturation_limit',
            'prior_wavelength_angstrom','prior_distance_mm','distance_tolerance_mm'].includes(key)) {
          if (imageGeometrySource(state)==='calibration') state.geometryStale = true;
        }
        autoImageRevision += 1;
        const frameChanged = ['hdf5_dataset','frame_index','mask_hdf5_dataset','mask_frame_index'].includes(key);
        markImageInputsChanged(frameChanged);
      });
      if (key === 'fit_profile' || key === 'ring_strategy') field.classList.add('wide');
      fields.push(field);
    }
    $(id).replaceChildren(...fields);
  }
  showImageAttribution();
  drawImageResult();
}

function markImageInputsChanged(frameChanged = false) {
  const state = imageState();
  if (state.receipt) state.resultStale = true;
  if (frameChanged) {
    state.points = [];
    state.previewStale = !!state.receipt;
  }
  drawImageResult();
  if (state.receipt) imageStatus('输入已更改。下方仍显示上次运行的记录，可在核对设置后重算。');
}

function imageGeometrySource(state) {
  if (!state.geometry) return null;
  return state.geometrySource || (state.geometryName?.startsWith('由 ') ? 'calibration' : 'file');
}

function imageFileFor(operation) {
  if (operation !== 'integrate' && $('i-calibrant-image').files[0]) return $('i-calibrant-image').files[0];
  return $('i-image').files[0];
}

function imageRunBlocker(operation) {
  if (!imageFileFor(operation)) return '请先选择本次运行的标样或样品图像。';
  if (operation === 'calibrate') {
    const value = key => $('image-'+key)?.value;
    if (!(Number(value('wavelength_angstrom')) > 0 && Number(value('distance_mm')) > 0)) {
      return '标定需填写正的波长（Å）和距离初估（mm）。';
    }
    if (['generic','detector'].includes(value('detector')?.trim().toLowerCase()) &&
        !(Number(value('pixel1_mm')) > 0 && Number(value('pixel2_mm')) > 0)) {
      return '通用探测器需在高级设置中填写行、列像素尺寸（mm）。';
    }
  }
  if (operation === 'integrate') {
    if (imageState().geometryStale) return '标定输入已变更或最近标定失败，请重新标定或载入独立几何。';
    if (!imageState().geometry) return '积分需先通过标定或载入 PONI／几何 JSON。';
    if ($('i-background').files.length && !$('i-same').value) return '请选择样品和本底的几何匹配依据。';
  }
  return '';
}

function imageFileLabel(file) {
  const size = file.size ?? file.bytes;
  const formatted = Number.isFinite(size) ? (size >= 1048576 ? (size/1048576).toFixed(2)+' MiB'
    : (size/1024).toFixed(1)+' KiB') : '';
  return [file.name,formatted].filter(Boolean).join(' · ');
}

function updateImageStages() {
  const state = imageState(), latest = state.receipt;
  for (const [id, role] of Object.entries(imageRoles)) {
    const file = $(id).files[0];
    const previous = (role.key === 'calibrant' ? state.calibrationReceipt?.result?.input_files?.image :
      latest?.result?.input_files?.[role.key]);
    const detail = imageRoleStatus[id];
    detail.textContent = file ? '已选 '+imageFileLabel(file) : previous ? '上次运行用 '+imageFileLabel(previous) : '';
    detail.hidden = !detail.textContent;
  }
  const source = imageGeometrySource(state);
  const latestCalibration = latest?.operation === 'calibrate' ? latest.result.calibration : null;
  const geometryReady = state.geometryStale ? '旧几何待复核 · 已暂停积分' :
    source === 'calibration' ? '标定通过，可用于积分' : source ? '已载入外部几何' : '等待可用几何';
  $('geometry-label').textContent = source ? geometryReady+' · '+(state.geometryName || '当前项目几何') : '尚无可用几何。';
  imageCalibrationStatus.textContent = imageRunBlocker('calibrate') || '可直接标定，也可先预览并补选环点。';
  imageIntegrationStatus.textContent = imageRunBlocker('integrate') || '请核对当前样品的探测器、波长和几何。';
  for (const operation of ['preview','calibrate','integrate']) {
    $('i-'+operation).disabled = !!imageRunBlocker(operation);
  }
  const statuses = [
    ['导入', $('i-image').files.length ? '当前文件已就绪' : latest ? '项目已恢复 · 重算需选原文件' : '请选择探测器文件',
      $('i-image').files.length ? 'ready' : 'pending'],
    ['标定与几何',latestCalibration?.status === 'review_required'
      ? '本次标定需复核' : geometryReady,
      state.geometryStale || latestCalibration?.status === 'review_required' ? 'review' : source ? 'ready' : 'pending'],
    ['积分',latest?.operation === 'integrate'
      ? (state.resultStale ? '可复核上次曲线' : '一维曲线已生成') : imageRunBlocker('integrate') ? '待输入与几何' : '可手动运行',
      latest?.operation === 'integrate' || !imageRunBlocker('integrate') ? 'ready' : 'pending']
  ];
  const cards = statuses.map(([label,detail,status]) => {
    const card = node('div','imaging-stage');
    card.dataset.status = status;
    card.append(node('strong','',label),node('span','',detail));
    return card;
  });
  $('image-stage-summary').replaceChildren(...cards);
  const canPick = !!imageFileFor('calibrate') && !!latest?.result?.preview && !state.previewStale && !imageCalibrationView;
  $('i-pick').disabled = !canPick;
  $('i-ring').disabled = !canPick;
  $('i-undo').disabled = !canPick || !state.points.length;
}

function imageConfig() {
  const cfg = {};
  for (const defs of Object.values(imageFieldGroups)) {
    for (const [key,,type] of defs) {
      if(type==='checkbox'){cfg[key]=$('image-'+key).checked;continue;}
      const value = $('image-'+key).value.trim();
      if (value !== '') cfg[key] = type === 'number' ? Number(value) : value;
    }
  }
  if(['rot1','rot2','rot3'].some(key=>key in cfg))cfg.rotation_rad=[cfg.rot1 || 0,cfg.rot2 || 0,cfg.rot3 || 0];
  for(const key of ['rot1','rot2','rot3'])delete cfg[key];
  if(cfg.holdout_rings)cfg.holdout_rings=cfg.holdout_rings.split(/[，,\s]+/).filter(Boolean).map(Number);
  cfg.fit_parameters=cfg.fit_profile==='narrow_arc'?['distance','center_x']:['distance','center_x','center_y'];
  if(cfg.fit_profile==='with_tilts')cfg.fit_parameters.push('rot1','rot2');
  delete cfg.fit_profile;
  for(const [prefix,key] of [['radial','radial_range'],['azimuth','azimuth_range']]){
    const lo=cfg[prefix+'_low'],hi=cfg[prefix+'_high'];
    if(lo!==undefined || hi!==undefined)cfg[key]=[lo??null,hi??null];
    delete cfg[prefix+'_low'];delete cfg[prefix+'_high'];
  }
  return cfg;
}

function drawDetector(preview, rings, points, calibration) {
  const canvas = $('image-canvas');
  const seq=++imageDrawSequence;
  const uri = preview?.data_url;
  canvas.hidden = !(typeof uri === 'string' && /^data:image\/(png|jpeg);base64,/.test(uri));
  if (canvas.hidden) return;
  const img = new Image();
  img.onload = () => {
    if (seq !== imageDrawSequence) return;
    canvas.width=img.naturalWidth; canvas.height=img.naturalHeight;
    const ctx=canvas.getContext('2d');
    ctx.drawImage(img,0,0);
    const sx=canvas.width/preview.source_width, sy=canvas.height/preview.source_height;
    ctx.lineWidth=1.2;
    for (const ring of rings || []) {
      ctx.strokeStyle='#63e9ae';
      for (const segment of ring.segments || []) {
        ctx.beginPath();
        segment.forEach(([x,y],i) => i ? ctx.lineTo((x+.5)*sx,(y+.5)*sy) : ctx.moveTo((x+.5)*sx,(y+.5)*sy));
        ctx.stroke();
      }
    }
    const markers = [
      [calibration?.train_points,'#62c6ff',2],
      [calibration?.holdout_points,'#ffc857',3],
      [calibration?.sector_points,'#d99bff',2.5],
      [points,'#ff845c',3]
    ];
    for (const [source,color,radius] of markers) {
      ctx.fillStyle=color;
      for (const point of source || []) {
        ctx.beginPath();
        ctx.arc((point.x+.5)*sx,(point.y+.5)*sy,radius,0,Math.PI*2);
        ctx.fill();
      }
    }
  };
  img.src=uri;
}

function imageAction(caption, handler) {
  const b=node('button','secondary',caption); b.type='button';
  b.addEventListener('click',handler); return b;
}

const imageCurveLabels = {sample:'样品',background:'本底',corrected:'扣本底'};
const imagePreviewCanvas = $('image-canvas');
const imagePreviewScroller = node('div','image-preview-scroll');
imagePreviewCanvas.before(imagePreviewScroller);
imagePreviewScroller.append(imagePreviewCanvas);
const imageZoom = imageAction('放大探测器细节',()=>{
  const zoom = imagePreviewScroller.classList.toggle('is-zoomed');
  imageZoom.textContent = zoom ? '适应宽度' : '放大探测器细节';
  imageZoom.setAttribute('aria-pressed',String(zoom));
});
imageZoom.setAttribute('aria-pressed','false');

function imageAxis(unit) {
  return unit === 'two_theta_deg'
    ? {label:'2θ（°）', header:'two_theta_deg', suffix:'2theta'}
    : {label:'Q（1/Å）', header:'Q_A^-1', suffix:'Q'};
}

function imageNumber(value, digits = 5) {
  return Number.isFinite(value) ? Number(value.toPrecision(digits)).toString() : '—';
}

function imageSeriesChart(rows, unit, role) {
  const canvas = node('canvas','integration-chart');
  const axis = imageAxis(unit);
  const title = role+' I · '+axis.label;
  canvas.width=840;
  canvas.height=280;
  canvas.setAttribute('role','img');
  canvas.setAttribute('aria-label',title+'。完整数值可下载。');
  if (rows.length < 2) return canvas;
  const ctx=canvas.getContext('2d');
  const x0=rows[0][0], x1=rows.at(-1)[0];
  let low=Infinity,high=-Infinity,step=Infinity;
  for (let i=0;i<rows.length;i++) {
    low=Math.min(low,rows[i][1]);
    high=Math.max(high,rows[i][1]);
    if (i && rows[i][0]>rows[i-1][0]) step=Math.min(step,rows[i][0]-rows[i-1][0]);
  }
  if (high===low) { low-=0.5; high+=0.5; }
  const left=96,right=811,top=37,bottom=224;
  ctx.fillStyle='#fff';
  ctx.fillRect(0,0,840,280);
  ctx.font='16px sans-serif';
  ctx.fillStyle='#245144';
  ctx.fillText(title,96,23);
  for (let i=0;i<=4;i++) {
    const t=i/4, x=left+(right-left)*t, y=bottom-(bottom-top)*t;
    ctx.strokeStyle='#d5e4dc';
    ctx.beginPath();ctx.moveTo(left,y);ctx.lineTo(right,y);ctx.stroke();
    ctx.fillStyle='#38534a';
    ctx.textAlign='right';
    ctx.fillText(imageNumber(low+(high-low)*t,4),left-8,y+5);
    ctx.textAlign='center';
    ctx.fillText(imageNumber(x0+(x1-x0)*t,4),x,247);
  }
  ctx.textAlign='center';
  ctx.fillText(axis.label,(left+right)/2,270);
  ctx.save();
  ctx.translate(19,(top+bottom)/2);
  ctx.rotate(-Math.PI/2);
  ctx.fillText('相对强度 I',0,0);
  ctx.restore();
  ctx.strokeStyle='#136b58';
  ctx.lineWidth=1.6;
  ctx.beginPath();
  for (let i=0;i<rows.length;i++) {
    const [x,y]=rows[i];
    const px=left+(x-x0)/(x1-x0||1)*(right-left);
    const py=bottom-(y-low)/(high-low)*(bottom-top);
    if (!i || x-rows[i-1][0]>1.5*step) ctx.moveTo(px,py);
    else ctx.lineTo(px,py);
  }
  ctx.stroke();
  return canvas;
}

function downloadImagePlot(canvas,name) {
  canvas.toBlob(blob=>{
    if (!blob) {imageStatus('无法导出积分图像。');return;}
    const link=node('a');
    const url=URL.createObjectURL(blob);
    link.href=url;link.download=name;
    document.body.append(link);link.click();link.remove();
    setTimeout(()=>URL.revokeObjectURL(url),1000);
  },'image/png');
}

function renderImageCalibration(output, calibration, geometry) {
  const passed = calibration.status === 'passed';
  const heading = node('div','image-result-heading');
  heading.append(node('h3','','标定与留出检查'),node('span',passed?'image-outcome passes':'image-outcome review',
    passed?'留出检查通过':'需复核 · 本次几何未采用'));
  output.append(heading);
  const metrics = node('dl','summary-grid');
  renderMetrics(metrics,{
    '标样':calibration.calibrant,
    '拟合点 RMS（1/Å）':imageNumber(calibration.rms_q),
    '留出点 RMS（1/Å）':imageNumber(calibration.holdout_rms_q),
    '独立扇区 RMS（1/Å）':calibration.sector_validation ? imageNumber(calibration.sector_validation.rms_q) : '未测',
    '留出 RMS 上限（1/Å）':imageNumber(calibration.max_holdout_rms_q),
    '训练点／留出点':calibration.train_count+'／'+calibration.holdout_count,
    '整环留出':calibration.holdout_rings?.length ? calibration.holdout_rings.join('、') : '按点留出',
    '标定距离（mm）':imageNumber(geometry?.distance_m*1000),
    '波长（Å）':imageNumber(geometry?.wavelength_angstrom)
  });
  output.append(metrics);
  const sectors=calibration.sector_validation;
  if (sectors) {
    const checks=node('section','image-checks');
    checks.append(node('strong','','留出误差与上限的比值'));
    const rows = Object.entries(calibration.holdout_ring_rms_q || {}).map(([id,rms])=>['整环 '+id,rms]);
    for (const region of sectors.sectors) {
      rows.push([region.azimuth_deg.map(v=>Number(v.toFixed(3))+'°').join(' – ')+' · '+region.count+' 点',region.rms_q]);
    }
    for (const [label,rms] of rows) {
      const line=node('div','image-check-line');
      const bar=node('progress','');
      bar.max=calibration.max_holdout_rms_q;
      bar.value=rms;
      bar.setAttribute('aria-label',label+' RMS');
      line.classList.toggle('exceeds',rms>bar.max);
      line.append(node('span','',label),bar,node('span','',imageNumber(rms,6)+' 1/Å'));
      checks.append(line);
    }
    checks.append(node('small','', (sectors.basis==='panel_xy_deg'?'方位角从探测器列正向朝行正向计算':'方位角由初始几何计算并展开')+
      '。扇区另留 '+sectors.count+' 点，与整环和拟合点互不重合。'));
    output.append(checks);
  }
  output.append(node('p','section-help',passed
    ? '已采用这套几何。请核对叠环、留出误差以及标样与样品的采集条件，再积分。'
    : '检查束心初值、环序号和留出误差，可补选环点后重新标定。'));
}

function renderIntegratedCurve(output, receipt) {
  const result = receipt.result;
  const available = Object.keys(imageCurveLabels).filter(key=>result.curves[key]?.length);
  if (!available.length) return;
  if (!available.includes(selectedImageCurve)) selectedImageCurve = available[0];
  const current = selectedImageCurve;
  const role = imageCurveLabels[current];
  const rows = result.curves[current];
  const unit = result.settings?.unit || receipt.config.unit;
  const axis = imageAxis(unit);
  const section = node('section','image-integral');
  section.append(node('h3','','一维积分曲线'));
  const choices = node('div','button-row image-curve-choices');
  choices.setAttribute('aria-label','一维曲线');
  for (const key of available) {
    const button = imageAction(imageCurveLabels[key],()=>{
      selectedImageCurve=key;
      drawImageResult();
      $('image-curve-'+key)?.focus();
    });
    button.id='image-curve-'+key;
    button.setAttribute('aria-pressed',String(key===current));
    choices.append(button);
  }
  if (available.length > 1) section.append(choices);
  const chart = imageSeriesChart(rows,unit,role);
  section.append(chart);
  const metrics = node('dl','summary-grid');
  renderMetrics(metrics,{
    ['实际覆盖 · '+axis.label]:imageNumber(rows[0][0])+'–'+imageNumber(rows.at(-1)[0]),
    '有效积分点':result.summary?.valid_bins ?? rows.length,
    '无覆盖或无效点':result.summary?.excluded_bins ?? '—',
    '设置积分点数':result.settings?.npt ?? '—',
    '内部缺失点':result.summary?.internal_gap_bins ?? '未测'
  });
  section.append(metrics);
  const scatter=result.summary?.sample_sector_scatter;
  if (scatter) {
    const note=Number.isFinite(scatter.median_cv) ?
      '样品扣本底前，'+scatter.bins_compared+' 个积分点可比较至少两个扇区。扇区强度变异系数中位数 '+
      imageNumber(scatter.median_cv*100,3)+'%，95 分位 '+imageNumber(scatter.p95_cv*100,3)+'%。该差异未计入泊松误差。' :
      '可用扇区不足或方法不支持，未估算扇区强度差异。';
    section.append(node('p','section-help',note));
  }
  const stem = downloadStem(result.input_files?.image?.name)+'-'+current+'-'+axis.suffix;
  const actions = node('div','button-row image-curve-exports');
  actions.setAttribute('aria-label',role+'曲线导出');
  actions.append(
    imageAction('下载'+role+' I',()=>downloadText(stem+'.xy',
      '# '+axis.header+' I sigma_I\n'+rows.map(row=>row.join(' ')).join('\n')+'\n','text/plain')),
    imageAction('下载 CSV',()=>downloadText(stem+'.csv',
      axis.header+',I,sigma_I\n'+rows.map(row=>row.join(',')).join('\n')+'\n','text/csv')),
    imageAction('下载 PNG',()=>downloadImagePlot(chart,stem+'.png'))
  );
  const gaps=result.summary?.internal_gaps || [];
  if (gaps.length) {
    section.append(node('p','notice','缺口 · '+axis.label+'　'+gaps.slice(0,4).map(g=>
      imageNumber(g.first_missing,4)+'–'+imageNumber(g.last_missing,4)+'（'+g.bins+' 点）').join('、')+
      (gaps.length>4?' 等 '+gaps.length+' 段':'')+'。暂停归约，请选择连续测量区间重新积分。'));
  }
  if (available.includes('background') && !imageState().resultStale && !imageHasGaps(result)) {
    actions.append(imageAction(receipt.automaticProfile ? '用此结果计算 G(r)' : '将样品与本底送入归约',
      ()=>toReduction(receipt)));
  }
  section.append(actions);
  output.append(section);
}

function renderImageRecord(output,receipt) {
  const {operation,config,result}=receipt;
  const details=node('details','candidate-evidence');
  const hasSources = Object.entries(result.input_files || {});
  details.append(node('summary','','本次输入、参数与校正记录'));
  if (hasSources.length) {
    const sources = node('dl','image-record-files');
    for (const [key,file] of hasSources) {
      const label = Object.values(imageRoles).find(role=>role.key===key)?.label || key;
      sources.append(node('dt','',label),node('dd','',imageFileLabel(file)));
      if (file.sha256) sources.append(node('dt','','SHA-256'),node('dd','image-hash',file.sha256));
    }
    details.append(sources);
  }
  details.append(node('pre','',JSON.stringify({
    operation,inputs:result.input_files,settings:result.settings,summary:result.summary,
    geometry:result.geometry,calibration:result.calibration,calibration_inputs:receipt.calibrationInputs,
    automatic_profile:receipt.automaticProfile,config
  },null,2)));
  output.append(details);
}

function drawImageResult() {
  const state=imageState();
  const receipt=(imageCalibrationView ? state.calibrationReceipt : state.receipt) || null;
  const result=receipt?.result || {};
  const output=$('image-output'),actions=$('image-actions');
  output.replaceChildren();actions.replaceChildren();
  updateImageStages();
  const figure = $('image-preview-figure');
  const caption = $('image-preview-caption');
  figure.hidden = !result.preview;
  caption.replaceChildren();
  drawDetector(result.preview,result.rings,imageCalibrationView ? [] : state.points,result.calibration);
  if (result.preview) {
    const facts = [
      result.input_files?.image?.name,
      result.preview.source_width+' × '+result.preview.source_height+' px',
      Number.isInteger(result.summary?.frame_index) ? '帧 '+result.summary.frame_index : '',
      Number.isInteger(result.summary?.masked_pixels) ? '排除 '+result.summary.masked_pixels+' px' : ''
    ];
    caption.append(node('span','',facts.filter(Boolean).join(' · ')),imageZoom);
    if (result.calibration) caption.append(node('span','image-overlay-legend','绿色理论环 · 蓝色拟合点 · 黄色留出点 · 紫色留出扇区 · 橙色手选点'));
    if (state.previewStale && !imageCalibrationView) caption.append(node('span','image-overlay-legend','这是上次预览。重新预览后可在当前帧取点。'));
  }
  const latestIsApprovedCalibration = state.receipt?.operation === 'calibrate' &&
    state.receipt.result.calibration?.status === 'passed';
  if (imageCalibrationView || (state.calibrationReceipt && !latestIsApprovedCalibration)) {
    const reviewButton = imageAction(imageCalibrationView ? '返回最近一次运行' : '查看通过的标定与叠环',()=>{
      imageCalibrationView=!imageCalibrationView;
      drawImageResult();
      $('image-review-toggle')?.focus();
    });
    reviewButton.id='image-review-toggle';
    actions.append(reviewButton);
  }
  const geometry = result.calibration?.status === 'review_required' ? null : result.geometry;
  if (geometry) actions.append(imageAction('下载几何 JSON',()=>downloadText('geometry.json',JSON.stringify(geometry,null,2),'application/json')));
  if (geometry && result.poni_text) actions.append(imageAction('下载 PONI',()=>downloadText('geometry.poni',result.poni_text,'text/plain')));
  if (!geometry && state.geometry) {
    if (typeof state.geometry !== 'string') actions.append(imageAction('下载已应用几何 JSON',()=>
      downloadText('geometry.json',JSON.stringify(state.geometry,null,2),'application/json')));
    if (state.poniText) actions.append(imageAction('下载已应用 PONI',()=>downloadText('geometry.poni',state.poniText,'text/plain')));
  }
  if (!receipt) return;
  if (state.resultStale && !imageCalibrationView) output.append(node('p','notice','当前显示上次运行的输出，导出也使用该次运行的数据。'));
  if (result.calibration) renderImageCalibration(output,result.calibration,result.geometry);
  if (result.curves?.sample) renderIntegratedCurve(output,receipt);
  if (result.warnings?.length) {
    const warnings=node('ul','warning-list');
    renderWarnings(warnings,result.warnings);output.append(warnings);
  }
  renderImageRecord(output,receipt);
}

function imageHasGaps(result) {
  if (result.summary?.reduction_ready === false || result.summary?.internal_gap_bins > 0) return true;
  const rows=result.curves?.sample || [];
  let step=Infinity,max=0;
  for (let i=1;i<rows.length;i++) {
    const dx=rows[i][0]-rows[i-1][0];
    step=Math.min(step,dx);
    max=Math.max(max,dx);
  }
  return step<=0 || max>1.5*step;
}

function integratedReductionWorkspace(receipt) {
  if (imageHasGaps(receipt.result)) throw new Error('实测范围内部缺点，不能跨缺口归约。');
  const ws=newWorkspace('reduce');
  const cfg=receipt.config, res=receipt.result;
  for(const key of ['sample','background']) {
    ws.files[key+'_text']={name:key+'-integrated.xy',text:res.curves[key].map(row=>row.join(' ')).join('\n')+'\n'};
  }
  const isQ=cfg.unit!=='two_theta_deg';
  const w=cfg.geometry?.wavelength_angstrom ?? res.geometry?.wavelength_angstrom ?? cfg.wavelength_angstrom;
  Object.assign(ws.config,{axis:isQ?'q':'two_theta',axis_unit:isQ?'1/angstrom':'degrees',
    wavelength:w ?? '',background_scale:cfg.background_scale ?? 1});
  const previousCalibration = imageState().calibrationReceipt?.result;
  const legacyInputs = cfg.geometry && JSON.stringify(cfg.geometry) === JSON.stringify(previousCalibration?.geometry)
    ? previousCalibration?.input_files : undefined;
  ws.upstream={input_files:res.input_files,geometry:res.geometry,settings:res.settings,
    background_geometry_basis:cfg.background_geometry_basis,
    calibration_inputs:receipt.calibrationInputs ?? legacyInputs,
    warnings:res.warnings};
  ws.example={title:'由本项目二维积分生成',provenance:'样品与本底分开传递。请核对组成、密度、Q 窗与倍率。'};
  const coverage = res.summary?.actual_axis_range;
  const profile = apsImageProfiles.find(candidate => candidate.id === receipt.automaticProfile?.id &&
    res.settings?.image_sha256 === candidate.hashes[1] && res.settings?.background_sha256 === candidate.hashes[2]);
  const verified = profile && isQ && coverage?.[0] <= 1 && coverage?.[1] >= 24;
  if (verified) {
    Object.assign(ws.config,{composition:'Ni',density:8.9003,qmin:1,qmax:24,rmax:20,rstep:0.01,window:'none'});
    ws.reductionSetup={source:'APS 11-ID-B · 同组镍归约配方',profile:profile.id,coverage};
  }
  if(cfg.background_geometry_basis==='exploratory')ws.example.provenance+=' 本底几何未经独立核实，本次为探索性对照。';
  return ws;
}

function toReduction(receipt) {
  if (prepareQuickDetectorReduction(receipt)) return;
  const ws=integratedReductionWorkspace(receipt);
  workspaces.reduce=ws; mode='reduce'; renderMode(); setStatus('积分曲线已载入。');
  if (ws.reductionSetup?.profile) ui['run-form'].requestSubmit(ui['run-button']);
}

function digestImage(file) {
  if (!imageDigestCache.has(file)) {
    imageDigestCache.set(file,file.arrayBuffer().then(bytes => crypto.subtle.digest('SHA-256',bytes))
      .then(hash => Array.from(new Uint8Array(hash),byte=>byte.toString(16).padStart(2,'0')).join('')));
  }
  return imageDigestCache.get(file);
}

function scheduleImageAnalysis() {
  clearTimeout(autoImageTimer);
  const revision = ++autoImageRevision;
  const files = [$('i-calibrant-image').files[0],$('i-image').files[0],$('i-background').files[0]];
  if (!files.every(Boolean)) {
    $('i-auto-setup').textContent = '等待同次采集的标样、样品和本底。';
    return;
  }
  autoImageTimer = setTimeout(() => runMatchedImages(files,revision),250);
}

async function runMatchedImages(files,revision,onStep) {
  if (revision !== autoImageRevision || mode !== 'imaging' || busy) return;
  const state = imageState();
  const summary = $('i-auto-setup');
  if (!$('i-auto-run').checked || state.manualImageSettings || $('i-geometry').files.length) {
    summary.textContent = '按高级参数中的设置手动运行。';
    return;
  }
  if (files.some(file => file.size > 128*1024*1024)) {
    summary.textContent = '文件超出自动匹配范围，请核对后手动处理。';
    return;
  }
  summary.textContent = '正在核对三份原图的采集条件…';
  const mask = $('i-mask').files[0];
  let hashes, maskHash;
  try {
    [hashes,maskHash] = await Promise.all([Promise.all(files.map(digestImage)),mask ? digestImage(mask) : null]);
  } catch {
    if (revision === autoImageRevision) summary.textContent = '原图读取失败，请重新选择文件。';
    return;
  }
  if (revision !== autoImageRevision || mode !== 'imaging' || busy || imageState() !== state) return;
  const profile = apsImageProfiles.find(candidate => candidate.hashes.every((hash,i)=>hashes[i]===hash));
  if (!profile) {
    const groups = new Set(hashes.map((hash,i)=>apsImageProfiles.find(candidate=>candidate.hashes[i]===hash)?.id).filter(Boolean));
    summary.textContent = groups.size > 1
      ? '原图来自不同的采集距离，无法共用几何。请换用同组文件。'
      : '未匹配到同组采集记录。请在高级参数确认标样、波长和几何，再手动运行。';
    return;
  }
  if (maskHash && maskHash !== apsReferenceMask) {
    summary.textContent = '所选掩膜与参考掩膜不同，请核对后手动运行。';
    return;
  }
  state.fields = {
    calibrant:'CeO2', detector:'generic', wavelength_angstrom:0.2115,
    prior_wavelength_angstrom:0.2115,
    prior_distance_mm:profile.nominalDistance+10.5, distance_tolerance_mm:2,
    pixel1_mm:0.2, pixel2_mm:0.2, distance_mm:profile.nominalDistance+11,
    center_x_px:1011, center_y_px:1012, max_holdout_rms_q:0.025,
    orientation:3, npt:2000, unit:'q_inv_a', pixel_split:'bbox', solid_angle:true,
    radial_low:0.5, radial_high:26, polarization_factor:0.99, background_scale:1,
    normalization_factor:1, background_normalization_factor:profile.backgroundNorm
  };
  state.points = [];
  $('i-same').value = 'experiment_record';
  summary.replaceChildren(
    node('p','gr-import-title','APS 11-ID-B · '+profile.nominalDistance+' mm 采集组'),
    node('p','gr-import-facts','CeO₂ 标样 · λ 0.21150 Å · 像素 0.2 mm'),
    node('p','gr-import-facts',mask ? '使用已核对的上传掩膜' : '积分自动使用该组参考掩膜')
  );
  showImaging();
  onStep?.('calibrate', 'active');
  const calibration = await runImage('calibrate',profile);
  if (revision !== autoImageRevision || imageState() !== state || mode !== 'imaging') return;
  if (calibration?.calibration?.status !== 'passed' ||
      calibration.settings?.image_sha256 !== profile.hashes[0] ||
      calibration.calibration?.holdout_rings?.length !== 3 ||
      state.geometry !== calibration.geometry) {
    summary.append(node('p','gr-import-warning','本次未通过三整环留出检查，自动积分暂停。'));
    return;
  }
  summary.append(node('p','gr-import-qmax','三整环留出 RMS ' +
    imageNumber(calibration.calibration.holdout_rms_q,6)+' Å⁻¹'));
  onStep?.('calibrate', 'done');
  onStep?.('integrate', 'active');
  const integrated = await runImage('integrate',profile);
  if (integrated && imageHasGaps(integrated)) {
    imageStatus('积分范围内部缺点，自动归约已暂停。');
    return;
  }
  if (integrated) {
    imageStatus('自动标定通过，已完成样品和本底积分。');
    onStep?.('integrate', 'done');
    return state.receipt;
  }
}

async function runImage(operation, profile = null) {
  if(busy)return;
  const state=imageState(), file=imageFileFor(operation);
  const blocker=imageRunBlocker(operation);
  if (blocker) {imageStatus(blocker);return;}
  const cfg=imageConfig(), form=new FormData();
  if (profile && operation === 'calibrate') cfg.ring_strategy = 'aps_11idb_radial';
  if (profile && operation === 'integrate' && !$('i-mask').files[0]) cfg.mask_recipe = profile.id;
  const geometrySource = operation === 'integrate' ? imageGeometrySource(state) : null;
  const calibrationInputs = geometrySource === 'calibration' ? state.calibrationReceipt?.result?.input_files : undefined;
  if(operation==='calibrate' && state.points?.length){
    cfg.ring_points=state.points;cfg.points_mode='supplement';
  }
  form.append('image',file);
  if($('i-mask').files[0] && !(profile && operation === 'calibrate'))form.append('mask',$('i-mask').files[0]);
  if(operation==='integrate'){
    if(typeof state.geometry==='string')cfg.poni_text=state.geometry;else cfg.geometry=state.geometry;
    if($('i-background').files[0]){
      form.append('background',$('i-background').files[0]);cfg.background_geometry_basis=$('i-same').value;
    }
  }
  form.append('config',JSON.stringify(cfg));
  const panel = $('imaging-workspace');
  setBusy(true); panel.querySelector('aside').inert=true;
  panel.querySelector('.imaging-results').setAttribute('aria-busy','true');
  imageStatus(({preview:'正在读取探测器帧…',calibrate:'正在拟合几何并检查留出点…',integrate:'正在执行方位积分…'})[operation]);
  try {
    const response=await fetch('/api/'+operation,{method:'POST',body:form});
    const result=await response.json();
    if(!response.ok)throw new Error(result.error?.message || '二维处理失败。');
    state.receipt={operation,config:cfg,result};
    if (profile) state.receipt.automaticProfile = { id:profile.id, nominalDistance:profile.nominalDistance };
    state.resultStale=false;
    state.previewStale=false;
    imageCalibrationView=false;
    if (geometrySource) Object.assign(state.receipt,{geometrySource,calibrationInputs});
    if (operation==='integrate') selectedImageCurve='sample';
    if(operation==='calibrate' && result.calibration?.status==='passed'){
      state.geometryStale=false;
      state.geometry=result.geometry;state.geometryName='由 '+file.name+' 标定';
      state.poniText=result.poni_text || result.geometry?.poni_text;
      state.geometrySource='calibration';
      state.calibrationReceipt=state.receipt;
    }
    if(operation==='calibrate' && result.calibration?.status!=='passed') state.geometryStale=true;
    drawImageResult();
    if(operation==='calibrate' && result.calibration?.status!=='passed'){
      imageStatus((result.warnings?.[0]||'标定条件待复核。')+'请重新标定或载入经核对的独立几何。');
    }else imageStatus(({preview:'已生成帧预览。可在图上设置束心或补选环点。',calibrate:'标定通过。请检查叠环和留出误差。',integrate:'积分完成。可查看曲线覆盖和导出数据。'})[operation]);
    return result;
  }catch(error){
    if(operation==='calibrate')state.geometryStale=true;
    state.resultStale=true;
    drawImageResult();
    imageStatus('本次计算未完成。'+error.message);
  }
  finally{
    setBusy(false);
    panel.querySelector('aside').inert=false;
    panel.querySelector('.imaging-results').setAttribute('aria-busy','false');
  }
}

for(const op of ['preview','calibrate','integrate'])$('i-'+op).addEventListener('click',()=>{
  autoImageRevision += 1;
  clearTimeout(autoImageTimer);
  runImage(op);
});
$('image-canvas').addEventListener('click',event=>{
  const state=imageState(), p=state.receipt?.result?.preview;
  if(!p || !imageFileFor('preview') || busy || state.previewStale || imageCalibrationView)return;
  const bounds=event.target.getBoundingClientRect();
  const ring=Number($('i-ring').value);
  if(!Number.isInteger(ring)||ring<0)return;
  const x=Math.min(p.source_width-1,Math.floor((event.clientX-bounds.left)*p.source_width/bounds.width));
  const y=Math.min(p.source_height-1,Math.floor((event.clientY-bounds.top)*p.source_height/bounds.height));
  if($('i-pick').value==='center'){
    state.fields.center_x_px=x;state.fields.center_y_px=y;
    state.manualImageSettings = true;
    state.resultStale = true;
    showImaging();imageStatus('束心初估已设为列 '+x+'、行 '+y+'。');return;
  }
  state.points.push({x,y,ring});
  if (state.receipt?.operation === 'calibrate') state.resultStale=true;
  drawImageResult();imageStatus('已选 '+state.points.length+' 个环点。');
});
$('i-undo').addEventListener('click',()=>{
  imageState().points.pop();
  drawImageResult();
  imageStatus('剩余 '+imageState().points.length+' 个手选环点。');
});
$('i-image').addEventListener('change',()=>{
  imageWorkspace().example = null;
  ingestDetectorImage();
  imageStatus(imageState().geometry
    ? '已选择新图像，原有几何仍保留。积分前请核对探测器、波长及采集几何。'
    : '已选择探测器文件。可预览当前帧。');
  scheduleImageAnalysis();
});
$('i-calibrant-image').addEventListener('change',()=>{
  imageWorkspace().example = null;
  if (imageGeometrySource(imageState())==='calibration') imageState().geometryStale=true;
  $('i-same').value = '';
  markImageInputsChanged(true);
  scheduleImageAnalysis();
});
$('i-background').addEventListener('change',()=>{
  $('i-same').value='';
  markImageInputsChanged();
  imageStatus($('i-background').files.length ? '本底已选择，积分前请选择几何匹配依据。' : '已移除本底图像。');
  scheduleImageAnalysis();
});
$('i-mask').addEventListener('change',()=>{
  markImageInputsChanged(true);
  imageStatus($('i-mask').files.length ? '掩膜已选择，可重新预览排除像素。' : '已移除掩膜。');
  scheduleImageAnalysis();
});
$('i-auto-run').addEventListener('change',()=>{
  imageState().autoRunOnUpload = $('i-auto-run').checked;
  scheduleImageAnalysis();
});
$('i-same').addEventListener('change',()=>{
  autoImageRevision += 1;
  imageState().manualImageSettings = true;
  markImageInputsChanged();
});
$('i-geometry').addEventListener('change',async event=>{
  autoImageRevision += 1;
  clearTimeout(autoImageTimer);
  const input=event.target, file=input.files[0];
  if(!file)return;
  const workspace=imageWorkspace();
  try{
    const text=await file.text();
    if (imageWorkspace()!==workspace || input.files[0]!==file) return;
    const jsonFile=file.name.toLowerCase().endsWith('.json');
    const value=jsonFile?JSON.parse(text):text;
    const looksValid=jsonFile ? isRecord(value)
      : /^(?:distance|poni1|poni2|wavelength)\s*:/im.test(text);
    if (!looksValid) throw new Error('invalid geometry file');
    const state=imageState();
    state.geometry=value;
    state.geometryStale=false;
    state.geometryName=file.name;
    state.geometrySource='file';
    state.poniText=jsonFile?null:text;
    $('i-same').value='';
    markImageInputsChanged();
    imageStatus('已载入几何文件。积分时将核对图像尺寸、探测器和几何参数。');
  }catch{
    if (imageWorkspace()!==workspace || input.files[0]!==file) return;
    input.value='';
    drawImageResult();
    imageStatus('无法读取几何文件。请核对 PONI 或几何 JSON 的格式。');
  }
});
