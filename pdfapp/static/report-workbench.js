'use strict';

const PdfWorkbenchReport = (() => {
  const stepLabels = {
    calibrate: '几何标定', integrate: '二维积分', reduce: '一维归约',
    mixture: '单相与双相比较', fit: '已知结构拟合', search: '理论谱检索与精修'
  };
  const fileLabels = {
    sample_text: '样品强度文件', background_text: '本底强度文件',
    gr_text: '实验曲线文件', pdf_text: '实验 G(r) 文件', structure_text: '结构文件'
  };
  const realSpace = 'r（Å）';
  const reciprocalSpace = 'Q（1/Å）';
  const gr = 'G(r)（1/Å²）';
  const dofr = 'GudrunX d(r)（原输入幅度）';
  const fitLabels = {
    scale: '比例因子', lattice: '晶格参数', qdamp: 'Qdamp', delta2: 'δ₂', adp: '原子位移参数', sratio: '短程峰宽比例', coordinates:'受约束坐标',joint_sites:'坐标、尺度与位移张量联合精修'
  };
  const windows = {none: '无额外加窗', lorch: 'Lorch', 'soper-lorch': 'Soper–Lorch'};
  const geometryBasis = {experiment_record: '按实验记录确认', exploratory: '探索性对照', unrecorded: '缺少独立记录'};
  const candidateClasses = {
    pair_supported: '支持当前候选库内的双相模型。物相归属仍需独立衍射证据。',
    single_reference: '保留单相参照。第二相证据不足。',
    single_only: '当前库内仅有可比的单相参照。',
    historical_single: '历史记录缺少当前的单相充分性检查，报告保留实测曲线。',
    insufficient: '当前结构证据不足，报告保留实测曲线。'
  };

  const n = (value, digits = 6) => Number.isFinite(value) ? Number(value.toPrecision(digits)).toString() : '';
  const measure = (value, unit) => Number.isFinite(value) ? `${n(value)} ${unit}` : '';
  const percent = value => Number.isFinite(value) ? `${n(value * 100, 4)}%` : '';
  const range = (low, high, unit) => [low, high].every(Number.isFinite) ? `${n(low)}–${n(high)} ${unit}` : '';
  const showRange = (limits, unit) => range(limits?.[0], limits?.[1], unit);
  const yesNo = value => typeof value === 'boolean' ? (value ? '是' : '否') : '';
  const list = values => Array.isArray(values) ? values.join('、') : '';
  const entries = rows => rows.filter(([, value]) => value !== '' && value != null);
  const sentences = (...lines) => [...new Set(lines.flat().filter(line => typeof line === 'string' && line.trim()))];
  const hash = (label, value) => [label, typeof value === 'string' && /^[0-9a-f]{64}$/i.test(value) ? value : ''];

  function reportDate(value) {
    if (typeof value !== 'string' || !value) return '';
    const date = new Date(value);
    return Number.isFinite(date.getTime()) ? `${new Intl.DateTimeFormat('zh-CN', {
      timeZone: 'Asia/Shanghai', dateStyle: 'medium', timeStyle: 'medium', hourCycle: 'h23'
    }).format(date)}（北京时间）` : '';
  }

  function inputFiles(run) {
    const hashes = run.result.input_hashes || run.result.lineage?.input_hashes || {};
    return Object.entries(fileLabels).flatMap(([key, label]) => [[label, run.names?.[key]], hash(`${label} SHA-256`, hashes[key])]);
  }

  function imageFiles(files, mainRole) {
    const labels = {image: mainRole, calibrant: '标样帧', background: '本底帧', mask: '掩膜文件'};
    return Object.entries(labels).flatMap(([key, label]) => [
      [label, files?.[key]?.name], hash(`${label} SHA-256`, files?.[key]?.sha256)
    ]);
  }

  function line(title, x, y, series, caption, zeroLine = false) {
    const usable = series.filter(({points}) => points.some(([, value]) => Number.isFinite(value)));
    return usable.length ? PdfReport.line({title, x, y, series: usable, caption, zeroLine}) : null;
  }

  function series(label, rows, column, gaps = false, color) {
    const points = (rows || []).filter(row => Array.isArray(row) && Number.isFinite(row[0]))
      .map(row => [row[0], Number.isFinite(row[column]) ? row[column] : null]);
    if (!gaps) return {label, points, color};
    const steps = points.slice(1).map(([x], i) => x - points[i][0]).filter(step => step > 0).sort((a, b) => a - b);
    const threshold = 1.5 * steps[Math.floor(steps.length / 2)];
    return {label, color, points: points.flatMap((point, i) => {
      const previous = points[i - 1];
      return previous && point[0] - previous[0] > threshold ? [[previous[0], null], point] : [point];
    })};
  }

  function observedFigure(run, unit) {
    const text = run.result?.normalized_gr_text || run.request?.gr_text || run.request?.pdf_text;
    const rows = typeof text === 'string' ? observationRows(text) : run.result.observed_preview;
    return line('实测 PDF', realSpace, unit, [series('实测', rows, 1)], '展示实验输入的实空间曲线。', true);
  }

  function reduction(run) {
    const {result} = run;
    const {settings = run.request?.config || {}, summary = {}, curves = {}} = result;
    const axis = settings.axis === 'two_theta' ? '2θ（°）' : settings.axis === 'q' ? reciprocalSpace : settings.axis_unit;
    const usedQ = range(summary.qmin ?? settings.qmin, summary.qmax ?? settings.qmax, '1/Å');
    const highQ = n(summary.high_q_mean_s);
    const scale = settings.background_scale;
    const setup = run.reductionSetup || {};
    const cal = result.calibration || {},pick=result.selection;
    const instrument = setup.metadata?.instrument;
    const change = (key, unit) => cal.applied ?
      measure(cal.before?.[key],unit)+' → '+measure(cal.after?.[key],unit) : '';
    return {
      title: '一维散射归约',
      findings: sentences(usedQ && `在 Q = ${usedQ} 内进行有限 Q 正弦变换，得到 G(r)${Number.isFinite(summary.r_points) ? ` 共 ${summary.r_points} 点` : ''}。`,
        highQ && `高 Q 端 S(Q) 均值为 ${highQ}，可结合 S(Q) 曲线检查归一化。`,
        cal.applied ? '自动校正采用高 Q 归一化和低 r 平坦本底估计。0.82–1.16 Å 检查区间的均方根偏差为 '+change('check_rmse','1/Å²')+'。' : cal.reason),
      evidence: sentences(pick?.drift?.reason,pick?.amplitude, pick?.scale_source, scale === 0 && '背景倍率为 0，本底未参与强度扣除。', result.warnings || []),
      parameters: entries([
        ['空白倍率约束上限',n(pick?.background_bound?.ceiling)],['初始负强度比例',percent(pick?.background_bound?.negative_before)],
        ['固定归一化的倍率扰动',percent(pick?.sensitivity?.perturbation)],['扰动检查峰位',measure(pick?.sensitivity?.peak,'Å')],
        ['峰位最大移动',measure(pick?.sensitivity?.peak_shift,'Å')],['局部峰高最大变化',percent(pick?.sensitivity?.height_change)],
        ['尾段复查前上限',measure(pick?.response_retry?.initial,'1/Å')],['相邻复算上限',measure(pick?.response_retry?.alternative,'1/Å')],
        ['相邻复算相对差',pick?.response_retry?.applied?n(pick.response_retry.relative_change):''],
        ['慢变项估计区',pick?.drift?.applied?'0.03–0.78 Å':''],['留出复查区',pick?.drift?.applied?'0.84–1.20 Å':''],
        ['留出 RMS 校正前',measure(pick?.drift?.hold_before,'1/Å²')],['留出 RMS 校正后',pick?.drift?.applied?measure(pick.drift.hold_after,'1/Å²'):''],
        ['Legendre 多项式阶数',pick?.drift?.applied?n(pick.drift.order):''],['慢变项系数',list(pick?.drift?.coefficients)],
        ['共同实测上限',measure(pick?.common_max,'1/Å')],['归一化上限',measure(pick?.qmaxinst,'1/Å')],
        ['截断来源',pick?.cutoff_source],['稳定截断点（1/Å）',pick?.stable_qmax?.map(v=>n(v)).join(' / ')],
        ['空白倍率依据',pick?.scale_source],['幅值状态',pick?.amplitude],['Ruland 宽度',measure(settings.ruland,'Å')],
        ['高 Q 定标起点',measure(settings.scale_from,'1/Å')],['高 Q 斜率',measure(pick?.diagnostics?.slope,'Å')],
        ['高 Q 二阶差分噪声',measure(pick?.diagnostics?.noise,'1/Å')],['低 r 复查 RMS（0.66–1.20 Å）',measure(pick?.diagnostics?.check,'1/Å²')],
        ['切换窗函数相对差',percent(pick?.other_window_relative_change)],
        ['输入横轴', axis], ['波长', measure(settings.wavelength, 'Å')], ['样品组成', settings.composition],
        ['质量密度', measure(settings.density, 'g/cm³')], ['归约条件来源', setup.source],
        ['样品 Q 覆盖', range(summary.sample_q_min, summary.sample_q_max, '1/Å')],
        ['本底 Q 覆盖', range(summary.background_q_min, summary.background_q_max, '1/Å')],
        ['变换 Q 区间', usedQ], ['变换用 Q 点', n(summary.q_points)], ['背景倍率', n(scale)],
        ['样品与本底网格一致', yesNo(summary.background_grid_aligned)],
        ['扣本底后负强度比例', percent(summary.negative_intensity_fraction)],
        ['r 上限', measure(summary.rmax ?? settings.rmax, 'Å')], ['r 步长', measure(settings.rstep, 'Å')],
        ['变换窗', windows[settings.window] ?? settings.window],
        ['归一化', settings.normalization === 'high_q_low_r' ? '高 Q 定标与低 r 校正' :
          settings.normalization === 'krogh_moe_norman' ? 'Krogh–Moe–Norman' : settings.normalization],
        ['仪器偏振记录（未校正）', n(instrument?.polarization)],
        ['仪器方位角（未校正）', measure(instrument?.azimuth, '°')],
        ['实际强度归一化系数', n(summary.normalization_scale,10)],
        ['自动归约决策', cal.reason],
        ['高 Q 定标区间', cal.applied ? range(cal.high_from,settings.qmaxinst ?? summary.qmax,'1/Å') : ''],
        ['额外平坦本底（原始强度单位）', n(cal.flat,10)],
        ['二次归一化除数', n(cal.s_divisor,10)],
        ['低 r 估计范围', cal.applied ? '0.02–0.80 Å' : ''],
        ['低 r 估计区均方根偏差', change('train_rmse','1/Å²')],
        ['检查区均方根偏差', change('check_rmse','1/Å²')],
        ['漂移项幂次（Q/Qmax）', list(cal.polynomial_powers)],
        ['从 S(Q) 扣除的各阶系数', list(cal.polynomial_coefficients)],
        ['仪器修正范围', cal.applied ? '未假定吸收、极化、探测器倾斜或能量分辨率。' : ''],
        ['原子数密度', measure(summary.atomic_density, '1/Å³')],
        ['高 Q 端起点', measure(summary.high_q_min, '1/Å')],
        ['高 Q 端 S(Q) − 1 的 RMS', n(summary.high_q_rms_s_minus_one)],
        ['计算引擎', result.engine], ...inputFiles(run)
      ]),
      figures: [
        line('对分布函数 G(r)', realSpace, gr, [series('G(r)', curves.pdf, 1)],
          '由本次扣本底强度归一化后进行有限 Q 变换得到。', true),
        curves.intensities && line('样品与空白',reciprocalSpace,'强度（原始单位）',[series('样品',curves.intensities,1),series('倍率 × 空白',curves.intensities,2),series('差值',curves.intensities,3)],'差值未扣除额外平坦项。'),
        line('约化结构函数 F(Q)', reciprocalSpace, 'F(Q)（1/Å）', [series('F(Q)', curves.reciprocal, 3)],
          'F(Q) = Q[S(Q) − 1]，此图用于检查变换区间内的振荡与高 Q 信号。', true),
        line('结构因子 S(Q)', reciprocalSpace, 'S(Q)（无量纲）', [series('S(Q)', curves.reciprocal, 2)],
          '高 Q 端归一化可与 S(Q) = 1 对照。')
      ].filter(Boolean)
    };
  }

  function ringRms(points) {
    const totals = new Map();
    for (const {ring, delta_q: delta} of points || []) {
      if (!Number.isFinite(ring) || !Number.isFinite(delta)) continue;
      const [sum, count] = totals.get(ring) || [0, 0];
      totals.set(ring, [sum + delta ** 2, count + 1]);
    }
    return new Map([...totals].map(([ring, [sum, count]]) => [ring, Math.sqrt(sum / count)]));
  }

  function geometryParams(g) {
    return [
      ['探测器', g.detector], ['样品到探测器距离', measure(g.distance_m * 1000, 'mm')],
      ['波长', measure(g.wavelength_angstrom, 'Å')],
      ['像素尺寸（轴 1 × 轴 2）', [g.pixel1_m, g.pixel2_m].every(Number.isFinite)
        ? `${n(g.pixel1_m * 1e6)} × ${n(g.pixel2_m * 1e6)} µm` : ''],
      ['PONI₁', measure(g.poni1_m * 1000, 'mm')], ['PONI₂', measure(g.poni2_m * 1000, 'mm')],
      ['转角 rot1', measure(g.rot1_rad, 'rad')], ['转角 rot2', measure(g.rot2_rad, 'rad')], ['转角 rot3', measure(g.rot3_rad, 'rad')]
    ];
  }

  function ringSeries(label, values, ids) {
    return {label, markers: true, points: ids.flatMap(id => values.has(id) ? [[id, values.get(id)], [id, null]] : [])};
  }

  function calibration(record) {
    const {result} = record;
    const c = result.calibration;
    const passed = c.status === 'passed';
    const train = ringRms(c.train_points);
    const held = ringRms(c.holdout_points);
    for (const [ring, rms] of Object.entries(c.holdout_ring_rms_q || {})) held.set(Number(ring), rms);
    const ids = [...new Set([...train.keys(), ...held.keys()])].sort((a, b) => a - b);
    const threshold = Number.isFinite(c.max_holdout_rms_q) && ids.length > 1
      ? [[ids[0], c.max_holdout_rms_q], [ids.at(-1), c.max_holdout_rms_q]] : [];
    const showRms = line('各环 Q 残差均方根', '标样环号（从 0 起）', 'RMS（1/Å）', [
      ringSeries('训练环点', train, ids), ringSeries('留出环点', held, ids),
      {label: '留出 RMS 上限', points: threshold, color: '#983637'}
    ], '整环留出判定同时核对所有留出点和各整环的 RMS。');
    const preview = result.preview?.data_url;
    const frame = typeof preview === 'string' && /^data:image\/(?:png|jpeg);base64,/.test(preview)
      ? {title: '标样探测器帧', src: preview, caption: '来自本次标定输入的显示预览，颜色范围仅用于读图。'} : null;
    return {
      title: stepLabels.calibrate,
      findings: [passed ? '留出检查通过，标定几何可供积分使用。' : '标定需复核，当前标定几何未通过留出检查。'],
      evidence: sentences(c.holdout_rings?.length && `整环留出采用环 ${list(c.holdout_rings)}（从 0 起）。`, result.warnings || []),
      parameters: entries([
        ['标样', c.calibrant], ['采集组配方', record.automaticProfile?.id],
        ['选点来源', {automatic: '自动选点', manual: '手选环点', supplement: '自动选点并补选'}[c.point_source]],
        ['训练点数', n(c.train_count)], ['留出点数', n(c.holdout_count)],
        ['训练环号（从 0 起）', list(c.train_ring_ids)], ['整环留出环号（从 0 起）', list(c.holdout_rings)],
        ['拟合前训练点 RMS', measure(c.initial_rms_q, '1/Å')], ['拟合后训练点 RMS', measure(c.rms_q, '1/Å')],
        ['留出点 RMS', measure(c.holdout_rms_q, '1/Å')], ['留出 RMS 上限', measure(c.max_holdout_rms_q, '1/Å')],
        ...geometryParams(result.geometry || {}), ...imageFiles(result.input_files, '标样帧')
      ]),
      tables: [
        c.stages?.length ? {
          title: '分阶段标定检查', columns: ['选环范围（环号从 0 起）', '留出 RMS（1/Å）', '判定'],
          rows: c.stages.map(stage => [`前 ${stage.ring_limit} 个标准环`, n(stage.holdout_rms_q), stage.status === 'passed' ? '通过' : '需复核'])
        } : null,
        ids.length ? {
          title: '逐环检查', columns: ['环号（从 0 起）', '标准 Q（1/Å）', '训练 RMS（1/Å）', '留出 RMS（1/Å）'],
          rows: ids.map(id => [id, n(result.rings?.find(row => row.ring === id)?.q) || '—', n(train.get(id)) || '—', n(held.get(id)) || '—'])
        } : null
      ].filter(Boolean),
      figures: [showRms, frame].filter(Boolean)
    };
  }

  function integration(record) {
    const {result, config = {}} = record;
    const {settings = {}, summary = {}, curves = {}} = result;
    const inDegrees = (settings.unit ?? config.unit) === 'two_theta_deg';
    const unit = inDegrees ? '°' : '1/Å';
    const x = inDegrees ? '2θ（°）' : reciprocalSpace;
    const common = showRange(summary.actual_axis_range, unit);
    const basis = settings.background_geometry_basis ?? config.background_geometry_basis;
    const radialRange = settings.radial_range == null ? '按探测器有效覆盖' : showRange(settings.radial_range, unit);
    const azimuth = settings.azimuth_range == null ? '全方位' : showRange(settings.azimuth_range, '°');
    return {
      title: stepLabels.integrate,
      findings: sentences(common && `有效积分覆盖 ${common}${Number.isFinite(summary.valid_bins) ? `，共 ${summary.valid_bins} 点` : ''}。`,
        curves.background?.length && '样品与本底在共同网格上积分，分别保留供后续归约使用。'),
      evidence: sentences(result.warnings || []),
      parameters: entries([
        ['积分横轴', x], ['有效覆盖', common], ['目标积分点数', n(settings.npt)],
        ['无覆盖或无效点数', n(summary.excluded_bins)], ['径向设定范围', radialRange],
        ['方位角设定范围', azimuth], ['积分算法', settings.pixel_split],
        ['样品归一化因子', n(settings.normalization_factor)], ['本底归一化因子', n(settings.background_normalization_factor)],
        ['积分预览的背景倍率', n(settings.background_scale)], ['本底几何依据', geometryBasis[basis] ?? basis],
        ['固角校正', yesNo(settings.solid_angle)], ['偏振因子', n(settings.polarization_factor)],
        ['掩膜像素数', n(summary.masked_pixels)], ['掩膜配方', settings.mask_recipe],
        ...(result.input_files?.mask?.sha256 ? [] : [hash('积分掩膜 SHA-256', settings.mask_sha256)]),
        ...geometryParams(result.geometry || {}), ['pyFAI 版本', summary.pyfai_version], ...imageFiles(result.input_files, '样品帧')
      ]),
      figures: [line('方位积分强度', x, 'I（相对强度）', [
        series('样品', curves.sample, 1, true), series('本底', curves.background, 1, true),
        series('扣本底预览', curves.corrected, 1, true)
      ], '积分缺口保留为空白。扣本底预览采用本次积分的背景倍率。')].filter(Boolean)
    };
  }

  function imaging(workspace) {
    const {calibrationReceipt, receipt} = workspace.imagingState || {};
    const stages = [];
    const checked = receipt?.operation === 'calibrate' ? receipt : calibrationReceipt;
    if (checked?.result?.calibration) stages.push(calibration(checked));
    if (receipt?.operation === 'integrate' && receipt.result?.curves?.sample?.length) stages.push(integration(receipt));
    return stages;
  }

  function fitParameters(settings = {}) {
    return [
      ['有效拟合 r 区间', range(settings.effective_rmin ?? settings.rmin, settings.rmax, 'Å')],
      ['r 步长', measure(settings.rstep, 'Å')], ['模型 Q 上限', settings.qmax === 0 ? '0（未追加有限 Q 截断）' : measure(settings.qmax, '1/Å')],
      ['输入 Qdamp', measure(settings.qdamp, '1/Å')], ['输入 Qbroad', measure(settings.qbroad, '1/Å')],
      ['输入 δ₂', measure(settings.delta2, 'Å²')], ['权重', settings.weighting]
    ];
  }

  function fitFigures(rows, unit, chosenLabel, alternatives = []) {
    return [
      line('实验与模型对照', realSpace, unit, [series('实测', rows, 1), series(chosenLabel, rows, 2),
        ...alternatives.map(([label, curve]) => series(label, curve, 2))], '各模型采用同一实测曲线与拟合区间。', true),
      line('拟合残差', realSpace, `实测 − 模型 · ${unit}`, [series(chosenLabel, rows, 3),
        ...alternatives.map(([label, curve]) => series(label, curve, 3))], '残差保留实验输入的幅度单位。', true)
    ].filter(Boolean);
  }

  function nameOf(row) {
    if (!row) return '';
    return typeof mixtureName === 'function' ? mixtureName(row) : row.name || row.id;
  }

  function matchingRows(a, b) {
    return a?.length > 0 && a.length === b?.length && a.every((row, i) => row[0] === b[i][0] && row[1] === b[i][1]);
  }

  function mixture(run) {
    const {result} = run;
    const bestSingle = result.single?.find(row => row.id === result.best_single) ?? result.single?.[0];
    const bestPair = result.pairs?.find(row => row.id === result.best_pair) ?? result.pairs?.[0];
    const decision = mixtureDecision(result);
    const {classification} = decision;
    const pool = classification === 'pair_supported' ? result.pairs :
      ['single_only', 'single_reference'].includes(classification) ? result.single : [];
    const recommended = pool?.find(row => row.id === decision.preferred_model_id && row.curves?.fit?.length);
    const settings = result.diagnostics?.settings || run.request?.config || {};
    const unit = settings.pdf_convention === 'gudrunx-dofr' ? dofr : gr;
    const holdout = result.blocked_prediction;
    const frac = result.weight_fraction;
    const phases = recommended?.phases || [];
    const singleLabel = result.single_adequacy?.complete_element_coverage === false ? '最佳单相（仅覆盖部分元素）' : '最佳单相';
    const scores = [[singleLabel, bestSingle], ['最佳双相', bestPair]].filter(([, row]) => row);
    const alternative = classification === 'pair_supported' ? bestSingle : bestPair;
    const alternativeLabel = classification === 'pair_supported' ? singleLabel : '双相对照（证据不足）';
    const chosenLabel = classification === 'pair_supported' ? '支持的双相候选' : '单相参照';
    const alternatives = recommended && matchingRows(recommended.curves.fit, alternative?.curves?.fit)
      ? [[alternativeLabel, alternative.curves.fit]] : [];
    const validatedFractions = frac?.status === 'validated' && frac.values != null && recommended && classification === 'pair_supported';
    const extraSingles = (result.single || []).filter(row=>row.id!==bestSingle?.id &&
      Array.isArray(row.missing_requested_elements) && row.missing_requested_elements.length===0).slice(0,2);
    const rankTable = scores.length ? [{title: '候选比较分数', columns: ['范围', '模型', 'Rw'],
      rows: [...scores,...extraSingles.map(row=>['其他单相候选',row])].map(([label, row]) => [label, nameOf(row), n(row.rw)])}] : [];
    const holdoutTable = holdout?.folds?.length ? [{title: '分段留出预测', columns: ['留出 r 区间（Å）', '训练选出的单相', '相对单相的误差改善'],
      rows: holdout.folds.map(row => [range(row.rmin, row.rmax, 'Å'), row.single, percent(row.gain) || '—'])}] : [];
    const phaseTable = phases.length ? [{title: '报告模型的相结构与尺度', columns: ['结构', '候选 ID', '晶格倍率', '拟合尺度'],
      rows: phases.map(phase => [nameOf(phase), phase.id, n(phase.lattice_scale), n(phase.scale)])}] : [];
    return {
      title: stepLabels.mixture,
      findings: sentences(candidateClasses[recommended ? classification : classification === 'historical_single' ? classification : 'insufficient'],
        recommended && `本次${chosenLabel}为 ${nameOf(recommended)}，Rw = ${n(recommended.rw)}。`,
        validatedFractions ? `经验证的质量分数记录 ${JSON.stringify(frac.values)}。` : '本次报告未给出质量分数。'),
      evidence: sentences(frac?.reason,
        extraSingles.length && '单相模型排名受拟合区间、峰形参数与候选库影响，晶型归属需独立结构证据。',
        Number.isFinite(bestPair?.delta_rw) && `最佳双相相对于最佳单相的拟合 ΔRw = ${n(bestPair.delta_rw)}。`,
        Number.isFinite(holdout?.relative_gain) && `分段留出预测误差相对单相改善 ${percent(holdout.relative_gain)}。`,
        Number.isFinite(holdout?.relative_gain_vs_flexible_single) &&
          `相对于允许展宽和有限粒径的单相对照，留出预测误差改善 ${percent(holdout.relative_gain_vs_flexible_single)}。`,
        result.component_features?.phases?.length && `各相可区分的实测特征数 ${result.component_features.phases.map(phase => {
          const model = bestPair?.phases?.find(row => row.id === phase.id);
          return `${nameOf(model) || phase.id} ${phase.count}`;
        }).join('、')}。`,
        !recommended && (result.single_adequacy?.message || result.adequacy?.message),
        result.diagnostics?.reasons || [], result.diagnostics?.warnings || [], result.warnings || []),
      parameters: entries([
        ['输入元素', list(result.elements) || run.request?.config?.elements], ['曲线定义', unit],
        ...fitParameters(settings), ['变换窗', windows[settings.window] ?? settings.window],
        ['Soper–Lorch 窗宽', measure(settings.soper_lorch_width, 'Å')],
        ['精修各相晶格倍率', yesNo(settings.refine_lattice)], ['留出区保护距离', measure(holdout?.guard_A, 'Å')],
        ['有效单相候选数', n(result.coverage?.valid_single_count ?? result.single?.length)],
        ['有效双相候选数', n(result.coverage?.valid_pair_count ?? result.pairs?.length)],
        ['候选库版本', result.catalog_version], hash('候选库 SHA-256', result.catalog_sha256), ...inputFiles(run),
        ...phases.map(phase => hash(`${phase.id} CIF SHA-256`, phase.sha256))
      ]),
      figures: recommended ? fitFigures(recommended.curves.fit, unit, chosenLabel, alternatives) : [observedFigure(run, unit)].filter(Boolean),
      tables: [...rankTable, ...holdoutTable, ...phaseTable]
    };
  }

  // The overview and the exported report must describe the same final fit, even
  // when a successful intermediate trial was later dropped on the full range.
  function fitPlan(strategy) {
    if (!strategy || (strategy.mode && strategy.mode !== 'automatic')) return null;
    const blocked = strategy.policy === 'blocked_v1';
    const names = {profile_U:'位移张量展宽', baseline: '基础拟合', full_fit: '全窗复算', ...fitLabels};
    const label = key => String(key).split('+').map(part => Object.hasOwn(names, part) ? names[part] : part).join(' + ');
    const selected = Array.isArray(strategy.fit_parameters) ? strategy.fit_parameters.map(label) : [];
    const stages = strategy.release_stages || strategy.release_order;
    const order = Array.isArray(stages) ? stages.map(label) : [];
    const folds = Array.isArray(strategy.fold_ranges) ? strategy.fold_ranges.map(pair => showRange(pair, 'Å')) : [];
    const checks = Array.isArray(strategy.checks) ? strategy.checks.filter(Boolean).map(check => {
      const decision = check.step === 'baseline' ? (check.accepted ? '作为参照' : '验证未通过')
        : check.step === 'full_fit' ? (check.accepted ? '采用' : '回退')
        : check.accepted ? '通过' : '未采用';
      const reason = check.reason || (strategy.holdout_r && !blocked && !check.accepted && Number.isFinite(check.holdout_rw)
        ? '未同时满足训练 Rw 不升、留出 Rw 降幅超过 2% 的条件。' : '');
      return {
        step: label(check.step), decision, reason,
        training: n(check.training_rw), holdout: n(check.holdout_rw), full: n(check.full_rw),
        folds: Array.isArray(check.fold_rw) ? check.fold_rw.map(value => n(value)) : []
      };
    }) : [];
    const parameters = entries([
      ['参数释放顺序', order.join(' → ')], ['输入结构最近邻距离', measure(strategy.nearest_pair, 'Å')],
      ['留出区保护距离', measure(strategy.gap, 'Å')], ['留出 r 区间', showRange(strategy.holdout_r, 'Å')],
      ['逐段留出区间（依次）', list(folds)]
    ]);
    const note = blocked && folds.length
      ? '每次仅用较短距离的前段拟合，留出保护间隔，再预测下一段。合并留出 Rw 用于同一曲线内选参，不能代替外部盲测。'
      : '基础拟合用于对照，同一曲线上的参数选择不能代替外部盲测或确认结构真值。';
    const constraints = Array.isArray(strategy.constraints) ? sentences(strategy.constraints) : [];
    return {selected: list(selected), parameters, note, constraints, checks, folds, cv: n(strategy.cv_rw),
      baseline: n(strategy.baseline_rw)};
  }

  function refinement(run) {
    const {result} = run;
    const s = result.summary || {};
    const settings = result.settings || run.request?.config || {};
    const plan = fitPlan(result.fit_strategy);
    const refined = plan?.selected ?? list(Object.keys(fitLabels).filter(key => settings[`refine_${key}`] === true).map(key => fitLabels[key]));
    const groups = Array.isArray(s.u_iso_groups) ? s.u_iso_groups.map(value => measure(value, 'Å²') || '—') : [];
    const tables = [];
    if (plan?.checks.length) {
      const full = plan.checks.some(check => check.full);
      tables.push({title: '自动拟合步骤', columns: ['步骤', '判定', '训练 Rw', '留出 Rw', ...(full ? ['全窗 Rw'] : []), '说明'],
        rows: plan.checks.map(check => [check.step, check.decision, check.training || '—', check.holdout || '—',
          ...(full ? [check.full || '—'] : []), check.reason || '—'])});
    }
    if (plan?.folds.length) {
      tables.push({title: '逐段留出 Rw', columns: ['试配步骤', ...plan.folds],
        rows: plan.checks.filter(check => check.folds.length).map(check =>
          [check.step, ...plan.folds.map((_, i) => check.folds[i] || '—')])});
    }
    return {
      title: stepLabels.fit,
      findings: sentences(result.model_export?.description,Number.isFinite(s.rw) && `主图单结构拟合 Rw = ${n(s.rw)}。`,
        refined && `最终保留的精修参数为 ${refined}。`,
        plan?.baseline && `基础拟合全窗 Rw = ${plan.baseline}。`,
        plan?.cv && `最终方案的合并留出 Rw = ${plan.cv}。`),
      evidence: sentences(plan?.note, plan?.constraints, result.warnings || []),
      parameters: entries([
        ...fitParameters({...settings, weighting: s.weighting ?? settings.weighting}), ['拟合点数', n(s.r_points)],
        ...(plan?.parameters || []), ['最终比例因子', n(s.scale)],
        ['最终 a', measure(s.a, 'Å')], ['最终 b', measure(s.b, 'Å')], ['最终 c', measure(s.c, 'Å')],
        ['最终 α', measure(s.alpha, '°')], ['最终 β', measure(s.beta, '°')], ['最终 γ', measure(s.gamma, '°')],
        ['最终 Qdamp', measure(s.qdamp, '1/Å')], ['最终 Qbroad', measure(s.qbroad, '1/Å')],
        ['最终 δ₂', measure(s.delta2, 'Å²')], ['短程界限 rcut', measure(s.rcut, 'Å')], ['短程峰宽比例', n(s.sratio)], ['最终 Uiso', measure(s.u_iso, 'Å²')],
        ['Paira 版本',result.app_version], ['主图结构来源',result.model_export?.source], ['主图模型 SHA-256',result.model_export?.sha256], ['最终分组 Uiso', list(groups)], ['计算引擎', result.engine], ...inputFiles(run)
      ]),
      tables,
      figures: fitFigures(result.curves?.fit, gr, '计算 G(r)')
    };
  }

  function legacySearch(run) {
    const {result} = run;
    const ranked = result.ranked || [];
    const first = ranked[0];
    const d=result.decision, m=d?.metrics, plan=first?.fit?.fit_strategy;
    const rival=d?.comparisons?.[0], check=first?.comparison;
    const prediction = x => Number.isFinite(x) ? (100*x).toFixed(2)+' 个百分点' : '未评估';

    return {
      title: d ? '理论谱检索与自动精修' : stepLabels.search,
      findings: d ? [d.message] : [first ? `本次库内单相比较得到 ${ranked.length} 个有效候选，首位 ${nameOf(first)}，Rw = ${n(first.rw)}。候选排名供复核。`
        : '当前库内未得到可报告的单相拟合，报告保留实测曲线。'],
      evidence: sentences(d && '候选范围 '+result.coverage.entries_matched+' 条，覆盖 '+result.coverage.family_count+' 个结构族，完成 '+ranked.length+' 个拟合。',
        first && d && '首位对照 '+nameOf(first)+' · '+first.spacegroup+' · COD '+first.id+'。按共同约束 Rw 排序，追加精修不会改变结构族名次。',
        first && d && '首位最终 Rw '+n(first.rw)+'，远端 Rw '+n(m.tail_rw)+'，远端相关系数 '+n(m.tail_pearson)+'。',
        rival && '第二候选 '+rival.formula+' · '+rival.spacegroup+' · COD '+rival.id+'。共同约束 Rw 比首位高 '+prediction(rival.common_gap)+'。'+(rival.band_gaps.length===4?'首位在 '+rival.band_wins+'/4 段至少领先 0.5 个百分点。':''),
        rival && Number.isFinite(rival.late_gap) && '同谱分段验证（第二名减首位）。前段预测后段的 Rw 差为 '+prediction(rival.late_gap)+'，反向为 '+prediction(rival.early_gap)+'。正值有利于首位。',
        d?.comparisons?.some(x=>x.robust_advantage) && '分差较小，双向预测及分段剔除支持首位。建议使用独立测量复核。',
        d?.group && '实际比较 '+d.group.compared_ratios+' 种配比、'+d.group.compared_symmetries+' 个空间群。',
        ...['symmetry','ratio'].map(type=>{
          const alt=d?.comparisons?.find(q=>q.relation===type);
          if (!alt) return null;
          return (type==='ratio'?'其他配比':'同配比其他空间群')+'的最佳对照为 '+alt.formula+' · '+alt.spacegroup+'，共同 Rw 差 '+prediction(alt.common_gap)+'。'+
            (alt.stability?'固定拟合参数，轮流去掉八个距离段中的一段，差值范围为 '+prediction(alt.stability.min_gap)+' 至 '+prediction(alt.stability.max_gap)+'。':'');
        }),
        d && '仅比较单相周期模型。排名不代表检出概率，未判定混相含量。',
        (result.coverage?.family_count ?? ranked.length) === 1 && '当前输入只有一个可用结构家族。', result.workflow_warnings || [],
        result.diagnostics?.warnings || [], first?.fit?.warnings || []),
      parameters: entries([
        ...fitParameters({...result.diagnostics?.settings, ...first?.fit?.settings,
          weighting: first?.fit?.summary?.weighting ?? result.diagnostics?.weighting}),
        ['输入元素', list(result.elements)||'未限定'], ['筛选理论谱 Qmax',d?'25 1/Å':null],
        ['实际检索区间',d?result.diagnostics.search_range_A.join('–')+' Å':null],
        ['共同拟合',check?'PDFfit2 · 解析尺度与受限晶格搜索':null],
        ['原谱相关系数',check?n(first.pearson):null], ['展宽后初筛相关系数',first?.probe_gain?n(first.screen_score):null],
        ['共同模型附加 ΔU',check?.delta_U?check.delta_U+' Å²':null],
        ['判据版本',d?.thresholds.version], ['自动释放顺序',plan?.release_order?.join(' → ')],
        ['首位来源',first?.source_url], ['候选库版本', result.catalog_version],
        hash('候选库 SHA-256', result.catalog_sha256), hash('首位候选 CIF SHA-256', first?.sha256), ...inputFiles(run)
      ]),
      figures: first?.fit?.curves?.fit?.length ? fitFigures(first.fit.curves.fit, gr, '首位候选模型') : [observedFigure(run, gr)].filter(Boolean),
      tables: ranked.length ? [{title: '单相候选排序', columns: ['位次', '结构', '空间群', '候选 ID', '相关系数', '共同 Rw', '最终 Rw'],
        rows: ranked.map((row, i) => [row.rank ?? i + 1, nameOf(row), row.spacegroup || '—', row.id, n(row.pearson), n(row.common_rw), n(row.rw)])}] : []
    };
  }

  function build({files = [], steps = [], stages = [], state, message, createdAt}) {
    const adapters = {reduce: reduction, mixture, fit: refinement, search: legacySearch};
    const reportStages = stages.flatMap(({mode, workspace}) => {
      if (mode === 'imaging') return imaging(workspace);
      if (adapters[mode] && workspace.run?.result) {
        const stage=adapters[mode](workspace.run), a=workspace.run.result.experiment;
        if(a){
          stage.findings.unshift(a.claim);
          stage.parameters.unshift(...entries([['实验条件',receiptText(a)],['核对结果',a.claim],
            ['转换与限制',[...a.changes,...a.warnings].join(' ')],['来源 SHA-256',a.raw_sha256],
            ['实测缺项',a.missing?.join('、')],['模型实际用窗',windows[a.effective?.model_window]],['模型假设 Qmax',a.effective?.model_qmax_assumed],
            ['上游样品 SHA-256',a.origin_hashes?.sample_text],['上游本底 SHA-256',a.origin_hashes?.background_text],
            ['手动编辑',a.manual_fields?.join?.('、')],['实际候选库',a.library?.id],['有效候选',a.library?.eligible],
            ['完成比较',a.library?.evaluated],['有效双相组合',a.library?.pairs]]));
        }
        return [stage];
      }
      return [];
    });
    const local=LocalPDF.choose(stages);
    if(local) reportStages.push(LocalPDF.stage(local));
    const outcomes = {done: '完成', review: '待复核', restored: '从已保存项目读取'};
    const timeline = steps.filter(step => stepLabels[step.id] && outcomes[step.state]);
    const specimen = stages.find(stage=>stage.mode==='reduce')?.workspace.run?.result?.settings?.composition ||
      files[0]?.replace(/\.[^.]+$/,'');
    const workflow = stages.some(stage=>stage.mode==='imaging') ? '二维' :
      stages.some(stage=>stage.mode==='reduce') ? '归约' : '';
    const resultType = {fit:'精修',mixture:'候选比较',search:'结构检索'}[stages.at(-1)?.mode];
    return {
      title: 'Paira 实验分析报告',
      downloadName: ['Paira',specimen,workflow,resultType,'报告'].filter(Boolean).join('-'),
      meta: entries([
        ['生成时间', reportDate(createdAt)], ['入口状态', outcomes[state]], ['入口文件', list(files)],
        ['已处理步骤', timeline.map(step => `${stepLabels[step.id]}（${outcomes[step.state]}）`).join('、')]
      ]),
      summary: sentences(message, reportStages.at(local?-2:-1)?.findings?.find(finding=>finding.includes('Rw ='))),
      stages: reportStages
    };
  }

  return {build, fitPlan};
})();
