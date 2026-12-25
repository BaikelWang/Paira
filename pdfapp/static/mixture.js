'use strict';

const diamondMixtureRecipe = {
  id: 'diamond-sno2-moo3',
  sha256: 'e4c796277bae2d75dae5cbf4f1ffe910177e2be29157aeadb0bbf35baca6fa46',
  config: {elements:'Mo,O,Sn', rmin:1.5, rmax:10, qmax:0, qdamp:0.08, qbroad:0,
    pdf_convention:'gudrunx-dofr', window:'soper-lorch', soper_lorch_width:0.08}
};

function verifiedMixtureRecipe(file) {
  return file?.normalized_sha256 === diamondMixtureRecipe.sha256 ? diamondMixtureRecipe : null;
}

function startMixture(source) {
  const prior = workspaces.mixture;
  if ((prior.run || Object.keys(prior.files).length)
      && !window.confirm('双相比较已经有数据与结果。用当前实验曲线替换？')) return;
  const ws=newWorkspace('mixture'), run=source.run;
  ws.files.gr_text={text:run.request.gr_text,name:run.names.gr_text,experiment:run.result.experiment,normalized:run.result.normalized_gr_text};
  for(const key of ['elements','rmin','rmax','qmax','qdamp','qbroad']){
    if(run.request.config[key]!==undefined)ws.config[key]=run.request.config[key];
  }
  ws.config.window=run.result.experiment?.window ?? run.request.config.window ?? run.result.lineage?.reduction_settings?.window ?? '';
  ws.config.soper_lorch_width=run.result.experiment?.soper_lorch_width ?? '';
  ws.qmaxSource=run.result.lineage?.reduction_settings ? 'reduction' : 'saved';
  ws.upstream=run.result.lineage;
  ws.example={title:'沿用单相检索的实验曲线',provenance:run.names.gr_text};
  workspaces.mixture=ws;mode='mixture';renderMode();setStatus('已载入同一条实验曲线。');
  if (ws.config.qmax > 0 && $('input-readiness').dataset.ready === 'true') {
    ui['run-form'].requestSubmit(ui['run-button']);
  }
}

function validateMixture(result) {
  if(!isRecord(result) || !Array.isArray(result.single) || !Array.isArray(result.pairs) ||
     !isRecord(result.weight_fraction))throw new Error('单相与双相比较记录不完整。');
  for(const row of [...result.single,...result.pairs]){
    if(typeof row.id!=='string' || !Number.isFinite(row.rw) || !Array.isArray(row.curves?.fit) ||
       row.curves.fit.some(point=>!Array.isArray(point)||point.length<4||!point.slice(0,4).every(Number.isFinite))) {
      throw new Error('候选模型缺少有效拟合曲线。');
    }
  }
}

function mixtureName(model) {
  const name=model?.name || model?.phases?.map(mixtureName).join(' + ') || model?.id;
  return name?.replace(/TiO2-(Anatase|Brookite|Rutile)\b/g,
    (_, kind)=>({Anatase:'TiO₂（锐钛矿）',Brookite:'TiO₂（板钛矿）',Rutile:'TiO₂（金红石）'})[kind]);
}
const mixturePercent = value => Number.isFinite(value) ? (100*value).toFixed(1)+'%' : '未评估';
const mixtureRw = value => Number.isFinite(value) ? value.toFixed(4) : '—';
const mixtureRange = ({rmin, rmax}) => rmin.toFixed(2)+'–'+rmax.toFixed(2)+' Å';

function mixtureDecision(result) {
  if (result.decision) return result.decision;
  if (result.status === 'candidate_pair_supported') {
    return {classification:'pair_supported',preferred_model_id:result.best_pair};
  }
  if (result.status === 'evidence_insufficient' && result.best_single) {
    return {classification:'historical_single',preferred_model_id:result.best_single};
  }
  return {classification:'insufficient',preferred_model_id:null};
}

function mixtureEvidence(result, bestSingle, bestPair, decision) {
  const reading = {
    pair_supported: ['支持双相候选', '双相通过当前库内的比较检查。物相身份可结合独立衍射确认。'],
    single_reference: ['保留单相参照', '单相覆盖所给元素并可解释当前拟合区间。第二相证据不足。'],
    single_only: ['仅有可比的单相模型', '当前库的双相候选不足。单相曲线供参照。'],
    historical_single: ['历史结果 · 保留单相参照', '第二相证据不足。重新运行可查看独立的单相充分性检查。'],
    insufficient: ['证据不足，保留实测曲线', result.single_adequacy?.message || result.adequacy?.message || '当前库和曲线条件不足以可靠选择模型。']
  }[decision.classification] || ['证据不足，保留实测曲线','请核对当前候选与拟合区间。'];
  const card=node('section','mixture-readout');
  card.dataset.decision=decision.classification;
  card.append(node('h3','',reading[0]),node('p','mixture-reading',reading[1]));
  const metrics=node('dl','mixture-score-grid');
  const partialSingle = bestSingle && result.single_adequacy?.complete_element_coverage===false;
  const singleCaption = partialSingle ? '部分元素参照' : decision.classification==='insufficient' ? '单相拟合诊断' : '最佳单相';
  for (const [caption,row] of [[singleCaption,bestSingle],['最佳双相',bestPair]]) {
    const item=node('div','mixture-score');
    item.append(node('dt','',caption),node('dd','',row ? 'Rw '+mixtureRw(row.rw) : '无有效模型'));
    if (row) {
      const partial=row===bestSingle && partialSingle;
      item.append(node('dd','mixture-score-name',mixtureName(row)+(partial?' · 仅覆盖部分输入元素':'')));
    }
    metrics.append(item);
  }
  card.append(metrics);
  if (bestPair && Number.isFinite(bestPair.delta_rw)) {
    const holdout=result.blocked_prediction;
    const lines=node('ul','mixture-checks');
    lines.append(node('li','','拟合区间 ΔRw '+mixtureRw(bestPair.delta_rw)+
      (holdout?.folds?.length ? ' · 留出区间误差改善 '+mixturePercent(holdout.relative_gain) : '')));
    if (result.component_features?.phases?.length) {
      lines.append(node('li','','可区分的实测特征峰 '+result.component_features.phases.map(phase=>{
        const model=bestPair.phases?.find(row=>row.id===phase.id);
        return (mixtureName(model) || phase.id)+' '+phase.count+' 处';
      }).join(' · ')));
    }
    const reason=result.diagnostics?.reasons?.[0];
    if (reason) lines.append(node('li','','主要限制 '+reason));
    card.append(lines);
  } else if (result.diagnostics?.reasons?.length) {
    card.append(node('p','mixture-reading',result.diagnostics.reasons[0]));
  }
  const fractions=result.weight_fraction;
  card.append(node('p','mixture-quant',fractions.status==='validated' && fractions.values != null
    ? '质量分数 '+JSON.stringify(fractions.values) : '质量分数：当前对比缺少经验证的定量换算。'));
  return card;
}

function mixtureModelList(workspace, single, pairs, model) {
  const details=node('details','candidate-evidence mixture-candidates');
  details.append(node('summary','','候选列表 · '+single.length+' 个单相 / '+pairs.length+' 个双相'));
  for (const row of [...single,...pairs]) {
    const line=node('div','candidate-row');
    const button=node('button','secondary',mixtureName(row)+' · Rw '+mixtureRw(row.rw));
    button.type='button';
    button.dataset.modelId=row.id;
    button.setAttribute('aria-pressed',String(row===model));
    button.addEventListener('click',()=>{
      workspace.selectedModel=row.id;
      renderMixture(workspace);
      ui['rank-panel'].querySelector('[data-model-id][aria-pressed="true"]')?.focus();
    });
    line.append(button);
    details.append(line);
  }
  return details;
}

function renderMixture(workspace) {
  const result=workspace.run.result, panel=ui['rank-panel'];
  const candidatesOpen=panel.querySelector('.mixture-candidates')?.open;
  const single=result.single[0], pair=result.pairs[0], decision=mixtureDecision(result);
  const all = [...result.single,...result.pairs];
  const chosen=all.find(row=>row.id===workspace.selectedModel) ||
    all.find(row=>row.id===decision.preferred_model_id);
  panel.replaceChildren(mixtureEvidence(result,single,pair,decision));
  ui['run-engine'].textContent=result.catalog_version || '';
  renderCandidateExports(workspace, chosen, all);
  resultOverview({},'');
  if (all.length) {
    const candidates=mixtureModelList(workspace,result.single,result.pairs,chosen);
    candidates.open=Boolean(candidatesOpen);
    panel.append(candidates);
  }
  const details=node('details','candidate-evidence');
  details.append(node('summary','','复核 · 留出区间、逐相移除和完整诊断'));
  for (const fold of result.blocked_prediction?.folds || []) {
    details.append(node('p','section-help','留出 '+mixtureRange(fold)+' · 双相预测误差改善 '+mixturePercent(fold.gain)));
  }
  for (const window of result.diagnostics?.window_sensitivity || []) {
    details.append(node('p','section-help','拟合区间改为 '+mixtureRange(window)+' · '+
      (window.best_pair ? (mixtureName(result.pairs.find(row=>row.id===window.best_pair)) || window.best_pair)+
        ' · ΔRw '+mixtureRw(window.delta_rw) : window.message || '无有效比较')));
  }
  const diagnosticPair=chosen?.component_support?.length ? chosen : pair;
  for (const item of diagnosticPair?.component_support || []) {
    if (item.status !== 'evaluated') continue;
    const phase=diagnosticPair.phases.find(part=>part.id===item.removed_id);
    const intervals=item.sse_improvement_by_r || [];
    const strongest=intervals.reduce((best,region)=>region.weighted_sse_change_normalized>
      (best?.weighted_sse_change_normalized ?? 0) ? region : best,null);
    const region=strongest ? ' · 原双相改善最明显的区间 '+mixtureRange(strongest) : '';
    details.append(node('p','section-help','移除 '+(mixtureName(phase) || item.removed_id)+
      ' 并重新拟合，Rw '+mixtureRw(item.rw_omitted_refitted)+'（变化 '+mixtureRw(item.delta_rw_omitted)+'）'+region+'。'));
  }
  for (const reason of result.diagnostics?.reasons || []) details.append(node('p','section-help',reason));
  details.append(node('pre','',JSON.stringify({decision,assignment_status:result.assignment_status,
    coverage:result.coverage,single_adequacy:result.single_adequacy,adequacy:result.adequacy,
    catalog_sha256:result.catalog_sha256,input_sha256:result.input_hashes,upstream:workspace.upstream,
    blocked_prediction:result.blocked_prediction,component_features:result.component_features,
    selected:chosen && Object.fromEntries(Object.entries(chosen).filter(([key])=>key!=='curves')),
    diagnostics:result.diagnostics},null,2)));
  panel.append(details);
  const metrics={};
  if(chosen){
    metrics['当前模型']=mixtureName(chosen);metrics.rw=chosen.rw;
    if(Number.isFinite(chosen.delta_rw)) metrics['相对最佳单相的 ΔRw']=chosen.delta_rw;
  }
  renderMetrics(ui.summary,metrics);
  renderWarnings(ui.warnings,[...(result.diagnostics?.warnings || []),...(result.warnings || [])]);
  ui['settings-details'].hidden=false; renderMetrics(ui['run-settings'],result.diagnostics?.settings || workspace.run.request.config);
  if (!chosen) { renderObserved(workspace); return; }
  const curves={...chosen.curves}, label=observedUnit(workspace);
  const names=chosen.phases?.map(mixtureName)||[];
  PLOT_SPECS.mixture=[
    {key:'fit',title:label+' 拟合',x:'r (Å)',y:label,columns:[[1,'实验'],[2,'模型']]},
    {key:'fit',title:'拟合残差',x:'r (Å)',y:'实验 − 模型 · '+label,columns:[[3,'残差']]}
  ];
  const one=single?.curves?.fit, two=pair?.curves?.fit;
  if (one?.length && one.length===two?.length && one.every((point,i)=>point[0]===two[i][0] && point[1]===two[i][1])) {
    curves.model_comparison=one.map(([r,observed,calculated],i)=>[r,observed,calculated,two[i][2]]);
    curves.residual_comparison=one.map(([r,,,residual],i)=>[r,residual,two[i][3]]);
    PLOT_SPECS.mixture.unshift(
      {key:'model_comparison',title:'同区间比较 · 实验、最佳单相、最佳双相',x:'r (Å)',y:label,
        columns:[[1,'实验'],[2,'最佳单相'],[3,'最佳双相']]},
      {key:'residual_comparison',title:'同区间残差对照',x:'r (Å)',y:'实验 − 模型 · '+label,
        columns:[[1,'单相残差'],[2,'双相残差']],colors:BASE_COLORS.slice(1)}
    );
  }
  const contributions=curves.contributions;
  const twoComponents=names.length===2 && Array.isArray(contributions) && contributions.length && contributions[0].length>=3;
  if(twoComponents){
    PLOT_SPECS.mixture.push({key:'contributions',title:'双相模型的拟合贡献',x:'r (Å)',y:label,
      columns:[[1,names[0]||'第一相'],[2,names[1]||'第二相']]});
  }
  renderCharts('mixture',curves,null);

}
