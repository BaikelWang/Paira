/* Real-space observations are independent of the selected structure. */
const LocalPDF = (() => {
  const root = document.getElementById('local-pdf');
  const el = (tag, text, cls) => {
    const n = document.createElement(tag);
    if (text!=null) n.textContent=text;
    if (cls) n.className=cls;
    return n;
  };
  const num = (v,n=3) => Number.isFinite(v)?v.toFixed(n):'—';
  const label = row => ({isolated:'单峰近似',review:'需复核',group:'重叠峰组'}[row.state] || '需复核');
  const cols=z=>hasAmplitude(z)?col:['编号','峰位或峰组 / Å','峰高','半高宽 / Å','表观面积','判断','复核原因'];
  const distance = row => row.r==null?row.span.map(v=>num(v)).join('–'):num(row.r);
  const cells=(z,r)=>values(r).map((v,i)=>!hasAmplitude(z)&&[2,4].includes(i)?'—':v);
  const at = r => r.r??(r.span[0]+r.span[1])/2;
  function hasAmplitude(z) {
    return !(z.missing||[]).some(v=>['单位','曲线定义'].includes(v));
  }
  function caution(z) {
    return hasAmplitude(z)?'':'按 Å 读取横轴，纵轴保留原值。单位或信号定义未核实，峰表暂不报告绝对峰高和面积。';
  }
  const col = ['编号','峰位或峰组 / Å','峰高 (1/Å²)','半高宽 / Å','表观面积 (1/Å)','判断','复核原因'];
  const values = r=>[r.id,distance(r),num(r.height),num(r.fwhm),num(r.area),label(r),r.flags.join('、')];
  const summarize = z => z.rows.length ?
    '检出 '+z.rows.length+' 处正峰或峰组，其中 '+z.rows.filter(t=>t.state==='isolated').length+' 处可用单峰近似。':
    '当前区间未检出超过噪声门槛的正峰。';
  function button(text,cb,id) {
    const b=el('button',text,'secondary');b.type='button';b.onclick=cb;
    if(id)b.id=id;
    return b;
  }
  function csv(name,rows) {
    const quote = a => '"'+String(a??'').replace(/"/g,'""')+'"';
    downloadText(name,'\uFEFF'+rows.map(row=>row.map(quote).join(',')).join('\r\n'),'text/csv;charset=utf-8');
  }
  const ranges=z=>z.bands.map(([a,b,rms])=>a+'–'+b+' Å　'+num(rms)).join('　 /　');
  function draw(z,focus,full,mobile=false,marker=null) {
    const c=el('canvas');const w=mobile?480:1090,h=mobile?314:260;
    c.width=w*2;c.height=h*2;
    const ctx=c.getContext('2d');ctx.scale(2,2);
    const a=51,b=w-19,d=h-44,t=42;
    let [lo,hi]=z.limits;
    if(!full && hi-lo>7) {
      const center=marker?.r??(focus?at(focus):lo);
      lo=Math.max(lo,Math.min(hi-7,center<lo+5.6?lo:center-3.5));hi=lo+7;
    }
    const pts=z.profile.filter(p=>p[0]>=lo-1e-8 && p[0]<=hi+1e-8);
    const y=pts.map(p=>p[1]);
    let ymin=Math.min(0,...y),ymax=Math.max(0,...y);
    if(ymax===ymin)ymax=ymin+1;
    const X=r=>a+(r-lo)/(hi-lo)*(b-a);
    const Y=g=>d-(g-ymin)/(ymax-ymin)*(d-t);
    const line=(x1,y1,x2,y2,color,width=1)=>{
      ctx.strokeStyle=color;ctx.lineWidth=width;ctx.beginPath();ctx.moveTo(x1,y1);ctx.lineTo(x2,y2);ctx.stroke();
    };
    ctx.fillStyle='#fffefa';ctx.fillRect(0,0,w,h);
    ctx.font=mobile?'16px sans-serif':'14px sans-serif';ctx.fillStyle='#625f54';
    ctx.fillText(hasAmplitude(z)?'G(r)  (1/Å²)':'原始幅值',10,21);
    ctx.textAlign='center';ctx.fillText('原子间距 r  /  Å',(a+b)/2,h-6);
    let count=mobile?4:7;
    for(let j=0;j<=count;j++) {
      const u=lo+(hi-lo)*j/count,ax=X(u);
      ctx.fillText(String(+u.toFixed(2)),ax,d+19);
      line(ax,t,ax,d,'#ede9de');
    }
    ctx.textAlign='right';
    for(let j=0;j<4;j++) {
      const v=ymin+(ymax-ymin)*j/3;
      ctx.fillText(String(+v.toPrecision(3)),a-6,Y(v)+4);
      line(a,Y(v),b,Y(v),'#ede9de');
    }
    line(a,Y(0),b,Y(0),'#b3aea1');
    if(focus) {
      ctx.fillStyle='rgba(199,154,64,.16)';
      ctx.fillRect(X(Math.max(focus.span[0],lo)),t,Math.max(2,X(Math.min(focus.span[1],hi))-X(Math.max(focus.span[0],lo))),d-t);
    }
    ctx.beginPath();ctx.strokeStyle='#265e58';ctx.lineWidth=2;
    pts.forEach(([r,g],i)=>i?ctx.lineTo(X(r),Y(g)):ctx.moveTo(X(r),Y(g)));ctx.stroke();
    const labels=[];
    const visible=z.rows.filter(r=>at(r)>=lo && at(r)<=hi);
    const ordered=visible.slice().sort((r,s)=>(s===focus)-(r===focus)||s.prominence-r.prominence);
    for(const row of ordered){
      const u=at(row);
      const x=X(u);
      const height=row.height??Math.max(...pts.filter(p=>p[0]>=row.span[0]&&p[0]<=row.span[1]).map(p=>p[1]));
      const yy=Y(height);
      if(!Number.isFinite(yy))continue;
      const color=row===focus?'#9a5318':row.state==='isolated'?'#265e58':'#8f8672';
      ctx.beginPath();ctx.arc(x,yy,row===focus?5:3.2,0,Math.PI*2);ctx.fillStyle=color;ctx.fill();
      if(labels.some(([ax,ay])=>Math.abs(ax-x)<(mobile?69:62)&&Math.abs(ay-yy)<29))continue;
      labels.push([x,yy]);ctx.textAlign='center';ctx.font=(row===focus?'bold ':'')+(mobile?'17px':'14px')+' sans-serif';
      ctx.fillText(row.r==null?'峰组':num(row.r,2),Math.min(w-26,Math.max(35,x)),yy-11);
    }
    if(marker && marker.r>=lo && marker.r<=hi){
      const x=X(marker.r);
      ctx.setLineDash([5,4]);line(x,t,x,d,'#af6521',1.7);ctx.setLineDash([]);
      ctx.textAlign='right';ctx.fillStyle='#8b5119';ctx.font='bold 14px sans-serif';
      ctx.fillText('理论距离  '+marker.pair+'   '+num(marker.r)+' Å',b,20);
    }
    c.setAttribute('aria-label','实测 G(r) 与候选峰位，可在下方峰表选择。');
    c.onclick=e=>{
      const rect=c.getBoundingClientRect(),p=lo+((e.clientX-rect.left)*w/rect.width-a)/(b-a)*(hi-lo);
      const nearest=visible.slice().sort((l,r)=>Math.abs(at(l)-p)-Math.abs(at(r)-p))[0];
      if(nearest && Math.abs(at(nearest)-p)<(hi-lo)*.04){
        const btn=root.querySelector('[data-peak="'+nearest.id+'"]');btn?.click();
        if(btn)btn.parentElement.scrollTop=btn.offsetTop-btn.parentElement.offsetTop-40;
      }
    };
    return c;
  }
  function compatible(z,last){
    return z.rows.length===last.rows.length && z.rows.every((r,i)=>r.id===last.rows[i].id && r.r===last.rows[i].r && r.state===last.rows[i].state);
  }
  function choose(stages) {
    const items=stages.map(s=>s.workspace.run?.result).filter(Boolean);
    const z=items.find(r=>r.local)?.local;
    if(!z)return null;
    const record=items.find(r=>r.local===z)?.experiment;
    const missing=z.missing || record?.missing || [];
    const last=items.at(-1)?.local;
    if(last?.model && z!==last && z.profile.length===last.profile.length &&
       z.profile.every(([x,y],i)=>Math.abs(x-last.profile[i][0])<1e-7 && Math.abs(y-last.profile[i][1])<1e-6))
      return compatible(z,last)?{...z,missing,model:last.model}:{...last,missing};
    return {...z,missing};
  }
  function modelText(m) {
    const sh=m?.shells?.slice(0,3);
    return sh?.length?'按精修模型　'+sh.map(s=>s.pair+' '+num(s.r)+' Å × '+(+s.count.toFixed(2))).join('　 ·　 ')+
      '。近邻数由模型计算，不能从峰高直接读出。':'';
  }
  function dock(){
    const surface=document.getElementById('curve-workspace');
    if(document.body.classList.contains('quick-result-only') && !surface.hidden) {
      const panel=surface.querySelector('.result-panel');
      if(root.nextElementSibling!==panel)panel.before(root);
    } else {
      const report=document.getElementById('analysis-report');
      if(root.nextElementSibling!==report)report.before(root);
    }
  }
  const pkLabel={single:'单一距离',mixed:'多项叠加',review:'需复核',unmatched:'未匹配',outside:'范围外',edge:'边界不足',merged:'未分开'};
  const shLabel={visible:'独立峰',shared:'同距共峰',merged:'未分开',absent:'实验未检出',unresolved:'未见独立峰',review:'需复核',edge:'边界不足',proxy:'代理模型对应'};
  const evidenceLabel=p=>({group:'联合归属',local:'局部确认',review:'暂不归属',conditional:'模型支持',inseparable:'不可拆分',sensitive:'需独立验证',unassigned:'未归属'}[p.support]||'—');
  const stress=p=>p.exchange?.[0];
  const interval=(a,b)=>Number.isFinite(a)&&Number.isFinite(b)?percent(a)+' – '+percent(b):'—';
  const pretty=v=>!Number.isFinite(v)?'—':Math.abs(v)<.001?v.toExponential(1):num(v,4);
  function groupBox(z,p){
    const t=p.group,c=el('div',null,'ind-check'+(t.accepted?' pass':''));
    c.append(el('strong',(t.accepted?'联合归属　':'组合待核　')+t.pairs.join(' ＋ ')));
    if(t.accepted){
      c.append(el('p','当前结构的这些分波合起来能解释这个峰。各项强度仍不可独立确定。'));
    } else c.append(el('p',t.reason,'pa-warn'));
    if(t.calibrated?.length){
      const worst=Math.min(...t.calibrated.map(j=>j.margin));
      c.append(el('p','峰外定尺度 · '+t.calibrated.length+' 组条件 × 3 个窗口。逐项移除后最小误差变化 '+(worst>0?'+':'')+num(worst*100,1)+' 个百分点。'+(worst<0?'部分试算移除后更好。':'若允许单峰自由缩放，仍可能存在其他解释。')));
    }
    const pts=z.short_fit?.points?.filter(q=>Math.abs(q[0]-p.model)<=Math.max(.34,2*p.flank))||[];
    if(pts.length>9 && t.trials){
      const canvas=el('canvas'),ctx=canvas.getContext('2d');
      canvas.width=740;canvas.height=276;
      const m=z.model,arr=m.partials.filter(q=>t.pairs.includes(q.pair)),grid=m.r_grid;
      const values=pts.map(v=>{
        const i=Math.round((v[0]-grid[0])/(grid[1]-grid[0]));
        return [v[0],v[1],v[2],v[2]-arr.reduce((s,q)=>s+q.y[i],0)];
      });
      mini(canvas,values,['实测','全谱模型','移除整组']);
      c.append(canvas);
    }
    if(t.trials){
      const items=el('div',null,'ind-numbers');
      for(const [key,value]of [['三窗峰形误差',pc(t.shape)],['两翼互检误差',pc(t.cross)],['去整组误差增量',num(100*t.omission,1)+' 点'],['最佳单对误差差值',num(100*t.single_gap,1)+' 点']]){
        const b=el('div');b.append(el('span',key),el('b',value));items.append(b);
      }
      c.append(items,el('p','曲线保留原幅值。误差用去基线后的峰形计算，差值以百分点表示。单对差值接近零时，不能排除单一解释。'));
    }
    if(t.bounded_width)c.append(el('p',t.accepted?'宽度参数触及下限。换用 0.40、0.50 复算后组员保持一致，具体峰宽仍需复核。':'短程峰宽触及下限。','pa-warn'));
    if(t.alternative && t.accepted)c.append(el('p','短程适配模型也支持该组合。'));
    return c;
  }
  function mini(canvas,rows,legend){
    const ctx=canvas.getContext('2d'),w=canvas.width,h=canvas.height;
    const all=rows.flatMap(r=>r.slice(1)),lo=Math.min(...all),hi=Math.max(...all);
    const X=x=>22+(w-48)*(x-rows[0][0])/(rows.at(-1)[0]-rows[0][0]);
    const Y=v=>h-55-(h-122)*(v-lo)/(hi-lo||1);
    ctx.font='23px sans-serif';ctx.lineJoin='round';
    canvas.setAttribute('aria-label',legend.join('、')+'的 G(r) 曲线');
    for(let i=0;i<3;i++){
      ctx.strokeStyle=ctx.fillStyle=['#265b95','#bf6323','#11766a'][i];
      ctx.fillText('━ '+legend[i],20+i*w*.28,30);
      ctx.beginPath();ctx.lineWidth=i===0?4:3;ctx.setLineDash(i===1?[9,6]:[]);
      rows.forEach((r,j)=>j?ctx.lineTo(X(r[0]),Y(r[i+1])):ctx.moveTo(X(r[0]),Y(r[i+1])));ctx.stroke();
    }
    ctx.fillStyle='#4f635b';
    ctx.fillText(num(rows[0][0],2),15,h-12);ctx.fillText('r / Å',w*.47,h-12);ctx.fillText(num(rows.at(-1)[0],2),w-76,h-12);
  }
  const localFitText=t=>!t?'':t.accepted?'短程模型仅用于核对峰组。低 r 误差 '+pc(t.low.before)+' → '+pc(t.low.after)+'，首峰误差 '+pc(t.peak.before)+' → '+pc(t.peak.after)+'，分段复核 '+pc(t.check.before)+' → '+pc(t.check.after)+'。':'未采用短程解。'+t.reason+'。';
  function widths(u){
    const names={aqua:'水与环境',intra:'分子内',other:'其余接触',common:'共同展宽',extra:'附加展宽'};
    return Object.entries(u||{}).map(([key,val])=>names[key]+(key==='extra'?' '+num(val,3)+' Å':' × '+num(val,2))).join('　')||'维持原展宽';
  }
  function choiceSummary(t){
    if(!t)return '';
    if(!t.accepted)return '保留原模型。'+t.reason+'。';
    return '局部展宽模型　'+widths(t.options)+'。短程 Rw '+pc(t.short.before)+' → '+pc(t.short.after)+'，首峰附近 '+pc(t.peak.before)+' → '+pc(t.peak.after)+'，分段复核 '+pc(t.validation.before)+' → '+pc(t.validation.after)+'。';
  }
  function topologyNote(t){
    const g=t.topology;
    if(!g)return '';
    return (g.fragments?'含碳片段 '+g.fragments+' 个　':'')+(g.water?'晶胞内识别到 '+g.water+' 组 H₂O　':'')+(g.periodic?'延伸网络 '+g.periodic+' 个　':'')+(g.ambiguous?'未分组 '+g.ambiguous+' 个　':'')+'测试 '+(t.trials||0)+' 套展宽方案';
  }
  function caveat(t){
    return [t.grid_edge?'最优值在试验边界，仅供比较。':'',t.short?.after>.50||t.peak?.after>.5?'局部残差仍大。':'','保留全谱精修和原峰表。不能据展宽确定含水量或无序类型。'].join('');
  }
  function adpLabel(p){
    const z=p?.adp;
    if(!z)return '';
    return 'CIF 缺 '+z.count+' 个位点的位移参数（'+z.elements.join('、')+'）。'+(z.trials?
      (z.refined?'以精修值为参照':'以 Uiso = 0.005 Å² 为参照')+'，分别对整体及各元素按 0.6、1.6 倍复算，共 '+z.trials+' 次。仅检验归属稳定性。':'本次不能独立核对位移影响。');
  }
  function evidenceRows(p){
    return (p?.votes||[]).filter(z=>z.kept?.length&&(z.consistent||z.shortlist)).map(z=>[
      num(z.r,3),z.votes.length,z.kept.length,z.kept.filter(i=>z.votes[i]?.length).length,
      z.consistent?z.pairs.join(' + '):z.shortlist.join(' + '),z.consistent?'条件一致':'联合候选，需复核']);
  }
  const stabilityCols=['实测 / Å','试算','保留','通过','模型元素对','检查结果'];
  function conditionText(p){
    if(!p)return '';
    const a=p.band,sel=p.rows?.[p.winner];
    const terms=[];
    if(!p.identified)terms.push('暂按 X 射线 G(r) 与 Å 进行探索，缺少定义时不确认峰归属');
    if(a)terms.push('有效 Qmax 估计 '+num(a.value,1)+' 1/Å，敏感性范围 '+a.range.map(t=>num(t,2)).join('–')+' 1/Å');
    if(a?.method==='short-kaiser-v1')terms.push('短谱估计，输入跨度 '+num(a.span,2)+' Å，以原始归约记录为准');
    if(p.adp)terms.push(adpLabel(p));
    if(p.window_unknown)terms.push('变换窗未记录');
    if(p.missing?.length)terms.push(p.missing.map(k=>k==='qdamp'?'Qdamp':'Qbroad').join('、')+' 未标定');
    if(p.accepted)terms.push('分段复核通过，固定结构复算 Rw '+pc(p.full.before)+' → '+pc(p.full.after));
    else terms.push('保留参考拟合，'+(p.reason||p.limit||'证据不足'));
    return terms.join('。')+'。';
  }
  function choiceRows(p){
    return [...p.rows].sort((a,b)=>a.rw-b.rw).map(q=>[q.lorch?'Lorch':'无附加窗',num(q.qdamp,4),num(q.qbroad,4),num(q.scale,3),pc(q.rw)]);
  }
  const ccCols=['窗口假设','Qdamp / (1/Å)','Qbroad / (1/Å)','相对尺度','全窗 Rw'];
  function multiLines(m){
    if(m.status==='limited'||m.status==='error')return [m.title+'。请确认探针、G(r) 定义、单位、Qmax 及拟合范围。'];
    const notes=[];
    if(m.components.length){
      for(const [i,c] of m.components.entries()){
        const who=i?'附加信号':'主导信号';
        const part=c.unsupported_elements?.length?'仅作峰形对照，缺少元素证据，不能据此判杂相':c.kind==='primary'?'与输入结构相符':c.kind==='layer'?'可能来自含碳载体或样品自身':c.kind==='substrate'||c.kind==='amorphous'?'与指定参考一致':'可能是其他晶相，需核对化学组成';
        notes.push(who+'　'+c.name+'　·　'+part+'。对应峰 '+c.sites.slice(0,5).join('、')+' Å。');
      }
      if(m.alternative?.length)notes.push('另有接近的解释，仅能比较结构类型，暂不判定化学身份。');
      if(m.lorch_check!=null)notes.push('换用 Lorch 窗，层状碳与其余组分扣除后的信号相似度 '+num(m.lorch_check,2)+'。');
      if(m.boundary)notes.push('主模型不满足正尺度约束。仅比较替代信号，未生成单相精修或峰归属。');else notes.push('单相精修保留原值。组分试算按曲线贡献排序，不能换算质量分数。峰归属仅供核对。');
    }else{
      notes.push(m.status==='single'?'主体候选为输入结构，仍可能含微量杂相。':'当前信号来源未定，建议补充独立基底或第二相。');
      if(m.references?.length)notes.push('已比较 '+m.references.join('、')+'，未获得稳定支持。');
    }
    if(m.diffuse?.suspected)notes.push('近邻有额外宽信号。可能含非晶，也可能是尺寸效应、仪器阻尼或扣背景偏差。请用独立参考复核。');
    if(!m.verified)notes.push('实验条件未齐，结果仅供探索。');
    if(m.errors?.length)notes.push('有 '+m.errors.length+' 项未完成，筛查范围受限。');
    return notes;
  }
  const phaseName=v=>(v||[]).join(' + ')||'待核';
  const slotLabel=(j,k)=>k.startsWith('ref')?(j.refs?.[Number(k.slice(3))]==='substrate_text'?'基底参考':'非晶参考'):k;
  function verdict(j){
    if(j.status==='partial')return '骨架获支持　'+phaseName(j.anchors);
    return ({supported:'支持多相',single:'支持一个候选',review:'暂不定相',limited:'条件不足',error:'未完成'})[j.status]+'　'+(j.selected.length?phaseName(j.selected):'');
  }
  function phaseTables(j){
    const rows=[];
    const d=j.discovery;
    if(d?.ranked?.length) rows.push({title:'残差检索 · 按结构族去重',columns:['候选','COD','空间群','残差相关','各训练段排名','联合 Rw','留段 Rw','检验结果'],rows:d.ranked.slice(0,5).map(e=>{
      const t=d.trials.find(v=>v.cod===e.cod);
      return [e.formula,String(e.cod),String(e.sg),num(e.score),e.ranks.join(' / '),pc(t?.rw),pc(t?.cv),d.accepted&&d.chosen===e.cod?'通过':t?(t.issues[0]||'待核'):'只检索']
    })});
    if(d?.trials?.length) rows.push({title:'检索溯源与核查',columns:['COD','版本','拟合组合','移除复算峰位 / Å','未通过原因'],rows:d.trials.map(t=>[t.cod,String(t.revision||'—'),(t.combo||[]).join('+'),(t.sites||[]).join(' / ')||'—',t.issues.concat(t.fit_issues||[]).join('，')||(d.accepted&&t.cod===d.chosen?'通过':d.why)])});
    if(j.isolation){
      const u=j.isolation;
      rows.push({title:'弱分量复核 · '+u.weak+' 对 '+u.main,columns:['分段相关系数','原位相关','错位最高','预测 Rw 改善','复现峰位 (Å)','判断'],rows:[[u.by_region.map(n=>num(n,2)).join(' / '),num(u.held_cosine,2),num(u.shifted,2),(u.gain>0?'+':'')+num(100*u.gain,2)+' 个百分点',u.sites.slice(0,6).join('  ')||'—',u.weak_route&&j.selected.length?'弱相通过':u.adopted?'见组合判断':'证据不足']]})
    }
    if(j.local_width)rows.push({title:'近程宽度复核',columns:['原模型 Rw','原分段预测','分区预测','近程位移倍率（全谱及三折）'],rows:[[pc(j.local_width.previous),pc(j.local_width.prior_cv),pc(j.local_width.cv),j.local_width.folds.map(v=>num(v,2)).join(' / ')]]});
    if(j.occupancy_test)rows.push({title:'占位敏感性 · 分段预测 Rw',columns:['输入占位','部分占位减半','移除部分占位','判断'],rows:[[pc(j.cv),pc(j.occupancy_test.half_cv),pc(j.occupancy_test.ordered_cv),j.occupancy_test.stable?'骨架稳定':'依赖占位假设']]});
    if(j.audit?.removal?.length) rows.push({title:'各组分的证据',columns:['组分','移除后留段 Rw 变化','独立峰数','覆盖区段','最大相似度','判读'],rows:j.audit.removal.map(p=>{
      const label=j.candidates?.find(c=>c.role===p.role);
      const ref=p.role.startsWith('ref');
      const status=ref?(p.stable&&p.gain>.015?'参考有贡献':'待核'):label?.origin!=='upload'?(j.discovery?.accepted?'检索后获支持':'库内模板，需核对'):j.selected.includes(p.role)?'组合获支持':j.anchors?.includes(p.role)?'仅骨架获支持':'待核';
      return [label?.label||slotLabel(j,p.role),(p.gain>0?'+':'')+num(100*p.gain,2)+' 个百分点',p.sites.length+'',p.regions+'/3',num(p.correlation,2),status]
    })});
    if(j.parameters.length) rows.push({title:'试算参数 · 尺度不代表质量分数',columns:['候选','a / b / c (Å)','平均 U (Å²)','δ₂ (Å²)','附加展宽','有效直径 (Å)','尺度','检查'],rows:j.parameters.map(p=>[p.label,p.cell.map(u=>num(u,4)).join(' / '),num(p.mean_u,5),num(p.delta2),num(p.extra_broad,4),num(p.diameter_A,1),num(p.scale,4),[p.boundary?'触界':'',p.missing_u?'U 有补值':''].filter(Boolean).join('，')||'—'])});
    if(j.peaks.length)rows.push({title:'局部峰归属 · 相内原子对',columns:['r (Å)','贡献候选','判断','依据'],rows:j.peaks.map(p=>[num(p.r),p.pairs.join('  +  ')||'—',p.confirmed?(p.scope==='backbone'?'骨架内确认':'模型内确认'):'待核',p.why])});
    if(j.peaks.some(p=>p.check))rows.push({title:'局部复核 · 最不利取窗',columns:['r (Å)','轮廓残差','两翼互验','去除成员后残差增量','峰顶偏移 (Å)'],rows:j.peaks.filter(p=>p.check).map(p=>[num(p.r),pc(p.check.error),pc(p.check.wings),pc(p.check.removal),num(p.check.shift)])});
    if(j.models.length) rows.push({title:'同一条件下逐个比较',columns:['组合','固定结构 Rw','精修 Rw','留段 Rw','检查'],rows:j.models.map(m=>[phaseName(m.roles),pc(m.raw),pc(m.rw),pc(m.cv),m.used?'图中模型':m.issues?.join('，')||'备选'])});
    return rows;
  }
  function discoveryText(d){
    if(!d)return '';
    const header=Number.isFinite(d.count)?'扣除 '+phaseName(d.basis)+' 后，检索 '+d.count+' / '+d.library+' 条理论谱，联合复算 '+d.trials.length+' 个候选。':'';
    const best=d.ranked.find(m=>m.cod===(d.chosen||d.trial_cod));
    const label=best?(d.accepted?'支持新增 ':'试算 ')+best.formula+'（'+d.role+' · COD '+best.cod+'）。':'';
    const top=d.ranked?.[0];
    const caution=!best&&top&&['review','limited'].includes(d.state)?'排序首位 '+top.formula+'（COD '+top.cod+'），仅供复核。':'';
    return header+label+caution+d.why+'。'
  }
  function discoveryPlot(d){
    const c=widthPlot({points:d.preview.map(([r,a,b])=>[r,a,0,b]),singleLabel:'零线',difference:true},'联合模型增量');
    c.setAttribute('aria-label','扣除原模型后的实验残差与联合精修增量');
    return c;
  }
  function phaseLines(j){
    return [j.reason+'。'+(j.allowed?.length?'允许元素 '+j.allowed.join('、')+'。':'未限定元素。'),
      discoveryText(j.discovery),
      j.isolation?'以 '+j.isolation.main+' 为强分量，检验 '+j.isolation.weak+' 能否解释剩余信号。曲线为分段留出残差，强分量可能来自基底。':'',
      j.locked?'固定强相信号形状，弱相与强相尺度联合优化。分段预测 Rw 从 '+pc(j.locked.before)+' 降至 '+pc(j.locked.after)+'。':'',
      j.local_width?'短程与中程宽度在 3.8 Å 附近平滑过渡，近程位移倍率只描述有效峰宽。':'',
      j.occupancy_test?'占位扰动只检验物相是否稳定，不能测定占位比例。':'',
      ...(j.supplements||[]).map(c=>'补充候选 '+c.label+'，来自 '+c.origin+(j.discovery?.accepted?'。仅确认候选结构族，需核实其样品或基底来源。':'。尚不能确认该物相。')),
      j.unmodelled?.length?'未解释元素 '+j.unmodelled.join('、')+'。仅支持所列结构的信号，不能据此认作样品主相。请核对基底或补充结构。':'',
      j.audit?.diffuse?'留段残差含短程宽峰。也可能来自仪器、归约或尺寸效应，不能据此断定非晶。':'',
      j.damping?'通过留段复核的共用衰减 '+num(j.damping)+' Å⁻¹，仅表示有效包络。':'',
      j.candidates?.some(c=>c.grid_only)?'大晶胞采用受限网格，避免释放过多自由度。':'',
      j.refs?.length?'以同测量条件的参考谱为独立项。移除各项后在训练段重估其余尺度，按预测误差判断贡献。':'',
      ...(j.rejected||[]).map(x=>'已排除 '+({structure_text:'A',secondary_text:'B',tertiary_text:'C'})[x.role]+'，含清单外元素 '+x.elements.join('、')+'。'),
      ...(j.candidates||[]).filter(p=>p.disorder||p.xray_ions).map(p=>p.role+(p.xray_ions?' 通过价态、电中性及整胞计数检查，按元素计算 X 射线分波。':' 按旧式位点阶数复核，单胞未定位氢 '+num(p.disorder.missing_h,1)+'，部分占位仅作平均结构试算。')),
      ...(j.models.length?['图示 '+phaseName(j.possible)+'，精修 Rw '+pc(j.rw)+'，三段留出 Rw '+pc(j.cv)+'。每一段都由其余两段重新拟合后预测。',
      j.provisional?'缺少完整仪器或变换信息。结论以当前实验参数假设为限，不报告绝对粒径。':'直径为球形包络估计，未稳定分离的尺寸留空。',
      '按相等比例调整晶轴，整体缩放位移张量。尺度与峰贡献均不可当作含量。重叠峰表示不同相的内部距离接近。',...j.parameters.map(p=>p.label+' · '+p.origin+'，晶格变化 '+num(p.strain_pct,2)+'%，位移倍率 '+num(p.u_ratio,2)+'。')]:[]),
      j.peak_error?'分波未通过重建检查，暂不归属。':''].filter(Boolean);
  }
  const phasePlot=j=>widthPlot({points:j.curves.map(r=>r.slice(0,4)),singleLabel:'最佳单相'},j.possible.length>1?'联合精修':'图示单相');
  function residualPlot(j){
    const p=widthPlot({points:j.isolation.curves.map(([r,d,w])=>[r,d,0,w]),singleLabel:'零线',residual:true},'弱分量预测');
    p.setAttribute('aria-label','移除强分量与线性基线后的留出残差及弱分量预测');return p
  }
  function jointCard(j){
    const box=el('section',null,'cr-inspect joint-check'),bar=el('div',null,'lp-bar');
    bar.append(el('h2','多物相联合精修'),el('strong',verdict(j),'cr-tag review'));box.append(bar);
    const lines=phaseLines(j);
    box.append(el('p',lines[0]));
    let note='';if(j.audit?.removal){
      const n=j.peaks.filter(p=>p.confirmed).length;
      const a=el('div',null,'evidence-readout');a.style.cssText='padding:10px 14px;background:#eef6f4;border-left:3px solid #197969;line-height:1.7;border-radius:3px;margin:12px 0;font-size:14px';
      const summary=j.selected.length?'支持 '+phaseName(j.selected):j.anchors?.length?'骨架 '+phaseName(j.anchors)+' 获支持，完整组合待核':'完整组合待核';
      a.append(el('strong',summary+'　·　'+n+' / '+j.peaks.length+' 个局部峰获确认'));
      const todo=lines.find(s=>/^(补充候选|未解释元素|留段残差|大晶胞)/.test(s));
      if(todo){note=todo;a.append(el('div',todo))}
      box.append(a);
    }
    if(j.models.length){
      const list=el('div',null,'cr-summary');
      for(const [label,rw] of [['最佳单相 · Rw',j.single],[phaseName(j.possible)+' 精修 · Rw',j.rw],['分段预测 · Rw',j.cv]]){
        const cell=el('div');cell.append(el('small',label),el('strong',pc(rw)));list.append(cell);
      }
      box.append(list);
      if(j.discovery){
        const d=j.discovery;
        const card=el('div',null,'discovery');
        card.style.cssText='margin:14px 0;padding:14px;border:1px solid #d6e4e1;border-radius:9px;background:#f8fbfa;line-height:1.65';
        card.append(el('strong','缺失物相检索　'+(d.accepted?'新增结构获支持':d.state==='error'?'检索未完成':d.state==='limited'?'检索受限':d.state==='review'?'候选待核':'未新增物相')),el('div',discoveryText(d)));
        if(!d.accepted && d.overlap_checks?.length){
          const near=[...new Set(d.overlap_checks.map(v=>num(v.r,2)))];
          card.append(el('div','可能与候选结构重叠的峰　'+near.join('、')+' Å。保留现有骨架，暂不作排他归属。'));
        }
        if(d.preview){
          card.append(el('div','原模型 Rw '+pc(d.baseline)+' · 预测 Rw '+pc(d.baseline_cv)),discoveryPlot(d),el('small','增量包含已知相参数的变化，不能当作纯相谱或含量。'));
        }
        box.append(card);
      }
      if(j.curves)box.append(phasePlot(j));
      if(j.isolation){box.append(el('h3','强信号移除后 · '+j.isolation.weak+' 的留出预测'),residualPlot(j))}
    }
    for(const q of phaseTables(j)){
      const block=el(q.columns.length===5?'details':'div');
      block.style.cssText='overflow-x:auto;margin:12px 0';
      block.append(el(q.columns.length===5?'summary':'strong',q.title));
      const tbl=el('table');tbl.style.cssText='width:100%;border-collapse:collapse;margin:6px 0;font-size:13px';
      for(const [i,row]of [q.columns,...q.rows].entries()){
        const tr=el('tr'); if(!i)tr.style.background='#edf4f6';
        for(const v of row){const td=el(i?'td':'th',v);td.style.cssText='text-align:left;white-space:nowrap;padding:7px;border-bottom:1px solid #e1e9ed';tr.append(td)}
        tbl.append(tr);
      }
      block.append(tbl);box.append(block);
    }
    for(const v of lines.slice(1).filter(s=>s!==note&&s!==discoveryText(j.discovery)&&!s.startsWith('图示 ')&&!s.includes('位移倍率')))box.append(el('p',v));
    if(j.curves)box.append(button('导出联合精修与分波',()=>csv('Paira-joint.csv',[['r / Å','实测','最佳单相','试算','残差',...(j.partials||[]).map(p=>p.label)],...j.curves.map((v,i)=>[...v,...(j.partials||[]).map(p=>p.y[i])])])));
    if(j.discovery?.ranked?.length)box.append(button('导出残差检索',()=>csv('Paira-discovery.csv',[['公式','COD','空间群','结构族','残差相关','分段排名','联合 Rw','留段 Rw','支持','说明','原始结构 SHA256','谱库版本'],...j.discovery.ranked.map(m=>{
      const d=j.discovery,t=d.trials.find(v=>v.cod===m.cod);
      return [m.formula,m.cod,m.sg,m.family,m.score,m.ranks.join(' / '),t?.rw??'',t?.cv??'',d.accepted&&m.cod===d.chosen?'是':'否',t?(t.issues.concat(t.fit_issues||[]).join('；')||d.why):'未复算',t?.raw||'',d.version]
    })])));
    if(j.discovery?.preview)box.append(button('导出残差曲线',()=>csv('Paira-innovation.csv',[['r / Å','原模型残差','联合模型增量'],...j.discovery.preview])));
    if(j.isolation)box.append(button('导出弱信号复核',()=>csv('Paira-held.csv',[['r / Å','留出加权残差','弱分量预测'],...j.isolation.curves])));
    return box;
  }
  function componentsCard(m){
    const box=el('section',null,'cr-inspect component-check'),bar=el('div',null,'lp-bar');
    bar.append(el('h2','组分分析'),el('strong',m.title,'cr-tag review'));box.append(bar);
    if(m.points){
      const list=el('div',null,'cr-summary');
      for(const [label,rw] of [[m.boundary?'零尺度基线 · Rw':'输入 CIF · Rw',m.rw],['组分试算 · Rw',m.trial],['分段复核 · Rw',m.cv]]){
        const cell=el('div');cell.append(el('small',label),el('strong',pc(rw)));list.append(cell);
      }
      box.append(list,widthPlot(m,'组分试算'));
    }
    for(const line of multiLines(m))box.append(el('p',line));
    const more=el('details');more.append(el('summary','查看依据与适用范围'));
    if(m.alternative?.length)more.append(el('p','相近的计算模板，仅供排查　'+m.alternative.map(x=>x.join(' ＋ ')).join(' / ')));
    if(m.tested===1)more.append(el('p','输入模型残差较小，未开启扩展模板搜索。'));
    if(m.tested>1)more.append(el('p','共 '+m.tested+' 个模板（含变体）。'+(m.library?'检索 '+m.library+' 条理论谱，另比较常见基底与二维碳网。':'')+'区分杂相与基底还需样品记录。'));
    if(m.points)more.append(el('p','先筛选，再分三段轮流留出，固定晶体结构，只重选尺度和碳网参数。分段用于复核稳定性，未独立验证物相。'));
    for(const c of m.components){
      more.append(el('p',(c.template?'试算模板，未鉴定 · '+c.template:c.name)+'　·　非负尺度 '+num(c.scale,4)+(c.params?'　·　面内键长 '+num(c.params.bond,3)+' Å':'')+(c.origin?'　·　'+c.origin:'')));
    }
    more.append(el('p','可随 G(r) 和 CIF 上传独立参考谱 substrate.gr 或 amorphous.gr。请使用相同测量条件、同一归约、无附加窗的曲线，避免重复扣除。'));
    box.append(more);
    if(m.points)box.append(button('导出组分对照',()=>csv('Paira-components.csv',[['r / Å','实测',m.boundary?'零尺度':'输入 CIF','组分试算','试算残差'],...m.points.map(v=>[...v,v[1]-v[3]])])));
    return box;
  }
  function reviewLines(t){
    const p=t.phase,b=p.best,u=t.width;
    const lines=[(t.multi?'已知成分检查 · ':'')+p.title+'。'+(p.alternative?'优先核对 '+p.alternative+'。':'')];
    if(t.challenger){
      const c=t.challenger;
      lines.push(c.name+'　·　同组成精修 '+pc(t.rw)+' → '+pc(c.rw)+'　·　近邻 '+c.low.map(pc).join(' → '));
      if(c.peak?.length)lines.push('首峰 '+c.peak.map(pc).join(' → ')+(c.width?.accepted?'　·　备选模型位移张量 × '+num(c.width.u,2):''));
      if(c.accepted)lines.push('下方峰表与分波按备选模型计算。输入 CIF 与主精修文件保留。');
      else lines.push('未通过分段或首峰核验，保留原模型。');
    }
    if(b&&!t.challenger && p.status!=='no_gain')lines.push(b.name+'　·　候选单相 '+pc(b.other)+'　·　双相 '+pc(b.both)+'　·　分段复核 '+b.cv.map(pc).join(' → '));
    if(u?.accepted)lines.push('统一调整位移张量 × '+num(u.u,2)+'　·　全窗 '+pc(u.before)+' → '+pc(u.after)+'　·　首峰 '+u.peak.map(pc).join(' → '));
    else if(u?.after&&!t.challenger)lines.push('原模型展宽试算　'+u.reason+'。全窗 '+pc(u.after)+'，首峰 '+u.peak.map(pc).join(' → ')+'。');
    if(t.withheld)lines.push('撤回 '+t.withheld+' 个单相归属，保留候选供复核。');
    if(!t.multi && p.status==='no_gain' && t.rw>.55)lines.push('筛查限于已知元素。请补充样品的完整组成、基底或第二相 CIF。');
    return lines.concat(t.audit.notes);
  }
  function modelCard(t){
    const box=el('section',null,'cr-inspect model-check'),bar=el('div',null,'lp-bar');
    bar.append(el('h2','结构适配'),el('strong',t.title,'cr-tag '+(t.status==='compatible'?'compatible':'review')));
    const list=el('div',null,'cr-summary');
    for(const [label,rw] of [['输入结构 · 全窗 Rw',t.rw],['近邻 ≤ 5 Å',t.low],['较远 > 5 Å',t.far]]){
      const cell=el('div');cell.append(el('small',label),el('strong',pc(rw)));list.append(cell);
    }
    box.append(bar);if(t.rw!=null)box.append(list);
    const p=t.phase,b=p.best,u=t.width,lines=reviewLines(t);
    lines.forEach((line,i)=>box.append(el(i?'p':'strong',line)));
    const pts=t.challenger?.points||p.points||u?.points;
    const tag=t.challenger?'同组成复算':p.points?'双相试算':'调整展宽';
    if(pts)box.append(widthPlot({points:pts},tag));
    if(b) {
      const scope=b.origin==='COD'?'按已知元素从 '+p.eligible+' 条库内记录筛选':'比较两份 CIF';
      box.append(el('p',scope+'，复算 '+p.tested+' 个模型。分段仅复核新增尺度。未获支持仍可能有库外或微量相。','cr-meta'));
      const more=el('details');more.append(el('summary','查看单相与双相比较'));
      if(t.challenger && u?.after)more.append(el('p','输入模型单独调整展宽　'+u.reason+'，试算全窗 '+pc(u.after)+'，首峰 '+u.peak.map(pc).join(' → ')));
      if(p.failed)more.append(el('p',p.failed+' 份模型复算失败，候选比较不完整。'));
      for(const h of p.models)more.append(el('p',h.name+'　单相 '+pc(h.other)+'　双相 '+pc(h.both)+'　残差改善位置 '+(h.sites.slice(0,5).map(v=>num(v,2)).join('、')||'—')+' Å'));
      more.append(el('p','候选固定结构，比较非负尺度。未标定质量分数。单相模型的分波仅用于核对。','cr-meta'));
      box.append(more);
    }
    if(t.challenger?.structure)box.append(button('导出备选模型',()=>{const url=URL.createObjectURL(new Blob([t.challenger.structure],{type:'text/plain'}));const a=el('a');a.href=url;a.download='Paira-alternative.stru';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000)}));
    if(pts)box.append(button('导出结构对照',()=>csv('Paira-fit-review.csv',[['r / Å','实测','原模型',tag],...pts])));
    return box;
  }
  function metaCard(p){
    const e=el('section',null,'cr-inspect meta-fit'),bar=el('div',null,'lp-bar');
    bar.append(el('h2','实验参数复核'),el('strong',p.accepted?'采用补充模型':'保留参考拟合','cr-tag '+(p.accepted?'compatible':'review')));
    e.append(bar);
    if(p.band){
      e.append(el('p','估计 Qmax ≈ '+num(p.band.value,1)+' 1/Å　·　复核范围 '+p.band.range.map(n=>num(n,2)).join(' – ')+' 1/Å'));
      if(p.band.method==='short-kaiser-v1')e.append(el('p','短谱跨度 '+num(p.band.span,2)+' Å，按三种 Kaiser 窗校正频谱展宽。复核范围仅用于试算。','cr-meta'));
      e.append(el('p','三种取窗估计　'+p.band.tests.map(q=>num(q.value,2)).join('　/　')+' 1/Å　·　未写入原始记录','cr-meta'));
    }else if(p.qmax)e.append(el('p','采用输入 Qmax　'+num(p.qmax,3)+' 1/Å','cr-meta'));
    if(p.adp)e.append(el('p',adpLabel(p)));
    if(!p.identified)e.append(el('p','暂按 X 射线 G(r) 与 Å 试算。请确认探针、物理量和单位。'));
    if(p.rows){
      const win=p.rows[p.winner];
      e.append(el('p',(p.window_unknown?'比较无附加窗与 Lorch 窗':'无附加窗')+'　·　'+p.rows.length+' 套条件　·　'+(p.accepted?'采用':'试算')+' Qdamp '+num(win.qdamp,4)+'，Qbroad '+num(win.qbroad,4)+' 1/Å'));
      const list=el('div',null,'cr-summary');
      for(const [label,val] of [['全窗 Rw',p.full],['短程 Rw',p.short],['分段复核 Rw',p.check]]){
        const item=el('div');item.append(el('small',label),el('strong',p.accepted?pc(val.before)+' → '+pc(val.after):pc(val.before)));list.append(item);
      }
      if(p.accepted)e.append(list,widthPlot(p,'参数复算'));
      else e.append(el('p',p.reason+'。未采纳试算的分段 Rw　'+pc(p.check.before)+' → '+pc(p.check.after),'cr-meta'));
      if(p.stress?.length)e.append(el('p','峰归属复核　'+p.stress.length+' 套条件　·　新增确认 '+p.add.length+' 个　·　转入复核 '+p.withdraw.length+' 个'));
      const audit=evidenceRows(p);
      if(audit.length){
        e.append(el('p','先用待检峰以外的曲线筛选条件，再逐一核对局部峰形。','cr-meta'));
        for(const [r,all,n,pass,names,state] of audit){
          e.append(el('p',r+' Å　'+names+'　·　'+pass+'/'+n+' 套保留条件通过　·　'+state));
        }
        e.append(button('导出逐峰复核',()=>csv('Paira-peak-stability.csv',[stabilityCols,...audit])));
      }
      if(p.limit)e.append(el('p',p.limit+'。'));
      e.append(el('p',(p.boundary?'试算值在搜索边界。':'')+'固定原子位置复算，参考拟合和 CIF 保持不变。参数仅用于本图，不能代替仪器标定。','cr-meta'));
      const more=el('details');more.append(el('summary','查看分段结果与候选参数'));
      for(const u of p.folds)more.append(el('p',num(u.lo,2)+'–'+num(u.hi,2)+' Å　'+pc(u.before)+' → '+pc(u.after)));
      more.append(el('p',ccCols.join('　'),'cr-meta'));
      for(const row of choiceRows(p))more.append(el('p',row.join('　')));
      e.append(more,button('导出假设比较',()=>csv('Paira-parameters.csv',[ccCols,...choiceRows(p)])));
      if(p.accepted)e.append(button('导出复算曲线',()=>csv('Paira-transfer.csv',[['r / Å','实测','参考拟合','参数复算'],...p.points])));
    }else e.append(el('p',p.reason||p.limit||'无法比较'));
    return e;
  }


  function widthPlot(t,tag='短程模型'){
    const canvas=el('canvas');canvas.width=1420;canvas.height=395;canvas.style.cssText='width:100%;display:block;margin:12px 0';
    const c=canvas.getContext('2d'),rows=t.points;
    const x0=rows[0][0],x1=rows.at(-1)[0];
    const vals=rows.flatMap(r=>r.slice(1)),low=Math.min(...vals,0),high=Math.max(...vals,0);
    const step=Math.pow(10,Math.floor(Math.log10(Math.max(1e-6,(high-low)/3))));
    const dy=[1,2,2.5,5,10].find(s=>(high-low)/step<=s*5)*step;
    const X=x=>95+1270*(x-x0)/(x1-x0),Y=y=>334-260*(y-low)/(high-low||1);
    c.font='23px sans-serif';c.textAlign='right';c.lineWidth=1.5;
    for(let i=Math.ceil(low/dy);i<=Math.floor(high/dy);i++){
      c.fillStyle='#536673';c.fillText(Number((dy*i).toPrecision(3)),80,Y(i*dy)+7);
      c.strokeStyle=i?'#e3e9ed':'#aec0c9';c.beginPath();c.moveTo(95,Y(i*dy));c.lineTo(1365,Y(i*dy));c.stroke();
    }
    c.textAlign='center';c.fillText(t.residual?'加权残差':'G(r)  (1/Å²)',85,31);
    for(let k=Math.ceil(x0);k<=x1;k+=Math.max(1,Math.ceil((x1-x0)/10)))c.fillText(k,X(k),375);
    c.fillText('r / Å',1385,351);
    canvas.setAttribute('aria-label','实测 G(r) 与原模型、短程模型叠图');
    c.lineJoin='round';c.textAlign='left';
    [t.difference?'原模型残差':t.residual?'强分量移除后':'实测',t.singleLabel||(t.boundary?'零尺度':'原模型'),tag].forEach((label,i)=>{
      c.strokeStyle=c.fillStyle=['#23518b','#c97132','#087967'][i];c.fillText('━  '+label,460+i*245,31);
      c.lineWidth=i?3.5:5;c.setLineDash(i===1?[11,6]:[]);c.beginPath();
      rows.forEach((r,j)=>j?c.lineTo(X(r[0]),Y(r[i+1])):c.moveTo(X(r[0]),Y(r[i+1])));c.stroke();
    });
    return canvas;
  }
  function widthCard(t){
    const e=el('section',null,'cr-inspect la-model'),bar=el('div',null,'lp-bar');
    bar.append(el('h2','局部展宽模型'),el('strong',t.accepted?'采纳短程解':'保留原模型','cr-tag '+(t.accepted?'compatible':'review')));
    e.append(bar);
    if(t.trials)e.append(el('p',topologyNote(t),'cr-meta'));
    if(t.accepted){
      e.append(el('p',widths(t.options)+'　·　局部尺度 × '+num(t.scale,3)));
      const list=el('div',null,'cr-summary');
      for(const [k,q]of [['短程 Rw　'+num(t.region[0],1)+'–6.5 Å',t.short],['首峰附近 Rw',t.peak],['分段复核 Rw',t.validation]]){
        const d=el('div');d.append(el('small',k),el('strong',pc(q.before)+' → '+pc(q.after)));list.append(d);
      }
      e.append(list,widthPlot(t));
      const hits=t.agreement?.filter(q=>q.same)||[];
      if(hits.length)e.append(el('p','两套模型共同支持　'+hits.map(q=>num(q.r,3)+' Å　'+q.reference.join('、')).join('　/　')));
      const newOnly=t.agreement?.filter(q=>!q.same&&q.local.length)||[];
      if(newOnly.length)e.append(el('p','仅短程模型支持，待复核　'+newOnly.map(q=>num(q.r,3)+' Å　'+q.local.join('、')).join('　/　')));
      e.append(el('p',caveat(t),'cr-meta'));
    }else{
      e.append(el('p',t.reason+'。'));
      if(t.checks?.length)e.append(el('p','未采纳试算　短程 Rw '+pc(t.short.before)+' → '+pc(t.short.after)+'　·　首峰附近 '+pc(t.peak.before)+' → '+pc(t.peak.after)+'　·　分段复核 '+pc(t.validation.before)+' → '+pc(t.validation.after),'cr-meta'));
    }
    if(t.trials){
      const det=el('details');det.append(el('summary','比较候选模型与分段结果'));
      det.append(el('p','仅重选展宽与局部尺度。分段复核按同一组实测数据分三次留出，不能代替新样品盲测。','cr-meta'));
      for(const q of Object.values(t.families).sort((a,b)=>a.rw-b.rw))det.append(el('p',pc(q.rw)+'　'+widths(q.options)));
      for(const q of t.checks||[])det.append(el('p',num(q.lo,2)+'–'+num(q.hi,2)+' Å　'+pc(q.before)+' → '+pc(q.after)+'　'+widths(q.options)));
      e.append(det);
    }
    if(t.accepted)e.append(button('导出局部模型与分波',()=>csv('Paira-local-width.csv',[['r / Å','实测 G(r)','原模型','短程模型',...t.partials.map(q=>q.pair)],...t.points.map((r,i)=>[...r,...t.partials.map(q=>q.y[i])])])));
    return e;
  }


  function adapted(t){
    const e=el('section',null,'cr-inspect mp-fit'),bar=el('div',null,'lp-bar');
    bar.append(el('h2','短程结构适配'),el('strong',t.accepted?'通过分段复核':'保留全谱解','cr-tag '+(t.accepted?'compatible':'review')));
    e.append(bar);
    if(!t.accepted){e.append(el('p',t.reason+'。全谱结构未改动。','cr-meta'));return e;}
    const list=el('div',null,'cr-summary');
    for(const [k,q]of [['低 r 误差',t.low],['首峰附近误差',t.peak],['分段复核误差',t.check]]){
      const d=el('div');d.append(el('small',k),el('strong',pc(q.before)+' → '+pc(q.after)));list.append(d);
    }
    e.append(list);
    const c=el('canvas');c.width=1260;c.height=325;c.style.cssText='width:100%;display:block;margin:14px 0';
    mini(c,t.points,['实测','全谱模型','短程模型']);e.append(c);
    e.append(el('p',num(t.region[0],2)+'–'+num(t.region[1],2)+' Å　·　最大额外位移 '+num(t.max_move,4)+' Å　·　尺度 × '+num(t.scale_ratio)+'　·　位移张量 × '+num(t.u_ratio)));
    e.append(el('p','同一条谱内轮流留出三段，核查新增调整。短程结果只用于核对峰组，不替换全谱结构。','cr-meta'));
    const more=el('details');more.append(el('summary','查看各段复核结果'));
    for(const f of t.tests)more.append(el('p',num(f.lo,2)+'–'+num(f.hi,2)+' Å　'+pc(f.before)+' → '+pc(f.after)));
    e.append(more,button('导出短程对比',()=>csv('Paira-local-model.csv',[['r / Å','实测 G(r)','全谱模型','短程模型'],...t.points])));
    return e;
  }
  function groupTables(a){
    const rows=a.peaks.filter(v=>v.group).map(p=>[num(p.observed),p.group.pairs.join(' + '),p.group.accepted?'联合归属':'待复核',pc(p.group.shape),pc(p.group.cross),num(100*p.group.omission,1),p.group.reason+(p.group.bounded_width?'，峰宽触界':'')]);
    return rows.length?[{title:'重叠峰的联合归属 · 仅限所给模型，不独立定量',columns:['实测 / Å','组合','判定','峰形误差','两翼误差','去组增量 / 百分点','依据'],rows}]:[];
  }

  function localBox(z,p){
    if(p.group)return groupBox(z,p);
    const i=p.independent;
    if (!i)return null;
    const card=el('div',null,'ind-check'+(i.confirmed?' pass':''));
    card.append(el('strong',(i.confirmed?'局部确认　':'局部复核　')+i.pair));
    if(p.observed!=null && z.short_fit?.points?.length){
      const points=z.short_fit.points.filter(t=>Math.abs(t[0]-p.observed)<Math.max(.36,p.flank*2.2));
      if(points.length>8){
        const c=el('canvas'),g=c.getContext('2d');c.width=700;c.height=262;
        c.setAttribute('aria-label','原始幅值下的实测与模型局部峰形');
        const vals=points.flatMap(a=>[a[1],a[2]]),lo=Math.min(...vals),hi=Math.max(...vals);
        const X=x=>19+660*(x-points[0][0])/(points.at(-1)[0]-points[0][0]);
        const Y=y=>210-155*(y-lo)/(hi-lo||1);
        const shade=i.trials?.[1]?.half_width??p.flank;
        g.fillStyle='#eef4ed';g.fillRect(X(p.model-shade),45,X(p.model+shade)-X(p.model-shade),170);
        g.font='23px sans-serif';
        for(const j of [1,2]){
          g.fillStyle=g.strokeStyle=j===1?'#1c5598':'#bc6124';
          g.fillText(j===1?'━ 实测':'━ 拟合',j===1?21:158,30);
          g.beginPath();g.lineWidth=4;
          points.forEach((t,n)=>n?g.lineTo(X(t[0]),Y(t[j])):g.moveTo(X(t[0]),Y(t[j])));g.stroke();
        }
        g.fillStyle='#4f635b';g.fillText(num(points[0][0],2),12,248);g.fillText('r / Å',322,248);g.fillText(num(points.at(-1)[0],2),629,248);
        card.append(c);
      }
    }
    if(i.trials){
      const lines=el('div',null,'ind-numbers');
      for(const [label,v] of [['局部原始误差',pc(p.local_error)],['两翼互检误差',pc(i.cross)],['峰形误差',pc(i.shape)],['去主项误差增量',num(i.omission*100,1)+' 点']]){
        const col=el('div');col.append(el('span',label),el('b',v));lines.append(col);
      }
      card.append(lines);
    }
    if(i.blocks.length)card.append(el('p',i.blocks.join('、'),'pa-warn'));
    else card.append(el('p','三种取窗均通过。该判断仅限当前 CIF 对这个峰的解释。'));
    return card;
  }
  function localTables(a){
    const rows=a.peaks.filter(p=>p.independent&&!p.group).map(p=>{
      const i=p.independent;
      return [num(p.observed),i.pair,i.confirmed?'局部确认':'复核',pc(p.local_error),pc(i.shape),pc(i.cross),num(i.omission,3),i.blocks.join('、')||'通过'];
    });
    return rows.length?[{title:'短程峰独立核验 · 仅限所给结构',columns:['峰位 / Å','候选对','判断','局部原始误差','峰形误差','两翼误差','去主项误差增量','依据'],rows}]:[];
  }
  function jointNote(t){
    const q=t?.joint;
    if(!q)return '';
    return '联合精修'+(q.accepted?'已采用':'未采用')+'。'+q.reason+(q.accepted?' 整体尺度乘 '+num(q.scale_ratio)+'，位移张量共乘 '+num(q.u_ratio)+'。':'');
  }

  function interpretation(a,p){
    if(p.support==='group')return '联合归属';
    if(p.support==='local')return '局部确认';
    if(p.support==='inseparable')return '不可拆分';
    if(p.status!=='mixed')return pkLabel[p.status];
    const n=new Set(p.distances.map(i=>a.distances[i].pair)).size;
    return n>1?'多对叠加':p.distances.length>1?'多距叠加':'贡献未分清';
  }
  const percent=f=>(100*f).toFixed(1)+'%';
  const termsText=p=>p.contributions.filter(x=>x.share>=.05).map(x=>x.pair+' '+percent(x.share)).join(' · ')||'—';
  const candidate=p=>p.group?.accepted?p.group.pairs.join(' + '):p.primary||(stress(p)?'多对重叠':p.status==='review'?'仅供核查':p.contributions.length?'多项叠加':'—');
  const shellText=(a,p)=>p.distances.map(j=>{const s=a.distances[j];return s.pair+' '+num(s.r);}).join('，')||'—';
  const resultText=a=>(a.alternative?'按 '+a.alternative+' 核对。':a.proxy?'代理模型，元素标签仅作示意，不能确认实际占位。':'归属以所给结构为条件。')+
     '按模型给出主项或联合归属 '+a.peaks.filter(v=>v.primary||v.group?.accepted).length+' 处。'+
     (a.group_confirmed?'重叠峰联合归属 '+a.group_confirmed.length+' 处。':'')+(a.local_confirmed?'其中 5 Å 内通过独立局部检查 '+a.local_confirmed.length+' 处。全谱 Rw '+pc(a.rw)+'。':'')+
     '共 '+a.peaks.length+' 处实测候选，'+(a.counts.single||0)+' 处对应单一距离，'+(a.counts.mixed||0)+' 处多项叠加，其余需复核或未匹配。';
  function pairTables(z){
    const a=z.model?.attribution;
    if (!a?.peaks || !hasAmplitude(z)) return [];
    return [
      ...groupTables(a),...localTables(a),{title:'峰归属 · 按实测峰核查',columns:['编号','实测 / Å','模型峰 / Å','模型主项','正向起伏份额（≥5%）','判断','提示'],
       rows:a.peaks.map(p=>[p.id,num(p.observed),num(p.model),candidate(p),termsText(p),interpretation(a,p),p.reasons.join('，')])},
      {title:'重叠峰检验 · 模型分波交换',columns:['峰位 / Å','供体 → 受体','交换份额','曲线变化 RMS','原残差 RMS','变化 / 判读门槛','判断'],
       rows:a.peaks.flatMap(p=>(p.exchange||[]).map(t=>[num(p.observed),t.donor+' → '+t.receiver,percent(t.moved),pretty(t.change),pretty(t.residual),num(t.ratio,3),evidenceLabel(p)]))},
      {title:'理论距离与实验可见性',columns:['元素对','理论 / Å','峰编号','实测 / Å','判断'],
       rows:a.distances.map(s=>[s.pair,num(s.r),s.peak??'—',num(s.observed),shLabel[s.status]])}];
  }
  function pairCsv(z){
    const a=z.model.attribution;
    const meta=[a.alternative|| (a.proxy?'代理模型':'所给结构'),a.rw,z.qmax,z.window??'未知',a.tolerance,z.source,a.model_sha256];
    const rows=[['记录类型','峰编号','实测 Å','模型峰 Å','判断','元素对','几何距离 Å','模型起伏 1/Å²','正向份额 0–1','净起伏 1/Å²','单侧取窗 Å','局部相对残差','主项稳定','提示','模型类型','Rw','Qmax 1/Å','窗','匹配容差 Å','实测 SHA256','模型 SHA256','证据','取窗最低份额','取窗最高份额','最近跨对间隔 Å','交换方向','交换份额','形状变化 RMS','拟合残差 RMS','门槛 RMS','变化除门槛','形状相关','全部交换检查 JSON','局部确认','局部候选','峰形误差','两翼互检误差','移除主项误差增量','竞争权重上限','复核原因','局部三窗 JSON','联合归属','候选组','去组误差增量','最佳单对误差差值','组判定说明','峰组证据 JSON','短程核验']];
    for(const p of a.peaks) for(const t of p.contributions.length?p.contributions:[{}])
      rows.push(['峰分波',p.id,p.observed,p.model,interpretation(a,p),t.pair,null,t.contrast,t.share,p.net,p.flank,p.local_error,p.stable,p.reasons.join('，'),...meta,evidenceLabel(p),t.window_low,t.window_high,p.pair_gap,stress(p)?stress(p).donor+' → '+stress(p).receiver:null,stress(p)?.moved,stress(p)?.change,stress(p)?.residual,stress(p)?.budget,stress(p)?.ratio,stress(p)?.correlation,JSON.stringify(p.exchange||[]),p.independent?.confirmed,p.independent?.pair,p.independent?.shape,p.independent?.cross,p.independent?.omission,p.independent?.other_weight,p.independent?.blocks.join('、'),JSON.stringify(p.independent?.trials||[]),p.group?.accepted,p.group?.pairs.join(' + '),p.group?.omission,p.group?.single_gap,p.group?.reason,JSON.stringify(p.group||{}),localFitText(a.adaptation)]);
    for(const s of a.distances)rows.push(['几何距离',s.peak,s.observed,s.model,shLabel[s.status],s.pair,s.r,null,null,null,null,null,null,shLabel[s.status],...meta,...Array(27).fill(null)]);
    csv('Paira-peak-attribution.csv',rows);
  }
  function pairPanel(z,select){
    const a=z.model.attribution, box=el('section',null,'pa'),head=el('div',null,'lp-bar');
    const left=el('div');left.append(el('h2','峰归属与可见性'),el('p',resultText(a)));
    head.append(left,button('导出归属明细',()=>pairCsv(z),'pa-export'));
    const nav=el('div',null,'pa-nav'), grid=el('div',null,'pa-grid'),list=el('div',null,'pa-list'),aside=el('div',null,'pa-info');
    aside.setAttribute('aria-live','polite');
    const mode0=button('看实测峰',()=>build(false),'pa-peaks'),mode1=button('查理论距离',()=>build(true),'pa-distances');
    const search=el('input');search.placeholder='查元素或距离，如 2.11';search.setAttribute('aria-label','筛选元素对或距离');
    const status=el('span');
    nav.append(mode0,mode1,search,status);grid.append(list,aside);
    box.append(head,nav,grid,el('p',[a.range_note,a.note].filter(Boolean).join(' '),'pa-note'));
    if(a.method){
      const more=el('details');more.append(el('summary','如何判断重叠峰能否拆分'),el('p',a.method),el('p','模型给出的满占位没有在实验中单独验证。缺少位移参数的位点数为 '+a.assumed_adp+'。'));
      box.append(more);
    }
    if(a.group_confirmed){
      const d=el('details');
      d.append(el('summary','联合归属能说明什么？'),el('p','对 5 Å 内的峰，检查结构距离、不同取窗和展宽下的分波、峰形两翼与移除整组后的变化。通过表示这一组可以解释该峰，仍可能有其他解释。图中份额来自模型，不能逐项当作实测值。'));
      box.append(d);
    }
    if(a.local_confirmed){
      const more=el('details');
      more.append(el('summary','局部确认要满足什么条件？'),el('p','先核对显著性、峰位、空间分辨率、几何距离及竞争原子对。再用三种取窗比较去直线基线后的两翼，由一侧的幅值预测另一侧，检验移除主项后剩余分波能否解释峰形。图中保留原幅值，浅色区为中间取窗。'),el('p','主分波在不同窗口至少占正向起伏的 90%。原始局部误差不超过 50%，峰形误差不超过 26%，两翼互检不超过 38%，移除主项后误差增加至少 40 个百分点。工程筛查阈值未经普适标定。'));
      box.append(more);
    }
    const palette=['#24766d','#bc793f','#5879a5','#9979aa'];
    let reverse=false,activeId=null;
    function mark(idx){
      for(const b of list.querySelectorAll('button'))b.setAttribute('aria-pressed',String(Number(b.dataset.ix)===idx));
    }
    function detail(p,s){
      aside.replaceChildren();
      if(s)aside.append(el('strong',s.pair+'　'+num(s.r)+' Å  ·  '+shLabel[s.status]));
      if(!p) {
        const why={absent:'模型中有峰，实验在容差内没有检出对应正峰。',unresolved:'该距离存在于结构中，但没有形成可单独匹配的正峰。',merged:'多个距离或峰相互重叠，无法独立判读。',edge:'距离接近分析边界，两侧信息不足。',review:'附近有实测峰，但模型证据不足。'};
        aside.append(el('p',why[s?.status]||'没有可报告的对应峰。'),el('p','未检出不能排除这种原子对。'));
        return;
      }
      if(!s)aside.append(el('strong','实测 '+distance(z.rows.find(t=>t.id===p.id))+' Å　·　'+interpretation(a,p)));
      if(p.model!=null)aside.append(el('p','模型峰 '+num(p.model)+' Å　实测偏移 '+(p.shift>0?'+':'')+num(p.shift)+' Å'));
      const local=localBox(z,p);if(local)aside.append(local);
      if(p.contributions.length){
        const label=a.proxy?'代理结构预测':'结构模型预测';
        aside.append(el('small',label+'　·　正向起伏份额，非实测比例'));
        const badge=el('b',evidenceLabel(p),'ov-badge');aside.append(badge);
        for(const [j,v] of p.contributions.entries()) {
          if(v.share<.005)continue;
          const bar=el('div',null,'pa-share'),track=el('div'),fill=el('div');
          fill.style.width=percent(v.share);fill.style.backgroundColor=palette[j%4];track.append(fill);
          bar.title='取窗 ±20% 时的正向份额　'+interval(v.window_low,v.window_high);
          bar.append(el('span',v.pair),track,el('span',percent(v.share)));aside.append(bar);
        }
        const t=stress(p);
        if(t){
          const text=el('div',null,'ov-test');
          text.append(el('strong',t.donor+' → '+t.receiver+'　转移 '+num(t.moved*100,0)+' 个百分点'));
          const fraction=t.ratio<.01?'不足 0.01':num(t.ratio,2);
          text.append(el('p','形状变化为判读门槛的 '+fraction+' 倍。'+(t.ratio<=1?'现有误差足以掩盖这次变化。':'形状变化超过当前误差，仍需对照。')));
          if(p.pair_gap!=null)text.append(el('p','两对最近距离差 '+num(p.pair_gap,4)+' Å　·　π/Qmax '+num(a.resolution,3)+' Å'));
          aside.append(text);
        }
        const geo=shellText(a,p);
        if(geo.length<=78)aside.append(el('p','几何距离 / Å　'+geo));
        else {const g=el('details');g.append(el('summary','查看 '+p.distances.length+' 条相邻距离 / Å'),el('p',geo));aside.append(g);}
        const neg=p.contributions.filter(t=>t.contrast<-.005*Math.abs(p.net));
        if(neg.length)aside.append(el('p','负向起伏 (1/Å²)　'+neg.map(t=>t.pair+' '+pretty(t.contrast)).join('，')));
      }
      if(p.reasons.length)aside.append(el('p',p.reasons.join('。')+'。','pa-warn'));
    }
    function showPeak(id){
      activeId=id;
      const p=a.peaks.find(t=>t.id===id);
      if(!p)return;
      if(reverse||search.value){build(false,id);return;}
      const i=a.peaks.indexOf(p);mark(i);detail(p);
      const item=list.querySelector('[data-ix="'+i+'"]');
      if(item&&(item.offsetTop<list.scrollTop+32||item.offsetTop>list.scrollTop+list.clientHeight-35))list.scrollTop=item.offsetTop-54;
    }
    function build(rev,id=activeId,filter=false){
      reverse=rev;if(!filter)search.value='';
      mode0.setAttribute('aria-pressed',String(!rev));mode1.setAttribute('aria-pressed',String(rev));
      const h=el('div',null,'pa-line pa-head');
      (rev?['理论 / Å','原子对','实测 / Å','可见性']:['实测 / Å','模型主项','模型 / Å','判断']).forEach(t=>h.append(el('span',t)));
      list.replaceChildren(h);aside.replaceChildren();
      const q=search.value.trim().toLowerCase().replaceAll('-','–');
      let first=null,chosen=null,count=0;
      (rev?a.distances:a.peaks).forEach((v,i)=>{
        const p=rev?a.peaks.find(t=>t.id===v.peak):v,s=rev?v:null;
        const vals=rev?[num(s.r),s.pair,num(s.observed),shLabel[s.status]]:
          [distance(z.rows.find(t=>t.id===v.id)),candidate(v),num(v.model),interpretation(a,v)];
        if(q && !(vals.join(' ')+(rev?'':termsText(p))).toLowerCase().includes(q))return;
        const pick=()=>{mark(i);detail(p,s);if(p)activeId=p.id;select(p?.id,s);};
        const b=button(null,pick);b.className='pa-line';b.dataset.ix=i;
        vals.forEach(t=>b.append(el('span',t)));list.append(b);count++;
        first??=pick;if(!chosen&&p?.id===id)chosen=pick;
      });
      list.scrollTop=0;status.textContent=count+' 条';
      if(count)(chosen||first)();else {select(null,null);aside.append(el('p','未找到匹配项，可尝试缩短关键词。'));}
      if(chosen){const b=list.querySelector('[aria-pressed=true]');if(b&&b.offsetTop>list.clientHeight-34)list.scrollTop=b.offsetTop-54;}
    }
    search.oninput=()=>build(reverse,null,true);
    return {box,showPeak,start:()=>build(false,a.local_confirmed?.[0]??a.peaks.find(p=>p.contributions.length)?.id)};
  }


  function shortPlot(info, narrow=false, focus=false){
    const c=el('canvas'), w=narrow?470:1050, h=narrow?332:276;
    c.width=2*w;c.height=2*h;c.style.cursor='default';
    c.setAttribute('role','img');c.setAttribute('aria-label','低 r 实测、拟合和残差，阴影为局部误差窗口');
    const g=c.getContext('2d');g.scale(2,2);g.fillStyle='#fffefa';g.fillRect(0,0,w,h);
    const pts=info.points.filter(t=>!focus||Math.abs(t[0]-info.center)<=.52);
    if(pts.length<2)return c;
    const lo=pts[0][0],hi=pts.at(-1)[0],vals=pts.flatMap(a=>a.slice(1,4));
    const a=Math.min(0,...vals),b=Math.max(.000001,...vals);
    const left=66,right=w-17,top=55,bot=h-47;
    const X=r=>left+(right-left)*(r-lo)/(hi-lo),Y=v=>bot-(bot-top)*(v-a)/(b-a);
    const font=narrow?16:14;
    g.font=font+'px system-ui, sans-serif';
    g.fillStyle='#eff1df';g.fillRect(X(info.center-.2),top-8,X(info.center+.2)-X(info.center-.2),bot-top+16);
    function line(x,y,x2,y2,color,width){
      g.beginPath();g.moveTo(x,y);g.lineTo(x2,y2);g.lineWidth=width;g.strokeStyle=color;g.stroke();
    }
    g.textAlign='right';
    for(let i=0;i<=4;i++){
      const v=a+(b-a)*i/4;
      line(left,Y(v),right,Y(v),'#dbe4e0',1);
      g.fillStyle='#52635e';g.fillText(v.toFixed(b-a<4?2:1),left-10,Y(v)+4);
    }
    if(a<0)line(left,Y(0),right,Y(0),'#acbfb9',1);
    g.textAlign='center';g.fillText('r  /  Å',(left+right)/2,h-4);
    const count=narrow?4:8;
    for(let i=0;i<=count;i++){
      const r=lo+(hi-lo)*i/count;
      g.fillText(r.toFixed(2),X(r),bot+26);
    }
    g.textAlign='left';g.fillText('G(r)',10,25);
    const palette=['#174f7b','#bd5316','#02776d'];
    ['实测','拟合','实测 − 拟合'].forEach((t,i)=>{
      const x=left+16+i*(narrow?100:126);
      line(x,20,x+23,20,palette[i],3);
      g.fillStyle=palette[i];g.fillText(t,x+30,25);
      g.beginPath();
      pts.forEach((p,j)=>j?g.lineTo(X(p[0]),Y(p[i+1])):g.moveTo(X(p[0]),Y(p[i+1])));
      g.lineJoin='round';g.lineWidth=i===0?2.7:1.9;
      g.strokeStyle=palette[i];g.stroke();
    });
    return c;
  }
  const lowPercent=v=>Number.isFinite(v)?(100*v).toFixed(1)+'%':'—';
  function shortText(l){
    return '拟合下限至 5 Å 的相对误差为 '+lowPercent(l.after.low)+'，'+num(l.center)+' Å 附近为 '+lowPercent(l.after.peak)+'。'+l.reason+
    (l.accepted?' 距离小于 '+num(l.cut)+' Å 的峰宽乘 '+num(l.sratio,2)+'。':'')+
    (l.after.peak>.35||l.after.rw>.35?' 残差较大，局部归属请逐峰核验。':' 拆分与归属须另看逐峰证据。');
  }
  const pc=v=>Number.isFinite(v)?(v*100).toFixed(2)+'%':'—';
  const siteRows=t=>t.bands.map(b=>[num(b.lo,2)+'–'+num(b.hi,2),pc(b.before),pc(b.conditional),pc(b.final)]);
  function siteInfo(t){
    const g=t.group?(t.derived?'从展开坐标核验 ':'CIF 空间群 ')+t.group:'';
    return [g,t.modes?'试配 '+t.modes+' 个独立变量':'',t.rigid_links?'联动 '+t.rigid_links+' 条短键':'',
      t.max_move!=null?(t.accepted?'最大位移 ':'最大试移 ')+num(t.max_move,4)+' Å':''].filter(Boolean).join('　·　');
  }
  const siteColumns=['区间 / Å','原解','单段试算','最终共享解'];
  const siteTrial=t=>[
    ['全谱 Rw',t.initial_rw,t.trial_rw,t.final_rw],
    ['首峰附近误差',t.peak_before,t.peak_trial,t.accepted?t.peak_trial:t.peak_before],
    ['留出段 Rw',t.initial_cv,t.cv_trial,t.final_cv]
  ].filter(a=>a[1]!=null).map(a=>[a[0],...a.slice(1).map(pc)]);
  function siteCard(t,sites){
    const c=el('section',null,'cr-inspect'),bar=el('div',null,'lp-bar');
    bar.append(el('h2','CIF 与实验谱'),el('strong',t.title,'cr-tag '+t.state));
    c.append(bar,el('p',siteInfo(t),'cr-meta'));
    const list=el('div',null,'cr-summary');
    for(const [k,v,u,w] of siteTrial(t)){
      const item=el('div');item.append(el('small',k),el('strong',v===w?w:v+' → '+w),el('span',u==='—'?'沿用前序结果':'坐标试算 '+u));list.append(item);
    }
    c.append(list,el('p',(t.accepted?'已调整坐标　':'保留输入坐标　')+t.reason,'cr-action'));
    if(t.joint)c.append(el('p',jointNote(t),'cr-meta'));
    if(t.bands.length){
      const grid=el('div',null,'cr-grid');
      [siteColumns,...siteRows(t)].forEach((row,j)=>row.forEach((v,i)=>{
        const label=el(!j?'small':i===3?'strong':'span',v);
        if(j&&i===3)label.classList.add(t.bands[j-1].final>.35?'warn':'ok');
        grid.append(label);
      }));
      c.append(grid,el('p','单段试算仅在该区间调整坐标一步。最终各段共用一套结构，显示按段计算的 Rw。','cr-meta'));
    }
    if(t.largest?.length)c.append(el('p','位移最大的位点　'+t.largest.map(r=>r.element+' #'+r.index+'　'+num(r.move,4)+' Å').join('　 ·　')));
    if(sites?.length)c.append(button('导出位点变化',()=>csv('Paira-coordinates.csv',[['展开序号','元素','x 初始','y 初始','z 初始','x 最终','y 最终','z 最终','移动距离 / Å'],...sites.map(r=>[r.index,r.element,...r.initial,...r.final,r.move])])));
    const d=el('details');d.append(el('summary','如何判断 CIF 是否适用？'),
      el('p','全谱 Rw 超过 45% 或各段均超过 35% 时提示解释不足。检查首峰、各段和留出误差，超过 35% 时不判为全段相容。阈值用于筛查。'),
      el('p','留出检验使用三个从短到长的训练区间预测后续距离段，同谱验证仍会受参数选择影响。单段试算固定全谱的尺度、峰宽和晶格。'),
      el('p','坐标试配要求结构满占位。短键联动，位移不超过 0.065 Å，近接触变化不超过 0.080 Å 和 3.8%。从 P1 推得的约束只描述输入模型。'));
    c.append(el('p',t.interpretation,'cr-meta'),d);return c;
  }
  const siteTables=t=>t?[{title:'坐标试配 · '+t.title,columns:['指标','原解','坐标试算','最终'],rows:siteTrial(t)},
    ...(t.bands.length?[{title:'分段 Rw · 单段试算仅用于诊断',columns:siteColumns,rows:siteRows(t)}]:[])]:[];


  function shortCard(l){
    const box=el('section',null,'lr-inspect'),bar=el('div',null,'lp-bar');
    bar.append(el('h2','低 r 拟合检查'));
    const b=el('button','放大局部','secondary');b.type='button';b.setAttribute('aria-pressed','false');bar.append(b);
    const summary=el('div',null,'lr-stats');
    [['全谱 Rw',l.after.rw],[num(l.low_start,1)+'–5 Å 误差',l.after.low],
     [num(l.center)+' Å 附近误差',l.after.peak]].forEach(([name,val])=>{
      const item=el('div');item.append(el('small',name),el('strong',lowPercent(val)));summary.append(item);
    });
    const chart=el('div');let focus=false;
    function display(){chart.replaceChildren(shortPlot(l,root.clientWidth<590,focus));}
    b.onclick=()=>{focus=!focus;b.textContent=focus?'查看低 r 全段':'放大局部';b.setAttribute('aria-pressed',String(focus));display();};
    box.append(bar,summary,chart,el('p',shortText(l)),el('p','阴影为首个完整显著峰附近 ±0.20 Å。误差沿用精修权重，弱峰和截断边界请另查峰表。'));
    display();
    if(typeof ResizeObserver!=='undefined'){
      const observer=new ResizeObserver(()=>{if(box.isConnected)display();});
      observer.observe(box);
      box.stopResize=()=>observer.disconnect();
    }
    return box;
  }


  function show(z) {
    dock();
    root.querySelector('.lr-inspect')?.stopResize?.();
    root.replaceChildren();root.hidden=!z;
    if(!z)return;
    const bar=el('div',null,'lp-bar'),head=el('div');
    head.append(el('h2','局部结构  ·  实测峰表'),el('p',summarize(z)+'　点击图中峰或表格行查看依据。'));
    const group=el('div',null,'button-row');
    let focus=z.rows[0],full=false,panel=null,marker=null;
    const toggle=button('全区间',()=>{full=!full;toggle.textContent=full?'局部放大':'全区间';paint();});
    toggle.hidden=z.limits[1]-z.limits[0]<=7;
    group.append(toggle,button('保存图',()=>chart.firstChild.toBlob(blob=>downloadBlob('Paira-G-peaks.png',blob))),
      button('导出峰表',()=>csv('Paira-peaks.csv',[[...cols(z),'区间下限 Å','区间上限 Å','峰心拟合值 Å',hasAmplitude(z)?'局部基线 1/Å²':'局部基线（未核实）','局部相对 RMS','Qmax 1/Å','变换窗','网格 Å','原始文件 SHA256',...z.checks.map(k=>k+' 位移绝对值 Å')],
        ...z.rows.map(r=>[r.id,r.r,hasAmplitude(z)?r.height:null,r.fwhm,hasAmplitude(z)?r.area:null,label(r),r.flags.join('、'),...r.span,r.center,hasAmplitude(z)?r.baseline:null,r.fit_rms,z.qmax,z.window,z.step,z.source,...z.checks.map(k=>r.checks[k])])]),'lp-export'));
    bar.append(head,group);
    const chart=el('div',null,'lp-chart'),split=el('div',null,'lp-split');
    const list=el('div',null,'lp-table');
    const headers=el('div',null,'lp-head');
    ['峰位 / Å',hasAmplitude(z)?'峰高 (1/Å²)':'峰高','半高宽 / Å',hasAmplitude(z)?'面积 (1/Å)':'面积','判断'].forEach(s=>headers.append(el('span',s)));
    list.append(headers);
    const note=el('div',null,'lp-note');note.setAttribute('aria-live','polite');
    function paint(){
      chart.replaceChildren(draw(z,marker && !marker.peak?{r:marker.r,span:[marker.r,marker.r]}:focus,full,root.clientWidth<590,marker));
      if(!focus){list.querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed','false'));return;}
      list.querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',String(Number(b.dataset.peak)===focus.id)));
      note.replaceChildren(el('strong',distance(focus)+' Å　'+label(focus)));
      note.append(el('p',focus.flags.join('。')||'可用单高斯近似。已做的扰动检查中，峰位变化较小。'));
      const shifts=Object.entries(focus.checks).map(([k,v])=>k+' '+(v==null?'未匹配':num(v)+' Å'));
      if(shifts.length)note.append(el('p','峰位变化量　'+shifts.join(' · ')));
      if(focus.fit_range && focus.fwhm!=null)note.append(el('p','拟合区间 '+focus.fit_range.map(t=>num(t,2)).join('–')+' Å'+(hasAmplitude(z)?'，表观面积已扣局部基线。':'。')));
      if(hasAmplitude(z) && z.model?.partials?.length){
        const m=z.model;
        if(at(focus)>=m.r_grid[0] && at(focus)<=m.r_grid.at(-1)){
          const j=m.r_grid.reduce((best,x,i)=>Math.abs(x-at(focus))<Math.abs(m.r_grid[best]-at(focus))?i:best,0);
          note.append(el('p','模型分波 · '+num(m.r_grid[j])+' Å　'+m.partials.map(t=>t.pair+' '+num(t.y[j],2)).join('，')+' 1/Å²'));
        }
      }
    }
    for(const r of z.rows) {
      const b=button(null,()=>{focus=r;marker=null;paint();panel?.showPeak(r.id)});b.className='lp-row';b.dataset.peak=r.id;
      cells(z,r).slice(1,6).forEach(v=>b.append(el('span',v)));
      list.append(b);
    }
    split.append(list,note);
    split.hidden=!z.rows.length;
    if(z.boundary)root.append(componentsCard(z.boundary));
    const j=z.model?.review?.joint;
    if(j)root.append(jointCard(j));
    if(z.model?.review?.multi){
      const comp=componentsCard(z.model.review.multi);
      if(j)comp.querySelector('h2').textContent='初筛 · 固定组分模板';
      root.append(comp);
    }
    if(z.model?.review)root.append(modelCard(z.model.review));
    if(z.model?.attribution?.parameter_check)root.append(metaCard(z.model.attribution.parameter_check));
    if(z.coordinate_fit)root.append(siteCard(z.coordinate_fit,z.coordinate_sites));
    if(z.short_fit && hasAmplitude(z))root.append(shortCard(z.short_fit));
    root.append(bar);
    if(caution(z))root.append(el('p',caution(z),'lp-model'));
    root.append(chart);
    if(hasAmplitude(z) && z.model?.attribution?.peaks){
      panel=pairPanel(z,(id,s)=>{marker=s;focus=z.rows.find(v=>v.id===id);note.replaceChildren();paint();if(!focus && s)note.append(el('strong',s.pair+'  '+num(s.r)+' Å'),el('p',shLabel[s.status]+'。虚线标记模型距离。'));});
      if(z.model.attribution.width_choice) root.append(widthCard(z.model.attribution.width_choice));
      if(z.model.attribution.adaptation && (!z.model.attribution.width_choice || z.model.attribution.adaptation.accepted)) root.append(adapted(z.model.attribution.adaptation));
      root.append(panel.box);
      panel.start();
    }else if(z.model && hasAmplitude(z)){
      root.append(el('p','峰归属暂不可用。'+(z.model.attribution?.reason||z.model.note),'lp-model'));
    }
    root.append(split);
    if(z.model && hasAmplitude(z)) {
      const m=z.model,s=modelText(m);
      if(s)root.append(el('p',(m.attribution?.proxy?'代理结构，不能确认样品占位。':'')+s,'lp-model'));
      if(m.partials?.length>1){
        const more=el('details'); more.append(el('summary','查看模型的元素对分波'));
        for(const fig of pairFigures(m)){const img=el('img');img.src=fig.src;img.alt=fig.title;more.append(img);}
        more.append(button('导出模型分波',()=>csv('Paira-model-pairs.csv',[['r / Å',...m.partials.map(p=>p.pair+' (1/Å²)')],...m.r_grid.map((r,i)=>[r,...m.partials.map(p=>p.y[i])])])));
        root.append(more);
      }
    }
    const details=el('details');
    details.append(el('summary','读峰参数与限制　·　'+z.limits.map(v=>num(v,2)).join('–')+' Å　·　'+(z.qmax?'Qmax '+num(z.qmax,1)+' 1/Å':'Qmax 未知')));
    for(const msg of [...params(z).map(([k,v])=>k+'　'+v),...z.notes,z.model?.note].filter(Boolean))details.append(el('p',msg));
    root.append(details);paint();
  }
  function params(z) {
    return [['读峰范围 / Å',z.limits.map(v=>num(v)).join('–')],['网格步长 / Å',num(z.step,4)],
      ['Qmax (1/Å)',num(z.qmax)],['窗',z.window??'未记录'],['π / Qmax 参考尺度 / Å',num(z.resolution)],
      ['平滑 σ / Å',num(z.smoothing,4)],[hasAmplitude(z)?'最小显著度 (1/Å²)':'最小显著度（原单位）',num(z.threshold,5)],
      ['扰动对照',z.checks.join('、')],[hasAmplitude(z)?'各距离段 G(r) 标准差 (1/Å²)':'各距离段标准差（原单位）',ranges(z)||'覆盖不足'],
      ['分波重构相对 L2',z.model?.relative_l2?.toExponential(3)??'未核验']];
  }
  function pairFigures(m){
    const imgs=[];
    for(let i=0;i<m.partials.length;i+=5){
      const slice=m.partials.slice(i,i+5);
      const fig=partials({...m,partials:slice});
      if(m.partials.length>5){
        fig.title+='　'+(i+1)+'–'+(i+slice.length)+' / '+m.partials.length;
        fig.caption='分组展示，纵轴分别缩放。需将所有组的分波一起加和。';
      }
      imgs.push(fig);
    }
    return imgs;
  }
  function partials(m){
    return PdfReport.line({title:'精修模型的元素对分波',x:'r / Å',y:'G (1/Å²)',zeroLine:true,
      caption:'异种原子对含两个方向。各分波相加重建模型曲线。',series:m.partials.map(t=>({label:t.pair,points:m.r_grid.map((r,i)=>[r,t.y[i]])}))});
  }
  function stage(z){
    const figures=[{title:'局部结构 · 实测 G(r)',caption:'数字为峰位（Å）。仅标出部分峰，全部候选见峰表。',src:draw(z,null,true).toDataURL('image/png')}];
    if(z.short_fit && hasAmplitude(z))figures.unshift({title:'低 r 拟合检查',caption:shortText(z.short_fit)+' 阴影为局部峰位 ±0.20 Å，沿用精修权重。',src:shortPlot(z.short_fit).toDataURL('image/png')});
    if(hasAmplitude(z) && z.model?.partials?.length>1)figures.push(...pairFigures(z.model));
    const a=hasAmplitude(z)?z.model?.attribution:null;
    const wc=a?.width_choice,mc=z.model?.attribution?.parameter_check;
    if(mc?.accepted)figures.unshift({title:'实验参数复核',caption:conditionText(mc)+' 同一结构上的条件试算，不能代替标定。',src:widthPlot(mc,'参数复算').toDataURL('image/png')});
    if(wc?.accepted)figures.unshift({title:'局部展宽模型',caption:choiceSummary(wc)+' '+caveat(wc),src:widthPlot(wc).toDataURL('image/png')});
    const t=z.model?.review;
    const pts=t?.challenger?.points||t?.phase?.points||t?.width?.points;
    if(z.boundary)figures.unshift({title:'替代信号诊断 · 未精修',caption:multiLines(z.boundary).join(' '),src:widthPlot(z.boundary,'组分试算').toDataURL('image/png')});
    if(t?.multi?.points)figures.unshift({title:'组分分析',caption:multiLines(t.multi).join(' '),src:widthPlot(t.multi,'组分试算').toDataURL('image/png')});
    if(pts)figures.unshift({title:'结构适配',caption:reviewLines(t).join(' '),src:widthPlot({points:pts},t.challenger?'同组成复算':t.phase.points?'双相试算':'调整展宽').toDataURL('image/png')});
    const j=t?.joint;
    if(j?.isolation)figures.unshift({title:'强信号移除后 · 留出残差',caption:'蓝线为移除 '+j.isolation.main+' 和线性基线后的加权残差，绿线为 '+j.isolation.weak+' 的独立分段预测。',src:residualPlot(j).toDataURL('image/png')});
    if(j?.discovery?.preview)figures.unshift({title:'缺失物相检索 · 已知模型残差',caption:discoveryText(j.discovery)+' 增量含已知相变化，不能视为纯相。',src:discoveryPlot(j.discovery).toDataURL('image/png')});
    if(j?.curves)figures.unshift({title:'多物相联合精修',caption:verdict(j)+' · '+phaseLines(j).join(' '),src:phasePlot(j).toDataURL('image/png')});
    return {title:'局部结构与实测峰表' ,figures,findings:[...(j?['多物相联合精修 · '+verdict(j),...phaseLines(j),'以下固定模板和单相归属仅为初筛。']:[]),...(t?.multi?['组分分析 · '+t.multi.title,...multiLines(t.multi),...(t.multi.points?['组分试算 Rw '+pc(t.multi.rw)+' → '+pc(t.multi.trial)+'，分段复核 '+pc(t.multi.cv)]:[])]:[]),...(t?['结构适配 · '+t.title,...reviewLines(t)]:[]),...(z.coordinate_fit?[z.coordinate_fit.title+'。'+z.coordinate_fit.reason,siteInfo(z.coordinate_fit),jointNote(z.coordinate_fit),z.coordinate_fit.interpretation]:[]),summarize(z),caution(z),a?.peaks?resultText(a):a?.reason,conditionText(mc),choiceSummary(wc),(!wc||a?.adaptation?.accepted)?localFitText(a?.adaptation):'',hasAmplitude(z)?modelText(z.model):''].filter(Boolean),
      evidence:[a?.range_note,a?.note,a?.method,...z.notes,z.model?.note].filter(Boolean),parameters:[...params(z),...(t?[['近邻与远段 Rw',pc(t.low)+' / '+pc(t.far)],['比较候选',String(t.phase.tested)],['候选来源',t.phase.best?.name||'—']]:[]),...(wc?.trials?[
       ['展宽候选',topologyNote(wc)],['试算模型',widths(wc.options)],['局部尺度',num(wc.scale,4)],['采用状态',wc.reason],
       ['分段复核',(wc.checks||[]).map(q=>num(q.lo,2)+'–'+num(q.hi,2)+' Å '+pc(q.before)+' → '+pc(q.after)).join(' / ')||'未进入复核']
       ]:[]),...(a?.peaks?[
       ['核查范围 / Å',a.domain.map(v=>num(v)).join('–')],['峰位匹配容差 / Å',num(a.tolerance,4)],
       ['模型来源 SHA256',a.model_sha256],['判读规则','整体或局部误差超过 35% 时常规判据转复核。5 Å 内另检三种局部取窗、两翼互检、竞争距离和移除主项，按所给结构单独判断。']]:[])],
      tables:[...(j?phaseTables(j):[]),...(evidenceRows(mc).length?[{title:'逐峰条件复核',columns:stabilityCols,rows:evidenceRows(mc)}]:[]),...(mc?.rows?[{title:'实验参数假设比较',columns:ccCols,rows:choiceRows(mc)},{title:'分段复核',columns:['留出区间 / Å','参考 Rw','预测 Rw'],rows:mc.folds.map(u=>[num(u.lo,2)+'–'+num(u.hi,2),pc(u.before),pc(u.after)])}]:[]),...(wc?.trials?[{title:'候选展宽比较',columns:['模型组内最佳试算','短程 Rw'],rows:Object.values(wc.families).map(q=>[widths(q.options),pc(q.rw)])}]:[]),...siteTables(z.coordinate_fit),...pairTables(z),{title:'实测峰表',columns:cols(z),rows:z.rows.map(r=>cells(z,r))},
        {title:'扰动后峰位变化绝对值 / Å（空白表示未匹配）',columns:['编号',...z.checks],rows:z.rows.map(r=>[r.id,...z.checks.map(k=>num(r.checks[k],4))])}]};
  }
  return {show,stage,choose,dock,compatible,diagnose(m){
    if(!m?.boundary)return;
    root.hidden=false;
    root.replaceChildren(componentsCard(m));
  }};
})();
