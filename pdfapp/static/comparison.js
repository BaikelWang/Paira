/* Independent G(r) comparisons, with a separate sequence handoff. */
const ComparePDF=(()=>{
  const root=document.getElementById('compare-pdf');
  const palette=['#175a51','#b45120','#3c619b','#814877','#967028','#35737d','#8a4630','#6979ad','#7d6753','#51458b','#686a32','#554b50'];
  let currentSet=null,pending=false;
  const el=(tag,cls='',value)=>{const n=document.createElement(tag);if(cls)n.className=cls;if(value!=null)n.textContent=value;return n;};
  function btn(label,act,id='',cls='secondary'){
    const n=el('button',cls,label);n.type='button';if(id)n.id=id;n.onclick=act;return n;
  }
  function select(items,idx,id,cb){
    const box=el('select');box.id=id;box.setAttribute('aria-label',id==='cp-reference'?'参照样品':'对比样品');
    for(const [key,label] of items){const o=el('option','',label);o.value=String(key);box.append(o);}
    box.value=String(idx);box.onchange=()=>cb(Number(box.value));return box;
  }
  function field(label,input){const f=el('label','cp-field');f.append(el('span','',label),input);return f;}
  const num=(v,n=3)=>Number.isFinite(v)?v.toFixed(n):'—';
  const signed=v=>Number.isFinite(v)?(v>=.0005?'+':'')+num(Math.abs(v)<.0005?0:v):'—';
  const color=(i,ref)=>palette[i===ref?0:(i<ref?i+1:i)];
  const position=(vals,spans)=>vals.map((v,i)=>v==null?spans[i].map(x=>num(x,2)).join('–'):num(v)).join(' / ')||'—';
  const status=e=>{
    const map={split:'可能分裂',merge:'可能合并',group:'未分辨',ambiguous:'对应不明',lost:'未再检出',added:'新检出'};
    if(e.kind!=='match')return map[e.kind]||'待核对';
    const list=[];
    if(e.trend==='right')list.push('右移');
    if(e.trend==='left')list.push('左移');
    if(e.width_trend==='broader')list.push('展宽');
    if(e.width_trend==='narrower')list.push('变窄');
    return list.length?list.join(' · '):'未超筛查限';
  };
  const points=e=>[...e.r0,...e.r1].filter(Number.isFinite);
  const center=e=>{const pts=points(e);return pts.length?pts.reduce((a,b)=>a+b,0)/pts.length:(e.span0[0]||e.span1[0])[0];};
  // Describe observable maxima, never infer a bond or a phase from them.
  function peakValues(r,p,e){
    const side=(i,ids,k)=>ids.map(id=>num(r.samples[i].peaks.find(v=>v.id===id)?.[k])).join(' / ')||'—';
    return ['height','fwhm'].flatMap(key=>[side(r.reference,e.left,key),side(p.target,e.right,key)]);
  }
  const referenceTrail=(r,h)=>h.map(i=>r.samples[i].name).join(' → ');
  function describeChanges(r,p){
    const matched=p.events.filter(e=>e.kind==='match');
    if(!matched.length)return '没有足够清楚的峰可用于逐一对比。';
    const moves=matched.filter(e=>e.trend!=='stable');
    const lines=[];
    if(moves.length>=2){
      const right=moves.filter(e=>e.trend==='right').length;
      if(!right||right===moves.length){
        const range=moves.map(e=>e.r0[0]);
        lines.push('在 '+num(Math.min(...range),2)+'–'+num(Math.max(...range),2)+' Å 内，超限峰都向'+(right?'较大':'较小')+'间距移动。');
      }else lines.push('有些峰左移，有些峰右移，需分区检查。');
    }
    let flips=0;
    for(let i=1;i<p.events.length;i++){
      const a=p.events[i-1],b=p.events[i];
      if(a.kind!=='match'||b.kind!=='match')continue;
      const h=(j,ids)=>r.samples[j].peaks.find(v=>v.id===ids[0])?.height;
      const u=h(r.reference,a.left)-h(r.reference,b.left),v=h(p.target,a.right)-h(p.target,b.right);
      if(u*v<0 && Math.min(Math.abs(u),Math.abs(v))>=.001)flips++;
    }
    if(flips)lines.push(flips+' 对相邻峰的高低顺序互换。');
    if(!lines.length&&!moves.length)lines.push('匹配峰的位置均在筛查限内。');
    return lines.join('')+'仅比较可见峰顶，重叠成分需另行分峰。';
  }
  const headline=(p)=>{
    const c=p.counts;
    if(!p.difference.length)return '暂不做差。'+p.issues.join(' ');
    if(!p.events.length)return p.issues.join(' ')||'共同区间内没有可对应的峰。';
    const summary=['参照 '+c.left+' 处，逐一对应 '+c.match+' 处'];
    if(c.shift){
      const shifts=p.events.filter(e=>e.kind==='match'&&['right','left'].includes(e.trend));
      const left=shifts.filter(e=>e.trend==='left').length;
      const biggest=shifts.slice().sort((a,b)=>Math.abs(b.delta)-Math.abs(a.delta))[0];
      summary.push('超限峰左移 '+left+' 处、右移 '+(shifts.length-left)+' 处');
      if(biggest)summary.push('最大位移 '+num(biggest.r0[0])+' → '+num(biggest.r1[0])+' Å（'+signed(biggest.delta)+' Å）');
    }
    else if(c.match)summary.push('匹配峰未见超过筛查限的位移');
    if(c.width)summary.push(c.width+' 处宽度变化');
    if(c.split+c.merge)summary.push(c.split+c.merge+' 处可能分裂或合并');
    if(c.unmatched_left||c.unmatched_right)summary.push('未逐一对应 '+c.unmatched_left+' / '+c.unmatched_right+' 处（参照 / 对比）');
    return '候选对应，需复核。'+summary.join('，')+'。';
  };
  const values=e=>[position(e.r0,e.span0),position(e.r1,e.span1),signed(e.delta),num(e.threshold),signed(e.delta_width),status(e),e.review?'需核对':'候选',e.note];
  const extra=['参照峰高','对比峰高','参照半高宽 / Å','对比半高宽 / Å'];
  const cols=['参照 r / Å','对比 r / Å','位移 / Å','筛查限 / Å','宽度差 / Å','观测变化','状态','说明'];
  function csv(name,rows){
    const safe=x=>{let s=String(x??'');if(/^\s*[=+\-@]/.test(s)&&!Number.isFinite(Number(s)))s="'"+s;return '"'+s.replace(/"/g,'""')+'"';};
    downloadText(name,'\uFEFF'+rows.map(r=>r.map(safe).join(',')).join('\r\n'),'text/csv;charset=utf-8');
  }
  function download(r,kind){
    const ref=r.samples[r.reference].name;
    const rows=kind==='events'?[['参照','样品',...cols,...extra,'参照峰编号','目标峰编号','原始位移 Å','条件说明']]:
      [['参照','样品','r / Å','对比减参照（输入幅值）','网格','条件说明']];
    for(const p of r.pairs){
      const info=p.issues.join(' '),s=r.samples[p.target].name;
      if(kind==='events'){
        for(const e of p.events)rows.push([ref,s,...values(e),...peakValues(r,p,e),e.left.join('/'),e.right.join('/'),e.delta,info]);
        if(!p.events.length)rows.push([ref,s,...Array(15).fill(''),info]);
      }else for(const [x,y] of p.difference)rows.push([ref,s,x,y,p.grid,info]);
    }
    csv(kind==='events'?'Paira-peak-changes.csv':'Paira-delta-G.csv',rows);
  }
  function plot(r,target,all,zoom=null,mobile=false){
    const ref=r.reference,chosen=r.pairs.find(p=>p.target===target);
    const canvas=el('canvas','cp-canvas');
    const w=mobile?490:1030,h=mobile?460:392;
    canvas.width=w*2;canvas.height=h*2;
    const ctx=canvas.getContext('2d');ctx.scale(2,2);ctx.fillStyle='#fffefb';ctx.fillRect(0,0,w,h);
    const left=mobile?63:71,right=w-23,top=37,bottom=h-49,middle=top+(bottom-top)*.56;
    const series=r.samples.map((s,i)=>({i,data:s.profile})).filter(s=>all||s.i===ref||s.i===target);
    let lo=Math.min(...series.map(v=>v.data[0][0])),hi=Math.max(...series.map(v=>v.data.at(-1)[0]));
    if(zoom!=null){lo=Math.max(lo,zoom-.75);hi=Math.min(hi,zoom+.75);}
    const px=x=>left+(x-lo)/(hi-lo)*(right-left);
    const makeLine=(x0,y0,x1,y1,c,width=1)=>{ctx.beginPath();ctx.strokeStyle=c;ctx.lineWidth=width;ctx.moveTo(x0,y0);ctx.lineTo(x1,y1);ctx.stroke();};
    const text=(x,y,str,align='left',color='#696757',bold=false)=>{
      ctx.font=(bold?'bold ':'')+(mobile?17:14)+'px sans-serif';ctx.fillStyle=color;ctx.textAlign=align;ctx.fillText(str,x,y);
    };
    const spacing=(hi-lo)/(mobile?4.5:10),unit=10**Math.floor(Math.log10(spacing));
    const tick=unit*[1,2,2.5,5,10].find(t=>t*unit>=spacing);
    const first=Math.ceil(lo/tick-1e-9);
    for(let j=first;j<=Math.floor(hi/tick+1e-9);j++){
      const x=tick*j;
      const X=px(x);
      makeLine(X,top,X,bottom,'#eee9df');text(X,bottom+21,String(+x.toFixed(Math.max(2,1-Math.floor(Math.log10(tick))))),'center');
    }
    text((left+right)/2,h-5,'原子间距 r  /  Å','center');
    function draw(lines,y1,y2,title,diff){
      text(12,y1-15,title,'left','#3c443f',true);
      let min=0,max=0;
      for(const z of lines)for(const [x,y] of z.data)if(x>=lo&&x<=hi){min=Math.min(min,y);max=Math.max(max,y);}
      if(max===min){max=1;min=-1;}
      if(diff){max=Math.max(Math.abs(min),max);min=-max;}
      const py=y=>y2-(y-min)/(max-min)*(y2-y1);
      for(const t of [min,(max+min)/2,max]){
        makeLine(left,py(t),right,py(t),'#ece8de');text(left-8,py(t)+5,String(+t.toPrecision(3)),'right');
      }
      makeLine(left,py(0),right,py(0),'#c7c2b5');
      ctx.save();ctx.beginPath();ctx.rect(left-1,y1-3,right-left+2,y2-y1+6);ctx.clip();
      for(const z of [...lines].sort((a,b)=>(a.i===target)-(b.i===target))){
        ctx.strokeStyle=color(z.i,ref);ctx.lineWidth=z.i===target?2.3:z.i===ref?2:1.5;
        ctx.globalAlpha=z.i===target?.95:z.i===ref?.93:.6;
        if(!diff&&z.i===ref)ctx.setLineDash([6,3]);else ctx.setLineDash([]);
        ctx.beginPath();let started=false;
        for(const [x,y]of z.data)if(x>=lo&&x<=hi){
          if(started)ctx.lineTo(px(x),py(y));else ctx.moveTo(px(x),py(y));
          started=true;
        }
        ctx.stroke();
      }
      ctx.restore();
      if(zoom!=null)makeLine(px(zoom),y1,px(zoom),y2,'#c19756',1.25);
      if(!diff){
        const refRows=r.samples[ref].peaks.filter(a=>a.r!=null&&a.r>=lo&&a.r<=hi).sort((a,b)=>b.prominence-a.prominence);
        const labels=[];
        for(const v of refRows){
          const x=px(v.r),y=py(v.height);if(y>y2||y<y1)continue;
          if(labels.some(t=>Math.abs(x-t[0])<58&&Math.abs(y-t[1])<21))continue;
          if(labels.length>(mobile?4:9))break;
          labels.push([x,y]);ctx.beginPath();ctx.fillStyle='#175a51';ctx.arc(x,y,2.8,0,Math.PI*2);ctx.fill();
          text(x,y-8,num(v.r,2),'center','#174d40',true);
        }
      }
    }
    draw(series,top,middle,'实测叠图  ·  G(r)   /   原幅值',false);
    const ds=r.pairs.filter(p=>(all||p.target===target)&&p.difference.length).map(p=>({i:p.target,data:p.difference}));
    if(ds.length)draw(ds,middle+50,bottom,'差谱  ·  对比样减参照样',true);
    else text((left+right)/2,middle+70,'没有可计算的共同差谱','center');
    canvas.setAttribute('aria-label','实测叠图和差谱，虚线为参照样');
    canvas.onclick=evt=>{
      const box=canvas.getBoundingClientRect(),position=lo+((evt.clientX-box.left)*w/box.width-left)/(right-left)*(hi-lo);
      const e=chosen.events.slice().sort((a,b)=>Math.abs(center(a)-position)-Math.abs(center(b)-position))[0];
      if(e&&Math.abs(center(e)-position)<(hi-lo)*.05){
        const row=root.querySelector('[data-cp-row="'+chosen.events.indexOf(e)+'"]');
        row?.click();row?.scrollIntoView({block:'nearest'});
      }
    };
    return canvas;
  }
  const gridText=p=>p.limits?p.limits.map(x=>num(x,2)).join('–')+' Å · '+(p.grid==='linear'?'仅交集内线性插值':'共同实测网格'):'不可做差';
  function recipe(s){
    const c=s.conditions;
    return [c.probe||'探针待核',c.composition||'',c.quantity||'定义待核',c.signal_unit?'1/Å²':'幅值单位待核',
      'Q '+num(c.qmin,2)+'–'+num(c.qmax,2)+' 1/Å',c.window||'窗待核','Δr '+num(s.step,4)+' Å',...s.notes].filter(Boolean).join(' · ');
  }
  const warning='自动对应供复核。未校准幅值或组成不明时，峰高仅供查看。位移描述峰顶的变化。重叠、热运动和处理条件都可能改变峰形，不能直接确认键长、配位或相变。';
  const kindName=m=>m.kind==='finite'?'有限 Q 分峰':m.kind==='shoulder'?'分峰中心':'弱峰峰顶';
  const direction=m=>({right:'疑似右移',left:'疑似左移',stable:'未超筛查限'})[m.trend];
  const scanLabel=m=>kindName(m)+'　'+num(m.r0)+' → '+num(m.r1)+' Å';
  const checkText=m=>m.kind==='finite'?'按实测 Q 范围模拟截断振荡。换窗位移 '+m.span.map(x=>signed(x)).join(' 至 ')+' Å。':m.kind==='shoulder'?'取两曲线共用的局部范围，对比非对称单峰和双高斯。换窗位移 '+m.span.map(x=>signed(x)).join(' 至 ')+' Å。':'在两种平滑尺度下都能找到局部极大值。平滑敏感区间 '+m.span.map(x=>signed(x)).join(' 至 ')+' Å。';
  const scope='补充对应需复核。峰形和噪声也会造成表观位移。敏感范围仅反映换窗或平滑的影响，不能替代重复测量。';
  function diagram(r,p,m){
    const a=r.samples[r.reference],b=r.samples[p.target];
    const canvas=el('canvas','cpp-plot');
    const w=920,h=224;
    canvas.width=2*w;canvas.height=2*h;
    const g=canvas.getContext('2d');g.scale(2,2);
    g.fillStyle='#fffeFA';g.fillRect(0,0,w,h);
    [[a,m.r0,m.reference_fit,'#145f54','参照'],[b,m.r1,m.target_fit,'#b75024','对比']].forEach(([s,pos,f,c,title],j)=>{
      const left=54+j*460,right=437+j*460;
      const lo=f?f.interval[0]:Math.min(m.r0,m.r1)-.4,hi=f?f.interval[1]:Math.max(m.r0,m.r1)+.4;
      const data=s.profile.filter(q=>q[0]>=lo&&q[0]<=hi);
      const x=t=>left+(t-lo)/(hi-lo)*(right-left);
      const ts=Array.from({length:221},(_,i)=>lo+(hi-lo)*i/220);
      const base=t=>f.intercept+f.slope*(t-f.origin);
      const part=(k,t)=>{
        if(!f.knots)return f.heights[k]*Math.exp(-.5*((t-f.centers[k])/f.sigma[k])**2);
        let sum=0,norm=0;
        for(let i=0;i<f.knots;i++){
          const q=f.qmax*(f.qratio+(1-f.qratio)*(i+.5)/f.knots);
          const weight=Math.exp(-.5*(f.sigma[k]*q)**2);
          sum+=weight*Math.cos(q*(t-f.centers[k]));norm+=weight;
        }
        return f.heights[k]*sum/norm;
      };
      const paths=f?[ts.map(t=>[t,base(t)]),ts.map(t=>[t,base(t)+part(1-m.component,t)]),
        ts.map(t=>[t,base(t)+part(m.component,t)]),ts.map(t=>[t,base(t)+part(0,t)+part(1,t)])]:[];
      let min=Infinity,max=-Infinity;
      for(const line of [data,...paths])for(const v of line){min=Math.min(min,v[1]);max=Math.max(max,v[1]);}
      const y=v=>177-132*(v-min)/Math.max(max-min,1e-80);
      const text=(X,Y,t,fill='#5e675f',align='center',font='13px sans-serif')=>{g.textAlign=align;g.fillStyle=fill;g.font=font;g.fillText(t,X,Y);};
      const draw=(points,stroke,width,dash=[])=>{
        g.beginPath();points.forEach(([xx,yy],i)=>i?g.lineTo(xx,yy):g.moveTo(xx,yy));
        g.strokeStyle=stroke;g.lineWidth=width;g.setLineDash(dash);g.stroke();g.setLineDash([]);
      };
      const line=(d,...args)=>draw(d.map(v=>[x(v[0]),y(v[1])]),...args);
      text(left,23,title+'   '+num(pos)+' Å',c,'left','bold 16px sans-serif');
      text(right,23,f?'双峰 / 单峰残差  '+num(f.relative_rms,2):'观测峰顶','#676d64','right');
      for(let i=0;i<=2;i++){const v=min+i*(max-min)/2;draw([[left,y(v)],[right,y(v)]],'#ebe8de',1);text(left-6,y(v)+4,Number(v.toPrecision(3)).toString(),'#68685f','right');}
      for(let i=0;i<=4;i++){const t=lo+i*(hi-lo)/4;text(x(t),198,num(t,2));}
      text((left+right)/2,219,'r  /  Å');
      if(f){
        g.beginPath();for(const t of ts)g.lineTo(x(t),y(base(t)+part(m.component,t)));
        for(const t of [...ts].reverse())g.lineTo(x(t),y(base(t)));
        g.closePath();g.fillStyle=c+'1c';g.fill();
        line(paths[0],'#99998c',1,[4,4]);line(paths[1],'#99998c',1.5);
        line(paths[2],c,2);line(paths[3],c,2.3,[6,4]);
      }
      line(data,'#263b44',1.8);
      draw([[x(pos),34],[x(pos),180]],c,1.1,[3,4]);
    });
    canvas.setAttribute('aria-label',scanLabel(m));
    return canvas;
  }
  const subcols=['候选读数','参照 / Å','对比 / Å','位移 / Å','筛查限 / Å','方向','敏感范围 / Å'];
  const subvalues=m=>[kindName(m),num(m.r0),num(m.r1),signed(m.delta),num(m.threshold),direction(m),m.span.map(signed).join(' 至 ')];
  const subcaption=m=>m.kind==='weak'?'深线为实测 G(r)，竖线为弱峰峰顶。':'深线为实测 G(r)，彩色虚线为总拟合，色块为所选分量，灰线为相邻分量。左右独立纵轴。';
  function subcsv(r){
    const output=[['参照','样品',...subcols,'完整位移 / Å','参照窗口 / Å','对比窗口 / Å','参照残差比','对比残差比','条件']];
    for(const p of r.pairs){
      const info=[...p.issues,...p.supplement.notes,scope].join(' '),names=[r.samples[r.reference].name,r.samples[p.target].name];
      if(!p.supplement.rows.length)output.push([...names,...Array(12).fill(''),info]);
      for(const m of p.supplement.rows)output.push([...names,...subvalues(m),m.delta,m.reference_fit?.interval.join('–'),m.target_fit?.interval.join('–'),m.reference_fit?.relative_rms,m.target_fit?.relative_rms,info]);
    }
    csv('Paira-分峰与弱峰.csv',output);
  }
  function reviewPanel(box,r,p){
    const {rows,notes}=p.supplement;
    box.replaceChildren();
    const bar=el('div','cpp-bar'),text=el('strong','',rows.length?'分峰与弱峰　'+rows.length+' 处候选 · 需复核':'分峰与弱峰');
    bar.append(text);box.append(bar);
    if(rows.length){
      const picker=el('select','cpp-picker');
      picker.id='cpp-pick';picker.setAttribute('aria-label','补充对应位置');
      rows.forEach((m,k)=>{const o=el('option','',scanLabel(m));o.value=k;picker.append(o);});
      bar.append(picker);
      const view=el('div','cpp-view');box.append(view);
      function updateView(){
        const m=rows[Number(picker.value)];
        const caption=el('div','cpp-trend');
        caption.append(el('strong','',direction(m)+'　'+signed(m.delta)+' Å'),el('span','','筛查限 '+num(m.threshold)+' Å　'+checkText(m)));
        const chart=el('div','cpp-scroll');chart.append(diagram(r,p,m));
        view.replaceChildren(caption,chart,el('p','cp-caption',subcaption(m)+' '+notes.join(' ')+' '+scope));
      }
      picker.onchange=updateView;updateView();
    }else box.append(el('p','cp-caption',notes.join(' ')));
    if(r.pairs.some(q=>q.supplement.rows.length))bar.append(btn('分峰 CSV',()=>subcsv(r),'cpp-csv'));
    const detail=el('details','cpp-explain');detail.append(el('summary','','如何判断 · 复核记录'));
    detail.append(el('p','cp-caption',scope+' 只保留两端都通过形状、信号强度和稳定性检查的补充对应。已知矩形截断范围时，另在强峰附近检查有限 Q 造成的旁瓣。窗口半径按 π/Qmax 扰动。残差比越小，双峰相对单峰的拟合改善越大。'));
    for(const s of [r.samples[r.reference],r.samples[p.target]]){
      const z=s.secondary;
      const why=Object.entries(z.discard).map(([k,v])=>k+' '+v).join('，');
      detail.append(el('p','cp-caption',s.name+'　'+(z.skip||('双峰检验 '+z.examined+' 组，初筛保留 '+z.fits.length+' 组，有限 Q 候选 '+z.finite.length+' 组，弱峰候选 '+z.weak.length+' 处。'+why))));
    }
    box.append(detail);
  }


  function report(r,history){
    const ref=r.samples[r.reference].name;
    return {title:'Paira 多样品结构对比',downloadName:'Paira-多样品对比',meta:[['参照样',ref],['版本',r.app_version],
      ['方法',r.method],['重复性下限',num(r.settings.repeat_limit)+' Å'],['读峰范围',r.settings.low+'–'+r.settings.high+' Å']],
      summary:[warning,scope,'参照变更　'+referenceTrail(r,history),'峰位筛查限取 0.01 Å、1.5 个较粗网格间隔、0.12π/Qmax、平滑敏感性和用户重复性下限中的最大值。'],
      stages:[{title:'样品及条件',tables:[{title:'实际输入',columns:['文件','参数','SHA-256'],rows:r.samples.map(s=>[s.name,recipe(s),s.sha256])}]},
      ...r.pairs.map(p=>({title:r.samples[p.target].name+' 对比 '+ref,findings:[headline(p),describeChanges(r,p),gridText(p)],
        figures:[{title:'叠图与差谱',src:plot(r,p.target,false).toDataURL('image/png'),caption:'绿色虚线为参照。仅对共同区间计算差谱，未做平移或倍率拟合。'},...p.supplement.rows.map(m=>({title:scanLabel(m),src:diagram(r,p,m).toDataURL('image/png'),caption:subcaption(m)}))],
        evidence:[...p.issues,...p.supplement.notes,...p.supplement.rows.map(m=>scanLabel(m)+'　'+checkText(m)),warning],
        tables:[...(p.supplement.rows.length?[{title:'分峰与弱峰 · 候选对应需复核',columns:subcols,rows:p.supplement.rows.map(subvalues)}]:[]),{title:'逐峰对应与变化',columns:cols,rows:p.events.length?p.events.map(e=>[...values(e).slice(0,7),values(e)[7]+' 峰高 '+peakValues(r,p,e).slice(0,2).join(' → ')+'，半高宽 '+peakValues(r,p,e).slice(2).join(' → ')+' Å。']):[['—','—','—','—','—','未做对应','需核对',p.issues.join(' ')||'无候选峰']]}]}))]};
  }
  function render(){
    const state=currentSet;if(!state)return;
    const {r,cfg}=state,ref=r.reference,samples=r.samples,targets=r.pairs.map(p=>p.target);
    root.replaceChildren();root.hidden=false;document.body.classList.add('cp-open');
    const title=el('div','cp-title'),left=el('div');
    left.append(el('p','kicker','PAIR COMPARISON   /   '+samples.length+' 份样品'),el('h2','','多样品结构对比'));
    const actions=el('div','button-row');title.append(left,actions);
    const chart=el('div','cp-plot'),legend=el('div','cp-legend'),summary=el('div','cp-reading');
    const table=el('div','cp-scroll'),note=el('div','cp-caption'),targetTools=el('div','cp-tools');
    let all=true,zoom=null,selected=null;
    const redraw=()=>{chart.replaceChildren(plot(r,state.target,all,zoom,root.clientWidth<600));};
    const exportPNG=btn('保存图',()=>{
      const c=plot(r,state.target,all,zoom),pic=el('canvas'),shown=samples.map((s,i)=>[s,i]).filter(([s,i])=>all||i===state.target||i===ref);
      pic.width=c.width;pic.height=c.height+56*Math.ceil(shown.length/3)+32;
      const g=pic.getContext('2d');g.fillStyle='#fffefb';g.fillRect(0,0,pic.width,pic.height);g.drawImage(c,0,0);
      g.font='28px sans-serif';shown.forEach(([s,i],k)=>{
        g.fillStyle=color(i,ref);g.fillText((i===ref?'参照 · ':'')+s.name,36+k%3*674,c.height+44+Math.floor(k/3)*56,630);
      });
      pic.toBlob(blob=>downloadBlob('Paira-叠图与差谱.png',blob));
    },'cp-image');
    const delta=btn('差谱 CSV',()=>download(r,'delta'),'cp-delta');
    delta.disabled=!r.pairs.some(p=>p.difference.length);
    actions.append(exportPNG,delta,btn('逐峰变化 CSV',()=>download(r,'events'),'cp-csv'));
    const options=samples.map((s,i)=>[i,s.name]);
    const pickRef=select(options,ref,'cp-reference',i=>update({...cfg,reference:i}));
    const pick=select(options.filter(([i])=>i!==ref),state.target,'cp-target',i=>{state.target=i;refresh();});
    const group=btn('仅看这两条',()=>{all=!all;group.textContent=all?'仅看这两条':'显示全部';refresh();},'cp-group');
    group.hidden=samples.length===2;
    const reset=btn('恢复全图',()=>{zoom=null;selected=null;refresh();},'cp-reset');
    targetTools.append(field('参照样',pickRef),field('对比样',pick),group,reset);
    const controls=el('details','cp-advanced');
    controls.append(el('summary','','高级参数与实际测量条件'));
    const config=el('form','cp-form'),fields={};
    for(const [k,label,placeholder]of [['low','读峰下限 / Å',1],['high','上限 / Å',20],['repeat_limit','重复性下限 / Å',0],['qmin','补充 Qmin','自动'],['qmax','补充 Qmax','自动']]){
      const input=el('input');input.type='number';input.min='0';input.step='any';input.placeholder=placeholder;
      input.value=cfg[k]??'';input.id='cp-'+k;fields[k]=input;config.append(field(label,input));
    }
    const win=el('select');for(const [key,label]of [['','沿用原记录'],['none','无附加窗'],['lorch','Lorch']]){
      const o=el('option','',label);o.value=key;win.append(o);}
    win.value=cfg.window||'';win.id='cp-window';
    const apply=el('button','primary','应用并重算');apply.type='submit';apply.id='cp-apply';
    config.append(field('补充变换窗',win),apply);controls.append(el('p','cp-history','参照变更　'+referenceTrail(r,state.history)),config,el('p','','Q 的单位为 1/Å。仅按实验记录补齐共同缺项，已记录的数值不可覆盖。'));
    for(const s of samples)controls.append(el('p','',s.name+'　'+recipe(s)));
    config.onsubmit=event=>{
      event.preventDefault();const c={reference:ref};
      for(const [k,n] of Object.entries(fields))if(n.value!=='')c[k]=n.valueAsNumber;
      if(win.value)c.window=win.value;update(c);
    };
    const other=btn('按原位序列分析 ↗',async()=>{
      if(pending||quickRunning||busy)return;
      try{await handoffQuickSequence(state.files.map(f=>new File([f.text],f.name)));}
      catch(e){showError(e.message);}
    },'cp-sequence');
    const foot=el('div','cp-foot');foot.append(controls,other);
    const notice=el('div','cp-error');notice.id='cp-error';notice.setAttribute('role','alert');notice.hidden=true;
    const sub=el('section','cpp-review');sub.id='cpp-review';
    root.append(title,targetTools,legend,chart,summary,sub,table,note,foot,notice);
    function refresh(){
      selected=null;zoom=null;reset.hidden=true;
      const p=r.pairs.find(p=>p.target===state.target);
      pick.value=String(state.target);
      legend.replaceChildren();
      samples.forEach((s,i)=>{
        if(!all && i!==ref && i!==state.target)return;
        const b=btn((i===ref?'参照 · ':'')+s.name,()=>{if(i!==ref){state.target=i;refresh();}},'','cp-swatch cp-i'+(i===ref?0:i<ref?i+1:i));
        b.setAttribute('aria-pressed',String(i===state.target));b.title=s.name;legend.append(b);
      });
      redraw();
      summary.replaceChildren(el('strong','',headline(p)),el('p','',describeChanges(r,p)),el('p','',gridText(p)+(p.issues.length?'　需复核 · '+p.issues.join(' '):'　原坐标、原幅值，未做平移或缩放。')));
      reviewPanel(sub,r,p);
      const head=el('div','cp-head');
      ['参照峰 / Å','对比峰 / Å','位移 / Å','筛查限 / Å','半高宽差 / Å','观测变化','判断'].forEach(c=>head.append(el('span','',c)));
      table.replaceChildren(head);table.hidden=!p.events.length;
      note.textContent=warning;
      for(const [i,e] of p.events.entries()){
        const row=btn(null,()=>{
          selected=i;zoom=center(e);reset.hidden=false;
          for(const n of table.querySelectorAll('button'))n.setAttribute('aria-pressed',String(Number(n.dataset.cpRow)===i));
          const q=peakValues(r,p,e);
          note.textContent='峰高 '+q[0]+' → '+q[1]+'　半高宽 '+q[2]+' → '+q[3]+' Å。'+e.note+' '+warning;redraw();
        },'','cp-row');
        row.dataset.cpRow=i;
        for(const v of values(e).slice(0,7))row.append(el('span','',v));
        row.title=e.note;table.append(row);
      }
    }
    refresh();
    workbenchReportData=null;
    workbenchReport.publish({overview:'多样品对比 · 全部 '+r.pairs.length+' 组差谱及匹配明细',build:()=>report(r,state.history)});
  }
  function clear(){currentSet=null;root.replaceChildren();root.hidden=true;document.body.classList.remove('cp-open');}
  function showError(msg){const box=document.getElementById('cp-error');if(box){box.hidden=false;box.textContent=msg+' 仍显示上一次成功的结果。';}}
  async function run(files,cfg,target,previous=[]){
    const r=await requestApi('/api/compare',{samples:files,config:cfg});
    const history=Array.isArray(previous)?previous.filter(i=>Number.isInteger(i)&&i>=0&&i<files.length).slice(-99):[];
    if(history.at(-1)!==r.reference)history.push(r.reference);
    currentSet={files,r,cfg,history,target:r.pairs.some(p=>p.target===target)?target:r.pairs[0].target};
    const n=r.pairs.filter(p=>p.events.length).length;
    quickSession.message='已对比 '+r.samples.length+' 份样品。'+n+' 组有候选峰对应，点击表中一行可局部放大。';
    quickSession.state=r.pairs.some(p=>p.mode==='blocked')?'review':'done';
    quickStep('compare',quickSession.state);
    render();
  }
  async function update(cfg){
    if(pending||busy||quickRunning||!currentSet)return;
    pending=true;setBusy(true);root.setAttribute('aria-busy','true');
    const previous=currentSet;
    try{await run(previous.files,cfg,previous.target,previous.history);}
    catch(e){currentSet=previous;document.getElementById('cp-reference').value=String(previous.r.reference);showError(e.message);}
    finally{pending=false;root.removeAttribute('aria-busy');setBusy(false);}
  }
  async function start(files,cfg={},target=null,history=[]){
    quickPlan(['compare'],'正在按原始网格读取各样品…');quickStep('compare','active');
    await run(files,cfg,target,history);
  }
  async function save(){
    if(!currentSet||pending)return;
    const {r,files,cfg,target}=currentSet;
    const project={format:'paira-gr-comparison',version:1,engine:r.app_version,samples:files,config:cfg,target,history:currentSet.history};
    project.integrity=await recordDigest(project);
    downloadText('Paira-comparison.json',JSON.stringify(project),'application/json');
  }
  async function restore(body){
    clearWorkbenchReport();
    quickSession={state:'running',message:'重算对比项目',steps:[],views:[],prepared:null,files:body.samples.map(s=>s.name)};
    $('quick-advanced').open=false;showExamples(false);
    $('quick-file-summary').textContent=body.samples.length+' 份曲线 · 保存的对比项目';
    try{await start(body.samples,body.config??{},body.target,body.history);}
    catch(e){quickReview(e.message);renderQuick();throw e;}
  }
  return {start,active:()=>!!currentSet,waiting:()=>pending,save,restore,clear};
})();
