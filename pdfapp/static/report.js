"use strict";

const PdfReport = (() => {
  const colors = ["#126753", "#b34d2d", "#2c60a2", "#694789", "#92702d"];
  const numeral = new Intl.NumberFormat("en-US", {maximumSignificantDigits: 4, useGrouping: false});
  const stylesUrl = "/static/report.css";

  function element(tag, text, className) {
    const el = document.createElement(tag);
    if (text !== undefined) el.textContent = text;
    if (className) el.className = className;
    return el;
  }

  function labeledList(title, content) {
    const section = element("section");
    section.append(element("h3", title));
    const list = element("ul");
    for (const item of content) list.append(element("li", item));
    section.append(list);
    return section;
  }

  function facts(values) {
    const list = element("dl", undefined, "pdf-report-facts");
    for (const [label, value] of values) {
      if (value == null || value === "") continue;
      const row = element("div");
      row.append(element("dt", label), element("dd", String(value)));
      list.append(row);
    }
    return list;
  }

  function tabulate({title, columns, rows}) {
    const section = element("section", undefined, "pdf-report-table-group");
    const table = element("table");
    const heading = table.createTHead().insertRow();
    for (const column of columns) {
      const th = element("th", column);
      th.scope = "col";
      heading.append(th);
    }
    const body = table.createTBody();
    for (const values of rows) {
      const row = body.insertRow();
      for (const value of values) row.insertCell().textContent = value == null ? "—" : String(value);
    }
    const scroll = element("div", undefined, "pdf-report-table");
    scroll.append(table);
    section.append(element("h3", title), scroll);
    return section;
  }

  function render(model) {
    const article = element("article", undefined, "pdf-report");
    const head = element("header", undefined, "pdf-report-heading");
    head.append(element("h1", model.title || "PDF-APP 分析报告"));
    if (model.meta?.length) head.append(facts(model.meta));
    article.append(head);
    if (model.summary?.length) article.append(labeledList("分析结论", model.summary));
    for (const stage of model.stages || []) {
      const section = element("section", undefined, "pdf-report-stage");
      section.append(element("h2", stage.title));
      for (const finding of stage.findings || []) section.append(element("p", finding));
      const figures = element("div", undefined, "pdf-report-figures");
      for (const figure of stage.figures || []) {
        if (!figure?.src || !/^data:image\/(?:png|jpeg);base64,[A-Za-z0-9+/]+=*$/i.test(figure.src)) continue;
        const box = element("figure");
        const image = element("img");
        image.src = figure.src;
        image.alt = figure.title;
        const caption = element("figcaption");
        caption.append(element("strong", figure.title));
        if (figure.caption) caption.append(element("span", figure.caption));
        box.append(image, caption);
        figures.append(box);
      }
      if (figures.childElementCount) section.append(figures);
      if (stage.evidence?.length) section.append(labeledList("判断依据", stage.evidence));
      if (stage.parameters?.length) {
        const details = element("section");
        details.append(element("h3", "实际使用的参数"), facts(stage.parameters));
        section.append(details);
      }
      for (const table of stage.tables || []) {
        if (table.rows?.length) section.append(tabulate(table));
      }
      article.append(section);
    }
    return article;
  }

  function canvas(width, height) {
    const image = element("canvas");
    image.width = width;
    image.height = height;
    const ctx = image.getContext("2d");
    ctx.fillStyle = "#fff";
    ctx.fillRect(0, 0, width, height);
    ctx.font = '17px system-ui, "Microsoft YaHei", sans-serif';
    ctx.lineJoin = "round";
    return {image,ctx,width,height};
  }

  function span(min, max) {
    if (min !== max) return [min,max];
    const delta = Math.abs(min) * .05 || 1;
    return [min-delta,max+delta];
  }

  function line({title, x, y, series, caption, zeroLine = false}) {
    const lines = series.filter(line => line.points?.some(pair =>
      Array.isArray(pair) && Number.isFinite(pair[0]) && Number.isFinite(pair[1])));
    if (!lines.length) return null;
    let xmin=Infinity, xmax=-Infinity, ymin=Infinity, ymax=-Infinity;
    for (const {points} of lines) {
      for (const pair of points) {
        if (!Array.isArray(pair) || !Number.isFinite(pair[0]) || !Number.isFinite(pair[1])) continue;
        xmin=Math.min(xmin,pair[0]); xmax=Math.max(xmax,pair[0]);
        ymin=Math.min(ymin,pair[1]); ymax=Math.max(ymax,pair[1]);
      }
    }
    if (zeroLine) { ymin=Math.min(ymin,0); ymax=Math.max(ymax,0); }
    [xmin,xmax]=span(xmin,xmax);
    [ymin,ymax]=span(ymin,ymax);
    const {image,ctx,width,height}=canvas(1120,388);
    const left=94, right=width-34, top=48, bottom=height-63;
    const px = value => left + (value-xmin)/(xmax-xmin)*(right-left);
    const py = value => bottom - (value-ymin)/(ymax-ymin)*(bottom-top);
    ctx.strokeStyle="#e2e9e4";
    ctx.fillStyle="#36524a";
    ctx.textBaseline="middle";
    for (let i=0;i<=5;i+=1) {
      const xi=left+(right-left)*i/5, yi=bottom-(bottom-top)*i/5;
      ctx.beginPath(); ctx.moveTo(xi,top); ctx.lineTo(xi,bottom);
      ctx.moveTo(left,yi); ctx.lineTo(right,yi); ctx.stroke();
      ctx.textAlign="center";
      ctx.fillText(numeral.format(xmin+(xmax-xmin)*i/5),xi,bottom+19);
      ctx.textAlign="right";
      ctx.fillText(numeral.format(ymin+(ymax-ymin)*i/5),left-8,yi);
    }
    if (zeroLine && ymin<0 && ymax>0) {
      ctx.save(); ctx.strokeStyle="#7e8f87"; ctx.setLineDash([5,4]); ctx.beginPath();
      ctx.moveTo(left,py(0)); ctx.lineTo(right,py(0)); ctx.stroke(); ctx.restore();
    }
    ctx.textAlign="center";
    ctx.fillText(x,(left+right)/2,height-13);
    ctx.save(); ctx.translate(19,(top+bottom)/2); ctx.rotate(-Math.PI/2);
    ctx.fillText(y,0,0); ctx.restore();
    let legendX=left;
    for (const [index, item] of lines.entries()) {
      const pigment=item.color || colors[index%colors.length];
      ctx.strokeStyle=pigment;
      ctx.lineWidth=2;
      ctx.beginPath();
      let started=false;
      for (const pair of item.points) {
        if (!Array.isArray(pair) || !Number.isFinite(pair[0]) || !Number.isFinite(pair[1])) {
          started=false;
          continue;
        }
        if (started) ctx.lineTo(px(pair[0]),py(pair[1]));
        else ctx.moveTo(px(pair[0]),py(pair[1]));
        started=true;
      }
      ctx.stroke();
      if (item.markers) {
        ctx.fillStyle=pigment;
        for (const pair of item.points) {
          if (!Array.isArray(pair) || !Number.isFinite(pair[0]) || !Number.isFinite(pair[1])) continue;
          ctx.beginPath(); ctx.arc(px(pair[0]),py(pair[1]),4,0,2*Math.PI); ctx.fill();
        }
      }
      ctx.beginPath(); ctx.moveTo(legendX,24); ctx.lineTo(legendX+27,24); ctx.stroke();
      ctx.fillStyle="#2b4940"; ctx.textAlign="left";
      ctx.fillText(item.label,legendX+34,24);
      legendX+=ctx.measureText(item.label).width+65;
    }
    return {title,caption,src:image.toDataURL("image/png")};
  }

  function heat({title,r,rows,unit,caption}) {
    if (!r?.length || !rows?.length || !rows.some(row=>row.values?.some(Number.isFinite))) return null;
    const {image,ctx,width,height}=canvas(1120,410);
    const left=109,right=width-34,top=20,bottom=height-94;
    const rowHeight=(bottom-top)/rows.length, cellWidth=(right-left)/r.length;
    let max=0;
    for (const row of rows) {
      for (const value of row.values || []) if (Number.isFinite(value)) max=Math.max(max,Math.abs(value));
    }
    const color = value => {
      if (!Number.isFinite(value)) return "#bac1bd";
      const endpoint=value<0?[42,87,153]:[179,61,41];
      const t=Math.abs(value)/(max || 1);
      return `rgb(${endpoint.map(channel=>Math.round(248+(channel-248)*t)).join(",")})`;
    };
    const labelStep=Math.max(1,Math.ceil(rows.length/10));
    ctx.textAlign="right"; ctx.textBaseline="middle";
    for (const [index, row] of rows.entries()) {
      const y=top+index*rowHeight;
      for (const [column, value] of r.entries()) {
        ctx.fillStyle=color(row.values?.[column]);
        ctx.fillRect(left+column*cellWidth,y,cellWidth+.2,rowHeight+.2);
      }
      if (index%labelStep===0 || index===rows.length-1) {
        ctx.fillStyle="#36524a";
        ctx.fillText(row.label,left-10,y+rowHeight/2,left-13);
      }
    }
    ctx.fillStyle="#36524a"; ctx.textAlign="center";
    for (let tick=0;tick<=5;tick+=1) {
      const i=Math.round((r.length-1)*tick/5);
      ctx.fillText(numeral.format(r[i]),left+(right-left)*tick/5,bottom+22);
    }
    ctx.fillText("r (Å)",(left+right)/2,bottom+46);
    ctx.textAlign="left";
    const gradient=ctx.createLinearGradient(left,0,left+74,0);
    gradient.addColorStop(0,color(-max)); gradient.addColorStop(.5,color(0)); gradient.addColorStop(1,color(max));
    ctx.fillStyle=gradient; ctx.fillRect(left,height-25,74,9);
    ctx.fillStyle="#36524a";
    ctx.fillText(`−${numeral.format(max)} 至 +${numeral.format(max)} ${unit || ""} · 灰色表示缺帧或无数据`,left+87,height-20);
    return {title,caption,src:image.toDataURL("image/png")};
  }

  function exportHtml(model) {
    let sheet = "";
    try {
      const loaded = [...document.styleSheets].find(style=>style.href && new URL(style.href).pathname===stylesUrl);
      if (loaded) sheet = [...loaded.cssRules].map(rule=>rule.cssText).join("\n");
    } catch {
      // The report remains readable and its figures remain embedded without styling.
    }
    const page = document.implementation.createHTMLDocument(model.title || "PDF-APP 分析报告");
    page.documentElement.lang = "zh-CN";
    const charset = page.createElement("meta");
    charset.setAttribute("charset","utf-8");
    page.head.prepend(charset);
    const viewport = page.createElement("meta");
    viewport.name = "viewport";
    viewport.content = "width=device-width, initial-scale=1";
    const style = page.createElement("style");
    style.textContent = sheet + "\n.pdf-report img{max-width:100%;height:auto}";
    page.head.append(viewport,style);
    page.body.className = "pdf-report-export";
    page.body.append(page.importNode(render(model),true));
    return "<!doctype html>\n"+page.documentElement.outerHTML;
  }

  function mount(container, {prefix = "analysis-report"} = {}) {
    const head = element("div", undefined, "analysis-report-head");
    const title = element("div");
    const overview = element("p", undefined, "analysis-report-overview");
    title.append(element("h2", "分析报告"), overview);
    const download = element("button", "一键导出报告", "primary");
    download.id = prefix+"-download";
    download.type = "button";
    head.append(title, download);
    const status = element("p", undefined, "analysis-report-status");
    status.role = "status";
    const preview = element("details");
    preview.id = prefix+"-preview";
    const content = element("div", undefined, "analysis-report-content");
    preview.append(element("summary", "预览报告"), content);
    container.replaceChildren(head, status, preview);
    let source, promise, revision=0;

    function reset() {
      revision+=1;
      promise=null;
      preview.open=false;
      content.replaceChildren();
      status.textContent="";
      download.disabled=false;
    }

    function model() {
      if (!promise) {
        const build=source.build;
        const token=revision;
        promise=Promise.resolve().then(build).catch(error=>{
          if (revision===token) promise=null;
          throw error;
        });
      }
      return promise;
    }

    preview.addEventListener("toggle", async ()=>{
      if (!preview.open || !source || content.childElementCount) return;
      const token=revision;
      status.textContent="正在汇总结果…";
      try {
        const result=await model();
        if (token!==revision) return;
        content.replaceChildren(render(result));
        status.textContent="";
      } catch(error) {
        if (token===revision) status.textContent="报告暂无法生成。"+error.message;
      }
    });

    download.addEventListener("click", async ()=>{
      if (!source) return;
      const token=revision;
      download.disabled=true;
      status.textContent="正在生成报告…";
      try {
        const result=await model();
        const html=exportHtml(result);
        if (token!==revision) return;
        const url=URL.createObjectURL(new Blob([html],{type:"text/html;charset=utf-8"}));
        const link=element("a");
        link.href=url;
        const name=(result.downloadName || result.title || "PDF-APP-分析报告").replace(/[^\p{L}\p{N}_.-]+/gu,"-").slice(0,100);
        link.download=name+".html";
        link.click();
        setTimeout(()=>URL.revokeObjectURL(url),1000);
        status.textContent="已导出 HTML 报告，包含离线可查看的图。";
      } catch(error) {
        if (token===revision) status.textContent="报告暂无法导出。"+error.message;
      } finally {
        if (token===revision) download.disabled=false;
      }
    });

    return {
      publish(next) {
        reset();
        source=next;
        overview.textContent=next.overview;
        container.hidden=false;
      },
      clear() {
        reset();
        source=null;
        container.hidden=true;
      }
    };
  }

  return {mount,line,heat};
})();
