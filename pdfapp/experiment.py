"""Paira A. One source of truth for physical quantities at ingress.
Never treat a missing experimental setting as a measured or disabled value.
"""
import hashlib
import re
import math
from .common import InputError

def digest(s):
    return hashlib.sha256(s.encode()).hexdigest()

DIAMOND = "e4c796277bae2d75dae5cbf4f1ffe910177e2be29157aeadb0bbf35baca6fa46"
REGISTERED = {
 "1790163d41f9442fc746f8e0f0063c7fb669db0a2383e2ea1f75e3bddf680d9d": ("DiffPy Ni · 例程 2","Ni",30),
 "8c744347f874edb699dea78146a3fe4766baf910256b08a037b1586ea618bd5a": ("OSCARS · S03","Cu,O",30),
 "89fa7b0635de69be22e39dfa99e3b7eb9fd50480e84a0334813fa9d14b894d11": ("OSCARS · S47","Ca,Na,O,P",30)}
NUM=r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[Ee][+-]?\d+)?"
FIELDS={"qmin":60,"qmax":60,"qmaxinst":150,"qdamp":.4,"qbroad":.4,"soper_lorch_width":.8,"rpoly":60}
def unit(s):
    s=s.lower().replace("angstrom","a").replace("å","a").replace(r"\aa","a")
    return re.sub(r"[\s\$\{\}\[\]\(\)\^]","",s.replace('⁻','-').replace('−','-').replace('²','2').replace('¹','1'))

def parse_header(lines):
    fields={};labels=[]
    for i,line in enumerate(lines,1):
        m=re.match(r"^\s*(?:#L\s+|#\s+|)([rRqQ](?:\s*[\[(].*?[\])]|_A)?\s*[,;\t ]+\s*(?:[gGdDRSFI](?:\b|_)).*)$",line)
        if m:labels.append((i,m[1]))
        note=re.match(r"(?i)^\s*#\s*(?:comment|parameters?)\s*:\s*(.*)",line)
        if note:
            for m in re.finditer(r"(?i)(?:^|[,;])\s*(qmaxinst|qmin|qmax|qdamp|qbroad|window)\s*=\s*([^,;#]+)",note[1]):
                fields.setdefault(m[1].lower(),[]).append((i,m[2].strip()[:120]))
        m=re.match(r"^\s*[#!;]*\s*([A-Za-z][\w -]{0,36})\s*[:=]\s*([^;#]*)",line)
        if not m:continue
        k=re.sub(r"[\s_-]","",m[1]).lower()
        k={'soperlorchwidth':'soper_lorch_width','windowfunction':'window','radiation':'mode','probe':'mode','qmaxinstrument':'qmaxinst'}.get(k,k)
        if k in FIELDS or k in ['mode','composition','window','outputtype','quantity','q_unit','qunit','runit','gunit','pairasource','wavelength','dataformat','backgroundfiles','backgroundfile','bgscales','bgscale']:
            fields.setdefault(k,[]).append((i,m[2].strip()[:160]))
    return fields,labels

def element_hint(composition):
    # Surface only element symbols, never derive a phase, occupancy or stoichiometric constraint.
    if not composition:return []
    s=re.sub(r"[\s,]+","",composition)
    tokens=re.findall(r"[A-Z][a-z]?|\d+(?:\.\d*)?(?:/\d+)?|\.\d+|[()]",s)
    if ''.join(tokens)!=s:return []
    key=0;depth=0;symbols=[]
    for tok in tokens:
        if tok=='(':
            depth+=1;key=0
        elif tok==')':
            if not depth or not key:return []
            depth-=1;key=1
        elif tok[0].isupper():
            key=1
            if tok not in symbols:symbols.append(tok)
        elif not key or key==2 or not float(tok.split('/')[0]) or '/' in tok and not int(tok.split('/')[1]):return []
        else:key=2
    return [] if depth else symbols

def inspect_curve(text):
    if not isinstance(text,str) or not text.strip():
        raise InputError('missing_pdf','请提供实验曲线。')
    raw=text
    text=text.lstrip('\ufeff')
    marker=re.search(r"(?im)^[ \t]*#+[ \t]*start[ \t]+data[ \t]*\r?$",text)
    split=marker.end() if marker else 0
    first=re.search(r"(?m)^[ \t]*[+\-]?(?:\d|\.\d)",text[split:])
    off=split+(first.start() if first else len(text[split:]))
    header=text[:off]
    fields,labels=parse_header(header.splitlines())
    errors=[];warn=[];changes=[]
    def fail(s):
        if s not in errors:errors.append(s)
    def one(k,func=lambda x:x.lower()):
        vals={func(v) for i,v in fields.get(k,[])}
        if len(vals)>1:fail(k+' 声明冲突，请核对原始记录。')
        return next(iter(vals)) if len(vals)==1 else None
    def num(k,v):
        m=re.fullmatch("("+NUM+r")\s*(.*)",v)
        if not m:
            fail(k+' 无法解析。');return
        length=k in ('soper_lorch_width','rpoly')
        u=unit(m[2]);value=float(m[1])
        if k in ('qmin','qmax','qmaxinst') and fields.get('qunit'):
            qu=one('qunit',unit)
            if qu and u and not (u==qu or {qu,u}<={'a-1','1/a'} or {qu,u}<={'nm-1','1/nm'}):
                fail('Q 单位声明冲突。')
            u=u or qu
        if u in (('nm',) if length else ('nm-1','1/nm')):
            value=value*10 if length else value/10
            changes.append(k+' → '+str(value)+(' Å' if length else ' Å⁻¹'))
        elif u not in (('','a') if length else ('','a-1','1/a')):
            fail(k+' 单位不明或不匹配。');return
        if not (0<=value<=FIELDS[k]) or k=='soper_lorch_width' and value<.005:
            fail(k+' 数值越界。');return
        return value
    a={k:one(k,lambda v:num(k,v)) for k in FIELDS}
    registered=REGISTERED.get(digest(raw))
    diamond=digest(text.replace('\r\n','\n').replace('\r','\n').strip())==DIAMOND
    recipe=None
    mode=one('mode',lambda v:re.sub(r"[-\s_]","",v.lower()))
    if mode and mode not in ('xray','xrays','x','xpdf','unknown','unspecified'):
        fail('探针为 '+mode+'，当前仅支持 X 射线。')
    if re.search(r"(?im)^\s*#.*\b(?:neutron|electron diffraction|neutronpdf)\b",header):
        fail('检测到非 X 射线探针，请核实来源。')
    probe='xray' if mode in ('xray','xrays','x','xpdf') or 'Get_XPDF' in header else None
    neutron=mode in ('neutron','neutrons','n') or re.search(r'(?im)^\s*#\s*(?:comment\s*:\s*)?neutrons?\b',header)
    if neutron:
        probe='neutron'
        errors=['检测到中子散射数据，当前 X 射线模型不适用。']+[v for v in errors if '探针' not in v]
    elif mode=='electron':probe='electron'
    window=one('window' ,lambda v:v.lower().replace('_','-').replace('–','-').replace(' ','-'))
    if window in ('unknown','unspecified'):window=None
    if window and window not in ('none','lorch','soper-lorch'):fail('无法识别变换窗，请补充归约记录。')
    if window=='soper-lorch' and a['soper_lorch_width'] is None:fail('Soper–Lorch 缺少有效宽度（Å）。')
    if window!='soper-lorch' and a['soper_lorch_width'] is not None:fail('窗函数与宽度不匹配。')
    output=one('outputtype')
    if re.search(r'(?im)^\s*#?\s*(?:L\s*)?(?:2theta|2θ|q)(?:\s|\[|\().{0,18}[IFS]\s*\(Q\)',header):fail('当前输入为倒空间信号。')
    if output and output!='gr':fail('当前输入并非实空间 G(r)。')
    quantity='G' if output=='gr' else None
    if len({v for i,v in labels})>1:fail('有多组不同的信号列声明。')
    r_u=one('runit',unit) or '';g_u=one('gunit',unit) or ''
    if labels:
        cols=labels[-1][1].replace('_A','(A)').replace('(A)^-2','(A^-2)')
        if cols[0].lower()=='q':fail('倒空间数据不能作为 G(r) 输入。')
        m=re.match(r"^[rR]\s*(?:[\[(]([^)\]]*)[)\]])?[\s,;]+([GgdDR])(?:\s*[\[(]([^)\]]*)[)\]])?(.*)",cols)
        if m:
            ru,k,gu,extra=m.groups()
            if k!='G':
                quantity=k
                if k!='d' or not re.search(r"(?i)gudrunx|i15-1-.*\.dofr",header):fail(k+'(r) 与约化 G(r) 定义不同，请核对归一化和密度。')
            else:quantity='G'
            ru=unit(ru or '');gu=unit(gu or '')
            if gu=="r":
                gu=''
                more=re.match(r"\s*[\[(]([^)\]]+)[)\]](.*)",extra)
                if more:gu=unit(more[1]);extra=more[2]
            if ru and r_u and r_u!=ru or gu and g_u and g_u!=gu:fail('表头与列名中的单位冲突。')
            r_u=ru or r_u;g_u=gu or g_u
            for key,uu in re.findall(r"(?i)\b(d_?[rg])\s*[\[(]([^)\]]+)[)\]]",extra):
                if unit(uu)!=(r_u if key[-1].lower()=='r' else g_u):fail('不确定度列单位与数据列不一致。')
    if re.search(r'(?im)^\s*#\s*i15-1-.*\.dofr\s*$',header):quantity='d';probe='xray'
    composition=one('composition',lambda v:v.strip())
    if registered:
        recipe,composition,a['qmax']=registered
        quantity='G';probe='xray';r_u='a';g_u='a-2'
    if diamond:
        quantity='d';probe='xray';recipe='Diamond I15-1 · SnO₂/MoO₃'
        r_u='a';g_u='d';window='soper-lorch';composition='Mo,O,Sn'
        a.update(qmax=0,soper_lorch_width=.08,qdamp=.08,qbroad=0)
    declared=one('quantity',lambda v:v.split('(')[0].strip())
    if declared and (declared!='G' or quantity and quantity!=declared):fail('观测量声明与 G(r) 不符。')
    if declared=='G' and not quantity:quantity='G'
    if not quantity and re.search(r"(?m)^\s*#?\s*(?:[rR]\s+)?(?:g|D|R|d)\(r\)",header):fail('信号定义有歧义，请核对 g(r)、D(r) 或 R(r) 的物理量。')
    if not r_u and not g_u and (output=='gr' and re.search(r'(?im)PDFgetX|xPDFsuite',header)):
        r_u='a';g_u='a-2'
    nm=(r_u=='nm' and g_u in ('nm-2','1/nm2') and quantity=='G')
    if not nm and (r_u not in ('','a') or g_u not in ('','a-2','1/a2','d')):
        fail('长度及纵轴单位不完整或不匹配。nm 必须与 nm⁻² 成对提供。')
    if a['qmax'] and ((a['qmin'] or 0)>=a['qmax'] or a['qmaxinst'] is not None and a['qmaxinst']<a['qmax']):
        fail('Qmin、Qmax 与仪器范围不相容。')
    rows=[];width=0;zero=0
    for line in text[off:].splitlines():
        v=line.partition('#')[0].strip()
        if not v:continue
        cols=re.split(r"[\s,;]+",v)
        width=width or len(cols)
        if len(cols)!=width or width not in (2,3,4) or re.search(r"[,;]\s*[,;]",v) or not all(re.fullmatch(NUM,c) for c in cols):
            fail('数据列数不一致、误差列缺失或含非数值。');break
        x=list(map(float,cols))
        if nm:
            x[0]*=10;x[1]/=100
            if width==4:x[2]*=10
            if width>=3:x[-1]/=100
        if not all(map(math.isfinite,x)):fail('存在无效数值。');break
        if width>2:
            if x[-1]<0:fail('误差列不能为负。')
            zero+=int(x[-1]==0)
        rows.append(x)
    if not 20<=len(rows)<=100000:fail('曲线需要 20–100000 个有效点，请核对文件。')
    if rows:
        dr=(rows[-1][0]-rows[0][0])/max(len(rows)-1,1)
        if rows[0][0]<0 or dr<.001-1e-10 or any(abs(b[0]-c[0]-dr)>2e-6+.003*dr for c,b in zip(rows,rows[1:])):
            fail('距离网格应为非负、递增、等间距的 Å 坐标。')
        if not any(x[1] for x in rows):fail('曲线为全零。')
    if zero:
        if quantity=='d':warn.append('GudrunX d(r) 含零误差项，按原方法等权比较。')
        elif zero<len(rows):fail('dG 同时含零和正值，无法确定权重。')
        else:warn.append('误差列全零，按等权计算。')
    if nm and not errors:
        changes.append('r ×10，G 与 dG ÷100'+('，dr ×10' if width==4 else ''))
        text='#L r(Å) G(Å^-2)\n'+''.join(' '.join(map(str,x))+'\n' for x in rows)
    missing=[]
    if probe=='neutron':
        warn.append('仅记录原注释中的数值，未声明的单位和第三列含义不作假设。')
    if fields.get('backgroundfiles') or fields.get('backgroundfile'):
        warn.append('表头已记录本底处理。若扣除了载体，请按差分 PDF 复核，勿重复扣除或直接推定整体物相。')
    if fields.get('composition') and not recipe:
        warn.append('组成来自归约记录，仅用于提示元素。')
    if probe=='neutron' and zero:
        errors[:]=[e for e in errors if not e.startswith('dG ')]
    if not probe:missing.append('探针')
    if not quantity:missing.append('曲线定义')
    if not (r_u and g_u):missing.append('单位')
    if window is None:missing.append('变换窗')
    if a['qmax'] is None:missing.append('Qmax')
    if len(errors)>10:errors=errors[:10]
    evidence={k:d for k,d in re.findall(r"(?im)^# (sample_text|background_text)_sha256 = ([a-f0-9]{64})\s*$",header)}
    if re.search(r'(?im)^# reduction_review = required',header):missing.append('高 Q 或低 r 质控')
    if re.search(r'(?im)^# geometry_basis = exploratory',header):missing.append('本底几何')
    if missing:warn.append('未确认'+'、'.join(missing)+'，仅供探索。')
    if a['qmax']==0:warn.append('Qmax = 0 表示不追加截断，非实测上限。')
    q_unit=None
    if fields.get('qmax'):
        suffix=re.sub("^"+NUM,"",fields['qmax'][0][1]).strip()
        if suffix or fields.get('qunit'):q_unit='Å⁻¹' if not errors else suffix or None
        elif re.search(r'(?i)diffpy\.pdfgetx|xPDFsuite',header):q_unit='Å⁻¹'
    if recipe:q_unit='Å⁻¹'
    wavelength=one('wavelength',lambda v:v.strip())
    wavelength=float(wavelength) if wavelength and re.fullmatch(NUM,wavelength) and 0<float(wavelength)<100 else None
    return dict(schema=1,text=text,q_unit=q_unit,wavelength_A=wavelength,elements_hint=element_hint(composition),origin_hashes=evidence,raw_sha256=digest(raw),normalized_sha256=digest(text),
        level='blocked' if errors else 'explore' if missing or (a['qmax']==0 and not diamond) else 'ready',
        errors=errors,warnings=warn,missing=missing,changes=changes,source_fields=fields,columns=labels,
        probe=probe,quantity=quantity,composition=composition,window=window,recipe=recipe,
        distance_unit='Å' if r_u in ('a','nm') and not errors else None,
        signal_unit='Å⁻²' if g_u and quantity=='G' and not errors else None,
        points=len(rows),step=dr if rows and math.isfinite(dr) else None,
        weighting='unconfirmed' if probe=='neutron' else 'dG' if width>2 and not zero and quantity!='d' else 'equal',**a)

def gr_text(result):
    s=result['settings']
    labels=['# Paira G(r) 1','# mode = xray','# outputtype = gr']
    for k in ('composition','qmin','qmax','window'):
        if s.get(k) is None:continue
        labels.append('# '+k+' = '+str(s[k])+(' A^-1' if k in ('qmin','qmax') else ''))
    for role,h in result.get('origin_hashes',{}).items():
        labels.append('# '+role+'_sha256 = '+h)
    if result.get('selection',{}).get('review'):labels.append('# reduction_review = required')
    if result.get('geometry_review'):labels.append('# geometry_basis = exploratory')
    labels+=['#L r(Å) G(Å^-2)']
    return '\n'.join(labels)+'\n'+''.join(f'{r:.17g} {g:.17g}\n' for r,g in result['curves']['pdf'])

def problem(msg):
    raise InputError('experimental_conditions',msg)

def pattern_check(req):
    cfg=req['config']
    for role in ['sample_text','background_text']:
        s=req.get(role)
        if not isinstance(s,str):problem('缺少样品或独立本底。')
        h=re.split(r'(?m)^[ \t]*[+-]?(?:\d|\.\d)',s,1)[0]
        f,l=parse_header(h.splitlines())
        if any(v.lower().replace('-','') not in ('xray','x') for i,v in f.get('mode',[])) or re.search(r'(?i)\bneutron\b',h):
            problem('当前归约仅支持 X 射线。')
        if any(unit(v) not in ('a-1','1/a') for i,v in f.get('qunit',[])) or re.search(r'(?i)(?:\bq\b|#L\s+q).{0,12}nm',h):
            problem('Q 单位与 Å⁻¹ 不一致，请先核实并转换横轴。')
        if re.search(r'(?im)^\s*#?\s*outputtype\s*=\s*(sq|fq|gr)\b|^\s*#L\s+r\b|^\s*#L\s+Q\S*\s+[SF]\(Q\)',h):
            problem('请提供一维原始强度，不能对已归约曲线重复归约。')
        if re.search(r'(?im)^\s*#L\s+Q\b',h) and cfg.get('axis')!='q' or re.search(r'(?im)^\s*#L\s+2(?:theta|θ)\b',h) and cfg.get('axis')!='two_theta':
            problem('横轴选择与数据表头冲突。')
    if req['sample_text'].strip().replace('\r','')==req['background_text'].strip().replace('\r',''):
        raise InputError("identical_sample_background","样品和背景内容完全相同。请提供对应的独立背景数据。")

def prepare(op,req):
    if op in ('reduce','analyze'):
        pattern_check(req)
        return
    if op not in ('fit','search','mixture'):return
    key='pdf_text' if op=='fit' else 'gr_text'
    if op=='fit':
        if 'secondary_text' in req:
            other=req['secondary_text']
            if (req.get('automatic_fit') is not True or not isinstance(other,str) or len(other)>1000000 or
                len(re.findall(r'(?im)^\s*data_\S+',other))!=1 or other.strip()==str(req.get('structure_text')).strip()):
                problem('第二相比较需要自动精修和一份独立的 CIF。')
        model=req.get('structure_text')
        if not isinstance(model,str) or req.get('structures') or len(re.findall(r'(?im)^\s*data_\S+',model))>1:
            problem('请选择唯一一份 CIF 或 STRU 结构模型。')
    a=inspect_curve(req.get(key))
    if a['errors']:problem(' '.join(a['errors']))
    if op=='fit' and req.get('automatic_fit') is True and a['qmax'] is None:
        rawcfg=req.get('config',{})
        wants=req.get('estimate_qmax') is True
        if rawcfg.get('qmax') in ('',None) or wants:
            from .bandlimit import estimate
            edge=estimate(a)
            if not edge or not edge.get('accepted'):
                problem('Qmax 无法可靠估计。'+(edge or {}).get('reason','请核对数据类型。')+'，请提供归约记录。')
            if rawcfg.get('qmax') not in ('',None,edge['value']):
                problem('自动估计与提交的 Qmax 不一致，请重新载入数据或手动指定。')
            a['bandwidth']=edge
            a['warnings'].append('有效 Qmax 约 %g Å⁻¹，仅供探索，不能代替实验标定。'%edge['value'])
            a['level']='explore'
    if op=='fit' and ('substrate_text' in req or 'amorphous_text' in req):
        from .components import references
        references(req,a)
    req[key]=a.pop('text')
    cfg=req.get('settings',req.get('config',{})) if op!='fit' else req['config']
    if not isinstance(cfg,dict):problem('参数必须为对象。')
    if 'config' in req and 'settings' in req and any(v!=cfg.get(k) for k,v in req['config'].items()):
        problem('配置中出现两组不同参数。')
    if cfg.get('probe','xray')!='xray':problem('当前仅支持 X 射线。')
    used=dict(cfg)
    if a['quantity']=='d':
        if op!='mixture':problem('GudrunX d(r) 仅支持专用双相比较。')
        cfg.setdefault('pdf_convention','gudrunx-dofr')
    if (cfg.get('pdf_convention')=='gudrunx-dofr') != (a['quantity']=='d'):problem('曲线定义与模型不符。')
    for name in ('window','qmax','soper_lorch_width'):
        observed=a[name]
        if cfg.get(name) in (None,'','unknown'):cfg.pop(name,None)
        if observed is not None:
            if name in cfg and cfg[name]!=observed:problem(f'{name} 冲突。文件为 {observed}，当前设置为 {cfg[name]}。请核对后再运行。')
            cfg[name]=observed
    if a.get('bandwidth'):
        cfg['qmax']=a['bandwidth']['value']
        used.pop('qmax',None)
    win=cfg.get('window')
    if win not in (None,'none','lorch','soper-lorch'):problem('无法识别实验窗函数。')
    if win=='soper-lorch' and (not isinstance(cfg.get('soper_lorch_width'),(float,int)) or not .005<=cfg['soper_lorch_width']<=.8):
        problem('需要 Soper–Lorch 窗宽（Å）。')
    if win!='soper-lorch' and 'soper_lorch_width' in cfg:problem('只可为 Soper–Lorch 提供宽度。')
    if op!='search' and 'qmax' not in cfg:problem('缺少实验 Qmax。请查归约记录，0 仅用于明确关闭截断。')
    if op=='fit' and win not in (None,'none'):problem('当前 PDFfit2 精修不能复现该窗，请提供无额外加窗的 G(r)。')
    if a['qmax'] is None and cfg.get('qmax') is not None and cfg.get('qmax')!=0 and a['missing']==['Qmax'] and not a.get('bandwidth'):
        a['warnings'].append('Qmax 由用户补充，原件未确认。')
    if op!='fit' and not a['recipe'] and any(a['source_fields'].get(k) for k in ('backgroundfile','backgroundfiles')):
        a['warnings'].append('本底性质和元素清单需结合实验记录确认。')
        a['level']='explore'
    if op=='search' and win not in (None,'none'):
        a['level']='explore';a['warnings'].append('当前检索正演未复现变换窗，排名仅供探索。')
    if (req['provenance'] if isinstance(req.get('provenance'),dict) else {}).get('background_geometry_basis')=='exploratory':
        a['level']='explore';a['warnings'].append('本底几何条件未独立确认。')
    if not a['recipe'] and cfg.get('qmax')==0:
        a['level']='explore'
        if a['qmax']!=0:a['warnings'].append('明确关闭附加截断。')
    if op!='fit' and not (cfg.get('elements') or req.get('elements')) and a['composition']:
        if a['elements_hint']:cfg['elements']=','.join(a['elements_hint'])
    for k in ('qdamp','qbroad'):
        if a[k] is not None:
            if op=='fit' and req.get('automatic_fit') is True and k not in req.get('manual_fields',[]):
                cfg[k]=a[k]
                if k=='qdamp':
                    req['estimate_qdamp']=False
                    cfg['refine_qdamp']=False
            else:cfg.setdefault(k,a[k])
    if a['composition'] and cfg.get('elements') and isinstance(cfg['elements'],str):
        if set(re.findall('[A-Z][a-z]?',a['composition']))!=set(re.findall('[A-Z][a-z]?',cfg['elements'])):
            a['level']='explore';a['warnings'].append('所选元素与原组成不同。')
    if cfg.get('qmax') is None:a['warnings'].append('仅按探索设定检索，Qmax 未实测确认。')
    if op=='mixture' and (cfg.get('weighting')=='uniform' or a['quantity']=='d'):a['weighting']='equal'
    a['supplied']=used
    a['manual_fields']=req.get('manual_fields',[])
    a['effective']=dict(cfg)
    a['effective']['model_window']=(win or 'none') if op=='mixture' else 'none'
    if a['window'] is None and cfg.get('window'):a['warnings'].append('窗函数为提交参数，原始文件未声明。')
    if 'settings' not in req or op=='fit':req['config']=cfg
    if not isinstance(a['manual_fields'],list):problem('手动参数来源需为清单。')
    return a

def bind(result,a,op):
    """Cap the strength of claims after calculation, leaving the fitted numbers unchanged."""
    if not a:return
    if op in ('search','mixture'):
        if op == 'search' and a['effective'].get('qmax') is None:
            qmax = result.get('diagnostics', {}).get('settings', {}).get('qmax')
            if qmax is not None:
                a['effective']['model_qmax_assumed'] = qmax
                if qmax == 0:
                    a['warnings'].append('内置参考库本次未模拟 Qmax 截断效应。')
        c=result.get('coverage',{})
        a['library']={'id':result.get('catalog_version'),'total':c.get('catalog_size'),
                      'eligible':c.get('entries_matched',c.get('eligible_candidates')),
                      'evaluated':len(result.get('ranked',result.get('single',[]))),
                      'pairs':c.get('valid_pair_count')}
        if any('timeout' in str(f.get('code','')) for f in result.get('failures',[])):
            a['level']='explore';a['warnings'].append('有竞争模型计算超时，比较不完整，暂不判相。')
        if a['level']!='ready':
            r=result.get('decision',{})
            if op=='search' and r:
                if r.get('classification') not in ('outside_coverage','short_range','no_fit'):
                    r.update(classification='unresolved',assigned_id=None,assigned_family=None,
                             title='仅供探索 · 暂不判相',message='实验条件或候选比较尚不完整。'+' '.join(a['warnings']))
                    result.update(status='crystalline_evidence_insufficient',assignment_status='unresolved')
                r['blockers']=list(dict.fromkeys(r.get('blockers',[])+a['warnings']))
                result.get('adequacy',{}).update(restrict_crystalline_claim=True,message=r['message'])
            if op=='mixture':
                result.update(status='evidence_insufficient',decision={'classification':'insufficient','preferred_model_id':None})
                result.setdefault('warnings',[]).extend(a['warnings'])
            result.setdefault('workflow_warnings',[]).extend(a['warnings'])
    if a['level']=='explore' and op=='fit':result.setdefault('warnings',[]).extend(a['warnings'])
    a['engine']=result.get('engine') or ('PDFfit2 · 单相比较' if op=='search' else 'PDFfit2 · 单双相比较')
    a['claim']='仅供探索 · 不作物相或含量确认' if a['level']!='ready' else '已核对输入 · 结论以模型证据为限'
    result['experiment']=a

def finish(op,req,result,a):
    if op in ('reduce','analyze'):
        reduced=result.get('reduction',result)
        reduced['origin_hashes']={k:digest(req[k]) for k in ('sample_text','background_text')}
        reduced['geometry_review']=isinstance(req.get('provenance'),dict) and req['provenance'].get('background_geometry_basis')=='exploratory'
        curve=gr_text(reduced)
        a=inspect_curve(curve);a.pop('text')
        a['effective']=reduced['settings']
        a['manual_fields']=req.get('manual_fields',[])
        a['roles']={'sample_text':'sample_intensity','background_text':'background_intensity'}
        a['sources']={k:digest(req[k]) for k in a['roles']}
        if (req['provenance'] if isinstance(req.get('provenance'),dict) else {}).get('background_geometry_basis')=='exploratory':
            a['level']='explore';a['warnings'].append('本底几何未经独立确认。')
        if reduced.get('selection',{}).get('review'):
            a['level']='explore';a['warnings'].append('高 Q 或低 r 质控未通过，仅供探索。')
        bind(reduced,a,'reduce')
        reduced['gr_text']=curve
        if op=='analyze':result['gr_text']=curve
        if 'search' in result:
            b=prepare('search',{'gr_text':curve,'config':dict(result['search_config'])})
            if a['level']=='explore':b['level']='explore';b['warnings']+=a['warnings']
            bind(result['search'],b,'search')
    elif a:
        if a['changes']:
            result['normalized_gr_text']=req['pdf_text' if op=='fit' else 'gr_text']
        bind(result,a,op)
