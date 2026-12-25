"""Use the supplied CIF origin setting when diffpy falls back to the IT number."""
from collections import defaultdict
from copy import copy

import numpy as np
from diffpy.structure.parsers.p_cif import P_cif, get_symop

from .common import InputError


def _by_rotation(ops):
    groups = defaultdict(set)
    for op in ops:
        rotation = tuple(np.asarray(op.R, dtype=float).flatten())
        if not np.isfinite(rotation).all() or not np.isfinite(op.t).all():
            raise ValueError("nonfinite operation")
        groups[rotation].add(tuple(np.round(np.asarray(op.t) % 1., 7) % 1.))
    return groups


def _origin_equivalent(base, given):
    # Only accept a complete set related by a single origin shift.
    # A conservative 1/24 grid covers common choices incl. 1/8 and 1/4.
    if base.keys() != given.keys():
        return False
    shifts = np.indices((24,)*3).reshape(3,-1).T/24.
    for rot, src in base.items():
        dst = given[rot]
        if len(src) != len(dst):
            return False
        transform = np.reshape(rot, (3,3))-np.eye(3)
        if not np.any(transform):
            if src != dst:
                return False
            continue
        target = np.asarray(list(dst))
        for v in src:
            d = (shifts @ transform.T + v)[:,None,:] - target
            shifts = shifts[np.any(np.all(np.abs(d-np.round(d)) < 3.e-7,axis=2),axis=1)]
            if not len(shifts):
                return False
    return True


def _shelx_order(block, counts, parser):
    """IUCr PLAT700. Legacy SHELXL files sometimes store the site order
    instead of its orbit length. Require *both* order and unit formula checks.
    Never modify occupancies, coordinates or the input text.
    """
    from collections import Counter
    import re
    software=" ".join(str(block.get(tag,"")) for tag in
                       ("_audit_creation_method","_computing_structure_refinement"))
    if not re.search(r"\b(?:SHELXL(?:93|97|20[0-9]{2})?|OLEX2)\b",software,re.I):return False
    order=len(parser.spacegroup.symop_list)
    ops=block.get("_space_group_symop_operation_xyz") or block.get("_symmetry_equiv_pos_as_xyz")
    if not ops or isinstance(ops,str) or len(ops)!=order:return False
    n=parser.eau.multiplicity
    if len(counts)!=len(n) or any(str(v).strip() in ("?",".") or float(v)<1
                                  or float(v)*m!=order for v,m in zip(counts,n)):return False
    modern=block.get("_atom_site_site_symmetry_multiplicity")
    if modern is not None and (len(modern)!=len(n) or any(float(v)!=m for v,m in zip(modern,n))):
        return False
    return _stoichiometry(block,parser)


def _stoichiometry(block,parser):
    import re
    from collections import Counter
    if any(float(a.occupancy)!=1.0 for a in parser.stru):return False
    z=str(block.get("_cell_formula_units_z","")).strip()
    if not z.isdigit() or len(z)>4 or int(z)<=0:return False
    formula=str(block.get("_chemical_formula_sum","")).strip()
    if not re.fullmatch(r"(?:[A-Z][a-z]?[0-9]{0,5}\s*)+",formula) or len(formula)>256:return False
    expected=Counter()
    for element,count in re.findall(r"([A-Z][a-z]?)([0-9]*)",formula):
        expected[element]+=int(z)*int(count or 1)
    if not expected or expected!=Counter(str(a.element).capitalize() for a in parser.stru):return False
    xyz=np.asarray(parser.stru.xyz)%1.
    if len(xyz)>256 or not np.isfinite(xyz).all():return False
    from scipy.spatial import cKDTree
    return not cKDTree(xyz,boxsize=1.).query_pairs(1.e-6)


def _shared_site_formula(block,parser):
    # Legacy labels at fully occupied disordered sites. Check each orbit
    # coordinate independently, including mixed sites across the cell.
    import re
    from collections import Counter,defaultdict
    st=parser.stru
    formula=str(block.get('_chemical_formula_sum','')).strip()
    z=str(block.get('_cell_formula_units_z','')).strip()
    if not z.isdigit() or not 1<=len(z)<=4 or not int(z) or not 1<=len(st)<=256:return False
    if not re.fullmatch(r'(?:[A-Z][a-z]?[0-9]{0,5}\s*)+',formula) or len(formula)>256:return False
    want=Counter()
    for e,n in re.findall(r'([A-Z][a-z]?)([0-9]*)',formula):want[e]+=int(z)*int(n or 1)
    actual=Counter();sites=defaultdict(dict)
    for a in st:
        pos=tuple(np.round(np.asarray(a.xyz)%1.,8)%1.)
        label=a.element.capitalize();occ=float(a.occupancy)
        if not 0<occ<=1 or not np.isfinite(pos).all() or label in sites[pos]:return False
        sites[pos][label]=occ
        actual[label]+=occ
    return (any(len(site)>1 for site in sites.values()) and
        all(abs(sum(site.values())-1)<1e-7 for site in sites.values()) and
        actual.keys()==want.keys() and all(abs(actual[k]-want[k])<1e-6 for k in want))

def _legacy_disorder(block,initial,parser):
    """PLAT700, only for exploratory joint comparisons with explicit SHELXL evidence.
    Validate every orbit and the full non-H inventory. Never fill absent H.
    """
    import re
    from collections import Counter
    if not joint_legacy or not re.search(r'\bSHELXL[- ]?97\b',str(block.get('_computing_structure_refinement','')),re.I):return False
    sg=parser.spacegroup
    sym=sg.symop_list;order=len(sym)
    ops=block.get('_space_group_symop_operation_xyz') or block.get('_symmetry_equiv_pos_as_xyz')
    if not isinstance(ops,(tuple,list)) or len(ops)!=order:return False
    if block.get('_atom_site_site_symmetry_multiplicity') is not None:return False
    cols=[block.get('_atom_site_'+s)for s in ['symmetry_multiplicity','refinement_flags','occupancy','fract_x','fract_y','fract_z']]
    if not all(isinstance(v,(tuple,list)) and len(v)==len(initial)for v in cols):return False
    counts,flags,occs,*xyz=cols
    if any(not str(v).isdigit() or int(v)<1 or order%int(v) for v in counts):return False
    if all(float(a.occupancy)==1 for a in initial):return False
    if not all(0<float(a.occupancy)<=1 for a in initial):return False
    z=str(block.get('_cell_formula_units_z',''))
    formula=str(block.get('_chemical_formula_sum','')).strip()
    if not z.isdigit() or len(z)>4 or int(z)<1 or len(formula)>256 or not re.fullmatch(r'(?:[A-Z][a-z]?[0-9]{0,5}\s*)+',formula):return False
    want=Counter()
    for e,n in re.findall(r'([A-Z][a-z]?)([0-9]*)',formula):want[e]+=int(z)*int(n or 1)
    actual=Counter();eps=Counter()
    fix=[]
    for i,(site,h,m) in enumerate(zip(initial,map(int,counts),parser.eau.multiplicity)):
        label=site.element.capitalize()
        n=order//h
        actual[label]+=n*float(site.occupancy)
        if site.occupancy!=1.:
            oc=str(occs[i])
            if not re.fullmatch(r'0?\.\d{2,6}',oc) or 'P' not in flags[i]:return False
            eps[label]+=n*.5*10**(-len(oc.split('.')[1]))
        if n==m:continue
        if 'S' not in flags[i] or m<n or m%n or h<2:return False
        # Only project points on the symmetry elements whose images agree
        # within the printed coordinate precision and 0.0015 A in Cartesian space.
        a=np.array(site.xyz)
        image=np.array([op.R@a+op.t for op in sym])
        diff=image-a;diff-=np.round(diff)
        close=diff[np.linalg.norm(diff@parser.stru.lattice.base,axis=1)<.0028]
        if len(close)!=h:return False
        delta=close.mean(axis=0)
        if np.linalg.norm(delta@parser.stru.lattice.base)>.0015:return False
        for c,d in zip(xyz,delta):
            if abs(d)<1e-10:continue
            raw=str(c[i]).split('(')[0]
            if not re.fullmatch(r'-?\d*\.\d{4,7}',raw) or abs(d)>.50001*10**(-len(raw.split('.')[1])):return False
        fix.append((i,a+delta))
    if not all(abs(actual[e]-want[e])<=min(.01*want[e],eps[e])+1.e-7 for e in (set(actual)|set(want))-{'H'}):return False
    if actual['H']>want['H']+1e-6:return False
    if len(parser.stru)>512:return False
    if fix:
        for i,coord in fix:initial[i].xyz[:]=coord
        parser.stru[:]=initial
        P_cif._expand_asymmetric_unit(parser,block)
    if any(h*m!=order for h,m in zip(map(int,counts),parser.eau.multiplicity)):
        raise InputError('cif_multiplicity','复核后对称轨道仍有冲突。')
    actual2=Counter()
    for atom in parser.stru:actual2[atom.element.capitalize()]+=atom.occupancy
    if any(abs(actual2[e]-actual[e])>1.e-6 for e in set(actual)|set(actual2)):
        raise InputError('cif_multiplicity','对称展开后计数不一致。')
    parser.stru._joint_disorder=dict(adjusted=[i for i,a in fix],missing_h=float(want['H']-actual['H']))
    return True

# One input request per worker process. Only a multi-CIF request sets this.
joint_legacy=False

def _ion_labels(block,parser):
    import re
    labels=block.get('_atom_type_symbol');oxid=block.get('_atom_type_oxidation_number')
    if not isinstance(labels,(tuple,list)) or not isinstance(oxid,(tuple,list)) or len(oxid)!=len(labels):return
    if len(set(labels))!=len(labels):return
    ox=dict(zip(labels,oxid));charge=0.;mapping={}
    for a in parser.stru:
        v=a.element
        m=re.fullmatch(r'([A-Z][a-z]?)([1-9])([+-])',v)
        if not m or v not in ox:return
        n=int(m[2])*(1 if m[3]=='+' else -1)
        try:
            if float(ox[v])!=n:return
        except ValueError:return
        charge+=n*a.occupancy
        mapping[v]=m[1]
    if abs(charge)>1.e-6:return
    for a in parser.stru:a.element=mapping[a.element]
    if not _stoichiometry(block,parser):
        raise InputError('ion_inventory','离子标识与整胞配比不符。')
    parser.stru._paira_charged=True

class CifParser(P_cif):
    def _expand_asymmetric_unit(self, block):
        raw = block.get("_space_group_symop_operation_xyz") or block.get("_symmetry_equiv_pos_as_xyz")
        sg = self.spacegroup
        centered=False
        if joint_legacy and str(block.get('_space_group_it_number','')).strip()=='1':
            tags=('_space_group_name_hall','_space_group_name_h-m_alt','_symmetry_space_group_name_h-m')
            symbols=[''.join(str(block.get(t,'')).split()).upper() for t in tags if block.get(t)]
            if 'C1' in symbols:
                ops=[get_symop(s)for s in raw] if isinstance(raw,(list,tuple)) else []
                if (len(symbols)<2 or set(symbols)!={'C1'} or len(ops)!=2 or
                    _by_rotation(ops)!=_by_rotation([get_symop('x,y,z'),get_symop('x+1/2,y+1/2,z')])):
                    raise InputError("cif_symmetry","C 心三斜设置与显式平移不符。")
                sg=copy(sg)
                sg.symop_list=ops
                self.spacegroup=sg
                centered=True
                # If anisotropic refinement is non-positive, use only a complete
                # explicit Uiso/equiv column. Do not infer a displacement tensor.
                iso=block.get('_atom_site_u_iso_or_equiv')
                if any(np.linalg.eigvalsh(a.U).min()<=0 for a in self.stru):
                    if not isinstance(iso,(list,tuple))or len(iso)!=len(self.stru) or not all(0.<float(v)<=.15 for v in iso):
                        raise InputError("cif_adp","位移张量非正定，缺少完整的等效位移列。")
                    for a,u in zip(self.stru,iso):
                        a.anisotropy=False
                        a.Uisoequiv=float(u)
                    self.stru._paira_iso_column=True
        if raw and not isinstance(raw, str):
            ops = [get_symop(s) for s in raw]
            base, given = _by_rotation(sg.symop_list), _by_rotation(ops)
            if base != given:
                if len(ops) != len(sg.symop_list) or len(ops)>384 or not _origin_equivalent(base,given):
                    raise InputError("cif_symmetry", "CIF 的空间群与对称操作不一致，请核对原点和操作列表。")
                # Never mutate the shared space group in diffpy's registry.
                self.spacegroup = copy(sg)
                self.spacegroup.symop_list = ops
                self.stru._paira_explicit_origin = True
        initial=list(self.stru)
        super()._expand_asymmetric_unit(block)
        # In legacy label-only files a third, uppercase character can
        # identify the crystallographic site. Never reinterpret explicit types.
        if block.get("_atom_site_type_symbol") is None:
            import re
            labels = block.get("_atom_site_label") or []
            if isinstance(labels, str):
                labels = [labels]
            mapping = {}
            for label in labels:
                match = re.fullmatch(r"([A-Z][a-z])[A-Z][0-9]*", str(label))
                if match:
                    mapping[str(label)] = match[1]
            if mapping:
                n = 0
                for atom in self.stru:
                    key = re.sub(r"_\d+$","",str(atom.label))
                    if key in mapping and len(str(atom.element))>2:
                        atom.element=mapping[key]
                        n+=1
                if n:
                    if not _stoichiometry(block,self) and not _shared_site_formula(block,self):
                        raise InputError("cif_site_type","位点后缀与元素名称有歧义，请补充 _atom_site_type_symbol 并核对化学式和 Z。")
                    self.stru._paira_site_types = mapping
        if centered:
            if (not _stoichiometry(block,self) or len(self.stru)!=2*len(initial) or
                any(n!=2 for n in self.eau.multiplicity)):
                raise InputError("cif_symmetry","平移后的整胞组成与化学式或 Z 不符。")
            self.stru._paira_centered=True
        if joint_legacy:_ion_labels(block,self)
        counts = block.get("_atom_site_symmetry_multiplicity")
        if counts is not None:
            if isinstance(counts, str):
                counts=[counts]
            if len(counts) != len(self.eau.multiplicity) or any(
                    str(v).strip() not in ("?",".") and float(v) != n
                    for v,n in zip(counts,self.eau.multiplicity)):
                if _shelx_order(block,counts,self):
                    self.stru._paira_site_order=True
                    return
                if _legacy_disorder(block,initial,self):
                    self.stru._paira_site_order=True
                    return
                if self._legacy_special_z(initial,block,counts):
                    self.stru._paira_site_order=True
                    self.stru._paira_rounded_thirds=True
                    return
                if self._rounded_thirds(initial,block,counts):
                    self.stru._paira_rounded_thirds=True
                    return
                raise InputError("cif_multiplicity","CIF 声明的位点重数与对称展开不符，请核对原点、坐标与空间群。")


    def _rounded_thirds(self,initial,block,counts):
        """Recover only printed thirds at a special (1/3,2/3,z) site.
        Keep general sites intact, reject conflicting or incomplete evidence.
        """
        import re
        sg=self.spacegroup
        if not 143<=getattr(sg,'number',0)<=194:return False
        ops=block.get('_space_group_symop_operation_xyz') or block.get('_symmetry_equiv_pos_as_xyz')
        if not ops or isinstance(ops,str) or len(ops)!=len(sg.symop_list):return False
        if len(initial)!=len(counts) or not all(str(x).strip().isdigit() for x in counts):return False
        want=list(map(int,counts))
        other=block.get('_atom_site_site_symmetry_multiplicity')
        if other is not None and [str(x) for x in other]!=[str(x) for x in want]:return False
        if not np.allclose(self.stru.lattice.abcABG()[3:],[90,90,120],rtol=0,atol=1.e-5):return False
        tags=[block.get('_atom_site_fract_'+c) for c in 'xy']
        if any(t is None or isinstance(t,str) or len(t)!=len(initial) for t in tags):return False
        changes=[]
        for i,(got,needed) in enumerate(zip(self.eau.multiplicity,want)):
            if got==needed:continue
            if not 0<needed<got or got%needed:return False
            raw=[str(t[i]).strip() for t in tags]
            if not all(re.fullmatch(r'0?[.](3{4,6}|6{3,5}7)',v) for v in raw):return False
            xy=np.array(list(map(float,raw)))
            target=np.round(xy*3)/3.
            if not np.isclose(sum(target),1.) or max(abs(xy-target))>3.34e-5:return False
            if np.linalg.norm(np.r_[xy-target,0.]@self.stru.lattice.base)>.0005:return False
            changes.append((i,target))
        if not changes:return False
        for i,row in changes:initial[i].xyz[:2]=row
        self.stru[:]=initial
        super()._expand_asymmetric_unit(block)
        if list(self.eau.multiplicity)!=want:return False
        # PDFfit2 uses elemental X-ray weights. Retain original ion labels
        # in the CIF. Require an explicit type table and charge neutrality.
        if any(str(a.element)[-1:] in ('+','-') for a in self.stru):
            names=block.get('_atom_type_symbol')
            charges=block.get('_atom_type_oxidation_number')
            if not names or not charges or isinstance(names,str) or isinstance(charges,str) or len(names)!=len(charges):return False
            declared=dict(zip(names,charges))
            if len(declared)!=len(names):return False
            charge=0
            for a in self.stru:
                value=str(a.element)
                m=re.fullmatch(r'([A-Z][a-z]?)([1-9])([+-])',value)
                if not m or value not in declared:return False
                v=int(m[2])*(1 if m[3]=='+' else -1)
                if float(declared[value])!=v:return False
                charge+=v
                a.element=m[1]
            if charge:return False
            self.stru._paira_charged=True
        return _stoichiometry(block,self)

    def _legacy_special_z(self,initial,block,counts):
        # Trigonal screw axes. The full set of symmetry operators, refinement
        # flags, site order, Z, formula and occupancies must agree after expansion.
        import re
        order=len(self.spacegroup.symop_list)
        if not 143<=getattr(self.spacegroup,'number',0)<=167:return False
        if not np.allclose(self.stru.lattice.abcABG()[3:],[90,90,120],rtol=0,atol=1.e-5):return False
        z=block.get('_atom_site_fract_z')
        flags=block.get('_atom_site_refinement_flags')
        if not all(isinstance(col,(list,tuple)) and len(col)==len(initial) for col in [counts,z,flags]):return False
        if not all(str(c).strip().isdigit() for c in counts):return False
        changes=[]
        for i,(v,m,n) in enumerate(zip(z,self.eau.multiplicity,map(int,counts))):
            if m*n==order:continue
            if n<2 or order%n or m<=order//n or str(flags[i]).strip()!='S':return False
            if not re.fullmatch(r'0?[.](3{4,6}|6{3,5}7)',str(v).strip()):return False
            exact=round(float(v)*3)/3
            if abs(float(v)-exact)*self.stru.lattice.c>.0005:return False
            changes.append((i,exact))
        if not changes:return False
        for i,v in changes:initial[i].xyz[2]=v
        self.stru[:]=initial
        super()._expand_asymmetric_unit(block)
        if not _shelx_order(block,counts,self):
            raise InputError("cif_multiplicity","特殊位点与整胞组成或旧式重数不一致。")
        return True
