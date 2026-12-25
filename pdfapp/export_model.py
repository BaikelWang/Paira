"""Export the exact primary PDFfit2 structure, without implying phase purity."""
import hashlib, warnings
import numpy as np
from . import __version__

def append_model(request, result):
    from diffpy.structure import Structure
    raw=result.get('refined_structure')
    if not raw:return
    recovered=result.get('recovery') or {}
    roles=request.get('_roles') or 'ABC'
    k=request.get('_swap',0) if result.get('reversed_primary') else 0
    role=recovered.get('primary') or roles[k]
    origin='COD '+str(recovered['cod']) if recovered else 'upload '+role
    digest=hashlib.sha256(request['structure_text'].encode('utf8')).hexdigest()
    j=result.get('model_review',{}).get('joint',{})
    msg='主图与结构文件仅对应 '+origin+' 的单结构拟合，联合模型和判相结果另列。'
    result['model_export']=dict(role=role,source=origin,sha256=digest,description=msg)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',DeprecationWarning)
            s=Structure()
            s.readStr(raw,format='pdffit')
            # Label sites uniquely and avoid including the user's title in metadata.
            s.title='Paira full cell'
            for i,a in enumerate(s):a.label=a.element+str(i+1)
            data=s.writeStr('cif')
            other=Structure()
            other.readStr(data,format='cif')
            def equal(x,y,tol):
                return np.allclose(x,y,rtol=0,atol=tol,equal_nan=False)
            valid=(len(s)==len(other) and equal(s.lattice.abcABG(),other.lattice.abcABG(),1e-4)
                   and all(a.element.upper()==b.element.upper() and equal(a.occupancy,b.occupancy,1e-5)
                       and equal(a.xyz,b.xyz,1e-5) and equal(a.U,b.U,1e-5) for a,b in zip(s,other)))
            if not valid:raise ValueError('roundtrip')
        fields=['Paira '+__version__+' | expanded P1, primary model only. See report for joint fit.',
            'source '+origin+'  model_sha256 '+digest,'joint status '+j.get('status','unavailable')+'  selected '+','.join(j.get('selected',[]))]
        if recovered:fields.append('raw_COD_sha256 '+recovered['raw_sha256'])
        for key in ('rw','scale','qdamp','qbroad','delta2'):
            v=result['summary'].get(key)
            if isinstance(v,(float,int)):fields.append(key+' '+str(v))
        for key in ('qmax','rmin','rmax'):
            v=result['settings'].get(key)
            if isinstance(v,(float,int)):fields.append(key+' '+str(v))
        result['refined_cif']=''.join('# '+f+'\n' for f in fields)+data
    except Exception as exc:
        result['model_export']['cif_error']=type(exc).__name__
        result['warnings'].append('主图结构的 CIF 转换未通过回读检查，仅提供原始精修结构 .stru。')
