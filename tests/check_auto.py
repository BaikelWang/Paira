"""Regression and negative controls for single-structure selection. Run from the worktree."""
import io,json,sys
from pathlib import Path
import numpy as np
from pdfapp.refinement import read_structure,fit_automatic,fit
from pdfapp.automatic import _constraints,_folds,_fit_inputs
from pdfapp.common import InputError

def main():
    folder=Path("evidence/ni")
    d=json.loads((folder/"live-2-req.txt").read_text())
    x,t,c=d["pdf_text"],d["structure_text"],d["config"]
    rows={}
    def trial(label,txt=x,struct=t,estimate=True,**options):
        r=fit_automatic(txt,struct,dict(c,**options),estimate_qdamp=estimate)
        s=r['fit_strategy']
        rows[label]=dict(summary=r['summary'],selected=s['release_order'],groups=s['adp_groups'],
                         cv=s.get('cv_rw'),checks=s['checks'],warnings=r['warnings'])
        print(label,rows[label]['selected'],r['summary']['rw'],file=sys.stderr,flush=True)
        return r['summary'],s['release_order']
    # CIF metadata (including groups with dissimilar scattering factors).
    cif="""data_test
_cell_length_a 5.64
_cell_length_b 5.64
_cell_length_c 5.64
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F m -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na 0 0 0
Cl1 Cl 0.5 0.5 0.5
"""
    ni=cif.replace('Na1 Na','Ni1 Ni').replace('5.64','3.52').split('Cl1')[0]
    (folder/'Ni-check.cif').write_text(ni)
    st,_,_,sysid,_=read_structure(cif,20,assume_missing_adp=True)
    axes,_,grp=_constraints(st,sysid)
    assert axes==((1,2,3),) and sorted(map(len,grp))==[4,4] and all(len({st[i-1].element for i in g})==1 for g in grp), (sysid,axes,grp)
    rows['two_species_orbits']=grp
    z,_,settings,_=_fit_inputs(x,c)
    folds,gap=_folds(z,settings)
    assert len(folds)==3 and max(sum(test.astype(int) for _,_,test in folds))==1
    for xx,train,test in folds:
        assert not xx[~train,1].any() and np.all(xx[~train,3]>=1.e12)
        assert z[test,0].min()-z[train,0].max()>=gap-1.e-8
    assert trial("short_range",rmax=5.)[1]==['scale']
    assert trial("unknown_Qmax",qmax=0)[1]==['scale']
    assert 'delta2' not in trial("missing_first_peak",rmin=3.5)[1]
    s,k=trial("calibrated",qdamp=0.056,estimate=True)
    assert 'qdamp' not in k and s['qdamp']==.056
    s,k=trial('nickel_cif',struct=ni)
    assert 'adp' in k and s['a']==s['b']==s['c'] and s['rw']<.09
    # Only use points and numbers actually passed to PDFgui after resampling.
    manual=np.loadtxt('evidence/ni/manualgui.csv',delimiter=',',skiprows=1)
    def text(a):
        f=io.StringIO()
        np.savetxt(f,a,fmt='%.16g')
        return f.getvalue()
    s,k=trial("matched_grid",text(manual[:,:2]))
    assert 'delta2' in k
    # Generate a noise-free no-correlated-motion control at fixed known Qdamp.
    model=fit(text(manual[:,:2]),t,dict(c,refine_scale=False,refine_lattice=False,qdamp=.05))
    calc=np.array(model["curves"]["fit"])
    s,k=trial("no_delta2",text(calc[:,[0,2]]),qdamp=.05)
    assert "delta2" not in k
    # Synthetic data with shifted Uiso and finite intensity noise, still no delta2.
    shifted=t.replace("0.00250000","0.00550000")
    y=fit(text(manual[:,:2]),shifted,dict(c,refine_scale=False,refine_lattice=False,qdamp=.05))
    noisy=np.array(y["curves"]["fit"])[:,[0,2]]
    noisy[:,1]+=np.random.default_rng(20261213).normal(0,.03,len(noisy))
    s,k=trial("noise_no_delta2",text(noisy),qdamp=.05,refine_qdamp=True,estimate=False)
    assert 'adp' in k and 'delta2' not in k and 'qdamp' not in k and abs(s['u_iso']-.0055)<.0001
    from pdfapp.examples import load_example
    demo=load_example("ni")
    comp=fit_automatic(demo["pdf_text"],demo["structure_text"],demo["config"],estimate_qdamp=True)
    rows['independent_demo']=comp["summary"]
    assert abs(comp["summary"]["rw"]-.07005191372072914)<1.e-7
    # Weighted data on the exact Ni scan. Independently recompute the weighted Rw.
    dy=1.+z[:,0]/20.
    weighted=text(np.c_[z[:,:2],dy])
    w=fit_automatic(weighted,t,c,estimate_qdamp=True)
    a=np.array(w['curves']['fit'])
    weights=1/(1.+a[:,0]/20.)
    assert abs(np.linalg.norm(weights*(a[:,1]-a[:,2]))/np.linalg.norm(weights*a[:,1])-w['summary']['rw'])<1.e-8
    rows["weighted"]=dict(summary=w["summary"],selected=w["fit_strategy"]["release_order"])
    assert '1/dG' in w['summary']['weighting']
    try:trial("bad_cell",struct=t.replace("3.520000","3.720000",1))
    except InputError as e:
        assert e.code=="inconsistent_cell"
        rows["bad_cell"]=e.code
    else:raise AssertionError('bad cell not caught')
    Path("evidence/checks.json").write_text(json.dumps(rows,indent=2,ensure_ascii=False))
    print('ALL PASSED',file=sys.stderr)
if __name__=="__main__":main()
