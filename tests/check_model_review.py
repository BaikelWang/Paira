"""Run under the Paira development environment. Synthetic controls only."""
import numpy as np
from pdfapp.model_review import compare, audit_cif, splits, gate
from pdfapp.refinement import read_structure
from pdfapp.common import InputError
def check():
    x=np.arange(1.3,10,.01)
    pulse=lambda cen: np.exp(-((x-cen)/.08)**2)
    v=sum(pulse(c)for c in [2,3.3,4.5,5.4,6.7,7.5,8.2,9.5])
    h=sum(pulse(c)for c in [2.5,3.7,4.9,5.9,6.3,7.2,8.8,9.1])
    for noise in [0.,.005]:
        for w in (np.ones(len(x)),np.linspace(.6,2,len(x))):
            for b in [0.,.4,1.]:
                y=(1-b)*v+b*h+noise*np.sin(10*x)
                rec,pred=compare(y,x,v,h,w,25)
                assert rec['support']==(b==.4)
                assert rec['both']<=rec['best_single']+1e-9
                assert np.allclose(pred,y,atol=.015)
                assert not compare(y,x,v,v*.92+.01*h,w,25)[0]['support']
                assert not compare(y,x,v,pulse(2.5),w,25)[0]['support']
    for tr,test in splits(x,25):
        assert not tr[test].any()
        assert np.abs(x[tr,None]-x[test]).min()>=np.pi/25
    cif="""data_check
_cell_length_a 6
_cell_length_b 6
_cell_length_c 6
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P 1'
_chemical_formula_sum 'Zn Fe O'
_cell_formula_units_Z 1
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
ZnT 0 0 0
FeM 0.25 0.25 0.25
O 0.5 0.5 0.5
"""
    def read(s):return read_structure(s,10,assume_missing_adp=True)[0]
    st=read(cif)
    assert [v.element for v in st]==['Zn','Fe','O']
    assert read(cif.replace('ZnT','ZnA').replace('FeM','FeB'))[0].element=='Zn'
    assert audit_cif(cif,st,{'elements_hint':['Fe','O','Zn','Li']},3)['extra']==['Li']
    for wrong in [cif.replace("Zn Fe O","Zn2 Fe O"), cif.replace('units_Z 1','units_Z 2'),cif.replace('_chemical_formula_sum','_unused')]:
        try:read(wrong)
        except InputError as e:assert e.code=='cif_site_type'
        else:raise AssertionError('inconsistent labels')
    explicit=cif.replace('_atom_site_fract_x','_atom_site_type_symbol\n_atom_site_fract_x').replace('ZnT 0','ZnT Cu 0').replace('FeM 0','FeM Fe 0').replace('\nO 0.5','\nO O 0.5')
    assert read(explicit)[0].element=='Cu'
    print('Model checks OK')
if __name__=='__main__':check()
