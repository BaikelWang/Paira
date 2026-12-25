"""Run under the application environment. No sample identifiers or measured files."""
from pdfapp.contact_width import components
from pdfapp.width_choice import choose
from pdfapp.site_motion import Skip
import numpy as np
from itertools import product

def classify(labels,points,L=10):
    cell=np.eye(3)*L
    xyz=(np.array(points)/L)%1
    n=len(labels)
    image=np.array(list(product((-1,0,1),repeat=3)))
    i,j,a=np.indices((n,n,len(image))).reshape(3,-1)
    shift=image[a]
    d=np.linalg.norm((xyz[j]+shift-xyz[i])@cell,axis=1)
    k=d>.1
    masks,g=components(labels,xyz,cell,i[k],j[k],d[k],shift[k])
    assert np.all(sum(v.astype(int)for v in masks.values())==1)
    return masks,g,d[k]

m,g,d=classify(['C','O'],[[9.6,1,0],[.9,1,0]])
assert g['fragments']==1 and m['intra'].sum()==2 and np.max(d[m['intra']])<1.31
assert m['other'][d>9].all()
m,g,d=classify(['O','H','H','Ca'],[[9.6,1,5],[.57,1,5],[9.36,1.92,5],[7.3,1,5]])
assert g['water']==1 and m['fixed'].sum()==6 and m['aqua'][d>9].any() and m['aqua'][abs(d-2.3)<.01].all()
for labs,p in [(['O','H','H'],[[0,0,0],[.96,0,0],[-.96,0,0]]),
               (['O','H'],[[0,0,0],[.94,0,0]]),
               (['O','H','C'],[[0,0,0],[.96,0,0],[-1.4,0,0]])]:
    m,g,d=classify(labs,p)
    assert not g['water'] and not m['aqua'].any()
m,g,d=classify(['C','C'],[[0,0,0],[1.5,0,0]],3)
assert g['periodic']==1 and not g['fragments'] and not m['intra'].any()

# Model selection positive and negative controls using several synthetic features.
x=np.arange(1.,8.,.01)
def gauss(s):
    return sum(np.exp(-.5*((x-t)/s)**2)*.11/s for t in [1.56,2.29,3.15,4.02,4.96,5.84,6.19])
f=gauss(.10)
w=np.ones_like(f)
for key in ['extra','aqua','intra','common']:
    y=gauss(.14)
    c=np.column_stack([x,y,f,y-f]);note={}
    choose(note,[({},f[None]),({key:1.2},y[None])],c,w,.12)
    assert note['options']=={key:1.2} and note['validation']['after']<1.e-6
for y in [f,1.1*f,np.where(x<2.5,gauss(.14),f)]:
    c=np.column_stack([x,y,f,y-f]);note={}
    try:
        choose(note,[({},f[None]),({'extra':.085},gauss(.14)[None])],c,w,.12)
    except Skip:continue
    raise AssertionError('scale or single band overfit')
print('Topology and controlled selection checks passed')
