"""Symmetry-invariant translations in the user's basis, in Angstrom.
No cell conversion, relabelling, symmetry snapping, or occupancy refinement.
"""
import numpy as np
from scipy.spatial import cKDTree
from scipy.linalg import null_space
from itertools import product

class Skip(ValueError):
    pass

def require(flag,why):
    if not flag: raise Skip(why)

def operations(structure,base,note):
    xyz=np.asarray(structure.xyz)%1.
    labels=np.asarray(structure.element)
    n=len(xyz)
    sg=getattr(structure,'_pdfapp_spacegroup',None)
    require(sg is not None,'没有可验证的对称操作。')
    ops=[(np.asarray(op.R),np.asarray(op.t)) for op in sg.symop_list]
    note.update(group=sg.short_name,derived=False)
    if len(ops)==1:
        try: import spglib
        except ImportError:raise Skip('缺少 P1 对称性核验组件，未独立移动各原子。')
        # No standardization. Require the same operations at two tight tolerances.
        cell=(structure.lattice.base,xyz,np.unique(labels,return_inverse=True)[1]+1)
        a,b=(spglib.get_symmetry_dataset(cell,symprec=t) for t in [2.e-5,1.e-4])
        require(a is not None and b is not None and a.number==b.number and
                len(a.rotations)>1 and np.array_equal(a.rotations,b.rotations) and
                np.max(np.abs((a.translations-b.translations+.5)%1-.5))<1.e-5,
                'P1 展开坐标无法稳定恢复等价关系，保持原位。')
        ops=list(zip(a.rotations,a.translations))
        note.update(group=a.international,derived=True)
    tree=cKDTree(xyz,boxsize=1.)
    idx=np.arange(n)
    proj=np.zeros((n,3,n,3))
    err=0.
    for rot,t in ops:
        q=(xyz@rot.T+t)
        _,p=tree.query(q%1.)
        diff=((q-xyz[p]+.5)%1.-.5)@base
        err=max(err,float(np.max(np.linalg.norm(diff,axis=1))))
        require(err<5.e-5 and len(np.unique(p))==n and np.all(labels==labels[p]),
                '对称操作无法逐一映射到相同元素和位置。')
        # Cartesian column rotation, with row lattice vectors.
        C=base.T@rot@np.linalg.inv(base.T)
        require(np.allclose(C.T@C,np.eye(3),atol=3.e-5,rtol=0),'拟合晶胞与对称操作不一致。')
        proj[p,:,idx,:]+=C
    P=proj.reshape(3*n,-1)/len(ops)
    require(np.allclose(P@P,P,atol=2.e-6) and np.allclose(P,P.T,atol=2.e-5),'对称投影未闭合。')
    note.update(operations=len(ops),mapping_error_A=err)
    return P

def neighbours(xyz,base,cut=3.45):
    ns=np.ceil(cut*np.linalg.norm(np.linalg.inv(base),axis=0)).astype(int)
    require(len(xyz)*np.prod(2*ns+1)<160000,'近邻检查范围过大。')
    shift=np.array(list(product(*(range(-k,k+1) for k in ns))))
    dist=cKDTree((xyz%1)@base).sparse_distance_matrix(
         cKDTree(((xyz%1)[None,:,:]+shift[:,None,:]).reshape(-1,3)@base),cut,output_type='coo_matrix')
    i=dist.row;j=dist.col%len(xyz);m=i<j
    return i[m],j[m],((xyz%1)[j[m]]+shift[dist.col[m]//len(xyz)]-(xyz%1)[i[m]])@base

# Conservative contact graph. Tie C/H-containing molecular fragments and
# compact polyatomic anions in translation; leave metal-ligand distances elastic.
RADII=dict(H=.31,B=.84,C=.76,N=.71,O=.66,F=.57,Si=1.11,P=1.07,S=1.05,Cl=1.02,Br=1.20,I=1.39)
def prepare(structure,base,xyz,labels,cap,note):
    require(all(a.occupancy==1 for a in structure),'部分占位或混位，未释放坐标。')
    n=len(xyz)
    P=operations(structure,base,note)
    val,vec=np.linalg.eigh((P+P.T)*.5)
    U=vec[:,val>.9999].reshape(n,3,-1) if np.any(val>.9999) else np.empty((n,3,0))
    note['allowed']=U.shape[-1]
    require(U.shape[-1]>0,'特殊位置没有可释放的坐标。')
    i,j,d=neighbours(xyz,base)
    r=np.linalg.norm(d,axis=1)
    require(len(r)>0 and np.min(r)>.5,'缺少有效近邻或原子过近。')
    radius=np.array([RADII.get(a,0) for a in labels])
    a,b=np.array(labels)[i],np.array(labels)[j]
    tie=(radius[i]>0)&(radius[j]>0)&(r<=1.16*(radius[i]+radius[j]))&(
        np.isin(a,['H','C','N','B','P','S','Si'])|np.isin(b,['H','C','N','B','P','S','Si']))
    require(set(np.flatnonzero(np.array(labels)=='H'))<=set(i[tie])|set(j[tie]),'部分氢原子无法安全关联，保持原位。')
    note['rigid_links']=int(tie.sum())
    locks=np.vstack([U.mean(axis=0),*(U[i[tie]]-U[j[tie]])])
    # Absolute tolerance is essential when all means are zero by symmetry.
    _,sv,vt=np.linalg.svd(locks,full_matrices=locks.shape[0]<locks.shape[1])
    modes=U@vt[(sv>1.e-7).sum():].T
    note['free']=modes.shape[-1]
    require(modes.shape[-1]>0,'几何约束及去除整体平移后无自由坐标。')
    # Low elastic energy basis. Limit complexity BEFORE observing the PDF.
    # Reference to Cartesian bond projections; weak preference for prominent sites.
    diff=modes[j]-modes[i]
    grad=np.einsum('ijk,ij->ik',diff,d/r[:,None])
    weights=np.clip((3.45-r)/1.7,.04,1.)
    reg=grad.T@(weights[:,None]*grad)+.03*np.einsum('iak,ial,i->kl',modes,modes,1.+radius)
    val,V=np.linalg.eigh(reg)
    stop=min(cap,len(val))
    while 0<stop<len(val) and val[stop]-val[stop-1]<1.e-6:stop-=1
    require(stop>0,'可用信息不足以分离简并自由度。')
    modes=modes@V[:,:stop]
    modes/=np.max(np.linalg.norm(modes,axis=1),axis=0)
    require(np.max(np.abs((P@modes.reshape(3*n,-1)).reshape(modes.shape)-modes))<2.e-5,
            '位移无法满足空间群约束。')
    note['modes']=stop
    return modes,(i,j,d,r,tie)

def check(delta,links,lower):
    i,j,d,r,tie=links
    rn=np.linalg.norm(d+delta[j]-delta[i],axis=1)
    shift=np.linalg.norm(delta,axis=1)
    change=abs(rn-r)
    close=(r<2.85)|(rn<2.85)
    allowed=np.minimum(.080,.038*r)
    ok=(np.max(shift)<=.065 and np.min(rn)>lower and
        np.all(change[close]<=allowed[close]) and np.all(change[tie]<1.e-6))
    return bool(ok),dict(max_move=float(np.max(shift)),max_bond_change=float(np.max(change[close],initial=0.)),
                         rigid_drift=float(np.max(change[tie],initial=0.)),nearest=float(np.min(rn)))
