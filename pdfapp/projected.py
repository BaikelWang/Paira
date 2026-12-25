"""Bounded single-phase fits with PDFfit2 forward evaluations and exact linear scale."""
import math
from importlib.metadata import version
import numpy as np
from diffpy.pdffit2 import PdfFit

from .common import InputError
from .refinement import read_structure


def solve(model, prepared, width_probe=False):
    data,weighted,s,enable=prepared
    structure,src,fmt,_,_=read_structure(model,s["rmax"])
    cell=list(map(float,structure.lattice.abcABG()))
    d=data[data[:,0]>0]
    eng=PdfFit(create_intro=False)
    eng.read_data_lists("X",s["qmax"],s["qdamp"],d[:,0].tolist(),d[:,1].tolist(),
                        d[:,3].tolist() if weighted else None,"observed")
    eng.read_struct_string(src,"expanded")
    eng.setvar(eng.qbroad,s["qbroad"])
    eng.setvar(eng.delta2,s["delta2"])
    eng.setvar(eng.pscale,1.)
    lo=max(float(d[0,0]),s["rmin"])
    eng.pdfrange(1,lo,s["rmax"])
    cache={}
    last_width=0.
    active=[]
    if width_probe:
        # Transform additive isotropic variance to the cell basis. Never
        # replace a measured tensor or refine independent sites here.
        unit=structure.lattice.isotropicunit
        for i in range(1,len(structure)+1):
            for a,b in ((1,1),(2,2),(3,3),(1,2),(1,3),(2,3)):
                f=float(unit[a-1,b-1])
                if abs(f)>1e-10:
                    var=getattr(eng,"u%d%d"%(a,b))(i)
                    active.append((var,float(eng.getvar(var)),f))

    def position(x,u):
        nonlocal last_width
        for j in range(3):
            eng.setvar(eng.lat(j+1),float(cell[j]*x))
        if u!=last_width:
            for var,old,unit in active:eng.setvar(var,old+unit*u)
            last_width=u

    def evaluate(x,u):
        key=(x,u)
        if key in cache:return cache[key]
        position(x,u)
        eng.calc()
        g=np.asarray(eng.getpdf_fit(),float)
        if not np.isfinite(g).all():raise InputError("fit_nonfinite","候选计算产生非有限值。")
        cache[key]=g
        return g
    g0=evaluate(1.,0.)
    r,y=map(np.asarray,(eng.getR(),eng.getpdf_obs()))
    if len(y)<20:raise InputError("short_fit_window","有效拟合范围不足 20 点。")
    w=1./np.interp(r,d[:,0],d[:,3])**2 if weighted else np.ones_like(y)
    full=np.ones_like(r,dtype=bool)
    gap=max(2*s["rstep"],np.pi/s["qmax"]) if s["qmax"] else .3
    mid=r[0]+.60*(r[-1]-r[0])
    train=r<=mid
    test=r>=mid+gap
    valid=(min(train.sum(),test.sum())>=25 and r[-1]-r[0]>=12 and s["qmax"]>=8 and
           all(np.linalg.norm(y[m])>1.e-8 for m in (train,test)))
    def loss(pred,mask):
        e=y[mask]-pred[mask]
        den=w[mask]@(y[mask]**2)
        if not np.isfinite(den) or den<=1.e-25:
            raise InputError("empty_signal","输入信号在比较区间内没有有效强度。")
        return float(math.sqrt((w[mask]@(e*e))/den))
    def projected(g,mask):
        z=g[mask]
        a=float((w[mask]*z)@y[mask]/max((w[mask]*z)@z,1e-24)) if enable["scale"] else s["scale"]
        if a<=0:return (float("inf"),a)
        return (loss(g*a,mask),a)
    def adjust(mask,u,start=1.,steps=4):
        # Dilation derivative proposes a step only. Every accepted curve is
        # recalculated exactly with PDFfit2 on the original experimental grid.
        x=start
        g=evaluate(x,u)
        rw,a=projected(g,mask)
        if not np.isfinite(rw) or not enable["lattice"]:return rw,a,x,g
        for iteration in range(steps):
            v=-r*np.gradient(g,r)/x
            if enable["scale"]:
                v-=g*(((w[mask]*v[mask])@g[mask])/max((w[mask]*g[mask])@g[mask],1.e-24))
            jac=a*v[mask]
            step=float((w[mask]*jac)@(y[mask]-a*g[mask])/max((w[mask]*jac)@jac,1.e-24))
            trial=float(np.clip(x+np.clip(step,-.014,.014),.955,1.045))
            if abs(trial-x)<2.e-6:break
            h=evaluate(trial,u);new,b=projected(h,mask)
            if new>=rw-1.e-9:break
            x,g,rw,a=trial,h,new,b
        return rw,a,x,g
    u=0.
    checks=[]
    hold=None
    if valid:
        # The training interval selects the trial and the later interval vetoes
        # unsupported broadening. This is within-scan evidence only.
        tr=adjust(train,0.,steps=3)
        if np.isfinite(tr[0]):
            hold=loss(tr[1]*tr[3],test)
            if width_probe and enable["scale"]:
                trials=[]
                for du in (.008,.020,.035,.050):
                    rw,a=projected(evaluate(tr[2],du),train)
                    if np.isfinite(rw):trials.append((rw,du))
                if trials:
                    trial_u=min(trials)[1]
                    alt=adjust(train,trial_u,start=tr[2],steps=3)
                    alt_hold=loss(alt[1]*alt[3],test)
                    ok=alt[0]<tr[0]-.015 and alt_hold<hold-.015
                    checks.append(dict(delta_U=trial_u,train_rw=tr[0],test_rw=hold,
                        trial_train=alt[0],trial_test=alt_hold,accepted=bool(ok)))
                    if ok:
                        u=trial_u;hold=alt_hold;tr=alt
    reverse=None
    if valid and not width_probe and enable["lattice"]:
        late=adjust(test,0.,steps=3)
        if np.isfinite(late[0]):reverse=loss(late[1]*late[3],train)
    start=tr[2] if valid and np.isfinite(tr[0]) else 1.
    base=adjust(full,u,start,steps=4)
    # A poor prefix optimum must never override the undilated start.
    if start!=1 and projected(evaluate(1.,u),full)[0]<base[0]:
        base=adjust(full,u,1.)
    if u and projected(g0,full)[0]<base[0]:
        base=adjust(full,0.,1.)
        u,hold=0.,None
        checks[-1].update(accepted=False,rollback="full_window")
    rw,a,x,g=base
    if not np.isfinite(rw) or a<=0:raise InputError("nonphysical_fit","计算谱与实验谱不支持正尺度。")
    position(x,u)
    eng.setvar(eng.pscale,a)
    # Verify scale and state of the native model, including the last rejected step.
    eng.calc()
    pred=np.asarray(eng.getpdf_fit())
    if not np.allclose(pred,a*g,rtol=1e-7,atol=1e-8):
        raise InputError("projection_mismatch","尺度复算与原生模型不一致。")
    refined=eng.save_struct_string(1)
    rw=loss(pred,full)
    bands=[(r>=lo)&(r<hi) for lo,hi in [(1.5,6.),(6.,10.5),(10.5,15.),(15.,20.01)]]
    block=[loss(pred,b) if b.sum()>=15 and np.linalg.norm(y[b])>1e-9 else None for b in bands]
    summary=dict(a=cell[0]*x,b=cell[1]*x,c=cell[2]*x,alpha=cell[3],beta=cell[4],gamma=cell[5],
        r_points=len(r),atom_count=len(structure),scale=a,rw=rw,qdamp=s["qdamp"],qbroad=s["qbroad"],
        delta2=s["delta2"],weighting="1/dG²" if weighted else "等权",effective_delta_u=u)
    config=dict(s,source_format=fmt,radiation="X",effective_rmin=lo,removed_origin_point=bool(data[0,0]==0),
                lattice_constraint="uniform_scale" if enable["lattice"] else "fixed",
                **{"refine_"+k:v for k,v in enable.items()})
    # Leave one of eight evenly sized r intervals out of the loss at a time.
    energy=[]
    for idx in np.array_split(np.arange(len(r)),8):
        if len(idx)>=8 and r[idx[-1]]-r[idx[0]]>=max(2*gap,.5):
            energy.append([float(r[idx[0]]),float(r[idx[-1]]),float(w[idx]@(y[idx]**2)),
                           float(w[idx]@((y[idx]-pred[idx])**2))])
    if len(energy)!=8:energy=[]
    diag=dict(energy=energy,solver="variable_projection_v1",forward_calls=len(cache)+1,delta_U=u,
              width_checks=checks,early_to_late_rw=hold,late_to_early_rw=reverse,segments_rw=block,
              test_start_A=float(r[test][0]) if valid else None)
    notes=[]
    if u:notes.append(f"有效附加峰宽 ΔU = {u:g} Å²，已通过同次测量的分段检查。不能据此推断热位移。")
    if s["qmax"]==0:notes.append("实验模型未启用有限 Q 截断。")
    return dict(summary=summary,initial_cell=cell,engine="DiffPy PDFfit2 "+version("diffpy.pdffit2"),
                settings=config,warnings=notes,projection=diag,curves={"fit":np.column_stack((r,y,pred,y-pred)).tolist()},
                refined_structure=refined)
