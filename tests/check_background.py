"""Run with PYTHONPATH=. in the worktree. Uses the documented evidence/ni inputs."""
from pathlib import Path
import json
import numpy as np
from pdfapp.common import InputError
from pdfapp.examples import load_example
from pdfapp.reduction import reduce

def main():
    d=Path(__file__).resolve().parents[1]/"evidence"/"ni"
    sample=next(d.glob("ni*.chi")).read_text()
    bg=next(d.glob("kap*.chi")).read_text()
    config=dict(axis="two_theta",axis_unit="degrees",wavelength=.142774,composition="Ni",
                density=8.90,background_scale=1,qmin=.5,qmax=26,rmax=20,rstep=.02)
    def run(**kwargs):
        return reduce(sample,bg,{**config,**kwargs})
    old=run(reduction_method="kmn")
    auto=run()
    c=auto["calibration"]
    assert c["applied"] and c["after"]["check_rmse"] < c["before"]["check_rmse"]
    assert .98 < auto['summary']['high_q_mean_s'] < 1.02
    q,j,s,f=np.array(auto["curves"]["reciprocal"]).T
    np.testing.assert_allclose(j,np.array(old["curves"]["reciprocal"])[:,1]-c["flat"])
    np.testing.assert_allclose(f,q*(s-1))
    assert min(j)>0 and min(s)>=0 and np.all(np.isfinite(f))
    assert auto["summary"]["sample_q_max"] < 28.1
    cut=reduce(*['\n'.join(v.splitlines()[:-348]) for v in (sample,bg)],config)
    assert cut["curves"]==auto["curves"]
    for overrides in ({"window":"lorch"},{"qmax":16.},{"qmin":2.}):
        assert run(**overrides)["curves"]==run(reduction_method="kmn",**overrides)["curves"]
    for item in ("ni-raw","glass"):
        a=load_example(item)
        args=(a["sample_text"],a["background_text"])
        original=reduce(*args,dict(a["config"],reduction_method="kmn"))
        assert reduce(*args,a["config"])["curves"]==original["curves"]
    for kw,code in ((dict(qmax=30),"zero_tail"),(dict(reduction_method="wrong"),"invalid_reduction_method")):
        try:
            run(**kw)
        except InputError as error:
            assert error.code==code
        else:
            raise AssertionError(code)
    print(json.dumps({"passed":True,"calibration":c},ensure_ascii=False))

if __name__=="__main__":
    main()
