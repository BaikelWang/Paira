"""Controls for blocked component screening and conditional groups."""
import numpy as np
from pdfapp.components import scan, sheets, references
from pdfapp.model_review import gate
from pdfapp.common import InputError
from pdfapp.experiment import inspect_curve
x=np.arange(1.30,10.001,.01)
def family(xs,s):
    return sum(np.exp(-.5*((x-u)/s)**2)for u in xs)
a=family([1.8,3.5,4.7,6.4,7.6,9.4],.07)
b=family([2.4,3.,4.1,5.3,6.9,8.3],.10)
c=family([2.7,3.8,5.,5.9,7.95,8.9],.15)
def model(t,name):
    return t,dict(family=name,kind=name,name=name)
bank=[model(a,'input'),model(b,'substrate'),model(c,'amorphous')]
for w in [np.ones_like(x),np.linspace(1.,2.,len(x))]:
    for y in (a,a+.1*family([2.4],.08),a+.005*np.sin(x)):
        assert scan(x,y,w,25,bank) is None
    mix=scan(x,a+.65*b+.33*c,w,25,bank)
    assert mix['cv']<1e-7 and abs(mix['trial'])<1e-7
    assert np.allclose([d['scale']for d in mix['components']],[1.,.65,.33])
    assert scan(x,a-.7*b,w,25,bank) is None
    assert scan(x,a+.9*b,w,25,[bank[0],model(a+.001*b,'alias')])is None
def curve(y):
    return '# probe = xray\n# quantity = G\n# q_unit = A^-1\n# qmin = 0.01\n# qmax = 25\n# window = none\n# r (A) G(r) (A^-2)\n'+''.join(f'{u:.2f} {v}\n'for u,v in zip(x,y))
test=dict(automatic_fit=True,structure_text='data_x',config=dict(rmin=1.3,rmax=10))
ref=inspect_curve(curve(a))
references(dict(test,substrate_text=curve(b),amorphous_text=curve(c)),ref)
for z in [curve(a*3),curve(b).replace('25\n','18\n',1),curve(b).replace('xray','neutron'),curve(b).replace('none','lorch')]:
    try:references(dict(test,substrate_text=z),ref)
    except InputError:pass
    else:raise AssertionError('reference should be blocked')
p=dict(id=1,group=dict(accepted=True,pairs=['A','B']),primary=None,distances=[],status='mixed',support='group')
gate(dict(peaks=[p],distances=[]),dict(phase=dict(status='no_gain'),identified=True,multi=dict(components=[{}])))
assert not p['group']['accepted'] and p['support']=='review'
print('Component controls OK')
