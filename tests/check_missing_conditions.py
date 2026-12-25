"""Regression controls on synthetic data. Run from Paira worktree in its environment."""
import numpy as np
from pdfapp.bandlimit import infer
from pdfapp.experiment import prepare
from pdfapp.common import InputError
def verify():
 x=np.arange(0.,60.,.01)
 for name,y in [('sine',np.sin(x*21)),('linear',1-.05*x),('noise',np.random.default_rng(1).normal(size=len(x))),
                ('peak',np.exp(-.5*((x-2)/.15)**2)),('tail',sum(np.exp(-.5*((x-v)/.13)**2)for v in range(2,46,3)))]:
  assert not infer(x,y)['accepted'],name
 # Controlled cutoff in a band-limited signal, not an instrument calibration.
 n=len(x);freq=2*np.pi*np.fft.rfftfreq(n,.01)
 for q in (14.8,22.8,27.5,32.4):
  amp=np.random.default_rng(240).normal(size=len(freq))
  y=np.fft.irfft(1j*amp*(freq<=q))[:n]
  result=infer(x,y)
  assert result['accepted'] and abs(result['value']-q)<.5,(q,result)
  assert not infer(x[:800],y[:800])['accepted']
  short=infer(x[:2000],y[:2000])
  assert short['accepted'] and abs(short['value']-q)<.5
  assert not infer(x,y,qinst=8.)['accepted']
 text='# mode = xray\n# outputtype = gr\n#L r(Å) G(Å^-2)\n'+''.join(f'{r} {a}\n' for r,a in zip(x,y))
 def start(t,c,**kw):
  return prepare('fit',dict(config=c,pdf_text=t,structure_text='data_test',automatic_fit=True,**kw))
 a=start(text,{})
 assert a['qmax']==None and a['level']=='explore' and a['effective']['qmax']==a['bandwidth']['value']
 assert start(text,{'qmax':24},manual_fields=['qmax'])['effective']['qmax']==24
 assert start(text,{'qmax':0})['effective']['qmax']==0
 a=start('# qmax = 21\n# qdamp = 0.037\n# qbroad = 0.024\n'+text,dict(qdamp=0,qbroad=0))
 assert not a.get('bandwidth') and a['effective']['qdamp']==.037 and a['effective']['qbroad']==.024
 for raw,c in [(text.replace('xray','neutron'),{}),(text.replace('G(Å^-2)','g(Å^-2)'),{}),
               ('# window = lorch\n'+text,{}),('# qmax = 19\n'+text,dict(qmax=17)),('# qmax = 19\n# qmax = 18\n'+text,{})]:
  try:start(raw,c)
  except InputError:continue
  raise AssertionError('header conflict was not blocked')
 print('Synthetic bandwidth / refusal / manual and header controls OK')
if __name__=='__main__':verify()
