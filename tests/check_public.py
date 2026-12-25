"""Offline checks. All temporary jobs and exports belong to this process."""
import io, json, os, subprocess, sys, tempfile, time, urllib.request, urllib.error, zipfile
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
full = '--full-check' in sys.argv
def check(ok, hint):
    if not ok:
        raise RuntimeError(hint)
def report(name, value):
    print('[PASS]', name, value, flush=True)

def exercise(base):
    client=urllib.request.build_opener(urllib.request.ProxyHandler({}))
    def api(path, data=None, raw=False,ctype='application/json',negative=False):
        if data is not None and not isinstance(data, bytes):
            data=json.dumps(data).encode('utf8')
        req=urllib.request.Request(base+path, data, {'Content-Type':ctype})
        try:
            with client.open(req, timeout=380) as response:
                b=response.read()
        except urllib.error.HTTPError as exc:
            reason=exc.read().decode('utf8','replace')[:400]
            if negative and exc.code==422: return json.loads(reason)
            raise RuntimeError(f'{path} -> {exc.code} {reason}') from exc
        check(not negative,'Expected rejection of duplicate inputs')
        return b if raw else json.loads(b)
    health=api('/api/health')
    check(health['status']=='ok' and health['version']=='0.6.25',health)
    check(health['theory'] is None, 'expected the bundled catalogue')
    check(isinstance(api('/api/examples')['optional'], list), 'optional examples')
    home = api('/',raw=True)
    check(b'data-quick-demo="gr-ni"' in home and b'data-optional="ni-raw" hidden' in home, 'example visibility')
    for u in ['/','/sequence','/static/app.js','/static/report-workbench.js','/static/style.css']:
        check(len(api(u,raw=True))>500,u)
    report('Paira',health['version'])
    samples={k:api('/api/examples/'+k) for k in ('ni','gr-ni','glass')}
    image=api('/api/examples/esrf-lab6.edf',raw=True)
    seq=api('/api/sequence/example')
    check(len(seq['frames'])==17 and len(image)>100000,'examples')
    report('offline examples','3 + EDF + 17-frame series')
    res=api('/api/reduce',samples['glass'])
    check(len(res['curves']['reciprocal'])>100,'I(Q)')
    report('SiO2 reduction',len(res['curves']['reciprocal']))
    dup=api('/api/reduce',dict(samples['glass'],background_text=samples['glass']['sample_text']),negative=True)
    check(dup['error']['code']=='identical_sample_background',dup)
    report('negative control',dup['error']['code'])
    fit=api('/api/fit',dict(samples['ni'],automatic_fit=True,estimate_qdamp=True))
    rw=fit['summary']['rw']
    check(0<rw<.12 and 3.48<fit['summary']['a']<3.56,'Ni fit failed')
    report('Ni G(r) refinement',f"Rw={rw:.5%} a={fit['summary']['a']:.5f} A")
    search=api('/api/search',samples['gr-ni'])
    check(search['ranked'] and search['ranked'][0]['id']=='ni_fcc',search['status'])
    report('Ni candidate search',search['ranked'][0]['id'])
    if not full:return
    bound='pdfapp05asciiboundary'
    body=(f'--{bound}\r\nContent-Disposition: form-data; name="config"\r\n\r\n{{}}\r\n--{bound}\r\nContent-Disposition: form-data; name="image"; filename="lab6.edf"\r\nContent-Type: application/octet-stream\r\n\r\n'.encode()+image+f'\r\n--{bound}--\r\n'.encode())
    result=api('/api/preview',body,ctype='multipart/form-data; boundary='+bound)
    check(result and 'error' not in result,'EDF preview')
    report('LaB6 EDF','preview via imaging worker')
    mix=api('/api/mixture',samples['gr-ni'])
    check(mix['best_single'] and mix['weight_fraction']['status']=='withheld','mixture')
    report('model comparison',mix['status']+' mass fraction withheld')
    key=api('/api/sequence',seq)['id']
    path='/api/sequence/'+key
    end=time.monotonic()+600
    while True:
        state=api(path)
        if state['status'] in ('finished','cancelled','interrupted'):break
        check(time.monotonic()<end,'timeout')
        time.sleep(1)
    check(len(state['frames'])==17 and all(row['status']=='done' for row in state['frames']),[f['status'] for f in state['frames']])
    check(len(api(path+'/heatmap')['rows'])==17,'heatmap')
    with zipfile.ZipFile(io.BytesIO(api(path+'/zip',raw=True))) as z:
        check(z.testzip() is None and len(z.namelist())>1,'sequence archive')
        report('SrFe2As2',f"17/17, heatmap + ZIP ({len(z.namelist())} entries)")

if __name__=='__main__':
    os.chdir(ROOT)
    with tempfile.TemporaryDirectory(prefix='pdfapp-test-') as td:
        env=dict(os.environ,PDFAPP_SEQUENCE_HOME=td+'/jobs',MPLCONFIGDIR=td+'/mpl',HOME=td,XDG_CACHE_HOME=td+'/cache')
        env.pop('PAIRA_THEORY_DIR',None)
        env.pop('PAIRA_VALIDATED_SNAPSHOT',None)
        with tempfile.TemporaryFile() as log:
            proc=subprocess.Popen([sys.executable,'-B','-m','pdfapp','--port','0'],cwd=ROOT,env=env,stdout=subprocess.PIPE,stderr=log)
            try:
                line=proc.stdout.readline().decode().strip()
                check(line.startswith('Paira listening at http://127.0.0.1:'),line)
                exercise(line.split()[-1])
            except Exception:
                log.seek(0)
                print(log.read().decode('utf-8','replace')[-1200:],file=sys.stderr)
                raise
            finally:
                proc.terminate()
                try:proc.wait(6)
                except subprocess.TimeoutExpired:proc.kill();proc.wait()
    print('ALL PASSED')
