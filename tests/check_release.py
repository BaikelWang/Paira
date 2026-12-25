"""Offline tests for missing metadata, failed workers and selective peak demotion."""
import contextlib, io, tempfile
from types import SimpleNamespace as NS
from pathlib import Path
from unittest.mock import patch
import numpy as np
from pdfapp import sequence as q
from pdfapp.discovery import mark_rival

def queue():
    with tempfile.TemporaryDirectory() as folder, patch.object(q,'HOME',Path(folder)),patch.object(q,'Thread'):
        q.start()
        with q.db() as con:
            con.execute('INSERT INTO jobs VALUES(?,?,?,?,?)',('J',0,'queued',q.__version__,q.pack({'input_kind':'detector'})))
            for i in (0,1,2):
                con.execute('INSERT INTO frames VALUES(?,?,?,?,?,?,?,?)',('J',i,q.pack({'id':str(i)}),q.pack(''),'queued',0,None,None))
        def result(ex):
            s=dict(adequacy=None,best_single='a',best_pair='ab',single=[],pairs=[{'rw':.11}],diagnostics={'failures':[]},status='candidate_pair_supported',catalog_sha256='test')
            return NS(returncode=0,stdout=q.encode(dict(result=dict(comparison=s,observed=[],experiment=ex))))
        err=io.StringIO()
        with patch.object(q.subprocess,'run',side_effect=[result(None),RuntimeError('sentinel failure'),result({'level':'ready'})]),patch('pdfapp.evidence_rules.curve_signature',return_value={}),contextlib.redirect_stderr(err):
            for i in range(4):assert q.run_one()
            assert not q.run_one()
        assert 'sentinel failure' in err.getvalue()
        with q.db() as con:
            rows=con.execute('SELECT * FROM frames ORDER BY ord').fetchall()
            assert [r['status'] for r in rows]==['done','failed','done']
            a,b,c=[q.unpack(r['summary']) for r in rows]
            assert a['supported_pair'] is None and not a['pair_eligible'] and a['mass_fraction'] is None
            assert b['error']['code']=='frame_exception'
            assert c['pair_eligible'] and c['supported_pair']=='ab'
            con.execute("UPDATE jobs SET status='running'")
            con.execute("UPDATE frames SET status='running' WHERE ord=1")
        assert q.run_one()
        with q.db() as con:
            assert con.execute('SELECT status FROM jobs').fetchone()[0]=='interrupted'
            assert con.execute("SELECT count(*) FROM frames WHERE status='running'").fetchone()[0]==0

def overlap():
    x=np.linspace(1.,7.,601);tag='B · X–X'
    model=NS(radii={tag:np.array([2.1,4])},mixed={tag:np.array([])},meta={'cod':'TEST'},
             parts=lambda _: {tag:np.exp(-((x-2.1)/.05)**2)})
    answer={}
    mark_rival(answer,model,{'p':[[0.]]},x,25.,[{'r':r}for r in (2.,2.4,4.)])
    assert [p['r'] for p in answer['overlap_checks']]==[2.]
    assert 'TEST' in answer['overlap_checks'][0]['names'][0]

def optional_catalogue():
    """A missing COD snapshot must leave the supplied model usable."""
    import os
    from unittest.mock import Mock
    from pdfapp import components, discovery, experiment, model_review

    with patch.dict(os.environ, {'PAIRA_THEORY_DIR': ''}):
        x = np.linspace(1.5, 12, 150)
        note = {'audit': {'elements': ['Ni'], 'extra': []}}
        model_review.screen({'settings': {'qmax': 30}, 'summary': {}}, None, None,
                            np.column_stack((x, x, x)), None, note, False, [])
        assert note['phase']['status'] == 'limited' and not note['phase']['tested']
        assert 'COD' in note['phase']['title']
        assert not list(components.bank(x, x, x, {}, {}, {}))
        phase = Mock(meta={'origin': 'upload'}, large=False, role='A', elements=['Ni'])
        base = {'possible': ['A']}
        discovery.discover([phase], base, {(phase,): {}}, None, x, x, x, 30, False, False, [], [])
        assert base['discovery']['state'] == 'limited' and not base['discovery']['accepted']

    for cutoff in (0, 25):
        result = {'diagnostics': {'settings': {'qmax': cutoff}}}
        meta = {'level': 'explore', 'effective': {}, 'warnings': []}
        experiment.bind(result, meta, 'search')
        assert result['experiment']['effective']['model_qmax_assumed'] == cutoff
        assert bool(meta['warnings']) == (cutoff == 0)


if __name__=='__main__':
    queue()
    overlap()
    optional_catalogue()
    print('Release queue, competing shell and optional catalogue checks passed')
