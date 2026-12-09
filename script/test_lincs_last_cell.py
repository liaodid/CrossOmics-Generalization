"""Local smoke checks for the Colab last-cell replacement."""
from pathlib import Path
import sys,unittest,tempfile,json,types,io,gzip
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'tmp/rna24_deps'),str(ROOT/'tmp/rna_expansion_deps')]

class LastCellTests(unittest.TestCase):
    def test_skip_completed_and_add_progress_without_restarting_metadata(self):
        path=ROOT/'colab/lincs_last_cell_progress.py'
        self.assertTrue(path.exists(),'Need a directly pasteable last cell')
        from contextlib import contextmanager
        import contextlib
        payload=b'matrix-payload'*100
        packed=gzip.compress(payload)
        @contextmanager
        def get(url,**kwargs):
            yield types.SimpleNamespace(headers={'Content-Length':str(len(packed))},raw=io.BytesIO(packed))
        session=types.SimpleNamespace(get=get);calls=[]
        def run_phase(phase,*args,**kwargs):
            calls.append(phase)
            with session.get('https://example.invalid/file.gctx.gz',stream=True) as r:
                with gzip.GzipFile(fileobj=r.raw) as f:self.assertEqual(f.read(),payload)
            return {'complete':True,'n_samples':2,'n_genes':978}
        pipeline=types.SimpleNamespace(SESSION=session,run_phase=run_phase)
        with tempfile.TemporaryDirectory() as td:
            base=Path(td);out=base/'results/GSE70138';out.mkdir(parents=True)
            saved={'complete':True,'n_samples':1,'n_genes':978}
            (out/'COMPLETE.json').write_text(json.dumps(saved))
            for name in ['expression.h5ad','expression.npz','samples.csv','genes.csv']:(out/name).write_bytes(b'fixture')
            ns={'pipeline':pipeline,'BASE':base,'PHASES':['GSE70138','GSE92742'],'SCRATCH':base/'scratch',
                'prepared':{'GSE92742':('obs','genes')},'EXISTING_GCTX':{},'LANDMARKS_ONLY':True,
                'WRITE_CSV':False,'DELETE_LOCAL_GCTX_AFTER_SUCCESS':True,
                'atomic_json':lambda p,obj:p.write_text(json.dumps(obj))}
            logs=io.StringIO()
            with contextlib.redirect_stderr(logs):exec(compile(path.read_text(encoding='utf8'),str(path),'exec'),ns)
            self.assertEqual(calls,['GSE92742']);self.assertIn('LINCS',logs.getvalue())
            self.assertIs(session.get,get);self.assertEqual(ns['summaries']['GSE70138'],saved)
            # Exception during a later attempt must restore the session too.
            def fail(*a,**kw):raise RuntimeError('fixture failure')
            pipeline.run_phase=fail
            with self.assertRaisesRegex(RuntimeError,'fixture failure'):exec(path.read_text(encoding='utf8'),ns)
            self.assertIs(session.get,get)

if __name__=='__main__':unittest.main(verbosity=2)
