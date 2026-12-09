from pathlib import Path
import sys,unittest,types,contextlib
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'tmp/rna24_deps'),str(ROOT/'tmp/rna_expansion_deps'),str(ROOT/'script')]

class ResumeTests(unittest.TestCase):
    def test_quiet_resume_keeps_scope_and_targets(self):
        path=ROOT/'colab/tahoe_resume_quiet.py'
        self.assertTrue(path.exists(),'Need directly pasteable scoped resume cell')
        import rna_expansion_common as common
        original=common.tqdm;events=[]
        p=types.SimpleNamespace(SCOPE='same-scope',plans=[{'path':'existing-plan'}],OUT='old-output',
            WORK='old-checkpoints',target_keys={('sample','CVCL_1098')},EXTRACT_WORKERS=3,_network_bar=None)
        p.run_extraction=lambda:events.append(('run',p.EXTRACT_WORKERS,p.SCOPE,p.target_keys.copy()))
        p.finish=lambda *args,**kwargs:events.append(('finish',)) or {'complete':False}
        p.network_progress=lambda label:contextlib.nullcontext()
        ns={'pipeline':p,'protein':'snapshot','ASSETS':'assets','WRITE_CSV':False,'estimated_gb':336.63,'MAX_EXPRESSION_GB':400}
        try:
            exec(path.read_text(encoding='utf8'),ns)
            self.assertEqual(events[0],('run',6,'same-scope',{('sample','CVCL_1098')}))
            self.assertEqual(p.WORK,'old-checkpoints')
            with ns['QuietProgress'](total=None,desc='test') as bar:
                self.assertNotIn('{remaining}',bar.bar_format)
                self.assertGreaterEqual(bar.mininterval,5)
            p._network_bar=object()
            with self.assertRaisesRegex(RuntimeError,'停止'):exec(path.read_text(encoding='utf8'),ns)
        finally:common.tqdm=original

if __name__=='__main__':unittest.main(verbosity=2)
