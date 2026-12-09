from pathlib import Path
import sys,json,unittest,hashlib,ast,importlib.util
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'tmp/rna24_deps'),str(ROOT/'tmp/rna_expansion_deps'),str(ROOT/'script')]

class RepairTests(unittest.TestCase):
    def test_repair_preserves_original_and_resume_scope(self):
        module=ROOT/'script/repair_tahoe_notebook.py'
        self.assertTrue(module.exists(),'Need a repair that removes real empty cells without altering data scope')
        import repair_tahoe_notebook as repair
        import nbformat
        original=ROOT/'colab/tahoe_hepg2c3a_24h_hs578t_audit_drive_erro.ipynb'
        before=hashlib.sha256(original.read_bytes()).hexdigest()
        source=nbformat.read(original,as_version=4)
        cleaned,report=repair.repair_notebook(source)
        nbformat.validate(cleaned)
        self.assertEqual(hashlib.sha256(original.read_bytes()).hexdigest(),before)
        self.assertEqual(report['empty_markdown_removed'],289)
        self.assertFalse(any(c.cell_type=='markdown' and not c.source.strip() for c in cleaned.cells))
        codes=[c.source for c in cleaned.cells if c.cell_type=='code']
        self.assertEqual(sum('pipeline.run_extraction()' in s for s in codes),1)
        self.assertEqual(sum(s.startswith('MAX_EXPRESSION_GB = 400') for s in codes),0)
        config=next(s for s in codes if 'drive.mount' in s)
        self.assertIn('MAX_EXPRESSION_GB = 400',config)
        self.assertIn('EXTRACT_WORKERS = 6',config)
        for literal in ['virtualcell_tahoe_hepg2c3a_24h_v1','INCLUDE_HS578T = False','MATCHED_ONLY = False','SAVE_SINGLE_CELL = False','MAX_SHARDS = None']:
            self.assertIn(literal,config)
        oldboot=next(c.source for c in source.cells if c.cell_type=='code' and 'PAYLOAD = ' in c.source)
        newboot=next(s for s in codes if 'PAYLOAD = ' in s)
        def payload(src):
            return next(ast.literal_eval(x.value) for x in ast.parse(src).body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='PAYLOAD' for t in x.targets))
        self.assertEqual(payload(oldboot),payload(newboot))
        self.assertNotIn('widgets',cleaned.metadata)
        for c in cleaned.cells:
            if c.cell_type=='code':
                self.assertEqual(c.outputs,[]);self.assertIsNone(c.execution_count)
                compile(c.source,'cleaned-cell','exec')
        # Meaningful user/protocol text is preserved; only empty cells and redundant execution are removed.
        for c in source.cells:
            if c.cell_type=='markdown' and c.source.strip():self.assertIn(c.source,[x.source for x in cleaned.cells])
        again,_=repair.repair_notebook(cleaned)
        self.assertEqual(len(again.cells),len(cleaned.cells))

if __name__=='__main__':unittest.main(verbosity=2)
