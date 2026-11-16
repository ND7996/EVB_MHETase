"""Optional instructor-build regression: preserve existing Word proposal content."""
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parents[1]
try:
    import pymupdf
    from lxml import etree as ET
    AVAILABLE=True
except ImportError:AVAILABLE=False


@unittest.skipUnless(AVAILABLE,'Optional instructor build requires PyMuPDF/lxml.')
class ProposalPreservationTests(unittest.TestCase):
    def test_idempotent_tagged_addendum_preserves_original_parts(self):
        sys.path.insert(0,str(ROOT/'scripts'))
        import update_native_progress_proposal as module
        with tempfile.TemporaryDirectory(prefix='proposal_unit_test_') as directory:
            repo=Path(directory);dest=repo/'WT_OpenMM_Start/project_docs';dest.mkdir(parents=True)
            original=ROOT/'project_docs/MHETase_project_proposal_updated_with_Kemp_EVB_Workshop.docx'
            target=dest/original.name;shutil.copyfile(original,target)
            demo=repo/'Kemp_EVB/demo_results';(demo/'native_q6_replicas').mkdir(parents=True);(demo/'native_q6_short').mkdir()
            # Synthetic numbers are only an ephemeral packaging fixture, never results.
            (demo/'native_q6_replicas/replica_statistics.json').write_text(json.dumps({'n':2,'replica_seeds':[101,202],'barriers_kcal_mol':[8,12],'mean_barrier_kcal_mol':10,'sample_sd_kcal_mol':2.828,'sem_kcal_mol':2}))
            svg='<svg xmlns="http://www.w3.org/2000/svg" width="200" height="100"><rect width="200" height="100" fill="white"/><path d="M10 90L100 10L190 90" stroke="blue" fill="none"/></svg>'
            (demo/'native_q6_short/profile.svg').write_text(svg);(demo/'native_q6_replicas/replicas.svg').write_text(svg)
            old_repo=module.REPO;module.REPO=repo
            try:
                with ZipFile(original) as z:before={p:z.read(p) for p in z.namelist()}
                module.update();module.update()
                with ZipFile(target) as z:
                    self.assertIsNone(z.testzip())
                    for name,data in before.items():
                        if name not in ['word/document.xml','word/_rels/document.xml.rels'] and not name.startswith('word/media/native_progress_20261116_'):self.assertEqual(z.read(name),data,name)
                    root=ET.fromstring(z.read('word/document.xml'));old=ET.fromstring(before['word/document.xml'])
                    tags=root.findall('.//{'+module.W+'}tag');self.assertEqual(sum(t.get('{'+module.W+'}val')==module.TAG for t in tags),1)
                    self.assertEqual(root.nsmap,old.nsmap)
                    self.assertEqual(len([p for p in z.namelist() if 'native_progress_20261116_' in p]),2)
            finally:module.REPO=old_repo


if __name__=='__main__':unittest.main()
