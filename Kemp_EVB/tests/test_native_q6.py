"""Native preparation must preserve the stage chain and label reconstruction."""
from pathlib import Path
import re
import sys
import tempfile
import unittest
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from native_q6 import prepare,resume_manifest,run


class NativeQ6Tests(unittest.TestCase):
    def test_full_stage_chain_is_continuous_and_provenance_explicit(self):
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)/'new';manifest=prepare(out)
            self.assertEqual(len(manifest['steps']),65)
            self.assertFalse(manifest['exact_original_run_scripts_recovered'])
            previous=None
            for stage in manifest['steps']:
                text=(out/stage['input']).read_text()
                self.assertNotIn('SYSTEM_',text);self.assertNotIn('@SEED',text)
                self.assertTrue(stage['source_sha256'])
                if previous:
                    restart=re.search(r'(?m)^restart\s+(\S+)',text).group(1)
                    self.assertEqual(restart,previous,stage['input'])
                previous=re.search(r'(?m)^final\s+(\S+)',text).group(1)
            self.assertEqual(previous,'fep_000.re')
            self.assertIn('1.00   0.00',(out/'fep_100.inp').read_text())
            self.assertIn('0.00   1.00',(out/'fep_000.inp').read_text())
            with self.assertRaises(FileExistsError):prepare(out)

    def test_short_native_check_cannot_be_called_production(self):
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)/'new';m=prepare(out,initial_check=True)
            self.assertEqual(len(m['steps']),1)
            self.assertTrue(m['initial_execution_check_only']);self.assertFalse(m['physical_barrier_available'])
            text=(out/m['steps'][0]['input']).read_text()
            self.assertRegex(text,r'(?m)^steps\s+50\s*$')
            self.assertNotIn('3987',text)
            self.assertFalse(list(out.glob('fep_*.inp')))

    def test_short_workshop_preserves_windows_but_changes_sampling(self):
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)/'new';m=prepare(out,short_workshop=True)
            self.assertEqual(len(m['steps']),65)
            self.assertTrue(m['shortened_workshop_protocol'])
            self.assertEqual(len(list(out.glob('fep_*.inp'))),51)
            self.assertRegex((out/'fep_100.inp').read_text(),r'(?m)^steps\s+200\s*$')
            self.assertIn('0.596 20',(out/'qfep_related_protocol.inp').read_text())
            with self.assertRaises(ValueError):resume_manifest(out,101,False,False)

    def test_resume_refuses_changed_input_or_seed(self):
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)/'new';prepare(out,initial_check=True)
            with self.assertRaises(ValueError):resume_manifest(out,202,True)
            manifest=resume_manifest(out,101,True)
            (out/manifest['steps'][0]['input']).write_text('altered')
            with self.assertRaises(ValueError):resume_manifest(out,101,True)

    def test_completed_stage_is_skipped_only_with_a_restart(self):
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)/'new';manifest=prepare(out,initial_check=True)
            log=out/(manifest['steps'][0]['input']+'.log');log.write_text('terminated normally')
            (out/'dyn_min_wat_noshake.re').write_bytes(b'completed restart')
            with patch('native_q6.subprocess.run') as execute:
                run(out,manifest,'/not-needed-for-completed-stage',resume=True)
                execute.assert_not_called()
