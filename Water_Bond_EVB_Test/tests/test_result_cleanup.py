"""Cleaning generated results must preserve inputs/configs/dependencies and not follow links."""
import sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from clean_water_results import clean


class ResultCleanupTests(unittest.TestCase):
    def test_removes_results_but_preserves_configs_sources_and_inputs(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);out=root/'outputs';out.mkdir()
            for name in ('configs','voth_reference_tools','profile','fep','voth_calibration'):
                (out/name).mkdir();(out/name/'keep_or_remove').write_text(name)
            (root/'inputs').mkdir();(root/'inputs/parameters.json').write_text('input')
            removed=clean(root)
            self.assertEqual(set(removed),{'profile','fep','voth_calibration'})
            self.assertTrue((out/'configs/keep_or_remove').exists())
            self.assertTrue((out/'voth_reference_tools/keep_or_remove').exists())
            self.assertEqual((root/'inputs/parameters.json').read_text(),'input')

    def test_does_not_follow_links_outside_results(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);(root/'outputs').mkdir();(root/'elsewhere').mkdir()
            saved=root/'elsewhere/input';saved.write_text('preserve')
            (root/'outputs/old_run').symlink_to(root/'elsewhere',target_is_directory=True)
            clean(root)
            self.assertEqual(saved.read_text(),'preserve')
            (root/'outputs').rmdir();(root/'outputs').symlink_to(root/'elsewhere',target_is_directory=True)
            with self.assertRaisesRegex(RuntimeError,'symlinked'):clean(root)
