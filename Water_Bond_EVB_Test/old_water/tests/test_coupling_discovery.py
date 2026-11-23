"""Protect experiment selection: ambiguity, incomplete replicas and old-model records."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
import scan_water_couplings as scan


class CouplingDiscoveryTests(unittest.TestCase):
    def make_run(self, root, name, *, fingerprint=None, seeds=(101,), written=(101,), status='raw_records_collected'):
        run = root/name if name else root
        fep = run/'fep'
        fep.mkdir(parents=True)
        (fep/'fep_run_summary.json').write_text(json.dumps({'status':status,'replica_seeds':list(seeds)}))
        for seed in written:
            (fep/f'replica_{seed}_raw.json').write_text(json.dumps({
                'model_fingerprint':scan.protocol.model_fingerprint() if fingerprint is None else fingerprint}))
        return run

    def test_root_and_nested_runs_are_discovered_and_fep_path_is_accepted(self):
        for name in ('', 'my_trial'):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as directory:
                root=Path(directory)
                run=self.make_run(root,name)
                selected,paths=scan.resolve_run(search_root=root)
                self.assertEqual(selected,run)
                self.assertEqual(len(paths),1)
                self.assertEqual(scan.resolve_run(run/'fep')[0],run)

    def test_distinct_valid_runs_require_explicit_choice(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            first=self.make_run(root,'trial')
            second=self.make_run(root,'longer')
            with self.assertRaisesRegex(RuntimeError,'Several compatible completed runs') as error:
                scan.resolve_run(search_root=root)
            self.assertIn(str(first),str(error.exception))
            self.assertIn(str(second),str(error.exception))
            self.assertEqual(scan.resolve_run(second)[0],second)

    def test_old_and_partial_runs_are_not_selected(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            self.make_run(root,'old',fingerprint={})
            self.make_run(root,'missing_replica',seeds=(101,202))
            self.make_run(root,'running',status='running')
            with self.assertRaisesRegex(FileNotFoundError,'No compatible completed FEP run'):
                scan.resolve_run(search_root=root)

    def test_numbered_destinations_preserve_previous_results(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            first=scan.create_destination(root)
            marker=first/'keep.txt';marker.write_text('existing result')
            second=scan.create_destination(root)
            self.assertEqual(second.name,'coupling_scan_02')
            self.assertEqual(marker.read_text(),'existing result')
            with self.assertRaises(FileExistsError):
                scan.create_destination(root,first)

    def test_missing_run_explains_how_to_choose_external_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(FileNotFoundError,'--run-dir'):
                scan.resolve_run(search_root=Path(directory))
