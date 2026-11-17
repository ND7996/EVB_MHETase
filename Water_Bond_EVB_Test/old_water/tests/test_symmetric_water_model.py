"""Chemistry-definition and stale-model regression checks for the seven-atom test."""
import copy
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import water_evb_trial as driver
import water_protocol as protocol


class SymmetricWaterTests(unittest.TestCase):
    def test_seven_atoms_charge_conserved(self):
        report=driver.validate_inputs()
        self.assertEqual(report['atom_count'],7)
        self.assertEqual(report['total_charges_e'],{'reactant':1.0,'product':1.0})

    def test_states_are_hydronium_and_water_with_ion_swapped(self):
        for state, expected in [('reactant',[(0,3,1.),(4,2,0.)]),('product',[(0,2,0.),(4,3,1.)])]:
            bonds=driver.P[f'{state}_bonds_zero_based']
            q=driver.P['states'][state]['charges_e']
            for oxygen, hydrogen_count, charge in expected:
                neighbors=[b if a==oxygen else a for a,b in bonds if oxygen in (a,b)]
                self.assertEqual(len(neighbors),hydrogen_count)
                self.assertTrue(all(driver.ELEMENTS[n]=='H' for n in neighbors))
                self.assertAlmostEqual(q[oxygen]+sum(q[n] for n in neighbors),charge)

    def test_invalid_charge_is_rejected(self):
        data=copy.deepcopy(driver.P);data['states']['product']['charges_e'][0]+=.5
        with patch.object(driver,'P',data):
            with self.assertRaisesRegex(ValueError,'charges differ'):
                driver.validate_inputs()

    def test_angle_cannot_span_a_broken_bond(self):
        data=copy.deepcopy(driver.P);data['states']['product']['angles'].append([1,0,2,1.8])
        with patch.object(driver,'P',data):
            with self.assertRaisesRegex(ValueError,'missing bond'):
                driver.validate_inputs()

    def test_installed_package_does_not_need_source_environment_variable(self):
        with patch.dict(os.environ):
            os.environ.pop('EVBOPENMM_SRC',None)
            self.assertEqual(driver.build().states['reactant'].n_atoms,7)

    def test_legacy_records_cannot_be_used_with_new_model(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);(root/'fep').mkdir()
            for seed in [101,202]:
                (root/f'fep/replica_{seed}_raw.json').write_text('{}')
            with patch.object(protocol,'OUT',root):
                with self.assertRaisesRegex(RuntimeError,'older/different water model'):
                    protocol._record_paths()

    def test_matching_fingerprint_is_required_for_each_replica(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);(root/'fep').mkdir()
            for seed in [101,202]:
                (root/f'fep/replica_{seed}_raw.json').write_text(json.dumps({'model_fingerprint':driver.model_fingerprint()}))
            with patch.object(protocol,'OUT',root):
                self.assertEqual(len(protocol._record_paths()),2)
                (root/'fep/replica_202_raw.json').write_text(json.dumps({'model_fingerprint':{'wrong':'model'}}))
                with self.assertRaisesRegex(RuntimeError,'older/different water model'):
                    protocol._record_paths()

    def test_single_replica_is_readable_but_two_can_be_required(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);(root/'fep').mkdir()
            (root/'fep/replica_101_raw.json').write_text(json.dumps({'model_fingerprint':driver.model_fingerprint()}))
            with patch.object(protocol,'OUT',root):
                self.assertEqual(len(protocol._record_paths()),1)
                with self.assertRaisesRegex(FileNotFoundError,'At least 2'):
                    protocol._record_paths(min_replicas=2)

    def test_run_manifest_excludes_old_unused_replica(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);(root/'fep').mkdir()
            for seed in [101,202]:
                (root/f'fep/replica_{seed}_raw.json').write_text(json.dumps({'model_fingerprint':driver.model_fingerprint()}))
            (root/'fep/fep_run_summary.json').write_text(json.dumps({'status':'raw_records_collected','replica_seeds':[101]}))
            with patch.object(protocol,'OUT',root):
                paths=protocol._record_paths()
                self.assertEqual([p.name for p in paths],['replica_101_raw.json'])


if __name__=='__main__':unittest.main()
