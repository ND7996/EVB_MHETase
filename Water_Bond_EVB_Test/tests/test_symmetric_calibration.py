"""Protect the symmetric zero-offset constraint and single-replica exploratory provenance."""
import json
import sys
import tempfile
import unittest
from argparse import Namespace
from pathlib import Path
from unittest.mock import Mock, patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import water_protocol as protocol


class SymmetricCalibrationTests(unittest.TestCase):
    def test_offset_is_fixed_and_single_replica_output_remains_exploratory(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);raw=root/'replica_101_raw.json';raw.write_text('{}')
            cfg={'status':'reviewed_ready','target_dg_dagger_kcal_mol':3.,'target_dg0_kcal_mol':0.,
                 'temperature_kelvin':300.,'n_gap_bins':40,'min_points_per_bin':20,
                 'initial_offset_kcal_mol':60.,'target_provenance':'illustrative_test_only'}
            path=root/'config.json';path.write_text(json.dumps(cfg))
            engine=Mock()
            engine.fit_evb_parameters_replicas.return_value={
                'best_couplings_kcal_mol':{('product','reactant'):25.},'best_offsets_kcal_mol':{},
                'best_dg_dagger_kcal_mol':3.,'best_dg0_kcal_mol':0.,'objective_kcal2_mol2':0.,
                'optimizer':{'success':True},'warnings':[],
                'best_replica_result':{'replicas':[{'thermochemistry':{'dg_dagger_kcal_mol':3.,'dg0_kcal_mol':0.}}]}}
            report={'ready_for_fit':False,'sampling_checks_passed':True}
            with patch.object(protocol,'OUT',root),patch.object(protocol,'diagnose',return_value=report),patch.object(protocol,'_record_paths',return_value=[raw]),patch.object(protocol,'_read_records',return_value=()),patch.object(protocol,'_build_evb',return_value=engine):
                protocol.fit(path,Namespace(run=True,exploratory=True))
            kwargs=engine.fit_evb_parameters_replicas.call_args.kwargs
            self.assertEqual(kwargs['diabatic_offset_pattern'],[])
            self.assertEqual(kwargs['initial_offsets_kcal_mol'],{})
            self.assertEqual(kwargs['minimum_replicas_per_bin'],1)
            saved=json.loads((root/'fit/fit_exploratory.json').read_text())
            self.assertEqual(saved['best_offsets_kcal_mol']['product'],0.)
            self.assertTrue(saved['symmetric_offset_fixed'])
            self.assertEqual(saved['status'],'exploratory_unvalidated')
            self.assertTrue(any('Only one replica' in x for x in saved['validation_errors']))
            self.assertFalse(any('coverage or overlap' in x for x in saved['validation_errors']))

    def test_old_nonsymmetric_fit_offset_cannot_be_plotted_for_new_model(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'fit.json'
            p.write_text(json.dumps({'status':'exploratory_unvalidated','exploratory':True,
                'best_couplings_kcal_mol':{'product:reactant':20.},'best_offsets_kcal_mol':{'product':60.}}))
            with self.assertRaisesRegex(RuntimeError,'zero state offset'):
                protocol._fit_values(p,exploratory=True)

    def test_physical_template_has_no_assumed_barrier_and_zero_offset(self):
        root=Path(__file__).resolve().parents[1]
        physical=json.loads((root/'configs/fit_targets.template.json').read_text())
        self.assertIsNone(physical['target_dg_dagger_kcal_mol'])
        self.assertEqual(physical['initial_offset_kcal_mol'],0.)


if __name__=='__main__':unittest.main()
