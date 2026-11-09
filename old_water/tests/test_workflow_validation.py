"""Regression checks for the failed fit reported in the uploaded water run."""
import sys
import json
import hashlib
import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from water_protocol import _fit_errors, _fit_values, _validate_targets, _merge_refinement, _bounded_step, SamplingBudgetExpired
from evbopenmm.models import FEPWindowRecord
from plot_water_profile import plot


class FitValidationTests(unittest.TestCase):
    def test_rejects_uploaded_incompatible_targets(self):
        with self.assertRaisesRegex(ValueError, 'Incompatible targets'):
            _validate_targets(dict(target_dg_dagger_kcal_mol=20.0, target_dg0_kcal_mol=60.0))

    def test_accepts_labeled_demo_targets(self):
        _validate_targets(dict(target_dg_dagger_kcal_mol=20.0, target_dg0_kcal_mol=0.0))

    def test_rejects_missing_reference_values(self):
        with self.assertRaisesRegex(ValueError, 'finite'):
            _validate_targets(dict(target_dg_dagger_kcal_mol=20.0, target_dg0_kcal_mol=None))

    def test_optimizer_success_cannot_approve_undefined_thermochemistry(self):
        errors = _fit_errors(dict(optimizer={'success': True}, best_dg_dagger_kcal_mol=None,
                                 best_dg0_kcal_mol=None))
        self.assertEqual(len(errors), 2)

    def test_manually_reviewed_failed_fit_is_still_rejected(self):
        failed = dict(status='reviewed_candidate', optimizer={'success': True},
                      best_dg_dagger_kcal_mol=None, best_dg0_kcal_mol=None)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'fit.json'
            path.write_text(json.dumps(failed))
            with self.assertRaisesRegex(RuntimeError, 'unresolved'):
                _fit_values(path)

    def test_svg_does_not_connect_across_missing_bins(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            replica = root/'replica_1'
            replica.mkdir()
            (replica/'evb_profile.csv').write_text(
                'gap_center,evb_ground_free_energy\n-2,0\n-1,1\n0,\n1,2\n2,0\n')
            destination = root/'plot.svg'
            plot(root, destination)
            self.assertEqual(destination.read_text().count('<polyline'), 2)

    def test_energy_gap_axis_marks_zero_without_recentering_points(self):
        import xml.etree.ElementTree as ET
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            replica = root/'replica_1'
            replica.mkdir()
            (replica/'evb_profile.csv').write_text(
                'gap_center,evb_ground_free_energy\n-3,0\n1,2\n5,0\n')
            destination = root/'plot.svg'
            plot(root, destination)
            svg = ET.fromstring(destination.read_text())
            tags = {'s':'http://www.w3.org/2000/svg'}
            zero = svg.find("s:g/s:path[@id='energy-gap-zero']", tags)
            self.assertIsNotNone(zero)
            tick = svg.find("s:g/s:text[@data-axis='x'][@data-value='0']", tags)
            self.assertEqual(tick.text,'0')
            points = svg.findall('s:g/s:circle', tags)
            # Symmetric [-5,5] limits put the original x=1 peak at 592, not at zero (510).
            self.assertAlmostEqual(float(points[1].attrib['cx']),592.)

    def test_defined_mean_cannot_hide_failed_replica(self):
        result = dict(optimizer={'success': True}, best_dg_dagger_kcal_mol=20.0,
                      best_dg0_kcal_mol=0.0,
                      replica_thermochemistry=[{'dg_dagger_kcal_mol': None, 'dg0_kcal_mol': None}])
        self.assertIn('replica 1 has unresolved thermochemistry', _fit_errors(result))

    def test_refinement_preserves_old_samples_and_window_index(self):
        original = FEPWindowRecord(index=7, lambda_values=(.48,.52), samples=('old',))
        fresh = FEPWindowRecord(index=0, lambda_values=(.48,.52), samples=('new',))
        merged = _merge_refinement(original, fresh)
        self.assertEqual(merged.index, 7)
        self.assertEqual(merged.samples, ('old','new'))

    def test_refinement_cannot_mix_different_lambdas(self):
        original = FEPWindowRecord(index=7, lambda_values=(.48,.52), samples=())
        fresh = FEPWindowRecord(index=0, lambda_values=(.465,.535), samples=())
        with self.assertRaisesRegex(ValueError, 'lambda'):
            _merge_refinement(original, fresh)

    def test_sampling_budget_checks_between_small_chunks(self):
        advances = []
        with patch('water_protocol.time.monotonic', side_effect=[0,0,2]):
            with self.assertRaises(SamplingBudgetExpired):
                _bounded_step(advances.append, 1)(250)
        self.assertEqual(advances, [100,100])

    def test_sampling_budget_preserves_requested_step_count(self):
        advances = []
        with patch('water_protocol.time.monotonic', return_value=0):
            _bounded_step(advances.append, 1)(250)
        self.assertEqual(advances, [100,100,50])

    def test_exploratory_parameters_can_plot_despite_undefined_barrier(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            records = [root/'replica_101.json', root/'replica_202.json']
            for path in records:
                path.write_text('{}')
            data = dict(status='exploratory_unvalidated', exploratory=True,
                best_couplings_kcal_mol={'product:reactant': 20.},
                best_offsets_kcal_mol={'product': 0.},
                best_dg_dagger_kcal_mol=None, best_dg0_kcal_mol=None,
                source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in records})
            fit = root/'fit.json'
            fit.write_text(json.dumps(data))
            with patch('water_protocol._record_paths', return_value=records):
                self.assertEqual(_fit_values(fit, exploratory=True)['best_dg_dagger_kcal_mol'], None)
                with self.assertRaisesRegex(RuntimeError, 'Exploratory'):
                    _fit_values(fit)

    def test_empty_exploratory_plot_explains_missing_data(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            output = root/'plot.svg'
            plot(root, output, title='EXPLORATORY', allow_empty=True)
            self.assertIn('No resolved bins', output.read_text())
            self.assertNotIn('<polyline', output.read_text())

    def test_rejects_fit_that_misses_targets(self):
        result = dict(optimizer={'success': True}, best_dg_dagger_kcal_mol=50.0,
                      best_dg0_kcal_mol=0.0,
                      targets={'target_dg_dagger_kcal_mol': 20.0, 'target_dg0_kcal_mol': 0.0})
        self.assertTrue(_fit_errors(result, 1.0))


if __name__ == '__main__':
    unittest.main()
