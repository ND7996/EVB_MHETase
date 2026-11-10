"""Check the merged endpoint identities and reject incompatible MD inputs."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from openmm import unit as u

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('wt_short', ROOT / 'scripts/run_wt_short.py')
wt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(wt)
CONFIG = ROOT / 'amber_lane/configs/wt_short.json'


class ConfigTests(unittest.TestCase):
    def test_bounded_minimization_and_conservative_timestep(self):
        cfg = wt.load_config(CONFIG)
        for key, value in [('minimize_max_iterations', 0), ('steps', -1), ('timestep_fs', 2), ('temperature_kelvin', float('nan'))]:
            with self.subTest(key=key), tempfile.TemporaryDirectory() as folder:
                p = Path(folder) / 'config.json'
                p.write_text(json.dumps({**cfg, key: value}))
                with self.assertRaises(ValueError):wt.load_config(p)

    def test_json_failure_does_not_overwrite_previous_report(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder) / 'report.json'
            wt.write_json(p, {'status': 'running'})
            with self.assertRaises(ValueError):wt.write_json(p, {'energy': float('nan')})
            self.assertEqual(json.loads(p.read_text()), {'status': 'running'})


class MergedInputTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfg = wt.load_config(CONFIG)
        cls.report, cls.loaded = wt.audit(cls.cfg, CONFIG.parent)

    def test_all_atoms_neutral_ions_and_explicit_mapping(self):
        self.assertTrue(self.report['classical_endpoint_inputs_passed'])
        self.assertFalse(self.report['evb_ready'])
        self.assertEqual(self.report['mapping']['pairs'], 84679)
        self.assertEqual(self.report['mapping']['common_ions'], 10)
        self.assertFalse(self.report['mapping']['particle_index_order_identical'])
        for s in 'RP':
            self.assertAlmostEqual(self.report['states'][s]['net_charge_e'], 0, places=6)
            self.assertEqual(self.report['states'][s]['particles'], 84679)

    def test_scaled_coordinates_are_rejected(self):
        system, pdb, _ = self.loaded['R']
        original = pdb.positions
        try:
            pdb.positions = np.asarray(original.value_in_unit(u.nanometer)) * 10 * u.nanometer
            with self.assertRaisesRegex(ValueError, 'stretched/scaled'):wt.audit_endpoint(system, pdb, 'R')
        finally:pdb.positions = original

    def test_non_neutral_system_is_rejected(self):
        system, pdb, _ = self.loaded['R']
        nb = next(f for f in system.getForces() if isinstance(f, wt.mm.NonbondedForce))
        original = nb.getParticleParameters(0)
        try:
            nb.setParticleParameters(0, original[0] + 1 * u.elementary_charge, original[1], original[2])
            with self.assertRaisesRegex(ValueError, 'neutral endpoint'):wt.audit_endpoint(system, pdb, 'R')
        finally:nb.setParticleParameters(0, *original)

    def test_particle_count_mismatch_is_rejected(self):
        system, pdb, _ = self.loaded['P']
        bad_system = wt.mm.System()
        bad_system.addParticle(1)
        with self.assertRaisesRegex(ValueError, 'particle count mismatch'):wt.audit_endpoint(bad_system, pdb, 'P')

    def test_pme_cannot_be_silently_replaced(self):
        system, pdb, _ = self.loaded['P']
        nb = next(f for f in system.getForces() if isinstance(f, wt.mm.NonbondedForce))
        original = nb.getNonbondedMethod()
        try:
            nb.setNonbondedMethod(wt.mm.NonbondedForce.CutoffPeriodic)
            with self.assertRaisesRegex(ValueError, 'PME'):wt.audit_endpoint(system, pdb, 'P')
        finally:nb.setNonbondedMethod(original)


if __name__ == '__main__':unittest.main()
