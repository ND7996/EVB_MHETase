"""Native-engine energies/forces provide independent, held-out reference fixtures."""
import hashlib,json,sys,tempfile,unittest
from pathlib import Path
import numpy as np
import openmm
from openmm import unit
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from voth_water_model import ROOT,Evaluator
from run_voth_water import load_calibration
from voth_native_reference import verify_source

DATA=ROOT/'docs/validation/voth_calibration'


class VothReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report=load_calibration(DATA/'calibration.json')
        cls.model=Evaluator(cls.report['fitted_amplitude_kcal_mol'])
        cls.frames=json.loads((DATA/'reference_data.json').read_text())

    def test_held_out_native_energies_and_forces_match(self):
        rows=[r for r in self.frames if r['split']=='held_out']
        self.assertEqual(len(rows),12)
        for row in rows:
            with self.subTest(oo=row['oo_nm'],delta=row['nominal_axial_delta_nm']):
                energy,forces=self.model.evaluate(row['positions_nm'])
                self.assertAlmostEqual(energy+self.report['shared_energy_origin_kcal_mol'],row['native_energy_kcal_mol'],places=9)
                np.testing.assert_allclose(forces,row['native_forces_kcal_mol_angstrom'],atol=1e-8,rtol=0)

    def test_serialized_model_replays_native_reference(self):
        system=openmm.XmlSerializer.deserialize((DATA/'voth_cluster_system.xml').read_text())
        integrator=openmm.VerletIntegrator(.00025)
        context=openmm.Context(system,integrator,openmm.Platform.getPlatformByName('Reference'))
        row=self.frames[-1];context.setPositions(np.asarray(row['positions_nm'])*unit.nanometer)
        state=context.getState(getEnergy=True,getForces=True)
        self.assertAlmostEqual(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)/4.184,row['native_energy_kcal_mol'],places=9)

    def test_reference_does_not_imply_experimental_or_bulk_validation(self):
        self.assertFalse(self.report['physical_bulk_validation'])
        self.assertFalse(self.report['experimental_cluster_calibration'])
        self.assertEqual(self.report['diabatic_state_offset_kcal_mol'],0.)
        self.assertEqual(len(self.report['relaxed_checkpoint_validation']),5)
        self.assertAlmostEqual(self.report['fitted_amplitude_kcal_mol'],-21.064268,places=8)

    def test_changed_parameter_provenance_cannot_be_used(self):
        with tempfile.TemporaryDirectory() as folder:
            report=dict(self.report,parameters_sha256='wrong-model')
            path=Path(folder)/'calibration.json';path.write_text(json.dumps(report))
            with self.assertRaisesRegex(RuntimeError,'different model parameters'):load_calibration(path)

    def test_native_parameter_source_is_checked_before_calibration(self):
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaisesRegex(RuntimeError,'differs from the reviewed'):verify_source(Path(folder))

    def test_reference_matched_scan_has_geometry_dependent_shape(self):
        slices=json.loads((DATA/'potential_scan_summary.json').read_text())
        self.assertEqual(slices[0]['minimum_delta_nm'],0.)
        self.assertEqual(slices[0]['center_neighborhood'],'locally_convex_near_center')
        self.assertAlmostEqual(slices[1]['center_above_slice_minimum_kcal_mol'],2.5423151044,places=5)
        self.assertTrue(all(r['all_points_converged'] and not r['any_spectator_bounds_active'] for r in slices))
