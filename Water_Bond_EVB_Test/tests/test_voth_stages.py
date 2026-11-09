"""Check estimator against known free energies and the staged Hamiltonian against its target."""
import json,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
import openmm
from openmm import unit
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import water_protocol
from voth_staged_protocol import config,system,geometry,validate_relaxed,fingerprint,MODEL,write
from voth_water_model import PARAMS,Evaluator
from voth_mbar import solve,target_weights
from run_voth_water import load_calibration


class VothStagesTests(unittest.TestCase):
    def test_records_serialize_numpy_scalars_and_preserve_valid_file_on_error(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'replica_raw.json'
            payload={'windows':[{'samples':[{'native_two_state_closure':np.bool_(True),
                'energy':np.float64(1.25),'step':np.int64(10)}]}]}
            write(p,payload)
            saved=json.loads(p.read_text())
            self.assertIs(saved['windows'][0]['samples'][0]['native_two_state_closure'],True)
            self.assertEqual(saved['windows'][0]['samples'][0]['step'],10)
            original=p.read_text()
            with self.assertRaises(ValueError):write(p,{'energy':float('nan')})
            self.assertEqual(p.read_text(),original)
            with self.assertRaises(TypeError):write(p,{'bad':object()})
            self.assertEqual(p.read_text(),original)

    def test_original_command_defaults_to_voth(self):
        with patch.object(sys,'argv',['water_protocol.py','--mode','prepare']),patch('voth_staged_protocol.run',return_value=0) as run:
            self.assertEqual(water_protocol.main(),0)
        self.assertEqual(run.call_args.args[0].model,'voth')

    def test_old_toy_settings_cannot_silently_run_voth(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'fep.json';p.write_text(json.dumps({'model_id':'old','status':'reviewed_ready'}))
            with self.assertRaisesRegex(ValueError,'old toy configs'):config(p)

    def test_native_framework_and_sampled_hamiltonian(self):
        cfg=config();amplitude=PARAMS['coupling']['native_amplitude_kcal_mol']
        scaffold=geometry(.27,.012)
        r=np.linalg.norm(scaffold[1]-scaffold[0]);self.assertAlmostEqual(r,PARAMS['water']['bond_r0']/10)
        s,cv=system(cfg,amplitude)
        self.assertEqual([i for i in range(7) if s.getParticleMass(i).value_in_unit(unit.dalton)>0],[2])
        integ=openmm.VerletIntegrator(.00025);ctx=openmm.Context(s,integ,openmm.Platform.getPlatformByName('Reference'))
        ctx.setPositions(scaffold);ctx.setParameter('map_lambda',.3)
        vr,vp,h=cv.getCollectiveVariableValues(ctx)
        energy=ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        self.assertAlmostEqual(energy,.3*vr+.7*vp-cfg['mapping_coupling_bias_scale']*abs(h),places=8)
        target=(vr+vp-np.sqrt((vr-vp)**2+4*h*h))/2
        self.assertAlmostEqual(target,Evaluator().evaluate(scaffold)[0]*4.184,places=8)

    def test_mbar_free_energies_and_reweighting_match_analytic_gaussians(self):
        rng=np.random.default_rng(191)
        means=np.array([-.4,0.,.4]);offsets=np.array([0.,2.,-1.]);a=1.4;n=6000
        x=np.concatenate([rng.normal(mean,1/np.sqrt(a),n) for mean in means])
        u=.5*a*(x[None,:]-means[:,None])**2+offsets[:,None]
        result=solve(u,[n]*3)
        self.assertTrue(result['converged'])
        np.testing.assert_allclose(result['f'],offsets,atol=.04,rtol=0)
        np.testing.assert_allclose(result['overlap'].sum(axis=1),1.,atol=1e-6)
        weights=target_weights(.5*x*x,result['log_denominator'])
        self.assertAlmostEqual(np.dot(weights,x),0.,delta=.04)
        self.assertAlmostEqual(np.dot(weights,x*x),1.,delta=.06)

    def test_mbar_is_stable_under_common_configuration_energy_shifts(self):
        u=np.array([[0.,1.,0.,1.],[2.,3.,2.,3.]])
        result=solve(u,[2,2]);shift=np.array([1e5,-1e5,100.,-100.])
        translated=solve(u+shift,[2,2])
        np.testing.assert_allclose(result['f'],translated['f'],atol=1e-8)
        np.testing.assert_allclose(target_weights(np.zeros(4),result['log_denominator']),target_weights(shift,translated['log_denominator']),atol=1e-8)

    def test_manual_coupling_change_cannot_pass_reference_validation(self):
        root=Path(__file__).resolve().parents[1]
        report=json.loads((root/'docs/validation/voth_calibration/calibration.json').read_text());report['fitted_amplitude_kcal_mol']=-10.
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'calibration.json';path.write_text(json.dumps(report))
            with self.assertRaisesRegex(RuntimeError,'pinned native model'):load_calibration(path)

    def test_cached_relaxation_cannot_change_physical_constraints(self):
        cfg=config()
        record={'model_id':MODEL,'fingerprint':fingerprint(),'settings':dict(cfg),
            'states':{'reactant':{'positions_nm':geometry(cfg['oo_distance_nm'],0.).tolist()}}}
        validate_relaxed(record,cfg)
        changed=dict(cfg,oo_distance_nm=.28)
        with self.assertRaisesRegex(RuntimeError,'differs from relaxation'):validate_relaxed(record,changed)
        record['states']['reactant']['positions_nm'][1][0]+=.01
        with self.assertRaisesRegex(RuntimeError,'frozen framework'):validate_relaxed(record,cfg)
