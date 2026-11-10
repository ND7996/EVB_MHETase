"""Regression tests for the repaired Amber EVB inputs and coordinate mapping."""
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np
import openmm as mm
from openmm import app,unit as u
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
sys.path.insert(0,str(ROOT/'scripts/amber_lane'))
import run_wt_evb_trial as trial
from step5_validate_endpoints import mapped_positions
from build_amber_evb_scaffold import load_mapping
from amber_constraint_repair import restore_unshared_constraints


class EVBTrialTests(unittest.TestCase):
    def test_current_common_ion_labels_are_accepted(self):
        mapping=load_mapping(ROOT/'amber_lane/inputs/R_to_P_atom_map.json.gz')
        self.assertEqual(len(mapping),84679)
        self.assertEqual(mapping[('R','N',1,'NA')],('P','N',1,'NA'))

    def test_cross_state_coordinates_are_reordered_and_reversible(self):
        r=[('R','A','1',x) for x in ('O','H1','H2')]
        p=[('P','B','7',x) for x in ('H2','O','H1')]
        mapping={a:('P','B','7',a[-1]) for a in r}
        xyz=np.array([[1.,0,0],[2.,0,0],[3.,0,0]])
        reordered=mapped_positions(xyz,r,p,mapping)
        np.testing.assert_equal(reordered[:,0],[3,1,2])
        np.testing.assert_equal(mapped_positions(reordered,p,r,{b:a for a,b in mapping.items()}),xyz)

    def test_non_bijective_cross_map_is_rejected(self):
        with self.assertRaisesRegex(ValueError,'bijection'):
            mapped_positions([[0,0,0],[1,0,0]],[('R','a'),('R','b')],[('P','a'),('P','b')],{('R','a'):('P','a'),('R','b'):('P','a')})

    def test_exploratory_flag_is_required_before_output_is_created(self):
        with tempfile.TemporaryDirectory() as folder:
            out=Path(folder)/'trial'
            with self.assertRaisesRegex(ValueError,'allow-provisional'):trial.main(['--output-dir',str(out)])
            self.assertFalse(out.exists())

    def test_trial_config_rejects_invalid_schedule_and_timestep(self):
        base=json.loads((ROOT/'amber_lane/configs/evb_trial.json').read_text())
        for key,value in [('lambda_schedule',[1,.2,.8,0]),('timestep_fs',2),('production_steps',21),('seed',True)]:
            with self.subTest(key=key),tempfile.TemporaryDirectory() as folder:
                p=Path(folder)/'c.json';p.write_text(json.dumps({**base,key:value}))
                with self.assertRaises(ValueError):trial.config(p)


class ConstraintRepairTests(unittest.TestCase):
    def fixture(self, folder):
        topology=app.Topology();chain=topology.addChain('W');residue=topology.addResidue('HOH',chain,id='1')
        oxygen=topology.addAtom('O',app.element.oxygen,residue)
        h1=topology.addAtom('H1',app.element.hydrogen,residue);h2=topology.addAtom('H2',app.element.hydrogen,residue)
        topology.addBond(oxygen,h1);topology.addBond(oxygen,h2)
        topology.setPeriodicBoxVectors(tuple(mm.Vec3(*(3 if i==j else 0 for j in range(3))) for i in range(3))*u.nanometer)
        r=.09572;theta=np.radians(104.52)
        xyz=np.array([[1,1,1],[1+r,1,1],[1+r*np.cos(theta),1+r*np.sin(theta),1]])*u.nanometer
        paths={}
        for st in 'RP':
            paths[st]=Path(folder)/f'{st}.pdb'
            with paths[st].open('w') as h:app.PDBFile.writeFile(topology,xyz,h,keepIds=True)
        ff=app.ForceField('amber14/tip3p.xml')
        systems={st:ff.createSystem(topology,nonbondedMethod=app.PME,nonbondedCutoff=1*u.nanometer,constraints=app.HBonds,rigidWater=True) for st in 'RP'}
        mapping={('R','W',1,name):('P','W',1,name) for name in ('O','H1','H2')}
        return systems,paths,mapping

    def test_different_constraint_lengths_recover_native_bond_in_both_states(self):
        with tempfile.TemporaryDirectory() as folder:
            systems,paths,mapping=self.fixture(folder)
            for i in range(systems['P'].getNumConstraints()):
                a,b,d=systems['P'].getConstraintParameters(i)
                if {int(a),int(b)}=={0,1}:systems['P'].setConstraintParameters(i,a,b,.096*u.nanometer)
            report=restore_unshared_constraints(systems,paths,mapping,ROOT/'amber_lane/params/MHETase_SMT_TPA_gaff2_v2_ipso_improper.xml')
            for st in 'RP':
                terms=report['restored_terms'][st]
                self.assertEqual(len(terms),1)
                self.assertEqual(terms[0]['kind'],'native_harmonic_bond')
                self.assertAlmostEqual(terms[0]['k_kj_mol_nm2'],462750.4)
                self.assertAlmostEqual(terms[0]['r0_nm'],.09572)

    def test_unshared_rigid_water_distance_recovers_native_angle(self):
        with tempfile.TemporaryDirectory() as folder:
            systems,paths,mapping=self.fixture(folder)
            for i in reversed(range(systems['P'].getNumConstraints())):
                if set(map(int,systems['P'].getConstraintParameters(i)[:2]))=={1,2}:systems['P'].removeConstraint(i)
            report=restore_unshared_constraints(systems,paths,mapping,ROOT/'amber_lane/params/MHETase_SMT_TPA_gaff2_v2_ipso_improper.xml')
            term=report['restored_terms']['R'][0]
            self.assertEqual(term['kind'],'native_water_angle')
            self.assertAlmostEqual(term['k_kj_mol_rad2'],836.8)
            self.assertEqual(report['restored_terms']['P'],[])


if __name__=='__main__':unittest.main()
