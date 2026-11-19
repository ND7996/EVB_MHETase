import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace as N, MappingProxyType
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from protocol_checks import validate_schedule, json_safe, validate_replicas, record_diagnostics, validate_equilibration, sha256, fitted_profile_issues
from two_leg_inputs_check import consistency
import openmm as mm


def records():
    sample=lambda i:N(state_energies_kj_mol=(0.0,float(i)),effective_energy_kj_mol=0.0)
    return [N(lambda_values=(1.,0.),samples=[sample(i/100) for i in range(1000)]),N(lambda_values=(0.,1.),samples=[sample(i/100) for i in range(1000)])]

class ProtocolChecks(unittest.TestCase):
    def test_native_profile_internal_holes_and_truncation(self):
        a={'profile':{'state_free_energies_kcal_mol':{'R':[0,1,2,3], 'I':[3,2,1,0]}}}
        self.assertEqual(fitted_profile_issues(a),[])
        a['profile']['state_free_energies_kcal_mol']['R'][1]=None
        self.assertTrue(any('Internal' in x for x in fitted_profile_issues(a)))
        a['gap_coverage']={'truncated_basins':['reactant']}
        self.assertTrue(any('truncated' in x for x in fitted_profile_issues(a)))

    def test_invalid_schedules(self):
        for x in ([1],[1,.5,.5,0],[0,.5,1],[1,np.nan,0],[1,1.1,0],[1,.1]):
            with self.assertRaises(ValueError): validate_schedule(x)
        validate_schedule([1,.5,0])

    def test_tuple_keys_numpy_and_nan_serialize(self):
        obj={'couplings':MappingProxyType({('R','I'):np.float64(5)}),'b':np.bool_(True),'v':float('nan')}
        value=json.loads(json.dumps(json_safe(obj),allow_nan=False))
        self.assertEqual(value['couplings'][0],{'key':['R','I'],'value':5})
        self.assertIs(value['b'],True);self.assertIsNone(value['v'])

    def test_bad_map_out_of_range_returns_problem(self):
        s=mm.System();s.addParticle(1)
        probs,_=consistency({'R':s,'I':s},{'R_to_I':[(0,99)]})
        self.assertTrue(probs)

    def test_nonbonded_difference_indices_are_not_truncated(self):
        def system(e):
            s=mm.System();f=mm.NonbondedForce()
            for i in range(250):s.addParticle(1);f.addParticle(0,.3,e)
            s.addForce(f);return s
        probs,info=consistency({'R':system(.1),'I':system(.2)},{'R_to_I':[(i,i) for i in range(250)]})
        self.assertFalse(probs);self.assertEqual(len(info['R->I_atoms_with_different_nonbonded_indices']),250)

    def test_coverage_and_nonfinite_energies(self):
        r=records();self.assertTrue(record_diagnostics(r)['coverage_gate_passed'])
        r[0].samples[0].state_energies_kj_mol=(np.nan,0)
        with self.assertRaises(ValueError):record_diagnostics(r)

    def test_duplicate_replica_and_wrong_model_rejected(self):
        r=records();s={'seed':1,'complete':True,'leg':'1','model_fingerprint':'abc','temperature_K':303.15,'windows':[1,0],'prod_steps':1000,'sample_interval':1}
        with self.assertRaisesRegex(ValueError,'Duplicate'):validate_replicas([(Path('a'),r,s),(Path('a'),r,s)],'1',303.15,'abc',True)
        with self.assertRaisesRegex(ValueError,'incompatible'):validate_replicas([(Path('a'),r,s)],'1',303.15,'wrong',True)
        validate_replicas([(Path('a'),r,s)],'1',303.15,'abc',True)

    def test_smoke_records_rejected_even_in_diagnostic_fit(self):
        r=records();s={'seed':1,'smoke_only':True,'complete':True}
        with self.assertRaisesRegex(ValueError,'smoke'):validate_replicas([(Path('a'),r,s)],'1',303.15,'abc',True)

    def test_equilibration_evidence_and_geometry_hash(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);sy=p/'system.xml.gz';sy.write_bytes(b'system');g=p/'equilibrated.pdb';g.write_bytes(b'geometry')
            report={'complete':True,'smoke':False,'state':'R','temperature_K':303.15,'npt_ps':500,'heat_ps_per_stage':20,'system_sha256':sha256(sy),'geometry_sha256':{g.name:sha256(g)}}
            (p/'equilibration_summary.json').write_text(json.dumps(report))
            validate_equilibration(g,'R',303.15,sy)
            g.write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError,'geometry'):validate_equilibration(g,'R',303.15,sy)

if __name__=='__main__':unittest.main()
