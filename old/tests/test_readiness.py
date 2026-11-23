"""Scientific input distinctions and the two-step FEP gate must stay explicit."""
import json
from pathlib import Path
import subprocess
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from audit_two_step import audit,geometry_audit
from two_step_protocol import scoped


class ReadinessTests(unittest.TestCase):
    def test_path_is_mapped_but_not_promoted_to_TI_or_TS(self):
        g=geometry_audit()
        self.assertEqual(g['candidate_map_pairs'],8091)
        self.assertFalse(g['path_is_validated_TI2']);self.assertFalse(g['path_is_validated_TS'])
        self.assertAlmostEqual(g['structures']['path_candidate']['Cacyl_waterO_angstrom'],1.874,places=3)
        self.assertAlmostEqual(g['structures']['path_candidate']['Cacyl_carbonylO_angstrom'],1.225,places=3)
    def test_fragment_parameters_do_not_imply_ready_FEP(self):
        d=audit()
        self.assertEqual([d['components']['states'][s]['atoms'] for s in ['STP','STM','TPA']],[25,27,17])
        self.assertFalse(d['leg1_ready_for_fep']);self.assertFalse(d['leg2_ready_for_fep'])
        self.assertIsNone(d['literature']['pinto2021']['step2']['exact_local_barrier_kcal_mol'])
        self.assertEqual(d['literature']['pedro2023']['overall_deacylation_barrier_kcal_mol'],18.22)
    def test_fep_gate_cannot_launch_net_endpoint_adapter(self):
        out=ROOT/'runs/should_not_be_created_by_fep'
        r=subprocess.run([sys.executable,str(ROOT/'scripts/two_step_protocol.py'),'--mode','fep','--leg','both','--run','--output-dir',str(out)],capture_output=True,text=True)
        self.assertEqual(r.returncode,2);self.assertIn('validated-production readiness gate',r.stderr);self.assertIn('provisional',r.stderr);self.assertFalse(out.exists())
    def test_output_cannot_escape_requested_folder(self):
        with self.assertRaises(ValueError):scoped(ROOT.parent/'outside_the_requested_folder')
        self.assertEqual(scoped(ROOT/'runs/example'),ROOT/'runs/example')


if __name__=='__main__':unittest.main()
