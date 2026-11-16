"""Regression checks for charge/state confusion and missing peptide force terms."""
import json
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from lab_gaussian_setup import audit
from audit_lab_structures import audit as structure_audit

class LabRouteTests(unittest.TestCase):
    def test_gaussian_and_library_state_distinction(self):
        d=audit()
        self.assertTrue(d['quantum_jobs_passed'])
        self.assertEqual([d['states'][s]['atoms'] for s in ['STP','STM','TPA']],[25,27,17])
        self.assertFalse(d['states']['TPA']['Gaussian_and_xyz_same_atom_count'])
        self.assertAlmostEqual(d['states']['STM']['charge_e'],-2,places=4)
        self.assertFalse(d['physical_EVB_model_validated'])

    def test_structure_numbering_and_missing_calcium_are_reported(self):
        d=structure_audit()
        self.assertTrue(d['reference_calcium_residues'])
        for state in ['R','P']:
            a=d['states'][state]
            self.assertEqual(a['aligned_residues'],561)
            self.assertEqual(a['amino_acid_substitutions'],[])
            self.assertEqual(a['calcium_residues'],[])
            self.assertEqual(len(a['short_SG_distance_pairs']),5)
            self.assertEqual({r['reference_id']:r['local_id'] for r in a['catalytic_numbering']},{225:183,492:450,528:486})

    def test_executed_boundary_and_shared_solvent_evidence(self):
        d=json.loads((ROOT/'docs/lab_executed_checks.json').read_text())
        r=d['executed_assembly']['R']
        self.assertEqual(r['custom_residue'],'STP')
        self.assertEqual(len(r['peptide_boundary_bonds']),2)
        self.assertTrue(all(b['k_kj_mol_nm2']>0 for b in r['peptide_boundary_bonds']))
        for state in ['R','P']:
            a=d['executed_assembly'][state]
            self.assertTrue(a['internal_nonbonded_and_14_verified'])
            run=d['executed_short_runs'][state]
            self.assertTrue(run['finite']);self.assertFalse(run['equilibrated'])
            self.assertFalse(run['reactive_EVB'])
            self.assertEqual(run['particles'],84829)
            self.assertAlmostEqual(run['elapsed_time_ps'],.05)

if __name__=='__main__':unittest.main()
