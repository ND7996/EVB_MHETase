"""Scientific-convention and input-identity checks for the Kemp workshop."""
from pathlib import Path
import math
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from kemp_inputs import audit_all,audit_case,sections,case_paths,read
from openmm_components import evaluate_morse


class KempTests(unittest.TestCase):
    def test_published_cases_have_consistent_topology_and_reactive_charge(self):
        report=audit_all()
        self.assertEqual(len(report['cases']),4)
        for c in report['cases']:
            self.assertEqual(c['reactive_atoms'],22)
            for charge in c['reactive_region_charge_R_P_e']:self.assertAlmostEqual(charge,-1)
        self.assertFalse(report['full_paper_evb_reproduction_ready'])
        self.assertEqual(len(report['empty_source_files']),25)

    def test_pdb_identity_overrules_stale_fep_comments(self):
        c=audit_case('Des27_7_IN');atoms={a['q_index']:a for a in c['reactive_atom_identities']}
        self.assertEqual((atoms[21]['pdb_serial'],atoms[21]['name'],atoms[21]['resid']),(2526,'OD1','162'))
        self.assertEqual((atoms[13]['pdb_serial'],atoms[13]['name'],atoms[13]['resid']),(4014,'HT','257'))

    def test_q_atom_and_pdb_index_spaces_are_distinct(self):
        f=sections(read(case_paths('Des27_7_IN')[0]));mapping={int(a):int(b) for a,b,*_ in f['atoms']}
        self.assertIn(['21','13'],f['soft_pairs'])
        pair={mapping[21],mapping[13]}
        self.assertEqual(pair,{2526,4014})
        self.assertTrue(any(set(map(int,row[:2]))==pair for row in f['change_bonds']))

    def test_q6_morse_minimum_and_units_in_actual_openmm_context(self):
        for d,a,r0 in [(91.75,2.,1.08),(91.,2.,1.4),(138.25,2.,.945)]:
            rows=evaluate_morse(d,a,r0,[r0,r0+.1])
            self.assertAlmostEqual(rows[0]['openmm_energy_kcal_mol'],-d,places=8)
            self.assertAlmostEqual(rows[0]['force_kcal_mol_angstrom'],0,places=8)
            self.assertLess(rows[1]['force_kcal_mol_angstrom'],0)

    def test_force_matches_finite_difference_gradient(self):
        d,a,r0,r=91.75,2.,1.08,1.3;eps=1e-5
        rows=evaluate_morse(d,a,r0,[r-eps,r,r+eps])
        force=-(rows[2]['openmm_energy_kcal_mol']-rows[0]['openmm_energy_kcal_mol'])/(2*eps)
        self.assertAlmostEqual(rows[1]['force_kcal_mol_angstrom'],force,places=5)

    def test_zero_minimum_conversion_requires_offset_compensation(self):
        rows=audit_case('Des27_7_IN')['morse_terms'];depth={r['type']:r['De_kcal_mol'] for r in rows}
        # R has CH-HT and OR-NR; P has OD1-HT. Add +44.5 to P if
        # changing ONLY these terms to zero-minimum Morse potentials.
        self.assertAlmostEqual(depth[9]+depth[10]-depth[4],44.5)

    def test_zero_offdiagonal_placeholders_are_not_fitted_coupling(self):
        c=audit_case('Des27_7_IN');f=sections(read(case_paths('Des27_7_IN')[0]))
        self.assertTrue(all(float(row[-2])==0 and float(row[-1])==0 for row in f['off_diagonals']))
        self.assertFalse(c['calibrated_offset_and_coupling_verified'])



class CoupledOpenMMTests(unittest.TestCase):
    def test_reduced_lower_surface_agrees_with_evbopenmm_for_multiple_controls(self):
        import numpy as np
        import openmm as mm
        from openmm import unit as u
        from evb_teaching import build_core,geometries,library_energy
        reference=library_energy()
        system,cv,xyz,_=build_core('Des27_7_IN',10,0)
        integrator=mm.VerletIntegrator(.00025);context=mm.Context(system,integrator,mm.Platform.getPlatformByName('Reference'))
        for coupling,offset in ((10,0),(20,-10)):
            context.setParameter('H12',coupling*4.184);context.setParameter('alpha',offset*4.184)
            for t,p in list(geometries(xyz))[::40]:
                context.setPositions(p*u.nanometer);vr,vp=cv.getCollectiveVariableValues(context)
                energy=context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
                expected=reference(vr,vp,alpha_kj_mol=offset*4.184,hij_kj_mol=coupling*4.184)
                self.assertAlmostEqual(energy,expected,places=8)
                self.assertLessEqual(energy,min(vr,vp+offset*4.184))

    def test_coupled_force_matches_coordinate_finite_difference(self):
        import numpy as np
        import openmm as mm
        from openmm import unit as u
        from evb_teaching import build_core,geometries
        system,cv,xyz,_=build_core('Des27_7_IN',10,0)
        integrator=mm.VerletIntegrator(.00025);context=mm.Context(system,integrator,mm.Platform.getPlatformByName('Reference'))
        p=list(geometries(xyz))[40][1];context.setPositions(p*u.nanometer)
        force=context.getState(getForces=True).getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer)[1,0]
        energies=[];eps=1e-6
        for shift in (-eps,eps):
            q=p.copy();q[1,0]+=shift;context.setPositions(q*u.nanometer)
            energies.append(context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))
        self.assertAlmostEqual(force,-(energies[1]-energies[0])/(2*eps),places=3)


class PortableAmberTests(unittest.TestCase):
    def test_prepared_amber_files_open_without_tleap(self):
        import tempfile
        from openmm import app
        from amber_openmm import prepared_inputs
        with tempfile.TemporaryDirectory() as folder:
            path=prepared_inputs('Des27_7_IN',Path(folder))
            top=app.AmberPrmtopFile(str(path/'system.prmtop'))
            coords=app.AmberInpcrdFile(str(path/'system.inpcrd'))
            self.assertEqual(top.topology.getNumAtoms(),4015)
            self.assertEqual(len(coords.positions),4015)

if __name__=='__main__':unittest.main()
