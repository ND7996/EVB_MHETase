import json, os, sys, unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import two_leg_inputs_check as chk
import two_leg_energy_algebra as alg
import openmm as mm


def _toy(charges, masses=None):
    s = mm.System(); nb = mm.NonbondedForce()
    for i, q in enumerate(charges):
        s.addParticle((masses or [1.0] * len(charges))[i]); nb.addParticle(q, 0.3, 0.5)
    s.addForce(nb); return s


class TwoLegTools(unittest.TestCase):
    def test_template_is_not_ready(self):
        problems, _ = chk.check(Path(__file__).resolve().parents[1] / 'configs/two_leg_inputs.template.json')
        self.assertTrue(len(problems) > 20 and all(p.startswith('missing:') for p in problems))

    def test_charge_nonconservation_detected(self):
        R, I, P = _toy([0, 0, -1]), _toy([0, -1, -1]), _toy([0, 0, -1])
        ident = [(i, i) for i in range(3)]
        probs, _ = chk.consistency({'R': R, 'I': I, 'P': P}, {'R_to_I': ident, 'I_to_P': ident})
        self.assertTrue(any('charge not conserved' in p for p in probs))

    def test_consistent_toy_and_nonbonded_difference_listed(self):
        R, I, P = _toy([0.5, -0.5, -1]), _toy([0.5, -1.5, 0]), _toy([0.5, -0.5, -1])
        ident = [(i, i) for i in range(3)]
        probs, info = chk.consistency({'R': R, 'I': I, 'P': P}, {'R_to_I': ident, 'I_to_P': ident})
        self.assertEqual(probs, [])
        self.assertEqual(info['R->I_atoms_with_different_nonbonded_indices'], [1, 2])

    def test_bad_map_and_mass_detected(self):
        R, I = _toy([0, 0]), _toy([0, 0], masses=[1.0, 2.0])
        probs, _ = chk.consistency({'R': R, 'I': I}, {'R_to_I': [(0, 0), (0, 1)]})
        self.assertTrue(any('not a bijection' in p for p in probs))
        probs, _ = chk.consistency({'R': R, 'I': I}, {'R_to_I': [(0, 0), (1, 1)]})
        self.assertTrue(any('different masses' in p for p in probs))

    def test_two_barriers_are_not_added(self):
        # SYNTHETIC arithmetic example (not MHETase numbers): TS4 sits below TS3 here, so apparent barrier is TS3, not TS3+TS4.
        G = alg.two_leg_profile(dg1=10.0, dg_ts1=19.35, dg2=-30.0, dg_ts2=2.0)
        top, parts = alg.apparent_barrier(G)
        self.assertAlmostEqual(top, 19.35); self.assertNotAlmostEqual(top, 21.35)
        self.assertAlmostEqual(G['TS4'], 12.0)

    def test_ground_energy(self):
        self.assertAlmostEqual(alg.ground_energy(5.0, 5.0, 3.0), 2.0)
        self.assertAlmostEqual(alg.ground_energy(0.0, 100.0, 0.0), 0.0)
        self.assertEqual(alg.targets_needed_per_leg()['total_targets_needed'], 4)


class LiteratureRecord(unittest.TestCase):
    def setUp(self):
        self.r = json.loads((Path(__file__).resolve().parents[1] / 'configs/reactive_parameters_literature_v1.json').read_text())

    def test_unit_conversions(self):
        for name, m in self.r['morse_literature'].items():
            self.assertAlmostEqual(m['De_kJ_mol'], m['De_kcal_mol'] * 4.184, places=3)
            self.assertAlmostEqual(m['alpha_per_nm'], m['alpha_per_A'] * 10)
            self.assertAlmostEqual(m['r0_nm'], m['r0_A'] / 10)

    def test_softpair_product_rule(self):
        S = self.r['softpair_literature_by_type']
        for leg in self.r['legs'].values():
            for p in leg['pairs'].values():
                t1, t2 = p['softpair']['types']
                self.assertAlmostEqual(p['softpair']['A_kcal_mol'], S[t1]['C'] * S[t2]['C'])
                self.assertAlmostEqual(p['softpair']['B_per_A'], S[t1]['a'] * S[t2]['a'])
                self.assertAlmostEqual(p['softpair']['A_kJ_mol'], p['softpair']['A_kcal_mol'] * 4.184, places=2)
                self.assertAlmostEqual(p['softpair']['B_per_nm'], p['softpair']['B_per_A'] * 10, places=2)

    def test_analogue_pairs_are_flagged_and_no_coupling_supplied(self):
        self.assertIn('ANALOGUE ONLY', self.r['legs']['2']['pairs']['C1-O1']['match'])
        self.assertIn('ANALOGUE ONLY', self.r['legs']['2']['pairs']['O1-Hw2']['match'])
        self.assertNotIn('H12', json.dumps(self.r['legs']))
        self.assertIn('NOT calibrated', self.r['status'])


class PintoTargets(unittest.TestCase):
    def setUp(self):
        self.t = json.loads((Path(__file__).resolve().parents[1] / 'reference/pinto2021_targets.json').read_text())['deacylation']

    def test_legs_close_the_overall_free_energy(self):
        g1 = self.t['leg1_AEI_to_TI2']['dG_reaction_kcal_mol']['value']; g2 = self.t['leg2_TI2_to_P']['dG_reaction_kcal_mol']['value']
        self.assertAlmostEqual(g1 + g2, self.t['overall_AEI_to_P']['dG_reaction_kcal_mol']['value'], places=1)

    def test_rate_limiting_is_leg1_and_not_the_sum(self):
        G = alg.two_leg_profile(self.t['leg1_AEI_to_TI2']['dG_reaction_kcal_mol']['value'], self.t['leg1_AEI_to_TI2']['dG_barrier_kcal_mol']['value'],
                                self.t['leg2_TI2_to_P']['dG_reaction_kcal_mol']['value'], self.t['leg2_TI2_to_P']['dG_barrier_kcal_mol']['value'])
        top, parts = alg.apparent_barrier(G)
        self.assertAlmostEqual(top, 19.35); self.assertLess(G['TS4'], G['TS3'])
        self.assertNotAlmostEqual(top, 19.35 + 1.86, places=1)          # barriers are not added
        self.assertAlmostEqual(G['P'], -10.46, places=1)

    def test_figure_derived_values_are_labelled(self):
        self.assertEqual(self.t['leg1_AEI_to_TI2']['dG_reaction_kcal_mol']['status'], 'figure')
        self.assertEqual(self.t['leg2_TI2_to_P']['dG_reaction_kcal_mol']['status'], 'derived')


class OptionBFivePairs(unittest.TestCase):
    def setUp(self):
        d = Path(__file__).resolve().parents[1]
        self.r = json.loads((d / 'configs/reactive_parameters_literature_v1.json').read_text())
        self.meta = {k: json.loads((d / f'docs/two_leg_scaffolds/{k}_scaffold.metadata.json').read_text()) for k in ('leg1_R_I', 'leg2_I_P')}

    def test_five_pairs_per_leg_including_relay(self):
        for leg, pairs in self.r['legs'].items():
            self.assertEqual(len(pairs['pairs']), 5); self.assertIn('ND1-HD1', pairs['pairs']); self.assertIn('HD1-OD2', pairs['pairs'])
        self.assertIn('ANALOGUE ONLY', self.r['legs']['1']['pairs']['HD1-OD2']['match'])

    def test_built_scaffolds_detected_five_pairs_and_clean_audits(self):
        for k, m in self.meta.items():
            self.assertEqual(len(m['reactive_pairs']), 5, k)
            for state, reports in m['validate_diabat_topology'].items():
                for rep in reports:
                    self.assertIn('dropped_bonds=()', rep) if 'DroppedTermReport' in rep else self.assertIn('missing_one_two=()', rep)

    def test_supplied_parity_offsets_are_within_reported_tolerance(self):
        for k in self.meta:
            par = json.loads((Path(__file__).resolve().parents[1] / f'docs/two_leg_scaffolds/{k}_scaffold.parity.json').read_text())['cases']
            offs = [c['dE_kJ_mol'] for c in par]
            self.assertLess(abs(offs[0] - offs[1]), 10.0)            # Bounded supplied values; this does not prove state/volume independence.


from evbopenmm_locator import locate as _locate_evbopenmm


@unittest.skipUnless(_locate_evbopenmm(required=False), 'needs EVBOpenMM (external/EVBOpenMM, ../EVBOpenMM or EVBOPENMM_SRC)')
class SamplingGates(unittest.TestCase):
    def test_driver_refuses_unequilibrated_production(self):
        import subprocess, sys
        r = subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1] / 'scripts/run_leg_mapping_fep.py'), '--leg', '1'], capture_output=True, text=True)
        self.assertNotEqual(r.returncode, 0); self.assertIn('Refusing to sample', r.stderr + r.stdout)

    def test_fitter_refuses_without_replicas(self):
        import subprocess, sys
        r = subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1] / 'scripts/fit_leg_alpha_h12.py'), '--leg', '1', str(Path(__file__).resolve().parents[1] / 'runs/smoke_leg1')], capture_output=True, text=True)
        self.assertNotEqual(r.returncode, 0)


if __name__ == '__main__':
    unittest.main()
