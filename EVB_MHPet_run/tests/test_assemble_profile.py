import json, sys, tempfile, unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import assemble_two_leg_profile as A


def fake(barrier, reaction, spread=0.3):
    return {'fit_checks_passed':True,'fits_per_replica': [{'replica_dir':str(i),'fit': {'best_dg_dagger_kcal_mol': barrier + d, 'best_dg0_kcal_mol': reaction - d}} for i,d in enumerate((-spread, 0.0, spread))]}


class Assemble(unittest.TestCase):
    def run_it(self, l1, l2, **kw):
        with tempfile.TemporaryDirectory() as t:
            p1, p2 = Path(t) / 'a.json', Path(t) / 'b.json'; p1.write_text(json.dumps(l1)); p2.write_text(json.dumps(l2)); return A.assemble(A.leg_stats(p1), A.leg_stats(p2), **kw)

    def test_reproduces_targets_and_closes_the_cycle(self):
        o = self.run_it(fake(19.35, 11.58), fake(1.86, -22.04))
        self.assertAlmostEqual(o['levels_kcal_mol']['TS3'][0], 19.35); self.assertAlmostEqual(o['levels_kcal_mol']['P'][0], -10.46, places=1)
        self.assertEqual(o['rate_limiting'], 'TS3'); self.assertAlmostEqual(o['apparent_barrier_kcal_mol'], 19.35)           # barriers are not added

    def test_rejects_incorrect_posthoc_offset_correction(self):
        with self.assertRaises(ValueError):self.run_it(fake(19.35,11.58),fake(1.86,-22.04),shared_offset=0.5)
        with self.assertRaises(ValueError):self.run_it(fake(19.35,11.58),fake(1.86,-22.04),dispersion_diff=0.5)

    def test_sem_differs_from_replica_sd(self):
        o=self.run_it(fake(19.35,11.58,0.3),fake(1.86,-22.04,0.4))
        self.assertAlmostEqual(o['level_sem_kcal_mol']['TS3'],0.3/(3**0.5))
        self.assertFalse(o['validated_joint_profile'])

    def test_single_replica_does_not_invent_uncertainty(self):
        one={'barrier':(2.,None),'reaction':(1.,None),'n_replicas':1}
        o=A.assemble(one,one)
        self.assertIsNone(o['level_sem_kcal_mol']['TS4'])
        self.assertIsNone(o['overall_reaction_kcal_mol'][1])

    def test_infinite_fit_is_rejected(self):
        bad=fake(19.35,11.58)
        bad['fits_per_replica'][0]['fit']['best_dg0_kcal_mol']=float('inf')
        with self.assertRaises(ValueError):self.run_it(bad,fake(1.86,-22.04))

    def test_uncertainty_is_replica_spread_in_quadrature(self):
        o = self.run_it(fake(19.35, 11.58, 0.3), fake(1.86, -22.04, 0.4)); self.assertAlmostEqual(o['levels_kcal_mol']['TS3'][1], 0.3, places=2)
        self.assertAlmostEqual(o['levels_kcal_mol']['TS4'][1], (0.3 ** 2 + 0.4 ** 2) ** 0.5, places=2)

    def test_refuses_failed_fits(self):
        bad = {'fits_per_replica': [{'fit': {'best_dg_dagger_kcal_mol': float('nan'), 'best_dg0_kcal_mol': 1.0}}]}
        with self.assertRaises(ValueError): self.run_it(bad, fake(1.86, -22.04))


if __name__ == '__main__':
    unittest.main()
