import sys, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import analyze_mapping_sampling as A

KCAL = 4.184; T = 303.15; KT = A.KB * T


def synthetic(lams, n, delta_kcal=7.0, rho=0.0, seed=0, k=1.0, q0=None):
    """Exact model: e1 = k q^2/2, e2 = k (q-q0)^2/2 + Delta (energies in kcal then converted); mapping potential V_l = (1-l) e1 + l e2 gives q ~ N(l q0, kT/k).
    The exact free-energy difference F(l=0) - F(l=1)... F(l) = l*(k q0^2/2 + Delta) - k l^2 q0^2/2 + const, so F(1) - F(0) = Delta exactly."""
    kt = KT / KCAL; q0 = q0 if q0 is not None else 10.0 / np.sqrt(k * kt); rng = np.random.default_rng(seed); wins = []
    for l in lams:
        z = rng.standard_normal(n); q = np.empty(n); q[0] = z[0]
        for i in range(1, n): q[i] = rho * q[i - 1] + np.sqrt(1 - rho ** 2) * z[i]                  # AR(1), unit variance
        q = l * q0 + q * np.sqrt(kt / k); e1 = 0.5 * k * q ** 2; e2 = 0.5 * k * (q - q0) ** 2 + delta_kcal
        wins.append(A.Window((1 - l, l), np.stack([e1, e2], axis=1) * KCAL))
    return wins


class Sampling(unittest.TestCase):
    def test_short_nonfinite_and_wrong_schedule_are_rejected(self):
        with self.assertRaises(ValueError):A.analyse(synthetic([0,1],10),T)
        w=synthetic([0,.5,1],30);w[0].eps[0,0]=float('nan')
        with self.assertRaises(ValueError):A.analyse(w,T)
        with self.assertRaises(ValueError):A.analyse(synthetic([0,.7,.5,1],30),T)

    def test_fine_schedule_recovers_exact_free_energy_and_passes(self):
        r = A.analyse(synthetic(np.linspace(0, 1, 41), 3000, rho=0.0, seed=1), T)          # F(window last = l=1) - F(first = l=0) = Delta = 7.0
        self.assertAlmostEqual(r['total_F_last_vs_first_kcal'], 7.0, delta=max(0.4, 4 * r['total_F_err_kcal'])); self.assertEqual(r['flags'], [])

    def test_coarse_schedule_is_flagged_for_poor_overlap(self):
        r = A.analyse(synthetic(np.linspace(0, 1, 4), 3000, seed=2), T)
        self.assertTrue(any('overlap' in f for f in r['flags']))

    def test_correlated_samples_have_fewer_effective_samples(self):
        w_u = A.analyse(synthetic(np.linspace(0, 1, 11), 4000, rho=0.0, seed=3), T)['windows'][3]['effective_samples']
        w_c = A.analyse(synthetic(np.linspace(0, 1, 11), 4000, rho=0.9, seed=3), T)['windows'][3]['effective_samples']
        self.assertLess(w_c, 0.3 * w_u)                                                       # AR(1) rho=0.9 -> N(1-rho)/(1+rho) ~ 0.05 N

    def test_forward_backward_agree_when_sampling_is_good(self):
        r = A.analyse(synthetic(np.linspace(0, 1, 31), 4000, seed=4), T)
        self.assertLess(max(abs(w['forward_minus_backward_kcal']) for w in r['windows'] if 'overlap_with_next' in w), 0.5)


if __name__ == '__main__':
    unittest.main()
