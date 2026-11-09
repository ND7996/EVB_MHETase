"""Check physical-coordinate and curvature diagnostics without asserting a target shape."""
import sys
import unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from check_proton_sharing import geometry, lower_energy_and_weights, classify_center
from water_evb_trial import P


class ProtonSharingTests(unittest.TestCase):
    def test_geometry_tracks_actual_distance_difference_and_oo(self):
        for delta in (-.06,0.,.06):
            xyz=geometry(.24,delta)
            self.assertAlmostEqual(np.linalg.norm(xyz[0]-xyz[4]),.24)
            measured=np.linalg.norm(xyz[0]-xyz[2])-np.linalg.norm(xyz[4]-xyz[2])
            self.assertAlmostEqual(measured,delta)

    def test_mirror_geometry_preserves_the_exchange_map(self):
        rotation=np.array([[-1.,0.,0.],[0.,0.,1.],[0.,1.,0.]])
        first=geometry(.24,.03)
        mirrored=(first@rotation)[P['exchange_permutation_zero_based']]
        np.testing.assert_allclose(mirrored,geometry(.24,-.03),atol=1e-14)

    def test_mixing_gradient_matches_finite_difference(self):
        vr,vp,h=5.,9.,2.
        energy,wr,wp=lower_energy_and_weights(vr,vp,h)
        step=1e-5
        dr=(lower_energy_and_weights(vr+step,vp,h)[0]-lower_energy_and_weights(vr-step,vp,h)[0])/(2*step)
        dp=(lower_energy_and_weights(vr,vp+step,h)[0]-lower_energy_and_weights(vr,vp-step,h)[0])/(2*step)
        self.assertAlmostEqual(wr,dr,places=8)
        self.assertAlmostEqual(wp,dp,places=8)
        self.assertAlmostEqual(wr+wp,1.)

    def test_detects_both_shapes_and_does_not_mask_failed_optimization(self):
        x=np.array([-2.,-1.,0.,1.,2.])
        self.assertEqual(classify_center(x,x*x,[True]*5)[0],'locally_convex_near_center')
        self.assertEqual(classify_center(x,-x*x,[True]*5)[0],'locally_concave_near_center')
        self.assertEqual(classify_center(x,x*x,[True,False,True,True,True])[0],'unresolved_optimizer_failure')

    def test_outside_axial_interval_is_rejected(self):
        with self.assertRaises(ValueError):geometry(.24,.24)
