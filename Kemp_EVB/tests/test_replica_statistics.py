import math
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from summarize_q6_replicas import statistics_for

class ReplicaStatisticsTests(unittest.TestCase):
    def record(self,seed,value):return {'seed':seed,'conditional_barrier_kcal_mol':value,'shortened_workshop_protocol':True}
    def test_known_sample_sd_and_sem(self):
        d=statistics_for([self.record(101,8),self.record(202,12)])
        self.assertEqual(d['mean_barrier_kcal_mol'],10)
        self.assertAlmostEqual(d['sample_sd_kcal_mol'],math.sqrt(8))
        self.assertAlmostEqual(d['sem_kcal_mol'],2)
        self.assertFalse(d['convergence_established'])
    def test_unresolved_or_duplicate_replica_is_not_silently_dropped(self):
        for rows in [[self.record(101,8),self.record(101,9)],[self.record(101,8),self.record(202,None)],[self.record(101,8)]]:
            with self.assertRaises(ValueError):statistics_for(rows)

if __name__=='__main__':unittest.main()
