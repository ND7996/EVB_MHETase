import sys
from pathlib import Path
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from analyze_native_q6 import parse,summarize,analysis_settings

class NativeAnalysisTests(unittest.TestCase):
    def rows(self):
        return parse('# Part 3: Bin-averaged summary:\n1 -20 0 0 10 .95 .05 0\n2 -10 5 5 10 .8 .2 0\n3 0 10 10 10 .5 .5 0\n4 10 4 4 10 .2 .8 0\n5 20 2 2 10 .05 .95 0\n')
    def test_native_columns_and_barrier(self):
        rows=self.rows();d=summarize(rows)
        self.assertEqual(d['conditional_barrier_kcal_mol'],10)
        self.assertEqual(d['conditional_reaction_dg_kcal_mol'],2)
        self.assertFalse(d['paper_barrier_reproduced'])
    def test_missing_bins_cannot_yield_connected_barrier(self):
        rows=self.rows();rows.pop(2);d=summarize(rows)
        self.assertEqual(d['internal_missing_bins'],[3])
        self.assertIsNone(d['conditional_barrier_kcal_mol'])
    def test_actual_native_output_columns_and_echoed_settings(self):
        text=(Path(__file__).resolve().parents[1]/'demo_results/native_q6_short/qfep.out').read_text()
        d=analysis_settings(text)
        self.assertEqual(d['windows'],51);self.assertEqual(d['skip_records'],20)
        self.assertEqual(d['bins'],18);self.assertEqual(d['minimum_per_window_bin'],5)
        self.assertEqual(d['coupling_kcal_mol'],100.4)
        self.assertEqual(d['native_alpha_kcal_mol'],-110)
        self.assertEqual(summarize(parse(text))['conditional_barrier_kcal_mol'],9.82)

    def test_one_state_cannot_yield_barrier(self):
        rows=self.rows()[:2];self.assertIsNone(summarize(rows)['conditional_barrier_kcal_mol'])

if __name__=='__main__':unittest.main()
