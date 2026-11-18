import json, os, sys, unittest, importlib.util
from pathlib import Path

@unittest.skipUnless(importlib.util.find_spec('pymupdf'), 'optional PDF checks need PyMuPDF')
class PaperVerification(unittest.TestCase):
    """The ESI parser is tested on a SYNTHETIC PDF with the same table layout (it proves the parser reads PDFs and catches a changed value, NOT that the real ESI matches);
    the real-PDF runner test needs PINTO_MAIN_PDF and PINTO_SI_PDF in the environment."""
    LINES = ['Table S5: Van der Waals parameters used for atoms constituting the reacting systema.', 'Type Ai Bi Ci ai A1-4 B1-4 mass',
             'CO4 1802.24 34.18 250 1.7 1274.38 24.17 12.01', 'H 0.00 0.00 30 2.8 0.00 0.00 1.01', 'NA 971.75 28.31 180 2.5 687.13 20.02 14.01', 'O 616.44 23.77 90 2.2 435.89 16.81 16.00',
             'OCRB 616.44 23.77 90 1.8 435.89 16.81 16.00', 'OH 976.93 31.26 90 2.0 690.79 22.10 16.00', 'OH2 760.65 25.04 100 2.8 537.86 17.71 16.00', 'OS 445.13 18.25 90 2.0 314.75 12.91 16.00',
             'OT3 762.88 24.39 100 2.8 539.44 17.25 16.00', 'Table S6: Atom types in the different VB states.', 'Table S8: Bond parameters for the covalent bonds of the reacting systema.', 'Bond Type ED alpha r0 kb b',
             '6 640 1.4100', '8 428 1.3270', '9 1140 1.2290', '13 868 1.0100', '18 1106 0.9570', '20 1106 0.9450', '24 640 1.3800',
             '25 80.00 2.0 1.4100', '26 80.00 2.0 1.3800', '27 284.7 1.2 1.0100', '28 245.8 1.5 0.9572', 'Table S9: Bond types in different VB states.']

    def make(self, path, tweak=None):
        import pymupdf
        d = pymupdf.open(); page = d.new_page(); y = 60
        for l in self.LINES:
            if tweak and l.startswith(tweak[0]): l = l.replace(tweak[1], tweak[2])
            page.insert_text((60, y), l, fontsize=8); y += 11
        d.save(str(path))

    def run_verify(self, pdf):
        import subprocess
        return subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1] / 'scripts/verify_literature_record.py'), '--esi', str(pdf)], capture_output=True, text=True)

    def test_parser_accepts_matching_and_rejects_altered_pdf(self):
        import tempfile
        with tempfile.TemporaryDirectory() as t:
            good = Path(t) / 'good.pdf'; bad = Path(t) / 'bad.pdf'; self.make(good); self.make(bad, ('26 80.00', '80.00', '81.00'))
            r = self.run_verify(good); self.assertEqual(r.returncode, 0, r.stdout[-400:]); self.assertIn('PARSED FROM good.pdf: 4 Morse rows, 7 harmonic rows, 9 soft-pair rows', r.stdout)
            self.assertNotEqual(self.run_verify(bad).returncode, 0)

    @unittest.skipUnless(os.environ.get('PINTO_MAIN_PDF') and os.environ.get('PINTO_SI_PDF'), 'needs the publisher PDFs (PINTO_MAIN_PDF, PINTO_SI_PDF)')
    def test_real_pdfs_pass_all_steps(self):
        import subprocess
        r = subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1] / 'scripts/run_paper_verification.py'), '--main', os.environ['PINTO_MAIN_PDF'], '--si', os.environ['PINTO_SI_PDF']], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout[-600:] + r.stderr[-300:])

class ExperimentalParameters(unittest.TestCase):
    def test_overrides_are_finite_positive_and_consistent_units(self):
        import math
        root=Path(__file__).resolve().parents[1]
        data=json.loads((root/'configs/reactive_parameters_native_consistent_v1.json').read_text())
        self.assertIn('EXPERIMENTAL',data['status'])
        for leg in data['legs'].values():
            for pair in leg['pairs'].values():
                m=pair['morse_override']
                self.assertTrue(all(math.isfinite(m[k]) and m[k]>0 for k in ('De_kJ_mol','alpha_per_nm','r0_nm')))
                self.assertAlmostEqual(m['De_kJ_mol']/4.184,m['De_kcal_mol'],places=3)
                self.assertAlmostEqual(m['r0_nm']*10,m['r0_A'],places=3)

    def test_experimental_parameters_do_not_replace_default(self):
        root=Path(__file__).resolve().parents[1]
        source=(root/'scripts/evb_leg_common.py').read_text()
        self.assertIn("ns.params = P / 'configs/reactive_parameters_literature_v1.json'",source)
        self.assertIn("pd.get('morse_override')",source)

if __name__=='__main__':unittest.main()
