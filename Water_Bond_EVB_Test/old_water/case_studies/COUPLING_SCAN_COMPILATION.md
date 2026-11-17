# Archived water coupling-scan compilation

## What was analyzed

This compilation covers the 11 archived cases in `old_water/case_studies/coupling_scan/`. Each case reanalyzes the same saved mapping-FEP record with a different constant EVB off-diagonal coupling, H12. The state offset is fixed at zero in every case. No dynamics or parameter fitting was performed to generate this scan.

The scan manifest labels the results diagnostic-only, unfitted and not physically calibrated. It specifies 300 K, 40 energy-gap bins and a minimum of 20 points per bin. The case folders contain their own profile CSV, metadata, thermochemistry summary and SVG.

## Results by case

| Case | H12 (kcal/mol) | State offset (kcal/mol) | Reported profile barrier (kcal/mol) | Reaction ΔG (kcal/mol) | Peak energy gap (kcal/mol) | Resolved bins | Barrier detected |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| 1 | 2.3901 | 0 | 16.3645 | -0.0753 | 0.06284 | 37/40 | yes |
| 2 | 5.0000 | 0 | 14.0386 | -0.0755 | 0.06284 | 37/40 | yes |
| 3 | 10.0000 | 0 | 10.1211 | -0.0761 | 0.06284 | 37/40 | yes |
| 4 | 12.0000 | 0 | 8.7410 | -0.0765 | 0.06284 | 37/40 | yes |
| 5 | 14.0000 | 0 | 7.4600 | -0.1090 | 0.06284 | 37/40 | yes |
| 6 | 15.0000 | 0 | 6.8890 | -0.1202 | 0.06284 | 37/40 | yes |
| 7 | 16.0000 | 0 | 6.3541 | -0.1193 | 0.06284 | 37/40 | yes |
| 8 | 18.0000 | 0 | 5.3525 | -0.1389 | 0.06284 | 37/40 | yes |
| 9 | 20.0000 | 0 | 4.4885 | -0.1405 | 0.06284 | 37/40 | yes |
| 10 | 22.0000 | 0 | 3.7167 | -0.1268 | 0.06284 | 37/40 | yes |
| 11 | 24.0000 | 0 | 3.0621 | -0.0987 | 0.06284 | 37/40 | yes |

Every case reports a barrier and has no warning string in `summary.csv`. Each profile resolves 37 of 40 bins; three edge bins are omitted. The binned peak is reported at the same energy-gap center, 0.062835 kcal/mol, in all cases because the same saved configurations and bin grid are reused. This is an energy-gap coordinate, not a geometric reaction coordinate or an atomistic transition-state structure.

## What the trend means

Across the tested range, the reported profile barrier decreases monotonically from 16.3645 kcal/mol at H12 = 2.3901 kcal/mol to 3.0621 kcal/mol at H12 = 24 kcal/mol. The total decrease is 13.3024 kcal/mol. The reaction free energy stays close to zero, ranging from −0.0753 to −0.1405 kcal/mol, with a small nonmonotonic change at higher couplings.

This is a strong sensitivity of the calculated barrier to H12 while the offset and sampling data are held fixed. It demonstrates why matching one target barrier cannot, by itself, identify a unique physical coupling. It does not show that a larger H12 is more correct.

The SVGs plot each curve relative to its own minimum. Use `summary.csv` and each `evb_thermochemistry.txt` for the reported reactant-referenced barrier and reaction free energy; do not infer the barrier by reading the displayed curve height alone. The common peak gap value also does not establish that the same molecular transition-state structure was found in all cases.

## Sampling and provenance limits

The scan metadata records one source record, `replica_101_raw.json`, and says the same mapping samples were reanalyzed. The case-study README identifies the archived input as a 21-window symmetric toy-water run. One replica does not provide an independent-replica uncertainty. Although all profiles report 37/40 resolved bins, coverage and a smooth-looking peak are not proof of convergence or readiness for physical fitting.

A file-integrity check found that the hashes recorded in `scan.json` do not match the corresponding files currently in `old_water`. The profile values below are therefore the archived scan outputs; I have not regenerated them from the current raw record or current model files.

| Input | Hash recorded in `scan.json` | Current file SHA-256 | Match |
| --- | --- | --- | :---: |
| `old_water/results/symmetric_21_windows/fep/replica_101_raw.json` | `e4710049a2c43136795c7a03bbcf3cde84d85f31da33dc938940939a258609eb` | `7fd0c65398a8a5b57c50180d90f280c8bbb89965caa7d80752d02100c9ec0db4` | mismatch |
| `old_water/inputs/water_test_parameters.json` | `f2436be4528edecaffe568b3b0220432d5dff3b1fcef3ef5a7f12c6319ba9db7` | `e30aba2db708d6e35a1be571f00b9c93646df76d8b9eee4d9c039687325427d6` | mismatch |
| `old_water/inputs/reactant.pdb` | `234127b651d6763ae3394441c928f9594d639ee63f489abb4b146f4495d3ea5f` | `167f68282ef61e87107e16d3fa917295d6b2116f21e9860d58edf75e33560330` | mismatch |
| `old_water/inputs/product.pdb` | `06d1e4e5ab744fda4c186b3617d3b11d49590d7e015d79030928cac856f428a5` | `885986b86d7fb579b862bd9d735112b7fcbb1c83b5f156ff41545f2a9b51c695` | mismatch |
| `old_water/inputs/atom_mapping.json` | `c28c7c38707d665028bd639c278e1b2f617219fba71b434e5b634828dac73290` | `cdd7bce405268619fc4861850285e236afaceba43ccae2cdf3271636f60e4b67` | mismatch |
| `old_water/scripts/water_protocol.py` | `87f0697b89b0513e0d1d5b64c4d5f351523d396247ef0ad9698ef99a71e3cd48` | `69c604473757e85e8f1210c8a1298788bb9fa5758689dfd7d5fee74860147e24` | mismatch |

Because the exact scan input/model fingerprint is not present in the current files, these values should be cited as archived, diagnostic coupling-sensitivity results. They are not a physical water barrier, a Voth-model calibration, or evidence about the MHETase mechanism. The newer Voth-reference workflow is separate in `Water_Bond_EVB_Test/`.

## Files

- Gallery: `old_water/case_studies/coupling_scan/index.html`
- Summary table: `old_water/case_studies/coupling_scan/summary.csv`
- Scan settings and recorded hashes: `old_water/case_studies/coupling_scan/scan.json`
- Individual outputs: `case_01/` through `case_11/`
- Historical series README: `old_water/case_studies/README.md`
