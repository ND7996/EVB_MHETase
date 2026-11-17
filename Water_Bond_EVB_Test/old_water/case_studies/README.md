# Previous water coupling case studies

The saved profiles are preserved from the pre-Voth coupling scan at commit `ad01e08`. The scan metadata describes a 21-window symmetric toy-model FEP record with zero state offset. These are illustrative coupling-sensitivity analyses, not native Voth fits or physical barrier calibration. The recorded hashes do not match the raw record and model files currently present in `old_water`; see the compilation for the hash comparison and interpretation.

- [Case-by-case compilation and provenance audit](COUPLING_SCAN_COMPILATION.md).
- [Open all case profiles in the HTML viewer](coupling_scan/index.html).
- [Summary CSV](coupling_scan/summary.csv) and [scan settings](coupling_scan/scan.json).
- [Coupling comparison image](assets/coupling_sensitivity.png).
- [11-window versus 21-window comparison data](comparison_data/).
- [Original raw 21-window FEP records](../results/symmetric_21_windows/fep/).

| Case | Constant coupling (kcal/mol) | Profile | Data |
| --- | --- | --- | --- |
| 1 | 2.39006 | [SVG](coupling_scan/case_01/profile.svg) | [CSV](coupling_scan/case_01/replica_101/evb_profile.csv) |
| 2 | 5 | [SVG](coupling_scan/case_02/profile.svg) | [CSV](coupling_scan/case_02/replica_101/evb_profile.csv) |
| 3 | 10 | [SVG](coupling_scan/case_03/profile.svg) | [CSV](coupling_scan/case_03/replica_101/evb_profile.csv) |
| 4 | 12 | [SVG](coupling_scan/case_04/profile.svg) | [CSV](coupling_scan/case_04/replica_101/evb_profile.csv) |
| 5 | 14 | [SVG](coupling_scan/case_05/profile.svg) | [CSV](coupling_scan/case_05/replica_101/evb_profile.csv) |
| 6 | 15 | [SVG](coupling_scan/case_06/profile.svg) | [CSV](coupling_scan/case_06/replica_101/evb_profile.csv) |
| 7 | 16 | [SVG](coupling_scan/case_07/profile.svg) | [CSV](coupling_scan/case_07/replica_101/evb_profile.csv) |
| 8 | 18 | [SVG](coupling_scan/case_08/profile.svg) | [CSV](coupling_scan/case_08/replica_101/evb_profile.csv) |
| 9 | 20 | [SVG](coupling_scan/case_09/profile.svg) | [CSV](coupling_scan/case_09/replica_101/evb_profile.csv) |
| 10 | 22 | [SVG](coupling_scan/case_10/profile.svg) | [CSV](coupling_scan/case_10/replica_101/evb_profile.csv) |
| 11 | 24 | [SVG](coupling_scan/case_11/profile.svg) | [CSV](coupling_scan/case_11/replica_101/evb_profile.csv) |

Each case also includes profile metadata and thermochemistry. The HTML viewer retains the original gaps and warnings. A lower apparent barrier does not establish the correct coupling. Archived data have not been refitted or regenerated.

After pulling, open the complete viewer locally:

```bash
cd /home/hp/nayanika/github/EVB_MHETase/Water_Bond_EVB_Test/old_water
xdg-open case_studies/coupling_scan/index.html
```
