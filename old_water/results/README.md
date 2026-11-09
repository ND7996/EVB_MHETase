# Archived results for the previous water models

These are preserved results, not a new simulation or a Voth calibration. Original files are copied without changing energies, gaps, metadata or fit outcomes. `manifest.json` records source commits or saved-run paths and SHA-256 checksums for every restored file.

| Results | Main plot / data | Origin |
| --- | --- | --- |
| Original fitted profile | [PNG](github_snapshot/outputs/profile/evb_profile.png), [replica 1 CSV](github_snapshot/outputs/profile/replica_1/evb_profile.csv), [replica 2 CSV](github_snapshot/outputs/profile/replica_2/evb_profile.csv) | Historical six-atom model; large offset/coupling and incomplete sampling. Not the seven-atom model. |
| Original exploratory profile | [SVG](github_snapshot/outputs/exploratory_profile/exploratory_profile.svg) | Historical six-atom exploratory fit; limitations retained in metadata. |
| Seven-atom, two replicas | [SVG](symmetric_two_replicas/preview/unfitted_profile.svg), [raw FEP](symmetric_two_replicas/fep/), [diagnostics](symmetric_two_replicas/diagnostics/sampling.json) | Symmetric illustrative exchange test. |
| Seven-atom, one replica | [SVG](symmetric_single_replica/preview/unfitted_profile.svg), [raw FEP](symmetric_single_replica/fep/), [exploratory SVG](symmetric_single_replica/exploratory_profile/exploratory_profile.svg) | Single-replica validation and exploratory analysis. |
| Seven-atom, 21 windows | [SVG](symmetric_21_windows/preview/unfitted_profile.svg), [raw FEP](symmetric_21_windows/fep/), [diagnostics](symmetric_21_windows/diagnostics/sampling.json) | Denser sampling comparison. |
| Workshop demonstration | [SVG](workshop_demo/preview/unfitted_profile.svg), [raw FEP](workshop_demo/fep/) | Saved teaching run. |
| Earlier saved versions | [History](history/) | Every distinct tracked output version recovered from pre-Voth Git history, grouped by source commit. Unchanged versions are not duplicated. |
| Model figures and validation | [Figures](../docs/figures/), [validation](../docs/validation/) | Restored pre-Voth documentation evidence, including proton-sharing scans. |

Raw records are included where available in the saved workspace runs. The original six-atom raw FEP records were not tracked in the recovered Git history. Files that existed only on your laptop cannot be recovered from this workspace. Historical absolute paths in metadata identify the original run locations.

The seven-atom scripts in `old_water/scripts` cannot analyze six-atom records. Keep these archived results separate from new runs, which write to `old_water/outputs`. Missing regions in archived plots remain missing. None of these illustrative profiles establishes a physical water barrier.

The [11 original coupling case studies](../case_studies/README.md) include individual plots, CSVs, metadata, thermochemistry and the complete HTML comparison viewer.
