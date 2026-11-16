# Native Q6 reconstruction: execution is established; the barrier is not reproduced

Qdyn6/Qfep6 at revision `f04f99ed0722be0611f22dd963263bcc5bc78290` completed two reconstructed shortened Des27.7-IN replicas, including all 65 stages and native QFEP analysis. The conditional barriers are **9.82 and 8.10 kcal/mol**; mean **8.96**, sample SD **1.216**, SEM **0.860** (n=2). This is not a full-duration/30-replica reproduction. The earlier 50-step first-stage check was only an execution diagnostic; the completed short replicas are separate calculations.

The published result is **13.2 ± 0.6 kcal/mol**, Supplementary Table 3 (30-replica mean/SD). Freshly downloaded Zenodo record 14563437 has the same EVB ZIP SHA256 as the supplied archive, 89 nonmetadata files, 25 zero-byte members, no native `.en` trajectories and no QFEP files. Those empty inputs do not mean a fresh native run is impossible. They mean reconstruction choices must be explicit and original profiles cannot be directly reanalysed from this archive.

## Prepared reconstruction path

`native_q6.py` prepares 14 relaxation/heating/equilibration stages and 51 production windows, preserving nonempty native Des27 templates. It:

- Uses the complete GNCA first-stage template (Zenodo12666978) for the absent Des27 first stage, with Des27 filenames, seed and restraint end substituted.
- Generates absent 5 ns equilibration stages from the nonempty Des27 sibling stage, changing only the restart/final names.
- Generates absent production windows from a nonempty Des27 sibling window, changing only lambda and filenames/restart chain.
- Full-duration mode leaves nonempty native templates intact apart from symbolic placeholder substitution; shortened-workshop mode explicitly changes counts/record intervals and records those changes in its manifest.
- Writes `preparation.json` with per-stage source/hash and recovery flags. It refuses an existing output directory.

This is a **documented reconstruction attempt**, not byte-for-byte recovery of all author scripts. Original scripts/seeds/restarts and confirmation of the exact Des27 analysis settings remain desirable for an exact-protocol claim. A nonempty input called “min” can specify restrained MD; the supplied Q-ready structures were already prepared/minimized through the authors' Amber route.

## Build and run native Q6

With GNU Fortran, make and Git installed, build outside this repository:

```bash
git clone https://github.com/qusers/Q6.git Q6
cd Q6
git checkout f04f99ed0722be0611f22dd963263bcc5bc78290
cd src
make Qdyn6 Qfep6 COMP=gcc FFLAGS="-O2 -DG95=1 -DQDOUBLE -ffree-line-length-none -fcray-pointer -fall-intrinsics -std=legacy -fallow-argument-mismatch"
```

From the EVB_MHETase repository root, a new first-stage execution check:

```bash
python Kemp_EVB/scripts/native_q6.py --output-dir Kemp_EVB/runs/native_q6_check --initial-check --run --qdyn /absolute/path/Q6/src/Qdyn6
```

For a new, unshortened reconstructed replica:

```bash
python Kemp_EVB/scripts/native_q6.py --output-dir Kemp_EVB/runs/native_q6_seed101 --seed 101 --run --qdyn /absolute/path/Q6/src/Qdyn6
```

This is a long native calculation: the protocol includes 30 ns equilibration and 10.2 ns production per replica, plus earlier stages. Thirty replicas correspond to more than 1.2 microseconds total. Use suitable compute resources; the short workshop is not a substitute. Do not reuse the smoke-check restart as if it were a fully relaxed/equilibrated production start.

After successful complete mapping, analyse from that replica directory:

```bash
/absolute/path/Q6/src/Qfep6 < qfep_related_protocol.inp > qfep.out
```

The input is explicitly labelled **related protocol** because its provenance is GNCA, not native Des27 output. Confirm its applicability with the original Des27 analysis setup. Inspect warnings, bins, profile shape and overlap. Repeat with independent seeds before comparing means/SD. Do not force a barrier from disconnected or inadequately sampled bins.

## What actually ran in this session

- Two shortened native Q6/QFEP replicas completed: 9.82, 8.10; mean 8.96, sample SD 1.216, SEM 0.860 kcal/mol. These are conditional, unconverged short-protocol results.

- Qdyn6 native first-stage 50-step execution check: normal termination, hot-atom warnings, no production barrier.
- Full 6,330-particle EVBOpenMM scaffold: finite R/midpoint/P energies/forces, linear mapping energy and one-coordinate finite-difference force check. This is an internal implementation check, not Q/OpenMM energy parity.
- Saved 21-window OpenMM records: rerun through EVBOpenMM mapping-FEP analysis, yielding conditional barrier **9.572629012215984 kcal/mol** and reaction free energy **−44.45216591932897 kcal/mol**, with convergence/calibration flags false.
- Difference from the reported Q6 mean: **−3.627370987784016 kcal/mol**. This is a reported-Q6 versus short-OpenMM comparison. A measured difference between two newly converged reproduced barriers is **not available**.

Machine-readable evidence is in `workshop/kemp_evb/data/reproduction_audit.json`. The shortened native result below supersedes the earlier first-stage-only status. No full-protocol reproduction or independent physical barrier agreement is claimed.

## Historical reference calibration located

The backward citation search now locates Hong2018 SI Tables10–21 (H12=225, alpha=−324; aqueous-reference activation21.2 kcal/mol), reused by Risso2020. The2025 archive uses a later force-field update and100.4/−110. This improves parameter provenance, but is not permission to insert the older pair into the new model. See [KEMP_LITERATURE_REVIEW.md](KEMP_LITERATURE_REVIEW.md) for the cited evidence and remaining updated-model reference-validation requirements.

## Resumable 30-replica cluster jobs

`--resume` checks all prepared input hashes and seed/mode, skips only stages with a normal-termination log and nonempty final restart, and preserves prior logs/output files when repeating an incomplete stage. Downstream stages are rerun after an earlier stage is repeated, so incompatible restart chains are not silently mixed.

A SLURM array job is provided in `Kemp_EVB/jobs/native_q6_replicas.slurm`. Submit from the repository root after building the pinned Q6 version and configuring your cluster account/partition/time limits:

```bash
export Q6_BIN=/absolute/path/Q6/src/Qdyn6
export QFEP_BIN=/absolute/path/Q6/src/Qfep6
sbatch Kemp_EVB/jobs/native_q6_replicas.slurm
```

This launches 30 reconstructed native replicas with independent seeds101–130. It does not recover the authors' exact seeds or guarantee agreement with their mean. The script has not been submitted to a cluster in this session; no SLURM executor is connected here. Each run's `preparation.json` records recovered templates. Inspect all QFEP outputs/overlap and independent-replica statistics before interpreting a reproduced barrier.

## Executed shortened Q6/QFEP practical

All65 native stages completed normally:14 shortened preparation stages (2.7ps), then51 windows ×200steps ×1fs = **10.2ps production**, one replica, seed101. Actual native QFEP analysis at H12=100.4, alpha=−110, kT=0.596, skip20,18bins,min5 gives **9.82kcal/mol conditional forward barrier**, reactionDG **−37.46kcal/mol**,18 populated bins and no internal gaps at this coarse resolution. The native output has0.01kcal/mol precision. No interpolation or target matching was used.

| Calculation | Forward barrier, kcal/mol | Status |
|---|---:|---|
| Published Q6 Des27.7-IN |13.2±0.6|30-replica mean/SD, Nature SI Table3|
| Our shortened native Q6/QFEP |9.82|One reconstructed replica,10.2ps production, not converged|
| Our saved EVBOpenMM adaptation |9.57|One short changed-model run,5.25ps production, not converged|

Short native minus published = **−3.38kcal/mol**. Short OpenMM minus short native = approximately **−0.25kcal/mol**. The latter is not an isolated engine error: protocols, sampling, boundaries and analysis estimators differ. Neither short run reproduces the paper's barrier. Reaction free energies must be inspected too.

The shortened calculation was used because this CPU workspace has no connected cluster scheduler; even this tiny pilot required roughly an hour. The paper requires30ns equilibration plus10.2ns production **per replica**,30replicas, with4000 discarded energy records and much stricter native analysis counts. Our short QFEP settings cannot be presented as that analysis. Longer runs can relax initial-condition bias, improve overlap and permit stability/replica uncertainty checks; they cannot guarantee13.2 or fix a changed Hamiltonian or missing provenance.

From the repository root, with the Q6 binaries built as above:

```bash
python Kemp_EVB/scripts/native_q6.py --short-workshop --seed 101 --output-dir Kemp_EVB/runs/q6_workshop --run --qdyn /absolute/path/Q6/src/Qdyn6
cd Kemp_EVB/runs/q6_workshop
/absolute/path/Q6/src/Qfep6 < qfep_related_protocol.inp > qfep.out
cd ../../..
python Kemp_EVB/scripts/analyze_native_q6.py --qfep-output Kemp_EVB/runs/q6_workshop/qfep.out --output-dir Kemp_EVB/runs/q6_workshop/analysis
```

Open `analysis/profile.html` in a browser. `profile.csv` and `summary.json` retain values and limitations. For an interrupted calculation, add `--resume` to the first command. To run an unshortened reconstructed replica, omit `--short-workshop` and choose a new directory. Use the SLURM array for independent full replicas.

Actual compact evidence is in [native_q6_short](../demo_results/native_q6_short/): QFEP input/output, prepared-input hashes/recovery manifest, all65 normal-termination log hashes,51 energy-file hashes, parsed CSV/summary and browser profile. Large native trajectories/restarts stay outside Git. The grey line/band is the **published barrier height/replicaSD**, not a recovered paper profile. Blue is our shortened native calculation in this viewer; the parameter-scan viewer's blue is explicitly OpenMM.

## Two-replica sampling/SEM exercise

With the same Q6 installation, run two independent shortened replicas and analyse both automatically:

```bash
python Kemp_EVB/scripts/run_q6_workshop_replicas.py --qdyn /absolute/path/Q6/src/Qdyn6 --qfep /absolute/path/Q6/src/Qfep6 --seeds 101 202 --run
```

The command resumes completed stages on repetition and saves `runs/q6_workshop_replicas/comparison/replicas.html` plus `replica_statistics.json`. It does not shorten the second replica further to finish faster: both have identical durations/settings. Each can require about an hour or more on CPU. SD uses the sample denominator n−1; SEM=SD/√n. At n=2 the SEM is very uncertain and captures no common model/starting-state bias. The paper reports SD, not SEM. If either replica has an unresolved barrier, the summary stops rather than quietly excluding it.

<!-- BEGIN EXECUTED REPLICA STATS -->
## Actual two-replica result

| Native Q6 seed | Conditional barrier, kcal/mol |
|---|---:|
|101|9.82|
|202|8.10|

Mean **8.96**, sample SD **1.216**, SEM **0.860 kcal/mol** (n=2). Both completed65stages with the same normalized prepared-input hash and same QFEP settings. The mean differs from paper13.2 by **-4.24 kcal/mol**. Both are shortened reconstructions, not a30-replica/full-duration reproduction. SEM does not include shared short-run, model/protocol or binning bias; n=2 cannot establish convergence. The paper reports SD, not SEM.

Compact outputs: `demo_results/native_q6_short/`, `native_q6_short_202/` and `native_q6_replicas/`. Independent native results are never pooled with the saved changed-model OpenMM result. The comparison viewer shows individual estimates and mean±SEM in blue versus the published mean±SD in grey.
