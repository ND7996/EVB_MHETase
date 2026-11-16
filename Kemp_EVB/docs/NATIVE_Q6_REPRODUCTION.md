# Native Q6 reconstruction: execution is established; the barrier is not reproduced

The actual Q6 source at revision `f04f99ed0722be0611f22dd963263bcc5bc78290` was built as Qdyn6/Qfep6 and executed on the supplied Des27.7-IN topology and FEP. A 50-step, 0.1 fs first-stage check terminated normally. It used a first-stage template recovered from the related GNCA archive, with documented Des27 substitutions. It showed hot-atom warnings and is **not equilibrated production**. No Q6 barrier is inferred from it.

The published result is **13.2 ± 0.6 kcal/mol**, Supplementary Table 3 (30-replica mean/SD). Freshly downloaded Zenodo record 14563437 has the same EVB ZIP SHA256 as the supplied archive, 89 nonmetadata files, 25 zero-byte members, no native `.en` trajectories and no QFEP files. Those empty inputs do not mean a fresh native run is impossible. They mean reconstruction choices must be explicit and original profiles cannot be directly reanalysed from this archive.

## Prepared reconstruction path

`native_q6.py` prepares 14 relaxation/heating/equilibration stages and 51 production windows, preserving nonempty native Des27 templates. It:

- Uses the complete GNCA first-stage template (Zenodo12666978) for the absent Des27 first stage, with Des27 filenames, seed and restraint end substituted.
- Generates absent 5 ns equilibration stages from the nonempty Des27 sibling stage, changing only the restart/final names.
- Generates absent production windows from a nonempty Des27 sibling window, changing only lambda and filenames/restart chain.
- Leaves nonempty native templates intact apart from symbolic placeholder substitution.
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

- Qdyn6 native first-stage 50-step execution check: normal termination, hot-atom warnings, no production barrier.
- Full 6,330-particle EVBOpenMM scaffold: finite R/midpoint/P energies/forces, linear mapping energy and one-coordinate finite-difference force check. This is an internal implementation check, not Q/OpenMM energy parity.
- Saved 21-window OpenMM records: rerun through EVBOpenMM mapping-FEP analysis, yielding conditional barrier **9.572629012215984 kcal/mol** and reaction free energy **−44.45216591932897 kcal/mol**, with convergence/calibration flags false.
- Difference from the reported Q6 mean: **−3.627370987784016 kcal/mol**. This is a reported-Q6 versus short-OpenMM comparison. A measured difference between two newly converged reproduced barriers is **not available**.

Machine-readable evidence is in `workshop/kemp_evb/data/reproduction_audit.json`. No native production or independent physical barrier agreement is claimed.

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
