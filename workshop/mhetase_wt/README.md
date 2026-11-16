# MHETase lab-input practical

Use the new [Gaussian/Amber OpenMM instructions](../../WT_OpenMM_Start/README.md). Both endpoints have been assembled and tested in OpenMM; this is a classical initialization practical, not reactive EVB/FEP.

```bash
cd WT_OpenMM_Start
conda env create -f environment_lab.yml
conda activate mhetase-lab-openmm
python scripts/lab_openmm.py --mode audit
python scripts/lab_openmm.py --mode prepare
python scripts/lab_openmm.py --mode check
python scripts/lab_openmm.py --mode run
```

Discuss the25-atom STP vs27-atom STM distinction, Gaussian MK/ESP vs documented RESP, peptide boundary terms, missing calcium review, and why finite energies do not validate an EVB model. Compare [the new audit](../../WT_OpenMM_Start/docs/LAB_GAUSSIAN_AMBER_AUDIT.md) with [the Kemp workshop](../kemp_evb/README.md): H12/alpha calibration and reactive state definitions are system-specific. Both R/P runs save DCD and energy CSV. Duration settings are in `WT_OpenMM_Start/templates/lab_amber_short.json`.

The pre-existing PDF/slides and old Psi4 endpoint practical are retained as historical material; their84,679-particle route is distinct from the new84,829-particle Gaussian/lab route described here.

---

## Previous workshop material

# MHETase WT workshop — 30-minute introduction + 30-minute practical

This is the enzyme follow-on to the existing [water workshop](../evb_lab/README.md). Keep the water models: they teach EVB mixing and sampling; this practical teaches auditing an enzyme input set and running a restrained **classical** endpoint test. The main practical is classical; an optional follow-on executes a provisional reactive mapping-FEP smoke test without producing a calibrated enzyme barrier.

- [Presentation (PowerPoint)](MHETase_WT_workshop.pptx), [PDF](MHETase_WT_workshop.pdf), [slide source and speaker notes](SLIDES.md).
- [Hands-on commands](HANDS_ON.md).
- [Inputs, missing EVB pieces and future lab structures](INPUT_CHECKLIST.md).
- [Settings and runtime](SETTINGS.md).
- [Sources and input provenance](SOURCES.md).
- [Main run guide](../../WT_OpenMM_Start/README.md).

## Before the session

Install Conda, clone/pull the repository, and create `mhetase-wt-short` from `WT_OpenMM_Start/environment.yml`. Test the OpenMM CPU platform. For CUDA, install the driver and verify that OpenMM can create a CUDA Context; the CPU practical is the portable default. No Voth/RAPTOR compiler, AmberTools, Psi4, Schrödinger or EVBOpenMM is needed to run the supplied classical Systems.

The 84,679-particle system is much larger than the water example. Benchmark the 20-step timing command before choosing a live 1 ps demo. Pre-created environments and input downloads belong in pre-work; do not spend the practical installing packages.

## Session structure

**Talk (30 min):** endpoint chemistry, classical MD versus EVB, OpenMM and Q, structures and parameter families, atom mapping, short-run protocol, remaining reactive parameters and lab-structure replacement.

**Practical (30 min):** activate/check environment (5), audit both endpoints (5), run the 20-step timing test and optionally the 1 ps test (10), inspect generated structures/logs (5), discuss remaining EVB work and structure changes (5). If local minimization exceeds the live slot, inspect its progress and complete it after the session. This folder ships no generated simulation results.

Only the supplied MHETase deacylation endpoint pair is covered. A PETase system needs its own structures, reaction definition and parameters.

An [optional provisional mapping-FEP follow-on](HANDS_ON.md#optional-follow-on-provisional-reactive-mapping-fep) now exercises the repaired reactive scaffold. It is separate from the classical practical and supplies no calibrated enzyme barrier.
