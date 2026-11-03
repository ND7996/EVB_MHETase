# EVBOpenMM parameter-to-source map for P3 MHETase

**Status:** implementation mapped; required model values are still missing. This document records what each input means, where the checked-out code consumes it, and what evidence must supply it. It does not set guessed chemistry parameters.

## 1. Reactive Morse terms: four pairs, twelve required values

For each reactive pair EVBOpenMM uses `U(r)=De*(1-exp(-alpha*(r-r0)))^2`. The inputs are `r0` in nm, `De` in kJ/mol, and `alpha` in nm⁻¹. The P3 adapter requires one triple for each pair: C1–O1 cleavage, water O–H2 cleavage, C1–water O formation, and Ser O1–H2 formation.

EVBOpenMM states these values must come from a QM dissociation curve or a traceable Q6 `.fep` source. A harmonic force-field bond cannot supply the dissociation asymptote. The reported 18.22 kcal/mol overall barrier does not determine any of the twelve Morse values. All twelve remain null.

## 2. Reactive soft-pair terms

The code replaces ordinary LJ/Coulomb for a reactive pair with `lambda*[A exp(-B r)+k_coul q_i q_j/r]` when that pair is not bonded in the selected state. The P3 adapter supplies per-element `(C,a)` values for C, O and H; the code combines atom values as `A=C_i*C_j` and `B=a_i*a_j`, with unit conversion.

The implementation defaults are C=90 kcal mol⁻¹ per atom and a=2.5 Å⁻¹ per atom. The source describes these as conventional Q6 defaults. They are not P3-fitted values, so I recorded them only as a candidate source; the P3 record remains null until this choice is justified and sensitivity-tested.

## 3. α and H12

`α` (the Hamiltonian state-offset parameter, distinct from Morse `alpha_per_nm`) is the P-state energy offset relative to R (kcal/mol); constant `H12` is the off-diagonal coupling (kcal/mol). The staged postprocessor fits only these two values from raw per-window diabatic energies, after the endpoints, Morse terms, soft-pair terms and cutoffs are fixed. It does not derive reactive bond parameters.

The selected target pair is 18.22 kcal/mol from Platero-Rochart et al. (sMD/Jarzynski) for the activation barrier and +2.6 kcal/mol from Knott et al. (SCC-DFTB3/3OB QM/MM umbrella) for reaction free energy. These are mixed-study/mixed-estimator targets. The papers’ scalar values do not provide the raw P3 surfaces. No raw FEP replica exists, and α/H12 plus search grids remain unset.

## 4. Nonbonded cutoffs: newly identified periodic-box conflict

The P3 shared-solvent coordinates have a 9.613 nm cubic periodic box. EVBOpenMM checks that a periodic cutoff is at most half the minimum-image width, so the hard upper bound here is 4.8065 nm (choose below the boundary). The actual `add_vdw_forces` signature defaults to MM=2.0 nm and QM=9.9 nm, while its docstring incorrectly says both default to 2.0 nm. A 9.9 nm QM cutoff cannot be used with this box.

In periodic mode this code uses per-state PME electrostatics; MM/QM cutoffs control the finite-range van der Waals channels. The P3 build record requires explicit cutoffs and currently leaves both null. A cutoff must be chosen for the finite box and the intended reference comparison; no value is assigned here.

## 5. Lambda sampling inputs

The current candidate schedule has 11 R/P mixing windows from (1,0) through (0,1), in 0.1 increments. These lambdas are Hamiltonian weights, not the reaction coordinate. The analysis bins the diabatic energy gap. The fitter requires at least two independent raw replicas, at least three windows per replica, and matching temperature, binning and state order. Current temperature, timestep, friction, step counts, sample interval, seeds and platform remain null.

## 6. Still required before a valid P3 model

- Build and audit consistent R/P production Systems, including the disulfide and product TPA/Ser terms.
- Obtain/prepare sourced Morse dissociation-curve data for the four exact pairs and select justified soft-pair values.
- Resolve the 38-versus-39 QM-region/link-atom convention and use one declared periodic nonbonded setup.
- Only after those inputs are fixed, prepare/authorize independent FEP replicas and fit α/H12 to the chosen two scalar targets.
- Validate proton relay/HIP response, C1–O2 valence, uncertainty and sensitivity separately; α/H12 agreement alone is not mechanism validation.

**Compatibility source:** `D:\EVBOpenMM\src\evbopenmm\models.py`, `forces\reactive.py`, and `system.py`; project adapter and fit scripts are under `D:\MHETase\mhetase_openmm_inputs`. No QM, System, energy, FEP or EVB calculation was run.

A P3-specific scan plan is now prepared in `p3_morse_dissociation_scan_plan.md/.template.json`. It covers all four required pair scans and all R/P atom maps pass a static check. It is intentionally not a runnable deck until the 38/39 QM-region count, link atoms and embedding are resolved.
