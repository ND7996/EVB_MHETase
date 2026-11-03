# Force-field provenance reconciliation: paper R topology vs installed ff19SB

## Evidence reviewed

- The supplied Pedro JCIM paper describes ff19SB for the protein and GAFF/RESP for the custom acyl-Ser substrate. This statement describes the published model.
- The deposited Amber topology `pedro_paper_MD_inputs/MD/wtstep2.top` carries Amber prmtop version stamp `V0001.000`, date 19 December 2021. The available deposited MD folder contains the topology, coordinate/restart files, and reaction/QM inputs, but no LEaP input or log that records the exact parameter source/version used to create this topology.
- The local R OpenMM System was deserialized from that deposited prmtop using OpenMM `AmberPrmtopFile` in `build_mhetase_paper_amber_R.py`; it is not a System freshly built from the installed ff19SB XML.
- The installed OpenMM `amber19-all.xml` includes `amber19/protein.ff19SB.xml`. Local XML metadata reports AmberTools 24.8; the installed OpenMM documentation says its bundled Amber19 conversions come from AmberTools 24 and were converted with OpenMMForceFields/ParmEd. (See [OpenMM force-field documentation](https://github.com/openmm/openmm/blob/master/docs-source/usersguide/application/02_running_sims.rst#L470-L502).)

## Direct mapped comparison

A protein-only System generated from the installed Amber19 ff19SB XML was compared to the R System through the complete atom map:

- For mapped particle masses and nonbonded charge/LJ values, 8,067 of 8,074 protein atoms match at 1e-6 tolerance (ignoring sigma where epsilon is zero). The seven differences are in the product SER183 conversion and transferred proton.
- For bonded and nonbonded-exception *term signatures*, the comparison is not a direct match: R and P counts were 8,186/8,187 bonds, 14,715/14,716 angles, 36,592/20,289 periodic torsions, 558/559 CMAPs, and 43,998/44,003 exceptions; exact mapped signatures match for 6,220 bonds, 7,912 angles, 11,724 torsions, 558 CMAPs, and 20,753 exceptions. Torsion representation includes zero-force entries in R, so these counts are not an energy-equivalence test. The additional product CMAP is the Cys182–Ser183–Glu184 context.

One example shows the magnitude of a bonded-term difference for a standard protein atom pair: PRO2 CD–HD2 is 0.1097 nm / 276,646.08 kJ mol⁻¹ nm⁻² in the deposited R System, compared with 0.1090 nm / 284,512.0 kJ mol⁻¹ nm⁻² in the installed XML-generated protein System. This is evidence that the two stored representations are not numerically interchangeable as-is; it does not identify the exact cause.

## Interpretation

The paper’s stated ff19SB method, the 2021 topology timestamp, and the current OpenMM AmberTools 24.8 conversion are related evidence, but they do not prove that the discrepancy is caused by a specific AmberTools version change. The deposited prmtop does not itself retain an explicit force-field label, and the build log/input needed to resolve that is absent from the local deposit.

Therefore, do not replace the R protein terms wholesale with a new System generated from the installed ff19SB XML. A viable P construction must preserve a single, documented parameter source across the R/P diabats: either recover the exact source inputs/version used for the deposited topology, or retain the R-derived terms on unchanged atoms and carefully rebuild only chemically changed terms with a compatible source and complete mapped audits. The product TPA GAFF/RESP parameterization and the EVB reactive parameters remain separate missing steps.

## Reproduction files

- `audit_p_protein_vs_r_particle_parameters.py` and `p_protein_vs_r_particle_parameter_audit.json`
- `audit_p_protein_vs_r_bonded_terms.py` and `p_protein_vs_r_bonded_parameter_audit.json`
- `build_mhetase_paper_amber_R.py`, `pedro_paper_MD_inputs/MD/wtstep2.top`, and `mhetase_paper_amber_R_system.xml`

These are static serialization and parameter-signature audits. They do not evaluate energies/forces, fit EVB parameters, create a complete P System, or run a simulation.
