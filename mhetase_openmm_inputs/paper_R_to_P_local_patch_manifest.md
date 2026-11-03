# Full-system MHETase R-to-P local patch manifest

**Status: audited patch contract; not a built P system.** It targets the full 73,608-particle paper-derived Amber R system with the mapped P3 product coordinates. The separate P3 OPLS/FFLD route is not interchangeable.

## What the audit establishes

- R/P endpoints each contain 73,608 mapped atoms; the 28-atom local patch leaves 73,580 mapped environment atoms.
- The mapped coordinate-file graphs differ by exactly two broken and two formed local edges, matching the four chemical endpoint pairs.
- R-side records touching the local patch are partitioned into internal and boundary terms; the JSON includes every parameter record and atom reference.
- R local bonded records classify as 27 retained-path bond candidates, 2 broken reactive bonds, and 1 auxiliary water harmonic; 44 retained-path and 3 broken-path angles; 88 retained-path proper and 9 broken-pattern proper torsions; 9 retained-path and 1 broken-pattern improper; and 2 retained R boundary CMAP records. Graph retention is not force-field approval.
- The R exception inventory has 146 pairs; the P graph implies 146 pairs, with 133 shared, 13 R-only, 13 P-only, and no shared pair changing 1–2/1–3/1–4 class. Use the exact lists in the JSON and regenerate numerical terms from product charges/LJ and Amber scaling.
- Deposited prmtop atom types and local nonbonded values are reconciled in `paper_R_prmtop_local_atom_type_audit.json`; charges remain R-only.
- The active Amber 1–4 exception scaling convention is source-confirmed in `paper_amber_14_scaling_audit.json/.md`: SCEE=1.2 and SCNB=2.0. Rebuild P exception membership from P connectivity and compute changed-pair values from approved P charges/LJ; the four zero entries in each source scale array are not alternate global factors.
- The R system includes an auxiliary water H–H geometry harmonic that is not a fifth chemical pair.

## Product-state inputs still required

- Approved mapped TPA product charge vector totaling -1 e, with O3/O4 treatment documented.
- Reviewed compatible GAFF2 atom types and complete TPA bonded/LJ/improper terms.
- Regenerated Ser183 atom and internal terms from compatible Amber source.
- Ser183/Cys182/Glu184 boundary terms and both CMAP torsions reviewed against source and product graph.
- Complete P nonbonded exceptions and 1-4 scaling regenerated; unchanged system charge and particle inventory proven.
- A deterministic P System builder with an exact R-to-P force diff and no missing/unexpected terms.

## EVB inputs after the product system

- Four reactive Morse parameter triplets fitted to mechanism-appropriate QM reference curves; not derivable from the published barrier alone.
- Soft-pair parameters and state-dependent exclusions justified and sensitivity-audited.
- Path-level evidence for transient His528 proton relay and C1-O2 tetrahedral/oxyanion response; the endpoint pair list alone does not encode the relay.
- Method-matched energy/path data and raw mapping-FEP replicas to fit alpha/H12 and uncertainty.

## Parameter boundary

The 28-atom table in the JSON contains P and mapped R atom references, required P parameter source, and R charge/LJ/mass only as provenance. Every P parameter remains explicitly unassigned. The reported 18.22 and 19.8 kcal/mol barriers and +2.6 kcal/mol reaction free energy are literature comparison targets, not values that determine Morse, soft-pair, alpha or H12 parameters.

No QM/RESP/GAFF assignment, OpenMM energy, minimization, FEP or EVB simulation was performed.
