# OPLS-AA/M carboxylic-acid analogue for P3 product TPA

**Status:** partial alternative-source analogue only. This is not a P3 FFLD product parameter assignment and cannot be merged into the current P3 R System.

## Analogue found

EVBOpenMM's bundled OPLS-AA/M files include protonated glutamate (`GLUP`), with the neutral carboxylic-acid group classes `C267` (acid carbon), `O269` (carbonyl O), `O268` (hydroxyl O) and `H270` (acid H). That supplies plausible *source-specific* internal COOH bonded records and LJ class values for comparison with the product's new C1–O2/OH–HH group.

The GLUP source charges for those atoms are C267 +0.52, O269 −0.44, O268 −0.53 and H270 +0.45 e (group sum 0). These belong to an aliphatic glutamate residue. Do not transfer them to aromatic TPA as a product RESP set. The source has internal bonds C267–O268 (450, 1.364 Å), C267–O269 (570, 1.229 Å), and O268–H270 (553, 0.945 Å), plus angles O268–C267–O269 (80, 121°) and C267–O268–H270 (35, 113°). These are raw values as stored in `par_opls_aam.inp`; keep its source unit convention when using them.

The OPLS-AA/M file stores LJ Rmin/2 and epsilon values: C267 (2.1046163 Å, 0.105 kcal/mol), O269 (1.6612438 Å, 0.21), O268 (1.6836931 Å, 0.17), H270 (0, 0). The bundled builder's README explains how the class self LJ values are constructed for the OpenMM XML. These values are still alternative-source candidates, not FFLD-derived P values.

## Critical missing terms

The supplied OPLS-AA/M parameter file has no **C145–C267** bond term for attaching the acid carbon to an aromatic TPA ring, and no corresponding `C145–C267–O268/O269` angle or aryl-acid torsion. It only supplies aliphatic C–C267 attachment terms such as C136–C267. Thus it does not parameterize the complete aryl-COOH fragment.

The P3 reactant is Schrödinger FFLD 4.1.0/OPLSAA. A prior direct FFLD-versus-EVBOpenMM OPLS-AA/M comparison found mismatches (including hydroxyl-H LJ and multiple proper torsions), so the matching functional-group labels or some matching numeric values do not establish that the two complete force-field sources are interchangeable.

## Viable disposition

This analogue can inform a separate route only if both R and P are rebuilt in a consistent OPLS-AA/M force field and the missing aryl-acid connection terms and TPA charges are independently parameterized and reviewed. For the existing P3 FFLD route, obtain product terms from the matching FFLD source/version or a validated equivalent. Do not insert this partial acid analogue into the P3 endpoint System.

Machine-readable term/value record: `p3_product_opls_aam_acid_analogue_audit.json`.

## Follow-up search for aromatic ring attachment classes

A second static search checked `C145`, the substituted aromatic types `C501/C502`, and the GLUP acid carbon `C267` across both `par_opls_aam.inp` and the generated OpenMM XML. It found no term record containing both an aromatic candidate and C267. In the OPLS-AA/M type source, C501/C502 are indole carbon classes used in tryptophan; they are not generic aromatic carboxyl-link classes. This confirms the missing aryl-COOH connection cannot be filled from the currently bundled OPLS-AA/M parameter files by choosing a nearby class.
