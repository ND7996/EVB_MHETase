# Kemp elimination: paper, EVB method and OpenMM adaptation

## What the paper studies

Listov et al., **Complete computational design of high-efficiency Kemp elimination enzymes**, *Nature* (2025), [doi:10.1038/s41586-025-09136-2](https://doi.org/10.1038/s41586-025-09136-2), reports computationally designed enzymes that catalyse Kemp elimination. The workshop uses the Des27.7-IN case to explain how a reaction model connects enzyme structure to calculated activation free energies. This is a designed Kemp eliminase, not MHETase.

The reaction is base-catalysed ring opening of 5-nitrobenzisoxazole. Asp162 abstracts the substrate proton while the N–O bond breaks, producing a nitrile/phenoxide species and protonated Asp. The same atoms are retained in reactant and product descriptions. Our original mechanism diagram is in the presentation; it is not a copied publisher figure.

Read the article together with its **Supplementary Information**, available under the article's supplementary-information section. Supplementary Table 3 reports computed barriers and experimental apparent barriers. The Des27.7-IN computed value used as a workshop comparison is 13.2 ± 0.6 kcal/mol; that uncertainty is the reported replica standard deviation. An apparent barrier derived from experimental kcat is a distinct quantity.

The deposited simulation inputs are at [Zenodo, doi:10.5281/zenodo.14563437](https://doi.org/10.5281/zenodo.14563437), including the supplied EVB_Simulations.zip. The [denovoKemp repository](https://github.com/Fleishman-Lab/denovoKemp) supplies design code; design code is not a substitute for reaction parameters and simulation inputs.

## What EVB means

Empirical valence bond describes a reaction by mixing force-field descriptions of different bonding patterns, called diabatic states. For two states the Hamiltonian is

```
H = [[V_R(x), H12],
     [H12, V_P(x) + alpha]]
```

Here x is one shared molecular configuration, V_R and V_P are its reactant and product state energies, alpha sets their relative energy origin, and H12 couples the states. The lower eigenvalue is the mixed ground-state potential. Coupling allows a smooth change in state character; it is not itself the reaction barrier.

A potential-energy scan is not a free-energy profile. Mapping simulations sample intermediate potentials, commonly lambda*V_R + (1-lambda)*V_P, with consistent offsets. Both state energies are recorded for each configuration. Free-energy perturbation connects windows, and EVB reweighting reconstructs a profile along an energy-gap coordinate. The activation free energy is measured from the reactant basin to the intervening maximum. Adequate overlap, equilibration, independent replicas and reference calibration are required before assigning a physical barrier.

Gap zero denotes equality of the chosen diagonal energies, with a specified offset convention. It does not require the sampled free-energy maximum to lie at zero. Centring a plotted peak is a display operation and does not validate a transition state.

## Q6 and OpenMM for this same example

The authors used Q6/Qdyn for EVB dynamics and QFEP for analysis, with OPLS-AA/TIP3P and a SCAAS sphere/local reaction field. The published protocol uses 30 replicas, 30 ns equilibration and 51 production windows of 200 ps. Separate conventional MD used Amber ff19SB/GAFF2/OPC; those are not the EVB force-field settings.

OpenMM is a programmable molecular dynamics engine. EVBOpenMM adds the EVB force/model layer. This adaptation imports the Des27.7-IN reactant/product mapping and reactive parameters into a 6,330-atom system. It uses OpenMM dynamics, Python workflow control, JSON/CSV energies, DCD trajectories and restart/checkpoint files.

The important model change is the environment: this implementation uses a finite nonperiodic droplet with direct electrostatics, a wall and fixed outer protein instead of Q's SCAAS/local-reaction-field treatment. It therefore changes the Hamiltonian and is not an exact Q6 reproduction. Energy units and reference conventions also require conversion: OpenMM uses kJ/mol and nm, whereas the source uses kcal/mol and angstrom. The source Morse minimum is −De; the library minimum is zero, requiring a +44.5 kcal/mol product-state convention correction here. See [COMPARISON.md](COMPARISON.md) for the complete comparison.

## Where the archived analysis parameters came from

The related protocol is Gutierrez-Rus et al., **Enzyme Enhancement Through Computational Stability Design Targeting NMR-Determined Catalytic Hotspots**, *JACS* (2025), [doi:10.1021/jacs.4c09428](https://doi.org/10.1021/jacs.4c09428), with its Supporting Information. Its [Zenodo archive, doi:10.5281/zenodo.12666978](https://doi.org/10.5281/zenodo.12666978), includes Kemp_variants.zip and qfep.inp. That input supplies H12=100.4 and native alpha=−110 kcal/mol. With this implementation's Morse correction the total product offset is −65.5 kcal/mol.

This is a GNCA scaffold archive, not the Des27 structure archive. Matching reactive sections supports checking the protocol; it does not establish that parameter transfer to a changed electrostatic environment is physically calibrated. Original source bytes and attribution are retained in the repository.

## What the audience actually sees

The core exercise demonstrates EVB mixing on an imposed geometric path. The full-enzyme example reuses a short saved OpenMM run with 21 windows and 50 records per window. Its coarse source-parameter profile gives about 9.57 kcal/mol, without established convergence or validated parameter transfer. The scan compares 25 coupling/offset pairs and five target-matched examples. Matching 13.2 by changing parameters is a workshop sensitivity exercise, not an independent reproduction of the paper. Grey is the archived-parameter baseline on the same saved data; blue is the selected pair and red is the chosen target.
