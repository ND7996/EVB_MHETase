# Kemp EVB parameter provenance and literature review

Reviewed 16 November 2026. This is a targeted citation-chain and archive review, not a claim to have read every Kemp/Q paper.

## Main finding

Hong et al.2018 supplies the historical solution-reference calibration and full reactive parameter tables: **H12=225, alpha=−324 kcal/mol**, SI Table10 (PDFpage23), fitted to **21.2 kcal/mol** in aqueous solution. Risso et al.2020 explicitly reuses that calibration. The2025 GNCA paper explicitly updates reactive Morse/LJ terms; its archive contains **H12=100.4, alpha=−110**. Its normalized reactive sections match the supplied Des27 FEP files. These are different parameter sets; do not mix them.

The historical target is not the Des27.7-IN enzyme barrier of13.2. The older model used Q5.10; the newer protocol uses Q6. Exact Des27 reproduction still requires a complete documented native run and replica analysis, not selecting whichever parameter set yields a convenient barrier.

## Sources and inspection status

### evb1980

Warshel A., Weiss R. M. (1980). An empirical valence bond approach for comparing reactions in solution and in enzymes. JACS 102, 6218–6226. [DOI](https://doi.org/10.1021/ja00540a008).

Foundational EVB Hamiltonian and solution/enzyme comparison.

Bibliographic citation verified in Hong2018 reference27; not a source of Des27 input files.



### q1998

Marelius J. et al. Q: a molecular dynamics program for free energy calculations and empirical valence bond simulations in biomolecular systems. J. Mol. Graph. Model. 16, 213–225. [DOI](https://doi.org/10.1016/S1093-3263(98)80006-5).

Original Q implementation/background.

Bibliographic identity verified; software-method reference, not a Kemp parameter deposit.



### q62018

Bauer P. et al. (2018). Q6: A comprehensive toolkit for empirical valence bond and related free energy calculations. SoftwareX. [DOI](https://doi.org/10.1016/j.softx.2017.12.001).

Q6 implementation and reproducible software version.

Crossref metadata and Q6 source inspected; native Qdyn6/Qfep6 built at topology-recorded revision.



### kemp2010

Frushicheva M. P., Cao J., Chu Z. T., Warshel A. (2010). Exploring challenges in rational enzyme design by simulating the catalysis in artificial Kemp eliminase. PNAS 107, 16869–16874. [DOI](https://doi.org/10.1073/pnas.1010381107).

Calibration antecedent cited by Hong2018 reference15.

Citation verified in Hong2018; full-text XML retrieval returned HTTP500. No additional numerical parameters attributed directly to this source.



### kemp2011

Frushicheva M. P., Cao J., Warshel A. (2011). Challenges and advances in validating enzyme design proposals: the case of Kemp eliminase catalysis. Biochemistry 50, 3849–3858. [DOI](https://doi.org/10.1021/bi200063a).

Calibration antecedent cited by Hong2018 reference28.

Citation verified in Hong2018; full-text XML retrieval returned HTTP500. No additional numerical parameters attributed directly to this source.



### hong2018

Hong N.-S. et al. (2018). The evolution of multiple active site configurations in a designed enzyme. Nature Communications 9, 3900. [DOI](https://doi.org/10.1038/s41467-018-06305-y).

Original KE07 calibration/parameter source identified through Risso2020 reference59.

Full Methods and complete 38-page SI inspected. SI Table10 at PDFpage23: Hij225, alpha−324 kcal/mol. Tables10–21 provide reactive parameter tables.

[Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6156567/) · [Supporting information](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-018-06305-y/MediaObjects/41467_2018_6305_MOESM1_ESM.pdf) · 

### risso2020

Risso V. A. et al. (2020). Enhancing a de novo enzyme activity by computationally-focused ultra-low-throughput screening. Chemical Science 11, 6134–6148. [DOI](https://doi.org/10.1039/D0SC01935F).

Connects GNCA Kemp model to Hong2018 reference59 and reuses its solution calibration.

Full-text Methods inspected through Europe PMC. Q5.10, older 100ps windows and no new reference calibration; not the later Q6/200ps protocol. RSC direct retrieval blocked403; supplementary bundle download was incomplete.

[Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC7407621/) · 

### gutierrez2025

Gutierrez-Rus L. I. et al. (2025). Enzyme Enhancement Through Computational Stability Design Targeting NMR-Determined Catalytic Hotspots. JACS 147, 14978–14996. [DOI](https://doi.org/10.1021/jacs.4c09428).

Updated Q6 protocol and actual GNCA input archive matching normalized reactive sections of the Des27 FEP files.

Full EVB Methods and downloaded archive inspected. Authors explicitly report reactive Morse/LJ updates to reduce product-state instabilities. Archived qfep.inp gives constant100.4 and alpha−110. First-stage template recovered; no native Des27 trajectories supplied.

[Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12151457/) · [Supporting information](https://acs.figshare.com/doi/suppl/10.1021/jacs.4c09428) · [Data archive](https://doi.org/10.5281/zenodo.12666978) · 

### listov2025

Listov D. et al. (2025). Complete computational design of high-efficiency Kemp elimination enzymes. Nature 643, 1421–1427. [DOI](https://doi.org/10.1038/s41586-025-09136-2).

Target Des27/Des27.7 enzyme and reported Q6 barriers.

Article/Methods, SI Table3 and re-downloaded EVB ZIP inspected. Reported Des27.7-IN13.2±0.6; not an original-energy-file reproduction.

[Full text](https://www.nature.com/articles/s41586-025-09136-2) · [Supporting information](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09136-2/MediaObjects/41586_2025_9136_MOESM3_ESM.pdf) · [Data archive](https://doi.org/10.5281/zenodo.14563437) · 

### risso2017

Risso V. A. et al. (2017). De novo active sites for resurrected Precambrian enzymes. Nature Communications 8, 16113. [DOI](https://doi.org/10.1038/ncomms16113).

Earlier GNCA structural/conventional-MD context.

Main Methods/data availability inspected: deposited transition-state-analogue force fields and MD examples are not a substitute for a complete reactive Des27 EVB model.

[Data archive](https://doi.org/10.5061/dryad.53629) · 

## Remaining distinctions

The2018 Methods call the reference substrate4-nitrobenzisoxazole/propionate while describing the enzyme substrate as5-nitrobenzisoxazole; verify identities from structures rather than silently correcting the source. Propionate/Glu101 reference and the Asp162 Des27 model are also not identical structural systems. The SI itself gives a zero-minimum Morse formula, whereas our inspected native Q code uses a different well origin; force-field/energy conventions must be audited per implementation.

We have historical calibration evidence, but have not reconstructed and validated a solution reference for the updated force field or our changed OpenMM environment. Native energy files would permit direct numerical reanalysis; without them, the65-stage reconstructed native driver enables a new attempt with recovered-stage provenance. Full equilibration, independent replicas and author-method confirmation remain necessary.

See [NATIVE_Q6_REPRODUCTION.md](NATIVE_Q6_REPRODUCTION.md) for what actually executed and how to run the reconstructed native protocol.

## Additional archive screening

[Zenodo7140835](https://doi.org/10.5281/zenodo.7140835) advertises KE07-R7-2 topology/coordinate inputs; its ZIP was not inspected, so it is not classified as a confirmed Des27 Q6 input source. [Zenodo12756879](https://doi.org/10.5281/zenodo.12756879) describes HG3 QM/QM-MM geometries and large HDF5 trajectories; those are not automatically native Des27 Q6/EVB records. Metadata screening is distinguished from file-level verification.
