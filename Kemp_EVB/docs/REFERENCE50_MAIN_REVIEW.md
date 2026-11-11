# JACS protocol main article: relevance to the Kemp case

Reviewed uploaded `jacs.4c09428.pdf`, Gutierrez-Rus et al., JACS2025,147,14978–14996, [DOI10.1021/jacs.4c09428](https://doi.org/10.1021/jacs.4c09428). [The evidence record](reference50_main_review.json) includes the PDF SHA256; the article PDF is not republished here.

**Yes, this is a Kemp-eliminase paper.** Its GNCA4-WT, GNCA4-12, V4 and V4-4 variants catalyze elimination of5-nitrobenzisoxazole. They differ from the Nature2025 Des27/Des27.7 scaffolds. The Nature paper cites this article as its EVB protocol source; its structures/protonation choices must not simply replace the Des27 files.

The EVB section on journal pages14992–14993 confirms Q6/OPLS-AA/TIP3P with SCAAS and local reaction field, and describes reactive Morse/van der Waals updates intended to reduce product-state instabilities. It says the protocol and parameters follow reference18: Risso et al., *Enhancing a De Novo Enzyme Activity by Computationally-Focused Ultra-Low-Throughput Screening*, Chemical Science2020,11,6134–6148.

The article identifies **[Zenodo12666978](https://zenodo.org/records/12666978)** as containing sample inputs, updated parameter files and starting structures. This is a different deposition from the supplied Nature-paper archive, Zenodo14563437. Its actual EVB/QFEP/reference content has not been inspected: the metadata request returned a proxy403 error from this environment. The next retrieval target is its EVB/analysis package, with reference18 as the stated calibration-method source; this article alone does not establish numerical alpha/H12 or independent reference targets.

The authors' reactive-term stability updates are separate from the ordinary-LJ conversion bug already corrected in the OpenMM importer. Do not apply a second speculative parameter modification merely because the paper mentions an update. Supplied native FEP coefficients remain the current imported input values until direct comparison evidence exists.

The selected implementation remains OpenMM through EVBOpenMM, with changed boundary/electrostatics. Recovering Q6 settings will provide comparison evidence, but does not by itself validate their transfer to this model. No coupling/offset or physical-barrier claim was changed by reading the article. Existing enzyme raw energies are retained.
