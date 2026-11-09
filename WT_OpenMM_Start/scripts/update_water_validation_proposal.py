#!/usr/bin/env python3
"""Authoring helper: update the proposal's water section from recorded diagnostics.

Requires python-docx, numpy and matplotlib in an authoring environment. It does
not change the MHETase scientific sections or run a simulation.
"""
from pathlib import Path
import csv
import json
import os
import shutil
os.environ.setdefault('MPLCONFIGDIR','/tmp/water-proposal-mpl')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from docx import Document
from docx.enum.text import WD_COLOR_INDEX
from docx.shared import Inches

ROOT=Path(__file__).resolve().parents[2]
WATER=ROOT/'Water_Bond_EVB_Test'
DOCS=ROOT/'WT_OpenMM_Start/project_docs'
DATA=WATER/'docs/validation/proton_sharing'
summary=json.loads((DATA/'summary.json').read_text())
rows=list(csv.DictReader((DATA/'potential_scan.csv').open()))
fig,axes=plt.subplots(1,3,figsize=(11,3.7),layout='constrained')
for ax,report in zip(axes,summary['summaries']):
 r=report['oo_distance_nm'];local=[p for p in rows if float(p['oo_distance_nm'])==r]
 ax.plot([float(p['delta_nm']) for p in local],[float(p['relative_potential_kcal_mol']) for p in local],'-o',ms=2.5,lw=1.7,color='#1769aa')
 ax.axvline(0,ls='--',lw=1,color='#666');ax.set_title(f'Fixed O–O = {r:.2f} nm',fontsize=11)
 ax.set_xlabel('delta = r(O1,H2) − r(O2,H2) (nm)',fontsize=9);ax.tick_params(labelsize=8)
 ax.set_xticks([-.06,-.03,0,.03,.06]);ax.grid(alpha=.15)
 if report['slice_minimum_at_grid_edge']:ax.text(.5,.90,'Slice minimum at grid edge',ha='center',transform=ax.transAxes,fontsize=8)
axes[0].set_ylabel('Potential above each slice minimum (kcal/mol)',fontsize=9)
fig.suptitle('Existing illustrative H5O2+ potential: constrained diagnostic, not physical water barriers',fontsize=12)
figure=WATER/'docs/figures/proton_sharing_diagnostic.png'
fig.savefig(figure,dpi=190);plt.close(fig)
(DOCS/'figures').mkdir(exist_ok=True)
shutil.copy2(figure,DOCS/'figures/proton_sharing_diagnostic.png')
(ROOT/'workshop/evb_lab/assets').mkdir(exist_ok=True)
shutil.copy2(figure,ROOT/'workshop/evb_lab/assets/proton_sharing_diagnostic.png')

paras=[
'The current water example contains seven mapped atoms, H5O2+, with total charge +1 e. Its two localized descriptions are H3O+(O1) + H2O(O2) and H2O(O1) + H3O+(O2), tracking H2 between the oxygens. These are diabatic bonding descriptions, not established physical metastable reactant/product basins. Exact endpoint exchange justifies a zero state offset and symmetric implementation checks, but does not prove a central transition state, a physical barrier, or a bulk-water reaction free energy. The earlier six-atom autoionization inputs are historical and describe different chemistry.',
'The revised first check uses the proton-sharing coordinate delta = r(O1,H2) − r(O2,H2) and the oxygen separation R_OO. The new script check_proton_sharing.py evaluates the current lower EVB potential on an odd delta grid at fixed R_OO = 0.24, 0.27 and 0.30 nm, independently relaxing spectator hydrogens while holding the oxygens and axial bridging proton fixed. It reports optimizer residuals, exchange symmetry, local curvature and grid-edge minima without forcing a central minimum or peak. The chosen grid is a diagnostic, not paper-derived parameterization. These are constrained classical potential-energy slices, not free energies, unconstrained equilibrium geometries, spectra or quantum proton distributions.',
'The executed diagnostic retains the illustrative H12 = 2.390057 kcal mol−1 and alpha = 0. All 123 constrained optimizations met the configured criteria. The central neighborhoods are locally concave at all three tested separations. At R_OO = 0.24 nm, delta = 0 is about 13.224 kcal mol−1 above the slice minimum near |delta| = 0.042 nm. At the other two separations, slice minima occur at the scanned grid edges, so their basin positions are unresolved. These values diagnose the existing toy potential and are not real-water barriers. They are not interchangeable with the earlier ~16 kcal mol−1 mapping-FEP free-energy estimate. No parameters were changed to make the diagnostic pass.',
'Asmis et al. (2003), Gas-Phase Infrared Spectrum of the Protonated Water Dimer, is a relevant isolated-cluster spectroscopy reference for the shared-proton/Zundel discussion. Its exact structural, experimental and spectral results still require the article and supplementary information: publisher and attempted author-site access returned HTTP 403 during this revision. No numerical target or claimed spectral agreement is assigned from that unverified full text. A quantitative cluster reference needs a documented potential/geometry and an appropriate vibrational or nuclear-quantum treatment; a delocalized proton distribution is not by itself a classical activation barrier.',
'For a real liquid-water benchmark, the selected prospective reference is the Voth MS-EVB/MS-RMD route, following the recommendation to consult Voth or Hynes rather than treat the cluster as bulk water. Voth (2006) provides background; the official Voth-group RAPTOR source, manual and single-proton example were actually retrieved and inspected at commit 4e6d4f8081887fff973861fcb846540579de9547. The native example contains 770 atoms: 255 waters, one hydronium and one chloride counterion, in a periodic box with zero net charge. It defines EVB 3.2 with geometry-dependent coupling, exchange-charge terms, multistate proton pathways and long-range electrostatics. Copying an isolated coupling or charge set into the present two-state model does not reproduce that Hamiltonian.',
'The next physical validation must first select and read the exact reference papers/SI and reproduce a documented native model with a matched implementation. Proton-sharing/O–O distributions, proton-solvation structure, charge delocalization and, for transport, the center-of-excess-charge dynamics should be assessed with independent uncertainty and attention to concentration, boundaries and classical versus quantum nuclei. Only after energy, force, state-selection and electrostatic conventions agree should an OpenMM reproduction be claimed. The native source example has not been compiled or simulated here, and no equivalent OpenMM multistate model has been established. Hynes-specific quantitative references remain to be selected and checked.',
'The completed deliverables are therefore a corrected interpretation, the new structural-coordinate diagnostic, recorded evidence and a checked prospective bulk-reference source audit. A physically calibrated cluster potential and a validated liquid-water benchmark remain unfinished. There is no universal few-kcal/mol fitting target across these different systems. Water-model parameters are not transferred to MHETase, and none of these software checks validates the enzyme reaction pathway.'
]
references=[
'Asmis, K. R. et al. Gas-Phase Infrared Spectrum of the Protonated Water Dimer. Science 2003, 299, 1375–1377. https://doi.org/10.1126/science.1081634. Background citation; article/SI quantitative results not independently verified in this revision.',
'Kaiser, S.; Yue, Z.; Peng, Y.; Nguyen, T.; Chen, S.; Teng, D.; Voth, G. A. Molecular Dynamics Simulation of Complex Reactivity with the Rapid Approach for Proton Transport and Other Reactions (RAPTOR) Software Package. Journal of Physical Chemistry B 2024, 128, 4959–4974. Bibliography checked in the official source README; full paper not retrieved.',
'Voth group, RAPTOR native implementation and tests/1H3O_256Wat example, source revision 4e6d4f8081887fff973861fcb846540579de9547. https://github.com/uchicago-voth/raptor. Source and manual inspected; no native or OpenMM bulk simulation is claimed.'
]
path=DOCS/'MHETase_project_proposal_updated.docx'
doc=Document(path)
start=next(p for p in doc.paragraphs if p.text.startswith(('Separate water-model workflow check','Water validation:')))
end=next(p for p in doc.paragraphs if p.text=='Mutants that broaden substrate scope')
node=start._p.getnext()
while node is not None and node is not end._p:
 following=node.getnext();node.getparent().remove(node);node=following
start.text='Water validation: proton-sharing diagnostics and a prospective bulk reference'
for text in paras:end.insert_paragraph_before(text)
picture=end.insert_paragraph_before();picture.add_run().add_picture(str(figure),width=Inches(6.0))
end.insert_paragraph_before('Figure 4. New constrained potential-energy scans of the existing illustrative H5O2+ model. The dashed line marks delta=0, not an imposed transition state. Oxygen positions and the axial proton are fixed, and spectator hydrogens are relaxed independently. Curves are referenced to their own slice minima. Edge minima at 0.27/0.30 nm require wider scans. The concave centers diagnose an uncalibrated potential; these are not physical water barriers or a reproduction of the Asmis spectrum.')
existing='\n'.join(p.text for p in doc.paragraphs)
for reference in references:
 if reference not in existing:doc.add_paragraph(reference)
doc.save(path)
# Keep an aligned highlighted edition, marking this revision's water text/reference additions.
flag=False
for para in doc.paragraphs:
 if para.text.startswith('Water validation:'):flag=True
 if para.text=='Mutants that broaden substrate scope':flag=False
 if flag or para.text in references:
  for run in para.runs:run.font.highlight_color=WD_COLOR_INDEX.YELLOW
doc.save(DOCS/'MHETase_project_proposal_updated_with_changes_highlighted.docx')
md=['# Proposal water-validation revision','',*sum(([p,''] for p in paras),[]),
    '![Constrained diagnostic of the existing illustrative model](figures/proton_sharing_diagnostic.png)','',
    '## References','',*references]
(DOCS/'WATER_VALIDATION_REVISION.md').write_text('\n'.join(md)+'\n')
print('Updated proposal DOCX, highlighted DOCX, Markdown revision and original diagnostic figures.')
