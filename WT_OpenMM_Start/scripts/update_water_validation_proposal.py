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
DATA=WATER/'docs/validation/voth_calibration'
summary={'summaries':json.loads((DATA/'potential_scan_summary.json').read_text())}
calibration=json.loads((DATA/'calibration.json').read_text())
rows=list(csv.DictReader((DATA/'potential_scan.csv').open()))
fig,axes=plt.subplots(1,3,figsize=(11,3.7),layout='constrained')
for ax,report in zip(axes,summary['summaries']):
 r=report['oo_nm'];local=[p for p in rows if float(p['oo_nm'])==r]
 ax.plot([float(p['delta_nm']) for p in local],[float(p['relative_potential_kcal_mol']) for p in local],'-o',ms=2.5,lw=1.7,color='#1769aa')
 ax.axvline(0,ls='--',lw=1,color='#666');ax.set_title(f'Fixed O–O = {r:.2f} nm',fontsize=11)
 ax.set_xlabel('delta = r(O1,H2) − r(O2,H2) (nm)',fontsize=9);ax.tick_params(labelsize=8)
 extent=max(abs(float(p['delta_nm'])) for p in local);ax.set_xticks([-extent,-extent/2,0,extent/2,extent]);ax.grid(alpha=.15)
 ax.text(.5,.90,('Center minimum' if report['center_above_slice_minimum_kcal_mol']==0 else f"Center height: {report['center_above_slice_minimum_kcal_mol']:.3f} kcal/mol"),ha='center',transform=ax.transAxes,fontsize=8)
axes[0].set_ylabel('Potential above each slice minimum (kcal/mol)',fontsize=9)
fig.suptitle('Voth-reference-matched two-water potential: constrained slices, not a bulk-water PMF',fontsize=12)
figure=WATER/'docs/figures/voth_reference_calibration.png'
fig.savefig(figure,dpi=190);plt.close(fig)
(DOCS/'figures').mkdir(exist_ok=True)
shutil.copy2(figure,DOCS/'figures/voth_reference_calibration.png')
(ROOT/'workshop/evb_lab/assets').mkdir(exist_ok=True)
shutil.copy2(figure,ROOT/'workshop/evb_lab/assets/voth_reference_calibration.png')

# Separate sampled conditional PMF: this is not the relaxed potential figure above.
staged=WATER/'docs/validation/voth_staged'
fep_rows=list(csv.DictReader((staged/'evb_profile.csv').open()))
fig,ax=plt.subplots(figsize=(8,4.5),layout='constrained')
segments=[]
for row in fep_rows:
    if not row['evb_ground_free_energy'].strip():
        if segments:ax.plot(*zip(*segments),'-o',ms=3,lw=1.8,color='#1769aa');segments=[]
        continue
    segments.append((float(row['gap_center']),float(row['evb_ground_free_energy'])))
if segments:ax.plot(*zip(*segments),'-o',ms=3,lw=1.8,color='#1769aa')
ax.axvline(0,ls='--',lw=1,color='#666');ax.grid(alpha=.15)
ax.set(xlabel='Energy-gap coordinate (kcal/mol)',ylabel='Conditional free energy above minimum (kcal/mol)',
    title='Voth restricted-cluster mapping-FEP — single-seed pilot')
profile_figure=WATER/'docs/figures/voth_mapping_fep.png'
fig.savefig(profile_figure,dpi=190);plt.close(fig)
shutil.copy2(profile_figure,DOCS/'figures/voth_mapping_fep.png')
shutil.copy2(profile_figure,ROOT/'workshop/evb_lab/assets/voth_mapping_fep.png')
stage_report=json.loads((staged/'sampling.json').read_text())

paras=[
'The water test now has an OpenMM implementation of the seven-atom, two-state restriction of the Voth-group EVB3.2 model, calibrated against the versioned native RAPTOR implementation. It contains H5O2+ with charge +1 e. R/P remain alternative localized bonding descriptions rather than assumed metastable physical species. The previous arbitrary toy force field and its ~16 kcal mol−1 mapping-FEP outputs are historical software examples, not results of this new model.',
'The new backend uses the native state-specific water/hydronium charges, water harmonic and hydronium Morse bonds, angle terms, LJ mixing and special cross-pair interaction, switched diagonal repulsions, and geometry-dependent coupling. For two isolated waters there are no environmental atoms, so the exchange-charge/environment contribution is zero. The implementation converts the native angstrom/kcal conventions to OpenMM units and retains a zero relative state offset. It is not a two-state approximation claimed to reproduce bulk proton transport.',
f"The native-reference calibration fits a coupling amplitude and a common energy origin against 15 native potential-energy configurations, starting the amplitude at 10 kcal mol−1. Twelve distinct bent/perturbed configurations are held out and forces are never fitted. The recovered native-sign amplitude is {calibration['fitted_amplitude_kcal_mol']:.6f} kcal mol−1; it multiplies a geometry-dependent function and is not a constant coupling or a barrier. The common energy origin is numerically zero and is not a diabatic state shift. Held-out maximum energy and force errors are {calibration['metrics']['held_out']['energy_max_abs_kcal_mol']:.2e} kcal mol−1 and {calibration['metrics']['held_out']['force_max_abs_kcal_mol_angstrom']:.2e} kcal mol−1 angstrom−1. Five relaxed scan checkpoints and a serialized-XML replay also match native results. These checks establish implementation/reference agreement, not experimental accuracy or parameter uncertainty.",
'The coordinate test fixes the oxygens and axial proton and relaxes spectator hydrogens over 61 delta points at each O–O distance, where delta = r(O1,H2) − r(O2,H2). All 183 optimizations meet the declared criteria and none activates the generous spectator bounds. At O–O = 0.24 nm the shared-proton center is the slice minimum. At 0.27 nm the center is about 2.542 kcal mol−1 above resolved off-center minima. At 0.30 nm that height is about 18.225 kcal mol−1. This strong distance dependence explains why no universal few-kcal water target was imposed. The values are constrained classical potential-energy differences, not activation free energies, bulk-water barriers, spectra or quantum proton distributions.',
'The reference is the official Voth RAPTOR source at commit 4e6d4f8081887fff973861fcb846540579de9547 with LAMMPS stable_23Jun2022. Native single-cluster comparison required an explicitly recorded restoration of the legacy cut-pair initializer; physics coefficients were unchanged and the upstream gas-mode warning remains. Thus the check does not imply that the authors experimentally validated this isolated restriction. Before that patch, the official periodic 770-atom example also completed a 100-step, 0.5 fs NVE execution check, with 26 states initially. That 0.05 ps control is not converged bulk sampling or a transport/free-energy validation. A complete bulk-water OpenMM implementation remains unfinished.',
'Voth (2006) and the official RAPTOR references provide the selected model background. The Asmis protonated-dimer spectrum is a separate experimental validation question, not a numerical fit target extracted here. Publisher full-text/SI access remains blocked, so no experimental spectral or table agreement is claimed. Further physical validation requires matched experimental/QM references, nuclear-quantum/vibrational treatment where appropriate, and sustained multistate solvent sampling with uncertainty for a bulk benchmark. Hynes-specific numerical targets were not assigned without a checked source.',
'The completed deliverables are now a reference-parameterized OpenMM force model, actual native-reference amplitude recovery, independent energy/force tests, structural scans, reusable calibration/quick-demo commands, and recorded provenance. No physical barrier was selected simply to make a curve look plausible. Water-model coefficients are not transferable to the MHETase reactive region; enzyme preparation, reaction-path parameterization and scientific sampling gates remain separate.'
]


paras.extend([
'The original command style is restored with Voth as the default: water_protocol.py --mode prepare, relax, fep, diagnose, fit and profile. The fit stage performs independent multi-start native-reference fitting, not fitting of a sampled barrier. Five starting amplitude magnitudes (5, 10, 15, 25, 35 kcal mol−1) crossed with three common energy origins (−5, 0, 5 kcal mol−1) all recover the same native amplitude. Selection is based only on training cost; held-out forces/energies are not used for tuning.',
'The staged sampling case is a more constrained conditional ensemble than the relaxed potential slices: oxygens and a native-geometry spectator framework are fixed, and only the named H2 proton moves in three dimensions at 300 K. A declared finite-cluster far wall is included in sampling and target energies. Coupling-assisted mapping uses U_lambda = lambda V_R + (1−lambda) V_P − |H12(x)| + U_wall; MBAR removes that sampling bias using stored per-frame energies and targets the actual lower variable-coupling EVB surface. This is genuine mapping-window dynamics and reweighting, not a renamed coordinate scan or a change in the physical target to lower its barrier.',
f"The completed staged pilot used 21 windows, 1,000 equilibration plus 8,000 production steps per window, 0.25 fs, friction 5 ps−1 and seed101, requesting 47.25 ps and 16,800 records. It resolved {stage_report['replicas'][0]['resolved_bins']}/40 bins without internal gaps, with minimum neighboring overlap {stage_report['replicas'][0]['minimum_neighbor_overlap']:.3f}, zero detected extra-state violations and zero wall energy. Short 1 ps NVE integration screens passed at three mapping weights. These are numerical checks only: one seed does not establish independent repeatability, and importance-weight ESS does not correct time correlation. The energy-gap-coordinate conditional PMF has a different coordinate, entropy and constraints from the relaxed potential slices; their heights are not identical observables. No peak is forced to zero and no experimental or bulk-water barrier is claimed."
])

references=[
'Asmis, K. R. et al. Gas-Phase Infrared Spectrum of the Protonated Water Dimer. Science 2003, 299, 1375–1377. https://doi.org/10.1126/science.1081634. Background citation; article/SI quantitative results not independently verified in this revision.',
'Kaiser, S.; Yue, Z.; Peng, Y.; Nguyen, T.; Chen, S.; Teng, D.; Voth, G. A. Molecular Dynamics Simulation of Complex Reactivity with the Rapid Approach for Proton Transport and Other Reactions (RAPTOR) Software Package. Journal of Physical Chemistry B 2024, 128, 4959–4974. Bibliography checked in the official source README; full paper not retrieved.',
'Voth group, RAPTOR native implementation and tests/1H3O_256Wat example, source revision 4e6d4f8081887fff973861fcb846540579de9547. https://github.com/uchicago-voth/raptor. Native-reference energy/force calibration and a short native bulk execution check were completed; no converged bulk sampling or OpenMM bulk implementation is claimed.'
]
references.append('Shirts, M. R.; Chodera, J. D. Statistically optimal analysis of samples from multiple equilibrium states. Journal of Chemical Physics 2008, 129, 124105. https://doi.org/10.1063/1.2978177. Method reference for MBAR; no experimental water target is assigned.')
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
end.insert_paragraph_before('Figure 4. Constrained proton-sharing potential slices of the Voth-reference-matched two-water restriction in OpenMM. Delta=0 is marked without shifting a peak. The short O–O slice has a shared-proton minimum; the 0.27 nm slice has a ~2.542 kcal mol−1 central height and the 0.30 nm slice ~18.225 kcal mol−1. Each curve uses its own slice minimum. Spectator bounds are inactive at all optima. These are computed potential differences, not experimental/spectral agreement or bulk-water activation free energies.')
for paragraph in doc.paragraphs:
 if paragraph.text.startswith('Voth group, RAPTOR native implementation'):
  paragraph.text=next(r for r in references if r.startswith('Voth group,'))
profile_picture=end.insert_paragraph_before();profile_picture.add_run().add_picture(str(profile_figure),width=Inches(6.0))
end.insert_paragraph_before('Figure 5. Sampled conditional energy-gap PMF from the staged Voth mapping-FEP pilot. Oxygens/spectator framework are fixed, H2 moves, and the far wall remains inactive. MBAR reweights the actual per-frame variable coupling and removes the declared sampling bias. There are no internal missing bins in this single-seed run; no interpolation or peak shifting is applied. This conditional free-energy profile is not Figure 4’s relaxed potential slice or a liquid-water activation free energy.')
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
    '![Native-reference potential slices](figures/voth_reference_calibration.png)','','![Conditional mapping-FEP pilot](figures/voth_mapping_fep.png)','',
    '## References','',*references]
(DOCS/'WATER_VALIDATION_REVISION.md').write_text('\n'.join(md)+'\n')
print('Updated proposal DOCX, highlighted DOCX, Markdown revision and original diagnostic figures.')
