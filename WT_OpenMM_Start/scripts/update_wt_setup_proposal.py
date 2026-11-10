"""Update enzyme readiness in the proposal while preserving water and mutant sections.

Authoring dependency: python-docx. No simulation is run or raw results imported.
"""
from pathlib import Path
from docx import Document
from docx.enum.text import WD_COLOR_INDEX

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / 'project_docs'
REPLACEMENTS = {
'Project summary.': 'Project summary. I will test whether an OpenMM/EVB model can describe overall water-driven deacylation of the Ser225–TPA acyl-enzyme in wild-type MHETase. The neutralized Amber v2 input set now supplies both classical endpoint Systems, starting structures and a complete atom map, and a short restrained classical endpoint test has executed. This is a preparation milestone, not a reaction simulation. Reactive soft-pair terms, a compatible QM-region cutoff, reaction-path/state-model validation and subsequent sampling/calibration remain necessary before interpreting an enzyme EVB profile.',
'OpenMM provides the molecular-mechanics endpoint Systems;': 'OpenMM provides the molecular-mechanics endpoint Systems; EVBOpenMM will connect the reactant and product descriptions only after the reactive model is complete. The active Amber v2 inputs use ff14SB protein, TIP3P water and GAFF2/Psi4-RESP terms for the acyl-Ser–TPA reactant and regenerated-Ser/TPA product. Each state has 84,679 particles in a 9.613 nm periodic box, PME with a 1.0 nm real-space cutoff, and 10 common Na+ ions giving approximately zero net charge. The complete 84,679-pair atom map is bijective and mapped masses agree. R/P particle-index order differs around the reactive region; comparisons must use atom identities. The earlier 84,699-particle, net −10 e systems are historical, not the active short-run inputs. The supplied product mass sidecar predates a small harmonization; the new runner uses the authoritative masses in the XML Systems. Both partially minimized starting structures require continued preparation. Classical endpoint terms are supplied, but the EVB record remains incomplete: four gas-phase Morse candidates, unfitted C/O/H soft-pair values, a proposed rather than validated QM-region cutoff, and unfitted state offset/coupling. The later upload supplies provisional library defaults (C=90, a=2.5) and proposed MM/QM cutoffs of 1.0 nm in separate fields, not reviewed fitted values. The MM cutoff is known. The four endpoint-derived reactive pairs do not explicitly encode a transient His528–H bond; mechanism/path evidence must establish the required state and reactive-term representation. A separate exploratory Amber/Lorentz–Berthelot adapter now handles the v2 ion map, restores native unshared bond/angle terms and synchronizes periodic PME scaling. Its existence does not validate reaction-path fidelity or the provisional parameters; the older gated adapter is unchanged. No enzyme EVB/FEP profile has been computed.',
'1. Verify chemistry and endpoint definitions.': '1. Verify chemistry and endpoint definitions. Inspect acyl-enzyme and product connectivity, protonation and tautomer choices, catalytic-water placement, disulfides, atom names and total charges. The v2 inputs already neutralize both endpoints with 10 identically assigned Na+ ions, with no extra salt; review whether that ionic environment is appropriate for the intended comparison. Confirm the full map, including ions, rather than assuming index order. Decide how the transient His528–H bond and carbonyl/oxyanion response are represented; an endpoint map does not define the intervening pathway. Review aromatic improper and charge assumptions independently.',
'2. Validate parameter provenance and diagnose/relax the endpoints.': '2. Validate parameter provenance and diagnose/relax the endpoints. The documented classical lane is Amber ff14SB/TIP3P/GAFF2/Psi4-RESP. RESP uses HF/6-31G* electrostatics from single non-optimized fragment conformers, with selected ff14SB backbone/cap charges retained and ring symmetry imposed; this is a documented candidate assignment, not a unique or independently reviewed charge model. The new runner audits counts, coordinates, PME/box, neutrality, atom mapping and mapped masses, then continues restrained PME minimization before short Langevin NVT dynamics. Inspect residual forces, contacts, solvent integrity and active-site geometry, and develop a justified restraint-release/equilibration protocol before production or reaction sampling. The archive improper audit does not by itself resolve every aromatic parameter-quality question. Keep Amber terms internally consistent and separate from OPLS/FFLD.',
'The project uses Linux-based OpenMM/EVBOpenMM tools;': 'The short classical endpoint runner needs only Conda, OpenMM 8.6.1 and NumPy; no Voth/RAPTOR compiler, EVBOpenMM, AmberTools, Psi4 or Schrödinger installation is required to execute the supplied serialized Systems. Future reactive calculations require the appropriate EVB implementation and reviewed parameters; AmberTools/Psi4 can support parameter/reference generation but do not by themselves validate an enzyme QM/MM path. The α/H12 fitter cannot create missing Morse curves, soft-pair parameters or mechanism evidence. Canonical inputs and settings are in WT_OpenMM_Start/amber_lane/inputs and configs/wt_short.json; generated systems, trajectories and logs remain under ignored WT_OpenMM_Start/runs rather than being committed.',
'Week 1 —': 'Week 1 — Confirm chemistry/protonation and lab-structure compatibility with the host group. Build on the completed neutralized-input audit and short classical execution checks. Review force-field/charge/improper assumptions, inspect residual geometry and forces, and continue controlled minimization, restraint release and endpoint equilibration. The initial ion setup is supplied; revisit its suitability rather than treating neutralization as unfinished. This remains preparation, not reaction sampling.'
}
ADDITIONS = [
'Current short-run verification (10 November 2026). Both v2 endpoints passed the static input audit and separate 20-step restrained CPU smoke tests at 0.5 fs. The default reactant test also completed 200 maximum PME minimizer iterations followed by 2,000 Langevin NVT steps (1 ps) at a 300 K bath, 5 ps−1 friction and 1,000 kJ mol−1 nm−2 solute-heavy-atom restraints, using two CPU threads. Energies, forces and positions remained finite, and the final PDB retained atom identity and plausible bonded geometry. Seven new input/runner tests and 53 water regression tests passed. The product has not completed a default 1 ps validation in this integration. Neither the bounded minimizer nor these short trajectories establishes equilibration, force-field accuracy, reaction-path fidelity or an enzyme barrier.',
'Reproducibility and teaching. The main WT README now provides Conda installation, audit, a 20-step timing check, the default restrained reactant run, the separate product command, output inspection and exact longer-run settings in amber_lane/configs/wt_short.json. The new workshop/mhetase_wt folder contains a 30-minute introduction and 30-minute practical with PowerPoint/PDF slides, speaker notes and hands-on commands, alongside the retained water workshop. Required inputs and parameter provenance were merged from MHETase_amber_lane_R_P_systems_v2.zip; the larger MHETase_WT_OpenMM_Start_merged_amber_lane.zip exceeded the 32 MiB transfer limit and was not inspected. No generated enzyme trajectories or raw simulation results were added to GitHub.',
'Future laboratory structures. Replacing only coordinates is justified only if atom identities/order, connectivity, protonation, solvent/ion composition and periodic box remain compatible with the parameterized Systems. Otherwise rebuild both endpoint Systems and the explicit atom map, then repeat input, force and geometry checks and controlled preparation. New starting structures do not supply the missing EVB reactive parameters or validate the His528 relay/state model.'
]


ADDITIONS.append('Exploratory reactive mapping execution. A later upload supplied the Amber EVB builder and validation scripts, together with revised ipso-improper endpoint Systems and provisional soft-pair/cutoff settings. Integration corrected an ion-chain-label assumption, cross-state coordinates that had been compared without atom reordering, and loss of an unchanged attacking-water O–H1 bond and rigid-water angle under shared-constraint-only handling. Missing constrained bonded terms are restored from native unconstrained Amber assignments with nonbonded-assignment checks, rather than guessed stiffnesses. The separate run_wt_evb_trial.py path selects unfitted defaults only with --allow-provisional and performs actual lambda-weighted mapping dynamics. Its three-window default has 10 preparation plus 20 production steps per window at 0.25 fs: 0.0225 ps and twelve samples. That is an execution test, not adequate free-energy sampling. The candidate record remains scientifically incomplete; no fitted alpha/H12, physical enzyme barrier or His528 relay validation is produced. Generated trial files remain outside GitHub. The classical pilot and water validation remain separate.')

def update(path, highlighted=False):
    doc = Document(path)
    start = next(i for i,p in enumerate(doc.paragraphs) if p.text.startswith(('Separate water-model workflow check','Water validation:')))
    before = [p.text for p in doc.paragraphs[start:]]
    images = len(doc.inline_shapes)
    for prefix, text in REPLACEMENTS.items():
        matches = [p for p in doc.paragraphs if p.text.startswith(prefix) or p.text == text]
        if len(matches) != 1:
            raise ValueError(f'Expected exactly one paragraph starting {prefix!r}, got {len(matches)}')
        p = matches[0]
        p.text = text
        if highlighted:
            for run in p.runs:run.font.highlight_color = WD_COLOR_INDEX.YELLOW
    for p in list(doc.paragraphs):
        if p.text.startswith(('Current short-run verification (','Reproducibility and teaching.','Future laboratory structures.','Exploratory reactive mapping execution.')):
            p._element.getparent().remove(p._element)
    end = next(p for p in doc.paragraphs if p.text == 'Workflow from structures to a checked EVB profile')
    for text in ADDITIONS:
        p = end.insert_paragraph_before(text)
        if highlighted:
            for run in p.runs:run.font.highlight_color = WD_COLOR_INDEX.YELLOW
    start = next(i for i,p in enumerate(doc.paragraphs) if p.text.startswith(('Separate water-model workflow check','Water validation:')))
    assert [p.text for p in doc.paragraphs[start:]] == before, 'Water/mutant/reference text changed.'
    assert len(doc.inline_shapes) == images, 'Existing proposal images changed.'
    doc.save(path)


if __name__ == '__main__':
    update(DOCS / 'MHETase_project_proposal_updated.docx')
    update(DOCS / 'MHETase_project_proposal_updated_with_changes_highlighted.docx', True)
    (DOCS / 'WT_SETUP_REVISION.md').write_text('# WT enzyme setup revision — 10 November 2026\n\n' + '\n\n'.join([REPLACEMENTS['Project summary.'], REPLACEMENTS['OpenMM provides the molecular-mechanics endpoint Systems;'], *ADDITIONS, *list(REPLACEMENTS.values())[2:]]) + '\n')
    print('Updated proposal DOCX/highlighted edition and WT setup revision; water/mutant text and images preserved.')
