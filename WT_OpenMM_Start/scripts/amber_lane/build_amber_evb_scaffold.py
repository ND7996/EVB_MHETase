"""AMBER-LANE variant of build_p3_mhetase_evb.py (original left untouched).

Differences from the OPLS adapter: Amber ff14SB/GAFF2 Systems (v2, neutralised, 84,679 particles), Lorentz-Berthelot LJ mixing
(lj_combining='lorentz-berthelot'), NO OPLS LJ flattening, ion-aware map, and explicit PERIODIC/PME mode (the OPLS adapter never leaves EVBOpenMM's
'nonperiodic' default, which would give a cutoff-only scaffold for an already-solvated periodic box). Precalibration mode only; every gate except the
force-field-route string is kept. Provisional soft-pair/cutoff values may be injected with --provisional-defaults (EVBOpenMM/Q6 library defaults, UNFITTED).

Build-only four-pair/two-endpoint EVB adapter for P3 MHETase deacylation.

This representation does not explicitly encode transient His528 protonation
(NE2-H bond/HIP state) or a C1-O2 reactive pair. The final mechanism claim must
pass the path-level gates in the fit record. This adapter does not parameterize
endpoints, fit EVB values, create a Context, or run sampling.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.metadata
import json
import math
import os
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / "mhetase_openmm_inputs"
DEFAULT_R_PDB = ROOT / "runs" / "amber_lane" / "relax" / "R_final.pdb"
DEFAULT_P_PDB = ROOT / "runs" / "amber_lane" / "relax" / "P_final.pdb"
DEFAULT_MAP = ROOT / "runs" / "amber_lane" / "ions_R_to_P_map.json.gz"
DEFAULT_QM = PACKAGE / "qm_region_P3_candidate.json"
EXPECTED_FULL_PARTICLE_COUNT = 84679


def _ensure_checkout() -> None:
    configured = os.environ.get('EVBOPENMM_SRC')
    if not configured:
        import evbopenmm
        return
    src = Path(configured).expanduser().resolve()
    if (src / 'src/evbopenmm/__init__.py').is_file():
        src = src / 'src'
    package_init = (src / "evbopenmm" / "__init__.py").resolve()
    if not package_init.is_file():
        raise ImportError(f"EVBOpenMM source checkout not found: {src}")
    # Prefer the user's checked-out implementation even if another copy is
    # installed in site-packages or appears later on PYTHONPATH.
    sys.path[:] = [entry for entry in sys.path if Path(entry or ".").resolve() != src]
    sys.path.insert(0, str(src))
    import evbopenmm
    if Path(evbopenmm.__file__).resolve() != package_init:
        raise ImportError(
            f"Imported EVBOpenMM from {evbopenmm.__file__}, expected checkout {package_init}."
        )


_ensure_checkout()
import openmm
from openmm import app, unit
from evbopenmm.models import MorseBondParameter
from evbopenmm.system import EVBSystem
from evbopenmm.types import AtomReference


EXPECTED_R_PAIRS = {
    (('R', '1', 183, 'C1'), ('R', '1', 183, 'O1')),
    (('R', '1', 562, 'O'), ('R', '1', 562, 'H2')),
    (('R', '1', 183, 'C1'), ('R', '1', 562, 'O')),
    (('R', '1', 183, 'O1'), ('R', '1', 562, 'H2')),
}
EXPECTED_R_TO_P = {
    ('R', '1', 183, 'C1'): ('P', 'Z', 1, 'C1'),
    ('R', '1', 183, 'O2'): ('P', 'Z', 1, 'O2'),
    ('R', '1', 183, 'O1'): ('P', '1', 183, 'OG'),
    ('R', '1', 562, 'O'): ('P', 'Z', 1, 'OH'),
    ('R', '1', 562, 'H1'): ('P', 'Z', 1, 'HH'),
    ('R', '1', 562, 'H2'): ('P', '1', 183, 'HG'),
}


def load_mapping(path=DEFAULT_MAP):
    """8,091 dry-solute pairs, then identity-mapped complete 3-atom waters, then identity-mapped single-atom ions (chain 'I')."""
    with gzip.open(path, 'rt', encoding='utf-8') as fh:
        payload = json.load(fh)
    raw = payload.get('pairs')
    if not isinstance(raw, list) or len(raw) < 8091:
        raise ValueError('map must contain the audited 8,091 dry-solute atom pairs.')
    result = {}; targets = set()
    for pair in raw:
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError(f'Invalid pair: {pair!r}')
        a, b = pair
        if len(a) != 4 or len(b) != 4 or a[0] != 'R' or b[0] != 'P':
            raise ValueError(f'Invalid atom references: {pair!r}')
        a = ('R', str(a[1]), int(a[2]), str(a[3])); b = ('P', str(b[1]), int(b[2]), str(b[3]))
        if a in result or b in targets:
            raise ValueError(f'Duplicate map reference: {a!r} -> {b!r}')
        if len(result) >= 8091:
            if a[1:] != b[1:]:
                raise ValueError(f'map extension must be identity-mapped: {a!r} -> {b!r}')
            if a[3] not in {'NA', 'Na+', 'CL', 'Cl-', 'O', 'H1', 'H2'}:
                raise ValueError(f'unexpected non-water/non-ion atom in map extension: {a!r}')
        result[a] = b; targets.add(b)
    ext = list(result.items())[8091:]
    water = [p for p in ext if p[0][3] in {'O', 'H1', 'H2'}]; ions = [p for p in ext if p[0][3] in {'NA', 'Na+', 'CL', 'Cl-'}]
    if len(water) % 3:
        raise ValueError('map extension must contain complete three-atom water residues.')
    for start in range(0, len(water), 3):
        r_refs = [pair[0] for pair in water[start:start + 3]]
        if len({r_ref[1:3] for r_ref in r_refs}) != 1 or {r_ref[3] for r_ref in r_refs} != {'O', 'H1', 'H2'}:
            raise ValueError(f'map extension is not ordered as complete water residues: {r_refs!r}')
    if any(result.get(a) != b for a, b in EXPECTED_R_TO_P.items()):
        raise ValueError('reactive atom map differs from the audited mapping.')
    return result


def load_qm(path=DEFAULT_QM):
    payload = json.loads(Path(path).read_text(encoding='utf-8'))
    raw = payload.get('explicit_atom_references_R')
    if payload.get('count') != 38 or not isinstance(raw, list) or len(raw) != 38:
        raise ValueError('Expected the P3-remapped 38-reference partition candidate.')
    refs = tuple(('R', str(a[1]), int(a[2]), str(a[3])) for a in raw)
    if len(set(refs)) != 38 or any(a[2] == 20616 for a in refs):
        raise ValueError('P3 QM partition has duplicates or an unmapped paper water residue.')
    if not any(a[2] == 562 and a[3] == 'O' for a in refs):
        raise ValueError('P3 QM partition does not include attacking-water oxygen at residue 562.')
    return refs


class P3MHETaseEVBSystem(EVBSystem):
    """Strict P3 detector: four net chemical bond changes, no auxiliary pair."""

    def get_forming_breaking_bond_pairs(self, *, reference_state=None,
                                        comparison_states=None, prefer_index_pairs=True):
        if reference_state not in (None, 'R') or comparison_states not in (None, ('P',)):
            raise ValueError('P3 endpoint direction is fixed as R -> P.')
        raw = super().get_forming_breaking_bond_pairs(
            reference_state='R', comparison_states=('P',),
            prefer_index_pairs=prefer_index_pairs)
        normalized = {self._normalize_reactive_pair(pair): entries
                      for pair, entries in raw.items()}
        expected = {self._normalize_reactive_pair(pair) for pair in EXPECTED_R_PAIRS}
        if set(normalized) != expected:
            raise RuntimeError(f'P3 reactive topology mismatch; expected {expected!r}, got {set(normalized)!r}')
        return normalized


def _load_system(path):
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f'Missing audited endpoint System XML: {path}')
    obj = openmm.XmlSerializer.deserialize(path.read_text(encoding='utf-8'))
    if not isinstance(obj, openmm.System):
        raise TypeError(f'Not an OpenMM System XML: {path}')
    return obj


def _topology_reference_indices(pdb_path, state_name):
    """Map EVB atom references to particle indices in the corresponding PDB order."""
    from openmm import app

    path = Path(pdb_path)
    pdb = app.PDBxFile(str(path)) if path.suffix.lower() in {'.cif', '.pdbx'} else app.PDBFile(str(path))
    result = {}
    for atom in pdb.topology.atoms():
        ref = (state_name, str(atom.residue.chain.id), int(atom.residue.id), str(atom.name).strip())
        if ref in result:
            raise ValueError(f'Duplicate atom reference in {state_name} PDB: {ref!r}')
        result[ref] = int(atom.index)
    return result


def build(args):
    record = json.loads(args.parameters.read_text(encoding='utf-8'))
    provisional = None
    if getattr(args, 'provisional_defaults', False):
        # UNFITTED placeholders so the force scaffold can be built for alpha/H12 calibration; recorded in the scaffold metadata.
        record = json.loads(json.dumps(record))
        record['soft_pair_parameters']['by_element'] = {el: {'C': 90.0, 'a': 2.5} for el in ('C', 'O', 'H')}
        record['nonbonded_cutoffs_nm'] = {'mm': 1.0, 'qm': 1.0}
        record['status'] = 'reactive_parameters_ready'
        record['validation']['status'] = 'calibration_pending'
        provisional = {'soft_pair_by_element': 'EVBOpenMM add_reactive_softpair_vdw_forces defaults (Q6 convention C=90 kcal/mol, a=2.5 /A) -- NOT fitted',
                       'cutoffs_nm': 'mm=qm=1.0 (library periodic/PME tools use equal cutoffs; equals System PME real-space cutoff) -- NOT validated',
                       'status_override': 'record status overridden in memory to reactive_parameters_ready for the precalibration build only'}
    if record.get('schema') != 'mhetase_p3_evb_parameter_record_v1':
        raise ValueError('Parameter record must use mhetase_p3_evb_parameter_record_v1 schema.')
    if not str(record.get('force_field_route', '')).startswith('AMBER-LANE: Amber ff14SB protein + TIP3P water + GAFF2'):
        raise ValueError('This Amber-lane adapter accepts only the declared AMBER-LANE ff14SB/TIP3P/GAFF2 route record.')
    if not getattr(args, 'precalibration', False):
        raise ValueError('Amber-lane adapter is precalibration-only: final scaffold gates require validated alpha/H12 and path review.')
    validation = record.get('validation', {})
    provenance = record.get('provenance', {})
    reaction_scope = record.get('reaction_model_scope', {})
    required_scope = {
        'state_count': 2,
        'endpoint_states': ['R', 'P'],
        'endpoint_derived_reactive_morse_pair_count': 4,
        'explicit_transient_His528_NE2_H_reactive_pair': False,
        'explicit_HIP528_diabatic_state': False,
    }
    for key, expected in required_scope.items():
        if reaction_scope.get(key) != expected:
            raise ValueError(f'P3 reaction_model_scope.{key} must explicitly match {expected!r}.')
    if reaction_scope.get('mechanistic_claim_status') not in ('not_validated', 'validated_after_path_review'):
        raise ValueError('P3 model scope must state whether mechanism fidelity remains unvalidated.')
    precalibration = bool(getattr(args, 'precalibration', False))
    if precalibration:
        if reaction_scope.get('mechanistic_claim_status') != 'not_validated':
            raise ValueError('Precalibration scaffold must remain explicitly unvalidated for mechanism fidelity.')
        if record.get('status') != 'reactive_parameters_ready':
            raise ValueError("Prefit scaffold requires status='reactive_parameters_ready'.")
        if validation.get('status') not in ('not_reviewed', 'calibration_pending'):
            raise ValueError('Prefit scaffold record must not claim final scientific validation.')
        ref_ids = set(record.get('reactive_parameter_reference_ids', []))
        if not ref_ids:
            raise ValueError('Prefit reactive Morse terms must cite reactive_parameter_reference_ids.')
    else:
        if reaction_scope.get('mechanistic_claim_status') != 'validated_after_path_review':
            raise ValueError('Final scaffold requires reaction_model_scope.mechanistic_claim_status=validated_after_path_review.')
        if record.get('status') != 'reviewed_validated' or validation.get('status') != 'reviewed_validated':
            raise ValueError('Final scaffold requires a reviewed_validated parameter record.')
        for key in ('reviewed_by', 'reference_data_ids', 'barrier_kcal_mol',
                    'reaction_free_energy_kcal_mol', 'uncertainty_method',
                    'mechanism_fidelity_check', 'parameter_sensitivity_check', 'review_notes'):
            if validation.get(key) in (None, '', []):
                raise ValueError(f'Incomplete validation record: {key}')
        path_check = validation.get('mechanism_path_validation', {})
        required_observables = {
            'water_O_to_mobile_H',
            'His_NE2_to_mobile_H',
            'Ser_O_to_mobile_H',
            'C1_to_attacking_oxygen',
            'C1_to_leaving_oxygen',
            'C1_to_persistent_O2',
        }
        if path_check.get('status') != 'reviewed_pass_two_state':
            raise ValueError('Final P3 validation requires a reviewed pass on the mapped His-relay/C1-O2 path gate.')
        path_refs = path_check.get('reference_data_ids')
        path_files = path_check.get('path_energy_or_trajectory_files')
        if not isinstance(path_refs, list) or not path_refs:
            raise ValueError('P3 path validation must cite method-matched reference data IDs.')
        if not isinstance(path_files, list) or not path_files or not path_check.get('reviewed_by'):
            raise ValueError('P3 path validation must cite path/energy files and reviewer(s).')
        if not path_check.get('acceptance_criteria') or not required_observables.issubset(
            set(path_check.get('verified_observables', []))
        ):
            raise ValueError('P3 path validation must document criteria and all six required observables.')
        if path_check.get('two_state_model_decision') != 'two_state_supported':
            raise ValueError('P3 path evidence must explicitly support the concerted two-state model.')
        if not set(path_refs).issubset(set(validation.get('reference_data_ids', []))):
            raise ValueError('P3 path reference IDs must be included in validation.reference_data_ids.')
        for evidence in path_files:
            evidence_path = Path(evidence)
            if not evidence_path.is_absolute():
                evidence_path = args.parameters.parent / evidence_path
            if not evidence_path.is_file():
                raise FileNotFoundError(f'Missing P3 path-validation evidence file: {evidence_path}')
        ref_ids = set(record.get('validation', {}).get('reference_data_ids', []))
        mechanism = validation.get('mechanism_fidelity_check')
        if not isinstance(mechanism, dict) or mechanism.get('status') != 'pass':
            raise ValueError('Mechanism-fidelity review must be a structured pass record.')
        for gate in ('two_state_path_fidelity', 'his528_proton_relay',
                     'his528_protonation_state_response', 'tetrahedral_C1_O2_valence'):
            if mechanism.get(gate) != 'pass':
                raise ValueError(f'Mechanism-fidelity gate is not passed: {gate}')
        mechanism_refs = mechanism.get('reference_data_ids')
        mechanism_evidence = mechanism.get('evidence_files')
        if not isinstance(mechanism_refs, list) or not mechanism_refs:
            raise ValueError('Mechanism-fidelity gate must cite path/reference data IDs.')
        if not isinstance(mechanism_evidence, list) or not mechanism_evidence:
            raise ValueError('Mechanism-fidelity gate must cite evidence files.')
        sensitivity = validation.get('parameter_sensitivity_check')
        if not isinstance(sensitivity, dict) or sensitivity.get('status') != 'pass':
            raise ValueError('Parameter sensitivity must be a structured pass record.')
        sensitivity_parameters = sensitivity.get('tested_parameters')
        sensitivity_evidence = sensitivity.get('evidence_files')
        sensitivity_refs = sensitivity.get('reference_data_ids', mechanism_refs)
        if not isinstance(sensitivity_parameters, list) or not sensitivity_parameters:
            raise ValueError('Parameter sensitivity must list the tested parameters.')
        if not isinstance(sensitivity_evidence, list) or not sensitivity_evidence:
            raise ValueError('Parameter sensitivity must cite evidence files.')
        if not isinstance(sensitivity_refs, list) or not sensitivity_refs:
            raise ValueError('Parameter sensitivity must cite reference data IDs.')
        if not set(mechanism_refs).issubset(ref_ids):
            raise ValueError('Mechanism-fidelity reference IDs must appear in validation.reference_data_ids.')
        if not set(sensitivity_refs).issubset(ref_ids):
            raise ValueError('Sensitivity reference IDs must appear in validation.reference_data_ids.')
        evidence_files = mechanism_evidence + sensitivity_evidence
        for evidence in evidence_files:
            evidence_path = Path(evidence)
            if not evidence_path.is_absolute():
                evidence_path = args.parameters.parent / evidence_path
            if not evidence_path.is_file():
                raise FileNotFoundError(f'Missing validation evidence file: {evidence_path}')
        for key in ('barrier_kcal_mol', 'reaction_free_energy_kcal_mol'):
            if not math.isfinite(float(validation[key])):
                raise ValueError(f'Non-finite validation value: {key}')
    for key in ('parameterization_route', 'qm_method_and_basis_or_qmmm_model',
                'geometry_and_environment', 'software_and_version', 'fit_protocol',
                'reference_data_files'):
        if not provenance.get(key):
            raise ValueError(f'Incomplete provenance: {key}')
    if 'gaff2' not in str(provenance['parameterization_route']).lower():
        raise ValueError('fit provenance must identify the Amber/GAFF2 parameter source.')
    raw_morse = record.get('reactive_morse_parameters')
    if not isinstance(raw_morse, list) or len(raw_morse) != 4:
        raise ValueError('Exactly four fitted Morse records are required.')
    mapping = load_mapping(args.mapping)
    if len(mapping) != EXPECTED_FULL_PARTICLE_COUNT:
        raise ValueError(
            f'Full solvated P3 EVB requires {EXPECTED_FULL_PARTICLE_COUNT} mapped atoms; '
            f'got {len(mapping)}. The 8,091-atom dry map is not a production endpoint map.'
        )
    pairs = {}
    for entry in raw_morse:
        refs = entry.get('pair_R_references', [])
        pair = tuple(('R', str(x[1]), int(x[2]), str(x[3])) for x in refs)
        vals = entry.get('parameters', {})
        if len(pair) != 2 or pair not in EXPECTED_R_PAIRS:
            raise ValueError(f'Unexpected P3 reactive pair: {pair!r}')
        if not entry.get('fit_reference_id') or entry['fit_reference_id'] not in ref_ids:
            raise ValueError(f'Morse entry must cite an ID in validation.reference_data_ids: {pair!r}')
        vals = [float(vals[k]) for k in ('r0_nm', 'de_kj_mol', 'alpha_per_nm')]
        if not all(math.isfinite(x) and x > 0 for x in vals):
            raise ValueError(f'Invalid Morse values for {pair!r}')
        pairs[pair] = MorseBondParameter(r0_nm=vals[0], de_kj_mol=vals[1], alpha_per_nm=vals[2])
    if set(pairs) != EXPECTED_R_PAIRS:
        raise ValueError('P3 Morse record must cover each of the four exact endpoint changes.')
    soft = record.get('soft_pair_parameters', {})
    if soft.get('units') != {'C': 'kcal mol-1 atom-1', 'a': 'angstrom-1 atom-1'}:
        raise ValueError('Soft-pair units must be stated in EVBOpenMM conventions.')
    by_element = soft.get('by_element', {})
    if set(by_element) != {'C', 'O', 'H'}:
        raise ValueError('Provide fitted soft-pair C/O/H values.')
    by_element = {el: (float(v['C']), float(v['a'])) for el, v in by_element.items()}
    if any(not all(math.isfinite(x) and x > 0 for x in values) for values in by_element.values()):
        raise ValueError('Soft-pair values must be positive and finite.')
    cutoffs = record.get('nonbonded_cutoffs_nm', {})
    mm_cutoff, qm_cutoff = float(cutoffs['mm']), float(cutoffs['qm'])
    if not all(math.isfinite(x) and x > 0 for x in (mm_cutoff, qm_cutoff)):
        raise ValueError('Both nonbonded cutoffs must be positive and finite.')
    calibration = record.get('hamiltonian_calibration', {})
    if precalibration:
        if calibration.get('coupling_form') != 'constant':
            raise ValueError("Prefit P3 workflow currently requires coupling_form='constant'.")
    else:
        for key in ('state_offset_kcal_mol', 'coupling_kcal_mol', 'coupling_form', 'fit_reference_ids'):
            if calibration.get(key) in (None, '', []):
                raise ValueError(f'Missing Hamiltonian calibration: {key}')
        if not math.isfinite(float(calibration['state_offset_kcal_mol'])):
            raise ValueError('State offset must be finite.')
        if not math.isfinite(float(calibration['coupling_kcal_mol'])) or float(calibration['coupling_kcal_mol']) <= 0:
            raise ValueError('EVB coupling must be finite and positive.')
        if not set(calibration['fit_reference_ids']).issubset(ref_ids):
            raise ValueError('Hamiltonian fit references must appear in validation.reference_data_ids.')

    # Keep native Amber Lennard-Jones parameters and Lorentz-Berthelot mixing.
    from evbopenmm.forces import (
        promote_reactive_constraints_to_bonds,
    )
    state_systems = {'R': _load_system(args.r_system), 'P': _load_system(args.p_system)}
    from amber_constraint_repair import restore_unshared_constraints
    constraint_repair = restore_unshared_constraints(state_systems, {'R': args.r_pdb, 'P': args.p_pdb}, mapping, ROOT / 'amber_lane/params/MHETase_SMT_TPA_gaff2_v2_ipso_improper.xml')
    # EVBOpenMM detects changing bonds from HarmonicBondForce terms. In particular,
    # an O-H bond may have been converted to a rigid constraint by an HBonds setup.
    # Promote only the four mapped reaction pairs that are actual bonds in each
    # endpoint before constructing EVBSystem, as required by its API.
    state_pdbs = {
        'R': args.r_pdb,
        'P': args.p_pdb,
    }
    state_refs = {
        label: _topology_reference_indices(path, label)
        for label, path in state_pdbs.items()
    }
    if any(len(state_refs[label]) != EXPECTED_FULL_PARTICLE_COUNT for label in ('R', 'P')):
        counts = {label: len(refs) for label, refs in state_refs.items()}
        raise ValueError(f'Expected {EXPECTED_FULL_PARTICLE_COUNT} atoms in each solvated P3 PDB; got {counts!r}')
    if set(mapping) != set(state_refs['R']) or set(mapping.values()) != set(state_refs['P']):
        raise ValueError('Solvated P3 map must cover each R and P PDB atom reference exactly once.')
    from openmm import unit
    for label, system in state_systems.items():
        if system.getNumParticles() != EXPECTED_FULL_PARTICLE_COUNT:
            raise ValueError(
                f'{label} OpenMM System has {system.getNumParticles()} particles; '
                f'expected {EXPECTED_FULL_PARTICLE_COUNT} for the audited solvated endpoints.'
            )
    for r_ref, p_ref in mapping.items():
        r_mass = state_systems['R'].getParticleMass(state_refs['R'][r_ref]).value_in_unit(unit.dalton)
        p_mass = state_systems['P'].getParticleMass(state_refs['P'][p_ref]).value_in_unit(unit.dalton)
        if abs(r_mass - p_mass) > 1.0e-6:
            raise ValueError(f'Mapped P3 endpoint masses differ: {r_ref!r} -> {p_ref!r}: {r_mass} vs {p_mass} Da')
    reactive_index_pairs = {}
    for state_name in ('R', 'P'):
        reactive_index_pairs[state_name] = []
        for r_pair in EXPECTED_R_PAIRS:
            local_refs = r_pair if state_name == 'R' else tuple(mapping[ref] for ref in r_pair)
            try:
                reactive_index_pairs[state_name].append(
                    tuple(state_refs[state_name][ref] for ref in local_refs)
                )
            except KeyError as exc:
                raise ValueError(
                    f'Reactive atom reference is absent from {state_name} PDB: {exc.args[0]!r}'
                ) from exc
        promote_reactive_constraints_to_bonds(
            state_systems[state_name], reactive_index_pairs[state_name]
        )
    evb = P3MHETaseEVBSystem(
        {'R': str(args.r_pdb), 'P': str(args.p_pdb)},
        force_field='amber14', lj_combining='lorentz-berthelot',
        atom_mapping=mapping, prebuilt_state_systems=state_systems,
        evb_initial_state='R', reactive_residue_names={'SMT', 'TPA', 'SER'},
        auto_build_forces=False)
    # PERIODIC/PME mode for the prebuilt solvated box (EVBOpenMM only enters it through solvate_periodic_box_states,
    # which is not used for prebuilt solvated Systems). Mirrors what that method sets before the force build.
    evb._boundary_mode = 'periodic'; evb._electrostatics_mode = 'per_state'; evb._ewald_error_tolerance = 5e-4
    evb._mm_nonbonded_cutoff_nm = evb._qm_nonbonded_cutoff_nm = float(min(mm_cutoff, qm_cutoff))
    evb.set_qm_atoms(load_qm(args.qm_region))
    evb.validate_diabat_topology(raise_on_error=True)
    detected = evb.get_forming_breaking_bond_pairs()
    normalized = {evb._normalize_reactive_pair(k): v for k, v in pairs.items()}
    if set(detected) != set(normalized):
        raise ValueError('Detected P3 reactive pairs do not match reviewed Morse records.')
    evb.build_reactive_forces(
        reactive_morse_parameters=normalized,
        soft_pair_parameters_by_atom_type=by_element,
        state_dependent_exclusion_patches=True,
        mm_cutoff_distance=mm_cutoff, qm_cutoff_distance=qm_cutoff)
    if evb.evb_scaffold is None:
        raise RuntimeError('EVBOpenMM did not create an EVB scaffold.')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    # EVBOpenMM applies a 2.0 nm default box to the scaffold; restore the real solvated box (checked below) -- otherwise PME/cutoff run in the wrong cell.
    _box = app.PDBFile(str(args.r_pdb)).topology.getPeriodicBoxVectors()
    evb.evb_scaffold.setDefaultPeriodicBoxVectors(*_box)
    for _f in evb.evb_scaffold.getForces():
        if isinstance(_f, openmm.NonbondedForce) and _f.getNonbondedMethod() == openmm.NonbondedForce.PME: assert _f.getCutoffDistance().value_in_unit(unit.nanometer) * 2 < _box[0][0].value_in_unit(unit.nanometer)
    args.output.write_text(openmm.XmlSerializer.serialize(evb.evb_scaffold), encoding='utf-8')
    metadata = {
        'status': ('prefit_scaffold_for_alpha_h12_calibration' if precalibration else 'reviewed_scaffold; calibration_values_are_metadata_not_applied_to_the_OpenMM_System_XML'),
        'force_field_backend': 'Amber ff14SB/TIP3P/GAFF2 prebuilt Systems; EVBOpenMM lj_combining=lorentz-berthelot (Amber); periodic PME, per-state electrostatics; ions Na+ x10',
        'provisional_unfitted_values': provisional,
        'constraint_repair': constraint_repair,
        'evbopenmm_module': __import__('evbopenmm').__file__,
        'states': ['R', 'P'], 'particles': evb.evb_scaffold.getNumParticles(),
        'forces': evb.evb_scaffold.getNumForces(),
        'parameter_record': str(args.parameters),
        'hamiltonian_calibration': calibration,
        'validation': validation,
        'reaction_model_scope': reaction_scope,
        'representation_limits': {
            'state_count': 2,
            'endpoint_derived_reactive_pair_count': 4,
            'explicit_His528_NE2_H_reactive_pair': False,
            'explicit_HIP528_diabatic_state': False,
            'C1_O2_reactive_pair': False,
            'mechanism_fidelity': 'must be established from path/reference evidence before claiming the paper mechanism'
        },
        'limitations': [
            'No Context or sampling was run.',
            'Hamiltonian offset/coupling values are recorded for later EVB profile/FEP use; the XML is only the force scaffold.',
            'The published transient His relay and tetrahedral valence region require path-level validation.'
        ]
    }
    args.output.with_suffix('.metadata.json').write_text(json.dumps(metadata, indent=2) + '\n', encoding='utf-8')
    print(f'Built P3 EVB force scaffold: {evb.evb_scaffold.getNumParticles()} particles, '
          f'{evb.evb_scaffold.getNumForces()} forces')
    print(f'Wrote {args.output} and {args.output.with_suffix(".metadata.json")}; '
          'no Context, energy evaluation, minimization, or sampling was run.')


    return evb
def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--r-pdb', type=Path, default=DEFAULT_R_PDB)
    p.add_argument('--p-pdb', type=Path, default=DEFAULT_P_PDB)
    p.add_argument('--r-system', type=Path, default=ROOT / 'amber_lane' / 'systems_v2' / 'mhetase_AMBER_R_system_v2.xml')
    p.add_argument('--p-system', type=Path, default=ROOT / 'amber_lane' / 'systems_v2' / 'mhetase_AMBER_P_system_v2.xml')
    p.add_argument('--mapping', type=Path, default=DEFAULT_MAP)
    p.add_argument('--qm-region', type=Path, default=DEFAULT_QM)
    p.add_argument('--parameters', type=Path, default=ROOT / 'amber_lane' / 'p3_evb_parameter_record_AMBER_candidate.json')
    p.add_argument('--output', type=Path, default=ROOT / 'runs' / 'amber_lane' / 'mhetase_AMBER_evb_scaffold.xml')
    p.add_argument('--provisional-defaults', action='store_true', help='inject UNFITTED library-default soft-pair/cutoff values (precalibration build only)')
    p.add_argument('--precalibration', action='store_true', help='Build a force scaffold from reviewed reactive parameters before alpha/H12 fitting; final validation remains required later.')
    args = p.parse_args()
    build(args)


if __name__ == '__main__':
    main()
