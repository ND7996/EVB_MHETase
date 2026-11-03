"""Determine whether the small P3 FFLD artifacts can parameterize the R/P endpoints."""
from __future__ import annotations
import argparse, json, os, sys
from pathlib import Path

BASE = Path(r"D:\MHETase\P3_MHETase")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-dir', type=Path, default=BASE)
    p.add_argument('--output', type=Path, default=Path(r"D:\MHETase\mhetase_openmm_inputs\p3_small_fragment_parameter_audit.json"))
    a = p.parse_args()
    sys.path.insert(0, os.environ.get('EVBOPENMM_SRC', r'D:\EVBOpenMM\src'))
    from evbopenmm.parameterizer.opls import parse_ffld
    from openmm import app
    d = a.source_dir
    pdb = app.PDBFile(str(d / 'smt.pdb'))
    atoms = list(pdb.topology.atoms())
    pdb_bonds = {tuple(sorted((bond[0].index, bond[1].index))) for bond in pdb.topology.bonds()}
    ff = parse_ffld(d / 'SMTparam.ffld11')
    order_ok = len(atoms) == len(ff.atoms) and all(
        atom.element is not None and atom.element.symbol.upper() == row.vdw_symbol[:1].upper()
        for atom, row in zip(atoms, ff.atoms)
    )
    idx = ff.index_of()
    bonds = {tuple(sorted((idx[x], idx[y]))) for x, y, _, _ in ff.stretch}
    def i(name):
        return next((a.index for a in atoms if a.name == name), None)
    def has_bond(a_name, b_name):
        ia, ib = i(a_name), i(b_name)
        return False if ia is None or ib is None else tuple(sorted((ia, ib))) in bonds
    def atom_neighbors(atom_name):
        ai = i(atom_name)
        return sorted(a.name for a in atoms if a.index != ai and tuple(sorted((ai, a.index))) in bonds)
    c1_idx = i('C1')
    c1_ff = ff.atoms[c1_idx] if c1_idx is not None and c1_idx < len(ff.atoms) else None
    c1_bond_terms = []
    if c1_idx is not None:
        for x, y, k, r0 in ff.stretch:
            xi, yi = idx[x], idx[y]
            if c1_idx in (xi, yi):
                c1_bond_terms.append({'ffld_atoms': [x, y], 'k_kcal_mol_A2': k,
                                      'r0_A': r0, 'pdb_atom_names': [atoms[xi].name, atoms[yi].name]})
    ring_names = {'C2', 'C3', 'C4', 'C5', 'C6', 'C7'}
    ring_atoms = [a for a in atoms if a.name in ring_names]
    ring_ffld_atoms = [{'pdb_atom': a.name, 'ffld_atom': ff.atoms[a.index].name,
                        'type': ff.atoms[a.index].opls_type, 'symbol': ff.atoms[a.index].vdw_symbol,
                        'comment': ff.atoms[a.index].comment} for a in ring_atoms]
    ring_indices = {a.index for a in ring_atoms}
    ring_bond_terms = []
    for x, y, k, r0 in ff.stretch:
        xi, yi = idx[x], idx[y]
        if xi in ring_indices and yi in ring_indices and tuple(sorted((xi, yi))) in pdb_bonds:
            ring_bond_terms.append({'pdb_atoms': [atoms[xi].name, atoms[yi].name],
                                    'ffld_atoms': [x, y], 'k_kcal_mol_A2': k, 'r0_A': r0})
    try:
        bad = parse_ffld(d / 'SMT2param.ffld11')
        product_parse = {'parsed': True, 'atom_count': len(bad.atoms), 'charge_e': bad.total_charge}
    except Exception as exc:
        product_parse = {'parsed': False, 'error': str(exc)}
    second = app.PDBFile(str(d / 'smt2.pdb'))
    product_pdb_atoms = list(second.topology.atoms())
    report = {
        'status': 'VALID_FFLD_FRAGMENT_NOT_R_OR_P;_NO_VALID_P_FRAGMENT_PARAMETER_FILE',
        'source_files': {'reactant_fragment_pdb': str(d / 'smt.pdb'),
                         'reactant_fragment_ffld': str(d / 'SMTparam.ffld11'),
                         'candidate_second_fragment_pdb': str(d / 'smt2.pdb'),
                         'candidate_second_ffld': str(d / 'SMT2param.ffld11')},
        'SMTparam_ffld11': {
            'atom_count': len(ff.atoms), 'bond_count': len(ff.stretch),
            'angle_count': len(ff.bending), 'proper_count': len(ff.proper),
            'improper_count': len(ff.improper), 'reported_charge_e': ff.total_charge,
            'atom_order_element_alignment_to_smt_pdb': order_ok,
            'C1_O1_bond_present': has_bond('C1', 'O1'),
            'C1_O2_bond_present': has_bond('C1', 'O2'),
            'C1_HC1_bond_present': has_bond('C1', 'HC1'),
            'C1_neighbors': atom_neighbors('C1'),
            'C1_neighbor_count': len(atom_neighbors('C1')),
            'C1_ffld_atom': ({'name': c1_ff.name, 'type': c1_ff.opls_type,
                              'vdw_symbol': c1_ff.vdw_symbol, 'charge_e': c1_ff.charge,
                              'comment': c1_ff.comment} if c1_ff else None),
            'C1_bond_terms': c1_bond_terms,
            'putative_TPA_ring_atom_assignments': ring_ffld_atoms,
            'putative_TPA_ring_bond_terms': ring_bond_terms,
            'attacking_water_present': any(a.residue.name in {'HOH','WAT','TIP3'} for a in atoms),
            'interpretation': 'This is a parseable 40-atom capped fragment, but it is not a chemically valid P3 R or P endpoint parameter set. In its mapped PDB/FFLD order, C1 is bonded to C2, O2, O1, and HC1 (four neighbors); O2 is also bonded to HO2. FFLD assigns the corresponding central carbon a hemiacetal-like type and harmonic single-bond terms, not a carbonyl carbon. The six mapped atoms C2-C7 also receive alkane CT assignments (type 135) and single C-C terms around 1.529 A, unlike the aromatic TPA ring in the product input. Thus the graph is intermediate-like/non-endpoint and chemically mismatched to the intended R/P TPA fragment. Do not use these terms to construct either endpoint or to infer EVB parameters. Its net-neutral charge is also a capped-fragment charge, not the full P3 system charge.'
        },
        'SMT2param_ffld11': {
            'pdb_atom_count': len(product_pdb_atoms), 'pdb_bond_count': second.topology.getNumBonds(),
            'parameter_parse': product_parse,
            'interpretation': 'No valid FFLD parameter table was produced; this file cannot supply product endpoint parameters.'
        },
        'P3_product_endpoint_changes_not_parameterized_by_these_files': [
            'split the C1-O1 acyl ester into TPA C1-OH and Ser OG-HG',
            'form C1-water O and break water O-H2',
            'assign consistent product TPA, regenerated Ser, protonation and environment parameters'
        ],
        'evidence_scope': 'Static parsing/topology inspection only; no OpenMM System, Context or energy calculation was created.'
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({'status': report['status'], 'reactant_fragment': report['SMTparam_ffld11'],
                      'second_fragment': report['SMT2param_ffld11']}, indent=2))
    print(f'Wrote {a.output}')

if __name__ == '__main__': main()

