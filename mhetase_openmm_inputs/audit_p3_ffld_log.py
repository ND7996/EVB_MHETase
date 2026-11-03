"""Static alignment audit for a P3 PDB and an EVBOpenMM-readable OPLS FFLD log."""
from __future__ import annotations
import argparse, json, sys
from collections import Counter
from pathlib import Path

DEFAULT_R = Path(r"D:\MHETase\P3_MHETase\initial_structure.pdb")
DEFAULT_LOG = Path(r"D:\MHETase\P3_MHETase\SMT_param.log")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pdb', type=Path, default=DEFAULT_R)
    p.add_argument('--ffld-log', type=Path, default=DEFAULT_LOG)
    p.add_argument('--output', type=Path, default=Path(r"D:\MHETase\mhetase_openmm_inputs\p3_ffld_alignment_audit.json"))
    a = p.parse_args()
    src = Path(__file__).resolve().parents[2] / 'EVBOpenMM' / 'src'
    if (src / 'evbopenmm').is_dir(): sys.path.insert(0, str(src))
    else:
        configured = Path(__import__('os').environ.get('EVBOPENMM_SRC', r'D:\EVBOpenMM\src'))
        sys.path.insert(0, str(configured))
    from evbopenmm.parameterizer.opls import parse_ffld
    from openmm import app
    pdb = app.PDBFile(str(a.pdb))
    atoms = list(pdb.topology.atoms())
    ff = parse_ffld(a.ffld_log)
    atom_count_match = len(atoms) == len(ff.atoms)
    element_mismatches = []
    if atom_count_match:
        for i, (atom, row) in enumerate(zip(atoms, ff.atoms)):
            symbol = row.vdw_symbol[:1].upper()
            if atom.element is None or atom.element.symbol.upper() != symbol:
                element_mismatches.append({'index0': i, 'pdb_atom': atom.name,
                                           'pdb_element': atom.element.symbol if atom.element else None,
                                           'ffld_symbol': row.vdw_symbol})
    ff_index = ff.index_of()
    ff_bonds = {tuple(sorted((ff_index[x], ff_index[y]))) for x, y, _, _ in ff.stretch}
    pdb_bonds = {tuple(sorted((bond[0].index, bond[1].index))) for bond in pdb.topology.bonds()}
    def show(pair):
        i, j = pair
        return {'i0': i, 'atom_i': atoms[i].name, 'res_i': atoms[i].residue.name,
                'resid_i': atoms[i].residue.id, 'j0': j, 'atom_j': atoms[j].name,
                'res_j': atoms[j].residue.name, 'resid_j': atoms[j].residue.id}
    missing_in_ffld = sorted(pdb_bonds - ff_bonds)
    missing_in_pdb = sorted(ff_bonds - pdb_bonds)
    def residue_pair(pair):
        i, j = pair
        left = (atoms[i].residue.name, atoms[i].residue.id)
        right = (atoms[j].residue.name, atoms[j].residue.id)
        return left, right
    def grouped(pairs):
        counts = Counter()
        for pair in pairs:
            left, right = residue_pair(pair)
            if left[0] == right[0] == 'CYS':
                label = 'CYS-CYS cross-residue link'
            elif left[0] == right[0] == 'SMT':
                label = 'within-SMT bond'
            elif {left[0], right[0]} == {'CYS', 'SMT'}:
                label = 'CYS-SMT peptide-boundary bond'
            else:
                label = f'{left[0]}-{right[0]} other'
            counts[label] += 1
        return dict(sorted(counts.items()))
    disulfide_records = []
    for i, j in missing_in_ffld:
        left, right = atoms[i], atoms[j]
        if left.name == right.name == 'SG' and left.residue.name == right.residue.name == 'CYS':
            row_i, row_j = ff.atoms[i], ff.atoms[j]
            disulfide_records.append({
                'atom_i': f'CYS{left.residue.id}:{left.name}',
                'atom_j': f'CYS{right.residue.id}:{right.name}',
                'ffld_i': {'type_id': row_i.opls_type, 'vdw_symbol': row_i.vdw_symbol,
                           'partial_charge_e': row_i.charge, 'comment': row_i.comment},
                'ffld_j': {'type_id': row_j.opls_type, 'vdw_symbol': row_j.vdw_symbol,
                           'partial_charge_e': row_j.charge, 'comment': row_j.comment},
                'ffld_charge_sum_e': round(row_i.charge + row_j.charge, 6),
            })
    result = {
      'status': 'PASS' if atom_count_match and not element_mismatches and not missing_in_ffld and not missing_in_pdb else 'BLOCKED_FORCE_TOPOLOGY_RECONCILIATION',
      'inputs': {'pdb': str(a.pdb), 'ffld_log': str(a.ffld_log)},
      'ffld_counts': {'atoms': len(ff.atoms), 'bonds': len(ff.stretch), 'angles': len(ff.bending),
                      'propers': len(ff.proper), 'impropers': len(ff.improper),
                      'reported_total_charge_e': ff.total_charge,
                      'summed_partial_charge_e': round(sum(x.charge for x in ff.atoms), 6)},
      'pdb_counts': {'atoms': len(atoms), 'bonds': len(pdb_bonds)},
      'atom_count_match': atom_count_match,
      'element_mismatch_count': len(element_mismatches), 'element_mismatches': element_mismatches,
      'topology_bond_set_match': not missing_in_ffld and not missing_in_pdb,
      'bond_difference_groups': {
          'PDB_only': grouped(missing_in_ffld),
          'FFLD_only': grouped(missing_in_pdb),
      },
      'pdb_disulfide_parameter_records': disulfide_records,
      'bonds_in_PDB_but_absent_FFLD': [show(x) for x in missing_in_ffld],
      'bonds_in_FFLD_but_absent_PDB': [show(x) for x in missing_in_pdb],
      'interpretation': 'FFLD atom/parameter tables parse, but do not serialize an OpenMM System. Resolve all bond-topology differences and their force parameters before constructing the R System XML.'
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({k: result[k] for k in ('status','ffld_counts','pdb_counts','topology_bond_set_match')}, indent=2))
    print(f'Wrote {a.output}')

if __name__ == '__main__': main()
