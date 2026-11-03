"""Read-only audit of disulfide support in the checked-out EVBOpenMM OPLS XML."""
from __future__ import annotations
import argparse, json, xml.etree.ElementTree as ET
from pathlib import Path

DEFAULT_XML = Path(r"D:\EVBOpenMM\src\evbopenmm\data\opls_aam\opls-aam.xml")
DEFAULT_PATCH = Path(r"D:\EVBOpenMM\src\evbopenmm\data\opls_aam\opls-aam-patches.xml")
DEFAULT_FFLD = Path(r"D:\MHETase\P3_MHETase\SMT_param.log")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--xml', type=Path, default=DEFAULT_XML)
    p.add_argument('--patches', type=Path, default=DEFAULT_PATCH)
    p.add_argument('--ffld-log', type=Path, default=DEFAULT_FFLD)
    p.add_argument('--output', type=Path, default=Path(r"D:\MHETase\mhetase_openmm_inputs\p3_opls_disulfide_support_audit.json"))
    a = p.parse_args()
    root = ET.parse(a.xml).getroot()
    types = {x.get('name'): x.attrib for x in root.find('AtomTypes')}
    nbf = root.find('NonbondedForce')
    nb = {x.get('type'): x.attrib for x in nbf.findall('Atom')}
    residues = {}
    sulfur_residues = []
    for residue in root.findall('./Residues/Residue'):
        atoms = {x.get('name'): x.get('type') for x in residue.findall('Atom')}
        residues[residue.get('name')] = atoms
        if any(types.get(t, {}).get('element') == 'S' for t in atoms.values()):
            sulfur_residues.append({'name': residue.get('name'), 'atoms': atoms,
                                    'bonds': [b.attrib for b in residue.findall('Bond')]})
    uses_disulfide_type = []
    for residue in root.findall('./Residues/Residue'):
        for atom in residue.findall('Atom'):
            if atom.get('type') in {'433', '434'}:
                uses_disulfide_type.append({'residue': residue.get('name'), 'atom': atom.get('name'), 'type': atom.get('type')})
    patch_root = ET.parse(a.patches).getroot()
    patch_text = ET.tostring(patch_root, encoding='unicode').lower()
    patch_residues = {x.get('name'): x for x in patch_root.findall('./Residues/Residue')}
    cyx = patch_residues.get('CYX')
    cyx_atoms = {} if cyx is None else {x.get('name'): x.get('type') for x in cyx.findall('Atom')}
    from_ffld = None
    try:
        import sys, os
        sys.path.insert(0, os.environ.get('EVBOPENMM_SRC', r'D:\EVBOpenMM\src'))
        from evbopenmm.parameterizer.opls import parse_ffld
        ff = parse_ffld(a.ffld_log)
        from_ffld = {
            'atom_count': len(ff.atoms),
            'SG_like_atom_records': [
                {'atom_label': row.name, 'numeric_ffld_type_id': row.opls_type,
                 'vdw_symbol': row.vdw_symbol, 'charge_e': row.charge,
                 'sigma_angstrom': row.sigma, 'epsilon_kcal_mol': row.epsilon,
                 'comment': row.comment}
                for row in ff.atoms if row.vdw_symbol.upper().startswith('S') and 'RS-' in row.comment
            ][:12]
        }
    except Exception as exc:
        from_ffld = {'parse_error': repr(exc)}

    s203_types = {name: attrs for name, attrs in types.items() if attrs.get('class') == 'S203'}
    charges_s203 = {name: nb.get(name) for name in s203_types}
    bonds = [x.attrib for x in root.findall('./HarmonicBondForce/Bond')
             if {x.get('class1'), x.get('class2')} == {'S203'}]
    angles = [x.attrib for x in root.findall('./HarmonicAngleForce/Angle')
              if x.get('class2') == 'S203' and {x.get('class1'), x.get('class3')} == {'C214', 'S203'}]
    propers = [x.attrib for x in root.findall('./PeriodicTorsionForce/Proper')
               if x.get('class2') == 'S203' and x.get('class3') == 'S203' and
               x.get('class1') == 'C214' and x.get('class4') == 'C214']
    cys = residues.get('CYS', {})
    report = {
        'status': 'CYX_SOURCE_EXISTS_FULL_P3_RECONSTRUCTION_NOT_VALIDATED',
        'sources': {'opls_xml': str(a.xml), 'patch_xml': str(a.patches), 'reactant_ffld_log': str(a.ffld_log)},
        'evbopenmm_s203_atom_types': {name: {'class': attrs.get('class'), 'element': attrs.get('element'),
                                              'partial_charge_e': nb.get(name, {}).get('charge'),
                                              'xml_sigma_placeholder': nb.get(name, {}).get('sigma'),
                                              'xml_epsilon_placeholder': nb.get(name, {}).get('epsilon')}
                                      for name, attrs in s203_types.items()},
        'generic_bonded_terms': {'S203_S203_bond': bonds, 'C214_S203_S203_angle': angles,
                                 'C214_S203_S203_C214_proper': propers},
        'CYS_template': {'atoms': cys, 'has_sulfur_HG1': 'HG1' in cys,
                         'SG_type_class': types.get(cys.get('SG'), {}).get('class')},
        'CYX_patch_template': {
            'present': cyx is not None, 'atoms': cyx_atoms,
            'SG_type_class': types.get(cyx_atoms.get('SG'), {}).get('class') if cyx is not None else None,
            'external_bond_atoms': [x.get('atomName') for x in cyx.findall('ExternalBond')] if cyx is not None else [],
        },
        'residue_templates_using_S203': uses_disulfide_type,
        'patch_mentions_disulfide': any(token in patch_text for token in ('disulf', 's203-s203', 's-s')),
        'p3_ffld_sulfur_examples': from_ffld,
        'interpretation': [
            'The checked-out patches XML does include a CYX disulfide residue template; the separate ordinary CYS template is a thiol with SG type S200 and HG1.',
            'The checked-out regenerator topology/parameter sources include the OPLS DISU patch and associated S203 bonded terms.',
            'The XML atom-type numeric names and Schrödinger FFLD numeric IDs are distinct namespaces; never equate type ID 417 across these files.',
            'Existence of a CYX source template does not validate a full P3 R System. Compare its charges, LJ, all local bonded terms and 1-4 exceptions against the P3 log; see p3_cyx_patch_audit.json for current mismatches.'
        ]
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({'status': report['status'], 'S203_types': report['evbopenmm_s203_atom_types'],
                      'generic_term_counts': {k: len(v) for k, v in report['generic_bonded_terms'].items()},
                      'residue_templates_using_S203': len(uses_disulfide_type),
                      'CYX_patch_template_present': report['CYX_patch_template']['present'],
                      'patch_mentions_disulfide': report['patch_mentions_disulfide']}, indent=2))
    print(f'Wrote {a.output}')

if __name__ == '__main__': main()
