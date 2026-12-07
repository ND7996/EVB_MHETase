#!/usr/bin/env python3
"""Build the dry R / P / path inputs of ONE Pedro structure (wildtype or point mutant) in exactly the format of classical/inputs/coordinates/, so that the
unchanged Pinto-WT pipeline (prepare -> relax -> I -> scaffolds) runs on it.

Why this works: Pedro's wildtype protein is atom-for-atom the lab reactant (same sequence, same atoms), and every mutant differs from it by ONE residue.
So the lab files are used as templates for atom order, names, bonds (CONECT) and the R->P / R->path atom maps, and only these things change:
  R    : coordinates of the Pedro snapshot (protein + acyl-Ser183 + the reacting water = the water nearest to the acyl C1), written in the lab R atom order;
         for a mutant the mutated residue block is replaced by Pedro's residue; the acyl-Ser (SMT) atoms of the mutants are renamed to the lab names by graph matching.
  P, path (-> I) : same atoms and order as the lab P / path files. All non-reacting atoms take the Pedro R coordinates; the atoms of the reacting residues
         (acyl-Ser183 / TPA, the reacting water, His486, Asp450) take the lab P / path coordinates after a rigid fit of the lab frame onto the Pedro frame over the
         shell of atoms within 10 A of C1 (the same rule as scripts/make_I_in_R_frame.py).
  Everything else (calcium, Pedro's water and ions) is dropped: the pipeline re-solvates all states with the same TIP3P/Na+ in the same cubic box as the Pinto WT.
  The solute is translated so that its centroid sits at the centre of that box. Nothing here is a validated structure; relax_state.py follows.

Usage: python scripts/pedro/make_inputs.py --snapshot all_structs/snapshots/F415A_model27.pdb --out runs/pedro/F415A/inputs [--mutation-resid 373]
(--mutation-resid is detected automatically as the residue whose atom names differ from the lab reactant)
"""
import argparse, gzip, json, shutil, sys
from itertools import combinations
from pathlib import Path
import numpy as np
import networkx as nx

P = Path(__file__).resolve().parents[2]
LAB = P / 'classical/inputs/coordinates'
DOCS_MAP = P / 'docs/candidate_R_path_P_map.json.gz'
REACT_RES = (183, 562, 486, 450)                  # acyl-Ser183 / TPA (+ water 562), His486, Asp450 in the lab R numbering
COVR = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'S': 1.05}
ION_RES = ('WAT', 'Na+', 'Cl-', 'CA', 'HOH')
ALIAS = {(1, 'H'): (1, 'H1')}                     # lab R N-terminal H is Pedro's H1


def parse(path):
    """records of ATOM/HETATM lines: dict(line, rec, serial, name, res, chain, ri, x, el) + extra lines (CONECT/CRYST1/TER)"""
    recs, extra = [], []
    for l in Path(path).read_text().splitlines():
        if l.startswith(('ATOM', 'HETATM')):
            recs.append(dict(line=l, rec=l[:6].strip(), serial=int(l[6:11]), name=l[12:16].strip(), res=l[17:21].strip(), chain=l[21], ri=int(l[22:26]),
                             x=np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]), el=(l[76:78].strip() or l[12:16].strip().lstrip('0123456789')[0])))
        else: extra.append(l)
    return recs, extra


def fmt_line(template, serial, x, name=None, res=None, ri=None, rec=None, chain=None, el=None):
    l = template
    if rec is not None: l = f'{rec:<6}' + l[6:]
    l = l[:6] + f'{serial:5d}' + l[11:]
    if name is not None: l = l[:12] + (f' {name:<3}' if len(name) < 4 else f'{name:<4}') + l[16:]
    if res is not None: l = l[:17] + f'{res:>3}' + l[20:]
    if chain is not None: l = l[:21] + chain + l[22:]
    if ri is not None: l = l[:22] + f'{ri:>4}' + l[26:]
    if el is not None: l = l[:76] + f'{el:>2}' + l[78:]
    return l[:30] + f'{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}' + l[54:]


def kabsch(A, B):
    """rotation Rm and translation such that  Rm @ (a - Ac) + Bc  best maps A onto B"""
    Ac, Bc = A.mean(0), B.mean(0); H = (A - Ac).T @ (B - Bc); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); Rm = Vt.T @ np.diag([1, 1, d]) @ U.T
    return lambda x: (Rm @ (np.atleast_2d(x) - Ac).T).T + Bc, float(np.sqrt((((Rm @ (A - Ac).T).T + Bc - B) ** 2).sum(1).mean()))


def bond_graph(atoms):
    g = nx.Graph()
    for i, a in enumerate(atoms): g.add_node(i, element=a['el'][0], anchor=None)
    for i, j in combinations(range(len(atoms)), 2):
        if np.linalg.norm(atoms[i]['x'] - atoms[j]['x']) < 1.25 * (COVR[atoms[i]['el'][0]] + COVR[atoms[j]['el'][0]]): g.add_edge(i, j)
    return g


def rename_smt(smt, dry_by_res, lab_smt, lab_names_order):
    """Pedro acyl-Ser (SMT) atoms -> lab names. Graph isomorphism on the covalent graph (elements), backbone N and C fixed by their peptide neighbours."""
    if {a['name'] for a in smt} == {a['name'] for a in lab_smt}: return {a['name']: a['name'] for a in smt}, 'names already the lab names'
    g, lg = bond_graph(smt), bond_graph(lab_smt)
    prevC = [a for a in dry_by_res[182] if a['name'] == 'C'][0]['x']; nextN = [a for a in dry_by_res[184] if a['name'] == 'N'][0]['x']
    for i, a in enumerate(smt):
        if np.linalg.norm(a['x'] - prevC) < 1.8 and a['el'][0] == 'N': g.nodes[i]['anchor'] = 'N'
        if np.linalg.norm(a['x'] - nextN) < 1.8 and a['el'][0] == 'C': g.nodes[i]['anchor'] = 'C'
    for i, a in enumerate(lab_smt):
        if a['name'] in ('N', 'C'): lg.nodes[i]['anchor'] = a['name']
    gm = nx.algorithms.isomorphism.GraphMatcher(g, lg, node_match=lambda a, b: a['element'] == b['element'] and a['anchor'] == b['anchor'])
    m = next(gm.isomorphisms_iter(), None)
    if m is None: raise SystemExit('SMT graph does not match the lab acyl-Ser graph; cannot rename (check bonds / protonation)')
    return {smt[i]['name']: lab_smt[j]['name'] for i, j in m.items()}, 'renamed by graph isomorphism'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--snapshot', type=Path, required=True); ap.add_argument('--out', type=Path, required=True); ap.add_argument('--shell-A', type=float, default=10.0)
    ap.add_argument('--mutation-resid', type=int, default=None); ap.add_argument('--fit', choices=['core', 'shell'], default='core')
    a = ap.parse_args()
    box = json.loads((LAB / 'box_vectors.json').read_text()); boxA = box['vectors_nm'][0][0] * 10
    # ---------- Pedro snapshot (one model): dry solute, water
    pr, _ = parse(a.snapshot)
    ped = [r for r in pr if r['res'] not in ION_RES]; wat = [r for r in pr if r['res'] == 'WAT']
    ped_by_res = {}
    for r in ped: ped_by_res.setdefault(r['ri'], []).append(r)
    labR, _x = parse(LAB / 'mhetase_P3_reactant_endpoint.pdb'); labP, extraP = parse(LAB / 'mhetase_P3_product_endpoint_candidate.pdb'); labQ, extraQ = parse(LAB / 'relay_path_candidate.pdb')
    _, extraR = parse(LAB / 'mhetase_P3_reactant_endpoint.pdb')
    lab_by_res = {}
    for r in labR: lab_by_res.setdefault(r['ri'], []).append(r)
    # ---------- SMT naming, mutated residue
    lab_smt = lab_by_res[183]; smt = ped_by_res[183]
    nm_map, how = rename_smt(smt, ped_by_res, lab_smt, [x['name'] for x in lab_smt])
    for r in smt: r['name'] = nm_map[r['name']]
    changed = [ri for ri in lab_by_res if ri not in (183, 562) and {r['name'] for r in lab_by_res[ri]} != {ALIAS.get((ri, r['name']), (ri, r['name']))[1] for r in ped_by_res.get(ri, [])} and
               {ALIAS.get((ri, r['name']), (ri, r['name']))[1] for r in lab_by_res[ri]} != {r['name'] for r in ped_by_res.get(ri, [])}]
    if len(changed) > 1: raise SystemExit(f'more than one residue differs from the lab reactant: {changed}')
    mut = changed[0] if changed else None
    if a.mutation_resid is not None and mut is not None and a.mutation_resid != mut: raise SystemExit(f'--mutation-resid {a.mutation_resid} but detected {mut}')
    # ---------- reacting water: Pedro water nearest to C1; H2 = the hydrogen nearer to NE2
    C1 = [r for r in smt if r['name'] == 'C1'][0]['x']; NE2 = [r for r in ped_by_res[486] if r['name'] == 'NE2'][0]['x']
    wO = [i for i, r in enumerate(wat) if r['name'] == 'O']; d = [np.linalg.norm(wat[i]['x'] - C1) for i in wO]; k = wO[int(np.argmin(d))]
    w = {'O': wat[k], 'H1': wat[k + 1], 'H2': wat[k + 2]}
    if np.linalg.norm(w['H1']['x'] - NE2) < np.linalg.norm(w['H2']['x'] - NE2): w['H1'], w['H2'] = w['H2'], w['H1']
    # ---------- R in the lab order
    def pedro_x(r):
        if r['ri'] == 183: return smt_by_name[r['name']]['x']
        if r['ri'] == 562: return w[r['name']]['x']
        key = ALIAS.get((r['ri'], r['name']), (r['ri'], r['name']))
        return ped_lookup[key]['x']
    smt_by_name = {x['name']: x for x in smt}; ped_lookup = {(r['ri'], r['name']): r for r in ped}
    R_new = []                      # (template line, key, x, new name/res)
    newR = {}                       # lab R index -> new R index
    blockR = None
    for i, r in enumerate(labR):
        if r['ri'] == mut and r['chain'] == '1':
            if blockR is None:
                blockR = len(R_new); tmpl = r['line']
                for p in ped_by_res[mut]:
                    rn = 'HIS' if p['res'] in ('HID', 'HIE', 'HIP') else p['res'][:3]
                    R_new.append(dict(line=fmt_line(tmpl, 0, p['x'], name=p['name'], res=rn, el=p['el']), key=('1', mut, p['name']), x=p['x'].copy(), mutated=True, name=p['name'], res=rn, el=p['el']))
            continue
        newR[i] = len(R_new); R_new.append(dict(line=r['line'], key=('1', r['ri'], r['name']), x=pedro_x(r).copy(), mutated=False))
    miss = [r['name'] for r in labR if r['ri'] != mut and (r['ri'], r['name']) not in ped_lookup and r['ri'] not in (183, 562) and ALIAS.get((r['ri'], r['name'])) not in ped_lookup]
    if miss: raise SystemExit(f'lab atoms without a Pedro counterpart: {miss[:10]}')
    XR = np.array([r['x'] for r in R_new]); shift = np.full(3, boxA / 2) - XR.mean(0)
    keyR = {r['key']: i for i, r in enumerate(R_new)}
    react_R = {i for i, r in enumerate(labR) if r['ri'] in REACT_RES and r['chain'] == '1'}
    # shell fits (lab frame -> Pedro frame) over atoms within shell of C1, excluding reacting residues, water, the mutated residue
    c1 = XR[keyR[('1', 183, 'C1')]]
    sh = [i for i, r in enumerate(labR) if i in newR and i not in react_R and r['res'] != 'HOH' and np.linalg.norm(XR[newR[i]] - c1) < a.shell_A]
    cm = json.load(gzip.open(DOCS_MAP)); R2Q = {int(i): int(j) for i, j in cm['R_to_path_indices']}; R2P_idx = {int(i): int(j) for i, j in cm['R_to_P_indices']}
    # fit set: 'core' = the stable atoms of the three reacting residues themselves (Ser183 N,CA,C,O,CB; His486 ring + CA,CB; Asp450 CA,CB,CG,OD1,OD2) so that the reactive
    # group lands exactly on Pedro's own active site; 'shell' = all atoms within --shell-A of C1 (the rule of make_I_in_R_frame.py; large rms when the variant's pocket differs)
    CORE = {183: {'N', 'CA', 'C', 'O', 'CB'}, 486: {'CA', 'CB', 'CG', 'ND1', 'CD2', 'CE1', 'NE2'}, 450: {'CA', 'CB', 'CG', 'OD1', 'OD2'}}
    core = [i for i, r in enumerate(labR) if r['chain'] == '1' and r['ri'] in CORE and r['name'] in CORE[r['ri']]]
    fit = core if a.fit == 'core' else sh
    T_P, rms_P = kabsch(np.array([labP[R2P_idx[i]]['x'] for i in fit]), XR[[newR[i] for i in fit]])   # lab P frame -> Pedro
    T_Q, rms_Q = kabsch(np.array([labQ[R2Q[i]]['x'] for i in fit]), XR[[newR[i] for i in fit]])       # lab path frame -> Pedro
    _, rms_shell = kabsch(np.array([labP[R2P_idx[i]]['x'] for i in sh]), XR[[newR[i] for i in sh]])   # environment mismatch, reported only
    # ---------- P and path in their lab orders
    def transplant(lab, R2X, T, label):
        inv = {j: i for i, j in R2X.items()}; new = []; newidx = {}; block = None
        for j, r in enumerate(lab):
            i = inv[j]; ri_R = labR[i]
            if ri_R['ri'] == mut and ri_R['chain'] == '1':
                if block is None:
                    block = len(new)
                    for q in R_new:
                        if q.get('mutated'): new.append(dict(line=fmt_line(r['line'], 0, q['x'], name=q['name'], res=q['res'], el=q['el']), key=q['key'], x=q['x'].copy(), mutated=True, name=q['name']))
                continue
            if i in react_R: x = T(r['x'])[0]
            else: x = XR[newR[i]].copy()
            newidx[j] = len(new); new.append(dict(line=r['line'], key=(r['chain'], r['ri'], r['name']), x=x, mutated=False))
        return new, newidx
    P_new, newP = transplant(labP, R2P_idx, T_P, 'P'); Q_new, newQ = transplant(labQ, R2Q, T_Q, 'path')
    for lst in (R_new, P_new, Q_new):
        for r in lst: r['x'] = r['x'] + shift
    # ---------- write
    out = a.out; out.mkdir(parents=True, exist_ok=True)
    def write(path, lst, lab_extra, conect_keys=None):
        lines = []; ser = {}
        for n, r in enumerate(lst, 1):
            tmpl = r['line']; lines.append(fmt_line(tmpl, n, r['x'])); ser[r['key']] = n
        head = [l for l in lab_extra if l.startswith(('REMARK', 'CRYST1'))]
        tail = []
        for l in lab_extra:
            if l.startswith('TER'): tail.append(f'TER   {len(lst) + 1:5d}' + l[11:])
        con = []
        if conect_keys:
            for a_, bs in conect_keys:
                if a_ in ser and all(b in ser for b in bs): con.append('CONECT' + ''.join(f'{x:5d}' for x in [ser[a_]] + [ser[b] for b in bs]))
        Path(path).write_text('\n'.join(head + lines + tail + con + ['END']) + '\n')
    def conect_keys(lab, extra):
        s2k = {r['serial']: ('1' if r['chain'] in ('1',) else r['chain'], r['ri'], r['name']) for r in lab}
        res = []
        for l in extra:
            if l.startswith('CONECT'):
                v = [int(x) for x in l.split()[1:]]; res.append((s2k[v[0]], [s2k[x] for x in v[1:]]))
        return res
    # SMT bonds of the lab R CONECT use lab names (we renamed to them); peptide CONECT to residues 182 / 184 stay valid for any residue 184
    write(out / 'mhetase_P3_reactant_endpoint.pdb', R_new, extraR, conect_keys(labR, extraR))
    write(out / 'mhetase_P3_product_endpoint_candidate.pdb', P_new, extraP, conect_keys(labP, extraP))
    # the lab path file carries no CONECT and relies on OpenMM finding disulfides by S-S < 3 A; Pedro's mutant snapshots have stretched S-S (3.3-7.5 A), so write them explicitly
    ss = [((' ', a_[1], 'SG'), [(' ', b_[1], 'SG')]) for a_, bs in conect_keys(labR, extraR) if a_[2] == 'SG' for b_ in bs if b_[2] == 'SG' for a_ in [a_]]
    write(out / 'relay_path_candidate.pdb', Q_new, extraQ, ss)
    # ---------- maps (lab key pairs, mutated block replaced by identity pairs)
    rawmap = json.loads(gzip.decompress((LAB / 'mhetase_P3_R_to_P_mapping.json.gz').read_bytes()))
    pairs = [pr_ for pr_ in rawmap['pairs'] if not (pr_[0][1] == '1' and pr_[0][2] == mut)] if mut is not None else rawmap['pairs']
    if mut is not None: pairs = [pr_ for pr_ in pairs if not (pr_[1][1] == '1' and pr_[1][2] == mut)] + [[['R', '1', mut, p['name']], ['P', '1', mut, p['name']]] for p in ped_by_res[mut]]
    assert len(pairs) == len(R_new) == len(P_new), (len(pairs), len(R_new), len(P_new))
    rawmap['pairs'] = pairs; rawmap['source_map'] = str(rawmap.get('source_map', '')) + ' | Pedro structure ' + a.snapshot.name + (f' (mutated residue {mut} replaced)' if mut else ' (wildtype)')
    (out / 'mhetase_P3_R_to_P_mapping.json.gz').write_bytes(gzip.compress(json.dumps(rawmap).encode()))
    keyQ = {r['key'][1:]: n for n, r in enumerate(Q_new)}; keyP = {(r['key'][1], r['key'][2]): n for n, r in enumerate(P_new) if r['key'][0] == '1'}
    R2Qn = [[newR[i], newQ[R2Q[i]]] for i in R2Q if i in newR and R2Q[i] in newQ]; R2Pn = [[newR[i], newP[R2P_idx[i]]] for i in R2P_idx if i in newR and R2P_idx[i] in newP]
    if mut is not None:
        for q in (x for x in R_new if x.get('mutated')):
            ri_, nm = q['key'][1], q['key'][2]
            R2Qn.append([keyR[q['key']], next(n for n, z in enumerate(Q_new) if z.get('mutated') and z['key'][2] == nm)])
            R2Pn.append([keyR[q['key']], next(n for n, z in enumerate(P_new) if z.get('mutated') and z['key'][2] == nm)])
    for lst in (R2Qn, R2Pn):
        assert sorted(i for i, j in lst) == list(range(len(R_new))) and sorted(j for i, j in lst) == list(range(len(R_new))), 'map is not a bijection'
    cm2 = dict(cm); cm2['R_to_path_indices'] = sorted(R2Qn); cm2['R_to_P_indices'] = sorted(R2Pn); cm2['note'] = cm['note'] + f' | regenerated for Pedro structure {a.snapshot.name}'
    (out / 'candidate_R_path_P_map.json.gz').write_bytes(gzip.compress(json.dumps(cm2).encode()))
    shutil.copy(LAB / 'box_vectors.json', out / 'box_vectors.json')
    # ---------- report; min distance of the solute to its periodic image along the box axes
    Xs = XR + shift; ext = Xs.max(0) - Xs.min(0)
    rep = dict(snapshot=a.snapshot.name, mutated_residue_local=mut, mutated_residue_paper=(mut + 42 if mut else None), smt_names=how, particles_dry=len(R_new),
               reacting_water_C1_Ow_A=round(float(min(d)), 2), fit=a.fit, fit_atoms=len(fit), fit_rms_A_P=round(rms_P, 3), fit_rms_A_path=round(rms_Q, 3), shell_atoms=len(sh), environment_rms_A_10A_shell=round(rms_shell, 3),
               translation_A=[round(float(x), 2) for x in shift], solute_extent_A=[round(float(x), 1) for x in ext], periodic_image_gap_A=[round(float(boxA - x), 1) for x in ext], box_A=boxA,
               disulfide_SS_distance_A_in_snapshot={f'{a_[1]}-{b_[1]}': round(float(np.linalg.norm(XR[keyR[('1', a_[1], 'SG')]] - XR[keyR[('1', b_[1], 'SG')]])), 2) for a_, bs in conect_keys(labR, extraR) if a_[2] == 'SG' for b_ in bs if a_[1] < b_[1]},
               calcium_dropped=any(r['res'] == 'CA' for r in pr), note='classical inputs only; no energy or structure here is validated')
    (out / 'input_report.json').write_text(json.dumps(rep, indent=1)); print(json.dumps(rep, indent=1))


if __name__ == '__main__':
    main()
