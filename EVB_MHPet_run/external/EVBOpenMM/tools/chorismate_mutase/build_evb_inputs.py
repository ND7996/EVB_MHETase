"""Emit the diabatic-state input files for the chorismate->prephenate EVB.

From the Phase-0/Phase-1 QM work, in a CONSISTENT atom order (atom i is the same
physical atom in both states; established via the IRC which preserves ordering):
  * state 1 = chorismate  (O7-C5 ether bonded, C1-C9 absent)
  * state 2 = prephenate  (C1-C9 C-C bonded, O7-C5 absent)
Per-state RESP charges (Multiwfn two-stage, HF/6-31G*) are embedded as SDF
partial charges so OpenFF can use them instead of recomputing AM1-BCC.

Reactive atoms (0-based): C1=3, C5=5, O7=6, C9=8.
Outputs (evb_inputs/): chorismate.sdf, prephenate.sdf, reactant.pdb, product.pdb,
atom_mapping.json (identity). These feed EVBSystem(reactant, product, ...).
"""
from __future__ import annotations
import json
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds

HERE = Path(__file__).resolve().parent
QM = HERE / "qm_reference/runs_phase1"
OUT = HERE / "evb_inputs"
RESIDUE = "SUB"            # single substrate residue, same name in both states
NET_CHARGE = -2


def load_xyz_block(path: Path) -> str:
    L = path.read_text().splitlines()
    n = int(L[0].split()[0])
    return f"{n}\n\n" + "\n".join(L[2 : 2 + n]) + "\n"


def build_mol(xyz_path: Path, charges: np.ndarray):
    m = Chem.MolFromXYZBlock(load_xyz_block(xyz_path))
    rdDetermineBonds.DetermineBonds(m, charge=NET_CHARGE)   # per-state connectivity from 3D
    mw = Chem.RWMol(m)
    for i, a in enumerate(mw.GetAtoms()):
        a.SetDoubleProp("_TriposPartialCharge", float(charges[i]))
    mol = mw.GetMol()
    Chem.AssignStereochemistryFrom3D(mol)
    return mol


def write_sdf(mol, path: Path, charges: np.ndarray):
    # write with the partial charges in an SD property block too (robust handoff)
    mol.SetProp("_Name", path.stem)
    mol.SetProp("RESP_CHARGES", " ".join(f"{c:.6f}" for c in charges))
    w = Chem.SDWriter(str(path))
    w.write(mol)
    w.close()


def write_pdb(mol, path: Path):
    # single residue, consistent atom order; element-based unique atom names
    conf = mol.GetConformer()
    counts: dict[str, int] = {}
    lines = ["REMARK chorismate-mutase EVB diabatic state", "MODEL        1"]
    for i, a in enumerate(mol.GetAtoms()):
        el = a.GetSymbol()
        counts[el] = counts.get(el, 0) + 1
        name = f"{el}{counts[el]}"[:4]
        p = conf.GetAtomPosition(i)
        lines.append(
            f"HETATM{i+1:5d} {name:<4s} {RESIDUE:>3s} A   1    "
            f"{p.x:8.3f}{p.y:8.3f}{p.z:8.3f}  1.00  0.00          {el:>2s}"
        )
    lines += ["ENDMDL", "END"]
    path.write_text("\n".join(lines) + "\n")


def main():
    OUT.mkdir(exist_ok=True)
    chg = np.load(OUT / "resp_charges.npz", allow_pickle=True)
    q1, q2 = chg["state1_chorismate"], chg["state2_prephenate"]

    cho = build_mol(QM / "resp_chorismate/cho.xyz", q1)
    pre = build_mol(QM / "resp_prephenate/pre.xyz", q2)

    write_sdf(cho, OUT / "chorismate.sdf", q1)
    write_sdf(pre, OUT / "prephenate.sdf", q2)
    write_pdb(cho, OUT / "reactant.pdb")
    write_pdb(pre, OUT / "product.pdb")

    # identity atom mapping (consistent order)
    mapping = {str(i): i for i in range(cho.GetNumAtoms())}
    (OUT / "atom_mapping.json").write_text(json.dumps(mapping, indent=0))

    b = lambda m, i, j: m.GetBondBetweenAtoms(i, j) is not None
    print(f"chorismate.sdf: {cho.GetNumAtoms()} atoms, O7-C5={b(cho,6,5)} C1-C9={b(cho,3,8)} q={q1.sum():+.2f}")
    print(f"prephenate.sdf: {pre.GetNumAtoms()} atoms, O7-C5={b(pre,6,5)} C1-C9={b(pre,3,8)} q={q2.sum():+.2f}")
    print(f"wrote: chorismate.sdf prephenate.sdf reactant.pdb product.pdb atom_mapping.json -> {OUT}")


if __name__ == "__main__":
    main()
