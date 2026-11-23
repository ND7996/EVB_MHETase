"""Type the chorismate/prephenate dianions with Foyer's open-source OPLS-AA and extract
per-atom (charge, sigma, epsilon, type). Atom order follows the mol2 (== SDF == ffld order),
so indices align directly with the ffld comparison. Writes foyer_charges.npz.
Runs in the dedicated `foyer` env: /home/martin/miniconda3/envs/foyer/bin/python
"""
import sys
import numpy as np
import parmed as pmd
from foyer import Forcefield

HERE = __import__("pathlib").Path(__file__).resolve().parent
ff = Forcefield(name="oplsaa")
out = {}
ok = True
for s in ["chorismate", "prephenate"]:
    st = pmd.load_file(str(HERE / f"{s}.mol2"))
    try:
        typed = ff.apply(st, assert_dihedral_params=False, assert_improper_params=False,
                         assert_angle_params=False, assert_bond_params=False)
    except Exception as exc:
        print(f"[foyer] {s}: TYPING FAILED -> {type(exc).__name__}: {exc}", flush=True)
        ok = False
        continue
    q = np.array([a.charge for a in typed.atoms], float)
    sig = np.array([a.sigma for a in typed.atoms], float)     # Angstrom (parmed)
    eps = np.array([a.epsilon for a in typed.atoms], float)    # kcal/mol (parmed)
    types = np.array([a.atom_type.name if a.atom_type else a.type for a in typed.atoms], object)
    out[f"q_{s}"] = q; out[f"sig_{s}"] = sig; out[f"eps_{s}"] = eps; out[f"type_{s}"] = types
    print(f"[foyer] {s}: n={len(q)} sum(q)={q.sum():+.4f}  types[:6]={list(types[:6])}", flush=True)

if out:
    np.savez(HERE / "foyer_charges.npz", **out)
    print(f"[foyer] wrote foyer_charges.npz ({'both states' if ok else 'partial'})")
sys.exit(0 if ok else 2)
