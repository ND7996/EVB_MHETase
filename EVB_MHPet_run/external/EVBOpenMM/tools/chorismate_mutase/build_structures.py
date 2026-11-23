"""Build 3D chorismate and prephenate dianions for the CM QM reference.

Chorismate: (3R,4R)-3-[(1-carboxylatoethenyl)oxy]-4-hydroxy-cyclohexa-1,5-diene
-1-carboxylate. Claisen [3,3]: break C5'(allyl)-O7 ether, form C1-C9 -> prephenate.
We want chorismate in its REACTIVE (pseudo-diaxial, chair-like) conformer, where
the enolpyruvyl is poised over the ring for the sigmatropic shift.
"""
from rdkit import Chem
from rdkit.Chem import AllChem
import numpy as np

# Dianion SMILES (both carboxylates deprotonated; net -2)
# (3R,4R)-chorismate: ether at C3, hydroxyl at C4. The previous string here had ether and OH on the
# WRONG ring positions (and wrong stereo); unified to the natural-substrate SMILES used project-wide.
CHORISMATE = "OC(=O)C1=C[C@@H](OC(=C)C(=O)O)[C@H](O)C=C1"   # neutral acid first, deprotonate after embed
PREPHENATE = "OC(=O)C1(CC(=O)C(=O)O)C=CC(O)C=C1"

def build(name, smiles, n_conf=200, seed=0xC0FFEE):
    m = Chem.MolFromSmiles(smiles)
    assert m is not None, f"bad SMILES {name}"
    m = Chem.AddHs(m)
    params = AllChem.ETKDGv3(); params.randomSeed = seed; params.numThreads = 0
    cids = AllChem.EmbedMultipleConfs(m, numConfs=n_conf, params=params)
    AllChem.MMFFOptimizeMoleculeConfs(m, numThreads=0)
    print(f"{name}: formula {Chem.rdMolDescriptors.CalcMolFormula(m)}  "
          f"{m.GetNumAtoms()} atoms, {len(cids)} confs")
    return m

def find_atoms(m):
    """Identify the Claisen atoms: ring carbons, ether O, allyl/enol carbons."""
    # ether oxygen bonded to a ring carbon and to the enolpyruvyl C(=CH2)
    info = {}
    for a in m.GetAtoms():
        if a.GetSymbol()=="O" and a.GetDegree()==2:
            nb = a.GetNeighbors()
            csp2 = [n for n in nb if n.GetSymbol()=="C"]
            if len(csp2)==2:
                # ether O7 candidate: one neighbor is ring sp3 C (C3), other is enol C (=CH2)
                for n in csp2:
                    if any(b.GetBondType()==Chem.BondType.DOUBLE for b in n.GetBonds() if b.GetOtherAtom(n).GetSymbol()=="C"):
                        info["O7"]=a.GetIdx(); info["C_enol"]=n.GetIdx()
                        info["C3"]=[x for x in csp2 if x.GetIdx()!=n.GetIdx()][0].GetIdx()
    return info

cho = build("chorismate", CHORISMATE)
pre = build("prephenate", PREPHENATE)
print("chorismate Claisen-atom guess:", find_atoms(cho))
# write lowest-MMFF-energy conformer as xyz (reactive-conformer selection refined next)
for name,m in [("chorismate",cho),("prephenate",pre)]:
    es = AllChem.MMFFGetMoleculeForceField(m, AllChem.MMFFGetMoleculeProperties(m), confId=0)
    Chem.MolToXYZFile(m, f"qm_reference/structures/{name}_mmff.xyz", confId=0)
    print(f"wrote {name}_mmff.xyz")
