"""Deprotonate both carboxylic acids -> dianion (net -2) QM-ready XYZ."""
from rdkit import Chem
from rdkit.Chem import AllChem
import numpy as np

# (3R,4R)-chorismate: ether C3 is [C@@H]. Earlier [C@H] gave the (3S,4R) C3-epimer.
# NB: confhint=264 was picked for the OLD (wrong) ensemble; re-select it if this is re-run
# (the QM reference is C3-stereo-insensitive and already aqueous-validated, so re-running is optional).
SM = {"chorismate_reactive": ("OC(=O)C1=C[C@@H](OC(=C)C(=O)O)[C@H](O)C=C1", None),
      "prephenate":          ("OC(=O)C1(CC(=O)C(=O)O)C=CC(O)C=C1",        None)}

def carboxyl_acid_H(m):
    """Indices of the two acidic H on -C(=O)O-H carboxylic acids."""
    Hs=[]
    for a in m.GetAtoms():
        if a.GetSymbol()=="O" and a.GetTotalNumHs(includeNeighbors=True)==0:
            # find O-H where this O is single-bonded to a carbonyl C
            for n in a.GetNeighbors():
                if n.GetSymbol()=="H": pass
        if a.GetSymbol()=="H":
            o=a.GetNeighbors()[0]
            if o.GetSymbol()=="O":
                c=[x for x in o.GetNeighbors() if x.GetSymbol()=="C"]
                if c and any(b.GetBondTypeAsDouble()==2 and b.GetOtherAtom(c[0]).GetSymbol()=="O" for b in c[0].GetBonds()):
                    Hs.append(a.GetIdx())
    return Hs

for name,(smi,confhint) in SM.items():
    m=Chem.AddHs(Chem.MolFromSmiles(smi))
    p=AllChem.ETKDGv3(); p.randomSeed=0xC0FFEE; p.numThreads=0
    cids=list(AllChem.EmbedMultipleConfs(m,numConfs=300,params=p))
    res=AllChem.MMFFOptimizeMoleculeConfs(m,numThreads=0); E=[e for _,e in res]
    cid = confhint if confhint is not None else int(np.argmin(E))
    Hs=carboxyl_acid_H(m)
    assert len(Hs)==2, f"{name}: found {len(Hs)} acidic H (expected 2)"
    em=Chem.RWMol(m)
    for h in sorted(Hs,reverse=True):
        o=em.GetAtomWithIdx(h).GetNeighbors()[0]; o.SetFormalCharge(-1)
        em.RemoveAtom(h)
    dм=em.GetMol()
    chg=sum(a.GetFormalCharge() for a in dм.GetAtoms())
    # rebuild conformer (heavy+remaining H positions preserved)
    conf=m.GetConformer(cid); newconf=Chem.Conformer(dм.GetNumAtoms())
    keep=[i for i in range(m.GetNumAtoms()) if i not in Hs]
    for j,i in enumerate(keep): newconf.SetAtomPosition(j, conf.GetAtomPosition(i))
    dм.RemoveAllConformers(); dм.AddConformer(newconf, assignId=True)
    Chem.MolToXYZFile(dм, f"qm_reference/structures/{name}_dianion.xyz")
    print(f"{name}: {Chem.rdMolDescriptors.CalcMolFormula(dм)}  net charge {chg}  "
          f"{dм.GetNumAtoms()} atoms -> {name}_dianion.xyz")
