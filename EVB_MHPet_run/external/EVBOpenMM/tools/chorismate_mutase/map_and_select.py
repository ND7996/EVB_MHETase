"""Map the 6 Claisen atoms and select chorismate's reactive (folded) conformer.
[3,3] TS 6-ring: O7-C5(ring)-C6(ring)=C1(ring)...C9(=CH2)-C8(enol)-O7.
Break O7-C5, form C1-C9."""
from rdkit import Chem
from rdkit.Chem import AllChem
import numpy as np

# (3R,4R)-chorismate (natural). The ether C3 must be [C@@H]; an earlier [C@H] here gave the
# (3S,4R) C3-epimer, which the achiral aqueous calc tolerated but the chiral BsCM pocket did not.
CHORISMATE = "OC(=O)C1=C[C@@H](OC(=C)C(=O)O)[C@H](O)C=C1"
m = Chem.AddHs(Chem.MolFromSmiles(CHORISMATE))
p = AllChem.ETKDGv3(); p.randomSeed = 0xC0FFEE; p.numThreads = 0
cids = list(AllChem.EmbedMultipleConfs(m, numConfs=300, params=p))
res = AllChem.MMFFOptimizeMoleculeConfs(m, numThreads=0)
energies = [e for _, e in res]

ri = m.GetRingInfo().AtomRings()[0]                      # the 6-membered carbocycle
def is_ring(i): return i in ri
# O7: ether O (degree2, two C neighbors, one of which is sp2 enol C)
O7=C8=C5=None
for a in m.GetAtoms():
    if a.GetSymbol()=="O" and a.GetDegree()==2:
        cs=[n for n in a.GetNeighbors() if n.GetSymbol()=="C"]
        if len(cs)==2:
            enol=[c for c in cs if any(b.GetBondTypeAsDouble()==2 and b.GetOtherAtom(c).GetSymbol()=="C" for b in c.GetBonds())]
            ringc=[c for c in cs if is_ring(c.GetIdx())]
            if enol and ringc:
                O7=a.GetIdx(); C8=enol[0].GetIdx(); C5=ringc[0].GetIdx()
# C9 = the =CH2 terminal double-bonded to C8
C9=[b.GetOtherAtom(m.GetAtomWithIdx(C8)).GetIdx() for b in m.GetAtomWithIdx(C8).GetBonds()
    if b.GetBondTypeAsDouble()==2 and b.GetOtherAtom(m.GetAtomWithIdx(C8)).GetSymbol()=="C"][0]
# ring carboxylate carbon -> its ring neighbor is C1 (forms new bond to C9)
carbox_ring=[a for a in m.GetAtoms() if a.GetSymbol()=="C" and is_ring(a.GetIdx())
             and any(n.GetSymbol()=="C" and not is_ring(n.GetIdx())
                     and sum(1 for b in n.GetBonds() if b.GetOtherAtom(n).GetSymbol()=="O")>=2
                     for n in a.GetNeighbors())]
C1=carbox_ring[0].GetIdx()
# C6 = ring atom adjacent to both C5 and C1
C6=[i for i in ri if i!=C5 and i!=C1 and
    m.GetBondBetweenAtoms(i,C5) and m.GetBondBetweenAtoms(i,C1)]
print(f"atom map: O7={O7} C5={C5} C6={C6} C1={C1} C9={C9} C8={C8}")
print(f"ring atoms: {ri}")

conf_d = []
for cid in cids:
    c = m.GetConformer(cid)
    d19 = np.linalg.norm(np.array(c.GetAtomPosition(C1))-np.array(c.GetAtomPosition(C9)))
    d_break = np.linalg.norm(np.array(c.GetAtomPosition(O7))-np.array(c.GetAtomPosition(C5)))
    conf_d.append((cid, energies[cid], d19, d_break))
conf_d.sort(key=lambda x:x[1])
emin=conf_d[0][1]
print("\nlowest-E conformers (relE kcal, C1..C9 forming dist):")
for cid,e,d19,db in conf_d[:8]:
    print(f"  conf {cid:3d}  relE={e-emin:5.1f}  C1..C9={d19:5.2f}  O7-C5={db:4.2f}")
# reactive = folded: smallest C1..C9 within 5 kcal of min
react=[x for x in conf_d if x[1]-emin<5.0]
react.sort(key=lambda x:x[2])
rcid=react[0][0]
print(f"\nreactive conformer pick: conf {rcid}  relE={react[0][1]-emin:.1f}  C1..C9={react[0][2]:.2f}")
Chem.MolToXYZFile(m, "qm_reference/structures/chorismate_reactive.xyz", confId=rcid)
print("wrote chorismate_reactive.xyz")
