from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

CHO="OC(=O)C1=C[C@H](OC(=C)C(=O)O)[C@H](O)C=C1"
PRE="OC(=O)C1(CC(=O)C(=O)O)C=CC(O)C=C1"
# atom map on the neutral RDKit mol (from map_and_select): O7=6 C5=5 C6=4 C1=3 C9=8 C8=7
amap={"C1":3,"C5":5,"C6":4,"C8":7,"C9":8,"O7":6}

# --- 2D connectivity check ---
def draw2d(smi, fname, label, highlights):
    m=Chem.MolFromSmiles(smi); AllChem.Compute2DCoords(m)
    d=rdMolDraw2D.MolDraw2DCairo(560,460)
    o=d.drawOptions(); o.addAtomIndices=True
    hl=list(highlights.values())
    d.DrawMolecule(m, highlightAtoms=hl,
                   highlightAtomColors={i:(0.6,0.85,1.0) for i in hl},
                   legend=label)
    d.FinishDrawing(); open(fname,"wb").write(d.GetDrawingText())
draw2d(CHO,"qm_reference/structures/chorismate_2d.png",
       "CHORISMATE (reactant)  break O7-C5, form C1-C9", amap)
draw2d(PRE,"qm_reference/structures/prephenate_2d.png","PREPHENATE (product)",{})

# --- 3D fold of the reactive conformer (dianion xyz) ---
def read_xyz(f):
    L=open(f).read().split("\n"); n=int(L[0])
    els=[]; xyz=[]
    for i in range(2,2+n):
        p=L[i].split(); els.append(p[0]); xyz.append([float(p[1]),float(p[2]),float(p[3])])
    return els, np.array(xyz)
els,X=read_xyz("qm_reference/structures/chorismate_reactive_dianion.xyz")
col={"C":"k","O":"r","H":"0.7"}
fig=plt.figure(figsize=(6,6)); ax=fig.add_subplot(111,projection="3d")
# bonds by distance
for i in range(len(els)):
    for j in range(i+1,len(els)):
        d=np.linalg.norm(X[i]-X[j])
        if d<1.75 and not (els[i]=="H" and els[j]=="H"):
            ax.plot(*zip(X[i],X[j]),c="0.5",lw=1)
for e in set(els):
    m=[k for k in range(len(els)) if els[k]==e]
    ax.scatter(X[m,0],X[m,1],X[m,2],c=col.get(e,"b"),s=60 if e!="H" else 18,label=e,depthshade=True)
# reactive contacts (note: dianion indices == neutral heavy-atom indices here; verify labels)
def near(name):  # find atom in dianion nearest to neutral-conformer mapped role by element+role is fragile; use known indices
    return amap[name]
# draw forming/breaking using the same indices (heavy atoms preserved through deprotonation)
for (a,b,c,lbl) in [(3,8,"lime","C1...C9 forming"),(6,5,"orange","O7-C5 breaking")]:
    ax.plot(*zip(X[a],X[b]),c=c,lw=2.5,ls="--",label=f"{lbl}={np.linalg.norm(X[a]-X[b]):.2f}A")
ax.set_title("chorismate reactive conformer (dianion)"); ax.legend(fontsize=7,loc="upper left")
ax.set_box_aspect([1,1,1]); plt.tight_layout()
plt.savefig("qm_reference/structures/chorismate_reactive_3d.png",dpi=130)
print("wrote chorismate_2d.png, prephenate_2d.png, chorismate_reactive_3d.png")
print(f"3D dashed: C1-C9={np.linalg.norm(X[3]-X[8]):.2f}  O7-C5={np.linalg.norm(X[6]-X[5]):.2f}")
