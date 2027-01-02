import csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
D="../plots/droplet_profiles/"
def load(f):
    r=list(csv.DictReader(open(f)));x=np.array([float(a["x_gap_ts0_kcal_mol"]) for a in r]);y=np.array([float(a["y_kcal_mol"]) for a in r]);return x,y
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})
# ---- Fig 3: stitched WT two-step profile
x1,y1=load(D+"wildtype_leg1.csv"); x2,y2=load(D+"wildtype_leg2.csv")
n=lambda x,a,b:(x-x.min())/(x.max()-x.min())*(b-a)+a
X1=n(x1,0,1); X2=n(x2,1.15,2.15); Y2=y2+y1[-1]
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(X1,y1,color="#1f5fa8",lw=2); ax.plot(X2,Y2,color="#c05a00",lw=2)
ax.plot([X1[-1],X2[0]],[y1[-1],Y2[0]],color="0.6",lw=1,ls=":")
b1=y1.max(); I=y1[-1]; b2=Y2.max(); P=Y2[-1]
pts={"RS":(X1[0],y1[0]),"TS1":(X1[np.argmax(y1)],b1),"I":(1.075,I),"TS2":(X2[np.argmax(Y2)],b2),"PS":(X2[-1],P)}
for k,(a,b) in pts.items():
    ax.annotate(f"{k}\n{b:.1f}",(a,b),xytext=(0,8 if k not in("PS",) else -22),textcoords="offset points",ha="center",fontsize=8)
# Pinto reference
ref={"RS":0,"TS1":19.35,"I":11.36,"TS2":11.36+1.86,"PS":-10.46}
for k,v in ref.items(): ax.plot(pts[k][0],v,"o",mfc="none",mec="k",ms=7)
ax.plot([],[],"o",mfc="none",mec="k",label="Pinto et al. reference"); ax.plot([],[],color="#1f5fa8",lw=2,label="droplet EVB, step 1"); ax.plot([],[],color="#c05a00",lw=2,label="droplet EVB, step 2 (from I)")
ax.legend(frameon=False,fontsize=7,loc="lower left"); ax.set_xticks([]); ax.set_xlabel("reaction progress (two separate energy-gap coordinates, joined at I)")
ax.set_ylabel("free energy (kcal/mol)"); ax.set_ylim(-16,26)
fig.tight_layout(); fig.savefig("figures/fig3_wt_two_step.png",dpi=300)
# ---- Fig 5: droplet variants, change of reaction energies vs wild type
names=["E226T","F424N","F424Q","F495A","F495I","H488A","S419G","W397A","R411A","S131G"]
dr=dict(E226T=(0.14,-9.53),F424N=(21.97,-11.33),F424Q=(10.86,-17.07),F495A=(6.94,-21.51),F495I=(26.14,-17.82),H488A=(21.93,-24.64),S419G=(17.53,-14.68),W397A=(20.28,-11.70),R411A=(3.88,-16.58),S131G=(29.88,-24.32))
Wd=(11.44,-21.89)
def ch(k):
    return np.array([{0:dr[n][0]-Wd[0],1:dr[n][1]-Wd[1],2:dr[n][0]+dr[n][1]-Wd[0]-Wd[1]}[k] for n in names])
fig,axs=plt.subplots(1,3,figsize=(7.4,2.9),sharey=True)
xx=np.arange(10)
for k,(ax,t) in enumerate(zip(axs,["Step 1 reaction energy","Step 2 reaction energy","Sum of both steps (R $\\to$ P)"])):
    ax.bar(xx,ch(k),0.6,color="#1f5fa8")
    ax.axhline(0,color="k",lw=.6); ax.set_xticks(xx); ax.set_xticklabels(names,rotation=40,ha="right"); ax.set_title(t,fontsize=8.5)
    for xi,v in zip(xx,ch(k)): ax.text(xi,v+(0.8 if v>=0 else -2.2),f"{v:+.1f}",ha="center",fontsize=5.5)
axs[2].axhline(-4.64,color="0.4",lw=.8,ls="--")
axs[0].set_ylabel("change vs wild type (kcal/mol)"); axs[0].set_ylim(-16,32)
fig.tight_layout(); fig.savefig("figures/fig5_consistency.png",dpi=300)
