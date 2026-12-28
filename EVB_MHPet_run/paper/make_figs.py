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
# ---- Fig S: periodic vs droplet shifts (preliminary)
names=["E226T","F415A","F424N","F424Q"]
per1=[14.67,13.31,16.21,10.30]; per2=[-24.64,-22.04,-23.22,-20.20]; w1p,w2p=12.04,-21.12
dr1=[0.14,-1.59,21.97,10.86]; dr2=[-9.53,-17.78,-11.33,-17.07]; w1d,w2d=11.44,-21.89
fig,axs=plt.subplots(1,2,figsize=(6.4,2.8),sharey=True)
xx=np.arange(4);w=.38
for ax,(p,d,wp,wd,t) in zip(axs,[(per1,dr1,w1p,w1d,"Step 1 reaction energy"),(per2,dr2,w2p,w2d,"Step 2 reaction energy")]):
    ax.bar(xx-w/2,np.array(p)-wp,w,color="#7a7a7a",label="periodic box"); ax.bar(xx+w/2,np.array(d)-wd,w,color="#1f5fa8",label="spherical droplet")
    ax.axhline(0,color="k",lw=.6); ax.set_xticks(xx); ax.set_xticklabels(names,rotation=30); ax.set_title(t,fontsize=9)
axs[0].set_ylabel("change vs wild type (kcal/mol)"); axs[0].legend(frameon=False,fontsize=7)
fig.tight_layout(); fig.savefig("figures/figS_prelim_periodic_vs_droplet.png",dpi=300)
# ---- Fig 5: consistency test (change of reaction energies vs wild type)
names=["E226T","F424N","F424Q","F495A"]
per=dict(E226T=(14.67,-24.64),F424N=(16.21,-23.22),F424Q=(10.30,-20.20))
dr=dict(E226T=(0.14,-9.53),F424N=(21.97,-11.33),F424Q=(10.86,-17.07),F495A=(6.94,-21.51))
Wp=(12.04,-21.12);Wd=(11.44,-21.89)
def ch(d,W,k):
    out=[]
    for n in names:
        if n not in d: out.append(np.nan);continue
        a,b=d[n]
        out.append({0:a-W[0],1:b-W[1],2:a+b-W[0]-W[1]}[k])
    return np.array(out)
fig,axs=plt.subplots(1,3,figsize=(7.2,2.8),sharey=True)
xx=np.arange(4);w=.38
for k,(ax,t) in enumerate(zip(axs,["Step 1 reaction energy","Step 2 reaction energy","Sum of both steps (R $\\to$ P)"])):
    ax.bar(xx-w/2,ch(per,Wp,k),w,color="#7a7a7a",label="periodic box")
    ax.bar(xx+w/2,ch(dr,Wd,k),w,color="#1f5fa8",label="spherical droplet")
    ax.axhline(0,color="k",lw=.6); ax.set_xticks(xx); ax.set_xticklabels(names,rotation=40,ha="right"); ax.set_title(t,fontsize=8.5)
axs[0].set_ylabel("change vs wild type (kcal/mol)"); axs[0].legend(frameon=False,fontsize=7,loc="upper left")
fig.tight_layout(); fig.savefig("figures/fig5_consistency.png",dpi=300)
