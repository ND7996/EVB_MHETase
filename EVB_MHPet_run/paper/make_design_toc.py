# Design figure (status grid) and TOC graphic. Update STATUS as runs finish.
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
plt.rcParams.update({"font.size":8})
V=["WT","E226T","F415A","F415H","F424N","F424Q","F495A","F495I","H488A","R411A","R411Q","S131G","S416A","S416G","S419G","W397A"]
# c = finished, clean window checks; f = finished, window check flagged; n = finished, not yet analysed; r = running; w = waiting
S1=dict(zip(V,"c c c w c c c r w w w w w w r r".split()))
S2=dict(zip(V,"c c f n c c c r w w w w w r r r".split()))
S1["S416G"]="w"; S1["S419G"]="r"; S1["W397A"]="r"; S2["S419G"]="r"; S2["W397A"]="r"; S2["S416G"]="r"
sty={"c":("#1f5fa8","white","\u2713"),"f":("#e08a00","black","!"),"n":("#9ec3e6","black","?"),"r":("#b0b0b0","black","\u25b6"),"w":("white","0.4","\u2013")}
lab={"c":"finished, clean","f":"finished, flagged","n":"finished, not analysed","r":"running","w":"waiting"}
fig=plt.figure(figsize=(7.2,5.0))
# A
axA=fig.add_axes([0,0.76,1,0.24]);axA.axis("off");axA.set_xlim(0,1);axA.set_ylim(0,1)
axA.text(0.005,0.93,"A",fontsize=11,weight="bold",va="top"); axA.text(0.04,0.93,"Two steps of MHETase deacylation",fontsize=9,weight="bold",va="top")
bx=[(0.05,"Acyl-enzyme + water","R"),(0.40,"Tetrahedral intermediate","I (TI2)"),(0.75,"Products","P")]
for x,t,s in bx:
    axA.add_patch(FancyBboxPatch((x,0.18),0.2,0.45,boxstyle="round,pad=0.01",fc="#eef3fa",ec="k")); axA.text(x+0.1,0.50,s,ha="center",weight="bold"); axA.text(x+0.1,0.31,t,ha="center",fontsize=7)
for x0,x1,t in [(0.26,0.39,"step 1: water attack"),(0.61,0.74,"step 2: TI2 collapse")]:
    axA.annotate("",xy=(x1,0.40),xytext=(x0,0.40),arrowprops=dict(arrowstyle="->",lw=1.5)); axA.text((x0+x1)/2,0.50,t,ha="center",fontsize=7)
# B
axB=fig.add_axes([0,0.54,1,0.20]);axB.axis("off");axB.set_xlim(0,1);axB.set_ylim(0,1)
axB.text(0.005,0.97,"B",fontsize=11,weight="bold",va="top"); axB.text(0.04,0.97,"Computational design (25 \u00c5 spherical droplet, SCAAS boundary)",fontsize=9,weight="bold",va="top")
for i,(h,t) in enumerate([("Calibrate","fit \u03b1 and H12 of each step\non the wild-type droplet"),("Apply","keep both parameters fixed\nfor every variant"),("Compare","subtract the matched\nwild-type energies")]):
    x=0.05+i*0.31; axB.add_patch(FancyBboxPatch((x,0.05),0.27,0.60,boxstyle="round,pad=0.01",fc="white",ec="k")); axB.text(x+0.135,0.50,h,ha="center",weight="bold"); axB.text(x+0.135,0.22,t,ha="center",fontsize=7)
    if i<2: axB.annotate("",xy=(x+0.30,0.35),xytext=(x+0.275,0.35),arrowprops=dict(arrowstyle="->",lw=1.5))
# C
axC=fig.add_axes([0.14,0.03,0.84,0.37]);axC.set_xlim(0,16);axC.set_ylim(-0.7,3.3);axC.axis("off")
fig.text(0.005,0.50,"C",fontsize=11,weight="bold",va="top"); fig.text(0.04,0.50,"Status of the 32 planned step calculations (28 December 2026)",fontsize=9,weight="bold",va="top")
for j,v in enumerate(V):
    axC.text(j+0.5,2.1,v,ha="center",rotation=45,fontsize=7,va="bottom")
    for row,(S,name) in enumerate([(S1,"Water attack"),(S2,"TI2 collapse")]):
        y=1-row; fc,tc,g=sty[S[v]]
        axC.add_patch(Rectangle((j+0.05,y+0.05),0.9,0.9,fc=fc,ec="k",lw=0.6)); axC.text(j+0.5,y+0.5,g,ha="center",va="center",color=tc,fontsize=8)
axC.text(-0.2,1.5,"Water attack",ha="right",va="center",fontsize=7); axC.text(-0.2,0.5,"TI2 collapse",ha="right",va="center",fontsize=7)
for k,key in enumerate("cfnrw"):
    fc,tc,g=sty[key]; x=[0.0,3.0,6.2,9.9,12.0][k]
    axC.add_patch(Rectangle((x,-0.45),0.4,0.4,fc=fc,ec="k",lw=0.6)); axC.text(x+0.2,-0.25,g,ha="center",va="center",color=tc,fontsize=7); axC.text(x+0.55,-0.25,lab[key],va="center",fontsize=6)
fig.savefig("figures/fig_design.png",dpi=300)
# TOC
import csv
def load(f):
    r=list(csv.DictReader(open(f)));return np.array([float(a["x_gap_ts0_kcal_mol"]) for a in r]),np.array([float(a["y_kcal_mol"]) for a in r])
D="../plots/droplet_profiles/"
x1,y1=load(D+"wildtype_leg1.csv");x2,y2=load(D+"wildtype_leg2.csv")
n=lambda x,a,b:(x-x.min())/(x.max()-x.min())*(b-a)+a
fig,ax=plt.subplots(figsize=(3.25,1.75))
ax.plot(n(x1,0,1),y1,color="#1f5fa8",lw=2); ax.plot(n(x2,1.15,2.15),y2+y1[-1],color="#c05a00",lw=2)
ax.text(0.5,21.5,"water attack",ha="center",fontsize=7,color="#1f5fa8"); ax.text(1.65,16,"TI2 collapse",ha="center",fontsize=7,color="#c05a00")
ax.set_xticks([]); ax.set_ylabel("\u0394G (kcal/mol)",fontsize=7); ax.tick_params(labelsize=6); ax.spines[["top","right"]].set_visible(False); ax.set_ylim(-14,27)
ax.set_title("MHETase deacylation, spherical-droplet EVB",fontsize=7)
fig.tight_layout(); fig.savefig("figures/TOC.png",dpi=300)
