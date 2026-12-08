import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams["font.family"]="DejaVu Sans"
RED="#c0392b"; BLUE="#1f6fb2"; INK="#222222"; GREY="#888888"
fig=plt.figure(figsize=(14.4,6.0),dpi=150)
# ---- a
a=fig.add_axes([0.005,0.02,0.19,0.94]); a.set_xlim(0,10); a.set_ylim(0,10.7); a.axis("off")
def box(y,h,txt,fc="white",bold=False,fs=10):
    a.add_patch(FancyBboxPatch((0.3,y),9.4,h,boxstyle="round,pad=0.02,rounding_size=0.35",fc=fc,ec=INK,lw=2))
    a.text(5,y+h/2,txt,ha="center",va="center",fontsize=fs,color=INK,fontweight="bold" if bold else "normal",linespacing=1.35)
def arrow(y0,y1): a.annotate("",xy=(5,y1),xytext=(5,y0),arrowprops=dict(arrowstyle="-|>",lw=2.2,color=INK))
box(6.9,2.9,"Pinto et al. 2021\nB3LYP/MM umbrella sampling\n\nPedro (Platero-Rochart)\net al. 2023\nDFTB3/MM steered MD","#eef2f9")
arrow(6.9,5.45)
box(3.55,1.9,"QM/MM results =\nwild-type reference\nbarriers and energies")
arrow(3.55,2.2)
box(0.1,2.1,"Pinto: EVB calibration\ntargets (α, H12)\nPedro: external check of\nthe overall barrier",bold=True,fs=9.5)
a.text(0.0,10.35,"a",fontsize=19,fontweight="bold",va="center")
# ---- b Pinto
b=fig.add_axes([0.255,0.12,0.25,0.76]); b.set_xlim(0,10); b.set_ylim(-15,24)
for s in ("top","right"): b.spines[s].set_visible(False)
b.set_xticks([]); b.set_yticks([-15,-10,-5,0,5,10,15,20]); b.tick_params(labelsize=12)
b.set_ylabel("ΔG relative to RS (kcal/mol)",fontsize=12.5)
lv=[("RS",0.2,1.8,0),("TS1",2.6,4.0,19.35),("I",4.8,6.2,11.36),("TS2",7.0,8.4,13.22),("PS",9.0,10.4,-10.46)]
b.set_xlim(0,12.2)
for n,x0,x1,y in lv:
    b.hlines(y,x0,x1,color=INK,lw=5)
    off=1.5 if n in("RS","TS1","I","TS2") else -2.6
    b.text((x0+x1)/2,y+off,n,ha="center",fontsize=13,fontweight="bold",va="center")
for (x1,y1,x2,y2) in [(1.8,0,2.6,19.35),(4.0,19.35,4.8,11.36),(6.2,11.36,7.0,13.22),(8.4,13.22,9.0,-10.46)]:
    b.plot([x1,x2],[y1,y2],ls=(0,(3,3)),color=GREY,lw=2)
b.annotate("",xy=(1.62,19.1),xytext=(1.62,0.25),arrowprops=dict(arrowstyle="<|-|>",color=RED,lw=2,shrinkA=0,shrinkB=0))
b.text(1.46,10.6,"ΔG‡₁ = 19.35 ± 0.15",color=RED,fontsize=10.5,ha="right",rotation=90,va="center")
b.annotate("",xy=(5.5,10.9),xytext=(5.5,0.25),arrowprops=dict(arrowstyle="<|-|>",color=BLUE,lw=2,shrinkA=0,shrinkB=0))
b.text(5.7,5.2,"ΔG₁ ≈\n+11.36",color=BLUE,fontsize=10.5,ha="left",va="center")
b.text(7.7,18.3,"ΔG‡₂ = 1.86 ± 0.08",color=RED,fontsize=10.5,ha="center")
b.plot([7.7,7.7],[17.4,15.9],ls=(0,(1,2)),color=RED,lw=1.4)
b.annotate("",xy=(9.7,-10.2),xytext=(9.7,-0.3),arrowprops=dict(arrowstyle="<|-|>",color=GREY,lw=2,shrinkA=0,shrinkB=0))
b.text(10.0,-5.2,"−10.46\n± 0.04",color=GREY,fontsize=10.5,ha="left",va="center")
b.set_title("Pinto 2021 (B3LYP/MM)",fontsize=12.5,pad=14)
fig.text(0.235,0.935,"b",fontsize=19,fontweight="bold",va="center")
# ---- c Pedro
c=fig.add_axes([0.545,0.12,0.115,0.76],sharey=b)
for s in ("top","right","left"): c.spines[s].set_visible(False)
c.set_xlim(0,10); c.set_xticks([]); c.tick_params(left=False,labelleft=False)
c.hlines(0,0.3,3.0,color=INK,lw=5); c.text(1.0,1.5,"RS",ha="center",fontsize=13,fontweight="bold",va="center")
c.hlines(18.22,5.5,8.0,color=INK,lw=5); c.text(6.75,19.7,"TS",ha="center",fontsize=13,fontweight="bold",va="center")
c.plot([3.0,5.5],[0,18.22],ls=(0,(3,3)),color=GREY,lw=2)
c.annotate("",xy=(2.6,17.9),xytext=(2.6,0.25),arrowprops=dict(arrowstyle="<|-|>",color=RED,lw=2,shrinkA=0,shrinkB=0))
c.text(2.4,9.0,"ΔG‡ = 18.22",color=RED,fontsize=10.5,ha="right",rotation=90,va="center")
c.text(5.0,-12.0,"products and ΔG(reaction)\nnot reported",fontsize=10,color=GREY,ha="center",va="center")
c.set_title("Pedro 2023 (DFTB3/MM)",fontsize=12.5,pad=14)
fig.text(0.512,0.935,"c",fontsize=19,fontweight="bold",va="center")
# ---- d table
d=fig.add_axes([0.70,0.02,0.295,0.94]); d.set_xlim(0,10); d.set_ylim(0,10); d.axis("off")
fig.text(0.695,0.935,"d",fontsize=19,fontweight="bold",va="center")
rows=[("Quantity","Pinto","Pedro"),("Method","B3LYP/MM US","DFTB3/MM sMD"),("Overall barrier","19.35 ± 0.15","18.22"),("Step 1 barrier","19.35 ± 0.15","n.r."),("Step 2 barrier","1.86 ± 0.08","n.r."),("Step 1 reaction","+11.36*","n.r."),("Step 2 reaction","−21.82†","n.r."),("Overall reaction","−10.46 ± 0.04","n.r.")]
y=8.9
for i,(k,v,w) in enumerate(rows):
    f="bold" if i==0 else "normal"
    d.text(0.0,y,k,fontsize=10.5,fontweight=f,va="center"); d.text(6.6,y,v,fontsize=10.5,fontweight=f,va="center",ha="right"); d.text(10,y,w,fontsize=10.5,fontweight=f,va="center",ha="right")
    d.hlines(y-0.5,0,10,color="#dddddd",lw=1.5); y-=0.9
d.text(0,1.55,"* read from figure (±0.4); † derived from overall\nAlternative SI reading: +11.58 / −22.04\nn.r. = not reported. Pinto barrier = TS1 above RS.\nDifferent methods: references, not additive.\nAll kcal/mol; wild type only; provisional.",fontsize=8.4,color=GREY,va="top",linespacing=1.4)
fig.savefig("pinto_vs_pedro_wildtype.png")
