import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
plt.rcParams["font.family"]="DejaVu Sans"
INK="#222222"; BLUE="#1f6fb2"; RED="#c0392b"; GREY="#888888"; LIGHT="#eef2f9"
fig=plt.figure(figsize=(14.4,7.8),dpi=150)
ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,144); ax.set_ylim(0,78); ax.axis("off")
def rbox(x,y,w,h,fc="white",ec=INK,lw=2,ls="-"):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.0,rounding_size=1.6",fc=fc,ec=ec,lw=lw,ls=ls))
def arrow(x0,y0,x1,y1,c=INK,lw=2.2):
    ax.annotate("",xy=(x1,y1),xytext=(x0,y0),arrowprops=dict(arrowstyle="-|>",lw=lw,color=c,shrinkA=0,shrinkB=0))
# ---------- a: pipeline
ax.text(1.5,75.2,"a",fontsize=19,fontweight="bold",va="center")
ax.text(6,75.2,"What is run for every structure",fontsize=13.5,fontweight="bold",va="center")
boxes=[("Structures","WT + 15 mutants\nPedro MD models,\none frame each",LIGHT),
       ("Build","lab reactive geometry,\nshared TIP3P + Na⁺ box,\nrelax R, I, P","white"),
       ("EVB, both steps","Step 1: RS → I (restrained)\nStep 2: I → P\n51 λ windows, 1.02 ns each","white"),
       ("Fixed α, H12","fitted once on the WT,\nthen kept for all mutants","white"),
       ("Result per structure","ΔG‡ and ΔG₀ for each step,\nΔΔG‡ relative to WT","white")]
bw=24.0; gap=4.6; x=1.5; y0=57; h=14
for i,(t,s,fc) in enumerate(boxes):
    rbox(x,y0,bw,h,fc=fc)
    ax.text(x+bw/2,y0+h-2.6,t,ha="center",va="center",fontsize=12,fontweight="bold",color=INK)
    ax.text(x+bw/2,y0+h/2-1.6,s,ha="center",va="center",fontsize=9.8,color=INK,linespacing=1.4)
    if i<len(boxes)-1: arrow(x+bw+0.4,y0+h/2,x+bw+gap-0.4,y0+h/2)
    x+=bw+gap
# ---------- b: run matrix
ax.text(1.5,50.2,"b",fontsize=19,fontweight="bold",va="center")
ax.text(6,50.2,"Runs: one replica now, more later",fontsize=13.5,fontweight="bold",va="center")
colx0=26; cw=7.6; cg=1.2; sg=7   # replica column width, gap, gap between steps
rows=["WT","mutant 1","mutant 2","⋮","mutant 15"]
rh=5.4; ytop=40.5
def colpos(step,r): return colx0+step*(3*(cw+cg)+sg)+r*(cw+cg)
for st,name in enumerate(["Step 1  (RS → I)","Step 2  (I → P)"]):
    ax.text(colpos(st,0)+1.5*(cw+cg)-cg/2,ytop+5.6,name,ha="center",fontsize=11.5,fontweight="bold",color=BLUE)
    for r,lab in enumerate(["rep 1","rep 2","rep 3 …"]):
        ax.text(colpos(st,r)+cw/2,ytop+2.3,lab,ha="center",fontsize=9.3,color=INK if r==0 else GREY)
for i,nm in enumerate(rows):
    y=ytop-(i+1)*rh+0.8
    ax.text(colx0-2,y+rh/2-0.8,nm,ha="right",va="center",fontsize=10.5,color=INK if nm=="WT" else GREY,fontweight="bold" if nm=="WT" else "normal")
    if nm=="⋮": continue
    for st in (0,1):
        for r in range(3):
            if r==0: ax.add_patch(Rectangle((colpos(st,r),y),cw,rh-1.6,fc=BLUE,ec=INK,lw=1.2))
            else: ax.add_patch(Rectangle((colpos(st,r),y),cw,rh-1.6,fc="white",ec=GREY,lw=1.3,ls=(0,(3,2))))
# legend and counts
lx=colx0; ly=8.6
ax.add_patch(Rectangle((lx,ly),4,2.6,fc=BLUE,ec=INK,lw=1.2)); ax.text(lx+5.4,ly+1.3,"now: replica 1 of each step",va="center",fontsize=9.8)
ax.add_patch(Rectangle((lx+42,ly),4,2.6,fc="white",ec=GREY,lw=1.3,ls=(0,(3,2)))); ax.text(lx+47.4,ly+1.3,"later: replicas with new seeds",va="center",fontsize=9.8,color=GREY)
ax.text(lx-1,4.3,"now: 16 structures × 2 steps × 1 replica = 32 runs      n = 3: 96 runs\neach run ≈ 1 ns of production, about one GPU day",fontsize=9.8,va="center",color=INK,linespacing=1.5)
# ---------- c: what the barplot shows
cx0=97.5
ax.text(cx0-5.5,50.2,"c",fontsize=19,fontweight="bold",va="center")
ax.text(cx0,50.2,"Barplot of ΔG‡",fontsize=13.5,fontweight="bold",va="center")
def bars(x0,title,err):
    ax.plot([x0,x0],[11,43],color=INK,lw=1.6); ax.plot([x0,x0+21],[11,11],color=INK,lw=1.6)
    for k,hh in enumerate([27,19,23]):
        xb=x0+1.8+k*6.4
        ax.add_patch(Rectangle((xb,11),4.6,hh*0.82,fc=BLUE if k==0 else "#6fa3d1",ec=INK,lw=1.2))
        if err:
            t=11+hh*0.82; e=[2.6,3.3,2.1][k]
            ax.plot([xb+2.3,xb+2.3],[t-e,t+e],color=RED,lw=1.8); ax.plot([xb+1.2,xb+3.4],[t+e,t+e],color=RED,lw=1.8); ax.plot([xb+1.2,xb+3.4],[t-e,t-e],color=RED,lw=1.8)
        ax.text(xb+2.3,8.9,["WT","mut 1","mut 2"][k],ha="center",fontsize=8.2,color=INK)
    ax.text(x0+10.5,45.2,title,ha="center",fontsize=10.5,fontweight="bold",color=INK)
bars(cx0,"now, n = 1",False); ax.text(cx0+10.5,4.2,"one value per bar,\nno error bar possible",ha="center",fontsize=8.8,color=GREY,linespacing=1.4)
bars(cx0+23,"later, n ≥ 3",True); ax.text(cx0+33.5,4.2,"mean ± SEM\nSEM = SD / √n",ha="center",fontsize=8.8,color=RED,linespacing=1.4)
ax.text(cx0,0.9,"Schematic bars; no data plotted.",fontsize=8.5,color=GREY,va="center")
ax.text(1.5,0.9,"Replicas share the starting frame and differ only in seeds (equilibration 10 + r, sampling 100 + r): SEM reflects sampling, not spread between MD frames.",fontsize=8.3,color=GREY,va="center")
fig.savefig("experimental_design.png")
