import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, Circle
plt.rcParams["font.family"]="DejaVu Sans"
INK="#222222"; BLUE="#1f6fb2"; LB="#6fa3d1"; RED="#c0392b"; GREY="#7a7a7a"; PALE="#eef2f9"
W,H=90,92
fig=plt.figure(figsize=(9,9.5),dpi=250)
ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(-3,H); ax.axis("off")
def rbox(x,y,w,h,fc="white",ec=INK,lw=1.8):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0,rounding_size=1.4",fc=fc,ec=ec,lw=lw))
def arrow(x0,y0,x1,y1):
    ax.annotate("",xy=(x1,y1),xytext=(x0,y0),arrowprops=dict(arrowstyle="-|>",lw=2,color=INK,shrinkA=0,shrinkB=0))
def head(n,t,y):
    ax.add_patch(Circle((3.2,y),2.1,fc=INK,ec=INK)); ax.text(3.2,y-0.05,n,color="white",ha="center",va="center",fontsize=13,fontweight="bold")
    ax.text(7,y,t,va="center",fontsize=13.5,fontweight="bold")
# ---- A
head("A","What we do",89)
boxes=[("1  Structures","wild type +\n15 mutants,\none MD frame each",PALE),
       ("2  Two steps","Step 1: water attack\nStep 2: TPA release\n(51 λ windows each)","white"),
       ("3  Same settings","α and H12 fitted\non the wild type,\nnever changed","white"),
       ("4  Compare","barrier ΔG‡ of each\nmutant against\nthe wild type","white")]
bw=19.6; gp=3.2; x=1.5; y0=68; h=15.5
for i,(t,s,fc) in enumerate(boxes):
    rbox(x,y0,bw,h,fc=fc)
    ax.text(x+bw/2,y0+h-2.6,t,ha="center",va="center",fontsize=11,fontweight="bold")
    ax.text(x+bw/2,y0+h/2-2.2,s,ha="center",va="center",fontsize=9.6,linespacing=1.45)
    if i<3: arrow(x+bw+0.3,y0+h/2,x+bw+gp-0.3,y0+h/2)
    x+=bw+gp
# ---- B
head("B","How many runs",63)
ax.text(7,60.3,"one square = one run (one step of one structure, about one GPU day)",fontsize=9.3,color=GREY,va="center")
cw=1.4; pitch=1.7; rh=2.6
def grid(x0,rows,ytop,title,tcol,sub):
    gx=x0+16*pitch-0.3
    ax.text((x0+gx)/2,ytop+4.0,title,ha="center",fontsize=11.5,fontweight="bold",color=tcol)
    ax.text(x0+cw/2,ytop+1.4,"WT",ha="center",fontsize=8.8,fontweight="bold",va="bottom")
    ax.plot([x0+pitch+0.2,gx],[ytop+1.2,ytop+1.2],color=GREY,lw=1)
    ax.text((x0+pitch+gx)/2,ytop+1.5,"15 mutants",ha="center",fontsize=8.8,va="bottom",color=GREY)
    y=ytop
    for ri,(lab,filled,newgrp) in enumerate(rows):
        if newgrp: y-=1.3
        y-=rh
        ax.text(x0-0.8,y+(rh-0.6)/2,lab,ha="right",va="center",fontsize=8.6,color=INK if filled else GREY)
        for c in range(16):
            xx=x0+c*pitch
            if filled: ax.add_patch(Rectangle((xx,y),cw,rh-0.6,fc=BLUE if c==0 else LB,ec=INK,lw=0.8))
            else: ax.add_patch(Rectangle((xx,y),cw,rh-0.6,fc="white",ec=GREY,lw=0.9,ls=(0,(2,1.5))))
    return y
yb=grid(10,[("Step 1",True,False),("Step 2",True,False)],52,"NOW:  1 replica",BLUE,"")
ax.text(10+(16*pitch-0.3)/2,yb-1.8,"16 structures × 2 steps = 32 runs",ha="center",va="top",fontsize=10)
rowsL=[("Step 1 · rep 1",True,False),("rep 2",False,False),("rep 3",False,False),("Step 2 · rep 1",True,True),("rep 2",False,False),("rep 3",False,False)]
yb=grid(57,rowsL,52,"LATER:  3 replicas",GREY,"")
ax.text(57+(16*pitch-0.3)/2,yb-1.8,"16 × 2 × 3 = 96 runs (dashed = still to run)",ha="center",va="top",fontsize=10)
# ---- C
head("C","What the bar plot will show",27)
def bars(x0,title,err,note,ncol):
    y=11; ytop=21.5
    ax.plot([x0,x0],[y,ytop],color=INK,lw=1.6); ax.plot([x0,x0+30],[y,y],color=INK,lw=1.6)
    ax.text(x0-0.8,ytop-0.2,"ΔG‡",ha="right",va="center",fontsize=9.3)
    for k,hh in enumerate([8.5,5.8,7.2]):
        xb=x0+3+k*9
        ax.add_patch(Rectangle((xb,y),6,hh,fc=BLUE if k==0 else LB,ec=INK,lw=1))
        if err:
            t=y+hh; e=[1.2,1.5,0.9][k]
            ax.plot([xb+3,xb+3],[t-e,t+e],color=RED,lw=2); ax.plot([xb+1.6,xb+4.4],[t+e,t+e],color=RED,lw=2); ax.plot([xb+1.6,xb+4.4],[t-e,t-e],color=RED,lw=2)
        ax.text(xb+3,y-0.8,["WT","mut 1","mut 2"][k],ha="center",va="top",fontsize=8.8)
    ax.text(x0+15,ytop+2.0,title,ha="center",fontsize=10.5,fontweight="bold",color=ncol)
    ax.text(x0+15,6.6,note,ha="center",va="top",fontsize=9.3,color=ncol,linespacing=1.4)
bars(10,"now (n = 1)",False,"one value per bar: no error bar, so\ndifferences cannot yet be called significant",BLUE)
bars(55,"later (n = 3)",True,"bar = mean of the replicas\nerror bar = SEM = SD / √n",RED)
fig.text(0.017,0.010,"Replicas start from the same MD frame and differ only in random seeds, so SEM reflects sampling, not spread between MD frames.\nSchematic bars, no data plotted.",fontsize=7.8,color=GREY,va="bottom")
fig.savefig("fig5_experimental_design.png")
