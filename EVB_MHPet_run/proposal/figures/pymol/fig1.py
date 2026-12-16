exec(open('render.py').read())
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image
base(); style(); decorate()
A=cmd.get_model('wt').atom
c1=np.array([a.coord for a in A if a.resi=='183' and a.name=='C1'][0])
ca=np.array([a.coord for a in A if a.name=='CA' and a.resn!='WAT']); cen=ca.mean(0)
print('water atoms', [(a.resi,a.name) for a in A if a.resn=='WAT'])
which=sys.argv[1]
def sc(r):
    xs=[a.coord for a in A if a.resi==str(r) and a.resn!='WAT' and a.name not in ('N','C','O','CA') ]
    return np.mean(xs,0)
d=c1-cen; W,H=2200,1500
CAT=[('Ser225-acyl (C1)',183,'cblue'),('His528',486,'cblue'),('Asp492',450,'cblue')]
if which=='over':
    origin=cen+(c1-cen)*0.4; R=setview(d,dist=195,origin=origin,fov=20)
    cmd.set('cartoon_transparency',0.25); cmd.set('stick_radius',0.3)
else:
    origin=c1; R=setview(d,dist=78,origin=c1,fov=20,near=78-12,far=78+40)
    cmd.set('cartoon_transparency',0.6); cmd.set('stick_radius',0.2); cmd.set('cartoon_loop_radius',0.18)
    cmd.show('spheres','wt and resi 183 and name C1'); cmd.set('sphere_scale',0.3,'wt and resi 183 and name C1'); cmd.color('cblue','wt and resi 183 and name C1')
cal=render(f'{which}_raw.png',W,H,origin,R,None)
# ---- overlay
im=Image.open(f'{which}_raw.png').convert('RGB')
import json
fig=plt.figure(figsize=(W/200,H/200),dpi=200); ax=fig.add_axes([0,0,1,1]); ax.imshow(im); ax.axis('off')
items=[]
geom=json.load(open('geom.json'))
for l,r,v,st in POS:
    p=proj(sc(r),origin,R,cal); items.append((p,f'{l}→{v}',('#d9822b' if st else '#5b6472'),geom[l][2]))
for t,r,col in CAT: 
    items.append((proj(sc(r) if r!=183 else c1,origin,R,cal),t,'#1f6fb2',None))

# label columns: left/right by x relative to centre
cx=cal['c0'][0]
L=sorted([i for i in items if i[0][0]<cx],key=lambda i:i[0][1]); Rr=sorted([i for i in items if i[0][0]>=cx],key=lambda i:i[0][1])
def place(lst,xcol,ha):
    n=len(lst); ys=np.linspace(H*0.16,H*0.84,max(n,2)) if n>1 else [H/2]
    for (p,t,col,dist),y in zip(lst,ys):
        ax.plot([xcol+(10 if ha=='left' else -10),p[0]],[y,p[1]],'-',color='#888888',lw=0.8,zorder=2)
        ax.plot([p[0]],[p[1]],'o',ms=3,color=col,zorder=3)
        txt=t+(f'  {dist:.1f} Å' if dist is not None and which=='close' else '')
        ax.text(xcol,y,txt,ha=ha,va='center',fontsize=16,fontweight='bold',color=col if col!='#5b6472' else '#333333',zorder=4,bbox=dict(fc='white',ec='none',pad=1.5,alpha=0.85))
if which=='close':
    for r in ACTR:
        xs=np.mean([a.coord for a in A if a.resi==str(r) and a.name not in ('N','C','O') and a.resn!='WAT'],0)
        p=proj(xs,origin,R,cal); ax.text(p[0]+14,p[1]-14,ACTN[r],fontsize=13,fontweight='bold',color='#2f7d71',ha='left',va='bottom',zorder=5,bbox=dict(fc='white',ec='none',pad=0.8,alpha=0.75))
if which=='close': place(L,W*0.25,'right'); place(Rr,W*0.76,'left')
else:
    from matplotlib.patches import Circle
    pc=proj(c1,origin,R,cal); ax.add_patch(Circle(pc,17*cal['M'][0,0] if False else 330,fill=False,ec='#c0392b',lw=2.2,ls='--'))
    ax.annotate('active site\n(close-up on next figure)',xy=(pc[0]-300,pc[1]-170),xytext=(130,250),color='#c0392b',fontsize=14,fontweight='bold',ha='left',va='center',arrowprops=dict(arrowstyle='-',color='#c0392b',lw=1.5))
    import matplotlib.patches as mp
    hs=[mp.Patch(fc='#1f6fb2',label='Ser225-acyl, His528, Asp492 (catalytic)'),mp.Patch(fc='#3f9a8c',label='other residues within 4 Å of the acyl group'),mp.Patch(fc='#d9822b',label='mutated position, both steps done'),mp.Patch(fc='#5b6472',label='mutated position, not yet finished'),mp.Patch(fc='#c3ccd8',label='protein backbone (wild-type snapshot)')]
    ax.legend(handles=hs,loc='lower right',fontsize=13,frameon=True,framealpha=0.9,edgecolor='#cccccc',bbox_to_anchor=(0.99,0.02))
fig.savefig(f'{which}.png',dpi=200); print('ok',len(items))
