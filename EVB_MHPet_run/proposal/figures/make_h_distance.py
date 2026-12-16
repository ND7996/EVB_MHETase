# step 1 ddG‡ against distance of the mutated position to the acyl carbon C1 (distances from the wild-type snapshot, see pymol/)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
pts=[('S131G',4.9,-1.68),('E226T',4.0,-0.19),('R411A',7.5,0.42),('H488A',9.7,2.48),('F415A',10.1,1.13),('F415H',10.1,2.41)]
fig,ax=plt.subplots(figsize=(6.2,3.0),dpi=250); ax.axhline(0,color='#bbbbbb',lw=0.8)
for n,x,y in pts:
    ax.plot(x,y,'o',color='#d9822b',ms=6,mec='white',mew=0.8,zorder=3)
    dx,dy,ha=(6,2,'left')
    if n=='F415A': dx,dy,ha=(-6,-3,'right')
    if n=='H488A': dx,dy,ha=(-6,3,'right')
    ax.annotate(n,(x,y),xytext=(dx,dy),textcoords='offset points',ha=ha,fontsize=8,color='#333333')
ax.set_xlabel('distance of the mutated position to the acyl carbon C1 (Å)',fontsize=8.5); ax.set_ylabel('ΔΔG‡ step 1 (kcal/mol)',fontsize=8.5)
ax.set_xlim(3.5,11); ax.tick_params(labelsize=8)
for s in ('top','right'): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig('h_distance.png')
