import json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image
import matplotlib.patches as mp
THREE={'ALA':'Ala','ARG':'Arg','ASN':'Asn','ASP':'Asp','CYS':'Cys','GLN':'Gln','GLU':'Glu','GLY':'Gly','HIE':'His','HID':'His','HIP':'His','ILE':'Ile','LEU':'Leu','PHE':'Phe','SER':'Ser','THR':'Thr','TRP':'Trp','TYR':'Tyr','VAL':'Val'}
ONE={'A':'Ala','G':'Gly','H':'His (HIP)','I':'Ile','N':'Asn','Q':'Gln','T':'Thr'}
done={'E226T','F415A','F415H','H488A','R411A','S131G'}
order=['S131G','E226T','R411A','R411Q','F415A','F415H','H488A','F424N','F424Q','F495A','F495I','S416A','S416G','S419G','W397A']
fig,axs=plt.subplots(3,5,figsize=(15,8.6),dpi=200)
for ax,v in zip(axs.flat,order):
    ax.imshow(Image.open(f'g_{v}.png')); ax.set_xticks([]); ax.set_yticks([])
    col='#d9822b' if v in done else '#5b6472'
    for s in ax.spines.values(): s.set_edgecolor(col); s.set_linewidth(2.2)
    wt=dict(S='Ser',E='Glu',R='Arg',F='Phe',H='His',W='Trp')[v[0]]
    ax.set_title(f'{v}   {wt} → {ONE[v[-1]]}',fontsize=11,fontweight='bold',loc='left',color='#222222')
    ax.text(0.98,0.04,'both steps done' if v in done else 'not finished',transform=ax.transAxes,ha='right',va='bottom',fontsize=8.5,color=col,fontweight='bold',bbox=dict(fc='white',ec='none',pad=2,alpha=0.9))
hs=[mp.Patch(fc='#1f6fb2',label='acyl-Ser225 (reference)'),mp.Patch(fc='#8fbfe6',label='wild-type residue'),mp.Patch(fc='#d9822b',label='mutant residue (aligned on CA atoms)')]
fig.legend(handles=hs,loc='lower center',ncol=3,fontsize=11,frameon=False)
fig.tight_layout(rect=(0,0.04,1,1)); fig.savefig('mutant_gallery.png'); print('ok')
