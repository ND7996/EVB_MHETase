exec(open('render.py').read())
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image
import re
THREE={'ALA':'Ala','ARG':'Arg','ASN':'Asn','ASP':'Asp','CYS':'Cys','GLN':'Gln','GLU':'Glu','GLY':'Gly','HIE':'His','HID':'His','HIP':'His+','ILE':'Ile','LEU':'Leu','PHE':'Phe','SER':'Ser','THR':'Thr','TRP':'Trp','TYR':'Tyr','VAL':'Val'}
done={'E226T','F415A','F415H','H488A','R411A','S131G'}
import os
only=os.environ.get('ONLY','').split(',') if os.environ.get('ONLY') else None
muts=[l.strip() for l in open('/home/claude/evbclone2/EVB_MHPet_run/cluster/pedro_variants.txt') if l.strip() and l.strip()!='wildtype' and (only is None or l.strip() in only)]
style(); cmd.set('stick_radius',0.17)
cmd.load(S+'wildtype_model42.pdb','wt'); cmd.remove('wt and (resn WAT+Na++Cl-+CA or elem H)')
A=cmd.get_model('wt').atom
c1=np.array([a.coord for a in A if a.resi=='183' and a.name=='C1'][0])
W,H=900,700; tiles=[]
for v in muts:
    pos=int(re.findall(r'\d+',v)[0])-42; wres=v[0]; mres=v[-1]
    cmd.load(S+f'{v}_model{[x for x in __import__("os").listdir(S) if x.startswith(v+"_model")][0].split("model")[1].split(".")[0]}.pdb',v)
    cmd.remove(f'{v} and (resn WAT+Na++Cl-+CA or elem H)')
    cmd.align(f'{v} and name CA',f'wt and name CA',cycles=0)
    # views
    sc=lambda obj,r: np.mean([a.coord for a in cmd.get_model(f'{obj} and resi {r} and not name N+C+O+CA').atom] or [[0,0,0]],0)
    wsc=sc('wt',pos); msc=sc(v,pos)
    if np.allclose(msc,0): msc=np.array([a.coord for a in cmd.get_model(f'{v} and resi {pos} and name CA').atom][0])
    if np.allclose(wsc,0): wsc=np.array([a.coord for a in cmd.get_model(f'wt and resi {pos} and name CA').atom][0])
    vec=wsc-c1; ex=vec/np.linalg.norm(vec)
    ey=np.array([0,0,1.])-ex*ex[2]; 
    if np.linalg.norm(ey)<0.2: ey=np.array([0,1.,0])-ex*ex[1]
    ey/=np.linalg.norm(ey); ez=np.cross(ex,ey)
    origin=(c1+wsc)/2; dist=58
    Rm=np.array([ex,ey,ez]); cmd.set_view(list(Rm.T.flatten())+[0,0,-dist]+list(map(float,origin))+[dist-22,dist+30,20])
    cmd.hide('everything'); cmd.show('cartoon','wt'); cmd.color('cpale','wt'); cmd.set('cartoon_transparency',0.8); cmd.set('cartoon_loop_radius',0.12); cmd.set('cartoon_oval_length',0.8); cmd.set('cartoon_rect_length',0.8)
    cmd.show('sticks',f'wt and resi 183'); cmd.color('cblue','wt and resi 183 and elem C')
    cmd.show('sticks',f'wt and resi {pos}'); cmd.color('0x8fbfe6',f'wt and resi {pos} and elem C')
    cmd.show('sticks',f'{v} and resi {pos}'); cmd.color('corg',f'{v} and resi {pos} and elem C')
    cmd.util.cnc('all'); cmd.set('ambient',0.5); cmd.set('specular',0.2)
    cmd.png(f'g_{v}.png',W,H,dpi=300,ray=1)
    cmd.delete(v)
    wn=cmd.get_model(f'wt and resi {pos} and name CA').atom[0].resn
    tiles.append((v,THREE.get(wn,wn),THREE.get(mres,mres) if False else None,pos))
    print(v,'ok')
import json; json.dump([(t[0],t[1]) for t in tiles],open('gal.json','w'))
