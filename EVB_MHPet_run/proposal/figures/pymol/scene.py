from pymol import cmd
import numpy as np
S='/home/claude/evbclone2/EVB_MHPet_run/all_structs/snapshots/'
BLUE='0x1f6fb2'; ORG='0xd9822b'; SLATE='0x5b6472'; PALE='0xd5dbe3'; RED='0xc0392b'
cmd.set_color('cblue',[0x1f/255,0x6f/255,0xb2/255]); cmd.set_color('corg',[0xd9/255,0x82/255,0x2b/255])
cmd.set_color('cslate',[0x5b/255,0x64/255,0x72/255]); cmd.set_color('cpale',[0xc3/255,0xcc/255,0xd8/255]); cmd.set_color('cred',[0xc0/255,0x39/255,0x2b/255])
# local residue = paper - 42 ; (label, local resi, variants, status)
POS=[('E226',184,'T',1),('F415',373,'A, H',1),('H488',446,'A',1),('R411',369,'A, Q',1),('S131',89,'G',1),
     ('F424',382,'N, Q',0),('F495',453,'A, I',0),('S416',374,'A, G',0),('S419',377,'G',0),('W397',355,'A',0)]
ACTR=[90,185,186,187,206,207,208,209,212,487]
ACTN={90:'G132',185:'G227',186:'G228',187:'R229',206:'G248',207:'A249',208:'P250',209:'G251',212:'L254',487:'C529'}
def base(name='wt',file='wildtype_model42.pdb'):
    cmd.load(S+file,name)
    cmd.select('keepw',f'bymol ({name} and resn WAT and name O within 3.6 of ({name} and resi 183 and name C1))')
    cmd.remove(f'{name} and (resn WAT+Na++Cl-+CA)'); cmd.remove(f'{name} and elem H')
def style():
    cmd.bg_color('white'); cmd.hide('everything'); 
    for k,v in dict(antialias=2,ray_shadow=0,depth_cue=0,cartoon_fancy_helices=1,cartoon_transparency=0.0,stick_radius=0.2,ray_opaque_background=1,
                    label_font_id=7,label_color='black',label_outline_color='white',label_shadow_mode=0,specular=0.2,ambient=0.5,cartoon_loop_radius=0.25,
                    cartoon_oval_length=1.1, cartoon_rect_length=1.1,sphere_scale=0.22).items(): cmd.set(k,v)
def decorate(sel_obj='wt'):
    o=sel_obj
    cmd.show('cartoon',o); cmd.color('cpale',o)
    cmd.set_color('cteal',[0x3f/255,0x9a/255,0x8c/255])
    for r in ACTR:
        cmd.show('sticks',f'{o} and resi {r}'); cmd.color('cteal',f'{o} and resi {r} and elem C')
    cmd.select('cat',f'{o} and (resi 183+486+450)'); cmd.show('sticks','cat'); cmd.color('cblue','cat and elem C')
    for lab,r,v,st in POS:
        cmd.select('p',f'{o} and resi {r} and not resn WAT')
        cmd.show('sticks','p'); cmd.color('corg' if st else 'cslate','p and elem C')
    cmd.util.cnc('all')
