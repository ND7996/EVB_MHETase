exec(open('scene.py').read())
import numpy as np, json, sys
from PIL import Image
def setview(d,dist,origin,fov=20,up=(0,0,1),near=None,far=None):
    d=np.array(d,float); d/=np.linalg.norm(d); up=np.array(up,float)
    x=np.cross(up,d); x/=np.linalg.norm(x); y=np.cross(d,x)
    R=np.array([x,y,d]); near=near or dist-80; far=far or dist+80
    cmd.set_view(list(R.flatten())+[0,0,-dist]+list(map(float,origin))+[near,far,fov]); return R
def render(name,W,H,origin,R,pts):
    cmd.set('orthoscopic',1)
    cmd.png(name,W,H,dpi=300,ray=1)
    cmd.disable('all')
    o=np.array(origin,float)
    cols={'cal0':(1,0,1),'cal1':(0,1,0),'cal2':(1,0,0),'cal3':(0,0,1)}
    P=[o,o+np.array([10,0,0]),o+np.array([0,10,0]),o+np.array([0,0,10])]
    for i,p in enumerate(P):
        cmd.pseudoatom(f'cal{i}',pos=list(map(float,p))); cmd.set_color(f'cc{i}',cols[f'cal{i}']); cmd.color(f'cc{i}',f'cal{i}')
    cmd.show('spheres','cal*'); cmd.set('sphere_scale',1.0); cmd.bg_color('white'); cmd.set('ambient',1.0); cmd.set('specular',0); cmd.set('light_count',1)
    cmd.png('cal.png',W,H,dpi=72,ray=0)
    im=np.array(Image.open('cal.png').convert('RGB')).astype(int)
    def cen(cond):
        ys,xs=np.nonzero(cond); assert len(xs)>5; return np.array([xs.mean(),ys.mean()])
    c0=cen((im[...,0]>180)&(im[...,1]<90)&(im[...,2]>180))
    cx=cen((im[...,0]<90)&(im[...,1]>180)&(im[...,2]<90))
    cy=cen((im[...,0]>180)&(im[...,1]<90)&(im[...,2]<90))
    cz=cen((im[...,0]<90)&(im[...,1]<90)&(im[...,2]>180))
    M=np.array([(cx-c0)/10,(cy-c0)/10,(cz-c0)/10]).T   # 2x3 : pixel offset per Å along world x,y,z
    cmd.delete('cal*')
    return dict(c0=c0,M=M,o=o)
def proj(p,origin,R,cal):
    return cal['c0']+cal['M']@(np.array(p,float)-cal['o'])
