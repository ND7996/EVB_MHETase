import sys, numpy as np, csv, time
def metrics(path):
    models=[]; cur=None; names=None
    with open(path) as f:
        for l in f:
            if l.startswith('MODEL'): cur=[]
            elif l.startswith('ENDMDL'):
                models.append(cur); cur=None
            elif cur is not None and l.startswith(('ATOM','HETATM')):
                cur.append(l)
    return models
def parse_model(lines):
    nm=np.array([l[12:16].strip() for l in lines]); rn=np.array([l[17:21].strip() for l in lines])
    ri=np.array([int(l[22:26]) for l in lines])
    xyz=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in lines])
    return nm,rn,ri,xyz
def analyse(path):
    t=time.time(); models=metrics(path); out=[]
    nm,rn,ri,x0=parse_model(models[0])
    smt=(rn=='SMT'); lab=bool(((nm=='C1')&smt).any())   # lab naming (C1,O1,O2) as in all_wildtype; otherwise the STP.lib-like naming (C6,O3,O4) used in the mutant files
    cn,on=('C1','O1') if lab else ('C6','O3')
    iC=np.where(smt&(nm==cn))[0][0]; iO1=np.where(smt&(nm==on))[0][0]
    # protein His486 / Asp450 (first non-WAT residue with that number)
    pm=(rn!='WAT')&(rn!='Na+')
    iNE2=np.where(pm&(ri==486)&(nm=='NE2'))[0][0]; iND1=np.where(pm&(ri==486)&(nm=='ND1'))[0][0]; iHD1=np.where(pm&(ri==486)&(nm=='HD1'))[0]; iHD1=iHD1[0] if len(iHD1) else None
    iOD=np.where(pm&(ri==450)&np.isin(nm,['OD1','OD2']))[0]
    w=np.where(rn=='WAT')[0]; wO=w[nm[w]=='O']; wH=w[np.isin(nm[w],['H1','H2'])]
    assert len(wO)*2==len(wH)
    res=[]
    for k,lines in enumerate(models):
        _,_,_,x=parse_model(lines)
        C=x[iC]; dO=np.linalg.norm(x[wO]-C,axis=1); j=np.argmin(dO); o=wO[j]
        hs=[o+1,o+2]; dH=[np.linalg.norm(x[h]-x[iNE2]) for h in hs]
        dHN=min(dH)
        dCO=dO[j]
        dHD=np.linalg.norm(x[iHD1]-x[iOD],axis=1).min() if iHD1 is not None else np.nan
        dNE2C=np.linalg.norm(x[iNE2]-C)
        # also best-bound water: any water O within 4 A
        n4=int((dO<4.0).sum())
        res.append((k+1,round(dCO,2),round(dHN,2),round(dHD,2),round(dNE2C,2),round(np.linalg.norm(x[iC]-x[iO1]),2),n4))
    return res,time.time()-t
if __name__=='__main__':
    p=sys.argv[1]; r,tt=analyse(p)
    with open(sys.argv[2],'w',newline='') as f:
        w=csv.writer(f); w.writerow(['model','C1_Ow','Hw_NE2','HD1_OD','C1_NE2','C1_O1','n_wat_4A']); w.writerows(r)
    print(p,len(r),'models',round(tt),'s')
