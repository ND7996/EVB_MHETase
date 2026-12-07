"""Pick one MODEL per Pedro PDB with one fixed rule and write it as a single-frame PDB.
Rule: keep models with C1-Ow < 3.6 A, Hw-NE2 < 2.5 A, HD1-OD < 2.5 A (nearest water to the acyl C);
take the one closest (z-scored) to the median of those three distances over the kept models.
If none qualifies, take the model with the smallest Hw-NE2 + C1-Ow and mark it FALLBACK.
Usage: python select_snapshot.py all_X.pdb outdir
"""
import sys, os, numpy as np
from metrics import analyse
p, outdir = sys.argv[1], sys.argv[2]
v = os.path.basename(p)[4:-4]
rows, _ = analyse(p)
a = np.array(rows, float)           # model, C1_Ow, Hw_NE2, HD1_OD, ...
ok = (a[:,1]<3.6)&(a[:,2]<2.5)&(a[:,3]<2.5)
flag = 'rule'
if ok.sum()==0:
    idx = np.argmin(a[:,1]+a[:,2]); flag='FALLBACK'
else:
    sub = a[ok][:,1:4]; med = np.median(sub,axis=0); sd = sub.std(axis=0)+1e-6
    d = (((sub-med)/sd)**2).sum(axis=1)
    idx = np.where(ok)[0][np.argmin(d)]
m = int(a[idx,0])
cryst=None; cur=None; keep=[]
with open(p) as f:
    for l in f:
        if l.startswith('CRYST1'): cryst=l
        if l.startswith('MODEL'):
            cur = int(l.split()[1])
        elif l.startswith('ENDMDL'):
            if cur==m: break
            cur=None
        elif cur==m and l.startswith(('ATOM','HETATM','TER')):
            keep.append(l)
os.makedirs(outdir, exist_ok=True)
with open(os.path.join(outdir,f'{v}_model{m}.pdb'),'w') as g:
    g.write(cryst); g.writelines(keep); g.write('END\n')
print(f'{v},{m},{a[idx,1]},{a[idx,2]},{a[idx,3]},{int(ok.sum())},{flag}')
