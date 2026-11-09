# SPDX-License-Identifier: GPL-2.0-or-later
"""Build a pinned RAPTOR reference and evaluate a single isolated H5O2+ complex.

The initializer derives from Voth-group EVB_effpair.cpp (Yuxing Peng and
contributors), distributed under the upstream GPL v2 license.
The explicitly recorded compatibility patch restores upstream's commented cut-
pair initializer for single-complex gas comparisons only. No physics coefficient
is changed. Upstream's gas-phase warning is retained. Not a bulk/SCI extension.
"""
from pathlib import Path
import json
import hashlib
import re
import shutil
import subprocess
import os
import shlex
import numpy as np

RAPTOR_COMMIT='4e6d4f8081887fff973861fcb846540579de9547'
LAMMPS_COMMIT='7d5fc356fefa1dd31d64b1cc856134b165febb8a'
PATCH_MARKER='Local validation patch: restore the legacy cut-pair initialization'
PATCH='''  else if(strcmp(force->pair_style,"lj/cut/coul/cut")==0)
  {
    // Local validation patch: restore the legacy cut-pair initialization for
    // a SINGLE isolated two-water complex only. Not a bulk/SCI extension.
    PairLJCutCoulCut* ptrPair = (PairLJCutCoulCut*)(force->pair);
    ptrLJ1 = ptrPair->lj3;
    ptrLJ2 = ptrPair->lj4;
    cut_coulsq = ptrPair->cut_coul_global * ptrPair->cut_coul_global;
    cut_ljsq = ptrPair->cut_ljsq[1][1];
    ptrA = ptrPair->lj1;
    ptrB = ptrPair->lj2;
    evb_engine->flag_EFFPAIR_SUPP = 0;
    p_style = 0;
  }
'''
FILES=('evb.cfg','evb.type','evb_single.par','bond_coeff.inp','pair_coeff.inp')


def command(arguments, *, cwd=None, log=None):
    if log is None:
        subprocess.run(arguments,cwd=cwd,check=True)
    else:
        with Path(log).open('a') as handle:
            handle.write('\nCOMMAND '+repr(arguments)+'\n');handle.flush()
            result=subprocess.run(arguments,cwd=cwd,stdout=handle,stderr=subprocess.STDOUT)
        if result.returncode:raise RuntimeError(f'Command failed ({result.returncode}); inspect {log}.')



def verify_source(source):
    parameters=json.loads((Path(__file__).resolve().parents[1]/'inputs/voth_msevb32_cluster_parameters.json').read_text())
    for name,expected in parameters['source_files_sha256'].items():
        path=source/name
        if not path.exists() or hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
            raise RuntimeError(f'Native reference source file differs from the reviewed version: {path}')


def ensure_native(tools_dir, jobs=2):
    tools_dir=tools_dir.resolve();tools_dir.mkdir(parents=True,exist_ok=True)
    raptor=tools_dir/'raptor';lammps=tools_dir/'lammps';binary=lammps/'src/lmp_serial'
    manifest=tools_dir/'build.json'
    if manifest.exists() and binary.exists():
        data=json.loads(manifest.read_text())
        if data.get('raptor_commit')!=RAPTOR_COMMIT or data.get('lammps_commit')!=LAMMPS_COMMIT:
            raise RuntimeError(f'Incompatible existing build in {tools_dir}; choose a new --tools-dir.')
        if hashlib.sha256(binary.read_bytes()).hexdigest()!=data['binary_sha256']:
            raise RuntimeError('Native executable changed since its recorded build; choose a new tools directory.')
        verify_source(raptor)
        return binary,raptor,data
    compiler=os.environ.get('CXX') or 'g++'
    for executable in ('git','make',shlex.split(compiler)[0]):
        if not shutil.which(executable):raise RuntimeError(f'Building the native reference requires {executable}. Install Git, GNU make and a C++ compiler, or pass --binary and --source.')
    log=tools_dir/'build.log'
    for folder,url,branch,commit,paths in [
        (raptor,'https://github.com/uchicago-voth/raptor.git','main',RAPTOR_COMMIT,['EXTRA-RAPTOR','tests/1H3O_256Wat']),
        (lammps,'https://github.com/lammps/lammps.git','stable_23Jun2022',LAMMPS_COMMIT,['src'])]:
        if not folder.exists():command(['git','clone','--depth','1','--filter=blob:none','--sparse','--branch',branch,url,str(folder)],log=log)
        revision=subprocess.check_output(['git','-C',str(folder),'rev-parse','HEAD'],text=True).strip()
        if revision!=commit:
            command(['git','fetch','--depth','1','origin',commit],cwd=folder,log=log)
            command(['git','checkout','--detach',commit],cwd=folder,log=log)
        command(['git','sparse-checkout','set',*paths],cwd=folder,log=log)
    verify_source(raptor)
    package=lammps/'src/EXTRA-RAPTOR'
    if not package.exists():shutil.copytree(raptor/'EXTRA-RAPTOR',package)
    command(['make','yes-molecule','yes-kspace','yes-extra-molecule','yes-extra-pair','yes-extra-raptor'],cwd=lammps/'src',log=log)
    source=lammps/'src/EVB_effpair.cpp';text=source.read_text()
    anchor='  else\n  {\n    char errline[255];\n    sprintf(errline,"[EVB] EffPair has not been checked with this pair style: %s", force->pair_style);'
    if PATCH_MARKER not in text:
        if text.count(anchor)!=1:raise RuntimeError('Native source changed; the reviewed compatibility patch cannot be applied.')
        source.write_text(text.replace(anchor,PATCH+anchor))
    command(['make','-C','STUBS',f'CC={compiler}'],cwd=lammps/'src',log=log)
    print(f'Building native Voth reference with {jobs} compiler jobs; log: {log}',flush=True)
    command(['make',f'-j{jobs}','serial',f'CC={compiler}',f'LINK={compiler}'],cwd=lammps/'src',log=log)
    data={'raptor_commit':RAPTOR_COMMIT,'lammps_commit':LAMMPS_COMMIT,
        'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'compiler':compiler,
        'compatibility_patch':PATCH,'patch_scope':'Single isolated reactive complex only; upstream gas-phase warning retained. No bulk or experimental cluster validation implied.'}
    manifest.write_text(json.dumps(data,indent=2)+'\n')
    return binary,raptor,data


def write_cluster(folder, positions_nm):
    xyz=np.asarray(positions_nm)*10
    if xyz.shape!=(7,3) or not np.isfinite(xyz).all():raise ValueError('Native cluster expects seven finite coordinates.')
    if max(np.linalg.norm(a-b) for a in xyz for b in xyz)>=9:
        raise ValueError('Cluster exceeds the 9-angstrom reference cutoff; this restriction is invalid.')
    text='Isolated two-water EVB3.2 reference\n\n7 atoms\n5 bonds\n4 angles\n\n5 atom types\n2 bond types\n2 angle types\n\n-20 20 xlo xhi\n-20 20 ylo yhi\n-20 20 zlo zhi\n\nMasses\n\n1 15.9994\n2 1.008\n3 15.9994\n4 1.008\n5 35.45\n\nAtoms # full\n\n'
    for i,(mol,typ,q) in enumerate([(1,3,-.32),(1,4,.44),(1,4,.44),(1,4,.44),(2,1,-.82),(2,2,.41),(2,2,.41)]):
        text+=f'{i+1} {mol} {typ} {q} '+' '.join(f'{v:.16g}' for v in xyz[i])+'\n'
    text+='\nBonds\n\n1 2 1 2\n2 2 1 3\n3 2 1 4\n4 1 5 6\n5 1 5 7\n\nAngles\n\n1 2 2 1 3\n2 2 2 1 4\n3 2 3 1 4\n4 1 6 5 7\n'
    (folder/'cluster.data').write_text(text)
    (folder/'evb.top').write_text('1 2 1\n2 2 2\n3 2 3\n4 2 4\n5 1 1\n6 1 2\n7 1 3\n')
    (folder/'single.in').write_text('''units real
atom_style full
boundary f f f
bond_style hybrid harmonic morse
angle_style harmonic
pair_style lj/cut/coul/cut 9.0
pair_modify mix arithmetic
neighbor 2.0 bin
neigh_modify every 1 delay 0 check yes
read_data cluster.data
include bond_coeff.inp
include pair_coeff.inp
fix evb all evb evb.cfg evb.out evb.top
thermo_style custom step pe f_evb
thermo_modify format float %.16g
run 0
print "REFERENCE_ENERGY $(pe:%.16g)"
write_dump all custom force.dump id type x y z fx fy fz modify sort id format float %.16g
''')


def evaluate_native(binary, source, folder, positions_nm):
    folder.mkdir(parents=True,exist_ok=False)
    for name in FILES:shutil.copy2(source/'tests/1H3O_256Wat'/name,folder/name)
    write_cluster(folder,positions_nm)
    command([str(binary.resolve()),'-in','single.in'],cwd=folder,log=folder/'native.log')
    output=(folder/'native.log').read_text()
    found=re.findall(r'^REFERENCE_ENERGY\s+([-+0-9.eE]+)',output,re.M)
    if not found:raise RuntimeError(f'No finite native energy; inspect {folder}/native.log.')
    evb=(folder/'evb.out').read_text()
    if not re.search(r'COMPLEX 1: 2 state\(s\)',evb):
        raise RuntimeError(f'The reference has more/fewer than two states at {folder}; a two-state restriction is invalid here.')
    dump=(folder/'force.dump').read_text().splitlines()
    start=next(i for i,line in enumerate(dump) if line.startswith('ITEM: ATOMS'))+1
    forces=np.array([[float(x) for x in line.split()[-3:]] for line in dump[start:start+7]])
    return float(found[-1]),forces
