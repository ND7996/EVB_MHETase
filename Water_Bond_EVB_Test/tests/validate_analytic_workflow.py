"""Synthetic harmonic regression data, separate from molecular sampling."""
import sys,json,random,math,tempfile
from pathlib import Path
PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(PROJECT/'scripts'))
import water_protocol as w
from evbopenmm.models import FEPSampleRecord,FEPWindowRecord
root=Path(tempfile.mkdtemp(prefix='water-analytic-regression-'))
print(f'Analytic regression output: {root}', flush=True)
out=root/'fep';out.mkdir(parents=True,exist_ok=True)
cfg=json.loads((PROJECT/'configs'/'fit_targets.template.json').read_text())
cfg['status']='reviewed_ready'
cfg.update(target_dg_dagger_kcal_mol=20., target_dg0_kcal_mol=0., target_provenance='analytic_harmonic_regression_only')
cfg['initial_offset_kcal_mol']=0.
cfg['initial_coupling_kcal_mol']=10.
(root/'fit.json').write_text(json.dumps(cfg))
for seed in (101,202):
 rng=random.Random(seed)
 records=[]
 for idx in range(41):
  lam=1.-idx/40
  samples=[]
  for n in range(2000):
   x=rng.gauss(1.-2*lam, math.sqrt(.00198720425864083*300/60))
   vr=.5*60*(x+1)**2*4.184
   vp=.5*60*(x-1)**2*4.184
   samples.append(FEPSampleRecord(md_step=n*10,effective_energy_kj_mol=lam*vr+(1-lam)*vp,reaction_coordinate_kj_mol=vr-vp,state_energies_kj_mol=(vr,vp),coupling_distance_nm=.1))
  records.append(FEPWindowRecord(index=idx,lambda_values=(lam,1-lam),samples=tuple(samples)))
 w._write_records(out/f'replica_{seed}_raw.json',records,seed,{'data_kind':'analytic harmonic regression; not molecular simulation'})
w._write_json(out/'fep_run_summary.json',dict(replica_seeds=[101,202],status='raw_records_collected'))
w.OUT=root
from argparse import Namespace
w.fit(root/'fit.json',Namespace(run=True))
print('Synthetic fit finished',flush=True)
candidate = root/'fit'/'fit_candidate.json'
fit=json.loads(candidate.read_text())
assert abs(fit['best_dg_dagger_kcal_mol']-20.) < 1.
assert abs(fit['best_dg0_kcal_mol']) < 1.
fit['status']='reviewed_candidate'
fit['note']='Explicit approval for analytic regression data only, not a water simulation.'
candidate.write_text(json.dumps(fit,indent=2)+'\n')
w.profile(candidate,Namespace())
from plot_water_profile import plot
plot(root/'profile',root/'profile'/'analytic.svg')
print('Analytic fit/profile/plot passed. These data do not validate the molecular model.')
