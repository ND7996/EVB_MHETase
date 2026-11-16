"""Audit native-Q6 reproduction prerequisites without substituting fitted results.

Optional --archive inspects the published ZIP (not extracted or committed).
The output distinguishes reported paper values from calculated OpenMM estimates.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import zipfile

ROOT=Path(__file__).resolve().parents[1]


def audit(archive=None, record=None):
    source=json.loads((ROOT/'inputs/source_manifest.json').read_text())
    archived_input=(ROOT/'inputs/protocol_reference/qfep.inp').read_text().splitlines()
    summary=json.loads((ROOT/'demo_results/source_parameter_comparison/summary.json').read_text())
    raw_path=ROOT.parent/'workshop/kemp_evb/data/short_run/replica_101_raw.json'
    raw=json.loads(raw_path.read_text())
    result={
        'schema':'kemp_reproduction_audit_v1',
        'published_source':{'article_doi':source['paper_doi'],'archive_doi':source['data_doi'],
            'table':'Supplementary Table 3','case':'Des27.7-IN','barrier_kcal_mol':13.2,
            'replica_sd_kcal_mol':0.6,'status':'Reported by authors; not recomputed here.'},
        'local_native_Q6':{'energy_files':[str(p.relative_to(ROOT)) for p in (ROOT/'inputs').rglob('*.en')],
            'qfep_executable':shutil.which('qfep') or shutil.which('Qfep6'),
            'qdyn_executable':shutil.which('qdyn') or shutil.which('Qdyn6'),
            'original_energy_trajectories_available':False,'reconstruction_performed':False},
        'related_GNCA_analysis_input':{'dataset_doi':'10.5281/zenodo.12666978',
            'sha256':hashlib.sha256((ROOT/'inputs/protocol_reference/qfep.inp').read_bytes()).hexdigest(),
            'coupling_kcal_mol':100.4,'native_alpha_kcal_mol':-110.,
            'native_windows':int(archived_input[0].split()[0]),'skip_records_per_window':4000,
            'minimum_points_per_window_bin':1000,'provenance':'Related GNCA protocol; not a native Des27 QFEP output.'},
        'saved_OpenMM_comparison':{'raw_sha256':hashlib.sha256(raw_path.read_bytes()).hexdigest(),
            'windows':len(raw['windows']),'samples':sum(len(w['samples']) for w in raw['windows']),
            'samples_per_window':[len(w['samples']) for w in raw['windows']],
            'conditional_barrier_kcal_mol':summary['conditional_barrier_estimate_kcal_mol'],
            'minus_published_Q6_kcal_mol':summary['conditional_barrier_estimate_kcal_mol']-13.2,
            'bins':summary['bins'],'minimum_points_per_window_bin':summary['min_points_per_window_bin'],
            'independent_replica_uncertainty_available':False,'native_QFEP_parity_established':False,
            'calibrated':False,'convergence_established':False},
        'why_exact_reconstruction_is_not_currently_available':[
            'No original Des27 native binary .en files or replica QFEP outputs have been supplied.',
            'The published archive contains incomplete/placeholder run templates; omitted stages cannot be silently guessed.',
            'The recovered QFEP settings come from the related GNCA archive; exact Des27 analysis provenance must be confirmed.',
            'Current OpenMM droplet/direct electrostatics does not implement the native Q6 SCAAS/LRF Hamiltonian.',
            'Single short OpenMM sampling and coarser analysis cannot reproduce the published replica distribution.'],
        'can_OpenMM_do_EVB':True,
        'what_is_needed_next':[
            'Recover native Des27 energy trajectories and QFEP outputs, or complete executable native run scripts with seeds/restarts and exact analysis input.',
            'Reanalyse each native replica using the authors Q6 version and settings; compare profiles and the 30-replica mean/SD.',
            'Compare R/P energies and forces on identical configurations after unit, LJ, exclusion and Morse-origin checks.',
            'Implement and validate equivalent SCAAS/LRF/thermostat/restraint treatment, or explicitly retain an independently calibrated changed model.',
            'Run matched-window, adequately equilibrated independent OpenMM replicas and assess uncertainty/convergence without fitting to the enzyme target.']}
    if archive:
        path=Path(archive)
        with zipfile.ZipFile(path) as z:
            members=[m for m in z.infolist() if not m.is_dir() and not m.filename.startswith('__MACOSX/') and '/._' not in m.filename]
            result['published_archive_inspection']={
                'filename':path.name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                'matches_supplied_archive_sha256':hashlib.sha256(path.read_bytes()).hexdigest()==source['upload_zip_sha256'],
                'files':len(members),'empty_members':[m.filename for m in members if not m.file_size],
                'native_energy_members':[m.filename for m in members if m.filename.endswith('.en') and m.file_size],
                'qfep_named_members':[m.filename for m in members if 'qfep' in m.filename.lower()]}
    if record:
        metadata=json.loads(Path(record).read_text())
        result['zenodo_record_inspection']={'record_id':metadata['id'],'doi':metadata.get('doi'),
            'files':[{'name':f['key'],'bytes':f['size'],'checksum':f.get('checksum'),'download':f['links']['self']} for f in metadata['files']]}
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path);parser.add_argument('--record',type=Path);parser.add_argument('--output',type=Path)
    args=parser.parse_args();data=audit(args.archive,args.record);content=json.dumps(data,indent=2)+'\n'
    if args.output:args.output.write_text(content)
    else:print(content,end='')
