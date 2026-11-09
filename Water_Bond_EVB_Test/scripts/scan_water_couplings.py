#!/usr/bin/env python3
"""Diagnostic coupling sensitivity on existing mapping records, without fitting or MD."""
from __future__ import annotations
import argparse
import csv
import hashlib
import html
import json
import math
from pathlib import Path
import sys
import webbrowser

import water_protocol as protocol
from evbopenmm.analysis import write_evb_profile_outputs
from plot_water_profile import plot



DEFAULT_COUPLINGS = [10/4.184, 5, 10, 12, 14, 15, 16, 18, 20, 22, 24]

def _checked_paths(run_dir):
    previous = protocol.OUT
    try:
        protocol.OUT = run_dir
        return protocol._record_paths()
    finally:
        protocol.OUT = previous


def resolve_run(requested=None, search_root=None):
    """Discover one valid run; never silently choose between distinct experiments."""
    if requested is not None:
        run_dir = requested.resolve()
        if run_dir.name == 'fep':
            run_dir = run_dir.parent
        try:
            return run_dir, _checked_paths(run_dir)
        except (ValueError, RuntimeError, FileNotFoundError, KeyError) as exc:
            raise RuntimeError(f'Cannot analyze {run_dir}: {exc}') from exc
    root = (search_root or protocol.ROOT/'outputs').resolve()
    candidates = {p.parent.parent for pattern in ('replica_*_raw.json', 'fep_run_summary.json')
                  for p in root.rglob(pattern) if p.parent.name == 'fep'}
    valid = []
    rejected = []
    for run_dir in sorted(candidates):
        try:
            valid.append((run_dir, _checked_paths(run_dir)))
        except (ValueError, RuntimeError, FileNotFoundError, KeyError) as exc:
            rejected.append(f'{run_dir}: {exc}')
    if len(valid) > 1:
        options = '\n'.join(f'  python scripts/scan_water_couplings.py --run-dir "{run_dir}" --open'
                            for run_dir, _ in valid)
        raise RuntimeError('Several compatible completed runs were found. Choose the intended experiment:\n'+options)
    if not valid:
        details = '\n'+'\n'.join(rejected) if rejected else ''
        raise FileNotFoundError(f'No compatible completed FEP run found under {root}. '
            'Use --run-dir /path/to/completed_run for outputs stored elsewhere, or complete FEP first.'+details)
    if rejected:
        print('Skipped incompatible or incomplete runs:\n'+'\n'.join(rejected))
    return valid[0]


def create_destination(run_dir, requested=None):
    if requested is not None:
        destination = requested.resolve()
        destination.mkdir(parents=True, exist_ok=False)
        return destination
    index = 1
    while True:
        name = 'coupling_scan' if index == 1 else f'coupling_scan_{index:02d}'
        destination = run_dir/name
        try:
            destination.mkdir(parents=True, exist_ok=False)
            return destination
        except FileExistsError:
            index += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', type=Path, help='Completed run or its fep/ folder. Default: discover one compatible completed run under project outputs/.')
    parser.add_argument('--couplings', type=float, nargs='+', default=DEFAULT_COUPLINGS, help='H12 values in kcal/mol; alpha is always zero.')
    parser.add_argument('--output-dir', type=Path, help='New output directory; by default create a numbered coupling_scan folder without overwriting earlier scans.')
    parser.add_argument('--open', action='store_true', help='Open the saved HTML gallery in the default browser.')
    parser.add_argument('--n-gap-bins', type=int, default=40)
    parser.add_argument('--min-points-per-bin', type=int, default=20)
    args = parser.parse_args()
    if any(not math.isfinite(h) or h < 0 for h in args.couplings):
        parser.error('Couplings must be finite and nonnegative, in kcal/mol.')
    if len(set(args.couplings)) != len(args.couplings):
        parser.error('Specify each coupling only once.')
    if args.n_gap_bins < 3 or args.min_points_per_bin < 1:
        parser.error('Use at least 3 bins and at least 1 point per bin.')
    if not protocol.PARAMS.get('exchange_permutation_zero_based'):
        parser.error('This scan is for the symmetric exchange model only; offsets remain fixed at zero.')
    protocol.OUT, paths = resolve_run(args.run_dir)
    print(f'Using completed FEP run: {protocol.OUT}', flush=True)
    payloads = [protocol._read_json(p) for p in paths]
    temperatures = [p['run_settings']['temperature_kelvin'] for p in payloads]
    if any(not protocol._finite(t) or t <= 0 for t in temperatures) or len(set(temperatures)) != 1:
        raise ValueError('Records must share one finite positive sampling temperature.')
    temperature = float(temperatures[0])
    evb = protocol._build_evb()
    records = [(path, protocol._read_records(path)) for path in paths]
    destination = create_destination(protocol.OUT, args.output_dir)
    manifest = {
        'diagnostic_only': True, 'fitted': False, 'physical_calibration': False,
        'fixed_product_offset_kcal_mol': 0.0,
        'couplings_kcal_mol': args.couplings, 'temperature_kelvin': temperature,
        'n_gap_bins': args.n_gap_bins, 'min_points_per_bin': args.min_points_per_bin,
        'source_sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
        'model_fingerprint': protocol.model_fingerprint(),
        'note': 'Same mapping samples reanalyzed; no new dynamics, fitting, axis shifting or interpolation. This scan does not select a physically validated coupling. Sparse sampling and large parameter changes can limit reweighting reliability.',
    }
    protocol._write_json(destination/'scan.json', manifest)
    rows = []
    plots = []
    for index, coupling in enumerate(args.couplings, 1):
        case_name = f'case_{index:02d}'
        case_dir = destination/case_name
        for path, samples in records:
            analysis = evb.analyze_evb_profile(samples,
                diabatic_offsets_kcal_mol=(0.0, 0.0),
                coupling_matrix_kcal_mol=((0.0, coupling), (coupling, 0.0)),
                temperature=temperature, n_gap_bins=args.n_gap_bins,
                min_points_per_bin=args.min_points_per_bin, input_energy_unit='kJ/mol')
            write_evb_profile_outputs(analysis, output_directory=case_dir/path.stem.replace('_raw', ''))
            thermo = analysis['thermochemistry']
            ts = thermo.get('rate_limiting_transition_state')
            rows.append({
                'record': path.name, 'coupling_kcal_mol': coupling, 'offset_kcal_mol': 0.0,
                'barrier_kcal_mol': thermo.get('dg_dagger_kcal_mol'),
                'reaction_dg_kcal_mol': thermo.get('dg0_kcal_mol'),
                'ts_gap_kcal_mol': ts.get('gap_kcal_mol') if ts else None,
                'has_barrier': thermo.get('has_barrier'),
                'warnings': '; '.join(thermo.get('warnings', ())),
                'profile_directory': str((case_dir/path.stem.replace('_raw', '')).relative_to(destination)),
            })
        plot(case_dir, case_dir/'profile.svg',
             title=f'UNFITTED sensitivity: H12={coupling:.4g} kcal/mol; alpha=0', allow_empty=True)
        plots.append((coupling, case_name+'/profile.svg'))
    with (destination/'summary.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    escape = lambda value: html.escape('' if value is None else str(value))
    columns = ['record', 'coupling_kcal_mol', 'barrier_kcal_mol', 'reaction_dg_kcal_mol', 'ts_gap_kcal_mol', 'has_barrier']
    table = '<table><tr>'+''.join('<th>'+escape(c)+'</th>' for c in columns)+'</tr>'
    for row in rows:
        table += '<tr>'+''.join('<td>'+escape(row[c])+'</td>' for c in columns)+'</tr>'
    table += '</table>'
    gallery = ''.join(f'<h2>H12 = {coupling:.5g} kcal/mol; alpha = 0</h2><img src="{path}" alt="Unfitted sensitivity profile">' for coupling, path in plots)
    (destination/'index.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><title>Unfitted coupling sensitivity</title>'
        '<style>body{font:16px sans-serif;max-width:1100px;margin:2rem auto;padding:0 1rem}table{border-collapse:collapse;font-size:13px}td,th{border:1px solid #aaa;padding:.4rem}img{width:100%;max-width:1000px}</style>'
        '<h1>UNFITTED coupling sensitivity</h1><p>Existing mapping samples; zero state offset. No new dynamics or physical calibration. Missing bins remain gaps. A lower barrier does not identify a correct coupling.</p>'
        '<p>The plots reference each curve to its own minimum; consult the CSV for reactant-referenced barriers. A blank TS field means no transition state was detected, not a TS at zero.</p>'
        + table + gallery + '</html>')
    print('\nH12, record, barrier, reaction_dG, TS_gap (all energies in kcal/mol)')
    for row in rows:
        print(', '.join(str(row[k]) for k in ('coupling_kcal_mol','record','barrier_kcal_mol','reaction_dg_kcal_mol','ts_gap_kcal_mol')))
    print(f'\nSaved {destination}/summary.csv and index.html. Diagnostic only; no fitted parameter was selected.')
    if args.open:
        try:
            opened = webbrowser.open((destination/'index.html').as_uri())
        except webbrowser.Error:
            opened = False
        if not opened:
            print(f'Browser unavailable. Open {destination}/index.html manually.')
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, RuntimeError, FileNotFoundError, FileExistsError, KeyError) as exc:
        print(f'Error: {exc}', file=sys.stderr)
        sys.exit(1)
