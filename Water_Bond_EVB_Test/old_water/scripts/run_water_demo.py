#!/usr/bin/env python3
"""Run the explicitly synthetic water software demo in a separate directory."""
import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=ROOT/'outputs'/'corrected_demo')
    parser.add_argument('--run', action='store_true', help='Run relaxation, sampling, diagnostics, and fitting.')
    args = parser.parse_args()
    if not args.run:
        parser.error('Pass --run to execute the synthetic 20/0 kcal/mol software demonstration.')
    output = args.output_dir.resolve()
    configs = output/'configs'
    configs.mkdir(parents=True, exist_ok=True)
    paths = {}
    for name in ('relax', 'fep', 'fit_targets'):
        path = configs/f'{name}.json'
        if path.exists():
            parser.error(f'{path} exists; choose a fresh --output-dir to preserve earlier runs.')
        cfg = json.loads((ROOT/'configs'/f'{name}.template.json').read_text())
        cfg['status'] = 'reviewed_ready'
        path.write_text(json.dumps(cfg, indent=2)+'\n')
        paths[name] = path
    print('Synthetic software targets: barrier 20, reaction free energy 0 kcal/mol. Not a chemical prediction.', flush=True)
    base = [sys.executable, str(ROOT/'scripts'/'water_protocol.py'), '--output-dir', str(output)]
    for mode, cfg in [('prepare', None), ('relax', 'relax'), ('fep', 'fep'),
                      ('diagnose', 'fit_targets'), ('fit', 'fit_targets')]:
        cmd = base+['--mode', mode]
        if cfg:
            cmd += ['--config', str(paths[cfg])]
        if mode in ('relax', 'fep', 'fit'):
            cmd += ['--run']
        result = subprocess.run(cmd, cwd=ROOT)
        if result.returncode:
            print(f'Stopped at {mode}. Inspect {output}; no failed fit is approved.', file=sys.stderr)
            return result.returncode
    print(f'Fit candidate: {output}/fit/fit_candidate.json. Review diagnostics, then approve before profile analysis.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
