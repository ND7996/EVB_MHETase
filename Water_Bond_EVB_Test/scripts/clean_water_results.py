#!/usr/bin/env python3
"""Remove generated water results; keep local configs and native dependency caches."""
from pathlib import Path
import shutil

ROOT=Path(__file__).resolve().parents[1]


def clean(project_root=ROOT):
    outputs=project_root/'outputs'
    if outputs.is_symlink():
        raise RuntimeError('Refusing to clean a symlinked outputs directory.')
    if not outputs.exists():return []
    removed=[]
    for path in sorted(outputs.iterdir()):
        if path.name in ('configs','voth_reference_tools'):continue
        if path.is_dir() and not path.is_symlink() and (path/'build.json').is_file() and (path/'raptor').is_dir() and (path/'lammps').is_dir():
            continue
        if path.is_symlink() or path.is_file():path.unlink()
        else:shutil.rmtree(path)
        removed.append(path.name)
    return removed


if __name__=='__main__':
    for name in clean():print(f'Removed outputs/{name}')
    print('Previous generated results cleared. Local configs, native build caches and checked reference fixtures were preserved.')
