"""Obtain a scored starting pose from a standalone receptor PDB."""
import os
import json
from pathlib import Path
import re
import subprocess

from md_geometry import REPO
from data.configutils import state_atom_constraints


FOOTER = re.compile(rb'^(\d+) pose\(s\) found\.\s*$', re.M)


def receptor_options(root, receptor, model):
    data = json.loads((root / 'data/binding_pocket.json').read_text())
    pocket = {}
    for pattern, values in data.items():
        if (receptor == pattern or (pattern.endswith('*') and receptor.startswith(pattern[:-1]))
                or (not pattern.endswith('*') and re.search(pattern, receptor))):
            pocket = {**values, **values.get('active', {})}
            break
    centers = pocket.get('pocket', '3.33 3.37 4.57 45.52 5.39 6.55')
    class_one = int(model.parent.name[2:]) >= 50
    softness = '0.1' if class_one else '1.0'
    region = 'I' if class_one else 'II'
    options = ['SIZE 6.0 7.5 5.5', 'POSE 3', f'SOFT {softness} 2 3 4 5 6 7',
               'NODEL 4.60 45.40', 'NODEL 45.52 5.39', 'NODEL 7.49 7.55',
               f'CNTCT data/OR_Class{region}_a.ic']
    options.extend(f'CEN RES {center}' for center in ([centers] if isinstance(centers, str) else centers))
    for key in ('search', 'flxr', 'stcr', 'bridge', 'vest', 'atomto'):
        values = pocket.get(key, [])
        directive = 'VESTIBULE' if key == 'vest' else key.upper()
        options.extend(f'{directive} {value}' for value in ([values] if isinstance(values, str) else values))
    options.extend(f'ATOMTO {value}' for value in state_atom_constraints(pocket, 'active'))
    cavity = model.with_suffix('.cvty')
    if cavity.is_file() and pocket.get('use_cavity', True):
        options.append(f'VCVTY {cavity}')
    return options


def dock_ready(report, pose):
    if not report.is_file() or not pose.is_file():
        return False
    data = report.read_bytes()
    count = FOOTER.search(data)
    return bool(count and int(count[1]) > 0 and b'NOFAIL:' not in data and b'\nCalculation time:' in data)


def dock_pose(model, sdf, stem, options, iterations=(18, 50)):
    stem.parent.mkdir(parents=True, exist_ok=True)
    report, pose = Path(f'{stem}.dock'), Path(f'{stem}.model1.pdb')
    source_time = max(model.stat().st_mtime_ns, sdf.stat().st_mtime_ns)
    if (dock_ready(report, pose)
            and min(report.stat().st_mtime_ns, pose.stat().st_mtime_ns) >= source_time):
        return pose
    config = Path(f'{stem}.config')
    for count in iterations:
        lines = [f'PROT {model}', f'LIG {sdf}', 'KCAL', 'FLEX 1', 'ELIM -0.01', 'THREADS 1',
                 f'ITERS {count}', f'OUT {report}', f'OUTPDB 1 {stem}.model%o.pdb',
                 'APPENDPROT', 'NORESWARN', *options]
        config.write_text('\n'.join(lines) + '\n')
        with Path(f'{stem}.log').open('a') as stream:
            subprocess.run([REPO / 'bin/aromadock', config, '--ns'], cwd=REPO,
                           stdout=stream, stderr=subprocess.STDOUT, check=True, timeout=900,
                           env={**os.environ, 'AROMA_RANDOM_SEED': '61573'})
        if dock_ready(report, pose):
            return pose
    raise ValueError(f'No accepted dock pose for {stem.name}')
