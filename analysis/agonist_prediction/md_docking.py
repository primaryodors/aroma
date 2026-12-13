"""Obtain a scored starting pose from a standalone receptor PDB."""
import os
from pathlib import Path
import re
import subprocess

from md_geometry import REPO


FOOTER = re.compile(rb'^(\d+) pose\(s\) found\.\s*$', re.M)


def dock_ready(report, pose):
    if not report.is_file() or not pose.is_file():
        return False
    data = report.read_bytes()
    count = FOOTER.search(data)
    return bool(count and int(count[1]) > 0 and b'NOFAIL:' not in data and b'\nCalculation time:' in data)


def dock_pose(model, sdf, stem, options, iterations=(18, 50)):
    stem.parent.mkdir(parents=True, exist_ok=True)
    report, pose = Path(f'{stem}.dock'), Path(f'{stem}.model1.pdb')
    if dock_ready(report, pose):
        return pose
    config = Path(f'{stem}.config')
    for count in iterations:
        lines = [f'PROT {model}', f'LIG {sdf}', 'KCAL', 'FLEX 1', 'ELIM -0.01',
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
