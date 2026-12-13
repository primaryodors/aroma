#!/usr/bin/env python3
"""Extend validated membrane trajectories across both assay classes per receptor."""
import argparse
from collections import Counter, defaultdict, deque
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import hashlib
import json
from pathlib import Path

import numpy as np
from rdkit import DataStructs
from scipy.spatial import cKDTree

from md_docking import dock_pose, dock_ready, receptor_options
from md_geometry import atoms, coords, load_receptors, pdb_model, write_text
from membrane_panel import ACTIVE_CODES, INACTIVE_CODES, STRONG_CODES, odorants, run_md
from or3a1_md import MOUNT, TOOLS, ligand_inputs

MIN_ARCHIVE_HEAVY_DISTANCE = 2.0


def archive_pose(root, receptor, model, sdf):
    name = f'{receptor}~{sdf.stem}.active'
    source = f'PDB file: pdbs/{model.parent.name}/{model.name}'.encode()
    protein = None
    for archive in (root / 'out', root / 'out.261202'):
        stem = archive / model.parent.name / receptor / name
        report, pose = Path(f'{stem}.dock'), Path(f'{stem}.model1.pdb')
        if not pose.resolve().is_relative_to(archive) or not dock_ready(report, pose):
            continue
        with report.open('rb') as stream:
            if source not in stream.read(500):
                continue
        if protein is None:
            protein, _ = atoms(model.read_bytes())
            tree = cKDTree(coords(protein, protein))
        try:
            _, heavy = ligand_inputs(protein, pose, sdf, (np.zeros(3), np.eye(3)), receptor)
        except (OSError, ValueError):
            continue
        if tree.query(heavy)[0].min() >= MIN_ARCHIVE_HEAVY_DISTANCE:
            return str(pose)
    return None


def manifest(root, original, covered):
    selected = {row['receptor']: row for row in original}
    known = {(r, item['ligand']) for key, item in covered.items() for r in [key.split('/')[0]]}
    rows = defaultdict(list)
    for name, sdf, assays, graph, fingerprint in odorants(root):
        for receptor in sorted(selected.keys() & assays.keys()):
            label = assays[receptor]
            code = label['classification']
            if (receptor, name) in known or code not in ACTIVE_CODES | INACTIVE_CODES:
                continue
            model = pdb_model(root, receptor, 'active')
            stem = hashlib.sha256(name.encode()).hexdigest()[:16]
            row = {'receptor': receptor, 'ligand': name, 'code': code, 'case': stem,
                   'class': 'agonist' if code in ACTIVE_CODES else 'control',
                   'model': str(model), 'sdf': str(sdf), 'graph': graph,
                   'references': label.get('references', []), 'antagonist': bool(label.get('antagonist')),
                   'conflicting_references': label.get('conflicting_references', []),
                   'archived_pose': archive_pose(root, receptor, model, sdf)}
            rows[receptor].append((row, fingerprint))

    result = []
    for receptor, entries in sorted(rows.items()):
        agonists = [(row, fp) for row, fp in entries if row['code'] in STRONG_CODES]
        refs = set().union(*(set(row['references']) for row, _ in agonists))
        fps = [fp for _, fp in agonists]
        seen = set()
        for role in ('agonist', 'control'):
            candidates = []
            for row, fp in entries:
                if row['class'] != role:
                    continue
                molecular_match = max(DataStructs.BulkTanimotoSimilarity(fp, fps), default=0.)
                priority = (not row['conflicting_references'], bool(row['archived_pose']),
                            row['code'] in STRONG_CODES or row['antagonist'],
                            bool(refs & set(row['references'])), molecular_match)
                candidates.append((priority, row))
            for _, row in sorted(candidates, key=lambda item: item[0], reverse=True):
                if (role, row['graph']) not in seen:
                    result.append(row)
                    seen.add((role, row['graph']))
    return result


def start_case(row, args):
    receptor, case = row['receptor'], row['case']
    model = Path(row['model'])
    sdf = Path(row['sdf'])
    archived = archive_pose(args.root, receptor, model, sdf)
    if archived:
        pose = Path(archived)
    else:
        stem = args.output / receptor / f'{case}.active'
        pose = dock_pose(model, sdf, stem, receptor_options(args.root, receptor, model))
    entry = {'receptor': receptor, 'model': str(model), case: row}
    data = run_md(entry, case, pose, args)
    return {**data, 'starting_pose': str(pose), 'start_type': 'archive' if archived else 'fresh'}


def run_panel(rows, prior, args):
    path = args.output / 'results.json'
    report = json.loads(path.read_text()) if path.is_file() else {'simulations': {}, 'failures': {}}
    progress = Counter()
    prior = {key: value for key, value in prior.items()
             if key.split('/')[0] in args.receptors}
    for key, row in (prior | report['simulations']).items():
        progress[key.split('/')[0], 'agonist' if row['code'] in ACTIVE_CODES else 'control'] += 1
    queues = defaultdict(deque)
    for row in rows:
        key = f'{row["receptor"]}/{row["case"]}'
        if key not in report['simulations'] and (args.retry_failures or key not in report['failures']):
            queues[row['receptor'], row['class']].append(row)
    pending = {}
    starts = Counter()

    def save(status):
        report['status'] = status
        report['prior_simulations'] = prior
        report['per_receptor'] = {r: {role: progress[r, role] for role in ('agonist', 'control')}
                                  for r in sorted(args.receptors)}
        write_text(path, json.dumps(report, indent=2, allow_nan=False) + '\n')

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        while True:
            while len(pending) < args.workers:
                reserved = {job[1] for job in pending.values()}
                available = [group for group, queue in queues.items()
                             if queue and group not in reserved and progress[group] < args.target
                             and starts[group] < args.attempts]
                if not available:
                    break
                group = min(available, key=lambda key: (progress[key], starts[key],
                                                        not queues[key][0]['archived_pose'], key))
                row = queues[group].popleft()
                starts[group] += 1
                key = f'{row["receptor"]}/{row["case"]}'
                print(f'{key} {row["ligand"]} {row["code"]}', flush=True)
                pending[pool.submit(start_case, row, args)] = (key, group)
            if not pending:
                break
            save('Running')
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for job in done:
                key, group = pending.pop(job)
                try:
                    report['simulations'][key] = job.result()
                    report['failures'].pop(key, None)
                    progress[group] += 1
                except Exception as exception:
                    report['failures'][key] = str(exception)
                print(key, 'analyzed' if key in report['simulations'] else report['failures'][key], flush=True)
    save('Finished')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=MOUNT)
    parser.add_argument('--tools', type=Path, default=TOOLS)
    parser.add_argument('--membrane', type=Path)
    parser.add_argument('--base', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--target', type=int, default=3)
    parser.add_argument('--attempts', type=int, default=6)
    parser.add_argument('--retry-failures', action='store_true',
                        help='Requeue previously failed cases up to the attempt limit')
    parser.add_argument('--workers', type=int, choices=(1, 2, 3, 4), default=2)
    parser.add_argument('--threads', type=int, choices=(1, 2), default=1)
    args = parser.parse_args()
    args.root, args.output = args.root.resolve(), args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    load_receptors(args.root)
    original = json.loads((args.base / 'panel.json').read_text())
    args.receptors = {row['receptor'] for row in original}
    prior = json.loads((args.base / 'membrane_comparisons.json').read_text())['simulations']
    path = args.output / 'manifest.json'
    if path.is_file():
        selected = json.loads(path.read_text())
    else:
        selected = manifest(args.root, original, prior)
        write_text(path, json.dumps(selected, indent=2) + '\n')
    run_panel(selected, prior, args)


if __name__ == '__main__':
    main()
