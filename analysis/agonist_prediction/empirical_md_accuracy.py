#!/usr/bin/env python3
"""Report held-out ligand accuracy on completed empirical membrane trajectories."""
import argparse
import json
from pathlib import Path
from time import sleep

import numpy as np

from empirical_validation import (chemical_fingerprints, chemical_groups, collect_stats, decision_cutoff,
                                  group_folds, weighted_prediction)
from md_geometry import REPO, write_text
from membrane_panel import ACTIVE_CODES, STRONG_CODES


def vector(row):
    return [row['tm7_occupancy'][str(cutoff)]['occupancy'] for cutoff in (4.0, 4.5, 5.0)] + [
        row['dock_shift_angstrom'], row['production_shift_angstrom'], row['pocket_center_distance_angstrom'],
        row['tm_rmsd_to_active_angstrom'], row['tm_rmsd_to_inactive_angstrom'],
        row['protein_short_range_kj_mol'], row['tm7_short_range_kj_mol']]


def assess(data, fps, connectivity):
    cases = {**data['prior_simulations'], **data['simulations']}
    rows = [{**row, 'receptor': key.split('/')[0], 'odor_id': row['ligand']}
            for key, row in cases.items() if row['ligand'] in fps]
    y = np.array([row['code'] in ACTIVE_CODES for row in rows])
    strong = np.array([row['code'] in STRONG_CODES for row in rows])
    report = {'simulation_status': data['status'], 'simulations': len(cases), 'eligible': len(rows),
              'positive': int(y.sum()), 'negative': int((~y).sum()),
              'validated_receptor_coverage': data['per_receptor'], 'failures': len(data['failures'])}
    if min(report['positive'], report['negative']) < 20:
        report['validation_status'] = 'Awaiting 20 trajectories per assay class for grouped calibration'
        return report
    membership = chemical_groups(rows, fps, connectivity)
    groups = np.array([membership[row['odor_id']] for row in rows])
    x = np.array([vector(row) for row in rows])
    costs = np.where(strong, 2, np.where(y, 1.5, 1))
    indices = np.arange(len(y))
    scores = np.full(len(y), np.nan)
    verdicts = np.zeros(len(y), dtype=bool)
    for hold in group_folds(groups.tolist(), y):
        if not hold:
            continue
        training = np.setdiff1d(indices, hold)
        if len(np.unique(y[training])) != 2:
            continue
        inner_scores = np.full(len(training), np.nan)
        for inner in group_folds(groups[training].tolist(), y[training]):
            if not inner:
                continue
            subset = np.setdiff1d(training, training[inner])
            if len(np.unique(y[subset])) == 2:
                inner_scores[inner] = weighted_prediction(x, y, costs, subset, training[inner])
        ready = np.isfinite(inner_scores)
        limit = decision_cutoff(inner_scores[ready], y[training][ready], strong[training][ready])
        scores[hold] = weighted_prediction(x, y, costs, training, hold)
        verdicts[hold] = scores[hold] >= limit
    measured = np.isfinite(scores)
    if not measured.any():
        report['validation_status'] = 'Awaiting both assay classes in training folds'
        return report
    receptors = np.array([row['receptor'] for row in rows])
    report['validation_status'] = 'Chemical-cluster held-out predictions from membrane measurements'
    report['overall'] = collect_stats(y[measured], strong[measured], scores[measured], verdicts[measured])
    report['per_receptor'] = {}
    for receptor in sorted(set(receptors)):
        used = (receptors == receptor) & measured
        if used.any():
            report['per_receptor'][receptor] = collect_stats(y[used], strong[used], scores[used], verdicts[used])
    report['predictions'] = [{'receptor': row['receptor'], 'ligand': row['ligand'], 'code': row['code'],
                              'score': float(value), 'agonist': bool(verdict)}
                             for row, value, verdict in zip(rows, scores, verdicts) if np.isfinite(value)]
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--root', type=Path, default=REPO)
    args = parser.parse_args()
    catalogue = json.loads((args.root / 'data/pairs.json').read_text())['odorants']
    fps, connectivity = chemical_fingerprints(catalogue)
    source = args.run / 'results.json'
    version = None
    while True:
        if source.is_file() and source.stat().st_mtime_ns != version:
            version = source.stat().st_mtime_ns
            data = json.loads(source.read_text())
            score = assess(data, fps, connectivity)
            write_text(args.run / 'accuracy.json', json.dumps(score, indent=2, allow_nan=False) + '\n')
            print(score['validation_status'], score['eligible'], flush=True)
            if data['status'] == 'Finished':
                return
        sleep(55)


if __name__ == '__main__':
    main()
