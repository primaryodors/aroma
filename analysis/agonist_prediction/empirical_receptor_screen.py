#!/usr/bin/env python3
"""Score the empirical ligand records for the frozen standalone receptor cohort."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator


from empirical_validation import auc, chemical_groups, collect_stats, decision_cutoff, group_folds, ridge_probability
from md_geometry import REPO, load_receptors, pdb_model, protutils, write_text
from membrane_panel import ACTIVE_CODES, INACTIVE_CODES, STRONG_CODES
from pocket_geometry import ligand_features, placement_score, pocket_pair, score_profiles

POCKET_FIELDS = ('volume', 'length', 'width', 'height', 'max_clearance',
                 'mass_H', 'mass_A', 'mass_D', 'mass_P', 'mass_N', 'mass_R')
MATCH_FIELDS = ('pair_mean', 'pair_best', 'pair_hydrophobic', 'pair_polar', 'pair_charge')


def descriptor_row(pocket_states, ligand, chemical_embedding):
    a, i = pocket_states
    result = dict(ligand.descriptors)
    result.update(chemical_embedding)
    for state, pocket in zip(('active', 'inactive'), (a, i)):
        result.update({f'{state}_{key}': value for key, value in pocket.descriptors.items()})
        result.update({f'{state}_{key}': value for key, value in score_profiles(pocket, ligand).items()})
        result.update({f'{state}_moving_{key}': value for key, value in score_profiles(pocket, ligand, moving=True).items()})
    for key in POCKET_FIELDS + MATCH_FIELDS:
        result[f'delta_{key}'] = result[f'active_{key}'] - result[f'inactive_{key}']
    return result


def chem_embeddings(molecules):
    fingerprint = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=True)
    ids = list(molecules)
    matrix = np.array([fingerprint.GetFingerprintAsNumPy(molecules[oid]) for oid in ids], dtype=np.float32)
    # Projection is deterministic and uses no assays or fit on test chemistry.
    axes = np.random.default_rng(314).choice([-1, 1], (matrix.shape[1], 32)) / np.sqrt(32)
    values = matrix @ axes
    return {oid: {f'chem_{j}': float(x) for j, x in enumerate(row)} for oid, row in zip(ids, values)}

def features(root, panel, output):
    catalogue = json.loads((root / 'data/pairs.json').read_text())['odorants']
    receptors = {row['receptor'] if isinstance(row, dict) else row for row in panel}
    rows, excluded, ignored, molecules, ligands = [], [], [], {}, {}
    for name, odorant in catalogue.items():
        observed = receptors & odorant['receptors'].keys()
        relevant = []
        for receptor in sorted(observed):
            label = odorant['receptors'][receptor]
            row = {'receptor': receptor, 'odor_id': name, 'ligand': name, 'code': label['classification'],
                   'references': label.get('references', []), 'antagonist': bool(label.get('antagonist')),
                   'conflicting_references': label.get('conflicting_references', [])}
            if row['code'] in ACTIVE_CODES | INACTIVE_CODES:
                relevant.append(row)
            else:
                ignored.append(row)
        if not relevant:
            continue
        smiles = (odorant.get('smiles') or '').split('|', 1)[0]
        molecule = Chem.MolFromSmiles(smiles) if smiles else None
        if molecule is None or not molecule.GetNumHeavyAtoms() or len(Chem.GetMolFrags(molecule)) != 1:
            excluded.extend({**row, 'reason': 'No single molecular structure'} for row in relevant)
            continue
        molecule = Chem.RemoveHs(molecule)
        try:
            ligand = ligand_features(molecule, 8)
        except (ValueError, RuntimeError, IndexError, OverflowError):
            ligand = None
        if ligand is None:
            excluded.extend({**row, 'reason': 'Conformer generation failed'} for row in relevant)
            continue
        molecules[name], ligands[name] = molecule, ligand
        canonical = Chem.MolToSmiles(molecule)
        rows.extend({**row, 'structure': canonical} for row in relevant)
    embeddings = chem_embeddings(molecules)
    print(f'Prepared {len(molecules)} ligand structures across {len(rows)} eligible records', flush=True)
    finished = []
    for receptor in sorted(receptors):
        sequence = ''.join(protutils.prots[receptor]['sequence'].split())
        structures = [pdb_model(root, receptor, state) for state in ('active', 'inactive')]
        pockets = pocket_pair(*structures, receptor, sequence)
        matched = [row for row in rows if row['receptor'] == receptor]
        if pockets is None:
            excluded.extend({**row, 'reason': 'Could not construct the receptor pocket'} for row in matched)
            continue
        for row in matched:
            name = row['odor_id']
            properties = descriptor_row(pockets, ligands[name], embeddings[name])
            properties['moving_match_delta'] = properties['active_moving_pair_mean'] - properties['inactive_moving_pair_mean']
            properties['moving_polar_delta'] = properties['active_moving_pair_polar'] - properties['inactive_moving_pair_polar']
            finished.append({**row, 'features': properties})
        print(receptor, len(matched), flush=True)
    write_text(output / 'features.json', json.dumps({'included': finished, 'excluded': excluded, 'ignored': ignored},
                                                    allow_nan=False) + '\n')


def placement_features(root, output):
    base = json.loads((output / 'features.json').read_text())
    directory = output / 'placement'
    directory.mkdir(exist_ok=True)
    rows = base['included']
    ligands = {}
    finished = []
    for receptor in sorted({row['receptor'] for row in rows}):
        path = directory / f'{receptor}.json'
        if path.is_file():
            finished.extend(json.loads(path.read_text()))
            continue
        sequence = ''.join(protutils.prots[receptor]['sequence'].split())
        models = [pdb_model(root, receptor, state) for state in ('active', 'inactive')]
        pockets = pocket_pair(*models, receptor, sequence)
        block = []
        for row in rows:
            if row['receptor'] != receptor:
                continue
            canonical = row['structure']
            if canonical not in ligands:
                ligands[canonical] = ligand_features(Chem.MolFromSmiles(canonical), 8)
            ligand = ligands[canonical]
            fit = [placement_score(pocket, ligand) for pocket in pockets] if pockets and ligand else [None, None]
            extra = {'active_placement_valid': all(value is not None for value in fit)}
            for name in ('fit', 'clash', 'contact'):
                a, b = [value[name] if value else 0 for value in fit]
                extra.update({f'active_placement_{name}': a, f'inactive_placement_{name}': b,
                              f'delta_placement_{name}': a - b})
            block.append({**row, 'features': {**row['features'], **extra}})
        write_text(path, json.dumps(block, allow_nan=False) + '\n')
        finished.extend(block)
        print(receptor, 'scored placements', len(block), flush=True)
    write_text(directory / 'features.json', json.dumps({**base, 'included': finished}, allow_nan=False) + '\n')
    return directory


def neighbour_features(training, query, receptor, groups, y, similarity, identities):
    result = np.zeros((len(query), 7))
    for rec in np.unique(receptor[query]):
        out = np.flatnonzero(receptor[query] == rec)
        pool = training[receptor[training] == rec]
        if not len(pool):
            continue
        current = query[out]
        matrix = similarity[np.ix_(identities[current], identities[pool])]
        apart = groups[current, None] != groups[pool]
        matrix = np.where(apart, matrix, 0)
        for col, label in enumerate((True, False)):
            select = y[pool] == label
            values = matrix[:, select]
            if values.shape[1]:
                result[out, col] = values.max(axis=1)
                k = min(3, values.shape[1])
                result[out, col+2] = np.partition(values, -k, axis=1)[:, -k:].mean(axis=1)
                result[out, col+4] = np.log1p(np.sum(apart[:, select], axis=1))
        result[out, 6] = result[out, 0] - result[out, 1]
    return result


def receptor_cutoffs(receptors, scores, labels, strong, groups, default):
    """Choose local cutoffs on inner validation scores for receptors with usable rankings."""
    thresholds = {}
    for name in sorted(set(receptors)):
        use = receptors == name
        truth, values = labels[use], scores[use]
        clusters = groups[use]
        if len(set(clusters[truth])) < 8 or len(set(clusters[~truth])) < 12:
            continue
        ranking = auc(truth.tolist(), values)
        if ranking < 0.70:
            continue
        candidates = np.unique(np.append(values, default))
        calls = values[:, None] >= candidates
        scores_by_cutoff = (calls[truth].mean(axis=0) + (~calls[~truth]).mean(axis=0)) / 2
        default_index = np.searchsorted(candidates, default)
        strong_rows = strong[use]
        if strong_rows.any():
            recall = calls[strong_rows].mean(axis=0)
            floor = max(0.90, recall[default_index])
            scores_by_cutoff[recall < floor] = -1.
        baseline_calls = values >= default
        baseline = (baseline_calls[truth].mean() + (~baseline_calls[~truth]).mean()) / 2
        best = int(np.argmax(scores_by_cutoff))
        if scores_by_cutoff[best] >= baseline + 0.02:
            thresholds[name] = float(candidates[best])
    return thresholds


def validate(output, boosted=False, selective=False):
    data = json.loads((output / 'features.json').read_text())
    rows = data['included']
    receptors = np.array([row['receptor'] for row in rows])
    y = np.array([row['code'] in ACTIVE_CODES for row in rows])
    strong = np.array([row['code'] in STRONG_CODES for row in rows])
    molecules = {row['odor_id']: Chem.MolFromSmiles(row['structure']) for row in rows}
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fingerprints = {name: generator.GetFingerprint(m) for name, m in molecules.items()}
    connectivity = {name: Chem.MolToSmiles(m, isomericSmiles=False) for name, m in molecules.items()}
    clusters = chemical_groups(rows, fingerprints, connectivity)
    groups = np.array([clusters[row['odor_id']] for row in rows])
    mapping = {name: index for index, name in enumerate(fingerprints)}
    identities = np.array([mapping[row['odor_id']] for row in rows])
    fps = list(fingerprints.values())
    similarity = np.asarray([DataStructs.BulkTanimotoSimilarity(fp, fps) for fp in fps], dtype=np.float32)
    keys = sorted(rows[0]['features'])
    full = np.array([[row['features'][key] for key in keys] for row in rows])
    chem = [i for i, key in enumerate(keys) if not key.startswith(('active_', 'inactive_', 'delta_', 'moving_'))]
    options = {'pocket_and_assay_neighbours': (full, True), 'pocket_without_neighbours': (full, False),
               'chemistry_and_assay_neighbours': (full[:, chem], True)}
    if boosted:
        from sklearn.ensemble import HistGradientBoostingClassifier
        options.pop('pocket_without_neighbours')

        def estimate(a, labels, weights, b):
            model = HistGradientBoostingClassifier(max_iter=90, max_leaf_nodes=9, min_samples_leaf=25,
                                                   l2_regularization=2., early_stopping=False, random_state=871)
            model.fit(a, labels, sample_weight=weights / weights.mean())
            return model.predict_proba(b)[:, 1]
    else:
        estimate = ridge_probability
    weights_by_label = np.where(strong, 2., np.where(y, 1.5, 1.))
    metrics, per_receptor, by_model = {}, {}, {}
    all_rows = np.arange(len(y))
    outer = group_folds(groups.tolist(), y)
    fold_ids = np.empty(len(y), dtype=int)
    for i, fold in enumerate(outer):
        fold_ids[fold] = i + 1
    main = 'pocket_and_assay_neighbours'
    chemistry = 'chemistry_and_assay_neighbours'
    blend_members = (main, chemistry)
    held_out_scores, inner_scores = {}, {}
    prefix = 'boosted_' if boosted else ''
    records = [{key: value for key, value in row.items() if key != 'features'} for row in rows]
    selective_report = {}
    for name, (matrix, use_prior) in options.items():
        def predict(train, test):
            a, b = matrix[train], matrix[test]
            if use_prior:
                a = np.column_stack((a, neighbour_features(train, train, receptors, groups, y, similarity, identities)))
                b = np.column_stack((b, neighbour_features(train, test, receptors, groups, y, similarity, identities)))
            count = np.where(y[train], y[train].sum(), (~y[train]).sum())
            return estimate(a, y[train].astype(int), weights_by_label[train] / count, b)

        scores = np.zeros(len(y))
        decisions = np.zeros(len(y), dtype=bool)
        thresholds = np.zeros(len(y))
        local_decisions = np.zeros(len(y), dtype=bool)
        local_thresholds = np.zeros(len(y))
        trained_cutoffs = []
        cv_scores = []
        for test in outer:
            test = np.array(test)
            train = np.setdiff1d(all_rows, test)
            estimates = np.zeros(len(train))
            for inner in group_folds(groups[train].tolist(), y[train]):
                inner_train = np.setdiff1d(train, train[inner])
                estimates[inner] = predict(inner_train, train[inner])
            if name in blend_members:
                cv_scores.append(estimates)
            threshold = decision_cutoff(estimates, y[train], strong[train])
            scores[test] = predict(train, test)
            decisions[test] = scores[test] >= threshold
            thresholds[test] = threshold
            if selective and name == main:
                adjusted = receptor_cutoffs(receptors[train], estimates, y[train], strong[train],
                                             groups[train], threshold)
                local_thresholds[test] = [adjusted.get(receptors[i], threshold) for i in test]
                local_decisions[test] = scores[test] >= local_thresholds[test]
                trained_cutoffs.append(adjusted)
        if name in blend_members:
            held_out_scores[name] = scores
            inner_scores[name] = cv_scores
        metrics[name] = {'sensitivity_priority': collect_stats(y, strong, scores, decisions),
                         'fixed_half': collect_stats(y, strong, scores, scores >= 0.5)}
        by_model[name] = {}
        for r in sorted(set(receptors)):
            mask = receptors == r
            by_model[name][r] = collect_stats(y[mask], strong[mask], scores[mask], decisions[mask])
        metrics[name]['macro_balanced_accuracy'] = float(np.mean(
            [row['balanced_accuracy'] for row in by_model[name].values()
             if row['balanced_accuracy'] is not None]))
        if name == main:
            per_receptor = {r: stats.copy() for r, stats in by_model[name].items()}
            for i, row in enumerate(records):
                row.update({'fold': int(fold_ids[i]), 'fold_group': str(groups[i]), 'score': float(scores[i]),
                            'cutoff': float(thresholds[i]), 'predicted_agonist': bool(decisions[i]),
                            'correct': bool(y[i] == decisions[i])})
            if selective:
                by_receptor = {}
                for r in sorted(set(receptors)):
                    mask = receptors == r
                    by_receptor[r] = collect_stats(y[mask], strong[mask], scores[mask], local_decisions[mask])
                overall = collect_stats(y, strong, scores, local_decisions)
                overall['macro_balanced_accuracy'] = float(np.mean([
                    row['balanced_accuracy'] for row in by_receptor.values()
                    if row['balanced_accuracy'] is not None]))
                selective_report = {'overall': overall, 'per_receptor': by_receptor,
                                    'cutoffs_by_fold': trained_cutoffs}
                for i, row in enumerate(records):
                    row.update({'selective_cutoff': float(local_thresholds[i]),
                                'selective_call': bool(local_decisions[i])})
                print('selective_cutoffs', overall, flush=True)
        for i, row in enumerate(records):
            row[f'{name}_call'] = bool(decisions[i])
        print(name, metrics[name]['sensitivity_priority'], flush=True)

    blend = 'blended_pocket_and_chemistry'
    blended = (held_out_scores[main] + held_out_scores[chemistry]) / 2
    blend_cutoffs = np.empty(len(y))
    for i, test in enumerate(outer):
        train = np.setdiff1d(all_rows, test)
        estimates = (inner_scores[main][i] + inner_scores[chemistry][i]) / 2
        blend_cutoffs[test] = decision_cutoff(estimates, y[train], strong[train])
    blend_calls = blended >= blend_cutoffs
    metrics[blend] = {'sensitivity_priority': collect_stats(y, strong, blended, blend_calls),
                      'fixed_half': collect_stats(y, strong, blended, blended >= .5)}
    by_model[blend] = {}
    for name in sorted(set(receptors)):
        mask = receptors == name
        by_model[blend][name] = collect_stats(y[mask], strong[mask], blended[mask], blend_calls[mask])
    metrics[blend]['macro_balanced_accuracy'] = float(np.mean([
        row['balanced_accuracy'] for row in by_model[blend].values() if row['balanced_accuracy'] is not None]))
    for i, row in enumerate(records):
        row.update({f'{blend}_score': float(blended[i]), f'{blend}_cutoff': float(blend_cutoffs[i]),
                    f'{blend}_call': bool(blend_calls[i])})
    print(blend, metrics[blend]['sensitivity_priority'], flush=True)

    for receptor, result in per_receptor.items():
        result['excluded'] = sum(row['receptor'] == receptor for row in data['excluded'])
        result['ignored'] = sum(row['receptor'] == receptor for row in data['ignored'])
    report = {'against': 'Curated empirical codes', 'receptors': len(per_receptor), 'primary': main,
              'estimator': 'Histogram gradient boosting' if boosted else 'Regularized logistic regression',
              'validation': 'Five outer chemical-cluster folds, with nested cutoff calibration. All receptors for each held-out cluster stay in the same fold.',
              'cutoff_rule': 'Maximize balanced accuracy with at least 90% recall on moderate to very strong agonists in inner folds.',
              'chemical_clusters': len(set(groups)), 'always_nonagonist_accuracy': float((~y).mean()),
              'overall': metrics, 'per_receptor': per_receptor, 'per_receptor_by_model': by_model,
              'excluded': data['excluded'],
              'ignored_counts': dict(Counter(row['code'] for row in data['ignored'])), 'predictions': records}
    if selective:
        report['selective_calibration'] = selective_report
        with (output / f'{prefix}selective_per_receptor.csv').open('w', newline='') as file:
            by_receptor = selective_report['per_receptor']
            writer = csv.DictWriter(file, ['receptor', *next(iter(by_receptor.values()))])
            writer.writeheader()
            writer.writerows({'receptor': name, **stats} for name, stats in by_receptor.items())
    write_text(output / f'{prefix}accuracy.json', json.dumps(report, indent=2, allow_nan=False) + '\n')
    with (output / f'{prefix}per_receptor.csv').open('w', newline='') as file:
        writer = csv.DictWriter(file, ['receptor', *next(iter(per_receptor.values()))])
        writer.writeheader()
        writer.writerows({'receptor': r, **v} for r, v in per_receptor.items())
    with (output / f'{prefix}per_receptor_by_model.csv').open('w', newline='') as file:
        writer = csv.DictWriter(file, ['model', 'receptor', *next(iter(by_model['chemistry_and_assay_neighbours'].values()))])
        writer.writeheader()
        writer.writerows({'model': name, 'receptor': r, **v} for name, columns in by_model.items()
                         for r, v in columns.items())
    with (output / f'{prefix}predictions.csv').open('w', newline='') as file:
        writer = csv.DictWriter(file, list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=REPO)
    parser.add_argument('--panel', type=Path, default=Path(__file__).with_name('empirical_cohort.json'),
                        help='Frozen receptor panel')
    parser.add_argument('--output', type=Path, required=True)
    method = parser.add_mutually_exclusive_group()
    method.add_argument('--boosted', action='store_true')
    method.add_argument('--placement', action='store_true')
    parser.add_argument('--selective', action='store_true', help='Test eligible receptor-specific cutoffs')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    load_receptors(args.root)
    if not (args.output / 'features.json').is_file():
        features(args.root, json.loads(args.panel.read_text()), args.output)
    output = placement_features(args.root, args.output) if args.placement else args.output
    validate(output, args.boosted, args.selective)


if __name__ == '__main__':
    main()
