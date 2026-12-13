"""Metrics and grouped validation for standalone empirical receptor screens."""
from collections import Counter

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata


def auc(labels, scores):
    positives = sum(labels)
    negatives = len(labels) - positives
    if not positives or not negatives:
        return None
    ranks = rankdata(scores)
    return float((sum(rank for rank, active in zip(ranks, labels) if active)
                  - positives * (positives + 1) / 2) / (positives * negatives))


def chemical_fingerprints(odorants):
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fingerprints, connectivity = {}, {}
    for oid, odor in odorants.items():
        smiles = odor.get('smiles')
        if not smiles:
            continue
        # AROMA's suffix selects stereochemical flips. Fingerprints here use
        # connectivity and keep all stereoisomers in the same holdout group.
        molecule = Chem.MolFromSmiles(smiles.split('|', 1)[0])
        if molecule is None:
            continue
        connectivity[oid] = Chem.MolToSmiles(molecule, isomericSmiles=False)
        fingerprints[oid] = generator.GetFingerprint(molecule)
    return fingerprints, connectivity


def chemical_groups(pairs, fingerprints, connectivity):
    """Keep stereoisomers and near analogues together across held-out folds."""
    ids = sorted({p['odor_id'] for p in pairs if p['odor_id'] in fingerprints})
    parents = {oid: oid for oid in ids}

    def root(oid):
        while oid != parents[oid]:
            oid = parents[oid]
        return oid

    for i, oid in enumerate(ids):
        subsequent = ids[i+1:]
        similarity = DataStructs.BulkTanimotoSimilarity(
            fingerprints[oid], [fingerprints[other] for other in subsequent])
        for other, sim in zip(subsequent, similarity):
            if sim >= .70 or connectivity[oid] == connectivity[other]:
                parents[root(other)] = root(oid)
    return {oid: root(oid) for oid in ids}


def group_folds(groups, y):
    members = {}
    for i, group in enumerate(groups):
        members.setdefault(group, []).append(i)
    ordered = sorted(members.items(), key=lambda item: (-int(sum(1-y[i] for i in item[1])),
                                                          -len(item[1]), item[0]))
    folds = [[] for _ in range(5)]
    positive_counts = [0] * len(folds)
    negative_counts = [0] * len(folds)
    positive = max(1, sum(y))
    negative = max(1, len(y)-sum(y))
    for _, items in ordered:
        add_pos = sum(y[i] for i in items)
        add_neg = len(items) - add_pos

        def imbalance(index):
            pos = positive_counts[index]
            neg = negative_counts[index]
            return (add_pos*(2*pos+add_pos)/positive**2
                    + add_neg*(2*neg+add_neg)/negative**2, len(folds[index]))

        destination = min(range(len(folds)), key=imbalance)
        folds[destination].extend(items)
        positive_counts[destination] += add_pos
        negative_counts[destination] += add_neg
    return folds


def ridge_probability(train_x, train_y, weights, test_x):
    valid = np.isfinite(train_x)
    valid_cols = valid.any(axis=0)
    tr, te = train_x[:, valid_cols], test_x[:, valid_cols]
    fill = np.nanmedian(tr, axis=0)
    tr = np.where(np.isfinite(tr), tr, fill)
    te = np.where(np.isfinite(te), te, fill)
    center = tr.mean(axis=0)
    spread = np.maximum(tr.std(axis=0), 1e-8)
    tr = (tr-center)/spread
    te = (te-center)/spread
    tr = np.column_stack((np.ones(len(tr)), tr))
    te = np.column_stack((np.ones(len(te)), te))

    def objective(w):
        linear = tr @ w
        value = np.average(np.logaddexp(0, linear) - train_y*linear, weights=weights)
        grad = tr.T @ (weights*(expit(linear)-train_y))/weights.sum()
        value += .1*np.sum(w[1:]**2)/2
        grad[1:] += .1*w[1:]
        return value, grad

    fit = minimize(objective, np.zeros(tr.shape[1]), jac=True, method='L-BFGS-B')
    if not fit.success:
        raise RuntimeError(f'Ridge fit failed: {fit.message}')
    return expit(te @ fit.x)


def weighted_prediction(matrix, labels, costs, train, test):
    known = labels[train]
    positives = known.sum()
    negatives = len(known)-positives
    weights = costs[train] / np.where(known == 1, positives, negatives)
    return ridge_probability(matrix[train], known, weights, matrix[test])


def collect_stats(y, strong, scores, calls):
    tp = int(np.sum(y & calls))
    tn = int(np.sum(~y & ~calls))
    fp = int(np.sum(~y & calls))
    fn = int(np.sum(y & ~calls))
    sensitivity = tp / (tp + fn) if tp + fn else None
    specificity = tn / (tn + fp) if tn + fp else None
    return {'n': len(y), 'positive': tp + fn, 'negative': tn + fp,
            'accuracy': (tp + tn) / len(y), 'balanced_accuracy': (sensitivity + specificity) / 2
            if sensitivity is not None and specificity is not None else None,
            'recall': sensitivity, 'specificity': specificity,
            'precision': tp / (tp + fp) if tp + fp else None, 'auc': auc(y.tolist(), scores),
            'strong_misses': int(np.sum(strong & ~calls)), 'strong_total': int(np.sum(strong)),
            'tp': tp, 'tn': tn, 'fp': fp, 'fn': fn}


def decision_cutoff(scores, y, strong):
    candidates = np.unique(scores)
    if not len(candidates) or not y.any() or y.all():
        return 0.5
    calls = scores[:, None] >= candidates
    balanced = (calls[y].mean(axis=0) + (~calls[~y]).mean(axis=0)) / 2
    if strong.any():
        allowable = calls[strong].mean(axis=0) >= 0.90
        balanced = np.where(allowable, balanced, -1)
    return float(candidates[np.argmax(balanced)])
