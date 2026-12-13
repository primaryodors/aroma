#!/usr/bin/env python3
"""Report OR7D4 reference-receptor assay provenance alongside curated labels."""
import argparse
from collections import Counter
import json
from pathlib import Path


def audit(published, pairs):
    legacy = []
    positive = []
    for pair in published['pairs']:
        receptor = pair['receptor']
        if receptor['name'] != 'OR7D4' or receptor.get('variant'):
            continue
        ligand = pair['ligand']['name']
        for observation in pair['observations']:
            if observation.get('classification') not in {'agonist', 'partial_agonist'}:
                continue
            item = {'ligand': ligand, **observation}
            if observation.get('basis') == 'legacy_annotation':
                legacy.append(item)
            else:
                positive.append(item)
    curated = {name: row['receptors']['OR7D4'] for name, row in pairs['odorants'].items()
               if 'OR7D4' in row.get('receptors', {})}
    return {'legacy_annotations': legacy, 'source_observations': positive,
            'curated_counts': Counter(row['classification'] for row in curated.values()),
            'curated_pairs': curated}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--published', type=Path, default=Path('data/published.json'))
    parser.add_argument('--pairs', type=Path, default=Path('data/pairs.json'))
    args = parser.parse_args()
    print(json.dumps(audit(json.loads(args.published.read_text()), json.loads(args.pairs.read_text())),
                     indent=2))


if __name__ == '__main__':
    main()
