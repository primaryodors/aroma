#!/usr/bin/env python3
"""Compare dock and membrane observables for assay-matched olfactory receptor pairs."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from itertools import product
import json
from pathlib import Path

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from md_docking import dock_pose, receptor_options
from md_geometry import OUTPUT, atoms, load_receptors, pdb_model, protutils, write_text
from or3a1_bridges import analyze, regions, summarize
from or3a1_md import BODY_TEMPERATURE_K, MOUNT, TOOLS, prepare, stages
from or3a1_panel import score
from or3a1_trajectory import diagnostics, read_solute_frames


ACTIVE_CODES = {'vsa', 'sa', 'ma', 'wa', 'pa', 'a'}
INACTIVE_CODES = {'na', 'ia'}
STRONG_CODES = {'vsa', 'sa', 'ma'}
PRODUCTION_PS = 10


def odorants(root):
    catalog = json.loads((root / 'data/pairs.json').read_text())['odorants']
    sdf_paths = {path.stem.casefold(): path for path in sorted((root / 'sdf').glob('*.sdf'))}
    fingerprints = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    for name, record in sorted(catalog.items()):
        stems = [alias.replace(' ', '_').casefold() for alias in (name, *record.get('aliases', []))]
        reference = Chem.MolFromSmiles((record.get('smiles') or '').split('|', 1)[0])
        if reference is None or not reference.GetNumAtoms():
            continue
        connectivity = Chem.MolToSmiles(reference, isomericSmiles=False)
        for stem in dict.fromkeys(stems):
            sdf = sdf_paths.get(stem)
            if sdf is None:
                continue
            try:
                molecules = Chem.SDMolSupplier(str(sdf))
            except OSError:
                continue
            molecule = molecules[0] if len(molecules) else None
            if molecule is None or not 6 <= molecule.GetNumHeavyAtoms() <= 24:
                continue
            if Chem.GetFormalCharge(molecule) or len(Chem.GetMolFrags(molecule)) > 1:
                continue
            if (Chem.MolToSmiles(molecule, isomericSmiles=False) == connectivity
                    and molecule.HasSubstructMatch(reference, useChirality=True)):
                yield name, sdf, record['receptors'], connectivity, fingerprints.GetFingerprint(molecule)
                break


def ranked_pairs(root):
    observations = defaultdict(lambda: ([], []))
    for name, sdf, labels, connectivity, fingerprint in odorants(root):
        for receptor, label in labels.items():
            code = label['classification']
            if receptor == 'OR3A1' or not receptor.startswith('OR') or receptor not in protutils.prots:
                continue
            if code not in ACTIVE_CODES | INACTIVE_CODES or label.get('conflicting_references'):
                continue
            row = {'ligand': name, 'sdf': str(sdf), 'code': code, 'references': label.get('references', []),
                   'antagonist': bool(label.get('antagonist'))}
            observations[receptor][code in INACTIVE_CODES].append((row, connectivity, fingerprint))

    families = defaultdict(list)
    for receptor, sides in sorted(observations.items()):
        if not all(sides):
            continue
        model = pdb_model(root, receptor, 'active')
        if not model.is_file() or not pdb_model(root, receptor, 'inactive').is_file():
            continue
        try:
            regions(model)
            atoms(model.read_bytes())
        except ValueError:
            continue
        for (active, first_graph, first), (inactive, second_graph, second) in product(*sides):
            if first_graph == second_graph:
                continue
            shared = sorted(set(active['references']) & set(inactive['references']))
            similarity = float(DataStructs.TanimotoSimilarity(first, second))
            priority = (inactive['antagonist'], bool(shared), active['code'] in STRONG_CODES,
                        similarity, inactive['code'] == 'ia')
            entry = {'receptor': receptor, 'model': str(model), 'agonist': active, 'control': inactive,
                     'shared_references': shared, 'morgan_similarity': similarity}
            families[protutils.family_from_protid(receptor)].append((priority, entry))
    for entries in families.values():
        entries.sort(key=lambda item: item[0], reverse=True)
    return families


def select_panel(root, count):
    families = ranked_pairs(root)
    panel, seen, uses = [], set(), Counter()
    ordered_families = sorted(families, key=lambda key: int(key[2:]))
    while len(panel) < count:
        progress = len(panel)
        for family in ordered_families:
            for _, entry in families[family]:
                receptor = entry['receptor']
                ligands = [entry[role]['ligand'] for role in ('agonist', 'control')]
                if receptor in seen or any(uses[name] >= 2 for name in ligands):
                    continue
                seen.add(receptor)
                uses.update(ligands)
                panel.append(entry)
                break
            if len(panel) == count:
                return panel
        if len(panel) == progress:
            raise ValueError(f'Found {len(panel)} eligible receptor pairs for a panel of {count}')
    return panel


def run_dock(entry, role, root, output):
    receptor, model = entry['receptor'], Path(entry['model'])
    print(f'{receptor} {role}: docking', flush=True)
    directory = output / receptor
    row = entry[role]
    options = receptor_options(root, receptor, model)
    pose = dock_pose(model, Path(row['sdf']), directory / f'{role}.receptor-pocket', options)
    sequence = ''.join(protutils.prots[receptor]['sequence'].split())
    contacts = summarize(read_solute_frames(pose), regions(model), sequence)
    return pose, {cutoff: score({'contacts': contacts}, cutoff) for cutoff in ('4.0', '4.5', '5.0')}


def run_md(entry, role, pose, args):
    receptor, model = entry['receptor'], Path(entry['model'])
    row = entry[role]
    work = args.output / receptor / role
    print(f'{receptor} {role}: membrane simulation', flush=True)
    membrane = args.membrane or args.tools / 'reference/input_POPC_128.pdb'
    prepare(row['ligand'], 'active', work, args.tools, membrane, args.root, receptor, pose, Path(row['sdf']))
    stages(work, PRODUCTION_PS, args.threads)
    models = {state: atoms(pdb_model(args.root, receptor, state).read_bytes())[0]
              for state in ('active', 'inactive')}
    sequence = ''.join(protutils.prots[receptor]['sequence'].split())
    trajectory = diagnostics(work, models, receptor=receptor)
    contacts = analyze(work, regions(model), sequence, energy=True, polar=False)
    if trajectory['time_ps'] != [0, PRODUCTION_PS] or trajectory['frames'] != contacts['frames']:
        raise ValueError('Unexpected time or frame count in production')
    values = trajectory['summary']
    energies = contacts['interaction_energies']['short_range_coulomb_and_LJ_kj_mol']
    return {'code': row['code'], 'ligand': row['ligand'], 'frame_count': contacts['frames'],
            'tm7_occupancy': {cutoff: score({'contacts': contacts}, cutoff)
                              for cutoff in ('4.0', '4.5', '5.0')},
            'dock_shift_angstrom': values['center_shift_from_dock']['median'],
            'production_shift_angstrom': values['ligand_center_shift']['median'],
            'pocket_center_distance_angstrom': values['center_distance_from_model_pocket']['median'],
            'tm_rmsd_to_active_angstrom': values['transmembrane_rmsd_to_active']['median'],
            'tm_rmsd_to_inactive_angstrom': values['transmembrane_rmsd_to_inactive']['median'],
            'protein_short_range_kj_mol': energies['Protein']['median'],
            'tm7_short_range_kj_mol': energies['TM7']['median'],
            'temperature_kelvin': trajectory['temperature_kelvin']}


def comparisons(report, panel):
    metrics = {'TM7 bridge occupancy': (('tm7_occupancy', '4.5', 'occupancy'), 1),
               'dock pose retention': (('dock_shift_angstrom',), -1),
               'production pose retention': (('production_shift_angstrom',), -1),
               'distance to model pocket center': (('pocket_center_distance_angstrom',), -1),
               'short-range protein interaction': (('protein_short_range_kj_mol',), -1),
               'short-range TM7 interaction': (('tm7_short_range_kj_mol',), -1),
               'active model similarity': (('tm_rmsd_to_active_angstrom',), -1)}
    outcome = {name: {'agonist': 0, 'control': 0, 'tie': 0} for name in metrics}
    for entry in panel:
        receptor = entry['receptor']
        items = [report['simulations'].get(f'{receptor}/{role}') for role in ('agonist', 'control')]
        if not all(items):
            continue
        for name, (keys, direction) in metrics.items():
            a, b = items
            for key in keys:
                a, b = a[key], b[key]
            diff = (a - b) * direction
            outcome[name]['agonist' if diff > 0 else 'control' if diff < 0 else 'tie'] += 1
    return outcome


def run_panel(panel, args):
    report = {'design': {'production_ps': PRODUCTION_PS, 'thermostat_kelvin': BODY_TEMPERATURE_K,
                         'receptors': len(panel), 'comparison': 'one assay-labelled pair per receptor'},
              'docks': {}, 'simulations': {}, 'failures': {}}
    report_path = args.output / 'results.json'
    if report_path.is_file():
        saved = json.loads(report_path.read_text())
        report['simulations'] = saved['simulations']
    write_text(report_path, json.dumps(report, indent=2) + '\n')
    with ThreadPoolExecutor(max_workers=args.dock_workers) as docking, \
            ThreadPoolExecutor(max_workers=args.md_workers) as dynamics:
        pending = {docking.submit(run_dock, entry, role, args.root, args.output): (entry, role)
                   for entry in panel for role in ('agonist', 'control')}
        simulations = {}
        while pending or simulations:
            completed, _ = wait(set(pending) | set(simulations), return_when=FIRST_COMPLETED)
            for ticket in completed:
                if ticket in pending:
                    entry, role = pending.pop(ticket)
                    key = f'{entry["receptor"]}/{role}'
                    try:
                        pose, contacts = ticket.result()
                        report['docks'][key] = contacts
                        if not args.dock_only and key not in report['simulations']:
                            simulations[dynamics.submit(run_md, entry, role, pose, args)] = key
                    except Exception as error:
                        report['failures'][key] = str(error)
                        print(f'{key}: {error}', flush=True)
                else:
                    key = simulations.pop(ticket)
                    try:
                        report['simulations'][key] = ticket.result()
                        print(f'{key}: analyzed', flush=True)
                    except Exception as error:
                        report['failures'][key] = str(error)
                        print(f'{key}: {error}', flush=True)
            report['matched_comparisons'] = comparisons(report, panel)
            write_text(report_path, json.dumps(report, indent=2, allow_nan=False) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=MOUNT)
    parser.add_argument('--output', type=Path, default=OUTPUT / 'membrane_panel_runs')
    parser.add_argument('--tools', type=Path, default=TOOLS)
    parser.add_argument('--membrane', type=Path)
    parser.add_argument('--receptors', type=int, default=24)
    parser.add_argument('--dock-workers', type=int, choices=(1, 2, 3, 4), default=2)
    parser.add_argument('--md-workers', type=int, choices=(1, 2), default=2)
    parser.add_argument('--threads', type=int, choices=(1, 2), default=1)
    parser.add_argument('--plan-only', action='store_true')
    parser.add_argument('--dock-only', action='store_true')
    args = parser.parse_args()
    args.root = args.root.resolve()
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    load_receptors(args.root)
    path = args.output / 'panel.json'
    if path.is_file():
        panel = json.loads(path.read_text())
        if len(panel) != args.receptors or any(Path(entry['model']) != pdb_model(args.root, entry['receptor'], 'active')
                                              for entry in panel):
            parser.error('existing panel differs from the requested root or count')
    else:
        panel = select_panel(args.root, args.receptors)
        write_text(path, json.dumps(panel, indent=2, allow_nan=False) + '\n')
    if not args.plan_only:
        run_panel(panel, args)


if __name__ == '__main__':
    main()
