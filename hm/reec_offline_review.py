#!/usr/bin/env python3
"""Review a frozen benchmark without running models or docks."""
import argparse
import collections
import csv
import hashlib
import itertools
import json
import math
from functools import lru_cache
from pathlib import Path
import re
import statistics

from modeling_backend import pir_rows
from reec_baseline import atoms, pocket_distance, CODES
from reec_dock_panel import parse_dock
from reec_pose_checks import check_pose, read_pose
from rdkit import Chem
import reec_review


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def metrics(text, code, saved):
    parsed = parse_dock(text)
    accepted = (code == 0 and parsed['poses'] > 0 and not parsed['disqualifications']
                and not parsed['nonfinite_energy'] and saved == parsed['poses'])
    return dict(parsed, diagnostic_first_energy=parsed['first_energy'],
                first_energy=parsed['first_energy'] if accepted else None,
                best_energy=parsed['best_energy'] if accepted else None,
                saved_poses=saved, pose_count_agrees=saved == parsed['poses'],
                operational_pass=code == 0 and parsed['operational_pass'] and saved == parsed['poses'])


def median(values):
    return statistics.median(values) if values else None


@lru_cache(maxsize=256)
def heavy_bonds(path):
    molecule = Chem.SDMolSupplier(str(path), removeHs=False)[0]
    if molecule is None:
        raise ValueError('Cannot parse a frozen ligand SDF')
    coordinates = molecule.GetConformer()
    bonds = []
    for bond in molecule.GetBonds():
        a, b = bond.GetBeginAtom(), bond.GetEndAtom()
        if min(a.GetAtomicNum(), b.GetAtomicNum()) <= 1:
            continue
        first, second = a.GetIdx(), b.GetIdx()
        distance = (coordinates.GetAtomPosition(first)-coordinates.GetAtomPosition(second)).Length()
        bonds.append((f'{a.GetSymbol()}{first+1}', f'{b.GetSymbol()}{second+1}', distance))
    return bonds


def ligand_geometry(path, sdf_files):
    _, ligand, _ = read_pose(path)
    possibilities = []
    for sdf in sdf_files:
        bonds = heavy_bonds(sdf)
        if any(a not in ligand or b not in ligand for a, b, _ in bonds):
            continue
        errors = [abs(math.dist(ligand[a]['point'],ligand[b]['point'])-distance) for a,b,distance in bonds]
        possibilities.append({'sdf':str(sdf), 'heavy_bonds':len(bonds),
                              'max_bond_change_angstrom':max(errors,default=0.)})
    if not possibilities:
        raise ValueError('Saved ligand atom labels do not match a frozen input form')
    return min(possibilities, key=lambda value:value['max_bond_change_angstrom'])


def paired(rows):
    groups = collections.defaultdict(dict)
    for row in rows:
        groups[row['receptor'], row['seed']][row['condition']] = row
    output = []
    for (receptor, seed), conditions in sorted(groups.items()):
        off, on = conditions[0], conditions[64]
        delta = on['first_energy']-off['first_energy'] if off['first_energy'] is not None and on['first_energy'] is not None else None
        output.append({'receptor': receptor, 'ligand': off['ligand'], 'seed': seed,
                       'same_native_job': off['job_id'] == on['job_id'],
                       'off_exit': off['exit_code'], 'on_exit': on['exit_code'],
                       'off_poses': off['poses'], 'on_poses': on['poses'],
                       'off_pass': off['operational_pass'], 'on_pass': on['operational_pass'],
                       'off_first_energy': off['first_energy'], 'on_first_energy': on['first_energy'],
                       'delta_on_minus_off': delta,
                       'both_operational_pass': off['operational_pass'] and on['operational_pass']})
    return output


def reference_coordinates(recipe, name):
    rows = pir_rows(recipe['alignment'])
    description, row = rows[name]
    target = rows[recipe['receptor']][1]
    path = Path(next(value.split('=', 1)[1] for value in recipe['templates'] if value.split('=', 1)[0] == name))
    fields = description.split(':')
    start = int(fields[2]) if fields[2].strip() not in ('FIRST', '') else -100000
    chain = fields[3].strip() or ' '
    records = [line for line in path.read_text().splitlines()
               if line.startswith('ATOM  ') and line[21] == chain and line[16] in (' ', 'A')
               and int(line[22:26]) >= start]
    numbers = list(dict.fromkeys(int(line[22:26]) for line in records if line[12:16].strip() == 'CA'))
    sequence = ''.join(CODES[line[17:20]] for line in records if line[12:16].strip() == 'CA')
    if sequence != row.replace('-', ''):
        raise ValueError('Experimental reference differs from its frozen alignment')
    mapping, target_no, cursor = {}, 0, 0
    for donor, amino in itertools.zip_longest(row, target, fillvalue='-'):
        if amino != '-':
            target_no += 1
        if donor != '-':
            number = numbers[cursor]
            cursor += 1
            if amino != '-':
                mapping[number] = target_no
    return {(mapping[int(line[22:26])], line[12:16].strip()):
            [float(line[i:i+8]) for i in (30,38,46)] for line in records
            if int(line[22:26]) in mapping and line[12:16].strip() in ('N','CA','C','O')}


def write_csv(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        writer.writerows(rows)


def review(root, output):
    manifest = json.loads((root / 'jobs.json').read_text())
    execution = json.loads((root / 'results.json').read_text())
    models = json.loads((root / 'results/docking-models/manifest.json').read_text())
    output.mkdir(parents=True, exist_ok=True)
    rows, jobs, sites, ligand_checks = [], [], [], []
    for job in manifest['jobs']:
        folder = root / 'jobs' / job['id']
        result = execution[job['id']]
        if result != json.loads((folder / 'result.json').read_text()):
            raise ValueError('Job execution checkpoints disagree')
        for key, path in [('config_sha256', folder / 'job.config'), ('dock_sha256', folder / 'result.dock')]:
            if result.get(key) and digest(path) != result[key]:
                raise ValueError('Frozen job checksum differs')
        poses = sorted(folder.glob('pose*.pdb'), key=lambda path: int(re.search(r'pose(\d+)', path.name)[1]))
        text = (folder / 'result.dock').read_text() if (folder / 'result.dock').exists() else ''
        parsed = metrics(text, result['exit_code'], len(poses))
        base = {'job_id': job['id'], 'receptor': job['receptor'], 'ligand': job['ligand'],
                'seed': job['clock_seed'], 'exit_code': result['exit_code'], **parsed,
                'rejection_diagnostics':re.findall(r'^Reasons for candidate pose disqualification: (.*)', text, re.M),
                'wall_seconds':result['wall_seconds'], 'active_seconds':result['active_seconds'],
                'cooling_seconds':result['cooling_seconds'], 'max_temperature_c':result['max_temperature_c']}
        jobs.append(base)
        if parsed['first_energy'] is not None:
            alias = job['aliases'][0]
            for rank, pose in enumerate(poses, 1):
                sdfs = [root / path for path in alias['sdf_files']]
                identity = {'job_id':job['id'], 'receptor':job['receptor'], 'ligand':job['ligand'],
                            'seed':job['clock_seed'], 'rank':rank, 'pose':str(pose)}
                ligand_checks.append(dict(identity, **ligand_geometry(pose,sdfs)))
                if job['receptor'] in ('OR2T11','OR52E8'):
                    sites.append(dict(identity, **check_pose(pose,job['receptor'],sdfs)))
        for alias in job['aliases']:
            rows.append(dict(base, panel=alias['panel'], condition=alias['condition'], sdf_files=alias['sdf_files']))
    full = [row for row in rows if row['panel'] == 'full-panel']
    top = [row for row in rows if row['panel'] == 'top-panel']
    if len(full) != 34 or len(top) != 60 or len(jobs) != 66:
        raise ValueError('Benchmark condition accounting differs from the frozen protocol')
    pairs = paired(top)
    receptor_summary = []
    for receptor in sorted(models['cases']):
        comparisons = [row for row in pairs if row['receptor'] == receptor]
        complete = [row for row in comparisons if row['delta_on_minus_off'] is not None]
        both_pass = [row for row in comparisons if row['both_operational_pass']]
        receptor_summary.append({'receptor': receptor, 'identical_models':models['cases'][receptor]['identical_models'],
            'off_passes':sum(row['off_pass'] for row in comparisons), 'on_passes':sum(row['on_pass'] for row in comparisons),
            'off_pose_counts':[row['off_poses'] for row in comparisons], 'on_pose_counts':[row['on_poses'] for row in comparisons],
            'accepted_pose_pairs':len(complete), 'median_delta_with_accepted_poses':median([row['delta_on_minus_off'] for row in complete]),
            'both_pass_pairs':len(both_pass), 'median_delta_both_pass':median([row['delta_on_minus_off'] for row in both_pass]),
            'lower_on_seeds':sum(row['delta_on_minus_off'] < 0 for row in complete),
            'higher_on_seeds':sum(row['delta_on_minus_off'] > 0 for row in complete)})
    model_rows = []
    for receptor, case in models['cases'].items():
        for condition, selected in case['selected'].items():
            path = Path(selected['model'])
            if digest(path) != selected['model_sha256']:
                raise ValueError('Selected model checksum differs')
            geometry = reec_review.inspect(path)
            report = json.loads(Path(selected['candidate']+'.json').read_text())
            model_rows.append({'receptor':receptor,'condition':int(condition),'geometry_valid':geometry['valid'],
                'geometry_failures':geometry['failures'],'recorded_severe_clashes':selected['sterics']['severe_clashes'],
                'primary_template':report['primary_template'],'template_count':len(report['template_weighting']['templates']),
                'released_residues':report['released_template_residues'],'model':str(path)})
    or5 = models['cases']['OR5V1']
    reference = reference_coordinates(or5['recipe'], '9lkb')
    covered = {residue for residue, name in reference if name == 'CA'}
    length = len(pir_rows(or5['recipe']['alignment'])['OR5V1'][1].replace('-', ''))
    gaps = set(range(1,length+1))-covered
    protected = {residue for residue in covered if all(abs(residue-gap)>=4 for gap in gaps)}
    fidelity = {}
    for condition, selected in or5['selected'].items():
        coordinates = atoms(Path(selected['model']))
        fidelity[condition] = {'covered_ca':pocket_distance(reference,coordinates,covered,{'CA'}),
                               'protected_backbone':pocket_distance(reference,coordinates,protected,{'N','CA','C','O'})}
    panel = []
    for receptor in sorted({row['receptor'] for row in full}):
        cases = [row for row in full if row['receptor']==receptor]
        panel.append({'receptor':receptor,'cases':len(cases), 'operational_passes':sum(row['operational_pass'] for row in cases),
                      'cases_with_accepted_poses':sum(row['first_energy'] is not None for row in cases),
                      'timeouts':sum(row['exit_code']=='timeout' for row in cases)})
    summary = {'root':str(root),'unique_jobs':len(jobs),'logical_conditions':len(rows),
        'exit_codes':dict(collections.Counter(str(row['exit_code']) for row in jobs)),
        'unique_operational_passes':sum(row['operational_pass'] for row in jobs),'saved_poses':sum(row['saved_poses'] for row in jobs),
        'reported_accepted_poses':sum(row['poses'] for row in jobs if row['exit_code']==0),
        'jobs_with_accepted_poses':sum(row['first_energy'] is not None for row in jobs),
        'pose_count_mismatches':[row['job_id'] for row in jobs if not row['pose_count_agrees']],
        'max_temperature_c':max(row['max_temperature_c'] for row in jobs if row['max_temperature_c'] is not None),
        'summed_wall_seconds':sum(row['wall_seconds'] for row in jobs),
        'summed_active_seconds':sum(row['active_seconds'] for row in jobs),
        'full_panel_passes':sum(row['operational_pass'] for row in full),'full_panel':panel,'top_comparison':receptor_summary,
        'or5v1_template_fidelity':fidelity,'or5v1_covered_residues':len(covered),'or5v1_protected_residues':len(protected),
        'model_geometry_all_valid':all(row['geometry_valid'] for row in model_rows),
        'model_recorded_clashes_all_zero':all(row['recorded_severe_clashes']==0 for row in model_rows)}
    summary['ligand_geometry'] = {'poses_checked':len(ligand_checks),
        'max_heavy_bond_change_angstrom':max(row['max_bond_change_angstrom'] for row in ligand_checks),
        'poses_over_exploratory_0_2_angstrom':sum(row['max_bond_change_angstrom']>.2 for row in ligand_checks)}
    for name, value in [('summary',summary),('jobs',jobs),('conditions',rows),('poses',sites),
                        ('ligand-geometry',ligand_checks),('models',model_rows)]:
        (output / f'{name}.json').write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
    write_csv(output/'full-panel.csv',[{key:row[key] for key in
        ('receptor','ligand','exit_code','poses','saved_poses','first_energy','diagnostic_first_energy','operational_pass','job_id')} for row in full])
    write_csv(output/'paired-seeds.csv',pairs)
    write_csv(output/'models.csv',model_rows)
    return summary


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    print(json.dumps(review(args.root.resolve(),args.output.resolve()),indent=2))
