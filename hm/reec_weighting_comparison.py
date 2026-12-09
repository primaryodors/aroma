#!/usr/bin/env python3
"""Matched retrospective structural controls for the weighting change."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess

from reec_baseline import atoms, reference_accuracy, reference_atoms
from reec_review import inspect, inspect_sterics
from reec_thermal import run_guarded
from data import protutils as pu

ROOT = Path(__file__).resolve().parents[1]
REVISIONS = {'legacy': '13d1c93^', 'weighted': '13d1c93'}
CASES = [('OR51E2', 'or51e2', '8f76'), ('TAAR1', 'taar1', '8jln')]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(output):
    output.mkdir(parents=True, exist_ok=False)
    pu.load_prots()
    environment = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    protected = {str(p): digest(p) for p in (ROOT / 'pdbs').glob('*/*.pdb')}
    summary = {'scope': 'Native-only retrospective structural controls; references excluded from inputs',
               'settings': {'seeds': [0, 1], 'models': 3, 'iterations': 3000, 'annealing': 0},
               'limitations': ['Two receptors do not establish a broad accuracy advantage',
                               'Shared current libraries isolate the historical source change',
                               'Native scores have different objectives and are not compared',
                               'Symmetric atom names are not remapped'],
               'builds': {}, 'cases': {}}

    def save():
        (output / 'summary.json').write_text(json.dumps(summary, indent=2)+'\n')

    def execute(command, folder, label, timeout):
        with (folder / f'{label}.log').open('w') as log:
            result = run_guarded([str(v) for v in command], cwd=ROOT, environment=environment,
                                 log=log, temperature_log=folder / f'{label}.temperature.jsonl',
                                 timeout=timeout, pause_at=67, resume_below=61)
        (folder / f'{label}.execution.json').write_text(json.dumps(result, indent=2)+'\n')
        if result['exit_code'] not in (0, 2):
            raise RuntimeError(f'Execution failed: {folder / label}')
        return result

    objects = [ROOT / 'obj' / f'{name}.o' for name in
               ('misc','point','atom','space','intera','molecule','aminoacid','protein','moiety','conj','progress')]
    for label, revision in REVISIONS.items():
        source = output / f'{label}.cpp'
        source.write_bytes(subprocess.run(['git','show',f'{revision}:src/reec.cpp'], cwd=ROOT,
                                         check=True, capture_output=True).stdout)
        binary = output / label
        execution = execute(['g++', source, '-I', ROOT / 'src', *objects, '-o', binary,
                             '-O1', '-fopenmp', '-std=c++14', '-march=native'], output, f'build-{label}', 600)
        if execution['exit_code'] != 0:
            raise RuntimeError('Historical build failed')
        summary['builds'][label] = {'revision': revision, 'source_sha256': digest(source),
                                    'binary_sha256': digest(binary), 'execution': execution,
                                    'object_sha256': {p.name: digest(p) for p in objects}}
        save()
    for case_index, (receptor, tag, reference_id) in enumerate(CASES):
        prior_root = ROOT / f'tmp/reec-baseline-{tag}-holdout-2026-11-08'
        prior = json.loads((prior_root / 'summary.json').read_text())['cases'][receptor]
        reference, reference_metadata = reference_atoms(receptor, reference_id)
        original_command = next(r['command'] for r in prior['runs'] if r['anneal_steps'] == 0)
        input_paths = [Path(original_command[original_command.index('--alignment')+1])]
        template_args = [original_command[i+1] for i,v in enumerate(original_command) if v == '--template']
        assert reference_id not in [value.split('=',1)[0] for value in template_args]
        input_paths.extend(Path(value.split('=',1)[1]) for value in template_args)
        input_hashes = {str(p): digest(p) for p in input_paths}
        assert reference_metadata['sha256'] not in input_hashes.values()
        case = {'input_sha256': input_hashes, 'reference': reference_metadata, 'runs': []}
        summary['cases'][receptor] = case
        for seed in (0, 1):
            order = ('legacy','weighted') if (case_index+seed)%2 == 0 else ('weighted','legacy')
            for label in order:
                folder = output / receptor / f'{label}-seed-{seed}'
                folder.mkdir(parents=True)
                command = original_command.copy()
                command[0] = str(output / label)
                for option,value in [('--seed',str(seed)),('--output',str(folder/'result.pdb')),
                                     ('--candidate-prefix',str(folder/'candidate'))]:
                    command[command.index(option)+1] = value
                print(f'{receptor} {label} seed {seed}', flush=True)
                execution = execute(command, folder, 'engine', 600)
                result = {'version':label,'seed':seed,'command':command,'execution':execution,'candidates':[]}
                for index in range(3):
                    path = folder / f'candidate.{index}.pdb'
                    report = json.loads(Path(str(path)+'.json').read_text())
                    row = {'index':index,'native_valid':report['valid'],'accepted':False}
                    if report['valid']:
                        geometry = inspect(path)
                        sterics = inspect_sterics(path)
                        row.update(geometry_valid=geometry['valid'],severe_clashes=sterics['severe_clashes'])
                        row['accepted'] = geometry['valid'] and sterics['severe_clashes'] == 0
                        if row['accepted']:
                            row['accuracy'] = reference_accuracy(reference, atoms(path), prior['pocket_residues'])
                    result['candidates'].append(row)
                case['runs'].append(result)
                save()
        case['metrics'] = {}
        for label in REVISIONS:
            candidates = [c for r in case['runs'] if r['version']==label for c in r['candidates']]
            accepted = [c for c in candidates if c['accepted']]
            case['metrics'][label] = {'accepted':len(accepted),'total':len(candidates),
                'median_rmsd_angstrom':{metric:statistics.median(c['accuracy'][metric]['rmsd_angstrom'] for c in accepted)
                                       for metric in ('whole_ca','pocket_backbone','pocket_heavy')} if accepted else {}}
        assert all(digest(p) == value for p,value in input_hashes.items())
        save()
    assert all(digest(p) == value for p,value in protected.items())
    summary['canonical_models_unchanged'] = True
    save()
    print(json.dumps({name:case['metrics'] for name,case in summary['cases'].items()},indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    run(parser.parse_args().output.resolve())
