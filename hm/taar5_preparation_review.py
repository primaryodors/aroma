#!/usr/bin/env python3
"""Isolated, matched TAAR5 preparation/contact experiment with energy ranking."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sys

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from or52e8_site_scan import ROOT
from reec_dock_panel import parse_dock
from reec_offline_review import ligand_geometry
from reec_pose_checks import read_pose
from reec_review import inspect
from reec_thermal import run_guarded
from data import protutils as pu


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def execute(command, work, name, environment, timeout=300):
    with (work / f'{name}.log').open('w') as stream:
        result = run_guarded([str(v) for v in command], cwd=ROOT, environment=environment,
                             log=stream, temperature_log=work / f'{name}.temperature.jsonl',
                             timeout=timeout, pause_at=67, resume_below=61)
    (work / f'{name}.execution.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


def audit_result(folder, sdf, execution):
    report = folder / 'result.dock'
    if not report.is_file():
        return {'execution': execution, 'accepted_poses': 0, 'complete': False}
    text = report.read_text()
    parsed = parse_dock(text)
    accepted = parsed['poses'] if execution['exit_code'] == 0 else 0
    checks = []
    for number in range(1, accepted+1):
        pose = folder / f'pose{number}.pdb'
        if not pose.is_file():
            continue
        protein, ligand, metals = read_pose(pose)
        amine = ligand.get('N18')
        distances = {}
        if amine:
            import math
            for residue in (114, 176):
                values = [math.dist(amine['point'], atom['point']) for (r, name), atom in protein.items()
                          if r == residue and name in ('OD1', 'OD2', 'OE1', 'OE2')]
                distances[str(residue)] = min(values) if values else None
        checks.append({'pose': number, 'amine_acid_distances': distances,
                       'ligand_geometry': ligand_geometry(pose, [sdf])})
    return {'execution': execution, 'accepted_poses': accepted,
            'complete': execution['exit_code'] == 0,
            'energies': parsed['energies'] if accepted else [],
            'diagnostic_energies': parsed['energies'] if not accepted else [],
            'primary_targets': re.findall(r'^Pri: (.*)', text, re.M),
            'rejections': re.findall(r'^Reasons for candidate pose disqualification: (.*)', text, re.M),
            'pose_checks': checks}


def run(output, attempts, iterations, clock):
    output.mkdir(parents=True, exist_ok=True)
    pu.load_prots()
    source = ROOT / 'pdbs/TAAR/TAAR5.active.pdb'
    ligand_source = ROOT / 'sdf/3-iodo-thyronamine.sdf'
    config_source = ROOT / 'tmp/TAAR5~3-iodo-thyronamine.active.config'
    historical = ROOT / 'out/TAAR/TAAR5/TAAR5~3-iodo-thyronamine.active.dock'
    protected = {str(p): digest(p) for p in (source, ligand_source, config_source, historical)}
    model, sdf = output / 'model.pdb', output / 'ligand.sdf'
    shutil.copyfile(source, model)
    shutil.copyfile(str(source)+'.json', str(model)+'.json')
    shutil.copyfile(ligand_source, sdf)
    shutil.copyfile(config_source, output / 'original.config')
    pu.ensure_bw_metadata('TAAR5', model)
    geometry = inspect(model)
    if not geometry['valid']:
        raise ValueError('The source model fails whole-protein geometry review')
    molecule = Chem.SDMolSupplier(str(sdf), removeHs=False)[0]
    if molecule is None:
        raise ValueError('Cannot parse frozen ligand')
    nitrogen = molecule.GetAtomWithIdx(17)
    assert nitrogen.GetAtomicNum() == 7 and nitrogen.GetFormalCharge() == 1
    assert len(nitrogen.GetNeighbors()) == 4
    manifest = {'protected_input_hashes': protected, 'model_geometry_valid': True,
                'ligand': {'formula': rdMolDescriptors.CalcMolFormula(molecule),
                           'smiles': Chem.MolToSmiles(Chem.RemoveHs(molecule)),
                           'formal_charge': Chem.GetFormalCharge(molecule)},
                'budget': {'attempts': attempts, 'iterations': iterations, 'retry': 0, 'clock': clock},
                'ranking': 'unchanged native energy order', 'arms': {}}
    (output / 'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    environment = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    clock_library = output / 'clock.so'
    build = execute(['gcc', '-shared', '-fPIC', '-O2', ROOT / 'test/reec_baseline_clock.c',
                     '-ldl', '-o', clock_library], output, 'clock-build', environment)
    if build['exit_code'] != 0:
        raise RuntimeError('Clock control did not build')
    environment.update(LD_PRELOAD=str(clock_library), AROMA_BASELINE_TIME=str(clock))
    cavity = output / 'model.cvty'
    options = json.loads((ROOT / 'data/cavopts.json').read_text())
    cavity_run = execute([ROOT / 'bin/cavity_search', '-p', model, '-o', cavity, *options],
                         output, 'cavity', environment)
    if cavity_run['exit_code'] != 0:
        raise RuntimeError('Isolated cavity preparation failed')
    original = config_source.read_text().splitlines()
    remove = ('PROT ', 'LIG ', 'OUT ', 'OUTPDB ', 'POSE ', 'ITERS ', 'RETRY ', 'THREADS ', 'VCVTY ', 'SEARCH ')
    for arm in ('current', 'asp-priority'):
        folder = output / arm
        folder.mkdir(exist_ok=True)
        lines = [line for line in original if not line.startswith(remove) and line != 'PROGRESS']
        if arm == 'asp-priority':
            lines = [line.replace('CEN RES 3.32 ', 'CEN RES D3.32! ') for line in lines]
        lines.extend([f'PROT {model}', f'LIG {sdf}', f'VCVTY {cavity}',
                      f'POSE {attempts}', f'ITERS {iterations}', 'RETRY 0', 'THREADS 1', 'SEARCH BB',
                      f'OUT {folder / "result.dock"}', f'OUTPDB 1 {folder / "pose%o.pdb"}'])
        config = folder / 'run.config'
        config.write_text('\n'.join(lines)+'\n')
        print(f'Running {arm}: {attempts} attempts, {iterations} iterations, fixed clock {clock}', flush=True)
        result = execute([ROOT / 'bin/aromadock', config, '--ns', '-t', '1'], folder,
                         'execution', environment, timeout=360)
        manifest['arms'][arm] = audit_result(folder, sdf, result)
        (output / 'summary.json').write_text(json.dumps(manifest, indent=2)+'\n')
        print(f'{arm}: {manifest["arms"][arm]["accepted_poses"]} accepted poses; exit {result["exit_code"]}', flush=True)
    for path, before in protected.items():
        assert digest(path) == before
    manifest['protected_inputs_unchanged'] = True
    (output / 'summary.json').write_text(json.dumps(manifest, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--attempts', type=int, default=3)
    parser.add_argument('--iterations', type=int, default=50)
    parser.add_argument('--clock', type=int, default=1770000000)
    args = parser.parse_args()
    run(args.output.resolve(), args.attempts, args.iterations, args.clock)
