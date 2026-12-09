#!/usr/bin/env python3
"""Prepare and execute affected docking cases in a frozen remote workspace."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

from reec_thermal import run_guarded

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepare-index', type=int)
    args = parser.parse_args()
    protocol = json.loads((ROOT / 'affected-protocol.json').read_text())
    if args.prepare_index is not None:
        from reec_dock_panel import prepare_case
        case = protocol['cases'][args.prepare_index]
        model = str(ROOT / 'results/frozen-models' / f'{case["receptor"]}.pdb')
        prepared = prepare_case(ROOT, case, 0, model, 'affected-panel')
        (ROOT / 'results' / f'prepared-{args.prepare_index}.json').write_text(json.dumps(prepared, indent=2)+'\n')
        return
    phases = []
    status = ROOT / 'preparation-status.json'

    def execute(command, name, timeout=1800):
        phase = {'phase': name, 'status': 'running'}
        phases.append(phase)
        status.write_text(json.dumps(phases, indent=2)+'\n')
        with (ROOT / f'{name}.log').open('w') as log:
            result = run_guarded(command, cwd=ROOT, environment=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'),
                                 log=log, temperature_log=ROOT / f'{name}.temperature.jsonl',
                                 timeout=timeout, pause_at=71, resume_below=66)
        phase.update(result, status='complete' if result['exit_code']==0 else 'error')
        status.write_text(json.dumps(phases, indent=2)+'\n')
        if result['exit_code'] != 0:
            raise RuntimeError(f'Phase failed: {name}')

    for name in ('bin','obj','tmp','out','output','coupled','jobs','results'):
        (ROOT / name).mkdir(exist_ok=True)
    execute(['make','-j2','bin/aromadock','bin/ic','bin/cavity_search','test/moiety_test'], 'native-build')
    execute(['gcc','-shared','-fPIC','-O2','test/reec_baseline_clock.c','-ldl','-o','bin/baseline_clock.so'], 'clock-build')
    jobs = []
    for index, case in enumerate(protocol['cases']):
        execute([sys.executable, str(Path(__file__).resolve()), '--prepare-index', str(index)], f'prepare-{index}', 1200)
        prepared = json.loads((ROOT / 'results' / f'prepared-{index}.json').read_text())
        base = Path(prepared['config']).read_text().splitlines()
        frozen = {prepared['model']: digest(prepared['model'])}
        for item in prepared['sdfs']:
            frozen[item['path']] = digest(item['path'])
        seeds = protocol['clock_seeds'] if case['top'] else protocol['clock_seeds'][:1]
        for seed in seeds:
            identifier = hashlib.sha256(json.dumps({'case':case,'inputs':frozen,'base':base},sort_keys=True).encode()).hexdigest()+'-'+str(seed)
            folder = ROOT / 'jobs' / identifier
            folder.mkdir(exist_ok=True)
            lines = [line for line in base if line.split() and line.split()[0] not in
                     ('OUT','OUTPDB','POSE','ITERS','ITER','THREADS','THREAD','T','RETRY','PROGRESS')]
            lines.extend(['POSE 10','ITERS 50','THREADS 1','RETRY 0',f'OUT {folder / "result.dock"}',
                          f'OUTPDB 10 {folder}/pose%o.pdb'])
            (folder / 'job.config').write_text('\n'.join(lines)+'\n')
            jobs.append({'id':identifier,'receptor':case['receptor'],'ligand':case['ligand'],
                         'clock_seed':seed,'input_sha256':frozen,'aliases':[{'panel':'affected-panel','case':case}]})
        (ROOT / 'jobs.json').write_text(json.dumps({'remote_root':str(ROOT),'jobs':jobs,'protocol':protocol},indent=2)+'\n')
    assert len(jobs)==protocol['expected_jobs']
    (ROOT / 'build.json').write_text(json.dumps({'host':os.uname().nodename,'engine_sha256':digest(ROOT/'bin/aromadock'),
                                                'phases':phases},indent=2)+'\n')
    print(f'Preparation complete: {len(jobs)} docks; starting five workers',flush=True)
    os.execv(sys.executable,[sys.executable,'-u',str(ROOT/'hm/reec_remote_runner.py'),'--root',str(ROOT),
                            '--workers','5','--pause-at','71','--resume-below','66'])


if __name__ == '__main__':
    main()
