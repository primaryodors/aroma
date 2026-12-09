#!/usr/bin/env python3
"""A retained rejected-ensemble replay and matched optimizer-restart pilot."""
import argparse
import collections
import hashlib
import json
import os
from pathlib import Path
import statistics
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from reec_review import inspect,inspect_sterics
from reec_thermal import run_guarded


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(output):
    output.mkdir(parents=True,exist_ok=False)
    retained=ROOT/'tmp/OR1B1-engine-oxnlx5fj'
    prior=json.loads((retained/'result.pdb.json').read_text())
    templates=ROOT/'tmp/reec-baseline-2026-11-08-weighted-v1/results/recipes/OR1B1/weighted-inputs'
    inputs=[retained/'protein.ali',retained/'receptor.contacts']
    template_args=[]
    for item in prior['template_weighting']['templates']:
        path=templates/f'{item["id"]}.pdb';inputs.append(path)
        template_args.extend(['--template',f'{item["id"]}={path}'])
    hashes={str(p):digest(p) for p in inputs}
    canonical={str(p):digest(p) for p in (ROOT/'pdbs').glob('*/*.pdb')}
    report={'scope':'One retained rejected OR1B1 ensemble; native coordinates only',
            'settings':{'seed':0,'models':10,'iterations':3000,'fallback_iterations':600,'annealing':0},
            'input_sha256':hashes,'source_sha256':digest(ROOT/'src/reec.cpp'),'engine_sha256':digest(ROOT/'bin/reec'),'runs':{}}
    for mode in ('baseline','lbfgs','cg'):
        folder=output/mode;folder.mkdir()
        command=[str(ROOT/'bin/reec'),'--alignment',str(retained/'protein.ali'),'--target','OR1B1',
                 '--contacts',str(retained/'receptor.contacts'),'--output',str(folder/'result.pdb'),
                 '--candidate-prefix',str(folder/'candidate'),'--iterations','3000','--models','10','--seed','0',
                 '--anneal-steps','0','--clash-scale','1',*template_args]
        if mode!='baseline':command.extend(['--fallback-iterations','600','--fallback-method',mode])
        print('Starting',mode,flush=True)
        with (folder/'engine.log').open('w') as log:
            execution=run_guarded(command,cwd=ROOT,environment=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'),
                                  log=log,temperature_log=folder/'temperature.jsonl',timeout=900,pause_at=71,resume_below=66)
        if execution['exit_code'] not in (0,2):raise RuntimeError(f'Unexpected exit: {folder}')
        rows=[]
        for index in range(10):
            path=folder/f'candidate.{index}.pdb';native=json.loads(Path(str(path)+'.json').read_text())
            old=json.loads((retained/f'candidate.{index}.pdb.json').read_text())
            row={'index':index,'valid':native['valid'],'start_signature':native['start_signature'],
                 'historical_start_matches':native['start_signature']==old['start_signature'],
                 'score':native['final_energy'],'severe_clashes':native['severe_clashes'],
                 'minimizations':native['minimizations'],'fallback':native['fallback'],
                 'energy_evaluations':native['energy_evaluations'],'accepted':False}
            if native['valid']:
                row['accepted']=inspect(path)['valid'] and inspect_sterics(path)['severe_clashes']==0
            rows.append(row)
        run={'execution':execution,'command':command,'candidates':rows,
             'accepted':sum(r['accepted'] for r in rows),'fallback_eligible':sum(r['fallback']['eligible'] for r in rows),
             'median_score':statistics.median(r['score'] for r in rows),
             'severe_clashes':sum(r['severe_clashes'] for r in rows),
             'energy_evaluations':sum(r['energy_evaluations'] for r in rows),
             'stop_reasons':dict(collections.Counter(s['reason'] for r in rows for s in r['minimizations']))}
        report['runs'][mode]=run
        (output/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    baseline=report['runs']['baseline']['candidates']
    assert all(all(r['start_signature']==b['start_signature'] for r,b in zip(run['candidates'],baseline)) for run in report['runs'].values())
    assert all(digest(p)==h for p,h in hashes.items())
    assert all(digest(p)==h for p,h in canonical.items())
    report['canonical_models_unchanged']=True
    (output/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({mode:{k:v for k,v in r.items() if k not in ('candidates','command')} for mode,r in report['runs'].items()},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    run(parser.parse_args().output.resolve())
