#!/usr/bin/env python3
"""Bounded backbone pilot with matched iteration caps and measured actual cost."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import statistics
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))

from data import protutils as pu
from reec_baseline import atoms, pocket_distance, reference_atoms, reference_accuracy
from reec_review import inspect, inspect_sterics
from reec_pose_checks import read_pose, check_pose
from reec_thermal import run_guarded

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(output):
    output.mkdir(parents=True,exist_ok=False)
    pu.load_prots()
    protected={str(p):digest(p) for p in (ROOT/'pdbs').glob('*/*.pdb')}
    summary={'protocol':{'iterations':6000,'seeds':[0,1],'models':3,'annealing':0,'backbone_steps':4,'angle_degrees':3,
                         'cost':'Equal optimizer iteration caps; actual energy evaluations and active time recorded'},'cases':{},
             'engine_sha256':digest(ROOT/'bin/reec'),'source_sha256':digest(ROOT/'src/reec.cpp')}
    def save():
        (output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    holdout=ROOT/'tmp/reec-baseline-taar1-holdout-2026-11-08'
    prior=json.loads((holdout/'summary.json').read_text())['cases']['TAAR1']
    taar_command=next(r['command'] for r in prior['runs'] if r['anneal_steps']==0)
    reference,reference_meta=reference_atoms('TAAR1','8jln')
    inputs=output/'OR52E8-inputs';inputs.mkdir()
    source=ROOT/'pdbs/OR52/OR52E8.active.pdb'
    template=inputs/'template.pdb';template.write_bytes(source.read_bytes())
    seq=pu.prots['OR52E8']['sequence']
    alignment=inputs/'protein.ali'
    alignment.write_text(f'>P1;source\nstructure:source:FIRST:A:LAST:A::::\n{seq}*\n>P1;OR52E8\nsequence:OR52E8::::::::\n{seq}*\n')
    contacts=[]
    for c in json.loads(Path(str(source)+'.json').read_text())['contacts']:
        if c['kind']=='disulfide':contacts.append(f'disulfide {c["res1"]} {c["res2"]}')
        else:
            mode,weight=('hard',100) if c['hard'] else ('soft',10)
            contacts.append(f'contact {mode} {c["res1"]} {c["atom1"]} {c["res2"]} {c["atom2"]} {c["min"]} {c["max"]} {weight}')
    contact_file=inputs/'contacts.txt';contact_file.write_text('\n'.join(contacts)+'\n')
    affected=ROOT/'tmp/reec-affected-2026-11-09'
    job=next(j for j in json.loads((affected/'jobs.json').read_text())['jobs'] if j['receptor']=='OR52E8'
             and j['ligand']=='3-hydroxy-3-methyl heptanoic acid' and j['clock_seed']==1770000000)
    pose=affected/'jobs'/job['id']/'pose1.pdb'
    environment=inputs/'ligand.pdb'
    environment.write_text('\n'.join(line[:22]+' 999'+line[26:] for line in pose.read_text().splitlines()
                                      if line.startswith('HETATM') and line[17:20].strip()=='LIG')+'\nEND\n')
    sdfs=[Path(line.split(maxsplit=1)[1]) for line in (affected/'jobs'/job['id']/'job.config').read_text().splitlines()
          if line.split() and line.split()[0] in ('LIG','ISO','FORM')]
    or52_command=[str(ROOT/'bin/reec'),'--alignment',str(alignment),'--target','OR52E8','--template',f'source={template}',
                  '--contacts',str(contact_file),'--environment',str(environment),'--environment-hydrogens',
                  '--output','unused','--candidate-prefix','unused','--iterations','6000','--models','3','--seed','0','--anneal-steps','0']
    for case_index,(name,base,region,pocket,ref) in enumerate([
        ('TAAR1',taar_command,'191:201',prior['pocket_residues'],reference),
        ('OR52E8',or52_command,'204:212',sorted({int(n) for bw in pu.bsrs if (n:=pu.resno_from_bw('OR52E8',bw))}),None)]):
        case={'range':region,'runs':[],'reference':reference_meta if ref else None,
              'scope':'Held-out structural evaluation' if ref else 'Fixed-ligand pocket geometry without a new Asn208 restraint'}
        paths=[Path(base[base.index('--alignment')+1])]
        paths += [Path(base[i+1].split('=',1)[-1]) for i,value in enumerate(base) if value=='--template']
        if name=='OR52E8':paths += [environment,contact_file]
        case['input_sha256']={str(p):digest(p) for p in paths}
        summary['cases'][name]=case
        for seed in (0,1):
            order=('control','sampled') if (seed+case_index)%2==0 else ('sampled','control')
            for mode in order:
                folder=output/name/f'{mode}-seed-{seed}';folder.mkdir(parents=True)
                command=base.copy();command[0]=str(ROOT/'bin/reec')
                for option,value in [('--iterations','6000'),('--seed',str(seed)),('--output',str(folder/'result.pdb')),
                                     ('--candidate-prefix',str(folder/'candidate'))]:command[command.index(option)+1]=value
                if mode=='sampled':command += ['--backbone-steps','4','--backbone-range',region,'--backbone-angle','3']
                print(name,mode,seed,flush=True)
                with (folder/'engine.log').open('w') as log:
                    execution=run_guarded(command,cwd=ROOT,environment=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'),
                                          log=log,temperature_log=folder/'temperature.jsonl',timeout=600,pause_at=71,resume_below=66)
                if execution['exit_code'] not in (0,2):raise RuntimeError(f'Execution failed in {folder}')
                result={'mode':mode,'seed':seed,'execution':execution,'command':command,'candidates':[]}
                for index in range(3):
                    path=folder/f'candidate.{index}.pdb';report=json.loads(Path(str(path)+'.json').read_text())
                    row={'index':index,'native_valid':report['valid'],'sampling':report['backbone_sampling'],
                         'final_score':report['final_energy'],
                         'energy_evaluations':report['energy_evaluations'],'accepted':False}
                    if report['valid']:
                        geometry=inspect(path);sterics=inspect_sterics(path)
                        row.update(geometry_valid=geometry['valid'],severe_clashes=sterics['severe_clashes'])
                        row['accepted']=geometry['valid'] and sterics['severe_clashes']==0
                        if row['accepted']:
                            row['model']=str(path)
                            if ref:row['accuracy']=reference_accuracy(ref,atoms(path),pocket)
                            else:
                                check=check_pose(path,'OR52E8',sdfs)
                                row['asn208']=check['asn208']
                                _,actual,_=read_pose(path);_,fixed,_=read_pose(environment)
                                assert actual.keys()==fixed.keys()
                                assert all(actual[k]['point']==fixed[k]['point'] for k in fixed)
                    result['candidates'].append(row)
                case['runs'].append(result);save()
        case['metrics']={}
        for mode in ('control','sampled'):
            runs=[r for r in case['runs'] if r['mode']==mode]
            candidates=[c for r in runs for c in r['candidates']];accepted=[c for c in candidates if c['accepted']]
            models=[atoms(Path(c['model'])) for c in accepted]
            diversity=[pocket_distance(models[a],models[b],pocket)['rmsd_angstrom'] for a in range(len(models)) for b in range(a)]
            metrics={'accepted':len(accepted),'total':len(candidates),'median_active_batch_seconds':statistics.median(r['execution']['active_seconds'] for r in runs),
                     'energy_evaluations':sum(c['energy_evaluations'] for c in candidates),
                     'median_score':statistics.median(c['final_score'] for c in accepted) if accepted else None,
                     'valid_proposals':sum(c['sampling']['valid_proposals'] for c in candidates),
                     'accepted_proposals':sum(c['sampling']['accepted'] for c in candidates),
                     'median_pocket_diversity':statistics.median(diversity) if diversity else None}
            if ref and accepted:metrics['median_accuracy']={key:statistics.median(c['accuracy'][key]['rmsd_angstrom'] for c in accepted) for key in ('whole_ca','pocket_backbone','pocket_heavy')}
            if not ref:metrics['hydroxy_contact_models']=sum(c['asn208']['contact_pass'] for c in accepted)
            case['metrics'][mode]=metrics
        assert all(digest(p)==h for p,h in case['input_sha256'].items());save()
    assert all(digest(p)==h for p,h in protected.items())
    summary['canonical_models_unchanged']=True;save()
    print(json.dumps({name:case['metrics'] for name,case in summary['cases'].items()},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    run(parser.parse_args().output.resolve())
