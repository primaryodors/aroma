#!/usr/bin/env python3
"""Offline analysis of the corrected affected-case docking rerun."""
import argparse
import collections
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import statistics

from rdkit import Chem
from reec_offline_review import metrics, ligand_geometry
from reec_pose_checks import check_pose, read_pose, angle


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def analyze(root, output, historical):
    output.mkdir(parents=True, exist_ok=False)
    jobs = json.loads((root/'jobs.json').read_text())['jobs']
    results = json.loads((root/'results.json').read_text())
    engine_hash = digest(root/'bin/aromadock')
    old = {(r['receptor'],r['ligand']):r for r in csv.DictReader(historical.open())}
    rows, poses = [], []
    inputs = {}
    for job in jobs:
        folder = root/'jobs'/job['id']
        execution = results[job['id']]
        assert execution['engine_sha256'] == engine_hash
        text = (folder/'result.dock').read_text()
        assert digest(folder/'job.config') == execution['config_sha256']
        assert digest(folder/'result.dock') == execution['dock_sha256']
        for path,value in job['input_sha256'].items():
            assert digest(path)==value
            inputs[path]=value
        config = (folder/'job.config').read_text()
        sdfs = [Path(line.split(maxsplit=1)[1]) for line in config.splitlines()
                if line.split() and line.split()[0] in ('LIG','ISO','FORM')]
        files = sorted(folder.glob('pose*.pdb'),key=lambda p:int(re.search(r'pose(\d+)',p.name)[1]))
        parsed = metrics(text,execution['exit_code'],len(files))
        row = {'receptor':job['receptor'],'ligand':job['ligand'],'seed':job['clock_seed'],
               'job_id':job['id'],**parsed,'pose_files':len(files),
               'top':job['aliases'][0]['case']['top']}
        sections = {int(section.splitlines()[0]):section for section in re.split(r'(?m)^Pose: ',text)[1:]}
        for path in files:
            number=int(re.search(r'pose(\d+)',path.name)[1])
            section=sections[number].split('Original PDB:',1)[0]
            entry={'receptor':job['receptor'],'ligand':job['ligand'],'seed':job['clock_seed'],
                   'pose_number':number,'job_id':job['id'],**check_pose(path,job['receptor'],sdfs),
                   'geometry':ligand_geometry(path,sdfs),
                   'reported_worst_clash':float(re.search(r'(?m)^Worst atom clash: (\S+)',section)[1])}
            protein,ligand,metals=read_pose(path)
            if job['receptor']=='TAAR5' and job['ligand']=='trimethylamine':
                entry['asp114_nitrogen_distance']=min(math.dist(ligand['N1']['point'],protein[114,a]['point']) for a in ('OD1','OD2'))
            if job['receptor']=='TAAR5' and job['ligand']=='N-methylpiperidine':
                entry['ring_c2_c3_angstrom']=math.dist(ligand['C2']['point'],ligand['C3']['point'])
                molecule=Chem.SDMolSupplier(str(Path(entry['geometry']['sdf'])),removeHs=False)[0]
                reference=molecule.GetConformer()
                changes=[]
                for center in molecule.GetAtoms():
                    for a,b in itertools.combinations(center.GetNeighbors(),2):
                        ids=[a.GetIdx(),center.GetIdx(),b.GetIdx()]
                        labels=[f'{molecule.GetAtomWithIdx(i).GetSymbol()}{i+1}' for i in ids]
                        if not all(label in ligand for label in labels):continue
                        changes.append(abs(angle(*[ligand[label]['point'] for label in labels])-angle(*[tuple(reference.GetAtomPosition(i)) for i in ids])))
                entry['max_angle_change_degrees']=max(changes,default=0.)
            poses.append(entry)
        selected=[p for p in poses if p['job_id']==job['id']]
        row['max_ligand_bond_change']=max(p['geometry']['max_bond_change_angstrom'] for p in selected)
        if job['receptor']=='OR2T11':
            row['copper_coordination_poses']=sum(p['copper']['coordination_pass'] for p in selected)
            row['copper_ligand_contact_poses']=sum(p['copper']['coordination_pass'] and p['copper'].get('ligand_copper_contact',False) for p in selected)
        if job['receptor']=='OR52E8':
            row['asn208_contact_poses']=sum(p['asn208']['contact_pass'] for p in selected)
            row['asn208_hbond_poses']=sum(p['asn208']['hydrogen_bond_pass'] for p in selected)
            row['asn208_hbond_ranks']=[p['pose_number'] for p in selected if p['asn208']['hydrogen_bond_pass']]
        rows.append(row)
    primary=[r for r in rows if r['seed']==1770000000]
    historical_comparison=[]
    for r in primary:
        previous=old.get((r['receptor'],r['ligand']))
        if previous:
            historical_comparison.append({'receptor':r['receptor'],'ligand':r['ligand'],
                'old_poses':int(previous['poses']),'new_poses':r['poses'],
                'old_first_energy':float(previous['first_energy']) if previous['first_energy'] else None,
                'new_first_energy':r['first_energy'],'old_pass':previous['operational_pass']=='True',
                'new_pass':r['operational_pass']})
    replicated=[]
    for receptor in sorted({r['receptor'] for r in rows}):
        selected=sorted([r for r in rows if r['receptor']==receptor and r['top']],key=lambda r:r['seed'])
        replicated.append({'receptor':receptor,'ligand':selected[0]['ligand'],
            'poses':[r['poses'] for r in selected], 'first_energies':[r['first_energy'] for r in selected],
            'operational_passes':sum(r['operational_pass'] for r in selected),
            'median_first_energy':statistics.median(r['first_energy'] for r in selected)})
    report={'execution':{'jobs':len(rows),'all_exit_zero':all(results[r['job_id']]['exit_code']==0 for r in rows),
             'accepted_poses':sum(r['poses'] for r in rows),'all_pose_counts_match':all(r['pose_count_agrees'] for r in rows),
             'operational_passes':sum(r['operational_pass'] for r in rows)},
            'primary_cases':primary,'replicated_top_cases':replicated,'historical_comparison':historical_comparison,
            'historical_subset_old_passes':sum(r['old_pass'] for r in historical_comparison),
            'historical_subset_new_passes':sum(r['new_pass'] for r in historical_comparison),
            'max_ligand_bond_change':max(r['max_ligand_bond_change'] for r in rows),
            'operational_rule':'At least four accepted poses, negative first score, finite energies, no disqualification, matching saved-pose count, exit zero',
            'primary_case_passes':sum(r['operational_pass'] for r in primary),
            'input_sha256':inputs,'limitations':['Multiple engine, model, and preparation changes prevent single-cause attribution',
               'Only the primary seed matches the historical panel; extra seeds differ',
               'These results do not replace the historical full-panel denominator',
               'Native score is not calibrated affinity; ranking remains unchanged']}
    (output/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    (output/'poses.json').write_text(json.dumps(poses,indent=2)+'\n')
    (output/'jobs.json').write_text(json.dumps(rows,indent=2)+'\n')
    (output/'analysis-provenance.json').write_text(json.dumps({
        'script_sha256':digest(__file__),'engine_sha256':engine_hash,
        'historical_csv_sha256':digest(historical),'jobs_sha256':digest(root/'jobs.json'),
        'results_sha256':digest(root/'results.json')},indent=2)+'\n')
    fields=['receptor','ligand','seed','poses','first_energy','operational_pass','max_ligand_bond_change',
            'copper_coordination_poses','copper_ligand_contact_poses','asn208_contact_poses','asn208_hbond_poses','asn208_hbond_ranks']
    with (output/'jobs.csv').open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(rows)
    print(json.dumps({k:v for k,v in report.items() if k!='input_sha256'},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--historical',type=Path,default=Path('tmp/reec-offline-review-2026-11-09/full-panel.csv'))
    args=parser.parse_args();analyze(args.root.resolve(),args.output.resolve(),args.historical)
