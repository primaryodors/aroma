#!/usr/bin/env python3
"""Test TM7 bridges on a second panel of labelled OR3A1 ligands."""
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import subprocess

import numpy as np

from md_geometry import OUTPUT, REPO, atoms, load_receptors, pdb_model, protutils, write_text
from md_docking import dock_pose
from or3a1_bridges import analyze, regions
from or3a1_md import LOCAL_DOCK_LIGANDS, MOUNT, RECEPTOR, BODY_TEMPERATURE_K
from or3a1_trajectory import diagnostics


RUN = OUTPUT / 'or3a1_md'
# Select the four follow-up cases from the assay catalogue before inspecting their simulations.
PANEL = {'lilial': 'sa', 'bourgeonal': 'ia', 'foliaver': 'ma', 'raspberry_ketone': 'na'}
MATCHES = (('lilial', 'bourgeonal'), ('foliaver', 'raspberry_ketone'))
TM7 = ('TM3–TM7', 'TM5–TM7', 'TM6–TM7')
PS = 10


def make_dock(name):
    model = pdb_model(MOUNT, RECEPTOR, 'active')
    cavity = model.with_suffix('.cvty')
    options = ['CEN RES 3.36 4.56! 5.46 6.50! 6.51 6.55 STNQ7.41!', 'SIZE 6.0 7.5 5.5',
               'POSE 3', 'SOFT 1.0 2 3 4 5 6 7', 'NODEL 4.60 45.40', 'NODEL 45.52 5.39',
               'NODEL 7.49 7.55', 'CNTCT 14 175', 'CNTCT 16 175', 'CNTCT 38 78',
               'CNTCT 73 289', 'CNTCT 262 183', 'CNTCT data/OR_ClassII_a.ic', 'FLXR 5.47']
    if cavity.is_file():
        options.append(f'VCVTY {cavity}')
    sdf = MOUNT / 'sdf' / f'{LOCAL_DOCK_LIGANDS[name]}.sdf'
    dock_pose(model, sdf, RUN / 'poses' / f'{name}.active', options)


def run_case(name, models, boundaries, sequence):
    print(f'{name}: docking', flush=True)
    make_dock(name)
    print(f'{name}: membrane simulation', flush=True)
    subprocess.run(['/usr/bin/python3', '-u', '-B', str(OUTPUT / 'or3a1_md.py'), '--condition', name,
                    '--ps', str(PS), '--threads', '2'], cwd=REPO, check=True)
    work = RUN / f'active_{name}'
    trajectory = diagnostics(work, models)
    contacts = analyze(work, boundaries, sequence, energy=True)
    if trajectory['time_ps'] != [0, PS] or contacts['frames'] != trajectory['frames']:
        raise RuntimeError(f'Unexpected trajectory length for {name}')
    return {'classification': PANEL[name], 'trajectory': trajectory, 'contacts': contacts}


def score(result, cutoff):
    frames = result['contacts']['frames']
    bridges = result['contacts']['side_chain_contacts'][cutoff]['bridge_frames']
    counts = {key: bridges[key]['two_atoms_on_both_sides'] for key in TM7}
    return {'counts': counts, 'occupancy': float(np.mean(list(counts.values())) / frames)}


def save_report(cases, failures):
    scores = {name: {cutoff: score(result, cutoff) for cutoff in ('4.0', '4.5', '5.0')}
              for name, result in cases.items()}
    outcome = {'receptor': RECEPTOR, 'panel': PANEL, 'matches': MATCHES, 'production_ps': PS,
               'thermostat_target_kelvin': BODY_TEMPERATURE_K, 'selection_reference': 'https://pubmed.ncbi.nlm.nih.gov/16539658/',
               'primary_metric': 'mean TM7 bridge occupancy with TM3, TM5 and TM6, 4.5 Å side-chain contacts',
               'scores': scores, 'cases': cases, 'failures': failures}
    write_text(RUN / 'standalone_tm7_results.json', json.dumps(outcome, indent=2, allow_nan=False) + '\n')


def main():
    load_receptors(MOUNT)
    models = {state: atoms(pdb_model(MOUNT, RECEPTOR, state).read_bytes())[0]
              for state in ('active', 'inactive')}
    boundaries = regions(pdb_model(MOUNT, RECEPTOR, 'active'))
    sequence = ''.join(protutils.prots[RECEPTOR]['sequence'].split())
    cases, failures = {}, {}
    with ThreadPoolExecutor(max_workers=2) as pool:
        running = {pool.submit(run_case, name, models, boundaries, sequence): name for name in PANEL}
        for ticket in as_completed(running):
            name = running[ticket]
            try:
                cases[name] = ticket.result()
                print(f'{name}: {score(cases[name], "4.5")}', flush=True)
            except Exception as error:
                failures[name] = str(error)
                print(f'{name}: {error}', flush=True)
            save_report(cases, failures)
    if failures:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
