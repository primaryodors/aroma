#!/usr/bin/env python3
"""Read membrane trajectories and compare pocket and interface observables."""
import argparse
import json
from pathlib import Path
import re
import subprocess

import numpy as np
from scipy.spatial.distance import cdist

from md_geometry import CORE, OUTPUT, aligned, atoms, coords, load_receptors, move, pdb_model, protutils, residue_keys, write_text
from or3a1_md import MOUNT, RECEPTOR


INTERFACE = (('3.50', '6.34'), ('5.64', '6.34'), ('3.50', '7.53'))
POCKET = ('3.33', '3.36', '5.39', '5.43', '6.48', '6.55', '7.41', '45.52')
TRANSMEMBRANE = tuple(f'{helix}.{residue}' for helix in range(1, 8) for residue in range(39, 62))


def index_file(work):
    items = {'receptor': [], 'solute': []}
    max_residue = max(int(line[22:26]) for line in (work / 'receptor.pdb').read_text().splitlines()
                      if line.startswith('ATOM  '))
    all_atoms = (work / 'start.gro').read_text().splitlines()[2:-1]
    for index, atom in enumerate(all_atoms, 1):
        if int(atom[:5]) <= max_residue:
            items['receptor'].append(index)
        if int(atom[:5]) <= max_residue or atom[5:10].strip() == 'LIG':
            items['solute'].append(index)
    path = work / 'report.ndx'
    with path.open('w') as stream:
        for key, values in items.items():
            stream.write(f'[ {key} ]\n')
            for index in range(0, len(values), 16):
                stream.write(' '.join(map(str, values[index:index+16])) + '\n')
    return path.name


def trajectory_frames(work, phase):
    path = index_file(work)
    target = f'{phase}.solute.pdb'
    cmd = ['gmx', 'trjconv', '-f', f'{phase}.xtc', '-s', f'{phase}.tpr', '-n', path,
           '-pbc', 'mol', '-center', '-ur', 'compact', '-o', target]
    with (work / f'{phase}.trajectory.log').open('w') as log:
        subprocess.run(cmd, cwd=work, input='0\n1\n', stdout=log, stderr=subprocess.STDOUT, text=True, check=True)
    return read_solute_frames(work / target)


def read_solute_frames(path, include_hydrogens=False):
    frames = []
    for block in path.read_text().split('ENDMDL'):
        receptor, ligand, box = {}, {}, None
        for line in block.splitlines():
            if line.startswith('CRYST1'):
                box = np.array([float(line[k:k+9]) for k in (6, 15, 24)])
            if not line.startswith(('ATOM  ', 'HETATM')):
                continue
            name = line[12:16].strip()
            element = name.lstrip('0123456789')[0]
            if not include_hydrogens and element == 'H':
                continue
            key = int(line[22:26]), name.encode()
            target = ligand if line[17:20] == 'LIG' else receptor
            target[key] = (tuple(float(line[k:k+8]) for k in (30, 38, 46)), element)
        if receptor:
            time = re.search(r'\bt=\s*([-+\d.]+)', block)
            frames.append((float(time[1]) if time else None, receptor, ligand, box))
    return frames


def median_and_range(values):
    return {'first': float(values[0]), 'last': float(values[-1]), 'median': float(np.median(values)),
            'range': [float(min(values)), float(max(values))]}


def temperature_trace(work, phase):
    target = f'{phase}.temperature.xvg'
    cmd = ['gmx', 'energy', '-f', f'{phase}.edr', '-o', target, '-xvg', 'none']
    with (work / f'{phase}.temperature.log').open('w') as log:
        subprocess.run(cmd, cwd=work, input='Temperature\n0\n', stdout=log, stderr=subprocess.STDOUT,
                       text=True, check=True)
    values = np.loadtxt(work / target).reshape(-1, 2)
    target_match = re.search(r'^ref-t\s*=\s*([.\d]+)', (work / f'{phase}.resolved.mdp').read_text(), re.M)
    return {**median_and_range(values[:, 1]), 'mean': float(values[:, 1].mean()),
            'thermostat_target': float(target_match[1]) if target_match else None}


def initial_coordinates(work):
    lines = (work / 'start.gro').read_text().splitlines()
    max_residue = max(int(line[22:26]) for line in (work / 'receptor.pdb').read_text().splitlines()
                      if line.startswith('ATOM  '))
    receptor, ligand = {}, {}
    for line in lines[2:-1]:
        name = line[10:15].strip()
        number = int(line[:5])
        if name.lstrip('0123456789').startswith('H'):
            continue
        if number <= max_residue:
            target = receptor
        elif line[5:10].strip() == 'LIG':
            target = ligand
        else:
            continue
        key = number, name.encode()
        target[key] = (tuple(float(line[k:k+8]) * 10 for k in (20, 28, 36)), name[0])
    return receptor, ligand


def diagnostics(work, references, phase='pilot', receptor=RECEPTOR):
    frames = trajectory_frames(work, phase)
    if not frames:
        raise ValueError(f'No coordinate frames in {work}')
    anchor = residue_keys(receptor, CORE)
    pocket = residue_keys(receptor, POCKET)
    base = frames[0][1]
    ligand_keys = list(frames[0][2])
    initial_protein, initial_ligand = initial_coordinates(work)
    from_dock = aligned(base, initial_protein, anchor)
    dock_ligand = move(coords(initial_ligand, ligand_keys), from_dock) if ligand_keys else None
    orthosteric_center = None
    helional = work.parent / 'active_helional'
    if receptor == RECEPTOR and ligand_keys and (helional / 'start.gro').is_file():
        helional_protein, helional_ligand = initial_coordinates(helional)
        fit = aligned(base, helional_protein, anchor)
        if fit is not None and helional_ligand:
            orthosteric_center = move(coords(helional_ligand, helional_ligand), fit).mean(axis=0)
    distance_pairs = {f'{p}_to_{q}': residue_keys(receptor, (p, q)) for p, q in INTERFACE}
    shared_ca = [key for key in residue_keys(receptor, TRANSMEMBRANE)
                 if key in base and all(key in model for model in references.values())]
    pocket_residues = {key[0] for key in pocket}
    contact_keys = [key for key in base if key[0] in pocket_residues]
    active_model = references['active']
    pocket_ca = [key for key in pocket if key in active_model]
    model_to_base = aligned(base, active_model, anchor)
    pocket_center = move(coords(active_model, pocket_ca), model_to_base).mean(axis=0) if pocket_ca else None
    tyr648 = protutils.resno_from_bw(receptor, '6.48'), b'OH'
    tyr655 = protutils.resno_from_bw(receptor, '6.55'), b'OH'
    asp4551 = protutils.resno_from_bw(receptor, '45.51')
    acid = [(asp4551, name) for name in (b'OD1', b'OD2') if (asp4551, name) in base]
    coordinates = []
    for time, protein, ligand, box in frames:
        fit = aligned(base, protein, anchor)
        row = {'time_ps': time}
        for name, keys in distance_pairs.items():
            if len(keys) == 2 and all(key in protein for key in keys):
                xyz = coords(protein, keys)
                row[name] = float(np.linalg.norm(xyz[0] - xyz[1]))
        if tyr655 in protein and acid:
            row['Y6.55_to_D45.51'] = float(cdist(coords(protein, [tyr655]), coords(protein, acid)).min())
        for state, model in references.items():
            transform = aligned(model, protein, anchor)
            shift = move(coords(protein, shared_ca), transform) - coords(model, shared_ca)
            row[f'transmembrane_rmsd_to_{state}'] = float(np.sqrt(np.mean(np.sum(shift**2, axis=1))))
        if ligand_keys:
            pose = coords(ligand, ligand_keys)
            site = coords(protein, contact_keys)
            if box is not None:
                pose -= np.round((pose.mean(axis=0) - site.mean(axis=0)) / box) * box
            for label, tyrosine in [('Y6.48', tyr648), ('Y6.55', tyr655)]:
                if tyrosine in protein:
                    row[f'ligand_to_{label}_OH'] = float(cdist(pose, coords(protein, [tyrosine])).min())
            contact = cdist(pose, site) < 4.5
            pose = move(pose, fit)
            if not coordinates:
                first_pose, first_contact = pose, contact
            row['ligand_center_shift'] = float(np.linalg.norm(pose.mean(axis=0) - first_pose.mean(axis=0)))
            row['ligand_rmsd'] = float(np.sqrt(np.mean(np.sum((pose - first_pose)**2, axis=1))))
            row['center_shift_from_dock'] = float(np.linalg.norm(pose.mean(axis=0) - dock_ligand.mean(axis=0)))
            row['pocket_contacts'] = int(contact.sum())
            row['pocket_contacts_per_ligand_atom'] = float(contact.sum() / len(pose))
            row['ligand_fraction_contacting_pocket'] = float(contact.any(axis=1).mean())
            if pocket_center is not None:
                row['center_distance_from_model_pocket'] = float(np.linalg.norm(pose.mean(axis=0) - pocket_center))
            if orthosteric_center is not None:
                row['center_distance_from_helional_site'] = float(np.linalg.norm(pose.mean(axis=0) - orthosteric_center))
            row['initial_contact_fraction'] = float((contact & first_contact).sum() / max(1, first_contact.sum()))
        coordinates.append(row)
    result = {'frames': len(coordinates), 'time_ps': [coordinates[0]['time_ps'], coordinates[-1]['time_ps']],
              'summary': {key: median_and_range([row[key] for row in coordinates])
                          for key in coordinates[0] if key != 'time_ps'}, 'trajectory': coordinates,
              'temperature_kelvin': temperature_trace(work, phase)}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, default=OUTPUT / 'or3a1_md')
    parser.add_argument('--root', type=Path, default=MOUNT)
    parser.add_argument('--receptor', default=RECEPTOR)
    parser.add_argument('--phase', choices=('nvt', 'npt', 'pilot'), default='pilot')
    args = parser.parse_args()
    load_receptors(args.root)
    models = {state: atoms(pdb_model(args.root, args.receptor, state).read_bytes())[0]
              for state in ('active', 'inactive')}
    result = {}
    for work in sorted(args.run.iterdir()):
        if (work / f'{args.phase}.xtc').is_file() and (work / f'{args.phase}.gro').is_file():
            result[work.name] = diagnostics(work, models, args.phase, args.receptor)
    name = 'trajectory_results.json' if args.phase == 'pilot' else f'{args.phase}_equilibration_results.json'
    write_text(args.run / name, json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(json.dumps({key: value['summary'] for key, value in result.items()}, indent=2))


if __name__ == '__main__':
    main()
