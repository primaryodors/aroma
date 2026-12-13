#!/usr/bin/env python3
"""Measure simultaneous ligand contacts to distinct receptor pocket regions."""
import argparse
from itertools import combinations
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from md_geometry import OUTPUT, coords, pdb_model, write_text
from or3a1_md import MOUNT, coordinates_for_grompp
from or3a1_trajectory import read_solute_frames


CUTOFFS = (4.0, 4.5, 5.0)
BACKBONE = {b'N', b'CA', b'C', b'O', b'OXT'}
POCKET_HELICES = ('TM3', 'TM5', 'TM6', 'TM7')
POLAR_DONORS = {'Asn158': (158, b'ND2', (b'HD21', b'HD22')),
                'Asn281': (281, b'ND2', (b'HD21', b'HD22')),
                'Tyr255': (255, b'OH', (b'HH',)), 'Tyr262': (262, b'OH', (b'HH',))}


def regions(model_file):
    boundaries = {f'TM{helix}': (int(first), int(last)) for helix, first, last in
                  re.findall(r'^REMARK 650 HELIX TMR([1-7])\s+(\d+)\s+(\d+)', model_file.read_text(), re.M)}
    if len(boundaries) != 7:
        raise ValueError(f'Transmembrane boundaries unavailable in {model_file}')
    boundaries['ECL2'] = (boundaries['TM4'][1] + 1, boundaries['TM5'][0] - 1)
    return boundaries


def frame_distances(frames):
    times, distances = [], []
    protein_keys = sorted(frames[0][1])
    ligand_keys = sorted(frames[0][2])
    if not ligand_keys:
        raise ValueError('Trajectory contains no ligand')
    for time, receptor, ligand, box in frames:
        apo = coords(receptor, protein_keys)
        pose = coords(ligand, ligand_keys)
        delta = pose[:, None, :] - apo[None, :, :]
        if box is not None:
            delta -= np.round(delta / box) * box
        distances.append(np.sqrt(np.sum(delta**2, axis=2)))
        times.append(time)
    return times, protein_keys, ligand_keys, np.array(distances)


def masks(keys, boundaries):
    return {name: [index for index, key in enumerate(keys) if start <= key[0] <= end]
            for name, (start, end) in boundaries.items()}


def pair_mask(first, second, minimum):
    return ((first.sum(axis=1) >= minimum) & (second.sum(axis=1) >= minimum)
            & ((first | second).sum(axis=1) > minimum))


def contact_metrics(distances, groups, names, cutoff):
    atom_contacts = {name: (distances[:, :, indices] <= cutoff).any(axis=2)
                     for name, indices in groups.items()}
    helix = {name: {'frames': int(contact.any(axis=1).sum()),
                    'median_ligand_atoms': float(np.median(contact.sum(axis=1))),
                    'mean_fraction_ligand_atoms': float(contact.mean()),
                    'median_closest_angstrom': float(np.median(distances[:, :, groups[name]].min(axis=(1, 2))))}
             for name, contact in atom_contacts.items()}
    pairs = {}
    for a, b in combinations(names, 2):
        first, second = atom_contacts[a], atom_contacts[b]
        pairs[f'{a}–{b}'] = {'separate_ligand_atoms': int(pair_mask(first, second, 1).sum()),
                              'two_atoms_on_both_sides': int(pair_mask(first, second, 2).sum())}
    broad = np.stack([atom_contacts[name] for name in POCKET_HELICES], axis=1).any(axis=2)
    return {'regions': helix, 'bridge_frames': pairs,
            'four_pocket_helices_at_once': int(broad.all(axis=1).sum()),
            'three_or_more_pocket_helices_at_once': int((broad.sum(axis=1) >= 3).sum()),
            'any_pocket_region': int(np.stack([atom_contacts[name].any(axis=1) for name in names]).any(axis=0).sum())}


def summarize(frames, boundaries, sequence):
    times, keys, ligand, distances = frame_distances(frames)
    names = (*POCKET_HELICES, 'ECL2')
    all_atoms = masks(keys, boundaries)
    side = {name: [index for index in indices if keys[index][1] not in BACKBONE]
            for name, indices in all_atoms.items()}
    result = {'frames': len(times), 'time_ps': [times[0], times[-1]], 'ligand_heavy_atoms': len(ligand),
              'all_heavy_atom_contacts': {f'{cutoff:.1f}': contact_metrics(distances, all_atoms, names, cutoff)
                                          for cutoff in CUTOFFS},
              'side_chain_contacts': {f'{cutoff:.1f}': contact_metrics(distances, side, names, cutoff)
                                      for cutoff in CUTOFFS}}
    residue_keys = {}
    for index, (number, name) in enumerate(keys):
        if name not in BACKBONE:
            residue_keys.setdefault(number, []).append(index)
    residues = []
    for region, (start, end) in boundaries.items():
        for number in range(start, end + 1):
            if number not in residue_keys:
                continue
            separation = distances[:, :, residue_keys[number]].min(axis=(1, 2))
            count = int((separation <= 4.5).sum())
            if count:
                residues.append({'region': region, 'residue': f'{sequence[number-1]}{number}', 'frames': count,
                                 'median_closest_angstrom': float(np.median(separation))})
    result['residue_contacts_4.5_angstrom'] = sorted(residues, key=lambda row: -row['frames'])
    fraction = (distances <= 4.5).any(axis=2).mean(axis=1)
    result['median_fraction_ligand_atoms_contacting_full_receptor'] = float(np.median(fraction))
    result['median_atom_pairs_per_ligand_atom'] = float(np.median((distances <= 4.5).sum(axis=(1, 2)) / len(ligand)))
    return result


def polar_contacts(frames):
    """Check selected protein donor to ligand oxygen contacts with explicit hydrogens."""
    threshold = np.cos(np.deg2rad(150))
    data = {name: [] for name in POLAR_DONORS}
    for _, protein, ligand, box in frames:
        oxygens = [point for point, element in ligand.values() if element == 'O']

        def displacement(p, q):
            d = np.subtract(p, q)
            return d - np.round(d / box) * box if box is not None else d

        for name, (residue, donor, hydrogens) in POLAR_DONORS.items():
            source = protein[residue, donor][0]
            distances = [float(np.linalg.norm(displacement(oxygen, source))) for oxygen in oxygens]
            hit = False
            for oxygen, distance in zip(oxygens, distances):
                if distance > 3.5:
                    continue
                for h in hydrogens:
                    if (residue, h) not in protein:
                        continue
                    hydrogen = protein[residue, h][0]
                    u, v = displacement(source, hydrogen), displacement(oxygen, hydrogen)
                    cosine = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
                    hit |= bool(cosine <= threshold)
            data[name].append((hit, min(distances)))
    result = {name: {'frames_meeting_distance_and_angle': sum(hit for hit, _ in rows),
                     'median_donor_to_oxygen_angstrom': float(np.median([dist for _, dist in rows]))}
              for name, rows in data.items()}
    result['simultaneous_Asn158_and_Asn281_frames'] = sum(a[0] and b[0] for a, b in zip(data['Asn158'], data['Asn281']))
    return result


def energy_groups(work, boundaries, path):
    names = ('Ligand', *boundaries, 'ProteinOther', 'Environment')
    by_residue = {n: name for name, (lo, hi) in boundaries.items() for n in range(lo, hi + 1)}
    maximum = max(int(line[22:26]) for line in (work / 'receptor.pdb').read_text().splitlines()
                  if line.startswith('ATOM  '))
    groups = {name: [] for name in names}
    atoms = (work / 'start.gro').read_text().splitlines()[2:-1]
    for number, line in enumerate(atoms, 1):
        residue = int(line[:5])
        if line[5:10].strip() == 'LIG':
            group = 'Ligand'
        elif residue <= maximum:
            group = by_residue.get(residue, 'ProteinOther')
        else:
            group = 'Environment'
        groups[group].append(number)
    groups['System'] = list(range(1, len(atoms) + 1))
    with path.open('w') as stream:
        for name, indices in groups.items():
            stream.write(f'[ {name} ]\n')
            for offset in range(0, len(indices), 16):
                stream.write(' '.join(map(str, indices[offset:offset+16])) + '\n')
    return names


def run_gmx(directory, args, selections=None):
    threads = '2' if args[0] == 'mdrun' else '1'
    result = subprocess.run(['gmx', *map(str, args)], cwd=directory, input=selections, text=True, capture_output=True,
                            env={**os.environ, 'OMP_NUM_THREADS': threads})
    if result.returncode:
        raise RuntimeError(result.stderr)


def interaction_energies(work, boundaries):
    """Re-evaluate the emitted frames using the original topology and energy groups."""
    with TemporaryDirectory(prefix='or3a1-energy-') as directory:
        path = Path(directory)
        groups = energy_groups(work, boundaries, path / 'groups.ndx')
        mdp = (work / 'pilot.mdp').read_text()
        mdp = re.sub(r'^nst(calcenergy|energy)\s*=.*$', r'nst\1 = 1', mdp, flags=re.M)
        (path / 'rerun.mdp').write_text(mdp + '\nenergygrps = ' + ' '.join(groups) + '\n')
        coordinates = coordinates_for_grompp(work / 'npt.gro')
        run_gmx(path, ['grompp', '-f', 'rerun.mdp', '-p', work / 'topol.top', '-c', coordinates,
                       '-n', 'groups.ndx', '-o', 'rerun.tpr'])
        run_gmx(path, ['mdrun', '-s', 'rerun.tpr', '-rerun', work / 'pilot.xtc', '-deffnm', 'rerun',
                       '-ntmpi', '1', '-ntomp', '2', '-pin', 'off'])
        energies = [f'{kind}:Ligand-{group}' for group in groups[1:-1] for kind in ('Coul-SR', 'LJ-SR')]
        run_gmx(path, ['energy', '-f', 'rerun.edr', '-o', 'energies.xvg'], '\n'.join(energies + ['0']) + '\n')
        rows = (path / 'energies.xvg').read_text().splitlines()
    legends = {name: int(index) + 1 for index, name in
               re.findall(r'^@\s+s(\d+)\s+legend\s+"([^"]+)"', '\n'.join(rows), re.M)}
    samples = np.array([list(map(float, row.split())) for row in rows if row and not row.startswith(('#', '@'))])
    pairs = {}
    for group in groups[1:-1]:
        coulomb = samples[:, legends[f'Coul-SR:Ligand-{group}']]
        dispersion = samples[:, legends[f'LJ-SR:Ligand-{group}']]
        pairs[group] = coulomb + dispersion
    pairs['Protein'] = np.stack(list(pairs.values())).sum(axis=0)
    return {'frames': len(samples), 'short_range_coulomb_and_LJ_kj_mol': {
        group: {'median': float(np.median(values)), 'mean': float(np.mean(values))} for group, values in pairs.items()}}


def analyze(work, boundaries, sequence, energy=False, polar=True):
    path = work / 'pilot.solute.pdb'
    result = summarize(read_solute_frames(path), boundaries, sequence)
    if polar:
        result['polar_contacts'] = polar_contacts(read_solute_frames(path, include_hydrogens=True))
    if energy:
        result['interaction_energies'] = interaction_energies(work, boundaries)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, default=OUTPUT / 'or3a1_md')
    parser.add_argument('--root', type=Path, default=MOUNT)
    parser.add_argument('--energy', action='store_true', help='Re-evaluate short-range GROMACS energy terms by region')
    args = parser.parse_args()
    boundaries = regions(pdb_model(args.root, 'OR3A1', 'active'))
    sequence = ''.join(json.loads((args.root / 'data/receptor.json').read_text())['OR3A1']['sequence'].split())
    result = {name: analyze((args.run / f'active_{name}').resolve(), boundaries, sequence, args.energy)
              for name in ('helional', 'heptanal', 'antagonist')}
    result['residue_ranges'] = boundaries
    write_text(args.run / 'helix_bridge_results.json', json.dumps(result, indent=2, allow_nan=False) + '\n')
    for name in ('helional', 'heptanal', 'antagonist'):
        one = result[name]['side_chain_contacts']['4.5']
        print(name, {key: value for key, value in one['bridge_frames'].items()}, flush=True)


if __name__ == '__main__':
    main()
