#!/usr/bin/env python3
"""Prepare and run standalone receptor models in an explicit hydrated POPC bilayer."""
import argparse
from decimal import Decimal
import json
import math
import os
from pathlib import Path
import re
import subprocess

import numpy as np
from rdkit import Chem
from scipy.spatial import cKDTree

from md_geometry import CORE, OUTPUT, REPO, aligned, atoms, load_receptors, move, pdb_model, protutils, residue_keys, write_text


RECEPTOR = 'OR3A1'
CONDITIONS = ('apo', 'helional', 'antagonist')
LOCAL_DOCK_LIGANDS = {'antagonist': 'alpha-methyl_cinnamaldehyde', 'heptanal': 'heptanal',
                      'lilial': 'lilial', 'bourgeonal': 'bourgeonal', 'foliaver': 'foliaver',
                      'raspberry_ketone': 'raspberry_ketone'}
TOOLS = Path(os.environ.get('AROMA_MD_TOOLS', '/tmp/aroma-or3a1-md-tools'))
MOUNT = Path(os.environ.get('AROMA_MD_ROOT', REPO))
BOX_HEIGHT = 100.0
BODY_TEMPERATURE_K = 310.15


def command(argv, directory, file, threads=1):
    print(f'{directory.name} {file}', flush=True)
    with (directory / file).open('a') as log:
        subprocess.run([str(arg) for arg in argv], cwd=directory, stdout=log, stderr=subprocess.STDOUT,
                       text=True, check=True, env={**os.environ, 'OPENBLAS_NUM_THREADS': '1',
                                                   'OMP_NUM_THREADS': str(threads)})


def point(line):
    return np.array([float(line[k:k+8]) for k in (30, 38, 46)])


def positioned(line, xyz):
    return line[:30] + ''.join(f'{value:8.3f}' for value in xyz) + line[54:]


def groups(path):
    rows, size, box = [], None, None
    for line in path.read_text().splitlines():
        if line.startswith('CRYST1'):
            box = np.array([float(line[s:s+9]) for s in (6, 15, 24)])
        elif line.startswith(('ATOM  ', 'HETATM')):
            rows.append(line)
        elif line.startswith(('TER', 'END')) and rows:
            if size is None:
                size = []
            size.append(rows)
            rows = []
    if box is None or not size:
        raise ValueError(f'No membrane box in {path}')
    return box, size


def membrane_frame(protein, receptor_id):
    ends = []
    for helix in range(1, 8):
        side = []
        for offsets in ((38, 39, 40), (60, 61, 62)):
            keys = residue_keys(receptor_id, tuple(f'{helix}.{n}' for n in offsets))
            points = [protein[key][0] for key in keys if key in protein]
            if points:
                side.append(np.mean(points, axis=0))
        if len(side) == 2:
            ends.append(side if helix % 2 else side[::-1])
    if len(ends) < 4:
        raise ValueError(f'Too few helix ends to place {receptor_id} in a membrane')
    outside, inside = np.mean(ends, axis=0)
    z_axis = outside - inside
    z_axis /= np.linalg.norm(z_axis)
    x_axis = np.cross([0, 1, 0], z_axis)
    if np.linalg.norm(x_axis) < .1:
        x_axis = np.cross([1, 0, 0], z_axis)
    x_axis /= np.linalg.norm(x_axis)
    basis = np.array([x_axis, np.cross(z_axis, x_axis), z_axis]).T
    return (outside + inside) / 2, basis


def ligand_inputs(receptor, source, sdf, transform, receptor_id):
    dock = source.read_bytes()
    dock_receptor, top = atoms(dock)
    if not top:
        raise ValueError(f'Missing ligand in {source}')
    alignment = aligned(receptor, dock_receptor, residue_keys(receptor_id, CORE))
    molecule = Chem.SDMolSupplier(str(sdf), removeHs=False)[0]
    if molecule is None:
        raise ValueError(f'Could not align dock and SDF for {source}')
    records = sorted((int(line[6:11]), line) for line in dock.decode().splitlines()
                     if line.startswith('HETATM') and line[17:20] == 'LIG')
    expected = [atom.GetSymbol().upper() for atom in molecule.GetAtoms()]
    actual = [line[76:78].strip().upper() for _, line in records]
    if expected != actual:
        raise ValueError(f'Atom order differs between {source} and {sdf}')
    xyz = move(np.array([point(line) for _, line in records]), alignment)
    if not np.isfinite(xyz).all():
        raise ValueError(f'Nonfinite ligand coordinates in {source}')
    origin, basis = transform
    xyz = (xyz - origin) @ basis
    fallback = molecule.GetConformer()
    before = fallback.GetPositions()
    for bond in molecule.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        old = np.linalg.norm(before[i] - before[j])
        new = np.linalg.norm(xyz[i] - xyz[j])
        if abs(old - new) > .35:
            raise ValueError(f'Unexpected bond length {new:.2f} Å for atoms {i+1}, {j+1} in {source}')
    reference = Chem.Mol(molecule)
    for i, atom in enumerate(xyz):
        fallback.SetAtomPosition(i, atom)
    Chem.AssignStereochemistryFrom3D(molecule, replaceExistingTags=True)
    if not molecule.HasSubstructMatch(reference, useChirality=True):
        raise ValueError(f'Ligand stereochemistry differs between {source} and {sdf}')
    return molecule, xyz[np.array(actual) != 'H']


def roundoff_charge(path):
    """Remove the small net charge left by decimal rounding in MOL2 export."""
    lines = path.read_text().splitlines()
    start = lines.index('@<TRIPOS>ATOM') + 1
    end = lines.index('@<TRIPOS>BOND')
    indices = [j for j in range(start, end) if lines[j].strip()]
    charge = {j: Decimal(lines[j].split()[8]) for j in indices}
    residual = sum(charge.values())
    if abs(residual) > Decimal('.01'):
        raise ValueError(f'Neutral ligand has unexpected net charge {residual} in {path}')
    if residual:
        index = max(charge, key=lambda j: abs(charge[j]))
        fields = lines[index].split()
        fields[8] = f'{charge[index] - residual:.6f}'
        lines[index] = ' '.join(fields)
        path.write_text('\n'.join(lines) + '\n')
    return float(residual)


def write_environment(template, receptor_heavy, ligand_heavy, work):
    box, molecules = groups(template)
    lipids = [m for m in molecules if m[0][17:20].strip() == 'PA']
    waters = [m for m in molecules if m[0][17:20].strip() == 'WAT']
    phosphorus = [next(point(line) for line in m if line[76:78].strip() == 'P'
                       or line[12:16].strip().startswith('P')) for m in lipids]
    midplane = float(np.mean(np.array(phosphorus)[:, 2]))
    occupied = np.vstack((receptor_heavy, ligand_heavy))
    occupied_tree = cKDTree(occupied)
    kept_lipids, lipid_xyz = [], []
    for rows, anchor in zip(lipids, phosphorus):
        xyz = np.array([point(line) for line in rows])
        offsets = xyz - anchor
        offsets -= np.round(offsets / box) * box
        anchor[:2] -= np.round(anchor[:2] / box[:2]) * box[:2]
        anchor[2] -= midplane
        xyz = offsets + anchor
        heavy = np.array([not line[12:16].strip().startswith('H') for line in rows])
        if occupied_tree.query(xyz[heavy])[0].min() < 2.25:
            continue
        kept_lipids.append([positioned(line, p) for line, p in zip(rows, xyz)])
        lipid_xyz.extend(xyz[heavy])
    obstacles = cKDTree(np.vstack((occupied, lipid_xyz)))
    kept_water, shifts = [], []
    for rows in waters:
        xyz = np.array([point(line) for line in rows])
        anchor = xyz[0].copy()
        xyz -= np.round((xyz - anchor) / box) * box
        xyz[:, :2] -= np.round(anchor[:2] / box[:2]) * box[:2]
        xyz[:, 2] -= midplane
        xyz[:, 2] -= np.round(xyz[0, 2] / box[2]) * box[2]
        if obstacles.query(xyz[0])[0] >= 2.45:
            kept_water.append((rows, xyz))
        if 23 < abs(xyz[0, 2]) < 38:
            shifted = xyz.copy()
            shifted[:, 2] += math.copysign(15.2, xyz[0, 2])
            if box[2] / 2 < abs(shifted[0, 2]) < BOX_HEIGHT / 2 and obstacles.query(shifted[0])[0] >= 2.45:
                shifts.append((rows, shifted))
    old_waters = cKDTree(np.array([xyz[0] for _, xyz in kept_water]))
    kept_water.extend((rows, xyz) for rows, xyz in shifts if old_waters.query(xyz[0])[0] >= 2.45)
    for name, blocks in [('lipids', kept_lipids), ('water', [[positioned(line, p) for line, p in zip(rows, xyz)]
                                                            for rows, xyz in kept_water])]:
        # TLEaP tracks each lipid's linked PA, PC and OL residues through the TER boundary.
        with (work / f'{name}.pdb').open('w') as stream:
            atom = 1
            for residue, block in enumerate(blocks, 1):
                for line in block:
                    stream.write(line[:6] + f'{atom:5d}' + line[11:22] + f'{residue:4d}' + line[26:] + '\n')
                    atom += 1
                stream.write('TER\n')
            stream.write('END\n')
    return [float(box[0]), float(box[1]), BOX_HEIGHT], len(kept_lipids), len(kept_water)


def prepare(condition, state, work, tools, membrane, root=MOUNT, receptor_id=RECEPTOR, source=None, sdf=None):
    work.mkdir(parents=True, exist_ok=True)
    prepared = (work / 'start.gro').is_file() and (work / 'topol.top').is_file()
    if prepared and condition == 'apo':
        return
    model = pdb_model(root, receptor_id, state)
    raw = model.read_bytes()
    receptor = atoms(raw)[0]
    origin, basis = membrane_frame(receptor, receptor_id)
    ligand_heavy = np.empty((0, 3))
    if condition != 'apo':
        if source is None:
            if receptor_id != RECEPTOR:
                raise ValueError('Pass an explicit dock pose and ligand SDF')
            ligand_name = LOCAL_DOCK_LIGANDS.get(condition, condition)
            source = work.parent / 'poses' / f'{condition}.{state}.model1.pdb'
            if not source.is_file():
                source = root / 'out/OR3/OR3A1' / f'OR3A1~{ligand_name}.{state}.model1.pdb'
            sdf = root / 'sdf' / f'{ligand_name}.sdf'
        ligand, ligand_heavy = ligand_inputs(receptor, source, sdf, (origin, basis), receptor_id)
        if prepared and (work / 'setup.json').is_file():
            setup = json.loads((work / 'setup.json').read_text())
            if 'ligand_charge_roundoff_e' in setup:
                cached = Chem.SDMolSupplier(str(work / 'ligand.sdf'), removeHs=False)[0]
                if (cached is None or Chem.MolToSmiles(cached) != Chem.MolToSmiles(ligand)
                        or not np.allclose(cached.GetConformer().GetPositions(),
                                           ligand.GetConformer().GetPositions(), rtol=0, atol=0.001)):
                    raise ValueError(f'Prepared ligand input differs from the current pose in {work}')
                return
    candidates = []
    for line in raw.decode().splitlines():
        if line.startswith('ATOM  ') and line[76:78].strip() not in ('H', 'D'):
            candidates.append((line, (point(line) - origin) @ basis))
    sequence = ''.join(protutils.prots[receptor_id]['sequence'].split())
    sg = {number: xyz for (number, name), (xyz, _) in receptor.items() if name == b'SG'}
    disulfides = [(a, b) for a in sg for b in sg if a < b and np.linalg.norm(np.subtract(sg[a], sg[b])) < 2.6]
    linked = {n for pairs in disulfides for n in pairs}
    rows = []
    for line, xyz in candidates:
        if int(line[22:26]) in linked:
            line = line[:17] + 'CYX' + line[20:]
        rows.append(positioned(line, xyz))
    (work / 'receptor.pdb').write_text('\n'.join(rows + ['TER', 'END', '']))
    heavy = np.array([p for _, p in candidates])
    program = tools / 'env/bin'
    ligand_load, ligand_unit = '', ''
    residual = 0.0
    if condition != 'apo':
        with Chem.SDWriter(str(work / 'ligand.sdf')) as sequence_file:
            sequence_file.write(ligand)
        if not (work / 'ligand.mol2').is_file():
            command([program / 'antechamber', '-i', 'ligand.sdf', '-fi', 'sdf', '-o', 'ligand.mol2',
                     '-fo', 'mol2', '-c', 'bcc', '-at', 'gaff2', '-nc', '0', '-rn', 'LIG'], work, 'antechamber.log')
        residual = roundoff_charge(work / 'ligand.mol2')
        command([program / 'parmchk2', '-i', 'ligand.mol2', '-f', 'mol2', '-o', 'ligand.frcmod',
                 '-s', 'gaff2'], work, 'parmchk2.log')
        ligand_load = 'source leaprc.gaff2\nloadamberparams ligand.frcmod\nligand = loadmol2 ligand.mol2\n'
        ligand_unit = ' ligand'
    box, lipids, water = write_environment(membrane, heavy, ligand_heavy, work)
    salt = round(water * .15 / 55.5)
    charge = sum(sequence.count(aa) for aa in 'KR') - sum(sequence.count(aa) for aa in 'DE')
    ions = f'addIonsRand sys Na+ {salt + max(0,-charge)} Cl- {salt + max(0,charge)}'
    bonds = '\n'.join(f'bond protein.{a}.SG protein.{b}.SG' for a, b in disulfides)
    script = ('source leaprc.protein.ff14SB\nsource leaprc.lipid21\nsource leaprc.water.tip3p\n'
              f'{ligand_load}protein = loadpdb receptor.pdb\n{bonds}\n'
              'lipids = loadpdb lipids.pdb\nwater = loadpdb water.pdb\n'
              f'sys = combine {{ protein{ligand_unit} lipids water }}\n'
              f'set sys box {{ {box[0]} {box[1]} {box[2]} }}\n{ions}\ncheck sys\ncharge sys\n'
              'saveamberparm sys system.prmtop system.rst7\nquit\n')
    (work / 'build.leap').write_text(script)
    command([program / 'tleap', '-f', 'build.leap'], work, 'tleap.log')
    command([program / 'python', '-c',
             'import parmed as p; s=p.load_file("system.prmtop", "system.rst7"); '
             's.save("topol.top", overwrite=True); s.save("start.gro", overwrite=True)'], work, 'convert.log')
    info = {'receptor': receptor_id, 'model': str(model), 'state': state, 'condition': condition,
            'lipids': lipids, 'waters_before_ions': water,
            'box_angstrom': box, 'disulfides': disulfides, 'source_pose': str(source) if source else None,
            'protein_z_angstrom': [float(heavy[:, 2].min()), float(heavy[:, 2].max())],
            'temperature_kelvin': BODY_TEMPERATURE_K, 'salt_molar': .15, 'seed': 636103,
            'ligand_atoms': len(ligand_heavy), 'ligand_charge_roundoff_e': residual,
            'force_fields': 'ff14SB, Lipid21, GAFF2 AM1-BCC, TIP3P'}
    write_text(work / 'setup.json', json.dumps(info, indent=2) + '\n')


NONBONDED = '''cutoff-scheme = Verlet
nstlist = 20
rlist = 1.0
coulombtype = PME
rcoulomb = 1.0
vdwtype = cutoff
rvdw = 1.0
DispCorr = EnerPres
pbc = xyz
'''
def dynamics(thermostat_tau=1.0):
    return f'''integrator = md
dt = 0.002
constraints = h-bonds
constraint-algorithm = lincs
lincs-order = 4
tcoupl = V-rescale
tc-grps = System
tau-t = {thermostat_tau}
ref-t = {BODY_TEMPERATURE_K}
nstcalcenergy = 50
nstenergy = 250
nstlog = 250
nstxout-compressed = 250
'''
PRESSURE = '''pcoupl = C-rescale
pcoupltype = semiisotropic
tau-p = 5.0
compressibility = 4.5e-5 4.5e-5
ref-p = 1.0 1.0
'''


def phase_finished(work, label, mdp):
    coordinate, log = work / f'{label}.gro', work / f'{label}.log'
    if not coordinate.is_file() or not log.is_file():
        return False
    txt = log.read_text()
    if label == 'min':
        return 'Finished mdrun' in txt and 'Maximum force' in txt
    steps = re.findall(r'^\s*Step\s+Time\s*\n\s*(\d+)\s+[-.\d]+', txt, re.M)
    target = int(re.search(r'^nsteps\s*=\s*(\d+)', mdp, re.M)[1])
    return bool(steps and int(steps[-1]) >= target)


def coordinates_for_grompp(path):
    """Shift an orthorhombic frame by box vectors for older GROMACS preprocessors."""
    lines = path.read_text().splitlines()
    lengths = np.array([float(value) for value in lines[-1].split()])
    if lengths.size != 3 or np.any(lengths <= 0):
        return path
    rows = lines[2:-1]
    points = np.array([[float(line[offset:offset + 8]) for offset in (20, 28, 36)] for line in rows])
    minimum = points.min(axis=0)
    shift = np.where(minimum < -lengths, np.ceil(-minimum / lengths) * lengths, 0)
    if not shift.any():
        return path
    trajectory_input = path.with_name(f'{path.stem}-grompp.gro')
    shifted = [line[:20] + ''.join(f'{value:8.3f}' for value in point) + line[44:]
               for line, point in zip(rows, points + shift)]
    write_text(trajectory_input, '\n'.join(lines[:2] + shifted + lines[-1:]) + '\n')
    return trajectory_input


def stages(work, ps, threads):
    # The topology puts protein first; restrain only its heavy atoms during equilibration.
    top = work / 'topol.top'
    text = top.read_text()
    if '#ifdef OR_RESTRAINT' not in text:
        marker = text.index('[ moleculetype ]')
        end = text.find('[ moleculetype ]', marker + len('[ moleculetype ]'))
        first = text[marker:end]
        atom_data = first.split('[ atoms ]', 1)[1].split('[', 1)[0]
        heavy = []
        for line in atom_data.splitlines():
            parts = line.split(';')[0].split()
            if len(parts) >= 8 and parts[0].isdigit() and float(parts[7]) > 2:
                heavy.append(int(parts[0]))
        if len(heavy) < 1000:
            raise ValueError('The first topology molecule lacks the expected protein heavy atoms')
        restraints = '\n#ifdef OR_RESTRAINT\n[ position_restraints ]\n' + ''.join(
            f'{index} 1 OR_RESTRAINT OR_RESTRAINT OR_RESTRAINT\n' for index in heavy) + '#endif\n\n'
        top.write_text(text[:end] + restraints + text[end:])
    runs = [('min', 'integrator = steep\nnsteps = 1600\nemtol = 800\n', 'start.gro', None),
            ('nvt', dynamics(.1) + f'nsteps = 2500\ngen-vel = yes\ngen-temp = {BODY_TEMPERATURE_K}\ngen-seed = 636103\n'
             'define = -DOR_RESTRAINT=1000\n', 'min.gro', None),
            ('npt', dynamics() + PRESSURE + 'nsteps = 5000\ncontinuation = yes\nrefcoord-scaling = com\n'
             'define = -DOR_RESTRAINT=250\n', 'nvt.gro', 'nvt.cpt'),
            ('pilot', dynamics() + PRESSURE + f'nsteps = {round(ps / .002)}\ncontinuation = yes\n', 'npt.gro', 'npt.cpt')]
    for label, mdp, coordinate, checkpoint in runs:
        if phase_finished(work, label, mdp):
            continue
        (work / f'{label}.mdp').write_text(mdp + NONBONDED)
        if not (work / f'{label}.tpr').is_file():
            source = coordinates_for_grompp(work / coordinate).name
            cmd = ['gmx', 'grompp', '-f', f'{label}.mdp', '-p', 'topol.top', '-c', source,
                   '-r', source, '-po', f'{label}.resolved.mdp', '-o', f'{label}.tpr']
            if checkpoint:
                cmd += ['-t', checkpoint]
            command(cmd, work, f'{label}.grompp.log')
        command(['gmx', 'mdrun', '-deffnm', label, '-ntmpi', '1', '-ntomp', str(threads),
                 '-pin', 'off', '-cpt', '1', '-cpi', f'{label}.cpt'], work, f'{label}.run.log', threads=threads)
        if not phase_finished(work, label, mdp):
            raise RuntimeError(f'{label} exited before its final step in {work}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT / 'or3a1_md')
    parser.add_argument('--tools', type=Path, default=TOOLS)
    parser.add_argument('--root', type=Path, default=MOUNT)
    parser.add_argument('--membrane', type=Path)
    parser.add_argument('--receptor', default=RECEPTOR)
    parser.add_argument('--pose', type=Path)
    parser.add_argument('--sdf', type=Path)
    parser.add_argument('--condition', action='append')
    parser.add_argument('--state', choices=('active', 'inactive'), action='append')
    parser.add_argument('--ps', type=float, default=20)
    parser.add_argument('--threads', type=int, choices=(1, 2), default=2)
    parser.add_argument('--prepare-only', action='store_true')
    args = parser.parse_args()
    if bool(args.pose) != bool(args.sdf):
        parser.error('pass --pose and --sdf together')
    if args.pose and (not args.condition or len(args.condition) != 1 or args.condition[0] == 'apo'
                      or len(args.state or ['active']) != 1):
        parser.error('pass one ligand condition and one state with an explicit pose')
    load_receptors(args.root)
    membrane = args.membrane or args.tools / 'reference/input_POPC_128.pdb'
    for state in args.state or ['active']:
        for condition in args.condition or CONDITIONS:
            work = args.output / f'{state}_{condition}'
            prepare(condition, state, work, args.tools, membrane, args.root, args.receptor, args.pose, args.sdf)
            if not args.prepare_only:
                stages(work, args.ps, args.threads)


if __name__ == '__main__':
    main()
