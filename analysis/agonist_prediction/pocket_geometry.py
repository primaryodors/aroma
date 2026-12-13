"""Build receptor interaction maps and ligand conformers without dock poses."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rdkit import Chem, RDConfig
from rdkit.Chem import AllChem, ChemicalFeatures, Crippen, Descriptors, rdMolDescriptors
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

from md_geometry import CORE, aligned, atoms, coords, move, residue_keys


POCKET = ('2.53', '3.29', '3.32', '3.33', '3.36', '3.37', '3.40', '3.41',
          '4.53', '4.56', '4.57', '4.60', '45.49', '45.51', '45.52', '45.53',
          '5.39', '5.42', '5.43', '5.46', '5.47', '6.48', '6.51', '6.55',
          '6.59', '7.38', '7.39', '7.41', '7.42')
RADII = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80, 'F': 1.47, 'CL': 1.75, 'BR': 1.85, 'I': 1.98}
TYPES = ('H', 'A', 'D', 'P', 'N', 'R')
TYPE_INDEX = {name: index for index, name in enumerate(TYPES)}
PAIR_INDEX = np.full((len(TYPES), len(TYPES)), -1)
PAIR_TYPES = list(zip(*np.triu_indices(len(TYPES))))
for index, (a, b) in enumerate(PAIR_TYPES):
    PAIR_INDEX[a, b] = PAIR_INDEX[b, a] = index
DISTANCES = np.arange(.5, 13.5, 1)
FEATURES = ChemicalFeatures.BuildFeatureFactory(str(Path(RDConfig.RDDataDir) / 'BaseFeatures.fdef'))
LIGAND_TYPES = {'Hydrophobe': 'H', 'LumpedHydrophobe': 'H', 'Acceptor': 'A', 'Donor': 'D',
                'PosIonizable': 'P', 'NegIonizable': 'N', 'Aromatic': 'R'}
BACKBONE = {b'CA', b'C', b'N', b'O', b'OXT'}
POLAR = {
    'R': {b'NE': 'A', b'NH1': 'AN', b'NH2': 'AN'}, 'K': {b'NZ': 'AN'},
    'N': {b'OD1': 'D', b'ND2': 'A'}, 'Q': {b'OE1': 'D', b'NE2': 'A'},
    'D': {b'OD1': 'DP', b'OD2': 'DP'}, 'E': {b'OE1': 'DP', b'OE2': 'DP'},
    'S': {b'OG': 'AD'}, 'T': {b'OG1': 'AD'}, 'Y': {b'OH': 'AD'},
    'H': {b'ND1': 'AD', b'NE2': 'AD'}, 'W': {b'NE1': 'A'}, 'C': {b'SG': 'D'},
}
RING = {b'CG', b'CD1', b'CD2', b'CE1', b'CE2', b'CZ', b'ND1', b'NE2', b'NE1', b'CE3', b'CZ2', b'CZ3', b'CH2'}
MIDPOINT = ('3.33', '5.39', '6.55', '45.52')
CARDINALS = np.vstack((np.eye(3), -np.eye(3)))
DIAGONALS = np.array(np.meshgrid(*[[-1, 1]] * 3)).reshape(3, -1).T / np.sqrt(3)
DIRECTIONS = np.vstack((CARDINALS, DIAGONALS))
GRID_SPACING = .85
GRID_AXIS = GRID_SPACING * np.arange(-10, 11)
GRID = np.stack(np.meshgrid(GRID_AXIS, GRID_AXIS, GRID_AXIS, indexing='ij'), axis=-1).reshape(-1, 3)
ROTATIONS = Rotation.create_group('O').as_matrix()
ROTATIONS = np.concatenate((ROTATIONS, ROTATIONS @ Rotation.from_rotvec([.29, .43, .61]).as_matrix()))


@dataclass
class Pocket:
    center: np.ndarray
    basis: np.ndarray
    field: np.ndarray | None
    void: np.ndarray
    clearance: np.ndarray
    sites: np.ndarray
    types: np.ndarray
    weights: np.ndarray
    site_keys: list
    descriptors: dict
    profile: np.ndarray
    moving_profile: np.ndarray | None = None


@dataclass
class Ligand:
    descriptors: dict
    points: list
    weights: np.ndarray
    energies: np.ndarray
    radii: np.ndarray
    atom_types: np.ndarray
    profiles: np.ndarray
    feature_counts: np.ndarray


def pair_profile(points, kinds, weights, motion=None):
    left, right = np.triu_indices(len(kinds), 1)
    distance = np.linalg.norm(points[left] - points[right], axis=1)
    include = (distance >= .65) & (distance < 14)
    left, right, distance = left[include], right[include], distance[include]
    result = np.zeros((len(PAIR_TYPES), len(DISTANCES)))
    rows = PAIR_INDEX[kinds[left], kinds[right]]
    kernels = np.exp(-.5 * ((distance[:, None] - DISTANCES) / .70) ** 2)
    pair_weight = weights[left] * weights[right]
    if motion is not None:
        pair_weight *= np.maximum(motion[left], motion[right])
    np.add.at(result, rows, kernels * pair_weight[:, None])
    return result


def ligand_features(molecule, max_conformers):
    features = FEATURES.GetFeaturesForMol(molecule)
    ids = sorted({(TYPE_INDEX[LIGAND_TYPES[f.GetFamily()]], tuple(f.GetAtomIds()))
                  for f in features if f.GetFamily() in LIGAND_TYPES})
    covered_h = {idx for kind, group in ids if kind == TYPE_INDEX['H'] for idx in group}
    ids.extend((TYPE_INDEX['H'], (a.GetIdx(),)) for a in molecule.GetAtoms()
               if a.GetAtomicNum() in (6, 9, 16, 17, 35, 53) and a.GetIdx() not in covered_h)
    kinds = np.array([kind for kind, _ in ids], dtype=int)
    atom_types = np.zeros((molecule.GetNumAtoms(), len(TYPES)))
    for kind, indices in ids:
        for index in indices:
            atom_types[index, kind] = max(atom_types[index, kind], 1 / len(indices))
    heavy = molecule.GetNumHeavyAtoms()
    rotors = rdMolDescriptors.CalcNumRotatableBonds(molecule)
    descriptors = {'heavy': heavy, 'rotors': rotors, 'tpsa': rdMolDescriptors.CalcTPSA(molecule),
                   'logp': Crippen.MolLogP(molecule), 'mass': Descriptors.MolWt(molecule),
                   'rings': rdMolDescriptors.CalcNumRings(molecule),
                   'rings_aromatic': rdMolDescriptors.CalcNumAromaticRings(molecule),
                   'fraction_sp3': rdMolDescriptors.CalcFractionCSP3(molecule)}
    counts = np.bincount(kinds, minlength=len(TYPES))
    descriptors.update({f'count_{name}': int(count) for name, count in zip(TYPES, counts)})
    with_h = Chem.AddHs(molecule)
    settings = AllChem.ETKDGv3()
    settings.randomSeed = 1487
    settings.numThreads = 1
    settings.pruneRmsThresh = .35
    settings.timeout = 4
    count = min(max_conformers, 4 + 2 * rotors)
    conformer_ids = AllChem.EmbedMultipleConfs(with_h, numConfs=count, params=settings)
    if not len(conformer_ids):
        settings.useRandomCoords = True
        conformer_ids = AllChem.EmbedMultipleConfs(with_h, numConfs=1, params=settings)
    if not len(conformer_ids):
        return None
    if AllChem.MMFFHasAllMoleculeParams(with_h):
        energies = [energy for _, energy in AllChem.MMFFOptimizeMoleculeConfs(with_h, numThreads=1, maxIters=150)]
    elif AllChem.UFFHasAllMoleculeParams(with_h):
        energies = [energy for _, energy in AllChem.UFFOptimizeMoleculeConfs(with_h, numThreads=1, maxIters=150)]
    else:
        energies = [0] * len(conformer_ids)
    energies = np.array(energies) - min(energies)
    weights = np.exp(-energies / 1.5)
    weights /= weights.sum()
    radii = np.array([RADII.get(a.GetSymbol().upper(), 1.70) for a in molecule.GetAtoms()])
    points, profiles, extent = [], [], []
    for conf_id in conformer_ids:
        xyz = with_h.GetConformer(conf_id).GetPositions()[:heavy]
        xyz -= xyz.mean(axis=0)
        points.append(xyz)
        extent.append(np.max(np.linalg.norm(xyz, axis=1) + radii))
        position = np.array([xyz[list(group)].mean(axis=0) for _, group in ids]).reshape(-1, 3)
        profiles.append(pair_profile(position, kinds, np.ones(len(kinds))))
    descriptors.update({'conformer_count': len(points), 'extent': float(weights @ extent),
                        'flexible_extent': float(max(extent) - min(extent))})
    return Ligand(descriptors, points, weights, energies, radii, atom_types, np.array(profiles), counts)


def pocket_basis(protein, receptor):
    anchors = residue_keys(receptor, MIDPOINT)
    if len(anchors) < 3 or any(anchor not in protein for anchor in anchors):
        return None
    xyz = coords(protein, anchors)
    center = xyz.mean(axis=0)
    x = xyz[2] - xyz[0]
    x /= np.linalg.norm(x)
    z = np.cross(x, xyz[1] - xyz[0])
    z /= np.linalg.norm(z)
    y = np.cross(z, x)
    return center, np.array([x, y, z])


def radius_clearance(tree, radii, xyz):
    distance, index = tree.query(xyz, k=min(8, len(radii)))
    return (distance - radii[index]).min(axis=1)


def pocket_sites(protein, sequence, residues, center, basis, tree, radii):
    by_residue = {residue: [] for residue in residues}
    for (residue, name), (point, element) in protein.items():
        if residue in by_residue and name not in BACKBONE:
            by_residue[residue].append((name, point, element))
    tagged = []
    for residue, side in sorted(by_residue.items()):
        if not 1 <= residue <= len(sequence):
            continue
        aa = sequence[residue-1]
        for name, point, element in side:
            kinds = POLAR.get(aa, {}).get(name, '')
            if element in ('C', 'S') and not kinds:
                kinds = 'H'
            for kind in kinds:
                tagged.append((residue, name, point, kind))
        ring = [xyz for name, xyz, _ in side if name in RING]
        if aa in 'FWYH' and len(ring) >= 5:
            tagged.append((residue, b'RING', np.mean(ring, axis=0), 'R'))
    points, kinds, weights, keys = [], [], [], []
    for residue, name, coordinate, kind in tagged:
        origin = np.asarray(coordinate)
        toward = center - origin
        if np.linalg.norm(toward) > 12:
            continue
        orient = np.vstack((DIRECTIONS @ basis, toward / max(.01, np.linalg.norm(toward))))
        candidates = origin + (3.55 if kind in 'HR' else 2.9) * orient
        clear = radius_clearance(tree, radii, candidates)
        central = np.linalg.norm(candidates - center, axis=1)
        quality = np.clip((clear - .62) / .8, 0, 1) * np.exp(-.5 * (central / 5.5)**2)
        top = np.argsort(quality)[::-1]
        chosen = []
        for index in top:
            if quality[index] < .06:
                break
            if any(np.linalg.norm(candidates[index] - candidates[j]) < 1.3 for j in chosen):
                continue
            chosen.append(index)
            points.append(candidates[index])
            kinds.append(TYPE_INDEX[kind])
            weights.append(quality[index] * (.55 if kind == 'H' else 1))
            keys.append((residue, name, kind))
            if len(chosen) == 2:
                break
    return np.asarray(points).reshape(-1, 3), np.array(kinds, dtype=int), np.array(weights), keys


def receptor_pocket(protein, receptor, sequence, geometry):
    center, basis = geometry
    keys = list(protein)
    points = coords(protein, keys)
    nearby = np.sum((points - center)**2, axis=1) < 17**2
    local = [key for key, keep in zip(keys, nearby) if keep]
    if len(local) < 30:
        return None
    receptor_points = points[nearby]
    radii = np.array([RADII.get(protein[key][1], 1.70) for key in local])
    tree = cKDTree(receptor_points)
    xyz = GRID @ basis + center
    clearance = radius_clearance(tree, radii, xyz)
    void = (clearance >= .95) & (clearance <= 3.4) & (np.linalg.norm(GRID, axis=1) <= 6.3)
    if void.sum() < 8:
        return None
    residues = {key[0] for key in residue_keys(receptor, POCKET)}
    sites, kinds, weights, keys = pocket_sites(protein, sequence, residues, center, basis, tree, radii)
    if len(sites) < 3:
        return None
    volume = float(void.sum() * GRID_SPACING**3)
    axes = np.sqrt(np.maximum(0, np.linalg.eigvalsh(np.cov(GRID[void].T))))
    descriptors = {'volume': volume, 'length': float(axes[2]), 'width': float(axes[1]),
                   'height': float(axes[0]), 'max_clearance': float(clearance[void].max())}
    descriptors.update({f'mass_{kind}': float(weights[kinds == k].sum()) for k, kind in enumerate(TYPES)})
    profile = pair_profile(sites, kinds, weights)
    shape = (len(GRID_AXIS),) * 3
    return Pocket(center, basis, None, GRID[void],
                  clearance.reshape(shape), sites, kinds, weights, keys, descriptors, profile)


def moving_sites(pocket, opposite):
    by_key = {}
    for key, point in zip(opposite.site_keys, opposite.sites):
        by_key.setdefault(key, []).append(point)
    motion = np.array([min(np.linalg.norm(point - other) for other in by_key[key])
                       if key in by_key else 2.0 for key, point in zip(pocket.site_keys, pocket.sites)])
    pocket.moving_profile = pair_profile(pocket.sites, pocket.types, pocket.weights, np.clip(motion / 2.5, 0, 1))
    pocket.descriptors['site_motion'] = float(np.average(motion, weights=pocket.weights))


def pocket_pair(active_path, inactive_path, receptor, sequence):
    active, inactive = [atoms(path.read_bytes())[0] for path in (active_path, inactive_path)]
    geometry = pocket_basis(active, receptor)
    if geometry is None:
        return None
    try:
        frame = aligned(active, inactive, residue_keys(receptor, CORE))
    except ValueError:
        return None
    inactive = {key: (xyz, inactive[key][1]) for key, xyz in zip(inactive, move(coords(inactive, inactive), frame))}
    own_center = pocket_basis(inactive, receptor)
    if own_center is None:
        return None
    a = receptor_pocket(active, receptor, sequence, geometry)
    i = receptor_pocket(inactive, receptor, sequence, (own_center[0], geometry[1]))
    if a is None or i is None:
        return None
    moving_sites(a, i)
    moving_sites(i, a)
    return a, i


def score_profiles(pocket, ligand, moving=False):
    profile = pocket.moving_profile if moving else pocket.profile
    scaled = profile / (1 + profile.max(axis=1, keepdims=True))
    ligand_mass = ligand.profiles.sum(axis=(1, 2))
    total = (ligand.profiles * scaled).sum(axis=(1, 2)) / np.maximum(ligand_mass, .01)
    result = {'pair_mean': float(ligand.weights @ total),
              'pair_best': float(np.max(total - .018 * ligand.energies))}
    for name, include in [('hydrophobic', [a in (0, 5) and b in (0, 5) for a, b in PAIR_TYPES]),
                          ('polar', [a in (1, 2, 3, 4) or b in (1, 2, 3, 4) for a, b in PAIR_TYPES]),
                          ('charge', [a in (3, 4) or b in (3, 4) for a, b in PAIR_TYPES])]:
        selected = ligand.profiles[:, include]
        match = (selected * scaled[include]).sum(axis=(1, 2))
        result[f'pair_{name}'] = float(ligand.weights @ (match / np.maximum(selected.sum(axis=(1, 2)), .01)))
    return result


def trial_centers(pocket):
    clearance = map_coordinates(pocket.clearance, (pocket.void / GRID_SPACING + 10).T, order=1)
    priority = clearance - .18 * np.linalg.norm(pocket.void, axis=1)
    selected = []
    for index in np.argsort(priority)[::-1]:
        xyz = pocket.void[index]
        if not selected or min(np.linalg.norm(xyz - point) for point in selected) > 1.4:
            selected.append(xyz)
        if len(selected) == 10:
            break
    return np.array(selected)


def placement_score(pocket, ligand):
    """Coarse proper rotations and cavity centers, without relaxing the receptor."""
    if pocket.field is None:
        xyz = GRID @ pocket.basis + pocket.center
        field = np.zeros((len(TYPES), len(xyz)), dtype=np.float32)
        for kind in range(len(TYPES)):
            take = pocket.types == kind
            if take.any():
                distance = cdist(xyz, pocket.sites[take])
                field[kind] = np.max(pocket.weights[take] * np.exp(-.5 * (distance / 1.1)**2), axis=1)
        pocket.field = field.reshape((len(TYPES),) + pocket.clearance.shape)
    trials = trial_centers(pocket)
    best = None
    for index in np.argsort(ligand.energies)[:4]:
        xyz = ligand.points[index]
        _, _, axes = np.linalg.svd(xyz, full_matrices=True)
        axes[-1] *= np.sign(np.linalg.det(axes))
        oriented = (xyz @ axes.T) @ ROTATIONS
        placements = oriented[:, None, :, :] + trials[None, :, None, :]
        shape = placements.shape[:-1]
        grid = (placements.reshape(-1, 3) / GRID_SPACING + 10).T
        clear = map_coordinates(pocket.clearance, grid, order=1, cval=-2).reshape(shape)
        overlap = np.maximum(0, ligand.radii - clear - .23)
        clash = np.mean(overlap**2, axis=-1)
        contact = np.zeros(shape)
        for kind in range(len(TYPES)):
            occupancy = map_coordinates(pocket.field[kind], grid, order=1, cval=0).reshape(shape)
            contact += occupancy * ligand.atom_types[:, kind]
        contact = np.minimum(1, contact).mean(axis=-1)
        fit = contact - 1.7 * clash - .025 * ligand.energies[index]
        take = np.unravel_index(fit.argmax(), fit.shape)
        score = {'fit': float(fit[take]), 'clash': float(clash[take]), 'contact': float(contact[take]),
                 'center_xyz': (trials[take[1]] @ pocket.basis + pocket.center).tolist()}
        if best is None or score['fit'] > best['fit']:
            best = score
    return best
