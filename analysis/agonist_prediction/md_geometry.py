"""Coordinate helpers for the standalone receptor simulations."""
from functools import lru_cache
import json
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

import numpy as np


REPO = Path(__file__).resolve().parents[2]
OUTPUT = Path(__file__).resolve().parent
CORE = tuple(f'{helix}.{offset}' for helix in (1, 2, 3, 4) for offset in range(44, 56, 3))
sys.path.insert(0, str(REPO))
from data import protutils


def load_receptors(root):
    protutils.prots = json.loads((root / 'data/receptor.json').read_text())
    residue_keys.cache_clear()


def pdb_model(root, receptor, state):
    directory = root.resolve() / 'pdbs'
    if directory.is_symlink():
        raise ValueError(f'Expected a receptor directory at {directory}')
    model = (directory / protutils.family_from_protid(receptor) / f'{receptor}.{state}.pdb').resolve()
    if not model.is_relative_to(directory):
        raise ValueError(f'Receptor model lies outside {directory}')
    return model


def atoms(block):
    receptor, ligand = {}, {}
    for line in block.splitlines():
        if line.startswith(b'HETATM') and line[17:20] == b'LIG':
            target = ligand
        elif line.startswith(b'ATOM  ') and line[21:22] in (b' ', b'A'):
            target = receptor
        elif line.startswith(b'ATOM  '):
            raise ValueError('Expected one receptor chain')
        else:
            continue
        element = line[76:78].strip()
        if element in (b'H', b'D'):
            continue
        residue = int(line[22:26])
        name = line[12:16].strip()
        point = tuple(float(line[k:k+8]) for k in (30, 38, 46))
        target.setdefault((residue, name), (point, element.decode()))
    return receptor, ligand


def coords(atom_map, keys):
    return np.array([atom_map[key][0] for key in keys], dtype=float)


def aligned(reference, mobile, anchors):
    keys = [key for key in anchors if key in reference and key in mobile]
    if len(keys) < 6:
        raise ValueError('Too few matching receptor atoms for alignment')
    target, origin = coords(reference, keys), coords(mobile, keys)
    target_center, origin_center = target.mean(axis=0), origin.mean(axis=0)
    u, _, v = np.linalg.svd((origin - origin_center).T @ (target - target_center))
    u[:, -1] *= np.sign(np.linalg.det(u @ v))
    rotation = u @ v
    return rotation, target_center - origin_center @ rotation


def move(points, transform):
    rotation, shift = transform
    return points @ rotation + shift


@lru_cache(maxsize=None)
def residue_keys(receptor, positions):
    keys = []
    for position in positions:
        try:
            number = protutils.resno_from_bw(receptor, position)
        except (KeyError, ValueError):
            continue
        if number:
            keys.append((number, b'CA'))
    return tuple(keys)


def write_text(path, text):
    with NamedTemporaryFile(mode='w', dir=path.parent, prefix='md-', delete=False) as data:
        data.write(text)
        staged = Path(data.name)
    staged.replace(path)
