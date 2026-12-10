"""Preserve supported basic side-chain orientations on the extracellular rim."""
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np

from data import protutils as pu
from reec_backend import pdb_template_ids
from reec_review import dihedral


POCKET = ('3.33', '4.60', '5.43', '6.55', '7.42')
SIDECHAINS = {
    'LYS': (('N', 'CA', 'CB', 'CG', 'CD', 'CE', 'NZ'), ('NZ',)),
    'ARG': (('N', 'CA', 'CB', 'CG', 'CD', 'NE', 'CZ'), ('NH1', 'NH2')),
}
BACKBONE = {'N', 'CA', 'C', 'O', 'OXT'}
RADII = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80}
MIN_TURN_COSINE = 0.5
POCKET_CLEARANCE = 8.0
TEMPLATE_FOLDER = Path(__file__).resolve().parent


@dataclass
class Atom:
    line: int
    element: str
    xyz: np.ndarray


@dataclass
class Residue:
    name: str
    atoms: dict


def read_model(text, chain='A', *, include_hetero=True):
    residues = {}
    other = []
    record_types = ('ATOM  ', 'HETATM') if include_hetero else ('ATOM  ',)
    for i, line in enumerate(text.splitlines()):
        if line.startswith('ENDMDL'):
            break
        if not line.startswith(record_types) or line[16] not in (' ', 'A'):
            continue
        name = line[12:16].strip()
        element = line[76:78].strip() or name.lstrip('0123456789')[0]
        atom = Atom(i, element, np.array([float(line[k:k+8]) for k in (30, 38, 46)]))
        if line.startswith('ATOM  ') and (line[21] == chain or (chain == 'A' and line[21] == ' ')):
            residue = residues.setdefault(int(line[22:26]), Residue(line[17:20], {}))
            if line[16] == ' ' or name not in residue.atoms:
                residue.atoms[name] = atom
        elif element not in ('H', 'D'):
            other.append(atom)
    return residues, other


def site_number(target, bw):
    if bw.lstrip('KR').split('.')[0]+'.50' in pu.prots[target].get('bw', {}):
        return pu.resno_from_bw(target, bw)
    return 0


def protected_sites(target):
    family = pu.family_from_protid(target)
    positions = []
    # Conserved carboxylate anchors, experimentally supported counterparts, and
    # receptor sites with explicit pocket interactions.
    if family in ('OR51', 'OR52'):
        positions.append('R6.59')
        positions.append('R5.38')
    if family == 'OR6':
        positions.append('K4.60')
    if family == 'OR2':
        positions.append('K6.59')
    if target.startswith('OR10S'):
        positions.append('K2.60')
    if family == 'OR1':
        positions.append('K3.37')
    known = {number for bw in positions if (number := site_number(target, bw))}
    return known | {n for n, *_ in experimental_contacts(target)}


def length(vector):
    return np.linalg.norm(vector, axis=-1)


def unit(vector):
    return vector / np.maximum(length(vector), 1e-12)[..., None]


def radial_distance(offset, axis):
    depth = offset @ axis
    return length(offset-depth[..., None]*axis)


def pocket_intrusion(ca, tip, frame):
    center, axis = frame
    ca, tip = ca-center, tip-center
    radius = radial_distance(tip, axis)
    inward = length(ca)-length(tip)
    radial = radial_distance(ca, axis)-radius
    near_pocket = length(tip) <= 9 or (0 <= tip @ axis <= 14 and radius <= 9 and radial >= 1.5)
    return inward, radial, near_pocket


def pocket_frame(target, residues):
    def ca(numbers):
        return [residues[n].atoms['CA'].xyz for n in numbers if n in residues and 'CA' in residues[n].atoms]

    center = ca(site_number(target, bw) for bw in POCKET)
    if len(center) < 4:
        return None
    outer, inner = [], []
    for helix in range(1, 8):
        region = pu.prots[target].get('region', {}).get(f'TMR{helix}')
        if not region:
            continue
        start = ca(range(region['start'], region['start']+3))
        end = ca(range(region['end']-2, region['end']+1))
        if start and end:
            ext, cyt = (start, end) if helix % 2 else (end, start)
            outer.append(np.mean(ext, axis=0))
            inner.append(np.mean(cyt, axis=0))
    if len(outer) < 5:
        return None
    axis = np.mean(outer, axis=0)-np.mean(inner, axis=0)
    return np.mean(center, axis=0), unit(axis)


def positions(residue, names):
    return np.array([residue.atoms[name].xyz for name in names])


def local_direction(residue, vector):
    n, ca, c = positions(residue, ('N', 'CA', 'C'))
    z = unit(c-ca)
    x = unit(n-ca-np.dot(n-ca, z)*z)
    return unit(np.array([np.dot(vector, v) for v in (x, np.cross(z, x), z)]))


@lru_cache(maxsize=32)
def experimental_donor(identifier):
    from hm_recovery import CODES
    from modeling_backend import pir_rows

    entries = pir_rows(TEMPLATE_FOLDER/'experimental.ali')
    path = TEMPLATE_FOLDER/'tpl'/f'{identifier}.pdb'
    if identifier not in entries or not path.is_file():
        return None
    description, row = entries[identifier]
    fields = description.split(':')
    first, chain, last = int(fields[2]), fields[3], int(fields[4])
    residues, _ = read_model(path.read_text(), chain=chain, include_hetero=False)
    observed = [residues[n] for n in sorted(residues) if first <= n <= last]
    if ''.join(CODES.get(residue.name, '?') for residue in observed) != row.replace('-', ''):
        return None
    return row, observed


@lru_cache(maxsize=512)
def aligned_donor(target, identifier):
    from modeling_backend import align_experimental_loops

    donor = experimental_donor(identifier)
    if donor is None:
        return None
    target_row = pu.complete_alignment(target)
    row, observed = donor
    row = align_experimental_loops(target_row, row)
    aligned = [(a, b) for a, b in zip(target_row, row) if a != '-' and b != '-']
    identity = sum(a == b for a, b in aligned)/max(1, len(aligned))
    mapped, matched = {}, {}
    n, j = 0, 0
    for a, b in zip(target_row, row):
        n += a != '-'
        if b != '-':
            if a != '-':
                mapped[n] = observed[j]
                if a == b:
                    matched[n] = observed[j]
            j += 1
    return mapped, matched, identity


@lru_cache(maxsize=512)
def open_template_pocket(target, identifiers):
    """Identify sites whose donors leave the pocket clear of basic side chains."""
    donor_maps = []
    for identifier in identifiers:
        donor = aligned_donor(target, identifier)
        if donor is None:
            return ()
        mapped, _, _ = donor
        frame = pocket_frame(target, mapped)
        if frame is None:
            return ()
        center, _ = frame
        _, residues = experimental_donor(identifier)
        for residue in residues:
            if residue.name not in SIDECHAINS:
                continue
            _, tips = SIDECHAINS[residue.name]
            if all(tip in residue.atoms for tip in tips):
                if np.min(length(positions(residue, tips)-center)) < POCKET_CLEARANCE:
                    return ()
            elif ('CA' in residue.atoms
                  and length(residue.atoms['CA'].xyz-center) < POCKET_CLEARANCE+7):
                return ()
        donor_maps.append(mapped)
    return tuple(donor_maps)


@lru_cache(maxsize=512)
def realigned_basic_rotamers(target, identifiers):
    """Use complete outward rotamers observed in loops restored by local alignment."""
    if not identifiers:
        return {}
    aligned = pu.complete_alignment(target)
    target_columns = [i for i, amino in enumerate(aligned) if amino != '-']
    observed = {}
    for identifier in identifiers:
        donor = aligned_donor(target, identifier)
        if donor is None:
            continue
        mapped, matched, _ = donor
        frame = pocket_frame(target, mapped)
        if frame is None:
            continue
        original, _ = experimental_donor(identifier)
        center, axis = frame
        for number, residue in matched.items():
            if number in observed or residue.name not in SIDECHAINS:
                continue
            column = target_columns[number-1]
            if column >= len(original) or original[column] != '-':
                continue
            chain, tips = SIDECHAINS[residue.name]
            if (set(chain+tips+('C',)) <= residue.atoms.keys()
                    and 0 <= (residue.atoms['CA'].xyz-center) @ axis <= 14
                    and outward_reference(residue, frame, tips)):
                observed[number] = (residue, frame)
    return observed


@lru_cache(maxsize=512)
def experimental_contacts(target):
    """Carry observed basic side-chain directions through close experimental alignments."""
    if not target.startswith('OR'):
        return ()
    regions = pu.prots[target].get('region', {})
    helices = {n: h for h, region in regions.items() if h.startswith('TMR')
               for n in range(region['start'], region['end']+1)}
    preferred = {}
    for identifier in pu.templates_for_hm(target):
        donor = aligned_donor(target, identifier)
        if donor is None:
            continue
        mapped, matched, identity = donor
        if identity < .82:
            continue
        frame = pocket_frame(target, mapped)
        if frame is None:
            continue
        core, axis = frame
        for n, residue in matched.items():
            if residue.name not in SIDECHAINS or n not in helices:
                continue
            tip = 'NZ' if residue.name == 'LYS' else 'CZ'
            if not {'CA', tip} <= residue.atoms.keys():
                continue
            ca, end = positions(residue, ('CA', tip))
            if not (0 <= np.dot(ca-core, axis) <= 14 and length(ca-core) <= 18):
                continue
            partners = []
            for m, partner in matched.items():
                if (m not in helices or helices[m] == helices[n] or 'CA' not in partner.atoms
                        or partner.name in SIDECHAINS):
                    continue
                choices = [(float(length(end-a.xyz)), name) for name, a in partner.atoms.items()
                           if name not in BACKBONE and a.element in ('N', 'O', 'S')
                           and length(ca-a.xyz)-length(end-a.xyz) >= 2]
                if choices:
                    distance, atom = min(choices)
                    if distance <= 5.8:
                        partners.append((distance, m, atom))
            if not partners or (n in preferred and preferred[n][0] >= identity):
                continue
            contacts = []
            for distance, m, atom in sorted(partners)[:2]:
                other_ca = matched[m].atoms['CA'].xyz
                spacing = float(length(ca-other_ca))
                contacts.extend(((n, tip, m, atom, max(2.6, distance-1.25), distance+1.25),
                                 (n, 'CA', m, 'CA', spacing-2, spacing+2)))
            preferred[n] = (identity, contacts)
    return tuple(contact for _, contacts in preferred.values() for contact in contacts)


@lru_cache(maxsize=512)
def outward_template_stems(target):
    """Find close donors whose observed side-chain stem points out of the pocket."""
    result = set()
    for identifier in pu.templates_for_hm(target):
        donor = aligned_donor(target, identifier)
        if donor is None:
            continue
        mapped, matched, identity = donor
        if identity < .82 or (frame := pocket_frame(target, mapped)) is None:
            continue
        center, axis = frame
        for n, residue in matched.items():
            if residue.name not in SIDECHAINS or not {'CA', 'CB'} <= residue.atoms.keys():
                continue
            ca, cb = positions(residue, ('CA', 'CB'))
            if not (0 <= np.dot(ca-center, axis) <= 14 and length(cb-center)-length(ca-center) >= .15):
                continue
            _, tips = SIDECHAINS[residue.name]
            if not all(tip in residue.atoms for tip in tips) or outward_reference(residue, frame, tips):
                result.add(n)
    return result


def template_restraint_lines(target):
    return [f'contact hard {n} {a} {m} {b} {lo:.3f} {hi:.3f} 100'
            for n, a, m, b, lo, hi in experimental_contacts(target)]


def mismatched_template_sites(target, text):
    distances = experimental_contacts(target)
    if not distances:
        return set()
    residues, _ = read_model(text)
    failed = set()
    for n, atom, partner, other, lower, upper in distances:
        first, second = residues.get(n), residues.get(partner)
        if (first is None or second is None or atom not in first.atoms or other not in second.atoms
                or not lower-.05 <= length(first.atoms[atom].xyz-second.atoms[other].xyz) <= upper+.05):
            failed.add(n)
    return failed


def supported_contact(residues, other, number, nitrogens, *, retain_salt_bridge=True):
    if retain_salt_bridge:
        for n, residue in residues.items():
            if n == number or residue.name not in ('ASP', 'GLU'):
                continue
            for key in ('OD1', 'OD2', 'OE1', 'OE2'):
                if key in residue.atoms and np.min(length(nitrogens-residue.atoms[key].xyz)) <= 3.5:
                    return True
    return any(np.min(length(nitrogens-atom.xyz)) <= 4 for atom in other)


def outward_reference(residue, frame, tips):
    ca = residue.atoms['CA'].xyz
    tip = np.mean(positions(residue, tips), axis=0)
    inward, radial, _ = pocket_intrusion(ca, tip, frame)
    return inward <= -.75 and radial <= .5


def rotamer(residue, reference, chain, tips, center, axis, neighbors, clearance):
    if not neighbors:
        return None
    torsions = [chain[j:j+4] for j in range(4)]
    optimal = np.array([dihedral(*positions(reference, quad)) for quad in torsions])
    initial = np.array([dihedral(*positions(residue, quad)) for quad in torsions])
    # Test the reference torsions first, with canonical rotamers as steric alternatives.
    options = [sorted(set([float(ref), -60., 60., 180.])) for ref in optimal]
    angles = np.array(list(product(*options)))
    result = check_rotamers(residue, chain, tips, center, axis, neighbors, angles, optimal, initial, clearance)
    if result is not None:
        return result
    # Fine sampling around the reference and canonical rotamers opens narrow
    # exits at the mouth of the pocket while keeping the backbone fixed.
    rng = np.random.default_rng(0)
    angles = angles[rng.integers(0, len(angles), size=768)] + rng.uniform(-35, 35, (768, 4))
    return check_rotamers(residue, chain, tips, center, axis, neighbors, angles, optimal, initial, clearance)


def check_rotamers(residue, chain, tips, center, axis, neighbors, angles, optimal, initial, clearance):
    names = list(residue.atoms)
    index = {name: i for i, name in enumerate(names)}
    xyz = np.broadcast_to(positions(residue, names), (len(angles), len(names), 3)).copy()
    spine = {name: j for j, name in enumerate(chain)}
    for tip in tips:
        spine.setdefault(tip, len(chain))
    h_parent = {'B': 'CB', 'G': 'CG', 'D': 'CD', 'E': chain[5], 'Z': chain[6], 'H': tips[-1]}

    def level(name):
        if name in spine:
            return spine[name]
        hydrogen = name.lstrip('0123456789')
        if residue.atoms[name].element in ('H', 'D') and len(hydrogen) > 1:
            return spine.get(h_parent.get(hydrogen[1]), -1)
        return -1

    for j in range(4):
        first, second = (index[name] for name in chain[j+1:j+3])
        moving = [i for i, name in enumerate(names) if level(name) >= j+2 and i != second]
        origin = xyz[:, first, None]
        vector = unit(xyz[:, second]-xyz[:, first])[:, None]
        relative = xyz[:, moving]-origin
        angle = np.radians(angles[:, j]-initial[j])[:, None, None]
        xyz[:, moving] = (origin+relative*np.cos(angle)+np.cross(vector, relative)*np.sin(angle)
                          +vector*np.sum(vector*relative, axis=-1, keepdims=True)*(1-np.cos(angle)))

    ca = residue.atoms['CA'].xyz
    tip_atoms = xyz[:, [index[name] for name in tips]]
    tip_positions = np.mean(tip_atoms, axis=1)
    outward = length(tip_positions-center)-length(ca-center)
    extracellular = (tip_positions-ca) @ axis
    radial = radial_distance(tip_positions-center, axis)-radial_distance(ca-center, axis)
    eligible = (radial >= 0) & ((outward >= .75) | ((outward >= 0) & (extracellular >= 2)))
    eligible &= np.min(length(tip_atoms-center), axis=1) >= clearance
    if not np.any(eligible):
        return None
    heavy = [i for i, name in enumerate(names) if level(name) >= 3 and residue.atoms[name].element not in ('H','D')]
    side = xyz[:, heavy]
    points = np.array([a.xyz for a in neighbors])
    elements = [residue.atoms[names[i]].element for i in heavy]
    # Check van der Waals overlap, with the native N/O allowance for polar pairs.
    limits = np.array([[min(2.65, RADII.get(e, 1.7)+RADII.get(a.element, 1.7)-.45)
                        if e in ('N', 'O') and a.element in ('N', 'O')
                        else RADII.get(e, 1.7)+RADII.get(a.element, 1.7)-.45
                        for a in neighbors] for e in elements])
    overlaps = np.maximum(0, limits-length(side[:, :, None]-points))
    eligible &= np.max(overlaps, axis=(1, 2)) <= .48
    # REEC excludes pairs separated by up to three bonds. Check the other
    # intramolecular pairs too, including a terminal group folded back on C.
    backbone_depth = {'C': 0, 'O': -1, 'OXT': -1}
    internal = [(i, j) for i in heavy for j, name in enumerate(names)
                if residue.atoms[name].element not in ('H', 'D')
                and level(names[i])-backbone_depth.get(name, level(name)) > 3]
    if internal:
        first, second = zip(*internal)
        limits = np.array([RADII.get(residue.atoms[names[i]].element, 1.7)
                           + RADII.get(residue.atoms[names[j]].element, 1.7) - .97
                           for i, j in internal])
        eligible &= np.all(length(xyz[:, first]-xyz[:, second]) >= limits, axis=1)
    if not np.any(eligible):
        return None
    deviations = (angles-optimal+180) % 360 - 180
    scores = np.sum((deviations/90)**2, axis=1) + 20*np.sum(overlaps**2, axis=(1, 2))
    choice = np.argmin(np.where(eligible, scores, np.inf))
    return {names[i]: xyz[choice, i] for i in range(len(names)) if level(names[i]) >= 2}


def restore(target, text, inactive, *, source=None, contacts=()):
    """Return corrected coordinates and site-by-site outcomes without publishing."""
    if not target.startswith('OR') or target not in pu.prots or not inactive:
        return text, []
    active, other = read_model(text)
    reference, _ = read_model(inactive)
    start, _ = read_model(source) if source else ({}, [])
    frame, reference_frame, source_frame = (pocket_frame(target, model) for model in (active, reference, start))
    if frame is None or reference_frame is None:
        return text, []
    center, axis = frame
    protected = protected_sites(target)
    stems = outward_template_stems(target)
    identifiers = pdb_template_ids(text)
    open_donors = open_template_pocket(target, identifiers)
    observed_rotamers = realigned_basic_rotamers(target, identifiers)
    for contact in contacts:
        if contact.get('hard'):
            protected.update((contact['res1'], contact['res2']))
    rows = text.splitlines(keepends=True)
    outcomes = []
    for number, residue in active.items():
        if residue.name not in SIDECHAINS or number in protected:
            continue
        ref, local_frame = observed_rotamers.get(number, (reference.get(number), reference_frame))
        chain, tips = SIDECHAINS[residue.name]
        required = set(chain + tips + ('C',))
        if (not ref or ref.name != residue.name
                or not all(required <= model.atoms.keys() for model in (residue, ref))):
            continue
        ca = residue.atoms['CA'].xyz
        nitrogens = positions(residue, tips)
        tip = np.mean(nitrogens, axis=0)
        inward, radial, near_pocket = pocket_intrusion(ca, tip, frame)
        template_gap = bool(open_donors) and all(number not in donor or donor[number].name not in SIDECHAINS
                                                for donor in open_donors)
        occupies_pocket = template_gap and np.min(length(nitrogens-center)) < POCKET_CLEARANCE
        ref_ca = ref.atoms['CA'].xyz
        ref_center = local_frame[0]
        in_scope = (near_pocket or ((number in stems or number in observed_rotamers)
                    and length(ca-center) <= length(ref_ca-ref_center)+2))
        intrusive = in_scope and radial >= .5 and (inward >= .75 or radial >= 1.5)
        if (np.dot(ca-center, axis) < 0 or not (intrusive or occupies_pocket)
                or not outward_reference(ref, local_frame, tips)):
            continue
        ref_tip = np.mean(positions(ref, tips), axis=0)
        ref_outward = length(ref_tip-ref_center)-length(ref_ca-ref_center)
        similar_rotamer = (np.dot(local_direction(residue, tip-ca),
                                  local_direction(ref, ref_tip-ref_ca)) > MIN_TURN_COSINE)
        if not occupies_pocket and similar_rotamer and min(max(inward, radial), ref_outward) < 2:
            continue
        outcome = {'residue': number, 'type': residue.name}
        outcomes.append(outcome)
        if occupies_pocket:
            outcome['minimum_tip_distance'] = POCKET_CLEARANCE
        if supported_contact(active, other, number, nitrogens, retain_salt_bridge=not occupies_pocket):
            outcome['status'] = 'retained_contact'
            continue
        prior = start.get(number)
        if (number not in observed_rotamers and prior and prior.name == residue.name and required <= prior.atoms.keys()
                and source_frame and outward_reference(prior, source_frame, tips)):
            ref = prior
        neighbors = [a for n, site in active.items() for a in site.atoms.values()
                     if a.element not in ('H', 'D') and n != number
                     and length(a.xyz-ca) < 10]
        neighbors.extend(a for a in other if length(a.xyz-ca) < 10)
        coordinates = rotamer(residue, ref, chain, tips, center, axis, neighbors,
                              outcome.get('minimum_tip_distance', 0))
        if coordinates is None:
            outcome['status'] = 'unresolved'
            continue
        for name, xyz in coordinates.items():
            atom = residue.atoms[name]
            line = rows[atom.line]
            rows[atom.line] = line[:30]+''.join(f'{x:8.3f}' for x in xyz)+line[54:]
            atom.xyz = xyz
        new_tip = np.mean(positions(residue, tips), axis=0)
        after, radial_after, _ = pocket_intrusion(ca, new_tip, frame)
        outcome.update(status='corrected', before=round(float(inward), 3),
                       after=round(float(after), 3), radial_before=round(float(radial), 3),
                       radial_after=round(float(radial_after), 3))
    return ''.join(rows), outcomes


def review_model(target, path, root, *, source=None, contacts=(), guided=(), use_experimental=True):
    path = Path(path)
    inactive = Path(root)/'pdbs'/pu.family_from_protid(target)/f'{target}.inactive.pdb'
    corrected, outcomes = restore(target, path.read_text(), inactive.read_text() if inactive.is_file() else None,
                                  source=Path(source).read_text() if source else None, contacts=contacts)
    if guided:
        residues, _ = read_model(corrected)
        frame = pocket_frame(target, residues)
        if frame is not None:
            stems = outward_template_stems(target)
            for n in guided:
                residue = residues[n]
                _, tips = SIDECHAINS[residue.name]
                tip = np.mean(positions(residue, tips), axis=0)
                ca = residue.atoms['CA'].xyz
                inward, radial, near_pocket = pocket_intrusion(ca, tip, frame)
                if (near_pocket or n in stems) and radial >= .5 and (inward >= .75 or radial >= 1.5):
                    outcomes.append({'residue': n, 'type': residue.name, 'status': 'unresolved'})
    if use_experimental:
        outcomes.extend({'residue': n, 'status': 'template_mismatch'}
                        for n in sorted(mismatched_template_sites(target, corrected)))
    if any(item['status'] == 'corrected' for item in outcomes):
        path.write_text(corrected)
    return outcomes


def repair_contacts(target, text, inactive, contacts):
    """Give geometry repair room to move the backbone while keeping exposed tips outside."""
    if not target.startswith('OR'):
        return [], set()
    active, other = read_model(text)
    comparison, _ = read_model(inactive)
    frame, comparison_frame = (pocket_frame(target, model) for model in (active, comparison))
    if frame is None or comparison_frame is None:
        return [], set()
    center, axis = frame
    _, audit = restore(target, text, inactive, contacts=contacts)
    suspect = {item['residue']: item for item in audit if item['status'] in ('corrected', 'unresolved')}
    protected = protected_sites(target)
    stems = outward_template_stems(target)
    for item in contacts:
        if item.get('hard'):
            protected.update((item['res1'], item['res2']))
    restraints = []
    source_oriented = set()
    anchors = [site_number(target, bw) for bw in POCKET]
    for n, residue in active.items():
        if n in protected or residue.name not in SIDECHAINS:
            continue
        chain, tips = SIDECHAINS[residue.name]
        ref = comparison.get(n)
        required = set(chain+tips)
        if (not ref or ref.name != residue.name
                or not all(required <= r.atoms.keys() for r in (residue, ref))
                or not outward_reference(ref, comparison_frame, tips)):
            continue
        ca = residue.atoms['CA'].xyz
        depth = float(np.dot(ca-center, axis))
        radius = max(15, length(ref.atoms['CA'].xyz-comparison_frame[0])+2) if n in stems else 15
        if not (0 <= depth <= 12 and length(ca-center) <= radius):
            continue
        source_outward = outward_reference(residue, frame, tips)
        if not source_outward and n not in suspect:
            continue
        if supported_contact(active, other, n, positions(residue, tips),
                             retain_salt_bridge='minimum_tip_distance' not in suspect.get(n, {})):
            continue
        donor, structure = (residue, active) if source_outward else (ref, comparison)
        end_name = 'NZ' if residue.name == 'LYS' else 'CZ'
        end = donor.atoms[end_name].xyz
        donor_ca = donor.atoms['CA'].xyz
        reach = length(end-donor_ca)
        for anchor in anchors:
            if (anchor != n and anchor in active and anchor in structure
                    and all('CA' in model[anchor].atoms for model in (active, structure))):
                point = structure[anchor].atoms['CA'].xyz
                observed = length(end-point)
                current = length(ca-active[anchor].atoms['CA'].xyz)
                if observed-length(donor_ca-point) >= .75:
                    lower = min(observed-1.5, current+.8*reach)
                    upper = max(observed, current)+reach+1.5
                    restraints.append(f'contact hard {n} {end_name} {anchor} CA {lower:.3f} {upper:.3f} 100')
                    if source_outward:
                        source_oriented.add(n)
    return restraints, source_oriented
