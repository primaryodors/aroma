"""REEC integration shared by dohm and fixfail; MODELLER stays selectable."""
import argparse
import contextlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from reec_reports import report_path

ROOT = Path(__file__).resolve().parents[1]
HM = ROOT / 'hm'
TEMPLATE_REMARK = 'REMARK 265 HM_TEMPLATES:'
REPAIR_REMARK = 'REMARK 265 HM_REPAIR:'
sys.path.insert(0, str(ROOT))
from data import protutils as pu
from data.disulfides import pdb_disulfides


class CandidateRejected(ValueError):
    """A modeled candidate failed validation and can be retried."""
    def __init__(self, message, report=None):
        super().__init__(message)
        self.report = Path(report) if report is not None else None


def requested(args, default='modeller'):
    backend = os.environ.get('AROMA_HM_BACKEND', default)
    for i, arg in enumerate(args):
        if arg in ('--backend', '-k') and i + 1 < len(args):
            backend = args[i + 1]
        elif arg.startswith(('--backend=', '-k=')):
            backend = arg.split('=', 1)[1]
        elif arg.startswith('-k') and len(arg) > 2:
            backend = arg[2:]
    if backend not in ('reec', 'modeller'):
        raise ValueError('Backend must be reec or modeller')
    return backend == 'reec'


def legacy_backend_args(args):
    result = []
    index = 0
    while index < len(args):
        if args[index] in ('--backend', '-k'):
            index += 2
        elif args[index].startswith(('--backend=', '-k')):
            index += 1
        else:
            result.append(args[index])
            index += 1
    return result


@contextlib.contextmanager
def directory(path):
    previous = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def command(args):
    print(' '.join(str(x) for x in args), flush=True)
    subprocess.run([str(x) for x in args], cwd=ROOT, check=True)


@contextlib.contextmanager
def workspace(prefix, keep=False):
    path = Path(tempfile.mkdtemp(prefix=prefix, dir=ROOT / 'tmp'))
    try:
        yield path
    except BaseException:
        print(f'REEC work files retained: {path}', file=sys.stderr)
        raise
    else:
        if keep:
            print(f'REEC work files retained: {path}')
        else:
            shutil.rmtree(path)


class ModelingArgumentParser(argparse.ArgumentParser):
    def parse_known_args(self, args=None, namespace=None):
        values = list(sys.argv[1:] if args is None else args)
        if '--ligand-contact' in self._option_string_actions:
            expanded = []
            i = 0
            while i < len(values):
                flag = values[i]
                if flag == '--':
                    expanded.extend(values[i:])
                    break
                if flag.startswith(('--ligand-contact=', '-lc=')):
                    option, value = flag.split('=', 1)
                    values[i:i+1] = [option, value]
                    flag = option
                if flag in ('-lc', '--ligand-contact') and i+2 < len(values) and not any(v.startswith('-') for v in values[i+1:i+3]):
                    expanded.extend(values[i:i+3])
                    i += 3
                    numeric = False
                    if i < len(values):
                        try:
                            float(values[i])
                            numeric = True
                        except ValueError:
                            numeric = values[i] == 'auto'
                    if numeric:
                        expanded.append(values[i])
                        i += 1
                    else:
                        expanded.append('auto')
                else:
                    expanded.append(flag)
                    i += 1
            values = expanded
        return super().parse_known_args(values, namespace)


def parser(repair=False):
    p = ModelingArgumentParser(description=('Receptor repair' if repair else 'Receptor homology modeling')
                                + ' (REEC or MODELLER)', allow_abbrev=False,
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter,
                                epilog='Short aliases are case-sensitive. Options may appear between positional arguments.')
    p.add_argument('receptor', help='Receptor ID; append i for inactive repair')
    p.add_argument('legacy', nargs='*', help='Explicit ligand name or input PDB (mandatory with -lc), followed by actions: reset, fit, predock, loop, dock')
    p.add_argument('--backend', choices=['reec', 'modeller'], default='reec', help='Modeling engine')
    p.add_argument('--template', action='append', default=[], help='PDB template; repeat for an ensemble')
    p.add_argument('--chain', default='A', help='Template protein chain')
    p.add_argument('--alignment', type=Path, help='PIR alignment; target ID is the receptor ID')
    p.add_argument('--contacts', type=Path, action='append', default=[], help='Additional contact file; repeatable')
    if repair:
        p.epilog += ' Ligand contacts require an explicit ligand name or ligand-containing input PDB and a separate -lc flag for each triple.'
        p.epilog += ' Schiff-linked inputs are detected automatically from saved topology or the cached ligand SDF and adduct geometry; repair currently requires REEC. Fresh docking retains a separate adduct artifact and restores an unreacted receptor.'
        p.add_argument('--ligand-contact', nargs=3, action='append', default=[],
                       metavar=('PROTEIN_ATOM','LIGAND_ATOM','[DISTANCE]'),
                       help='Repeatable ligand contact: residue number or BW[:ATOM], ligand atom, optional distance in angstroms (default 2.8 for heavy atoms, typed reference for hydrogens); omitted ATOM means EXTENT')
    p.add_argument('--output', type=Path, help='Publish here instead of the receptor model')
    p.add_argument('--iterations', type=int, help='Initial modeling iteration budget')
    p.add_argument('--models', type=int, help='Override the workflow ensemble size')
    p.add_argument('--seed', type=int, default=0, help='Reproducible REEC starting-conformation seed')
    p.add_argument('--anneal-steps', type=int, default=0, help='Targeted Monte Carlo rounds; disabled by default, use 64 to enable')
    p.add_argument('--anneal-temperature', type=float, default=12, help='Initial annealing temperature in REEC score units')
    p.add_argument('--anneal-residues', help='Comma-separated residue numbers; defaults to receptor binding-site residues')
    p.add_argument('--backbone-steps', type=int, default=0, help='Optional bounded local backbone proposals')
    p.add_argument('--backbone-range', help='Fixed endpoint residues as FIRST:LAST, spanning 3-12 residues')
    p.add_argument('--backbone-angle', type=float, default=3, help='Local proposal angle, at most 5 degrees')
    p.add_argument('--max-attempts', type=int, default=0 if repair else 3,
                   help='Maximum attempts; fixfail defaults to unbounded retries, dohm to 3; 0 means unbounded')
    p.add_argument('--keep-work', action='store_true', help='Retain PIR, template, and contact files')
    p.set_defaults(coordinate_metals=False)
    if not repair:
        p.add_argument('--coordinate-metals', action='store_true', help='Opt-in metal placement after dohm processing; default off')
    p.add_argument('--skip-reshape', action='store_true', help='Repair the supplied conformation directly')
    aliases = {'backend': '-k', 'template': '-t', 'chain': '-C', 'alignment': '-a',
               'contacts': '-c', 'ligand_contact': '-lc',
               'output': '-o', 'iterations': '-i', 'models': '-m',
               'anneal_steps': '-A', 'anneal_temperature': '-u', 'anneal_residues': '-R',
               'backbone_steps': '-b', 'backbone_range': '-B', 'backbone_angle': '-v',
               'max_attempts': '-n', 'keep_work': '-w', 'coordinate_metals': '-M',
               'skip_reshape': '-r'}
    for action in p._actions:
        if not action.option_strings or any(not option.startswith('--') for option in action.option_strings):
            continue
        alias = aliases.get(action.dest, '-' + action.dest[0])
        if alias in p._option_string_actions:
            raise ValueError(f'Duplicate CLI alias: {alias}')
        action.option_strings.insert(0, alias)
        p._option_string_actions[alias] = action
    return p


def receptor(value):
    state = 'inactive' if value.lower().endswith('i') else 'active'
    if value.lower().endswith(('a', 'i')):
        value = value[:-1]
    value = value.upper()
    pu.load_prots()
    if value not in pu.prots:
        raise ValueError(f'Unknown receptor: {value}')
    return value, state


def template_argument(value):
    if '=' in value:
        name, path = value.split('=', 1)
        return f'{name}={Path(path).resolve()}'
    return str(Path(value).resolve())


def target_alignment(rcp, path, template=None, chain='A'):
    sequence = pu.prots[rcp]['sequence']
    prefix = ''
    if template:
        codes = dict(zip(
            'ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(),
            'ACDEFGHIKLMNPQRSTVWY'))
        present = set()
        numbered = True
        for line in Path(template).read_text().splitlines():
            if not line.startswith('ATOM  ') or line[12:16].strip() != 'CA' or line[21] not in (' ', chain):
                continue
            number = int(line[22:26])
            if not 1 <= number <= len(sequence) or codes.get(line[17:20]) != sequence[number-1] or number in present:
                numbered = False
                break
            present.add(number)
        if numbered and present:
            row = ''.join(amino if i in present else '-' for i, amino in enumerate(sequence, 1))
            name = Path(template).stem
            prefix = f'>P1;{name}\nstructureX:{name}:FIRST:{chain}::::::\n{row}*\n'
    path.write_text(prefix + f'>P1;{rcp}\nsequence:{rcp}:1:A::::::\n{sequence}*\n')


def validated_alignment(rcp, work, chain='A'):
    if not re.fullmatch(r'OR5K\d+', rcp):
        return None
    source = ROOT / 'pdbs' / '_validated' / 'OR5K1.active.pdb'
    if not source.is_file():
        raise ValueError(f'Validated OR5K1 template is missing: {source}')
    rows = {}
    for line in (ROOT / 'data' / 'sequences_aligned.txt').read_text().splitlines():
        parts = line.split()
        if parts and parts[0] in ('OR5K1', rcp):
            rows[parts[0]] = parts[1]
    for name in ('OR5K1', rcp):
        if name not in rows or rows[name].replace('-', '') != pu.prots[name]['sequence']:
            raise ValueError(f'GPCR alignment does not match the sequence for {name}')
    codes = dict(zip(
        'ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(),
        'ACDEFGHIKLMNPQRSTVWY'))
    present = {}
    for line in source.read_text().splitlines():
        if not line.startswith('ATOM  ') or line[12:16].strip() != 'CA' or line[21] not in (' ', chain):
            continue
        number = int(line[22:26])
        sequence = pu.prots['OR5K1']['sequence']
        if (line[26].strip() or number in present or not 1 <= number <= len(sequence)
                or codes.get(line[17:20]) != sequence[number-1]):
            raise ValueError('Validated OR5K1 residue numbering does not match its sequence')
        present[number] = True
    if not present:
        raise ValueError(f'Validated OR5K1 has no CA atoms in chain {chain}')
    position = 0
    template_row = ''
    for amino in rows['OR5K1']:
        if amino != '-':
            position += 1
        template_row += amino if amino == '-' or position in present else '-'
    width = max(len(template_row), len(rows[rcp]))
    template = work / f'{rcp}_tpl.pdb'
    shutil.copyfile(source, template)
    ali = work / f'{rcp}.validated.ali'
    ali.write_text(f'>P1;{rcp}_tpl\nstructureX:{rcp}_tpl:FIRST:{chain}:LAST:{chain}::::\n'
                   f'{template_row.ljust(width, "-")}*\n>P1;{rcp}\nsequence:{rcp}:1:A::::::\n'
                   f'{rows[rcp].ljust(width, "-")}*\n')
    return ali, [f'{rcp}_tpl={template}'], 'pdbs/_validated/OR5K1.active.pdb'


def rcsb_ids(values):
    return tuple(dict.fromkeys(value.lower() for value in values
                               if re.fullmatch(r'[1-9][a-zA-Z0-9]{3}', value)))


def pdb_template_ids(text):
    lines = text.splitlines()
    identifiers = rcsb_ids(value for line in lines if line.startswith(TEMPLATE_REMARK)
                           for value in line[len(TEMPLATE_REMARK):].split())
    return identifiers or rcsb_ids(line[62:66].strip() for line in lines if line.startswith('HEADER'))


def template_remarks(values):
    identifiers = rcsb_ids(values) or ('unknown',)
    return [f'{TEMPLATE_REMARK} {" ".join(identifiers[i:i+11])}'
            for i in range(0, len(identifiers), 11)]


def metadata(rcp, source=None, *, repair_note='', template_ids=()):
    lines = []
    if source:
        text = Path(source).read_text()
        lines = [line for line in text.splitlines() if line.startswith('REMARK   1 ')]
        lines.extend(template_remarks(pdb_template_ids(text) or template_ids))
    if repair_note:
        lines.append(f'{REPAIR_REMARK} {repair_note}')
    for name, region in pu.prots[rcp].get('region', {}).items():
        if name.startswith(('TMR', 'HXR')):
            lines.append(f'REMARK 650 HELIX {name} {region["start"]} {region["end"]}')
    for tag, residue in pu.prots[rcp].get('bw', {}).items():
        lines.append(f'REMARK 800 SITE BW {tag} {residue}')
    lines.extend(pu.bw_indel_metadata(rcp))
    return lines


def receptor_frame(rcp, text):
    """Use the same membrane and BW anchors as UPRIGHT/BWCENTER, by rigid rotation."""
    from reec_review import sub, dot, cross

    def unit(v):
        length = math.sqrt(dot(v, v))
        if length < 1e-8:
            raise ValueError('Degenerate receptor orientation anchors')
        return tuple(x / length for x in v)

    def mean(points):
        return tuple(sum(p[i] for p in points) / len(points) for i in range(3))

    lines = text.splitlines()
    ca = {int(s[22:26]): tuple(float(s[i:i+8]) for i in (30, 38, 46))
          for s in lines if s.startswith('ATOM  ') and s[12:16].strip() == 'CA'}
    extracellular, cytoplasmic = [], []
    regions = pu.prots[rcp]['region']
    if any(f'TMR{h}' not in regions for h in range(1, 8)):
        raise ValueError('Receptor orientation requires TMR1 through TMR7 annotations')
    for helix in range(1, 8):
        region = regions[f'TMR{helix}']
        start = [ca[n] for n in range(region['start'], region['start'] + 4)]
        end = [ca[n] for n in range(region['end'] - 3, region['end'] + 1)]
        extracellular.extend(start if helix % 2 else end)
        cytoplasmic.extend(end if helix % 2 else start)
    y = unit(sub(mean(extracellular), mean(cytoplasmic)))
    centers = []
    for name in ('TMR1', 'TMR4'):
        region = regions[name]
        centers.append(mean([ca[n] for n in range(region['start'], region['end'] + 1)]))
    direction = sub(centers[1], centers[0])
    z = unit(sub(direction, tuple(c * dot(direction, y) for c in y)))
    x = cross(y, z)
    center = mean([ca[pu.resno_from_bw(rcp, f'{h}.50')] for h in range(1, 8)])
    for i, line in enumerate(lines):
        if line.startswith(('ATOM  ', 'HETATM')):
            point = sub(tuple(float(line[j:j+8]) for j in (30, 38, 46)), center)
            values = [dot(point, axis) for axis in (x, y, z)]
            if any(v < -999.999 or v > 9999.999 for v in values):
                raise ValueError('Oriented coordinates exceed PDB capacity')
            lines[i] = line[:30] + ''.join(f'{v:8.3f}' for v in values) + line[54:]
    return '\n'.join(lines) + '\n'


def publish(model, destination, remarks, orient=None):
    from reec_review import inspect
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    body = model.read_text()
    if orient:
        body = receptor_frame(orient, body)
    text = '\n'.join(remarks) + '\n' + body
    temp = destination.with_name(destination.name + f'.reec-{os.getpid()}')
    temp_report = Path(str(temp) + '.json')
    report = json.loads(report_path(model).read_text())
    if not report.get('valid'):
        raise ValueError('A failed model cannot be published')
    # Re-evaluate selected contact distances after PDB coordinate rounding.
    atoms = {(int(s[22:26]), s[12:16].strip()): tuple(float(s[i:i+8]) for i in (30, 38, 46))
             for s in body.splitlines() if s.startswith(('ATOM  ', 'HETATM'))}
    for contact in report['contacts']:
        distance = math.dist(atoms[contact['res1'], contact['atom1']],
                             atoms[contact['res2'], contact['atom2']])
        contact['distance'] = distance
        contact['violation'] = max(0, contact['min'] - distance, distance - contact['max'])
    report['mandatory_violations'] = sum(c['hard'] and c['violation'] > .05 for c in report['contacts'])
    if report['mandatory_violations']:
        raise ValueError('Mandatory contacts failed after PDB coordinate rounding')
    try:
        temp.write_text(text)
        temp_report.write_text(json.dumps(report, indent=2) + '\n')
        review = inspect(temp)
        if not review['valid']:
            raise ValueError(f'Serialized PDB failed independent review: {review["failures"]}')
        report['serialized_geometry'] = {k: v for k, v in review.items()
                                         if k not in ('model', 'optimizer_report')}
        report['receptor_frame'] = bool(orient)
        temp_report.write_text(json.dumps(report, indent=2) + '\n')
        os.replace(temp, destination)
        os.replace(temp_report, str(destination) + '.json')
    finally:
        temp.unlink(missing_ok=True)
        temp_report.unlink(missing_ok=True)


def model(rcp, args, work, templates, alignment, contacts, environment=None, fit_environment=False,
          environment_hydrogens=False):
    contact_file = work / 'receptor.contacts'
    contact_file.write_text('\n'.join(contacts) + '\n')
    result = work / 'result.pdb'
    cmd = [ROOT / 'bin/reec', '--alignment', alignment, '--target', rcp,
           '--output', result, '--iterations', args.iterations, '--models', args.models,
           '--contacts', contact_file, '--chain', args.chain, '--seed', getattr(args, 'seed', 0)]
    cmd.extend(['--anneal-steps', getattr(args, 'anneal_steps', 0),
                '--anneal-temperature', getattr(args, 'anneal_temperature', 12),
                '--clash-scale', getattr(args, 'clash_scale', 1.)])
    if getattr(args, 'anneal_residues', None):
        cmd.extend(['--anneal-residues', args.anneal_residues])
    if getattr(args, 'backbone_steps', 0):
        cmd.extend(['--backbone-steps', args.backbone_steps, '--backbone-range', args.backbone_range,
                    '--backbone-angle', args.backbone_angle])
    for template in templates:
        cmd.extend(['--template', template])
    if getattr(args, 'candidate_prefix', None):
        cmd.extend(['--candidate-prefix', args.candidate_prefix])
    if getattr(args, 'retain_rejected', False):
        cmd.append('--nofail')
    for contact in args.contacts:
        cmd.extend(['--contacts', contact.resolve()])
    if environment:
        cmd.extend(['--environment', environment])
        if fit_environment:
            cmd.append('--fit-environment')
        if environment_hydrogens:
            cmd.append('--environment-hydrogens')
    try:
        command(cmd)
    except subprocess.CalledProcessError as exc:
        # Retain the numerical evidence even when the candidate cannot be published.
        failure = ROOT / 'tmp' / f'{rcp}.reec-failure.json'
        report = Path(str(result) + '.json')
        if report.exists():
            shutil.copyfile(report, failure)
            print(f'Validation report: {failure}', file=sys.stderr)
        if exc.returncode == 2:
            if result.is_file():
                args.last_rejected_model = result
            raise CandidateRejected('REEC rejected the candidate ensemble', report if report.exists() else None) from exc
        raise
    return result


def run_dohm(argv):
    from dohm import main
    return main(argv)


def run_fixfail(argv):
    from fixfail import main
    return main(argv)


def entrypoint(function, argv):
    try:
        (ROOT / 'tmp').mkdir(exist_ok=True)
        return function(argv)
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        print(f'Modeling workflow: {error}', file=sys.stderr)
        return 1
