import sys
import re
import os
import os.path
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

script_dir = os.path.dirname(os.path.abspath(__file__))
root_dir = os.path.dirname(script_dir)
sys.path.insert(0, root_dir)
from modeling_backend import options as backend_options, api as backend_api, prepare, construct, forwarded_options, publication_guard, finalize
from reec_backend import receptor, directory, CandidateRejected, pdb_template_ids, template_remarks
from data.preparation import generate_prepared_output
from modeling_backend import preserve_environment_labels, inward_contact_failures
import schiff
import math


def protein_contact_selector(value):
    return re.fullmatch(r'[1-9][0-9]*(?:\.[0-9]+)?(?::[0-9]?[A-Z]+[0-9]?)?', value) is not None


def ligand_contact_triples(protid, triples):
    from data.protutils import resno_from_bw
    result = []
    for protein_atom, ligand_atom, value in triples:
        if not protein_contact_selector(protein_atom):
            raise ValueError(f'Invalid protein contact: {protein_atom}')
        residue, _, atom = protein_atom.partition(':')
        number = resno_from_bw(protid, residue) if '.' in residue else int(residue)
        if not number:
            raise ValueError(f'BW position is absent: {protein_atom}')
        if not re.fullmatch(r'[A-Za-z][A-Za-z0-9]*', ligand_atom):
            raise ValueError(f'Invalid ligand atom: {ligand_atom}')
        distance = None if value == 'auto' else float(value)
        if distance is not None and (not math.isfinite(distance) or distance <= 0):
            raise ValueError('Contact distance must be positive and finite')
        result.append((ligand_atom, f'{number}:{atom or "EXTENT"}', distance))
    return result


def repair_dock_path(root, family, protid, odor, mode):
    token = odor['full_name'].replace(' ', '_')
    return Path(root) / 'out' / family / protid / f'{protid}~{token}.{mode}.dock'


def repair_dock_command(protid, odor, mode):
    return ['/bin/bash', './dock.sh', protid, odor['full_name'], 'noa' if mode == 'inactive' else 'noi']


def repair_reshape_script(protid, mode, skip=False):
    if skip:
        return None
    state = 'i' if mode == 'inactive' else 'a'
    if protid.startswith('OR'):
        family = int(re.match(r'OR([0-9]+)', protid).group(1))
        stem = 'OR_ClassI' if family >= 50 else 'OR_ClassII'
    elif protid.startswith('TAAR'):
        stem = 'TAAR'
    elif protid.startswith('VN1R'):
        stem = 'VN1R'
    else:
        stem = 'GPCR'
    script = Path(root_dir) / 'data' / f'{stem}_{state}.ic'
    if script.is_file():
        return script
    print(f'No reshape script for {protid} ({mode}); repairing the supplied conformation directly.',
          flush=True)
    return None


def repair_input(input_arg, protid, family, mode):
    """Resolve a PDB path or a ligand's canonical dock-output filename."""
    from data.odorutils import find_odorant
    candidate = Path(input_arg)
    if not candidate.is_absolute():
        candidate = Path(root_dir) / candidate
    odor_name = input_arg.split('~', 1)[-1]
    odor_name = re.sub(r'\.(?:active|inactive)\.model[0-9]+\.pdb$', '', odor_name)
    odor = find_odorant(odor_name)
    if candidate.is_file():
        return candidate.resolve(), odor
    names = [input_arg]
    if odor:
        names.insert(0, odor['full_name'].replace(' ', '_'))
    for name in names:
        path = Path(root_dir) / 'out' / family / protid / f'{protid}~{name}.{mode}.model1.pdb'
        if path.is_file():
            return path.resolve(), odor
    return None, odor


def repair_ligand_reference(input_pdb, odor):
    """Use the cached structure for the isomer that produced a docked pose."""
    if not odor:
        return None
    name = odor['full_name']
    path = Path(input_pdb)
    model = re.fullmatch(r'(.+)\.model([1-9][0-9]*)\.pdb', path.name)
    if model:
        report = path.with_name(model[1] + '.dock')
        if report.is_file():
            selected = False
            with report.open() as stream:
                for line in stream:
                    if line.startswith('Pose: '):
                        if selected:
                            break
                        selected = line[6:].strip() == model[2]
                    elif selected and line.startswith('Isomer: '):
                        name = line[8:].strip()
                        break
    if not name or '/' in name or '\\' in name:
        raise ValueError('Invalid ligand name in dock report')
    cached = Path(root_dir) / 'sdf' / (name.replace(' ', '_') + '.sdf')
    return cached if cached.is_file() else None


def repair_template_sequence(path, length, chain):
    codes = dict(zip(
        'ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
        'ARNDCEQGHILKMFPSTWYV'))
    residues = ['-'] * length
    with open(path) as template:
        for line in template:
            if not line.startswith('ATOM  ') or line[21] not in (chain, ' '):
                continue
            number = int(line[22:26])
            # Schiff annotation can append a hydrogen record for an earlier residue.
            if 1 <= number <= length and residues[number-1] == '-':
                residues[number-1] = codes.get(line[17:20], '.')
    return ''.join(residues)


def main(argv=None):
    options = backend_options(sys.argv[1:] if argv is None else argv, repair=True)
    options.repair_rejected = True
    prepare(options)
    engine = backend_api(options)
    Environ, DOPEHRLoopModel = engine.Environ, engine.DOPEHRLoopModel
    Selection, RigidBody = engine.Selection, engine.RigidBody
    secondary_structure, forms, features, physical = engine.secondary_structure, engine.forms, engine.features, engine.physical
    autosched = engine.autosched
    sys.argv = [sys.argv[0], options.receptor] + options.legacy
    os.chdir(root_dir)
    import data.globals
    import data.protutils
    import data.odorutils
    import data.dyncenter
    from data.disulfides import pdb_disulfides
    from data.metal_sites import ligand_dependent_metal_elements, remove_metal_ions

    data.protutils.load_prots()
    data.odorutils.load_odors()
    protid, mode = receptor(options.receptor)
    _, pocket = data.dyncenter.receptor_pocket(protid)
    runtime_metals = ligand_dependent_metal_elements(pocket)
    fam = data.protutils.family_from_protid(protid)
    origpdb = f"pdbs/{fam}/{protid}.{mode}.pdb"
    data.protutils.ensure_bw_metadata(protid, Path(root_dir) / origpdb)
    data.protutils.ensure_bw_metadata(protid, Path(root_dir) / f'pdbs/{fam}/{protid}.inactive.pdb')
    output_pdb = options.output or Path(root_dir) / origpdb
    output_pdb.parent.mkdir(parents=True, exist_ok=True)
    actions = {'reset', 'fit', 'predock', 'loop', 'dock'}
    if options.output and actions.intersection(options.legacy) & {'dock', 'loop'}:
        raise ValueError('Dock actions use the receptor model path; omit --output')
    if mode == 'inactive' and 'reset' in options.legacy:
        raise ValueError('Reset builds active models; omit reset for inactive repair')
    input_arg = (options.legacy[0] if options.legacy and options.legacy[0] not in actions
                 and not protein_contact_selector(options.legacy[0]) else None)
    inppdb = origpdb
    odor = False
    if input_arg:
        candidate, odor = repair_input(input_arg, protid, fam, mode)
        if candidate is not None:
            inppdb = str(candidate)
        elif not odor or not actions.intersection(options.legacy) & {'fit', 'predock', 'reset'}:
            if odor:
                name = odor['full_name'].replace(' ', '_')
                expected = f'out/{fam}/{protid}/{protid}~{name}.{mode}.model1.pdb'
                raise ValueError(f'Docked repair source is absent: {expected}. The ligand was recognized, '
                                 'but a completed model PDB is unavailable. Finish the dock or use fit to prepare a source.')
            raise ValueError(f'Input file not found: {input_arg}')

    # If PDB files get too wonky, you can kill the fixfail.py process and rerun it with the reset argument.
    doreset = False
    if "reset" in sys.argv:
        # Rebuild the unmodified HM structure.
        cmd = [sys.executable, "hm/dohm.py", protid] + forwarded_options(options)
        data.globals.wait_cool_cpu()
        print(" ".join(cmd))
        try:
            subprocess.run(cmd, check=True)
        except subprocess.CalledProcessError as exc:
            if exc.returncode != 2 or not Path(origpdb).is_file():
                raise
            print('Reset candidate rejected; generating fresh repair candidates.', file=sys.stderr)
        else:
            doreset = True

    delete_inppdb = False

    tokens = [value for value in options.legacy[(1 if input_arg else 0):] if value not in actions]
    if tokens:
        raise ValueError('Ligand contacts require -lc PROTEIN_ATOM LIGAND_ATOM DISTANCE for each contact')
    inward_contacts = ligand_contact_triples(protid, options.ligand_contact)
    if {'loop', 'dock', 'fit', 'predock'}.intersection(options.legacy) and not odor:
        raise ValueError('Docking and fitting actions require an odorant')
    preparation_tools = []
    if odor:
        preparation_tools.append('bin/cavity_search')
    if 'fit' in options.legacy:
        preparation_tools.append('bin/cavity_fit')
    if inward_contacts:
        preparation_tools.append('bin/poslig')
    if preparation_tools:
        subprocess.run(['make', *preparation_tools], check=True)
    if odor:
        cavity_source = origpdb if doreset or 'fit' in options.legacy else inppdb
        delcav = str(Path(cavity_source).with_suffix('.cvty'))
        with open('data/cavopts.json', 'r') as file:
            cavopts = json.load(file)
        cmd = ['bin/cavity_search', '-p', cavity_source, '-o', delcav, *cavopts]
        print(' '.join(cmd))
        generate_prepared_output(cmd, delcav, before_run=data.globals.wait_cool_cpu)

    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    os.chdir("..")

    if "fit" in sys.argv:
        # Perform a cavity fitting calculation on the ligand and receptor model.
        if not odor:
            print("An odorant is required for cavity prefit.")
            exit()
        origcvty = origpdb.replace(".pdb", ".cvty")
        sdfname = data.odorutils.ensure_sdf_exists(odor["full_name"])
        inppdb = f"tmp/{protid}.fit.pdb"
        delete_inppdb = True
        cmd = ["bin/cavity_fit", origpdb, origcvty, sdfname, "-a", "-c", "65536", "-n", "1", "-o", inppdb]
        data.globals.wait_cool_cpu()
        print(" ".join(cmd))
        generate_prepared_output(cmd, inppdb)

    if "predock" in sys.argv or (doreset and not "fit" in sys.argv):
        # Perform an active-state dock on the new model...
        if odor:
            predock_model = repair_dock_path(root_dir, fam, protid, odor, mode).with_suffix('.model1.pdb')
            previous_model = predock_model.stat().st_mtime_ns if predock_model.exists() else None
            cmd = repair_dock_command(protid, odor, mode)
            data.globals.wait_cool_cpu()
            print(" ".join(cmd))
            subprocess.run(cmd, check=True)
            if (not delete_inppdb and predock_model.is_file()
                    and predock_model.stat().st_mtime_ns != previous_model):
                inppdb = str(predock_model)

    source_disulfides = pdb_disulfides(origpdb)
    canonical = tuple(sorted((data.protutils.resno_from_bw(protid, "3.25") or 0,
                              data.protutils.resno_from_bw(protid, "45.50") or 0)))
    if all(canonical) and all(data.protutils.aalet_at_resno(protid, r) == 'C' for r in canonical):
        if canonical not in source_disulfides:
            source_disulfides.append(canonical)
    disulfide_code = "\n".join(f"CONECT {first} SG {second} SG" for first, second in source_disulfides)

    tries = 0
    limit = options.max_attempts
    base_seed = options.seed
    base_iterations = options.iterations if options.iterations is not None else (3000 if options.backend == 'reec' else 300)
    base_clash_scale = getattr(options, 'clash_scale', 1.)
    success = False
    attempts = []
    log_root = Path(root_dir) / 'tmp'
    log_root.mkdir(parents=True, exist_ok=True)
    run_dir = Path(tempfile.mkdtemp(prefix=f'{protid}-fixfail-', dir=log_root))
    attempt_log = run_dir / 'attempts.json'
    ligand_reference = repair_ligand_reference(inppdb, odor)
    adducts = schiff.discover(inppdb, ligand_reference)
    if adducts and options.backend != 'reec':
        raise ValueError('Schiff-linked repair requires the REEC backend; MODELLER covalent topology is not configured')
    if adducts:
        print('Preserving Schiff linkages: '+', '.join(f'{x.residue}:{x.nitrogen}={x.carbon}' for x in adducts), flush=True)

    def record(status, reason='', report=None):
        entry = {'attempt': tries, 'seed': options.seed, 'iterations': options.iterations,
                 'clash_scale': options.clash_scale, 'status': status, 'reason': reason}
        if report is not None and Path(report).is_file():
            saved = run_dir / f'attempt-{tries}.json'
            shutil.copyfile(report, saved)
            entry['report'] = str(saved)
        attempts.append(entry)
        attempt_log.write_text(json.dumps(attempts, indent=2) + '\n')

    while not limit or tries < limit:
        tries += 1
        options.seed = (base_seed + tries - 1) % 2147483648
        options.iterations = min(100000, base_iterations * (2 ** min(tries-1, 3)))
        options.clash_scale = base_clash_scale * (2 ** min(tries-1, 2))
        os.chdir(root_dir)
        print(f'Repair attempt {tries}/{limit or "unbounded"}; seed {options.seed}; '
              f'iterations {options.iterations}; clash scale {options.clash_scale}', flush=True)
        legal = ""
        with open(origpdb, "r") as f:
            c = f.read()
            for ln in c.split("\n"):
                if ln[0:11] == "REMARK   1 ":
                    legal += ln + "\n"

        os.chdir(os.path.dirname(os.path.abspath(__file__)))
        os.chdir("..")

        cmd = ["make", "bin/ic", "bin/phew"]
        if inward_contacts:
            cmd.append("bin/poslig")
        data.globals.wait_cool_cpu()
        subprocess.run(cmd, check=True)

        print(f"Protein: {protid}\nInput PDB: {inppdb}")

        os.chdir(os.path.dirname(os.path.abspath(__file__)))
        os.chdir("..")

        prot = data.protutils.prots[protid]
        seqlen = len(prot["sequence"])
        is_helix = '-' * seqlen
        for rgid in prot["region"]:
            if rgid[0:3] != "TMR" and rgid[0:3] != "HXR": continue
            rgnse = prot["region"][rgid]
            for resno in range(rgnse["start"], rgnse["end"]+1):
                is_helix = is_helix[0:resno-1] + '*' + is_helix[resno:]
        bw45_50 = data.protutils.resno_from_bw(protid, "45.50")
        if bw45_50:
            for resno in range(bw45_50, bw45_50+9):                         # include D/E45.51 in "helix".
                is_helix = is_helix[0:resno-1] + '*' + is_helix[resno:]

        startres = 0
        if (mode=="inactive"):  tplpdb = "hm/"+protid+"i_tpl.pdb"
        else:                   tplpdb = "hm/"+protid+"_tpl.pdb"

        rshpmfn = repair_reshape_script(protid, mode, options.skip_reshape)

        shutil.copyfile(inppdb, tplpdb)
        schiff.annotate(tplpdb, adducts, ligand_reference)

        if rshpmfn is not None:
            cmd = ["bin/ic", tplpdb, str(rshpmfn), "save"]
            print(" ".join(cmd))
            data.globals.wait_cool_cpu()
            subprocess.run(cmd, check=True)

        if inward_contacts:
            staged = str(Path(tplpdb).with_suffix('.inward.pdb'))
            inward_restraints = []
            inward_checks = []
            for ligand_atom, protein_atom, distance in inward_contacts:
                cmd = ['bin/poslig', tplpdb, staged, '--receptor', 'auto' if distance is None else str(distance), ligand_atom, protein_atom]
                preparation = subprocess.run(cmd, check=True, capture_output=True, text=True)
                print(preparation.stdout, end='')
                for line in preparation.stdout.splitlines():
                    if line.startswith(('Contact restraint ', 'Contact donor ')):
                        _, kind, atom, partner, value = line.split()
                        contact = (atom, partner, float(value))
                        inward_checks.append(contact)
                        if kind == 'restraint': inward_restraints.append(contact)
                os.replace(staged, tplpdb)
        else:
            inward_restraints = []
            inward_checks = []

        haslig = False
        with open(tplpdb, 'r') as ftpl:
            cout = ""
            c = ftpl.read()
            for ln in c.split("\n"):
                if ln[0:6] == "ATOM  ":
                    resno = int(ln[22:28].strip())
                    if resno < 1 or resno > len(is_helix): continue
                    if is_helix[resno-1] == '-': continue
                    if not startres or (resno and resno<startres): startres = resno
                    cout += ln + "\n"
                if ln[0:6] == "HETATM":
                    haslig = True

        with open(inppdb, 'r') as fin:
            cin = fin.read()
            provenance = pdb_template_ids(cin)
            if inward_contacts:
                environment = [line for line in c.splitlines() if line.startswith('HETATM')]
                cin = '\n'.join(line for line in cin.splitlines() if not line.startswith('HETATM'))
                cin += '\n' + '\n'.join(environment)
            for ln in cin.split("\n"):
                if ln[0:6] == "REMARK":
                    cout = ln + "\n" + cout
                # if ln[0:6] == "ATOM  ":
                  #  resno = int(ln[22:28].strip())
                   # if resno < 1 or resno > len(is_helix): continue
                    #if is_helix[resno-1] == '-': continue
                    # if not startres or (resno and resno<startres): startres = resno
                if ln[0:6] == "HETATM":
                    ln = ln[0:23] + "999" + ln[26:]
                    cout += ln + "\n"
                    haslig = True
            with open(tplpdb, "w") as fout:
                fout.write(cout)
        schiff.annotate(tplpdb, adducts, ligand_reference, ligand_number=999)


        if inward_contacts and not haslig:
            raise ValueError('Ligand contacts require HETATM records')
        env = Environ()
        if haslig:
            env.io.hetatm = True

        class AromaReceptorModel(DOPEHRLoopModel):
            def select_loop_atoms(self):
                # Exclude most of each alpha helix from loop atoms.
                # Allow 4 residues at the beginning and end of each TM helix.
                # Exclude the entire EXR2 helix.
                prot = data.protutils.prots[protid]
                bleed = 4
                EXR2hxstart = data.protutils.resno_from_bw(protid, "45.50")
                EXR2hxend = data.protutils.resno_from_bw(protid, "45.57")
                return Selection(self.residue_range("1:A", f"{prot['region']['TMR1']['start']+bleed}:A"),
                                 self.residue_range(f"{prot['region']['TMR1']['end']-bleed}:A", f"{prot['region']['TMR2']['start']+bleed}:A"),
                                 self.residue_range(f"{prot['region']['TMR2']['end']-bleed}:A", f"{prot['region']['TMR3']['start']+bleed}:A"),
                                 self.residue_range(f"{prot['region']['TMR3']['end']-bleed}:A", f"{prot['region']['TMR4']['start']+bleed}:A"),
                                 self.residue_range(f"{prot['region']['TMR4']['end']-bleed}:A", f"{EXR2hxstart-1}:A"),
                                 self.residue_range(f"{EXR2hxend+1}:A", f"{prot['region']['TMR5']['start']+bleed}:A"),
                                 self.residue_range(f"{prot['region']['TMR5']['end']-bleed}:A", f"{prot['region']['TMR6']['start']+bleed}:A"),
                                 self.residue_range(f"{prot['region']['TMR6']['end']-bleed}:A", f"{prot['region']['TMR7']['start']+bleed}:A"),
                                 )

            def special_restraints(self, aln):
                rsr = self.restraints
                at = self.atoms

                prot = data.protutils.prots[protid]

                # TM helices and helix 8
                for rgid in prot["region"]:
                    if rgid[0:3] != "TMR": continue # and rgid[0:3] != "HXR": continue
                    rgnse = prot["region"][rgid]
                    rsr.add(secondary_structure.Alpha(self.residue_range(str(rgnse["start"])+":A", str(rgnse["end"])+":A")))
                    print("Helix "+str(rgnse["start"])+" - "+str(rgnse["end"]))

                # 45.52 - 45.58 helix
                bw45_50 = data.protutils.resno_from_bw(protid, "45.50")
                if bw45_50:
                    rsr.add(secondary_structure.Alpha(self.residue_range(str(bw45_50+2)+":A", str(bw45_50+8)+":A")))

                for first, second in source_disulfides:
                    rsr.add(forms.Gaussian(group=physical.xy_distance,
                        feature=features.Distance(at[f"SG:{first}:A"], at[f"SG:{second}:A"]),
                        mean=2.05, stdev=0.2))

                if haslig:
                    rigresno = self.residues[-1].intnum
                    rigb = RigidBody(self.residue_range(f"{rigresno}:A", f"{rigresno}:A"))
                    rsr.rigid_bodies.append(rigb)

                # Ligand-receptor contacts
                if inward_contacts:
                    restraint_pairs = inward_restraints
                    for liga, partner, distance in restraint_pairs:
                        resno, resa = partner.split(':')
                        rsr.add(forms.Gaussian(group=physical.xy_distance,
                            feature=features.Distance(at[f"{resa}:{resno}:A"],
                                                      at[f"{liga}:{rigresno}:A"]),
                                                      mean=distance, stdev=0.3))

                # 5-7 tyrosine link
                bw5_58 = data.protutils.resno_from_bw(protid, "5.58")
                bw7_53 = data.protutils.resno_from_bw(protid, "7.53")
                if bw5_58 and bw7_53:
                    if data.protutils.aalet_at_resno(protid, bw5_58) == 'Y' and data.protutils.aalet_at_resno(protid, bw7_53) == 'Y':
                        rsr.add(forms.Gaussian(group=physical.xy_distance,
                            feature=features.Distance(at["OH:"+str(bw5_58)+":A"],
                                                    at["OH:"+str(bw7_53)+":A"]),
                                                    mean=4.6, stdev=1.2))

                # 6-45 hydrogen bond
                bw6_55 = data.protutils.resno_from_bw(protid, "6.55")
                if bw6_55:
                    atom6_55 = False
                    if data.protutils.aalet_at_resno(protid, bw6_55) == 'Y':
                        atom6_55 = "OH"
                    elif data.protutils.aalet_at_resno(protid, bw6_55) == 'H':
                        atom6_55 = "NE2"
                    if atom6_55:
                        bw45_51 = bw45_50+1
                        atom45_51 = False
                        if data.protutils.aalet_at_resno(protid, bw45_51) == 'D':
                            atom45_51 = "OD1"
                        elif data.protutils.aalet_at_resno(protid, bw45_51) == 'E':
                            atom45_51 = "OE1"
                        elif data.protutils.aalet_at_resno(protid, bw45_51) == 'H':
                            atom45_51 = "NE2"
                        elif data.protutils.aalet_at_resno(protid, bw45_51) == 'N':
                            atom45_51 = "OD1"
                        elif data.protutils.aalet_at_resno(protid, bw45_51) == 'Q':
                            atom45_51 = "OE1"
                        if atom45_51:
                            rsr.add(forms.Gaussian(group=physical.xy_distance,
                                feature=features.Distance(at[atom6_55 +":"+str( bw6_55)+":A"],
                                                        at[atom45_51+":"+str(bw45_51)+":A"]),
                                                        mean=2.5, stdev=0.5))

            def special_patches(self, aln):
                for first, second in source_disulfides:
                    self.patch(residue_type='DISU', residues=(self.residues[f'{first}:A'],
                                                            self.residues[f'{second}:A']))

        if options.template or options.alignment:
            from copy import copy
            from modeling_backend import custom_alignment
            supplied = copy(options)
            tplfttl = Path(tplpdb).stem
            supplied.template = [f'{tplfttl}={Path(tplpdb).resolve()}'] + options.template
            aligned, templates, identifiers = custom_alignment(supplied, protid, Path(script_dir))
            provenance = (*provenance, *identifiers.split())
            tmpalif = str(aligned)
            tplsfttls = tuple(value.split('=', 1)[0] for value in templates)
            os.chdir(script_dir)
        else:
            seq = repair_template_sequence(tplpdb, seqlen, options.chain)

            os.chdir("hm")
            cmd = [sys.executable, "build_alignment_file.py"]
            data.globals.wait_cool_cpu()
            subprocess.run(cmd, check=True)

            # scan ali file for protid
            alidat = ""
            with open("allgpcr.ali", "r") as f:
                c = f.read()
                lines = c.split("\n")
                reading = False
                lookfor = ">P1;"+protid
                for ln in lines:
                    if ln.strip() == lookfor:
                        reading = True
                        continue
                    elif reading:
                        alidat += ln+"\n"
                        if ln.find('*') >= 0:
                            break

            if haslig:
                alidat = alidat.replace("*", ".*")

            # duplicate the alidat var applying any gaps in seq
            alitpl = ""
            n = len(alidat)
            j = 0
            cryet = False
            for i in range(n):
                c = alidat[i]
                if not len(c): continue
                if ord(c) < ord(" "):
                    cryet = True
                    alitpl += c
                elif not cryet:
                    alitpl += c
                elif ord(c) < ord('A') or ord(c) > ord('Z'):
                    alitpl += c
                else:
                    if j >= len(seq):
                        d = '-'
                    else:
                        d = seq[j]
                    j += 1
                    if d == c or d == '-':
                        alitpl += d
                    else:
                        alitpl += d         # some of the sequences do not match; use the PDB sequence.
                        # print("Something went wrong:\n\n" + alitpl + "\n" + alidat + "\n" + c + "~" + d)
                        # exit()

            if mode == "inactive":  tplfttl = protid+"i_tpl"
            else:                   tplfttl = protid+"_tpl"

            alitpl = alitpl.replace(protid, tplfttl)
            alitpl = alitpl.replace("sequence", "structure")
            startres_pad5 = f"{startres:<{5}}"
            alitpl = re.sub(":([0-9]+\\s+):([A-Z]):([0-9]+\\s+):([A-Z])", f":{startres_pad5}:\\2:999  :\\4", alitpl)

            with open("experimental.ali", "r") as f:
                expali = f.read().__str__()

            tmpalif = protid + "_tmp.ali"
            with open(tmpalif, "w") as f:
                f.write(f">P1;{protid}\n")
                f.write(alidat + "\n")
                f.write(f">P1;{tplfttl}\n")
                f.write(alitpl + "\n")
                f.write(f"\n\n{expali}\n\n")

            if options.alignment:
                tmpalif = str(options.alignment)

            os.chdir(script_dir)
            tplsfttls = (tplfttl,)
        env.io.atom_files_directory = ['.', './tpl']
        template_lines = '\n            '.join(template_remarks(provenance))

        fix8uy0 = ""
        bridge_456 = ""
        # REEC already restrains this contact in Schiff repairs, and PHEW can repack the bonded lysine.
        if not adducts:
            if "8uy0" in tplsfttls: fix8uy0 = "BRIDGE DE45.51 Y6.55"
            bridge_456 = """
            LET %y6 = 0
            LET $atom6 = "OH"
            IF $6.55 = "Y" THEN LET %y6 = %6.55
            IF $6.55 = "H" THEN LET %y6 = %6.55
            IF $6.55 = "H" THEN LET $atom6 = "NE2"
            LET %de45 = 0
            IF $45.51 = "D" OR $45.51 = "E" THEN LET %de45 = %45.51
            IF NOT %y6 THEN GOTO _no_456_contact
            IF NOT %de45 THEN GOTO _no_456_contact
            BRIDGE %y6 %de45
            _no_456_contact:
            """
        print(f"Templates: {tplsfttls}")
        a = construct(AromaReceptorModel, env,
                                references        = (os.path.join(root_dir, origpdb),),
                                alnfile           = tmpalif,
                                knowns            = tplsfttls,
                                sequence          = protid
                            )
        a.starting_model = 0
        a.ending_model   = a.starting_model + options.models - 1 if options.models is not None else 9
        a.library_schedule = autosched.slow
        # REEC performs three minimization stages; its CLI default is 3000 total steps.
        a.max_var_iterations = options.iterations if options.iterations is not None else (3000 if options.backend == 'reec' else 300)

        data.globals.wait_cool_cpu()
        try:
            a.make()

            # Reject this attempt if the modeler supplied no valid candidates.
            results = [x for x in a.loop.outputs if x['failure'] is None]
            if not len(results):
                raise CandidateRejected('Modeling produced no valid candidates')
            key = 'molpdf'
            i = 0
            j = 0
            best = 0.0
            for i in range(len(results)):
                ophis = results[i]
                if key in ophis:
                    if not i or float(ophis[key]) < best:
                        j = i
                        best = float(ophis[key])
                i += 1
            # exit()
            model = results[j]
            print("Chose " + model['name'])

            with tempfile.TemporaryDirectory(prefix='.fixfail-', dir=output_pdb.parent) as staged_folder, \
                 publication_guard(output_pdb):
                model_output = Path(staged_folder) / output_pdb.name
                sidecar = Path(str(model_output)+'.json')
                phewcode = f"""
            LET $rcpid = "{protid}"
            LET $inpf = "pdbs/{fam}/{protid}.inactive.pdb"
            LET $mdld = "hm/{model['name']}"

            LOAD $inpf A I
            LET %rcpseqln = %SEQLENI
            LOAD $mdld A A +

            BWCOPY I A
            STRAND I
            UPRIGHT I
            BWCENTER
            STRAND A

            {fix8uy0}

            {legal}
            {template_lines}

            UNCHAIN I
            UNCHAIN O
            STRAND A
            UPRIGHT
            BWCENTER
            # IF $3.37 != "G" THEN ATOMTO %3.37 EXTENT @6.48

            {disulfide_code}
            HYDRO

            {bridge_456}

            IF $5.42 != "C" OR $5.43 != "C" GOTO _not_Cu_binding_site
            IF $5.39 != "M" GOTO _not_Cu_539
            MEASURE %5.39 "SD" %5.42 "SG" &sdist
            ECHO "5.39:SD - 5.42:SG distance: " &sdist
            MEASURE %5.39 "SD" %5.43 "SG" &sdist
            ECHO "5.39:SD - 5.43:SG distance: " &sdist
            _not_Cu_539:
            IF $5.46 != "M" GOTO _not_Cu_546
            MEASURE %5.46 "SD" %5.42 "SG" &sdist
            ECHO "5.46:SD - 5.42:SG distance: " &sdist
            MEASURE %5.46 "SD" %5.43 "SG" &sdist
            ECHO "5.46:SD - 5.43:SG distance: " &sdist
            _not_Cu_546:
            MEASURE %5.42 "SG" %5.43 "SG" &sdist
            ECHO "5.42:SD - 5.43:SG distance: " &sdist
            _not_Cu_binding_site:

            LET $outf = "{model_output}"
            SAVE $outf
            """

                os.chdir(os.path.dirname(os.path.abspath(__file__)))
                os.chdir("..")
                phewfn = f"hm/{protid}.{mode}.hm.phew"
                with open(phewfn, "w") as f:
                    # PHEW resolves labels against whole lines, including whitespace.
                    f.write('\n'.join(line.strip() for line in phewcode.splitlines()) + '\n')
                cmd = ["bin/phew", phewfn]
                data.globals.wait_cool_cpu()
                subprocess.run(cmd, check=True)

                if options.backend != 'reec' and not haslig:
                    cmd = ["bin/ic", str(model_output), "minc", "save"]
                    for resno in sorted({resno for pair in source_disulfides for resno in pair}):
                        cmd.extend(["pin", str(resno)])
                    print(" ".join(cmd))
                    data.globals.wait_cool_cpu()
                    subprocess.run(cmd, check=True)

                if haslig:
                    preserve_environment_labels(Path(script_dir) / model['name'], model_output)

                with directory(script_dir):
                    finalize(a, model_output, model['name'], target=protid,
                             active_root=Path(root_dir) if mode == 'active' else None,
                             use_experimental=not options.template)
                failures = inward_contact_failures(model_output, inward_checks)
                if failures:
                    failure_report = run_dir / f'contact-failure-{tries}.json'
                    failure_report.write_text(json.dumps({'valid': False, 'requested_contact_failures': failures}, indent=2)+'\n')
                    raise CandidateRejected('Requested inward contacts were not retained: '+ '; '.join(failures), failure_report)
                if adducts:
                    retained = run_dir / f'attempt-{tries}.adduct.pdb'
                    shutil.copyfile(model_output, retained)
                    shutil.copyfile(sidecar, Path(str(retained)+'.json'))

                departed = schiff.receptor_only(model_output)
                departed.update(remove_metal_ions(model_output, runtime_metals))
                if adducts:
                    script = run_dir / f'attempt-{tries}.redock.phew'
                    script.write_text(f'LOAD "{model_output}" A A +\nSTRAND A\nHYDRO\nSAVE "{model_output}"\n')
                    subprocess.run(['bin/phew', str(script)], check=True)
                if departed or adducts:
                    report = json.loads(sidecar.read_text())
                    report['contacts'] = [c for c in report['contacts']
                                          if (c['res1'],c['atom1']) not in departed and (c['res2'],c['atom2']) not in departed]
                    if adducts:
                        report['schiff_adduct_artifact'] = str(retained)
                    report.pop('validated_sha256', None)
                    report.pop('validated_ready', None)
                    sidecar.write_text(json.dumps(report, indent=2)+'\n')
                    finalize(None, model_output, model_output, target=protid)

                if output_pdb.exists():
                    model_output.chmod(output_pdb.stat().st_mode & 0o777)
                os.replace(model_output, output_pdb)
                if sidecar.is_file():
                    os.replace(sidecar, Path(str(output_pdb)+'.json'))

        except CandidateRejected as exc:
            record('rejected', str(exc), exc.report)
            print(f'Attempt {tries}/{limit} rejected: {exc}', file=sys.stderr, flush=True)
            continue

        if not "loop" in sys.argv and not "dock" in sys.argv:
            record('accepted')
            success = True
            break

        dockfile = repair_dock_path(root_dir, fam, protid, odor, mode)
        previous_dock = dockfile.stat().st_mtime_ns if dockfile.exists() else None
        if odor:
            cmd = repair_dock_command(protid, odor, mode)
            data.globals.wait_cool_cpu()
            try:
                subprocess.run(cmd, check=True)
            except subprocess.CalledProcessError as exc:
                reason = f'Redock failed with exit status {exc.returncode}'
                record('dock_failed', reason)
                print(f'Attempt {tries}/{limit or "unbounded"}: {reason}', file=sys.stderr, flush=True)
                if 'loop' not in options.legacy:
                    break
                continue

        dock_success = False
        if dockfile.exists() and dockfile.stat().st_mtime_ns != previous_dock:
            with open(dockfile, "r") as f:
                c = f.read()
                lines = c.split("\n")
                total = 0.0
                disqo = False
                poses = 0
                for ln in lines:
                    if ln[0:7] == "Total: ":
                        if not total: total = float(ln[7:].strip())
                    elif ln[0:22] == "Disqualified because: ":
                        disqo = True
                    elif "pose(s) found." in ln:
                        poses = int(ln.split(' ')[0].strip())

                    if poses >= 4 and total < 0 and not disqo:
                        print("SUCCESS")
                        dock_success = True
                        break

        record('success' if dock_success else 'dock_failed')
        if dock_success:
            success = True
            break
        if not "loop" in sys.argv:
            break

    os.chdir(root_dir)
    if delete_inppdb and os.path.exists(inppdb):
        os.remove(inppdb)
    rejected = sum(entry['status'] == 'rejected' for entry in attempts)
    print(f'{"SUCCESS" if success else "FAILED"} after {tries} attempt(s); '
          f'{rejected} rejected. Attempt log: {attempt_log}', flush=True)
    return 0 if success else 2


if __name__ == '__main__':
    sys.exit(main())
