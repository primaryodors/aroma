import sys
import re
import os
import os.path
import json
import secrets
import shlex
import signal
import subprocess
from collections.abc import Iterable
from pathlib import Path

CRASH_SIGNALS = {signal.SIGABRT, signal.SIGBUS, signal.SIGFPE, signal.SIGILL,
                 signal.SIGSEGV, signal.SIGSYS, signal.SIGTRAP}
MAX_RANDOM_SEED = (1 << 32) - 1


def run_dock_attempt(command, random_seed):
    data.globals.wait_cool_cpu()
    return subprocess.run(command, env=dict(os.environ, AROMA_RANDOM_SEED=str(random_seed)),
                          stderr=subprocess.PIPE, text=True, errors="replace")


def describe_dock_attempt(command, random_seed, result):
    status = result.returncode
    reason = (f"{signal.strsignal(-status)} (signal {-status})"
              if status < 0 else f"exit status {status}")
    replay = f"AROMA_RANDOM_SEED={random_seed} {shlex.join(command)}"
    details = f"{reason}\nReplay: {replay}"
    if result.stderr:
        details += "\n" + result.stderr.rstrip()
    return details


if len(sys.argv) < 3:
    print("""Usage: python3 run.py RECEPTOR ODORANT [options]

RECEPTOR:
  Receptor ID, receptor ID regex, all (or '*'), emp, ago,
  eN (minimum expression percentage), or comma-separated BW positions.

ODORANT:
  Odorant name/ID, all (or '*'), emp (empirical pairs), ago (known
  agonists), top (strongest known agonist), perceptual note, or regex
  matching the odorant name or SMILES.
  jk          Prepare configurations and cavities without docking.

Options (bare words, without leading dashes):
  refresh     Skip successful docks newer than their input files.
  resume      Skip all existing successful docks.
  onlyfailed  Retry recorded dock errors and existing failed reports.
              Uses accepted pose counts, including NOFAIL fallback reports;
              older reports without counts use the 100 KB size rule.
  noa         Skip active-state docks (uncoupled receptors).
  noi         Skip inactive-state docks (uncoupled receptors).
  ns, nosplash  Suppress the docking program's splash screen.
  mt          Allow up to four guarded threads per isolated dock.
  emp         Filter a selected receptor/odorant pair to empirical pairs.
  ago         Filter a selected receptor/odorant pair to known agonists.
  top         Filter a selected receptor/odorant pair to its strongest agonist.
              Pair filters apply when RECEPTOR is a specific ID or selector.

Native crashes get one retry with a fresh random seed. Set AROMA_RANDOM_SEED
to choose the first attempt's seed. Repeated crashes save replay commands
and the dock configuration in the .dock.failed report.
""")
    sys.exit(2)

configured_seed = os.environ.get("AROMA_RANDOM_SEED")
if configured_seed:
    try:
        configured_seed = int(configured_seed)
        if not 0 <= configured_seed <= MAX_RANDOM_SEED:
            raise ValueError
    except ValueError:
        sys.exit("AROMA_RANDOM_SEED must be an unsigned 32-bit integer.")
else:
    configured_seed = None

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(os.getcwd())
os.chdir("data")

import data.globals
import data.protutils
import data.odorutils
import data.dyncenter
from data.configutils import state_atom_constraints
from data.preparation import PreparationCache, prepared_output_current, generate_prepared_output

os.chdir(os.path.dirname(os.path.abspath(__file__)))

data.protutils.load_prots()
# Force memory allocation before loading to prevent namespace crashing
if not hasattr(data.odorutils, 'odors'):
    data.odorutils.odors = {}
data.odorutils.load_odors()

data.globals.wait_cool_cpu()

onlynew = False
onlymissing = False
onlyfailed = False
skipdock = False

if not sys.argv[1] in data.protutils.prots.keys():
    protid = False
    popt = sys.argv[1]
else:
    protid = sys.argv[1]
    popt = "*"              # necessary for emp functionality

o = data.odorutils.find_odorant(sys.argv[2])
if not o:
    oid = False
    lopt = sys.argv[2]
else:
    oid = o["oid"]
    lopt = "*"

if popt == "all": popt = "*"
if lopt == "all": lopt = "*"

g = ["L", "S2", "I2", "O1"]

resseek = False
if re.match("([A-Y]+[0-9]{1,2}[.][0-9]{2},?)+", popt):
    resseek = popt.split(",")
    popt = "res"

if (popt != "*" and popt != "emp" and popt != "ago" and popt != "top") and oid:
    if "ago" in sys.argv: lopt = "ago"
    elif "emp" in sys.argv: lopt = "emp"
    elif "top" in sys.argv: lopt = "top"

if len(sys.argv) > 3:
    for i in range(3, len(sys.argv)):
        if sys.argv[i] == "refresh": onlynew = True
        if sys.argv[i] == "resume": onlymissing = True
        if sys.argv[i] == "onlyfailed": onlyfailed = True

processed = 0
failed_docks = 0
contact_cache = PreparationCache()
for rcpid in data.protutils.prots.keys():
    fam = data.protutils.family_from_protid(rcpid)
    sbf = data.protutils.subfamily_from_protid(rcpid)

    if protid:
        if rcpid != protid: continue
    else:
        if popt == "res":
            if not "bw" in data.protutils.prots[rcpid]: continue
            match = True
            for aabw in resseek:
                rn = data.protutils.resno_from_bw(rcpid, aabw)
                if not rn: match = False
            if not match: continue
        elif popt != "*" and popt != "emp" and popt != "ago" and popt != "top":
            if re.match("e[0-9]+", popt):
                if not "expression" in data.protutils.prots[rcpid]: continue
                minexpr = int(popt[1:])
                if int(data.protutils.prots[rcpid]["expression"]) < minexpr: continue
            elif not re.match(popt, rcpid): continue

    ligand_ids = [oid] if oid else data.odorutils.ordered_ligand_ids(rcpid)
    for ligid in ligand_ids:
        if oid:
            if ligid != oid: continue
        else:
            o = data.odorutils.odors[ligid]

        isemp = False
        isago = False
        isinv = False
        isant = False
        if "activity" in o:
            for url in o["activity"].keys():
                acv = o["activity"][url]
                if rcpid in acv:
                    isemp = True
                    if "adjusted_curve_top" in acv[rcpid]:
                        if float(acv[rcpid]["adjusted_curve_top"]) > 0:
                            isago = True
                        elif float(acv[rcpid]["adjusted_curve_top"]) < 0:
                            isinv = True
                    elif "type" in acv[rcpid]:
                        if acv[rcpid]["type"] in ["vsa", "sa", "ma", "wa", "pa", "a"]:
                            isago = True
                        elif acv[rcpid]["type"] == "ia":
                            isinv = True
                    elif "ec50" in acv[rcpid]:
                        isago = True

                    if str(acv[rcpid].get("antagonist", "")).strip().upper() in {"Y", "YES", "1", "TRUE"}:
                        isant = True

        if lopt != "*" or popt != "*":
            if popt == "emp" or lopt == "emp":
                if not isemp: continue
            elif popt == "ago" or lopt == "ago":
                if not "activity" in o: continue
                if not isago: continue
            elif lopt == "top":
                p = data.protutils.prots[rcpid]
                if not "best_agonist" in p: continue
                if ligid != p["best_agonist"]: continue
            elif lopt == "jk":
                skipdock = True
            elif not oid:
                isnote = False
                if "aroma" in o:
                    for url in o["aroma"]:
                        aromata = o["aroma"][url]
                        if lopt in aromata: isnote = True
                if not isnote:
                    if not re.search(lopt, o["smiles"]) and not re.search(lopt, o["full_name"]):
                        # TODO: Moieties
                        continue
        runsuff = []
        if os.path.exists("cpllocal"):
            for suff in g:
                cpllocal = f"cpllocal/{fam}/{sbf}/{rcpid}.{suff}.pdb"
                if not os.path.exists(cpllocal):
                    if not os.path.exists(f"cpllocal/{fam}"): os.mkdir(f"cpllocal/{fam}")
                    if not os.path.exists(f"cpllocal/{fam}/{sbf}"): os.mkdir(f"cpllocal/{fam}/{sbf}")
                    cpl = f"coupled/{fam}/{sbf}/{rcpid}~hGNA{suff}.pdb"
                    if os.path.exists(cpl): data.protutils.prepare_coupled(cpl, cpllocal, rcpid)
                if os.path.exists(cpllocal):
                    runsuff.append(suff)
        if len(runsuff):
            pdbdir = f"cpllocal/{fam}/{sbf}"
        else:
            if not "noa" in sys.argv:
                runsuff.append("active")
            if not "noi" in sys.argv:
                runsuff.append("inactive")
            pdbdir = f"pdbs/{fam}"

        lignu = o["full_name"].replace(' ', '_')
        isomers = data.odorutils.check_isomers(o["full_name"])
        forms = data.odorutils.check_forms(o["full_name"])
        data.odorutils.ensure_sdf_exists(o["full_name"])

        pocket = data.dyncenter.get_pocket(rcpid, o["full_name"])
        # pprint.pprint(pocket)

        completed_configs = []
        pair_failed = False
        for suff in runsuff:
            pdbfn = f"{pdbdir}/{rcpid}.{suff}.pdb"
            data.protutils.ensure_bw_metadata(rcpid, pdbfn)
            conffn = f"{rcpid}~{lignu}.{suff}.config"
            if not os.path.exists("out"): os.mkdir("out")
            if not os.path.exists("out/" + fam): os.mkdir("out/" + fam)
            if not os.path.exists("out/" + fam + "/" + rcpid): os.mkdir("out/" + fam + "/" + rcpid)

            outfn = f"out/{fam}/{rcpid}/{rcpid}~{lignu}.{suff}.dock"
            failure_file = Path(outfn + ".failed")
            if (onlynew or onlymissing or onlyfailed) and not failure_file.exists():
                if onlyfailed:
                    if not os.path.exists(outfn):
                        continue
                    with open(outfn, encoding="utf-8", errors="replace") as report:
                        dock_report = report.read()
                    pose_counts = re.findall(r"^([0-9]+) pose\(s\) found[.]", dock_report, re.MULTILINE)
                    if pose_counts:
                        if int(pose_counts[-1]) > 0:
                            continue
                    elif "NOFAIL:" not in dock_report and os.path.getsize(outfn) > 1e5:
                        continue
                elif os.path.exists(outfn) and os.path.getsize(outfn) > 1e5:
                    if onlymissing: continue
                    fmt = os.path.getmtime(outfn)
                    if fmt > os.path.getmtime("data/binding_pocket.json") \
                    and fmt > os.path.getmtime(f"sdf/{lignu}.sdf") \
                    and fmt > os.path.getmtime(pdbfn) \
                    and fmt > os.path.getmtime("bin/aromadock"):
                        continue

            acvmsg = "antagonist" if isant \
                else "agonist" if isago \
                else "inverse agonist" if isinv \
                else "non-agonist" if isemp \
                else "unknown activity"
            print(f"Beginning {rcpid}:{suff} ~ {o['full_name']} ({acvmsg})...")
            os.chdir(os.path.dirname(os.path.abspath(__file__)))
            with open("example.config", "r") as f:
                cfg = f.read()
                lines = cfg.split("\n")
                newcfg = ["# This file was automatically generated, therefore any changes you make will likely be overwritten."]
                for ln in lines:
                    ln = ln.strip()
                    if not ln: continue
                    if ln[0:1] == '#': continue
                    if ln[0:5] == "PROT ":
                        ln = f"PROT {pdbfn}"
                    elif ln[0:4] == "LIG ":
                        ln = "LIG sdf/" + lignu + ".sdf"
                        if isomers and len(isomers):
                            for iso in isomers:
                                ln += "\nISO sdf/" + iso.replace(' ', '_') + ".sdf"
                        if forms and len(forms):
                            for form in forms:
                                ln += "\nFORM sdf/" + form.replace(' ', '_') + ".sdf"
                    elif ln[0:4] == "CEN ":
                        if pocket:
                            if isinstance(pocket["pocket"], str):
                                ln = "CEN RES " + pocket["pocket"]
                            else:
                                ln = ""
                                for pkt in pocket["pocket"]:
                                    ln = ln + "CEN RES " + pkt + "\n"
                    elif ln[0:4] == "OUT ":
                        ln = (f"OUT {outfn}"
                            + f"\nOUTPDB 1 out/{fam}/{rcpid}/{rcpid}~{lignu}.{suff}.model%"+"o.pdb")

                    newcfg.append(ln)

            if fam[0:2] == "OR":
                if int(fam[2:]) < 50: softness = "1.0"
                else: softness = "0.1"
                newcfg.append("SOFT " + softness + " 2 3 4 5 6 7")
            newcfg.append("NODEL 4.60 45.40")
            newcfg.append("NODEL 45.52 5.39")
            newcfg.append("NODEL 7.49 7.55")
            # newcfg.append("OUTBBP")
            # newcfg.append("OUTDISQ")
            # newcfg.append("OUTMC 1")
            newcfg.append("NORESWARN")
            newcfg.append("NOFAIL")
            # newcfg.append("MOVIE")

            if not skipdock:
                cmd = ["bin/ic", pdbfn, "-3.0", "nooil"]
                print(" ".join(cmd))
                proc = contact_cache.run(cmd, [pdbfn, *sorted(Path("data").glob("*.dat"))],
                                         before_run=data.globals.wait_cool_cpu)
                for ln in proc.stdout.decode().split('\n'):
                    # Tyr35(1.43).OH-Ser75(2.55).OG: 3.56535 Å; -4.99529 kJ/mol.
                    # CNTCT 77 97
                    ln = ln.split(':')[0]
                    ln = re.sub("\\([0-9.]*\\)[.][A-Z0-9]+", "", ln)
                    ln = re.sub("[^0-9-]", "", ln)
                    if not "-" in ln: continue
                    ln = re.sub("-", " ", ln).strip()
                    if ln: newcfg.append("CNTCT "+ln)

            cavfn = f"{pdbdir}/{rcpid}.{suff}.cvty"
            cavity_inputs = [pdbfn, "bin/cavity_search", "data/cavopts.json",
                             *sorted(Path("data").glob("*.dat"))]
            if not prepared_output_current(cavfn, cavity_inputs):
                with open('data/cavopts.json', 'r') as file:
                    cavopts = json.load(file)
                cmd = ["bin/cavity_search", "-p", pdbfn, "-o", cavfn]
                cmd.extend(cavopts)
                print(" ".join(cmd))
                data.globals.wait_cool_cpu()
                generate_prepared_output(cmd, cavfn)
            newcfg.append(f"VCVTY {cavfn}")

            if skipdock: break

            if fam[0:2] == "OR":
                famno = int(re.sub("[^0-9]", "", fam))
                if famno < 50:
                    newcfg.append("CNTCT data/OR_ClassII_a.ic")
                else:
                    newcfg.append("CNTCT data/OR_ClassI_a.ic")

            if pocket:
                if "atomto" in pocket:
                    if isinstance(pocket["atomto"], str):
                        pocket["atomto"] = [pocket["atomto"]]
                    for a2 in pocket["atomto"]:
                        newcfg.append("ATOMTO " + a2)
                if "bridge" in pocket:
                    if isinstance(pocket["bridge"], str):
                        pocket["bridge"] = [pocket["bridge"]]
                    for st in pocket["bridge"]:
                        newcfg.append("BRIDGE " + st)
                if "search" in pocket:
                    if isinstance(pocket["search"], str):
                        newcfg.append("SEARCH " + pocket["search"])
                if "flxr" in pocket:
                    if isinstance(pocket["flxr"], str):
                        pocket["flxr"] = [pocket["flxr"]]
                    for fx in pocket["flxr"]:
                        newcfg.append("FLXR " + fx)
                if "stcr" in pocket:
                    if isinstance(pocket["stcr"], str):
                        pocket["stcr"] = [pocket["stcr"]]
                    for st in pocket["stcr"]:
                        newcfg.append("STCR " + st)
                if "vest" in pocket:
                    print(pocket["vest"])
                    if isinstance(pocket["vest"], str):
                        pocket["vest"] = [pocket["vest"]]
                    for vb in pocket["vest"]:
                        newcfg.append("VESTIBULE " + vb)
                        print("VESTIBULE " + vb)
                if "mcoord" in pocket:
                    if isinstance(pocket["mcoord"], Iterable) and not isinstance(pocket["mcoord"], str):
                        for mcoord in pocket["mcoord"]:
                            if mcoord[0:1] == '#': continue
                            print(mcoord)
                            newcfg.append("MCOORD " + mcoord)
                    else:
                        print(pocket["mcoord"])
                        newcfg.append("MCOORD " + pocket["mcoord"])

            newcfga = "\n".join(newcfg)

            if pocket:
                # TODO: bridge, flxr, and stcr
                for a2 in state_atom_constraints(pocket, suff):
                    newcfga += "\nATOMTO " + a2

            with open("tmp/" + conffn, 'w') as f:
                f.write(newcfga + "\n\n")

            os.chdir(os.path.dirname(os.path.abspath(__file__)))
            cmd = ["bin/aromadock", "tmp/" + conffn]
            if any(arg in ("ns", "nosplash", "--ns", "--nosplash") for arg in sys.argv[3:]):
                cmd.append("--ns")
            if "mt" in sys.argv[3:]: cmd.append("--mt")
            print(" ".join(cmd), flush=True)
            first_seed = configured_seed
            if first_seed is None:
                first_seed = secrets.randbelow(MAX_RANDOM_SEED) + 1
            first_result = run_dock_attempt(cmd, first_seed)
            random_seed, result = first_seed, first_result
            if -first_result.returncode in CRASH_SIGNALS:
                # A retry uses a different random stream, even for an explicit first seed.
                offset = secrets.randbelow(MAX_RANDOM_SEED - 1) + 1
                random_seed = (max(1, first_seed) - 1 + offset) % MAX_RANDOM_SEED + 1
                result = run_dock_attempt(cmd, random_seed)
            if result.returncode:
                details = describe_dock_attempt(cmd, random_seed, result)
                if -result.returncode in CRASH_SIGNALS:
                    first_details = describe_dock_attempt(cmd, first_seed, first_result)
                    details = f"Attempt 1: {first_details}\nAttempt 2: {details}"
                message = (f"Dock failed for {rcpid}:{suff} ~ {o['full_name']}. "
                           f"Working directory: {os.getcwd()}\n{details}")
                print(message, file=sys.stderr, flush=True)
                failure_file.write_text(
                    f"{message}\n\nConfiguration from {cmd[1]}\n{newcfga}\n\n",
                    encoding="utf-8",
                )
                pair_failed = True
                failed_docks += 1
            else:
                if result.stderr:
                    print(result.stderr, file=sys.stderr, end="", flush=True)
                failure_file.unlink(missing_ok=True)
                completed_configs.append(Path(cmd[1]))

        if os.path.exists("tmp/nodelete"):
            print("Warning: not deleting temporary config files because you have the debug \"nodelete\" option selected.")
        else:
            for config in completed_configs:
                config.unlink(missing_ok=True)

        if not pair_failed:
            print("Completed", rcpid, o["full_name"])
        processed += 1

if failed_docks:
    print(f"{failed_docks} dock run(s) failed. See the errors above.", file=sys.stderr)
    sys.exit(1)

