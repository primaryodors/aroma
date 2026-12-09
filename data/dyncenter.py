import json
import re
import os
import sys
import subprocess
import copy

os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.chdir("..")
sys.path.append(os.getcwd())

import data.globals
import data.protutils
import data.odorutils

with open('data/binding_pocket.json', 'r') as file:
    bsrdat = json.load(file)

def receptor_pocket(protid):
    for pattern, pocket in bsrdat.items():
        if pattern == protid:
            return pattern, pocket
        if pattern.endswith('*'):
            if protid.startswith(pattern[:-1]):
                return pattern, pocket
        elif re.search(pattern, protid):
            return pattern, pocket
    return None, {}


def get_pocket(protid, lig):
    o = data.odorutils.find_odorant(lig)
    if not o:
        raise ValueError("Unknown ligand " + lig)
    if not "sdfname" in o:
        data.odorutils.ensure_sdf_exists(lig)
        o = data.odorutils.find_odorant(lig)
    if not o:
        raise Exception("Unknown ligand " + lig)
    pattern, base = receptor_pocket(protid)
    if pattern is not None:
        print("Matched " + pattern)
    matched = copy.deepcopy(base)

    if matched:
        if "odorophores" in matched:
            for phore in matched["odorophores"].keys():
                cmd = ["test/moiety_test", o["sdfname"], phore]
                print(" ".join(cmd), "\n")
                proc = subprocess.run(cmd, stdout=subprocess.PIPE, check=True)
                # print(proc)
                for ln in proc.stdout.decode().split('\n'):
                    m = re.search(r"occurs ([0-9]+) times in molecule", ln)
                    if m:
                        inmol = int(m.group(1))
                        if inmol:
                            for key in matched["odorophores"][phore].keys():
                                matched[key] = matched["odorophores"][phore][key]
                            break

        return matched
    else: return ""
