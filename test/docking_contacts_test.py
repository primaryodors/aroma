"""Check binding-site contacts in accepted poses from the active docking workflow."""

import itertools
import math
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


def pose_atoms(pdb):
    atoms = {}
    for line in pdb.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            name = line[17:20]
            residue = name if name == "LIG" else f"{name}{int(line[22:26])}"
            atom = line[12:16].strip()
            atoms[residue, atom] = tuple(float(line[i:i+8]) for i in (30, 38, 46))
    return atoms


def contact_distances(atoms, sites, element, distinct_ligand_atoms):
    ligand = [atom for residue, atom in atoms if residue == "LIG" and atom.startswith(element)]
    assignments = (itertools.permutations(ligand, len(sites)) if distinct_ligand_atoms
                   else itertools.product(ligand, repeat=len(sites)))
    for assignment in assignments:
        yield tuple(
            min((math.dist(atoms["LIG", ligand_atom], atoms[residue, atom])
                 for atom in names if (residue, atom) in atoms), default=math.inf)
            for (residue, names, _), ligand_atom in zip(sites, assignment)
        )


class DockingContactsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory(prefix="aroma-docking-contacts-")
        cls.addClassCleanup(directory.cleanup)
        cls.work = Path(directory.name)
        for name in ("bin", "hm"):
            (cls.work / name).symlink_to(ROOT / name, target_is_directory=True)
        (cls.work / "data").mkdir()
        for path in (ROOT / "data").iterdir():
            if path.is_file():
                (cls.work / "data" / path.name).symlink_to(path)
        shutil.copyfile(ROOT / "run.py", cls.work / "run.py")
        if (ROOT / "cpu_temp_limit").is_file():
            shutil.copyfile(ROOT / "cpu_temp_limit", cls.work / "cpu_temp_limit")
        (cls.work / "sdf").mkdir()
        # Keep the same amino acid templates used to reconstruct PDB bonds in a normal run.
        definitions = (ROOT / "data/aminos.dat").read_text()
        for residue in re.findall(r"^[A-Z]\s+[A-Z][a-z]{2}\s+([a-z_]+)\s", definitions, re.MULTILINE):
            template = Path("sdf", f"{residue}.sdf")
            if (ROOT / template).is_file():
                shutil.copyfile(ROOT / template, cls.work / template)
        (cls.work / "tmp").mkdir()
        (cls.work / "test").mkdir()
        (cls.work / "test/moiety_test").symlink_to(ROOT / "test/moiety_test")

    def check_dock(self, family, receptor, ligand, sites, element, distinct_ligand_atoms=False,
                   poses=2, iterations=16):
        model = Path("pdbs", family, f"{receptor}.active.pdb")
        (self.work / model.parent).mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / model, self.work / model)
        config = (ROOT / "example.config").read_text()
        config = re.sub(r"^POSE .*", f"POSE {poses}", config, flags=re.MULTILINE)
        config = re.sub(r"^ITERS .*", f"ITERS {iterations}", config, flags=re.MULTILINE)
        config = re.sub(r"^PROGRESS\s*$", "", config, flags=re.MULTILINE)
        (self.work / "example.config").write_text(config)
        stem = f"{receptor}~{ligand.replace(' ', '_')}.active"
        log = self.work / f"{stem}.log"
        self.run_case([sys.executable, "-u", "run.py", receptor, ligand, "noi", "ns"], log)
        report = self.work / "out" / family / receptor / f"{stem}.dock"
        self.check_contacts(report, sites, element, distinct_ligand_atoms)

    def run_case(self, command, log):
        env = dict(os.environ, AROMA_RANDOM_SEED="42", OMP_NUM_THREADS="1",
                   PYTHONDONTWRITEBYTECODE="1")
        with log.open("w") as output, subprocess.Popen(
            command, cwd=self.work, env=env, stdout=output, stderr=subprocess.STDOUT,
            start_new_session=True,
        ) as run:
            try:
                status = run.wait(timeout=900)
            except subprocess.TimeoutExpired:
                os.killpg(run.pid, signal.SIGKILL)
                self.fail(f"Dock timed out.\n{log.read_text()[-4000:]}")
        self.assertEqual(status, 0, log.read_text()[-4000:] if status else "")

    def check_contacts(self, path, sites, element, distinct_ligand_atoms=False):
        report = path.read_text()
        count = re.search(r"^([0-9]+) pose\(s\) found\.$", report, re.MULTILINE)
        self.assertIsNotNone(count, "Dock report has no accepted pose count")
        if not int(count[1]):
            reasons = re.search(r"^Reasons for candidate pose disqualification: .*$", report,
                                re.MULTILINE)
            self.fail(reasons[0] if reasons else "Dock produced zero accepted poses")
        coordinates = re.findall(r"^PDBDAT:\s*\n(.*?)^END\s*$", report,
                                 re.MULTILINE | re.DOTALL)
        self.assertEqual(len(coordinates), int(count[1]))
        limits = [limit for _, _, limit in sites]
        measured = []
        for pdb in coordinates:
            distances = list(contact_distances(pose_atoms(pdb), sites, element,
                                               distinct_ligand_atoms))
            if any(all(value <= limit for value, limit in zip(row, limits)) for row in distances):
                return
            closest = min(distances, key=lambda row: max(value / limit
                          for value, limit in zip(row, limits)), default=())
            measured.append(tuple(round(value, 2) for value in closest))
        self.fail(f"Contact limits {limits} Å for residues {[site[0] for site in sites]}; "
                  f"closest joint distances by accepted pose {measured}")

    def test_taar6_cadaverine(self):
        self.check_dock("TAAR", "TAAR6", "cadaverine",
                        [("ASP112", ("OD1", "OD2"), 4.0),
                         ("ASP202", ("OD1", "OD2"), 4.0)], "N",
                        distinct_ligand_atoms=True, poses=1, iterations=50)

    def test_taar8_cadaverine(self):
        self.check_dock("TAAR", "TAAR8", "cadaverine",
                        [("ASP111", ("OD1", "OD2"), 4.0),
                         ("ASP201", ("OD1", "OD2"), 4.0)], "N",
                        distinct_ligand_atoms=True, poses=1, iterations=50)

    def test_or1a1_nonanedione(self):
        self.check_dock("OR1", "OR1A1", "3-methyl-2,4-nonanedione",
                        [("ASN109", ("ND2",), 3.5), ("ASN155", ("ND2",), 3.5)], "O")

    def test_or51e2_propionate(self):
        source = ROOT / "pdbs/OR51/OR51E2.8f76.pdb"
        protein = self.work / "or51e2-apo.pdb"
        protein.write_text("\n".join(
            line for line in source.read_text().splitlines()
            if not line.startswith(("HETATM", "CONECT"))
        ) + "\n")
        self.run_case([sys.executable, "-c",
                       "from data import odorutils; odorutils.load_odors(); "
                       "odorutils.ensure_sdf_exists('propionic acid')"],
                      self.work / "or51e2-ligand.log")
        config = self.work / "or51e2.config"
        config.write_text(
            "PROT or51e2-apo.pdb\nHYDRO\nLIG sdf/propionic_acid.sdf\n"
            "CEN RES 4.60 5.39 6.55! 6.59!\nSIZE 6.0 7.5 5.5\n"
            "POSE 3\nITERS 16\nFLEX 0\nELIM -0.01\nOUT or51e2.dock\nNOFAIL\n"
        )
        self.run_case(["bin/aromadock", config.name, "--ns"], self.work / "or51e2.log")
        # 8F76 places a propionate oxygen 3.65 Å from Ser258 OG.
        self.check_contacts(self.work / "or51e2.dock",
                            [("ARG262", ("NH1", "NH2"), 3.5), ("SER258", ("OG",), 3.8)], "O")


if __name__ == "__main__":
    unittest.main()
