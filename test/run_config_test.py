import re
import unittest
from pathlib import Path
from unittest.mock import patch
from data.configutils import state_atom_constraints


class StateConfigTest(unittest.TestCase):
    def test_copper_directive_follows_ligand_sulfur(self):
        from data import dyncenter

        for receptor in ('OR2M2', 'OR2T8', 'OR2V1'):
            for ligand, sulfur in (('benzene', False), ('cysteine', True), ('methionine', True)):
                with self.subTest(receptor=receptor, ligand=ligand), \
                        patch.object(dyncenter.data.odorutils, 'find_odorant',
                                     return_value={'sdfname': f'sdf/{ligand}.sdf'}):
                    pocket = dyncenter.get_pocket(receptor, ligand)
                    self.assertEqual(pocket.get('mcoord', []),
                                     ['Cu +1 C5.42 C5.43 M5.46'] if sulfur else [])

    def test_saved_or2mtv_models_have_no_copper(self):
        models = Path(__file__).resolve().parents[1] / 'pdbs/OR2'
        paths = sorted(models.glob('OR2[MTV]*.pdb'))
        self.assertTrue(paths)
        for path in paths:
            with self.subTest(model=path.name):
                self.assertFalse(any(line.startswith((b'ATOM  ', b'HETATM'))
                                     and line[76:78].strip().upper() == b'CU'
                                     for line in path.read_bytes().splitlines()))

    def test_saved_receptor_models_have_no_docked_ligands(self):
        models = Path(__file__).resolve().parents[1] / 'pdbs'
        ligand_atom = re.compile(rb'^(?:ATOM  |HETATM).{11}LIG', re.MULTILINE)
        paths = [path for path in models.glob('*/*.pdb') if path.parent.name != '_validated'
                 and re.fullmatch(r'(?:OR|TAAR|VN1R)[A-Z0-9]+\.(?:active|inactive)\.pdb', path.name)]
        self.assertTrue(paths)
        for path in paths:
            with self.subTest(model=path.name):
                self.assertIsNone(ligand_atom.search(path.read_bytes()))

    def test_inactive_only(self):
        self.assertEqual(state_atom_constraints({"atomtoi": "1:CA 2:CA"}, "inactive"),
                         ["1:CA 2:CA"])

    def test_both_states(self):
        pocket = {"atomtoa": ["active target"], "atomtoi": ["inactive target"]}
        self.assertEqual(state_atom_constraints(pocket, "inactive"), ["inactive target"])
        self.assertEqual(state_atom_constraints(pocket, "active"), ["active target"])
        self.assertEqual(state_atom_constraints(pocket, "L"), ["active target"])

    def test_no_constraints(self):
        self.assertEqual(state_atom_constraints({}, "inactive"), [])


if __name__ == "__main__":
    unittest.main()
