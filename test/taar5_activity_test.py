import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from data import odorutils as ou, protutils as pu


class Taar5ActivityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        ou.load_odors()
        pu.load_prots()

    def test_taar5_top_agonist_is_trimethylamine(self):
        ligand = ou.find_odorant(pu.prots['TAAR5']['best_agonist'])
        self.assertEqual(ligand['full_name'], 'trimethylamine')
        self.assertIn(ligand['oid'], ou.empirical_pairs('TAAR5', agonists_only=True))

    def test_thyronamine_is_sourced_as_an_inverse_agonist(self):
        ligand = ou.find_odorant('3-iodo-thyronamine')
        record = ou.empirical_pair('TAAR5', ligand['oid'])
        self.assertEqual(record['classification'], 'ia')
        pairs = json.loads((ROOT / 'data/pairs.json').read_text())
        sources = {pairs['references'][str(ref)] for ref in record['references']}
        self.assertEqual(sources, {'https://doi.org/10.1371/journal.pone.0117774'})
        self.assertNotIn(ligand['oid'], ou.empirical_pairs('TAAR5', agonists_only=True))

    def test_inverse_agonist_is_excluded_from_agonist_results(self):
        pairs = {'inverse': {'classification': 'ia'}, 'positive': {'classification': 'a'}}
        with patch.dict(ou.odors, {'inverse': {}, 'positive': {}}, clear=True), \
             patch.object(ou, '_pair_index', return_value={'TAAR5': pairs}):
            self.assertEqual(set(ou.empirical_pairs('TAAR5', agonists_only=True)), {'positive'})

    def test_activity_source_has_a_registered_citation(self):
        source = 'https://doi.org/10.1371/journal.pone.0117774'
        references = json.loads((ROOT / 'data/reference.json').read_text())
        self.assertEqual(references[source]['short_name'], 'Dinter et al (2015)')
        self.assertIn('10.1371/journal.pone.0117774', references[source]['citation'])


if __name__ == '__main__':
    unittest.main()
