import json
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'hm'))
import dohm
import hm_recovery as recovery
from data.disulfides import pdb_disulfides
from reec_backend import CandidateRejected, parser


class BatchRecoveryTest(unittest.TestCase):
    def test_radial_postprocessing_pins_the_absolute_residue_it_repoints(self):
        source = ROOT / 'pdbs/OR8/OR8B3.active.pdb'
        dohm.pu.load_prots()
        self.assertEqual(dohm.pu.resno_from_bw('OR8B3', '7.31'), 268)
        self.assertEqual(dohm.pu.resno_from_bw('OR8B3', '7.32'), 0)
        self.addCleanup(os.chdir, Path.cwd())
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / 'active.pdb'
            commands = []

            def run(command, *, check):
                commands.append(command)
                if command[1].endswith('.hm.phew'):
                    shutil.copyfile(source, output)

            with patch.object(dohm, 'script_dir', temporary), \
                    patch.object(dohm.pu, 'ensure_bw_metadata'), \
                    patch.object(dohm, 'subprocess', SimpleNamespace(run=run)), \
                    patch.object(dohm, 'finalize'):
                dohm.process_model('OR8B3', 'OR8', 8, 'OR8B', output, source, 'test fixture',
                                   [], [], [], [])

            script = (Path(temporary) / 'OR8B3.radial.phew').read_text()
            self.assertIn('ATOMTO 268 CD ', script)
            pins = commands[-1][5:]
            self.assertIn('268', pins[1::2])
            self.assertTrue(all(value.isdecimal() for value in pins[1::2]))

    def test_basic_sidechain_corrections_preserve_supported_sites_and_backbone(self):
        from basic_sidechains import restore

        dohm.pu.load_prots()

        def models(receptor):
            folder = ROOT / 'pdbs' / dohm.pu.family_from_protid(receptor)
            return [(folder / f'{receptor}.{state}.pdb').read_text() for state in ('active', 'inactive')]

        def atom_records(text, names):
            return [line for line in text.splitlines() if line.startswith('ATOM  ') and names(line)]

        for receptor, residue in (('OR51E2', 262), ('OR5V1', 272), ('OR6A2', 164), ('OR1A2', 109)):
            with self.subTest(receptor=receptor):
                active, inactive = models(receptor)
                corrected, audit = restore(receptor, active, inactive)
                select = lambda line: int(line[22:26]) == residue
                self.assertTrue(atom_records(active, select))
                self.assertEqual(atom_records(corrected, select), atom_records(active, select))
                self.assertTrue(all(item['residue'] != residue for item in audit))

        active, inactive = models('OR9Q1')
        corrected, audit = restore('OR9Q1', active, inactive)
        self.assertEqual({item['residue'] for item in audit if item['status'] == 'corrected'}, {269, 271})
        backbone = lambda line: line[12:16].strip() in ('N', 'CA', 'C', 'O')
        self.assertEqual(atom_records(corrected, backbone), atom_records(active, backbone))
        self.assertEqual(restore('OR9Q1', corrected, inactive), (corrected, []))

    def test_batch_budget_is_bounded_and_repair_retries_are_unbounded(self):
        self.assertEqual(parser().parse_args(['OR52E8']).max_attempts, 3)
        self.assertEqual(parser(True).parse_args(['OR52E8']).max_attempts, 0)
        self.assertEqual(parser().parse_args(['OR52E8', '--max-attempts', '0']).max_attempts, 0)

    def test_rejected_native_candidate_is_written_and_labeled(self):
        dohm.pu.load_prots()
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source, output = root / 'candidate.pdb', root / 'active.pdb'
            source.write_bytes((ROOT / 'testdata/reec-small.pdb').read_bytes())
            Path(str(source)+'.json').write_text(json.dumps({'valid': False, 'contacts': []}))
            review = {'valid': True, 'failures': [], 'residues': 12}
            with patch.object(recovery, 'review_source', return_value=review):
                recovery.fallback_model('OR52E8', output, SimpleNamespace(last_rejected_model=source),
                                        CandidateRejected('Test rejection'), root)
            self.assertIn('DOHM FALLBACK', output.read_text())
            report = json.loads(Path(str(output)+'.json').read_text())
            self.assertFalse(report['valid'])
            self.assertFalse(report['refresh_accepted'])
            self.assertEqual(report['status'], 'fallback')

    def test_batch_entry_point_preserves_existing_model_after_rejection(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            output = root / 'active.pdb'
            output.write_bytes((ROOT / 'testdata/reec-small.pdb').read_bytes())
            with patch.object(dohm, '_main', side_effect=CandidateRejected('Test rejection')), \
                    patch.object(dohm, 'root_dir', str(root)):
                with self.assertRaises(CandidateRejected):
                    dohm.main(['OR52E8', '--output', str(output)])
            self.assertEqual(output.read_bytes(), (ROOT / 'testdata/reec-small.pdb').read_bytes())
            self.assertFalse(Path(str(output)+'.json').exists())

    def test_phew_skips_a_distant_disulfide_and_connects_a_close_pair(self):
        source = ROOT / 'pdbs/OR2/OR2AT4.inactive.pdb'
        dohm.pu.load_prots()
        self.addCleanup(os.chdir, Path.cwd())
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / 'active.pdb'

            def run_orientation(command, *, check):
                if command[1].endswith('.hm.phew'):
                    result = subprocess.run(command, capture_output=True, text=True, timeout=30)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

            with patch.object(dohm, 'script_dir', temporary), \
                    patch.object(dohm.pu, 'ensure_bw_metadata'), \
                    patch.object(dohm, 'subprocess', SimpleNamespace(run=run_orientation)), \
                    patch.object(dohm, 'finalize'):
                # Family 50 bypasses side-chain adjustments in this fixture.
                dohm.process_model('OR2AT4', 'OR2', 50, 'OR2AT', output, source, 'test fixture',
                                   [6, 102], [114, 184], [6, 102], [114, 184])

            self.assertEqual(pdb_disulfides(output), [(102, 184)])

    def test_invalid_validated_source_is_repaired_before_publication(self):
        old_argv, old_cwd = sys.argv[:], Path.cwd()
        try:
            with tempfile.TemporaryDirectory() as temporary:
                root = Path(temporary)
                (root / 'hm').mkdir()
                trusted = root / 'pdbs/_validated/OR52E8.active.pdb'
                trusted.parent.mkdir(parents=True)
                trusted.write_bytes((ROOT / 'testdata/reec-small.pdb').read_bytes())
                repaired, output = root / 'repaired.pdb', root / 'active.pdb'
                repaired.write_text('REMARK repaired fixture\n'+trusted.read_text())
                Path(str(repaired)+'.json').write_text(json.dumps({'valid': True, 'contacts': []}))
                with patch.object(dohm, 'root_dir', str(root)), patch.object(dohm, 'script_dir', str(root / 'hm')), \
                        patch.object(dohm, 'prepare'), patch.object(dohm, 'process_model') as process, \
                        patch.object(recovery, 'review_source', return_value={'valid': False, 'failures': ['Test geometry']}), \
                        patch.object(recovery, 'repair_existing', return_value=(repaired, root)) as repair:
                    dohm.main(['OR52E8', '--output', str(output)])
                process.assert_not_called()
                repair.assert_called_once()
                self.assertEqual(output.read_bytes(), repaired.read_bytes())
                self.assertEqual(trusted.read_bytes(), repaired.read_bytes())
                from reec_reports import report_path
                self.assertTrue(json.loads(report_path(trusted).read_text())['valid'])
        finally:
            sys.argv = old_argv
            os.chdir(old_cwd)

    def test_ready_validated_sources_pass_sidechain_review_before_publication(self):
        from basic_sidechains import length, pocket_frame, radial_distance, read_model

        dohm.pu.load_prots()
        self.addCleanup(setattr, sys, 'argv', sys.argv[:])
        self.addCleanup(os.chdir, Path.cwd())
        for target, family, moved in (('OR5A1', 'OR5', set()), ('OR9Q1', 'OR9', {269, 271})):
            with self.subTest(target=target), tempfile.TemporaryDirectory() as temporary:
                root = Path(temporary)
                trusted = root / 'pdbs/_validated' / f'{target}.active.pdb'
                trusted.parent.mkdir(parents=True)
                inactive = root / 'pdbs' / family / f'{target}.inactive.pdb'
                inactive.parent.mkdir()
                shutil.copyfile(ROOT / 'pdbs' / family / inactive.name, inactive)
                shutil.copyfile(ROOT / 'pdbs' / family / trusted.name, trusted)
                dohm.pu.ensure_bw_metadata(target, trusted)
                original = trusted.read_bytes()
                status = {'valid': True, 'validated_ready': True, 'contacts': [],
                          'validated_sha256': hashlib.sha256(original).hexdigest()}
                Path(str(trusted)+'.json').write_text(json.dumps(status))
                output = root / 'active.pdb'
                with patch.object(dohm, 'root_dir', str(root)), patch.object(dohm, 'script_dir', str(root / 'hm')), \
                        patch.object(dohm, 'prepare'), patch.object(dohm, 'process_model') as process, \
                        patch.object(recovery, 'repair_existing') as repair:
                    dohm.main([target, '--output', str(output)])
                process.assert_not_called()
                repair.assert_not_called()
                self.assertEqual(trusted.read_bytes(), original)
                report = json.loads(Path(str(output)+'.json').read_text())
                self.assertEqual(report['validated_sha256'], hashlib.sha256(output.read_bytes()).hexdigest())
                self.assertEqual({item['residue'] for item in report['extracellular_basic_sidechains']
                                  if item['status'] == 'corrected'}, moved)
                if target == 'OR5A1':
                    self.assertEqual(output.read_bytes(), original)
                    residues, _ = read_model(output.read_text())
                    center, axis = pocket_frame(target, residues)
                    lysine = residues[275].atoms
                    arginine = residues[273].atoms
                    self.assertGreater(min(length(arginine[name].xyz-center) for name in ('NH1', 'NH2')), 12.0)
                    self.assertGreater(length(lysine['NZ'].xyz-center), 12.0)
                    self.assertGreaterEqual(radial_distance(lysine['NZ'].xyz-center, axis),
                                            radial_distance(lysine['CA'].xyz-center, axis))


if __name__ == '__main__':
    unittest.main()
