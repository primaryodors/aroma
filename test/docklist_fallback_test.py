import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


def docklist_fixture(directory):
    root = Path(directory)
    web = root / "www"
    data = root / "data"
    output = root / "out" / "OR51" / "OR51E2"
    for folder in (web, data, output):
        folder.mkdir(parents=True)
    shutil.copyfile(ROOT / "www/docklist.php", web / "docklist.php")
    for name in ("aroma_processes.php", "fixfail_utils.php"):
        shutil.copyfile(ROOT / "www" / name, web / name)
    (data / "protutils.php").write_text(
        "<?php $prots=['OR51E2'=>[]]; $prod='test'; "
        "function family_from_protid($p){return 'OR51';} "
        "function json_encode_pretty($v){return json_encode($v);}"
    )
    (data / "odorutils.php").write_text(
        "<?php function find_odorant($v){return ['oid'=>$v,'full_name'=>$v];} "
        "function empirical_pair($p,$o){return null;}"
    )
    (data / "statistics.php").write_text("<?php function equilibrium($a,$b){return 0.5;}")
    (web / "dlmenu.php").write_text(
        "<?php function output_dlmenu_style(){} function output_dlmenu_script(){}"
    )
    (web / "header.php").write_text("<?php function caller_shares_server_subnet(){return false;}")
    return web, output


class DocklistFallbackTest(unittest.TestCase):
    def test_fallback_is_visible_with_cold_and_warm_cache(self):
        reports = [
            "Pose: 1\nTotal: -58.5\nDisqualified because: rejected\n0 pose(s) found.\n",
            "Pose: 1\nTotal: 0\nNOFAIL: initial placement\n0 pose(s) found.\n",
            "Header\n" + "Details\n" * 80 + "Pose: 1\nTotal: -58.5\n0 pose(s) found.\n",
        ]
        for report in reports:
            with self.subTest(report=report[:30]), tempfile.TemporaryDirectory() as directory:
                web, output = docklist_fixture(directory)
                name = "OR51E2~test.active.dock"
                dock = output / name
                dock.write_text(report)
                runner = (
                    "error_reporting(E_ERROR); ob_start(); $_SERVER['SERVER_NAME']='test'; "
                    "$_REQUEST=['r'=>'OR51E2']; if ($argv[1]==='fails') $_REQUEST['f']=1; "
                    "include 'docklist.php';"
                )
                for mode in ("all", "fails", "all"):
                    result = subprocess.run(["php", "-r", runner, mode], cwd=web,
                                            capture_output=True, text=True, timeout=15)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertIn(
                        'mode=active" target="_dock">(fail)</a>', result.stdout
                    )
                    cache = json.loads((web / "docklist.cache.json").read_text())
                    self.assertEqual(cache[name]["benerg"], 1000)
                    self.assertEqual(cache[name]["nump"], "-")
                    # Force the next render through the cache branch.
                    os.utime(dock, (1, 1))

    def test_incomplete_report_only_masks_its_own_score(self):
        report = (
            "Header\n" + "Details\n" * 80 + "Pose: 1\nTotal: -10\n"
            "Ligand pocket occlusion: 0.12\n1 pose(s) found.\n"
        )
        runner = (
            "error_reporting(E_ERROR); ob_start(); $_SERVER['SERVER_NAME']='test'; "
            "$_REQUEST=['r'=>'OR51E2']; include 'docklist.php';"
        )
        for incomplete, expected in (("alpha", ["...", "25"]), ("zulu", ["25", "..."])):
            with self.subTest(incomplete=incomplete), tempfile.TemporaryDirectory() as directory:
                web, output = docklist_fixture(directory)
                for odor in ("alpha", "zulu"):
                    dock = output / f"OR51E2~{odor}.active.dock"
                    dock.write_text("" if odor == incomplete else report)
                    os.utime(dock, (1, 1))

                for cached in (False, True):
                    with self.subTest(cached=cached):
                        result = subprocess.run(["php", "-r", runner], cwd=web,
                                                capture_output=True, text=True, timeout=15)
                        self.assertEqual(result.returncode, 0, result.stderr)
                        scores = re.findall(r'<td><span style="[^"]*">([^<]*)</span>', result.stdout)
                        self.assertEqual(scores, expected)

    def test_inactive_only_report_has_zero_prediction(self):
        with tempfile.TemporaryDirectory() as directory:
            web, output = docklist_fixture(directory)
            report = (
                "Header\n" + "Details\n" * 80 + "Pose: 1\nTotal: -10\n"
                "Ligand pocket occlusion: 0.5\n1 pose(s) found.\n"
            )
            (output / "OR51E2~example.inactive.dock").write_text(report)
            runner = (
                "error_reporting(E_ERROR); ob_start(); $_SERVER['SERVER_NAME']='test'; "
                "$_REQUEST=['r'=>'OR51E2']; include 'docklist.php';"
            )
            result = subprocess.run(["php", "-r", runner], cwd=web, capture_output=True,
                                    text=True, timeout=15)
            self.assertEqual(result.returncode, 0, result.stderr)
            scores = re.findall(r'<td><span style="[^"]*">([^<]*)</span>', result.stdout)
            self.assertEqual(scores, ["0"])


if __name__ == "__main__":
    unittest.main()
