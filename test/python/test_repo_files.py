"""The file check stops what was removed from the history before v2.0.0."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
import check_repo_files as crf  # noqa: E402


class RepoFiles(unittest.TestCase):
    def test_removed_files_are_stopped(self):
        # Paths and sizes in bytes of files removed from the history.
        for path, size in [
            ("build_output.txt", 1089244),
            ("test/tests/data/ncsx_freeboundary.h5", 963484),
            ("test/tests/data/poincare.npz", 720063),
            ("docs/verification/history-audit/results.tsv", 825637),
            ("concept/interface_candidates/results/main_summary.json", 759469),
            ("concept/gc_symplectic_proof/results/energy/ncsx_boozer.csv", 337002),
            ("concept/fo_symplectic_proof/results.json", 232217),
            ("python/pysimple/data/energyslow_aver.dat", 5300000),
        ]:
            with self.subTest(path):
                self.assertTrue(crf.check([(path, size)]))

    def test_small_binary_and_log_are_stopped(self):
        for path in ["docs/plot.png", "test/wout.nc", "src/a.o", "examples/run.log"]:
            with self.subTest(path):
                self.assertTrue(crf.check([(path, 10)]))

    def test_sources_pass(self):
        files = [("src/simple_main.f90", 15000), ("examples/simple.in", 900)]
        self.assertEqual(crf.check(files), [])

    def test_allowance_is_bounded(self):
        path = "test/tests/data/tok2vol_sheet.h5"
        self.assertEqual(crf.check([(path, 88796)]), [])
        self.assertTrue(crf.check([(path, 200000)]))
        self.assertTrue(crf.check([("src/generated/data/x.json", 50000)]))

    def test_total_is_bounded(self):
        files = [(f"src/m{i}.f90", 90000) for i in range(101)]
        self.assertEqual(len(crf.check(files)), 1)


if __name__ == "__main__":
    unittest.main()
