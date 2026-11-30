"""Protect source records and detect a self-consistent but wrong stored decision."""

import csv
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from reproduce_figures import validate_output
from verify_results import BUNDLE, verify_case


class OfflineWorkflowTests(unittest.TestCase):
    def test_output_cannot_overwrite_bundled_records(self):
        for path in (BUNDLE, BUNDLE / "figures", BUNDLE / "new-output"):
            with self.subTest(path=path), self.assertRaises(ValueError):
                validate_output(path)

    def test_count_reconstruction_detects_wrong_saved_decision(self):
        with tempfile.TemporaryDirectory() as temporary:
            bundle = Path(temporary) / "material"
            shutil.copytree(BUNDLE, bundle)
            path = bundle / ("ibm_na_odmd_redecode_qubit_jmld/results_1x4/"
                             "ibm_1x4_qubit_jmld_trial_decisions.csv")
            with path.open(newline="", encoding="utf-8") as stream:
                rows = list(csv.DictReader(stream))
            row = next(row for row in rows if row["method"] == "Qubit-JMLD")
            row["decision_index"] = str((int(row["decision_index"]) + 1) % 10)
            row["correct"] = str(int(row["decision_index"] == row["true_index"]))
            with path.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            # Bypass the manifest: the decoder arithmetic itself must find this error.
            with self.assertRaisesRegex(ValueError, "Trial decision mismatch"):
                verify_case(bundle, "1x4")


if __name__ == "__main__":
    unittest.main()
