"""Quick correctness checks for both restart modes, CLI, and boundary cases."""
from itertools import product
import json
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

from solve import parse_table, solve
from .reps5 import by_subsets

ROOT = Path(__file__).resolve().parents[1]


class Smoke(unittest.TestCase):
    def test_exact_subsets(self):
        """All binary tables through three states in both reference modes."""
        comparisons = 0
        for n in range(1, 4):
            for pair in product(product(range(n), repeat=n), repeat=2):
                data = {"letters": [list(a) for a in pair]}
                truth = by_subsets(pair)
                for restart in (False, True):
                    out = solve(data, seed=comparisons, restart=restart)
                    self.assertEqual(out["exact"], truth)
                    self.assertTrue(out["match"], (data, out))
                    comparisons += 1
        self.assertEqual(comparisons, 2 * (1 + 16 + 729))

    def test_boundary_cases(self):
        for data, expected in (
            ({"letters": [], "states": 1}, True),
            ({"letters": [], "states": 2}, False),
            ({"letters": [[0, 1]]}, False),  # Two terminal components.
            ({"letters": [[1, 2, 2]]}, True),  # Proper singleton sink.
            ({"letters": [[1, 2, 0]]}, False),
        ):
            result = solve(data)
            self.assertEqual(result["exact"], expected)
            self.assertTrue(result["match"])

    def test_input_validation(self):
        for bad in (None, {}, [], {"letters": []}, {"letters": [[]]},
                    {"letters": [[1]]}, {"letters": [[-1]]}, {"letters": [False]},
                    {"letters": [[0, 0], [0]]}, {"letters": [[True]]},
                    {"letters": [[0.0]]}, {"letters": [[0]], "states": 2},
                    {"letters": [], "states": False}, {"letters": [[0]], "typo": 1}):
            with self.assertRaises(ValueError):
                parse_table(bad)

    def test_cli(self):
        for filename, answer in (("reset", True), ("permutations", False),
                                 ("history", True), ("rank-two", False), ("empty-alphabet", False)):
            cmd = [sys.executable, "-B", str(ROOT / "solve.py"),
                   str(ROOT / "examples" / (filename + ".json"))]
            out = json.loads(subprocess.check_output(cmd))
            self.assertTrue(out["match"])
            self.assertEqual(out["exact"], answer)
            if filename == "history":
                self.assertGreater(out["reference"]["counts"]["old hits"], 0)
        cmd = [sys.executable, "-B", str(ROOT / "solve.py"), "-", "--mode", "exact"]
        out = subprocess.run(cmd, input='{"letters":[[0,0]]}', text=True,
                             capture_output=True, check=True)
        self.assertEqual(json.loads(out.stdout), {"states": 2, "alphabet_size": 1, "exact": True})
        for bad in ("{", '{"letters":[[-1]]}'):
            out = subprocess.run(cmd, input=bad, text=True, capture_output=True)
            self.assertEqual(out.returncode, 2)

    def test_separation(self):
        """An injected timeout must not be corrected by an exact search."""
        data = json.loads((ROOT / "examples/history.json").read_text())
        with patch("dfa.reference.trial", return_value=None), \
             patch("dfa.reference.linear_depth", side_effect=AssertionError):
            result = solve(data)
            self.assertFalse(result["match"])
            self.assertTrue(result["reference"]["timeout"])
            self.assertTrue(result["exact"])
        with patch("solve.pair_truth", side_effect=AssertionError):
            self.assertTrue(solve(data, "reference")["reference"]["answer"])


if __name__ == "__main__":
    unittest.main()
