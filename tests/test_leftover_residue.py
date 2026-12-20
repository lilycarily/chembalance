"""Limiting-reagent leftovers must not show tiny rounding residues."""

from __future__ import annotations

import json
import subprocess
import sys
import unittest
from pathlib import Path

from tests.streams import decode_output

ROOT = Path(__file__).resolve().parent.parent

CASES = [
    ("FeCr2O4 + K2CO3 + O2 -> K2CrO4 + Fe2O3 + CO2",
     ["FeCr2O4=120000g", "K2CO3=288000g", "O2=75000g"], "FeCr2O4"),
    ("NaCl + H2O -> NaOH + HCl", ["NaCl=11.7g", "H2O=9.0g"], "NaCl"),
    ("N2 + 3H2 -> 2NH3", ["N2=5g", "H2=1g"], "H2"),
]


def run(*args: str) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(
        [sys.executable, "-m", "chembalance", *args],
        cwd=ROOT, capture_output=True, timeout=20,
    )


class LeftoverResidueTests(unittest.TestCase):
    def test_limiting_leftover_is_zero(self) -> None:
        for equation, amounts, limiting in CASES:
            with self.subTest(equation=equation):
                args = ["stoich", equation]
                for a in amounts:
                    args += ["--amount", a]
                p = run(*args)
                self.assertEqual(p.returncode, 0, p.stderr)
                text = decode_output(p.stdout)
                self.assertNotIn("E-", text)
                line = next(l for l in text.splitlines() if l.strip().startswith(limiting + " "))
                self.assertIn("leftover 0 mol (0 g)", line)
                data = json.loads(decode_output(run(*args, "--json").stdout))
                entry = next(r for r in data["reactants"] if r["formula"] == limiting)
                self.assertEqual(entry["leftover_moles"], 0)
                self.assertEqual(entry["leftover_grams"], 0)
                for r in data["reactants"]:
                    self.assertGreaterEqual(r["leftover_moles"], 0)

    def test_real_leftover_unchanged(self) -> None:
        p = run("stoich", "N2 + H2 -> NH3", "--amount", "N2=28g", "--amount", "H2=6g")
        self.assertIn("leftover 0.0074 mol (0.2083 g)", decode_output(p.stdout))


if __name__ == "__main__":
    unittest.main()
