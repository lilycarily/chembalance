"""Catalyst --steps text, and unchanged --steps output for ordinary equations."""

from __future__ import annotations

import hashlib
import subprocess
import sys
import unittest
from pathlib import Path
from tests.streams import decode_output

ROOT = Path(__file__).resolve().parent.parent


def steps(text: str) -> str:
    p = subprocess.run(
        [sys.executable, "-m", "chembalance", "balance", "--steps", text],
        cwd=ROOT, capture_output=True, timeout=20,
    )
    assert p.returncode == 0, p.stderr
    return decode_output(p.stdout, "utf-8")


class CatalystStepsTests(unittest.TestCase):
    def test_catalyst_steps_are_truthful(self) -> None:
        out = steps("H2O2 + MnO2 -> H2O + O2 + MnO2")
        self.assertNotIn("There is exactly one free variable, so all solutions", out)
        for line in (
            "   The full system has 2 free variables (x4, x5), so the coefficients are not unique.",
            "   MnO2 appears identically on both sides and was set aside as a catalyst.",
            "   The remaining system, H2O2 -> H2O + O2, has exactly one free variable, so all its solutions are multiples of one vector.",
            "   The catalyst MnO2 is put back on both sides with coefficient 1.",
            "7. Balanced equation: 2H2O2 + MnO2 -> 2H2O + O2 + MnO2",
        ):
            self.assertIn(line, out)

    def test_written_catalyst_coefficient(self) -> None:
        out = steps("H2O2 + 2MnO2 -> H2O + O2 + 2MnO2")
        self.assertIn("put back on both sides with the written coefficient 2.", out)


class UnchangedStepsTests(unittest.TestCase):
    #: SHA-256 of ``balance --steps`` output at commit 2db5037 (before the catalyst steps change).
    EXPECTED = {
        "C3H8 + O2 -> CO2 + H2O": "489747df502a1e7c816030d8ca95987f06e05cd0f2f997d29815c6a429d7ca63",
        "MnO4- + H+ + Fe2+ -> Mn2+ + Fe3+ + H2O": "d4bc0d50d6be5ec2cd28ea55b5560821a216547be5255c6849c4898e20d182f9",
        "H2O -> H2O": "d1e044e342ab5b46fe98cce5e3a5f56ee50eb0ec2e0899138dd33e9b8c4cc8c9",
    }

    def test_non_catalyst_steps_unchanged(self) -> None:
        for text, digest in self.EXPECTED.items():
            with self.subTest(text=text):
                self.assertEqual(hashlib.sha256(steps(text).encode("utf-8")).hexdigest(), digest)


if __name__ == "__main__":
    unittest.main()
