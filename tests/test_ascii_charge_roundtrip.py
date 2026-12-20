"""ASCII-fallback output with superscript charges must round-trip as input.

On a non-UTF-8 console a superscript charge used to become plain characters
(Cr2O7\u00b2\u207b -> Cr2O72-), which the parser rejects as ambiguous.  It is now
written in the caret form (Cr2O7^2-), so the printed equation can be fed back.
"""

from __future__ import annotations

import os
import subprocess
import sys
import unittest
from pathlib import Path

from chembalance.console import transliterate
from chembalance.equation import find_arrows, parse_equation
from tests.helpers import coefficients
from tests.streams import decode_output

ROOT = Path(__file__).resolve().parent.parent

#: Ionic equations written with Unicode superscript charges (and subscripts).
IONIC_EQUATIONS = [
    "MnO4\u207b + H\u207a + Fe\u00b2\u207a -> Mn\u00b2\u207a + Fe\u00b3\u207a + H2O",
    "Cr2O7\u00b2\u207b + H+ + Fe\u00b2\u207a -> Cr\u00b3\u207a + Fe\u00b3\u207a + H2O",
    "Cr\u2082O\u2087\u00b2\u207b + 14H\u207a + 6Fe\u00b2\u207a -> 2Cr\u00b3\u207a + 6Fe\u00b3\u207a + 7H\u2082O",
    "Hg2\u00b2\u207a + Cl\u207b -> Hg2Cl2",
    "SO4\u00b2\u207b + Ba\u00b2\u207a -> BaSO4",
    "Fe\u00b3\u207a + e\u207b -> Fe\u00b2\u207a",
    "Ag\u207a + Cl\u207b -> AgCl",
    "MnO4- + 8H+ + 5Fe2+ -> Mn2+ + 5Fe3+ + 4H2O",
]


def run(encoding: str, *args: str) -> subprocess.CompletedProcess[bytes]:
    env = dict(os.environ, PYTHONIOENCODING=encoding)
    env.pop("PYTHONUTF8", None)
    return subprocess.run(
        [sys.executable, "-m", "chembalance", *args],
        cwd=ROOT,
        capture_output=True,
        env=env,
        timeout=20,
    )


def species(equation: str) -> list[tuple[tuple[tuple[str, int], ...], int]]:
    """Species identity (element counts, charge) of every term, both sides."""
    eq = parse_equation(equation)
    return [term.formula.key for term in eq.reactants + eq.products]


class AsciiChargeRoundTripTests(unittest.TestCase):
    def test_superscript_charges_use_caret_form(self) -> None:
        self.assertEqual(transliterate("Cr2O7\u00b2\u207b", "ascii"), "Cr2O7^2-")
        self.assertEqual(transliterate("Fe\u00b3\u207a", "ascii"), "Fe^3+")
        self.assertEqual(transliterate("Cl\u207b", "ascii"), "Cl^-")
        self.assertEqual(transliterate("NH\u2084\u207a", "ascii"), "NH4^+")
        self.assertEqual(transliterate("H\u2082O", "ascii"), "H2O")

    def check_round_trip(self, encoding: str) -> None:
        for equation in IONIC_EQUATIONS:
            with self.subTest(encoding=encoding, equation=equation):
                utf8 = run("utf-8", "balance", equation)
                self.assertEqual(utf8.returncode, 0, utf8.stderr)
                fallback = run(encoding, "balance", equation)
                self.assertEqual(fallback.returncode, 0, fallback.stderr)
                text = decode_output(fallback.stdout, encoding).strip()
                self.assertTrue(text.isascii(), text)
                self.assertEqual(len(find_arrows(text)), 1, text)

                # Same species with the same charges as the original input.
                self.assertEqual(species(text), species(equation))
                # Balancing the fallback output gives the same balanced equation.
                again = run("utf-8", "balance", text)
                self.assertEqual(again.returncode, 0, again.stderr)
                self.assertEqual(decode_output(again.stdout, "utf-8").strip(), text)
                # And the balanced result matches the UTF-8 result, species-wise.
                self.assertEqual(
                    species(text), species(decode_output(utf8.stdout, "utf-8").strip())
                )
                self.assertEqual(
                    coefficients(text), coefficients(decode_output(utf8.stdout, "utf-8").strip())
                )

    def test_round_trip_ascii_console(self) -> None:
        self.check_round_trip("ascii")

    def test_round_trip_cp950_console(self) -> None:
        self.check_round_trip("cp950")

    def test_steps_output_charges_round_trip(self) -> None:
        p = run("ascii", "balance", "--steps", "Cr2O7\u00b2\u207b + H+ + Fe\u00b2\u207a -> Cr\u00b3\u207a + Fe\u00b3\u207a + H2O")
        self.assertEqual(p.returncode, 0, p.stderr)
        first = decode_output(p.stdout, "ascii").splitlines()[0]
        self.assertEqual(first, "Cr2O7^2- + 14H+ + 6Fe^2+ -> 2Cr^3+ + 6Fe^3+ + 7H2O")


if __name__ == "__main__":
    unittest.main()
