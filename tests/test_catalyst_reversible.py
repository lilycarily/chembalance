"""Catalysts (species unchanged on both sides) and reversible arrows."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import unittest
from pathlib import Path
from tests.streams import decode_output

ROOT = Path(__file__).resolve().parent.parent
CATALYST_NOTE = "note: MnO2 appears on both sides unchanged (acting as a catalyst)"
REV_NOTE = "note: reversible reaction; at equilibrium both directions keep running at equal rates"


def run(encoding: str, *args: str) -> subprocess.CompletedProcess[bytes]:
    env = dict(os.environ, PYTHONIOENCODING=encoding)
    env.pop("PYTHONUTF8", None)
    return subprocess.run(
        [sys.executable, "-m", "chembalance", *args],
        cwd=ROOT, capture_output=True, env=env, timeout=20,
    )


class CatalystTests(unittest.TestCase):
    def test_catalyst_equation(self) -> None:
        p = run("utf-8", "balance", "H2O2 + MnO2 -> H2O + O2 + MnO2")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(
            decode_output(p.stdout, "utf-8").splitlines(),
            ["2H2O2 + MnO2 -> 2H2O + O2 + MnO2", CATALYST_NOTE],
        )

    def test_written_equal_coefficients_kept(self) -> None:
        p = run("utf-8", "balance", "H2O2 + 2MnO2 -> H2O + O2 + 2MnO2")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(decode_output(p.stdout, "utf-8").splitlines()[0], "2H2O2 + 2MnO2 -> 2H2O + O2 + 2MnO2")

    def test_json_and_steps_carry_note(self) -> None:
        p = run("utf-8", "balance", "--json", "H2O2 + MnO2 -> H2O + O2 + MnO2")
        data = json.loads(decode_output(p.stdout, "utf-8"))
        self.assertEqual(data["balanced"], "2H2O2 + MnO2 -> 2H2O + O2 + MnO2")
        self.assertIn(CATALYST_NOTE[6:], data["notes"])
        p = run("utf-8", "balance", "--steps", "H2O2 + MnO2 -> H2O + O2 + MnO2")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn(CATALYST_NOTE[6:], decode_output(p.stdout, "utf-8"))

    def test_stoich_with_catalyst(self) -> None:
        p = run("utf-8", "stoich", "H2O2 + MnO2 -> H2O + O2 + MnO2", "--amount", "H2O2=68g", "--target", "O2")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn("2H2O2 + MnO2 -> 2H2O + O2 + MnO2", decode_output(p.stdout, "utf-8"))

    def test_other_ambiguous_still_ambiguous(self) -> None:
        p = run("utf-8", "balance", "C + O2 -> CO2 + CO")
        self.assertEqual(p.returncode, 1)
        self.assertTrue(decode_output(p.stderr, "utf-8").startswith("Ambiguous:"), p.stderr)

    def test_identical_sides_unchanged(self) -> None:
        p = run("utf-8", "balance", "H2O -> H2O")
        self.assertEqual(p.returncode, 0)
        self.assertEqual(
            decode_output(p.stdout, "utf-8").splitlines(),
            [
                "H2O -> H2O",
                "note: both sides contain the same species, so the equation describes no chemical change",
                "note: nothing to balance here; that is just water being water",
            ],
        )


class ReversibleArrowTests(unittest.TestCase):
    def test_reversible_arrows(self) -> None:
        for arrow in ("\u21cc", "<=>", "<->", "\u21c4"):
            with self.subTest(arrow=arrow):
                p = run("utf-8", "balance", f"N2 + H2 {arrow} NH3")
                self.assertEqual(p.returncode, 0, p.stderr)
                self.assertEqual(
                    decode_output(p.stdout, "utf-8").splitlines(),
                    [f"N2 + 3H2 {arrow} 2NH3", REV_NOTE],
                )

    def test_cp950_ascii_output_and_round_trip(self) -> None:
        for encoding in ("cp950", "ascii"):
            with self.subTest(encoding=encoding):
                p = run(encoding, "balance", "N2 + H2 \u21cc NH3")
                self.assertEqual(p.returncode, 0, p.stderr)
                first = decode_output(p.stdout, encoding).splitlines()[0]
                self.assertEqual(first, "N2 + 3H2 <=> 2NH3")
                again = run("utf-8", "balance", first)
                self.assertEqual(again.returncode, 0, again.stderr)
                self.assertEqual(decode_output(again.stdout, "utf-8").splitlines()[0], first)

    def test_stoich_reversible_note_in_json(self) -> None:
        p = run("utf-8", "stoich", "N2 + H2 \u21cc NH3", "--amount", "N2=28g", "--json")
        self.assertEqual(p.returncode, 0, p.stderr)
        notes = json.loads(decode_output(p.stdout, "utf-8"))["notes"]
        self.assertIn(
            "reversible reaction: the theoretical yield assumes the reaction goes to completion",
            notes,
        )

    def test_unsupported_arrows_still_rejected(self) -> None:
        for text in ("H2 <- H2O", "H2 \u21d4 H2O"):
            p = run("utf-8", "balance", text)
            self.assertEqual(p.returncode, 1)
            self.assertIn("not supported", decode_output(p.stderr, "utf-8"))


if __name__ == "__main__":
    unittest.main()
