"""Caret alignment for wide characters, lowercase hints, and the small easter eggs."""

from __future__ import annotations

import os
import subprocess
import sys
import unittest
from pathlib import Path

from chembalance.formula import parse_formula
from chembalance.width import display_width
from tests.streams import decode_output

ROOT = Path(__file__).resolve().parent.parent


def run(encoding: str, *args: str) -> subprocess.CompletedProcess[bytes]:
    env = dict(os.environ, PYTHONIOENCODING=encoding)
    env.pop("PYTHONUTF8", None)
    return subprocess.run(
        [sys.executable, "-m", "chembalance", *args],
        cwd=ROOT, capture_output=True, env=env, timeout=20,
    )


def caret_is_aligned(stderr: str) -> bool:
    """True if the ^ sits at the display column where its character is printed."""
    lines = stderr.rstrip("\n").split("\n")
    shown, caret = lines[-2], lines[-1]
    col = caret.index("^")
    width = 0
    for ch in shown:
        if width == col:
            return True
        width += display_width(ch)
    return width == col  # caret just after the last character


class WidthTests(unittest.TestCase):
    def test_display_width(self) -> None:
        self.assertEqual(display_width("H2O"), 3)
        self.assertEqual(display_width("\u4eca\u5929"), 4)
        self.assertEqual(display_width("\U0001f355"), 2)
        self.assertEqual(display_width("\uff21"), 2)
        self.assertEqual(display_width("e\u0301"), 1)


class CaretAlignmentTests(unittest.TestCase):
    CASES = [
        "\u4eca\u5929\u5929\u6c23\u5f88\u597d",
        "H2O -> \U0001f355",
        "H2O + \u4eca -> H2",
        "\uff28\uff12\uff2f) -> H2O",
        "H2O) + O2 -> H2O",
    ]

    def test_caret_aligned_in_utf8_ascii_and_cp950(self) -> None:
        for encoding in ("utf-8", "ascii", "cp950"):
            for text in self.CASES:
                with self.subTest(encoding=encoding, text=text):
                    p = run(encoding, "balance", text)
                    self.assertEqual(p.returncode, 1)
                    err = decode_output(p.stderr, encoding)
                    self.assertIn("^", err)
                    self.assertTrue(caret_is_aligned(err), err)

    def test_cjk_caret_is_at_the_end(self) -> None:
        p = run("utf-8", "balance", "\u4eca\u5929\u5929\u6c23\u5f88\u597d")
        lines = decode_output(p.stderr, "utf-8").rstrip("\n").split("\n")
        self.assertEqual(lines[-1].index("^"), 2 + 12)


class LowercaseHintTests(unittest.TestCase):
    def message(self, text: str) -> str:
        p = run("utf-8", "balance", text)
        self.assertEqual(p.returncode, 1)
        return decode_output(p.stderr, "utf-8")

    def test_banana_has_no_nana_hint(self) -> None:
        err = self.message("Banana + Apple -> Pie")
        self.assertNotIn("Nana", err)
        self.assertNotIn("did you mean", err)
        self.assertIn("Malformed input", err)

    def test_nacl_suggests_nacl(self) -> None:
        self.assertIn("did you mean 'NaCl'?", self.message("nacl -> Na + Cl2"))

    def test_helpful_hints_remain(self) -> None:
        self.assertIn("did you mean 'H'?", self.message("h2 + o2 -> h2o"))
        self.assertIn("did you mean 'Co' or 'CO'?", self.message("co2 -> c + o2"))

    def test_unsplittable_lowercase_has_no_hint(self) -> None:
        err = self.message("xyz -> X")
        self.assertNotIn("did you mean", err)


class EasterEggTests(unittest.TestCase):
    def test_water_being_water(self) -> None:
        p = run("utf-8", "balance", "H2O -> H2O")
        self.assertEqual(p.returncode, 0)
        out = decode_output(p.stdout, "utf-8")
        self.assertIn("same species", out)
        self.assertIn("water being water", out)

    def test_other_identical_sides_have_no_water_note(self) -> None:
        p = run("utf-8", "balance", "NaCl -> NaCl")
        self.assertEqual(p.returncode, 0)
        self.assertNotIn("water being water", decode_output(p.stdout, "utf-8"))

    def test_fruit_hint_is_still_malformed(self) -> None:
        p = run("utf-8", "balance", "Banana + Apple -> Pie")
        self.assertEqual(p.returncode, 1)
        err = decode_output(p.stderr, "utf-8")
        self.assertTrue(err.startswith("Malformed input"), err)
        self.assertIn("looks like food, not a chemical formula", err)

    def test_messages_are_ascii_safe_on_cp950(self) -> None:
        for text in ("Banana + Apple -> Pie", "H2O -> H2O"):
            p = run("cp950", "balance", text)
            self.assertNotIn(b"Internal error", p.stderr)
            decode_output((p.stdout + p.stderr), "cp950")


if __name__ == "__main__":
    unittest.main()
