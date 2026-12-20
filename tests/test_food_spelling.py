"""Food-word hints that mention an element spelling, and the BaNaNa note."""

from __future__ import annotations

import os
import subprocess
import sys
import unittest
from pathlib import Path

from chembalance.formula import _FOOD_WORDS, _cased_as_elements
from tests.streams import decode_output

ROOT = Path(__file__).resolve().parent.parent


def run(encoding: str, *args: str) -> subprocess.CompletedProcess[bytes]:
    env = dict(os.environ, PYTHONIOENCODING=encoding)
    env.pop("PYTHONUTF8", None)
    return subprocess.run(
        [sys.executable, "-m", "chembalance", *args],
        cwd=ROOT, capture_output=True, env=env, timeout=20,
    )


class FoodSpellingTests(unittest.TestCase):
    def test_which_food_words_split_into_elements(self) -> None:
        split = {w: _cased_as_elements(w) for w in _FOOD_WORDS if _cased_as_elements(w)}
        for word, spelling in {"banana": "BaNaNa", "bananas": "BaNaNaS", "orange": "ORaNGe"}.items():
            self.assertEqual(split[word], spelling)

    def test_banana_hint_mentions_bananas_spelling(self) -> None:
        for encoding in ("utf-8", "ascii", "cp950"):
            with self.subTest(encoding=encoding):
                p = run(encoding, "balance", "Banana + Apple -> Pie")
                self.assertEqual(p.returncode, 1)
                err = decode_output(p.stderr, encoding)
                self.assertTrue(err.startswith("Malformed input"), err)
                self.assertIn(
                    "'Banana' looks like food, not a chemical formula "
                    "(though BaNaNa = Ba + Na + Na works as a formula, if you insist)",
                    err,
                )
                self.assertNotIn("did you mean", err)

    def test_food_word_without_split_keeps_plain_message(self) -> None:
        p = run("utf-8", "balance", "apple -> pie")
        self.assertEqual(p.returncode, 1)
        err = decode_output(p.stderr, "utf-8")
        self.assertIn("'apple' looks like food, not a chemical formula at", err)
        self.assertNotIn("though", err)

    def test_spelled_formula_parses(self) -> None:
        from chembalance.formula import parse_formula

        self.assertEqual(parse_formula("BaNaNa").counts, {"Ba": 1, "Na": 2})


class BananaNoteTests(unittest.TestCase):
    def test_bananas_gets_one_note(self) -> None:
        p = run("utf-8", "balance", "BaNaNa -> Ba + 2Na")
        self.assertEqual(p.returncode, 0, p.stderr)
        lines = decode_output(p.stdout, "utf-8").splitlines()
        self.assertEqual(lines[0], "BaNaNa -> Ba + 2Na")
        self.assertEqual(lines[1:], ["note: a banana, chemically speaking"])

    def test_no_note_without_bananas(self) -> None:
        p = run("utf-8", "balance", "H2 + O2 -> H2O")
        self.assertNotIn("banana", decode_output(p.stdout, "utf-8"))

    def test_bananas_error_unchanged(self) -> None:
        # Malformed input that mentions BaNaNa stays a plain error (notes are
        # only printed for successful balances).
        p = run("utf-8", "balance", "BaNaNa) -> Ba")
        self.assertEqual(p.returncode, 1)
        self.assertNotIn("banana, chemically", decode_output(p.stderr, "utf-8"))


if __name__ == "__main__":
    unittest.main()
