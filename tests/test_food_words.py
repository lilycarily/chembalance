"""Common food words: which ones split into element symbols, and how."""

from __future__ import annotations

import os
import subprocess
import sys
import unittest
from pathlib import Path

from chembalance.formula import _FOOD_WORDS, _cased_as_elements, _element_parts, parse_formula

ROOT = Path(__file__).resolve().parent.parent

#: word -> expected element spelling, or None if the word cannot be split.
EXPECTED: dict[str, str | None] = {
    "banana": "BaNaNa", "bananas": "BaNaNaS", "orange": "ORaNGe",
    "bacon": "BaCoN", "tacos": "TaCoS", "nachos": "NaCHoS", "scones": "ScONeS",
    "chips": "CHIPS", "soup": "SOUP", "wine": "WINe", "beer": "BeEr",
    "honey": "HoNeY", "candy": "CaNdY", "sushi": "SUSHI", "nuts": "NUTs",
    "broccoli": "BrOCCoLi", "cookies": "CoOKIEs", "popcorn": "PoPCoRn",
    "onion": "ONiON", "kiwi": "KIWI", "pasta": "PaSTa", "pancakes": "PaNCaKEs",
    "corn": "CoRn",
    "rice": None, "beef": None, "potato": None, "tomato": None, "apple": None,
    "pie": None, "cocoa": None,
}


def run(*args: str) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    return subprocess.run(
        [sys.executable, "-m", "chembalance", *args],
        cwd=ROOT, capture_output=True, text=True, env=env, timeout=20,
    )


class FoodWordTableTests(unittest.TestCase):
    def test_table(self) -> None:
        for word, spelling in EXPECTED.items():
            with self.subTest(word=word):
                self.assertIn(word, _FOOD_WORDS)
                self.assertEqual(_cased_as_elements(word), spelling)

    def test_spellings_parse_back(self) -> None:
        for word, spelling in EXPECTED.items():
            if spelling is None:
                continue
            with self.subTest(word=word):
                parse_formula(spelling)
                self.assertEqual("".join(_element_parts(spelling)), spelling)

    def test_bacon_prefers_readable_split(self) -> None:
        self.assertEqual(_element_parts("BaCoN"), ["Ba", "Co", "N"])

    def test_cli_hints(self) -> None:
        p = run("balance", "bacon + eggs -> breakfast")
        self.assertEqual(p.returncode, 1)
        self.assertIn("(though BaCoN = Ba + Co + N works as a formula, if you insist)", p.stderr)
        p = run("balance", "rice -> x")
        self.assertEqual(p.returncode, 1)
        self.assertIn("'rice' looks like food, not a chemical formula at", p.stderr)
        self.assertNotIn("though", p.stderr)

    def test_valid_formula_spelled_like_food_is_not_intercepted(self) -> None:
        p = run("balance", "SOUP -> S + O + U + P")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(p.stdout.splitlines()[0], "SOUP -> S + O + U + P")
        self.assertNotIn("food", p.stdout + p.stderr)
        p = run("balance", "KIWI -> K + I + W + I")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertNotIn("food", p.stdout + p.stderr)

    def test_existing_banana_output_unchanged(self) -> None:
        p = run("balance", "Banana + Apple -> Pie")
        self.assertIn(
            "'Banana' looks like food, not a chemical formula "
            "(though BaNaNa = Ba + Na + Na works as a formula, if you insist)",
            p.stderr,
        )


if __name__ == "__main__":
    unittest.main()
