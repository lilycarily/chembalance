"""Fixes from the Windows review: food hints, ASCII arrow list, lowercase hints, fullwidth."""

from __future__ import annotations

import os
import subprocess
import sys
import unittest
from pathlib import Path
from tests.streams import decode_output

ROOT = Path(__file__).resolve().parent.parent


def run(encoding: str, *args: str) -> subprocess.CompletedProcess[bytes]:
    env = dict(os.environ, PYTHONIOENCODING=encoding)
    env.pop("PYTHONUTF8", None)
    return subprocess.run(
        [sys.executable, "-m", "chembalance", *args],
        cwd=ROOT, capture_output=True, env=env, timeout=20,
    )


def err(encoding: str, text: str) -> tuple[int, str]:
    p = run(encoding, "balance", text)
    return p.returncode, decode_output(p.stderr, encoding)


class NoArrowFoodTests(unittest.TestCase):
    def test_single_food_words_get_hint(self) -> None:
        cases = {
            "Banana": "'Banana' looks like food, not a chemical formula (though BaNaNa = Ba + Na + Na works as a formula, if you insist)",
            "  bacon ": "'bacon' looks like food, not a chemical formula (though BaCoN = Ba + Co + N works as a formula, if you insist)",
            "Apple": "'Apple' looks like food, not a chemical formula at",
        }
        for text, expected in cases.items():
            with self.subTest(text=text):
                code, e = err("utf-8", text)
                self.assertEqual(code, 1)
                self.assertTrue(e.startswith("Malformed input: no reaction arrow found"), e)
                self.assertIn(expected, e)

    def test_non_food_word_unchanged(self) -> None:
        code, e = err("utf-8", "H2O")
        self.assertEqual(code, 1)
        self.assertIn("use '->', '=' or '\u2192' at position", e)
        self.assertNotIn("food", e)


class AsciiArrowListTests(unittest.TestCase):
    def test_no_duplicate_arrow_on_non_utf8(self) -> None:
        for encoding in ("ascii", "cp950"):
            for text in ("bacon", "H2 + O2", "H2 + O2 <- H2O"):
                with self.subTest(encoding=encoding, text=text):
                    code, e = err(encoding, text)
                    self.assertEqual(code, 1)
                    self.assertIn("use '->' or '='", e)
                    self.assertNotIn("or '->'", e)

    def test_utf8_keeps_arrow_list(self) -> None:
        code, e = err("utf-8", "H2 + O2")
        self.assertIn("use '->', '=' or '\u2192'", e)


class CapitalisedFoodTests(unittest.TestCase):
    def test_apple_unknown_element_gets_food_hint(self) -> None:
        code, e = err("utf-8", "Apple -> O2")
        self.assertEqual(code, 1)
        self.assertTrue(e.startswith("Malformed input: unknown element symbol 'A'"), e)
        self.assertIn("'Apple' looks like food, not a chemical formula", e)

    def test_capitalised_bacon_gets_spelling(self) -> None:
        code, e = err("utf-8", "Bacon + Eggs -> Food")
        self.assertEqual(code, 1)
        self.assertIn("BaCoN = Ba + Co + N", e)

    def test_valid_capitalised_splits_still_balance(self) -> None:
        for text, expected in (
            ("SOUP -> S + O + U + P", "SOUP -> S + O + U + P"),
            ("BaCoN -> Ba + Co + N", "BaCoN -> Ba + Co + N"),
            ("BaNaNa -> Ba + 2Na", "BaNaNa -> Ba + 2Na"),
        ):
            with self.subTest(text=text):
                p = run("utf-8", "balance", text)
                self.assertEqual(p.returncode, 0, p.stderr)
                self.assertEqual(decode_output(p.stdout, "utf-8").splitlines()[0], expected)
                self.assertNotIn("food", decode_output(p.stdout, "utf-8"))

    def test_unknown_element_non_food_unchanged(self) -> None:
        code, e = err("utf-8", "Xx -> O2")
        self.assertIn("unknown element symbol 'X' at", e)
        self.assertNotIn("food", e)


class LowercaseBothReadingsTests(unittest.TestCase):
    def test_co_lists_both(self) -> None:
        code, e = err("utf-8", "co + o2 -> co2")
        self.assertEqual(code, 1)
        self.assertIn("did you mean 'Co' or 'CO'?", e)

    def test_nacl_only_nacl(self) -> None:
        code, e = err("utf-8", "nacl -> Na + Cl2")
        self.assertIn("did you mean 'NaCl'?", e)


class FullwidthTests(unittest.TestCase):
    def test_fullwidth_equation_balances(self) -> None:
        p = run("utf-8", "balance", "\uff28\uff12 + \uff2f\uff12 \u2192 \uff28\uff12\uff2f")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(decode_output(p.stdout, "utf-8").strip(), "2H2 + O2 \u2192 2H2O")

    def test_fullwidth_caret_position_maps_to_original(self) -> None:
        code, e = err("utf-8", "\uff28\uff12\uff2f) -> H2O")
        self.assertEqual(code, 1)
        self.assertIn("unmatched closing ')' at position 4", e)
        lines = e.rstrip("\n").split("\n")
        self.assertEqual(lines[-2], "  \uff28\uff12\uff2f) -> H2O")
        # three fullwidth characters take two columns each, plus the indent
        self.assertEqual(lines[-1].index("^"), 2 + 6)

    def test_superscripts_unchanged(self) -> None:
        p = run("utf-8", "balance", "Cr2O7\u00b2\u207b + 14H+ + 6Fe\u00b2\u207a -> 2Cr\u00b3\u207a + 6Fe\u00b3\u207a + 7H2O")
        self.assertEqual(p.returncode, 0, p.stderr)


if __name__ == "__main__":
    unittest.main()
