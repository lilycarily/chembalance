"""Hostile inputs: the four classes named in the brief (empty, malformed, huge, ambiguous).

Every case must raise a ChemBalanceError with the expected ``code`` and must
finish quickly.  Nothing may crash with an unexpected exception or hang.
"""

import time
import unittest

from chembalance.balancer import balance_equation
from chembalance.errors import (
    AmbiguousError,
    ChemBalanceError,
    EmptyInputError,
    InputTooLargeError,
    ParseError,
    UnbalanceableError,
)

EMPTY = [
    "",
    " ",
    "\t\n",
    "->",
    "-> H2O",
    "H2 ->",
    "H2 + -> H2O",
    "H2 ++ O2 -> H2O",
    "H2 + O2 -> + H2O",
    "H2 + O2 -> H2O +",
]

MALFORMED = [
    "H2 + O2 H2O",          # missing arrow
    "Xx + O2 -> XxO2",      # unknown element
    "h2 + o2 -> h2o",       # lowercase symbols
    "(H2 + O2 -> H2O",      # unclosed bracket
    "H2) + O2 -> H2O",      # unmatched closing bracket
    "Ca(OH]2 -> CaO",       # mismatched bracket types
    "H2O! -> H2",           # illegal character
    "H0 + O2 -> H2O",       # zero subscript
    "H02 + O2 -> H2O",      # leading zero subscript
    "0H2 + O2 -> H2O",      # zero coefficient
    "Ca()2 -> Ca",          # empty group
    "CuSO4··5H2O -> CuSO4", # empty hydrate part
    "H2 + O2 <-> H2O",      # equilibrium arrow not supported
    "Na+ Cl- -> NaCl",      # missing separator after a charge
    "Fe^ + O2 -> FeO",      # caret without a charge
    "e + H+ -> H",          # bare electron
]

HUGE = [
    "H" + "9" * 100 + " + O2 -> H2O",                 # giant subscript
    "C10000 + O2 -> CO2",                              # subscript above limit
    "9" * 50 + "H2 + O2 -> H2O",                       # giant coefficient
    "(" * 300 + "H" + ")" * 300 + " -> H2",            # deep nesting
    "H2 + " * 200 + "O2 -> H2O",                       # many species
    "H2O + " * 300 + "O2 -> H2O",                      # very long equation
    "CuSO4" + "·H2O" * 50 + " -> CuSO4",               # many hydrate parts
    "C" + "9" * 5000,                                  # huge garbage
]

AMBIGUOUS = [
    "H2 -> O2 -> H2O",                # multiple arrows
    "C + O2 -> CO2 + CO",             # two independent reactions
    "H2O -> H2 + O2 + H2O2",          # two independent reactions
    "C + O2 + H2 -> CO2 + H2O",       # two independent reactions
    "SO42- + Ba2+ -> BaSO4",          # ambiguous charge notation
    "PO43- + H+ -> HPO42-",           # ambiguous charge notation
]


class HostileInputTests(unittest.TestCase):
    def assert_error(self, text: str, expected: type[ChemBalanceError], code: str) -> None:
        start = time.monotonic()
        with self.assertRaises(expected) as cm:
            balance_equation(text)
        self.assertLess(time.monotonic() - start, 2.0, "took too long")
        self.assertEqual(cm.exception.code, code)
        # The message must be non-empty and formattable.
        self.assertTrue(cm.exception.format(text))

    def test_empty_inputs(self) -> None:
        for text in EMPTY:
            with self.subTest(text=text):
                self.assert_error(text, EmptyInputError, "empty")

    def test_malformed_inputs(self) -> None:
        for text in MALFORMED:
            with self.subTest(text=text):
                self.assert_error(text, ParseError, "malformed")

    def test_huge_inputs(self) -> None:
        for text in HUGE:
            with self.subTest(text=text[:40]):
                self.assert_error(text, InputTooLargeError, "huge")

    def test_ambiguous_inputs(self) -> None:
        for text in AMBIGUOUS:
            with self.subTest(text=text):
                self.assert_error(text, AmbiguousError, "ambiguous")

    def test_case_confusion_between_co_Co_CO(self) -> None:
        # 'co' is not guessed; 'Co' is cobalt; 'CO' is carbon monoxide.
        self.assert_error("co + O2 -> co2", ParseError, "malformed")
        self.assertEqual(balance_equation("2Co + O2 -> CoO").balanced, "2Co + O2 -> 2CoO")
        self.assertEqual(balance_equation("CO + O2 -> CO2").balanced, "2CO + O2 -> 2CO2")

    def test_huge_but_valid_within_limits_is_fast(self) -> None:
        text = "C9999H9999 + O2 -> CO2 + H2O"
        start = time.monotonic()
        result = balance_equation(text)
        self.assertLess(time.monotonic() - start, 2.0)
        self.assertEqual(result.balanced, "4C9999H9999 + 49995O2 -> 39996CO2 + 19998H2O")

    def test_limits_boundary_species_count(self) -> None:
        # 20 species on the left is allowed by the limit; 21 is rejected.
        left20 = " + ".join(["H2O"] * 1 + ["NaCl"] * 19)
        balance_or_error = None
        try:
            balance_equation(left20 + " -> H2O + NaCl")
        except ChemBalanceError as err:
            balance_or_error = err
        self.assertNotIsInstance(balance_or_error, InputTooLargeError)
        left21 = " + ".join(["H2O"] + ["NaCl"] * 20)
        self.assert_error(left21 + " -> H2O + NaCl", InputTooLargeError, "huge")


class NegativeTests(unittest.TestCase):
    """Reactions that are well formed but cannot be balanced."""

    UNBALANCEABLE = [
        "H2 -> O2",
        "NaOH + HCl -> NaCl",            # H and O missing on the right
        "H2 + O2 -> H2O + N2",           # N only on the right
        "Fe -> Fe2O3",
        "H2O -> H2",                     # O lost
        "Na+ + Cl- -> NaCl + e-",        # charge 0 on the left, -1 on the right
    ]

    def test_unbalanceable(self) -> None:
        for text in self.UNBALANCEABLE:
            with self.subTest(text=text):
                with self.assertRaises(UnbalanceableError) as cm:
                    balance_equation(text)
                self.assertEqual(cm.exception.code, "unbalanceable")

    def test_charge_not_conserved(self) -> None:
        with self.assertRaises(UnbalanceableError):
            balance_equation("Na+ -> NaCl")

    def test_species_that_would_need_zero_coefficient(self) -> None:
        # If H2 on the right had to be zero, the reaction cannot use every species.
        with self.assertRaises(ChemBalanceError):
            balance_equation("H2 + O2 -> H2O + He")


if __name__ == "__main__":
    unittest.main()
