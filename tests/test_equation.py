"""Unit tests for equation parsing (arrows, separators, coefficients)."""

import unittest

from chembalance.equation import parse_equation
from chembalance.errors import (
    AmbiguousError,
    EmptyInputError,
    InputTooLargeError,
    ParseError,
)


def texts(terms):
    return [t.formula.text for t in terms]


class ArrowTests(unittest.TestCase):
    def test_arrow_variants(self) -> None:
        for arrow in ("->", "-->", "=>", "=", "→", "⟶", "⇒"):
            with self.subTest(arrow=arrow):
                eq = parse_equation(f"H2 + O2 {arrow} H2O")
                self.assertEqual(texts(eq.reactants), ["H2", "O2"])
                self.assertEqual(texts(eq.products), ["H2O"])
                self.assertEqual(eq.arrow, arrow)

    def test_unicode_minus_arrow(self) -> None:
        eq = parse_equation("H2 + O2 −> H2O")
        self.assertEqual(texts(eq.products), ["H2O"])

    def test_no_arrow(self) -> None:
        with self.assertRaises(ParseError):
            parse_equation("H2 + O2 H2O")

    def test_multiple_arrows_are_ambiguous(self) -> None:
        for text in ("H2 -> O2 -> H2O", "A = B = C", "H2 → O2 -> H2O"):
            with self.subTest(text=text), self.assertRaises(AmbiguousError):
                parse_equation(text)

    def test_reversible_arrows_accepted(self) -> None:
        # Previously these equilibrium arrows were rejected as unsupported.
        for text, arrow in (("H2 <-> H2O", "<->"), ("N2 + H2 <=> NH3", "<=>"), ("H2 ⇌ H2O", "⇌"),
                            ("N2 + H2 ⇄ NH3", "⇄")):
            with self.subTest(text=text):
                self.assertEqual(parse_equation(text).arrow, arrow)

    def test_other_equilibrium_arrows_still_rejected(self) -> None:
        for text in ("H2 <- H2O", "H2 ⇔ H2O"):
            with self.subTest(text=text), self.assertRaises(ParseError):
                parse_equation(text)


class SeparatorTests(unittest.TestCase):
    def test_spaces_optional(self) -> None:
        eq = parse_equation("H2+O2->H2O")
        self.assertEqual(texts(eq.reactants), ["H2", "O2"])

    def test_plus_in_charge_sign_then_digit(self) -> None:
        eq = parse_equation("Fe+3 + e- -> Fe+2")
        self.assertEqual(texts(eq.reactants), ["Fe+3", "e-"])
        self.assertEqual(eq.reactants[0].formula.charge, 3)

    def test_plus_in_charge_digit_then_sign(self) -> None:
        eq = parse_equation("Fe3+ + e- → Fe2+")
        self.assertEqual(texts(eq.reactants), ["Fe3+", "e-"])
        self.assertEqual(texts(eq.products), ["Fe2+"])

    def test_plus_in_caret_charge(self) -> None:
        eq = parse_equation("Cr2O7^2- + 14H+ + 6Fe^2+ -> 2Cr^3+ + 6Fe^3+ + 7H2O")
        self.assertEqual(texts(eq.reactants), ["Cr2O7^2-", "H+", "Fe^2+"])
        self.assertEqual(texts(eq.products), ["Cr^3+", "Fe^3+", "H2O"])

    def test_charge_then_separator(self) -> None:
        eq = parse_equation("Na+ + Cl- -> NaCl")
        self.assertEqual(texts(eq.reactants), ["Na+", "Cl-"])
        eq = parse_equation("NH4+ + OH- -> NH3 + H2O")
        self.assertEqual(texts(eq.reactants), ["NH4+", "OH-"])

    def test_missing_separator_after_charge_is_reported(self) -> None:
        with self.assertRaises(ParseError) as cm:
            parse_equation("Na+ Cl- -> NaCl")
        self.assertIn("separator", str(cm.exception))

    def test_plus_followed_by_coefficient(self) -> None:
        eq = parse_equation("H2+2O2->H2O")
        self.assertEqual(texts(eq.reactants), ["H2", "O2"])
        self.assertEqual(eq.reactants[1].given_coefficient, 2)

    def test_hydrate_star_is_not_separator(self) -> None:
        eq = parse_equation("CuSO4*5H2O -> CuSO4 + 5H2O")
        self.assertEqual(texts(eq.reactants), ["CuSO4*5H2O"])


class CoefficientTests(unittest.TestCase):
    def test_leading_coefficients_recorded(self) -> None:
        eq = parse_equation("2H2 + O2 = 2H2O")
        self.assertEqual([t.given_coefficient for t in eq.reactants], [2, None])
        self.assertEqual([t.given_coefficient for t in eq.products], [2])

    def test_coefficient_with_space(self) -> None:
        eq = parse_equation("2 H2 + O2 -> 2 H2O")
        self.assertEqual(texts(eq.reactants), ["H2", "O2"])

    def test_zero_coefficient(self) -> None:
        with self.assertRaises(ParseError):
            parse_equation("0H2 + O2 -> H2O")

    def test_coefficient_without_formula(self) -> None:
        with self.assertRaises(ParseError):
            parse_equation("2 + O2 -> H2O")

    def test_huge_coefficient(self) -> None:
        with self.assertRaises(InputTooLargeError):
            parse_equation("9" * 30 + "H2 + O2 -> H2O")


class EmptyEquationTests(unittest.TestCase):
    def test_empty_string(self) -> None:
        with self.assertRaises(EmptyInputError):
            parse_equation("")

    def test_whitespace_only(self) -> None:
        with self.assertRaises(EmptyInputError):
            parse_equation("   \t ")

    def test_empty_left_side(self) -> None:
        with self.assertRaises(EmptyInputError):
            parse_equation("-> H2O")

    def test_empty_right_side(self) -> None:
        with self.assertRaises(EmptyInputError):
            parse_equation("H2 ->")

    def test_empty_species_between_plus(self) -> None:
        for text in ("H2 + -> H2O", "H2 ++ O2 -> H2O", "H2 + O2 -> + H2O"):
            with self.subTest(text=text), self.assertRaises(EmptyInputError):
                parse_equation(text)


if __name__ == "__main__":
    unittest.main()
