"""Unit tests for formula parsing."""

import unittest

from chembalance.errors import AmbiguousError, InputTooLargeError, ParseError
from chembalance.formula import parse_formula


class ElementAndSubscriptTests(unittest.TestCase):
    def test_simple(self) -> None:
        f = parse_formula("H2O")
        self.assertEqual(f.counts, {"H": 2, "O": 1})
        self.assertEqual(f.charge, 0)

    def test_two_letter_element(self) -> None:
        self.assertEqual(parse_formula("NaCl").counts, {"Na": 1, "Cl": 1})

    def test_multi_digit_subscript(self) -> None:
        self.assertEqual(parse_formula("C12H22O11").counts, {"C": 12, "H": 22, "O": 11})

    def test_repeated_element_counts_add(self) -> None:
        self.assertEqual(parse_formula("CH3COOH").counts, {"C": 2, "H": 4, "O": 2})

    def test_unicode_subscripts(self) -> None:
        self.assertEqual(parse_formula("H₂SO₄").counts, {"H": 2, "S": 1, "O": 4})

    def test_single_atom(self) -> None:
        self.assertEqual(parse_formula("Fe").counts, {"Fe": 1})

    def test_state_symbols_ignored(self) -> None:
        for s in ("H2O(l)", "H2O(g)", "NaCl(aq)", "Fe(s)"):
            with self.subTest(s=s):
                self.assertEqual(parse_formula(s).counts, parse_formula(s.split("(")[0]).counts)


class GroupTests(unittest.TestCase):
    def test_parentheses(self) -> None:
        self.assertEqual(parse_formula("Ca(OH)2").counts, {"Ca": 1, "O": 2, "H": 2})

    def test_group_without_subscript(self) -> None:
        self.assertEqual(parse_formula("Al(OH)3").counts, {"Al": 1, "O": 3, "H": 3})

    def test_square_brackets(self) -> None:
        self.assertEqual(
            parse_formula("K4[Fe(CN)6]").counts, {"K": 4, "Fe": 1, "C": 6, "N": 6}
        )

    def test_nested_mixed_brackets(self) -> None:
        self.assertEqual(
            parse_formula("[Cu(NH3)4]SO4").counts,
            {"Cu": 1, "N": 4, "H": 12, "S": 1, "O": 4},
        )

    def test_deep_nesting(self) -> None:
        self.assertEqual(parse_formula("((CH3)2CH)2O").counts, {"C": 6, "H": 14, "O": 1})

    def test_phosphate(self) -> None:
        self.assertEqual(parse_formula("Ca3(PO4)2").counts, {"Ca": 3, "P": 2, "O": 8})


class HydrateTests(unittest.TestCase):
    expected = {"Cu": 1, "S": 1, "O": 9, "H": 10}

    def test_middle_dot(self) -> None:
        self.assertEqual(parse_formula("CuSO4·5H2O").counts, self.expected)

    def test_asterisk(self) -> None:
        self.assertEqual(parse_formula("CuSO4*5H2O").counts, self.expected)

    def test_bullet_and_dot_operator(self) -> None:
        for sep in ("•", "⋅", "∙"):
            with self.subTest(sep=sep):
                self.assertEqual(parse_formula("CuSO4" + sep + "5H2O").counts, self.expected)

    def test_two_digit_multiplier(self) -> None:
        self.assertEqual(
            parse_formula("Na2CO3*10H2O").counts, {"Na": 2, "C": 1, "O": 13, "H": 20}
        )

    def test_multiplier_defaults_to_one(self) -> None:
        self.assertEqual(parse_formula("CuSO4·H2O").counts, {"Cu": 1, "S": 1, "O": 5, "H": 2})

    def test_hydrate_with_groups(self) -> None:
        self.assertEqual(
            parse_formula("Mg(NO3)2*6H2O").counts, {"Mg": 1, "N": 2, "O": 12, "H": 12}
        )

    def test_double_separator_is_malformed(self) -> None:
        with self.assertRaises(ParseError):
            parse_formula("CuSO4··5H2O")

    def test_trailing_separator_is_malformed(self) -> None:
        with self.assertRaises(ParseError):
            parse_formula("CuSO4·")


class ChargeTests(unittest.TestCase):
    def check(self, text: str, counts: dict[str, int], charge: int) -> None:
        f = parse_formula(text)
        self.assertEqual(f.counts, counts, text)
        self.assertEqual(f.charge, charge, text)

    def test_sign_then_digits(self) -> None:
        self.check("Fe+3", {"Fe": 1}, 3)
        self.check("Fe+2", {"Fe": 1}, 2)
        self.check("O-2", {"O": 1}, -2)

    def test_caret(self) -> None:
        self.check("SO4^2-", {"S": 1, "O": 4}, -2)
        self.check("Fe^3+", {"Fe": 1}, 3)
        self.check("Cr2O7^2-", {"Cr": 2, "O": 7}, -2)
        self.check("NH4^+", {"N": 1, "H": 4}, 1)
        self.check("Fe^+3", {"Fe": 1}, 3)

    def test_single_atom_digits_then_sign(self) -> None:
        self.check("Fe3+", {"Fe": 1}, 3)
        self.check("Cu2+", {"Cu": 1}, 2)
        self.check("O2-", {"O": 1}, -2)

    def test_parenthesised_charge(self) -> None:
        self.check("SO4(2-)", {"S": 1, "O": 4}, -2)
        self.check("Fe(3+)", {"Fe": 1}, 3)

    def test_unicode_superscripts(self) -> None:
        self.check("SO4²⁻", {"S": 1, "O": 4}, -2)
        self.check("Fe³⁺", {"Fe": 1}, 3)
        self.check("Cl⁻", {"Cl": 1}, -1)

    def test_unit_charge(self) -> None:
        self.check("Na+", {"Na": 1}, 1)
        self.check("Cl-", {"Cl": 1}, -1)
        self.check("NH4+", {"N": 1, "H": 4}, 1)
        self.check("HCO3-", {"H": 1, "C": 1, "O": 3}, -1)
        self.check("H3O+", {"H": 3, "O": 1}, 1)
        self.check("MnO4-", {"Mn": 1, "O": 4}, -1)

    def test_unicode_minus(self) -> None:
        self.check("Cl−", {"Cl": 1}, -1)

    def test_electron(self) -> None:
        for text in ("e-", "e^-", "e⁻"):
            with self.subTest(text=text):
                f = parse_formula(text)
                self.assertTrue(f.is_electron)
                self.assertEqual(f.counts, {})
                self.assertEqual(f.charge, -1)

    def test_bare_electron_rejected(self) -> None:
        with self.assertRaises(ParseError):
            parse_formula("e")

    def test_polyatomic_two_digit_charge_is_ambiguous(self) -> None:
        for text in ("SO42-", "PO43-", "Cr2O72-"):
            with self.subTest(text=text), self.assertRaises(AmbiguousError):
                parse_formula(text)

    def test_charge_without_formula(self) -> None:
        for text in ("^2-", "+", "-"):
            with self.subTest(text=text), self.assertRaises(ParseError):
                parse_formula(text)

    def test_bad_caret_suffix(self) -> None:
        for text in ("Fe^", "Fe^3", "Fe^a"):
            with self.subTest(text=text), self.assertRaises(ParseError):
                parse_formula(text)


class MalformedFormulaTests(unittest.TestCase):
    def test_unknown_element(self) -> None:
        with self.assertRaises(ParseError) as cm:
            parse_formula("Xx2")
        self.assertIn("unknown element", str(cm.exception))

    def test_lowercase_suggests_capital(self) -> None:
        with self.assertRaises(ParseError) as cm:
            parse_formula("h2o")
        self.assertIn("capital", str(cm.exception))

    def test_case_confusion_co_is_rejected_not_guessed(self) -> None:
        with self.assertRaises(ParseError):
            parse_formula("co")
        self.assertEqual(parse_formula("Co").counts, {"Co": 1})
        self.assertEqual(parse_formula("CO").counts, {"C": 1, "O": 1})

    def test_unmatched_brackets(self) -> None:
        for text in ("(H2O", "H2O)", "[Fe(CN)6", "Ca(OH]2", "H2O]"):
            with self.subTest(text=text), self.assertRaises(ParseError):
                parse_formula(text)

    def test_empty_group(self) -> None:
        with self.assertRaises(ParseError):
            parse_formula("Ca()2")

    def test_zero_or_leading_zero_subscript(self) -> None:
        for text in ("H0", "H02O", "Ca(OH)0"):
            with self.subTest(text=text), self.assertRaises(ParseError):
                parse_formula(text)

    def test_illegal_characters(self) -> None:
        for text in ("H2O!", "H2O@", "H2/O", "H2O#"):
            with self.subTest(text=text), self.assertRaises(ParseError):
                parse_formula(text)

    def test_negative_subscript_is_rejected(self) -> None:
        with self.assertRaises(ParseError):
            parse_formula("H-2O")

    def test_error_reports_position(self) -> None:
        with self.assertRaises(ParseError) as cm:
            parse_formula("H2O)")
        self.assertEqual(cm.exception.position, 3)


class HugeFormulaTests(unittest.TestCase):
    def test_huge_subscript(self) -> None:
        with self.assertRaises(InputTooLargeError):
            parse_formula("H" + "9" * 50)

    def test_subscript_above_limit(self) -> None:
        with self.assertRaises(InputTooLargeError):
            parse_formula("C10000")

    def test_long_formula(self) -> None:
        with self.assertRaises(InputTooLargeError):
            parse_formula("H2O" * 100)

    def test_deep_nesting_does_not_crash(self) -> None:
        with self.assertRaises(InputTooLargeError):
            parse_formula("(" * 60 + "H" + ")" * 60)

    def test_nesting_at_limit_is_ok(self) -> None:
        f = parse_formula("(" * 20 + "H2" + ")" * 20)
        self.assertEqual(f.counts, {"H": 2})


class DotHydrateTests(unittest.TestCase):
    def test_dot_followed_by_digit_is_hydrate_separator(self) -> None:
        self.assertEqual(parse_formula("CuSO4.5H2O").counts, {"Cu": 1, "S": 1, "O": 9, "H": 10})
        self.assertEqual(parse_formula("Na2CO3.10H2O").counts, {"Na": 2, "C": 1, "O": 13, "H": 20})

    def test_dot_not_followed_by_digit_is_rejected(self) -> None:
        with self.assertRaises(ParseError):
            parse_formula("CuSO4.H2O")


if __name__ == "__main__":
    unittest.main()
