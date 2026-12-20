"""Oxidation states written as Roman numerals, such as Fe(III)."""

import unittest

from chembalance.balancer import balance_equation
from chembalance.errors import ChemBalanceError, ParseError
from chembalance.formula import parse_formula


class RomanOxidationTests(unittest.TestCase):
    def test_previously_misread_as_iodine(self) -> None:
        # Before, Fe(III) was silently read as Fe plus three iodine atoms.
        self.assertEqual(parse_formula("Fe(III)").counts, {"Fe": 1, "I": 3})

    def test_annotations_are_accepted(self) -> None:
        cases = [
            ("Fe(III)Cl3 -> FeCl3", "Fe(III)Cl3 -> FeCl3"),
            ("Cu(II)O -> CuO", "Cu(II)O -> CuO"),
            ("Mn(IV)O2 + HCl -> MnCl2 + Cl2 + H2O", "Mn(IV)O2 + 4HCl -> MnCl2 + Cl2 + 2H2O"),
            ("Fe(III)(OH)3 -> Fe(OH)3", "Fe(III)(OH)3 -> Fe(OH)3"),
            ("Fe(III)^3+ + e- -> Fe(II)^2+", "Fe(III)^3+ + e- -> Fe(II)^2+"),
            ("Fe(III)Cl3 -> Fe(II)Cl2 + Cl2", "2Fe(III)Cl3 -> 2Fe(II)Cl2 + Cl2"),
            ("Ti(IV)O2 -> TiO2", "Ti(IV)O2 -> TiO2"),
            ("Fe(IX) -> Fe", "Fe(IX) -> Fe"),
        ]
        for text, expected in cases:
            with self.subTest(text=text):
                result = balance_equation(text)
                self.assertEqual(result.balanced, expected)
                self.assertTrue(any("oxidation states" in n for n in result.notes), result.notes)

    def test_inconsistent_annotation_is_rejected(self) -> None:
        for text in ("Fe(III)Cl2 -> FeCl2", "Cu(I)O -> CuO", "Fe(II)^3+ -> Fe^3+"):
            with self.subTest(text=text):
                with self.assertRaises(ParseError) as cm:
                    balance_equation(text)
                self.assertIn("does not match", str(cm.exception))

    def test_iodine_readings_that_balance_are_unchanged(self) -> None:
        cases = [
            ("Pb(I)2 -> Pb + I2", [1, 1, 1]),
            ("Hg(I)2 -> Hg + I2", [1, 1, 1]),
            ("Fe(I) -> Fe + I", [1, 1, 1]),
            ("Fe(I) + I -> FeI2", [1, 1, 1]),
            ("V(V) -> V", [1, 2]),
        ]
        for text, coeffs in cases:
            with self.subTest(text=text):
                result = balance_equation(text)
                self.assertEqual(result.coefficients, coeffs)
                self.assertFalse(any("oxidation states" in n for n in result.notes))

    def test_uncharged_half_reaction_still_fails(self) -> None:
        # Charges are not inferred from the numerals.
        with self.assertRaises(ChemBalanceError):
            balance_equation("Fe(III) + e- -> Fe(II)")

    def test_unknown_roman_like_group_unchanged(self) -> None:
        with self.assertRaises(ChemBalanceError):
            balance_equation("Fe(XI) -> Fe")


if __name__ == "__main__":
    unittest.main()
