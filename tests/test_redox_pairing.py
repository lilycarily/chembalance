"""Ambiguous redox equations resolved by oxidation-state pairing."""

import unittest

from chembalance.balancer import balance_equation
from chembalance.errors import AmbiguousError
from chembalance.steps import explain

TEXTBOOK = [
    ("MnO4^- + H2O2 + H^+ -> Mn^2+ + H2O + O2", "2MnO4^- + 5H2O2 + 6H^+ -> 2Mn^2+ + 8H2O + 5O2"),
    ("Cr2O7^2- + H2O2 + H^+ -> Cr^3+ + O2 + H2O", "Cr2O7^2- + 3H2O2 + 8H^+ -> 2Cr^3+ + 3O2 + 7H2O"),
    ("H2O2 + MnO4^- + H^+ -> O2 + Mn^2+ + H2O", "5H2O2 + 2MnO4^- + 6H^+ -> 5O2 + 2Mn^2+ + 8H2O"),
    ("H^+ + Cr2O7^2- + H2O2 -> Cr^3+ + O2 + H2O", "8H^+ + Cr2O7^2- + 3H2O2 -> 2Cr^3+ + 3O2 + 7H2O"),
    ("Cl^- + ClO3^- + H^+ -> Cl2 + ClO2 + H2O", "2Cl^- + 2ClO3^- + 4H^+ -> Cl2 + 2ClO2 + 2H2O"),
]

STILL_AMBIGUOUS = [
    "C + O2 -> CO2 + CO",
    "C + O2 -> CO + CO2",
    "CH4 + O2 -> CO + CO2 + H2O",
    "Fe + O2 -> FeO + Fe2O3",
    "S + O2 -> SO2 + SO3",
    "NH3 + O2 -> NO + NO2 + H2O",
    "H2S + O2 -> SO2 + S + H2O",
    "Fe2+ + Fe3+ -> Fe2+ + Fe3+",
    "H2O -> H2 + O2 + H2O2",
]


class RedoxPairingTests(unittest.TestCase):
    def test_textbook_redox_equations(self) -> None:
        for text, expected in TEXTBOOK:
            with self.subTest(text=text):
                result = balance_equation(text)
                self.assertEqual(result.balanced, expected)
                self.assertIsNotNone(result.redox_pairs)
                self.assertTrue(
                    any("oxidation-state pairing" in n for n in result.notes), result.notes
                )

    def test_steps_are_truthful(self) -> None:
        text = explain(balance_equation("Cl^- + ClO3^- + H^+ -> Cl2 + ClO2 + H2O"))
        self.assertIn("free variables: x5, x6", text)
        self.assertIn("The system has 2 free variables (x5, x6)", text)
        self.assertNotIn("There is exactly one free variable, so", text)
        self.assertIn("Cl in Cl^- (-1) -> Cl2 (0): x1 = 2x4", text)
        self.assertIn("With these conditions there is exactly one free variable (x6)", text)

    def test_other_ambiguous_equations_stay_ambiguous(self) -> None:
        for text in STILL_AMBIGUOUS:
            with self.subTest(text=text):
                with self.assertRaises(AmbiguousError) as cm:
                    balance_equation(text)
                self.assertIn("independent balanced reactions", str(cm.exception))

    def test_unique_equations_have_no_pairing_note(self) -> None:
        for text in ("H2 + O2 -> H2O", "H2O2 + MnO2 -> H2O + O2 + MnO2", "KMnO4 + HCl -> KCl + MnCl2 + Cl2 + H2O"):
            with self.subTest(text=text):
                result = balance_equation(text)
                self.assertIsNone(result.redox_pairs)
                self.assertFalse(any("oxidation-state pairing" in n for n in result.notes))

if __name__ == "__main__":
    unittest.main()
