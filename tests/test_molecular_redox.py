"""Molecular-formula redox equations resolved by treating oxyanion groups as units."""

import unittest

from chembalance.balancer import balance_equation
from chembalance.errors import AmbiguousError
from chembalance.steps import explain

TARGETS = [
    (
        "KMnO4 + H2O2 + H2SO4 -> K2SO4 + MnSO4 + O2 + H2O",
        "2KMnO4 + 5H2O2 + 3H2SO4 -> K2SO4 + 2MnSO4 + 5O2 + 8H2O",
    ),
    (
        "K2Cr2O7 + H2O2 + H2SO4 -> K2SO4 + Cr2(SO4)3 + O2 + H2O",
        "K2Cr2O7 + 3H2O2 + 4H2SO4 -> K2SO4 + Cr2(SO4)3 + 3O2 + 7H2O",
    ),
]

NON_UNIQUE = [
    "Cu + HNO3 -> Cu(NO3)2 + NO + NO2 + H2O",
    "Cl2 + NaOH -> NaCl + NaClO + NaClO3 + H2O",
    "C + O2 -> CO2 + CO",
    "Fe + HNO3 -> Fe(NO3)3 + NO + NH4NO3 + H2O",
]

UNCHANGED = [
    ("MnO4^- + H2O2 + H^+ -> Mn^2+ + H2O + O2", "2MnO4^- + 5H2O2 + 6H^+ -> 2Mn^2+ + 8H2O + 5O2"),
    ("Cl^- + ClO3^- + H^+ -> Cl2 + ClO2 + H2O", "2Cl^- + 2ClO3^- + 4H^+ -> Cl2 + 2ClO2 + 2H2O"),
    ("Mn^2+ + H2O2 + OH^- -> MnO2 + H2O", "Mn^2+ + H2O2 + 2OH^- -> MnO2 + 2H2O"),
    ("Cu + HNO3 -> Cu(NO3)2 + NO2 + H2O", "Cu + 4HNO3 -> Cu(NO3)2 + 2NO2 + 2H2O"),
    ("FeSO4 + KMnO4 + H2SO4 -> Fe2(SO4)3 + MnSO4 + K2SO4 + H2O",
     "10FeSO4 + 2KMnO4 + 8H2SO4 -> 5Fe2(SO4)3 + 2MnSO4 + K2SO4 + 8H2O"),
    ("H2O2 + MnO2 -> H2O + O2 + MnO2", "2H2O2 + MnO2 -> 2H2O + O2 + MnO2"),
    ("Sn2+ + Fe3+ -> Sn4+ + Fe2+", "Sn2+ + 2Fe3+ -> Sn4+ + 2Fe2+"),
]


class MolecularRedoxTests(unittest.TestCase):
    def test_targets(self) -> None:
        for text, expected in TARGETS:
            with self.subTest(text=text):
                result = balance_equation(text)
                self.assertEqual(result.balanced, expected)
                self.assertIsNotNone(result.redox_pairs)

    def test_target_steps(self) -> None:
        text = explain(balance_equation(TARGETS[0][0]))
        self.assertIn("Oxidation-state pairing adds one condition per pair", text)
        self.assertNotIn("There is exactly one free variable, so", text)

    def test_non_unique_reactions_stay_ambiguous(self) -> None:
        for text in NON_UNIQUE:
            with self.subTest(text=text):
                with self.assertRaises(AmbiguousError) as cm:
                    balance_equation(text)
                self.assertIn("independent balanced reactions", str(cm.exception))

    def test_existing_cases_unchanged(self) -> None:
        for text, expected in UNCHANGED:
            with self.subTest(text=text):
                self.assertEqual(balance_equation(text).balanced, expected)

    def test_oxyanion_oxidation_states(self) -> None:
        from fractions import Fraction

        from chembalance.equation import parse_equation
        from chembalance.redox import oxidation_states

        def states(species: str):
            return oxidation_states(parse_equation(species + " -> " + species).species[0].formula)

        self.assertEqual(states("MnSO4")["Mn"], Fraction(2))
        self.assertEqual(states("Cr2(SO4)3")["Cr"], Fraction(3))
        self.assertEqual(states("Fe(NO3)3")["N"], Fraction(5))
        self.assertEqual(states("FePO4")["Fe"], Fraction(3))
        # Already assigned before (average of the two N atoms) and left as is.
        self.assertEqual(states("NH4NO3")["N"], Fraction(1))
        # Not clear-cut: still give up.
        for species in ("(NH4)2SO4", "CuSO4·5H2O", "MnS"):
            with self.subTest(species=species):
                self.assertIsNone(states(species))


if __name__ == "__main__":
    unittest.main()
