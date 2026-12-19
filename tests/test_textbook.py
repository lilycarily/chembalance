"""Textbook example table: hand-checked balanced equations, including redox and ionic.

Each row is ``(input, expected balanced equation)``.  The expected strings were
written by hand from standard textbook answers, independently of the program.
"""

import unittest

from chembalance.balancer import balance_equation
from helpers import coefficients, is_conserved

TEXTBOOK: list[tuple[str, str]] = [
    # combustion and synthesis
    ("H2 + O2 -> H2O", "2H2 + O2 -> 2H2O"),
    ("CH4 + O2 -> CO2 + H2O", "CH4 + 2O2 -> CO2 + 2H2O"),
    ("C3H8 + O2 -> CO2 + H2O", "C3H8 + 5O2 -> 3CO2 + 4H2O"),
    ("C2H5OH + O2 -> CO2 + H2O", "C2H5OH + 3O2 -> 2CO2 + 3H2O"),
    ("C6H12O6 + O2 -> CO2 + H2O", "C6H12O6 + 6O2 -> 6CO2 + 6H2O"),
    ("N2 + H2 -> NH3", "N2 + 3H2 -> 2NH3"),
    ("P4 + O2 -> P4O10", "P4 + 5O2 -> P4O10"),
    ("Fe + O2 -> Fe2O3", "4Fe + 3O2 -> 2Fe2O3"),
    ("Al + O2 -> Al2O3", "4Al + 3O2 -> 2Al2O3"),
    # decomposition and single replacement
    ("KClO3 -> KCl + O2", "2KClO3 -> 2KCl + 3O2"),
    ("H2O2 -> H2O + O2", "2H2O2 -> 2H2O + O2"),
    ("CaCO3 -> CaO + CO2", "CaCO3 -> CaO + CO2"),
    ("Na + H2O -> NaOH + H2", "2Na + 2H2O -> 2NaOH + H2"),
    ("Al + HCl -> AlCl3 + H2", "2Al + 6HCl -> 2AlCl3 + 3H2"),
    ("Zn + HCl -> ZnCl2 + H2", "Zn + 2HCl -> ZnCl2 + H2"),
    ("Fe2O3 + CO -> Fe + CO2", "Fe2O3 + 3CO -> 2Fe + 3CO2"),
    ("NH3 + O2 -> NO + H2O", "4NH3 + 5O2 -> 4NO + 6H2O"),
    # double replacement and acid-base
    ("Pb(NO3)2 + KI -> PbI2 + KNO3", "Pb(NO3)2 + 2KI -> PbI2 + 2KNO3"),
    ("Al2(SO4)3 + Ca(OH)2 -> Al(OH)3 + CaSO4", "Al2(SO4)3 + 3Ca(OH)2 -> 2Al(OH)3 + 3CaSO4"),
    ("H3PO4 + Ca(OH)2 -> Ca3(PO4)2 + H2O", "2H3PO4 + 3Ca(OH)2 -> Ca3(PO4)2 + 6H2O"),
    ("NaOH + H2SO4 -> Na2SO4 + H2O", "2NaOH + H2SO4 -> Na2SO4 + 2H2O"),
    ("Fe(OH)3 + H2SO4 -> Fe2(SO4)3 + H2O", "2Fe(OH)3 + 3H2SO4 -> Fe2(SO4)3 + 6H2O"),
    # classic harder redox
    ("KMnO4 + HCl -> KCl + MnCl2 + H2O + Cl2", "2KMnO4 + 16HCl -> 2KCl + 2MnCl2 + 8H2O + 5Cl2"),
    ("KNO3 + C + S -> K2S + N2 + CO2", "2KNO3 + 3C + S -> K2S + N2 + 3CO2"),
    (
        "K4[Fe(CN)6] + H2SO4 + H2O -> K2SO4 + FeSO4 + (NH4)2SO4 + CO",
        "K4[Fe(CN)6] + 6H2SO4 + 6H2O -> 2K2SO4 + FeSO4 + 3(NH4)2SO4 + 6CO",
    ),
    ("Cu + HNO3 -> Cu(NO3)2 + NO + H2O", "3Cu + 8HNO3 -> 3Cu(NO3)2 + 2NO + 4H2O"),
    ("Cu + HNO3 -> Cu(NO3)2 + NO2 + H2O", "Cu + 4HNO3 -> Cu(NO3)2 + 2NO2 + 2H2O"),
    # ionic and redox with charge
    ("MnO4- + H+ + Fe2+ -> Mn2+ + Fe3+ + H2O", "MnO4- + 8H+ + 5Fe2+ -> Mn2+ + 5Fe3+ + 4H2O"),
    (
        "Cr2O7^2- + H+ + Fe^2+ -> Cr^3+ + Fe^3+ + H2O",
        "Cr2O7^2- + 14H+ + 6Fe^2+ -> 2Cr^3+ + 6Fe^3+ + 7H2O",
    ),
    ("Fe+3 + e- -> Fe+2", "Fe+3 + e- -> Fe+2"),
    ("Zn -> Zn2+ + e-", "Zn -> Zn2+ + 2e-"),
    ("Ag+ + Cu -> Ag + Cu2+", "2Ag+ + Cu -> 2Ag + Cu2+"),
    ("Ag+ + Cl- -> AgCl", "Ag+ + Cl- -> AgCl"),
    ("MnO4- + H+ + e- -> Mn2+ + H2O", "MnO4- + 8H+ + 5e- -> Mn2+ + 4H2O"),
    ("NH4+ + OH- -> NH3 + H2O", "NH4+ + OH- -> NH3 + H2O"),
    ("SO4^2- + Ba^2+ -> BaSO4", "SO4^2- + Ba^2+ -> BaSO4"),
    # hydrates
    ("CuSO4·5H2O -> CuSO4 + H2O", "CuSO4·5H2O -> CuSO4 + 5H2O"),
    ("CuSO4*5H2O -> CuSO4 + H2O", "CuSO4*5H2O -> CuSO4 + 5H2O"),
]


class TextbookTableTests(unittest.TestCase):
    def test_table_has_at_least_20_reactions(self) -> None:
        self.assertGreaterEqual(len(TEXTBOOK), 20)

    def test_textbook_reactions(self) -> None:
        for source, expected in TEXTBOOK:
            with self.subTest(equation=source):
                result = balance_equation(source)
                self.assertEqual(result.balanced, expected)

    def test_textbook_results_conserve_atoms_and_charge(self) -> None:
        for source, _ in TEXTBOOK:
            with self.subTest(equation=source):
                self.assertTrue(is_conserved(balance_equation(source).balanced))

    def test_coefficients_are_smallest(self) -> None:
        from math import gcd

        for source, _ in TEXTBOOK:
            with self.subTest(equation=source):
                coeffs = coefficients(balance_equation(source).balanced)
                g = 0
                for c in coeffs:
                    g = gcd(g, c)
                self.assertEqual(g, 1)
                self.assertTrue(all(c > 0 for c in coeffs))

    def test_arrow_style_is_preserved(self) -> None:
        self.assertEqual(balance_equation("H2 + O2 = H2O").balanced, "2H2 + O2 = 2H2O")
        self.assertEqual(balance_equation("H2 + O2 → H2O").balanced, "2H2 + O2 → 2H2O")

    def test_given_coefficients_are_recomputed(self) -> None:
        self.assertEqual(balance_equation("5H2 + 9O2 -> 7H2O").balanced, "2H2 + O2 -> 2H2O")


if __name__ == "__main__":
    unittest.main()


class DotHydrateEquationTests(unittest.TestCase):
    def test_dot_hydrate_equation(self) -> None:
        self.assertEqual(
            balance_equation("CuSO4.5H2O -> CuSO4 + H2O").balanced, "CuSO4.5H2O -> CuSO4 + 5H2O"
        )
