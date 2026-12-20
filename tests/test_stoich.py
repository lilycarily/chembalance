"""Stoichiometry tests with hand-computed expected values."""

import unittest
from decimal import Decimal

from chembalance.errors import ParseError
from chembalance.stoich import compute, molar_mass
from chembalance.formula import parse_formula


def mm(formula: str) -> Decimal:
    return molar_mass(parse_formula(formula).counts)


class MolarMassTests(unittest.TestCase):
    def test_water(self) -> None:
        self.assertEqual(mm("H2O"), Decimal("18.0150"))

    def test_hydrate_mass_includes_water(self) -> None:
        self.assertEqual(mm("CuSO4*5H2O"), mm("CuSO4") + 5 * mm("H2O"))


class LimitingReagentTests(unittest.TestCase):
    def test_hydrogen_is_limiting_in_grams(self) -> None:
        # N2 + 3H2 -> 2NH3; 28 g N2 ~ 0.9995 mol; 6 g H2 ~ 2.976 mol -> /3 ~ 0.992 mol
        r = compute("N2 + H2 -> NH3", {"N2": "28g", "H2": "6g"})
        self.assertEqual(r.limiting, ["H2"])
        self.assertEqual(r.balance.balanced, "N2 + 3H2 -> 2NH3")

    def test_theoretical_yield_in_moles_and_grams(self) -> None:
        r = compute("N2 + H2 -> NH3", {"N2": "1mol", "H2": "3mol"}, target="NH3")
        nh3 = [p for p in r.products if p.formula == "NH3"][0]
        self.assertEqual(nh3.moles, Decimal(2))
        self.assertAlmostEqual(float(nh3.grams), 2 * float(mm("NH3")), places=9)
        self.assertEqual(sorted(r.limiting), ["H2", "N2"])

    def test_percent_yield(self) -> None:
        r = compute("N2 + H2 -> NH3", {"N2": "1mol", "H2": "3mol"}, "NH3", "1.5mol")
        self.assertEqual(r.percent_yield, Decimal(75))

    def test_percent_yield_with_mass_units(self) -> None:
        theoretical = 2 * mm("NH3")
        r = compute("N2 + H2 -> NH3", {"N2": "1mol", "H2": "3mol"}, "NH3", f"{theoretical / 2}g")
        self.assertAlmostEqual(float(r.percent_yield), 50.0, places=9)

    def test_leftover_excess(self) -> None:
        # 2 mol N2 and 3 mol H2: H2 limiting, extent 1, leftover N2 = 1 mol
        r = compute("N2 + H2 -> NH3", {"N2": "2mol", "H2": "3mol"})
        self.assertEqual(r.limiting, ["H2"])
        n2 = [x for x in r.reactants if x.formula == "N2"][0]
        self.assertEqual(n2.leftover_moles, Decimal(1))

    def test_missing_amount_means_excess(self) -> None:
        r = compute("N2 + H2 -> NH3", {"H2": "3mol"})
        self.assertEqual(r.limiting, ["H2"])
        self.assertTrue(any("excess" in n for n in r.notes))

    def test_unbalanced_input_is_balanced_first(self) -> None:
        r = compute("H2 + O2 -> H2O", {"H2": "4mol", "O2": "1mol"})
        self.assertEqual(r.limiting, ["O2"])
        water = r.products[0]
        self.assertEqual(water.moles, Decimal(2))

    def test_millimoles_and_kilograms(self) -> None:
        r = compute("H2 + O2 -> H2O", {"H2": "4000mmol", "O2": "0.032kg"})
        o2 = [x for x in r.reactants if x.formula == "O2"][0]
        self.assertAlmostEqual(float(o2.moles_available), 32 / float(mm("O2")), places=9)

    def test_species_matched_by_composition(self) -> None:
        r = compute("Fe3+ + e- -> Fe2+", {"Fe^3+": "1mol", "e-": "1mol"})
        self.assertEqual(sorted(r.limiting), ["Fe3+", "e-"])


class StoichErrorTests(unittest.TestCase):
    def test_no_amounts(self) -> None:
        with self.assertRaises(ParseError):
            compute("H2 + O2 -> H2O", {})

    def test_negative_amount(self) -> None:
        with self.assertRaises(ParseError):
            compute("H2 + O2 -> H2O", {"H2": "-2g"})

    def test_zero_amount(self) -> None:
        with self.assertRaises(ParseError):
            compute("H2 + O2 -> H2O", {"H2": "0mol"})

    def test_unknown_unit(self) -> None:
        with self.assertRaises(ParseError):
            compute("H2 + O2 -> H2O", {"H2": "2lb"})

    def test_garbage_amount(self) -> None:
        for bad in ("abc", "", "1.2.3g", "NaN mol", "inf g"):
            with self.subTest(bad=bad), self.assertRaises(ParseError):
                compute("H2 + O2 -> H2O", {"H2": bad})

    def test_huge_amount(self) -> None:
        with self.assertRaises(ParseError):
            compute("H2 + O2 -> H2O", {"H2": "1e20mol"})

    def test_product_given_as_reactant_amount(self) -> None:
        with self.assertRaises(ParseError):
            compute("H2 + O2 -> H2O", {"H2O": "2g"})

    def test_unknown_species(self) -> None:
        with self.assertRaises(ParseError):
            compute("H2 + O2 -> H2O", {"CH4": "2g"})

    def test_volume_only_for_water(self) -> None:
        with self.assertRaises(ParseError):
            compute("H2 + O2 -> H2O", {"H2": "10mL"})
        r = compute("H2 + O2 -> H2O", {"H2": "1mol", "O2": "1mol"}, "H2O", "10mL")
        self.assertIsNotNone(r.percent_yield)

    def test_actual_without_target_and_multiple_products(self) -> None:
        with self.assertRaises(ParseError):
            compute("C3H8 + O2 -> CO2 + H2O", {"C3H8": "1mol"}, None, "1g")


class ZeroMassSpeciesTests(unittest.TestCase):
    def test_electron_in_grams_is_rejected(self) -> None:
        with self.assertRaises(ParseError) as cm:
            compute("Cu^2+ + e- -> Cu", {"e-": "1g"})
        self.assertIn("mol", str(cm.exception))

    def test_electron_in_other_mass_units_is_rejected(self) -> None:
        for amount in ("1kg", "1mg", "1mL"):
            with self.subTest(amount=amount), self.assertRaises(ParseError):
                compute("Cu^2+ + e- -> Cu", {"e-": amount})

    def test_electron_in_moles_is_accepted(self) -> None:
        r = compute("Cu^2+ + e- -> Cu", {"e-": "2mol", "Cu^2+": "1mol"})
        self.assertEqual(sorted(r.limiting), ["Cu^2+", "e-"])


if __name__ == "__main__":
    unittest.main()
