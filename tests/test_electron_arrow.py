"""'e-->' is read as the electron 'e-' followed by the arrow '-->'."""

import unittest

from chembalance.balancer import balance_equation
from chembalance.equation import parse_equation
from chembalance.errors import ChemBalanceError


class ElectronArrowTests(unittest.TestCase):
    def test_electron_before_long_arrow(self) -> None:
        for text in ("Cu2+ + 2e-->Cu", "Cu2+ + e--> Cu+", "e-->e-", "e−-->e-"):
            with self.subTest(text=text):
                eq = parse_equation(text)
                self.assertEqual(eq.arrow, "-->")
                self.assertTrue(eq.reactants[-1].formula.is_electron)

    def test_balanced_half_reaction(self) -> None:
        self.assertEqual(balance_equation("Cu2+ + 2e-->Cu").balanced, "Cu2+ + 2e- --> Cu")

    def test_element_ending_in_e_unchanged(self) -> None:
        for text in ("Xe-->Xe", "Be-->Be", "Ne-->Ne"):
            with self.subTest(text=text):
                eq = parse_equation(text)
                self.assertFalse(eq.reactants[0].formula.is_electron)
                self.assertEqual(balance_equation(text).coefficients, [1, 1])

    def test_spaced_and_other_arrows_unchanged(self) -> None:
        self.assertEqual(parse_equation("e- --> e-").arrow, "-->")
        self.assertEqual(parse_equation("e--->e-").arrow, "-->")
        self.assertEqual(balance_equation("e-=>e-").equation.arrow, "=>")
        for text in ("e->e-", "OH^--->H2O", "Cl^-->Cl", "Na+-->Na"):
            with self.subTest(text=text):
                with self.assertRaises(ChemBalanceError):
                    balance_equation(text)

    def test_positions_after_shared_dash_unchanged(self) -> None:
        with self.assertRaises(ChemBalanceError) as cm:
            balance_equation("e--> e- -> H")
        self.assertEqual(cm.exception.position, 8)


if __name__ == "__main__":
    unittest.main()
