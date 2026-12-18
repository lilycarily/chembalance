"""Regression tests added after mutation spot checks.

Two deliberate code changes survived the earlier suite:

* ignoring charge when deciding whether two species on the same side are the
  same (``Fe2+`` and ``Fe3+`` would be merged);
* skipping the division by the greatest common divisor when reducing the
  solution to smallest integers.
"""

import unittest
from fractions import Fraction

from chembalance.balancer import balance_equation
from chembalance.errors import AmbiguousError
from chembalance.linalg import primitive_integer_vector
from helpers import coefficients


class ChargeInSpeciesIdentityTests(unittest.TestCase):
    def test_same_atoms_different_charge_are_distinct_species(self) -> None:
        # Fe2+ and Fe3+ have the same atoms but different charges, so they are
        # not duplicates; the equation admits two independent reactions
        # (Fe2+ -> Fe2+ and Fe3+ -> Fe3+) and must be reported as ambiguous.
        with self.assertRaises(AmbiguousError):
            balance_equation("Fe2+ + Fe3+ -> Fe2+ + Fe3+")

    def test_identical_ions_on_same_side_are_merged(self) -> None:
        result = balance_equation("Fe2+ + Fe2+ -> Fe2+ + Fe2+")
        self.assertEqual(result.duplicates_merged, ["Fe2+", "Fe2+"])

    def test_redox_between_ions(self) -> None:
        self.assertEqual(
            balance_equation("Sn2+ + Fe3+ -> Sn4+ + Fe2+").balanced,
            "Sn2+ + 2Fe3+ -> Sn4+ + 2Fe2+",
        )


class SmallestCoefficientsTests(unittest.TestCase):
    def test_primitive_vector_divides_common_factor(self) -> None:
        vec = [Fraction(1, 2), Fraction(1), Fraction(3, 2)]
        self.assertEqual(primitive_integer_vector(vec), [1, 2, 3])
        vec = [Fraction(2, 3), Fraction(4, 3), Fraction(2)]
        self.assertEqual(primitive_integer_vector(vec), [1, 2, 3])
        vec = [Fraction(-2), Fraction(-4), Fraction(-6)]
        self.assertEqual(primitive_integer_vector(vec), [1, 2, 3])

    def test_balanced_output_is_reduced(self) -> None:
        from math import gcd

        for text in ("N2O5 -> N2O4 + O2", "H2O2 -> H2O + O2", "C2H6 + O2 -> CO2 + H2O"):
            with self.subTest(text=text):
                coeffs = coefficients(balance_equation(text).balanced)
                g = 0
                for c in coeffs:
                    g = gcd(g, c)
                self.assertEqual(g, 1)


if __name__ == "__main__":
    unittest.main()
