"""Alternative readings of 'single element + digits + sign' tokens (review item 3)."""

import unittest

from chembalance.balancer import balance_equation
from chembalance.errors import ChemBalanceError, UnbalanceableError
from chembalance.formula import parse_formula


class AlternativeChargeReadingTests(unittest.TestCase):
    def test_triiodide(self) -> None:
        r = balance_equation("I2 + I- -> I3-")
        self.assertEqual(r.balanced, "I2 + I- -> I3-")
        self.assertTrue(is_conserved_alt(r, {"I3-": ({"I": 3}, -1)}))
        self.assertTrue(any("I3-" in n for n in r.notes))

    def test_azide(self) -> None:
        r = balance_equation("N3- + H+ -> HN3")
        self.assertEqual(r.balanced, "N3- + H+ -> HN3")
        self.assertTrue(any("N3-" in n for n in r.notes))

    def test_mercurous_ion(self) -> None:
        r = balance_equation("Hg22+ + Cl- -> Hg2Cl2")
        self.assertEqual(r.balanced, "Hg22+ + 2Cl- -> Hg2Cl2")
        self.assertTrue(any("Hg2^2+" in n for n in r.notes))

    def test_default_reading_kept_when_it_balances(self) -> None:
        # Fe3+ is iron(III): the default reading balances, so nothing changes.
        r = balance_equation("Fe3+ + e- -> Fe2+")
        self.assertEqual(r.balanced, "Fe3+ + e- -> Fe2+")
        self.assertEqual(r.notes, [])
        self.assertEqual(parse_formula("Fe3+").charge, 3)

    def test_oxide_reading_kept_when_it_balances(self) -> None:
        r = balance_equation("O2- -> O + 2e-")
        self.assertEqual(r.notes, [])

    def test_explicit_caret_is_never_reinterpreted(self) -> None:
        self.assertEqual(parse_formula("O2^-").counts, {"O": 2})
        self.assertEqual(parse_formula("O2^-").charge, -1)
        self.assertEqual(balance_equation("O2^- + H+ -> HO2").balanced, "O2^- + H+ -> HO2")

    def test_hint_when_no_reading_balances(self) -> None:
        with self.assertRaises(UnbalanceableError) as cm:
            balance_equation("I3- -> He")
        self.assertIn("I3^-", str(cm.exception))


def is_conserved_alt(result, overrides) -> bool:
    """Check conservation using alternative counts for tokens in *overrides*."""
    eq = result.equation
    n_react = len(eq.reactants)
    totals = [{}, {}]
    charges = [0, 0]
    for i, (term, coeff) in enumerate(zip(eq.species, result.coefficients, strict=True)):
        side = 0 if i < n_react else 1
        counts, charge = overrides.get(term.formula.text, (term.formula.counts, term.formula.charge))
        for el, n in counts.items():
            totals[side][el] = totals[side].get(el, 0) + coeff * n
        charges[side] += coeff * charge
    return totals[0] == totals[1] and charges[0] == charges[1]


if __name__ == "__main__":
    unittest.main()
