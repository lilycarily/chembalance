"""Seeded property tests.

Random balanced reactions are generated from random non-negative integer
"molecule" compositions, with the coefficients chosen first.  The generator
builds reactions whose balance is known, then hands the *unbalanced* species
to ChemBalance.  The output is checked for conservation with a checker that
only uses the parser, not the solver.
"""

import random
import unittest
from math import gcd

from chembalance.balancer import balance_equation
from chembalance.errors import AmbiguousError, ChemBalanceError, UnbalanceableError
from helpers import coefficients, is_conserved

SEED = 20261219
ELEMENTS = ["H", "C", "O", "N", "S", "Na", "Cl", "Fe", "Ca"]


def formula_from_counts(counts: dict[str, int]) -> str:
    return "".join(f"{el}{n if n != 1 else ''}" for el, n in counts.items() if n > 0)


def random_molecule(rng: random.Random, elements: list[str]) -> dict[str, int]:
    chosen = rng.sample(elements, rng.randint(1, min(3, len(elements))))
    return {el: rng.randint(1, 4) for el in chosen}


def add(target: dict[str, int], counts: dict[str, int], factor: int) -> None:
    for el, n in counts.items():
        target[el] = target.get(el, 0) + n * factor


def make_reaction(rng: random.Random) -> tuple[str, list[int]] | None:
    """Build a random reaction that is balanced by construction.

    Returns ``(equation_text, generating_coefficients)`` or ``None`` if the
    random draw produced duplicate or empty species.
    """
    n_react = rng.randint(1, 3)
    n_prod = rng.randint(1, 3)
    if n_react + n_prod < 3:
        n_prod = 2
    reactants = [random_molecule(rng, ELEMENTS) for _ in range(n_react)]
    products = [random_molecule(rng, ELEMENTS) for _ in range(n_prod - 1)]
    coeffs = [rng.randint(1, 4) for _ in range(n_react + n_prod)]
    total: dict[str, int] = {}
    for mol, c in zip(reactants, coeffs):
        add(total, mol, c)
    for mol, c in zip(products, coeffs[n_react:]):
        add(total, mol, -c)
    last_coeff = coeffs[-1]
    if any(v < 0 or v % last_coeff for v in total.values()):
        return None
    last = {el: v // last_coeff for el, v in total.items() if v}
    if not last:
        return None
    products.append(last)
    species = reactants + products
    keys = [tuple(sorted(m.items())) for m in species]
    if len(set(keys)) != len(keys):
        return None
    text = (
        " + ".join(formula_from_counts(m) for m in reactants)
        + " -> "
        + " + ".join(formula_from_counts(m) for m in products)
    )
    return text, coeffs


class PropertyTests(unittest.TestCase):
    def test_random_generated_reactions_are_conserved(self) -> None:
        rng = random.Random(SEED)
        checked = 0
        ambiguous = 0
        attempts = 0
        while checked < 300 and attempts < 20000:
            attempts += 1
            made = make_reaction(rng)
            if made is None:
                continue
            text, _ = made
            try:
                result = balance_equation(text)
            except AmbiguousError:
                ambiguous += 1
                continue
            except UnbalanceableError:
                self.fail(f"generated balanced reaction reported unbalanceable: {text}")
            with self.subTest(equation=text):
                self.assertTrue(is_conserved(result.balanced), result.balanced)
                coeffs = coefficients(result.balanced)
                g = 0
                for c in coeffs:
                    g = gcd(g, c)
                self.assertEqual(g, 1)
                self.assertTrue(all(c > 0 for c in coeffs))
            checked += 1
        self.assertEqual(checked, 300)
        # Ambiguous generated reactions are allowed but should be a minority.
        self.assertLess(ambiguous, 150)

    def test_scaling_and_shuffling_input_does_not_change_result(self) -> None:
        rng = random.Random(SEED + 1)
        base = [
            "H2 + O2 -> H2O",
            "C3H8 + O2 -> CO2 + H2O",
            "Fe + O2 -> Fe2O3",
            "KMnO4 + HCl -> KCl + MnCl2 + H2O + Cl2",
            "MnO4- + H+ + Fe2+ -> Mn2+ + Fe3+ + H2O",
        ]
        for text in base:
            expected = balance_equation(text).balanced
            for _ in range(10):
                left, right = text.split(" -> ")
                ls = left.split(" + ")
                rs = right.split(" + ")
                rng.shuffle(ls)
                rng.shuffle(rs)
                k = rng.randint(1, 9)
                ls = [f"{k * rng.randint(1, 3)}{s}" for s in ls]
                variant = " + ".join(ls) + " -> " + " + ".join(rs)
                got = balance_equation(variant).balanced
                with self.subTest(variant=variant):
                    self.assertTrue(is_conserved(got))
                    self.assertEqual(
                        sorted(coefficients(got)), sorted(coefficients(expected))
                    )

    def test_reversing_sides_gives_reversed_coefficients(self) -> None:
        for text in ("H2 + O2 -> H2O", "C3H8 + O2 -> CO2 + H2O", "Fe + O2 -> Fe2O3"):
            fwd = coefficients(balance_equation(text).balanced)
            left, right = text.split(" -> ")
            rev = coefficients(balance_equation(f"{right} -> {left}").balanced)
            n_right = len(right.split(" + "))
            with self.subTest(text=text):
                self.assertEqual(sorted(fwd), sorted(rev))
                self.assertEqual(rev[: len(rev) - (len(fwd) - n_right)], fwd[-n_right:])

    def test_random_garbage_never_crashes_or_hangs(self) -> None:
        rng = random.Random(SEED + 2)
        alphabet = "HCONaCl2()[]+->=·*^ e0123456789-→xyz[]{}.,;'²⁻"
        for _ in range(2000):
            text = "".join(rng.choice(alphabet) for _ in range(rng.randint(0, 40)))
            try:
                result = balance_equation(text)
            except ChemBalanceError:
                continue
            except Exception as exc:  # noqa: BLE001 - any other exception is a bug
                self.fail(f"unexpected {type(exc).__name__} for {text!r}: {exc}")
            self.assertTrue(is_conserved(result.balanced), (text, result.balanced))


if __name__ == "__main__":
    unittest.main()
