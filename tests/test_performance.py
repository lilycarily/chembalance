"""Regression tests for the hang found by review, and the time guard."""

import signal
import time
import unittest
from fractions import Fraction

from chembalance.balancer import balance_equation
from chembalance.budget import TimeLimitError, time_limit
from chembalance.errors import AmbiguousError, ChemBalanceError
from chembalance.lp import maximize_margin

HANG_INPUT = (
    "C2N4 + C4 + N2C1 + N3H2C3 + H2 + N3 + C1H2N1 + C4H2 + C2H1N4 + C4N1H1 + N3 + C3N1"
    " -> H3C3 + N4H4C1 + H1N4C2 + H1N3C1 + C3N1 + C3N3H4 + N2C2 + N2C2 + H3N2C2"
    " + N1 + N1 + N1H3"
)


class NoHangTests(unittest.TestCase):
    def test_high_nullity_input_returns_quickly(self) -> None:
        start = time.monotonic()
        with self.assertRaises(ChemBalanceError) as cm:
            balance_equation(HANG_INPUT)
        elapsed = time.monotonic() - start
        self.assertLess(elapsed, 1.0)
        self.assertIsInstance(cm.exception, AmbiguousError)

    def test_other_large_high_nullity_inputs_are_fast(self) -> None:
        # Many species built from few elements give a high-dimensional null space.
        cases = [
            " + ".join(["C", "H", "O", "CH", "OH", "CO", "CH2", "CH3", "CH4", "H2O", "CO2"])
            + " -> "
            + " + ".join(["C2H6", "C2H4", "C2H2", "H2O2", "O2", "H2", "C2H5OH", "CH3OH"]),
            " + ".join(["N", "H", "NH", "NH2", "NH3", "N2", "H2", "N2H4", "N2H2"])
            + " -> "
            + " + ".join(["NH3", "N2H4", "H2", "N2", "NH2"]),
        ]
        for text in cases:
            with self.subTest(text=text):
                start = time.monotonic()
                try:
                    balance_equation(text)
                except ChemBalanceError:
                    pass
                self.assertLess(time.monotonic() - start, 1.0)


class SimplexTests(unittest.TestCase):
    def test_feasible_strictly_positive(self) -> None:
        self.assertGreater(maximize_margin([[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]), 0)

    def test_infeasible_strictly_positive(self) -> None:
        self.assertEqual(maximize_margin([[Fraction(1)], [Fraction(-1)]]), 0)
        self.assertEqual(
            maximize_margin([[Fraction(1), Fraction(-1)], [Fraction(-1), Fraction(1)]]), 0
        )

    def test_zero_row_blocks_strict_positivity(self) -> None:
        self.assertEqual(maximize_margin([[Fraction(0), Fraction(0)], [Fraction(1), Fraction(1)]]), 0)

    def test_no_rows(self) -> None:
        self.assertEqual(maximize_margin([]), 1)


class TimeGuardTests(unittest.TestCase):
    @unittest.skipUnless(hasattr(signal, "SIGALRM"), "SIGALRM not available")
    def test_time_limit_stops_long_work(self) -> None:
        start = time.monotonic()
        with self.assertRaises(TimeLimitError), time_limit(0.2):
            while True:
                pass
        self.assertLess(time.monotonic() - start, 2.0)

    def test_time_limit_does_not_disturb_normal_runs(self) -> None:
        with time_limit(5):
            self.assertEqual(balance_equation("H2 + O2 -> H2O").balanced, "2H2 + O2 -> 2H2O")
        # The alarm must be disarmed afterwards.
        if hasattr(signal, "getitimer"):
            self.assertEqual(signal.getitimer(signal.ITIMER_REAL)[0], 0.0)


if __name__ == "__main__":
    unittest.main()
