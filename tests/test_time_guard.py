"""The cooperative deadline works even where SIGALRM does not exist (Windows)."""

import time
import unittest
from unittest import mock

from chembalance import budget
from chembalance.balancer import balance_equation
from chembalance.budget import TimeLimitError, time_limit
from chembalance.stoich import compute


class CooperativeDeadlineTests(unittest.TestCase):
    def no_alarm(self):
        return mock.patch.object(budget, "_supported", return_value=False)

    def test_expired_deadline_stops_balancing_without_sigalrm(self) -> None:
        with self.no_alarm(), self.assertRaises(TimeLimitError) as cm:
            with mock.patch.object(budget, "DEFAULT_TIME_LIMIT", 1e-9):
                balance_equation("C3H8 + O2 -> CO2 + H2O")
        self.assertEqual(cm.exception.code, "timeout")

    def test_expired_deadline_stops_stoich_without_sigalrm(self) -> None:
        with self.no_alarm(), self.assertRaises(TimeLimitError):
            with mock.patch.object(budget, "DEFAULT_TIME_LIMIT", 1e-9):
                compute("N2 + H2 -> NH3", {"N2": "28g"})

    def test_expired_deadline_in_ambiguity_search(self) -> None:
        with self.no_alarm(), self.assertRaises(TimeLimitError):
            with mock.patch.object(budget, "DEFAULT_TIME_LIMIT", 1e-9):
                balance_equation("I3- + H+ -> HN3")

    def test_normal_deadline_does_not_interfere(self) -> None:
        with self.no_alarm():
            with time_limit(10):
                self.assertEqual(balance_equation("H2 + O2 -> H2O").balanced, "2H2 + O2 -> 2H2O")
        self.assertIsNone(budget._deadline)

    def test_no_deadline_outside_time_limit(self) -> None:
        budget.check_deadline()
        self.assertEqual(balance_equation("H2 + O2 -> H2O").balanced, "2H2 + O2 -> 2H2O")


class CoarseMonotonicClockTests(unittest.TestCase):
    """Windows time.monotonic() ticks only every 15.6 ms; the deadline must not depend on it."""

    def test_expired_deadline_with_coarse_monotonic_clock(self) -> None:
        real = time.monotonic
        coarse = lambda: int(real() / 0.0156) * 0.0156  # noqa: E731
        with (
            mock.patch.object(budget, "_supported", return_value=False),
            mock.patch.object(time, "monotonic", coarse),
            mock.patch.object(budget, "DEFAULT_TIME_LIMIT", 1e-9),
        ):
            with self.assertRaises(TimeLimitError):
                balance_equation("C3H8 + O2 -> CO2 + H2O")
            with self.assertRaises(TimeLimitError):
                compute("N2 + H2 -> NH3", {"N2": "28g"})
            with self.assertRaises(TimeLimitError):
                balance_equation("I3- + H+ -> HN3")


if __name__ == "__main__":
    unittest.main()
