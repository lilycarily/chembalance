"""A misprint in a textbook answer key, caught by ChemBalance."""

import unittest

from chembalance.balancer import balance_equation


class AnswerKeyMisprintTests(unittest.TestCase):
    def test_textbook_answer_key_misprint(self) -> None:
        # Chang & Overby, Chemistry 15e, answer to 18.2(a) is printed as
        # Mn^2+ + H2O2 + 2OH^- -> MnO2 + H2O, which does not conserve O or H.
        result = balance_equation("Mn^2+ + H2O2 + OH^- -> MnO2 + H2O")
        self.assertEqual(result.coefficients, [1, 1, 2, 1, 2])
        self.assertEqual(result.balanced, "Mn^2+ + H2O2 + 2OH^- -> MnO2 + 2H2O")



if __name__ == "__main__":
    unittest.main()
