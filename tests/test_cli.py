"""CLI tests that run ``python -m chembalance`` in a subprocess."""

import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def run(*args: str, stdin: str | None = None) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-m", "chembalance", *args],
        cwd=ROOT,
        input=stdin,
        capture_output=True,
        text=True,
        timeout=20,
    )


class BalanceCliTests(unittest.TestCase):
    def test_balance_prints_balanced_equation(self) -> None:
        p = run("balance", "H2 + O2 -> H2O")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(p.stdout.strip(), "2H2 + O2 -> 2H2O")
        self.assertEqual(p.stderr, "")

    def test_steps_shows_derivation(self) -> None:
        p = run("balance", "--steps", "C3H8 + O2 -> CO2 + H2O")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn("C3H8 + 5O2 -> 3CO2 + 4H2O", p.stdout)
        for marker in ("Conservation equations", "Reduced row echelon form", "Null space", "Check"):
            self.assertIn(marker, p.stdout)

    def test_json_success(self) -> None:
        p = run("balance", "--json", "MnO4- + H+ + Fe2+ -> Mn2+ + Fe3+ + H2O")
        self.assertEqual(p.returncode, 0, p.stderr)
        data = json.loads(p.stdout)
        self.assertTrue(data["ok"])
        self.assertEqual(data["balanced"], "MnO4- + 8H+ + 5Fe2+ -> Mn2+ + 5Fe3+ + 4H2O")
        self.assertEqual([r["coefficient"] for r in data["reactants"]], [1, 8, 5])
        self.assertEqual(data["reactants"][0]["charge"], -1)

    def test_json_with_steps(self) -> None:
        p = run("balance", "--json", "--steps", "H2 + O2 -> H2O")
        data = json.loads(p.stdout)
        self.assertIn("steps", data)
        self.assertIn("Null space", data["steps"])

    def test_json_errors_have_codes(self) -> None:
        cases = {
            "": "empty",
            "H2 ->": "empty",
            "H2 + O2 H2O": "malformed",
            "Xx -> Xx": "malformed",
            "H" + "9" * 60 + " -> H2": "huge",
            "C + O2 -> CO2 + CO": "ambiguous",
            "H2 -> O2": "unbalanceable",
        }
        for text, code in cases.items():
            with self.subTest(text=text):
                p = run("balance", "--json", text)
                self.assertEqual(p.returncode, 1)
                data = json.loads(p.stdout)
                self.assertFalse(data["ok"])
                self.assertEqual(data["error"]["code"], code)

    def test_text_error_goes_to_stderr_with_caret(self) -> None:
        p = run("balance", "H2O) + O2 -> H2O")
        self.assertEqual(p.returncode, 1)
        self.assertEqual(p.stdout, "")
        self.assertIn("Malformed input", p.stderr)
        self.assertIn("^", p.stderr)

    def test_error_exit_codes_for_hostile_classes(self) -> None:
        for text in ("", "   ", "Xx -> O2", "H2 -> O2 -> H2O", "C" + "9" * 40 + " -> C"):
            with self.subTest(text=text):
                p = run("balance", text)
                self.assertEqual(p.returncode, 1)
                self.assertNotIn("Traceback", p.stderr)

    def test_usage_error_exit_code_2(self) -> None:
        p = run("balance")
        self.assertEqual(p.returncode, 2)
        p = run()
        self.assertEqual(p.returncode, 2)
        p = run("frobnicate", "H2 -> H2")
        self.assertEqual(p.returncode, 2)

    def test_help_and_version(self) -> None:
        p = run("--help")
        self.assertEqual(p.returncode, 0)
        self.assertIn("balance", p.stdout)
        p = run("--version")
        self.assertEqual(p.returncode, 0)
        self.assertIn("chembalance", p.stdout)

    def test_unicode_output(self) -> None:
        p = run("balance", "H2 + O2 → H₂O")
        self.assertEqual(p.returncode, 0, p.stderr)
        out = p.stdout.strip()
        # On a UTF-8 console the Unicode glyphs are kept; on a console whose
        # encoding cannot represent them (e.g. cp950 on Windows) the CLI prints
        # ASCII equivalents instead of failing.
        self.assertIn(out, {"2H2 + O2 → 2H₂O", "2H2 + O2 → 2H2O", "2H2 + O2 -> 2H2O"})
        if out != "2H2 + O2 → 2H₂O":
            self.assertTrue(out.isascii(), out)


class StoichCliTests(unittest.TestCase):
    def test_stoich_text(self) -> None:
        p = run("stoich", "N2 + H2 -> NH3", "--amount", "N2=1mol", "--amount", "H2=3mol",
                "--target", "NH3", "--actual", "1.5mol")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn("Limiting reagent", p.stdout)
        self.assertIn("75%", p.stdout)

    def test_stoich_json(self) -> None:
        p = run("stoich", "N2 + H2 -> NH3", "--amount", "N2=28g", "--amount", "H2=6g", "--json")
        self.assertEqual(p.returncode, 0, p.stderr)
        data = json.loads(p.stdout)
        self.assertEqual(data["limiting_reagents"], ["H2"])
        self.assertEqual(data["balanced"], "N2 + 3H2 -> 2NH3")

    def test_stoich_bad_amount(self) -> None:
        p = run("stoich", "N2 + H2 -> NH3", "--amount", "N2=-1g")
        self.assertEqual(p.returncode, 1)
        self.assertIn("positive", p.stderr)
        p = run("stoich", "N2 + H2 -> NH3", "--amount", "N2")
        self.assertEqual(p.returncode, 1)

    def test_stoich_bad_equation(self) -> None:
        p = run("stoich", "", "--amount", "H2=1mol", "--json")
        self.assertEqual(p.returncode, 1)
        self.assertEqual(json.loads(p.stdout)["error"]["code"], "empty")


if __name__ == "__main__":
    unittest.main()


class CliRobustnessTests(unittest.TestCase):
    def test_electron_mass_amount_gives_clean_error(self) -> None:
        p = run("stoich", "Cu^2+ + e- -> Cu", "--amount", "e-=1g")
        self.assertEqual(p.returncode, 1)
        self.assertNotIn("Traceback", p.stderr)
        self.assertIn("mol", p.stderr)

    def test_unexpected_exception_becomes_clean_error(self) -> None:
        # Force an unexpected exception inside the CLI and check the guard.
        import contextlib
        import io
        from unittest import mock

        from chembalance import cli

        err = io.StringIO()
        with mock.patch.object(cli, "_dispatch", side_effect=RuntimeError("boom")), \
                contextlib.redirect_stderr(err):
            code = cli.main(["balance", "H2 -> H2"])
        self.assertEqual(code, 1)
        self.assertIn("Internal error", err.getvalue())
        self.assertIn("boom", err.getvalue())


class NoteTests(unittest.TestCase):
    def test_changed_coefficients_are_noted(self) -> None:
        p = run("balance", "3H2 + O2 -> H2O")
        self.assertEqual(p.returncode, 0)
        self.assertIn("2H2 + O2 -> 2H2O", p.stdout)
        self.assertIn("replaced", p.stdout)
        self.assertIn("not balanced", p.stdout)

    def test_multiple_of_balanced_coefficients_says_already_balanced(self) -> None:
        p = run("balance", "4H2 + 2O2 -> 4H2O")
        self.assertIn("already balanced", p.stdout)

    def test_unchanged_coefficients_have_no_note(self) -> None:
        p = run("balance", "2H2 + O2 -> 2H2O")
        self.assertNotIn("note:", p.stdout)
        p = run("balance", "H2 + O2 -> H2O")
        self.assertNotIn("note:", p.stdout)

    def test_json_fields_for_replaced_coefficients(self) -> None:
        data = json.loads(run("balance", "--json", "3H2 + O2 -> H2O").stdout)
        self.assertTrue(data["given_coefficients_replaced"])
        self.assertFalse(data["original_balanced"])
        data = json.loads(run("balance", "--json", "4H2 + 2O2 -> 4H2O").stdout)
        self.assertTrue(data["original_balanced"])
        data = json.loads(run("balance", "--json", "H2 + O2 -> H2O").stdout)
        self.assertFalse(data["given_coefficients_replaced"])
        self.assertIsNone(data["original_balanced"])

    def test_steps_include_notes(self) -> None:
        p = run("balance", "--steps", "3H2 + O2 -> H2O")
        self.assertIn("Notes", p.stdout)
        self.assertIn("replaced", p.stdout)

    def test_identical_sides_warning(self) -> None:
        p = run("balance", "H2O -> H2O")
        self.assertEqual(p.returncode, 0)
        self.assertIn("same species", p.stdout)
        p = run("balance", "H2 + O2 -> H2O")
        self.assertNotIn("same species", p.stdout)

    def test_electron_before_long_arrow_is_read_as_electron(self) -> None:
        p = run("balance", "Cu2+ + 2e-->Cu")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(p.stdout.strip(), "Cu2+ + 2e- --> Cu")
