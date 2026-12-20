"""CLI output on consoles that cannot encode Unicode (cp950, ASCII).

A Traditional-Chinese Windows console uses cp950, which cannot encode
subscript digits such as U+2082, so printing them used to raise
UnicodeEncodeError (reported as "Internal error").
"""

import contextlib
import io
import json
import os
import subprocess
import sys
import unittest
from pathlib import Path

from chembalance.cli import main
from chembalance.console import is_utf8, transliterate
from tests.streams import decode_output

ROOT = Path(__file__).resolve().parent.parent


def run_in_process(encoding: str, *args: str) -> tuple[int, str, str]:
    """Call the CLI with stdout/stderr that encode strictly as *encoding*."""
    out_buf, err_buf = io.BytesIO(), io.BytesIO()
    out = io.TextIOWrapper(out_buf, encoding=encoding, errors="strict", newline="")
    err = io.TextIOWrapper(err_buf, encoding=encoding, errors="strict", newline="")
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main(list(args))
        out.flush()
        err.flush()
    return (
        code,
        decode_output(out_buf.getvalue(), encoding).replace("\r\n", "\n"),
        decode_output(err_buf.getvalue(), encoding).replace("\r\n", "\n"),
    )


def run_subprocess(encoding: str, *args: str) -> subprocess.CompletedProcess[bytes]:
    env = dict(os.environ, PYTHONIOENCODING=encoding)
    env.pop("PYTHONUTF8", None)
    return subprocess.run(
        [sys.executable, "-m", "chembalance", *args],
        cwd=ROOT,
        capture_output=True,
        env=env,
        timeout=20,
    )


class TransliterateTests(unittest.TestCase):
    def test_is_utf8(self) -> None:
        for name in ("utf-8", "UTF-8", "utf8", "UTF-8-SIG", "cp65001"):
            self.assertTrue(is_utf8(name), name)
        for name in ("cp950", "ascii", "cp1252", "big5", None):
            self.assertFalse(is_utf8(name), name)

    def test_ascii_forms(self) -> None:
        self.assertEqual(transliterate("2H2 + O2 \u2192 2H\u2082O", "ascii"), "2H2 + O2 -> 2H2O")
        self.assertEqual(
            transliterate("CuSO4\u00b75H\u2082O -> SO4\u00b2\u207b", "ascii"), "CuSO4.5H2O -> SO4^2-"
        )

    def test_cp950_replaces_only_unencodable(self) -> None:
        out = transliterate("2H2 + O2 \u2192 2H\u2082O", "cp950")
        out.encode("cp950")
        self.assertIn("2H2O", out)
        self.assertNotIn("\u2082", out)

    def test_ascii_is_unchanged(self) -> None:
        self.assertEqual(transliterate("2H2 + O2 -> 2H2O\n", "ascii"), "2H2 + O2 -> 2H2O\n")

    def test_caret_stays_aligned_when_arrow_widens(self) -> None:
        text = "Ambiguous: 2 reaction arrows found at position 9\n  H2 \u2192 O2 \u2192 H2O\n          ^"
        lines = transliterate(text, "ascii").split("\n")
        self.assertEqual(lines[1], "  H2 -> O2 -> H2O")
        self.assertEqual(lines[2].index("^"), 11)
        self.assertEqual(lines[1][11:13], "->")  # caret under the second arrow


class ConsoleEncodingCliTests(unittest.TestCase):
    def check_streams(self, encoding: str) -> None:
        code, out, err = run_in_process(encoding, "balance", "H2 + O2 \u2192 H\u2082O")
        self.assertEqual(code, 0, err)
        self.assertNotIn("Internal error", err)
        self.assertEqual(out.strip(), "2H2 + O2 -> 2H2O")

        code, out, err = run_in_process(encoding, "balance", "--steps", "C3H8 + O2 \u2192 CO2 + H\u2082O")
        self.assertEqual(code, 0, err)
        self.assertTrue(out.startswith("C3H8 + 5O2 -> 3CO2 + 4H2O"), out)

        code, out, err = run_in_process(
            encoding, "stoich", "N2 + H2 \u2192 NH\u2083", "--amount", "N2=28g", "--amount", "H2=6g"
        )
        self.assertEqual(code, 0, err)
        self.assertIn("Limiting reagent", out)

        code, out, err = run_in_process(encoding, "balance", "CuSO4\u00b75H\u2082O \u2192 CuSO4 + H2O")
        self.assertEqual(code, 0, err)
        self.assertEqual(out.strip(), "CuSO4.5H2O -> CuSO4 + 5H2O")

        # Errors that echo Unicode input go to stderr and must not crash either.
        code, out, err = run_in_process(encoding, "balance", "H\u2082O) + O\u2082 \u2192 H\u2082O")
        self.assertEqual(code, 1)
        self.assertNotIn("Internal error", err)
        self.assertIn("Malformed input", err)
        self.assertIn("^", err)

        # JSON stays valid and keeps the original characters via \\u escapes.
        code, out, err = run_in_process(encoding, "balance", "--json", "H2 + O2 \u2192 H\u2082O")
        self.assertEqual(code, 0, err)
        self.assertTrue(out.isascii(), out)
        self.assertEqual(json.loads(out)["balanced"], "2H2 + O2 \u2192 2H\u2082O")

    def test_in_process_cp950_stdout(self) -> None:
        self.check_streams("cp950")

    def test_in_process_ascii_stdout(self) -> None:
        self.check_streams("ascii")

    def check_subprocess(self, encoding: str) -> None:
        p = run_subprocess(encoding, "balance", "H2 + O2 \u2192 H\u2082O")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(decode_output(p.stdout, encoding).strip(), "2H2 + O2 -> 2H2O")
        self.assertEqual(p.stderr, b"")
        p = run_subprocess(encoding, "balance", "--json", "H2 + O2 H2O")
        self.assertEqual(p.returncode, 1)
        self.assertEqual(json.loads(decode_output(p.stdout, "ascii"))["error"]["code"], "malformed")

    def test_subprocess_cp950(self) -> None:
        self.check_subprocess("cp950")

    def test_subprocess_ascii(self) -> None:
        self.check_subprocess("ascii")

    @unittest.skipUnless(is_utf8(sys.stdout.encoding), "needs a UTF-8 stdout")
    def test_utf8_output_unchanged(self) -> None:
        p = run_subprocess("utf-8", "balance", "H2 + O2 \u2192 H\u2082O")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(decode_output(p.stdout, "utf-8").strip(), "2H2 + O2 \u2192 2H\u2082O")
        p = run_subprocess("utf-8", "balance", "--json", "H2 + O2 \u2192 H\u2082O")
        self.assertIn("\u2192".encode("utf-8"), p.stdout)


if __name__ == "__main__":
    unittest.main()
