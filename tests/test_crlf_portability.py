"""Captured output with Windows CRLF line endings must compare like LF output."""

from __future__ import annotations

import hashlib
import subprocess
import sys
import unittest
from pathlib import Path

from tests.streams import decode_output, normalize_newlines

ROOT = Path(__file__).resolve().parent.parent


class CrlfPortabilityTests(unittest.TestCase):
    def test_normalize(self) -> None:
        self.assertEqual(normalize_newlines("a\r\nb\rc\n"), "a\nb\nc\n")

    def test_steps_hash_is_same_with_crlf(self) -> None:
        p = subprocess.run(
            [sys.executable, "-m", "chembalance", "balance", "--steps", "C3H8 + O2 -> CO2 + H2O"],
            cwd=ROOT, capture_output=True, timeout=20,
        )
        lf = decode_output(p.stdout, "utf-8")
        crlf_bytes = lf.replace("\n", "\r\n").encode("utf-8")
        self.assertIn(b"\r\n", crlf_bytes)
        self.assertEqual(
            hashlib.sha256(decode_output(crlf_bytes, "utf-8").encode("utf-8")).hexdigest(),
            hashlib.sha256(lf.encode("utf-8")).hexdigest(),
        )

    def test_split_lines_same_with_crlf(self) -> None:
        p = subprocess.run(
            [sys.executable, "-m", "chembalance", "balance", "H2O) + O2 -> H2O"],
            cwd=ROOT, capture_output=True, timeout=20,
        )
        lf = decode_output(p.stderr, "utf-8")
        crlf = decode_output(lf.replace("\n", "\r\n").encode("utf-8"), "utf-8")
        self.assertEqual(crlf.rstrip("\n").split("\n"), lf.rstrip("\n").split("\n"))
        self.assertFalse(any(line.endswith("\r") for line in crlf.split("\n")))


if __name__ == "__main__":
    unittest.main()
