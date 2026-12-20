"""Decode captured CLI output the same way on every platform.

On Windows the CLI writes CRLF line endings (text-mode stdout translates
newline), so tests normalise CRLF to LF before comparing or hashing.
"""

from __future__ import annotations


def normalize_newlines(text: str) -> str:
    """Return *text* with CRLF and lone CR replaced by LF."""
    return text.replace("\r\n", "\n").replace("\r", "\n")


def decode_output(data: bytes, encoding: str = "utf-8") -> str:
    """Decode captured bytes and normalise line endings."""
    return normalize_newlines(data.decode(encoding))
