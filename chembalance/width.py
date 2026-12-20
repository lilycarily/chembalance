"""Terminal display width of text, used to line up the error caret."""

from __future__ import annotations

import unicodedata


def char_width(ch: str) -> int:
    """Columns taken by *ch* on a terminal: 0 for combining marks, 2 for wide/fullwidth."""
    if unicodedata.combining(ch) or unicodedata.category(ch) in {"Mn", "Me", "Cf"}:
        return 0
    if unicodedata.east_asian_width(ch) in {"W", "F"}:
        return 2
    return 1


def display_width(text: str) -> int:
    """Total terminal columns taken by *text*."""
    return sum(char_width(ch) for ch in text)


def index_at_column(text: str, column: int) -> int:
    """Index of the character that starts at display *column* (or len(text))."""
    width = 0
    for i, ch in enumerate(text):
        if width >= column:
            return i
        width += char_width(ch)
    return len(text)
