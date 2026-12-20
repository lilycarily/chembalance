"""Exception types and stable error codes used across ChemBalance.

Every user-facing failure is a :class:`ChemBalanceError`.  Each instance has
a machine-readable ``code`` (used in ``--json`` output) and, when known, the
character position in the input where the problem was found.
"""

from __future__ import annotations

from .width import display_width


class ChemBalanceError(Exception):
    """Base class for all errors caused by bad or unbalanceable input."""

    code = "error"
    label = "Error"

    def __init__(self, message: str, position: int | None = None) -> None:
        super().__init__(message)
        self.message = message
        self.position = position

    def format(self, text: str | None = None) -> str:
        """Return a one-line message, with a caret line when position is known."""
        where = f" at position {self.position + 1}" if self.position is not None else ""
        out = f"{self.label}: {self.message}{where}"
        if text is not None and self.position is not None and 0 <= self.position <= len(text):
            shown = text if len(text) <= 120 else text[:117] + "..."
            if self.position < len(shown) or len(text) <= 120:
                out += f"\n  {shown}\n  {' ' * display_width(shown[:self.position])}^"
        return out


class EmptyInputError(ChemBalanceError):
    """The equation, or one side of it, is empty."""

    code = "empty"
    label = "Empty input"


class ParseError(ChemBalanceError):
    """The input is not a well-formed chemical equation (malformed)."""

    code = "malformed"
    label = "Malformed input"


class InputTooLargeError(ChemBalanceError):
    """The input exceeds a documented size limit (huge)."""

    code = "huge"
    label = "Input too large"


class AmbiguousError(ChemBalanceError):
    """The input has more than one reasonable reading or solution."""

    code = "ambiguous"
    label = "Ambiguous"


class UnbalanceableError(ChemBalanceError):
    """No set of positive coefficients conserves atoms and charge."""

    code = "unbalanceable"
    label = "Cannot balance"
