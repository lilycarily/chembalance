"""Parsing of whole chemical equations into reactant and product species.

Accepted arrows: ``->``, ``-->``, ``=>``, ``=``, ``→``, ``⟶``, ``⇒``.
Species on one side are separated by ``+``.  A ``+`` can also be part of a
charge, so the splitter uses these rules (documented in the README):

* a ``+`` right after ``^`` or right after another sign is a charge;
* a ``+`` followed by digits is a charge when the digits end the term
  (``Fe+3``), otherwise a separator followed by a coefficient (``+ 2H2``);
* a ``+`` at the end of a side is a charge (``Fe2+``);
* a ``+`` followed by whitespace is a charge when the next non-space
  character is ``+`` (``Na+ + Cl-``); a ``+`` glued to a species and followed
  by whitespace and then another species (``Na+ Cl-``) is reported as a
  missing separator; a ``+`` with whitespace before it is a separator;
* any other ``+`` directly followed by formula text is a separator.
"""

from __future__ import annotations

from dataclasses import dataclass

from .budget import check_deadline
from .errors import (
    AmbiguousError,
    EmptyInputError,
    InputTooLargeError,
    ParseError,
)
from .formula import Formula, parse_formula
from .limits import (
    MAX_EQUATION_LENGTH,
    MAX_NUMBER_DIGITS,
    MAX_SPECIES_PER_SIDE,
)

ARROWS = ("<-->", "<->", "<=>", "⇌", "⇄", "-->", "->", "=>", "→", "⟶", "⇒", "=")
#: Reversible (equilibrium) arrows, accepted and kept as written.
REVERSIBLE_ARROWS = frozenset({"<-->", "<->", "<=>", "⇌", "⇄"})
_DIGITS = frozenset("0123456789")
_DASHES = "−–"


@dataclass
class Term:
    """One species in an equation, with the coefficient the user typed (if any)."""

    formula: Formula
    given_coefficient: int | None
    position: int


@dataclass
class Equation:
    """A parsed equation: reactants, products and the arrow as written."""

    text: str
    arrow: str
    reactants: list[Term]
    products: list[Term]

    @property
    def species(self) -> list[Term]:
        """All terms, reactants first, then products."""
        return self.reactants + self.products


def _normalise_fullwidth(text: str) -> str:
    """Map fullwidth ASCII characters (U+FF01-U+FF5E) to ASCII, one for one.

    Each such character maps to exactly one ASCII character, so positions in
    error messages still point at the same place in the original input.
    Superscripts, subscripts and arrows are outside this range and untouched.
    """
    if all(ord(c) < 0xFF01 or ord(c) > 0xFF5E for c in text):
        return text
    return "".join(
        chr(ord(c) - 0xFEE0) if 0xFF01 <= ord(c) <= 0xFF5E else c for c in text
    )


def _normalise_arrows(text: str) -> str:
    """Turn Unicode minus signs into '-' so that '−>' is read as an arrow."""
    return "".join("-" if c in _DASHES else c for c in text)


def _electron_shares_arrow_dash(text: str, at: int, arrow: str) -> bool:
    """True for ``e-->`` where the ``e`` is a standalone electron symbol.

    The ``-->`` arrow otherwise swallows the minus of ``e-``.  The ``e`` must
    not be the end of an element symbol (``Xe-->`` stays xenon), and the arrow
    must be exactly ``-->``.
    """
    if arrow != "-->" or at == 0 or text[at - 1] != "e":
        return False
    return at < 2 or not text[at - 2].isalpha()


def _find_unsupported(text: str, bad: str) -> int:
    """Position of unsupported arrow *bad*, ignoring occurrences inside '<->' or '<-->'."""
    start = 0
    while True:
        at = text.find(bad, start)
        if at == -1 or bad != "<-":
            return at
        if not (text.startswith("<->", at) or text.startswith("<-->", at)):
            return at
        start = at + 1


def find_arrows(text: str) -> list[tuple[int, str]]:
    """Return ``(position, arrow)`` for every arrow in *text*, left to right."""
    found: list[tuple[int, str]] = []
    i = 0
    while i < len(text):
        check_deadline()
        for arrow in ARROWS:
            if text.startswith(arrow, i):
                found.append((i, arrow))
                i += len(arrow)
                break
        else:
            # '<->' and '<=>' are equilibrium arrows: count them once.
            i += 1
    return found


def _closes_caret_charge(side: str, i: int) -> bool:
    """True if ``side[i]`` is the '+' of a caret charge such as ``Fe^2+``."""
    k = i
    while k > 0 and side[k - 1] in _DIGITS:
        k -= 1
    return k > 0 and k < i and side[k - 1] == "^"


def _split_side(side: str, offset: int) -> list[tuple[str, int]]:
    """Split one side into ``(term_text, position)`` pairs."""
    terms: list[tuple[str, int]] = []
    start = 0
    i = 0
    n = len(side)
    while i < n:
        if side[i] != "+":
            i += 1
            continue
        prev = side[i - 1] if i > 0 else ""
        if prev == "^" or _closes_caret_charge(side, i):
            i += 1
            continue
        if prev == "+":
            # '++': the first '+' was a separator, so this term starts with '+'.
            i += 1
            continue
        if prev == "-":
            i += 1
            continue
        j = i + 1
        if j < n and side[j] in _DIGITS:
            k = j
            while k < n and side[k] in _DIGITS:
                k += 1
            if k >= n or side[k].isspace() or side[k] == "+":
                i += 1  # charge such as Fe+3
                continue
            separator = True
        elif j >= n or side[j:].strip() == "":
            if not prev.isspace() and prev != "":
                i += 1  # trailing '+' glued to a species is a charge, as in 'Fe2+'
                continue
            separator = True  # 'H2 + ' : separator followed by an empty species
        elif side[j].isspace():
            k = j
            while k < n and side[k].isspace():
                k += 1
            if side[k] == "+":
                i += 1  # charge followed by the separator, as in 'Na+ + Cl-'
                continue
            if not prev.isspace() and prev != "":
                # 'Na+ Cl-': charge glued to the species, no separator after it.
                terms.append((side[start:i + 1], offset + start))
                raise ParseError(
                    "missing '+' separator between species (if '+' is a charge, "
                    "write ' + ' between species)",
                    offset + k,
                )
            separator = True
        else:
            separator = True
        if separator:
            terms.append((side[start:i], offset + start))
            start = i + 1
        i += 1
    terms.append((side[start:], offset + start))
    return terms


def _parse_term(text: str, position: int) -> Term:
    """Parse one term: optional leading coefficient, then a formula."""
    lead = len(text) - len(text.lstrip())
    body = text.strip()
    pos = position + lead
    if body == "":
        raise EmptyInputError("empty species between '+' signs or next to the arrow", pos)
    if body[0] == "+":
        raise EmptyInputError(
            "empty species between '+' signs (two '+' in a row)", pos
        )
    given: int | None = None
    if body[0] in _DIGITS:
        k = 0
        while k < len(body) and body[k] in _DIGITS:
            k += 1
        digits = body[:k]
        if len(digits) > MAX_NUMBER_DIGITS:
            raise InputTooLargeError(
                f"coefficient '{digits[:12]}{'...' if len(digits) > 12 else ''}' has "
                f"{len(digits)} digits; at most {MAX_NUMBER_DIGITS} are allowed",
                pos,
            )
        if digits[0] == "0":
            raise ParseError(f"coefficient '{digits}' is zero or has a leading zero", pos)
        given = int(digits)
        rest = body[k:]
        lead2 = len(rest) - len(rest.lstrip())
        rest = rest.strip()
        if rest == "":
            raise ParseError(f"coefficient {given} is not followed by a formula", pos + k)
        body = rest
        pos = pos + k + lead2
    # A coefficient glued or spaced before a hydrate dot is fine; formulas may not
    # contain inner spaces, which the formula parser reports.
    formula = parse_formula(body, pos)
    return Term(formula=formula, given_coefficient=given, position=pos)


def parse_equation(text: str) -> Equation:
    """Parse an equation string into an :class:`Equation`.

    Raises a subclass of :class:`~chembalance.errors.ChemBalanceError` for
    empty, malformed, huge or ambiguous input.
    """
    if text is None or text.strip() == "":
        raise EmptyInputError("no equation given", 0)
    if len(text) > MAX_EQUATION_LENGTH:
        raise InputTooLargeError(
            f"equation is {len(text)} characters long; at most "
            f"{MAX_EQUATION_LENGTH} are allowed",
            0,
        )
    norm = _normalise_arrows(_normalise_fullwidth(text))
    for bad in ("⇔", "<-"):
        at = _find_unsupported(norm, bad)
        if at != -1:
            raise ParseError(
                f"equilibrium arrow '{bad}' is not supported; use '->', '=' or '→'", at
            )
    arrows = find_arrows(norm)
    if not arrows:
        from .formula import no_arrow_food_hint

        raise ParseError(
            "no reaction arrow found; use '->', '=' or '→'" + no_arrow_food_hint(text),
            len(norm.rstrip()),
        )
    if len(arrows) > 1:
        raise AmbiguousError(
            f"{len(arrows)} reaction arrows found; an equation must have exactly one",
            arrows[1][0],
        )
    at, arrow = arrows[0]
    left, right = norm[:at], norm[at + len(arrow):]
    shared = _electron_shares_arrow_dash(norm, at, arrow)
    if shared:
        # 'e-->': the first dash of '-->' is also the minus of the electron 'e-'.
        left += "-"
    if left.strip() == "":
        raise EmptyInputError("no reactants on the left of the arrow", 0)
    if right.strip() == "":
        raise EmptyInputError("no products on the right of the arrow", at + len(arrow))

    sides: list[list[Term]] = []
    for side, offset in ((left, 0), (right, at + len(arrow))):
        pieces = _split_side(side, offset)
        if len(pieces) > MAX_SPECIES_PER_SIDE:
            raise InputTooLargeError(
                f"{len(pieces)} species on one side; at most "
                f"{MAX_SPECIES_PER_SIDE} per side are allowed",
                offset,
            )
        sides.append([_parse_term(t, p) for t, p in pieces])
    return Equation(text=text, arrow=arrow, reactants=sides[0], products=sides[1])
