"""Parsing of chemical formulas into element counts and charges.

Supported notation (see README for the full list):

* elements and subscripts: ``H2O``, ``C6H12O6``; Unicode subscripts ``H₂O``;
* groups in round or square brackets, nested: ``Ca(OH)2``, ``[Cu(NH3)4]SO4``;
* hydrates separated by ``·``, ``•``, ``⋅`` or ``*``: ``CuSO4·5H2O``;
* charges written unambiguously: ``Fe^3+``, ``Fe+3``, ``Fe3+``, ``SO4^2-``,
  ``SO4(2-)``, ``SO4²⁻``, ``NH4+``, ``e-``.

The parser is iterative (an explicit stack), so deeply nested input can never
exhaust the Python recursion limit.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .elements import ELECTRON, ELEMENTS
from .budget import check_deadline
from .errors import AmbiguousError, InputTooLargeError, ParseError
from .limits import (
    MAX_FORMULA_LENGTH,
    MAX_HYDRATE_PARTS,
    MAX_NESTING_DEPTH,
    MAX_NUMBER_DIGITS,
    MAX_SUBSCRIPT,
)

_SUBSCRIPTS = {c: str(i) for i, c in enumerate("₀₁₂₃₄₅₆₇₈₉")}
_SUPERSCRIPTS = {c: str(i) for i, c in enumerate("⁰¹²³⁴⁵⁶⁷⁸⁹")}
_SUPERSCRIPTS.update({"⁺": "+", "⁻": "-"})
_DOTS = "·•⋅∙*"
_OPEN = {"(": ")", "[": "]"}
_DIGITS = frozenset("0123456789")
_STATE_SUFFIXES = ("(s)", "(l)", "(g)", "(aq)")


@dataclass
class Formula:
    """A parsed species: element counts, electric charge and display text."""

    text: str
    counts: dict[str, int] = field(default_factory=dict)
    charge: int = 0
    is_electron: bool = False

    @property
    def key(self) -> tuple[tuple[tuple[str, int], ...], int]:
        """Identity used to detect the same species written twice on one side."""
        return tuple(sorted(self.counts.items())), self.charge


def _normalise(text: str, offset: int) -> str:
    """Translate Unicode subscripts, superscripts and minus signs into ASCII."""
    out: list[str] = []
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if ch in _SUBSCRIPTS:
            out.append(_SUBSCRIPTS[ch])
        elif ch in _SUPERSCRIPTS:
            j = i
            run = ""
            while j < n and text[j] in _SUPERSCRIPTS:
                run += _SUPERSCRIPTS[text[j]]
                j += 1
            if (out and out[-1] == "^") or "^" in text[j:]:
                raise ParseError("mixed '^' and superscript charge notation", offset + i)
            out.append("^" + run)
            i = j
            continue
        elif ch in "−–":
            out.append("-")
        else:
            out.append(ch)
        i += 1
    return "".join(out)


def _parse_charge_text(charge: str) -> int | None:
    """Interpret charge text such as ``3+``, ``+3``, ``-`` or ``2-``.

    Returns the signed charge, or ``None`` if *charge* is not a charge.
    """
    if not charge:
        return None
    if charge in ("+", "-"):
        return 1 if charge == "+" else -1
    if charge[0] in "+-" and len(charge) > 1 and all(c in _DIGITS for c in charge[1:]):
        mag = int(charge[1:])
        return mag if charge[0] == "+" else -mag
    if charge[-1] in "+-" and len(charge) > 1 and all(c in _DIGITS for c in charge[:-1]):
        mag = int(charge[:-1])
        return mag if charge[-1] == "+" else -mag
    return None


def _check_charge_digits(digits: str, pos: int) -> None:
    if len(digits) > 2:
        raise ParseError("charge magnitude has more than 2 digits", pos)
    if digits.startswith("0"):
        raise ParseError("charge magnitude cannot be zero or have a leading zero", pos)


def _split_charge(text: str, offset: int) -> tuple[str, int]:
    """Separate the charge suffix from a formula; return ``(body, charge)``.

    Raises :class:`AmbiguousError` for the ``digits then sign`` style on
    polyatomic species with two or more trailing digits (``SO42-``), where the
    last digit could be a subscript or part of the charge.
    """
    # Parenthesised charge at the end, e.g. SO4(2-).
    if text.endswith(")") and "(" in text:
        open_at = text.rfind("(")
        inner = text[open_at + 1:-1]
        value = _parse_charge_text(inner)
        if value is not None and any(c in "+-" for c in inner):
            _check_charge_digits("".join(c for c in inner if c in _DIGITS), offset + open_at)
            return text[:open_at], value

    caret = text.find("^")
    if caret != -1:
        second = text.find("^", caret + 1)
        if second != -1:
            raise ParseError("more than one '^' charge marker", offset + second)
        suffix = text[caret + 1:]
        value = _parse_charge_text(suffix)
        if value is None:
            raise ParseError(
                f"'^' must be followed by a charge such as 2-, 2+, + or -3 (got '{suffix}')",
                offset + caret,
            )
        _check_charge_digits("".join(c for c in suffix if c in _DIGITS), offset + caret)
        if caret == 0:
            raise ParseError("charge without a formula", offset)
        return text[:caret], value

    # Sign followed by digits at the very end: Fe+3, O-2.
    i = len(text)
    while i > 0 and text[i - 1] in _DIGITS:
        i -= 1
    if i < len(text) and i > 0 and text[i - 1] in "+-":
        sign_at = i - 1
        value = _parse_charge_text(text[sign_at:])
        assert value is not None
        _check_charge_digits(text[i:], offset + sign_at)
        return text[:sign_at], value

    if text and text[-1] in "+-":
        sign = text[-1]
        body = text[:-1]
        j = len(body)
        while j > 0 and body[j - 1] in _DIGITS:
            j -= 1
        digits = body[j:]
        if digits and body[:j] in ELEMENTS:
            # Fe3+, Cu2+, O2-: a single atom, so the digits can only be the charge.
            _check_charge_digits(digits, offset + j)
            mag = int(digits)
            return body[:j], mag if sign == "+" else -mag
        if len(digits) >= 2:
            raise AmbiguousError(
                f"'{text}': the digits before '{sign}' could be a subscript or part of "
                f"the charge; write the charge with '^', e.g. '{body}^{sign}' or "
                f"'{body[:-1]}^{digits[-1]}{sign}'",
                offset + len(body) - 1,
            )
        return body, 1 if sign == "+" else -1
    return text, 0



#: Everyday words that are sometimes typed where a formula belongs.
_FOOD_WORDS = frozenset({
    "banana", "bananas", "apple", "apples", "pie", "orange", "grape", "lemon",
    "pear", "bread", "cake", "pizza", "coffee", "tea", "milk", "cheese",
    "bacon", "tacos", "nachos", "scones", "chips", "soup", "wine", "beer",
    "honey", "candy", "sushi", "nuts", "broccoli", "cookies", "popcorn",
    "onion", "kiwi", "pasta", "pancakes", "corn", "rice", "beef", "potato",
    "tomato", "cocoa",
})


def _cased_as_elements(word: str) -> str | None:
    """Split a lowercase word into element symbols, properly capitalised.

    Returns e.g. 'NaCl' for 'nacl' or 'Co' for 'co', or None if the letters
    cannot be read as a sequence of element symbols.
    """
    n = len(word)
    best: list[str | None] = [None] * (n + 1)
    best[n] = ""
    for i in range(n - 1, -1, -1):
        for size in (2, 1):
            if i + size > n:
                continue
            symbol = word[i].upper() + word[i + 1:i + size]
            rest = best[i + size]
            if symbol in ELEMENTS and rest is not None:
                best[i] = symbol + rest
                break
    return best[0]


def _element_parts(spelled: str) -> list[str]:
    """Split a string of properly capitalised element symbols into symbols."""
    parts: list[str] = []
    i = 0
    while i < len(spelled):
        if spelled[i:i + 2] in ELEMENTS and len(spelled[i:i + 2]) == 2:
            parts.append(spelled[i:i + 2])
            i += 2
        else:
            parts.append(spelled[i])
            i += 1
    return parts


def food_hint(token: str) -> str:
    """Food hint for *token* (already known to be a food word), with its element spelling."""
    hint = f"; '{token}' looks like food, not a chemical formula"
    spelled = _cased_as_elements(token.lower())
    if spelled is not None:
        parts = _element_parts(spelled)
        hint += (
            f" (though {spelled} = {' + '.join(parts)} works as a formula,"
            " if you insist)"
        )
    return hint


def no_arrow_food_hint(text: str) -> str:
    """Food hint when the whole input (trimmed) is a food word, else ''."""
    token = text.strip()
    if token.isascii() and token.isalpha() and token.lower() in _FOOD_WORDS:
        return food_hint(token)
    return ""


def _lowercase_hint(text: str, start: int, end: int) -> str:
    """Hint for unexpected lowercase text; empty when nothing useful can be said."""
    word = text[start:end]
    b = start
    while b > 0 and text[b - 1].isascii() and text[b - 1].isalpha():
        b -= 1
    token = text[b:end]
    if token.lower() in _FOOD_WORDS:
        return food_hint(token)
    suggestion = _cased_as_elements(word)
    if suggestion is None:
        return ""
    options = [suggestion]
    caps = word.upper()
    if len(word) > 1 and caps != suggestion and all(ch in ELEMENTS for ch in caps):
        options.append(caps)
    quoted = " or ".join(f"'{o}'" for o in options)
    return ("; element symbols start with a capital letter "
            f"(did you mean {quoted}?)")


class _Scanner:
    """Cursor over one formula part with helpers for numbers and errors."""

    def __init__(self, text: str, offset: int) -> None:
        self.text = text
        self.pos = 0
        self.offset = offset

    def peek(self) -> str:
        return self.text[self.pos] if self.pos < len(self.text) else ""

    def error(self, message: str, pos: int | None = None) -> ParseError:
        return ParseError(message, self.offset + (self.pos if pos is None else pos))

    def read_number(self, what: str) -> int:
        """Read a positive ASCII integer and enforce the documented limits."""
        start = self.pos
        while self.peek() in _DIGITS and self.peek():
            self.pos += 1
        digits = self.text[start:self.pos]
        if len(digits) > MAX_NUMBER_DIGITS:
            short = digits[:12] + ("..." if len(digits) > 12 else "")
            raise InputTooLargeError(
                f"{what} '{short}' has {len(digits)} digits; at most "
                f"{MAX_NUMBER_DIGITS} are allowed",
                self.offset + start,
            )
        if digits[0] == "0":
            raise self.error(f"{what} '{digits}' is zero or has a leading zero", start)
        value = int(digits)
        if value > MAX_SUBSCRIPT:
            raise InputTooLargeError(
                f"{what} {value} exceeds the maximum of {MAX_SUBSCRIPT}", self.offset + start
            )
        return value


def _parse_group_sequence(text: str, offset: int) -> dict[str, int]:
    """Parse elements, subscripts and bracket groups with an explicit stack."""
    sc = _Scanner(text, offset)
    stack: list[tuple[dict[str, int], str, int]] = []
    counts: dict[str, int] = {}
    n = len(text)
    while sc.pos < n:
        check_deadline()
        ch = sc.peek()
        start = sc.pos
        if ch in _OPEN:
            if len(stack) + 1 > MAX_NESTING_DEPTH:
                raise InputTooLargeError(
                    f"groups nested deeper than {MAX_NESTING_DEPTH}", offset + start
                )
            stack.append((counts, ch, start))
            counts = {}
            sc.pos += 1
        elif ch in ")]":
            if not stack:
                raise sc.error(f"unmatched closing '{ch}'", start)
            outer, opener, open_at = stack.pop()
            inner, counts = counts, outer
            if _OPEN[opener] != ch:
                raise sc.error(
                    f"'{opener}' is closed by '{ch}' instead of '{_OPEN[opener]}'", start
                )
            sc.pos += 1
            mult = 1
            if sc.peek() in _DIGITS and sc.peek():
                mult = sc.read_number("subscript")
            if not inner:
                raise sc.error("empty group '()' or '[]'", open_at)
            for el, k in inner.items():
                counts[el] = counts.get(el, 0) + k * mult
        elif ch.isascii() and ch.isupper():
            sc.pos += 1
            nxt = sc.peek()
            if nxt and nxt.isascii() and nxt.islower() and (ch + nxt) in ELEMENTS:
                sc.pos += 1
            symbol = text[start:sc.pos]
            if symbol not in ELEMENTS:
                end = sc.pos
                while end < n and text[end].isascii() and text[end].isalpha():
                    end += 1
                b = start
                while b > 0 and text[b - 1].isascii() and text[b - 1].isalpha():
                    b -= 1
                token = text[b:end]
                hint = food_hint(token) if token.lower() in _FOOD_WORDS else ""
                raise sc.error(f"unknown element symbol '{symbol}'{hint}", start)
            k = 1
            if sc.peek() and sc.peek() in _DIGITS:
                k = sc.read_number("subscript")
            counts[symbol] = counts.get(symbol, 0) + k
        elif ch.isascii() and ch.islower():
            end = sc.pos
            while end < n and text[end].isascii() and text[end].islower():
                end += 1
            word = text[start:end]
            hint = _lowercase_hint(text, start, end)
            raise sc.error(f"unexpected lowercase text '{word}'{hint}", start)
        elif ch in _DIGITS:
            raise sc.error("number without an element or group before it", start)
        elif ch.isspace():
            raise sc.error("unexpected space inside a formula", start)
        else:
            raise sc.error(f"unexpected character '{ch}' in formula", start)
    if stack:
        opener, open_at = stack[-1][1], stack[-1][2]
        raise sc.error(f"unclosed '{opener}'", open_at)
    return counts


def _parse_body(body: str, offset: int) -> dict[str, int]:
    """Parse a charge-free formula body, including hydrate parts."""
    parts: list[str] = []
    current = ""
    for ch in body:
        if ch in _DOTS:
            parts.append(current)
            current = ""
        else:
            current += ch
    parts.append(current)
    if len(parts) > MAX_HYDRATE_PARTS:
        raise InputTooLargeError(
            f"{len(parts)} hydrate parts; at most {MAX_HYDRATE_PARTS} are allowed", offset
        )
    counts: dict[str, int] = {}
    pos = 0
    for index, part in enumerate(parts):
        if part == "":
            raise ParseError("empty hydrate part next to '·' or '*'", offset + pos)
        sub = part
        multiplier = 1
        lead = 0
        if _DIGITS.intersection(part[0]):
            sc = _Scanner(part, offset + pos)
            value = sc.read_number("hydrate multiplier" if index > 0 else "coefficient")
            lead = sc.pos
            if index == 0:
                raise ParseError(
                    "a formula cannot start with a number here", offset + pos
                )
            multiplier = value
            sub = part[lead:]
            if sub == "":
                raise ParseError(
                    "hydrate multiplier is not followed by a formula", offset + pos + lead
                )
        for el, k in _parse_group_sequence(sub, offset + pos + lead).items():
            counts[el] = counts.get(el, 0) + multiplier * k
        pos += len(part) + 1
    return counts


def _dot_hydrates_to_star(text: str) -> str:
    """Treat ``.`` followed by a digit as a hydrate separator (``CuSO4.5H2O``).

    The replacement keeps the string length, so error positions stay valid.
    A dot not followed by a digit is left alone and reported as unexpected.
    """
    chars = list(text)
    for i, ch in enumerate(chars):
        if ch == "." and i + 1 < len(chars) and chars[i + 1] in _DIGITS:
            chars[i] = "*"
    return "".join(chars)


def strip_state(text: str) -> str:
    """Remove a trailing state symbol such as ``(s)``, ``(l)``, ``(g)``, ``(aq)``."""
    for suffix in _STATE_SUFFIXES:
        if text.endswith(suffix) and len(text) > len(suffix):
            return text[: -len(suffix)]
    return text


def parse_formula(text: str, offset: int = 0) -> Formula:
    """Parse one species (formula with optional charge) into a :class:`Formula`.

    *offset* is the position of *text* within the full equation and is only
    used to report error positions.  A leading stoichiometric coefficient is
    *not* accepted here; the equation parser strips it first.
    """
    stripped = text.strip()
    offset += len(text) - len(text.lstrip())
    if stripped == "":
        raise ParseError("empty formula", offset)
    if len(stripped) > MAX_FORMULA_LENGTH:
        raise InputTooLargeError(
            f"formula is {len(stripped)} characters long; at most "
            f"{MAX_FORMULA_LENGTH} are allowed",
            offset,
        )
    core = strip_state(stripped)
    core = _dot_hydrates_to_star(core)
    norm = _normalise(core, offset)

    if norm in ("e-", "e^-", "e"):
        if norm == "e":
            raise ParseError(
                "'e' without a charge is not a species; write the electron as 'e-'. "
                "If this is an electron before the arrow '-->', put a space between "
                "e- and -->",
                offset,
            )
        return Formula(text=stripped, counts={}, charge=-1, is_electron=True)
    if norm in ("e+", "e^+"):
        raise ParseError(f"'{stripped}' is not supported (only the electron 'e-' is)", offset)

    body, charge = _split_charge(norm, offset)
    if body == "":
        raise ParseError("charge without a formula", offset)
    if body == ELECTRON and charge != 0:
        raise ParseError("unexpected electron notation", offset)
    counts = _parse_body(body, offset)
    return Formula(text=stripped, counts=counts, charge=charge)
