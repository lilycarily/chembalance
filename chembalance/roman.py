"""Oxidation states written as Roman numerals, such as ``Fe(III)``.

``(III)`` is also a valid group of three iodine atoms, so the notation is
ambiguous in general.  The rule used here never changes an equation that
already balances with the iodine/vanadium reading:

1. A parenthesised Roman numeral directly after an element symbol is first
   read as atoms, exactly as before.
2. Only if that reading fails (cannot balance, ambiguous, or a parse error)
   is the numeral read as an oxidation-state annotation and removed for
   counting, provided it is not followed by a subscript (``Pb(I)2`` is lead
   iodide) and is one of I, II, III, IV, V, VI, VII, VIII, IX.
3. Where the oxidation state of the annotated element can be worked out from
   the rest of the formula and the charge, it must agree with the numeral;
   otherwise the input is rejected with a positioned error (``Fe(III)Cl2``).
4. The annotation reading is used only if it balances.
"""

from __future__ import annotations

import re
from fractions import Fraction

from .elements import ELEMENTS
from .formula import Formula

ROMAN = {"I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6, "VII": 7, "VIII": 8, "IX": 9}

_ANNOTATION = re.compile(r"\(([IVX]+)\)")

ALKALI = {"Li", "Na", "K", "Rb", "Cs", "Fr"}
ALKALINE = {"Be", "Mg", "Ca", "Sr", "Ba", "Ra"}
HALOGEN = {"F", "Cl", "Br", "I"}


def find_annotations(text: str) -> list[tuple[int, int, str, int]]:
    """Return ``(start, end, element, value)`` for each oxidation-state annotation."""
    found: list[tuple[int, int, str, int]] = []
    for m in _ANNOTATION.finditer(text):
        value = ROMAN.get(m.group(1))
        if value is None:
            continue
        start = m.start()
        if start < len(text) and m.end() < len(text) and text[m.end()].isdigit():
            continue  # followed by a subscript: a repeated group of atoms
        # The element symbol directly before the parenthesis.
        j = start
        if j >= 2 and text[j - 2].isupper() and text[j - 1].islower() and text[j - 2:j] in ELEMENTS:
            j -= 2
        elif j >= 1 and text[j - 1].isupper() and text[j - 1] in ELEMENTS:
            j -= 1
        else:
            continue
        if j > 0 and (text[j - 1].isalpha()):
            continue
        found.append((start, m.end(), text[j:start], value))
    return found


def strip_annotations(text: str, spots: list[tuple[int, int, str, int]]) -> str:
    out = text
    for start, end, _, _ in sorted(spots, reverse=True):
        out = out[:start] + out[end:]
    return out


def determinable_state(f: Formula, element: str) -> Fraction | None:
    """Oxidation state of *element* in *f* when simple rules fix it, else None."""
    counts = f.counts
    if element not in counts:
        return None
    elements = set(counts)
    if elements == {element}:
        if f.charge == 0:
            return None  # bare element name with an annotation, e.g. Fe(III): not checked
        return Fraction(f.charge, counts[element])
    known: dict[str, int] = {}
    if "F" in elements and element != "F":
        known["F"] = -1
    if "H" in elements and element != "H":
        known["H"] = 1
    for el in elements & ALKALI:
        if el != element:
            known[el] = 1
    for el in elements & ALKALINE:
        if el != element:
            known[el] = 2
    if "O" in elements and element != "O":
        if elements == {"H", "O", element} and counts["H"] == 2 and counts["O"] == 2 and len(elements) == 3:
            return None
        known["O"] = -2
    for el in elements & HALOGEN:
        if el != element and el not in known and "O" not in elements and element not in HALOGEN:
            known[el] = -1
    others = elements - {element}
    if any(el not in known for el in others):
        return None
    total = sum(known[el] * counts[el] for el in others)
    value = Fraction(f.charge - total, counts[element])
    return value
