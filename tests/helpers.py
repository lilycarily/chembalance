"""Shared helpers: an independent conservation checker for balanced equations."""

from __future__ import annotations

import re

from chembalance.equation import find_arrows
from chembalance.formula import parse_formula

_TERM_SPLIT = re.compile(r"\s\+\s")


def side_totals(side: str) -> tuple[dict[str, int], int]:
    """Sum atoms and charge over one side of a *balanced* equation.

    Terms are separated by ``' + '`` (spaces around the plus), which the
    balancer always prints, so charge signs glued to formulas are not split.
    """
    atoms: dict[str, int] = {}
    charge = 0
    for term in _TERM_SPLIT.split(side.strip()):
        term = term.strip()
        m = re.match(r"^(\d+)\s*(.*)$", term)
        coeff, formula = (int(m.group(1)), m.group(2)) if m else (1, term)
        f = parse_formula(formula)
        for el, n in f.counts.items():
            atoms[el] = atoms.get(el, 0) + coeff * n
        charge += coeff * f.charge
    return atoms, charge


def is_conserved(balanced: str) -> bool:
    """True if both sides of *balanced* have the same atoms and charge."""
    arrows = find_arrows(balanced)
    assert len(arrows) == 1, balanced
    at, arrow = arrows[0]
    left = side_totals(balanced[:at])
    right = side_totals(balanced[at + len(arrow):])
    return left == right


def coefficients(balanced: str) -> list[int]:
    """Return the coefficients of all terms, in order."""
    arrows = find_arrows(balanced)
    at, arrow = arrows[0]
    out = []
    for side in (balanced[:at], balanced[at + len(arrow):]):
        for term in _TERM_SPLIT.split(side.strip()):
            m = re.match(r"^(\d+)\s*", term.strip())
            out.append(int(m.group(1)) if m else 1)
    return out
