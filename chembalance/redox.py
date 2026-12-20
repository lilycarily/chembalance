"""Oxidation-state pairing used only for otherwise ambiguous redox equations.

Some redox equations are not fixed by atom and charge balance alone, because
the species also allow a second, independent balanced reaction (for example
the decomposition of hydrogen peroxide alongside its redox reaction with
permanganate).  Textbook answers pick the solution in which each species plays
one role: every atom of an element that changes oxidation state is accounted
for by one partner.

The rule here is deliberately narrow.  It is tried only when atom and charge
balance leave the coefficients ambiguous and the catalyst rule does not apply.
It gives up (returns None) unless:

* every species has oxidation states that follow from simple rules, with at
  most one element per species left unknown;
* for every element, the oxidation states that occur on only one side come in
  the same number on both sides, each in exactly one species, and pairing them
  in increasing order gives at least one oxidation and one reduction;
* adding "atoms of the element in the left species of a pair = atoms of the
  element in its right partner" for every pair leaves exactly one independent
  solution, and that solution is positive and uses every species.
"""

from __future__ import annotations

from fractions import Fraction

from .formula import Formula

ALKALI = {"Li", "Na", "K", "Rb", "Cs", "Fr"}
ALKALINE = {"Be", "Mg", "Ca", "Sr", "Ba", "Ra"}


#: Oxyanion groups treated as a unit: central atom -> (O per group, oxidation state, group charge).
OXYANIONS = {"S": (4, 6, -2), "N": (3, 5, -1), "P": (4, 5, -3), "C": (3, 4, -2)}


def _oxyanion_states(
    f: Formula, known: dict[str, int], unknown: list[str]
) -> dict[str, Fraction] | None:
    """Two unknown elements, one of them the centre of an oxyanion group.

    Only used when the plain rules leave exactly two elements unknown, so
    species that were already assigned keep their oxidation states.  The
    oxyanion centre (S, N, P or C) must account for all oxygen atoms as whole
    SO4, NO3, PO4 or CO3 groups; the other element is then solved from charge
    balance.  Returns None unless exactly one reading fits and gives a whole
    number for the other element.
    """
    counts = f.counts
    if "O" not in known or known["O"] != -2 or f.charge != 0:
        return None
    if any(sep in f.text for sep in "·•⋅∙*"):
        return None  # hydrates: oxygen may belong to water
    centres = [el for el in unknown if el in OXYANIONS]
    fits = []
    for c in centres:
        per_group, state, charge = OXYANIONS[c]
        if counts["O"] == per_group * counts[c]:
            fits.append(c)
    if len(centres) != 1 or len(fits) != 1:
        return None
    centre = fits[0]
    other = [el for el in unknown if el != centre][0]
    _, state, group_charge = OXYANIONS[centre]
    rest = sum(known[k] * counts[k] for k in known if k != "O")
    value = Fraction(f.charge - rest - group_charge * counts[centre], counts[other])
    if value.denominator != 1 or not -4 <= value <= 8:
        return None
    result: dict[str, Fraction] = {k: Fraction(v) for k, v in known.items()}
    result[centre] = Fraction(state)
    result[other] = value
    return result


def oxidation_states(f: Formula) -> dict[str, Fraction] | None:
    """Oxidation state of each element in *f*, or None if not clear-cut."""
    if f.is_electron or not f.counts:
        return None
    counts = f.counts
    q = f.charge
    elements = set(counts)
    if len(elements) == 1:
        el = next(iter(elements))
        return {el: Fraction(q, counts[el])}
    known: dict[str, int] = {}
    if "F" in elements:
        known["F"] = -1
    if "H" in elements:
        if (
            elements & (ALKALI | ALKALINE | {"B", "Al", "Si"})
            and "O" not in elements
            and "F" not in elements
        ):
            known["H"] = -1
        else:
            known["H"] = 1
    for el in elements & ALKALI:
        known[el] = 1
    for el in elements & ALKALINE:
        known[el] = 2
    if "O" in elements:
        if "F" in elements:
            if elements - {"O", "F"}:
                return None
        elif elements == {"H", "O"} and counts["H"] == 2 and counts["O"] == 2:
            known["O"] = -1  # hydrogen peroxide
        elif elements <= (ALKALI | ALKALINE | {"O"}) and counts["O"] == 2:
            known["O"] = -1  # ionic peroxides
        elif elements <= (ALKALI | ALKALINE | {"O"}) and counts["O"] * 2 == sum(
            counts[e] * (2 if e in ALKALINE else 1) for e in elements - {"O"}
        ):
            return None  # superoxides: fractional oxidation state
        else:
            known["O"] = -2
    unknown = [el for el in elements if el not in known]
    total_known = sum(known[k] * counts[k] for k in known)
    if len(unknown) == 2:
        return _oxyanion_states(f, known, unknown)
    if len(unknown) == 1:
        el = unknown[0]
        result: dict[str, Fraction] = {k: Fraction(v) for k, v in known.items()}
        result[el] = Fraction(q - total_known, counts[el])
        return result
    if not unknown and q - total_known == 0:
        return {k: Fraction(v) for k, v in known.items()}
    return None


def _fmt(x: Fraction) -> str:
    if x.denominator == 1:
        s = str(x.numerator)
    else:
        s = f"{x.numerator}/{x.denominator}"
    return ("+" + s) if x > 0 else s


class Pair:
    """One oxidation-state pair: element atoms move from left species to right species."""

    def __init__(
        self, element: str, left: int, left_ox: Fraction, right: int, right_ox: Fraction
    ) -> None:
        self.element = element
        self.left = left
        self.left_ox = left_ox
        self.right = right
        self.right_ox = right_ox

    @property
    def change(self) -> Fraction:
        return self.right_ox - self.left_ox


def find_pairs(species: list, n_react: int) -> list[Pair] | None:
    states = [oxidation_states(t.formula) for t in species]
    if any(s is None for s in states):
        return None
    elements = sorted({el for s in states for el in s})
    pairs: list[Pair] = []
    for el in elements:
        left: dict[Fraction, list[int]] = {}
        right: dict[Fraction, list[int]] = {}
        for i, s in enumerate(states):
            if el in s:
                (left if i < n_react else right).setdefault(s[el], []).append(i)
        changed_left = sorted(v for v in left if v not in right)
        changed_right = sorted(v for v in right if v not in left)
        if not changed_left and not changed_right:
            continue
        if not changed_left or len(changed_left) != len(changed_right):
            return None
        if any(len(left[v]) != 1 for v in changed_left):
            return None
        if any(len(right[v]) != 1 for v in changed_right):
            return None
        for a, b in zip(changed_left, changed_right, strict=True):
            pairs.append(Pair(el, left[a][0], a, right[b][0], b))
    if not pairs:
        return None
    if not any(p.change > 0 for p in pairs) or not any(p.change < 0 for p in pairs):
        return None
    return pairs


def describe_pairs(pairs: list[Pair], species: list) -> str:
    parts = []
    for p in pairs:
        parts.append(
            f"{p.element} in {species[p.left].formula.text} ({_fmt(p.left_ox)}) -> "
            f"{species[p.right].formula.text} ({_fmt(p.right_ox)})"
        )
    return "; ".join(parts)
