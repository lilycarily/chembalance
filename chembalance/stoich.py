"""Stoichiometry: limiting reagent, excess remaining, theoretical and percent yield.

The equation is balanced first, then amounts of reactants are converted to
moles.  Masses use the standard atomic weights in :mod:`chembalance.elements`.
Volume in millilitres or litres is only accepted for liquid water, using a
density of 1 g/mL (documented limitation).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from decimal import Decimal, InvalidOperation, localcontext

from collections.abc import Sequence

from .balancer import BalanceResult, balance_equation
from .elements import atomic_weight
from .errors import ParseError
from .formula import Formula, parse_formula

#: Largest number of characters in an amount string such as ``12.5g``.
MAX_AMOUNT_LENGTH = 40
_AMOUNT_RE = re.compile(r"^\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*([A-Za-z]*)\s*$")
_UNITS = {
    "mol": "mol", "mole": "mol", "moles": "mol",
    "mmol": "mmol",
    "g": "g", "gram": "g", "grams": "g",
    "kg": "kg", "mg": "mg",
    "ml": "mL", "l": "L",
}


def molar_mass(counts: dict[str, int]) -> Decimal:
    """Molar mass in g/mol of a species with the given element counts."""
    with localcontext() as ctx:
        ctx.prec = 28
        return sum((atomic_weight(el) * n for el, n in counts.items()), Decimal(0))


@dataclass
class Amount:
    """An amount of a species, converted to moles."""

    species: str
    value: Decimal
    unit: str
    moles: Decimal


def parse_amount(species: str, text: str, counts: dict[str, int]) -> Amount:
    """Parse ``AMOUNT`` text such as ``2g`` or ``0.5 mol`` for *species*."""
    if len(text) > MAX_AMOUNT_LENGTH:
        raise ParseError(f"amount for {species} is too long")
    m = _AMOUNT_RE.match(text)
    if not m:
        raise ParseError(f"cannot read amount '{text}' for {species}; use e.g. 2g or 0.5mol")
    number, unit_text = m.group(1), m.group(2)
    unit = _UNITS.get(unit_text.lower()) if unit_text else "mol"
    if unit is None:
        raise ParseError(
            f"unknown unit '{unit_text}' for {species}; use mol, mmol, g, kg, mg, mL or L"
        )
    try:
        value = Decimal(number)
    except InvalidOperation as exc:  # pragma: no cover - regex prevents this
        raise ParseError(f"cannot read amount '{text}' for {species}") from exc
    if not value.is_finite() or value <= 0:
        raise ParseError(f"amount for {species} must be a positive number")
    if value > Decimal("1e12") or value < Decimal("1e-12"):
        raise ParseError(f"amount for {species} is outside the supported range 1e-12 to 1e12")
    mass = molar_mass(counts)
    if mass == 0 and unit not in ("mol", "mmol"):
        raise ParseError(
            f"{species} has no mass, so it can only be given in mol or mmol, not {unit}"
        )
    if unit == "mol":
        moles = value
    elif unit == "mmol":
        moles = value / 1000
    elif unit == "g":
        moles = value / mass
    elif unit == "kg":
        moles = value * 1000 / mass
    elif unit == "mg":
        moles = value / 1000 / mass
    else:
        if sorted(counts.items()) != [("H", 2), ("O", 1)]:
            raise ParseError(
                f"volume units are only supported for liquid water (H2O), not {species}"
            )
        grams = value if unit == "mL" else value * 1000
        moles = grams / mass
    return Amount(species=species, value=value, unit=unit, moles=moles)


@dataclass
class ReactantInfo:
    """Per-reactant stoichiometry results."""

    formula: str
    coefficient: int
    given: Amount | None
    moles_available: Decimal | None
    extent: Decimal | None
    limiting: bool = False
    leftover_moles: Decimal | None = None
    leftover_grams: Decimal | None = None


@dataclass
class ProductInfo:
    """Per-product theoretical yield."""

    formula: str
    coefficient: int
    moles: Decimal
    grams: Decimal


@dataclass
class StoichResult:
    """Result of a stoichiometry calculation."""

    balance: BalanceResult
    reactants: list[ReactantInfo]
    products: list[ProductInfo]
    limiting: list[str]
    extent: Decimal
    target: str | None = None
    actual: Amount | None = None
    percent_yield: Decimal | None = None
    notes: list[str] = field(default_factory=list)


def _match_species(name: str, candidates: Sequence[tuple[str, Formula]]) -> int:
    """Find *name* among species by exact text, then by composition and charge."""
    for i, (text, _) in enumerate(candidates):
        if text == name:
            return i
    try:
        wanted = parse_formula(name)
    except Exception as exc:
        raise ParseError(f"unknown species '{name}' in amounts") from exc
    hits = [i for i, (_, f) in enumerate(candidates) if f.key == wanted.key]
    if len(hits) == 1:
        return hits[0]
    raise ParseError(f"species '{name}' is not among the species of the equation")


def compute(
    equation: str,
    amounts: dict[str, str],
    target: str | None = None,
    actual: str | None = None,
) -> StoichResult:
    """Balance *equation* and compute limiting reagent and yields.

    *amounts* maps reactant text to an amount string.  Reactants without an
    amount are treated as present in excess.  At least one amount is required.
    """
    balance = balance_equation(equation)
    eq = balance.equation
    if not amounts:
        raise ParseError("give at least one reactant amount with --amount SPECIES=AMOUNT")

    reactant_candidates = [(t.formula.text, t.formula) for t in eq.reactants]
    given: dict[int, Amount] = {}
    for name, text in amounts.items():
        idx = _match_species(name, reactant_candidates)
        if idx in given:
            raise ParseError(f"amount for {eq.reactants[idx].formula.text} given twice")
        given[idx] = parse_amount(
            eq.reactants[idx].formula.text, text, eq.reactants[idx].formula.counts
        )

    infos: list[ReactantInfo] = []
    for i, t in enumerate(eq.reactants):
        coeff = balance.reactant_coefficients[i]
        amt = given.get(i)
        extent = (amt.moles / coeff) if amt is not None else None
        infos.append(
            ReactantInfo(
                formula=t.formula.text,
                coefficient=coeff,
                given=amt,
                moles_available=amt.moles if amt else None,
                extent=extent,
            )
        )
    extents = [info.extent for info in infos if info.extent is not None]
    extent = min(extents)
    limiting = []
    for info in infos:
        if info.extent is not None and info.extent == extent:
            info.limiting = True
            limiting.append(info.formula)
        if info.moles_available is not None:
            left = info.moles_available - extent * info.coefficient
            # Decimal rounding can leave a tiny residue (e.g. 1E-28 mol) for the
            # limiting reagent; treat anything negligible compared with the
            # available amount, and any negative residue, as fully consumed.
            if info.limiting or left < 0 or abs(left) <= info.moles_available * Decimal("1e-12"):
                left = Decimal(0)
            info.leftover_moles = left
            info.leftover_grams = left * molar_mass(
                parse_formula(info.formula).counts
            )

    products: list[ProductInfo] = []
    for i, t in enumerate(eq.products):
        coeff = balance.product_coefficients[i]
        moles = extent * coeff
        products.append(
            ProductInfo(
                formula=t.formula.text,
                coefficient=coeff,
                moles=moles,
                grams=moles * molar_mass(t.formula.counts),
            )
        )

    result = StoichResult(
        balance=balance,
        reactants=infos,
        products=products,
        limiting=limiting,
        extent=extent,
    )
    from .equation import REVERSIBLE_ARROWS

    if eq.arrow in REVERSIBLE_ARROWS:
        result.notes.append(
            "reversible reaction: the theoretical yield assumes the reaction goes to completion"
        )
    unspecified = [info.formula for info in infos if info.given is None]
    if unspecified:
        result.notes.append("assumed in excess: " + ", ".join(unspecified))

    if actual is not None and target is None:
        if len(products) == 1:
            target = products[0].formula
        else:
            raise ParseError("--actual needs --target when there is more than one product")
    if target is not None:
        idx = _match_species(target, [(t.formula.text, t.formula) for t in eq.products])
        result.target = products[idx].formula
        if actual is not None:
            counts = eq.products[idx].formula.counts
            result.actual = parse_amount(products[idx].formula, actual, counts)
            result.percent_yield = result.actual.moles / products[idx].moles * 100
    elif actual is None:
        pass
    return result
