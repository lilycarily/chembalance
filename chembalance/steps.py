"""Human-readable derivation of a balanced equation (``--steps``)."""

from __future__ import annotations

from fractions import Fraction

from .balancer import BalanceResult
from .elements import CHARGE
from .linalg import rref


def _var(i: int) -> str:
    return f"x{i + 1}"


def _fmt_fraction(v: Fraction) -> str:
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"


def _linear_combination(coeffs: list[int], variables: list[str]) -> str:
    parts: list[str] = []
    for c, v in zip(coeffs, variables, strict=True):
        if c == 0:
            continue
        mag = abs(c)
        term = v if mag == 1 else f"{mag}{v}"
        if not parts:
            parts.append(term if c > 0 else f"-{term}")
        else:
            parts.append((" + " if c > 0 else " - ") + term)
    return "".join(parts) if parts else "0"


def explain(result: BalanceResult) -> str:
    """Return a multi-line explanation of how *result* was derived."""
    eq = result.equation
    species = eq.species
    n_react = len(eq.reactants)
    lines: list[str] = []

    lines.append("1. Parsed species")
    for i, t in enumerate(species):
        side = "reactant" if i < n_react else "product "
        atoms = ", ".join(f"{el}: {n}" for el, n in sorted(t.formula.counts.items()))
        if t.formula.is_electron:
            atoms = "no atoms"
        charge = f", charge: {t.formula.charge:+d}" if t.formula.charge else ""
        lines.append(f"   {_var(i)}: {t.formula.text:<14} ({side}; {atoms}{charge})")
    if result.duplicates_merged:
        lines.append(
            "   note: repeated species on the same side were merged: "
            + ", ".join(result.duplicates_merged)
        )

    lines.append("")
    lines.append("2. Conservation equations (reactants = products)")
    variables = [_var(i) for i in range(len(species))]
    for row_name, row in zip(result.rows, result.matrix, strict=True):
        left = _linear_combination(
            [row[j] if j < n_react else 0 for j in range(len(species))], variables
        )
        right = _linear_combination(
            [-row[j] if j >= n_react else 0 for j in range(len(species))], variables
        )
        label = "charge" if row_name == CHARGE else row_name
        lines.append(f"   {label:<6} {left} = {right}")

    lines.append("")
    lines.append("3. Matrix form A x = 0 (reactants positive, products negative)")
    header = "   " + " " * 7 + "".join(f"{v:>6}" for v in variables)
    lines.append(header)
    for row_name, row in zip(result.rows, result.matrix, strict=True):
        lines.append(f"   {row_name:<7}" + "".join(f"{v:>6}" for v in row))

    reduced, pivots = rref([[Fraction(v) for v in row] for row in result.matrix])
    lines.append("")
    lines.append("4. Reduced row echelon form (exact fractions)")
    lines.append(header)
    for row_name_index, reduced_row in enumerate(reduced):
        if all(v == 0 for v in reduced_row):
            continue
        lines.append(
            f"   {'r' + str(row_name_index + 1):<7}"
            + "".join(f"{_fmt_fraction(v):>6}" for v in reduced_row)
        )
    free = [variables[c] for c in range(len(species)) if c not in pivots]
    lines.append(
        f"   pivot columns: {', '.join(variables[c] for c in pivots)}; "
        f"free variables: {', '.join(free)}"
    )

    lines.append("")
    lines.append("5. Null space")
    lines.append(
        "   There is exactly one free variable, so all solutions are multiples of one vector."
    )
    solution: list[Fraction] = [Fraction(c) for c in result.coefficients]
    # Express the primitive solution relative to the free variable.
    free_col = [c for c in range(len(species)) if c not in pivots][0]
    scale = solution[free_col]
    vec = ", ".join(_fmt_fraction(c / scale) for c in solution)
    lines.append(f"   Setting {variables[free_col]} = 1 gives x = ({vec})")

    lines.append("")
    lines.append("6. Smallest positive integers")
    lines.append(
        "   Multiply by the least common multiple of the denominators and divide by the "
        "greatest common divisor:"
    )
    lines.append(
        "   " + ", ".join(f"{v} = {c}" for v, c in zip(variables, result.coefficients, strict=True))
    )
    lines.append("")
    lines.append(f"7. Balanced equation: {result.balanced}")
    lines.append("")
    lines.append("Check (atoms and charge on each side)")
    for row_name, row in zip(result.rows, result.matrix, strict=True):
        left_total = sum(row[j] * result.coefficients[j] for j in range(n_react))
        right_total = -sum(row[j] * result.coefficients[j] for j in range(n_react, len(species)))
        lines.append(f"   {row_name:<7} left {left_total:>4}   right {right_total:>4}")
    if result.notes:
        lines.append("")
        lines.append("Notes")
        for note in result.notes:
            lines.append(f"   {note}")
    return "\n".join(lines)
