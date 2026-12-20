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


def _join_names(names: list[str]) -> str:
    if len(names) <= 1:
        return "".join(names)
    return ", ".join(names[:-1]) + " and " + names[-1]


def _redox_steps(result: BalanceResult, lines: list[str], free: list[str]) -> None:
    """Steps 5-7 for an equation resolved by oxidation-state pairing."""
    pairs = result.redox_pairs
    assert pairs is not None
    eq = result.equation
    species = eq.species
    variables = [_var(i) for i in range(len(species))]

    lines.append("")
    lines.append("5. Null space")
    lines.append(
        f"   The system has {len(free)} free variables ({', '.join(free)}), so atom and charge "
        "balance alone do not fix the coefficients."
    )
    lines.append(
        "   Oxidation-state pairing adds one condition per pair, assuming each species "
        "plays one role:"
    )
    extra: list[list[Fraction]] = [[Fraction(v) for v in row] for row in result.matrix]
    for p in pairs:
        left_n = species[p.left].formula.counts[p.element]
        right_n = species[p.right].formula.counts[p.element]
        lhs = _linear_combination(
            [left_n if j == p.left else 0 for j in range(len(species))], variables
        )
        rhs = _linear_combination(
            [right_n if j == p.right else 0 for j in range(len(species))], variables
        )
        lines.append(
            f"   {p.element} in {species[p.left].formula.text} ({_ox(p.left_ox)}) -> "
            f"{species[p.right].formula.text} ({_ox(p.right_ox)}): {lhs} = {rhs}"
        )
        row = [Fraction(0)] * len(species)
        row[p.left] += left_n
        row[p.right] -= right_n
        extra.append(row)
    _, pivots = rref(extra)
    new_free = [variables[c] for c in range(len(species)) if c not in pivots]
    lines.append(
        f"   With these conditions there is exactly one free variable"
        f"{(' (' + new_free[0] + ')') if len(new_free) == 1 else ''}, so all solutions are "
        "multiples of one vector."
    )
    solution = [Fraction(c) for c in result.coefficients]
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
    n_react = len(eq.reactants)
    for row_name, row in zip(result.rows, result.matrix, strict=True):
        left_total = sum(row[j] * result.coefficients[j] for j in range(n_react))
        right_total = -sum(row[j] * result.coefficients[j] for j in range(n_react, len(species)))
        lines.append(f"   {row_name:<7} left {left_total:>4}   right {right_total:>4}")
    if result.notes:
        lines.append("")
        lines.append("Notes")
        for note in result.notes:
            lines.append(f"   {note}")


def _ox(x: Fraction) -> str:
    s = str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"
    return ("+" + s) if x > 0 else s


def _catalyst_steps(result: BalanceResult, lines: list[str], free: list[str]) -> None:
    """Steps 5-7 for an equation balanced by setting catalysts aside."""
    sub = result.catalyst_sub
    assert sub is not None
    eq = result.equation
    species = eq.species
    n_react = len(eq.reactants)
    names = [name for name, _ in result.catalysts]
    plural = len(names) > 1

    lines.append("")
    lines.append("5. Null space")
    lines.append(
        f"   The full system has {len(free)} free variables ({', '.join(free)}), so the "
        "coefficients are not unique."
    )
    lines.append(
        f"   {_join_names(names)} {'appear' if plural else 'appears'} identically on both sides "
        f"and {'were' if plural else 'was'} set aside as "
        f"{'catalysts' if plural else 'a catalyst'}."
    )
    sub_species = sub.equation.species
    _, sub_pivots = rref([[Fraction(v) for v in row] for row in sub.matrix])
    sub_free = [c for c in range(len(sub_species)) if c not in sub_pivots]
    lines.append(
        f"   The remaining system, {_side(sub.equation.reactants)} {sub.equation.arrow} "
        f"{_side(sub.equation.products)}, has exactly one free variable, so all its solutions "
        "are multiples of one vector."
    )
    solution = [Fraction(c) for c in sub.coefficients]
    free_col = sub_free[0]
    scale = solution[free_col]
    vec = ", ".join(_fmt_fraction(c / scale) for c in solution)
    sub_vars = [_var(i) for i in range(len(sub_species))]
    lines.append(
        "   Species in the remaining system, in order: "
        + ", ".join(f"{v} = {t.formula.text}" for v, t in zip(sub_vars, sub_species, strict=True))
    )
    lines.append(f"   Setting {sub_vars[free_col]} = 1 gives x = ({vec})")

    lines.append("")
    lines.append("6. Smallest positive integers")
    lines.append(
        "   Multiply by the least common multiple of the denominators and divide by the "
        "greatest common divisor:"
    )
    lines.append(
        "   " + ", ".join(f"{v} = {c}" for v, c in zip(sub_vars, sub.coefficients, strict=True))
    )
    for name, coeff in result.catalysts:
        how = "coefficient 1" if coeff == 1 else f"the written coefficient {coeff}"
        lines.append(f"   The catalyst {name} is put back on both sides with {how}.")
    lines.append(
        "   For the full equation: "
        + ", ".join(f"{v} = {c}" for v, c in zip([_var(i) for i in range(len(species))], result.coefficients, strict=True))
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


def _side(terms: list) -> str:  # type: ignore[type-arg]
    return " + ".join(
        (str(t.given_coefficient) if t.given_coefficient not in (None, 1) else "") + t.formula.text
        for t in terms
    )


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

    if result.catalyst_sub is not None:
        _catalyst_steps(result, lines, free)
        return "\n".join(lines)
    if result.redox_pairs is not None:
        _redox_steps(result, lines, free)
        return "\n".join(lines)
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
