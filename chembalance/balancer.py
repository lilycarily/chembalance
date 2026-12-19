"""Balancing chemical equations by exact null-space computation.

Method
------
1. Parse the equation into species.
2. Build the composition matrix ``A``: one row per element (plus one row for
   charge if any species is charged), one column per species.  Reactant
   entries are positive, product entries negative.
3. Compute a basis of the null space ``{x : A x = 0}`` with exact rational
   Gaussian elimination.
4. Interpret the dimension of the null space:

   * 0: only the zero solution exists, so the equation cannot be balanced;
   * 1: scale the single basis vector to the smallest positive integers;
   * >1: several independent reactions fit the species.  If every non-negative
     solution uses every species, the solutions are positive combinations of
     independent reactions and the equation is reported as ambiguous.
     Otherwise the species admit no fully positive solution.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction

from .budget import time_limit
from .elements import CHARGE
from .equation import Equation, Term, parse_equation
from .errors import AmbiguousError, UnbalanceableError
from .linalg import nullspace, primitive_integer_vector
from .lp import SimplexLimitError, maximize_margin


@dataclass
class BalanceResult:
    """The balanced equation and the data used to derive it."""

    equation: Equation
    coefficients: list[int]
    rows: list[str]
    matrix: list[list[int]]
    duplicates_merged: list[str] = field(default_factory=list)

    @property
    def reactant_coefficients(self) -> list[int]:
        return self.coefficients[: len(self.equation.reactants)]

    @property
    def product_coefficients(self) -> list[int]:
        return self.coefficients[len(self.equation.reactants):]

    def format_side(self, terms: list[Term], coeffs: list[int]) -> str:
        return " + ".join(
            (str(c) if c != 1 else "") + t.formula.text for t, c in zip(terms, coeffs, strict=True)
        )

    @property
    def balanced(self) -> str:
        """The balanced equation, using the arrow the user wrote."""
        eq = self.equation
        left = self.format_side(eq.reactants, self.reactant_coefficients)
        right = self.format_side(eq.products, self.product_coefficients)
        return f"{left} {eq.arrow} {right}"


def _merge_duplicates(terms: list[Term]) -> tuple[list[Term], list[str]]:
    """Merge identical species repeated on the same side (``H2 + H2``)."""
    seen: dict[object, Term] = {}
    merged: list[Term] = []
    notes: list[str] = []
    for t in terms:
        k = t.formula.key
        if k in seen:
            notes.append(t.formula.text)
            prev = seen[k]
            if prev.given_coefficient is not None or t.given_coefficient is not None:
                prev.given_coefficient = (prev.given_coefficient or 1) + (
                    t.given_coefficient or 1
                )
        else:
            seen[k] = t
            merged.append(t)
    return merged, notes


def build_matrix(eq: Equation) -> tuple[list[str], list[list[int]]]:
    """Build the composition matrix and the row labels (elements, then charge)."""
    species = eq.species
    elements = sorted({el for t in species for el in t.formula.counts})
    rows = list(elements)
    if any(t.formula.charge != 0 for t in species):
        rows.append(CHARGE)
    n_react = len(eq.reactants)
    matrix: list[list[int]] = []
    for row in rows:
        line: list[int] = []
        for j, t in enumerate(species):
            value = t.formula.charge if row == CHARGE else t.formula.counts.get(row, 0)
            line.append(value if j < n_react else -value)
        matrix.append(line)
    return rows, matrix


def has_strictly_positive_solution(basis: list[list[Fraction]], n: int) -> bool:
    """Return True if some linear combination of *basis* is positive in every entry.

    With the ``basis`` vectors as columns of ``B``, this asks whether
    ``B @ lam > 0`` has a solution ``lam``.  It is decided by an exact
    rational simplex LP (see :mod:`chembalance.lp`), whose running time stays
    small for the matrix sizes allowed by the input limits.  Fourier-Motzkin
    elimination was used before, but its number of inequalities can explode
    when the null space has high dimension.
    """
    k = len(basis)
    rows = [[basis[j][i] for j in range(k)] for i in range(n)]
    try:
        return maximize_margin(rows) > 0
    except SimplexLimitError as exc:
        raise AmbiguousError(
            "the coefficients are not unique and whether an all-positive solution "
            f"exists could not be decided within the computation limits ({exc})"
        ) from exc


def _classify_multiple(
    basis: list[list[Fraction]], labels: list[str]
) -> AmbiguousError | UnbalanceableError:
    """Decide between 'ambiguous' and 'cannot balance' when nullity > 1.

    If a strictly positive solution exists, the positive solutions span more
    than one dimension (the set ``B lam > 0`` is open), so there are genuinely
    different balanced equations and the input is ambiguous.  Otherwise no
    solution uses every species with a positive coefficient.
    """
    if not has_strictly_positive_solution(basis, len(labels)):
        return UnbalanceableError(
            "no positive coefficients that use every species conserve all "
            "elements and charge (the species allow "
            f"{len(basis)} independent reactions, none combining to an "
            "all-positive solution)"
        )
    reactions: list[str] = []
    for vec in basis:
        ints = primitive_integer_vector(vec)
        reactions.append(", ".join(f"{c}*{lab}" for c, lab in zip(ints, labels, strict=True)))
    detail = "; ".join(f"({r})" for r in reactions)
    return AmbiguousError(
        f"the species allow {len(basis)} independent balanced reactions, so the "
        f"coefficients are not unique; independent solutions (signed "
        f"coefficients, species order as written): {detail}"
    )


def balance_equation(text: str) -> BalanceResult:
    """Balance the equation in *text* and return a :class:`BalanceResult`.

    Raises a :class:`~chembalance.errors.ChemBalanceError` subclass when the
    input is empty, malformed, too large, ambiguous or unbalanceable.
    """
    with time_limit():
        return _balance_equation(text)


def _balance_equation(text: str) -> BalanceResult:
    eq = parse_equation(text)
    eq.reactants, m1 = _merge_duplicates(eq.reactants)
    eq.products, m2 = _merge_duplicates(eq.products)
    notes = m1 + m2
    rows, matrix = build_matrix(eq)
    n = len(eq.species)
    frac_matrix = [[Fraction(v) for v in row] for row in matrix]
    basis = nullspace(frac_matrix, n)
    labels = [t.formula.text for t in eq.species]

    if len(basis) == 0:
        raise UnbalanceableError(
            "no set of coefficients conserves every element"
            + (" and charge" if CHARGE in rows else "")
        )
    if len(basis) > 1:
        raise _classify_multiple(basis, labels)

    ints = primitive_integer_vector(basis[0])
    if any(c == 0 for c in ints):
        unused = [lab for c, lab in zip(ints, labels, strict=True) if c == 0]
        raise UnbalanceableError(
            "balancing would require coefficient 0 for " + ", ".join(unused)
        )
    if any(c < 0 for c in ints):
        raise UnbalanceableError(
            "no positive coefficients conserve every element"
            + (" and charge" if CHARGE in rows else "")
            + " (a species would have to move to the other side)"
        )
    return BalanceResult(
        equation=eq,
        coefficients=ints,
        rows=rows,
        matrix=matrix,
        duplicates_merged=notes,
    )
