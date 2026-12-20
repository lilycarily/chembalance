"""Exact linear algebra over the rationals for balancing equations.

All arithmetic uses :class:`fractions.Fraction`, so there is no rounding.
The only operation needed is the null space of the composition matrix.
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd, lcm
from .budget import check_deadline

Matrix = list[list[Fraction]]


def rref(matrix: Matrix) -> tuple[Matrix, list[int]]:
    """Return the reduced row echelon form of *matrix* and its pivot columns.

    The input is not modified.
    """
    m = [row[:] for row in matrix]
    if not m:
        return m, []
    rows, cols = len(m), len(m[0])
    pivots: list[int] = []
    r = 0
    for c in range(cols):
        check_deadline()
        pivot = next((i for i in range(r, rows) if m[i][c] != 0), None)
        if pivot is None:
            continue
        m[r], m[pivot] = m[pivot], m[r]
        scale = m[r][c]
        m[r] = [v / scale for v in m[r]]
        for i in range(rows):
            if i != r and m[i][c] != 0:
                factor = m[i][c]
                m[i] = [a - factor * b for a, b in zip(m[i], m[r], strict=True)]
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return m, pivots


def nullspace(matrix: Matrix, n_cols: int) -> list[list[Fraction]]:
    """Return a basis of ``{x : matrix * x = 0}`` as a list of vectors.

    *n_cols* is the number of columns (needed when *matrix* has no rows).
    Free variables are set to 1 in turn, which gives a basis in which every
    vector has a 1 in its own free column and 0 in the other free columns.
    """
    reduced, pivots = rref(matrix)
    pivot_set = set(pivots)
    free = [c for c in range(n_cols) if c not in pivot_set]
    basis: list[list[Fraction]] = []
    for f in free:
        vec = [Fraction(0)] * n_cols
        vec[f] = Fraction(1)
        for row_index, p in enumerate(pivots):
            vec[p] = -reduced[row_index][f]
        basis.append(vec)
    return basis


def primitive_integer_vector(vec: list[Fraction]) -> list[int]:
    """Scale a rational vector to integers with gcd 1 and first nonzero > 0."""
    denom = 1
    for v in vec:
        denom = lcm(denom, v.denominator)
    ints: list[int] = [int(v * denom) for v in vec]
    g = 0
    for value in ints:
        g = gcd(g, abs(value))
    if g > 1:
        ints = [v // g for v in ints]
    for sign_check in ints:
        if sign_check != 0:
            if sign_check < 0:
                ints = [-x for x in ints]
            break
    return ints
