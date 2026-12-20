"""Exact linear programming over the rationals (simplex method).

The balancer needs to know whether a system ``B @ lam > 0`` has a solution.
That is decided by the LP

    maximise t   subject to   B @ lam >= t,   t <= 1.

The optimum is positive exactly when a strictly positive combination exists.
An exact :class:`~fractions.Fraction` simplex with Bland's rule is used instead
of Fourier-Motzkin elimination, whose number of inequalities can grow doubly
exponentially.
"""

from __future__ import annotations

from fractions import Fraction
from .budget import check_deadline

#: Hard cap on simplex pivots; exceeding it raises :class:`SimplexLimitError`.
MAX_PIVOTS = 20_000


class SimplexLimitError(Exception):
    """Raised when the simplex iteration cap is exceeded or the LP misbehaves."""


def maximize_margin(rows: list[list[Fraction]]) -> Fraction:
    """Maximise ``t`` subject to ``row . lam >= t`` for each row and ``t <= 1``.

    *rows* are the rows of ``B``.  ``lam`` is unrestricted in sign.
    Returns the optimal ``t``, which is always in ``[0, 1]`` because
    ``lam = 0, t = 0`` is feasible.
    """
    n = len(rows)
    if n == 0:
        return Fraction(1)
    k = len(rows[0])

    # Structural columns: p_0..p_{k-1}, q_0..q_{k-1} (lam = p - q), then t.
    t_col = 2 * k
    n_struct = 2 * k + 1
    n_con = n + 1  # n margin rows plus the row t + slack = 1
    width = n_struct + n_con + 1  # + slack columns + rhs

    # Row i (i < n):  -row.p + row.q + t + s_i = 0
    # Row n:         t + s_n = 1
    tableau: list[list[Fraction]] = []
    for row in rows:
        line = [Fraction(0)] * width
        for j in range(k):
            line[j] = -row[j]
            line[k + j] = row[j]
        line[t_col] = Fraction(1)
        tableau.append(line)
    last = [Fraction(0)] * width
    last[t_col] = Fraction(1)
    last[-1] = Fraction(1)
    tableau.append(last)
    basis: list[int] = []
    for i in range(n_con):
        tableau[i][n_struct + i] = Fraction(1)
        basis.append(n_struct + i)

    # Objective: maximise t.  obj holds the reduced costs of -t (minimisation form).
    obj = [Fraction(0)] * width
    obj[t_col] = Fraction(-1)
    for r, b in enumerate(basis):
        if obj[b] != 0:
            f = obj[b]
            obj = [a - f * v for a, v in zip(obj, tableau[r], strict=True)]

    pivots = 0
    total_cols = n_struct + n_con
    while True:
        check_deadline()
        entering = next((c for c in range(total_cols) if obj[c] < 0), None)
        if entering is None:
            break
        best: tuple[Fraction, int, int] | None = None
        for r in range(n_con):
            if tableau[r][entering] > 0:
                cand = (tableau[r][-1] / tableau[r][entering], basis[r], r)
                if best is None or cand < best:
                    best = cand
        if best is None:
            raise SimplexLimitError("LP is unbounded")
        r = best[2]
        pivots += 1
        if pivots > MAX_PIVOTS:
            raise SimplexLimitError("simplex pivot limit exceeded")
        p = tableau[r][entering]
        tableau[r] = [v / p for v in tableau[r]]
        for i in range(n_con):
            if i != r and tableau[i][entering] != 0:
                f = tableau[i][entering]
                tableau[i] = [a - f * b for a, b in zip(tableau[i], tableau[r], strict=True)]
        basis[r] = entering
        f = obj[entering]
        if f != 0:
            obj = [a - f * v for a, v in zip(obj, tableau[r], strict=True)]
    # The objective row accumulates the current value of t in its rhs.
    return obj[-1]
