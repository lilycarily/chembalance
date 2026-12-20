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

from .budget import check_deadline
from .budget import time_limit
import copy
import itertools
import re

from .elements import CHARGE, ELEMENTS
from .equation import Equation, Term, parse_equation
from .formula import Formula, parse_formula
from .roman import determinable_state, find_annotations, strip_annotations
from .redox import Pair, describe_pairs, find_pairs
from .errors import AmbiguousError, ChemBalanceError, UnbalanceableError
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
    notes: list[str] = field(default_factory=list)
    given_coefficients_replaced: bool = False
    original_balanced: bool | None = None
    #: For catalyst equations: the result for the remaining system without the catalysts.
    catalyst_sub: BalanceResult | None = None
    #: For catalyst equations: ``(name, coefficient)`` of each catalyst put back.
    catalysts: list[tuple[str, int]] = field(default_factory=list)
    #: For equations resolved by oxidation-state pairing: the pairs used.
    redox_pairs: list[Pair] | None = None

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


def _try_catalysts(eq: Equation) -> BalanceResult | None:
    """Balance an ambiguous equation by setting aside species unchanged on both sides.

    Only called when the equation is not uniquely balanceable.  Species that
    appear on both sides (same formula and charge) are removed, the rest is
    balanced, and if that rest has a unique solution the removed species are
    put back with coefficient 1 on both sides (or the user's coefficient if it
    is written and equal on both sides).  Returns None if this does not give a
    unique answer, so the caller keeps the original Ambiguous error.
    """
    left_keys = {t.formula.key for t in eq.reactants}
    right_keys = {t.formula.key for t in eq.products}
    shared = left_keys & right_keys
    if not shared:
        return None
    removed_left = [t for t in eq.reactants if t.formula.key in shared]
    removed_right = [t for t in eq.products if t.formula.key in shared]
    rest_left = [t for t in eq.reactants if t.formula.key not in shared]
    rest_right = [t for t in eq.products if t.formula.key not in shared]
    if not rest_left or not rest_right:
        return None

    coefficients: dict[object, int] = {}
    for key in shared:
        given_l = {t.given_coefficient for t in removed_left if t.formula.key == key}
        given_r = {t.given_coefficient for t in removed_right if t.formula.key == key}
        if given_l == {None} and given_r == {None}:
            coefficients[key] = 1
        elif None in given_l or None in given_r or len(given_l) != 1 or given_l != given_r:
            return None
        else:
            coefficients[key] = next(iter(given_l))  # type: ignore[arg-type]

    reduced = Equation(
        text=eq.text, arrow=eq.arrow,
        reactants=copy.deepcopy(rest_left), products=copy.deepcopy(rest_right),
    )
    try:
        sub = _solve(reduced)
    except ChemBalanceError:
        return None
    if any("catalyst" in n for n in sub.notes):
        return None

    # Rebuild the full species lists in the original order.
    # deepcopy broke identity; map by position instead.
    rest_left_iter = iter(sub.reactant_coefficients)
    rest_right_iter = iter(sub.product_coefficients)
    new_left: list[int] = []
    for t in eq.reactants:
        new_left.append(coefficients[t.formula.key] if t.formula.key in shared else next(rest_left_iter))
    new_right: list[int] = []
    for t in eq.products:
        new_right.append(coefficients[t.formula.key] if t.formula.key in shared else next(rest_right_iter))

    rows, matrix = build_matrix(eq)
    result = BalanceResult(
        equation=eq,
        coefficients=new_left + new_right,
        rows=rows,
        matrix=matrix,
        duplicates_merged=list(sub.duplicates_merged),
        notes=[n for n in sub.notes if not n.startswith("reversible reaction")],
    )
    names: list[str] = []
    for t in removed_left:
        if t.formula.text not in names:
            names.append(t.formula.text)
    result.catalyst_sub = sub
    result.catalysts = [(name, coefficients[next(
        t.formula.key for t in removed_left if t.formula.text == name)]) for name in names]
    for name in names:
        result.notes.append(
            f"{name} appears on both sides unchanged (acting as a catalyst)"
        )
    _add_identity_note(result)
    _add_banana_note(result)
    _add_reversible_note(result)
    return result


def _try_redox_pairs(
    eq: Equation, frac_matrix: list[list[Fraction]], free: int
) -> tuple[list[int], list[Pair]] | None:
    """Resolve an ambiguous equation by pairing oxidation states, or return None.

    See :mod:`chembalance.redox` for the conditions.  Only a unique, positive
    solution that uses every species is accepted.
    """
    species = eq.species
    pairs = find_pairs(species, len(eq.reactants))
    if pairs is None:
        return None
    m = [list(row) for row in frac_matrix]
    for p in pairs:
        row = [Fraction(0)] * len(species)
        row[p.left] += species[p.left].formula.counts[p.element]
        row[p.right] -= species[p.right].formula.counts[p.element]
        m.append(row)
    basis = nullspace(m, len(species))
    if len(basis) != 1:
        return None
    ints = primitive_integer_vector(basis[0])
    if all(c < 0 for c in ints):
        ints = [-c for c in ints]
    if any(c <= 0 for c in ints):
        return None
    return ints, pairs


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
        try:
            return _balance_with_alternatives(text)
        except ChemBalanceError as first_error:
            result = _try_roman_annotations(text, first_error)
            if result is None:
                raise
            return result


def _try_roman_annotations(text: str, first_error: ChemBalanceError) -> BalanceResult | None:
    """Retry a failed equation reading ``(III)``-style groups as oxidation states.

    See :mod:`chembalance.roman`.  Returns None to keep the original error.
    """
    from .errors import ParseError

    try:
        eq = parse_equation(text)
    except ChemBalanceError:
        eq = None
    replacements: dict[str, str] = {}
    checks: list[tuple[str, str, int, int]] = []
    if eq is not None:
        candidates = [(t.formula.text, t.position) for t in eq.species]
    else:
        candidates = [(m.group(0), m.start()) for m in re.finditer(r"[^\s+=]+", text)]
    for species_text, position in candidates:
        spots = find_annotations(species_text)
        if not spots:
            continue
        stripped = strip_annotations(species_text, spots)
        replacements[species_text] = stripped
        for start, _, element, value in spots:
            checks.append((stripped, element, value, position + start))
    if not replacements:
        return None
    for stripped, element, value, position in checks:
        try:
            formula = parse_formula(stripped)
        except ChemBalanceError:
            return None
        state = determinable_state(formula, element)
        if state is not None and state != value:
            shown = str(state.numerator) if state.denominator == 1 else f"{state.numerator}/{state.denominator}"
            raise ParseError(
                f"the oxidation state ({_roman(value)}) written for {element} does not match "
                f"{stripped}, where {element} is {_signed(shown)}; if the parentheses are "
                "a group of atoms rather than an oxidation state, rewrite it without parentheses",
                position,
            )
    new_text = text
    for species_text, stripped in sorted(replacements.items(), key=lambda kv: -len(kv[0])):
        new_text = new_text.replace(species_text, stripped)
    try:
        result = _balance_with_alternatives(new_text)
    except ChemBalanceError:
        return None
    result.equation.text = text
    try:
        written = [t.formula.text for t in parse_equation(text).species]
    except ChemBalanceError:
        # The original text did not parse (e.g. 'Fe(IX)': X is not an element);
        # tokenise it the same way the candidate search did.
        pieces = re.split(r"(->|-->|=>|<=|<=>|<->|<-->|=|→|⟶|⇒|⇌|⇄|\+)", text)
        written = []
        for piece in pieces:
            piece = piece.strip()
            if not piece or piece in {"->", "-->", "=>", "<=", "<=>", "<->", "<-->", "=", "→", "⟶", "⇒", "⇌", "⇄", "+"}:
                continue
            written.append(piece.lstrip("0123456789").strip())
    solved = result.equation.species
    if len(written) == len(solved):
        for term, original in zip(solved, written, strict=True):
            if original in replacements:
                term.formula.text = original
    described = ", ".join(
        f"{el}({_roman(v)})" for _, el, v, _ in checks
    )
    result.notes.append(
        f"Roman numerals in parentheses read as oxidation states and ignored for counting: {described}"
    )
    return result


def _roman(value: int) -> str:
    from .roman import ROMAN

    return next(k for k, v in ROMAN.items() if v == value)


def _signed(shown: str) -> str:
    return shown if shown.startswith("-") else "+" + shown


def _balance_equation(text: str) -> BalanceResult:
    return _solve(parse_equation(text))


def _solve(eq: Equation) -> BalanceResult:
    given = [t.given_coefficient for t in eq.species]
    written = [
        (t.given_coefficient if t.given_coefficient is not None else 1, t.formula)
        for t in eq.species
    ]
    n_react_before = len(eq.reactants)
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
        catalyst = _try_catalysts(eq)
        if catalyst is not None:
            return catalyst
        redox = _try_redox_pairs(eq, frac_matrix, len(basis))
        if redox is not None:
            ints, pairs = redox
            result = BalanceResult(
                equation=eq,
                coefficients=ints,
                rows=rows,
                matrix=matrix,
                duplicates_merged=notes,
            )
            result.redox_pairs = pairs
            result.notes.append(
                "atom and charge balance alone allow "
                f"{len(basis)} independent reactions; the coefficients were chosen by "
                "oxidation-state pairing, assuming each species plays one role: "
                + describe_pairs(pairs, eq.species)
            )
            _add_coefficient_notes(result, given, written, n_react_before)
            _add_identity_note(result)
            _add_banana_note(result)
            _add_reversible_note(result)
            return result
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
    result = BalanceResult(
        equation=eq,
        coefficients=ints,
        rows=rows,
        matrix=matrix,
        duplicates_merged=notes,
    )
    _add_coefficient_notes(result, given, written, n_react_before)
    _add_identity_note(result)
    _add_banana_note(result)
    _add_reversible_note(result)
    return result


# A species written as one element, digits and a trailing sign, e.g. "I3-" or "Hg22+".
_ELEMENT_DIGITS_SIGN = re.compile(r"^([A-Z][a-z]?)([0-9]+)([+-])$")
#: Maximum number of ambiguous tokens for which alternative readings are tried.
MAX_ALTERNATIVE_TOKENS = 6


def _alternative_readings(text: str) -> list[tuple[dict[str, int], int, str]]:
    """Alternative readings of a token such as ``I3-``: `(counts, charge, label)`.

    The default reading takes the digits as the charge (``I3-`` = I with charge
    -3).  Alternatives are:

    * all digits are a subscript and the charge is +/-1 (``I3-`` = I3 with -1);
    * for two or more digits, the last digit is the charge magnitude and the
      rest is a subscript (``Hg22+`` = Hg2 with +2).
    """
    core = text
    for suffix in ("(s)", "(l)", "(g)", "(aq)"):
        if core.endswith(suffix):
            core = core[: -len(suffix)]
    m = _ELEMENT_DIGITS_SIGN.match(core)
    if not m or m.group(1) not in ELEMENTS:
        return []
    element, digits, sign = m.groups()
    if digits[0] == "0" or len(digits) > 4:
        return []
    unit = 1 if sign == "+" else -1
    out: list[tuple[dict[str, int], int, str]] = [
        ({element: int(digits)}, unit, f"{element}{digits}^{sign}")
    ]
    if len(digits) >= 2 and digits[-1] != "0":
        sub = int(digits[:-1])
        mag = int(digits[-1])
        sub_text = "" if sub == 1 else str(sub)
        out.append(({element: sub}, mag * unit, f"{element}{sub_text}^{digits[-1]}{sign}"))
    return out


def _balance_with_alternatives(text: str) -> BalanceResult:
    """Balance normally; if that fails, retry alternative readings of ambiguous tokens."""
    try:
        return _balance_equation(text)
    except (UnbalanceableError, AmbiguousError) as first_error:
        original = first_error

    eq = parse_equation(text)
    spots: list[tuple[Term, list[tuple[dict[str, int], int, str]]]] = []
    for term in eq.species:
        alts = _alternative_readings(term.formula.text)
        if alts:
            spots.append((term, alts))
    if not spots or len(spots) > MAX_ALTERNATIVE_TOKENS:
        raise original

    successes: list[tuple[BalanceResult, list[str]]] = []
    choices = [[None, *alts] for _, alts in spots]
    for combo in itertools.product(*choices):
        check_deadline()
        if all(c is None for c in combo):
            continue
        trial = copy.deepcopy(eq)
        described: list[str] = []
        for (term, _), choice in zip(spots, combo, strict=True):
            if choice is None:
                continue
            target = next(
                t
                for t in trial.species
                if t.formula.text == term.formula.text and t.position == term.position
            )
            counts, charge, label = choice
            target.formula.counts = dict(counts)
            target.formula.charge = charge
            described.append(f"{term.formula.text} read as {label}")
        try:
            successes.append((_solve(trial), described))
        except ChemBalanceError:
            continue

    hint = _reading_hint(spots)
    if len(successes) == 1:
        result, described = successes[0]
        result.notes.append(
            "alternative reading used because the default reading did not balance: "
            + "; ".join(described)
        )
        return result
    if len(successes) > 1:
        readings = " | ".join("; ".join(d) for _, d in successes)
        raise AmbiguousError(
            f"{original.message}; more than one reading of the charge notation balances "
            f"({readings}); write the charge with '^' to make it unambiguous"
        )
    raise type(original)(f"{original.message}; {hint}", original.position)


def _reading_hint(
    spots: list[tuple[Term, list[tuple[dict[str, int], int, str]]]],
) -> str:
    parts = []
    for term, alts in spots:
        options = " or ".join(f"'{label}'" for _, _, label in alts)
        parts.append(
            f"'{term.formula.text}' was read as a single atom with a charge; "
            f"if it is a polyatomic species write {options}"
        )
    return "; ".join(parts)




def _side_totals(
    items: list[tuple[int, Formula]], n_react: int
) -> tuple[list[dict[str, int]], list[int]]:
    atoms: list[dict[str, int]] = [{}, {}]
    charges = [0, 0]
    for i, (coeff, formula) in enumerate(items):
        side = 0 if i < n_react else 1
        for el, n in formula.counts.items():
            atoms[side][el] = atoms[side].get(el, 0) + coeff * n
        charges[side] += coeff * formula.charge
    return atoms, charges


def _add_coefficient_notes(
    result: BalanceResult,
    given: list[int | None],
    written: list[tuple[int, Formula]],
    n_react_before: int,
) -> None:
    """Note when coefficients typed by the user differ from the balanced ones."""
    if all(g is None for g in given):
        return
    if len(given) != len(result.coefficients) or result.duplicates_merged:
        # Species were merged, so positions no longer line up; compare loosely.
        changed = True
    else:
        changed = any(
            g is not None and g != c for g, c in zip(given, result.coefficients, strict=True)
        )
    if not changed:
        return
    atoms, charges = _side_totals(written, n_react_before)
    was_balanced = atoms[0] == atoms[1] and charges[0] == charges[1]
    result.given_coefficients_replaced = True
    result.original_balanced = was_balanced
    result.notes.append(
        "the coefficients you gave were replaced by the smallest balanced coefficients"
        + (
            "; the equation as written was already balanced, but not in smallest integers"
            if was_balanced
            else "; the equation as written was not balanced"
        )
    )


def _add_identity_note(result: BalanceResult) -> None:
    """Warn when both sides contain exactly the same species."""
    left = sorted(t.formula.key for t in result.equation.reactants)
    right = sorted(t.formula.key for t in result.equation.products)
    if left == right:
        result.notes.append(
            "both sides contain the same species, so the equation describes no chemical change"
        )
        species = result.equation.reactants + result.equation.products
        if species and all(
            t.formula.counts == {"H": 2, "O": 1} and t.formula.charge == 0 for t in species
        ):
            result.notes.append("nothing to balance here; that is just water being water")


def _add_banana_note(result: BalanceResult) -> None:
    """Easter egg: notice the species BaNaNa (Ba + Na + Na), spelled exactly so."""
    eq = result.equation
    if any(t.formula.text == "BaNaNa" for t in eq.reactants + eq.products):
        result.notes.append("a banana, chemically speaking")


def _add_reversible_note(result: BalanceResult) -> None:
    """Note when the equation uses a reversible (equilibrium) arrow."""
    from .equation import REVERSIBLE_ARROWS

    if result.equation.arrow in REVERSIBLE_ARROWS:
        result.notes.append(
            "reversible reaction; at equilibrium both directions keep running at equal rates"
        )
