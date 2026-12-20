"""Command-line handling for the ``stoich`` subcommand."""

from __future__ import annotations

import argparse
import json
import sys
from decimal import Decimal

from .console import json_ensure_ascii
from .errors import ChemBalanceError, ParseError
from .stoich import StoichResult, compute


def _num(value: Decimal | None, places: int = 4) -> str:
    if value is None:
        return "-"
    q = value.quantize(Decimal(1).scaleb(-places))
    if q == 0 and value != 0:
        return f"{value:.3E}"
    text = format(q, "f").rstrip("0").rstrip(".")
    return text if text not in ("", "-0") else "0"


def _json_num(value: Decimal | None) -> float | None:
    return None if value is None else float(round(value, 6))


def parse_amount_args(items: list[str]) -> dict[str, str]:
    """Turn ``['H2=2g']`` into ``{'H2': '2g'}``."""
    amounts: dict[str, str] = {}
    for item in items:
        if "=" not in item:
            raise ParseError(f"--amount '{item}' must look like SPECIES=AMOUNT, e.g. H2=2g")
        name, value = item.split("=", 1)
        name = name.strip()
        if not name:
            raise ParseError(f"--amount '{item}' has no species name")
        if name in amounts:
            raise ParseError(f"amount for {name} given twice")
        amounts[name] = value
    return amounts


def to_dict(result: StoichResult) -> dict[str, object]:
    """Convert a stoichiometry result to JSON-serialisable data."""
    return {
        "ok": True,
        "balanced": result.balance.balanced,
        "limiting_reagents": result.limiting,
        "reactants": [
            {
                "formula": r.formula,
                "coefficient": r.coefficient,
                "given": None if r.given is None else f"{_num(r.given.value, 6)} {r.given.unit}",
                "moles_available": _json_num(r.moles_available),
                "limiting": r.limiting,
                "leftover_moles": _json_num(r.leftover_moles),
                "leftover_grams": _json_num(r.leftover_grams),
            }
            for r in result.reactants
        ],
        "products": [
            {
                "formula": p.formula,
                "coefficient": p.coefficient,
                "theoretical_moles": _json_num(p.moles),
                "theoretical_grams": _json_num(p.grams),
            }
            for p in result.products
        ],
        "target": result.target,
        "percent_yield": _json_num(result.percent_yield),
        "notes": result.notes,
    }


def format_text(result: StoichResult) -> str:
    """Human-readable stoichiometry report."""
    lines = [f"Balanced equation: {result.balance.balanced}", "", "Reactants:"]
    for r in result.reactants:
        if r.given is None:
            lines.append(f"   {r.formula:<12} (coefficient {r.coefficient})  amount not given, assumed in excess")
            continue
        tag = "  <- limiting" if r.limiting else ""
        lines.append(
            f"   {r.formula:<12} (coefficient {r.coefficient})  given {_num(r.given.value)} {r.given.unit}"
            f" = {_num(r.moles_available)} mol; leftover {_num(r.leftover_moles)} mol"
            f" ({_num(r.leftover_grams)} g){tag}"
        )
    lines.append("")
    lines.append("Limiting reagent: " + ", ".join(result.limiting))
    lines.append("")
    lines.append("Theoretical yield:")
    for p in result.products:
        lines.append(
            f"   {p.formula:<12} (coefficient {p.coefficient})  {_num(p.moles)} mol = {_num(p.grams)} g"
        )
    if result.percent_yield is not None and result.actual is not None:
        lines.append("")
        lines.append(
            f"Percent yield of {result.target}: {_num(result.actual.value)} {result.actual.unit} actual"
            f" = {_num(result.percent_yield, 2)}%"
        )
    return "\n".join(lines)


def run_stoich(args: argparse.Namespace) -> int:
    """Run the ``stoich`` subcommand and return the exit code."""
    from .cli import error_to_dict

    try:
        amounts = parse_amount_args(args.amount)
        result = compute(args.equation, amounts, args.target, args.actual)
    except ChemBalanceError as err:
        if args.json:
            print(json.dumps(error_to_dict(err), ensure_ascii=json_ensure_ascii()))
        else:
            print(err.format(args.equation), file=sys.stderr)
        return 1
    if args.json:
        print(json.dumps(to_dict(result), ensure_ascii=json_ensure_ascii(), indent=2))
    else:
        print(format_text(result))
    return 0
