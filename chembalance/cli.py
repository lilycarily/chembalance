"""Command-line interface for ChemBalance.

Usage::

    python -m chembalance balance "H2 + O2 -> H2O" [--steps] [--json]
    python -m chembalance stoich "H2 + O2 -> H2O" --amount H2=2g --amount O2=20g [--target H2O] [--actual 10g] [--json]

Exit codes: 0 success, 1 input/chemistry error, 2 command-line usage error.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Sequence

from . import __version__
from .balancer import BalanceResult, balance_equation
from .console import install, json_ensure_ascii
from .equation import Term
from .errors import ChemBalanceError
from .steps import explain


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="chembalance",
        description="Balance chemical equations exactly and do basic stoichiometry.",
    )
    parser.add_argument("--version", action="version", version=f"chembalance {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    bal = sub.add_parser("balance", help="balance a chemical equation")
    bal.add_argument("equation", help="equation such as 'H2 + O2 -> H2O'")
    bal.add_argument("--steps", action="store_true", help="show the derivation")
    bal.add_argument("--json", action="store_true", help="print machine-readable JSON")

    st = sub.add_parser("stoich", help="limiting reagent, theoretical and percent yield")
    st.add_argument("equation", help="equation (balanced or not)")
    st.add_argument(
        "--amount",
        action="append",
        default=[],
        metavar="SPECIES=AMOUNT",
        help="amount of a reactant, e.g. H2=2g, O2=0.5mol or H2O=10mL (repeatable)",
    )
    st.add_argument("--target", help="product whose yield is computed (default: all products)")
    st.add_argument("--actual", help="actual yield of the target, e.g. 10g or 0.2mol")
    st.add_argument("--json", action="store_true", help="print machine-readable JSON")
    return parser


def result_to_dict(result: BalanceResult) -> dict[str, object]:
    """Convert a balance result to a JSON-serialisable dictionary."""
    eq = result.equation

    def side(terms: list[Term], coeffs: list[int]) -> list[dict[str, object]]:
        return [
            {
                "formula": t.formula.text,
                "coefficient": c,
                "composition": dict(sorted(t.formula.counts.items())),
                "charge": t.formula.charge,
            }
            for t, c in zip(terms, coeffs, strict=True)
        ]

    return {
        "ok": True,
        "input": eq.text,
        "balanced": result.balanced,
        "reactants": side(eq.reactants, result.reactant_coefficients),
        "products": side(eq.products, result.product_coefficients),
        "notes": list(result.notes),
        "given_coefficients_replaced": result.given_coefficients_replaced,
        "original_balanced": result.original_balanced,
    }


def error_to_dict(err: ChemBalanceError) -> dict[str, object]:
    """Convert an error to a JSON-serialisable dictionary."""
    return {
        "ok": False,
        "error": {
            "code": err.code,
            "message": err.message,
            "position": None if err.position is None else err.position + 1,
        },
    }


def _run_balance(args: argparse.Namespace) -> int:
    try:
        result = balance_equation(args.equation)
    except ChemBalanceError as err:
        if args.json:
            print(json.dumps(error_to_dict(err), ensure_ascii=json_ensure_ascii()))
        else:
            print(err.format(args.equation), file=sys.stderr)
        return 1
    if args.json:
        data = result_to_dict(result)
        if args.steps:
            data["steps"] = explain(result)
        print(json.dumps(data, ensure_ascii=json_ensure_ascii(), indent=2))
    else:
        print(result.balanced)
        for note in result.notes:
            print(f"note: {note}")
        if args.steps:
            print()
            print(explain(result))
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point; returns the process exit code.

    Unexpected exceptions are turned into a short error message and exit code 1
    instead of a traceback, so the command line never crashes visibly.
    """
    install()  # ASCII fallback on consoles that cannot encode UTF-8 output
    try:
        return _dispatch(argv)
    except ChemBalanceError as err:  # errors that escaped a subcommand handler
        print(err.format(), file=sys.stderr)
        return 1
    except Exception as exc:  # noqa: BLE001 - last-resort guard for the CLI
        print(f"Internal error: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("Interrupted", file=sys.stderr)
        return 130


def _dispatch(argv: Sequence[str] | None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    if args.command == "balance":
        return _run_balance(args)
    from .stoich_cli import run_stoich

    return run_stoich(args)
