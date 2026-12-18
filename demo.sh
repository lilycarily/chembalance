#!/bin/sh
# Guided terminal demo of ChemBalance. Run from the repository root: ./demo.sh
# Set DEMO_FAST=1 to skip the pauses.
cd "$(dirname "$0")" || exit 1

run() {
    printf '\n$ %s\n' "$*"
    [ -n "$DEMO_FAST" ] || sleep 4
    sh -c "$*"
    printf '[exit %s]\n' "$?"
    [ -n "$DEMO_FAST" ] || sleep 4
}

say() {
    printf '\n=== %s ===\n' "$1"
    [ -n "$DEMO_FAST" ] || sleep 4
}

say "ChemBalance: balance chemical equations exactly"
run 'python3 -m chembalance balance "H2 + O2 -> H2O"'
run 'python3 -m chembalance balance "C3H8 + O2 -> CO2 + H2O"'
run 'python3 -m chembalance balance "KMnO4 + HCl -> KCl + MnCl2 + H2O + Cl2"'

say "Brackets, hydrates and ionic charges"
run 'python3 -m chembalance balance "Ca(OH)2 + H3PO4 -> Ca3(PO4)2 + H2O"'
run 'python3 -m chembalance balance "CuSO4·5H2O -> CuSO4 + H2O"'
run 'python3 -m chembalance balance "MnO4- + H+ + Fe2+ -> Mn2+ + Fe3+ + H2O"'
run 'python3 -m chembalance balance "Cr2O7^2- + H+ + Fe^2+ -> Cr^3+ + Fe^3+ + H2O"'

say "Step-by-step derivation"
run 'python3 -m chembalance balance --steps "C3H8 + O2 -> CO2 + H2O"'

say "JSON output"
run 'python3 -m chembalance balance --json "Fe3+ + e- -> Fe2+"'

say "Stoichiometry: limiting reagent and percent yield"
run 'python3 -m chembalance stoich "N2 + H2 -> NH3" --amount N2=28g --amount H2=6g --target NH3 --actual 30g'

say "Hostile input: empty, malformed, huge, ambiguous"
run 'python3 -m chembalance balance ""'
run 'python3 -m chembalance balance "H2O) + O2 -> H2O"'
run 'python3 -m chembalance balance "h2 + o2 -> h2o"'
run 'python3 -m chembalance balance "H99999999999999 + O2 -> H2O"'
run 'python3 -m chembalance balance "C + O2 -> CO2 + CO"'
run 'python3 -m chembalance balance "SO42- + Ba2+ -> BaSO4"'
run 'python3 -m chembalance balance --json "H2 -> O2"'

say "Test suite: one command"
run 'python3 -m unittest discover -s tests'
