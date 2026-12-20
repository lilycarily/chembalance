# ChemBalance

**Discipline: Precision**

ChemBalance is a command-line tool that balances chemical equations exactly.
It parses formulas (including brackets, hydrates and ionic charges), solves the
conservation equations with exact rational arithmetic, and returns the smallest
positive integer coefficients. It explains its derivation step by step, reports
bad input with a clear error and a position, and can compute limiting reagent,
theoretical yield and percent yield.

## Requirements and installation

* Python 3.10 or newer (developed and tested with Python 3.13).
* Standard library only. Nothing to install. Commands below use `python`; if your system only has `python3`, use that instead.

```sh
git clone https://github.com/lilycarily/chembalance.git
cd chembalance
python -m chembalance balance "H2 + O2 -> H2O"
```

## Running

```text
python -m chembalance balance "<equation>" [--steps] [--json]
python -m chembalance stoich "<equation>" --amount SPECIES=AMOUNT [--amount ...] [--target SPECIES] [--actual AMOUNT] [--json]
```

Exit codes: `0` success, `1` input or chemistry error, `2` command-line usage error.

### Examples

```text
$ python -m chembalance balance "H2 + O2 -> H2O"
2H2 + O2 -> 2H2O

$ python -m chembalance balance "MnO4- + H+ + Fe2+ -> Mn2+ + Fe3+ + H2O"
MnO4- + 8H+ + 5Fe2+ -> Mn2+ + 5Fe3+ + 4H2O

$ python -m chembalance balance "CuSO4·5H2O -> CuSO4 + H2O"
CuSO4·5H2O -> CuSO4 + 5H2O

$ python -m chembalance balance --json "Fe3+ + e- -> Fe2+"
{
  "ok": true,
  "input": "Fe3+ + e- -> Fe2+",
  "balanced": "Fe3+ + e- -> Fe2+",
  ...
}

$ python -m chembalance balance --steps "C3H8 + O2 -> CO2 + H2O"
C3H8 + 5O2 -> 3CO2 + 4H2O

1. Parsed species
   x1: C3H8           (reactant; C: 3, H: 8)
   ...
2. Conservation equations (reactants = products)
   C      3x1 = x3
   ...
7. Balanced equation: C3H8 + 5O2 -> 3CO2 + 4H2O
```

Errors go to standard error and name the problem and position:

```text
$ python -m chembalance balance "H2O) + O2 -> H2O"
Malformed input: unmatched closing ')' at position 4
  H2O) + O2 -> H2O
     ^
$ echo $?
1
```

With `--json`, errors are printed to standard output as
`{"ok": false, "error": {"code": ..., "message": ..., "position": ...}}`.
The `code` is one of `empty`, `malformed`, `huge`, `ambiguous`, `unbalanceable`, `timeout`.

### Stoichiometry

```text
$ python -m chembalance stoich "N2 + H2 -> NH3" --amount N2=28g --amount H2=6g --target NH3 --actual 30g
Balanced equation: N2 + 3H2 -> 2NH3

Reactants:
   N2           (coefficient 1)  given 28 g = 0.9995 mol; leftover 0.0074 mol (0.2083 g)
   H2           (coefficient 3)  given 6 g = 2.9762 mol; leftover 0 mol (0 g)  <- limiting

Limiting reagent: H2

Theoretical yield:
   NH3          (coefficient 2)  1.9841 mol = 33.7917 g

Percent yield of NH3: 30 g actual = 88.78%
```

Amount units: `mol` (default), `mmol`, `g`, `kg`, `mg`; `mL` and `L` are accepted
only for liquid water (density taken as 1 g/mL). A reactant without an amount is
assumed to be in excess. If `--actual` is given and there is only one product,
`--target` may be omitted.

### Windows note

The tool also works on Windows consoles that do not use UTF-8, such as the
Traditional-Chinese console with code page 950. If the output encoding cannot
represent the Unicode symbols, the command line writes ASCII equivalents
instead (for example H2O instead of H₂O, "->" instead of "→", "." instead
of "·", and Cr2O7^2- instead of Cr2O7²⁻, so superscript charges
keep the caret form and the output can be pasted back as input) and never stops with an encoding error. JSON output then escapes
non-ASCII characters as \uXXXX, which any JSON reader accepts. To get the
Unicode output, run with UTF-8 mode, for example set PYTHONUTF8=1 before the
command (or use Windows Terminal with code page 65001).

## Tests

One command runs the whole suite from a clean checkout:

```sh
python -m unittest discover -s tests -v
```

The suite contains 257 tests.

The suite has unit tests for the formula and equation parsers, a table of 38
textbook reactions (including redox, ionic and hydrate reactions) compared with
hand-written answers, tests for the four hostile input classes named in the
brief (empty, malformed, huge, ambiguous), negative tests for unbalanceable
reactions, seeded property tests, stoichiometry tests and command-line tests
that run the program in a subprocess.

The property tests use fixed seeds. They build random reactions that are
balanced by construction (coefficients are chosen first and the last product is
computed to fit), give the unbalanced species to ChemBalance, and check with a
separate checker that atoms and charge are conserved and the coefficients are
positive integers with greatest common divisor 1. Another property test feeds 2000 random
garbage strings and checks that the program only ever succeeds with a conserved
result or raises a `ChemBalanceError`.

While checking the tool against textbook problems, ChemBalance also caught a
misprint in the Chang & Overby, *Chemistry* 15e answer key for 18.2(a): the
book prints `Mn^2+ + H2O2 + 2OH^- -> MnO2 + H2O` (which does not conserve O
or H), whereas ChemBalance gives `Mn^2+ + H2O2 + 2OH^- -> MnO2 + 2H2O`
(1, 1, 2 -> 1, 2). That case is included in the test suite.

## Supported notation

* Elements and subscripts: `H2O`, `C6H12O6`. Unicode subscripts: `H₂O`.
* Round and square brackets, nested: `Ca(OH)2`, `K4[Fe(CN)6]`, `[Cu(NH3)4]SO4`.
* Hydrates with `·`, `•`, `⋅`, `∙` or `*`: `CuSO4·5H2O`, `CuSO4*5H2O`, `Na2CO3*10H2O`. A plain dot followed by a digit also works: `CuSO4.5H2O`.
* Charges:
  * caret: `Fe^3+`, `Fe^+3`, `SO4^2-`, `NH4^+`;
  * sign followed by digits: `Fe+3`, `O-2`;
  * digits followed by sign on a **single atom**: `Fe3+`, `Cu2+`, `O2-`;
  * a single trailing sign (charge ±1): `Na+`, `Cl-`, `NH4+`, `HCO3-`;
  * parentheses: `SO4(2-)`; Unicode superscripts: `SO4²⁻`, `Fe³⁺`;
  * the electron: `e-`.
* Arrows: `->`, `-->`, `=>`, `=`, `→`, `⟶`, `⇒`. The arrow you type is kept in the output.
* Reversible arrows: `⇌`, `⇄`, `<=>`, `<->`, `<-->`. The equation is balanced like any other, the arrow is kept, and a `note:` line says the reaction is reversible. In stoichiometry a note says the theoretical yield assumes the reaction goes to completion.
* Catalysts: if the equation is not uniquely balanceable and some species appear unchanged on both sides, those species are set aside, the rest is balanced, and if that has a unique solution the species are put back (coefficient 1, or the written coefficient if it is the same on both sides), with a `note:` line such as "MnO2 appears on both sides unchanged (acting as a catalyst)". If the rest is still not unique, the result stays Ambiguous.
* Oxidation-state pairing: some redox equations are still ambiguous after the catalyst check, because the species also allow a second independent reaction (for example `MnO4^- + H2O2 + H^+ -> Mn^2+ + H2O + O2`, where hydrogen peroxide can also just decompose). Textbook answers assume each species plays one role. For these equations only, ChemBalance pairs the oxidation states that change (for example Mn in `MnO4^-` from +7 to +2, and O in `H2O2` from -1 to 0) and requires that the atoms of the element in each left species of a pair end up in its right partner. If the oxidation states are clear-cut, every changed state belongs to one species, the pairs include both an oxidation and a reduction, and the extra conditions leave exactly one positive solution using every species, that solution is returned with a `note:` line explaining the pairing, and `--steps` shows the added conditions. Otherwise the original Ambiguous message is kept unchanged. For molecular formulas where a metal and the centre of an oxyanion are both unknown (for example `MnSO4` or `Cr2(SO4)3`), the oxyanion is treated as a unit (SO4, NO3, PO4 or CO3, only when the oxygen count fits whole groups and the formula is not a hydrate) and the metal is found from charge balance; if that is not clear-cut the equation stays Ambiguous. Equations that were already balanced uniquely are never affected.
* Optional leading coefficients, which are ignored and recomputed: `2H2 + O2 -> 2H2O`.
* Optional state symbols at the end of a species: `(s)`, `(l)`, `(g)`, `(aq)`.
* Oxidation states written with Roman numerals, such as `Fe(III)`: `(III)` is also a group of three iodine atoms, so the equation is first read with the atoms as written. Only if that reading fails is a parenthesised numeral I to IX directly after an element symbol, and not followed by a subscript, read as an oxidation-state annotation and ignored for counting, with a `note:` line. A subscript after the parentheses keeps the atom reading (`Pb(I)2` is lead iodide), and an atom reading that balances is always kept (`Fe(I) -> Fe + I`, `V(V) -> 2V`). Where the oxidation state of the element can be worked out from the rest of the formula and the charge, it must agree with the numeral; otherwise the input is rejected with a positioned error (`Fe(III)Cl2`). Charges are not inferred from numerals, so `Fe(III) + e- -> Fe(II)` still cannot balance unless the charges are written (`Fe(III)^3+ + e- -> Fe(II)^2+`).
* Electron glued to a long arrow: `e-->` is read as the electron `e-` followed by the arrow `-->`, because the first dash of `-->` is also the minus of `e-`. This applies only when `e` is a standalone electron symbol, so `Xe-->Xe` is still xenon. `e->` (short arrow) is still an error, and error positions are unchanged.

## Design decisions

* **Exact arithmetic.** The composition matrix is reduced with
  `fractions.Fraction`, so there is no floating-point rounding. Masses in
  stoichiometry use `decimal.Decimal` with standard atomic weights.
* **Matrix layout.** One row per element, plus one row for charge when any
  species is charged. Reactant columns are positive and product columns are
  negative, so a balanced equation is a null-space vector.
* **Smallest coefficients.** The single null-space vector is scaled by the least
  common multiple of its denominators and divided by the greatest common
  divisor, then oriented to be positive.
* **Unbalanceable vs ambiguous.** Nullity 0 means no non-zero solution. Nullity 1
  gives a unique answer unless a coefficient is zero or the signs disagree, in
  which case the equation cannot be balanced with every species on the side it
  was written. Nullity above 1 means several independent reactions fit the
  species. An exact rational simplex LP (maximise t subject to B·lambda >= t
  and t <= 1) decides whether any strictly positive
  combination exists: if yes, the answer is genuinely not unique and the input
  is reported as **ambiguous** (with the independent solutions); if no, it is
  reported as **unbalanceable**.
* **Charge notation is only accepted when unambiguous.** `SO42-` could mean
  `SO4^2-` or `SO42` with charge -1, so it is rejected as ambiguous with a hint.
  A single element followed by digits and a sign is read as a charge by
  default (`Fe3+` = Fe with charge +3, `O2-` = oxide). This is not always right:
  `I3-` (triiodide), `N3-` (azide) and `O2-` (superoxide) are polyatomic ions,
  and `Hg22+` is `Hg2^2+`. So when balancing fails and the equation contains
  such a token, the alternative readings are tried (all digits as a subscript
  with charge +/-1, e.g. `I3-` = `I3^-`; and, for two or more digits, the last
  digit as the charge magnitude, e.g. `Hg22+` = `Hg2^2+`). If exactly one
  combination of readings balances, it is used and a `note:` line says so. If
  several do, the result is reported as ambiguous. If none does, the error adds
  a hint suggesting the caret spelling. The default reading is kept whenever it
  balances, so `O2- -> O + 2e-` still treats `O2-` as oxide; write `O2^-` for
  superoxide. `NH4+` and `HCO3-` are read as subscript plus unit charge.
* **Splitting on `+`.** A `+` is also a charge sign. The rules are in the
  docstring of `chembalance/equation.py`; for example `Fe+3 + e- -> Fe+2` and
  `Na+ + Cl- -> NaCl` work, while `Na+ Cl- -> NaCl` is reported as a missing
  separator.
* **Iterative parser.** Groups are parsed with an explicit stack, so deep nesting
  cannot exhaust the recursion limit.
* **Fail fast on size.** Limits are in `chembalance/limits.py`: equation length
  1000 characters, 20 species per side, formula length 200, numbers of at most 4
  digits (subscript at most 9999), nesting depth 20, 10 hydrate parts.
* **Time guard.** Every balance runs under a 10 second wall-clock limit
  (`chembalance/budget.py`) as a second line of defence behind the size limits.
  The limit is a cooperative deadline: the parsing, matrix elimination, linear
  programming and alternative-reading loops check the clock regularly, so it
  works on every platform, including Windows. On Linux and macOS a `SIGALRM`
  timer is armed as well. Exceeding the limit gives the error code `timeout`
  and exit code 1.
* **Notes.** If coefficients typed by the user are replaced, a `note:` line says
  so and whether the equation as written was already balanced; `--json` has
  `given_coefficients_replaced` and `original_balanced`. If both sides contain
  the same species (`H2O -> H2O`), a `note:` line warns that nothing changes.
* **Repeated species on the same side are merged** (`H2 + H2 + O2 -> H2O` is
  treated as `H2 + O2 -> H2O`), and the merge is mentioned in `--steps`.
* **Errors are exceptions with codes**, so the CLI, JSON output and tests share
  one classification.

## Edge cases covered (each backed by tests)

| Class | Cases |
|---|---|
| Empty | empty string, whitespace only, nothing before or after the arrow, empty species between `+` signs (`H2 + -> H2O`, `H2 ++ O2 -> H2O`), trailing `+` |
| Malformed | missing arrow, unsupported arrow (`<-`, `⇔`), unknown element, lowercase symbols, unmatched or mismatched brackets, empty group, illegal characters, zero or leading-zero subscripts and coefficients, coefficient without formula, empty hydrate part, bare `e`, `^` without a charge, missing separator after a charge |
| Huge | 100-digit subscript, subscript above 9999, 50-digit coefficient, 300-deep nesting, hundreds of species, very long equations, many hydrate parts, 5000-character garbage; all rejected quickly; large values within the limits (e.g. `C9999H9999`) are solved exactly |
| Ambiguous | several arrows, several independent reactions (`C + O2 -> CO2 + CO`), ambiguous polyatomic charge notation (`SO42-`), case confusion `co` / `Co` / `CO` (`co` is rejected with a hint, never guessed) |
| Unbalanceable | element only on one side, charge not conserved, a species that would need coefficient 0 |
| Notation | nested brackets, square brackets, hydrates with the separator characters above and `.` before a digit, all charge styles listed above, Unicode arrows and minus signs, state symbols, leading coefficients |
| Charge reading | `I2 + I- -> I3-`, `N3- + H+ -> HN3`, `Hg22+ + Cl- -> Hg2Cl2` succeed through the alternative reading, with a note; `Fe3+ + e- -> Fe2+` keeps the default reading |
| Performance | the reviewer's 172-character, high-nullity equation returns an "ambiguous" error in well under 1 second; a 10 second time limit guards every run on every platform |
| Notes | replaced user coefficients (`3H2 + O2 -> H2O`), identical sides (`H2O -> H2O`), `e-->` read as `e-` + `-->` |
| Roman-numeral oxidation states | `Mn(IV)O2 + HCl -> MnCl2 + Cl2 + H2O`, `Fe(III)Cl3 -> Fe(II)Cl2 + Cl2`, `Fe(III)^3+ + e- -> Fe(II)^2+` are read as oxidation states when the atom reading fails; `Fe(III)Cl2` is rejected as inconsistent; `Pb(I)2 -> Pb + I2`, `Fe(I) -> Fe + I` and `V(V) -> 2V` keep the iodine/vanadium reading |
| Time limit | an expired deadline stops the computation with error code `timeout` through the cooperative checks, even without `SIGALRM` |
| Stoichiometry errors | mass units for a zero-mass species (`e-=1g`) are rejected with a message; unexpected exceptions end in a clean error and exit code 1 |

## Explicitly unsupported

* The arrows `<-` and `⇔`.
* Structural abbreviations other than bracket groups, such as `EtOH` or `Ph`.
* Isotope notation such as `^14C` or `[14C]`.
* Fractional or decimal subscripts.
* Half-reactions that are not balanced for charge by electrons written as `e-`.
* Variable or symbolic coefficients.
* Volumes for anything other than liquid water; solution concentrations (molarity).
* Predicting products: the species must be given on both sides.
* Polyatomic charges written as digits then sign without `^` (`SO42-`): rejected as ambiguous rather than interpreted.

## How AI tools were used

This project's code was written by Stevens, an AI assistant, using AI coding
tools. The human participant handled testing, review, and project decisions.
The initial version was generated after the competition started from a design
written beforehand (within the first 16 minutes of the competition), and every
subsequent commit reflects fixes from review and testing. It was checked by
running the test suite, `mypy --strict` and `ruff`, by comparing the textbook
table with hand-computed answers, by mutation spot checks, and by trying
hostile inputs. An external AI reviewer (another assistant) also reviewed the
code and ran it; the issues it found were fixed, each with regression tests.

## Project layout

```text
chembalance/
  __main__.py     python -m chembalance
  cli.py          argument parsing and output
  console.py      ASCII fallback for non-UTF-8 consoles
  equation.py     equation parsing (arrows, separators, coefficients)
  formula.py      formula parsing (groups, hydrates, charges)
  balancer.py     matrix, null space, result classification
  linalg.py       exact RREF and null space
  steps.py        --steps derivation
  stoich.py       limiting reagent and yields
  stoich_cli.py   stoich command output
  elements.py     element symbols and atomic weights
  limits.py       size limits
  errors.py       error classes and codes
tests/            unittest suite
demo.sh           terminal demo
docs/             demo GIF and MP4
```

## Easter eggs

Three small, deterministic extras, all only in messages:

* H2O -> H2O (water on both sides) adds the note "nothing to balance here; that is just water being water".
* A food word typed where a formula belongs, such as Banana + Apple -> Pie, gets the hint "looks like food, not a chemical formula" instead of a spelling suggestion. If the food word can itself be spelled with element symbols (Banana = BaNaNa = Ba + Na + Na), the hint adds that spelling. The food list holds 41 common words, including bacon (BaCoN = Ba + Co + N), tacos, soup and sushi. It is still a Malformed input error with exit code 1.
* An equation that contains the species BaNaNa, written exactly like that, adds the note "a banana, chemically speaking".

## Demo

`./demo.sh` runs a guided terminal demo. If `demo.cast` is present it is an
asciinema recording of that demo (`asciinema play demo.cast`).

Short animated demo of the current version (plays in any browser, no account needed):

![ChemBalance terminal demo](docs/demo.gif)

* [docs/demo.gif](docs/demo.gif): animated GIF, about 26 seconds
* [docs/demo.mp4](docs/demo.mp4): the same short demo as an MP4 video

The GIF and MP4 show six real runs: balancing `H2 + O2 -> H2O`, a formula with a
Roman-numeral oxidation state (`Mn(IV)O2`), a redox equation whose coefficients are
chosen by oxidation-state pairing, the `e-->` electron notation, a stoichiometry
calculation with a limiting reagent and percent yield, and the rejection of
`SO42-` with the suggestion to write `SO4^2-`. They were recorded from the current
version. `demo.cast` is the older, longer recording of `./demo.sh` (commit
`15e3c57`, 160 tests), and `./demo.sh` runs the current version live.
