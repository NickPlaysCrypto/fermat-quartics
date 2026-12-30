# Quartic 881 · Independent arithmetic checks · Packet 4

## Run both ZIPs

Start in the directory containing the two ZIP files, before extraction. On macOS or Linux use Python 3.13 with SymPy 1.14.0 and mpmath 1.3.0 already installed. The programs use assertions. Leave `PYTHONOPTIMIZE` unset and omit `-O` and `-OO`. No Magma, project checkout or network connection is needed.

```sh
(
  set -eu
  work=$(mktemp -d)
  unzip -q quartic881-review.zip -d "$work"
  unzip -q referee-checks.zip -d "$work"
  cd "$work"
  sh run_checks.sh python3.13
)
```

If your interpreter is named `python3`, substitute it for `python3.13`. Check the printed version and package numbers. The runner verifies both manifests, runs the two guard tests and four manuscript programs, compares their transcripts and then runs all four supplemental programs. It prints a success message and the output directory only after every step passes.

## If you already extracted the ZIPs

The usual layout has `run_checks.sh`, the five Python files and `REFEREE-SHA256SUMS` in the directory containing `quartic881-review/`. Run `sh run_checks.sh python3.13` there.

If the supplement is inside `referee-checks/`, leave that folder beside `quartic881-review/` and run `sh referee-checks/run_checks.sh python3.13` from their common parent. In either layout the arithmetic scripts need the directory containing `quartic881-review/` as their working directory.

## Individual checks and expected results

For manual replay in the usual layout, use the commands below. On Linux, `sha256sum -c` can replace `shasum -a 256 -c`. The manuscript [guide](quartic881-review/README.md) gives the four separate transcript comparisons.

```sh
(
  set -eu
  shasum -a 256 -c REFEREE-SHA256SUMS
  (cd quartic881-review && shasum -a 256 -c SHA256SUMS)
  python3.13 -B test_assertion_guards.py
  python3.13 -B independent.py
  python3.13 -B lower_table.py
  python3.13 -B cochain_check.py
  python3.13 -B diagonal_check.py
)
```

| Program | What to look for |
| --- | --- |
| `test_assertion_guards.py` | Two tests report OK. In eight subprocesses, `checks/images.py` and `independent.py` must each reject `-O`, `-OO`, `PYTHONOPTIMIZE=1` and `PYTHONOPTIMIZE=2` before producing calculation output. |
| `independent.py` | Reads the manuscript’s TeX planes and the alternate implementation’s 53 tuples without importing manuscript code. Five of the 17 finite bits equal 1, at 2.153, 2.103, 5.4, 19.11 and 881.0. The worked example at 19.11 repeats one place. It also checks nine appendix character values. |
| `lower_table.py` | Uses the manuscript’s finite square-root convention and recalculates the symbols for the printed witnesses. Sum each column modulo two to obtain 01 and 10. |
| `cochain_check.py` | Tests 16,384 exponent identities and 192 even and 192 odd changes. The **512 and 144 mismatches are expected**. They occur only when the program deliberately omits transport or translation. |
| `diagonal_check.py` | Checks the square classes at 2.153, 881.0 and the positive real embedding. The separate point calculations establish the existence of local points. |

The main search constructs 68 witnesses, four at each of 17 finite places. The alternate and independent programs share the 53 supplied tuples, four at each place above 2 and three at each of the other 15 places. Their agreement checks two evaluations of the same input. For choice 9 and the original planes the five halves sum to 1/2 modulo one. Both real terms are zero.

Please assess the use of the pairing and the rank argument in Sections 8–12 separately from the arithmetic. The passage to all orders in Section 13 also requires mathematical review.
