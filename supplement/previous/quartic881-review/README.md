# Rational points on the Fermat quartic X⁴ + Y⁴ = 881 Z⁴

**Review packet 4 · 30 December 2026 · Manuscript dated 29 December 2026**

Open [quartic881.pdf](quartic881.pdf) for the 20-page paper. The editable source is [quartic881.tex](quartic881.tex). The proposed classification consists of the eight independent sign choices and swaps of (4,5) in the chart Z = 1.

## Start here if you have both ZIPs

Use a terminal in the folder containing the two archives. On macOS or Linux, with Python 3.13, SymPy 1.14.0 and mpmath 1.3.0 installed, run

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

The script checks both SHA-256 manifests, tests that the two corrected programs refuse optimized Python, compares the four manuscript transcripts byte for byte and runs all four supplemental checks. Look for “All eight programs and the assertion guard tests passed” and the path to the outputs. If your interpreter is named `python3`, replace `python3.13` with `python3`. The script prints the versions it uses.

After extraction, `run_checks.sh` and the four supplemental programs sit **beside** `quartic881-review/`. If the unzip tool put them in a separate `referee-checks/` folder, run `sh referee-checks/run_checks.sh python3.13` from the common parent. See `REFEREE-README.md` in the supplement for individual commands and expected results.

Packet 4 changes the assertion checks and replay instructions. The paper, arithmetic inputs and four reference outputs are unchanged from packet 3. The two rows of the lower pairing sum to 01 and 10 modulo two. For choice 9, the higher sum is 1/2 in ℚ/ℤ. These tests cover finite calculations. Please check the geometric and cohomological arguments separately.

## Reading the proof

- **Pages 4–7** give the rank transfer and the first pairing. Check that the isogeny projection lands in the radical on the isogenous curve. This bounds the 2-Selmer dimension by four.
- **Pages 8–11** give the higher covering, the four planes and the second class. Section 10 fixes the product of the four square roots. Changing an odd number of signs may add twice the torsor class. Alternation preserves the pairing. Section 11 explains the separate local Kummer test, including diagonal matches, and the corestriction convention.
- **Pages 12–14** give the finite support, the precision bounds, a worked evaluation at 19 and the place table. Five halves give 1/2. The two independent classes in Sha[2] and the rational 2-torsion leave rank one.
- **Pages 2–3 and 15–16** give the direct lift at 3 and the all-orders argument at 53. Only infinity and 40/41 survive on the elliptic cover. The latter fails the sign condition.
- **Pages 17–18** give the optional 1681 Jacobian calculation. The main proof does not depend on this appendix.
- **Pages 19–20** describe the computations and references. The paper distinguishes the mathematical arguments from the arithmetic tested by the programs.

## Run the manuscript ZIP on its own

Use a terminal in the extracted folder. The recorded environment used CPython 3.13.12, SymPy 1.14.0 and mpmath 1.3.0 on macOS arm64. The complete Python dependency list is in [requirements.txt](requirements.txt). No project checkout, Magma, web service or saved session is needed. Python dependencies and TeX packages are not bundled. Use an existing environment with the listed dependencies or provision an isolated environment from locally available packages.

Keep assertions enabled. Omit `-O` and `-OO` and leave `PYTHONOPTIMIZE` unset. Run the following inside `quartic881-review/`. The standalone commands below use `python3`. Use `python3.13` throughout if that is the interpreter with the listed packages.

```sh
python3 -B checks/verify.py
python3 -B checks/images.py
python3 -B alternate/replay.py
python3 -B alternate/cross.py
```

The first command automatically runs the regression in `checks/verify.py`. At 19.11 the first factor splits, and at 19.8 it stays nonsplit. Both must accept the stated scalar and its product with 19² and reject its product with 19. The regression is silent on success. To run just this test from the extracted directory, use

```sh
(cd checks && python3 -B -c 'from verify import test_valuation_parity; test_valuation_parity()')
```

The first two commands are the main calculation. The seven files in [checks](checks/) recover their own local points. In [expected/verify.txt](expected/verify.txt) the lower rows are printed as lists of pairs. Sum each column modulo two. The higher calculation finds **68 witnesses**, four at each of 17 finite places. The contributing places are 2.153, 2.103, 5.4, 19.11 and 881.0. In [expected/images.txt](expected/images.txt) the slopes are (13,36) and (45,39) at the two embeddings. The four agreements have indices 1 or 59.

The last two commands use [supplied contacts](alternate/points.json) and [53 finite tuples](alternate/witnesses.json), four at each of the two places above 2 and three at each of the other 15 places. The supplement’s independent calculation uses these same 53 tuples. Read the last two bits of the V and K sums in [expected/replay.txt](expected/replay.txt) and the original choice 9 in [expected/cross.txt](expected/cross.txt). Rescaling a tangent can change individual local terms while preserving the sum.

For an automatic comparison on macOS, the following commands check file integrity and all four outputs without modifying the packet. On systems with GNU coreutils, replace the checksum command by `sha256sum -c SHA256SUMS`.

```sh
(
  set -eu
  shasum -a 256 -c SHA256SUMS
  output=$(mktemp -d)
  for script in checks/verify checks/images alternate/replay alternate/cross
  do
    name=${script##*/}
    python3 -B "$script.py" > "$output/$name.txt"
    diff -u "expected/$name.txt" "$output/$name.txt"
  done
  printf 'All four transcripts agree. Outputs are in %s\n' "$output"
)
```

An empty diff means the transcript agrees. The checks rely on exact arithmetic, modular lifting and interval signs. The geometry, cohomological interpretation and all-orders argument still require mathematical judgment.

## Rebuild the paper

With Tectonic 0.17 and the required TeX resources already cached, run the following in the extracted folder. The PDF is also readable without TeX.

```sh
mkdir -p build
tectonic --only-cached --untrusted -o build quartic881.tex
```

The supplied PDF is the review copy. A rebuild can have different timestamps and metadata. SHA256SUMS covers the delivered files other than the manifest itself.

## Review status

An AI referee reviewed the unchanged manuscript in packet 3. A separate folder test found that two scripts could print success when Python removed assertions. They now stop before calculation in that mode. The regression tests are in the supplement. Human peer review and complete formal verification remain open. The argument uses no conjectural rank parity, BSD or finiteness of Sha. This packet is for local review.
