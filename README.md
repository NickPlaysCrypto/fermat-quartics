# Higher descent and rational points on three Fermat quartics

[Read the paper (18 pages)](quartics.pdf) · [Zenodo record](https://doi.org/10.5281/zenodo.25811196) · [LaTeX](quartics.tex) · [Arithmetic](supplement/) · [File checksums](SHA256SUMS)

**nickplayscrypto · Preprint 1.0 · 30 December 2026 · Human peer review pending**

Could two fractions raised to the fourth power give 4177 in a way that the whole numbers 3 and 8 miss?

The paper argues that the following lists exhaust the rational points of $X^4+Y^4=pZ^4$. Each pair gives eight points by changing signs independently and exchanging coordinates. We use the chart $Z=1$.

| $p$ | Pair | Points | Higher pairing | Prime for the final comparison |
|---:|:---:|---:|:---:|---:|
| 881 | (4, 5) | 8 | 1/2 | 53 |
| 4177 | (3, 8) | 8 | 1/2 | 41 |
| 4721 | (5, 8) | 8 | 1/2 | 23 |

The [881 preprint](https://doi.org/10.5281/zenodo.25798542) established the earlier case by a different rank transfer. This paper includes its calculations and develops the two larger cases. Each rank-one statement concerns an auxiliary elliptic curve over a quadratic field. The proof uses a first Cassels–Tate pairing on an isogenous curve and a second, higher pairing. Section 13 uses elliptic Chabauty to cover denominators of every size. Appendix A determines the fake two-Selmer sets of the two larger auxiliary genus-two curves.

## Reproduce the arithmetic

From this directory on macOS or Linux, with Python 3.13 or 3.14, SymPy 1.14.0, mpmath 1.3.0, sh, diff, mktemp and shasum or sha256sum installed, run

~~~sh
python3 -B supplement/verify.py
~~~

Keep assertions enabled. The final line of results begins with **All three arithmetic replays passed**. The test is offline. No Magma or account is needed. The earlier two archives are already unpacked under [previous](supplement/previous/). The root manifest covers the paper, source and the supplement manifest. To typeset the paper separately, use Tectonic on quartics.tex in a fresh folder.

### Where to check the mathematics

* [Common transfer](supplement/family.py) and [local lift](supplement/cover/descent.py) correspond to Sections 2–4.
* [Main local computations](supplement/rank/) and [separately implemented tests](supplement/arith-checks/) check the data in Sections 5–12. The latter reuse the four raw triples and 788 supplied finite tuples for 4177 and 4721. A separate calculation supplies 16 more lifts at one place above 13. [Reciprocity](supplement/reciprocity.py) checks the dyadic totals by an alternative route.
* [Plane restrictions](supplement/geo-checks/planes.py) check the eight conjugate planes for the two larger cases. The Galois and divisor arguments are in Sections 8–11.
* [Simultaneous reductions](supplement/cover/chabauty.py) and [a separate addition ladder](supplement/cover-checks/check.py) check the finite tables. Section 13.1 supplies the argument to all orders.

AI systems assisted with the mathematics, programs, writing and separate checks. The paper is a written proof with computational evidence. It has no claim of complete formal verification. Human mathematical review is welcome, particularly of the Picard and Kummer arguments and the local arithmetic. Please [report a concern](https://github.com/NickPlaysCrypto/fermat-quartics/issues) with a section, formula or failing check.

© 2026 nickplayscrypto. All rights reserved.
