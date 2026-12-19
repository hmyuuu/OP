# PC-837 — Certified Negative Slopes on $[0.74945, 0.90]$ and Total Derivative-Jump Bounds for the 2D J1–J3 Heisenberg Model

**Partial result** for [PC-837](https://github.com/OpenRSI-Foundation/physics-commons/issues/38) (Physics Commons).

## Headline result

For the spin- $1/2$ square-lattice J1–J3 Heisenberg model ($`J_1 = 1, J_2 = 0, J_3 = g`$) with thermodynamic ground-state energy per site $`e(g) = \lim_{L \to \infty} e_L(g)`$, using exact rational sum-of-squares lower certificates (at $g = 0, 0.32, 0.41$) and six exact Gaussian-integer variational upper-bound circuits, we prove rigorously in the thermodynamic limit (no finite-size extrapolation or smoothness assumptions):

1. **Strictly negative slopes across the proposed crossing:** Throughout $[0.74945, 0.90]$, both one-sided derivatives $`e'_+(g) \le e'_-(g)`$ are strictly negative:
   - $`e'_-(0.74945) < -0.000015`$,
   - $`e'_-(0.75) < -0.000718`$,
   - $`e'_-(0.757) < -0.009465`$,
   - $`e'_-(0.84) < -0.098061`$,
   - $`e'_-(0.90) < -0.147975`$.
   This rigorously rules out coexistence at $g = 0.75, 0.757, 0.84$ with any minimizing branch of zero or nonnegative third-neighbor correlation sum.
2. **Certified total downward jump bounds:** The sum of **all** downward derivative jumps in $(0.65, 0.90)$ is strictly less than `0.835227`, and in $`[0.75, 0.90)`$ is strictly less than `0.690949` (and every minimizing state on $[0.65, 0.90]$ satisfies nearest-neighbor correlation sum per site $`a < -0.0333`$).

Whether a strictly positive derivative jump (kink) occurs in $(0.65, 0.90)$ remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only (~22 s, exact rational & Gaussian-integer arithmetic), checks all 3 sum-of-squares lower certificates with explicit rounded-up $\ell_1$ residuals, all 6 variational circuit upper lines, all 8 slope/variation table entries, and rejects **2 negative controls** (strengthened lower claim, zeroed-out circuit phase).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`296` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
