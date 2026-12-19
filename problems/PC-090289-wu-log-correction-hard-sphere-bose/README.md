# PC-90289 — Wu Logarithmic Upper Bound, Two-Sided Bounded-Barrier Reduction, and Quantitative LHY Lower Bound for the 3D Hard-Sphere Bose Gas

**Partial result** for [PC-90289](https://github.com/OpenRSI-Foundation/physics-commons/issues/2862) (Physics Commons).

## Headline result

For the 3D thermodynamic hard-sphere Bose gas with exclusion distance $`a > 0`$, $\gamma = \rho a^3$, $B = \frac{128}{15\sqrt{\pi}}$, and Wu constant $W = 8(4\pi/3 - \sqrt{3})$, we prove three results:

1. **Wu logarithmic upper bound (Eq. (1), §§1–3):**

```math
   e_a(\rho) \le 4\pi a\rho^2\bigl(1 + B\sqrt{\gamma} + W\gamma\log\gamma + C\gamma\bigr),
```
   establishing that the **$\liminf$** of the Wu quotient in `#2862` is at least $W$ (since $`\log\gamma < 0`$), via an elementary one-sided comparison and the regular-potential upper bound of Brooks–Oldenburg–Saint Aubin–Schlein (`arXiv:2506.04153`, Theorem 1).
2. **Two-sided hard-sphere vs. bounded-barrier comparison (Eq. (2), §§4–9):** Setting $`v_k(x) = 2k^2\mathbf{1}_{|x| < R_k}`$ with $`R_k - k^{-1}\tanh(kR_k) = 1`$ ($k \ge 1$, unit scattering length), we prove uniformly in $k$ (independent of any many-body asymptotic):

```math
   |e_1(\rho) - e_k^{\mathrm{bar}}(\rho)| \le C\rho^3/k, \qquad e_1(\rho) - e_k^{\mathrm{bar}}(\rho) \le C\rho^3/k^2.
```
   In particular, the missing Wu lower bound for hard spheres is equivalent to the same lower bound for **one fixed bounded barrier** (and §9 extends the reduction to a smooth repulsive interaction; §10 gives a sharp threshold for unadjusted-radius barriers).
3. **Quantitative hard-sphere LHY lower bound (§11):** Combining Eq. (2) with a finite-potential lower estimate yields $e_a(\rho) \ge 4\pi a\rho^2(1 + B\sqrt{\gamma} - C\gamma^{1/2 + 1/1615})$.

**What remains open:** The matching Wu logarithmic lower bound (i.e. $\limsup \le W$) remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, checks kinetic normalization, radial identities, moving shell and jump, supersolution/interpolation comparison signs, barrier/dilation power arithmetic (`1/1615` lower gain, `1.961 < R_1 < 1.962`), and rejects 2 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof (§§1–11)
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`173` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
