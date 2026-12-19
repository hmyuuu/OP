# PC-90207 — Three-Quarter-Power Upper Bound $`T_c(\rho, a) \le T_c^0(1 + C\xi^{3/4})`$ for the 3D Hard-Sphere Bose Gas

**Partial result** for [PC-90207](https://github.com/OpenRSI-Foundation/physics-commons/issues/2179) (Physics Commons).

## Headline result

For the 3D hard-sphere Bose gas on Dirichlet cubes $\Lambda_L$ with hard-core diameter $`a > 0`$, density $\rho$, $Z = \zeta(3/2)$, and $\xi = a\rho^{1/3}$ ($\hbar = 2m = k_B = 1$), we prove:

1. **Three-quarter-power upper bound (Eq. (1)):** There exist absolute constants $`C, c > 0`$ such that for all $`0 < \xi < c`$,

```math
   T_c(\rho, a) \le 4\pi(\rho/Z)^{2/3}(1 + C\xi^{3/4}),
```
   with uniform exponential off-diagonal decay of the one-particle density matrix above the bound across all grand-canonical fugacity sequences in `#2179`. This improves Nam–Nguyen–Stuhl–Suhov (`arXiv:2611.21916v1`, Theorem 1.1) from the $\xi^{1/2}$ scale to $\xi^{3/4}$, showing in particular that the $\limsup$ on the $\xi^{1/2}$ scale is at most **zero**.
2. **Two-sided density estimate & bulk kernel asymptotics (Eqs. (22), (26)–(28)):** Uses a positive test log-fugacity within $O(h^{3/2})$ of $4Zh$ ($h = a/\sqrt{4\pi\beta}$) by charging bath-loop insertion to path-mass loss over a time window, yielding a two-sided density estimate with effective log-fugacity $\log z - 4Zh$ (including the leading density deficit for $4Zh - \log z \gg h^{3/2}$, $z \ge 1$) and proving that any subsequence with non-vanishing long-range correlations must eventually satisfy $`\log z_L > 4Zh - D_0 h^{3/2}`$.

**What remains open:** A matching lower bound, boundedness on the linear $\xi$ scale, and the exact linear shift constant $c_\star$ remain open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact polynomial/Green-integral/cycle-normalization identities (`271` cycle types), marked insertion across `32` external ban sets, `37,976` first-failure windows, closure/cross-block counts ($k = 2 \ldots 128$), exponent power arithmetic (`3/2` per-leg, `3/4` density), and rejects 3 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof (§§1–7)
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`211` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
