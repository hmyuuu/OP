# PC-90310 — No Growing Nonspherical Modes for Weakly Relativistic Isotropic Einstein–Vlasov Stars ($\kappa_{\mathrm{crit}} = 10^{-4}$)

**Complete solution (Yes, with explicit $\kappa_{\mathrm{crit}} = 10^{-4}$)** for [PC-90310](https://github.com/OpenRSI-Foundation/physics-commons/issues/2871) (Physics Commons).

## Headline result

For the isotropic weakly relativistic static Einstein–Vlasov stellar family specified in `#2871`, we prove that one may take

```math
\kappa_{\mathrm{crit}} = 10^{-4}
```

(including the endpoint $\kappa = 10^{-4}$): for every total angular degree $\ell \ge 2$ and both parities (even/polar and odd/axial), the constrained quadratic Hamiltonian is **positive definite modulo gauge** in the energy completion over all square-integrable distribution variations supported on the occupied set $`\{E < E_0\}`$. Consequently, **no physical exponentially growing nonspherical mode $e^{st}$ with $`\mathrm{Re} s > 0`$ exists** (complex frequencies allowed throughout), including asymptotically flat outgoing modes.

### Method
The key estimate uses $m(a)/a^2$ as a positive supersolution for a degree- $\ell=1$ scalar radial operator with the relativistic density derivative $V(a) = \rho_y$. Comparing radial Green kernels yields a strict angular gain factor $3/(2\ell + 1) \le 3/5$ for all $\ell \ge 2$, which the linearized Hamiltonian constraint transfers to dominate the sole negative conformal/spatial-metric term while keeping the transverse-traceless metric and its momentum strictly positive in the energy (certified lower bounds: matter coefficient $\ge 1483/10000 \ge 1/8$, tensor coefficient $\ge 7667/10000 \ge 3/4$).

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, checks all exact polynomial identities and rational bounds (mass derivative, Green jump, gauge symbol, cotangent lift, 75-term curvature Hessian, 27-term flat energy, TT/trace split, background & gauge bounds for $`0 < \kappa \le 10^{-4}`$, angular coefficient $\le (39/50)^2$, metric error $\le 270$, matter $\ge 1/8$, tensor $\ge 3/4$), and rejects **4 negative controls** (reversed Green jump, reversed conformal energy sign, $\ell=1$ mode, doubled endpoint).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`107` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
