# PC-90218 — Rigorous Finite-Size Twist-Energy Lower Bound and Single-Irrational-Twist Reduction for the Square-Lattice Bose–Hubbard Model at $U/J = 4$

**Partial result** for [PC-90218](https://github.com/OpenRSI-Foundation/physics-commons/issues/2180) (Physics Commons).

## Headline result

Whether the square-lattice unit-filling Bose–Hubbard model at $U/J = 4$ has a size-independent positive superfluid stiffness remains open. We prove three exact results:

1. **Rigorous finite-size lower bound (every $L \ge 4$, $|\phi| \le \pi$):**

```math
   E_L(\phi) - E_L(0) \ge \frac{\phi^2}{10000}\left(\frac{10}{39}\right)^L,
```
   proved across the full unbounded occupation sector via an eigenvalue-equation smoothing bound, a projected trial energy $\le 3/2$ (`49` strict coefficient checks), exact five-site star-orbit inequalities through $m = 33$ particles (`30,779` star orbits, `369` main + `25` secondary star witnesses, `80,884` strict rows), and an analytic quadratic tail bound for $m \ge 34$ (plus a standalone computation-free weaker bound).
2. **Exact reduction to a single fixed irrational twist:** Proves that the uniform small-twist superfluid stiffness question reduces to a lower bound at **any single prescribed irrational multiple of $2\pi$** (failure of the requested bound forces the entire twist-energy curve to flatten along a subsequence).
3. **Zero-twist sufficient criterion:** Expresses a sufficient condition for uniform stiffness solely in terms of the untwisted ground state and a diagonal potential.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, refuses `-O`, verifies the trial-energy certificate (`<= 3/2`), all `30,779` star orbits (`m = 1..33`), `80,884` strict star-witness rows, unbounded tail bounds, moment/path constants (`1/10000` with base `39/10`), and rejects the negative control (`7/5` trial claim).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`199` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
