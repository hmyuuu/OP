# PC-90146 — 78.7% Tighter Upper Bound ($\limsup \mathbb{E} M_L \le (0.10383322)^6$) and All-Parity Lower Bound ($\liminf V^3 \mathbb{E} M_L \ge 1/87552$) for Cubic-Lattice Square-Plate Packings

**Partial result** for [PC-90146](https://github.com/OpenRSI-Foundation/physics-commons/issues/1793) (Physics Commons).

## Headline result

For uniformly random full packings of $2 \times 2 \times 1$ square plates on periodic even cubic tori of side $L$ ($V = L^3$), whether $`\liminf \mathbb{E} M_L > 0`$ remains open. We prove three exact results:

1. **78.7% tighter upper bound:** Using reflection/transfer-matrix trace inequalities valid for every sufficiently large even $L$ (including $L/2$ odd) without assuming move-sector ergodicity, we certify $`h = 1742297822 / 16779772821 < 0.10383322`$, giving

```math
   \limsup_{L\to\infty} \mathbb{E} M_L \le h^6 < 1254 \times 10^{-9},
```
   reducing `#1793`'s upper bound $(25/186)^6 \approx (0.1344)^6$ by **more than 78.7%** ($`h^6 / (25/186)^6 < 2126/10000`$).
2. **All-parity fluctuation lower bound:** Combining independent cube flips across all eight parity classes with exact overlap accounting (improving the single-partition coefficient $1/15925248$ by $\approx 182\times$), we prove

```math
   \liminf_{L\to\infty} V^3 \mathbb{E} M_L \ge \frac{1}{87552}.
```
3. **Simultaneous nonvanishing:** Proves that all three sublattice-order components are simultaneously nonzero with probability tending to $1$ as $L \to \infty$.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact rational upper/lower certificates, all `4,752` ordered periodic cut/axis/head cases, open-strip fillings, weighted trace inequalities across 8 even periodic lengths, the exact $4^3$ torus enumeration (`Z = 23,441,184`, `E[M] = 9711925/16386575302656`), and rejects 2 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`235` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
