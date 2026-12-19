# PC-90001 — Logarithmic Sub-Ballistic Upper Bound ($`M_n = O(n^2 / (\log n)^{2\alpha})`$, $`\alpha = \log 3 / \log(9/2)`$) for Strict 4D Self-Avoiding Walks

**Partial result** for [PC-90001](https://github.com/OpenRSI-Foundation/physics-commons/issues/81) (Physics Commons).

## Headline result

For uniform nearest-neighbor self-avoiding walks of $n$ steps from $0$ in $\mathbb{Z}^4$, with diameter $`D_n = \max_{i,j} \|\omega_i - \omega_j\|_\infty`$, mean squared endpoint $`M_n = E_n \|\omega_n\|_2^2`$, and $\alpha = \log 3 / \log(9/2) = 0.730\ldots$:

1. **Diameter concentration & mean-squared displacement bound:** For every $`0 < \gamma < 1`$, there exists $C_\gamma$ such that for all sufficiently large $n$,

```math
P_n\!\left(D_n > C_\gamma \frac{n}{(\log n)^\alpha}\right) \le \exp(-n^\gamma), \qquad M_n = O\!\left(\frac{n^2}{(\log n)^{2\alpha}}\right),
```
   improving the iterated-logarithm threshold $`n \exp(-c \log^* n)`$ of Arikök–Panagiotis–Pischke–Powell (`arXiv:2610.40520`, Corollary 1.3) in dimension 4.
2. **Sharpened macroscopic-speed and bridge-average bounds:** Proves $`P_n(D_n \ge v n) \le \exp(-n / T(v))`$ for $n \ge T(v) = \exp(C v^{-1/\alpha})$ (replacing an iterated exponential of height $`O(\log(1/v))`$) and $`\frac{1}{n}\sum_{j=1}^n b_j \mu^{-j} = O((\log n)^{-\alpha})`$ (replacing $`O(1/\log\log n)`$).

The conjectured logarithmic swelling asymptotic $`M_n \sim c\, n (\log n)^{1/4}`$ remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies the finite unfolding/decoder maps, normalizations, and arithmetic bounds across `113,126` height words (lengths `1..11`), all strict $\mathbb{Z}^4$ SAWs through $n = 6$ (`127,160` walks, `11,754` bridges, `42,050` swaps), `6,561` variation identities, `750` mark bounds, and `0.730 <= alpha < 0.731`, and rejects 2 negative controls (dropped suffix shift, reversed swap sign).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier for finite maps and bounds
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`167` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
