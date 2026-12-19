# PC-11600: Single-register quantum algorithm for the Heisenberg hidden subgroup problem

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-11600
- **Status:** Partial result (explicit single-register $O(\log p)$-copy algorithm with $\widetilde O(\sqrt p)$ quantum or $\widetilde O(p)$ classical decoding, general adaptive single-register lower bound $\Omega(\log\log p)$, sharp second-order sample threshold for adaptive paired measurements, and $\Omega(\log^2 p)$ classical storage lower bound; $\mathrm{poly}(\log p)$ decoding time remains open)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Single-register algorithm for all subgroups:** With $n = \log p$, each single-register measurement uses $\mathrm{poly}(n)$ gates and $O(n)$ coset copies, reducing the hidden subgroup search to just $p$ candidates, decodable in $`O(p\,\mathrm{poly}(n))`$ classical time or $`O(\sqrt{p}\,\mathrm{poly}(n))`$ time with a fresh quantum computer (improving on the $\widetilde O(p^2)$ measurement and $\widetilde O(p^4)$ classical bounds of Radhakrishnan–Rötteler–Sen).
2. **Universal adaptive single-register lower bounds (Eq. (1)):** For $r$ adaptive batches of sizes $t_j$ ($`D = \prod_j (1+t_j)`$, $`T = \sum_j t_j`$), success probability on the $p^2$ line-subgroup family is at most $T/p + (2-1/p)^{1-1/D}p^{-2/D}$, yielding an $\Omega(\log\log p)$ lower bound for arbitrary fully adaptive single-register POVMs, an order-tight $\Theta(\log p)$ nonadaptive bound, and a separation between adaptive $\Theta(p)$ and nonadaptive $\Theta(p\log p)$ copies under binary per-copy reports.
3. **Sharp second-order threshold and classical storage for paired measurements (Eq. (2)):** For adaptive paired-coordinate measurements (with one unrestricted final copy or one axis rotation), the minimum sample budget for success $\eta \in (0,1)$ is

```math
\frac{n}{C} + \sqrt{\frac{Vn}{C^3}}\,\Phi^{-1}(\eta) + O_\eta(\log n), \qquad C = 1 - \log 2, \quad V = \frac{\pi^2}{3} - 3,
```

   while fixing axes from the start adds $n/\log 2$. Even with $p^{1/200}$ samples, paired protocols require $\Omega(n^2)$ bits of persistent classical memory.

## Files

- `proof.md` — Full proofs of the single-register algorithm, universal adaptive bounds, sharp second-order paired-measurement expansion, and storage lower bound.
- `verify_all.py` — Standalone Python 3 standard-library exact-arithmetic verifier covering subgroup enumerations ($p=2,3,5$), coset/phase/Fourier checks ($p \le 13$), residue-edge and parity-matching checks ($p \le 257$), 3,905 batch-exponent schedules, and 5 negative controls.
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.
