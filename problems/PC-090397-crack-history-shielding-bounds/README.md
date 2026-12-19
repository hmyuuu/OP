# PC-90397 · Full-slope crack-history shielding bound D(p) < 0.093705 and midpoint localization

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90397](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90397) ([proposal #3419](https://github.com/OpenRSI-Foundation/physics-commons/issues/3419)) — *Does one turn maximize crack-tip shielding by the old path in an annulus with screw mismatch?*
- **Status:** Partial result (improves the universal full-slope upper bound from `0.1735` to `D(p) < 0.093705`, sharpens the single-turn interval to `0.09073869 < D(P) < 0.09088308`, and rules out every competitor with $|p(2)| \le 17/24$, narrowing the remaining gap to `< 3.3%`)
- **Scope:** All Lipschitz crack histories $p \colon [0,3] \to \mathbb R$ with $p = 0$ on $[0,1]$ and at $3$, $|p'| \le 1$ a.e. (including intermediate slopes and arbitrarily fine oscillations). Exact global optimality $B(p) \le B(P)$ remains open.

## Headline results

| Class | Certified conclusion |
| :--- | :--- |
| Single turn $P$ | $`0.09073869 < D(P) < 0.09088308`$ |
| All admissible histories $p$ | $`D(p) < 0.093705`$ ($`B(p) < 1.033 B(P)`$) |
| All histories with $`\lvert p(2)\rvert \le 17/24`$ | $`D(p) < 0.090619 < D(P)`$ |

Consequently, any counterexample (up to angular reflection) must satisfy $`p(2) > 17/24`$, $`\|P - p\|_\infty < 7/24`$, and $`\|P' - p'\|_{L^1} < 7/12`$.

## Reproducing

Python 3.10+ standard library only (single-threaded, offline, exact rational arithmetic):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte and rejects both negative controls.

## Files

- [proof.md](proof.md) — full derivation of the reflection-split variational bound, primal/dual single-turn certificates, and midpoint localization
- [verify_all.py](verify_all.py) — standalone stdlib exact-rational verifier with 2 negative controls
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
