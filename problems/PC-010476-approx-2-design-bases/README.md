# PC-10476 · Minimum number of bases for approximate projective 2-designs

- **Problem:** [PC-10476](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10476) — *Minimum number of bases for approximate projective 2-designs*
- **Status:** Partial result (builds beyond accepted [#3049](https://github.com/OpenRSI-Foundation/physics-commons/issues/3049), which covered $d=2,3$ and the unsharpened shared-ray variance bound)
- **Scope:** Operator-norm approximation $(1-\varepsilon)M_H \preceq M_D \preceq (1+\varepsilon)M_H$ for uniformly weighted sets of distinct rays $D$ forming an exact 1-design from $m$ orthonormal bases in $\mathbb{C}^d$. No general closed form for arbitrary $(d,\varepsilon)$ is claimed.

## Headline results

- **Sharp dimension-7 threshold:** $m(7,\varepsilon) = 4 \iff \sqrt{3/7} \le \varepsilon < 1$ (allowing shared rays via a parity-sharpened partial-transpose bound $L(d,m)$, attained by Wootters–Fields slopes `[0,1,2,4]` while `[0,1,2,3]` fails with error $(1+\sqrt{2})/\sqrt{7}$).
- **Infinite minimal-basis families near $\varepsilon = 1$:** Explicit constructions and rigorous perturbation/cofactor proofs for every odd prime power $q$, every power of two $2^k$ (checked through $d=32$), and every composite $d = 2q$ ($q$ odd prime power; exact $\mathbb{Q}(\sqrt{-3})$ check in $d=6$ and through $d=26$).
- **Exact rational bases and intervals in $d = 4, 5, 6$:** Six certified rational witness families for $(d,m) = (4,3),(5,3),(6,4),(6,5),(6,6),(6,7)$, including the unconditional seven-basis interval $0.219 \le \varepsilon \le \sqrt{7/96}$ in $d=6$ (closing the right endpoint via our self-contained extension proof without external computer-assisted theorems).
- **MUB-triple suboptimality:** Every mutually unbiased triple in $d=4$ and $d=5$ has strictly larger operator error ($2/\sqrt{5}$ in $d=5$; exact positive root of $`625r_*^4+225r_*^2-594=0`$ in $d=4$) than the certified rational three-basis constructions.

## Reproducing

Python 3.10+ standard library only (single-threaded):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py
```

The output matches [verification_output.txt](verification_output.txt) byte for byte and rejects both negative controls (`d=6, m=7` at $\varepsilon = 109/500$ and `d=7` slopes `[0,1,2,3]`). Running with `-O` raises immediately so assertions cannot be skipped.

## Files

- [proof.md](proof.md) — full proofs, interval tables, and explicit constructions
- [verify_all.py](verify_all.py) — standalone standard-library exact verifier
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — primary literature notes and normalization checks
- [log.md](log.md) — work log and audit refinements
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
