# PC-90394 · Dimension-independent lower bound E(H) > 7/2000 = 0.0035 for odd Chern number

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90394](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90394) ([proposal #3408](https://github.com/OpenRSI-Foundation/physics-commons/issues/3408)) — *Can extra orbitals improve the two-orbital flatness benchmark for a single Chern band?*
- **Status:** Partial result (improves the quoted universal area-bound floor `#3366` by `> 270×`, and exceeds concurrent `#3506`'s `0.0009058` bound for odd Chern numbers by `3.86×`, without invoking `#3404`)
- **Scope:** All finite Hermitian range-one matrix trigonometric polynomials $H(x,y)$ with frequencies in $\lbrace -1, 0, 1 \rbrace^2$ and arbitrary finite orbital count $N \ge 2$ whose top eigenline has **odd** Chern number. The interval $7/2000 < E(H) < (49 - 20\sqrt{6})/2 \approx 0.005102572168$ remains open.

## Headline result

```math
E(H) > \frac{7}{2000} = 0.0035.
```

- **Two complementary circles:** In each coordinate direction, odd Chern number yields both a balanced circle ($\lambda_1(M) \le d$, opposite overlap $\le 2d$) and an almost-constant circle ($\lambda_2(M) \le -\ell$, opposite overlap $\ge 1-2d$, derivative norm $\le \tau$).
- **Mixed-derivative & global energy estimate:** Evaluating corner/midpoint first-harmonic interpolants controls motion into all spectator orbitals simultaneously, independent of orbital count $N$.
- **Exact rational certificate:** On the reduced two-variable domain $(R, D) \in [0, 1/2]^2$ (area $1/4$), `verify_all.py` excludes all `1,096` boxes (`1,077` energy boxes + `19` angular boxes, max quadtree depth `7`, minimum certified energy slack $\ge 7601/500000000 > 0$).
- **Expected negative control:** At trial bound $E \le 37/10000 = 0.0037$, point $(R, D) = (3/25, 2/25)$ survives both checks after `50` passes (slack $< -9/1000$), marking the limit of this inequality system.

## Reproducing

Python 3.9+ standard library only (single-threaded, offline):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py --control-only
```

The first command matches [verification_output.txt](verification_output.txt) byte for byte (and identically under `-O`) and ends in `PASS: E > 7/2000 for odd Chern number. Strict improvement over e_* remains undecided.` The second exits `1` on the expected `0.0037` control failure.

## Files

- [proof.md](proof.md) — full analytic derivation, continuum coverage justification, and exact box rules
- [verify_all.py](verify_all.py) — standalone stdlib exact-rational interval verifier and benchmark check
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources and concurrent submission note
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
