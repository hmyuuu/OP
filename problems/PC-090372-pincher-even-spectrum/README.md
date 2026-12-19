# PC-90372 · Algebraic simplicity and uniqueness of the even dilation eigenvalue 4μ

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90372](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90372) ([proposal #3352](https://github.com/OpenRSI-Foundation/physics-commons/issues/3352)) — *Is dilation the only nondecaying even mode of the surface-diffusion ground-state pincher?*
- **Status:** Full solution (computer-assisted proof that $4\mu$ is isolated, algebraically simple, and the only even eigenvalue in $\mathrm{Re}\thinspace\lambda \ge 0$, uniformly over Wheeler's specified matching profiles)
- **Scope:** Linearized even operator $L_0 = F'[U] + \mu D$ on the specified matching zero cube from Wheeler (`arXiv:2608.21882v2`, Lemmas 3.6–3.7, (3.57), (D.12)) without re-proving profile existence or uniqueness. No claim is made about other profiles, nonaxisymmetric modes, or nonlinear evolution.

## Headline result

Writing $b = \lambda/\mu$, every even eigenvalue satisfies the global weighted-energy bound

```math
\mathrm{Re}\thinspace b + \frac{11}{20}|\mathrm{Im}\thinspace b| < \frac{22}{5},
```

closing the unbounded region of the closed right half-plane left open by `#3352` (certified across `3,737` finite energy intervals and `64` infinite-end bins). On the remaining closed triangle inside the right half-plane, integer-interval shooting across `101` squares (`176`-bit and `208`-bit precision) excludes every forced center plane and proves $4\mu$ is the unique, isolated, algebraically simple even eigenvalue in $\mathrm{Re}\thinspace\lambda \ge 0$.

## Reproducing

Python 3.10+ standard library only (single-threaded, offline, dyadic integer-interval arithmetic):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte, rejects all four negative controls (zero tail correction, $b = 80i$ growth test, singular shooting plane, oversized mixed minor), and ends with `PASS - only the algebraically simple even dilation for Re b >= 0`.

## Files

- [proof.md](proof.md) — full computer-assisted proof (profile domain, global weighted-energy estimate, infinite-end scaling, compact triangle cover, isolation and algebraic simplicity)
- [verify_all.py](verify_all.py) — standalone stdlib dyadic integer-interval verifier (tested at 176-bit and 208-bit precision)
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
