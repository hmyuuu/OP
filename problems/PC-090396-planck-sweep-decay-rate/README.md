# PC-90396 · Exact exponential singular-value rate G = π K(1-v)/K(v) (v = 1089/7250)

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90396](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90396) ([proposal #3415](https://github.com/OpenRSI-Foundation/physics-commons/issues/3415)) — *How fast does spectral information decay in a finite-band Planck temperature sweep?*
- **Status:** Full solution (proves the limit exists and equals the exact first-pole rate $G = \pi K(1-v)/K(v)$ with $v = 1089/7250$, together with two-sided bounds $`c_1 e^{-Gn} \le \sigma_n \le c_2 e^{-Gn}`$)
- **Scope:** Full continuous operator $P_{1/10} \colon L^2([1/10, 1], dx) \to L^2([1, 6/5], dt)$ with all pole terms and prescribed unweighted Lebesgue measures.

## Headline result

```math
\lim_{n\to\infty}\frac{1}{n}\log\frac{\sigma_1}{\sigma_n}
= G = \pi\frac{K(1-v)}{K(v)} = 4.58819067861868912443\ldots,
\qquad v = \frac{1089}{7250},
```

with stronger two-sided asymptotics $`c_1 e^{-Gn} \le \sigma_n \le c_2 e^{-Gn}`$ ($n \ge 1$). Using an intermediate conformal level-curve domain $\Omega_\tau$ containing both $[1/100, 1]$ and $0$ that is mapped strictly inside itself by every higher-pole inward dilation $s \mapsto s/m^2$ ($m \ge 2$), the full pole operator factors as $`D_\alpha(X_0 + K_0)D_\beta`$ with $K_0$ compact and uniformly invertible leading sections of $X_0$, preserving the exact first-pole decay rate even with endpoint Lebesgue weights included.

## Reproducing

Python 3.10+ standard library only (single-threaded, offline, exact rational arithmetic):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte, rejects `-O`, rejects all 3 negative controls (inner-circle bound, outer-circle bound, wrong rate enclosure), certifies $`4.588190678618689124435278061921 < G < 4.588190678618689124435278061922`$, and ends with `All checks passed.`.

## Files

- [proof.md](proof.md) — self-contained proof (§§1–6): partial-fraction reduction, diagonal-factor lemma, conformal rectangle coordinates, level-curve geometry, Lebesgue endpoint weights, and elliptic integral identity
- [verify_all.py](verify_all.py) — standalone stdlib exact-arithmetic verifier with 3 negative controls
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
