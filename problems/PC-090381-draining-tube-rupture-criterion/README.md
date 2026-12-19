# PC-90381 · First-derivative logarithmic obstruction to isolated middle-layer contact

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90381](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90381) ([proposal #3401](https://github.com/OpenRSI-Foundation/physics-commons/issues/3401)) — *Does only the middle liquid layer rupture in finite time in a draining tube benchmark?*
- **Status:** Partial result (proves any finite-time isolated middle-layer contact forces $`\limsup_{t\uparrow T} I(t)/\log(1/(T-t)) \ge \eta > 0`$ using only first spatial derivatives $`\lambda(t) = 1 + \|Y'\|_\infty + \|H'/\sqrt H\|_\infty`$, removing `#3401`'s extra time-derivative and fourth-derivative assumptions and requiring no prescribed algebraic thinning rate; whether the specified initial data actually produce rupture remains open)
- **Scope:** Smooth periodic solutions on length $30\pi$ with uniform core/wall separation margins $`\delta > 0`$.

## Headline result

With $`Y = (R_1, (R_2+R_3)/2)^t`$, $`H = R_3 - R_2`$, $`\lambda(t) = 1 + \|Y'\|_\infty + \|H'/\sqrt H\|_\infty`$, and $`I(t) = \int_0^t \lambda(s)^4\,ds`$,

```math
\liminf_{t\uparrow T}\min_z H(z,t) = 0
\quad\Longrightarrow\quad
\limsup_{t\uparrow T}\frac{I(t)}{\log(1/(T-t))} \ge \eta > 0,
```

so $\limsup_{t\uparrow T}(T-t)^{1/4}\lambda(t) \ge \eta^{1/4}$, and the time integral of squared maximum curvature must diverge even when common motion is singular.

## Reproducing

Python 3.10+ standard library only (single-threaded, offline, exact symbolic/rational verification):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte, refuses `-O`/`-OO`, and rejects all **4** negative controls.

## Files

- [proof.md](proof.md) — full proof of the mobility-curvature cancellation, uniform spatial estimates, and intermittent-thinning logarithmic obstruction
- [verify_all.py](verify_all.py) — standalone stdlib exact verifier with 4 negative controls
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
