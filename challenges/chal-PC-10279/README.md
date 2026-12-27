# PC-10279 · A tighter published GHZ visibility bound

The [challenge draft](challenge.md) concerns the only numerical entry in the public catalogue's `PC-010279.settled` array. It gives a 16-setting upper bound. A paper already in the bibliography proves a strictly smaller one using 22 settings per party. The comparison affects which numerical claims count as progress. The exact threshold remains open.

| Equatorial settings per party | Verified local maximum | Visibility at equality, approximately | At visibility 0.4915 |
|---|---:|---:|---|
| 16 | 2,000,797,767,168 | 0.491599142 | Below the local bound |
| 22 | 197,360,113,906,424,909,088 | 0.491427451 | Violates the inequality |

The two scores use different integer normalizations. Compare their ratios $`L_m/Q_m`$. The 16-setting comparison refers to this particular inequality. Its failure to detect nonlocality at $0.4915$ says nothing about other measurements.

## Reproduce the certificate

Run from this directory with Python 3.10 or later. The verifier uses one process, the standard library and the published integer coefficients embedded in the script. It requires no network or external data.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_challenge.py
```

Compare the output with [verification_output.txt](verification_output.txt). The [source notes](sources.md) identify both rows of the authors' supplement, and the [audit log](log.md) records the independent checks and duplicate searches.

## Why the computation is exhaustive

Write $`T=\sum_{x,y,z=0}^{m-1} f_{x+y+z} a_x b_y c_z`$ for deterministic signs. Local mixtures cannot improve the deterministic maximum. The coefficient row satisfies $`f_{j+m}=-f_j`$. For fixed Alice and Bob signs, Charlie chooses the sign of each coefficient independently. This gives the exact sum of absolute values used in the script.

Extend each sign word antiperiodically too. Shifting Alice's and Bob's words by arbitrary integers preserves the maximum over Charlie, since shifting his word by the negative sum cancels both shifts. Indeed, the summand is periodic in each index once both the coefficient and that party's sign are included. One representative per orbit suffices for each of the first two parties, and their roles are interchangeable.

For odd $k$ modulo $2m$, write $`A_k=\sum_x a_x e^{i\pi kx/m}`$ and define $`B_k,C_k,F_k`$ similarly. Orthogonality gives

```math
T=\frac1m\sum_{k\ \mathrm{odd}}\overline{F_k}A_k B_k C_k,\qquad
\sum_{k\ \mathrm{odd}}|A_k|^2=m^2.
```

Cauchy–Schwarz first on $B,C$ and then on $\overline{F}AB,C$ gives two tests,

```math
|T|\le m\max_k |F_k A_k|,\qquad
|T|^2\le\sum_{k\ \mathrm{odd}} |F_k A_k B_k|^2 .
```

The first also holds with Bob in place of Alice. The verifier discards a word or pair only if a rigorous upper bound falls strictly below the published target. It computes every surviving pair's exact optimum and requires the largest to equal the target. This checks both attainability and the absence of a larger local value.

The verifier bounds $\pi$ by Machin's formula and alternating arctangent sums. Taylor bounds give a rational grid for each cosine with absolute error at most $10^{-18}$. Signed reflection makes $F_k$ real. For sign words the squared moduli follow from the integer autocorrelations $`r_j=\sum_x a_x a_{x+j}`$, with $`r_{m-j}=-r_j`$. All pruning uses upper enclosures including the cosine errors. The quantum score uses a two-sided enclosure. No pruning decision depends on floating-point rounding.

## Draft status

This package is local and unpublished. The personal license and credit choices in the draft are left for the contributor. The log is a redacted summary. It contains no private session transcript or hidden test data.
