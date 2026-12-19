# PC-90387 · Certified interval 0.75079472 < T_* <= 0.75575 (width 0.00495528 <= 0.005)

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90387](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90387) ([proposal #3383](https://github.com/OpenRSI-Foundation/physics-commons/issues/3383)) — *How triangular can a growing hexagonal crystal be while all six facets stay flat?*
- **Status:** Full solution (meets the requested certified width `<= 0.005`: width `0.00495528`)
- **Scope:** Instantaneous planar quasistatic Stefan growth of any bounded convex hexagon with equal attachment law ($`b > 0`$, $`\Gamma > 0`$) across all six facets, allowing unequal tip lengths and arbitrary interior dilation centers. Whether unequal cuts can exceed the threefold supremum bound `0.75082520` remains open.

## Headline results

```math
0.75079472 < T_\ast \le 0.75575 \quad (\text{width } 0.00495528 \le 0.005),
```

and for threefold-symmetric polygons (with arbitrary dilation centers):

```math
0.75079472 < T_\ast^{\mathrm{sym}} \le 0.75082520.
```

- **Lower bound (`T_* > 0.75079472`):** Explicit threefold profile at $c = 0.78492$ with positive resistance $b = 10^{-8}$, certified via Arb/ball arithmetic across $N = 65{,}536$ cells ($M = 2048$).
- **Threefold upper bound (`<= 0.75082520`):** Adaptive Arb bisection certifies $`Z > 0`$ over $[0.78495, 1]$ (with expected failing control at $c = 4/5$).
- **Universal upper bound (`T_* <= 0.75575`):** Exterior Schwarz–Christoffel prevertex parameterization on $[0, 1/2]^3$ using all three broad means, tip-0 integral, and a central subarc of broad side 2 eliminates unequal cuts and arbitrary interior centers across **4,120,397** boxes (`2,060,199` terminal leaves, max $N = 2048$) in IEEE 754 binary64 C++17 with explicit rounding margins documented in §§4–5 of [proof.md](proof.md).

## Reproducing

Requires Python 3 with `python-flint==0.9.0` and an IEEE binary64 C++17 compiler (`c++`):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -u verify_all.py > verification_output.txt
```

The driver uses no Python `assert` statements (checks raise `ArithmeticError` or abort explicitly), matches [verification_output.txt](verification_output.txt) byte for byte, rejects the `c = 4/5` control, and ends with `PASS PC-90387 4692467/6250000 3023/4000 width 61941/12500000`.

## Files

- [proof.md](proof.md) — full derivation (§§1–8), concavity/Poincaré error analysis, IEEE-754 rounding margins, and threefold construction
- [verify_all.py](verify_all.py) — standalone Python/Arb driver with embedded single-threaded C++17 subdivision loop
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
