# PC-90124 · Improved 842-point $d = 12$ near miss and certified basin obstructions

- **Problem:** [PC-90124](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90124) — *Kissing number in dimension 12: can 842 spheres touch a central sphere?*
- **Status:** Partial result (strictly improves the live 842-point maximum-cosine benchmark; $\tau_{12} \ge 842$ vs. $\tau_{12} = 841$ remains open)
- **Scope:** Exact rational certification of $c(X)$ across all 354,061 pairs and quantitative displacement/affine obstructions around the two reference codes $X$ and $K$. Does not construct a valid 842-point kissing arrangement ($c \le 1/2$) or rule out an unrelated 842-point code.

## Headline results

- **New certified 842-point near miss:** Across all $\binom{842}{2} = 354,061$ pairs in exact integer/`Fraction` arithmetic, [candidate842.txt](candidate842.txt) satisfies:

  $$0.500899960640623805 < c(X) < 0.500899960640623806$$

  with `10,736` pairs above $1/2$ (unique maximizing pair `(213, 485)`). This strictly beats both the original Lanter benchmark (`0.500899969704`, `#1624`) and the newer live Chance Kremer code in Cohn's table (`0.500899969325`, `10,920` pairs above $1/2$; copied verbatim in [kremer842.txt](kremer842.txt)) by $c(K) - c(X) > 8.68 \times 10^{-9}$.
- **Certified kissing-basin obstructions** (conservative integer Schur-complement PD proofs, invariant under all $O(12)$ orthogonal maps and $S_{842}$ relabelings):
  - *Maximum movement:* any genuine 842-point kissing arrangement must move at least one unit vector by $> 0.029795$ from $X$ ($> 0.02969$ from $K$).
  - *Outlier-tolerant movement:* even resetting $k = 1, 2, 10$ arbitrary points, the remaining points must still move by $> 0.0168, 0.0109, 0.00246$.
  - *RMS movement:* total Frobenius displacement $> 0.32$, i.e. root-mean-square movement $> 0.32/\sqrt{842} > 0.011$ per point.
  - **Common affine maps:** exact $13\times 13$ trace/PD certificates prove no single affine transformation of $X$ can improve $c(X)$ by $\ge 8.06 \times 10^{-16}$ (and no affine map of $K$ can reach $`c(X)`$).

## Reproducing

Python 3.9+ standard library only (single-threaded, offline; keep all six `.txt` data files beside `verify_all.py`):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py
```

The output matches [verification_output.txt](verification_output.txt) byte for byte, rejects Kremer's code at target `0.500899960640624` (`8,096` violations), rejects `X` at the kissing threshold `1/2` (`10,736` violations), and rejects the indefinite matrix control. No `assert` statements are used, so `-O` runs every check identically.

## Files

- [proof.md](proof.md) — exact-arithmetic certificates, displacement derivations, and conservative Schur-complement PD proof
- [verify_all.py](verify_all.py) — standalone offline standard-library verifier
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [candidate842.txt](candidate842.txt) — improved 842-point coordinates in $\mathbb{R}^{12}$
- [kremer842.txt](kremer842.txt) — baseline Kremer coordinates (byte-identical to Cohn's table)
- [affine_source.txt](affine_source.txt), [affine_candidate.txt](affine_candidate.txt) — $13\times 13$ common-affine PD certificates
- [stress.txt](stress.txt), [rms.txt](rms.txt) — $842\times 842$ weighted-stress and RMS PD certificates
- [sources.md](sources.md) — opened benchmarks and literature
- [log.md](log.md) — work log and audit summary
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
