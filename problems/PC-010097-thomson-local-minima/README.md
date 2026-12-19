# PC-10097 · Exact $M(2) = M(3) = M(4) = 1$ and Certified Lower Bounds on Thomson Local Minima

Partial result on OpenRSI Physics Commons problem [`PC-10097`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10097) (*Count and growth rate of local minima of the Coulomb Thomson energy*).
Uses **Python 3.12+**, `numpy`, and `python-flint` (Arb ball arithmetic, 96-bit / 160-bit precision) — single-threaded, ~9 s, ~80–84 MB peak RSS.

## Headline Result (`partial result`)

1. **Exact small-size counts (Theorem A).** $M(2) = 1$, $M(3) = 1$, and $M(4) = 1$ — proved analytically (great-circle separation for $N = 2$; Cholesky perturbation + circular convexity for $N = 3$; positive-semidefinite stress matrix + strict Jensen for $N = 4$).
2. **Certified lower bounds across 64 sizes (Theorem B).** Rigorous Arb/Krawczyk verification of `candidates.json` certifies **$153$ distinct strict, isolated local minima modulo $`O(3) \times S_N`$** across all $64$ sizes $`N \in \{3, \dots, 64, 80, 100\}`$ with zero failures and pairwise disjoint Arb energy enclosures — including $M(16) \ge 2$, $M(40) \ge 3$, $M(46) \ge 5$, $M(55), M(58), M(61), M(64), M(80) \ge 6$, and $M(100) \ge 23$.
3. **Strict regular-solid identification & directed rounding.** For $N = 4, 6, 12$, 160-bit Arb verifies both strict containment of the exact closed-form energies and rigid geometric alignment inside the Krawczyk box. Every printed `lam_lb` value is directed-rounded downward and asserted in Arb (`arb(s) <= lo_ball`).

## What Is Not Claimed

- Does **not** determine exact $M(N)$ for $N \ge 5$, prove exponential growth ($`\liminf_{N\to\infty} N^{-1} \log M(N) > 0`$), or determine the asymptotic growth rate.
- Does **not** claim first discovery of the numerical multiplicities at $N = 16, 46, 100$ (already reported numerically by Erber–Hockney 1995 and Amore et al. 2025).

## Published vs. New

- **Already published (credited):** **Amore, Figueroa, Diaz, López, and Vincent** ([arXiv:2506.08398](https://arxiv.org/abs/2506.08398), v1, 2025-06-10) report numerical counts up to $N = 150$; **Amore, Figueroa, and Ramos** ([arXiv:2512.12416](https://arxiv.org/abs/2512.12416)) and **Amore and Wales** ([arXiv:2610.08122](https://arxiv.org/abs/2610.08122)) discuss energy landscapes (listed on Physics Commons as related context); **Erber and Hockney** (1995, Fermilab-Pub-95/075-T) report numerical counts $M(16) = 3$, $M(46) = 8$, and $M(100) = 52$ counting mirror pairs separately; **Calef, Griffiths, and Schulz** ([arXiv:1504.00637](https://arxiv.org/abs/1504.00637), v2) perform non-rigorous Taylor estimates; **Cohn and Kumar** ([math/0607446](https://arxiv.org/abs/math/0607446), *J. Amer. Math. Soc.* 20, 2007) prove universal optimality of the simplex, cross-polytope, and icosahedron; **Schwartz** ([arXiv:1001.3702](https://arxiv.org/abs/1001.3702), v5) proves global optimality for $N = 5$; **Birtea and Comănescu** ([arXiv:1601.04828](https://arxiv.org/abs/1601.04828)) analyze the $N = 5$ square-pyramid saddle; **Shao, Wang, Liu, and Peng** ([arXiv:2611.17776](https://arxiv.org/abs/2611.17776)) provide integer-arithmetic energy certificates and numerically strict minima at $N = 912, 1382, 2502$; **Xie, Wu, and Xie** ([arXiv:2612.10505](https://arxiv.org/abs/2612.10505)) use Arb/Krawczyk to certify the unique stationary point inside a 5-parameter symmetric family for $N = 11$ (global uniqueness via Theorem 11.1).
- **New here:** a self-contained reproducible Arb/Krawczyk certificate bundle covering $153$ simultaneous local-minimum classes across $64$ sizes ($N = 3 \dots 64, 80, 100$) with strict input validation, directed-downward Hessian floors, 160-bit rigid solid alignments, and strict saddle/non-stationarity/reflection/mislabeled-key controls, together with the self-contained analytic proof of $M(2) = M(3) = M(4) = 1$.

## Reproduction

Requires Python 3.12+, `numpy`, and `python-flint` (tested with Python 3.12.14, `numpy 2.5.5`, `python-flint 0.9.0`; single-threaded, ~9 s, ~80–84 MB peak RSS):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -I -W error verify_all.py candidates.json
```

Verbatim deterministic output is saved in [verification_output.txt](verification_output.txt) (no timing prints; byte-identical across runs). Running with `-O` is refused (`exit 1`). Passing `--fail-control` intentionally asserts that the $N = 5$ square-pyramid saddle certifies (`exit 1`, before `SUMMARY: ALL PASS`). Any unrecognized flag exits `1`.

## Files

- `proof.md` — full proofs of Theorem A ($M(2) = M(3) = M(4) = 1$), Theorem B (Arb/Krawczyk slice & disjointness lemmas), the 64-row certified table, controls, and open scope
- `verify_all.py` — standalone rigorous Arb/Krawczyk verifier (`numpy` + `python-flint`), strict validator, directed-downward rounding, 160-bit solid alignment, and controls `ctrl-0`–`ctrl-5`
- `candidates.json` — untrusted double-precision candidate coordinates (153 configurations across 64 sizes)
- `verification_output.txt` — verbatim deterministic output (`SUMMARY: ALL PASS`)
- `log.md` — derivation, independent cross-model audit, and packaging log
- `sources.md` — verified references consulted
- `trace/` — sanitized AI activity traces (`01_solver.jsonl` and `02_extension.jsonl`) with `trace/README.md`
- `SHA256SUMS` — SHA-256 digests of all entry files except itself
