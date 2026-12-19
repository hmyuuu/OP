# Work Log · PC-10474

All timestamps are UTC.

## Stage 1 — Derivation and initial exact check (2026-12-18 23:24–23:36Z)

- Read the problem statement (`PC-10474`) and the primary source BDK (`arXiv:2202.13259`, v1) plus the review by McNulty and Weigert (`arXiv:2410.23997`, v2).
- Derived **Lemma A1** (zonal Jacobi polynomial evaluation of $`\widehat{\mu}_{[H]}(\pi_j)`$ for $j = 2, 3$ yielding $c_2(d) = -1/d$ and $c_3(d) = 4/d^2$ purely from flatness) and **Lemma A2** (exhaustion of the 16-dimensional space $`E_3^M`$ for $d \ge 6$ by the trivial, $`\pi_2`$, and $`\pi_3`$ irreps), establishing **Theorem A**.
- Constructed the exact integer Gram matrix $`2 \cdot 6^4 G`$ for $F_6$ at $r = 4$ ($131$ orbits, $18{,}306$ zero-weight pairs) and certified **Theorem B** ($`T_{F_6} \succeq -\frac{1}{6} I`$, nullity $72$) using SymPy, NumPy, and `python-flint` (monic characteristic polynomial test).

## Stage 2 — Independent cross-model audit and exact stdlib extension (2026-12-18 23:37–23:43Z)

- Replayed the Stage-1 script read-only (byte-identical output, 2,776 bytes) and checked overlap against the live Physics Commons listing, contributions index, GitHub issues, and recent arXiv work (`2606.13903`, `2611.19809`).
- Identified three mathematical/exposition issues (applied during Stage 3 packaging):
  1. **P0 — empty feasible set for $0 \le k \le 3$.** Restricted Theorem A's equality statement to $4 \le k \le 7$, proved emptiness of the feasible set below degree $4$ by $M \times M$ averaging, normalized the KMW quartic by $(d+1)/(d-1)$, and explicitly stated the *nontrivial* irrep condition ($\pi \ne 1$) in the dual criterion.
  2. **P1 — characteristic polynomial sign convention.** Corrected the text to test $`(-1)^{131} p(-x) = \det(xI + X)`$ for monic $`p(x) = \det(xI - X)`$ (the Stage-1 code already used the correct sign).
  3. **P1 — scope of the weight-8 list.** Clarified that the five listed weights are the new weight-8 irreps at $d = 6$ (BDK Table 1), not an exhaustive list of all higher weights; noted that Theorem B raises the $d = 6$ necessity threshold to $`\|w\|_1 \ge 10`$.
- Added four independent exact upgrades:
  - Pure Python stdlib cyclotomic Gram builder and Bareiss fraction-free Schur PSD verifier (`rank = 59`, `nullity = 72`; `X` SHA-256 `07b9be8de9b912b459fbd185c86f7d4137530e8849eac2bfb3608193bbd5c5c5`).
  - Complete exact characteristic polynomial of $`D^{-1/2} G D^{-1/2}`$ on $`E_4^M`$, including exact integer proof that $`(-19 - \sqrt{2281})/720 > -1/6`$ via $`2281 < 101^2`$.
  - Stronger exact non-flat control $`I_3 \otimes F_2 \in U(6)`$ giving eigenvalue $-1/5 < -1/6$ on $`\pi_3`$.
  - Exact Eisenstein-integer separation witness showing $F_6$ and Tao's $S_6$ agree for $k = 1, 2, 3$ and separate at $k = 4$ ($-19/360$ vs. $-5/72$) and $k = 5$ ($-1/30$ vs. $1/36$).
- Omitted informal floating-point exploration output from the final package so every claim in `proof.md` is backed by exact arithmetic.

## Stage 3 — Packaging (2026-12-19)

- Consolidated all exact checks into a single deterministic Python 3.10+ stdlib verifier `verify_all.py` (with exact $`\mathbb{Q}[d]`$ polynomial verification of Lemma A1, Pieri branching for Lemma A2, cyclotomic $r = 3$ spectra and $M \times M$ inequivalence check, Bareiss $r = 4$ certification, full exact spectrum, Eisenstein separation witness, negative controls, `-O` refusal, and `--fail-control`).
- Re-ran twice under `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py`: byte-identical output (~1.3 s, ~45 MB peak RSS). Verified `--fail-control`, `-O`, and unrecognized-flag exits are all nonzero.
- Exported sanitized traces for both contributing sessions (`trace/01_solver.jsonl` and `trace/02_referee_verifier.jsonl`).
