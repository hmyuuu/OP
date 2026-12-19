# Work log — PC-90376

All timestamps are UTC (2026-12-19).

- **09:29Z:** Read proposal `#3376` and pinned proof `DelicateNorman/five-station-closures@113230e9` (`256 <= M_5 <= 810,496`).
- **09:30Z–09:35Z:** Observed edge-determinant sign doubling ($d = +1$ vs. $d = -1$ via multiplying upper non-star edges by $i$ and reverse edges by $-i$); separated the two families using triangle determinants $\det U^h_{ij} = d$. Found additional numerical branches near zero (rank 27/30) and moved to a common nonzero target to isolate regular persistent branches.
- **09:35Z–09:42Z:** Tightened the generic complex upper bound first to `567,296` by fixing two rows completely (three shared-column traces fix residual conjugation), then to **`403,456`** by distributing the `9` bilinear equations over the `56` balanced assignments and choosing the optimal spanning tree separately per row and assignment.
- **09:39Z–09:46Z:** At the constant nonzero target $19/20$, exact integer verification certified `1,304` classes and caught/excluded two rounding-bin artifacts by enforcing an explicit error bound on integer differences. Perturbing five of fifteen trace coordinates (Eq. (1)) split the rank-29 family into additional regular branches, yielding **71** contraction-certified representatives (`29` at $d=+1$, `42` at $d=-1$) and **`1,504`** strictly separated physical classes (`592 + 912`).
- **09:46Z–09:49Z:** Added independent two-channel matrix trace checks (`8,520`), determinant-polarization signature checks (`14,910`), exact $42\times 48$ symmetric-difference Jacobian checks for both determinant signs, and two negative controls (displaced coordinate and duplicate signature). Verified standalone exact integer replay twice with identical output.
- **09:49Z–09:50Z:** Packaged entry with GitHub GFM-safe MathJax, sanitized trajectory, exact replay under `-B -IS -W error` and `-O`, and sealed `SHA256SUMS`.
