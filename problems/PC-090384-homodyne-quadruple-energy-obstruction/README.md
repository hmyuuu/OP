# PC-90384 · Explicit quadruple energy bounds, O(mL²) integer budget, and residual-packet obstruction

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90384](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90384) ([proposal #3367](https://github.com/OpenRSI-Foundation/physics-commons/issues/3367)) — *Does every finite set of homodyne angles admit orthogonal pure states of finite energy with identical data?*
- **Status:** Partial result (independent construction overlapping concurrent `#3518` on four-direction Schwartz existence, while adding three distinct quantitative/structural results detailed below)
- **Scope:** Any finite list of quadrature directions that is projectively equivalent to rational slopes with at most one unrestricted extra line (including every set of $\le 4$ directions), plus integer-direction lists of size $m$. General finite lists (such as $\lbrace 0, 1, \infty, \pi, \pi^2 \rbrace$) remain open.

## Headline results

1. **Explicit quadruple energy bounds (and `< 56` for $\lbrace 0, 1, \infty, \pi \rbrace$):** For any four distinct angles with $`\mu = \min_{i<j}|\sin(\theta_i - \theta_j)|`$, the construction yields **a reflection-exchanged orthogonal Schwartz pair** with

```math
E(f) = E(g) < \frac{375\pi}{\mu}.
```

   For the transcendental test case $\lbrace 0, 1, \infty, \pi \rbrace$, exact rational bounds on the polynomial form-domain packet give **a pair** with $`55.927 < E(f) = E(g) < 55.928 < 56`$, persisting under smooth Schwartz approximation. For the broader projective class (any finite rational-equivalent list plus at most one unrestricted line), the construction also yields a reflection-exchanged pair and arbitrarily large $2^r$-state orthonormal families; no common energy ceiling is asserted for these multi-state families (indeed, $n$ orthonormal states always have total energy $\ge n^2$), and the $375\pi/\mu$ bound (Eq. (7) of [proof.md](proof.md)) is proved for quadruples, not for longer lists.
2. **Improved $O(mL^2)$ integer-direction energy budget:** Using a $p$-component vector-valued Zak transform, for **any** prime $p$ omitting a line in $\mathbb{F}_p^2$ there exist $p$ orthonormal Schwartz partners each with $`E < \pi p L^2 + \pi/(2pL^2)`$; choosing a prime $m \le p \le 2m$ (by Bertrand's postulate) yields the uniform comparison $`E < 2\pi m L^2 + \pi/(4L^2)`$ (Eq. (8) of [proof.md](proof.md)), improving `#3367`'s $\pi/2 + 16\pi m^2 L^2$ bound.
3. **Baire-residual individual-packet obstruction:** On any fixed closed square $K$ inside the open Zak cell, a Baire-residual set of smooth packets $G \in C_K^\infty(\mathbb{R}^2; \mathbb{C})$ forces any two finite linear combinations of Weyl translates of $Z^{-1}G$ sharing laws on two distinct irrational slopes to be proportional — **even when coefficients, shifts, and slopes depend on $G$**. Every 4-subset of $\lbrace 0, 1, \infty, \pi, \pi^2 \rbrace$ has transcendental cross ratio, placing it outside the construction in every projective frame.

*Relation to concurrent submission `#3518`:* Pending issue [#3518](https://github.com/OpenRSI-Foundation/physics-commons/issues/3518) (posted `2026-12-19T09:42:11Z`, reviewed in `#3525`) also constructs Schwartz partners for any four lines / one-exceptional-line projective class (with $O(9^d)$ energy for $2^d$ states) and proves proportionality for fixed Weyl sums over varying seeds. This independent run (`09:29:40Z–09:50:11Z`) adds the explicit $375\pi/\mu$ and `< 56` bounds, the $O(mL^2)$ vector-Zak budget, and the stronger packet-dependent Baire-residual obstruction.

## Reproducing

Python 3.10+ standard library only (single-threaded, offline):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte (and identically under `-O`), passing all exact Machin/polynomial/Laurent/frame/vector-Zak/chirp/support checks and rejecting all three negative controls (widened packet, wrong translate sign, and measured residue line).

## Files

- [proof.md](proof.md) — full proofs (§§1–7) and verification scope (§8)
- [verify_all.py](verify_all.py) — standalone stdlib exact verifier and 3 negative controls
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources and concurrent submission note
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
