# Reusable Proof & Verification Methods

A working synthesis of the mathematical techniques, obstruction lessons, and exact-verification practices that emerged across the verified entries in [problems/](../problems/) (see the [results table](../README.md#results)). This guide is intended as a compact checklist for approaching new open problems in quantum information, discrete geometry, coding theory, and extremal optimization.

---

## 1. Valuation-ring & characteristic- $`p`$ annihilation

**Where used:** `PC-11817`, `PC-5142`, `PC-11814`, `PC-5143`.

- **Core trick:** Unimodularity and mutually-unbiased / flat-DFT conditions are polynomial identities over $\mathbb{C}$ ($x_i y_i = 1$, $(F_+ x)(F_- y) = p$). Transfer those identities to a number field *before* choosing a prime ideal or $p$-adic valuation. (Do not assume complex conjugation preserves the chosen valuation.)
- **Universal $p$-adic bound (`PC-11817`):** Every length- $`p`$ unimodular vector with flat DFT satisfies $v(x_i / x_j - 1) \ge \frac{1}{2(p-1)}$, with no root-of-unity assumption. Comparing the order and degree of four-entry phase ratios rules out global Weyl–Heisenberg extensions for all prime squares $d = p^2$.
- **Characteristic- $`p`$ collapse:** Over characteristic $2$ (`PC-11817` for $d = 2q$), characteristic $3$ (`PC-11814` group-algebra lemmas for coupled binary–ternary AME families), or a finite prime modulus such as $101$ (`PC-5142` for Butson transitions), continuous-phase unbiasedness equations drop to **linear rank-1, support-bound, or orbit-pairing** checks.
- **When to reach for it:** Flat vectors, Hadamard / Butson / Weyl–Heisenberg matrices, MUB extensions, cyclotomic or root-of-unity constructions, stabilizer/CWS codes, and coupled local-dimension entanglement problems.

## 2. Hyperplane-arrangement root counting & generic nonextension

**Where used:** `PC-11614`.

- **Core trick:** Instead of scanning a continuous parameter family point by point, reformulate common flat vectors as critical points of a master function on a complex hyperplane arrangement.
- **Exact completeness:** Varchenko-type critical-point counts fix the exact number of complex candidate rays for generic parameters (e.g., 42,180 in $d = 10$). Isolating all complex roots at a single rational point (e.g., via Newton/Krawczyk contraction) and filtering pairwise cross-overlaps proves that *outside* a proper algebraic locus with an explicit degree bound, no physical extension exists.
- **When to reach for it:** Continuous affine / parametric Hadamard families, generic non-existence conjectures, and low-dimensional algebraic fiducial varieties (such as SIC-POVMs or parameterized MUB pairs).

## 3. Exact algebraic families & certified local-minimum tubes

**Where used:** `PC-90252` (exact family & local minimum), `PC-10097`.

- **Promoting a numerical barrier to exact algebra (`PC-90252`):** When numerical optimization stalls at a reproducible barrier, inspect the Jacobian/active-gradient rank. Rank deficiency often exposes a flat gauge direction and an exact 1-parameter algebraic family (e.g., $c = (1 + \sqrt{33}) / 16$ with exact unitarity residual $0$ and an explicit fourth basis at $\phi = 0$).
- **Two exact ways to certify a macroscopic local minimum:**
  1. *Algebraic tube certificate (`PC-90252`):* Combine normal-space quadratic forms ($Q + 20 J^\top J + 4 \sum b_\ell b_\ell^\top$), symmetry reduction, integer Bernstein matrix positive-definiteness certificates, and integer Schur complements to prove $\mu^2 > c^2 + d^2 / 1000$ for all $0 < d \le 0.008$.
  2. *Interval-arithmetic Krawczyk + symmetry quotient (`PC-10097`):* Fix continuous gauge freedom (e.g., $O(3) \times S_N$), then run a Krawczyk uniqueness test, positive-definite Hessian check over the whole box, valid-chart check, and directed energy floor (e.g., via Arb / `python-flint`) — plus exact stress-matrix / strict-Jensen proofs for the smallest sizes ($N = 2, 3, 4$).
- **When to reach for it:** Thomson/Riesz/Tammes spherical configurations, coherence/packing extremals, POVM non-projectiveness conjectures, and unexplained numerical barriers.

## 4. Spectral / Fourier Hessians vs. finite-jump non-sufficiency

**Where used:** `PC-11709`.

- **Core trick:** Around a symmetric/covariant candidate optimizer (e.g., a Weyl–Heisenberg axis state of a generalized Pauli channel), compute the exact second variation via discrete Fourier transform. A single negative quadratic direction immediately certifies symmetry breaking — and a tiny certified box around the witness yields an **open ball** of counterexamples with strict gap bounds.
- **Critical caveat:** Strict positive local curvature ($\sigma_3 > 0$) does **not** certify global optimality. In `PC-11709`, a positive-curvature axis is still strictly beaten by a finite superposition. Always pair local Hessian checks with a non-local finite-jump probe before conjecturing global optimality.
- **When to reach for it:** Channel capacities, minimum output entropy / additivity tests, covariant optimization, and symmetry-breaking thresholds around Clifford or stabilizer optima.

## 5. Low-degree relaxation blindness & impure Gram-matrix exclusions

**Where used:** `PC-10474`, `PC-90252` (lower-bound diagnostics), `PC-90329`.

- **Know where hierarchies first see phases:** Low-degree LP/SDP relaxations systematically erase phase structure:
  - In `PC-10474`, the unitary-group positive-definite bound up to degree $7$ depends on a complex Hadamard matrix *only* through its flatness $|H_{ij}|^2 = 1/d$, locking $B_{\le k}(d) = d + 1$ for all $d \ge 2$ and $4 \le k \le 7$. Phase separation ($F_6$ vs. $S_6$) first appears at degree $8$.
  - In `PC-90252`, degree-2 Gram/Lasserre relaxations collapse exactly to the Welch bound $\mu = 1/\sqrt{6}$.
  - Check analytically whether a relaxation is invariant under entrywise magnitude replacement before investing compute in it.
- **Impure / non-projective Gram bounds (`PC-90329`):** Even without assuming purity, block Knill–Laflamme relations paired with small error-Gram inequalities and shadow bounds (e.g., $f \le 1 + \sqrt{A_1 + 2 A_2}$) exclude high-weight/low-weight Pauli checks, bound independent stabilizers, and give sharp code-size limits ($K_{\mathrm{CWS}} \le 40$).
- **When to reach for it:** Quantum error-correcting codes (especially nonadditive / CWS / impure codes), sphere-packing and kissing-number harmonic-analysis bounds, and moment/SOS/NPA relaxations.

## 6. Orbit-multiplicity sparse resultants & differential uniformity

**Where used:** `PC-90252` (global lower bound), `PC-11808`, [OP-0001](OP-0001-least-d1u-target/).

- **Phase elimination + root multiplicity (`PC-90252`):** Solving orthogonality relations eliminates redundant phase variables ($50 \to 42$), while exact symmetry orbits multiply isolated root counts ($K = 2880$ via perturbation and Zariski density). Plugging both into a sparse-resultant / mixed-volume bound dramatically sharpens quantitative no-go gaps over naive determinant bounds.
- **Differentially 1-uniform (d1u) maps (`PC-11808`):** Explicit finite-group maps whose differences hit every target element at most once convert directly into exact weighted projective 2-designs from remarkably few orthonormal bases (32, 32, and 62 bases in $d = 20, 21, 33$). Pairing d1u constructions with approximate frame-potential bounds is a natural bridge to approximate-design problems (`PC-10476`).

## 7. Exact-verification & research-selection discipline

- **Fast falsification before proof:** Test small parameters, symmetry classes, and boundary cases numerically first, and separate numerical exploration cleanly from exact proof claims.
- **Primary sources & prior-art check first:** Read the primary theorem statement directly before proving a reduction; even sound, independently verified theorems lose novelty value if an older theorem already covers the tested range.
- **Exact standalone verifiers:** Prefer Python standard library (`int`, `Fraction`, exact directed integer/rational rounding, optional `python-flint` for certified intervals), guard every assertion against `-O` (`if not __debug__: raise`), include at least one failing negative-control mutation per claimed invariant, and record deterministic replay output verbatim.
- **Existential targets yield complete resolutions:** When choosing among open problems, finite existential questions ("does there exist a witness...") allow a single certified construction or finite obstruction to settle the full problem, whereas universal asymptotic conjectures typically admit only partial bounds.
