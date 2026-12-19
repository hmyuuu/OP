# PC-10097: Exact Small-Size Values and Certified Lower Bounds on Local Minima of the Thomson Energy

**STATUS: PARTIAL.** The open questions remain open: exact values of $M(N)$ for $N \ge 5$, exponential growth ($`\liminf_{N\to\infty} N^{-1} \log M(N) > 0`$), and the asymptotic exponential growth rate. This entry proves:

- **Theorem A (exact values).** $M(2) = 1$, $M(3) = 1$, and $M(4) = 1$.
- **Theorem B (certified lower bounds).** For all $64$ sizes $`N \in \{3, \dots, 64, 80, 100\}`$, $M(N) \ge m(N)$ as tabulated in §3 (totaling $153$ distinct certified strict local minima modulo $`O(3) \times S_N`$, including $M(16) \ge 2$, $M(46) \ge 5$, $M(55), M(58), M(61), M(64), M(80) \ge 6$, and $M(100) \ge 23$). Every counted minimum is certified in rigorous Arb ball arithmetic (`python-flint`) to be an isolated, strict, nondegenerate local minimum modulo $O(3)$ with pairwise disjoint energy enclosures.

Primary source: P. Amore, V. Figueroa, E. Diaz, J. A. López, and T. Vincent, *Exploring the energy landscape of the Thomson problem: local minima and stationary states*, [arXiv:2506.08398](https://arxiv.org/abs/2506.08398) (v1, 2025-06-10). Its numerical counts and exponential fit are numerical observations only; nothing proved below depends on them.

Notation: for $`x = (x_1, \dots, x_N) \in (S^2)^N \setminus \Delta`$,

```math
E(x) = \sum_{1 \le i < j \le N} \frac{1}{\Vert x_i - x_j \Vert} = \sum_{1 \le i < j \le N} g(x_i \cdot x_j), \qquad g(c) = (2 - 2c)^{-1/2}.
```

The function $g$ is strictly increasing and strictly convex on $[-1, 1)$, with $`g'(c) = (2 - 2c)^{-3/2} > 0`$ and $`g''(c) = 3(2 - 2c)^{-5/2} > 0`$.

---

## 1. Theorem A: $M(2) = M(3) = M(4) = 1$

Since $E(x) \to +\infty$ as any pairwise distance approaches $0$, every nonempty sublevel set of $E$ embeds into the compact product $`(S^2)^N`$, so a global minimizer exists and $M(N) \ge 1$ for every $N \ge 2$.

### $N = 2$

Here $`E = 1 / \Vert x_1 - x_2 \Vert`$ and $`\Vert x_1 - x_2 \Vert = 2\sin(\theta/2) \le 2`$, strictly increasing for $0 < \theta < \pi$. If $x_2 \ne -x_1$, moving $x_2$ away from $x_1$ along a great circle strictly decreases $E$. Thus every local minimizer is antipodal, forming a single $O(3)$-orbit, so $M(2) = 1$.

### $N = 3$

Let $x = (x_1, x_2, x_3)$ be a local minimizer, let $X \in \mathbb{R}^{3 \times 3}$ have rows $x_i$, and let $`G = X X^T`$ be its Gram matrix ($`G_{ij} = x_i \cdot x_j`$).

1. **$G$ is singular.** Suppose for contradiction that $G \succ 0$. Let $`J = \mathbf{1}\mathbf{1}^T - I`$ (which has operator norm $2$). For sufficiently small $\varepsilon > 0$, $`G_\varepsilon := G - \varepsilon J`$ has unit diagonal and remains positive definite. Its lower-triangular Cholesky factor $`L_\varepsilon`$ ($`G_\varepsilon = L_\varepsilon L_\varepsilon^T`$) depends continuously on $\varepsilon$. Set $`Q := L_0^{-1} X`$, which satisfies $`Q Q^T = L_0^{-1} G L_0^{-T} = I`$ (so $`Q \in O(3)`$). Define $`X_\varepsilon := L_\varepsilon Q`$. Then $`X_\varepsilon X_\varepsilon^T = L_\varepsilon Q Q^T L_\varepsilon^T = G_\varepsilon`$, so the rows of $`X_\varepsilon`$ are unit vectors converging to $X$ as $`\varepsilon \to 0^+`$, with every off-diagonal inner product strictly reduced by $\varepsilon$. Since $g$ is strictly increasing, $`E(X_\varepsilon) < E(X)`$, contradicting local minimality.

2. **Reduction to a great circle.** Since $G$ is singular and the three points are distinct unit vectors, $\mathrm{rank}(G) = 2$, so $x_1, x_2, x_3$ lie on a single great circle $C$. Ordering them cyclically yields open arc gaps $`\theta_1, \theta_2, \theta_3 > 0`$ with $`\theta_1 + \theta_2 + \theta_3 = 2\pi`$. Every pair is adjacent with chord length $2\sin(\theta_k / 2)$ (even if one gap exceeds $\pi$), so $`E = \sum_{k=1}^3 f(\theta_k)`$ where $`f(\theta) = \frac{1}{2\sin(\theta/2)}`$. Since

```math
f''(\theta) = \frac{1}{8}\csc(\theta/2)\bigl(\csc^2(\theta/2) + \cot^2(\theta/2)\bigr) > 0 \qquad (0 < \theta < 2\pi),
```

   and configurations on $C$ near $x$ realize all nearby open arc triples, $`(\theta_1, \theta_2, \theta_3)`$ is a local minimizer of a strictly convex symmetric function on an open simplex, hence the unique global minimizer $`\theta_1 = \theta_2 = \theta_3 = 2\pi/3`$. This forms a single $O(3)$-orbit, proving $M(3) = 1$. ∎

### $N = 4$

Let $x = (x_1, x_2, x_3, x_4)$ be any local minimizer, let $X \in \mathbb{R}^{4 \times 3}$ have rows $x_i \in S^2$, and set $`G = X X^T`$. Define the symmetric stress matrix $`S \in \mathbb{R}^{4 \times 4}`$ by

```math
S_{ij} := g'(G_{ij}) > 0 \quad (i \ne j), \qquad S_{ii} := -\sum_{j \ne i} g'(G_{ij}) G_{ij}.
```

First-order stationarity of $E$ on $`(S^2)^4`$ requires that for each $i$, the Euclidean gradient $`\sum_{j \ne i} g'(G_{ij}) x_j`$ is parallel to $x_i$; taking the dot product with $x_i$ determines the Lagrange multiplier as $`\sum_{j \ne i} g'(G_{ij}) G_{ij} = -S_{ii}`$, so stationarity reads $SX = 0$.

1. **$S \succeq 0$ at every local minimizer.**

   *Case 1: $`\mathrm{rank}(X) \le 2`$.* Choose a unit vector $n \in \mathbb{R}^3$ orthogonal to every row of $X$. For any $`a = (a_1, a_2, a_3, a_4) \in \mathbb{R}^4`$, define the smooth spherical curve $`x_i(t) := \cos(a_i t) x_i + \sin(a_i t) n \in S^2`$. Since $x_i \cdot n = 0$, we have $`x_i(t) \cdot x_j(t) = G_{ij} + \bigl(a_i a_j - \tfrac{1}{2}(a_i^2 + a_j^2) G_{ij}\bigr) t^2 + O(t^4)`$. Local minimality yields

```math
0 \le \left.\frac{d^2}{dt^2} E(x(t))\right|_{t=0} = 2 \sum_{i<j} g'(G_{ij})\bigl(a_i a_j - \tfrac{1}{2}(a_i^2 + a_j^2) G_{ij}\bigr) = a^T S a,
```

   so $S \succeq 0$.

   *Case 2: $`\mathrm{rank}(X) = 3`$.* Since $SX = 0$, $\mathrm{rank}(S) \le 4 - 3 = 1$. Every off-diagonal entry $`S_{ij}`$ is strictly positive, so $S \ne 0$ and $`S = \sigma u u^T`$ for some $`\sigma \in \{+1, -1\}`$ and $`u \in \mathbb{R}^4`$. Then $`0 < S_{12} S_{23} S_{13} = \sigma^3 (u_1 u_2 u_3)^2`$, forcing $\sigma = +1$, hence $S \succeq 0$.

2. **Unique global minimum.** Let $`G' = \frac{4}{3} I - \frac{1}{3} \mathbf{1}\mathbf{1}^T \succeq 0`$ be the Gram matrix of a regular tetrahedron (every off-diagonal entry equals $-1/3$, every diagonal entry equals $1$). By convexity of $g$,

```math
E(G') - E(G) \ge \sum_{i<j} g'(G_{ij})(G'_{ij} - G_{ij}) = \frac{1}{2} \mathrm{tr}\bigl(S(G' - G)\bigr) = \frac{1}{2} \mathrm{tr}(S G') \ge 0,
```

   where $`\mathrm{tr}(SG) = \mathrm{tr}(X^T S X) = 0`$ and $`\mathrm{tr}(SG') \ge 0`$ since both $S$ and $G'$ are positive semidefinite. Conversely, $`\sum_{i<j} \Vert x_i - x_j \Vert^2 = 16 - \Vert \sum_{i=1}^4 x_i \Vert^2 \le 16`$, so by strict Jensen's inequality applied to the strictly convex strictly decreasing function $s \mapsto s^{-1/2}$ on $(0, \infty)$,

```math
E(G) = \sum_{i<j} \bigl(\Vert x_i - x_j \Vert^2\bigr)^{-1/2} \ge 6\left(\frac{1}{6}\sum_{i<j} \Vert x_i - x_j \Vert^2\right)^{-1/2} \ge 6\left(\frac{8}{3}\right)^{-1/2} = \frac{3\sqrt{6}}{2} = E(G'),
```

   with equality iff every pairwise squared distance equals $8/3$, i.e. $G = G'$. Combining both inequalities forces $E(G) = E(G')$ and hence $G = G'$. All regular tetrahedra form a single $O(3)$-orbit, proving $M(4) = 1$. ∎

*(Note: this direct stress-matrix argument settles $`M(4) = 1`$ analytically without needing computer certification of $`N = 4`$, though $`N = 4`$ is also verified in §3 below as a cross-check.)*

---

## 2. Theorem B: Rigorous Arb/Krawczyk Certification Method

Fix a candidate configuration $`p = (p_1, \dots, p_N)`$ with $N \ge 3$. Before any certification, `verify_all.py` validates that every JSON key is a canonical integer string, $N \ge 3$, every configuration has exact shape $(N, 3)$ with finite non-boolean numeric coordinates, and (in default mode) that the input contains the expected $64$ sizes and $153$ candidates (regression-guarded by `ctrl-5`).

- **Gnomonic gauge charts.** For each particle $i$, fix tangent basis vectors $`t_{i0}, t_{i1} \in \mathbb{R}^3`$ and put $`y_i(u_i) = p_i + u_{i0} t_{i0} + u_{i1} t_{i1}`$, $`x_i(u_i) = y_i / \Vert y_i \Vert`$. Particle $1$ is fixed ($u_1 = 0$); particle $2$ (chosen most orthogonal to particle $1$) has one free chart coordinate $`u_{2b}`$; all other particles have both coordinates free. This defines the slice map $`v \in \mathbb{R}^d \mapsto x(v)`$ ($d = 2N - 3$) and reduced energy $f := E \circ x$.
- **Closed-form derivatives.** For $`n = \Vert y \Vert`$ and $`h(u) = w \cdot x(u)`$,
  - $`\partial x / \partial u_a = t_a / n - y(y \cdot t_a) / n^3`$,
  - $`\partial^2 h / (\partial u_a \partial u_b) = -[(w \cdot t_a)(y \cdot t_b) + (w \cdot t_b)(y \cdot t_a) + (w \cdot y)(t_a \cdot t_b)] / n^3 + 3(w \cdot y)(y \cdot t_a)(y \cdot t_b) / n^5`$.
- **Four box conditions on $`B = [-r, r]^d`$ ($r \le 10^{-6}$, Arb at 96-bit precision).**
  - **(C1) Chart nondegeneracy:** $`0 \notin \det[y_i, t_{i0}, t_{i1}]`$ on $B$ for every $i$, so $`v \mapsto x(v)`$ is an immersion on $B$.
  - **(C2) Transversality:** $`0 \notin x_2 \cdot ((\hat{x}_1 \times x_2) \times J_b)`$ on $B$, where $`\hat{x}_1 = p_1 / \Vert p_1 \Vert`$ and $`J_b = \partial x_2 / \partial u_{2b}`$.
  - **(C3) Krawczyk uniqueness:** with float preconditioner $`Y \approx (\nabla^2 f(0))^{-1}`$, $`K := -Y\nabla f(0) + (I - Y\mathbf{H})B \subset \mathrm{int}(B)`$ (where $`\mathbf{H} \supseteq \{\nabla^2 f(v) : v \in B\}`$), proving by the Krawczyk–Moore–Rump theorem that $\nabla f$ has a **unique** zero $`v^\ast \in B`$.
  - **(C4) Positive definiteness:** for approximate eigenvectors $Q$ of $\mathrm{mid}(\mathbf{H})$, both $`Q^T Q`$ and $`Q^T \mathbf{H} Q`$ are strictly diagonally dominant with positive diagonal (interval Gershgorin). Thus $Q$ is invertible and every symmetric matrix in $\mathbf{H}$ is strictly positive definite by Sylvester's law of inertia.

**Lemma 1 (slice lemma).** *If (C1)–(C4) hold, then the $`SO(3)`$-orbit of $`x^\ast = x(v^\ast)`$ is an isolated critical orbit of $`E`$ and a strict local minimum modulo $`O(3)`$. Its image in the Hausdorff quotient $`((S^2)^N \setminus \Delta) / (O(3) \times S_N)`$ is an isolated point of the local-minimizer set, hence one connected component.*

*Proof.* The differential of $`\Phi : SO(3) \times x(B) \to (S^2)^N`$, $`(R, s) \mapsto Rs`$, at $`(I, x^\ast)`$ maps $`(\omega, \dot{s}) \mapsto \omega \times x^\ast + \dot{s}`$. If this vanishes, fixing particle $1$ forces $`\omega = \tau \hat{x}_1`$; particle $2$ and (C2) force $\tau = 0$ and the single chart velocity to vanish; (C1) then forces all remaining chart velocities to vanish. Since $3 + (2N - 3) = 2N$, $\Phi$ is a local diffeomorphism near $`(I, x^\ast)`$ by the inverse function theorem. Energy invariance, (C3), (C4), and strict convexity on the convex box $B$ establish strict local minimality and isolation of the critical orbit. Because $`O(3) \times S_N`$ is compact, the quotient map is open and the quotient is Hausdorff, so the orbit projects to an isolated singleton component of local minimizers. ∎

**Lemma 2 (energy disjointness).** *By the mean-value theorem on $`B`$, $`E(x^\ast) \in E(0) + \sum_k \nabla f(B)_k \cdot [-r, r]`$. Connected components of the Arb interval-overlap graph are mutually disjoint, so their count $`m(N)`$ satisfies $`M(N) \ge m(N)`$ without risk of double-counting $`O(3) \times S_N`$ copies.*

**Directed downward rounding.** Every printed `lam_lb` value below is computed directly from the Arb lower endpoint of $`Q^T \mathbf{H} Q`$'s Gershgorin margin, rounded strictly toward $-\infty$ to $4$ significant digits, and asserted in Arb (`arb(s) <= lo_ball`). The `lowest E (mid)` column is a midpoint diagnostic only; disjointness is always decided strictly in Arb before any decimal conversion.

**Exact regular-solid identification (160-bit Arb).** For $N = 4, 6, 12$, `verify_all.py` verifies both:
- **strict containment** of the exact closed-form energies $`3\sqrt{6}/2`$ (tetrahedron), $`6\sqrt{2} + 3/2`$ (octahedron), and $`30/\sqrt{2 - 2/\sqrt{5}} + 30/\sqrt{2 + 2/\sqrt{5}} + 3`$ (icosahedron) inside the certified Arb enclosures, and
- **rigid geometric alignment** placing the exact regular solid strictly inside the gauge chart box (`max|u| = 6.77e-14, 4.92e-14, 3.82e-14 < r = 1.00e-11`).

Because symmetry makes each regular solid critical, uniqueness inside the Krawczyk box proves the certified minimum equals that exact Platonic solid.

---

## 3. Certified Table (64 Sizes, 153 Minima)

All $153$ candidates passed (C1)–(C4) with zero failures and zero overlaps (`verify_all.py`, single-threaded, Arb 96-bit / 160-bit, ~9.0 s, ~80–84 MB peak RSS).

| N | Certified M(N) lower bound | Lowest E (midpoint) | Min QᵀHQ floor |
|---:|:---|:---|:---|
| 2 | **= 1** (Theorem A) | 1/2 | – |
| 3 | **= 1** (Theorem A); certified ≥ 1 | 1.73205080756888 | 1.825e-01 |
| 4 | **= 1** (Theorem A); certified ≥ 1 | 3.67423461417477 | 1.421e-01 |
| 5 | **1** | 6.47469149468816 | 8.371e-02 |
| 6 | **1** | 9.98528137423857 | 1.867e-01 |
| 7 | **1** | 14.4529774142213 | 2.905e-03 |
| 8 | **1** | 19.6752878612328 | 6.034e-02 |
| 9 | **1** | 25.7599865312698 | 3.317e-02 |
| 10 | **1** | 32.7169494601476 | 2.370e-02 |
| 11 | **1** | 40.5964505081906 | 8.227e-02 |
| 12 | **1** | 49.1652530576288 | 1.758e-01 |
| 13 | **1** | 58.8532306117024 | 1.619e-02 |
| 14 | **1** | 69.3063632966264 | 3.813e-02 |
| 15 | **1** | 80.6702441142939 | 5.423e-02 |
| 16 | **2** | 92.9116553025449 | 6.797e-02 |
| 17 | **1** | 106.050404828619 | 3.900e-02 |
| 18 | **1** | 120.084467447492 | 6.285e-02 |
| 19 | **1** | 135.089467556679 | 4.817e-03 |
| 20 | **1** | 150.881568333757 | 4.607e-02 |
| 21 | **1** | 167.641622399270 | 1.329e-02 |
| 22 | **2** | 185.287536149308 | 2.219e-02 |
| 23 | **1** | 203.930190662879 | 6.012e-02 |
| 24 | **1** | 223.347074051805 | 7.168e-02 |
| 25 | **1** | 243.812760298766 | 6.370e-03 |
| 26 | **1** | 265.133326317357 | 2.531e-02 |
| 27 | **1** | 287.302615033039 | 7.749e-02 |
| 28 | **1** | 310.491542358202 | 7.261e-02 |
| 29 | **1** | 334.634439920416 | 2.054e-02 |
| 30 | **1** | 359.603945903763 | 1.953e-02 |
| 31 | **1** | 385.530838063299 | 1.202e-01 |
| 32 | **2** | 412.261274650529 | 3.901e-02 |
| 33 | **1** | 440.204057447647 | 9.309e-03 |
| 34 | **1** | 468.904853281343 | 3.812e-02 |
| 35 | **2** | 498.569872490645 | 5.498e-03 |
| 36 | **1** | 529.122408375414 | 5.210e-04 |
| 37 | **2** | 560.618887731044 | 3.274e-02 |
| 38 | **2** | 593.038503566451 | 3.882e-02 |
| 39 | **2** | 626.389009016823 | 1.179e-02 |
| 40 | **3** | 660.675278834622 | 6.336e-03 |
| 41 | **2** | 695.916744341887 | 4.174e-02 |
| 42 | **4** | 732.078107543673 | 1.313e-02 |
| 43 | **1** | 769.190846459158 | 2.162e-02 |
| 44 | **1** | 807.174263084628 | 1.836e-02 |
| 45 | **1** | 846.188401061078 | 2.920e-02 |
| 46 | **5** | 886.167113639191 | 8.304e-03 |
| 47 | **4** | 927.059270679710 | 1.387e-02 |
| 48 | **1** | 968.713455343788 | 1.004e-01 |
| 49 | **1** | 1011.55718265357 | 9.387e-02 |
| 50 | **1** | 1055.18231472630 | 7.432e-02 |
| 51 | **2** | 1099.81929031890 | 3.846e-02 |
| 52 | **4** | 1145.41896431928 | 1.535e-02 |
| 53 | **2** | 1191.92229041622 | 8.957e-03 |
| 54 | **4** | 1239.36147472916 | 5.346e-03 |
| 55 | **6** | 1287.77272078271 | 1.550e-02 |
| 56 | **3** | 1337.09494527566 | 5.438e-02 |
| 57 | **4** | 1387.38322925284 | 1.449e-02 |
| 58 | **6** | 1438.61825064040 | 9.846e-03 |
| 59 | **4** | 1490.77333527870 | 3.158e-02 |
| 60 | **4** | 1543.83040097638 | 1.400e-02 |
| 61 | **6** | 1597.94183019899 | 2.494e-03 |
| 62 | **3** | 1652.90940989830 | 3.465e-02 |
| 63 | **2** | 1708.87968150325 | 4.645e-02 |
| 64 | **6** | 1765.80257792730 | 4.259e-02 |
| 80 | **6** | 2805.35587598120 | 3.895e-02 |
| 100 | **23** | 4448.35063433127 | 1.326e-02 |

Summary of notable certified lower bounds: $M(16) \ge 2$, $M(40) \ge 3$, $M(42), M(47), M(52), M(54), M(57), M(59), M(60) \ge 4$, $M(46) \ge 5$, $M(55), M(58), M(61), M(64), M(80) \ge 6$, and $M(100) \ge 23$.

**Strict controls (`verify_all.py`, all required to PASS).**
- **`ctrl-0`:** Regular icosahedron ($N = 12$) certifies and aligns rigidly (`max|u| = 2.58e-14 < 1.00e-11`).
- **`ctrl-1`:** $N = 5$ $C_{4v}$ square pyramid passes Krawczyk, fails (C4), exhibits **both** a strictly negative and a strictly positive interval Rayleigh quotient on the box (proving it is a genuine saddle), and aligns to the exact symmetric critical height $z \in (-0.24320104, -0.24320102)$ (`max|u| = 1.51e-08`). Passing `--fail-control` intentionally asserts this saddle certifies as a minimum and exits $1$ before `SUMMARY: ALL PASS`.
- **`ctrl-2`:** Perturbed icosahedron fails Krawczyk and has certified tangent gradient norm $`\Vert \nabla_3 E \Vert > 0.00657 > 0`$ (160-bit Arb), proving non-stationarity.
- **`ctrl-3`:** Guaranteed reflection image ($`\det Q < 0`$, nontrivial permutation) in $`O(3) \times S_{12}`$ certifies, merges with `ctrl-0` (`count_disjoint == 1`), and aligns rigidly (`max|u| = 7.51e-14`).
- **`ctrl-4`:** The two $N = 16$ certified minima have disjoint Arb enclosures (gap $> 0.008698$).
- **`ctrl-5`:** Placing the $N = 4$ tetrahedron under JSON key `"3"` is rejected by `validate_candidates` (`ValueError`).

---

## 4. What Remains Open and Context

- **Exact $M(N)$ for $N \ge 5$.** Rigorous exact counting requires ruling out any unfound local minima. Exhaustive branch-and-bound Krawczyk exclusion is one possible approach, though not logically necessary (as illustrated by the direct stress-matrix proof for $N = 4$).
- **Exponential growth and growth rate.** Finite certified lower bounds do not establish $`\liminf_{N\to\infty} N^{-1} \log M(N) > 0`$. One possible proof route is perturbative gluing/defect construction with uniform Hessian-gap control; however, in our table the certified floor already drops to `5.210e-04` at $N = 36$ and `2.494e-03` at $N = 61$.
- **Prior work (credited).** Numerical multiplicities at these sizes are well known (Erber and Hockney 1995, Fermilab-Pub-95/075-T, reported numerical counts $M(16) = 3$, $M(46) = 8$, and $M(100) = 52$ counting chiral mirror-image pairs separately — corresponding to two distinct energy levels at $N = 16$, five at $N = 46$, and multiple distinct energy levels at $N = 100$ in their Table VIII; Amore et al. 2025 report numerical counts through $N = 150$). Earlier rigorous results include universal optimality of the simplex, cross-polytope, and icosahedron (Cohn and Kumar, `math/0607446`), the five-electron global proof (Schwartz, `1001.3702`), the square-pyramid saddle analysis (Birtea and Comănescu, `1601.04828`), integer-arithmetic energy certificates with numerically strict minima at $N = 912, 1382, 2502$ (Shao, Wang, Liu, and Peng, `2611.17776`), Physics Commons issue `#1246` (certified strict local minimum for $972$ charges under Problem 27), and Arb/Krawczyk certification of the unique stationary point inside a 5-parameter symmetric family for $N = 11$ (Xie, Wu, and Xie, `2612.10505`; global uniqueness via Theorem 11.1). Our contribution is the reproducible, non-numerical-tolerance certification of simultaneous local-minimum multiplicities across $64$ sizes ($153$ distinct classes) alongside the exact proofs $M(2) = M(3) = M(4) = 1$.
