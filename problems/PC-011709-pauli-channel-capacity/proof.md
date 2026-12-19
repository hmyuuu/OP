# PC-11709: Exact Second-Order Axis Test, Certified Open Region, and Non-Sufficiency of Local Stability

**STATUS: PARTIAL.** This entry does **not** compute $C(\Lambda)$ for generic spectra or fully characterize when $`C(\Lambda) = \max_a R_a`$ across all tensor powers. It establishes four exact, pure-stdlib-verified partial results:

- **Theorem 1 (exact Hessian at any full-rank axis, odd prime $d$).** Explicit discrete-Fourier formula for the second-order variation $Q(\varphi)$ of the output von Neumann entropy at any full-rank axis state ($`-\frac{1}{d-1} < \lambda < 1`$), yielding the necessary condition $`Q \succeq 0`$ at every full-rank best axis when $`C(\Lambda) = \max_a R_a`$ (**Corollary 1**).
- **Theorem 2 (closed form for $d = 3$).** Exact closed-form smallest eigenvalue $`\sigma_3(\lambda; \mu)`$ of $Q$ in terms of the three symmetric invariants $m, V, T$ of the off-axis multipliers. This immediately explains both Physics Commons benchmark counterexamples ($d = 3$ and $d = 5$) as local instabilities.
- **Theorem 3 (certified unstable counterexample and explicit open ball outside known families).** For $d = 3$ and $\lambda = (19/50, 7/20, -6/25, -1/4)$ (Choi rank $9$, distinct multipliers, strictly CP), we certify $`\sigma_3 < -0.04752`$, an explicit witness beating the best axis by $> 0.00235489$ bits, and an explicit $L^\infty$ ball $`\|\delta\lambda\|_\infty < 10^{-7}`$ where the gap stays $> 0.00235$ bits.
- **Theorem 4 (positive curvature $`\sigma_3 > 0`$ is NOT sufficient).** For $d = 3$ and $\lambda = (33/100, 81/250, -7/100, -19/100)$ (Choi rank $9$, strictly CP, unique best axis $33/100$), we certify strictly positive Hessian $`\sigma_3 > 0.001308 > 0`$ alongside a finite superposition beating every axis by $> 0.0007101$ bits. By Ruskai–Yard Theorem 2 (`arXiv:2111.11385`), the product axis remains a strict nondegenerate local minimum at every finite copy number $n \ge 1$ while the competing product strictly beats it.

We also verify exact block-diagonality of the $n = 2$, $d = 3$ tensor-power Hessian (**Lemma 3**). All numerical inequalities use rigorous rational interval arithmetic with zero floating-point operations (`verify_all.py`).

---

## 1. Setting, Units, and Full-Rank Domain

Let $d \ge 3$ be an odd prime, $`\omega = e^{2\pi i/d}`$, $`X|k\rangle = |k+1\rangle`$, and $`Z|k\rangle = \omega^k|k\rangle`$ (indices mod $d$). The $d + 1$ canonical Weyl–Heisenberg mutually unbiased bases (MUBs) are the $Z$ basis (axis $0$) and the eigenbases of $`X Z^s`$ for $s \in \mathbb{Z}_d$ (axes $1 + s$). For $d = 3$, this is the unique complete set of MUBs up to equivalence (Brierley, Weigert, and Bengtsson, `arXiv:0907.4097`, v2).

The generalized Pauli channel is

```math
\Lambda(\rho) = \mathrm{tr}(\rho)\frac{I}{d} + \sum_{a=0}^{d} \lambda_a \left(\sum_{k=0}^{d-1} \mathrm{tr}(P_k^a \rho) P_k^a - \mathrm{tr}(\rho)\frac{I}{d}\right),
```

where $`P_k^a`$ are the rank $1$ projectors of basis $a$. Equivalently, $\Lambda(I) = I$, and for every **nonidentity** Weyl operator $`X^x Z^z`$ with $(x, z) \ne (0, 0)$,

```math
\Lambda(X^x Z^z) = \lambda_{\mathrm{line}} X^x Z^z,
```

where $\mathrm{line} = 0$ if $x = 0$, and $\mathrm{line} = 1 + (z x^{-1} \bmod d)$ if $x \ne 0$. (Verified directly from the axis-dephasing projectors in `verify_all.py`, Part 1, for $d = 3$ over $`\mathbb{Q}(\omega_3)`$ and $d = 5$ over $`\mathbb{Q}(\omega_5)`$.)

- **Complete positivity.** $\Lambda$ is completely positive (CP) iff $`-\frac{1}{d-1} \le \sum_b \lambda_b \le 1 + d \min_b \lambda_b`$. Strict inequalities give strictly positive Weyl probabilities (Choi rank $d^2$).
- **Units (nats vs. bits).** Throughout this proof, von Neumann entropies $`S(\rho) = -\mathrm{tr}(\rho \ln \rho)`$ and axis entropies $`H_{\mathrm{nat}}(q_a)`$ are in **nats** (natural logarithm). Classical rates and capacities in **bits** satisfy

```math
R_a = \log_2 d - \frac{H_{\mathrm{nat}}(q_a)}{\ln 2}, \qquad \chi(\Lambda) = \log_2 d - \frac{S_{\min}(\Lambda)}{\ln 2},
```

  since $\Lambda$ is covariant under the irreducible Weyl group.
- **Tested axis and full-rank hypothesis.** By Clifford covariance we may move any chosen axis to the $Z$ basis (other off-axis slopes permute consistently under the Clifford, though arbitrary permutations of off-axis slopes need not be symmetries for $d \ge 5$). Write $\lambda := \lambda_0$ and $\mu(s) := \lambda_{1+s}$. The output at $|0\rangle$ is $`R = \Lambda(|0\rangle\langle 0|) = \mathrm{diag}(r_0, r_1, \dots, r_1)`$, where $`r_0 = (1 + (d - 1)\lambda)/d`$ and $`r_1 = (1 - \lambda)/d`$, so $`r_0 - r_1 = \lambda`$. We assume the **full-rank** condition $`-\frac{1}{d-1} < \lambda < 1`$, so $R > 0$ and $S$ is smooth at $R$. *(Note: for the qutrit Ji slice $`(-1/2, t, -t/2, -t/2)`$ with $`|t| \le 1/2`$, the boundary multiplier $`-1/2 = -1/(d-1)`$ gives a rank-deficient output, so Theorem 1 does not apply there.)*

---

## 2. Theorem 1: Second-Order Axis Test (Any Odd Prime $d$)

Let $`\varphi = \sum_{j=1}^{d-1} \varphi_j |j\rangle`$ (with $\varphi_0 = 0$) and $`\psi_\varepsilon = (|0\rangle + \varepsilon \varphi) / \||0\rangle + \varepsilon \varphi\|`$ for real $\varepsilon$. Define:

- $`\widehat{\mu}(u) := \frac{1}{d} \sum_{s=0}^{d-1} \omega^{su} \mu(s)`$ (discrete Fourier transform of the off-axis multipliers),
- $`X_{ij} := \varphi_{i-j}\widehat{\mu}((i-j)j) + \overline{\varphi_{j-i}}\widehat{\mu}((i-j)i)`$ for $i \ne j$ (indices mod $d$), and $`X_{ii} := 0`$,
- $`L := \ln(r_0 / r_1)`$, $`\kappa(\lambda) := L / \lambda`$ for $\lambda \ne 0$ with continuous extension $`\kappa(0) := d`$ (always $\kappa > 0$), and $`\nu := 1 / r_1 = d / (1 - \lambda)`$.

**Theorem 1.** *Assume $`\Lambda`$ is CP and $`-\frac{1}{d-1} < \lambda < 1`$. Then $`S(\Lambda(|\psi_\varepsilon\rangle\langle\psi_\varepsilon|)) = H_{\mathrm{nat}}(q_Z) + \varepsilon^2 Q(\varphi) + O(\varepsilon^3)`$ (in nats), where*

```math
Q(\varphi) = \lambda L \|\varphi\|^2 - \kappa(\lambda) \sum_{i=1}^{d-1} |X_{i0}|^2 - \frac{\nu}{2} \sum_{\substack{i \ne j \\ i, j \ne 0}} |X_{ij}|^2.
```

*Proof.*

1. Expand $`|\psi_\varepsilon\rangle\langle\psi_\varepsilon| = |0\rangle\langle 0| + \varepsilon A + \varepsilon^2 B + O(\varepsilon^3)`$, with $`A = |\varphi\rangle\langle 0| + |0\rangle\langle\varphi|`$ and $`B = |\varphi\rangle\langle\varphi| - \|\varphi\|^2 |0\rangle\langle 0|`$. Setting $X = \Lambda(A)$ and $Y = \Lambda(B)$ gives $`\Lambda(\psi_\varepsilon\psi_\varepsilon^\dagger) = R + \varepsilon X + \varepsilon^2 Y + O(\varepsilon^3)`$ with $\mathrm{tr}\,X = \mathrm{tr}\,Y = 0$.

2. Since $R > 0$, differentiating $S(\rho) = -\mathrm{tr}(\rho \ln \rho)$ via the Daleckii–Krein divided-difference formula yields

```math
S(R + \varepsilon X + \varepsilon^2 Y) = S(R) - \varepsilon\,\mathrm{tr}(X \ln R) - \varepsilon^2\,\mathrm{tr}(Y \ln R) - \frac{\varepsilon^2}{2}\sum_{i,j=0}^{d-1} |X_{ij}|^2 g(r_i, r_j) + O(\varepsilon^3),
```

   where $`g(a, b) = (\ln a - \ln b)/(a - b)`$ for $a \ne b$ and $g(a, a) = 1/a$.

3. **First order vanishes** (recovering axis stationarity from Nathanson and Ruskai, `quant-ph/0611106`, Theorem 10): $A$ has zero $Z$-diagonal, every other MUB projector has constant $Z$-diagonal $1/d$, so $\mathrm{diag}_Z(X) = 0$ and $\mathrm{tr}(X \ln R) = 0$.

4. **Diagonal $Y$ term.** The same projection property gives $\mathrm{diag}_Z(\Lambda(B)) = \lambda\,\mathrm{diag}_Z(B)$, so $`-\mathrm{tr}(Y \ln R) = -\lambda\|\varphi\|^2(\ln r_1 - \ln r_0) = \lambda L \|\varphi\|^2`$.

5. **Off-diagonal $X$ term.** Expanding $`|k+x\rangle\langle k| = \frac{1}{d}\sum_b \omega^{-bk} X^x Z^b`$ for $x \ne 0$, applying $\Lambda(X^x Z^b) = \mu(b x^{-1}) X^x Z^b$, and substituting $b = sx$ yields

```math
\Lambda(|k+x\rangle\langle k|) = \sum_{t=0}^{d-1} \widehat{\mu}(xt)\,|k+t+x\rangle\langle k+t|.
```

   Applying this to $A$ produces the stated entries $`X_{ij}`$. Since $X$ is Hermitian, the pairs $(i, 0)$ and $(0, i)$ contribute equally, giving $`g(r_0, r_1) = L/\lambda = \kappa(\lambda)`$ (with limit $1/r_0 = d$ at $\lambda = 0$) and $`g(r_1, r_1) = 1/r_1 = \nu`$. ∎

**Corollary 1 (necessary condition at full-rank best axes).** *Let $`a^\ast`$ be a best axis, i.e. $`H_{\mathrm{nat}}(q_{a^\ast}) = \min_a H_{\mathrm{nat}}(q_a)`$, satisfying the full-rank condition $`-\frac{1}{d-1} < \lambda_{a^\ast} < 1`$. If there exists $`\varphi`$ with $`Q(\varphi) < 0`$, then $`S_{\min}(\Lambda) < H_{\mathrm{nat}}(q_{a^\ast})`$ and hence $`C(\Lambda) \ge \chi(\Lambda) > \max_a R_a`$. Equivalently, if $`C(\Lambda) = \max_a R_a`$, then every full-rank best axis satisfies $`Q \succeq 0`$.*

---

## 3. Theorem 2: Closed Form for $d = 3$

For $d = 3$, let the three off-axis multipliers be $\mu_0, \mu_1, \mu_2$, write $`\kappa = \kappa(\lambda)`$ and $\nu = 3/(1 - \lambda)$, and define the $S_3$-symmetric invariants:

- $`m := (\mu_0 + \mu_1 + \mu_2)/3`$,
- $`V := |\widehat{\mu}(1)|^2 = [(\mu_0 - \mu_1)^2 + (\mu_1 - \mu_2)^2 + (\mu_0 - \mu_2)^2]/18`$,
- $`T := \mathrm{Re}(\widehat{\mu}(1)^3) = (2\mu_0 - \mu_1 - \mu_2)(2\mu_1 - \mu_0 - \mu_2)(2\mu_2 - \mu_0 - \mu_1)/54`$.

**Theorem 2.** *For $`d = 3`$, any CP channel $`\Lambda`$, and any full-rank axis ($`-\frac{1}{2} < \lambda < 1`$), the eigenvalues of the quadratic form $`Q`$ (per unit $`\|\varphi\|^2`$) are each of multiplicity $`2`$, and the smaller eigenvalue is*

```math
\sigma_3(\lambda; \mu) = \kappa(\lambda^2 - m^2 - V) - \nu V - \sqrt{4\kappa^2 m^2 V + \nu^2 V^2 + 4\kappa\nu m T}.
```

*Proof.* Set $\alpha = \varphi_1$, $\beta = \varphi_2$, $`w = \widehat{\mu}(1)`$, $z = \alpha\beta$, and $`N = |\alpha|^2 + |\beta|^2`$. Theorem 1 gives $`X_{10} = m\alpha + w\overline{\beta}`$, $`X_{20} = m\beta + w\overline{\alpha}`$, and $`X_{12} = w\beta + \overline{w}\,\overline{\alpha}`$. Therefore:

- $`|X_{10}|^2 + |X_{20}|^2 = (m^2 + |w|^2)N + 4m\,\mathrm{Re}(\overline{w}z)`$,
- $`|X_{12}|^2 = |w|^2 N + 2\,\mathrm{Re}(w^2 z)`$.

Substituting into Theorem 1 (noting $`\lambda L = \kappa\lambda^2`$) gives

```math
Q(\varphi) = C N - 2\,\mathrm{Re}(z B), \qquad C := \kappa(\lambda^2 - m^2 - V) - \nu V, \qquad B := 2\kappa m \overline{w} + \nu w^2.
```

Since $|z| = |\alpha\beta| \le N/2$ with equality when $|\alpha| = |\beta|$ and the phase of $z$ is completely free, the minimum of $Q(\varphi)/N$ is exactly $C - |B|$ (and the maximum is $C + |B|$, each with real multiplicity $2$). Expanding $|B|^2$ using $`w^3 + \overline{w}^3 = 2T`$ yields the formula above. (Permuting $\mu_0, \mu_1, \mu_2$ multiplies $w$ by a cube root of unity or conjugates it, leaving $m, V, T$ invariant.) ∎

In `verify_all.py` (Part 2), the $4 \times 4$ real symmetric Hessian matrix $`M(\kappa, \nu)`$ built directly from the axis-dephasing projectors over $`\mathbb{Q}(\omega_3)`$ is checked to satisfy $`(M - CI)^2 = (4\kappa^2 m^2 V + \nu^2 V^2 + 4\kappa\nu m T) I`$ **identically** as polynomials in $\kappa, \nu$, both for a generic CP tuple and for an admissible CP tuple with $\lambda = 0$ ($\kappa(0) = 3$).

**Consistency with known families.**
- For depolarizing noise ($\lambda = \mu_0 = \mu_1 = \mu_2$), $V = 0$ and $m = \lambda$, so $Q \equiv 0$ identically (`verify_all.py`, Part 6).
- For Siudzińska-type spectra $(\lambda; \mu, \mu, \mu)$, $V = T = 0$ and $m = \mu$, giving $`\sigma_3 = \kappa(\lambda^2 - \mu^2)`$. Thus the distinguished axis has nonnegative second variation iff $|\lambda| \ge |\mu|$. *(Siudzińska's upper bound is Theorem 2, Eq. (32) of `arXiv:1908.03917`; the exact same-sign capacities are Eqs. (41)–(42).)*

---

## 4. Certified Counterexamples and Open-Ball Proof

All entropy and curvature bounds below are proved by exact polynomial arithmetic over $`\mathbb{Q}(i\sqrt{3})`$ and rigorous rational interval arithmetic (22-digit outward-rounded brackets via $2\,\mathrm{atanh}$ with an explicit geometric tail bound, `verify_all.py`).

### 4.1 Physics Commons benchmark examples

- **$d = 3$:** $\lambda = (9/25, -9/50, 33/100, -6/25)$ is strictly CP with unique best axis $9/25$. Rigorous interval arithmetic gives $`\sigma_3 \in [-0.01464924257892, -0.01464924257891] < 0`$.
- **$d = 5$:** $\lambda = (9/25, 33/100, -1/5, -1/5, -1/5, -1/5)$ is strictly CP with unique best axis $9/25$. At the integer tangent vector $`\varphi = |1\rangle + |4\rangle`$, Theorem 1 (cross-checked directly over $`\mathbb{Q}(\omega_5)`$) gives $`Q(\varphi)/\|\varphi\|^2 \in [-0.04544016296071, -0.04544016296070] < 0`$.

By Corollary 1, both published failures follow immediately from local second-order instability at the best axis.

### 4.2 Theorem 3: Certified unstable counterexample and open ball

Let $d = 3$ and $\lambda = (19/50, 7/20, -6/25, -1/4)$.

- **Admissibility and distinctness from known families.** Here $\sum_b \lambda_b = 6/25$ lies strictly inside $(-1/2, 1/4)$, with CP slack $1/100$. The nine Weyl weights are $`37/225`$ (identity) and $`19/90, 181/900, 1/225, 1/900`$ (each appearing twice), all strictly positive — so the Choi rank is $9$ (full). Thus $\Lambda$ is neither depolarizing, nor Siudzińska-type, nor a proper-support difference-set channel of Ji (`arXiv:2608.20726`, §§4–6; in particular, the qutrit Ji slice has a multiplier $-1/2$), nor coset-ordered in the sense of Amosov (`arXiv:2103.08515`, §5, Eqs. (15)–(16), because every non-identity line subgroup has identical nonconstant multisets on the other two cosets).
- **Local instability and finite witness.** The unique best axis is $19/50$, with $`\sigma_3 \in [-0.04752114184502, -0.04752114184501] < 0`$. For the pinned input $`|\psi\rangle \propto (500, -4 - 51i\sqrt{3}, 51i\sqrt{3})^T`$, exact mixing of all nine Weyl conjugations over $`\mathbb{Q}(i\sqrt{3})`$ yields the characteristic polynomial of $`\Lambda(|\psi\rangle\langle\psi|)`$:

```math
x^3 - x^2 + \frac{304363376450873}{1058325703260000} x - \frac{5638524438816100779}{234262158292773100000}.
```

  Isolating all three roots to width $< 10^{-69}$ gives the strictly outward-rounded bounds

```math
S(\Lambda(|\psi\rangle\langle\psi|)) < 0.96291736550959878 \text{ nats} < 0.96454965174851417 \text{ nats} < H_{\mathrm{nat}}(q_Z),
```

  certifying $`C(\Lambda) \ge \max_a R_a + 0.00235489126219 \text{ bits}`$.
- **Explicit open ball.** For any perturbation with $`\|\delta\lambda\|_\infty < \delta := 10^{-7}`$: the upper CP slack changes by at most $7\delta$ and the lower by at most $4\delta$ (both strictly smaller than $1/100$); for any fixed input, each dephased state has trace distance at most $4/3$ from $I/3$, so the output shifts in trace norm by at most $16\delta/3$; throughout the segment, every eigenvalue of the witness output and every axis output (minimum eigenvalue across all four axes is $1/6 > 3/20$) remains strictly above $3/20$ (where $`-\ln(3/20) < 2`$, verified in `verify_all.py`, so $|1 + \ln x| < 1$); integrating the trace derivative bounds the total gap loss by $32\delta/3$ nats. Therefore every spectrum in the $L^\infty$ ball $`\|\delta\lambda\|_\infty < 10^{-7}`$ is strictly CP and satisfies $`C(\Lambda) > \max_a R_a + 0.00235335 \text{ bits}`$.

### 4.3 Theorem 4: Strict positive curvature $`\sigma_3 > 0`$ is NOT sufficient

To test whether $`Q \succ 0`$ at a unique best axis suffices for $`C(\Lambda) = \max_a R_a`$, consider $d = 3$ and

```math
\lambda = \left(\frac{33}{100}, \frac{81}{250}, -\frac{7}{100}, -\frac{19}{100}\right), \qquad |\psi\rangle = \frac{1}{\sqrt{1068}}\begin{pmatrix}30 \\ -3 + 5i\sqrt{3} \\ -6 - 4i\sqrt{3}\end{pmatrix}.
```

- Here $-1/2 < 197/500 < 43/100$, all nine Weyl weights (`149/750` single; `133/750, 263/1500, 11/250, 1/250` doubled) are strictly positive (Choi rank $9$), and the unique best axis is $33/100$.
- The exact Hessian at the best axis is **strictly positive definite**: $`\sigma_3 \in [0.00130827589454, 0.00130827589455] > 0`$.
- Yet the finite superposition $|\psi\rangle$ yields exact characteristic polynomial

```math
x^3 - x^2 + \frac{1778545199}{5940750000} x - \frac{31882477480699}{1189635187500000},
```

  with certified outward-rounded bounds

```math
S(\Lambda(|\psi\rangle\langle\psi|)) < 0.996560990643155129 \text{ nats} < 0.997053195104282297 \text{ nats} < H_{\mathrm{nat}}(q_Z),
```

  strictly beating every axis by more than $0.00071010093517$ bits. Thus $`C(\Lambda) > \max_a R_a`$ even though every full-rank best axis is a strict nondegenerate local minimum. By Ruskai–Yard Theorem 2 (`arXiv:2111.11385`, v4), $|0\rangle^{\otimes n}$ remains a strict nondegenerate local minimum of $`S(\Lambda^{\otimes n})`$ at every finite copy number $n \ge 1$, while $|\psi\rangle^{\otimes n}$ strictly beats it.

---

## 5. Tensor-Power Block Structure (Lemma 3)

**Lemma 3.** *Assume $`\Lambda`$ is CP and $`-\frac{1}{d-1} < \lambda < 1`$. On the tangent space at $`|0\rangle^{\otimes n}`$, decompose a perturbation as $`\xi = \sum_{\emptyset \ne S \subseteq [n]} \xi_S`$, where $`\xi_S`$ is supported on basis kets $`|j_1 \dots j_n\rangle`$ with $`j_i \ne 0 \iff i \in S`$. Then the second-order variation (Hessian) of $`S(\Lambda^{\otimes n})`$ at $`|0\rangle^{\otimes n}`$ is block-diagonal in $`S`$, and each singleton block ($`|S| = 1`$) equals the single-copy quadratic form $`Q`$ of Theorem 1.*

*Proof.*
1. **Linear $X$ cross terms vanish.** For a single site, $\Lambda(|k\rangle\langle 0|)$ ($k \ne 0$) and $\Lambda(|0\rangle\langle k|)$ have zero diagonal, while $\Lambda(|0\rangle\langle 0|) = R$ is diagonal. Hence every nonzero matrix entry of $`X_S = \Lambda^{\otimes n}(|\xi_S\rangle\langle 0^{\otimes n}| + \mathrm{h.c.})`$ is off-diagonal on **precisely** the sites in $S$. For $S \ne S'$, $`X_S`$ and $`X_{S'}`$ have disjoint supports and therefore zero cross term in the entrywise divided-difference form $`\sum_{i,j} (X_S)_{ij}^\ast (X_{S'})_{ij} g(r_i, r_j)`$.

2. **Second-order $Y$ cross terms vanish.** For $S \ne S'$, the operator $`\Lambda^{\otimes n}(|\xi_S\rangle\langle \xi_{S'}|)`$ has an off-diagonal factor at **every** site in the symmetric difference $`S \triangle S' \ne \emptyset`$ (and possibly also in $`S \cap S'`$). Hence its diagonal vanishes identically, so its trace against $`\ln(R^{\otimes n})`$ is zero. The normalization cross term $`\langle \xi_S, \xi_{S'}\rangle\,\mathrm{tr}(R^{\otimes n}\ln R^{\otimes n})`$ vanishes by orthogonality.

3. **Singleton blocks reduce to Theorem 1.** For $|S| = 1$, each spectator site contributes a diagonal probability $p$ from $R$ (summing to $1$). Since $p^2 g(pa, pb) = p g(a, b)$ and $`\ln(R^{\otimes n})`$ is additive on products, summing over spectators yields exactly the single-copy form $Q$ (cf. Ruskai and Yard, `arXiv:2111.11385`, Lemma 8, for the two-factor Hessian splitting). ∎

In `verify_all.py` (Part 5), the full $16 \times 16$ exact $n = 2$, $d = 3$ tangent-space Hessian over $`\mathbb{Q}(\omega_3)`$ for Counterexample 1 splits as $4 + 4 + 8$, with every cross-support $Y$ entry and every cross-support $X$-Gram entry (grouped by every distinct eigenvalue-weight pair) verified to be **exact `0`**, and both $|S| = 1$ blocks verified to equal the single-copy $`M(\kappa, \nu)`$ identically.

Consequently, whenever $Q$ has a negative direction at a best axis, $|0\rangle^{\otimes n}$ is locally unstable at every copy number $n \ge 1$. Theorem 4 shows that the converse fails even at $n = 1$.

---

## 6. Exact Controls and What Remains Open

**Controls (`verify_all.py`, Part 6).**
- **Depolarizing CP channel $(1/5, 1/5, 1/5, 1/5)$:** $`M_\kappa = M_\nu = 0`$ identically ($Q \equiv 0$).
- **Siudzińska same-sign CP control $(19/50, 1/5, 1/5, 1/5)$:** $`\sigma_3 \in [0.28664657706125, 0.28664657706126] > 0`$; the perturbed witness $(32, 1, 0)^T$ yields exact cubic $`x^3 - x^2 + \frac{749362889}{2626562500} x - \frac{11115477707}{443232421875}`$ and strictly **loses** to the best axis by $`[-0.00040300915786, -0.00040300915785]`$ bits. (Passing `--fail-control` intentionally asserts that this state beats the best axis, exiting $1$.)
- **Missing $T$ control on the $d = 3$ benchmark:** dropping $4\kappa\nu m T$ shifts $`\sigma_3`$ from $`[-0.01464925, -0.01464924]`$ to $`[-0.04580181, -0.04580180]`$ (error $> 0.0311$).
- **Non-CP rejection control:** `require_cp` raises `ValueError` on $(3/10, 1/5, -3/10, -9/20)$ (sum $-1/4 > 1 + 3(-9/20) = -7/20$).

**What remains open.**
- Computing the exact value of $C(\Lambda)$ on generic unstable spectra (we prove strict lower bounds $`C(\Lambda) > \max_a R_a`$, not exact capacities).
- Characterizing all spectra for which $`C(\Lambda) = \max_a R_a`$ holds across every tensor power $`\Lambda^{\otimes n}`$ (Theorem 4 proves $`\sigma_3 > 0`$ is insufficient even for $n = 1$).
- Extending the closed-form analysis to $d \ge 5$ and prime-power dimensions $d = p^k$ ($k \ge 2$).
