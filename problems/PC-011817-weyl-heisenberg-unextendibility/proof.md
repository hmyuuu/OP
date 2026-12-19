# PC-11817 · Strong Unextendibility of the Global Weyl–Heisenberg Family in All Prime Squares and Seven Dimensions $2q$

For the fixed global operators of [PC-11817](https://openrsi.foundation/openrsi-physics/commons/p/PC-011817/), write $\mathcal{B}_d$ for the eigenbases of $Z$ and $XZ^j$, $0 \le j < p$, where $p$ is the smallest prime divisor of $d$.

## Result and scope

**Theorem 1.** For every prime $p$, there is no unit vector in $\mathbb{C}^{p^2}$ unbiased to $\mathcal{B}_{p^2}$.

**Theorem 2.** For every prime $q \in \lbrace 3, 5, 7, 11, 13, 17, 19 \rbrace$ and $d = 2q$, there is no unit vector in $\mathbb{C}^d$ unbiased to $\mathcal{B}_d$. In particular this proves strong unextendibility for $d = 22, 26, 34, 38$.

Theorem 1 has a self-contained analytic proof independent of computation. Theorem 2 reduces to an exhaustive finite-field check isolated in the support lemma of Section 2.1 and verified in Section 3. Both results rule out arbitrary additional orthonormal bases because even a single unbiased vector cannot exist. The general existence question over **all** composite dimensions $d$ remains open (this is a `partial result`).

## Related work and scope

- **Grassl, McNulty, Mišta, and Paterek** ([arXiv:1611.08962](https://arxiv.org/abs/1611.08962), Phys. Rev. A 95, 012118 (2017), §V, Eqs. 22–25) introduce the global family $\mathcal{B}_d$ and report strong unextendibility for the even composites through $d = 16$. Their separate three-basis examples for $d = 9$ and $d = 15$ differ from the four-basis family $\mathcal{B}_d$ studied here.
- **Distinct unextendible-MUB families:**
  - Hegde and Mandayam ([arXiv:1508.05892](https://arxiv.org/abs/1508.05892)) construct $\mathbb{Z}_p \times \mathbb{Z}_p$ tensor-product sets of $p^2 - p + 1$ or $p^2 - p + 2$ bases (weak unextendibility proved; strong unextendibility suggested numerically).
  - Szántó ([arXiv:1502.05245](https://arxiv.org/abs/1502.05245)) proves strong unextendibility for Galois MUB sets of $p^2 - 1$ bases ($d = p^2$, $p = 2, 3, 5, 7, 11$; Theorem 4) and for $p^2 - p + 2$ bases when $p \equiv 3 \pmod{4}$ (Corollary 3).
  - Mandayam, Bandyopadhyay, Grassl, and Wootters ([arXiv:1302.3709](https://arxiv.org/abs/1302.3709)) construct sets of $d/2 + 1$ bases from Pauli classes in $d = 4, 8$ (showing specific examples are strongly unextendible).
  - All three constructions are inequivalent to the cyclic global $`\mathbb{Z}_{p^2}`$ family $`\mathcal{B}_{p^2}`$ studied here (for example, triple-product phase-invariant orders are $\lbrace 1, 8 \rbrace$ vs. $\lbrace 1, 2, 4 \rbrace$ at $d = 4$, $\lbrace 1, 9 \rbrace$ vs. $\lbrace 1, 2, 3, 6 \rbrace$ at $d = 9$, and $\lbrace 1, 25 \rbrace$ vs. $\lbrace 1, 2, 5, 10 \rbrace$ at $d = 25$).
- **Other related references:** McNulty and Weigert ([arXiv:2410.23997](https://arxiv.org/abs/2410.23997), §6.10, Conjecture 6.2) survey $\mathcal{B}_d$ and report the fixed four-basis cases $d = 9$ and $d = 15$; Yang, Liu, Li, and Deng ([arXiv:2611.21188](https://arxiv.org/abs/2611.21188)) settle $d = 10$ only (all product triples and the Fourier pair); Damski and Życzkowski ([arXiv:2611.18232](https://arxiv.org/abs/2611.18232)) construct $p + 1$ MUBs for $d = pq$ without proving unextendibility; and the unrefereed Zenodo preprint ([record 24803795](https://zenodo.org/records/24803795)) treats $d = 6$ and $d = 15$.

**What is new here:** Theorem 1 gives a computer-free proof for every prime square $d = p^2$ (new for all $p \ge 5$, i.e., $d = 25, 49, 121, \ldots$, and a new computer-free proof for $d = 4, 9$). Theorem 2 extends the exact strong-unextendibility classification to $d = 22, 26, 34, 38$, while Section 4 exhibits an explicit $q = 31$ obstruction showing that the auxiliary support lemma fails beyond the checked range.

### Conventions for reduction

We use a valuation $v$ above a prime $\ell$, normalized by $v(\ell) = 1$, with $v(0) = +\infty$. Write $\mathcal{O}$ for its valuation ring and use a bar in Section 1 for reduction to the residue field $k$. We can work in a number field, enlarging it as necessary: all existence conditions are polynomial equations in real and imaginary parts with real algebraic coefficients, so the transfer principle for real closed fields yields a real algebraic solution whenever a real one exists. Equivalently one can treat the vector and its conjugate as independent variables in the polynomial identities below and apply the weak Nullstellensatz over $\overline{\mathbb{Q}}$. We apply conjugation **before** choosing a valuation and never assume conjugation preserves that valuation.

For a primitive $\ell^a$-th root $\xi$,

```math
v(\xi - 1) = \frac{1}{\ell^{a-1}(\ell - 1)}.
```

Indeed $\xi$ reduces to $1$, the geometric factors $(1 - \xi^j)/(1 - \xi)$ for $j$ prime to $\ell$ are units, and the product of $1 - \xi^j$ over these exponents is $\Phi_{\ell^a}(1) = \ell$.

## 1. Prime squares

### 1.1 A valuation bound for a flat Fourier transform

Let $\omega = \exp(2\pi i/p)$, take $\ell = p$, and choose $h^2 = \omega - 1$. Thus $v(h) = 1/(2(p-1))$. For a sign $\epsilon = \pm 1$, set

```math
(F_\epsilon x)_s = \sum_{n=0}^{p-1} \omega^{\epsilon sn} x_n.
```

**Lemma.** Suppose $x_n y_n = 1$ for all $n$ and

```math
(F_+ x)_s (F_- y)_s = p \qquad (0 \le s < p).
```

Then $v(x_i/x_j - 1) \ge v(h)$ for every $i, j$. In particular this applies to a sequence of phases whose unnormalized Fourier transform has constant modulus $\sqrt{p}$, with $y_n = \overline{x_n}$ in the complex sense. All sequences in this lemma are taken in a number field containing the displayed constants.

**Proof.** Represent a length $p$ vector by the unique polynomial $f$ of degree $< p$ whose values at $hn$ are its entries. Coordinatewise multiplication of vectors is multiplication modulo

```math
M(T) = \prod_{n=0}^{p-1} (T - hn).
```

Integral polynomial representatives therefore multiply on reduction in $k[T]/(T^p)$.

In this representation the operator $h^{-(p-1)} F_\epsilon$ has integral matrix and reduces to a reversal of monomials, with nonzero multipliers

```math
T^i \longmapsto -\frac{\epsilon^{p-1-i}}{(p-1-i)!} \thinspace T^{p-1-i}. \tag{1}
```

For the plus sign, the transformed samples on input $T^i$ are

```math
\sum_{l \ge 0} h^{i + 2l - (p-1)} \sum_{n=0}^{p-1} n^i \binom{ns}{l}.
```

The sum is finite. Interpolate the inner sum in $s = 0, \ldots, p-1$, then replace $s$ by $T/h$. Interpolation in $s$ uses only unit denominators and produces a polynomial of degree at most $p-1$, so every output monomial $T^j$ satisfies $j \le p-1$. For $l \ge p$, even after losing $p-1$ powers of $h$, the exponent satisfies

```math
i + 2l - (p-1) - j \ge 0 + 2p - (p-1) - (p-1) = 2 > 0,
```

so every such term has strictly positive valuation and vanishes on reduction. For $l < p$ the inner polynomial has degree at most $l$. If $i + l < p - 1$, all its coefficients are multiples of $p$ in $\mathcal{O}$ by the power sums over $\mathbb{F}_p$ (including the constant power sum $p$), gaining $2(p-1)$ powers of $h$. Otherwise the coefficient of $T^j$, $j \le l$, has exponent

```math
i + 2l - (p-1) - j = (i + l - (p-1)) + (l - j) \ge 0.
```

Only $j = l = p - 1 - i$ survives, with coefficient $(1/l!) \sum_n n^{p-1} = -1/l!$ in $k$. For the minus sign use $\omega^{-1} - 1 = -h^2/\omega$ instead. This proves (1).

Scale $x, y$ reciprocally so $x_0 = y_0 = 1$. Let $f, g$ represent them and let $\alpha, \beta$ be their respective minimum coefficient valuations (both at most zero). Divide each polynomial by a coefficient attaining its minimum, giving integral representatives with nonzero reductions $A, B$. If $\alpha + \beta < 0$, the product of the normalized vectors reduces to zero. The product after applying the two scaled Fourier operators also reduces to zero, since $p/h^{2(p-1)}$ is a unit. Thus

```math
\mathrm{ord}_T A + \mathrm{ord}_T B \ge p, \qquad (p - 1 - \deg A) + (p - 1 - \deg B) \ge p
```

by (1). These inequalities are incompatible because order is at most degree. Hence $\alpha = \beta = 0$. In particular $x_n = f(hn) \in 1 + h\mathcal{O}$, proving the ratio bound. $\square$

### 1.2 The grid forced by the global operators

Put $\zeta = \exp(2\pi i/p^2)$, so $\zeta^p = \omega$. The orthonormal basis

```math
\vert r, s \rangle = p^{-1/2} \sum_{t=0}^{p-1} \omega^{st} \vert r + pt \rangle \qquad (0 \le r, s < p)
```

diagonalizes $Z^p, X^p$ with eigenvalues $\omega^r, \omega^{-s}$, respectively. Up to a scalar $(XZ^j)^p = X^p Z^{jp}$, whose eigenspaces are the lines $jr - s = \mathrm{constant}$ on this grid; those of $Z^p$ are the lines $r = \mathrm{constant}$.

If $\psi$ is unbiased to $\mathcal{B}_{p^2}$, the probability in each of these rank $p$ eigenspaces is $1/p$, by summing probabilities in the corresponding original basis. These are all $p + 1$ directions of the affine plane. The $p + 1$ lines through a point count that point $p + 1$ times and every other point once, so $1 + p \vert \langle r, s \vert \psi \rangle \vert^2 = (p + 1)/p$. In particular

```math
A_{rs} = p \langle r, s \vert \psi \rangle, \qquad \vert A_{rs} \vert = 1.
```

Flatness in the $Z$ and $X$ bases now takes a concrete form. The computational amplitude at $r + pt$ and the Fourier amplitude at $s + pl$ are respectively

```math
\frac{1}{p\sqrt{p}} \sum_{b=0}^{p-1} A_{rb} \omega^{bt}, \qquad \frac{1}{p\sqrt{p}} \sum_{a=0}^{p-1} A_{as} \zeta^{-as} \omega^{-al}.
```

The second formula follows by summing over $t$ in the length $p^2$ Fourier transform. Hence every row of $A$ and every column of $B_{rs} = \zeta^{-rs} A_{rs}$ meets the lemma's hypotheses.

### 1.3 The obstruction on four entries

The ratio

```math
R = \frac{A_{11}/A_{10}}{A_{01}/A_{00}}
```

is a quotient of two row ratios. Similarly $\zeta^{-1} R = (B_{11}/B_{01})/(B_{10}/B_{00})$ is a quotient of two column ratios. Both belong to the multiplicative group $1 + h\mathcal{O}$, so $\zeta$ must also belong to it. For $p > 2$ this contradicts

```math
v(\zeta - 1) = \frac{1}{p(p-1)} < \frac{1}{2(p-1)} = v(h).
```

For $p = 2$, the ratio of the two entries in any flat length-2 sequence with flat Fourier transform is $i$ or $-i$, by expanding the squared modulus of their sum. Thus both $R$ and $\zeta^{-1} R$ must be real, impossible for $\zeta = i$. This proves Theorem 1.

Only the coarse line probabilities were used from the bases other than $X, Z$. In particular the same obstruction rules out simultaneous flatness in the computational, cyclic Fourier, and joint $(X^p, Z^p)$ bases.

## 2. Twice an odd prime

Here $\ell = 2$. For reduction in this section write $[x]$ for the residue of an integral $x$. Write $M^\ast$ for conjugate transpose and $M^{\mathrm{c}}$ for entrywise complex conjugation of a fixed basis change.

### 2.1 Three supports over a field of characteristic two

The coordinate permutation $n \mapsto (n \bmod 2, n \bmod q)$ sends $X$ to $X_2 \otimes X_q$ and $Z$ to $Z_2 \otimes Z_q^{2^{-1}}$, with the inverse taken modulo $q$. Indeed the CRT representatives are $qa + 2(2^{-1} \bmod q)b \pmod{2q}$. Each of $Z, X, XZ$ has simple spectrum: $Z$ has distinct $2q$-th roots of unity on the diagonal, and for the weighted cyclic shifts $X$ and $XZ$ an eigenvector is determined by its first entry. Their eigenbases therefore become three product bases. Up to output permutations and phases their local **analysis** matrices, mapping vectors to coordinates, are

```math
U_0 = I, \quad U_1 = \frac{1}{\sqrt{2}} \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix}, \quad U_2 = \frac{1}{\sqrt{2}} \begin{pmatrix} 1 & i \\ 1 & -i \end{pmatrix}, \qquad V_0 = I, \quad V_1 = F, \quad V_2 = F D_l.
```

Here $F_{jn} = q^{-1/2} \eta^{jn}$, $D_l = \mathrm{diag}(\eta^{ln^2})$, $\eta = \exp(2\pi i/q)$, and $l \not\equiv 0 \pmod{q}$. The last form follows by solving the recurrence for eigenvectors of $X_q Z_q^b$, whose phases have quadratic part $b n(n-1)/2$; linear terms just relabel Fourier outputs. The matrices $V_s, V_s^{\mathrm{c}}$ and their inverses are integral at $2$, since $q$ is odd. The reduction of $\eta$ still has order $q$, since $\Phi_q(1) = q$ is a unit.

For $z \in k^q$ define $w_s(z) = \vert \mathrm{supp}([V_s] z) \vert$, and use $w_s^\vee$ for the conjugate matrices. In coordinates of **any** first basis, one may permute and rescale input and output coordinates by nonzero scalars so the second transform is an ordinary Fourier matrix and the third is a Fourier matrix with a nonzero quadratic phase on the input. Starting in $I$, use $F, F D_l$ and absorb the phase of the designated second basis into the input. Starting in either other basis, the transition to $I$ is $F^\ast$ up to row phases, and the other transition is $F D_{\pm l} F^\ast$. Completing the square gives its $(j, n)$ entry as

```math
\frac{1}{q} \left( \sum_x \eta^{b x^2} \right) \eta^{-(j-n)^2/(4b)}, \qquad b = \pm l.
```

The prefactor is a unit since the matrix stays invertible on reduction. The mixed term gives a Fourier matrix up to row permutation, and the input has a nonzero quadratic phase. Either transition can now be designated second. This also proves the claim for the conjugate transforms. In particular a vector of weight $1$ in a basis has weight $q$ in each other basis, and weight $2$ implies weight at least $q - 1$ there, since a nonconstant $q$-th root character takes every value in its image once.

**Support lemma (finite check in Section 3).** For every $q$ in Theorem 2, nonzero $z$ over the algebraic closure of $\mathbb{F}_2$, and permutation $(s, t, u)$ of $(0, 1, 2)$,

```math
\max(w_s(z), w_t(z)) \ge \frac{q - 1}{2}, \qquad w_s(z) + w_t(z) \le q \ \Longrightarrow \ w_u(z) \ge q - 2. \tag{2}
```

These statements hold also for $w^\vee$. The remainder of Section 2 works for any odd prime satisfying (2).

### 2.2 A lattice for the qubit factor

Suppose $\psi$ were a common unbiased unit vector. Start with $x = \sqrt{2q} \thinspace \psi$ and $y$ its complex conjugate. In the coordinates of $U_s \otimes V_s$ for $x$ and its conjugate for $y$, the entrywise products are $1$. The $2 \times 2$ matrix obtained by contracting $x, y$ over the $q$-factor is $qI$: its diagonal is $(q, q)$ in all three qubit bases by summing the joint probabilities, and the two rotated bases force the sum and difference of the off-diagonal entries to vanish. We use only these polynomial identities.

Set $h = i - 1$, so $v(h) = 1/2$. Represent the two rows in each basis by

```math
x_s = (a_s, \thinspace a_s + h b_s), \qquad y_s = (c_s, \thinspace c_s + h d_s).
```

We use the same $h$ on both sides. The coordinates $(a_s, b_s)$ are related to the ordinary rows by $`S = \begin{pmatrix} 1 & 0 \\ 1 & h \end{pmatrix}`$. The qubit changes $`S^{-1} U_s U_t^\ast S`$ are integral with integral inverse.

For $s \ne t$ the relative matrix, up to an eighth-root scalar and multiplying its second row by a fourth root of unity, is

```math
\frac{1}{\sqrt{2}} \begin{pmatrix} 1 & e \\ 1 & -e \end{pmatrix}, \qquad e \in \lbrace 1, -1, i, -i \rbrace.
```

For fixed $t$ the two choices of $s$ give one real and one imaginary $e$, as follows by multiplying the displayed $U_s$. Conjugating this aligned matrix by $S$ gives

```math
\frac{1}{\sqrt{2}} \begin{pmatrix} 1 + e & h e \\ -2e/h & -2e \end{pmatrix} \longrightarrow \begin{pmatrix} \lambda & 1 \\ 1 & 0 \end{pmatrix}, \tag{3}
```

where $\lambda = 0$ for real $e$ and $\lambda = 1$ for imaginary $e$. Here $h/\sqrt{2}$ and the other unit factors reduce to $1$, as they are roots of unity of $2$-power order. Rephasing the second output by $w \in \lbrace \pm 1, \pm i \rbrace$ sends $b \mapsto w b + (w - 1)a/h$, an integral invertible change leaving $a$ fixed. The same facts hold for the conjugate changes with the same $\lambda$. Alignment will be used relative to one chosen reference basis at a time.

Scale the entire $x$ and the entire $y$ independently so the minimum valuation among the entries of each pair $(a_0, b_0), (c_0, d_0)$ is zero. This holds in every basis by invertibility over $\mathcal{O}$. Denote the product of the two scalars by $C \ne 0$, and put $\delta = v(C)$. With subscripts suppressed, for every basis and each coordinate $j$ the identities become

```math
a_j c_j = C, \qquad a_j d_j + b_j c_j + h b_j d_j = 0, \qquad \sum_j a_j d_j = -\frac{qC}{h}. \tag{4}
```

The last equality follows from the vanishing cross entry of $q C I$. Thus $\delta \ge 1/2$. On reduction $[a_j][c_j] = 0$, and the second equation implies that at every position with $[a_j] \ne 0$ both $[c_j]$ and $[d_j]$ vanish, and conversely with the two sides exchanged. Quantitatively,

```math
[c_j] \ne 0 \quad \Longrightarrow \quad v(a_j) = v(a_j + h b_j) = \delta, \tag{5}
```

because $c_j, c_j + h d_j$ are then both units. The analogous implication holds for a unit $a_j$.

### 2.3 The two sides must lose the same qubit direction

In the original $q$-space put

```math
f_s = [V_s]^{-1} [a_s], \qquad g_s = [V_s^{\mathrm{c}}]^{-1} [c_s].
```

By (3) the $f_s$ are the three combinations $A, B, A + B$ of $A = [a_0], B = [b_0]$, in some order; the $g_s$ have the same description with $[c_0], [d_0]$. Each list has at least two nonzero members. Call an index active on a side when its member is nonzero. Set $m_s = w_s(f_s)$, $n_s = w_s^\vee(g_s)$.

In basis $s$, the support of $[a_s]$ is disjoint from the union of the supports of $[c_s], [d_s]$. This union contains the support of every $[V_s^{\mathrm{c}}] g_t$, because all the $g_t$ are linear combinations of the two reduced rows after undoing the $q$-transform. Consequently for all $s, t$,

```math
m_s + w_s^\vee(g_t) \le q, \qquad n_s + w_s(f_t) \le q. \tag{6}
```

Every positive $m_s, n_s$ is at least $3$: weight $1$ would force zero on the other side at both remaining indices by (6), and with weight $1$ excluded, weight $2$ would do the same by the two-term Fourier bound in Section 2.1.

Take $s \ne t$ with $f_s, g_t \ne 0$, and let $u$ be the third index. If $m_s \le n_t$, (6) gives $w_s(f_s) + w_t(f_s) \le q$. By (2), $w_u(f_s) \ge q - 2$, forcing $n_u = 0$. If $m_s > n_t$ interchange the sides and get $m_u = 0$. Thus the third index can never be active on both sides for such a pair.

If both lists have three active indices this is impossible. If one list has a missing index $u$ and the other is active there, choose $t = u$ on the latter side and choose $s \ne u$ on the former so the remaining index is active on the latter; it is also active on the former, again impossible. Hence **both lists have the same unique missing index $u$**.

### 2.4 Lifting the missing direction gives a contradiction

Use $u$ as qubit reference and let $s, t$ be the other indices. Align the qubit outputs in $s, t$ as in (3), with conjugate rephasings on the dual side. This preserves (4)–(6) and all first-row supports. Since $[a_u] = [c_u] = 0$, we have $[b_u], [d_u] \ne 0$ and $[b_s] = [d_s] = [b_t] = [d_t] = 0$. Moreover $f_s = f_t \ne 0$ and $g_s = g_t \ne 0$, so

```math
\min \lbrace \max(m_s, m_t), \thinspace \max(n_s, n_t) \rbrace \ge \frac{q - 1}{2} \tag{7}
```

by (2).

First, **$\delta > 1$**. Otherwise at each coordinate of basis $s$ put $L = a_j d_j$, $N = b_j c_j$. Then

```math
v(L + N) = v(-h b_j d_j) > \frac{1}{2} \ge \delta - \frac{1}{2}, \qquad v(LN) = v(C b_j d_j) > \delta \ge 2\left(\delta - \frac{1}{2}\right).
```

It follows that $v(L) > \delta - 1/2$: if $v(L)$ were at most this threshold, the first inequality would force $v(N) = v(L)$, violating the second. Summing contradicts the last identity in (4), proving the claim.

Let $P_0, P_1$ and $R_0, R_1$ be the **ordinary** rows of the scaled vectors in basis $u$, so $P_0 = a_u, \thinspace P_1 = a_u + h b_u$ and likewise $R_0 = c_u, \thinspace R_1 = c_u + h d_u$. Let $r_i$ and $z_i$ be the minimum valuations in $P_i$ and $R_i$, respectively. All four are positive. Since $P_i(j) R_i(j) = C$, we have $r_i + z_i \le \delta$, hence all four are strictly below $\delta$.

We show

```math
r_i + z_i = \delta \qquad (i = 0, 1). \tag{8}
```

To see this, divide $P_i, R_i$ separately by entries of minimum valuation and reduce, obtaining nonzero vectors $`P'_i, R'_i`$ in $u$-coordinates. Measure their weights in any other $q$-basis $k'$ via $`[V_{k'} V_u^\ast]`$ and its conjugate, respectively. We keep the notation $`w_{k'}, w_{k'}^\vee`$ in these coordinates, since (2) is independent of the input basis.

Fix $k' \in \lbrace s, t \rbrace$ and a position where $[c_{k'}]$ is nonzero. Suppressing indices, (4) gives

```math
b = -\frac{ad}{c + hd}.
```

Since the denominator is a unit, (5) yields $v(b) \ge v(a) = \delta$. Undo the qubit change alone. Its inverse is integral in the lattice coordinates by (3), so both ordinary rows after undoing it have valuation at least $\delta$ here. These are precisely $P_0, P_1$ transformed on the $q$-factor alone. Since $r_i < \delta$, the normalized reductions vanish at this position. Exchanging the sides proves

```math
w_{k'}(P'_i) \le q - n_{k'}, \qquad w_{k'}^\vee(R'_i) \le q - m_{k'} \qquad (k' = s, t). \tag{9}
```

If $w_u(P'_i) \le n_s$, the pair $(u, s)$ has weight sum at most $q$ by (9). The third weight is at least $q - 2$ by (2), contrary to $w_t(P'_i) \le q - n_t \le q - 3$. Interchanging $s, t$ and repeating for the other side gives

```math
w_u(P'_i) > \max(n_s, n_t), \qquad w_u^\vee(R'_i) > \max(m_s, m_t).
```

By (7) their supports intersect. At an intersection position both original entries attain their minima, so their product proves (8).

For the last step, transform the ordinary rows only on the $q$-factor from $u$ to $s$, calling the results $L_0, L_1$ and $N_0, N_1$ on the two sides. Their minimum valuations remain $r_i, z_i$ since the changes and inverses are integral. Applying the aligned qubit matrix from (3) to these rows and imposing the two entrywise product identities gives, at every position,

```math
L_0 N_0 + L_1 N_1 = 2C, \qquad e^{-1} L_0 N_1 + e L_1 N_0 = 0. \tag{10}
```

If $r_0 \ne r_1$, the two cross products in (10) have equal valuation, at least $\max(r_0 + z_1, r_1 + z_0) = \delta + \vert r_0 - r_1 \vert$ by (8). Thus the product of the diagonal terms has valuation $> 2\delta$. Their sum has valuation $1 + \delta$, so both diagonal terms have valuation $> \delta$, by the same sum-and-product argument as before. This contradicts $\sum_j L_0(j) N_0(j) = qC$, which holds because the dual changes on the $q$-factor preserve the pairing.

We must therefore have $r_0 = r_1$, and (8) gives $z_0 = z_1$. Since $P_1 - P_0 = h b_u$ has minimum valuation $1/2$, the common $r_i$ is at most $1/2$. Similarly $z_i \le 1/2$. Equation (8) now gives $\delta \le 1$, contradicting $\delta > 1$. This completes Theorem 2 subject only to the finite support lemma.

## 3. Exact finite certificate and reproduction

After the changes of coordinates in Section 2.1, the three weights are the numbers of nonzero coordinates in

```math
x, \qquad Hx, \qquad H D_l x, \qquad H_{ji} = \theta^{ji}, \quad (D_l)_{ii} = \theta^{li^2}, \quad l = 1, \ldots, q-1,
```

with $\theta$ of order $q$ in characteristic $2$. Any change of primitive root permutes Fourier rows and the list of nonzero slopes. The finite checks cover the algebraic closure as follows:

1. Only pairs with weight sum $\le q$ need checking, since a failure of the first bound in (2) already gives such a pair. Order the pair so the smaller weight is first. If it is $k_0$, then $1 \le k_0 \le (q-1)/2$. Put $A = \mathrm{supp}(x)$ and choose any $k_0$-set $B$ of zeros of $Hx$. The restriction $x_A$ lies in $\ker(H_{B, A})$.
2. Translate and dilate each set to an affine representative. The code covers all sets containing $0, 1$ when $k_0 \ge 2$, since any distinct ordered pair can be sent to $0, 1$. If $i = a i' + b, \thinspace j = c j' + d$, the mixed coefficient of $ij$ becomes $ac$; the other terms are row and column phases. Absorb the column phase into $x$. In the third transform the additional quadratic term has coefficient $la^2$, with constant and linear terms absorbed by scaling and output relabeling. Thus it suffices to keep the column representative and multiply the row representative by the residual mixed coefficient. Multiplying that coefficient by a power of $2$ is a Frobenius automorphism, preserving all support conditions and permuting slopes. The code takes all cosets of $\langle 2 \rangle$ in $\mathbb{F}_q^\times$.
3. Work over $\mathbb{F}_{2^m}$, $m = \mathrm{ord}_q(2)$. The verifier constructs the polynomial quotient using bit operations and checks a single cycle through all nonzero elements, certifying the field and its log table. Gaussian elimination computes the kernels; scalar extension does not change their dimensions. The largest observed nullity is $2$. In dimension $1$ a single nonzero vector suffices. In dimension $2$ every tested coordinate is a linear form over this finite field in the two free parameters. Any nonzero such form vanishes on a single rational projective point; at any nonrational point only identically zero forms vanish, so all weights there are at least those at any rational point. The two desired conditions are preserved by increasing any weights, so checking the $2^m + 1$ rational directions suffices. The script stops with an error for any larger kernel.

Two independent checks guard against missing a kernel. For every block the verifier also expands its determinant by minors as a polynomial modulo $X^q - 1$ over $`\mathbb{F}_2`$, then evaluates at $X = \theta$. For each singular block it computes the binary rank by expanding columns multiplied by $1, \theta, \ldots, \theta^{m-1}$ (a basis because the Frobenius orbit of $\theta$ has size $m$), which must equal $m$ times the rank over $`\mathbb{F}_{2^m}`$.

The following counts include all coset representatives examined, even if two happen to give equivalent matrices. The last two columns are minima **over the tested kernel directions**, for the pair maximum and the third weight respectively (a dash means there are no such directions).

| $q$ | Matrices | Nullity 1 | Nullity 2 | Directions | Min. maximum | Min. third |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1 | 0 | 0 | 0 | – | – |
| 5 | 2 | 0 | 0 | 0 | – | – |
| 7 | 12 | 1 | 0 | 1 | 4 | 6 |
| 11 | 58 | 2 | 0 | 2 | 6 | 11 |
| 13 | 356 | 12 | 0 | 12 | 6 | 13 |
| 17 | 35616 | 860 | 6 | 2402 | 8 | 15 |
| 19 | 163006 | 305 | 0 | 305 | 9 | 18 |

## Reproduction

Python 3.9+ standard library only (zero external packages, single-threaded):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt). The calculation for (2) is exhaustive. For Theorem 1 the code checks representative primes through $23$ for line incidences, Fourier phases, the interpolation reduction, and the valuation gap or the order-4 argument (the proof for unbounded $p$ is Section 1). The code also checks the qubit changes and necessary rephasings by exact Gaussian integer arithmetic.

There are two negative controls. At $d = 25$, the grid $A_{rs} = \omega^{r^2 + s^2}$ has flat Fourier transforms along every row and column before twisting; with the required phase $\zeta^{-rs}$, only $1$ of $5$ columns stays flat. At $q = 17$, a vector of weights $(8, 9, 15)$ refutes the proposed strengthening $q - 2 \to q - 1$ in (2), so this bound is sharp there. The default run reports both expected failures; running `python3 -IS -W error verify_all.py --fail-control` makes the latter failure exit nonzero.

## 4. A concrete limit of the method

The first inequality in (2) already fails at $q = 31$. Use $\theta = T \bmod (T^5 + T^2 + 1)$ over $\mathbb{F}_2$. The verifier checks that its powers run through all $31$ nonzero field elements. The indicator vector of

```math
\lbrace 0, 3, 5, 10, 12, 16, 21, 22, 24, 25, 27, 29 \rbrace
```

has Fourier support exactly

```math
\lbrace 7, 11, 13, 14, 19, 21, 22, 25, 26, 28 \rbrace
```

for $H_{ji} = \theta^{ji}$, by direct summation in this field. The maximum weight is $12 < 15$ (independently checked during audit, the third weight is $28 < 29$ for slopes $l \in \lbrace 1, 2, 4, 8, 16 \rbrace$ and `29–31` for other slopes; `verify_all.py` checks only the pair maximum $12 < 15$). Consequently (2) cannot yield a theorem for all $2q$ without a new argument. This witness concerns the auxiliary support bound only and gives no extending vector in dimension $62$. The grid argument in Section 1 also relies on the prime-square structure, so the general composite question remains undecided here.
