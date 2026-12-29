# OP-0074 (#12482): unbiased-basis purification of a nine-level system

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status: PARTIAL RESULT.** The question "is $S(9)=80/3$?" stays open.
No upper bound below $80/3$ is proved here for all complex Hadamard matrices of order 9.

## 0. Results

Units: $\gamma=1$. Let $\mathcal F$ be the four-parameter Fourier family $F_9^{(4)}$ of [1], together with all matrices equivalent to its members.
Let $S_{\mathcal F}$ be the speed-up when the protocol may use only matrices in $\mathcal F$. All level orders, all column orders and all mixtures are allowed.

**Theorem 1 (exact value for the family).**

```math
S_{\mathcal F}=8v^*,\qquad v^*=\frac{(\sqrt{27}+2\sqrt{31})^2}{81}=\frac{151+12\sqrt{93}}{81},\qquad S_{\mathcal F}=26.3430922\ldots<\frac{80}{3}.
```

One matrix with one level order and one column order attains the value of the finite problem.

**Theorem 2 (block bound for the family).** For every matrix in $\mathcal F$, every level order and all disjoint sets $Q,Q'$ of four columns,
$`\sum_{i<j\in Q}w_{ij}+\sum_{i<j\in Q'}w_{ij}<19.843<20.`$
So, if $S(9)=80/3$, an optimal mixture gives probability more than $4.49\%$ to matrices outside $\mathcal F$. At least one of them has a block sum of at least 20.

**Theorem 3 (the family is not optimal).** $`26.407\le S(9)\le 80/3`$. In particular $S(9)>S_{\mathcal F}$.
The proof uses a complex Hadamard matrix that is not in $\mathcal F$.

Theorem 1 answers the first item under "Partial results" in the proposal. Theorem 3 replaces the proved lower bound $26.336$ of the proposal.

**What is checked by computer.** `verify_all.py` uses only the Python standard library. It checks every step marked **[V]** in exact arithmetic.
Floating-point numbers only propose certificates. The one floating-point check is a test of Lemma 1, and it is not needed for the proof.

## 1. Notation

- $\lambda_0>\lambda_1>\dots>\lambda_8>0$ are the ordered eigenvalues of $\rho$. $D=9$.
- $H$ is a $9\times9$ complex Hadamard matrix. Row $r$ has level $x_r$, and $\{x_r\}=\{-4,\dots,4\}$. Column $j$ is an eigenstate of $\rho$.
- $`X_{ij}=\frac19\sum_r x_r\overline{H_{ri}}H_{rj}`$ and $`w_{ij}=|X_{ij}|^2`$ for $i\ne j$.
- $A=10/3$. $W(M)$ is the sum of $w_{ij}$ over pairs in the first $M$ columns.

Three facts follow from $\sum_r x_r=0$, $\sum_r x_r^2=60$ and unitarity of $H/3$:

```math
X_{ii}=0,\qquad \sum_{j\ne i}w_{ij}=\tfrac{60}{9}=2A,\qquad W(9)=9A,\quad W(8)=9A-2A=7A=\tfrac{70}{3}. \tag{1}
```

The weights do not change if a row or a column of $H$ is multiplied by a phase. A permutation of rows or columns only changes the level order or the column order.

Let $\mathcal H$ be a set of complex Hadamard matrices of order 9 that is closed under equivalence and compact. (The full set and $\mathcal F$ have both properties.)
A *mixture* is a finite probability distribution over triples (matrix in $\mathcal H$, level order, column order).
Let $v_{\mathcal H}$ be the largest $v$ such that some mixture has

```math
\langle W(M)\rangle\ge(M-1)v\qquad (M=2,\dots,9). \tag{2}
```

The maximum exists, because the set of weight arrays is compact and finite-dimensional. Write $S_{\mathcal H}$ for the speed-up of UBB protocols with matrices in $\mathcal H$.

## 2. The dynamics reduce to the finite problem

The proposal proves this reduction for all matrices. I repeat the proof, because it is needed for a restricted class $\mathcal H$.

**Lemma 1.** For a UBB protocol
$`\displaystyle\dot\lambda_i=8\sum_{j\ne i}w_{ij}\frac{\lambda_i\lambda_j}{\lambda_i-\lambda_j}.`$

*Proof.* Work in the eigenbasis of $\rho$. By (1), $\langle X\rangle=0$. The noise term $\sqrt2(X\rho+\rho X)dW$ has zero diagonal, so it has no first-order effect.
The drift $-[X,[X,\rho]]$ has diagonal $-2\sum_jw_{ij}(\lambda_i-\lambda_j)$.
The noise has second-order effect $2\sum_jw_{ij}(\lambda_i+\lambda_j)^2/(\lambda_i-\lambda_j)$, because $dW^2=dt$.
Add both terms and use $(a+b)^2-(a-b)^2=4ab$. ∎

As in the proposal, I consider protocols for which the ordered eigenvalues are absolutely continuous and obey Lemma 1 for almost every $t$.

**Lemma 2.** $S_{\mathcal H}=8v_{\mathcal H}$.

*Proof of $\le$.* Let $F_M=\sum_{i<M}\ln\lambda_i$. In $\dot F_M$ a pair inside the first $M$ states contributes
$8w_{ij}(\lambda_j-\lambda_i)/(\lambda_i-\lambda_j)=-8w_{ij}$.
A pair with $i$ inside and $j$ outside contributes $8w_{ij}\lambda_j/(\lambda_i-\lambda_j)\ge0$. So $\dot F_M\ge-8W_t(M)$.
The time average over $[0,t]$ is a point in the closed convex hull of the vectors $(W(M))_M$. So it is given by a mixture.
By the definition of $v=v_{\mathcal H}$, some $M$ has average $\overline{W(M)}\le(M-1)v$. For this $M$, $F_M(t)\ge F_M(0)-8(M-1)vt$.
Since $\ln\lambda_0\le0$, we get $\ln\lambda_1(t)\ge F_M(0)/(M-1)-8vt$.
Finally $L=1-\mathrm{Tr}\rho^2\ge2\lambda_0\lambda_1\ge\frac29\lambda_1$. The bound holds for every record, so it holds for the mean.

*Proof of $\ge$.* Fast switching between the triples of a mixture makes the averaged array $w$ the effective array, because Lemma 1 is linear in $w$.
Let $v=v_{\mathcal H}$, $r_i=\sum_{j<i}w_{ij}$ and $S_m=r_1+\dots+r_m=W(m+1)$.

*Step 1. Some mixture has $S_m\ge mv$ for all $m$ and $r_1\le\dots\le r_8$.*
Among all mixtures (closed convex hull) with $S_m\ge mv$, take one that minimises $\sum r_i^2$. Suppose $r_i>r_{i+1}$.
Exchange the labels $i,i+1$ with small probability $\varepsilon$. Only $S_i$ changes. It falls by $\delta=\varepsilon(r_i-r_{i+1}+w_{i,i+1})>0$.
So $r_i$ falls by $\delta$ and $r_{i+1}$ grows by $\delta$. For small $\varepsilon$ the sum $\sum r_i^2$ falls. This is a contradiction if $S_i>iv$.
If $S_i=iv$, then $r_i=S_i-S_{i-1}\le v\le S_{i+1}-S_i=r_{i+1}$. This is also a contradiction.

*Step 2. Add a margin.* With weight $\varepsilon$, mix in the average over all column orders. That average has equal weights $\bar w=2A/8$ and rates $i\bar w$.
Then $r_{i+1}-r_i\ge\varepsilon\bar w$ and $r_1\ge(1-\varepsilon)v$.

*Step 3. Large gaps stay large.* For $i\ge1$

```math
-\frac{d\ln\lambda_i}{dt}=8\sum_{j<i}\frac{w_{ij}}{1-\lambda_i/\lambda_j}-8\sum_{j>i}\frac{w_{ij}}{\lambda_i/\lambda_j-1}.
```

If all gaps $\ln(\lambda_i/\lambda_{i+1})$ are at least $G$, this equals $8r_i$ with an error of at most $16A/(e^G-1)$.
For large $G$ the error is below $2\varepsilon\bar w$. So each gap with $i\ge1$ grows at a rate of at least $4\varepsilon\bar w$.
The first gap grows too, since $\lambda_0$ increases and $\lambda_1$ falls. Fast but finite switching gives a small extra error, and the margin absorbs it.
So $\lambda_1$ decays at a rate of at least $8(1-\varepsilon)v-16A/(e^G-1)-o(1)$, and $L\le2(1-\lambda_0)\le16\lambda_1$. Both $\varepsilon$ and $1/G$ can be as small as we like.

*Step 4. Large gaps can be made.* Start with equal weights $\bar w$. Let $\varphi(d)=1/(1-e^{-d})$. It is convex and decreasing, with limit 1.
Let $g$ be the smallest gap, between states $i$ and $i+1$. The pair itself contributes $8\bar w(2\varphi(g)-1)$ to $\dot g$.
States above contribute $-8\bar w\sum_k[\varphi(d_k)-\varphi(d_k+g)]$ with $d_k\ge kg$. By convexity and telescoping this sum is less than $\varphi(g)-1$.
States below give the same bound. So $\dot g>8\bar w[2\varphi(g)-1-2(\varphi(g)-1)]=8\bar w$. The smallest gap reaches any $G$ in finite time.

For every $s'<8v$ the decay $e^{-s't}$ is reached. ∎

**General upper bound.** By (1) and (2) with $M=8$, $7v\le7A$. So $S_{\mathcal H}\le8A=80/3$ for every $\mathcal H$.

## 3. Weights in the Fourier family

In [1], Eqs. (127)–(129), the family is $F_9\circ\mathrm{EXP}(iR)$. The entry of $R$ depends only on the row index mod 3 and the column index mod 3.
$R$ is zero if one of these residues is 0, and it is $a,b,c,d$ in the four other cases.
Write the row index as $3b+a$ and the column index as $3k+g$, with $a,b,g,k\in\{0,1,2\}$. Let $\zeta=e^{2\pi i/9}$ and $\omega=\zeta^3$.
Then $\zeta^{(3b+a)(3k+g)}=\omega^{bg+ak}\zeta^{ag}$ **[V]**. So, up to a permutation of rows and columns, each member is

```math
H_{(a,b),(g,k)}=\omega^{bg+ak}\,u_{ag},\qquad |u_{ag}|=1. \tag{3}
```

Conversely, for arbitrary phases $u_{ag}$ the matrix (3) is equivalent to a member. Row phases and column phases remove the first row and the first column of $u$, and four parameters remain.

The rows form three classes $a=0,1,2$. Each class carries three levels $x_{a0},x_{a1},x_{a2}$. Define

```math
s_a=\sum_bx_{ab},\qquad z_a=\sum_bx_{ab}\omega^b,\qquad |z_a|^2=\tfrac12\Bigl(3\sum_bx_{ab}^2-s_a^2\Bigr)>0 .
```

Note that $\sum_as_a=0$. The column $(g,k)$ belongs to group $g$.

**Lemma 3.**
(i) Two different columns in one group have weight $t=\frac{1}{81}\cdot\frac32\sum_as_a^2$.
(ii) For columns $(g,k)$ and $(g+1,k')$, with $g+1$ taken mod 3, let $\Delta=k'-k$ and $\zeta_a=z_a\,\overline{u_{ag}}\,u_{a,g+1}$. Then

```math
w=\frac1{81}\Bigl|\sum_a\zeta_a\omega^{a\Delta}\Bigr|^2=\frac1{81}\Bigl(\sum_a|z_a|^2+2\,\mathrm{Re}(\omega^\Delta Z_g)\Bigr),\qquad Z_g=\zeta_1\bar\zeta_0+\zeta_2\bar\zeta_1+\zeta_0\bar\zeta_2 .
```

*Proof.* Put (3) into $X_{ij}$. In case (i) the phases cancel, and $X=\frac19\sum_as_a\omega^{a\Delta}$ with $\Delta\neq0$.
Since $\sum_a s_a=0$, $|\sum_as_a\omega^{a\Delta}|^2=\frac32\sum_as_a^2$. In case (ii), $X=\frac19\sum_a\overline{u_{ag}}u_{a,g+1}\omega^{a\Delta}\sum_bx_{ab}\omega^b$. Expand the square. ∎ **[V]** (exact test on a generic member)

The quantity $t$ and the three numbers $|z_a|$ depend only on the partition of the levels into three triples. There are 280 partitions.

## 4. Proof of Theorem 1, upper bound

By (2) with $M=2$, $v_{\mathcal F}$ is at most the largest single weight in the family. I show that this weight is $v^*=3.29288653\ldots$

*Same group.* Each $s_a$ lies in $[-9,9]$ and $\sum s_a=0$. The convex function $\sum s_a^2$ is largest at a vertex, so $\sum s_a^2\le81+81=162$ and $t\le3<v^*$.

*Different groups.* By Lemma 3, $81w\le(|z_0|+|z_1|+|z_2|)^2=:N$. Also $\sum_a|z_a|^2=\frac12(180-\sum s_a^2)$. By Cauchy–Schwarz

```math
N\le3\sum_a|z_a|^2=270-\tfrac32\sum_as_a^2 .
```

Three integers with sum 0 have $\sum s_a^2\in\{0,2\}$ or $\sum s_a^2\ge6$. In the last case $N\le261$. This is less than $81v^*=151+12\sqrt{93}=266.7238\ldots$

*Case $\sum s_a^2=0$.* There are two partitions:

| partition | $\lvert z_a\rvert^2$ | $N$ |
|---|---|---|
| $\{-4,0,4\},\{-3,1,2\},\{-2,-1,3\}$ | 48, 21, 21 | 258.996… |
| $\{-4,1,3\},\{-3,-1,4\},\{-2,0,2\}$ | 39, 39, 12 | 254.533… |

*Case $\sum s_a^2=2$.* The triple sums are $0,1,-1$. There are 18 partitions. The largest values are:

| partition | $\lvert z_a\rvert^2$ | $N$ |
|---|---|---|
| $\{-4,1,2\},\{-3,0,3\},\{-2,-1,4\}$ | 31, 27, 31 | $(\sqrt{27}+2\sqrt{31})^2=151+12\sqrt{93}$ |
| $\{-4,0,3\},\{-3,1,2\},\{-2,-1,4\}$, and its reflection $x\to-x$ | 37, 21, 31 | 263.513… |
| all others | | at most 261.523 |

So $w\le v^*$ in all cases. The verifier repeats this comparison for all 280 partitions with rational bounds for the square roots **[V]**. Hence $v_{\mathcal F}\le v^*$.

## 5. Proof of Theorem 1, attainment

Take the classes and level orders

```math
(x_{0b})=(-4,1,2),\qquad(x_{1b})=(-3,3,0),\qquad(x_{2b})=(-2,-1,4).
```

Then $|z_0|^2=31$, $|z_1|^2=27$, $|z_2|^2=31$. Let $p_a=\bar z_a/|z_a|$ and $u_{ag}=p_a^{\,g}$ for $g=0,1,2$.
This gives a matrix (3) in $\mathcal F$. All entries lie in $\mathbb Q(\sqrt3,\sqrt{31},i)$.

For $g=0$ and $g=1$ we have $\zeta_a=|z_a|$. So the columns $(0,k)$ and $(1,k)$ have weight exactly $v^*$, and so do $(1,k)$ and $(2,k)$.
Number column $(g,k)$ as $3g+k$, and use the column order

```math
0,3,6,\;1,4,7,\;2,5,8 .
```

The verifier computes all 36 weights exactly and compares $W(M)$ with $(M-1)v^*$ in the field **[V]**:

| $M$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|
| $W(M)-(M-1)v^*$ | 0 (exact) | 0.000347 | 0.032285 | 0.072732 | 0.121687 | 0.202234 | 0.283128 | 3.656908 |

All values are nonnegative. So $v_{\mathcal F}\ge v^*$. With Section 4 and Lemma 2, $S_{\mathcal F}=8v^*$. Since $80/3-8v^*>0.32$, the family does not reach the limit. ∎

## 6. Proof of Theorem 2

Fix a partition of the levels and the sets $Q,Q'$. Let $n_t$ be the number of same-group pairs inside $Q$ or inside $Q'$.
For $g=0,1,2$ let $n_{g\Delta}$ be the number of pairs $(g,k),(g+1,k+\Delta)$ inside $Q$ or inside $Q'$. Let $P_g=\sum_\Delta n_{g\Delta}\omega^\Delta$. By Lemma 3 the block sum is

```math
n_tt+\frac1{81}\sum_g\Bigl(\sum_\Delta n_{g\Delta}\sum_a|z_a|^2+2\,\mathrm{Re}(P_gZ_g)\Bigr). \tag{4}
```

I bound each $\mathrm{Re}(P_gZ_g)$ on its own. This ignores the relation between the phases of $Z_0,Z_1,Z_2$, so it gives an upper bound.

**Lemma 4.** Let $e_0,e_1,e_2\ge0$ be such that

```math
e_ae_b\ge|P|^2\ (a\ne b),\qquad e_0e_1e_2-|P|^2(e_0+e_1+e_2)-2\,\mathrm{Re}P^3\ge0 .
```

Then $\mathrm{Re}(PZ)\le\frac12\sum_ae_a|\zeta_a|^2$ for all phases of $\zeta_a$.

*Proof.* Let $N$ be the Hermitian matrix with $N_{01}=N_{12}=N_{20}=P$ and zero diagonal. Then $2\mathrm{Re}(PZ)=\zeta^*N\zeta$.
The conditions say that all principal minors of $\mathrm{diag}(e)-N$ are nonnegative. So this matrix is positive semidefinite. ∎

If the $|z_a|$ are permuted, the same bound holds with permuted $e_a$. An odd permutation replaces $P$ by $\bar P$, and this changes neither $|P|^2$ nor $\mathrm{Re}P^3$.
The numbers $|z_a|^2$, $|P|^2$ and $2\,\mathrm{Re}P^3$ are integers. The verifier uses rational $e_a$, so all conditions are tested exactly.
It enumerates the 315 unordered pairs $\{Q,Q'\}$ and the 280 partitions. They need 630 different certificates. The largest value of (4) is below $19.842783<19.843$ **[V]**.

*Consequence.* Suppose $S(9)=80/3$, so $v=A$ for the full set. Take a mixture with (2) for $v=A$. The condition $M=4$ gives $\langle W(4)\rangle\ge10$.
Removing the last four columns gives $W(5)=9A-8A+W'(4)$ by (1), where $W'(4)$ is the weight inside the last four columns. So the condition $M=5$ gives $\langle W'(4)\rangle\ge10$.
Let $f$ be the probability of $\mathcal F$. For every matrix $W(4)+W'(4)\le70/3$. Indeed, by (1) the total weight inside any eight columns is $9A-2A=70/3$. Hence

```math
20\le f\cdot19.843+(1-f)\tfrac{70}3,\qquad 1-f\ge1-\frac{10/3}{70/3-19.843}>0.0449 .
```

The mean block sum is at least 20, and every member of $\mathcal F$ is below 20. So some matrix outside $\mathcal F$ has a block sum of at least 20. ∎

## 7. Proof of Theorem 3

The upper bound is in Section 2. The lower bound needs a matrix outside $\mathcal F$.

**The matrix $B$.** The verifier contains 64 phases, given as decimals. They define an approximate matrix $3U_0$, where $U_0$ has entries in $2^{-60}\mathbb Z[i]$.
I prove that an exact complex Hadamard matrix lies near it. Norms of matrices are operator norms, unless the index $F$ (Frobenius) is given.

*Step 1. Exact unitary.* Let $\delta\ge\|U_0^*U_0-1\|_F$. Let $U_1$ be the unitary polar factor of $U_0$. For singular values $\sigma$ of $U_0$, $|\sigma-1|\le|\sigma^2-1|$. So $\|U_1-U_0\|\le\delta$.

*Step 2. A square problem.* For Hermitian $K$ with zero diagonal let $`F_{ij}(K)=|(U_1e^{iK})_{ij}|^2-\frac19`$, $1\le i,j\le8$.
If $F(K)=0$, then $U=U_1e^{iK}$ is unitary. All its rows and columns have norm 1, so the last row and the last column also have $|U_{ij}|^2=\frac19$. Hence $3U$ is a complex Hadamard matrix.

*Step 3. Taylor bound.* Let $f(\tau)=|(U_1e^{i\tau K})_{ij}|^2=\langle e_j|e^{-i\tau K}\Pi e^{i\tau K}|e_j\rangle$ with a projector $\Pi$ of rank 1.
Then $|f''|\le\|[K,[K,\Pi]]\|\le4\|K\|^2$. So $F(K)=F(0)+DF(0)K+R(K)$ with $|R_{ij}|\le2\|K\|^2$, and $\|R\|_2\le16\|K\|_F^2$.

*Step 4. Fixed point.* The 72 matrices $E_{ab}+E_{ba}$ and $i(E_{ab}-E_{ba})$, $a<b$, are orthogonal and have Frobenius norm $\sqrt2$.
Let $L$ be a real $72\times64$ matrix, and let $K(z)$ have coordinates $Lz$, $z\in\mathbb R^{64}$. Then $\|K(z)\|_F\le\ell\|z\|$ with $\ell=\sqrt2\|L\|_F$.
Let $G(z)=F(K(z))$. Let $\varepsilon\ge\|G(0)\|$ and $q\ge\|DG(0)-1\|$. If

```math
\varepsilon+q\rho+16\,\ell^2\rho^2\le\rho, \tag{5}
```

then $z\mapsto z-G(z)$ maps the ball $\|z\|\le\rho$ into itself. By Brouwer's theorem it has a fixed point, so $G(z)=0$.

*Step 5. Errors from $U_0$.* The verifier evaluates at $U_0$, not at $U_1$. Since $\big||U_{1,ij}|^2-|U_{0,ij}|^2\big|\le\delta(2+\delta)\le3\delta$, the correction to $\varepsilon$ is at most $24\delta$.
The derivative is $2\mathrm{Re}(\overline{U_{ij}}(UiK)_{ij})$. Its entries change by at most $5\delta\|K\|$, so the correction to $q$ is at most $40\delta\ell$.

*Step 6. Result.* Let $\eta=\delta+\ell\rho$. Then $\|U-U_0\|\le\eta$. Let $X_0=U_0^*\,\mathrm{diag}(x)\,U_0$ and $X=U^*\mathrm{diag}(x)U$.
Then $\|X-X_0\|\le9\eta$, and $\big||X_{ij}|^2-|X_{0,ij}|^2\big|\le9\eta(8+9\eta)\le100\eta$.

The matrix $L$ comes from floating-point linear algebra. It is rounded to $2^{-40}\mathbb Z$. Then all terms in (5) are bounded in exact integer arithmetic.
The test holds with $\rho=2\varepsilon$ and gives $\eta<1.3\cdot10^{-11}$ **[V]**.

The matrix $B=3U$ has a weight $w_{01}>4.27>v^*$. By Section 4, $B\notin\mathcal F$ **[V]**.

**The mixture.** Use three matrices:

| matrix | probability | weights |
|---|---|---|
| $M_1\in\mathcal F$, rational phases near those of $F_9$ | 0.97370 | exact in $\mathbb Q(\sqrt3)$ |
| $M_2\in\mathcal F$, rational phases | 0.01637 | exact in $\mathbb Q(\sqrt3)$ |
| $B\notin\mathcal F$ | 0.00993 | within $100\eta$ of rational numbers |

The verifier contains the phases, level orders and column orders. For $M_1$ and $M_2$ a phase is $e^{2i\arctan t}$ with rational $t$, so it lies in $\mathbb Q(i)$.
Use each column order and its reverse, each with half of the probability. With exact lower bounds for all weights, the verifier shows
$\langle W(M)\rangle\ge(M-1)\cdot\frac{26.407}8$ for $M=2,\dots,9$ **[V]**. The smallest slack is above $4\cdot10^{-5}$, at $M=2$.
By Lemma 2, $S(9)\ge26.407>26.3431>S_{\mathcal F}$. ∎

## 8. Scope and open points

- **Proved:** the exact value of $S$ for the four-parameter Fourier family, the bound $19.843$ for its block sums, and $26.407\le S(9)\le80/3$.
- **Not proved:** any upper bound below $80/3$ for all order-9 matrices. The answer to the main question is still unknown.
- The proposal reports a numerical value $S\approx26.4165$. It is above $26.407$. I did not reproduce or certify it.
- The bound in Theorem 2 is not claimed to be sharp. It ignores one relation between phases.

*Numerical remarks (not proofs, not in the verifier).* I tried two relaxations to get a bound for all matrices. Both are too weak for the level 20 of the block sum.

- Keep only the projector onto the span of $Q$, with its constant diagonal: the numerical maximum of the block sum is about 22.2.
- A two-point semidefinite bound of Delsarte type for the nine rows: its value is about 23.07, for character degrees 2, 3 and 4.

So a proof of "no" must use more of the Hadamard structure than these relaxations do.

## 9. Sources

1. W. Tadej and K. Życzkowski, *A concise guide to complex Hadamard matrices*, Open Syst. Inf. Dyn. **13**, 133–177 (2006), [arXiv:quant-ph/0512154](https://arxiv.org/abs/quant-ph/0512154). Opened. Used: Eqs. (127)–(129) in Section 5.9.1 (definition of $F_9^{(4)}$) and the definition of equivalence.
2. J. Combes, H. M. Wiseman, K. Jacobs and A. J. O'Connor, *Rapid purification of quantum systems by measuring in a feedback-controlled unbiased basis*, Phys. Rev. A **82**, 022307 (2010), [arXiv:1005.4230](https://arxiv.org/abs/1005.4230). Opened. Used: background only (UBB protocols; the scaling $O(D)$ or $O(D^2)$ is stated there as an open question).
3. Proposal [#12482](https://github.com/OpenRSI-Foundation/physics-commons/issues/12482) with its files `PROBLEM.md`, `sources.md` and `verify_proposal.py`. Used: problem statement, Lemma 1, Lemma 2 and the general upper bound.

## 10. How to run the verifier

```
python3 -I -B verify_all.py
```

It needs no packages and runs in about one second. It prints 31 checks; 14 of them are negative controls that must be rejected. The exit code is 0.
