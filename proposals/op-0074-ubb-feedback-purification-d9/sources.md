# Proofs, literature notes and candidate format — OP-0074

Units: $\gamma=1$. States are numbered $0,\dots,n$ with $n=D-1$, so that $`\lambda_0>\lambda_1>\dots>\lambda_n>0`$.

## 1. Notation

Write $X$ in the eigenbasis of $\rho$, and let $`w_{ij}=|X_{ij}|^2`$ for $i\ne j$. For a UBB protocol $`X_{ij}=\tfrac1D\sum_r x_r\overline{H_{ri}}H_{rj}`$, where $H$ is a complex Hadamard matrix and $`x_r`$ are the levels of $`J_z`$. Let

```math
A=\frac{D^2-1}{24},\qquad W(M)=\sum_{0\le i<j\le M-1}w_{ij}.
```

Facts used below:

- $`X_{ii}=\tfrac1D\sum_r x_r=0`$, so $`\langle X\rangle=0`$.
- Every row sum is fixed: $`\sum_{j\ne i}w_{ij}=\tfrac1D\sum_r x_r^2=\tfrac{D^2-1}{12}=2A`$.
- The total is fixed: $W(D)=DA$.
- Remove the last column: $W(D-1)=DA-2A=(D-2)A$.
- Remove the last $q$ columns: $W(D-q)=DA-2qA+W'(q)$, where $W'(q)$ is the weight inside those $q$ columns.

Let $v(D)$ be the largest $v$ for which some probability distribution over triples (matrix, level order, column order) has $\langle W(M)\rangle\ge(M-1)v$ for all $M=2,\dots,D$. The set of possible weight arrays $w$ is compact and finite-dimensional. So the maximum exists, and finitely many triples are enough.

## 2. Eigenvalue equation

**Lemma 1.** Under a UBB protocol the eigenvalues do not depend on the noise, except through the choice of $X$:

```math
\frac{d\lambda_i}{dt}=8\sum_{j\ne i}w_{ij}\frac{\lambda_i\lambda_j}{\lambda_i-\lambda_j}.
```

*Proof.* Use second-order perturbation theory for $d\rho$. The noise term has diagonal $`2\sqrt2X_{ii}\lambda_i=0`$, so it has no first-order effect. The drift gives $`-2\sum_jw_{ij}(\lambda_i-\lambda_j)`$. The noise at second order gives $`2\sum_jw_{ij}(\lambda_i+\lambda_j)^2/(\lambda_i-\lambda_j)`$. Their sum is the result, because $(a+b)^2-(a-b)^2=4ab$. ∎

This agrees with two published formulas. It gives $`dL=-8\sum_{i\neq j}w_{ij}\lambda_i\lambda_j\,dt`$, which is Eq. (25) of [1]. It has the same form as Eq. (12) of [2]. The verifier also compares it with a direct weak-measurement step.

I consider protocols for which the ordered eigenvalues are absolutely continuous and obey this equation for almost every $t$. If two eigenvalues meet, the order of the labels is changed.

## 3. Upper bound

**Theorem 1.** For every UBB protocol $`L(t)\ge c\,e^{-8v(D)t}`$, with $c>0$ fixed by the initial state. Hence $S(D)\le8v(D)$.

*Proof.* Let $`F_M=\sum_{i<M}\ln\lambda_i`$ be the sum over the $M$ largest eigenvalues. In $`dF_M/dt`$, a pair inside the set contributes exactly $`-8w_{ij}`$. A pair with $i$ inside and $j$ outside contributes $`8w_{ij}\lambda_j/(\lambda_i-\lambda_j)\ge0`$. So $`dF_M/dt\ge-8W_t(M)`$, where $`W_t`$ uses the current matrix and the current order.

Fix $t$. The time average over $[0,t]$ is a probability distribution over triples. By the definition of $v$, some $M$ has an average $\overline{W(M)}\le(M-1)v$. For this $M$, $`F_M(t)\ge F_M(0)-8(M-1)vt`$. Since $`\ln\lambda_0\le0`$, the largest of $`\lambda_1,\dots,\lambda_{M-1}`$ is at least $`e^{F_M(0)/(M-1)}e^{-8vt}`$. Finally $`L\ge2\lambda_0\lambda_1\ge(2/D)\lambda_1`$. The bound holds for every record, so it holds for the mean. ∎

**Corollary.** For $D\ge3$, $W(D-1)=(D-2)A$ gives $v\le A$. So $`S(D)\le8A=(D^2-1)/3`$.

For $D=2$ the only condition is $W(2)=1/4$, so $S(2)=2$, as known.

## 4. The bound is reached

**Theorem 2.** $S(D)=8v(D)$.

Let $w$ now be the averaged array of an optimal distribution. Fast switching between its triples makes $w$ the effective array, because the equation is linear in $w$. Define $`r_i=\sum_{j<i}w_{ij}`$ and $`S_m=r_1+\dots+r_m=W(m+1)`$. So $`S_m\ge mv`$ for $m=1,\dots,n$.

**Step 1: the rates can be put in order.** *There is a mixture with $`S_m\ge mv`$ for all $m$ and $`r_1\le r_2\le\dots\le r_n`$. In particular $`r_1\ge v`$.*

Among all mixtures with $`S_m\ge mv`$, choose one that minimises $`\sum r_i^2`$. Suppose $`r_i>r_{i+1}`$. Exchange the labels $i$ and $i+1$ with a small probability $\varepsilon$. Only $`S_i`$ changes, and it falls by $`\delta=\varepsilon(r_i-r_{i+1}+w_{i,i+1})>0`$. Then $`r_i`$ falls by $\delta$ and $`r_{i+1}`$ grows by $\delta$, so $`\sum r_i^2`$ falls. This is a contradiction if $`S_i>iv`$. If $`S_i=iv`$, then $`r_i=S_i-S_{i-1}\le v`$ and $`r_{i+1}=S_{i+1}-S_i\ge v`$. This contradicts $`r_i>r_{i+1}`$. ∎

**Step 2: add a small margin.** Mix in, with weight $\varepsilon$, the average over all column orders. It gives equal weights $`\bar w=2A/(D-1)`$ and rates $`i\bar w`$. Now $`r_{i+1}-r_i\ge\varepsilon\bar w`$ and $`r_1\ge(1-\varepsilon)v`$.

**Step 3: large gaps stay large.** By Lemma 1, for $i\geq1$

```math
-\frac{d\ln\lambda_i}{dt}=8\sum_{j<i}\frac{w_{ij}}{1-\lambda_i/\lambda_j}-8\sum_{j>i}\frac{w_{ij}}{\lambda_i/\lambda_j-1}.
```

If all gaps $`\ln(\lambda_i/\lambda_{i+1})`$ are at least $G$, this equals $`8r_i`$ up to an error of at most $`16A/(e^G-1)`$. For large $G$ the error is smaller than the margin $`4\varepsilon\bar w`$. Then every gap grows. The gap between $`\lambda_0`$ and $`\lambda_1`$ also grows, since $`\lambda_0`$ increases. So $`\lambda_1`$ decays at a rate of at least $`8(1-\varepsilon)v`$ minus the error, and $`L\le2n\lambda_1`$. The margin also absorbs the error of fast but finite switching.

**Step 4: large gaps can be made.** Start with equal weights $\bar w$. Let $`\varphi(d)=1/(1-e^{-d})`$. It is convex and decreasing, with limit 1. Let $`g=\ln(\lambda_i/\lambda_{i+1})`$ be the smallest gap. The pair itself contributes $`8\bar w(2\varphi(g)-1)`$ to $dg/dt$. The states above contribute $`8\bar w\sum[\varphi(d_j)-\varphi(d_j+g)]`$ with a minus sign, where the $`d_j`$ are at least $g,2g,3g,\dots$. By convexity and telescoping this sum is less than $\varphi(g)-1$. The states below give the same bound. So $`dg/dt>8\bar w[2\varphi(g)-1-2(\varphi(g)-1)]=8\bar w`$. The smallest gap therefore reaches any $G$ in finite time. ∎

**Consequence.** $`S(D)=(D^2-1)/3`$ if and only if $v(D)=A$. For $D=9$, $A=10/3$. This is the finite form in the proposal. The condition $M=9$ holds automatically, since $W(9)=9A$.

**Two blocks of four.** For $D=9$ the condition $M=5$ reads $\langle W(5)\rangle=A+\langle W'(4)\rangle\ge4A$. So the last four columns need $\langle W'(4)\rangle\ge10$. The condition $M=4$ needs $\langle W(4)\rangle\ge10$ for the first four. Together, at least one matrix must have two disjoint sets of four columns with summed weights that add up to 20 or more. If no matrix has this, the answer is "no". The converse is not claimed.

## 5. Values used in the proposal

**Fourier matrix.** Take $`H_{rk}=e^{2\pi i\,rk/D}`$. Then $`w_{ij}`$ depends only on $i-j$ mod $D$. Let $`c_1`$ be the weight of neighbours. The natural column order is a path, so $`W(M)\ge(M-1)c_1`$. Hence $`v\ge c_1`$ and $`S(D)\ge8c_1`$. Use the level order $0,2,4,\dots,5,3,1$, which imitates one period of a cosine. As $D\to\infty$ the levels approach a triangle wave of height $D/2$, whose first Fourier coefficient is $2D/\pi^2$. So $`c_1\to4D^2/\pi^4`$ and $`8c_1/[(D^2-1)/3]\to96/\pi^4=0.98553`$. This proves that $S(D)$ is of order $D^2$. For $D=9$, $`c_1=3.292130`$ and $`8c_1=26.337041`$.

**$D=3$.** The three weights are all $1/3=A$.

**$D=4$.** $`H=F_2\otimes F_2`$ with levels $`\tfrac32,\tfrac12,-\tfrac12,-\tfrac32`$ and column order $0,2,3,1$.

**$D=5$.** Every matrix is equivalent to $`F_5`$ (Haagerup, see [3]). So each $`w_{ij}`$ is at most the largest $`c_1`$ over the 120 level orders. This is $`(25+11\sqrt5)/50=0.99193<1=A`$. The condition $M=2$ gives $`v\le c_1`$, and the path gives $`v\ge c_1`$. So $`S(5)=8c_1=4+44\sqrt5/25=7.93548`$.

**$D=6$.** $`H=F_2\otimes F_3`$, with two level assignments, each with probability 1/2. Levels $`\pm\tfrac12+\lbrace2,0,-2\rbrace`$ have $w=4/3$ inside a triple and $1/4$ between partners. Levels $`\pm\tfrac32+\lbrace1,0,-1\rbrace`$ have $w=1/3$ and $9/4$.

**$D=7$.** The matrix has entries $`e^{2\pi iE/6}`$. It is a member of the known order-7 family listed in [3]. The verifier contains $E$ and checks orthogonality exactly. One level order is used, with one column order and its reverse, each with probability 1/2. The tightest nontrivial ratio is $397/392>1$.

**$D=8,10,11$ (numerical only).** The search reached $v/A=1$ for $D=8$ and $D=10$ up to rounding. The matrices are floating-point matrices with $`\Vert H^{\dagger}H/D-I\Vert^2<10^{-18}`$. I have no exact form for them, so the verifier does not contain these cases. For $D=11$ the best value was $v/A=0.99305$.

**$D=9$ (numerical).** Joint search: $v/A=0.9906195$ in the best of five seeded runs, so $S\approx26.4165$. This number comes from floating-point matrices, and the proved lower bound is 26.336. Search for two blocks of four: 10,002 runs near the Fourier matrix and 2,143 runs from random starts. Both sets have the maximum 19.828835. The Fourier matrix itself has 19.828707. The scripts are in `search/`.

## 6. Literature audit

| Source | How checked | What it supports |
|---|---|---|
| [1] Combes, Wiseman, Jacobs, O'Connor, PRA 82, 022307 (2010), [doi](https://doi.org/10.1103/PhysRevA.82.022307) | Crossref title and authors; main text of arXiv:1005.4230v2 read | Definition of UBB; measurement-only rate $e^{-\gamma t}$ (Eqs. 8, 23); bounds $\tfrac23(D+1)$ and $D^2/2$ (Eqs. 28, 41); open question $O(D)$ or $O(D^2)$ (Discussion) |
| [2] Shabani, Jacobs, PRL 101, 230403 (2008), [doi](https://doi.org/10.1103/PhysRevLett.101.230403) | Crossref; arXiv:0803.2705v2 read in full | Locally optimal protocols for up to four levels; optimality claimed for a qutrit |
| [3] Tadej, Życzkowski, OSID 13, 133 (2006), [doi](https://doi.org/10.1007/s11080-006-8220-2) | Crossref; relevant parts of arXiv:quant-ph/0512154v2 read | Haagerup's theorem for order 5; four-parameter Fourier family of order 9; list complete only up to order 5 |
| [4] Combes, Jacobs, PRL 96, 010504 (2006), [doi](https://doi.org/10.1103/PhysRevLett.96.010504) | Crossref; arXiv:quant-ph/0508007 read in part | Origin of the protocol; "we do not know whether this algorithm is optimal" |
| [5] Liu, Wang, Li, Ma, arXiv:2607.07434v2 (2026) | Main text read in part; supplement not seen | Recent work on the general problem with lossy detection; full-rank optimum in higher dimension open |

Not opened: Haagerup's original paper. Its theorem is cited through [3].

**Seen in search results, not used as a source.** The preprint arXiv:2608.18053 (August 2026) claims a full classification for order 6. I did not check it. It does not affect $D=9$. I found no classification for order 9.

**Citing papers.** I read the list of papers that cite [1] on Semantic Scholar. I searched [1], arXiv:2607.07434 and arXiv:2607.09118 by keyword. None of these gives a sharper bound for UBB protocols on a qudit. A paper that uses other words could have been missed.

**Remark on [2].** Eq. (13) of the arXiv version gives a decay rate for four levels. My own derivation from their Eqs. (11)–(12) gives a different expression, $`\tfrac{8k}{3}(x_1^2+c^2)`$. At $`x_1=\sqrt2c`$ mine joins their second branch $`4kx_1^2`$, and the printed one gives 0. This proposal does not use Eq. (13).

## 7. Candidate format for a "yes" answer

A JSON file:

```json
{
  "D": 9,
  "n": 9,
  "protocol": [
    {
      "probability": "1/2",
      "matrix": [[0, 0, "... 9 entries per row, 9 rows ..."]],
      "levels": ["-4", "-2", "0", "2", "4", "3", "1", "-1", "-3"],
      "order": [0, 1, 2, 3, 4, 5, 6, 7, 8]
    }
  ]
}
```

- `n` fixes the root of unity $`\zeta=e^{2\pi i/n}`$.
- A matrix entry that is an integer $e$ means $`\zeta^e`$.
- A matrix entry that is a list `["c0","c1",...]` means $`\sum_kc_k\zeta^k`$ with rational $`c_k`$.
- `levels[r]` is the level of row $r$. `order` lists the columns from the largest eigenvalue to the smallest.
- Probabilities are rational strings that sum to 1. Decimals are rejected.

The checker tests in exact arithmetic that every entry has modulus 1, that the columns are orthogonal, and that all seven conditions hold. Entries outside cyclotomic fields need another exact certificate and a review.
