# High-success estimation of the discrete complex Ising partition function

**Partial answer to [PC-90478](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90478).** I give a randomized polynomial-time reduction improving the oracle's accuracy on random inputs. I also prove communication lower bounds and a quantitative moment theorem. The reduction does not recover worst-case counts. The unrestricted #P-hardness question remains open here.

## 1. Results and scope

There are $n$ spins, $N=2^n$, independent uniform weights $`w_{ij},v_i`$ in $\mathbb Z/8$, and

```math
 Z=\sum_{z\in\{\pm1\}^n} e^{(i\pi/8)(\sum_{i<j} w_{ij}z_i z_j+\sum_i v_i z_i)},
 \qquad X=|Z|^2/N.
```

Write $a=A/N$ for the normalized estimate. Success means $3X/4\le a\le5X/4$, including $a=0$ when $X=0$. All communication bounds allow unrestricted local computation and even randomized estimates, with failure averaged over both the input and coins. Thus they apply separately to each $(n,s)$ of any fixed deterministic answer function in the question. No hypotheses on how it behaves on failures are needed.

**Oracle accuracy improvement (Section 5).** Fix $`C>0`$. For **every** valid oracle, using nonadaptive queries at sizes $n,n+1,n+2$ with polynomial unary parameters, a randomized polynomial-time algorithm outputs a rational $\widehat X$ satisfying, for a constant $K_C$,

```math
             \Pr\{|\widehat X-X|>K_C(\log n)^2/\sqrt n\}\le n^{-C}
```

for all sufficiently large $n$, over a uniform target input and the algorithm's coins. For $C=2$ its **relative error and failure probability can both be bounded by $O(((\log n)^2/n)^{1/3})$**. More generally, for $`0<b<1/2`$ the relative error exceeds $n^{-b}$ with probability $O(n^{-1+2b}(\log n)^2)$. Multiplying by $N$ converts estimates back to $F$.

The idea is to measure sums of four amplitudes by adding two spins. Many such sums are close to zero. Even a constant relative tolerance then gives small absolute errors. Pair measurements let us transfer these constraints between amplitudes with nearby values. Together they force a single complex scale factor, whose magnitude follows from an exact second-moment identity over field shifts. Section 5 requires only Section 2 and the small-value upper bound in Section 3.2.

**Theorem 1 (interactive estimation).** Split the coefficient positions in any fixed way between two parties, each receiving at least $n^2/6$ edges. Fields can be on either side. For all sufficiently large $n$ and all integers $s\ge2$, a protocol with failure at most $1/s$ needs

```math
                         \Omega(n\min\{s,n\})
```

bits of worst-case communication. The same order holds in qubits for fixed-schedule quantum communication with prior entanglement. In particular **for $s\ge n$ the bound is optimal up to constants**, by sending the input. The parameter $s=n$ costs only linear unary length.

Consequently a classical streaming estimator reading the coefficients in any fixed order, with $p$ passes in that order and $S$ bits of working state, needs $pS=\Omega(n^2)$ for $s\ge n$. Cut the stream after half the edges and pass the state at most $2p-1$ times. Here the state includes all information carried forward and the estimate is produced at the end.

**Theorem 2 (one-way estimation).** Suppose Alice gets the fields and internal edges of the first $m$ spins, Bob gets everything else, $k=n-m$, and Bob outputs after a single fixed-length message. Put

```math
 D=8^m4^{\binom m2}=2^{m^2+2m}.
```

The message alphabet must have size at least

```math
                   D(1-O(1/s)-2^{-\Omega(k)}).
```

In particular for $s,k\to\infty$ the optimal fixed bit length is eventually exactly $m^2+2m$. This permits $k$ growing arbitrarily slowly. The upper bound sends Alice's reduced phase coefficients, defined below.

**Theorem 3 (moments and the small-value regime).** For large $n$, uniformly in integers $1\le t\le2^{-16}n$,

```math
 \left|\frac{\mathbb E X^t}{t!}-1\right|\le 2^{-n/100}.
```

In particular $X$ converges weakly to a mean-one exponential. For $1\le t\le 2^{-24} n$ we also prove $`1/(40t)\le\Pr[X\le 3/(20t)]\le\Pr[X\le 1/(4t)]\le 8/t`$. The scale $1/t$ lets the high-success condition detect a component of the answer that is costly to communicate. With $o(n)$ communication in Theorem 1 the sharp limiting success ceiling is

```math
 \max_{u\ge0}(e^{-4u/5}-e^{-4u/3})=
 (3/5)^{3/2}-(3/5)^{5/2}.
```

### Relation to the proposal and literature

The [revised proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3602) observes what an exponential limit would imply for the constant answer $A=N$. Theorem 3 proves that limit for this exact discrete ensemble. It yields success tending to $e^{-4/5}-e^{-4/3}$, above both discarded fractions $1/24$ and $1/16$. Optimizing gives the ceiling above. This also addresses the literal low-fraction estimator interpretation of Conjecture 2 of [Bremner, Montanaro and Shepherd (2016)](https://doi.org/10.1103/PhysRevLett.117.080501) and Conjecture 1 of [their 2017 paper](https://doi.org/10.22331/q-2017-04-25-8). Any finitely many small sizes can be handled by exhaustive evaluation. The revised promise requires success at least $1/2$ already at $s=2$.

I use the phase change of variables in [Bremner et al., Appendix F](https://arxiv.org/abs/1504.07999v2), where the bound on $\mathbb E X^2$ is 3. Here the exact value is $2-1/N$, and the proof controls orders growing linearly. The communication conclusions concern the revised high-success problem itself. [Goldberg and Guo](https://doi.org/10.1007/s00037-017-0162-2) study worst-case approximation. [Krovi, §§5–6](https://arxiv.org/abs/2206.05642v1) uses continuous random phases and exponentially small additive errors for IQP probabilities. Neither provides the required adversarial-exception reduction for these eight-valued inputs. The results below are proved directly, with no claim of a literature-wide priority search.

## 2. Counting moments

Set $\zeta=e^{i\pi/4}$ and $`z_i=1-2x_i`$. After removing a global phase, the summand is the character

```math
 f(x)=\zeta^{-\sum_i v_i x_i+\sum_{i<j}w_{ij}(-x_i-x_j+2x_ix_j)}
     =\zeta^{\sum_i b_i x_i+2\sum_{i<j}c_{ij}x_ix_j}.
```

Here $`b_i=-v_i-\sum_{j\ne i}w_{ij}\pmod 8`$ and $`c_{ij}=w_{ij}\pmod 4`$ are all independent uniform in their respective rings, by conditioning on the edges. The two displays of the phase serve different purposes. For communication we use the original coordinates, so the split of the input never changes.

Expand $X^t$ using $t$ positive and $t$ conjugated configurations. For each spin, put its $2t$ bits in a column $`u_i\in\mathbb F_2^{2t}`$. Write $`[u,v]=\sum_{\ell=1}^{2t}\epsilon_\ell u_\ell v_\ell`$ over the integers, with the first $t$ signs positive and the last $t$ negative. Orthogonality of the independent phases gives

```math
 \mathbb E X^t=2^{-tn}\#\{(u_i):[u_i,u_i]=0\bmod8,\ 
                            [u_i,u_j]=0\bmod4\ (i\ne j)\}.       \tag{1}
```

Call a tuple paired if the two lists of configurations agree as multisets. These tuples all contribute and their count is between $t!(N)_t$ and $t! N^t$, where $(N)_t$ denotes a falling factorial. At $t=2$ the weights match in each column, and on columns of weight one per side the equality or inequality of the chosen rows is preserved between every two columns. This gives a single permutation, hence the exact second moment stated above by counting the two matchings and their overlap.

We will prove the stronger bound that the number of **unpaired** contributing tuples is at most

```math
                          t! 2^{tn}2^{-n/90}                     \tag{2}
```

for large $n$ and $t\le2^{-16}n$. The loss from $(N)_t$ then gives Theorem 3's moment estimate.

### 2.1. An estimate inside a binary subspace

Reducing (1) modulo two shows that the column span $W$ is self-orthogonal for the ordinary binary dot product. Write $r=\dim W=t-d$. After choosing $r$ independent coordinate positions, use a systematic representation

```math
               W=\{(u,A^T u): u\in\mathbb F_2^r\},\qquad
               AA^T=I_r,\qquad A\text{ of size }r\times(t+d).
```

The signs travel with the coordinates. For $v\in W$ define $`q_v(x)=[v,x]/2\bmod2`$ on $W$. This is well-defined by orthogonality. Its polarization $`q_v(x+y)+q_v(x)+q_v(y)`$ is the trilinear sum $`\sum_\ell v_\ell x_\ell y_\ell\bmod2`$, by the integer formula for XOR. Thus its binary matrix in systematic coordinates is

```math
                 B_v=\mathrm{diag}(u)+A\mathrm{diag}(A^T u)A^T,
                 \quad v=(u,A^Tu).
```

If $`v_1,\ldots,v_r`$ are any basis among the columns, the fraction of $x\in W$ satisfying $`q_{v_i}(x)=0`$ for all $i$ is at most

```math
                   p_W=\mathbb E_{v\in W}2^{-\mathrm{rank}(B_v)/2}. \tag{3}
```

Indeed expand the indicator by averaging the signs of all binary linear combinations of the $`q_{v_i}`$. Their polar matrices range over $`B_{\sum a_i v_i}`$ with uniform coefficients $a_i$. For a quadratic $q$ with $q(0)=0$, squaring the bias and averaging the difference $q(x+h)+q(x)$ over $x$ gives zero unless $h$ belongs to the radical of its polar form, proving the rank bound. Only the polar matrices need be linear in $v$.

Let $R$ be the largest number of columns of $A$ admitting two disjoint row sets of size $R$ on each of which those columns form an invertible square. Use $R=0$ if necessary. Then

```math
           p_W\le 2^d q^R,\qquad q=(3+1/\sqrt 2)/4<15/16.         \tag{4}
```

To see this, put $w=A^T u$ and $M=\mathrm{diag}(u)A+A\mathrm{diag}(w)$. The difference $M-B_v A$ has rank at most $2d$, since $I+A^T A$ has rank $2d$ by $AA^T=I$. On the first row set $I$ and the selected columns $J$, $`u_I,w_J`$ are independent uniform vectors, using the invertible second row set. Retain rows with $u_i=1$ and columns with $w_j=0$. The resulting submatrix is the corresponding part of $A$. If $h$ rows were retained, choose $h$ pivot columns before seeing $w_J$. The number of these retained is binomial $(h,1/2)$ and lower bounds the rank. Averaging $2^{-\mathrm{rank}/2}$ first over the columns and then $h\sim\mathrm{Bin}(R,1/2)$ gives (4).

When $d=0$, if any $B_v$ is nonzero at least half are nonzero, so $p_W\le(1+1/\sqrt2)/2$. If all vanish, $W=W^\perp$ is closed under coordinatewise multiplication, by the trilinear formula. It contains the all-ones vector since all words are even. Group coordinates according to equality on all words of $W$. Each class indicator belongs to $W$ by multiplying, for each other class, a word separating it from the chosen class, complemented if needed. Thus there are $t$ classes, all of even size, hence all pairs. If every pair has opposite signs then every tuple in $W$ is paired and we omit this space. Otherwise toggling a same-sign pair changes the signed weight by $\pm2$, so at most half the words satisfy the weight constraint.

Consequently for every space still to consider and every choice of basis columns the fraction $p$ of words allowed by that basis and the weight constraint obeys

```math
                    2^{-d}p\le 2^{-(1+d+R)/64}.                \tag{5}
```

For $`d+R>0`$ use $\min(2^{-d},q^R)$, $15/16\le2^{-1/16}$ and $4\max(d,R)\ge1+d+R$. For $d=R=0$ use the preceding paragraph.

### 2.2. Counting the spaces

For fixed $d,R$, there are at most

```math
                   2^{2t}\,2^{6Rt}(r+1)^{t+d}
                 \le t!\,2^{(5+6R+d)t}                         \tag{6}
```

choices of $W$. Here is the reason the exponent can be linear in $t$ for small $R,d$. Use maximizing sets $I,I',J$ as in (4). For each column outside $J$, subtract the combination of $J$ matching it on $I$, or alternatively the one matching it on $I'$. Consider both residuals outside $I\cup I'$. If there were a nonzero entry of the first and a nonzero entry of the second in distinct rows, adjoining these rows to the respective sets and this column to $J$ would enlarge both invertible minors by elimination. Hence one residual has support of size at most one outside $I\cup I'$. It follows that $A$ is the sum of a matrix with at most one 1 per column and one of rank at most $3R$ (columns in the span of $J$ and the $2R$ coordinate vectors). Count rank factorizations of inner dimension $3R$, the sparse columns, and the choice of systematic positions. This proves the first bound. The second uses $(t+1)^t/t!\le (2e)^t$ and $t+1\le2^t$.

Pick the positions of a basis in at most $\binom nr$ ways and assign its values in at most $2^{r^2}$ ways. The other columns have at most $2^r p$ choices each. After division by $t!2^{tn}$ the contribution for fixed $d,R$ is bounded by

```math
 2^{(5+6R+d)t}\binom nr\,2^{-dr}\,(2^{-d}p)^{n-r}.
```

For $c=2^{-16}$ and $t\le cn$, $\binom nr\le (e/c)^{cn}\le2^{18cn}$ (also for $r=0$). By (5) the exponent is at most
$`[24c-(1-c)/64](1+d+R)n\le -(1+d+R)n/80`$.
Summing over at most $(t+1)^2$ choices proves (2). This proof only uses a linear number of spins relative to the moment order.

## 3. From moments to a communication bound

Use the Laguerre polynomials

```math
 L_j(x)=\sum_{r=0}^j(-1)^r\binom jr x^r/r!.
```

They are orthonormal for $e^{-x}dx$ on $`[0,\infty)`$. Indeed Leibniz's rule gives $e^{-x}L_j=(d/dx)^j(e^{-x}x^j)/j!$, and integration by parts gives orthogonality against smaller powers and squared norm one. Comparing coefficients also gives, with $L_{-1}=0$,

```math
 x L_j=(2j+1)L_j-(j+1)L_{j+1}-jL_{j-1},\qquad
 xL_j''+(1-x)L_j'+jL_j=0.                                     \tag{7}
```

For $`j>0`$ the derivative of $`L_j^2+x(L_j')^2/j`$ is $(2x-1)(L_j')^2/j$. Thus $|L_j(x)|\le1$ on $[0,1/2]$, including $j=0$ separately.

Below $`\mathbb E_*`$ denotes exponential integration. By Theorem 3's moment bound, for $i+j+1\le 2^{-16}n$ and $h=0,1$,

```math
 \left|(\mathbb E-\mathbb E_*)[X^h L_i(X)L_j(X)]\right|
 \le (i+j+1)3^{i+j} 2^{-n/100}.                               \tag{8}
```

Indeed $(r+\ell)!/(r!\ell!)\le 2^{r+\ell}$ for powers from the two polynomials. In particular the error is exponentially small even after summing polynomially many such terms.

### 3.1. A Fourier representation with small operator norm

For a split into coefficient sets $U,V$ as in Theorem 1, view a function $T(U,V)$ as a kernel with uniform probability measures on both sides. Its operator norm bounds $|\mathbb E T g(U)h(V)|$ for unit $L^2$ functions. The same bound holds with $g h$ replaced by an inner product of vectors of pointwise norm at most one, by expanding in an orthonormal basis and applying Cauchy–Schwarz.

**Lemma.** For $1\le j\le 2^{-20}n$ there is a real kernel $T_j$ with

```math
 \|L_j(X)-T_j\|_2\le 2^{-\Omega(n)},\qquad
 \|T_j\|_{\rm op}\le 2^{-jn/16}.                              \tag{9}
```

The constants are uniform in the split and $j$. For $j\ge2^{24}$ the same kernel works simultaneously for all the allowed splits.

To construct it, take an ordered list of $2j$ configurations with columns $u_i$, and write $\chi$ for its product of $j$ phases $f$ and $j$ conjugates. The frequency at edge $ab$ is

```math
          -[u_a,u_a]-[u_b,u_b]+2[u_a,u_b]\pmod8.               \tag{10}
```

Here and below signs are those for this list length. We specify good lists. For each side's edge graph, more than $9n/16$ vertices have degree at least $n/128$. Indeed removing the others costs at most $n^2/128$ edges and $`\sqrt{1/3-1/64}>9/16`$. Choose a reference set of at most $n/64$ vertices such that each such high-degree vertex has at least $h=\lceil 2^{-16}n\rceil$ neighbors in the set. Such a set exists for large $n$. Include each vertex independently with probability $1/128$. The size exceeds $n/64$ with probability at most $1/2$. For a neighbor count $Y$ its mean is at least $n/2^{14}$ and $\mathbb E 2^{-Y}\le e^{-n/2^{15}}$, so the union bound for $`Y<h`$ over all high-degree vertices tends to zero.

For a fixed split require that at each high-degree vertex the columns of those reference neighbors affinely span $\mathbb F_2^{2j}$, on both sides. For independent uniform lists this fails with probability at most $`2n\,2^{2j+1-h}`$ by counting affine hyperplanes. Also require all $2j$ configurations distinct, losing at most $\binom{2j}2/N$. Consequently the good fraction is $1-2^{-\Omega(n)}$.

For the simultaneous version, replace the affine requirement by the condition that **every** subset of $h$ columns has affine codimension less than $D_0=2^{18}$. For $j\ge2^{24}$ the failure probability is at most

```math
                    2^{n+(2j+1)D_0-hD_0}\le 2^{-2n}
```

for large $n$, by choosing the subset and $D_0$ independent affine equations. Both versions are invariant under interchanging the two lists of $j$ configurations.

Define

```math
                 T_j=\frac{(-1)^j}{j!N^j}\sum_{\rm good}\chi .
```

It is real by the interchange symmetry. First check the $L^2$ claim. In $\mathbb E T_j^2$ the paired contributions for each good first list allow at most $(j!)^2$ choices of the second, because all entries of the first list are distinct. Other contributions are bounded by (2) at $2j$, giving

```math
 \mathbb E T_j^2\le 1+\binom{2j}j 2^{-n/90}.
```

In $`\mathbb E T_j L_j(X)`$ the leading term contributes at least the good fraction, by the same pairing, now with the other list unrestricted. For a power $`r<j`$ there can be no paired contribution, since the first list alone needs $j$ more configurations on each side to pair. The absolute total from these terms is at most
$`\sum_{r<j}\binom jr\binom{j+r}j 2^{-n/90}\le 8^j2^{-n/90}`$.
With (8) this proves the first part of (9) by expanding the squared distance.

For the operator claim, fix either side's frequencies. Specify all columns at reference vertices and at vertices of low degree for that side, at most $29n/64$ columns altogether. For any remaining vertex $b$, subtract (10) for two reference neighbors $a,a'$ of $b$, and remove the known signed weights of $a,a'$. Dividing the even residue by two and reducing modulo two gives the ordinary binary dot product

```math
                           (u_a+u_{a'})\cdot u_b.
```

Thus there is at most one choice for $u_b$ in the fixed-split construction. For the simultaneous construction there are at most $2^{D_0}$ choices. In either case the number of good lists per fixed side frequency is at most

```math
                2^{2j(29n/64)}\,2^{jn/64}\le 2^{15jn/16},
```

using $D_0\le j/64$ when needed. Characters of each side are orthonormal bases under the uniform measures, by summing roots of unity. In these bases the kernel has entries given by the scaled frequency counts, up to a column permutation from conjugation. Its maximum absolute row sum and column sum are both at most $2^{-jn/16}$ after scaling. The operator norm is at most the geometric mean of these sums, by weighted Cauchy–Schwarz. This proves (9).

### 3.2. Detecting a high-order component using only relative accuracy

Take $1\le t\le 2^{-24}n$, put $d=20t$, and set

```math
       Q_d(x)=\sum_{j=0}^{d-1}(1-j/d)L_j(x),\qquad
       P_t(x)=t^{-1}\sum_{j=t}^{2t-1}L_j(x).
```

For $b_j=1-j/d$ up to $j=d$, (7) and orthogonality give

```math
 \mathbb E_* Q_d^2=\frac{(d+1)(2d+1)}{6d},\qquad
 \mathbb E_* X Q_d^2=\sum_{j=0}^{d-1}(j+1)(b_j-b_{j+1})^2
                       =\frac{d+1}{2d}.                        \tag{11}
```

By (8) each expectation under the true law differs by $2^{-\Omega(n)}$. Hence
$\mathbb E(1-20tX/3)Q_d^2\ge 3t$ for large $n$ (the exponential integral is at least $(20/3-7/2)t$). The integrand is nonpositive above $3/(20t)$ and is at most $((d+1)/2)^2\le 111t^2$ below, by (7). This proves the stated lower bound $1/(40t)$ on the small-value probability. Also

```math
                 \mathbb E P_t^2\le 2/t,\qquad
         P_t(x)\ge 1/2 \quad (0\le x\le 1/(4t)).                 \tag{12}
```

The latter follows from the alternating series $L_j(x)\ge 1-jx$ in this range, since consecutive absolute term ratios are $(j-r)x/(r+1)^2\le 1/2$.
Consequently $`\Pr[X\le 1/(4t)]\le 4\mathbb E P_t^2\le 8/t`$.

Consider the output event $`H=\mathbf 1\{a\le3/(16t)\}`$. On success it occurs whenever $X\le 3/(20t)$ and implies $X\le1/(4t)$. By (12) and Cauchy–Schwarz on the exceptional set, for $s\ge2^{17}t$,

```math
       \mathbb E[H P_t(X)]
       \ \ge\ \frac12\left(\frac1{40t}-\frac1s\right)
                      -\sqrt{\frac2{ts}}
       \ >\ \frac1{128t}.                                     \tag{13}
```

No numerical bound on a failed answer was used. The kernel $`K=t^{-1}\sum_{j=t}^{2t-1}T_j`$ thus has correlation at least $1/(256t)$ with the acceptance probability given the input, since (9) only incurs an exponentially small error against a bounded test. Its norm is at most $2^{-tn/16}$.

In a classical $b$-bit protocol with coins fixed, every leaf is a rectangle (each message restricts just one party's inputs given the history). Restricting it further by the output party's acceptance condition still gives a rectangle. There are at most $2^b$ leaves, and averaging over coins preserves the resulting correlation bound. Therefore

```math
                     b\ \ge\ tn/16-\log_2(256t).                \tag{14}
```

With $t=\lfloor\min(2^{-24}n,2^{-17}s)\rfloor$ this proves the claimed order for $s\ge2^{17}$. For $s\ge n$ it gives order $n^2$.

A further consequence of the simultaneous version is that if $t\ge2^{24}$ and the acceptance probability is any sum $`\sum_i \lambda_i g_i(U_i) h_i(V_i)`$ with factors bounded in modulus by one and possibly different allowed splits, then $`\sum_i|\lambda_i|\ge 2^{tn/16}/(256t)`$. This follows by the triangle inequality with the single kernel $K$.

For the quantum version, purify private randomness and measurements by keeping their outcomes in local auxiliary registers, with future operations controlled on those registers. This is possible since a measurement with operators $M_i$ satisfying $`\sum M_i^*M_i=I`$ acts isometrically as $`\psi\mapsto\sum_i |i\rangle M_i\psi`$. Expand each sent qubit in its computational basis. For initial shared unit vector $\psi$, the state after $b$ transmitted qubits and the final local acceptance projection is a sum of at most $2^b$ terms
$`(A_\ell(U)\otimes B_\ell(V))\psi`$
with local contractions. Indeed each transmission splits each term into two by taking a basis bra on the sender and appending that basis ket on the receiver. Squaring the norm gives at most $4^b$ terms of the form $\langle\psi,(C(U)\otimes D(V))\psi\rangle$ with contractions $C,D$. Each is an inner product of $`(C^*\otimes I)\psi`$ and $(I\otimes D)\psi$. The vector norm bound preceding (9) therefore gives (14) with $2b$ in place of $b$.

### 3.3. Small $s$ and the sharp limit at sublinear communication

Here are details to pass from fixed-order moments to distributional conclusions without any assumption of a continuous finite-size law. For any sequence of protocols with $b=o(n)$, take any event $H_n$ depending on the estimate alone. The same rectangle or vector argument at each fixed $j\ge1$, using (9), gives $`\mathbb E H_n L_j(X)=o(1)`$, uniformly in the event. Expanding any fixed polynomial in these polynomials shows

```math
            \mathbb E H_n X^r = r!\,\mathbb E H_n+o(1)
                    \qquad(r\ge0\text{ fixed}).                 \tag{15}
```

The event may also be identically one.

We explain why (15) implies
$`\Pr[H_n=1,X\in I]=\Pr[H_n=1]\int_I e^{-x}dx+o(1)`$
for every fixed interval $`I\subseteq[0,\infty)`$. On any subsequence take a further subsequence on which $\mathbb E H_n$ converges to $p$. The measures of $X$ restricted to the event are tight by $\mathbb E X=1$. They have a weakly converging further subsequence, as one sees by diagonalizing the cumulative masses at nonnegative rationals and taking the right-continuous extension (squeezing at continuity points, with no mass escaping by tightness). The limit has moments $pr!$ by truncation, since the next moments are bounded. Its Laplace transform at $`0<u<1`$ is $p/(1+u)$ by termwise expansion, absolutely integrable by the moment series. This determines the transform for all $`u>0`$ because its Taylor expansion at each $`u_0>0`$ converges for $`|u-u_0|<u_0`$, by domination by $`e^{-(u_0-|u-u_0|)x}`$. At integer arguments these are all polynomial moments of $e^{-X}$ on $[0,1]$, including the known total mass. They determine the measure by uniform polynomial approximation of continuous functions (for instance the Bernstein averages converge by uniform continuity and the binomial variance bound). The limit is thus $p e^{-x}dx$. Its interval boundaries have zero mass, proving the assertion by the subsequence argument. This also proves the weak convergence in Theorem 3.

Partition a fixed bounded range $[0,M]$ of estimates into finitely many bins of width at most $\eta$. In a bin with endpoints $u,v$, success requires $X\in[4u/5,4v/3]$. Apply the interval assertion to the event of each bin and sum. The total is at most
$\sup_{u\ge0}(e^{-4u/5}-e^{-4u/3})+4\eta/3+o(1)$
since the exponential density is at most one. Larger estimates add at most $5/(4M)$ by the first moment. Let $M\to\infty$ and $\eta\to0$. Differentiation gives the maximum at $u=(15/8)\log(5/3)$, attained in the limit by rational constants approaching it. This proves the stated ceiling, strictly below $1/2$. Thus success at least $1/2$ requires $\Omega(n)$ communication, since otherwise a subsequence would have $b=o(n)$. This covers the bounded range $`2\le s<2^{17}`$ in Theorem 1.

## 4. Sharp one-way bound

Write a configuration as $(x,y)$ for the first $m$ and the last $k$ spins. Let $f_A(x)$ denote Alice's phase in Section 2 on her clique alone (using internal edges only in the reduced fields). In this section $A,A'$ label Alice's inputs. For two such inputs set

```math
                \rho=\left|2^{-m}\sum_x f_A(x)\overline{f_{A'}(x)}\right|.
```

Their reduced classes are their $m$ residues $b_i$ and $\binom m2$ residues $c_{ij}$, hence uniform among $D$ classes. If the classes differ then

```math
                          \rho^2\le \cos^2(\pi/8)<7/8.           \tag{16}
```

Indeed, choose a variable incident to a different reduced edge, or a different field if all reduced edges agree. Averaging over its bit with the others fixed gives squared modulus $\cos^2(\pi l/8)$ with $`l=\Delta b_i+2\sum_j\Delta c_{ij} x_j\bmod8`$. For odd $l$ the bound holds directly. For even parity the chance of $l=0$ is at most half by toggling an incident differing edge's other bit (or zero for a nonzero field alone), and otherwise the squared modulus is at most $1/2$. Apply Cauchy–Schwarz to the outer average. This proves (16) and shows that distinct classes do give distinct phase functions.

### 4.1. A conditional moment estimate

Take **any coupling** of uniform Alice inputs $A,A'$, independent of Bob's uniform data. It can depend on public coins independent of Bob. Let $X,Y$ be the two normalized target values using the same Bob data. Let $J$ be an indicator depending only on the coupled inputs and coins. For every fixed polynomial $g$,

```math
 \begin{aligned}
 \mathbb E[Jg(Y)]&=\mathbb E[J]\,\mathbb E_* g(Y)+O_g(2^{-\Omega(k)}),\\
 \mathbb E[JXg(Y)]&=\mathbb E\!\left[J\big((1-\rho^2)\mathbb E_*g(Y)
                         +\rho^2\mathbb E_* Yg(Y)\big)\right]
                         +O_g(2^{-\Omega(k)}).                  \tag{17}
 \end{aligned}
```

The constants are uniform in $m$ and the coupling. It is enough that both Alice marginals are uniform before conditioning on $J$.

For the proof expand a monomial $Y^t$ or $XY^{t-1}$ with fixed $t\ge1$. The average over the last $k$ fields and internal edges imposes exactly (1) on the $2t$ suffixes $y$. Call a suffix list regular if it pairs by a permutation and the $t$ positive suffixes **together with the length- $k$ all-ones word** are linearly independent over $\mathbb F_2$. The permutation is then unique. For each permutation the normalized count of regular lists after division by $2^{kt}$ is $1-O_t(2^{-k})$, by the union bound over nontrivial binary linear relations. The normalized count of all other contributing lists is $O_t(2^{-\Omega(k)})$ by (2) with $n=k$ and that same union bound.

To bound the latter lists despite the unconstrained prefix length, keep the cross edges $H$ fixed for now. For a fixed suffix the normalized prefix sum is

```math
 U_A(y,H)=2^{-m/2}\sum_x f_A(x)
       \zeta^{\sum_{i\le m<j} w_{ij}(-x_i-y_j+2x_i y_j)}
```

where $y_j$ uses the original spin index. Under uniform $A$ its magnitude has exactly the original $m$-spin law for the normalized amplitude, since the extra exponent is linear plus constant in $x$. Its $2t$-th moment is bounded by a constant depending only on $t$, by Theorem 3 for large $m$ and the trivial finite bound for smaller $m$. The same holds for $A'$. Hölder's inequality bounds the absolute expectation of any product of the $2t$ such factors or conjugates times $J$ by this constant, including coupled inputs. Thus irregular lists cost $O_t(2^{-\Omega(k)})$ in total.

On a regular list the cross edges force each matched prefix pair to agree. Indeed for a given prefix bit let $\delta_\ell$ be its positive minus matched negative bit at row $\ell$. Vanishing frequency for every cross edge at that bit gives

```math
                  \sum_\ell \delta_\ell(2 y^\ell_j-1)=0\bmod8
                            \qquad(j>m).
```

Subtract the equations for two $j$'s, divide by two and reduce modulo two. The differences of the column patterns span $\mathbb F_2^t$ because a nonzero vector orthogonal to all of them would give a nontrivial sum of positive suffixes equal to a constant word. Thus all $\delta_\ell$ are even and hence zero. Conversely matched prefixes always satisfy the constraints. The all-ones condition matters here. With just the independent suffixes $10,01$, the equations also admit $\delta=(1,1)$.

The normalized sum over each matched pair is now one for equal input labels, and the complex overlap or its conjugate otherwise. For $Y^t$ every permutation contributes one. For $XY^{t-1}$, $(t-1)!$ permutations match the distinguished row to itself and the others give $\rho^2$. The result is $(t-1)!(1-\rho^2)+t!\rho^2$ up to the indicated errors. This proves (17), with the constant monomial of the first identity immediate.

### 4.2. Collisions of messages

Expose all randomness as public coins and, given the coins, draw Alice's input uniformly. Draw $A'$ independently from the uniform conditional distribution given the same message and coins. Both input marginals are uniform. Draw Bob's independent data once. Put $J=1$ if the reduced classes differ and write $p=\mathbb E J$. Bob produces the same answer for both inputs. If both answers succeed then $X\le(5/3)Y$.

Use $g=Q_{32}^2$ from (11) in (17). For $B=(X-5Y/3)Q_{32}(Y)^2$ we have

```math
             \mathbb E[JB]\ge p/2-O(2^{-\Omega(k)}).
```

In fact (16) and (11) bound the coefficient below by
$`\frac18(33\cdot65/192)-\frac53(33/64)>1/2`$.
Since $B\le0$ on joint success, it suffices to bound the part of the expectation on failures. We have

```math
                        \mathbb E[JB^2]\le C p+O(2^{-\Omega(k)}).
```

Indeed $B^2\le C'(1+X^{128}+Y^{128})$ by its degree and nonnegativity of $X,Y$. Apply the first identity in (17) in both orders. Cauchy–Schwarz on joint failure, of probability at most $2/s$, yields

```math
          p/2-O(2^{-\Omega(k)})\le
                    \sqrt{(2/s)(C p+O(2^{-\Omega(k)}))}.
```

This implies $p=O(1/s)+2^{-\Omega(k)}$ by squaring when $p$ dominates the exponential errors.

For each fixed public seed and message, conditional class collision probability is the sum of squared class probabilities and is at most the largest class probability. Multiplying by the message probability gives at most $1/D$ because each class was uniform. Summing over $M$ possible messages and averaging the seed gives $1-p\le M/D$. This proves Theorem 2. Sending the class suffices by exhaustive summation at Bob. For clarity, $F$ after phase removal is in $\mathbb Z[\sqrt2]$ with integer coefficients of $O(n)$ bits, by pairing conjugate eighth roots. A nonzero such value has magnitude at least the reciprocal of the magnitude of its algebraic conjugate, by the integer norm. Thus exact zero detection and a relative-accuracy rational output of polynomial bit length are available with unlimited local computation.

## 5. Improving the oracle's accuracy on random targets

Throughout this section $b,c$ are the target's reduced fields and edges from Section 2. For $u\in G=(\mathbb Z/4)^n$ define

```math
        z(u)=e^{i\theta} N^{-1/2}\sum_x f(x)i^{u\cdot x}.
```

Here $\theta$ is an independent uniform angle **only in the analysis**. A common rotation has no effect on any queried squared magnitude, and $|z(0)|^2=X$. For every fixed target, orthogonality over shifts gives

```math
                         \mathbb E_{u\in G}|z(u)|^2=1.           \tag{18}
```

### 5.1. A polynomial sample of quadruples

Take $B=20(\lceil C\rceil+5)$ and $R=\sqrt{B\log n}$, using natural logarithms. Put $A_0=\lceil 16B+20\rceil$, $K=2A_0+\lceil C\rceil+12$, $M=n^K$ and

```math
                         r=2^{20}(K+3)(\log n)/\sqrt n .
```

Only $M$ is used by the sampling algorithm. The large exponents make this a theoretical reduction. Generate $M$ independent groups, each using fresh independent uniform $`u_0,u_1,u_2`$ in $G$ and

```math
                          u_3=u_1+u_2-u_0.
```

The four amplitudes of a group use the same target. We show that except with probability $O(n^{-C-2})$ the groups approximate **every** complex quadruple in the product of four radius- $R$ disks to within $2r$ in each complex entry. In particular the four values can approximate a desired zero-sum relation even though the four shifts obey a constraint.

Here is a proof with quantitative error control. Consider $q=4$ or $8$ labeled amplitudes from one or two groups. Let $V$ be the $2q$-dimensional vector of real and imaginary parts. Compare with independent complex Gaussians of density $\pi^{-1}e^{-|z|^2}$ per coordinate, giving a real vector $`V_*`$.

For a product of $t$ amplitudes and $t$ conjugates with arbitrary repeated labels, $1\le t\le 2^{-16}n$, the mixed moment differs from the Gaussian one by at most $t!2^{-n/100}$ for large $n$. In fact averaging over $b,c$ imposes (1) regardless of shifts. Unpaired tuples contribute at most (2) divided by $N^t$. Count the paired tuples by permutations, allowing overcount of at most $t!\binom t2/N$ after normalization, due to repeated positive configurations. A label-preserving permutation contributes one, exactly as for the Gaussian moment (integrate in polar coordinates to get zero for unequal powers and $h!$ for powers $h,h$). Any other permutation matches some distinct labels. In their shift difference at least one independent shift has a coefficient odd modulo four, by the explicit group construction. Averaging over that shift requires a linear relation modulo four among the positive configurations with a unit coefficient at the mismatched row. For each spin, fixing the other rows leaves at most one choice of its bit there, costing at most $2^{-n}$ in fraction. Summing proves the claim. Unequal numbers of amplitudes and conjugates have moment zero on both sides by the common random rotation.

We spell out the step from moments to samples because weak convergence alone would not suffice. For $`\|\xi\|_\infty\le 2^{-16}\sqrt n`$, the characteristic functions of $`V,V_*`$ differ by $2^{-\Omega(n)}$. Write the real linear form as a combination of amplitudes and conjugates with sum of absolute coefficients at most $L=16\cdot 2^{-16}\sqrt n$. Taylor expand $e^{ix}$ through order $2J-1$ for $J=\lfloor 2^{-16}n\rfloor$. The difference of the truncated expectations is at most

```math
        2^{-n/100}\sum_{t=1}^{J-1}\frac{t!L^{2t}}{(2t)!}
                   \le 2^{-n/100}\exp(L^2).
```

The two remainders together are bounded by $3 J!L^{2J}/(2J)!\le 3(L^2/J)^J$, using the real Taylor remainder and the even moment estimate. Both bounds decay exponentially.

Put $p=\lceil (K+2)\log n\rceil$. Use the density $h$ of a sum of $p$ independent uniforms on $[-1/p,1/p]$ as a continuous bump supported on $[-1,1]$. Convolution with probability densities gives $`\|h\|_\infty\le p/2`$. Its Fourier transform is $(\sin(v/p)/(v/p))^p$, bounded in modulus by $\min(1,(p/|v|)^p)$. For arbitrary centers $a$ and $D=2q$, the expectation of

```math
                      \prod_{\ell=1}^D h((V_\ell-a_\ell)/r)     \tag{19}
```

differs from the Gaussian expectation by $O(n^{-K})$, uniformly in $a$. Indeed in the Fourier integral for (19) the characteristic function is taken at frequency $v/r$. The one-dimensional transform has absolute integral at most $4p$. The part $`\|v\|_\infty\le T=2^{-16}r\sqrt n`$ has error at most $(4p)^D2^{-\Omega(n)}$. Since $T\ge16p$ for large $n$, integration of the power bound outside $[-T,T]$ costs at most $2p(p/T)^{p-1}/(p-1)$ per exceptional coordinate. A union bound gives total tail error $O_D((4p)^{D-1}16^{1-p})=O(n^{-K})$. For completeness the inversion used here follows by first multiplying the transform by $`e^{-\lambda\|v\|^2/2}`$. The Gaussian integral then gives convolution with a centered Gaussian of variance $\lambda$ in each coordinate. Let $\lambda\downarrow0$ using continuity of the bump and integrability of its transform.

Take a grid of mesh $r/2$ covering $[-R,R]^8$, including nearest grid points, of cardinality $O((1+R/r)^8)=O(n^5)$. For each grid point let $W$ be (19) for one group, and $\mu$ its independent Gaussian expectation. We have $\mu\ge n^{-A_0}$ uniformly for large $n$. Indeed the Gaussian density over the support is at least $\pi^{-4}e^{-8(R+2)^2}$, and the integrated bump has volume factor $r^8$. For two groups at the same center the Gaussian expectation of the product is $\mu^2$. The $q=8$ comparison therefore bounds the covariance by $O(n^{-K})$, even with the target and rotation shared. With $\overline W$ the empirical average, using $|W|\le(p/2)^8$, we get

```math
                   \mathbb E(\overline W-\mu)^2
                             =O(p^{16}/M+n^{-K}).
```

By Markov's inequality and a union bound the chance that any grid point has no group with positive bump is $O(n^{5+2A_0-K}p^{16})=O(n^{-C-2})$. Each real component can then be approximated to within $5r/4$, giving complex distance less than $2r$. This proves the density property.

### 5.2. Which queries are made

Use as labels all $4M$ group entries and one target label of shift zero. Denote their true amplitudes by $z_i$ where the subscript now indexes labels. Preselect the following linear forms $L$ in the labels.

* Take every single $z_i$.
* For all ordered distinct labels take $`z_i-z_j`$ and $`z_i-i z_j`$.
* In each group take $`z_0+z_1-z_2-z_3`$, with indices local to the group.

For each form query an Ising instance whose answer after known rescaling estimates $|L(z)|^2$. Use the original reduced internal edges $c$ and shift the original reduced fields to $b+2u_i$ for the first label. For a single this already suffices. For a pair add one bit with incident reduced edges $`u_j-u_i`$ and reduced field $4$ or $6$ respectively. Summing over that bit gives exactly the two coefficients $1,-1$ or $1,-i$. For a group start at $u_0$, add bits with incident edges $`u_1-u_0,u_2-u_0`$, fields $0,4$, and mutual reduced edge zero. Summing over these two bits gives the four signs $+,+,-,-$ at precisely the four shifts. In all cases divide the raw oracle answer by **$N=2^n$**, including at the larger sizes, since the extra bits implement an unnormalized sum. To lift reduced data back to the input format, independently choose each edge's high bit uniformly and solve for the original fields using Section 2.

The queries have controlled marginals. Any two distinct random labels in a group have independent uniform shifts, by the linear formula for $u_3$, and labels in different groups do also. Differences involving the fixed target are uniform. In a group the two incident edge vectors are jointly uniform. The original uniform $b$ masks the first shift independently of all these edge vectors. Thus singles are uniform, pairs are uniform conditional on one fixed reduced field, and group queries are uniform conditional on two reduced fields and one reduced edge. The density ratios to uniform are at most $1,8,256$. If $Q$ is the number of forms, use the same integer $s=\lceil 256Q n^{\lceil C\rceil+3}\rceil$ throughout. The union bound gives probability at most $n^{-C-3}$ of even one failed estimate. This argument uses the deterministic per-size promise directly, including arbitrary dependence among answers. Both $Q$ and the total unary query length are polynomial for fixed constants.

### 5.3. Finding a consistent set of complex numbers

Suppose the queries all succeed and the density property holds. For each form let $a_L$ be the answer divided by $N$. For positive $a_L$, let $B_L$ be eight times the least integer power of two at least $\sqrt{a_L}$ (negative exponents allowed), and set $B_L=0$ at zero. Comparing rational squares suffices. Then

```math
                         4|L(z)|\le B_L\le20|L(z)|.
```

Choose the first label $`*`$ with its single answer in $[1/8,8]$. Such a label exists by density near 1, and $`1/4\le |z_*|\le4`$. Look for complex values $y_i$ with $`y_*=1`$ and

```math
         |\mathrm{Re} L(y)|,\ |\mathrm{Im} L(y)|\le B_L
                              \qquad\text{for all forms}.       \tag{20}
```

The rotated and scaled true vector $`z/z_*`$ is feasible.

Here are implementation details to avoid requiring exact real optimization. With probability $1-O(n^{-C-2})$ all sampled and target amplitudes are at most $n$ in magnitude. Each has the original marginal magnitude law and one can use a fixed moment in Theorem 3 larger than the exponent of $M$ plus $C+5$, followed by a union bound. Substitute the anchor and start the other real variables at zero. Whenever a half-space is violated by more than $1/n$, project orthogonally onto its bounding hyperplane. Its normal has entries $0,\pm1$ and squared norm at most four. Each step reduces squared distance to the feasible witness by at least $1/(4n^2)$, by the projection formula. Initial squared distance is at most $16n^2(4M+1)$, so a cap of $100n^4(4M+1)$ steps suffices. Return a default zero upon a missing anchor, an impossible constant inequality, or exhausting the cap. Computation is rational with polynomial bit lengths. A common denominator for all dyadic bounds has polynomial bit length given the promised answer lengths, and a projection multiplies the common denominator by at most four. This also bounds growth on bad inputs over the capped number of steps.

The resulting vector satisfies for every listed form

```math
                      |L(y)|\le 32(|L(z)|+1/n).                 \tag{21}
```

For a pair using the same label twice the difference estimate is trivial, and the estimate with multiplier $i$ follows from the single bound with an enlarged absolute constant.

### 5.4. Rigidity and normalization

We claim that there is a complex $\alpha$ of magnitude bounded above and bounded away from zero by absolute constants such that

```math
                       y_j=\alpha z_j+O(r)\quad (|z_j|\le R).  \tag{22}
```

This factor is used only in the proof. For each $w$ in the radius- $R$ disk, choose a label with $|z_j-w|\le 2r$ and put $`f_0(w)=y_j`$ for one such choice. By (21) for differences, any two labels within $2r$ of $w$ have $y$ values within $O(r)$ of each other. Singles give $f_0(0)=O(r)$ and $|f_0(w)|=O(|w|+r)$. The pair forms with multiplier $i$ give $`f_0(iw)=i f_0(w)+O(r)`$. For $u,v,u+v$ in the disk, use a group approximating $(u,v,u+v,0)$. Its four-term form has true modulus at most $8r$, so (21) and the difference bounds imply

```math
                     f_0(u)+f_0(v)-f_0(u+v)=O(r).
```

All constants are uniform. Set $\alpha=f_0(R)/R$ and $g(x)=f_0(x)-\alpha x$ on $[0,R]$. If $D=\sup |g|$, then for $x\le R/2$ doubling gives $|g(x)|\le D/2+O(r)$. For $`x>R/2`$ use $g(R)=0$ and reflection to get the same bound. Hence $D=O(r)$. Negation, multiplication by $i$ and adding real and imaginary parts extend the bound to the disk. Transferring back to labels proves (22). The bound on $f_0(R)$ gives the upper bound on $|\alpha|$ and $`y_*=1`$, $`|z_*|\le4`$ give the lower bound.

Let $I$ consist of the first labels of all $M$ groups. Compute $`S=M^{-1}\sum_{j\in I}|y_j|^2`$. Conditional on the target and angle, the corresponding $z_j$ are independent with squared magnitudes of mean one by (18). The unconditional second moment of those squared magnitudes is at most two. Thus

```math
        \Pr\left[\left|M^{-1}\sum_{j\in I}|z_j|^2-1\right|>r\right]
                     \le 2/(Mr^2).
```

Moreover by Theorem 3 with $h=\lfloor R^2/2\rfloor$,

```math
         \mathbb E[X\,\mathbf 1_{\{X>R^2\}}]
                   \le 2h!/(R^2)^{h-1}\le 2R^2\,2^{-h}.
```

By the choice of $B$, Markov's inequality shows that the empirical contribution of $`|z_j|>R`$ to the last average is at most $r$, and the target is in the disk, except with probability $O(n^{-C-2})$. By singles in (21) the corresponding tail contributes $O(r)$ also to $S$. On the disk (22) gives squared-modulus errors $O(r|z_j|+r^2)$, averaging to $O(r)$ by Cauchy–Schwarz. Therefore $S=|\alpha|^2+O(r)$.

Output $\widehat X=|y_{\rm target}|^2/S$ with default zero if $S=0$. With all but $O(n^{-C-2})$ probability this gives

```math
                 |\widehat X-X|\le O(rX+r\sqrt X+r^2).           \tag{23}
```

The angle in this proof never entered the algorithm, so the probability statement also holds over just target and algorithm coins. Since $X\le R^2$ on this event, (23) gives the asserted absolute bound.

For the relative statement use $C=2$ and any tolerance $\tau\le1$ with $\tau/r\to\infty$. Restrict to $`X\ge x_0=D_1(r/\tau)^2`$ with a sufficiently large fixed $D_1$. Dividing (23) by $X$ gives relative error at most $\tau$ for large $n$, since $r/\sqrt X\le\tau/\sqrt{D_1}$. The omitted event has probability $O(x_0)$ by (12), using $t=\lfloor 1/(4x_0)\rfloor$ (eventually admissible as $n x_0\to\infty$). This includes possible zeros on the omitted set. Taking $\tau=r^{2/3}$ or $\tau=n^{-b}$ gives the two relative statements of Section 1.

## 6. What remains

The accuracy reduction still takes a **uniform random target**. It neither controls individual worst-case instances nor gives the exponentially fine precision often used in counting reductions. A polynomial-time machine can afford quadratic communication and can store all input coefficients. Consequently the communication results and the accuracy improvement together leave open both the requested worst-case #P reduction and the alternative of an efficient estimator.

The accompanying verifier audits finite identities and inequalities. It does not infer asymptotics from small instances or certify a complexity-class separation.

