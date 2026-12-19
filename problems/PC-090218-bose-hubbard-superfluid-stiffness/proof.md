# A winding bound for the square Bose–Hubbard torus at unit filling

**Partial result for PC-90218.** Write $N=L^2$, $\Lambda=(\mathbb Z/L\mathbb Z)^2$ and take exactly $N$ bosons with

```math
H(\phi)=-\sum_{x,j}\left(e^{i\phi\delta_{j1}/L} b_x^\dagger b_{x+e_j}
+e^{-i\phi\delta_{j1}/L} b_{x+e_j}^\dagger b_x\right)
+2\sum_x n_x(n_x-1).
```

Let $`\Delta_L(\phi)=E_L(\phi)-E_L(0)`$ be the change in the bottom eigenvalue. For every integer $L\ge4$ and $|\phi|\le\pi$ I obtain

```math
\boxed{\quad
\max\left\{\frac{4}{\pi^2}(3+\sqrt8)^{-L},
\ \frac{1}{10000}\left(\frac{10}{39}\right)^L\right\}\phi^2
\ \le\ \Delta_L(\phi)\ \le
\frac{6991}{7000}\,2L^2(1-\cos(\phi/L)).
\quad} \tag{1}
```

The first lower bound has a short analytic proof. The second uses finite, exact local inequalities with an analytic treatment of all higher occupations. For the best coefficient on this interval I obtain the asymptotic bound

```math
c_L=\inf_{0<|\phi|\le\pi}\frac{\Delta_L(\phi)}{\phi^2},
\qquad
\liminf_{L\to\infty}c_L^{1/L}\ \ge\ \frac{20}{41+\sqrt{1281}}.
\tag{2}
```

The same lower bounds on the quadratic coefficient apply to $E_L''(0)/2$. The lower coefficients in (1) still decay with size, so these estimates leave the requested positive size-independent stiffness open.

There is also an exact reduction. **For any one fixed $\theta$ with $\theta/(2\pi)$ irrational, the question has a positive answer if and only if $`\liminf_L\Delta_L(\theta)>0`$.** Failure would imply uniform convergence of $\Delta_L$ to zero on the entire twist circle along a subsequence. No assumption on derivatives uniform in $L$ is needed.

## 1. Ground-state transform and reduction to a fixed angle

Use ordered positions $`X=(x_1,\ldots,x_N)\in\Lambda^N`$ with counting measure and symmetric wave functions. An occupation vector of amplitude one gives equal amplitudes $`(\prod_x n_x!/N!)^{1/2}`$ on its ordered realizations. Moving one label along a bond gives the usual bosonic hopping after summing over labels, with matrix element of magnitude $`\sqrt{n_x(n_y+1)}`$ for a hop $x\to y$. The diagonal potential is
$`V(X)=4\sum_{a<b}\mathbf1_{x_a=x_b}`$.

Write $`u>0`$ for the normalized ground vector at zero twist. On the full ordered graph the zero-twist off-diagonals are $-1$ on edges and zero elsewhere. Connectivity and Perron–Frobenius applied after a scalar shift and sign reversal give simplicity and positivity. Uniqueness makes $u$ symmetric and invariant under lattice symmetries. Its eigenvalue is therefore $E_L(0)$. Simplicity also gives analyticity near zero, by the implicit function theorem for the characteristic polynomial. Complex conjugation makes the energy even.

Let $Y=X+e_j^{(a)}$ move label $a$ one step in direction $j$. With $`A_{XY}=\phi\delta_{j1}/L`$ and reversed sign on the reverse edge, set

```math
Q_\phi(f)=\sum_{X,a,j}u(X)u(Y)|f(X)-e^{iA_{XY}}f(Y)|^2 .
```

Here $H$ on ordered positions acts by the potential and the individual label hops with matrix entries $-e^{iA_{XY}}$. Each unoriented edge occurs once in the sum. Expanding the square and using $H(0)u=E_L(0)u$ gives

```math
Q_\phi(f)=\langle uf,(H(\phi)-E_L(0))uf\rangle .
\tag{3}
```

This identity holds even for nonsymmetric tests. Minimize it on symmetric $f$ with $`\|uf\|_2=1`$ to get $\Delta_L(\phi)\ge0$. Replacing a twisted state by its modulus can only reduce its energy at zero twist. Testing with $u$ gives $\Delta_L(\phi)\le 2N(1-\cos(\phi/L))\le\phi^2$, since each one-label shift has overlap at most one.

Put $`d_L(\phi)=\sqrt{\Delta_L(\phi)}`$. This is $2\pi$-periodic by the gauge multiplier $`\exp(\pm 2\pi i\sum_a x_{a,1}/L)`$ with sign chosen to undo a $2\pi$ change. It is 1-Lipschitz. For a normalized minimizing state at $\phi$, write $J$ for the expectation of $H'(\phi)$. Taylor's inequality for this fixed state gives

```math
0\le\Delta_L(\phi+t)\le \Delta_L(\phi)+tJ+t^2
```

for all real $t$, since $`\|H''\|\le2N/L^2=2`$. Thus $|J|\le 2d_L(\phi)$, giving $`d_L(\phi+t)\le d_L(\phi)+|t|`$. Interchange the angles for the reverse bound.

For integers $k\ge1$ replace $f=re^{i\alpha}$ at twist $\phi$ in (3) by $re^{ik\alpha}$ at twist $k\phi$, with zero mapped to zero. The squared radial difference stays unchanged and the angular term increases by at most $k^2$, since $|1-z^k|\le k|1-z|$ on the unit circle. Hence

```math
d_L(k\phi)\le k d_L(\phi). \tag{4}
```

If $`d_L(\theta)\ge b>0`$ eventually, take the representative $`0<\theta\le\pi`$ using evenness and periodicity. For $`0<|\phi|\le b`$ take $k$ nearest to $\theta/|\phi|$. Since $b\le\theta$, we have $1\le k\le 3\theta/(2|\phi|)$ and $kd_L(\phi)\ge b/2$. This proves the target with $c=b^2/(9\theta^2)$ and $\phi_0=\min(b,\pi/2)$.

Conversely, if the target holds, for any irrational $\theta/(2\pi)$ there is a fixed $k$ with $`0<\mathrm{dist}(k\theta,2\pi\mathbb Z)\le\phi_0`$ by pigeonholing multiples on the circle. Apply (4). Finally, if the target fails, fix such an irrational angle and take a subsequence on which $d_L(\theta)\to0$. All integer multiples then have vanishing cost. They form a dense set since arbitrarily small nonzero steps and their multiples give arbitrarily fine nets. The Lipschitz estimate on each finite net proves uniform convergence along that subsequence.

## 2. Moving one label and measuring its amplitude variation

Suppress $L$ and $\phi$ in $\Delta$, let $\psi=uf$ be a normalized symmetric twisted ground state and put $v=|\psi|$. Write $\mathbb E$ for expectation over $X$ with weight $v(X)^2$. Use the zero-twist nonnegative kinetic operator $K=H(0)+4N-V$ and the quantities

```math
d=\langle v,Kv\rangle/N,\qquad
C=\mathbb E\sum_x n_x(n_x-1)/N .
```

The local estimates proved in Section 5 give $(E_L(0)+4N)/N\le3/2$, so

```math
d+2C\le 3/2+\Delta/N. \tag{5}
```

For displacements $r$ of the first label alone put $p_r=u(X+r^{(1)})$ and

```math
R(r)=\sum_{e=\pm e_1,\pm e_2} p_{r+e}/p_r .
```

Translate $v$ by $r$ on this label, so $v_r(X+r^{(1)})=v(X)$. Its kinetic energy is unchanged because the individual coordinate shifts commute. The change of expected potential is

```math
D(r)=4\left(\frac1N\mathbb E\sum_x n_x n_{x+r}-\mathbf1_{r=0}-C\right)\le4. \tag{6}
```

Indeed the tag has to be removed from site $x$ when counting its partners, and its original location is distributed according to $n_x/N$ conditional on the occupations. The inequality follows by Cauchy–Schwarz.

In (3) at zero twist with test $v_r/u$, the entire translated state's form is at most $\Delta+D(r)$. Its first-label contribution alone equals $d-4+\mathbb E R(r)$, by expansion and symmetry of the original $v$. Indeed, the squared terms sum to $\mathbb E R(r)$ and the cross terms sum to the negative of the first label's adjacency expectation, $d-4$. All other contributions are nonnegative. Thus

```math
\mathbb E R(r)\le 4-d+\Delta+D(r)\le8+\Delta. \tag{7}
```

This argument uses the ordered graph only for the test, without relaxing the particle number.

For an integer $s$ consider the horizontal row at vertical offset $s$ from the tag. Set

```math
a_j=\log(p_{(j+1,s)}/p_{(j,s)}),\quad
T_s=\sum_{j=0}^{L-1}|a_j|,\quad
F_s=\frac1L\sum_{j=0}^{L-1} (2\cosh a_j-2),\qquad
h(z)=\mathrm{arcosh}(1+z/2).
```

Let $S$ be an independent integer offset, with finite support and probabilities $b_s$, and include it in expectations when present. Convexity of $2\cosh t-2$ gives

```math
\mathbb E T_S\le Lh(\mathbb E F_S). \tag{8}
```

Denote the periodized probabilities on the vertical circle by $\bar b_s$. Let $B$ be convolution on $\Lambda$ by $\bar b_s/L$ at $(j,s)$, and use the unnormalized site inner product $(\cdot,\cdot)$. Average (7) over $r=(j,S)$ with uniform $j$. For each row the horizontal part of $R$ averages to $2+F_S$. The two vertical terms together average to at least $`2\sum_s\sqrt{b_s b_{s+1}}`$ by pairing reciprocal ratios at adjacent offsets, even when rows wrap around. Consequently

```math
\mathbb E F_S\le
\Delta-d+4\left(\mathbb E(n,Bn)/N-\bar b_0/L-C\right)+I_b,\qquad
I_b=2-2\sum_s\sqrt{b_s b_{s+1}}. \tag{9}
```

## 3. Winding paths

For $s=0$ alone, discard the nonnegative vertical part of the translated form before estimating ratios. In detail, its first-label horizontal part is $d_1-2$ plus the expected horizontal ratios, where $d_1\ge0$ is the horizontal part of $d$. Averaging the bound $\Delta+D(r)$ over $r=(j,0)$ gives
$\mathbb E F_0\le\Delta+4-4/L$ by (6).

For general $s$, move the tag vertically $|s|$ steps in the indicated direction, traverse one full positive horizontal row and retrace the vertical path. Let $A_s$ be the sum on the outward vertical path of $`\max(0,\log(p_r/p_{r+e}))`$. All values of $u$ on the loop are at least $`u(X)\exp(-A_s-T_s/2)`$ because the signed row increments sum to zero. The accumulated phase is $\phi$. Telescoping the phase-adjusted differences of $f$ and applying Cauchy–Schwarz yields

```math
4\sin^2(\phi/2)|\psi(X)|^2 e^{-2A_s-T_s}
\le (L+2|s|)\sum_{\text{path edges }YZ} u(Y)u(Z)
       |f(Y)-e^{iA_{YZ}}f(Z)|^2. \tag{10}
```

For fixed $s$ sum over all starting $X$. Each step translates the whole ordered configuration space bijectively, so the right side sums to $`(L+2|s|)(L Q_1+2|s|Q_2)/N`$, where $Q_j$ is the entire direction- $j$ part of (3). Here we used label symmetry, and $`Q_1+Q_2=\Delta`$. With $m_i=\mathbb E|S|^i$, define

```math
P_b=\max\{1+2m_1/L,\ 2m_1/L+4m_2/L^2\}.
```

Averaging (10), then applying Jensen and (8), proves

```math
\Delta\ \ge\ \frac{4\sin^2(\phi/2)}{P_b}
\exp[-2\mathbb E A_S-Lh(\mathbb E F_S)]. \tag{11}
```

For $s=0$ we have $A_0=0$, $P_b=1$. When $\Delta\le4/L$, use $h(4)=\log(3+\sqrt8)$ and $|\sin(\phi/2)|\ge|\phi|/\pi$. For $`\Delta>4/L`$ the same first lower bound of (1) follows from $(3+\sqrt8)^L\ge L$. This proof of the first bound does not require (5) or a computer.

For the improved bound suppose henceforth $\Delta\le1/(100L)$. Otherwise the second lower bound of (1) follows immediately from $`\phi^2\le\pi^2<10`$ and $(39/10)^L\ge L$. By (7), for every step $`z=p_r/p_{r+e}`$ we have $\mathbb E z\le 8+\Delta$. The tangent line $\log M+z/M-1$ at $M=8+\Delta$ majorizes $\max(0,\log z)$ since $M\ge e$. Thus

```math
\mathbb E A_S\le m_1\log(8+\Delta)<2.1m_1
\tag{12}
```

when $`m_1>0`$.

## 4. Controlling the averaged density term

Take $b_s=4^{-M}\binom{2M}{M+s}$ for $-M\le s\le M$ and zero elsewhere, $M\ge1$ an integer. The following comparison uses the local operator inequality (16) below. Its purpose is to bound (9) more sharply than using (6) separately at each displacement.

Define $W$ by weight $0.6$ on a site and $0.1$ on each nearest neighbor. With $U_y$ the vertical shift on site functions, put

```math
\delta=(\bar b_0-\bar b_1)/L,\qquad
R_*=B+\delta(U_y+U_y^*),\qquad q=4\delta+4\delta^2 .
```

The five coefficients of $`(R_*n)_x`$ on $x$ and its neighbors are identical. Thus on fixing outside occupations and the total on these five sites, $`(R_*n)_x`$ is a **scalar**, admissible as $r$ in (16).

Here are the needed convolution estimates. At frequencies $`(k_x,k_y)\in (2\pi/L)\mathbb Z^2`$ set $t=(1+\cos k_y)/2$. The multipliers of $B,W$ are respectively $`b=\mathbf1_{k_x=0\bmod 2\pi}t^M`$ by the binomial theorem and $`w=0.6+0.2(\cos k_x+\cos k_y)`$. Fourier inversion gives

```math
0\le L\delta=L^{-1}\sum_{k_y}2(1-t)t^M
\le \max_{0\le t\le1}2(1-t)t^M .
```

If $k_x=0$ then $2w-1=0.2+0.8t\ge t^M$, whence $2wb-b^2\ge b$, also true for $b=0$. Replacing $b$ in the left side by the multiplier of $`R_*`$ changes it by at most $4\delta+4\delta^2$ since $|w-b|\le1$. Diagonalizing in the orthogonal Fourier basis proves

```math
2WR_*-R_*^2\ \ge\ B-q\,\mathrm{Id}.
```

Sum (16) over the centers $x$ with $`r=(R_*n)_x`$. Each bond kinetic term occurs twice with weight one half. The linear difference between the center and the leaf average sums to zero. The site averages of $Wn$ and $W(n^2)$ are $1$ and, in expectation, $1+C$. Taking the expectation in $v$ and dividing by $N$ therefore gives

```math
4\mathbb E(n,Bn)/N\le d+4.4C+1.8+4q(1+C).
```

Inserting this in (9) and using (5) gives

```math
\mathbb E F_S\le 2.1+I_b+\Delta(1+1/(5N))+4q(1+C)-4\bar b_0/L . \tag{13}
```

For $M=9$, the binomial sums give $`m_1<1.67`$, $m_2=9/2$, $`P_b<2`$, $`\bar b_0\ge b_0>0.18`$ and $`I_b<0.055`$. Also $`L\delta\le 0.2(0.9)^9<0.08`$, so $`q<0.327/L`$. Equation (5) gives $`1+C<1.76`$. Thus (13) gives

```math
\mathbb E F_S\le 2.155+1.61/L.
```

Since $`3.9+1/3.9-2>2.155`$ and $`h'(z)=1/\sqrt{z(z+4)}<0.28`$ for $z\ge2.1$, (12) implies

```math
2\mathbb E A_S+Lh(\mathbb E F_S)
\le L\log(3.9)+2(1.67)(2.1)+0.28(1.61)<L\log(3.9)+7.5 .
```

Using $`e^{7.5}<1900`$ in (11) and $`4/(2\pi^2\cdot1900)>1/10000`$ yields the second lower bound of (1).

For each fixed $M$, the same argument has $P_b\to1$, bounded $\mathbb E A_S$ and $`\mathbb E F_S\le2.1+I_b+O_M(1/L)`$, uniformly for all angles in the small-cost case. In the other case the quadratic coefficient is at least $1/(100\pi^2 L)$. Hence $`\liminf c_L^{1/L}\ge \exp[-h(2.1+I_b)]`$. To let $M$ grow, note that

```math
I_b=\sum_s(\sqrt{b_{s+1}}-\sqrt{b_s})^2
\le\sum_s |b_{s+1}-b_s|=2b_0\longrightarrow0 .
```

The last limit follows from $`b_0=\prod_{j=1}^M(1-1/(2j))`$. This proves (2).

## 5. Local estimates and finite certificates

All displayed terminating decimals here are exact rationals. The accompanying Python verifier uses integer arithmetic and rational numbers, including one-sided square-root bounds. The estimates in this section apply to the full sector even though one trial vector has small support.

### Projected trial vector

Let $p=(523,1014,406,54,3)/2000$ and $`P(z)=\sum_{i=0}^4 p_i z^i`$. Project the site product of amplitudes $\sqrt{p_i}$ onto total occupation $N$. Its squared norm is $`[z^N]P^N>0`$. Define

```math
G(z)=\sum_{i=1}^4 \sqrt{i p_{i-1}p_i}\ z^{i-1},\qquad
Q(z)=2.5P^2+2z^2P''P-4zG^2 .
```

The unnormalized expectation of $(H(0)+4N)/N-3/2$ equals $[z^N]P^{N-2}Q$. Indeed a directed hopping term contributes the factor $zG^2$ from its two sites, and there are $4N$ such terms. The potential is the second factorial moment.

Write $`\mathcal D=z\,d/dz`$, $H_p=(\mathcal D-1)P$, and take the polynomial $R$ with ascending coefficients $(6540,5071,-2600,-470,-500)/10000$. The verifier checks coefficientwise

```math
P^{10}(Q+H_pR)<0,\qquad (\mathcal D-1)R\le0 .
```

For the first check the square roots in $G$ are rounded **down** at precision $10^{-12}$, increasing the polynomial being tested. The coefficient of $z^N$ in $(\mathcal D-N)(P^{N-1}R)$ vanishes. Dividing this identity by $N-1$ allows us to replace $Q$ inside the expectation by $Q+H_pR+P(\mathcal D-1)R/(N-1)$. Since $N-2\ge10$, the expectation is nonpositive. This proves

```math
(E_L(0)+4N)/N\le 3/2. \tag{14}
```

### Five-site inequalities

For a center with occupation $i$ and four neighbors of occupations $`j_1,\dots,j_4`$ let

```math
\ell=\tfrac14\sum j_a,\qquad
\mu=0.6i+0.4\ell,\qquad \sigma=0.6i^2+0.1\sum j_a^2,\qquad
K_*=\tfrac12\sum_{a=1}^4 (b_c-b_a)^\dagger(b_c-b_a).
\tag{15}
```

Here $c$ denotes the center, and occupation expressions act diagonally. The required operator bounds, including every total $m=i+4\ell$, are

```math
K_*+4.4\sigma-2.6\mu+0.2(i-\ell)+4r^2-8r\mu\ \ge0
\qquad(r\in\mathbb R), \tag{16}
```

```math
K_*+0.25(\sigma-\mu)\ \ge\ 0.192+0.4(\mu-1). \tag{17}
```

For (16) with $m\ge34$, use $`K_*\ge0`$ and $4r^2-8r\mu\ge-4\mu^2$. Write $a=m/5$, $z=i-a$. Then $\mu=a+z/2$, $\sigma-\mu^2\ge 3z^2/8$ by averaging leaf squares. The remaining expression is bounded below by

```math
0.4a^2-2.6a+(0.4a-1.05)z+1.75z^2.
```

Its minimum over $z$ is $0.4a^2-2.6a-(0.4a-1.05)^2/7$. The coefficients after substituting $a=34/5+x$ are positive. For (17) and $m\ge26$, $\mu\ge m/10\ge2.6$ and $\sigma\ge\mu^2$ give the lower bound $`0.25\mu^2-0.65\mu+0.208>0`$ for the difference. Both inequalities hold directly for $m=0$.

For the remaining sectors the following describes the full finite calculation. On a fixed $m$, multiply the matrix of (16) by 100. On each occupation tuple set $h_0=5i+m=10\mu$. Its diagonal is

```math
D+4(10r-h_0)^2,\qquad
D=45i+19m+164i^2+44\sum_a j_a^2-40im-4m^2 .
```

For $m=1,2$ and $17\le m\le33$ use just $D$. For $3\le m\le16$ take $10r=2m+t$ with integer $-12\le t\le12$. At the two extreme nodes use the squared distance of $h_0$ to the entire respective outer ray in place of its squared distance to the node. A diagonal **subtraction of 1** is made at all 25 nodes. The outer bounds cover the two rays. Between successive nodes, the linear interpolant of $4(x-h_0)^2$ exceeds its value by at most 1, as the spacing in $x=10r$ is one. Thus the interpolated matrices with the subtraction are lower bounds throughout. For (17), multiply the difference by 1000 and use diagonal

```math
500(4i+\textstyle\sum j_a)+25(6i^2+\textstyle\sum j_a^2)-65h_0+208.
```

Here is why the integer row tests prove positive definiteness. For a symmetric matrix $A$ with nonpositive off-diagonal entries, a strictly positive vector $w$ with $`Aw>0`$ suffices. Indeed $\mathrm{diag}(w)A\mathrm{diag}(w)$ has positive row sums and is the sum of a nonnegative weighted graph Laplacian and a strictly positive diagonal. Take $w(n)=g(n)/\sqrt{\prod n_x!}$. Multiplying a row of $Aw$ by $\sqrt{\prod n_x!}$ changes the magnitude of the off-diagonal for a move from $x$ to $y$ to $50 n_x$ times the new $g$ for (16), or $500 n_x$ for (17). The verifier finds positive integers $g$ by successive row updates with ceiling division. Acceptance requires a separate simultaneous strict check on the final vector. There is no convergence assumption. It suffices to generate sorted leaf occupations because $g$ is extended by permutation invariance to all tuples and every possible labeled leaf hop is counted. This checks the full matrix, including nonsymmetric leaf sectors.

The verifier checks 369 main matrices and 25 secondary matrices. The scalar and tail arguments above propagate these finite checks to all required sizes. No finite-size extrapolation is used.

### Upper bound in (1)

Sum (17) over all centers in the state $u$, writing $`d_u,C_u`$ for the analogues of $d,C$. We obtain $`d_u+C_u/4\ge0.192`$ while $`d_u+2C_u\le1.5`$ by (14). Thus $d_u\ge9/1750$. Lattice symmetry and reality give overlap $1-d_u/4$ with each one-label shift, so using $u$ as trial vector at twist $\phi$ proves the upper bound.

## 6. A sufficient test using only zero-twist data

Weighted Cauchy–Schwarz gives another version of the winding estimate. For each label $a$ and starting configuration $X$ put $`u_j=u(X+j e_1^{(a)})`$ with indices modulo $L$, and define a diagonal potential

```math
\mathcal W(X)=\frac1N\sum_{a=1}^N
\frac{L}{u(X)^2\displaystyle\sum_{j=0}^{L-1}(u_j u_{j+1})^{-1}} .
```

This symmetric function uses only the untwisted ground state. Let $\lambda_L$ be the smallest eigenvalue in the symmetric sector of $H(0)-E_L(0)+\mathcal W$. Then, writing $\tau=4\sin^2(\phi/2)$,

```math
\Delta_L(\phi)\ \ge\ \frac{\tau}{1+\tau}\lambda_L,\qquad
\frac12 E_L''(0)\ \ge\ \langle u,\mathcal W u\rangle . \tag{18}
```

Indeed, telescope $f$ around this row as in (10) but apply weighted Cauchy–Schwarz with weights $`u_j u_{j+1}`$. The sum of weighted squared differences around the row is at least
$`\tau|f(X)|^2/\sum_j (u_j u_{j+1})^{-1}`$.
Sum over starting configurations and labels. Each horizontal edge occurs $L$ times, so dividing by $L$ and using $N=L^2$ gives $\Delta\ge\tau\langle v,\mathcal W v\rangle$. Also $\Delta\ge\langle v,(H(0)-E_L(0))v\rangle$. Combining these proves the first inequality. For the second divide the bound with $\mathcal W$ alone by $\phi^2$ and let $\phi\to0$ at fixed $L$. Simplicity and finite-dimensional compactness give $v\to u$.

In particular, a uniform lower bound $`\lambda_L\ge\eta>0`$ would suffice with $c=4\eta/(5\pi^2)$ and $\phi_0=\pi/2$. If the target fails then along some sequence there are normalized nonnegative symmetric states with **both** vanishing absolute energy excess at zero twist and vanishing expectation of $\mathcal W$, by the two separate bounds at a fixed nonzero twist and Section 1. The second inequality of (18) estimates curvature at zero and does not establish a lower bound on $\lambda_L$. In the free case $u$ is constant, $\mathcal W=1$ and (18) gives the exact quadratic coefficient one.

## 7. What remains

The [OpenRSI proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2180) and [original catalogue entry 083](https://github.com/jgmcm/problems/blob/main/catalogue/problems/083_bose_hubbard_superfluid_stiffness.txt) require a coefficient bounded away from zero. The [Monte Carlo study by Capogrosso-Sansone et al.](https://doi.org/10.1103/PhysRevA.77.015602) estimates a transition near $J/U=0.05974$ at unit filling. [Farhat, Périce and Petrat](https://arxiv.org/abs/2603.29562) prove a mean-field energy limit as coordination grows with rescaled hopping. Neither supplies a quantitative lower bound of the form (1) for this fixed square lattice. The improvement here is an explicit positive lower estimate at every size with at worst exponential decay in the side length, together with the fixed-angle equivalence. No priority claim beyond this comparison is intended.

The loss can be seen in (10). The bound pays the entire logarithmic variation of a row even when a winding through other configurations might have much larger amplitude. Controlling the average of the local ratios in (9) only bounds this variation by order $L$. This leaves open even a positive size-independent lower bound on the helicity modulus along an infinite sequence. Conversely, a decaying lower estimate gives no sequence violating the proposed inequality.

## Reproduction

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 verify_all.py` with Python 3.8 or newer. The negative control replaces $3/2$ by $7/5$ in the same polynomial certificate and must fail. This tests rejection of that certificate, without asserting a lower bound on the ground energy. The verifier rejects optimized execution. Its scope is the finite arithmetic in the proof, including the rational enclosures for exponentials and square roots. The operator identities, winding argument and limits are analytic.
