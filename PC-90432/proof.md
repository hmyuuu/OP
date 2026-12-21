# Relative-entropy privacy amplification under two-universality

## Results and an endpoint correction

I use the rate convention of [PC-90432](https://github.com/OpenRSI-Foundation/physics-commons/issues/3540) and the [QIQCOP statement](https://qiqc-op.com/problem/op_58610efec5dbe564/). In particular, the block rates may approach the target from below.

* **Theorem 1** gives an exact multi-letter formula for every source. Its finite steps use a Sylvester equation for a single bin, integer addition and minimization, and a linear program with polynomially many collision constraints. The only source-dependent cost is rational in the matrix entries. The formula eliminates optimization over sequences, hash laws, and quantum relative entropies.
* **Theorem 2** gives a separate necessary and sufficient arithmetic test for infinity. Only scalar tables of polynomial dimension are needed. The geometry of distinct conditional states drops out completely. For example, with uniform probabilities within each class of identical states, the threshold is the log of the gcd of the class sizes.
* **Theorem 3** gives a single-letter formula for independent side information and two probability levels in integer ratio, with arbitrary multiplicities. In particular, for probabilities $(1,2)/3$ and $`0<R\le\log_2(3/2)`$ the answer is

```math
  \displaystyle e_I=\log_2 9-2R-2h^{-1}_{[0,1/2]}(R) .
```

  Here $`h(x)=-x\log_2 x-(1-x)\log_2(1-x)`$ is binary entropy. Equation (26) below gives the answer at every binary rate, including an interval where both published bounds are strict. This sharpens the parity bound of [Li, Yao and Hayashi, Section IV-B, Example 1](https://arxiv.org/abs/2111.01075v3).
* **Theorem 4** proves the usual lower bound, the upper bound for $`R>H_{\min}`$, and high-rate equality. For $`R<H_{\min}`$ the proposed upper bound is infinite. **At $R=H_{\min}$ the proposed bracket is false.** In the binary example the displayed answer is strictly greater than 1 at that rate, while $`e_U=\log_2(3/2)`$. There is also a nonuniform example with $e_I=+\infty$ and $e_U=3$ at the endpoint. Thus no correct answer can satisfy check 2 of the proposal as written.

The general characterization is a regularized combinatorial formula. It does not give a finite stopping rule for its asymptotic limits or a claim of efficient evaluation for arbitrary real data. The two-level formula and the gcd criterion need no such regularization.

### A short independent counterexample, even at exactly fixed rate

The endpoint issue can be checked without any of the multi-letter arguments. Give each of the four letters $`(c,u)\in\{0,1\}^2`$ probability $1/4$. Let the state given $(c,u)$ be the projector on

```math
                 |\psi_c\rangle=(\sqrt3|0\rangle+(-1)^c |1\rangle)/2.
```

The projectors do not commute, as the absolute overlap is $1/2$. Their mean has eigenvalues $`\lambda_+=3/4,\lambda_-=1/4`$. At **exactly** $M_n=2^n$, choose independently for each $c^n$ a uniform bijection from the $u^n$ strings to the $M_n$ labels. Different inputs with equal $c^n$ never collide. Inputs with distinct $c^n$ collide with probability $1/M_n$. For each realized family member the output is uniform conditional on every $c^n$, hence independent of $E^n$. Thus $e_I(1)=+\infty$ and $`1<2-h(1/4)=H(A|E)`$.

For comparison write $q=1/(1+s)$ and $\phi(s)=s\widetilde H_{1+s}(A|E)$. Each sandwiched block has one nonzero eigenvalue $`(\lambda_+^q+\lambda_-^q)/4`$ by the displayed amplitudes. Consequently

```math
 \phi(s)-s=-1-\frac1q\log\left(\frac{\lambda_+^q+\lambda_-^q}{2}\right)
 \ \le\ -1-\tfrac12\log(\lambda_+\lambda_-)=1-\tfrac12\log3 .
```

The inequality is arithmetic-geometric mean and equality holds in the limit $q\downarrow0$ by differentiation at zero. Hence $`H_{\min}=\lim_{s\to\infty}\phi(s)/s=1`$ and $`e_U(1)=1-\tfrac12\log3<\infty`$. This contradicts the endpoint claim even for the fixed sizes in [LYH, Theorem 2, Eq. (22)](https://arxiv.org/abs/2111.01075v3). It also explains why a correction to the proposal's check is necessary independently of how one rounds the output size.

## Notation

All logs are base two except $\ln$. Write $`B_a=p_a\rho_E^a`$, $`\sigma=\sum_a B_a>0`$ on its support, $`B_x=\bigotimes_i B_{x_i}`$ for a word $x$, and $S=\sigma^{\otimes n}$. The alphabet has size $d$, $N=d^n$, and $B=S/M$. In a realization, $`X_z=\sum_{x:f(x)=z} B_x`$. The loss in bits is

```math
D_f=\sum_z\mathrm{Tr}X_z(\log X_z-\log B).
```

Use the continuous convention at zero. Each pair of different words must collide with probability at most $1/M$ over the independent choice of the map. Write $L(n,M)$ for the least possible mean loss. The requested $e_I$ is the supremum of the liminf of minus the log mean loss divided by $n$, over sequences with $\log M/n\to R$. We assume $`0<R<H(A|E)=S_{\rm vN}(\rho_{AE})-S_{\rm vN}(\sigma)\le\log d`$. We may take $2\le M\le N$ eventually. The upper bound on $H(A|E)$ follows by subtracting $`\sum_a p_a D(\rho_E^a\|\sigma)\ge0`$ from the classical entropy. Use $-\log0=+\infty$.

For any nonnegative array $V(n,M)$ use the following operation

```math
 {\cal E}_R(V)=\lim_{j\to\infty}\liminf_{n\to\infty}
 -\frac1n\log\min_{\substack{2\le M\le N\\ |\log M/n-R|<1/j}} V(n,M).
 \tag{1}
```

Ignore finitely many empty windows for each $j$. The outer limit is nonincreasing in $j$. Every rate-convergent sequence has exponent at most (1). Conversely, if the value is $E$, for every $j$ all sufficiently large $n$ have window exponent at least $\min(j,E)-1/j$. Choose strictly increasing starting indices with this property and use a minimizing $M$ for window $j$ up to the start of window $j+1$. This constructs a sequence attaining (1), including when $E=\infty$. Multiplication of the array by factors uniformly between $2^{-o(n)}$ and $2^{o(n)}$ has no effect.

## 1. A combinatorial formula for all c-q sources

Group letters into classes $c$ by **equality** of $\rho_E^a$ and write $\omega_c$ for their common state. Index rows $i$ by a class word $c^n$ and an ordinary letter histogram of a compatible input word. The row consists of all words with these data. Let $N_i$ be its size and $A_i$ its common matrix $B_x$. These data follow by multinomial counting and tensor products.

Let $\mathcal O$ be the orbits of **ordered row pairs** $(i,k)$ under simultaneous coordinate permutations. Include $i=k$. An orbit is specified by the joint histogram of the two class words, the two letter histograms and the equality flag. Thus $|\mathcal O|$ is polynomial in $n$ for fixed alphabet. Put

```math
 b_o=M^{-1}\sum_{(i,k)\in o}N_i(N_k-\mathbf1_{i=k}).
```

A single column $u$ has integer entries $`0\le u_i\le N_i`$. Compute

```math
 h_o(u)=\sum_{(i,k)\in o}u_i(u_k-\mathbf1_{i=k}),\qquad X(u)=\sum_i u_i A_i.
```

Solve for $Y$ in $X(u)Y+YB=X(u)-B$ and set

```math
 c(u)=\mathrm{Tr}[(X(u)-B)^\dagger Y].
 \tag{2}
```

The solution is unique since $`B>0`$, even for an empty bin.

Start with $T_0(0,0)=0$ and all missing entries $+\infty$. Iterate

```math
 T_{\ell+1}(s,q)=\min_{0\le u\le s}
 \{T_\ell(s-u,q-h(u))+c(u)\},\qquad 0\le s_i\le N_i,\quad 0\le q_o\le N^2.
 \tag{3}
```

Here $s,q,u$ are integer vectors. Let $`t_q=T_M((N_i)_i,q)`$ and use only finite entries. Define

```math
 V(n,M)=\sup_{y\in\mathbb R_+^{\mathcal O}}\ \min_q
       \{t_q+y\cdot(q-b)\}.
 \tag{4}
```

**Theorem 1.** For every source in the question,

```math
                         e_I={\cal E}_R(V) .
 \tag{5}
```

For rational real and imaginary entries all finite-block operations can be done with rational arithmetic. The recurrence needs at most $`M\,3^N (N^2+1)^{|\mathcal O|}`$ transitions, since $`\prod_i (N_i+1)(N_i+2)/2\le 3^N`$. In the independent case there are only polynomially many rows, so even the transition count is $\exp(\mathrm{poly}(n))$. No list of all $M^N$ maps is required.

### Proof of Theorem 1

First compare (2) with the loss. In mixed eigenbases of $X$ on the left and $B$ on the right, with eigenvalues $a,b$ and squared overlap $w_{ab}$ (indices include multiplicities), (2) is $\sum w_{ab}(a-b)^2/(a+b)$. The natural-log loss with the linear correction $\mathrm{Tr}(B-X)$ is $`\sum w_{ab}[a\ln(a/b)-a+b]`$. For $t\ge0$,

```math
 \frac{(t-1)^2}{2(1+t)}\le g(t):=t\ln t-t+1
 \le 6(1+\ln_+t)\frac{(t-1)^2}{1+t}.
 \tag{6}
```

The lower estimate follows by integrating $g''(t)=1/t$ between $1$ and $t$ with lower bound $1/\max(t,1)$. For $t\le2$ use $g(t)\le(t-1)^2$ and for $t\ge2$ use $g(t)\le t\ln t$. Take $\ln_+0=0$. The corrections sum to zero over the bins. Since $a\le1$ and $b\ge\lambda_{\min}(\sigma)^n/M$, this proves

```math
 (2\ln2)^{-1}\sum_z c(u_z)\le D_f\le O_\rho(1+n)\sum_z c(u_z).
 \tag{7}
```

The finite linear program dual to (4) minimizes $`\sum_q\theta_q t_q`$ subject to $\theta_q\ge0$, $`\sum_q\theta_q=1`$, $`\sum_q\theta_q q\le b`$. It is feasible by independent uniform binning. For clarity, equality of values follows by separating the closed convex set $`\mathrm{conv}\{(q,t_q)\}+\mathbb R_+^{|\mathcal O|+1}`$ from $(b,v)$ for each $v$ strictly below the minimum. The separating lower normal has nonnegative coordinates, with last coordinate positive by feasibility. Normalize that coordinate to one to obtain a price vector in (4). The reverse inequality follows by averaging. A basic optimum needs at most $1+|\mathcal O|$ nonzero weights, by linear dependence of the columns $(1,q)$ and perturbation along a dependence.

For any family, count row occupancies of each bin. The total ordered collision counts are $`q=\sum_z h(u_z)`$, with expectation at most $b$. Recurrence (3) keeps the least attainable cost for these totals by adding columns one at a time. Replacing each realized cost by $t_q$ can only lower it. Conversely, sample an optimal $q$ with probabilities $\theta_q$, recover minimizing columns by backtracking (3), randomly permute the coordinates uniformly, and allocate words within each permuted row to its designated counts by a uniform permutation, independently across rows. Tensor-factor permutations preserve (2). For a given ordered pair of distinct words in row-pair orbit $o$, the collision probability conditional on $q$ is

```math
 q_o\bigg/\sum_{(i,k)\in o} N_i(N_k-\mathbf1_{i=k}).
```

Indeed the row pair is uniform on its orbit, row sizes are invariant, and two positions from one row are sampled without replacement. Zero denominators have no such pair. The averaged constraints give two-universality. This constructs a valid family of mean cost $V(n,M)$. Now (7) and (1) give both directions of (5). $\square$

### Smaller implementation with only row totals

One can dispense with the $q$ index entirely. This gives a single linear program with $O((1+\log M)3^N)$ local inequalities, a polynomial number of shared nonnegative variables $y_o$, and no variables indexed by maps or families. For fixed $y$ use

```math
 \begin{aligned}
 A_1(s)&=c(s)+y\cdot h(s),\\
 A_k(s)&=\min_{0\le u\le s}
  [A_{\lfloor k/2\rfloor}(u)+A_{\lceil k/2\rceil}(s-u)]\quad(k>1),\\
 V(n,M)&=\sup_{y\ge0}\left[A_M((N_i)_i)-y\cdot b\right].
 \end{aligned}
```

Indeed a split into two groups of bins adds their costs and their counts. Induction shows that the inner minimum here equals the priced minimum in (4) before subtracting $y\cdot b$. Use variables for the entries $A_k$ and require only that each be at most each candidate on its right. Induction bounds the resulting objective by the recurrence, and simultaneous equality to the minima attains it for fixed prices. At each depth only the floor and ceiling of $M/2^{\rm depth}$ occur among active group sizes. The bound follows from the same count of splits as in (3). All coefficients other than (2) are rational regardless of the source.

For clarity about computability, the finite program need not even test equality of unknown reals. One may use singleton letter classes in Section 1, since the proof there needs equality only *within* each class. For computable matrix entries, approximate each (2) with absolute error at most $2^{-n^2}/M$ using the nonsingular linear system, taking upper endpoints of intervals. The total optimum then increases by at most $2^{-n^2}$. Even adding another $2^{-n^2}$ to avoid exact zero tests preserves (5), since on the exponent scale this just caps values at $n$ up to $O(1/n)$. Likewise, rational approximations of $R$ and $\log M/n$ with errors at most $1/n$ preserve (1) by nesting slightly wider and narrower windows. No uniform convergence rate for (1) is assumed.

## 2. A scalar criterion for infinity

Write $`P_c=\sum_{a\in c}p_a`$. Here $w$ denotes a word of classes, $`P_w=\prod_i P_{w_i}`$ and $`\omega_w=\bigotimes_i\omega_{w_i}`$. Fix one representative for each length- $n$ class histogram $\nu$. For its word $w$, take the rows $i$ from Section 1 with this particular class word. Put $`r_i=p_x/P_w`$ for any word in row $i$, and $`l_i=N_i`$. There are polynomially many such rows and $`\sum_i l_i r_i=1`$.

The test uses integers and these conditional probabilities alone. Start from $(0,0)$ and, $M$ times, replace every retained $(s,G)$ by all

```math
                 (s+u,G+uu^\top),\qquad 0\le u\le l-s,\quad u\text{ integral}.
```

Merge duplicates and retain terminal states with $s=l$. Let $\mathcal P_{\nu,M}$ be the convex hull of the resulting matrices intersected with the entrywise constraints

```math
 G_{ik}\le l_i l_k/M+\mathbf1_{i=k}(1-1/M)l_i.
```

Compute the nonnegative number

```math
 C_{\nu,M}=\min_{G\in\mathcal P_{\nu,M}}r^\top(G-ll^\top/M)r,\qquad
 C(n,M)=\max_\nu C_{\nu,M}.
 \tag{8}
```

All integer states have polynomial bit length and their number is at most $\exp(\mathrm{poly}(n))$. This reduction applies even if the quantum side has exponentially many different product states.

**Theorem 2.** The exponent is infinite if and only if for each positive integer $j$, for all sufficiently large $n$, there exists one integer $2\le M\le N$ with

```math
 |\log M/n-R|<1/j,\qquad C_{\nu,M}\le 2^{-jn}\quad\text{for every }\nu.
 \tag{9}
```

In particular, finiteness is certified by a fixed $j$ and infinitely many $n$ at which every such $M$ fails at some histogram. This criterion is invariant under arbitrary replacement of the distinct conditional states by any other distinct states, within the stated rate domain. It allows superexponentially good approximate balancing, without assuming it is equivalent to exact balancing for arbitrary reals.

For a quantitative form put

```math
 J_w=\|S^{-1/4}\omega_w S^{-1/4}\|_2^2,\qquad
 W(n,M)=\sum_w P_w^2 J_w C_{\nu(w),M},
 \tag{10}
```

where $`\|\cdot\|_2`$ is Hilbert–Schmidt norm. Then uniformly in $M$,

```math
 2^{-o(n)}W(n,M)\le L(n,M)\le (M/\ln2)W(n,M).
 \tag{11}
```

Thus $`\mathcal E_R(W)-R\le e_I\le\mathcal E_R(W)`$.

### Proof

For a realized map write $`q_{wz}=\Pr\{f(x)=z\mid w\}`$ and $`\delta_{wz}=q_{wz}-1/M`$. Each $G$ before convexification is a sum of outer products of count columns, so its quadratic cost in (8) is exactly $`\sum_z\delta_{wz}^2`$. The entry constraints express mean collision counts, with the diagonal subtracting the copies of each word paired with itself. As in Section 1, uniform permutation within rows realizes these conditions for every pair. Independent uniform binning ensures feasibility. Consequently $C_{\nu,M}$ is exactly the minimum mean squared discrepancy within this class word. The value only depends on its histogram. These minima can be used simultaneously by independent choices in each class word with independent uniform output relabelings. Pairs across words then collide with probability $1/M$.

For the upper estimate we use the following elementary bound on states $U,V$ with $`V>0`$,

```math
 D(U\|V)\le\log\mathrm{Tr}\!\left[(V^{-1/4}UV^{-1/4})^2\right].
 \tag{12}
```

To see it, pinch $U^{\otimes m}$ in the eigenspaces of $V^{\otimes m}$, obtaining $U'$. With $v$ projections the original matrix is bounded above by $vU'$ by Cauchy–Schwarz applied to its square root on the projected vectors. The logarithm is operator monotone by the integral for $\ln X$ of $(1+t)^{-1}I-(X+tI)^{-1}$ over $`0<t<\infty`$. Thus $`mD(U\|V)\le\log v+D(U'\|V^{\otimes m})`$ (regularize logarithms at zero and use that $\log U'$ is block diagonal). The commuting term is bounded by the log second moment by scalar Jensen. Pinching contracts Hilbert–Schmidt norm and commutes with the powers of $V^{\otimes m}$ on either side. Divide by $m$ and let $m$ grow, since $v\le(m+1)^{\dim V}$. This proves (12).

Apply (12) to the block states and use $\log(1+t)\le t/\ln2$. Expanding around $B$ cancels the linear term, giving

```math
 D_f\le (M/\ln2)\sum_z\|S^{-1/4}(X_z-B)S^{-1/4}\|_2^2 .
```

Independent output relabelings make cross terms vanish in expectation, proving the upper half of (11).

For the lower estimate let $`K_{wv}=P_wP_v\mathbb E\sum_z\delta_{wz}\delta_{vz}`$. This is positive semidefinite as a Gram matrix. For $w\ne v$ it is nonpositive entrywise since it sums $`p_xp_y(\Pr\{f(x)=f(y)\}-1/M)`$ over the two disjoint classes. This sign is the essential use of two-universality.

Let $`\Delta_z=X_z-B`$. On the Hilbert space of matrices, left and right multiplication are denoted by $L$ and $R$ with a subscript. Since $X_z\le S$ and $B\le S$, inversion reverses the positive operator order and (2) gives

```math
 c(u_z)\ge\langle\Delta_z,(L_S+R_S)^{-1}\Delta_z\rangle
   =\sum_{a,b}\frac{|(\Delta_z)_{ab}|^2}{s_a+s_b},
 \tag{13}
```

in a product eigenbasis of $S$ with eigenvalues $s_a$. Let $\Pi$ keep only entries with $`|\log s_a-\log s_b|\le n^{2/3}`$, and put $`Y_w=S^{-1/4}\omega_w S^{-1/4}`$. On retained entries $`\sqrt{s_a s_b}/(s_a+s_b)\ge 2^{-1-n^{2/3}/2}`$. Hence the sum of the mean costs is at least this factor times

```math
                     \sum_{w,v}K_{wv}\langle\Pi Y_w,\Pi Y_v\rangle .
 \tag{14}
```

Uniformly in $w$, $`\|(1-\Pi)Y_w\|_2^2\le\epsilon_n J_w`$ with $`\epsilon_n=O_\sigma(n^{-1/3})`$. Indeed squared entry magnitudes divided by $J_w$ give a product probability distribution. The log eigenvalue difference is a sum of independent bounded terms, each centered by Hermitian symmetry. Apply Chebyshev's inequality. The normalized single-letter matrices $`\sigma^{-1/4}\omega_c\sigma^{-1/4}/\sqrt{J_c}`$ (using (10) at length one) have pairwise inner products in $[0,\kappa]$ for some $`\kappa<1`$ on different letters, by strict Cauchy–Schwarz and invertibility (take $\kappa=0$ for one class). Their products therefore have overlap at most $\kappa$ for different words. Projection changes the inner product by at most $`\epsilon_n\sqrt{J_wJ_v}`$, by Cauchy–Schwarz on discarded entries. Using the sign of $K_{wv}$ and $`\sum_{w,v} K_{wv}\sqrt{J_wJ_v}\ge0`$, (14) is at least

```math
             (1-\kappa-2\epsilon_n)\sum_w K_{ww}J_w
             \ \ge\ (1-\kappa-2\epsilon_n)W(n,M)
```

for large $n$. This proves (11) via (7).

Each $`P_w^2J_w`$ is a product of fixed positive constants, and there are at most $d^n$ words. Thus $W$ is between $2^{-O(n)}C$ and $2^{O(n)}C$. Equations (1) and (11) give precisely (9), since finite exponential factors do not affect infinity. $\square$

### Consequences including noncommuting sources

If each class is conditionally uniform of size $g_c$, the word has $`g_w=\prod_i g_{w_i}`$ equally likely inputs. For $`b_w=g_w\bmod M`$ the minimum in (8) is $`b_w(M-b_w)/(Mg_w^2)`$. Integer loads minimize the sum of squares by differing by at most one. Uniformly permuting these loads is two-universal since their sum of squares is no larger than the mean for independent binning. A nonzero value is at least $1/(2g_w^2)$. So (9) requires eventual common divisibility, equivalently $`M\mid(\gcd_c g_c)^n`$ by prime valuations and constant words. With $`g=\gcd_c g_c`$ the exact infinite regime is $`0<R\le\log g`$ in the rate domain, attained using $M=g^{\lfloor nR/\log g\rfloor}$ when $`g>1`$. In particular this gives the uniform four-letter conclusion for every allowed rate. It uses a global balanced permutation within each class word. The coordinate product in [LYH, Example 2](https://arxiv.org/abs/2111.01075v3) has collision probability $1/3$ on words differing at one position for output size $2^n$, which exceeds $2^{-n}$ for $n\ge2$.

If all conditional states are pairwise distinct, $C_{\nu,M}=1-1/M$ and $W=(1-1/M)2^{-n\widetilde H_2(A|E)}$. Hence

```math
       \widetilde H_2(A|E)-R\le e_I\le \widetilde H_2(A|E).
 \tag{15}
```

In particular the positive-rate limit as $R\downarrow0$ is exactly $\widetilde H_2$. These estimates cover both noncommuting binary examples in the proposal. For equal priors on two pure states of overlap $1/2$, $\sigma$ has eigenvalues $3/4,1/4$ and each vector has squared components equal to these eigenvalues in the eigenbasis. Thus the right side of (15) is $1-2\log((\sqrt3+1)/2)$. Even where (15) leaves a gap, (2)–(5) give the full regularized value. The finite costs retain off-diagonal entries in the mixed-state case as well.

For a concrete strict improvement in the pure example, take $R=0.01$. Removing the uniform extra bit from the introductory calculation gives $\phi(1)=3-2\log(1+\sqrt3)$ and $\phi(3)=5-4\log(1+3^{1/4})$. Then

```math
 0.090<\phi(1)-R\le e_I\le\phi(1)<0.101<0.12<\phi(3)-3R\le e_U .
```

These strict comparisons follow by bounding $\sqrt3$ between $1.732$ and $1.73206$ and $3^{1/4}$ above by $1.3161$, and raising to integer powers. Concavity also gives $`\phi'(1)\ge(\phi(3)-\phi(1))/2>R`$, so this is a low-rate example.

## 3. A single-letter solution for two integer-related probability levels

Suppose $E$ is independent. Take $A$ letters of probability $1/T$ and $B_0$ letters of probability $\lambda/T$, where $A,B_0$ are positive integers, $\lambda\ge2$ is an integer and $T=A+\lambda B_0$. In this section put

```math
 \begin{aligned}
 C_0&=\log T,\qquad b=\log\lambda,\qquad m=\lambda B_0/T,\\
 F(x)&=h(x)+(1-x)\log A+x\log B_0,\\
 f(x)&=F(x)+bx,\qquad g(x)=F(x)+2bx,\qquad
 v=\lambda^2 B_0/(A+\lambda^2 B_0),\\
 B_*(x)&=\max_{\substack{0\le y\le x\\ g(y)\ge g(x)}} f(y)-bx,\\
 d_R(x)&=C_0-f(x)+[C_0-R-bx]_+ .
 \end{aligned}
 \tag{16}
```

The domain is $0\le x\le1$. The strictly concave functions $f,g$ have their maxima at $m,v$, respectively, and $f(m)=C_0$, $F(m)=H(A|E)$ in the problem's notation. In particular $`m<v`$, $`B_*\ge F`$, and $`B_*=F`$ up to $v$ since $g$ is strictly increasing there. For $`x>v`$ the feasible interval starts at the left root of $g(y)=g(x)$, or zero if $g(0)\ge g(x)$, and ends at $x$. This also proves continuity.

**Theorem 3.** Throughout $`0<R<F(m)`$,

```math
 \displaystyle e_I=\inf_{\{x:\ B_*(x)<R\}}d_R(x)
 \quad(\inf\varnothing=+\infty).
 \tag{17}
```

Thus infinity holds precisely for $`R\le\min_x B_*(x)`$. The strict inequality inside (17) matters.

### Counting facts

The row of words with $k$ high-probability letters has size $`N_k=\binom nk A^{n-k}B_0^k`$, each with integer weight $\lambda^k$ in units $T^{-n}$. For $x=k/n$,

```math
             (n+1)^{-1}2^{nF(x)}\le N_k\le 2^{nF(x)}.
 \tag{18}
```

Indeed $k$ is a mode of the binomial distribution of parameter $x$, with mass between $1/(n+1)$ and 1. Use $U=\mathbf1/M$ for the uniform vector and $D_k$ for the vector of counts in row $k$ minus $N_k U$. For any two-universal family,

```math
 \mathbb E\|D_k\|^2\le(1-1/M)N_k,\qquad
 \mathbb E\,D_k\cdot D_j\le0\quad(k\ne j).
 \tag{19}
```

These follow by expanding the counts into pair indicators. Conversely, for random nonnegative integer counts with the prescribed totals, (19) suffices after independent uniform permutations of words within rows. Use Euclidean norms here.

### Converse

Fix $x$ with $`B_*(x)<R`$ and take $k=\lfloor nx\rfloor$ for any output sequence of rate $R$. Then $N_k/M$ tends to zero exponentially. Write $p=\lambda^k/T^n$. We prove a lower bound by a positive constant times

```math
                         N_k\min(p,Mp^2)
 \tag{20}
```

on expected loss. Its exponent is $d_R(x)$.

**Lower side, $`x<m`$.** Here $`F(x)<R<F(m)`$, so by concavity $F$ is increasing up to $x$ and $`\sum_{j\le k}N_j=o(M)`$. In each realization at least $M-o(M)$ bins contain no word from rows $\le k$. Their integer weights are divisible by $\lambda^{k+1}$. The expected number of bins containing a single row- $k$ word and no other word from rows $\le k$ is at least $`N_k(1-\sum_{j\le k}N_j/M)`$ by the union bound on collisions per word. These bins have weight congruent to $\lambda^k$ modulo $\lambda^{k+1}$. Any two bins from opposite groups differ by at least $p$ in probability. Pair each bin of the second group with a distinct one of the first. At least one per pair differs from $1/M$ by at least $p/2$. By (6), a deviation of magnitude $t$ costs at least $`t^2/[2\ln2\,(2/M+t)]`$ in the linearly corrected loss. This proves (20).

**Upper side, $`x>m`$.** Take the random set $I$ of bins hit by row $k$. It has size at most $N_k$. For every other row $j$, the expected shortfall on $I$ from $N_j|I|/M$ is bounded above by

```math
                \min\{N_j N_k/M,\sqrt{N_j N_k}\}.
 \tag{21}
```

The first bound uses nonnegative counts, the second Cauchy–Schwarz and (19), even for this random $I$. After multiplying by $\lambda^{j-k}/N_k$, the two exponents of growth in (21), for $y=j/n$, are

```math
                 f(y)-R-bx,\qquad (g(y)-g(x))/2
```

up to uniform $o(1)$. Their minimum is strictly negative everywhere. For $y\le x$ this follows from $`B_*(x)<R`$ whenever $g(y)\ge g(x)$. For $`y>x`$, $`f(y)\le f(x)<R+bx`$. Compactness gives a uniform gap. Thus the other rows together can remove only $o(N_kp)$ in expected excess mass. Row $k$ contributes at least $`N_k p(1-N_k/M)`$. The total expected excess on $I$ is at least $(1-o(1))N_kp$.

Let $t$ be the positive part of this excess in each realization. Summing (6) over $I$ and applying Cauchy–Schwarz bounds the loss below by $`t^2/[2\ln2\,(2N_k/M+t)]`$. The function of $t\ge0$ is increasing and convex, so Jensen gives (20). The case $x=m$ is excluded by $`F(m)>R`$. This proves the converse.

### Construction

Fix $`0<r<t<R`$ and use $M=T^{\lfloor nr/C_0\rfloor}$, a divisor of $T^n$ of asymptotic rate $r$. We will approach $R$ from below. The rows with $F(i/n)\ge t$ form a nonempty interval $[a,d']$ of integers for large $n$, called the dense rows. Their sizes exceed $M$ by an exponential factor by (18). Split the other rows into

```math
 \mathcal J=\{k\text{ outside the interval}:B_*(k/n)\ge R\},\qquad
 \mathcal U=\{k\text{ outside the interval}:B_*(k/n)< R\}.
```

For every $k\in\mathcal J$ choose a dense index $`i=i(k)<k`$ such that, for a fixed $`\eta>0`$,

```math
   \lambda^{k-i}\le 2^{-\eta n}N_i/M,\qquad
   \lambda^{2(k-i)}N_k\le 2^{-\eta n}N_i .
 \tag{22}
```

Here are details of uniform slack. On the compact set $`F(x)\le t,\ B_*(x)\ge R`$ we have $`x>v`$, bounded away from $v$ because $`B_*=F`$ on $[0,v]$. If the set is empty nothing is needed. A maximizing $y$ in (16) can be taken in $[m,v]$, since moving to $m$ from below or to $v$ from above improves $f$ and preserves feasibility. Move it a small fixed fraction toward $v$. By concavity the new $g$ exceeds $g(x)$ by at least that fraction times the positive minimum of $g(v)-g(x)$. By uniform continuity retain $`f(y)-bx>(R+t)/2`$. This also implies $`F(y)>t`$ with uniform slack. Rounding $ny$ to the nearest integer now gives (22) by (18). The two inequalities ensure enough count in every bin and enough room in the second moment, respectively.

For any integer $L\ge0$ let $H(L)$ denote a balanced vector of total $L$ with its entries randomly permuted. Its centered version has mean zero, component magnitudes at most one, and squared norm $s(M-s)/M\le\min(M,L)$ with $s=L\bmod M$. In fact this is at most $(1-1/M)L$. All draws below are independent except for displayed reuse of the same vectors.

Give each outside row $k$ counts $`X_k=H(N_k)`$. For dense indices define integers backwards by

```math
 L_{d'+1}=0,\qquad L_i=N_i+\lambda L_{i+1}+
             \sum_{k\in\mathcal J:i(k)=i}\lambda^{k-i}N_k.
```

Draw $`H_i=H(L_i)`$ and take $H_{d'+1}=0$. Give dense row $i$ the counts

```math
              X_i=H_i-\lambda H_{i+1}-
                      \sum_{k\in\mathcal J:i(k)=i}\lambda^{k-i}X_k .
 \tag{23}
```

They are integers summing to $N_i$. Each entry differs from $N_i/M$ by at most $1+\lambda+\sum_{k\in\mathcal J:i(k)=i}\lambda^{k-i}$, which is $o(N_i/M)$ by (22) and (18). They are therefore nonnegative for large $n$.

Center each vector at its own mean. In (23) each independent centered vector occurs in at most two rows, with opposite signs when shared. This proves the cross constraints in (19). The dense-row expected squared norm is bounded by

```math
 (1+\lambda^2)M+\sum_{k\in\mathcal J:i(k)=i}\lambda^{2(k-i)}N_k=o(N_i)
```

by independence, (22) and (18). Outside rows already satisfy (19). This verifies two-universality after the within-row permutations.

Telescoping (23), the vector of integer bin weights is exactly

```math
                    \lambda^a H_a+\sum_{k\in\mathcal U}\lambda^k X_k .
 \tag{24}
```

Write $`E_*`$ for the right side of (17). From $\mathcal U$ remove temporarily the rows with $`M\lambda^k>T^n`$. Their total probability $P$ tends to zero exponentially, since their $k/n$ are bounded away above $m$ by $`r<F(m)=C_0-bm`$ and $f$ has unique maximum $C_0$. By convexity of relative entropy to the uniform distribution their contribution costs at most $P\log M$ when mixing the two normalized parts. For the remaining part apply $\ln u\le u-1$ and independence of the centered terms of (24). The resulting mean loss bound is

```math
 P\log M+
 \frac{M}{(1-P)T^{2n}\ln2}
 \left[\lambda^{2a}\|H_a-L_a U\|^2+
 \sum_{k\in\mathcal U:\,M\lambda^k\le T^n}\lambda^{2k}N_k\right].
 \tag{25}
```

The norm is deterministic. Up to polynomial factors, the outside-row terms are bounded by the sum of (20) over $\mathcal U$. By (18) and $`\log M/n\le r<R`$ each such term is at most $`2^{-nd_R(k/n)}\le2^{-nE_*}`$.

If $`F(0)<t`$, then $`a/n\to x_0<m`$ with $F(x_0)=t$, by concavity and $`F(m)>R`$. Bounding the squared norm by $M$ gives exponent at least $`2C_0-2r-2bx_0`$. This exceeds $`d_R(x_0)=2C_0-R-t-2bx_0\ge E_*`$ because $`B_*(x_0)=t<R`$. Otherwise $a=0$. Since $M\mid T^n$, (24) implies

```math
 \|H_0-L_0 U\|^2\le (-L_0\bmod M)
                    \le\sum_{k\in\mathcal U}\lambda^k N_k .
```

For the light rows this is absorbed by the sum in (25), and for the removed rows the normalized cost is at most $MP/((1-P)T^n\ln 2)$. If $`E_*=\infty`$ there are no outside rows in $\mathcal U$, $a=0$, and (24) is exactly constant. In every case the construction at fixed $r,t$ attains at least $`E_*`$. Take $r,t$ increasing to $R$ by the same increasing-starting-index argument as in (1). This proves (17). $\square$

### Explicit evaluations and the failure of the proposed endpoint check

For $A=B_0=1,\ \lambda=2$ put $R_0=\log(3/2)$, so $m=2/3,\ v=4/5$. On $[m,v]$, $`B_*=h\ge h(v)>R_0`$. On $[v,93/100]$ choose $y=v$ in (16), since $g$ decreases to the right of $v$, and $`f(v)-93/100>R_0`$. On $[93/100,1]$ choose $y=m$, since $`g(93/100)<g(m)`$, giving $`B_*(x)\ge\log3-x\ge R_0`$. The strict numerical comparisons here and below can be checked by raising 2 to both sides times a common denominator.

Thus for $`0<R\le R_0`$ the set in (17) is exactly $`[0,\alpha)`$ with $h(\alpha)=R$, $`0<\alpha<1/2`$. There $d_R=2\log3-R-g(x)$ is decreasing. This proves the boxed binary answer, strictly below $\log9$ for every such positive rate. For $`R>R_0`$, (17) remains an exact one-dimensional minimization, and inclusion of the lower interval $`[0,\alpha)`$ still gives the parity cap (here $`\alpha<m`$ and $`R<F(m)`$). In particular when $`h(v)<R\le\log3-v`$ one may take $x=v$ to obtain $e_I=\log(9/5)-R$ by the lower bound of Section 4. This extends high-rate equality below $R_{\rm crit}=\log3-v$.

At $R_0$ the answer is $`2-2\alpha>1`$, whereas

```math
 \sup_{s\ge0}\big[-\log((1/3)^{1+s}+(2/3)^{1+s})-sR_0\big]
 =\sup_{s\ge0}\big[R_0-\log(1+2^{-1-s})\big]=R_0.
```

For a second example with independent side information, exact zero loss is possible. Take $A=14,B_0=1,\lambda=2,T=16$. Then $`R_0=H_{\min}=3`$, $m=1/8,\ v=2/9$ and $`F(m)=4-1/8>3`$. On $[0,1/4]$ concavity gives $`F(x)\ge\min(F(0),F(1/4))>3`$. On $[1/4,1/2]$ choose $y=1/4$ since $g$ is decreasing there and $`f(1/4)-1/2>3`$. On $[1/2,1]$ choose $y=m$ since $`g(1/2)<g(m)`$, giving $`B_*(x)\ge4-x\ge3`$. Hence (17) gives infinity at 3. The unique largest probability is $1/8$, so $e_U(3)=3$ directly from the sum of powers.

### All binary rates in Example 1

We can explicitly resolve the minimization for the $(1,2)/3$ example. Continue with $m=2/3,\ v=4/5,\ C_0=\log3$. Let $x_t\in(v,0.93)$ be the unique solution of $g(x_t)=g(m)$, and put

```math
 R_1=C_0-x_t,\qquad R_2=h(v),\qquad R_3=C_0-v=R_{\rm crit}.
```

Then $`R_0<R_1<R_2<R_3<h(m)`$. For $`R_1<R<R_2`$ let $`x_R\in(v,x_t)`$ be the unique root of

```math
     f(y)-x_R=R,\qquad g(y)=g(x_R),\quad m<y<v.
```

The answer is

```math
 e_I(R)=
 \begin{cases}
  2C_0-2R-2h^{-1}_{[0,1/2]}(R), & 0<R\le R_0,\\
  R-h(C_0-R)=e_U(R), & R_0<R\le R_1,\\
  2C_0-R-g(x_R), & R_1<R<R_2,\\
  \log(9/5)-R=e_H(R), & R_2\le R\le R_3,\\
  R-h(C_0-R)=e_H(R)=e_U(R), & R_3<R<h(m).
 \end{cases}
 \tag{26}
```

There is a right jump down at $R_0$, with $`1.718<e_I(R_0)<1.720`$ and right limit $R_0$. On $`(R_1,R_2)`$ both benchmark inequalities are strict.

**Monotonicity needed for (26).** For $`v<x<x_t`$, let $y\in(m,v)$ have $g(y)=g(x)$. Then $`B_*(x)=f(y)-x`$. Write $a=g'(y)\in(0,1)$ and $b'=-g'(x)\in(0,2)$, where the upper bound uses $`x<0.93`$. Differentiation gives $`B_*'(x)=b'(1/a-1)-1`$. This is negative for $a\ge2/3$. For $`0<a<2/3`$, put $z(s)=4/(4+2^s)$ so $g'(z(s))=s$ and $J(s)=-z'(s)=(\ln2)z(s)(1-z(s))$. Equal deficits from $g(v)$ mean

```math
 \int_0^a sJ(s)\,ds=\int_0^{b'} sJ(-s)\,ds.
```

Since $|(\ln J)'|\le\ln2$, for $`0<s<2/3`$ one has

```math
 \frac{J(-s/(1-s))}{(1-s)^3 J(s)}
 \ \ge\ \frac{2^{-s-s/(1-s)}}{(1-s)^3}>1 .
```

Indeed the natural log of the last expression is at least $`(3-4\ln2)s>0`$ (integrating $1/t$ on $[1,2]$ below its chord gives $`\ln2<3/4`$). Substitution $u=s/(1-s)$ in the right integral with upper limit $a/(1-a)$ therefore makes it strictly greater than the left integral. Thus $`b'<a/(1-a)`$ as needed. For $x\ge x_t$, $`B_*(x)=C_0-x`$. This proves strict decrease on $[v,1]$ and the asserted ordering of $`R_0,R_1,R_2`$. The rest follows from $`f(v)<f(m)`$ and $`v>m`$.

**Evaluation.** For $`R_0<R\le R_2`$ the upper component of $`\{B_*<R\}`$ starts immediately to the right of $\xi=C_0-R$ if $R\le R_1$, of $\xi=x_R$ if $`R_1<R<R_2`$, and of $\xi=v$ at $R_2$. On $[v,1]$, $d_R$ is increasing since both $f$ and $g$ are decreasing. Also $\xi\le C_0-R$ since $`B_*(\xi)\le C_0-\xi`$. The infimum from this component is $2C_0-R-g(\xi)$. It dominates the lower component in the minimization because $g(\xi)\ge g(1)=2$ whereas $`h^{-1}_{[0,1/2]}(R)\le 1/5`$ and $`g(1/5)<2`$. At $\xi=C_0-R$ this simplifies to $R-h(C_0-R)$. The range $`R_2<R\le R_3`$ was evaluated above. For $`R>R_3`$ use Theorem 4.

Finally $\phi(s)=(1+s)C_0-\log(1+2^{1+s})$. For $`R_0<R<h(m)`$ its optimizing unconstrained slope has $2^{1+s}/(1+2^{1+s})=C_0-R$, giving $`e_U=R-h(C_0-R)`$ and the stated cutoff at $s=1$. On $`(R_1,R_2)`$ one has $`v<x_R<C_0-R`$, since $`y>m`$ makes $`f(y)<C_0`$. Strict decrease of $g$ gives

```math
        2C_0-R-g(v)<e_I(R)<2C_0-R-g(C_0-R),
```

as claimed. The bound on $`e_I(R_0)`$ follows from $`h(0.140)<R_0<h(0.141)`$.

## 4. Relation to the Rényi bounds

Use the single-letter blocks from Section 1 and put

```math
 \phi(s)=-\log\sum_a\mathrm{Tr}
 \big(\sigma^{-s/(2+2s)}B_a\sigma^{-s/(2+2s)}\big)^{1+s},
 \qquad s\ge0.
```

Thus $\phi(s)=s\widetilde H_{1+s}(A|E)$. Define $`e_H=\max_{0\le s\le1}(\phi(s)-sR)`$ and $`e_U=\sup_{s\ge0}(\phi(s)-sR)`$. Let $`H_{\min}=-\log\max_a\|\sigma^{-1/2}B_a\sigma^{-1/2}\|_\infty`$.

**Theorem 4.** Every family in the question has exponent at least $e_H$. For $`R>H_{\min}`$ every family, even deterministic maps without the collision restriction, has exponent at most $e_U$. For $R\ge\phi'(1)$ in the rate domain the two bounds agree. The uniform converse allowing arbitrary converging rates uses the left limit $e_U(R-)$, infinite for $R\le H_{\min}$.

Here is a proof to specify the rate and endpoint details. It also verifies the consistency of (5) with the high-rate results of [Hayashi, Theorem 1](https://doi.org/10.1007/s00220-014-2174-y) and [Li, Yao and Hayashi, Theorems 2–3](https://doi.org/10.1109/TIT.2022.3217671).

### Pinching and achievability

Let $\bar B_x$ denote pinching in the eigenspaces of $S$ and let $u_n\le(n+1)^{\dim E}$ be the number of projections. Within each eigenspace diagonalize $\bar B_x$ separately for each $x$. Denote the paired eigenvalues of $\bar B_x,S$ by $a,b$ with word and multiplicity indices implicit. Weight each such pair by $a$ (total one), omitting zeros. Define $T_n=n^{-1}\log(b/a)$. For fixed $s\ge0$,

```math
 \phi_n(s)=-n^{-1}\log\mathbb E 2^{-nsT_n}\ \longrightarrow\ \phi(s).
 \tag{27}
```

Indeed the moment is the sum of the traces of $(1+s)$ powers of the pinched sandwiched matrices. Pinching decreases that sum, since one can take an eigenbasis of the pinched matrix adapted to the projections and apply scalar Jensen to each original diagonal element. Conversely, each unpinched matrix is at most $u_n$ times its pinching as in (12), so ordered eigenvalues give a factor at most $u_n^{1+s}$ in the other direction. The unpinched sum factors into $2^{-n\phi(s)}$ by tensor products.

By concavity and monotonicity of the operator log,

```math
 \begin{aligned}
 \mathbb E D_f
 &\le\sum_x\mathrm{Tr}B_x\big[\log(S+M B_x)-\log S\big]\\
 &\le\sum_x\mathrm{Tr}\bar B_x\big[\log(S+Mu_n\bar B_x)-\log S\big]\\
 &\le (Mu_n)^s 2^{-n\phi_n(s)}/(s\ln2),\qquad 0<s\le1.
 \end{aligned}
 \tag{28}
```

For the first inequality average the log of $M X_{f(x)}$ for each fixed $x$ and use $`\mathbb E M X_{f(x)}\le S+(M-1)B_x`$. Regularize by adding $\epsilon I$ before taking logs and then pass to the limit, since $`X_{f(x)}\ge B_x`$. Concavity follows from the log integral above and convexity of the inverse, the latter from $v^\dagger X^{-1}v=\sup_y(2\mathrm{Re}v^\dagger y-y^\dagger Xy)$. In the second line the test matrix is block diagonal. The last uses $\ln(1+z)\le z^s/s$ by integration. This proves the lower bound.

### Converse for $`R>H_{\min}`$

Equation (27) proves concavity of $\phi$ by Hölder's inequality. It is smooth for finite $s\ge0$ because each nonzero spectrum can equally be taken on the fixed support of $B_a$ using $`B_a^{1/2}\sigma^{-s/(1+s)}B_a^{1/2}`$, which is positive definite there. Differentiating the trace at zero gives $\phi(0)=0$ and $`\phi'(0)=-\sum_a\mathrm{Tr}B_a\log B_a+\mathrm{Tr}\sigma\log\sigma=H(A|E)`$. The largest eigenvalue bound on the sum of powers gives $`\lim_{s\to\infty}\phi(s)/s=H_{\min}`$, also the derivative limit by concavity.

Fix $`H_{\min}<t<R`$. In each output bin $z$ and each eigenspace of $S$, project onto the span of the eigenvectors for inputs in that bin with $T_n\le t$. Denote the direct sum by $Q_z$. Put $`p=\sum_z\mathrm{Tr}Q_z X_z`$ and $`q=\sum_z\mathrm{Tr}Q_z B`$. Then

```math
                  p\ge \Pr\{T_n\le t\},\qquad q\le (2^{nt}/M)\Pr\{T_n\le t\}.
```

The first estimate follows by retaining each selected eigenvector in the trace of its own pinched block. The second uses that span dimension is at most the number of selected vectors and $b\le 2^{nt}a$. As $q\le p/2$ eventually, (2), (7) and Cauchy–Schwarz applied with the positive operator $`L_{X_z}+R_B`$ give

```math
 (p-q)^2\le (p+q)\sum_z c(u_z),\qquad
 D_f\ge \Pr\{T_n\le t\}/(12\ln 2).
 \tag{29}
```

The zero case is immediate.

For any $`s>0`$ with $`H_{\min}<\phi'(s)<t`$, tilt the weights in (27) by $`2^{-nsT_n+n\phi_n(s)}`$. Under this law $T_n$ concentrates at $\phi'(s)$. For example the upper tail at $\phi'(s)+\epsilon$ has limiting upper log probability per copy bounded by $`\phi(s)-\phi(s-h)-h(\phi'(s)+\epsilon)<0`$ for sufficiently small $`h>0`$. The lower tail uses $`\phi(s)-\phi(s+h)+h(\phi'(s)-\epsilon)<0`$. Undoing the tilt on this interval gives

```math
 \limsup_n -n^{-1}\log\Pr\{T_n\le t\}
 \le\phi(s)-s(\phi'(s)-\epsilon)
```

when $`\epsilon<t-\phi'(s)`$. Take $\epsilon\downarrow0$ and then slopes $\phi'(s)\uparrow R$ from below, choosing $t$ between each slope and $R$. Such $s$ exist by continuity and stay bounded because $`R>H_{\min}`$. Any limiting $s$ maximizes $\phi(s)-sR$. This proves the upper bound for varying block rates. For $R\ge\phi'(1)$ concavity places a maximizer on $[0,1]$. In this nonempty high-rate range $`R>H_{\min}`$, since equality of $\phi'(1)$ with the limiting slope would force linearity on $`[1,\infty)`$ and hence everywhere by real analyticity of the positive definite trace expressions, contrary to $`H(A|E)>R`$. This proves Theorem 4. $\square$

### Scope of the source comparison

The converse via the strict threshold $`t<R`$ requires slopes strictly below $R$. At $R=H_{\min}$ that step is unavailable. In [LYH, proof of Theorem 3, case (iv) following Eq. (37)](https://arxiv.org/abs/2111.01075v3) monotone increase is used to claim divergence also at equality. A monotone increasing objective may have a finite horizontal asymptote, as the two calculations in Section 3 show. The literal supremum in the proposal and the left-limit upper bound differ there. The constructions in Section 3 use block rates approaching the target from below. The four-letter example in the introduction additionally establishes failure of the endpoint converse for exactly constant block rates.

The optimization here concerns expected relative entropy with the true marginal. The prescribed random-binning result for higher orders in [Li, Qiu and Zhang, Theorem 14](https://arxiv.org/abs/2607.27015v2), and the trace-distance results in [Regula and Cheng, Section IV](https://arxiv.org/abs/2611.33270v1) and [Cheng, Gao, Li and Qiu, Theorem 19](https://arxiv.org/abs/2611.34468v1), address different objectives or ensembles. None of them is needed as an assumption in the proofs above.

## 5. Reproducibility and limits of the checks

Run `python3 -I -B -S verify_all.py` with Python 3.9 or later. The saved output is verbatim stdout. All numerical checks use integers or rational numbers. The verifier checks the finite recurrences against exhaustive maps, solves small primal and dual programs independently, and tests the Sylvester equations for real noncommuting pure and mixed examples. The pure example uses a common change of basis so all entries are rational. The Sylvester solution transforms by similarity and $`\mathrm{Tr}[(X-B)Y]`$ is invariant. The mixed example uses two explicitly specified rational qubits of the verifier's own, distinct from the proposal's numerical example. These checks concern the surrogate (2), whose relation to the loss is the inequality (7).

For (26) the verified intervals are $`0.671<R_1<0.672`$, $`0.721<R_2<0.722`$ and $`0.784<R_3<0.785`$. At $R=0.7$ the check gives $`0.877<x_R<0.878`$ and $`0.178<e_I<0.179`$. For example, $`g(0.715)>g(0.877)`$ and $`f(0.715)-0.877>0.7`$ put $`B_*(0.877)`$ above $0.7$. The reversed inequalities with $0.713,0.878$ put $`B_*(0.878)`$ below $0.7$. These comparisons reduce to rational powers by using

```math
  2^{nh(k/n)}=\frac{n^n}{k^k(n-k)^{n-k}}
```

with $0^0=1$ and clearing exponent denominators.

The larger finite constructions check the smallest possible entry of each row, all its totals, the full second-moment constraints (19) and the telescoping identity (24) symbolically in the balanced vectors. They include a perfectly balanced $n=512$ case and a binary $n=1000$ case. The verifier rejects a positive cross covariance, a negative count and the coordinate-product collision violation. Finite tests do not certify a limit. The arguments in Sections 1–4 establish the asymptotic conclusions.
