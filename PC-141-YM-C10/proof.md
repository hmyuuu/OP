# A rank-uniform window for the four-dimensional Wilson plaquette

**[Physics Commons PC-141, YM-C10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C10/) · Partial result for expert review**

## 1. Main result

Put independent Haar probability measures on positively oriented links of the periodic hypercube $(\mathbb Z/L)^4$, with the adjoint on reversal. Weight them by

```math
 Z^{-1}\exp(N\beta A),\quad A=\sum_p\mathrm{ReTr}U_p,\qquad
 \beta=10,\quad G=U(N),\quad L\ge5.
```

Count each geometric square once. Use $\mathrm{tr}=\mathrm{Tr}/N$. Let $P$ be a fixed elementary plaquette holonomy. Write $`C=(P+P^*)/2`$, $`S=(P-P^*)/(2\mathrm i)`$, $x=\mathrm{tr} C$, $y=\mathrm{tr} S$. These are random variables, with $C,S$ commuting Hermitian matrices.

**Theorem.** There are $`c>0,N_0<\infty`$ independent of $L$ such that

```math
 \sup_{L\ge5}\Pr\{x\notin(0.949,\,0.9757)\}\le e^{-cN^2}
 \quad (N\ge N_0).                                               \tag{1}
```

The same exponential assertion holds for $`\{|y|\ge\epsilon\}`$ for each fixed $`\epsilon>0`$, with constants depending on $\epsilon$. Separately, the event that even one eigenvalue of $C$ is at most $0.73$ has probability at most $e^{-c_1N}$ for some $`c_1>0`$ and all sufficiently large ranks. The exponent and starting rank here are existential.

For the sets $S_N$ of periodic accumulation values of the **expectation** of $\mathrm{tr}P$ at fixed rank, complex conjugation gives $S_N\subset\mathbb R$. Combining (1) with the additional expectation argument in section 8 yields

```math
 \limsup_{N\to\infty}\ \sup_{z\in S_N}|z-0.97095|\le 0.00475.        \tag{2}
```

Thus every simultaneous limit of these expectations with $L,N\to\infty$ belongs to $[0.9662,0.9757]$. The width $0.0095$ does **not** shrink to zero in this argument. Neither uniqueness nor a particular planar value is proved.

**Method.** A unitary twist on a temporal plaquette has partition function at most the untwisted one, including on odd tori. Averaging twists of random subspaces gives a family of inequalities for a single configuration's eigenvalue distribution outside exponentially rare events. Two opposite rotations and a variance estimate give the lower endpoint. For the upper endpoint we use transported derivatives on 32 links and a cubic test on the central plaquette. Integration by parts bounds the probability of violating the requisite identities. For the stronger mean enclosure we combine a cut derivative with four spatial plaquettes and separately control the variance of their eigenvalue cosines. Products of random traces are retained throughout.

## 2. Twisting one temporal square

Choose one axis of the face as time. For a unitary $V$, replace $\mathrm{ReTr}P$ by $\mathrm{ReTr}(VP)$, with orientation and base chosen as below. We claim

```math
 \mathbb E\exp\{N\beta\mathrm{ReTr}[(V-I)P]\}\le1 .          \tag{3}
```

The single-plaquette law is conjugation invariant, so changing the base by a cyclic transport makes no difference after averaging the twist over its conjugacy class. We may throughout use the base at the start of a forward spatial link on the lower slice. All estimates on spectra transfer to other bases, and reversal conjugates the eigenvalues.

Here are details of the transfer argument. On a spatial slice with product Haar let $K$ have kernel

```math
 \prod_e k(u_e v_e^*),\qquad k(g)=\exp(N\beta\mathrm{ReTr}g).
```

Let $M$ multiply by the square root of the spatial Boltzmann weight and $Q$ be the orthogonal projection averaging gauges at all vertices of the slice. Both $K,M$ commute with $Q$ by gauge covariance. $K$ is positive trace class. In real entry coordinates each factor is an exponential dot-product kernel, a sum of monomial Gram kernels with positive factorial weights. The sum of their traces is the integral of the diagonal, finite at fixed $N,L$. The transfer step is $T=M K Q M$. Indeed the vertical links act as a gauge of the upper slice in the plaquette $`u_e h_{\rm head}v_e^*h_{\rm tail}^*`$. Integrating them gives $Q$. Multiplying the kernels cyclically gives $Z=\mathrm{Tr}(T^L)$, where this trace is the operator trace. $T\ge0$.

At the marked step replace $K$ by $D_V K$ where $D_V$ pulls back by left multiplication by $V$ on the marked spatial link. This unitary commutes with $K$ by centrality of $k$. This is exactly the insertion $V$ before that link in the temporal square, with the upper gauge projection still present. Put $H=M T^{L-1}M$. It is positive and $QH=HQ=H$. By cyclicity the twisted partition function is

```math
 \mathrm{Tr}(H D_V K Q)=\mathrm{Tr}(K^{1/2}H K^{1/2} D_V).
```

Its absolute value is bounded by $\mathrm{Tr}(K^{1/2}H K^{1/2})=Z$. This proves (3) without any commutation of $D_V$ with $Q$ or $M$.

## 3. What a typical sequence of spectra must obey

Write $`C_j=\cos\theta_j`$, $`S_j=\sin\theta_j`$ for the paired eigenvalues, $`d_j=1-C_j`$, and $\langle\cdot\rangle$ for their arithmetic average. For a phase $\phi$, set

```math
 a=\beta(1-\cos\phi),\qquad w=\beta\sin\phi,\qquad
 h_j=-a C_j+w S_j.
```

Use $`V=I+(e^{-\mathrm i\phi}-1)vv^*`$ in (3) and average the unit vector $v$ uniformly on the complex sphere. In any eigenbasis the squared coordinates $p_j$ are uniform on the simplex $\sum p_j=1$, by normalizing independent complex Gaussians. Thus

```math
 I_N(\phi)=\mathbb E_p\exp(N\sum_j p_j h_j),\qquad
 \mathbb E I_N(\phi)\le1.                                      \tag{4}
```

In particular, for any fixed $`\eta>0`$ the probability that $`\sup_\phi N^{-1}\log I_N(\phi)>\eta`$ is at most $C_\eta e^{-N\eta/2}$. Use an $\eta/(2\beta)$-net of the circle, the $\beta$-Lipschitz bound on $N^{-1}\log I_N$, Markov's inequality and the union bound.

We work along deterministic configurations with $N\to\infty$ for which

```math
 \sup_\phi N^{-1}\log I_N(\phi)\longrightarrow0.                \tag{5}
```

The supremum is nonnegative by $\phi=0$. Extract subsequences as needed for scalar limits. This first gives a rank-speed estimate. Section 6 upgrades the spectral-law constraints to speed $N^2$ for macroscopic deviations, allowing a vanishing proportion of exceptional eigenvalues.

### 3.1 The mean phase and an eigenangle cutoff

Jensen gives $-a x+w y\le N^{-1}\log I_N(\phi)$. Maximizing the left side gives $\beta(\sqrt{x^2+y^2}-x)$, hence $y\to0$ and all limiting $x$ are nonnegative.

If an eigenvalue has $d_j\ge27/100$, use its own phase $\phi=\theta_j$ so $`h_j=\beta d_j`$. On $p_j\ge t=22/27$ the residual simplex conditional on $p_j$ has average payoff per unit remaining weight at least $-\beta d_j-o(1)$, because $C_k\le1$ and the other $S_k$ have mean $o(1)$. Jensen and $`\Pr_p(p_j\ge t)=(1-t)^{N-1}`$ yield

```math
 N^{-1}\log I_N(\phi)\ge
 (2t-1)\,10\,(27/100)+\log(1-t)-o(1)
 =17/10-\log(27/5)-o(1)>0 .
```

The last inequality follows by the exponential series through degree six. This contradicts (5) if it occurs infinitely often. Thus eventually

```math
                         0\le d_j<0.27\quad\text{for all }j.      \tag{6}
```

### 3.2 An elementary simplex bound

For arbitrary real $h_j$, let $`z>\max_j h_j`$ solve

```math
 \left\langle(z-h_j)^{-1}\right\rangle=1 .
```

The left side is continuous strictly decreasing from infinity to zero. Jensen and comparison with the largest summand give $1+\langle h\rangle\le z\le1+\max h$. We need the finite inequality

```math
 \frac1N\log I_N(\phi)\ \ge\
 z-1-\langle\log(z-h)\rangle-\frac{1+\log N}{N}.                \tag{7}
```

Take independent exponential variables of rates $z-h_j$, whose sum has density $g$ and mean $N$. For rates all one call the sum density $g_0$. Conditioning the latter variables on their sum $N$ gives the uniform simplex after division by $N$. The likelihood ratio on that simplex gives the exact identity

```math
 g(N)=g_0(N)\,\prod_j(z-h_j)\,e^{N(1-z)} I_N(\phi).
```

Here $g_0(N)\le1$ by convolution with probability densities. Also $g(N)\ge1/(eN)$. To verify this, the density of a sum of independent exponentials is log-concave on $(0,\infty)$. Inductively, convolution with a rate- $r$ exponential has the form $`r e^{-rs}\int_0^s e^{rt}f(t)\,dt`$. For a positive log-concave integrand $l$, $`\int_0^s l(t)\,dt/l(s)=\int_0^s l(s-u)/l(s)\,du`$ is increasing, by concavity of $\log l$. Thus the logarithmic derivative of the integral is decreasing, as required. Jensen now gives $\log g(N)\ge\int g\log g$. Comparing with the exponential density of mean $N$ by nonnegativity of relative entropy gives $\int g\log g\ge-1-\log N$. These integrals are finite by bounding the simplex integral between the cases of the smallest and largest exponential rates, keeping the prefactor fixed. This proves (7).

### 3.3 The sine second moment

Set $f=\langle S^2\rangle$. Along (5), for every fixed small $\phi$, (7) implies $z-1\le\langle\log(z-h)\rangle+o(1)$. Write $q=z-1$. Since $|q|\le\max|h|=O(|\phi|)$, Taylor expansion with uniform remainder yields

```math
 0\le-\langle h\rangle-\tfrac12\langle(q-h)^2\rangle+O(|\phi|^3)+o(1)
 \le a x-w y-\tfrac12 w^2(f-y^2)+O(|\phi|^3)+o(1).
```

The second bound uses $\mathrm{Var}(h)=w^2(f-y^2)+O(|\phi|^3)$. Take the rank limit first, then divide by $\phi^2/2$ and let $\phi\to0$. Hence in the limit

```math
 f\le x/10\le1/10,\qquad \langle d\rangle\le(1/10)/1.73          \tag{8}
```

because $`S_j^2=d_j(2-d_j)`$. From here on, inequalities involving limiting averages are understood along convergent subsequences. All error terms tending to zero are for fixed phases.

## 4. The lower endpoint from opposite twists

Assume for contradiction that the limiting mean defect is at least $m=51/1000$. Use the two phases with $a=9/200$ and sine parameters $\pm w$, $`w>0`$, $w^2=20a-a^2$. Let their two simplex parameters be $z+r,z-r$ respectively. Take limits for these parameters as well. By (6), $y\to0$ and the bounds after the defining equation for $z$ in section 3.2, we have $0.955\le z\le2$ in the limit. In the following calculation use the finite parameters first, so every logarithm is defined. Define

```math
 \begin{split}
 Y_j&=(z+a C_j)^2-(wS_j-r)^2,\qquad M=(z+a)^2,\\
 Y_*&=(z+a(1-m))^2-w^2(2m-m^2),\\
 B&=20a,\qquad L_*=2a(z+20-20m),\qquad t_j=d_j-m .
 \end{split}
```

Then $Y_j$ is the product of the two positive factors inside the logarithms in (7). Both $Y_j$ and $`Y_*`$ are bounded above by $M$ for large $N$, and $`Y_*>0.8`$. Adding the two log inequalities gives

```math
 2(z-1)\le\langle\log Y\rangle+o(1),\qquad
 Y_j-Y_*=-L_* t_j+B t_j^2+2wr S_j-r^2.                          \tag{9}
```

For $`0<Y,Y_*\le M`$,

```math
 \log Y\le\log Y_*+\frac{Y-Y_*}{Y_*}-\frac{(Y-Y_*)^2}{2MY_*}.
```

This follows by integrating $`1/Y_* -1/s=(s-Y_*)/(sY_*)`$ from $`Y_*`$ to $Y$, in either order. No uniform positive lower bound on the $Y_j$ is needed.

Write $v=\langle t^2\rangle$, $`K=L_*-B(0.27-m)>0`$. In the limit $`0\le v\le (0.27-2m)(0.1/1.73)+m^2<0.014`$ by (8). Taking the inner product of the second equation of (9) with $-t$ and using $\langle t\rangle\ge0$ in the limit gives

```math
 K v\le \sqrt v\,\big(\langle(Y-Y_*)^2\rangle^{1/2}
                                  +2w|r|\sqrt f\big).
```

By Cauchy–Schwarz, including the trivial case $v=0$,

```math
 r^2+\frac{\langle(Y-Y_*)^2\rangle}{2M}
       \ge\frac{K^2 v}{2M+4w^2 f}.
```

All expressions here are limits of bounded polynomial moments. We pass to the limit **after** upper bounding the logarithm. In the linear term use $`\langle Y-Y_*\rangle\le Bv-r^2`$ by $y\to0$. Consequently

```math
 2(z-1)\le\log Y_*+\frac{0.014}{Y_*}\,D(z),\qquad
 D(z)=\max\left(0,B-\frac{K^2}{2M+0.4 w^2}\right).             \tag{10}
```

Since $0\le D\le0.9$, exponentiating with $e^s\le1+2s$ for $0\le s\le1/2$ gives $`e^{2(z-1)}-Y_*\le0.028 D(z)`$.

Here is the rational certificate contradicting that bound. Put

```math
 P(z)=\sum_{k=0}^5(2z-2)^k/k!-Y_* .
```

Taylor's formula gives $`P(z)\le e^{2(z-1)}-Y_*`$ for either sign of $2z-2$. Also $P''(z)=4\sum_{k=0}^3(2z-2)^k/k!-2\ge1$ throughout $[0.955,2]$, by monotonicity of that cubic. For the first interval use $P(1.039)-P'(1.039)^2/2$. For all other intervals $P$ is increasing, as $`P'(1.060)>0`$. Bound $D$ from above by using the left endpoint in $K$ and the right endpoint in $M$.

| Interval | Strict lower bound on $P$ | Upper bound on $0.028D$ |
|---|---:|---:|
| $[0.955,1.060]$ | 0.00029 | 0 |
| $[1.060,1.070]$ | 0.00079 | 0 |
| $[1.070,1.090]$ | 0.00141 | 0.00056 |
| $[1.090,1.120]$ | 0.00345 | 0.00162 |
| $[1.120,1.200]$ | 0.00862 | 0.00417 |
| $[1.200,2]$ | 0.03676 | 0.01679 |

All displayed decimals used as bounds are exact rationals. The table proves that every limiting $x$ under (5) is strictly greater than $0.949$.

## 5. Local identities with exponentially small residuals

We use the transported stencil of [PC-141 #4309, sections 2–3](https://github.com/DTitovAI/physics-commons-research/blob/41d8d4b0aebd4da886b693c599a63ddd8a18ab7f/pc-141-ym-c11/plaquette.md). The changes here are the full $U(N)$ completeness relation, a concentration argument at the level of individual configurations and the extra cubic test. The decomposition into normalized trace products is exact at finite rank.

Take a Hermitian orthonormal basis $H_a$ under $`\mathrm{Tr}(H_a H_b)=\delta_{ab}`$. In particular $`\sum_a H_a X H_a=\mathrm{Tr}(X)I`$ and $`\sum_a H_a^2=N I`$, by completeness in the complex matrix space. Orient selected edges as needed, inverting a Haar variable for the reversed orientation. A frame $B_i$ is the parallel transport along a path from a common base to the tail of edge $i$, using only unselected and strictly earlier selected edges. Define $D_i^a$ by

```math
 U_i\mapsto B_i^* e^{\mathrm i s H_a} B_i U_i .
```

This field is divergence free for product Haar since the frame omits $i$. Define $V_i$ by $`\mathrm{Tr}(H_a V_i)=-D_i^a A`$. Each $V_i$ is Hermitian and is the sum of six signed, transported imaginary parts of plaquette matrices. In particular its operator norm is at most six. For Hermitian $F$ define

```math
 R_j(F)=\beta\mathrm{tr}(V_j F)
   -N^{-2}\sum_a D_j^a\mathrm{Tr}(H_a F).                   \tag{11}
```

We need $F=V_i$ with $i\le j$ and $F=S,S^3,SC$. For all these choices, for each fixed $`\epsilon>0`$,

```math
 \Pr\{|R_j(F)|>\epsilon\}\le e^{-c_\epsilon N^2}
 \quad\text{for all sufficiently large }N,                      \tag{12}
```

uniformly in $L\ge5$ for the geometry below.

To see this, put $R=R_j(F)$. The weighted integration by parts identity applied to $\mathrm{Tr}(H_a F) R^{2k-1}$ gives

```math
 \mathbb E R^{2k}=\frac{2k-1}{N^2}\mathbb E
 \left[R^{2k-2}\sum_a \mathrm{Tr}(H_a F) D_j^a R\right].
```

The sum inside is a single directional derivative with frozen inserted generator $F$. It is bounded by an absolute constant for our finite list of tests, including all translations. Indeed $R$ is a fixed sum of products of normalized traces of finite words with bounded coefficients. In the second term of (11) contraction of two generator insertions splits a trace into two unnormalized traces, exactly canceled in scale by $N^{-2}$. Differentiating any normalized unitary word with inserted $F$ costs at most its length times $`\|F\|_{\rm op}`$, uniformly bounded. Thus for some constant $C_0\ge1$, $\mathbb E R^{2k}\le (2k C_0/N^2)^k$. Take $k=\lfloor N^2\epsilon^2/(4C_0)\rfloor$ in Markov's inequality. This proves (12).

For $i\le j$, the second term before subtraction in (11) with $F=V_i$ is
$`-N^{-2}\sum_a D_j^a D_i^a A`$. The later derivative does not hit the earlier frame. For the diagonal the result is the sum of the six real normalized plaquette traces. For two different edges only common squares contribute. Two insertions transported along prefixes of one path around a face give that face's real normalized trace, by $\sum H_a^2=NI$. The sign reverses when the two insertions act on opposite paths with the same start, in a product of the first path times the inverse of the second. Indeed at the common base they act on opposite ends of this product with opposite signs. For unrelated frames the absolute contribution per common square is at most 1, by the two-trace completeness formula. These identities involve no spatial averaging.

### 5.1 Geometry and the score norm

Take the four cyclic edges of $p$ first, with frames along their prefixes. Call their average force $V_0$ (the subscript here denotes the average). Next take the three-link exterior coplanar detour from tail to head of each edge. Use the corresponding central prefix followed by the detour prefix. Sum these twelve forces as $D$. Finally translate each central edge by one step in each of the four signed perpendicular directions. Use the central prefix followed by this transverse step as frame. The transverse connectors are unselected. Sum the sixteen translated forces as $F_{\rm tr}$. Put

```math
 V=V_0+\alpha D+\gamma F_{\rm tr},\qquad
 \alpha=29/1000,\quad\gamma=27/1000.
```

Work along configurations on which the residuals go to zero. Suppose that the limiting central trace is $u$ and all other incident real normalized traces have limits at most $u$, with $u\ge0.9757$. We will justify choosing this maximal limit in section 7. Write $G=\lim\beta\mathrm{tr}(V^2)$ after extraction. We have

```math
 G\le g(u)=(9/4-6\alpha-8\gamma)u
                  +(96u+8)\alpha^2+(96u+48)\gamma^2.             \tag{13}
```

Here is the count, keeping the signs on shared faces. The four central edges give six aligned pairs. Each central edge has five other incident faces. Every detour or translated edge shares precisely one face with its central edge and has opposite circulation there. For each attached face group the central diagonal term with **all** mixed terms involving its central edge. The coplanar face meets all three detour edges, giving $`1/16-3\alpha/2>0`$. Each of the four transverse faces meets one selected translated edge, giving $`1/16-\gamma/2>0`$. It is after this grouping that one may use the upper bound $u$ on the other faces. The detours have $12\cdot6$ diagonal terms and twelve aligned unordered pairs within individual detours, plus four corner pairs bounded by 1. The translated edges have $16\cdot6$ diagonal terms and six pairs per translated square, each bounded by 1. There are no detour–translated pairs. This gives (13), including both orders for distinct edges. Side lengths at least five preserve the counts since the selected sites lie within spans at most three and their incident edges cannot gain an additional shared square across the seam.

### 5.2 Linear and cubic moments

For each central derivative $D_i^a$, the action on $P$ is left multiplication by $\exp(\mathrm i s H_a)$. Consequently $`D_i^a S=(H_a P+P^*H_a)/2`$. The normalized divergence in (11) equals $x$ for $S$, and for $S^3$ equals

```math
 x f+\mathrm{tr}(C S^2)+y\mathrm{tr}(CS).
```

Indeed differentiate the three factors in succession and contract by completeness. The exterior terms together give $x f+\mathrm{tr}(C S^2)$ and the middle factor gives the last term. Extra edges differentiate neither $S$ nor $S^3$. With $y\to0$, vanishing residuals in (12), and the weights defining $V$, we obtain in the limit

```math
 \beta\mathrm{tr}(V S)\to u,\qquad
 \beta\mathrm{tr}(V S^3)\to u f+\langle C S^2\rangle .      \tag{14}
```

Here and below brackets on the right denote limiting scalar averages in the common eigenbasis of $C,S$. No limiting matrix algebra is needed.

### 5.3 Upper certificate

Suppose $u\ge u_0=0.9757$. In this calculation we need only $y\to0$ and support $C\in[0.73,1]$ **for the limiting eigenvalue distribution**. Set

```math
 B=\beta g(u),\quad l=u^2/B,\quad h=1-u^2,\quad
 v=\mathrm{Var}(C)=h-f,\quad q=f-l .
```

Cauchy–Schwarz in (13)–(14) gives $`f\ge l>0`$. The squared norm of $\beta V-(u/f)S$ in normalized Hilbert–Schmidt metric in the limit is at most $Bq/f$. Test this residual against $S(S^2-fI)$. From (14),

```math
 f\langle C S^2\rangle-u\mathrm{Var}(S^2)
 \le\sqrt{Bq f\,\langle S^2(S^2-f)^2\rangle}.                    \tag{15}
```

On the limiting support $S^2\le0.47$. Also $\mathrm{Var}(S^2)=\mathrm{Var}(C^2)\le4v$, since $C\mapsto C^2$ is 2-Lipschitz there. By Cauchy–Schwarz $\langle C S^2\rangle\ge uf-2v$. It follows that

```math
 u l^2\le (2h+4)v+2\sqrt{0.47 B h\,qv}
 \le (2h+4+0.47 B h/4)v+4q .                                  \tag{16}
```

The last step uses $`2\sqrt{0.47 B h\,qv}\le 4q+0.47 B h v/4`$. Here $B\le21$ by (13) at $u=1$, $`h\le h_0=1-u_0^2`$, and $`l\ge l_0=u_0^2/(\beta g(u_0))`$ since $g$ is affine with positive slope and intercept. Thus (16) requires

```math
 u_0 l_0^2\le (2h_0+4+0.47\cdot21 h_0/4)(h_0-l_0).
```

Direct rational arithmetic gives left minus right greater than $1/10000$. This contradiction uses both tests. The linear condition $l\le h$ alone is still satisfied at $u_0$.

## 6. Macroscopic spectral constraints at speed $N^2$

This step deals with the difference between an exceptional eigenvalue and an exceptional empirical distribution. For each $\phi$ and $1\le k\le N$ put

```math
 J_{N,k}(\phi)=\mathbb E_\Pi\exp\{N\mathrm{Tr}(\Pi H_\phi)\},
 \qquad H_\phi=-aC+wS ,
```

where $\Pi$ projects onto a uniform complex $k$-plane. Equation (3) with $V=I+(e^{-\mathrm i\phi}-1)\Pi$ gives $\mathbb E J_{N,k}(\phi)\le1$. Let

```math
 \eta_N=\max_{1\le k\le N}\sup_\phi N^{-2}\log J_{N,k}(\phi).
```

This is nonnegative. The same net bound as in (4) yields
$`\Pr(\eta_N>\eta)\le N C_\eta e^{-N^2\eta/2}`$ for every fixed $`\eta>0`$. Indeed the scaled logarithms have Lipschitz constant at most $\beta k/N$.

**Claim.** For every deterministic sequence with $\eta_N\to0$ whose empirical plaquette spectra converge weakly to a law $\nu$ on the unit circle, $\nu$ obeys $y=0$, (6) with non-strict cutoff, (8), and the strict lower bound $`x>0.949`$.

First $k=N$ gives $-ax+wy\le0$ in the limit for every $\phi$, hence $y=0$. Choose integers $k=o(N)$ with $k\to\infty$ and $N\eta_N/k\to0$, for example $\lceil N\sqrt{\eta_N+1/N}\rceil$ eventually. Fix $\phi$ and sort the eigenvalues of $H_\phi$ in decreasing order. Generate the plane one orthonormal column at a time. After $`j<k`$ columns, the next quadratic form has the spectrum of a compression to codimension $j$. By the min-max principle its $i$-th largest eigenvalue is at least the original $(i+j)$-th. The conditional exponential average is therefore at least the uniform simplex average with the top $j$ eigenvalues dropped, still with exponent multiplier $N$. This bound holds for **every** preceding frame, so successive integration bounds $J_{N,k}$ from below by the product of these $k$ deterministic averages. At least one of the averages has log at most $N^2\eta_N/k$. For its index $j$ put $n=N-j$. Changing the multiplier from $N$ to $n$ costs at most $`j\|H_\phi\|_{\rm op}`$ in log. We obtain

```math
 n^{-1}\log I_n(h_{j+1},\ldots,h_N)\le o(1),                    \tag{17}
```

using the notation of (7) for that list. The discarded fraction tends to zero. For each phase this truncated list, including the paired $`C_i,S_i`$ carried by its entries, has the same limiting joint law as the original list. The truncation may depend on the phase.

If a point in $\mathrm{supp}\nu$ has defect at least $0.27$, take its phase. The retained list contains points tending to that point since every fixed neighborhood has positive limiting mass. The cap argument of section 3.1 at that **fixed** phase then yields a positive lower limit in (17), a contradiction. Thus the limiting support obeys (6). The argument of section 3.3 works directly on (17) for each fixed small phase and gives (8).

For clarity, the two logarithms in section 4 can still be combined despite potentially different discarded lists. From (7), (17) and subsequential convergence of each $z_\pm$ we have

```math
 z_\pm-1\le\int\log(z_\pm+a C\mp wS)\,d\nu .
```

Indeed each limiting argument is nonnegative on the support. Bound the finite logarithm from above by $\log\max(\epsilon,z_{\pm,n}+aC\mp wS)$, pass to the limit for this bounded continuous test, then decrease $\epsilon$ to zero by monotone convergence after subtracting from a common upper bound. The finite left side rules out an integral of $-\infty$. Both parameters lie in $[0.955,2]$ in the limit by Jensen, $y=0$, and $`\|H_\phi\|\le\sqrt{20a}<1`$ at these phases. Here the norm on $H_\phi$ is the operator norm. Thus (9)–(10) apply to the same limiting measure, proving the claim.

## 7. Uniformity and the order of limits

Call a sequence of configurations admissible if $N\to\infty$, $L\ge5$ is arbitrary, the twist errors $\eta_N$ go to zero on each fixed plaquette, and the finite list of residuals in (11) used in section 5 goes to zero at each fixed translated and rotated stencil. Sites are read modulo $L$ and the collection of these tests is countable. Each single failure at fixed tolerance has probability at most $e^{-cN^2}$ for all sufficiently large $N$, uniformly in $L$. There is no union over all sites of an expanding torus.

Let $u$ be the supremum of subsequential limiting central $x$ over all admissible sequences. It is attained by a diagonal sequence. Enumerate the tests, require the first $n$ to have errors below $1/n$, take rank at least $n$, and choose the central value within $2/n$ of the supremum by its definition. Admissible sequences exist by the finite union bounds and the same diagonal selection. After extracting further subsequences the central empirical law and the finitely many other required moments and neighboring traces converge by compactness. Every neighboring trace limit is at most $u$, since translating and rotating the configuration sequence preserves admissibility. This justifies the maximal choice in (13). Sections 5 and 6 give $`u<0.9757`$. Section 6 already gives the strict lower endpoint for every subsequential limit.

If (1) fails, one can take ranks tending to infinity and sides with probability of the closed bad set at least $\exp(-o(N^2))$. For each finite list at fixed positive tolerance its failure probability is eventually smaller than this. Diagonal selection inside the bad set gives an admissible sequence, and a subsequential limit still in the closed bad set. This contradicts the preceding paragraph. The argument for $|y|\ge\epsilon$ is identical, or follows immediately from $k=N$. The assertion about a single outlying eigenvalue follows separately at speed $N$ from (4)–(6), by the analogous selection with only the one rank-one error. This proves the probability assertions and gives the preliminary expectation interval $[0.949,0.9757]$ by boundedness.

## 8. A stronger lower bound on the expectation

We can improve (2) using the interaction of the four spatial plaquettes around a link at the temporal cut. This argument uses an expectation inequality. It leaves the lower endpoint of the random-variable estimate (1) unchanged.

At finite $N,L$ use $u=\mathbb E x$, $f=\mathbb E\mathrm{tr}S^2$ for this section. Define

```math
 q=u-\beta f,\qquad r=\beta\,\mathbb E\mathrm{tr}(B S_+),\qquad
 A_0=\beta\,\mathbb E\mathrm{tr}B^2 .
```

Here $e$ is one positive spatial link, and we orient all six incident squares to **start with $e$**. $B$ is the sum of the four Hermitian imaginary parts of the incident spatial squares, $`S_+,S_-`$ the two remaining Hermitian imaginary parts in the positive and negative temporal directions. Thus $`B+S_++S_-`$ is the negative derivative of the full action sum in that link, in the convention of (11).

The finite-volume inequalities used below are

```math
 A_0=4u-2r,\qquad q\ge0,\qquad q-r\ge0,\qquad
 r^2\le A_0(q-r),\qquad (4u-r)^2\le q(A_0+33.088).               \tag{18}
```

### 8.1 Reflection at the common site

Apply the exact expectation identity $\mathbb E R_e(F)=0$ from (11), using no frame on $e$, first with $F=B$, then with $F=S_+$. Their normalized divergences are respectively the sums of the four spatial real normalized traces and the real normalized temporal trace. Reflection symmetry gives

```math
 A_0+2r=4u,\qquad
 \beta\mathbb E\mathrm{tr}(S_- S_+)=q-r.
```

The reflected Gram matrix of $B,S_+$ is positive semidefinite, giving $q-r\ge0$ and $r^2\le A_0(q-r)$. To check positivity also on odd tori, fix the central spatial slice $X$, and gauge its adjacent time links on both sides to identity, keeping the central vertex gauges fixed. The two neighboring slices $`Y_-,Y_+`$ are integrated with the same real nonnegative factors $(M K M)(X,Y_\pm)$ and the intervening kernel $`T^{L-2}(Y_-,Y_+)`$, up to the common partition denominator. This follows by the changes of endpoint gauges in section 2, which absorb the two adjacent temporal gauges into those slices. The remaining steps have the full projections. Now $S_\pm$ are the imaginary parts of $`X_e Y_{\pm,e}^*`$ and $B$ depends only on $X$. For each real Hermitian component, the pairing of the two identical half-tests is nonnegative by $T^{L-2}\ge0$. Sum the components and integrate over $X$.

### 8.2 Derivative and polynomial insertion at the bond cut

Return to the single cut of section 2. Use $H=M T^{L-1}M$ from there and the probability

```math
 d\pi(X,Y)=Z^{-1}H(X,Y)K(X,Y)\,dX\,dY
```

on two slices. The complementary kernel $H$ is continuous, real, symmetric, pointwise nonnegative and positive semidefinite by its construction. The law is obtained by gauging the cut's time links to identity while retaining the lower slice $X$. Thus we can compute $B=B(X)$ and $`S_+=\mathrm{Im}(X_eY_e^*)`$ in (18) under $\pi$, with $`\mathrm{Im}D=(D-D^*)/(2\mathrm i)`$ for matrices.

Put $t=N\beta$ and collect real and imaginary entries of the slice into the ambient real vector $X$. Define

```math
 v_X(\nu)=(\sqrt t\,X)^\nu/\sqrt{\nu!},\qquad
 \langle v_X,v_Y\rangle=K(X,Y),\qquad
 [F,G]=Z^{-1}\int H(X,Y)\langle F_X,G_Y\rangle\,dX\,dY .
```

The last expression is a positive semidefinite form on real vector functions by positivity of the operator $H$. For lists of vectors indexed by $a$ sum over all $N^2$ Hermitian basis elements without an extra factor. All finite-degree polynomials in the following shifts and all derivatives used here converge on the indicated vectors by factorial tails, uniformly over compact inputs at fixed $N,L$.

Let $\partial_a$ act on $X_e$ by left multiplication by $\exp(\mathrm i sH_a)$ and set $`D_a(X)=\partial_a v_X`$. By taking the mixed derivative of $K$ in its two arguments,

```math
 [D,D]=\mathbb E_\pi\left[t N\mathrm{ReTr}(X_eY_e^*)
                - t^2\mathrm{Tr}(S_+^2)\right]=\beta N^3 q . \tag{19}
```

Indeed the first derivatives of the real trace at the two ends have opposite signs, and the mixed derivative summed over the basis gives $`N\mathrm{ReTr}(X_eY_e^*)`$. This proves $q\ge0$.

Let $`p_a(X)=\mathrm{Tr}(H_a B(X))`$. Use the adjoint on every reverse step as a polynomial in ambient real entries. Then $`\sum_a\partial_a p_a=N\sum_j\mathrm{ReTr} P_j`$, where $`P_j=X_e A_j`$ are the four spatial plaquettes and $A_j$ are their three-link remainders. Use the lowering shifts $`(b_i v)_\nu=\sqrt{\nu_i+1}\,v_{\nu+e_i}`$ and set $`P_a^{\rm op}=p_a(b/\sqrt t)`$, $`W_a(X)=(P_a^{\rm op})^*v_X`$. This polynomial operator has $`P_a^{\rm op}v_X=p_a(X)v_X`$. Differentiate that identity in $X$ and pair with $v_Y$. Since $`\partial_a^X K=-t\mathrm{Tr}(H_a S_+)K`$,

```math
 [D,W]=\mathbb E_\pi\sum_a\partial_a p_a(X)
       -t\mathbb E_\pi\mathrm{Tr}(B(X)S_+)=N^2(4u-r).     \tag{20}
```

In particular the mixed term survives. Moving the derivative to the other end of the kernel reverses its sign.

Normal ordering gives

```math
 [W,W]=\mathbb E_\pi\sum_a p_a(X)p_a(Y)
 +\sum_{\alpha\ne0}\frac{t^{-|\alpha|}}{\alpha!}
       \mathbb E_\pi\sum_a\partial^\alpha p_a(X)\partial^\alpha p_a(Y). \tag{21}
```

Indeed the shifts obey $`[b_i,b_j^*]=\delta_{ij}`$. Commuting a power $b_i^m$ past $`(b_i^*)^n`$ gives the coefficient $\binom mk\binom nk k!$ for $k$ contractions by induction. Multiply over independent coordinates. This gives (21), with ambient derivatives in the second term. Compare [PC-141 #4258, Supplement E, (E4)](https://github.com/bochencs/pc141-ym-c7-so3-perimeter-bound-slice-exponents/blob/2b1bc91438e31e8df2881c4996d8448f3a98eb3e/PROOF.md) for the commutator method. By symmetry of $\pi$ and $2ab\le a^2+b^2$, each product is bounded in expectation by the corresponding square at $X$. The first term is thus at most $N A_0/\beta$.

### 8.3 Counting the differentiated words

For a single spatial square, a nonzero order- $k$ ambient derivative chooses $k$ distinct links from four, $1\le k\le4$. For each such subset the sum of squared norms over differentiated coordinates and over $a$ is $2^{k-1}N^{k+1}$. Here are the factors. Each insertion is a matrix unit, or its multiple by $\mathrm i$, with the transposed indices and a sign change on the imaginary unit if the step is reversed. The sum over ordinary matrix units of the squared Hilbert–Schmidt norm of the resulting word is $N^{k+1}$, by $`\sum_{ij}E_{ij}^*E_{ij}=N I`$ at successive insertions, starting with identity squared norm $N$. Of the $2^k$ real or imaginary choices exactly half take one Hermitian part and half take the other, up to sign. Their squared norms add to that of the full matrix, by orthogonal projection onto its Hermitian and anti-Hermitian parts. Completeness of the $H_a$ resolves the components. The factorials are one by separate linearity in each link.

Between different squares the only possible shared derivative is the order-one insertion on $e$. Its summed inner product for $j\ne k$ is $`N\mathrm{ReTr}(A_j^* A_k)`$ by the polarized version of the same calculation. Thus after multiplication by $\beta/N$ the four diagonal costs in (21) are bounded in total by

```math
 4\sum_{k=1}^4\binom4k (2/\beta)^{k-1}
 =4\cdot 5.368 .
```

After the square bound in (21), each of the twelve ordered cross terms contributes exactly the mean real normalized trace of a six-link loop, from two detours with common endpoints. In fact the combined prefactor $\beta/(Nt)$ is $1/N^2$.

For completeness let $w_6$ be the latter mean for any one of these loops. Use the six cyclic prefix derivatives on its distinct edges and average their forces as $V_6$. The three links within each detour give three pairs sharing a square. Between the two detours there are two additional pairs at the endpoints when their transverse directions are perpendicular, and none for opposite directions. The outer parallel steps share no square, also when $L=5$. Equivalently the detours are along $d,e,-d$ and $d',e,-d'$ with $d,d'$ distinct signed transverse unit steps. For opposite $d,d'$ the two outer parallel steps are separated by distance two, and for perpendicular $d,d'$ by a diagonal. Using absolute bounds on each common face in (11) gives

```math
 \beta\mathbb E\mathrm{tr}V_6^2\le(6\cdot6+2\cdot8)/36=52/36 .
```

The test with the imaginary part of that six-link word, using its cyclic prefixes, has expected normalized divergence $w_6$. Its expected normalized squared norm is at most $1-w_6^2$ by Cauchy–Schwarz on the real part. Hence $`w_6^2\le(10\cdot52/36)(1-w_6^2)`$ and $`w_6\le\sqrt{130/139}<0.968`$. This argument uses exact finite-rank expectations only.

Consequently $`[W,W]\le(N/\beta)(A_0+4\cdot5.368+12\cdot0.968)=(N/\beta)(A_0+33.088)`$. Cauchy–Schwarz with (19) and (20) gives the last inequality of (18).

### 8.4 An additional test on the empirical eigenvalue variance

Temporarily return to a deterministic admissible sequence as in section 7, extracting a subsequence so the central empirical law converges. In this paragraph $x,y$ and $f_x=\langle S^2\rangle$ denote limits of **configuration** statistics, not expectations. Put $h=1-x^2$, $v=\mathrm{Var}(C)=h-f_x$. All nearby real normalized traces have upper limit at most $0.9757$, so the grouped terms in the proof of (13) give

```math
 \limsup\beta^2\mathrm{tr}V^2\le \beta g(0.9757)<20.04 .
```

Take the further test $SC=\mathrm{Im}(P^2)/2$ in (11). Its normalized divergence at a central edge is

```math
 \tfrac12\big(\mathrm{Re}\mathrm{tr}P^2
                  +\mathrm{Re}((\mathrm{tr}P)^2)\big)
              = (1-2 f_x+x^2-y^2)/2 .
```

Indeed the derivative of $P^2$ inserts the generator in the two distinct positions, giving the two terms by completeness. Use the limiting linear identities for $S$ and $SC$, with $y=0$. Pair $\beta V$ with $S(1+3(C-xI))$. The limiting pairing is $x+3(v-h/2)$, at least $`x-3h/2>0`$. Here $x$ is a scalar coefficient applied **after** evaluating the two identities.

Now $\langle S^2(C-x)\rangle=-\langle(C+x)(C-x)^2\rangle\le-(0.73+0.949)v$ and $\langle S^2(C-x)^2\rangle\le(1-0.73^2)v$. The squared norm of the test is therefore at most $f_x-\eta v$ with $\eta=5.86$, since $`6(0.73+0.949)-9(1-0.73^2)>5.86`$. Cauchy–Schwarz gives

```math
 (1+\eta) f_x\ \ge\ \eta(1-x^2)+
       \frac{[x-1.5(1-x^2)]^2}{20.04}.                          \tag{22}
```

For the passage back to expectation, the negative part of the difference in (22) converges to zero in probability, uniformly in the side. Indeed a violation by any fixed amount would yield an admissible counterexample by the same finite-list selection as in section 7. All statistics are bounded. On any weak limit of their laws, (22) holds almost surely with $`x\in[l,b_*]=[0.949,0.9757]`$. Hence $`\mathbb E x^2\le(l+b_*)u-l b_*`$. Jensen applied to $`[x-1.5(1-x^2)]^2`$, convex on this interval since the inner function is positive and convex, gives for the subsequential **mean** limits of section 8

```math
 q\le Q(u)=u-\frac{10}{1+\eta}
 \left\{\eta[1-(l+b_*)u+l b_*]
       +\frac{[u-1.5(1-u^2)]^2}{20.04}\right\}.                 \tag{23}
```

The variance of cosines within a spectrum and the variance of the trace across configurations enter separately. No concentration about a single unknown value of $x$ was assumed.

### 8.5 Elimination

Pass to any subsequential limit of the expectations as $N\to\infty$ with $L\ge5$ arbitrary. All quantities in (18) are bounded. Extract further subsequences as needed. Suppose $l\le u\le U=0.9662$. Then $`0\le q\le Q(u)\le Q(U)<0.34528`$. In fact $`Q'>16`$ throughout $[l,U]$ since the derivative of the squared polynomial in (23) is bounded above by 8. Write $R=0.316$. If $r\ge R$, nonnegativity of $A_0,q-r$ and (18) imply

```math
 R^2\le(4U-2R)(0.34528-R),
```

false by direct substitution. Therefore $`r<R`$. The expression

```math
 (4u-r)^2-Q(u)(33.088+4u-2r)
```

is strictly decreasing in $r$ for $r\le R$ on this range. At $r=R$ it is decreasing in $u$ where $Q(u)\ge0$, since $`Q'>16`$. Its lower bound at $U,R$ is greater than $0.05$, contradicting (18). This excludes every such limiting mean. Taking the side at each rank large enough to approximate any proposed accumulation value within $1/N$ proves (2). The expectation argument has not been applied after conditioning on an individual spectrum.


## 9. Relation to earlier work and remaining problem

The numerical midpoint in (2) is a convenient center of the certified interval. It is **not** a prediction for the limiting value. A width tending to zero is still needed. The local trace identities here hold on typical configurations, which need not be translation invariant. These inequalities do not show that all solutions of the limiting constraints give the same plaquette.

* The target and conventions are those of [Physics Commons, problem PC-141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-141), [YM-C10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C10/), in the [roadmap data](https://openrsi.foundation/openrsi-physics/data/yangmills.json) dated 19 December 2026. For the catalogue see Y. Chen, Y. Ma, S. Liang, B. Liu, Y. Feng and Physics Commons Contributors, [Physics Commons, Zenodo](https://doi.org/10.5281/zenodo.25305117).
* [Chatterjee, arXiv:1502.07719](https://arxiv.org/pdf/1502.07719) treats strongly coupled $SO(N)$. [Nissim, arXiv:2510.22788](https://arxiv.org/pdf/2510.22788), Theorems 1.1 and 1.5, gives the $U(N)$ strong-coupling comparison. We use no strong-coupling expansion. [Shen, Smith and Zhu, arXiv:2202.00880](https://arxiv.org/pdf/2202.00880) gives finite-rank master loop equations. The particular derivatives and their probability estimates used here are derived in section 5.
* [Kazakov and Zheng, arXiv:2203.11360](https://arxiv.org/pdf/2203.11360), equation (1) and the discussion of factorization after (4), use both plaquette orientations, giving $\lambda=2/\beta=0.2$ here. Equations (11)–(12) retain the actual trace products through the rank limit. See also [their finite-rank bootstrap](https://arxiv.org/pdf/2404.16925). [Bonanno et al., arXiv:2607.07176](https://arxiv.org/abs/2607.07176) is numerical context only. No simulated data or solver tolerances enter the bounds.
* The accepted PC-141 results [#693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) and [#1760](https://github.com/OpenRSI-Foundation/physics-commons/issues/1760) address other criteria and coupling regimes. The transported frame construction and periodic transfer approach in [#4309](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309) and [#4325](https://github.com/OpenRSI-Foundation/physics-commons/issues/4325) are important antecedents. See the [first pinned argument](https://github.com/DTitovAI/physics-commons-research/blob/41d8d4b0aebd4da886b693c599a63ddd8a18ab7f/pc-141-ym-c11/plaquette.md) and the [second pinned argument](https://github.com/DTitovAI/physics-commons-research/blob/f859abe43d6ece0d8308c9e23e08af5c367db674/pc-141-ym-c11-sector/proof.md). Those submissions concern $SU(3)$ at fixed coupling. The argument here uses the full $U(N)$ generator contraction and traces at growing rank.
* The polynomial commutator in [#4258](https://github.com/OpenRSI-Foundation/physics-commons/issues/4258) and its use on periodic cuts in the earlier [YM-C5 work, #4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684), are related to (21). The application here pairs the adjoint polynomial with a derivative, retaining the mixed term in (20), and uses site reflection at the same link. For the classical background see [Osterwalder and Seiler, Annals of Physics 110 (1978)](https://www.sciencedirect.com/science/article/abs/pii/0003491678900398) and [Lüscher, CMP 54 (1977)](https://link.springer.com/article/10.1007/BF01614090). The required positivity arguments are included above.

The finite verifier accompanies a proof for expert review. It checks arithmetic, geometric counts and algebraic examples. It cannot certify the limiting and measure-theoretic arguments. No literature priority claim is made.

