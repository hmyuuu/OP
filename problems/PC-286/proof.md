# Robust inner-product routing up to the optimal cloning error

## Result and scope

For independent uniform $x,y\in\mathbb F_2^n$, put

```math
 f_n(x,y)=\sum_{j=1}^n x_j y_j\bmod 2,\qquad H_{xy}=(-1)^{f_n(x,y)} .
```

Write $\mathbb E$ for averaging over these inputs. All dimensions are finite and may depend arbitrarily on $n$. Logs are binary except for $\ln$. The diamond norm is **unhalved**.

**Theorem.** Fix the routed dimension $r\ge2$. Alice initially holds the input, and the parties share any state $\omega_{LR}$ independent of the inputs. They use arbitrary local channels depending on their respective inputs, one simultaneous exchange of arbitrary quantum messages, and arbitrary local decoding channels that may know both inputs. Alice is designated on zeros and Bob on ones. Let $p_{xy}$ be the probability that the designated output passes the maximally entangled state test with an untouched reference. For each fixed $`g>0`$,

```math
 \mathbb E p_{xy}\ \ge\ \frac{1+1/r}{2}+g
 \quad\Longrightarrow\quad
 \log\min(\dim L,\dim R)\ \ge\ E_F(\omega)\ \ge\ c_{r,g}\sqrt n-C_{r,g},
 \tag{1}
```

where $`c_{r,g}>0`$ and $E_F$ is the infimum of the average entropy of one share over pure-state decompositions. The first inequality follows by bounding each pure-state entropy by the log of the smaller dimension.

Consequently, **every fixed mean diamond error $`\varepsilon<1-1/r`$** gives this lower bound. For a Bell input, the probability deficit of its rank-one test is at most half the trace norm error, hence at most half the diamond error. Take $g=(1-1/r-\varepsilon)/2$. In particular $r=2$, with any fixed worst-case error below $1/2$ on both classes, answers [Physics Commons PC-286](https://openrsi.foundation/openrsi-physics/commons/p/PC-000286/) and [IQOQI Problem 48](https://oqp.iqoqi.oeaw.ac.at/large-lower-bounds-for-the-entanglement-cost-of-f-routing/). The cutoff is exact. At and above it, zero shared entanglement suffices for every function.

### What this adds

The requested polynomial growth at small error was already obtained in [Bogner, Hexagon 2612.02818v1, Theorem 1](https://hexagonmath.org/2612.02818v1) on December 16, 2026, for mean diamond error $0.1$. This source postdates the open-status check cited on the Commons page. Its **Lemma 2** on information about a bit is the key earlier result used here. The argument in Sections 1–4 extends that lower bound through the entire interval below the cloning cutoff. In particular it gives the unrestricted bound at qubit error $0.49$. The main step is a uniform approximation of **optimal** recovery by finitely many binary Holevo information values. In the earlier proof the correlation estimate uses a binary entropy loss. Here the correlation gap comes directly from monogamy of Bell overlap.

The appendix reconstructs the needed rank version of Bogner's lemma. Its one deep external mathematical input is the planar tensor theorem stated in Appendix B, with a precise source. Readers using Bogner's Lemma 2 directly can omit the appendix. We use finite-dimensional linear algebra, the spectral theorem, Schatten Hölder, and scalar polynomial approximation. We write $`\|X\|_p=(\mathrm{Tr}|X|^p)^{1/p}`$ and $`\|X\|_\infty`$ for the operator norm. The accompanying verifier checks finite identities. The asymptotic proof is mathematical and has not been formally verified.

## 1. The recovering party as a statistical test

Let $A$ be an $r$-dimensional reference, $\Phi$ the projector onto $r^{-1/2}\sum_i |ii\rangle$, and $B$ any system. For a positive matrix $X$ on $A B$ define

```math
 F(X)=\max_{\mathcal D:B\to\mathbb C^r}
       \mathrm{Tr}\,\Phi\,(\mathrm{id}\otimes\mathcal D)(X)
 =\max_{W\ge0,\ \mathrm{Tr}_A W=I_B/r}\mathrm{Tr}\,XW .
 \tag{2}
```

Indeed $`W=(\mathrm{id}\otimes\mathcal D^*)(\Phi)`$. Conversely a positive $W$ gives the completely positive map with Choi matrix $rW$ by reshaping its rank-one summands into Kraus matrices. The trace constraint makes this map unital, so its adjoint is a channel. In particular $W\le I$ by positivity and unitality. This is the recovery interpretation of [conditional min-entropy](https://arxiv.org/abs/0807.1338). The score is homogeneous, is 1-Lipschitz in trace norm, and adds on direct sums on $B$. For additivity, compress a feasible $W$ to the diagonal blocks, or assemble blockwise optimizers.

Run the protocol on half of $\Phi$. Before decoding let $B=UV$ be Bob's registers, where $U$ came from Alice and $V$ stayed with Bob. The reduced state has the form

```math
 \rho_{xy}=(\mathcal A_x\otimes\mathcal B_y)(\omega),\qquad
 \mathcal A_x:L\to AU,\qquad \mathcal B_y:R\to V,
 \qquad (\rho_{xy})_A=I/r .
 \tag{3}
```

Here $\mathcal A_x$ prepares the test input locally, applies Alice's first channel and traces out her retained system. It leaves the reference untouched. Bob's first channel is reduced by tracing out his message.

On ones $`F(\rho_{xy})\ge p_{xy}`$. On zeros apply Alice's actual decoder and Bob's maximizing decoder simultaneously. The sum of the Bell projectors on reference–Alice and reference–Bob has norm $1+1/r$. Indeed the two isometries inserting the Bell vector have cross Gram matrix $I/r$ with the free output spaces identified. The Gram matrix of the concatenated isometries thus has extreme eigenvalues $1\pm1/r$, and its nonzero spectrum equals that of the sum of projectors. Hence on zeros $`F(\rho_{xy})\le1+1/r-p_{xy}`$. Writing $b=(1+1/r)/2$, we have the pointwise inequality

```math
 -H_{xy}\big(F(\rho_{xy})-b\big)\ \ge\ p_{xy}-b .
 \tag{4}
```

**Attainment at the cutoff.** Alice applies the [symmetric cloning channel](https://doi.org/10.1103/PhysRevA.58.1827)

```math
 X\longmapsto \frac{2}{r+1}\,P_{\mathrm{sym}}(X\otimes I)P_{\mathrm{sym}},
 \qquad P_{\mathrm{sym}}=(I+\mathrm{Swap})/2,
```

keeps one output and sends the other. Expansion gives each marginal as

```math
 X\longmapsto \frac{(r+2)X+(\mathrm{Tr}\,X)I}{2(r+1)} .
```

This also proves trace preservation. Complete depolarization is the uniform average of the $r^2$ conjugations by powers of the cyclic shift and the diagonal clock with consecutive $r$-th roots of unity. Its diamond distance to the identity is $2(1-1/r^2)$ by the triangle inequality on the nonidentity terms and equality on $\Phi$, since those unitaries have zero trace. Multiplying by $`r/[2(r+1)]`$ gives $1-1/r$, and the Bell success is $b$.

## 2. Passing from recovery to information

Write $`S(X)=-\mathrm{Tr}\,X\log X`$ for the entropy of a state. For two channels $`D_0,D_1`$ on the reference with a common output space, put $`\tau_i=(D_i\otimes\mathrm{id}_B)(\rho)`$ and

```math
 J_{D_0,D_1}(\rho)
 =S((\tau_0+\tau_1)/2)-\tfrac12 S(\tau_0)-\tfrac12 S(\tau_1).
```

This is information about a fair bit. It lies in $[0,1]$ by the entropy bounds for mixing.

**Approximation lemma.** Given $r$ and $`\eta>0`$, there is a finite real linear combination

```math
 \left|F(\rho)-c_0-\sum_{\ell=1}^{h}c_\ell J_{D_{\ell,0},D_{\ell,1}}(\rho)\right|\le\eta
 \tag{5}
```

for all states with $\rho_A=I/r$. The coefficients and channels are independent of the dimension of $B$ and of the state. Sections 3 and 4 prove this lemma.

**Information lemma** (rank consequence of [Bogner, Lemma 2](https://hexagonmath.org/pdf/2612.02818v1)). For a pure shared state of Schmidt rank $d$, two local channels depending on $x,s$ and $y,s$ respectively produce a joint state for each fair bit $s$. Let $J_{xy}$ be the binary information of those two states. For any fixed $`u>0`$,

```math
 |\mathbb E H_{xy}J_{xy}|\ge u
 \quad\Longrightarrow\quad 1+\log d\ge c_u\sqrt n
 \tag{6}
```

with no restriction on either output dimension. The appendix supplies a proof.

**Deduction of (1).** First suppose a pure resource achieves mean success at least $b+g/4$. Insert (5) with $\eta=g/16$ into (4). Since $\mathbb E H=2^{-n}$, for all sufficiently large $n$ the constant term contributes at most $g/16$ in absolute value. Some probe therefore satisfies (6) with
$`u=g/[8(1+\sum_{\ell}|c_\ell|)]`$. Each probe is allowed in (6) by composing Alice's channel in (3) with $D_{\ell,s}$ on $A$. This is an auxiliary state preparation for evaluating the information, with no changes to the actual routing protocol. Thus $1+\log d=\Omega_{r,g}(\sqrt n)$.

Now fix any pure-state decomposition of the original mixed state, keeping the given protocol fixed. Mean success is affine in that state. Components of mean success at least $b+g/2$ have total weight at least $g/2$, since the remainder contribute at most $b+g/2$ per unit weight and all scores are at most one. For such a component of entropy $E$, retain the Schmidt probabilities $`\lambda>0`$ with $-\log\lambda\le E/\xi$, where $\xi=(g/4)^2$. The omitted mass is at most $\xi$ by Markov's inequality (at $E=0$ nothing is omitted). Renormalization gives rank at most $2^{E/\xi}$ and trace distance, half the trace norm, at most $\sqrt\xi$ by the pure-state overlap formula. Consequently the truncated component has mean success at least $b+g/4$. The rank bound just proved gives $E\ge\xi(c_{r,g}'\sqrt n-1)$ for each good component. Average, take the infimum, and enlarge the additive constant for the finitely many small $n$. This proves (1) subject to the lemmas.


## 3. Reducing optimal recovery to integrated traces

The issue is uniformity in $B$. First approximate (2) at bounded operator norm with error proportional to the dimension. Then integrate over ranges of the marginal spectrum to turn this into an absolute error.

### 3.1. A polynomial at bounded norm

Fix $`M>0`$ and $`\zeta>0`$. For $0\le X\le MI$ on $\mathbb C^r\otimes\mathbb C^m$ there is a scalar expression $P(X)$, a finite linear combination of traces of **nonempty words** in the $m\times m$ blocks $X_{ij}$, with

```math
 |F(X)-P(X)|\le\zeta m .
 \tag{7}
```

The same expression works for all $m$.

To prove this, maximize on $0\le W\le I$ the concave quadratic

```math
 G(W)=\mathrm{Tr}\,XW-\kappa\|T-I/r\|_2^2,\qquad T=\mathrm{Tr}_A W ,
```

where $`\|\cdot\|_2`$ denotes Frobenius norm. This maximum is at least $F(X)$. Put $D=\max(I,rT)^{-1/2}$ by spectral calculus, and contract $W$ on both sides by $I_A\otimes D$ to get $W'$. Its partial trace is at most $I/r$. Adding $(I_A/r)\otimes(I/r-DTD)$ makes it feasible and can only increase the score. By splitting the change into left and right multiplication,

```math
 \|W-W'\|_1\le2r\|I-D\|_1\le2r^2\|T-I/r\|_1 .
```

The second inequality uses $1-v^{-1/2}\le v-1$ for $v\ge1$. Thus with $`e=\|T-I/r\|_2`$,

```math
 G(W)\le F(X)+2Mr^2\sqrt m\,e-\kappa e^2
 \le F(X)+M^2r^4m/\kappa .
```

Choose $\kappa$ so the excess is at most $\zeta m/3$.

Starting with $W_0=0$, iterate

```math
 W_{j+1}=\mathrm{clip}_{[0,1]}\left(W_j+
 \frac{X-2\kappa I_A\otimes(\mathrm{Tr}_A W_j-I/r)}{L_0}\right),
 \qquad L_0=2\kappa r .
```

The gradient is $L_0$-Lipschitz in Frobenius norm because partial trace has norm $\sqrt r$ and tensoring with $I_A$ has the same norm. Spectral clipping is Euclidean projection onto the positive contractions, as seen by diagonalizing its argument and dropping off-diagonal entries of the candidate. If $`W_*`$ maximizes $G$, concavity, the quadratic lower Taylor bound and the projection inequality give

```math
 G(W_*)-G(W_{j+1})
 \le \tfrac{L_0}{2}(\|W_*-W_j\|_2^2-\|W_*-W_{j+1}\|_2^2).
```

Indeed, bound the left by
\(\langle\nabla G(W_j),W_*-W_{j+1}\rangle+
 L_0\|W_{j+1}-W_j\|_2^2/2\), and in that inner product replace the gradient by $`L_0(W_{j+1}-W_j)`$ for an upper bound. Averaging the first $N$ objective values after updates loses at most $L_0rm/(2N)$. Choose $N$ so this is at most $\zeta m/3$.

Use one scalar Bernstein polynomial for every clipping. Write

```math
 H_0=M+2\kappa(2r+1/r),\qquad R_0=2+H_0/L_0,\qquad
 \delta_0=\min(1,\zeta/(3NrH_0)).
```

On $`[-R_0,R_0]`$ the degree $a$ Bernstein approximation to the clip has error at most $R_0/\sqrt a$. Indeed at $`z=2R_0p-R_0`$ this polynomial is the expectation of the clip at $`2R_0 Z/a-R_0`$ for $Z$ binomial with parameters $a,p$. Use the scalar Lipschitz constant one and the variance of $Z$. Take $`a\ge(R_0/\delta_0)^2`$. By diagonalization the error is at most $\delta_0$ in operator norm on Hermitian arguments of norm at most $R_0$. The approximate iterates therefore have norm at most 2 by induction, since on that ball the gradient has operator norm at most $H_0$ and the pre-clipping argument has norm at most $R_0$.

In Frobenius norm the linear part of the pre-clipping update is the orthogonal projection $`Y\mapsto Y-I_A\otimes\mathrm{Tr}_A(Y)/r`$, and the exact clipping projection is nonexpansive (add the two projection inequalities for two inputs). Thus the Frobenius error at step $j$ is at most $j\delta_0\sqrt{rm}$. Since the gradient on the iterate ball has Frobenius norm at most $H_0\sqrt{rm}$, the averaged objective changes by at most $`NrH_0\delta_0 m\le\zeta m/3`$. Apply the whole construction at half the requested tolerance and subtract its value at zero, using $F(0)=0$. Block multiplication and partial trace only multiply and add blocks, so expansion gives (7), without a constant word.

### 3.2. A pinching estimate

We will use the same elementary estimate twice. Write a unit vector as
$`\sum_i |i\rangle\sum_{a,c} M_i(a,c)|a\rangle|c\rangle`$.
Suppose $`M_iM_i^*\le b_i\alpha`$ and $`M_i^*M_i\le b_i\beta`$ for density matrices $\alpha,\beta$, with $`K=\sum_i b_i\ge1`$. Express the matrices in eigenbases of $\alpha,\beta$ (using the conjugate basis on the column register). Under probabilities $`\sum_i|M_i(a,c)|^2`$, let $`l_a,d_c`$ denote the corresponding eigenvalues. Only positive ones matter. For $v\ge0$,

```math
 \Pr\{|\log l_a-\log d_c|\ge v\}\le 2K\,2^{-v}.
 \tag{8}
```

For fixed $c$, project to rows with $`l_a\le2^{-v}d_c`$. The squared operator norm of the projected $M_i$ is at most $`b_i2^{-v}d_c`$, which bounds the squared length of that projected column. Sum over $c,i$, then apply the same argument to the adjoints in the other direction.

Partition the logs into intervals of length $w$ using a uniformly random real offset in $`[0,w)`$. The expected probability $p$ of the two labels landing in different intervals is at most

```math
 \mathbb E_{\mathrm{offset}}p\le (\log(2K)+1/\ln 2)/w
 \tag{9}
```

by integrating (8) capped at one. After discarding the column register, pinching the row register between those intervals changes the state in trace norm by at most $2\sqrt{2p}$. Indeed coherently copy the interval from the row or from the column to a fresh register. The two unit vectors have inner product $1-p$. Discarding the copy and column in the first case implements pinching and in the second leaves the original marginal. Trace norm contracts under this operation. This argument also works with any untouched purifying registers included in the first index $i$.

### 3.3. Integrating the polynomial

Let $\sigma=\mathrm{Tr}_A\rho$, and work on its support. Purify $\rho$ as in Section 3.2 with first index the $r$ reference labels, rows on $B$, and columns on the purifying register. Take $`\alpha=\sigma,\ \beta=\sum_i M_i^*M_i,\ b_i=1`$, so $K=r$. Choose $w$ large enough, depending only on $r$ and the desired accuracy. Equations (8)–(9), Jensen's inequality and the Lipschitz bound for $F$ allow replacing $F(\rho)$ by the offset average of the pinched score to arbitrarily small absolute error.

Put $L=2^w$, $`P_t=1_{[t,Lt)}(\sigma)`$, $`m_t=\mathrm{rank}\,P_t`$, and $`X_t=(I\otimes P_t)\rho(I\otimes P_t)/t`$ restricted to the selected subspace. Additivity and homogeneity in (2) give the exact offset average

```math
 \frac1{\ln L}\int_0^\infty F(X_t)\,dt .
 \tag{10}
```

Indeed the lower endpoints $t=2^{s+jw}$ have measure $dt/(t\ln L)$ after summing over $j$ and averaging $s$. The factor $t$ in each block's score cancels this denominator. We have $\rho\le r I_A\otimes\sigma$, since the quadratic form of a positive block matrix on $`(v_i)_i`$ is at most $`r\sum_i\langle v_i,\rho_{ii}v_i\rangle`$ by Cauchy–Schwarz, and $\rho_{ii}\le\sigma$. Hence $`\|X_t\|_\infty\le rL`$ and $`\int m_t\,dt=1-1/L`$ by summing over eigenvalues. Applying (7) in (10) costs at most $\zeta(1-1/L)/\ln L$.

Each trace word of length $k$ now contributes, up to a scalar, an integral of the form

```math
 \int_0^\infty \mathrm{Tr}\prod_{j=1}^k [C_j h(\sigma/t)]\,dt,\qquad
 C_j=\sigma^{-1/2}B_j\sigma^{-1/2},\quad B_j=\rho_{u_jv_j},
 \qquad h(z)=z\,1_{[1,L)}(z).
 \tag{11}
```

This follows by cycling the square roots of $\sigma$ and using $`P_t^2=P_t`$. Each $C_j$ is a contraction by positivity of the two-by-two block minors and $\rho_{ii}\le\sigma$. At length one (11) is $`(\ln L)\mathrm{Tr}\,B_1`$, fixed by $\rho_A=I/r$.

For $k\ge2$, the integral with individual factors $h_j$ in place of $h$ is bounded in absolute value by

```math
 \prod_{j=1}^k \|h_j\|_{L^k((0,\infty),\,dz/z^2)} .
 \tag{12}
```

Apply Schatten Hölder, then scalar Hölder in $t$, and use
\(\int\mathrm{Tr}\,|h_j(\sigma/t)|^k\,dt
=(\mathrm{Tr}\,\sigma)\int |h_j(z)|^k dz/z^2\).
The trace normalization is essential here.

In this norm $h$ is approximable by finite linear combinations of $z/(z+a)$, $`a>0`$. In the variable $v=z/(1+z)$ the measure becomes $dv/v^2$. Smooth the two jumps of $h$ in arbitrarily small intervals away from the endpoints, divide by $v$, and approximate the resulting continuous function on $[0,1]$ by polynomials. Multiplying back by $v$ is valid since $`\int_0^1v^{k-2}\,dv<\infty`$. The polynomials times $v$ are spanned by $v(1-v)^j$, which are $(-1)^j/j!$ times the $j$-th derivatives at $a=1$ of $z/(z+a)$. Finite differences converge in the stated norm, since for $a$ near 1 all the needed derivatives are bounded by constants times $v$.

Telescope one factor at a time using (12). After restoring the $B_j$ and cycling, only finitely many integrals of the following form are needed to any prescribed accuracy,

```math
 \mathcal I=\int_0^\infty \mathrm{Tr}\prod_{j=1}^k
       [(\sigma/a_j+tI_B)^{-1} B_j]\,dt,\qquad a_j>0 .
 \tag{13}
```

The scalar $`\prod_j a_j^{-1}`$ from $`(\sigma+a_j tI_B)^{-1}`$ has been absorbed into the coefficients, and the $a_j$ have been cyclically relabeled. The approximation errors above were uniform in $B$.


## 4. Extracting a cyclic integral from binary information

This step works with arbitrary noncommuting blocks, including a directed cycle of length two. Let $E_{ij}$ denote matrix units on $\mathbb C^k$, with indices cyclic. Use independent phases $z_j$ uniform on $`\{1,i,-1,-i\}`$, and set

```math
 D=\mathrm{diag}(\sigma/a_j)_{j=1}^k,\quad T=\sum_j 1/a_j,\qquad
 K_z=\sum_j\left(z_j E_{j,j+1}\otimes B_j+
                   \bar z_j E_{j+1,j}\otimes B_j^*\right).
```

Both $D/T$ and $(D+sK_z)/T$ for sufficiently small real $s$ are outputs of channels on the **reference alone**, tensored with the identity on $B$. Explicitly on an input $Y$ the second channel gives

```math
 \frac1T\left[(\mathrm{Tr}\,Y)\mathrm{diag}(1/a_j)+s\sum_j
  (z_j E_{j,j+1}Y_{u_jv_j}+\bar z_j E_{j+1,j}Y_{v_ju_j})\right].
 \tag{14}
```

It is trace preserving. At $s=0$ its unnormalized Choi matrix before division by $T$ is $`I_r\otimes\mathrm{diag}(1/a_j)`$. Conjugating the perturbation by the inverse square root of this matrix gives a Hermitian matrix of norm at most $`C=2\sum_j\sqrt{a_ja_{j+1}}`$, by the triangle inequality on matrix units. This proves complete positivity when $`|s|C<1`$. The same bound gives $-CD\le K_z\le CD$ on the output, even with the side system. We write $J_z(s)$ for the binary information between the zero and $s$ channels.

Here is the dimension-independent Taylor estimate. Put $`V(s)=\mathrm{Tr}(D+sK_z)\ln(D+sK_z)`$, with the support convention from Section 3. Its linear coefficient is zero because the perturbation has zero diagonal blocks. For $p\ge2$ its coefficient at order $p$ is

```math
 v_p=\frac{(-1)^p}{p}
       \int_0^\infty \mathrm{Tr}\left[((D+tI)^{-1}K_z)^p\right]dt .
 \tag{15}
```

Indeed $`V'(s)=\mathrm{Tr}\,K_z(I+\ln(D+sK_z))`$, by differentiating a trace of a scalar matrix function (equivalently use polynomial approximation of its derivative on a positive spectral interval). Subtract the value at zero, apply
$`\ln X=\int_0^\infty((1+t)^{-1}I-(X+tI)^{-1})\,dt`$
and expand the resolvent in powers of $s$. For justification let $`U_t=(D+tI)^{-1/2}K_z(D+tI)^{-1/2}`$. We have $`\|U_t\|_\infty\le C`$ and

```math
 \int_0^\infty \mathrm{Tr}\,U_t^2\,dt
 \le C^2\int_0^\infty\mathrm{Tr}\,[D(D+tI)^{-1}]^2\,dt=C^2 T .
```

For the inequality, sandwich $D^{-1/2}K_zD^{-1/2}$ between the two square roots of $D(D+tI)^{-1}$ and use Schatten Hölder with exponents $4,\infty,4$. The integral is scalar on each eigenvalue. This gives $|v_p|\le C^pT/p$, absolute integrability of the expansion for $`|s|C<1`$, and (15) after integration in $s$.

Now

```math
 J_z(s)=\frac{(V(0)+V(s))/2-V(s/2)}{T\ln 2}.
```

Thus the coefficient of $s^p$ is $(1/2-2^{-p})v_p/(T\ln 2)$. Average against $`\overline{z_1\cdots z_k}`$. Every phase must have net exponent $1\bmod 4$ in a surviving term. Below degree $k$ this is impossible. At degree $k$ each forward edge occurs once, including when the two edges face opposite ways at $k=2$. Matrix-unit multiplication forces cyclic order, with exactly $k$ starting points. By cyclicity of trace these terms all give (13). Consequently

```math
 \lim_{s\downarrow0}s^{-k}\mathbb E_z\left[
          \overline{z_1\cdots z_k}\,J_z(s)\right]
 =\frac{(-1)^k(1/2-2^{-k})}{T\ln 2}\,\mathcal I .
 \tag{16}
```

In absolute value the tail after division by $s^k$ is bounded by $`C^{k+1}|s|/[(1-C|s|)\ln 2]`$. The limit is therefore uniform in both the state and its dimension. A sufficiently small **fixed** $s$ suffices for each integral. Taking real and imaginary parts of the finite phase averages gives real combinations of the information values. The final score is real, so one takes the real part of the combined expression.

To specify the order of choices in (5), allot $\eta/4$ each to the pinching, bounded-norm approximation, rational-function approximation, and extraction. After fixing $w$, choose $\zeta$ using (10). After fixing the polynomial there are finitely many terms, so the errors under (12) can be made small after multiplication by their coefficients. The same holds for (16) after fixing the rational approximations. No parameter depends on $n$, the protocol, or $\dim B$. This proves (5).


## Appendix A. Proof of the information lemma

This appendix and Appendix B give a derivation for the particular resource needed in (6), following [Bogner, Sections 3–5](https://hexagonmath.org/pdf/2612.02818v1). They concern prior results. The estimator and matrix version of the Walsh argument are due to that work.

### A.1. Balancing arbitrary messages

Start with the two sender channels on a pure shared state of Schmidt rank $d$, with probabilities $\lambda_i$. Fix Alice's input $x$ and dilate her channels for the two bits to isometries into a common output and environment, padding if needed. Write the image of Schmidt vector $i$ as a matrix $N_{si}$ with output rows and environment columns. Put

```math
 \alpha=(2d)^{-1}\sum_{s,i}N_{si}N_{si}^*,\qquad
 \beta=(2d)^{-1}\sum_{s,i}N_{si}^*N_{si}.
```

For each $s$, apply (8) to $`M_i=\sqrt{\lambda_i}N_{si}`$ with the other Schmidt vectors as the untouched index. Here $`b_i=2d\lambda_i`$, $K=2d$. Partition **negative** logs into intervals $`[j,j+w)`$ with integer $w$ and uniform integer offset modulo $w$. The same proof of (9) applies with an extra $1/w$, since two numbers at distance $v$ are separated with probability at most $(v+1)/w$. Choose one offset for both secrets by bounding the sum of their errors by its expectation. Taking $w=O_u(1+\log d)$ sufficiently large makes the trace norm changes as small as desired in terms of $u$. This works for every $x$ with a common width. Repeat for Bob and use contractivity and the triangle inequality to add the two errors.

The information changes uniformly little under these perturbations. For completeness, entropy of a mixture lies between the average entropy and that average plus the Shannon entropy of its weights. The difference is the weighted sum of relative entropies to the mixture, nonnegative by scalar convexity of $t\ln t$ applied in the two eigenbases with squared overlap weights. Each term for weight $p$ is at most $-\log p$ by domination of that summand by the mixture and log monotonicity from the resolvent formula. Thus on a classical binary label $Z$ and quantum side information $B$, $S(ZB)-S(B)$ is in $[0,1]$, and mixing two such states with weights $p,1-p$ changes this conditional entropy from the weighted average by at most the binary entropy $h_2(p)$. For states $\gamma,\gamma'$ of this form at trace distance $`a>0`$, write $`\gamma-\gamma'=a(\nu_+-\nu_-)`$ by the positive and negative parts. The $\nu_\pm$ are still classical on $Z$. Compare the two mixtures giving $`(\gamma+a\nu_-)/(1+a)=(\gamma'+a\nu_+)/(1+a)`$. The conditional entropies differ by at most $a+2(1+a)h_2(a/(1+a))$. For a fair label its information is one minus the conditional entropy. We can therefore retain absolute correlation at least $u/2$.

In each pinched block $j$ on Alice's side, append a maximally mixed register of dimension $2^{J-j}$, with integer $J\ge0$ at least all occupied left endpoints for all $x$. This mapping is reversible on block diagonal states by dropping the register, with the block encoding chosen separately at each known $x$ but identical for both secrets. Equivalently the increase in entropy is the average of $J-j$ over blocks and cancels in the information. Since each occupied eigenvalue of $\alpha$ exceeds $2^{-j-w}$, the expanded space fits into dimension $D_U=2^{J+w}$ by summing its trace weights. Pad it to that dimension. The new channel on $I_d$ has operator norm at most $`2d\,2^w/D_U`$, because the old output was bounded by $2d\alpha$, which in the block is at most $`2d\,2^{-j}I`$. Do the same on Bob's side with dimension $D_V$. Their joint state is bounded by the tensor product of these two outputs on identities, by positivity.

For the resulting states $`\tau_0,\tau_1`$, use the two tables

```math
 P=\tfrac12(\tau_0\oplus\tau_1),\qquad
 Q=\tfrac12(\bar\tau\oplus\bar\tau),\qquad
 \bar\tau=(\tau_0+\tau_1)/2 ,
```

putting the extra binary register at Alice. Each entry has dimension $`D=2D_UD_V`$. Define separation rank $R(M)$ of a table of matrices by the least number of summands in $`M_{xy}=\sum_i A_i(x)\otimes B_i(y)`$, grouping both indices of each local matrix with its own input. Expanding the pure resource density in Schmidt coordinates gives at most $d^2$ terms per secret. By the norm bound and this expansion, for a positive integer $`b_0=O_u(1+\log d)`$ both tables obey

```math
 R(P),R(Q)\le 2^{b_0},\qquad
 D\|P_{xy}\|_\infty,\ D\|Q_{xy}\|_\infty\le 2^{b_0}.
 \tag{17}
```

Here $S(Q)-S(P)$ equals the modified information $J_{xy}$.

### A.2. An estimator with small average square root of singular values

On dimension $D$ write $\tau X=\mathrm{Tr}(X)/D$, and use the loss
$\mathcal L(X)=\tau |X|^{1/2}$, where $`|X|=(X^*X)^{1/2}`$.
This loss multiplies on tensor products, scales by $\sqrt{|c|}$ under multiplication by $c$, and is subadditive. For the last fact, the sum of the singular values capped at $v$ equals
$`\min_{X=J+F}\{v\,\mathrm{rank}(J)+\|F\|_1\}`$.
Truncating the singular value decomposition gives one direction. Restricting to the kernel of $J$ and using singular value interlacing gives the other. Add two decompositions and integrate with weight $dv/(4Dv^{3/2})$.

For a state $P$, write $T=DP$, $a(P)=\log D-S(P)=\tau T\log T$. If $`\|T\|_\infty\le2^m`$, take independent random product unitaries $W_{jl}$, each local factor a random diagonal sign followed by a uniform permutation. They satisfy $`\mathbb E WTW^*=(\tau T)I`$. Use the linear averages

```math
 A_j(T)=2^{-j}\sum_{l=1}^{2^j} W_{jl} T W_{jl}^*,\qquad
 Z(T)=mI-\sum_{j=0}^{m-1} A_j(T).
```

Then $\mathbb E\mathcal L(Z(T)-a(P)I)\le C_0$ for an absolute constant. To see this, split $`T=Q_j+R_j`$ at eigenvalue $2^j$, with $Q_j$ the low part including equality. The scalar $`m-\sum_j\tau Q_j=\sum_j\tau R_j`$ differs from $a(P)$ by at most 2. Each eigenvalue above one incurs at most its weight by rounding its logarithm up, and $-v\log v\le1$ below one. For the centered sum of the low parts, independence gives

```math
 \mathbb E\tau\left(\sum_j(A_j(Q_j)-(\tau Q_j)I)\right)^2
 \le\sum_j 2^{-j}\tau Q_j^2\le2 ,
```

since $\sum_{2^j\ge v}2^{-j}\le2/v$. Its expected loss is at most $2^{1/4}$ by power means. For the high parts subadditivity bounds the loss by
$`\sum_j 2^{j/2}\tau R_j^{1/2}\le (1-2^{-1/2})^{-1}\tau T`$,
by summing the geometric progression with $`2^j<v`$. This proves the estimate, for instance with $C_0=7$.

### A.3. Correlation becomes Walsh approximation

Let $`\mu=\mathbb E H_{xy}J_{xy}`$, $|\mu|\ge u/2$. Take independent uniform shifts $a,b$ and at $(x+a,y+b)$ interchange $P,Q$ if

```math
 q=H_{xy}H_{x+a,y+b}=(-1)^{x\cdot b+a\cdot y+a\cdot b}
```

is negative. For fixed shifts the selectors $(1\pm q)/2$ each have rank at most two. The resulting tables thus have separation rank at most $4\cdot 2^{b_0}$. Their entropy deficit difference is $qJ_{x+a,y+b}$, of expectation $\mu H_{xy}$ for each fixed pair.

Tensor $k$ independent shifted pairs separately to give $P',Q'$. Entropy adds, so $(a(P')-a(Q'))/k$ has mean absolute deviation from $\mu H_{xy}$ at most $1/\sqrt{k}$ by the variance bound. With $m=kb_0$, use the estimator on dimension $D^k$, with the same conjugations for all cells. The table

```math
 M=\frac{Z(D^k P')-Z(D^k Q')}{k\mu}
```

has expected mean loss from $H_{xy}I$ at most
$(k^{-1/4}+2C_0 k^{-1/2})/\sqrt{|\mu|}$.
Its separation rank is at most $`2\cdot 2^{kb_0}(4\cdot 2^{b_0})^k`$ since each conjugation is local and identities cancel. For the absolute $\delta$ of Appendix B choose a fixed $k=k(u)$ making this loss at most $\delta$, and freeze a realization with mean loss at most $\delta$. Appendix B implies $O_u(1+\log d)\ge\sqrt n/100$, proving (6).


## Appendix B. Matrix Walsh bound

For any product output dimension $D$ and $\delta=2^{-131072}$ we show

```math
 \mathbb E_{xy}\mathcal L(M_{xy}-H_{xy}I_D)\le\delta
 \quad\Longrightarrow\quad
 \log R(M)\ge\sqrt n/100 .
 \tag{18}
```

This is the matrix rigidity argument of [Bogner, Lemma 3](https://hexagonmath.org/pdf/2612.02818v1), building on [Kominers and Thaler](https://hexagonmath.org/2612.01917v1). We include the constants and dimension bookkeeping because letting the output dimension be unrestricted is essential.

**External planar tensor theorem.** We use the following form of [Arithmetic tensor geometry, Theorems 1.1, 5.8 and 8.3](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf). For complex tensors with indices placed at points of the Euclidean plane, let $\mathcal P$ be the supremum of the compatible whole-plane spectral values. An identity matrix with its two indices at different points is called a wire. A product $Y$ of wires has value $`c=\sum_e\ell_e\log d_e`$ for lengths $\ell_e$ and dimensions $d_e$. For $Z$ of the same format with absolute Frobenius cosine $`\gamma>0`$ with $Y$,

```math
 \mathcal P(Z)\ge c-p\log(\gamma^{-2}),
```

where $p$ is half the perimeter of the convex hull of the sites. The value cannot increase under linear maps on the indices at each individual site, is subadditive on tensor products, and is invariant under plane isometries. A sum of $N$ tensors at the same sites has value at most the largest value plus $p\log N$. In fact the sum is obtained by local maps from a direct sum, and each spectral functional before taking the supremum is $p$ times the log of a direct-sum additive, tensor-product multiplicative functional. Invariance follows by transporting whole-plane systems. Trivial factors can be omitted. Use value $-\infty$ for zero. Thus generating a tensor locally and carrying indices along wires gives upper bounds, even when maps at the sites have unbounded norm.

**A rectangle.** Set $w=1/\sqrt n$, and center a rectangle of height 1 and width $w$ at the origin. Put two copies of $x$ at the left corners, two copies of $y$ at the right, and the row and column indices of the two local matrix factors at their respective side midpoints. The tensor of $M$ is zero when copies disagree, and otherwise equals the indicated matrix entry. Denote the value at these sites by $\mathcal P_0$. Suppose $`\log R(M)<\sqrt n/100`$. Write $R_0=HI-M$. Send the summation index for the separation across a horizontal wire, and each midpoint's two labels out to the corresponding corners. Alternatively for $HI$ generate all four labels with their phase at the center and each matrix identity locally. Since $p=1+w\le2$, these operations give

```math
 \mathcal P_0(M)\le2n+1/100,\quad
 \mathcal P_0(HI)\le 2n\sqrt{1+w^2}\le2n+1,\quad
 \mathcal P_0(R_0)\le2n+3 .
 \tag{19}
```

**Tensor powers.** Use $t$ copies, $m=nt,\ q=t\log D$. In $`(M+R_0)^{\otimes t}=H_m I_{D^t}`$, with $H_m$ the $m$-bit Walsh sign matrix, keep the terms with at most $\alpha t$ occurrences of $R_0$, for $\alpha=2^{-13}$. Call their sum $P$. The binomial count is at most $2^{t h_2(\alpha)}$, by bounding each retained string's Bernoulli probability below by $2^{-t h_2(\alpha)}$. Using $h_2(\alpha)\le15\alpha$, the sum rule gives

```math
 \mathcal P_0(P)\le 2m+t(1/100+3\alpha+2h_2(\alpha))\le2m+t/50 .
```

The discarded sum has mean loss at most $4^t\delta^{\alpha t}\le 2^{-12t}$ by multiplicativity, independence of input blocks, and mean loss of $M$ at most $1+\delta$. In each cell $X,Y$ of this remainder keep singular values above $2^{-t}$ in $J$, leaving the rest in $F_0$. Then

```math
 H_m I_{D^t}=P+J+F_0,\qquad
 \sum_{X,Y}\mathrm{rank}\,J_{XY}\le 2^{2m+q-10t},\qquad
 \|(F_0)_{XY}\|_\infty\le2^{-t}.
 \tag{20}
```

Indeed each kept singular value contributes above $2^{-t/2-q}$ to its cell's loss.

**Moving the matrix indices.** Put the joint row and column at $(0,\pm B/2)$ with $B=100(1+\log D)$. Carrying the indices of $P$ out from both midpoints costs $q\sqrt{B^2+w^2}$ in total. Therefore

```math
 \mathcal P(P)\le 2m+t/50+q\sqrt{B^2+w^2}
 \le 2m+Bq+t/40 .
```

For $J$ collect the upper corner labels and row at $(0,1/4)$, and the lower labels and column at $(0,-1/4)$. Between these sites the matrix is block diagonal with blocks $J_{XY}$, so a rank factorization across a wire of length $1/2$ suffices. By (20),

```math
 \mathcal P(J)\le m\sqrt{1+4w^2}+(B-1/2)q+(2m+q-10t)/2
 \le 2m+Bq-3t.
```

Here $mw^2=t$. Adding these two tensors costs only $O(B)$ extra independently of $t$. This order of summation avoids multiplying $t h_2(\alpha)$ by a perimeter depending on $D$.

**Exchange.** Read the result as an operator from bottom to top. It differs by at most $2^{-t}$ in operator norm from the diagonal Walsh phase with an independent identity on the matrix wire. Apply normalized Walsh transforms at both right corners. On the ideal operator the right transition has amplitude

```math
 2^{-m}\sum_z(-1)^{(Y'+X+Y)\cdot z}=\mathbf 1_{\{Y'=Y+X\}} .
```

Stack three copies one unit apart, reflecting the middle one left to right. Contract adjacent corner pairs locally. The ideal action is
$(X,Y)\mapsto(X,X+Y)\mapsto(Y,X+Y)\mapsto(Y,X)$.
Use separate matrix indices for the three layers, extending operators by identity on unused spaces when estimating error. The error in operator norm is at most $(1+2^{-t})^3-1$, by expansion, so relative Frobenius error against the ideal unitary tends to zero. The sites stay fixed as $t$ grows with $n,D$ fixed.

The ideal tensor has two crossed wires of length $\sqrt{9+w^2}$ and three vertical wires of length $B$. Its approximation has value at least

```math
 2m\sqrt{9+w^2}+3Bq-o(1)
 \ge 6m+3Bq+2t/7-o(1)
```

by the cosine bound and $`\sqrt{9+w^2}+3<7`$. The construction costs at most $6m+3Bq+3t/40+O(B)$. Letting $t$ grow contradicts $`2/7>3/40`$, proving (18).

## Comparison and verification scope

The [non-local computation model](https://arxiv.org/abs/2505.23893) here charges the pre-shared resource alone. Neither local work nor the number of qubits in flight enters (1). The [rank method](https://doi.org/10.4230/LIPIcs.ITCS.2025.11) and [sign-rank bound](https://arxiv.org/abs/2609.24291) give strong bounds with a perfect input class. [Bogner's earlier two-sided result](https://arxiv.org/abs/2608.05775v4) was logarithmic. The [accepted Commons contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/7134) gives the qubit cloning cutoff for zero resources and polynomial bounds for restricted non-adaptive first rounds. The result here allows general adaptive instruments, mixed states, arbitrary ancillas and unrestricted recovery. No circuit uniformity assumption as in [computational bounds](https://arxiv.org/abs/2609.40278) enters the proof.

The exponent $1/2$ comes from the December information bound. The extension proved here concerns the error range and the recovery statistic. It leaves open a linear lower bound at fixed two-sided positive error. For qubits a superlinear lower bound in the stated cost model is impossible because [the universal exact protocol](https://arxiv.org/abs/2611.30947) uses $2n+2$ EPR pairs.

Run the accompanying verifier with Python 3. Its output records exact finite tests of the Bell and cloning identities, the polynomial and spectral estimates, the directed phase extraction and its normalization, and the Walsh construction. The negative controls deliberately change identities and must be rejected. None of these finite calculations substitutes for uniform approximation, the external tensor theorem, or the limiting argument in (18).

