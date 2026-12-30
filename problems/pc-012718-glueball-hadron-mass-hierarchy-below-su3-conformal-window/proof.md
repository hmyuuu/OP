# How narrow must a light singlet be?

## 1. Result and scope

**PC-12718 · Partial Result.** Take $H=M_\rho$ or $M_N$ as defined on the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012718/). Write a resonance pole as

$$
 s_p=(M-i\Gamma/2)^2,\qquad x=M^2,\quad r=M/H,\quad g=\Gamma/M.
$$

The question concerns $r$, including for broad states. We use $M=\Re\sqrt{s_p}$ throughout. The spin multiplicities of interest are $d_J=1,5$ for the scalar and tensor.

Here is a conditional restriction on a putative hierarchy. The assumptions are specified below. Work in the chiral theory first. Suppose that $r\to0$, $g$ stays bounded and the pole gives a scattering zero with two-pion projection probability $p$ bounded away from zero. Assume local analytic control of the partial wave. **Four values of the real part of the maximal-isospin forward amplitude at imaginary Mandelstam energies suffice for the following test.** A particular linear combination $L_2$ in §3 must obey, whenever $L_2\to0$,

$$
 \liminf \frac{L_2}{d_J p g}\ \ge\ 32\pi^2 .
 \tag{1}
$$

In particular $L_2=O(r^4)$ forces $g=O(r^4)$. If the scale dependence of this amplitude retains the leading chiral logarithm uniformly in the precise sense of (12), **$g=o(r^4)$**. The latter test uses a growing family of finite combinations. It does not require a bound on the local order-four subtraction coefficient. A width proportional to $M^3/H^2$ with nonvanishing coefficient would violate both regularity tests as $M/H\to0$.

There is a second possibility to test. For narrowing poles with bounded normalized exotic absorption as in (14), if a specified crossing-odd response is small compared with $pg$, the maximal-isospin channel itself must develop concentrated absorption at the singlet scale, with an explicit lower bound in §5. The concentration need not be a pole. The results allow inelasticity and, for a cluster of narrow poles, do not require a separation in units of the widths. Section 6 gives numerical exclusion thresholds. Section 7 gives a separate finite-quark-mass bound using actual eight-flavor mass intervals.

These necessary conditions leave the actual ratios undetermined. In particular no lower bound on $p$ or $g$ in the gauge theory is established. The input from pion scattering makes no assignment of quark or gluon content. The tests apply to either kind of state if visible as specified here.

## 2. Inputs and flavor combinations

We state the physical inputs as assumptions. Color can be three. Use $n=N_f\ge4$ and the Goldstone pattern $SU(n)_L\times SU(n)_R\to SU(n)_V$. Use the six flavor amplitudes in the order

$$
 (1,D,F,Y,T,X)
$$

of [arXiv:1405.2960, §4.3 and Appendix D](https://arxiv.org/abs/1405.2960). Here $D,F$ are the symmetric and antisymmetric adjoints, $T$ combines the conjugate pair with equal amplitudes, and $X$ includes the highest-weight pair of identical charged pions. We assume charge conjugation and the usual Bose selection rule. The symbol $f$ below is the pion decay constant in the convention of Eq. (4.44) of that reference. Let $d=n^2-1$. Define vectors

$$
\begin{aligned}
 D_R^{\rm dim}&=\left(1,d,d,\frac{n^2(n+1)(n-3)}4,
       \frac{d(n^2-4)}2,\frac{n^2(n-1)(n+3)}4\right)_R,\\
 h&=(n,n/2,n/2,1,0,-1),\\
 b&=(d-1,-1,1,-1,1,-1).
\end{aligned}
$$

**Crossing input.** Use the crossing involution $C$ on the column of forward amplitudes, self-adjoint for the scalar product weighted by the dimensions, with negative eigenspace spanned by $h,b$. This is the group-theory input of Eqs. (4.31)–(4.37) there. Equivalently $C=I-2U(U^t D U)^{-1}U^t D$ with $U=[h,b]$ and $D$ here the diagonal dimension matrix. To see the two odd directions, interchanging the second and fourth adjoint indices reverses the sign of $f^{ace}f^{bde}$, and interchanges the singlet contraction $\delta_{ab}\delta_{cd}$ with the swap $\delta_{ad}\delta_{bc}$. Their respective odd tensors (the first tensor and the difference of the latter two) have eigenvalues $h,b$. Crossing is an orthogonal permutation on tensors. The dimension two of the odd space after the stated reduction is part of the group-theory input. All subsequent combinations follow by linear algebra.

**Dispersive input.** Write $A(z)$ for the forward amplitude column, $I(s)=\Im A(s+i0)$. In the massless problem $z=s$. Assume real analyticity, crossing $A(-z)=CA(z)$, and the twice-subtracted representation

$$
 A(z)=A(0)+z A'(0)+\frac{z^2}{\pi}\int_0^\infty
 \left[\frac{I(s)}{s^2(s-z)}+\frac{C I(s)}{s^2(s+z)}\right]ds .
 \tag{2}
$$

Assume absolute convergence at each nonreal evaluation, e.g. $I=O(s^2)$ at zero and $\int_1^\infty I_R(s)s^{-3}ds<\infty$. Constants here may depend on the theory. The formula follows by a subtracted cut contour if there are no further singularities, the small circle after subtracting the constant and linear terms contributes zero and the large circle for the twice-subtracted formula vanishes. The crossed discontinuity has the opposite sign on the upper rim, yielding the plus sign in (2). We do not infer these hypotheses from a mass-gap theorem in the chiral limit. They include existence of the forward limit. We never require convergence of an unsubtracted cross-section difference.

Use the partial-wave convention

$$
 A_R(s,\cos\theta)=32\pi\sum_{\ell}(2\ell+1)t_{R\ell}(s)P_\ell(\cos\theta)
$$

where the forward direction is $\cos\theta=1$. Assume $I_R\ge0$ and, in particular,

$$
 I_1(s)\ \ge\ 32\pi\sum_{J=0,2} d_J\,\Im t_{1J}(s).
 \tag{3}
$$

This follows from the expansion and partial-wave unitarity with massless two-body phase space normalized to one. In §4 we specify the additional hypotheses needed for a pole.

Multiplying the column by any of the following rows gives a scalar amplitude.

**Minimum-background projection.** Define

$$
 e_*=(1,0,0,(d-1-n)/2,0,(d-1+n)/2).
$$

It annihilates $h,b$, hence $e_*C=e_*$. This ray is the known positivity combination (4.40c) in the reference above.

**Single-channel projection.** A second positive even row uses only one complex forward amplitude. With $u_X$ the $X$ coordinate row, put $e_X=d\,u_X(I+C)$. Direct projection gives

$$
 u_X C=\left(\frac1d,\frac1{n+2},\frac1n,\frac{n-3}{4(n-1)},
                 \frac{n-2}{2n},\frac{n^2+n+2}{4(n+1)(n+2)}\right).
$$

Thus $e_X A(i v)=2d\,\Re A_X(i v)$ for real $v$, and the singlet weight is one.

**Odd projection.** The odd row is $o_R=D_R^{\rm dim}(h_R+b_R)/(n+d-1)$. It has $o_1=1,\ o_Y=0,\ o_X=-c_n$, where

$$
 c_n=\frac{n^2(n+3)}{2(n+2)}.
$$

Other entries are positive. This is the **smallest possible penalty on $X$** among odd rows with singlet weight one and no other negative entry. Indeed write the row as $D_R^{\rm dim}(\alpha h_R+\beta b_R)$. Then $n\alpha+(d-1)\beta=1$, and $Y$ positivity gives $\alpha\ge\beta$, hence $\alpha\ge1/(n+d-1)$. The penalty $D_X^{\rm dim}(\alpha+\beta)$ increases strictly with $\alpha$ after elimination of $\beta$. Equality is feasible.

For the leading two-Goldstone background, assume the current-algebra term $h_R s/f^2$ at forward scattering, angle independent in even channels and proportional to $\cos\theta$ in odd ones. This is the leading massless chiral amplitude, also following from Bose parity and linearity in Mandelstam variables given the forward term. Squaring the leading partial waves in elastic unitarity gives

$$
 I_R(s)\big|_{\rm leading}=\frac{s^2}{32\pi f^4}l_R,\qquad
 l=(n^2,n^2/4,n^2/12,1,0,1).
 \tag{4}
$$

The $1/3$ is from the $P$ wave. Using this as the full leading term assumes higher multiplicities are subleading. Of all nonnegative even rows $e$ with $e_1=1$, $e_*$ uniquely minimizes this background. Indeed $eb=0$ eliminates $e_X^{\rm coord}+e_Y^{\rm coord}$, giving

$$
 e l=2d+(n^2/4-1)e_D+(n^2/12+1)e_F+e_T.
$$

Setting all three costly entries to zero and using $eh=0$ fixes the optimizer. For $n=8$, $e_*l=126,\ e_X l=294,\ c_8=176/5$. Equation (4) is only used for a benchmark. Fixed-theory current algebra gives no uniform control at a moving pole.

## 3. Positive windows from finitely many imaginary energies

Set $t=s/x$. For $a>0$ define the real numbers

$$
 E_e(a)=\frac{\pi}{2a}e[A(0)-A(i x\sqrt a)],\qquad
 O(a)=\frac{\pi}{2i\sqrt a}\,o A(i x\sqrt a).
$$

For the chiral Goldstones take $A(0)=0$ (or independently supply this subtraction). For any distinct $a_j>0$ and real $c_j$ with $\sum c_j=0$, put $K(w)=\sum c_j/(w+a_j)$. Equation (2) gives exactly

$$
 \begin{aligned}
 L_e(K)=\sum c_j E_e(a_j)&=\int_0^\infty K(t^2)\,e I(xt)\,\frac{dt}{t},\\
 L_o(K)=\sum c_j O(a_j)&=\int_0^\infty K(t^2)\,o I(xt)\,dt.
 \end{aligned}\tag{5}
$$

Indeed the even kernel before summing is $1/[t(t^2+a)]$. The odd one after removing the common slope $\pi x o A'(0)/2$ is $-a/[t^2(t^2+a)]$, whose common $-1/t^2$ cancels **inside** the integral. No separately divergent integral is needed. For the windows (6), $K_m(0)=\sum c_j/a_j=0$, so even the constant $A(0)$ drops out.

Take $q_1=9,\ q_j=1+1/(j-1)$ for $j\ge2$, and $a_j$ the $2m$ nodes $q_i,1/q_i$ for $1\le i\le m$, $m\ge2$. Use

$$
 K_m(w)=\prod_{i=1}^m\frac{(1+q_i)(1+1/q_i)w}{(w+q_i)(w+1/q_i)},\qquad
 c_j=\frac{(-a_j)^m\prod_l(1+a_l)}{\prod_{l\ne j}(a_l-a_j)}.
 \tag{6}
$$

The coefficients are the residues of the rational function. Their sum vanishes by decay at infinity. Each factor is $1/[1+(w-1)^2/((1+q_i)(1+1/q_i)w)]$ for $w>0$. It has maximum one at $w=1$ and decreases away from it on either side. Thus $0\le K_m\le K_2$, and $K_m\to0$ off $1$, uniformly outside any fixed neighborhood, since $1<q_i\le9$. Both $K_2(w)$ on $dw$ and $t^2 K_2(t^2)$ on $dt$ are integrable. In particular

$$
 J_m=\int_0^\infty K_m(w)\,dw=-\sum_j c_j\log a_j\longrightarrow0.
 \tag{7}
$$

This follows by integrating the partial fractions to a common cutoff and applying dominated convergence. We use $L_m=L_e(K_m)$ for either even row. Equation (1) for one channel takes $e=e_X$.

## 4. From a zero to positive real-axis area

**Pole input.** In a flavor-singlet wave of fixed spin let $S=1+2iT$ be a finite channel matrix, $e_\pi$ the unit two-pion vector, and $t_{1J}=e_\pi^\dagger T e_\pi$. Assume $SS^\dagger\le1$ on the physical interval, so

$$
 \|e_\pi^\dagger T(s)\|^2\le\Im t_{1J}(s).
 \tag{8}
$$

The scalar case is included. Assume that the pole being tested corresponds to $S(z_0)v=0$ on the physical upper half-plane with $\|v\|=1$,

$$
 z_0=\overline{s_p}=X_0+i y,\qquad X_0=x(1-g^2/4),\quad y=xg,\qquad
 p=|e_\pi^\dagger v|^2 .
$$

For example, this correspondence holds when the continuation at the pole is the inverse of the reflected analytic matrix $S(\bar z)^\dagger$, as follows by matching boundary values for a unitary matrix on an analytic interval. A pole of that inverse requires singularity of the original matrix. A contractive subblock alone does not justify that continuation. We do not assume this prescription describes every sheet of a massless multiparticle problem. One can instead apply everything below directly to physical-sheet zeros. The number $p$ is a projection, with no identification as a branching fraction.

**Single zero.** Let $R>y$, $X_0>R$, and assume $T$ holomorphic in the upper half disk of radius $R$ about $X_0$, continuous up to the boundary, with $\|e_\pi^\dagger T\|\le B$ on the arc. Put $q=y/R$, $[u]_+=\max(u,0)$. For every integer $k\ge0$,

$$
 \int_{X_0-R}^{X_0+R}\Im t_{1J}(s)\,ds
 \ \ge\ \pi y\left[\sqrt p(1+q)^{-k}
             -\frac{B\,2^{-k/2}}{1-q}\right]_+^2 .
 \tag{9}
$$

To prove it, apply Cauchy's formula at $z_0$ to $e_\pi^\dagger T(z)v\,W(z)$ with $W(z)=[iR/(z-X_0+iR)]^k$. Its modulus at the zero is $\sqrt p(1+q)^{-k}/2$. On the arc $|W|\le2^{-k/2}$, giving an arc contribution at most $B2^{-k/2}/[2(1-q)]$. On the base $|W|\le1$, and Cauchy–Schwarz with $\int_{\mathbb R}|s-z_0|^{-2}ds=\pi/y$ gives at most the square root of the left side divided by $\sqrt{4\pi y}$. This proves (9). The leading constant is optimal for this local argument. The scalar factor $S=(z-z_0)/(z-\bar z_0)$ gives $\Im t=y^2/((s-X_0)^2+y^2)$ with total area $\pi y$. A rank-one version on the direction $v$ gives $p\pi y$.

**Several zeros in the same wave.** The following estimate avoids independent peak fits or disjoint intervals. Let a common half disk be centered on $X_c>R$, with the same analytic and boundary hypotheses. Select finitely many zeros $z_j$ in it with ordinates $y_j$, allowing multiplicities when the successive divisions below exist. Starting with $S$, take a unit right null vector $v_j$ of the current matrix at $z_j$, $P_j=v_jv_j^\dagger$, and right-divide by

$$
 B_j(z)=1-\frac{2iy_j}{z-\bar z_j}P_j.
$$

Indeed $B_j^{-1}=1+2iy_j P_j/(z-z_j)$, and the potential pole cancels by the null-vector condition. Other distinct zeros persist since this factor is invertible there. Thus $S=A_{\rm rem}B_{\rm prod}$ with analytic remainder and $B_{\rm prod}=B_N\cdots B_1$. These elementary matrix factors are often called Blaschke–Potapov factors. No general factorization theorem is needed. Put

$$
 U_0=\sum y_j,\quad Y_0=\sum y_j\|P_j e_\pi\|^2>0,\quad
 \delta=\max_j |z_j-X_c|/R,\quad \tau=U_0/R .
$$

Use the **successive** projections, since using null vectors of the original matrix for all factors could double count. For $\delta+2\tau<\epsilon<1$ the area on the common base is at least

$$
 \pi Y_0\left[1-
 \frac{\epsilon((1-\epsilon)^{-k}-1)}{\epsilon-\delta-2\tau}
 -\frac{B\,U_0\,2^{-k/2}}{Y_0(1-\delta-2\tau)}\right]_+^2 .
 \tag{10}
$$

Here are details proving the estimate. Write $D_0=B_{\rm prod}^{-1}-1$. It has coefficient $2i\sum y_j P_j$ at $1/z$ at infinity. On the real line the product is unitary, so $\|D_0 e_\pi\|^2=-2\Re(e_\pi^\dagger D_0 e_\pi)$. Integrating on the full line gives $4\pi Y_0$, by closing below with clockwise orientation and using the $1/z$ term on the lower semicircle. The real part is integrable.

On $|z-X_c|=uR$ with $u>\delta+2\tau$, expansion of the product of the inverses gives

$$
 \|D_0\|\le\frac{2U_0}{R(u-\delta-2\tau)},\qquad
 |e_\pi^\dagger D_0 e_\pi|\le\frac{2Y_0}{R(u-\delta-2\tau)}.
$$

For the first bound sum a geometric series using all ordered tuples, an overcount of the actual subsets. For the second, the term of length one has $Y_0$ in place of $U_0$. For length $l\ge2$, bound the two ends by the projection norms and the interior by one. The summed numerator apart from $2^l$ is at most $(\sum y_j\|P_j e_\pi\|)^2 U_0^{l-2}\le Y_0 U_0^{l-1}$.

Integrate $W e_\pi^\dagger T D_0 e_\pi$ counterclockwise on the half disk using center $X_c$ in $W$. Since $S D_0=A_{\rm rem}-S$ is analytic, the integral is $-1/(2i)$ times the integral with $T$ omitted. For $W=1$ its modulus is $2\pi Y_0$, by summing the residues of $D_0$. For the correction use the full circle $u=\epsilon$ around all poles of $D_0$, where $|W-1|\le(1-\epsilon)^{-k}-1$ by the power series. Only the rational integrand with $T$ omitted is moved. The error divided by $2\pi Y_0$ is at most the first subtraction in (10). The outer arc of the original integral costs at most the second subtraction in those units, by the operator bound at $u=1$. Cauchy–Schwarz bounds the base by $\sqrt{4\pi Y_0\int\Im t_{1J}}$. Rearrangement proves (10).

For clustered zeros with $\max|z_j-X_c|+U_0=o(x)$, $X_c/x\to1$, $B$ bounded on the chosen arcs and $Y_0/U_0$ bounded below, take $R=o(x)$ much larger than the cluster size plus $U_0$. Choose $\epsilon=\sqrt{\delta+2\tau}$ and $k\to\infty$ with $k\epsilon\to0$. Then (10) gives $(1-o(1))\pi Y_0$, even for separations much smaller than the widths. In (5) each fixed window (6) normalized at $t=1$ therefore counts at least $(1-o(1))32\pi^2 d_J Y_0/x$ from this wave for either even row. Different spins add by (3).

## 5. Consequences for a shrinking scale

These are statements along families obeying the inputs at each point. No infinite sequence of distinct integers converges to a finite critical flavor number. At fixed color, tests at individual integers are finite tests. To interpret a limit one needs a family, for example a functional continuation satisfying the assumed inequalities, with $n$ bounded and $n\ge4$. Positivity for noninteger flavors is an additional hypothesis.

**Analytic control for the limiting test.** For the single pole let $p\ge p_0>0,\ 0<g\le G<\infty$. It suffices to have uniformly bounded analytic rows $e_\pi^\dagger T(xz)$ on the upper half annulus $1/2<|z|<2+G^2$, continuous with (8) on the positive interval of its boundary. For already narrow poles only the local disks used in (9) are needed. These are substantive regularity assumptions.

If $L_2\to0$, (3) and (5) force $\int_{3/4}^{5/4}\Im t_{1J}(xt)\,dt\to0$. We show $g\to0$. Otherwise along a subsequence the scaled zeros lie in a compact subset of the upper half annulus. The bounded scalar functions $e_\pi^\dagger T(xz)v$ have a locally uniformly convergent subsequence by Montel's theorem. Its limit is zero. Indeed on the half disk centered at 1 with radius $1/5$ the base contribution to Cauchy's formula goes to zero at each interior point by (8) and Cauchy–Schwarz. The limiting arc integral extends analytically through the middle of the base by dominated convergence and separation from the arc. It is zero immediately below the base, since the full contour integral there was zero and the base again vanishes in the limit. The identity theorem now gives zero throughout. This contradicts the modulus $\sqrt p/2$ at the scaled zeros. The proof also applies if the initial bound on the integral comes from the positive combination on the left of (13) below.

With $g\to0$ choose $R=x\sqrt g$ and $k=\lfloor g^{-1/4}\rfloor$ in (9). The bracket squared is $p(1-o(1))$. For fixed $m$, the minimum of $K_m(t^2)/t$, or $K_m(t^2)$, on this shrinking interval tends to one. Consequently

$$
 L_m\ge(1-o(1))32\pi^2 d_J p g
 \tag{11}
$$

for each fixed $m$, proving (1). Even without a limiting family, (9) gives a finite inequality by multiplying its right side by $32\pi d_J/x$ times the minimum of $K_m(t^2)/t$ on the scaled base.

**Logarithm test.** Suppose for every fixed pair of nodes in (6)

$$
 E_e(a)-E_e(b)=r^4\,[\,C_r\log(b/a)+o(1)\,],\qquad
 0\le C_r\le C_{\max}<\infty .
 \tag{12}
$$

The same $C_r$ is used for all pairs. No control of an additive common term is required. For instance (4) as a scaling profile gives $C_r=(e l)(H/f)^4/(64\pi)$ by integration of the kernel difference, provided contributions outside this profile are negligible at this accuracy. Such uniformity does not follow from (4). For each fixed $m$, (5)–(7) give $L_m/r^4=C_r J_m+o(1)$. Hence by (11) the limsup of $32\pi^2d_J p g/r^4$ is bounded by $C_{\max}J_m$ for every $m$. Sending $m$ to infinity **after** the limsup gives zero. This proves the little-oh statement and also its cluster version for $Y_0/x$ under the cluster hypotheses. Large signed coefficients in (6) can amplify data errors. No limit at fixed measurement precision is implied.

**Odd test and forced absorption at the same scale.** Write $Z_m=\int_0^\infty K_m(t^2) I_X(xt)\,dt$. Then

$$
 L_o(K_m)+c_n Z_m\ \ge\ 32\pi d_J\int K_m(t^2)\Im t_{1J}(xt)\,dt .
 \tag{13}
$$

Every omitted channel on the right has nonnegative coefficient. A left side tending to zero for $m=2$ forces narrowing under the analytic hypotheses, and then the right side is at least $(1-o(1))32\pi^2 d_J p g$ for every fixed $m$.

More precisely, take $g\to0$, $Z_2=O(pg)$, and $L_o(K_m)=o(pg)$ for each fixed $m$. Then for **every** $0<\eta<1$,

$$
 \liminf\frac{c_n}{pg}\int_{|t-1|<\eta} I_X(xt)\,dt
 \ \ge\ 32\pi^2 d_J .
 \tag{14}
$$

Indeed on the complement $K_m\le K_2 \lambda_\eta^{m-2}$ for some $\lambda_\eta<1$ by (6). Inside, $K_m\le1$. Apply (13) and take the limits in the same order as for (12). This forces a finite normalized amount in arbitrarily small relative intervals. A uniformly bounded density $I_X(xt)/(pg)$ near 1 cannot do this. The conclusion is about integrated absorption even in the presence of other singlet states. It requires neither the existence nor an identification of an exotic resonance.

## 6. A finite exclusion test at eight flavors

This numerical example uses **hypothetical inputs**. For $m=2$ use the node order $9,2,1/9,1/2$. The coefficients are

$$
 (-3645/476,\ 1200/119,\ 45/476,\ -300/119).
$$

Take a hypothetical tensor with $g=1/1000,\ p=1$, $B\le2$ and $R=x/20,\ k=12$. The bracket in (9) exceeds 0.7566. Put $a_\pm=1-g^2/4\pm1/20$ and $K_{\min}=\min K_2(a_\pm^2)$, a lower bound on the whole base by (6). Let

$$
 P=32\pi^2\cdot5\,g K_{\min}
       [(1+1/50)^{-12}-2\cdot2^{-6}/(1-1/50)]^2 .
$$

Then $P>0.9010$. Equations (5), (9) and (13) require

$$
 L_2\ge P/a_+>0.8581,\qquad L_o(K_2)+35.2\,Z_2\ge P .
$$

This uses the pole definition including the $g^2/4$ shift. For a scalar of otherwise identical parameters divide both right sides by five. For simultaneous scalar and tensor zeros, their guarantees add.

For illustration take $M/f=1/2$. The leading profile (4) gives $L_2=(e l)J_2/(1024\pi)$, between 0.3249 and 0.3250 for $e_*$ and between 0.7581 and 0.7582 for $e_X$. If the four $E_e$ equal a common constant minus $(e l)\log a/(1024\pi)$ up to individual absolute errors at most 0.026 for $e_*$, or 0.0049 for $e_X$, the tensor at this design point is excluded. Indeed the worst total error is at most the individual bound times $\sum|c_j|$. The errors here must include any physical departure from that profile. Neither this profile nor such precision is assumed to have been measured.

**Overlapping example for (10).** The verifier also takes $R=1$, $X_c=2$, $z_j=X_c+i y_j$, $y=(1,1,2)/20000$, and successive directions $(1,0),(1,0),(3/5,4/5)$ with $e_\pi=(1,0)$. Let $S=B_3B_2B_1$. Each factor is contractive above the line (its nontrivial eigenvalue has modulus at most one), so $B=2$ is conservative. The two coincident zeros and the third factor give $Y_0/U_0=17/25$. The last projection does not commute with the first two. With $k=12,\epsilon=1/200$, (10) certifies area at least $0.78346\pi Y_0$. In the variable $u=(z-X_c)/i$ the matrix entries are real rational functions of $u$. The verifier checks order, successive null vectors, the reflected inverse and the coefficient at infinity. This example only tests the local theorem.

## 7. Finite quark mass changes the test

**Input data.** [arXiv:2505.08658v1, Table XI and §IV A](https://arxiv.org/html/2505.08658v1#A1) give, for $n=8,\ \beta=3.8,\ L=48,\ T=64,\ am_f=0.009$,

$$
 aM_\pi=0.13950(56),\quad aM_\rho=0.2225(24),\quad
 aM_N=0.3202(22),\quad aM_\sigma=0.112(17){}^{+0}_{-0.033}.
$$

Here $a$ in the data denotes lattice spacing. Use the central values and separately a rectangular sensitivity check adding the displayed errors linearly on each side. No confidence level or joint sampling distribution is attached to this box. Division of positive intervals gives

| finite-mass quantity | central, rounded | box, outward rounded |
|---|---:|---:|
| $M_\sigma/M_\rho$ | 0.50337 | [0.27567, 0.58610] |
| $M_\sigma/M_N$ | 0.34978 | [0.19230, 0.40567] |

The entire box has $M_\sigma<\sqrt{2}M_\pi<M_\rho<2M_\pi$. These are fits to levels. In particular the vector is below the nominal two-pion threshold here. The singlet scalar estimate does not isolate its gluonic component. The additional gluonic determination of the pseudoscalar in [§V of the same work](https://arxiv.org/html/2505.08658v1) gives no tensor or scalar glueball mass.

**Cuts below the pion threshold.** Suppose the fitted masses are used as targets for stable continuum poles. Center crossing at $\nu=s-2M_\pi^2$, use $x_b=2M_\pi^2$, $z=\nu/x_b$, and set $F_b(z)=e A_b(x_b z)$ with $A_b$ expressed in $\nu$. The physical two-pion threshold is $z=1$. It would be unsafe to assume a pole-subtracted analytic gap throughout $(-1,1)$. In particular a coupled pair of stable singlet scalars has threshold $z=2M_\sigma^2/M_\pi^2-1$, about 0.289 at the central masses, and even negative in part of the box. Its crossed cut could then overlap the direct cut. We give an inequality retaining an explicit allowance for **all** unassigned interior singularities, without evaluating the amplitude at $z=0$.

Assume real analyticity and even crossing on the exterior of the unit disk away from the two real cuts, no other exterior singularities, $\Im F_b(t+i0)\ge0$ for $t>1$, and regular enough boundary limits to integrate on the two semicircles of radius one. Assume the endpoint arcs vanish and the large contour below vanishes, e.g. continuous finite one-sided limits at $\pm1$ and $F_b=o(|z|^4)$ uniformly at infinity with convergence of the weighted cut integral. Positive absorption here is only required where incident pions are physical.

For each assigned stable state, split off the pair

$$
 F_j(z)=\frac{R_j}{x_b}\left[\frac1{t_j-z}+\frac1{t_j+z}\right],
 \qquad t_j=m_j^2/x_b-1.
$$

The **direct** mass picks the sign of $t_j$. This splitting with a real on-shell coefficient is a pole hypothesis, including if a crossed continuum covers its location. $R_j$ includes the projection coefficient. Assume $R_\sigma\ge0$. Use $e_*$ to eliminate an antisymmetric-adjoint vector exactly, with $R_\rho=0$ in this projection. For the optional $e_X$ version we assume $R_\rho\le0$, as for a positive squared coupling times the analytically continued spin-one momentum factor $m_\rho^2/4-M_\pi^2<0$. Unknown terms, including any unassigned vector, belong to $F_{\rm rest}=F_b-\sum F_j$.

The mass box gives

$$
 -0.91<t_\sigma<-0.56,\quad 0.32<t_\sigma^2<0.82,
 \qquad 0.23<t_\rho<0.32,\quad 0.05<t_\rho^2<0.10 .
$$

Choose a rational function which vanishes at zero, is negative throughout both squared intervals and positive for $w\ge1$,

$$
 Q(w)=\frac{120w(w-9/10)}{(w+2)(w+3)(w+4)(w+5)}
     =\sum_{j=1}^4\frac{c_j}{w+a_j},\quad
 (a_j)=(2,3,4,5),\quad (c_j)=(116,-702,1176,-590).
$$

Both $\sum c_j$ and $\sum c_j/a_j$ vanish. Four nodes are minimal for simple fractions with both cancellations and a sign change at positive $w$, since with three the numerator must be proportional to $w$.

Define

$$
 \mathcal L_b=-\frac{\pi}{2}\sum_j\frac{c_j}{a_j}F_b(i\sqrt{a_j}),
 \qquad
 \Delta=-\frac1{4i}\oint_{|z|=1}^{\rm ccw} F_{\rm rest}(z) Q(z^2)\frac{dz}{z}.
$$

The circle uses the upper and lower boundary values on their respective arcs. Then

$$
 \mathcal L_b=\int_1^\infty Q(t^2)\Im F_b(t+i0)\frac{dt}{t}
 +\pi\sum_{\rm pairs}\frac{R_j}{x_b}\frac{Q(t_j^2)}{t_j}+\Delta .
 \tag{15}
$$

Indeed integrate $F_b(z)Q(z^2)/z$ over the cut annulus. In the positively oriented domain boundary, the two lips of the positive cut give $2i$ times the displayed real integral, and the negative cut gives the same. The inner circle is clockwise. Each pair of exterior imaginary poles has summed residue $-c_j F_b(i\sqrt{a_j})/a_j$. Divide the residue formula by $4i$. For each explicit pole pair, evaluate its counterclockwise circle separately. Its summed interior residues are $-2R_jQ(t_j^2)/(x_b t_j)$. The integrand factor $Q(z^2)/z$ is regular at zero. This proves (15), including reality of $\Delta$.

Consequently, if $|\Delta|\le D_b$,

$$
 \mathcal L_b+D_b\ \ge\ \frac{\pi}{x_b}\left[
       \frac{640000000}{57290504817}R_\sigma
       +\frac{50000}{453747}|R_\rho|\right].
 \tag{16}
$$

Indeed on a squared interval $[l,u]$ with $|t|\le v$, bound $-Q(t^2)/|t|$ below by $120l(9/10-u)/(v\prod_j(u+a_j))$. The sign of $t_\sigma$ is negative, while the optional vector coefficient is nonpositive. This explains why a kernel nonnegative everywhere would give the wrong sign for the scalar lower bound. For a concrete error rule, any analytic function on the closed disk may be removed from $F_{\rm rest}$ without affecting $\Delta$. If the remaining boundary magnitude is at most $B_b$, then $D_b=19\pi B_b/4$ suffices since $|Q(z^2)|\le120(1+0.9)/(1\cdot2\cdot3\cdot4)=19/2$ there. In the special case with no unassigned interior singularity, $D_b=0$ suffices.

The intervals fix this test without prescribing residues. The mass data alone determine neither $\mathcal L_b$ nor the required interior error budget. Existing maximal-isospin threshold studies such as [arXiv:2106.13534](https://arxiv.org/abs/2106.13534) motivate that channel, but a scattering length alone is insufficient for (16).

## 8. What is established and what remains

The group decomposition, the positivity ray and the leading chiral amplitude are prior inputs. Related approaches include [general-flavor chiral positivity bounds](https://arxiv.org/abs/2112.04253) and [massless-pion amplitude bounds](https://arxiv.org/abs/2011.02802). The contribution proposed here is the local bound on absorption from scattering zeros with its overlap control, combined with positive, increasingly localized finite differences to obtain (1), (11)–(14), and the mass-box test (16). The elementary complex analysis used above invokes Cauchy's formula, the residue and identity theorems, Montel's normal-family theorem for locally bounded holomorphic functions, and dominated convergence. The overlap argument uses no resonance line shape. The sharpness example is local and is not asserted to be a complete crossing-symmetric theory.

For example, if a family of poles obeys $g\ge c r^2$ for fixed $c>0$, $p\ge p_0>0$, and the stated analytic hypotheses, a bounded $L_2/r^4$ rules out any subsequence with $r\to0$. Conversely a hierarchy with such pion coupling forces enhancement of the measured response. A sufficiently narrow or pion-decoupled glueball can evade this conclusion. Stable states with no visible zero are outside the chiral zero argument. Absolute mass scales may vanish together in either case.

The scale ratio in [arXiv:2412.12254, Fig. 11](https://arxiv.org/abs/2412.12254) does not supply the amplitudes, projections, width lower bounds, or pole assignments used here. We have no calculation of these quantities throughout a sequence of chirally broken gauge theories. In particular there is no proof that the hypotheses selecting one outcome hold uniformly, no determination of the lightest tensor pole, and no monotonicity or limiting decision for either denominator. A nonperturbative evaluation or bounds on the indicated response and the visibility of the actual lowest poles remain necessary for this route.

The companion program checks finite algebraic and interval certificates, including a matrix example with repeated zeros. It does not machine-prove analytic theorems, validate empirical inputs, or perform a gauge simulation.
