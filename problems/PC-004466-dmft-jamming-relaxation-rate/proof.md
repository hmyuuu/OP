# Terminal energy decay for harmonic-sphere gradient descent

**PC-4466 — partial solution.** I use the infinite-dimensional equations of [Manacorda and Zamponi, J. Phys. A 55, 334001 (2022)](https://doi.org/10.1088/1751-8121/ac7f06), specifically [arXiv:2201.01161v3, Eqs. (4)–(12)](https://arxiv.org/abs/2201.01161v3). The input is the finite-time dynamical mean-field theory (DMFT) for uniform random initial positions, after the thermodynamic limit followed by the infinite-dimensional limit at fixed scaled density. I do not prove the microscopic-to-DMFT limit. Time is in units of $\widehat\zeta/\epsilon$ for potential $\epsilon(-h)_+^2/2$, and energy is in units of $\epsilon$. Put $\alpha=\widehat\varphi/2$ for the **many-body** problem.

## Results

Write $c(t)=z(t)/(2d)$ for the DMFT contact index and $\bar c=\limsup_{t\to\infty} c(t)$. Define $`2r_*=-\lim_{t\to\infty}t^{-1}\log[e(t)/e(0)]`$ and $`\tau_E=1/(2r_*)`$ with $1/0=+\infty$. The following statements use no assumption of terminal exponential decay, frozen contact sets, or fast fading of memory.

1. The rate exists at every positive density. In fact $`-e'(t)/(2e(t))\to r_*\ge0`$. Whenever $`r_*>0`$, the set of active contacts converges in measure, $c(t)\to c_\infty=\bar c$, and

```math
   0<c_\infty<1,\qquad
   r_*\le(1-\sqrt{\bar c})^2.
   \tag{1}
```

2. For $`0<\widehat\varphi<4`$ the relaxation time is finite, with

```math
   \frac{1}{2(1-\sqrt{\bar c})^2}
   \ \le\ \tau_E\ \le\
   \frac{1}{2(1-\sqrt{\widehat\varphi/4})^2}.
   \tag{2}
```

   In particular $\bar c\le\widehat\varphi/4$ in this range. As $\widehat\varphi\downarrow0$, $`1-r_*=\Theta(\sqrt{\widehat\varphi})`$. At $\widehat\varphi=4$ the energy still goes to zero, at least as fast as $O(1/t)$. A transition to positive residual energy thus has $\widehat\varphi_J\ge4$.
3. If $\bar c\uparrow1$ approaching jamming from below, then

```math
   \tau_E\ge\frac{(1+\sqrt{\bar c})^2}{2(1-\bar c)^2}
   =\frac{2+o(1)}{(1-\bar c)^2}.
   \tag{3}
```

   Here and below a zero rate gives infinite time. If $1-\bar c\sim A(\widehat\varphi_J-\widehat\varphi)^\nu$ with $`\nu>0`$, a power-law divergence has exponent at least $2\nu$. The contact scaling is a hypothesis. Section 6 gives an exact identity for the deficit of the rate below the bulk edge in terms of the part of the response at diverging time separations. It also gives a necessary cancellation for zero rate at a strictly hypostatic contact limit.
4. **If the energy at the jamming threshold tends to zero as time goes to infinity**, and densities with positive residual energy accumulate there, then $\tau_E\to\infty$ from below. This conclusion does not require the contact hypothesis in item 3. Sections 8–10 prove it by showing that the positive-rate region is open. At positive rate (40) identifies $`r_*`$ as the unique eigenvalue admitting a nonzero nonnegative eigenvector for the terminal DMFT operator on contacts, and (39) gives $\tau_E\asymp\sigma^{-2}$ with a variational quantity on those forces. Section 9 gives additional conditional bounds on the density exponent. For example, if $e_J(t)\asymp t^{-\xi}$ with $`\xi>2`$, then $`\tau_E\gtrsim(\widehat\varphi_J-\widehat\varphi)^{-2/\xi}`$.

The distinction between the bulk Marchenko–Pastur spectrum and the energy is essential. Sections II B–C of the source start with exponential convergence and a memory assumption and derive a trace spectrum. Its lower nonzero edge need not give the energy rate. Section IV explicitly leaves the dynamical exponents open. The many-body density near 4.2 there comes from extrapolating a different, finite-dimensional model. For comparison, the Mari–Kurchan gradient-descent extrapolation gives 5.37(10) in [Charbonneau and Morse, arXiv:2304.11100, Table II](https://arxiv.org/abs/2304.11100). Neither estimate is used as a bound. The argument leaves open continuity of the residual energy at jamming, finiteness on a possible remaining interval $`4\le\widehat\varphi<\widehat\varphi_J`$, isostatic approach and the actual density exponent. The suggested numerical fit in the problem is not used. The quantitative results refer to the order of limits of the question throughout.

## 1. A representation of the full equations

Use the measure $`d\mu=\alpha e^x dx\,dP`$ on initial gaps $x$ and noise, with $\langle\ ,\ \rangle$ and $`\|\ \|`$ denoting its real $L^2$ inner product and norm. Write

```math
q_t=(-h_t)_+,\quad I_t=1_{\{h_t<0\}},\quad
n=\|q_t\|,\quad e=n^2/2,\quad p=\int q_t\,d\mu,\quad
c=\int I_t\,d\mu,\quad \kappa=c-p .
```

The initial values are $n(0)=\sqrt{2\alpha}$ and $p(0)=c(0)=\alpha$. Denote the retarded kernel by $M$. For a path-dependent killing coefficient $J=0,I$ or $1$, define the causal propagator

```math
\partial_t G_J(t,s)=-(\kappa(t)+J_t)G_J(t,s)+
 \int_s^t M(t,u)G_J(u,s)\,du,\qquad G_J(s,s)=1.
\tag{4}
```

Use $G=G_0=2R$, $D=G_1$. The source's perturbed gap response is $`G_I(t,s) I_s`$, so

```math
 M(t,s)=\int I_t G_I(t,s) I_s\,d\mu,\qquad
 B(t,s)=\int I_t G_I(t,s)\,d\mu .
\tag{5}
```

All arguments on compact time intervals can be read for a regular causal solution with continuous $q$ in $L^2$, bounded $c,p,M$ on compacts and the usual integral form of (4). Section 8 constructs this solution and explains uniqueness of its observable laws. No estimates uniform at infinite time are included in the solution assumptions.

The force noise in the source has covariance $`\langle q_t,q_s\rangle`$. On the closed linear span $V$ of all $q_t$, write it as $W(q_t)$, where $W$ is linear into centered jointly Gaussian variables with $\mathbb E W(a)W(b)=\langle a,b\rangle$. This is just the isometry of the two Gram families. Vectors here are deterministic elements of a function space, even when their evaluation at a sample is random. The noise variables depend on the noise coordinate, independently of $x$. With

```math
 f_t=\int_0^t G(t,s)q_s\,ds,\qquad
 b_t=x+W(f_t)+\|f_t\|^2/2 ,
```

the gap equation and the equation for $C$ are exactly

```math
 h_t=b_t+f_t,\qquad C(t,s)=\langle f_t,f_s\rangle/2 .
\tag{6}
```

Indeed the convolution of the noise with $G$ is $W(f_t)$, and applying the operator in (4) to the stated $C$ gives the noise covariance convolved with $R=G/2$, with zero initial data. This accounts for the deterministic displacement term $C(t,t)$.

Here are useful sign and row identities. On each compact triangle $M\ge0$. For example, compare (4) for $M$ and its nonnegative part by variation of constants. The latter gives a positive propagator by iteration. The negative part of $G_I(t,s)$ is bounded by a compact-interval constant times $`\int_s^t du\int_s^u M_-(u,v)\,dv`$. Equation (5) and bounded $c$ give zero by Gronwall applied to the row supremum of $M_-$. Thus $`0<D\le G_I\le G`$ and $f_t\ge0$.

Put $`L_t a=W(a)+\langle f_t,a\rangle`$. On the set $`U_t=\{b_t<0\}`$ of measure $\alpha$, with measure divided by $\alpha$, $X=-b_t$ is a unit exponential independent of the centered Gaussian family $L_t a$ with the original covariance. This follows by changing $x$ to $`-X-W(f_t)-\|f_t\|^2/2`$, which tilts the Gaussian by $`\exp(-W(f_t)-\|f_t\|^2/2)`$. In particular

```math
 \{I_t=1\}\subset U_t,\quad 0\le q_t\le(-b_t)_+,\qquad
 c\le\alpha,\quad p\le\sqrt c\,n,\qquad
 \int_{U_t}|L_t a|^2d\mu=\alpha\|a\|^2 .
\tag{7}
```

Differentiating the scalar Volterra equation (6) in $x$ gives
$`\partial_x h_t=1-\int_0^t G_I(t,s) I_s\,ds`$. Integration by parts against $e^x$ gives $`\int I_t\partial_x h_t\,d\mu=p(t)`$ and hence

```math
 \int_0^t M(t,s)\,ds=\kappa(t).
\tag{8}
```

For detail, the force as a function of the gap is Lipschitz. The gap is locally Lipschitz in $x$ by Gronwall, and the derivative of the negative part is $`-I_t\partial_x h_t`$ almost everywhere, including the level set where the derivative vanishes almost everywhere. Fubini and the linear Volterra equation give the displayed derivative. The bound in (7) kills both boundary terms. Equation (8) implies that $`\partial_x h_t=G_I(t,0)\ge e^{-(1+\alpha)t}`$ by (4). In particular individual finite times have no mass at zero gap. The constant 1 solves the un-killed homogeneous evolution from time 0, so $G(t,0)=1$ and comparison gives $G(t,s)\le1$ for every $s\le t$.

Write $`v_t=\dot f_t`$. Duhamel's identity $`G_I=G-G_I I G`$ (products here mean causal integration with $I$ acting by multiplication) gives $B=cG-MG=pG-\partial_t G$ off the diagonal. Thus

```math
 v_t=(1+p(t))q_t-\int_0^t B(t,s)q_s\,ds .
\tag{9}
```

A second form, for every $a\in V$, is

```math
 \langle v_t-q_t,a\rangle=\int q_t L_t a\,d\mu .
\tag{10}
```

Indeed shift the noise along $a$, meaning add $z\langle q_s,a\rangle$ to the driving noise at time $s$. The derivative of the gap at $z=0$ is

```math
 A_t(a)=\int_0^t G_I(t,s)\langle q_s,a\rangle\,ds .
\tag{11}
```

For unit $a$ this is differentiation in the single normal coordinate $W(a)$ holding the orthogonal family fixed. Integration by parts gives $`\int q_t W(a)\,d\mu=-\int I_t A_t(a)\,d\mu`$. This is (10) by (9). The derivatives follow by Lipschitz dependence, finite-time absence of atoms and dominated convergence in the integral equation. The Gaussian integration is legitimate by (7), bounded path derivatives on compact times and the integrability of $I_t$. The same proof applies to a clipped force.

## 2. Dissipation, a monotone quantity and the density bound

Time differentiation gives $`\dot q_t=-I_t(v_t+L_t v_t)`$ in $L^2$ almost everywhere. One justification uses absolutely continuous versions of $`W(f_t)=\int_0^t W(v_s)ds`$ and of $f_t$ samplewise, followed by the scalar chain rule. Equation (7) bounds the $L^2$ norm of this derivative by $`(1+\sqrt\alpha)\|v_t\|`$. Differentiating (10) gives

```math
 \langle\dot v_t-\dot q_t,a\rangle
 =\int \dot q_t L_t a\,d\mu+p(t)\langle v_t,a\rangle .
```

In particular $v$ is locally absolutely continuous by the same norm bound and duality. These differentiations can first be integrated in time for each test vector. All products are integrable by (7), as $\dot q_t$ vanishes off $U_t$. Taking inner products now gives

```math
 e'=-\|v_t\|^2,\qquad
 \tfrac12(\|v_t\|^2)'=-\|\dot q_t\|^2+p\|v_t\|^2 .
\tag{12}
```

Nonnegativity of $q_t$ allows either one-sided half of the Gaussian in (10) to bound its projection. Thus $`\|v_t-q_t\|\le\sqrt{\alpha/2}\,n`$. In particular $n$ cannot hit zero in finite time, by (12). Define

```math
 g_t=q_t/n(t),\quad w_t=v_t/n(t),\quad r(t)=\|w_t\|^2,\quad
 k_t=(1+p)g_t-w_t=\int_0^t B(t,s)\frac{n(s)}{n(t)}g_s\,ds\ge0 .
```

Then

```math
 \begin{split}
 & (1-\sqrt{\alpha/2})_+^2\le r(t)\le(1+\sqrt{\alpha/2})^2,\qquad
 n'=-rn,\\
 &r'=2pr-2\|\dot g_t\|^2,\qquad
 (r+2\sqrt\alpha\,n)'\le-2\|\dot g_t\|^2 .
 \end{split}
\tag{13}
```

Here $`\|\dot q\|^2/n^2=r^2+\|\dot g\|^2`$ since $g$ has unit norm. Both $`r+2\sqrt\alpha\,n`$ and $n$ have limits. This proves existence of $`r_*`$ and the energy rate $`2r_*`$ by averaging, and $`\int_0^\infty\|\dot g\|^2<\infty`$. A positive residual energy necessarily gives zero rate.

For the endpoint, set $`Z=L_t g_t`$ on $U_t$ and use $`\langle w_t,g_t\rangle=1+\int g_t Z\,d\mu`$. Completing the square against $`Z_-=(-Z)_+`$ gives

```math
 2\sqrt r\ \ge\ 1-\alpha/2+\int_{U_t}(g_t-Z_-)^2d\mu
 \ \ge\ 1-\alpha/2+\frac{\alpha}{4}\Pr(N(0,1)<-1)(1-e^{-n/2}) .
\tag{14}
```

The last step uses $g_t\le X/n$ on $`X<n/2`$. At $\alpha=2$ this gives $r\ge C n^2$ for some $`C>0`$ since $n\le2$. Integrating $n'\le-C n^3$ proves the asserted decay. The same inequality implies $e(\infty)=O((\alpha-2)^2)$ as $\alpha\downarrow2$ from above, including densities with zero residual energy.

## 3. Contacts at bounded time separations

For every fixed $T$, (13) gives

```math
 \sup_{0\le u\le T}\|g_{t-u}-g_t\|\longrightarrow0 .
\tag{15}
```

There is also a uniform estimate for tiny positive forces,

```math
 \mu\{0<g_t<\eta\}\le C_\alpha\eta,\qquad t\ge1.
\tag{16}
```

In fact (7), (13) and $\dot q=-I(v+L_t v)$ bound $`\|\dot g\|`$ uniformly. Choose $\delta\in(0,1)$ so that $`\langle g_s,g_t\rangle\ge1/2`$ on $[t-\delta,t]$. Earlier inner products are nonnegative. By (11), $`A_t(g_t)\ge n(t)\delta e^{-(1+\alpha)\delta}/2`$. Integrate the Gaussian derivative of $\min(q_t,\eta n(t))$ along $g_t$. This gives $`-\int\min(q_t,\eta n(t)) W(g_t)d\mu=\int_{\{0<g_t<\eta\}} A_t(g_t)d\mu`$, at least the mass in (16) times the lower bound for $`A_t(g_t)`$. The absolute value is at most
$`\eta n(t)(\alpha\mathbb E|N(0,1)|+\alpha|\langle f_t,g_t\rangle|)`$,
where $`\langle f_t,g_t\rangle\le\sqrt{2\alpha}`$ since $0\le f_t\le X$ on the active set. This proves (16), even if the displacement has no plateau.

One consequence at $\alpha=2$ is that if $`r_*=0`$ then $c(t)\to1$. Indeed (14) implies $`\|g_t-1_{U_t}Z_-\|\to0`$. The reference function is positive on a set of mass one, and its strictly positive values below $\eta$ have mass $O(\eta)$ by the tilt. The same small-value bound for $g_t$ follows from (16), so the measures of their supports converge to each other.

By splitting at $\eta$, the symmetric difference of two active sets has measure at most $`2C_\alpha\eta+2\|g_s-g_t\|^2/\eta^2`$ for $s,t\ge1$. Thus (15) holds also for $I$ in $L^1$. In particular, on any fixed backward window from a sequence $t_j\to\infty$ with $`c(t_j)\to c_0`$ and $n(t_j)\to0$, the following convergence is uniform on the triangle $`t_j-T\le s\le t\le t_j`$:

```math
 D(t,s)\to d_{c_0}(t-s),\qquad M(t,s),B(t,s)\to c_0 d_{c_0}(t-s),
\tag{17}
```

where the arrow means uniform vanishing of the difference and

```math
 d_c(0)=1,\qquad d_c'=-(1+c)d_c+c\,d_c*d_c .
\tag{18}
```

Indeed $`G_I-D=G_I(1-I)D`$, so
$`0\le B(t,s)-c(t)D(t,s)\le\int_s^t\mu(I_t=1,I_u=0)\,du`$.
Also $`0\le B-M\le\mu(I_t=1,I_s=0)`$. Insert these bounds and $\kappa\to c_0$ into (4). On bounded windows subtracting the integral equations and taking the supremum up to each lag gives a Gronwall bound, since all factors are bounded by $1$ for propagators and $\alpha$ for kernels. Equivalently the triangular limit solves (18) uniquely. The solution of (18) stays in $[0,1]$ as follows also from the positive series below.

For clarity, the Laplace transform needed here can be computed without a stationarity postulate. Iterating the positive integral equation for (18) gives

```math
 d_c(u)=e^{-(1+c)u}\sum_{j\ge0}\frac{C_j c^j u^{2j}}{(2j)!},
 \qquad C_0=1,\quad C_{j+1}=\sum_{i=0}^j C_i C_{j-i}.
```

The Catalan generating function is $(1-\sqrt{1-4z})/(2z)$ by its quadratic equation. Its coefficients are $\binom{2j}j/(j+1)\le4^j$, proving convergence and $d_c(u)\le e^{-(1-\sqrt c)^2u}$. For $`c>0`$ the integral

```math
 a_c(b)=c\int_0^\infty e^{bu}d_c(u)\,du
 =\frac{1+c-b-\sqrt{(1+c-b)^2-4c}}{2}
\tag{19}
```

is finite precisely for $b\le(1-\sqrt c)^2$. This follows by termwise nonnegative integration and the generating function, including its endpoint by monotone convergence. In particular $a_c(0)=\min(c,1)$.

## 4. A positive rate forces fast response tails

Suppose $`r_*>0`$. Fix $`0<\gamma<r_*`$. There is a constant $C$ with $n(t)/n(s)\le C e^{-\gamma(t-s)}$ for $s\le t$. I claim that

```math
 0\le M(t,s)\le B(t,s)\le C' e^{-\gamma(t-s)} .
\tag{20}
```

In (9) use the nonnegative representation for $k_t$ and test against $g_s$. For $s\ge\delta$ and $s-\delta\le u\le s$, positivity in (4) gives $`G_I(t,u)\ge G_I(t,s)G_I(s,u)\ge e^{-(1+\alpha)\delta}G_I(t,s)`$ by retaining the history before $s$ as a nonnegative source. Also $n(u)\ge n(s)$ and $`\langle g_u,g_s\rangle\ge1/2`$. As $`\|k_t\|`$ is bounded, this proves (20) for $s\ge\delta$. For $`s<\delta`$, comparison in the **other** direction is needed. For $`t>\delta`$, restarting at $\delta$ gives

```math
 B(t,s)\le B(t,\delta)+\int_\delta^t B(t,u)\int_s^\delta M(u,v)\,dv\,du .
```

Choose $`\gamma_1\in(\gamma,r_*)`$ and use the estimate just proved with exponent $\gamma_1$ for $s\ge\delta$. For $`0<s<\delta`$ the same test on $[0,s]$ gives $`B(t,s)\le C_2 e^{-\gamma_1(t-s)}/s`$. Since also $B\le\alpha$, its integral in $s\in[0,\delta]$ is at most $`C_3(1+t)e^{-\gamma_1 t}`$, by splitting at $\delta e^{-\gamma_1 t}$. The restart inequality with $M\le B$ now gives a bound by $C(1+t)^2 e^{-\gamma_1 t}$, proving (20).

Consequently (8), (17) and dominated convergence imply $`c_0=a_{c_0}(0)`$ for every positive accumulation point of $c(t)$, so $c_0\le1$. Moreover

```math
 D(t,s)\ge C_4 e^{-(t-s)}\qquad(0\le s\le t)
\tag{21}
```

with $`C_4>0`$. To see this, $Y(t)=e^{t-s}D(t,s)$ satisfies
$Y'=-\kappa Y+\int_s^t M(t,u)e^{t-u}Y(u)du$.
A decreasing subsolution starting at 1 is
$`\exp(-\int_s^t da\int_0^s M(a,u)du)`$ by (8). Its exponent is bounded below uniformly by (20). Positive Volterra comparison proves (21).

For any such $`c_0>0`$, on a window of fixed length $T$ the contribution to $`k_{t_j}`$ converges in norm, up to the moving unit vector, to

```math
 \left(c_0\int_0^T e^{r_*u}d_{c_0}(u)du\right)g_{t_j}.
\tag{22}
```

This uses (15), (17) and $`n(t_j-u)/n(t_j)\to e^{r_*u}`$ uniformly. The rest is nonnegative. The window norm is bounded independently of $T$ by $`\sup\|k_t\|`$. Letting $T\to\infty$ in (19) yields $`r_*\le(1-\sqrt{c_0})^2`$, so $c_0=1$ is impossible.

## 5. Excluding sparse late contacts at positive rate

This step rules out the apparent escape $c(t_j)\to0$, $`r_*=1`$. All constants in this section can depend on the fixed density. On using Hölder with Gaussian eighth moments in (10) on a set of measure $c(t)$ we get

```math
 \|w_t-g_t\|^2\le C c(t)^{3/4},\qquad
 \|k_t\|^2\le C c(t)^{3/4}.
\tag{23}
```

For example $`\int I_t|L_t a|^2d\mu\le c^{3/4}(105\alpha)^{1/4}`$ for a unit vector. A subsequence of vanishing contacts would force $`r_*=1`$. By Section 4 there could then be no positive accumulation point, so $c(t)\to0$.

Assume this situation and put $\beta=3/4$. Expanding $`r=\|(1+p)g-k\|^2`$ and using $k,g\ge0$, $p\le\sqrt\alpha n$, and $`r(t)+2\sqrt\alpha\,n(t)\ge1`$ gives

```math
 \langle k_t,g_t\rangle+\int_t^\infty\|\dot g_s\|^2ds
 \le C(c(t)^\beta+n(t)).
\tag{24}
```

For the integral use (13) and $`r(t)-1\le2p+p^2+\|k_t\|^2`$. Also $n(t)\le C e^{-\gamma t}$, and
$n(s)/n(t)\ge C^{-1}e^{t-s}$ for $s\le t$ by integrating $r\ge1-2\sqrt\alpha n$.

Set $m(t)=\sup_{u\ge t} c(u)$ and $E_t=m(t/2)^\beta+e^{-\gamma t/2}$. On an interval of length $L=\min(t/2,\epsilon/E_t)$ preceding $t$, (24) and Cauchy–Schwarz give $`\|g_s-g_t\|^2\le C L E_t\le1`$ for a fixed sufficiently small $`\epsilon>0`$. Thus $`\langle g_s,g_t\rangle\ge1/2`$. Since $B(t,s)\ge c(t)D(t,s)$, (21) and the lower bound for the ratio of norms imply $`\langle k_t,g_t\rangle\ge C^{-1} c(t)L`$. Combining with (24) gives

```math
 c(t)\le C(c(t)^\beta+e^{-\gamma t})(t^{-1}+E_t).
```

If $`c(t)^\beta< e^{-\gamma t}`$ the contact mass is already exponentially small. Otherwise divide by $c(t)^\beta$ and take fourth powers. Taking the supremum over all later times gives

```math
 m(t)\le C(t^{-4}+m(t/2)^3)
```

for large $t$. As $m\to0$, the second term with its constant is eventually at most $m(t/2)/32$. Dyadic iteration gives $m(t)=O(t^{-4})$. By (24), $`\|g_{2t}-g_t\|=O(t^{-1})`$. The dyadic sequence converges strongly to a unit vector, impossible since $g_t$ is supported on a set of vanishing measure (so it converges weakly to zero). This proves the inequalities of (1) with the limsup in place of the limit. Equations (2)–(3) follow from (13) and these inequalities. Section 10 proves existence of the contact limit at positive rate.

## 6. A test for a rate below the bulk edge

The following identity uses only the history of the scalar process and its response. In particular it does not weight a Hessian eigenvector by its multiplicity. Take $n(t)\to0$ and $c(t_j)\to c\in(0,1)$, allowing $`r_*=0`$. Form the vector of older response contributions

```math
 z_{j,T}=\frac{1}{n(t_j)}\int_0^{t_j-T} B(t_j,s)q_s\,ds .
```

Choose a subsequence on which $`\langle k_{t_j},g_{t_j}\rangle`$ and $`\|k_{t_j}\|^2`$ converge. Let $u$ and $v_2$ be the successive limits, first $j\to\infty$ then $T\to\infty$, of $`\langle z_{j,T},g_{t_j}\rangle`$ and $`\|z_{j,T}\|^2`$. They exist by (22), which holds also at zero rate by Sections 2–3. Only force correlations and $B$ are needed to compute these scalar quantities. With $`a=a_c(r_*)\in[c,\sqrt c]`$, one has

```math
 \begin{split}
 r_*&=(1-a)^2-2(1-a)u+v_2=(1-a)(1-c/a),\\
 2(1-a)u-v_2&=(1-a)(c/a-a),\\
 (1-\sqrt c)^2-r_*&=\frac{(\sqrt c-a)^2}{a}
 =\frac{a[2(1-a)u-v_2]^2}{(1-a)^2(\sqrt c+a)^2}.
 \end{split}
\tag{25}
```

Indeed $`w_{t_j}=(1+p)g_{t_j}-k_{t_j}`$, the recent part of $k$ is (22), and (19) solves $`a^2-(1+c-r_*)a+c=0`$. Expanding the norm and rearranging proves all three identities. Thus the edge is attained if the older vector vanishes in this limit. A rate strictly below the edge requires a strictly positive $2(1-a)u-v_2$. At zero rate one necessarily has

```math
 \lim_{T\to\infty}\limsup_{j\to\infty}
 \|z_{j,T}-(1-c)g_{t_j}\|=0
\tag{26}
```

since $`w_{t_j}\to0`$ and $a_c(0)=c$. Conversely (26) implies $`\sqrt{r_*}=a-c`$ and therefore $`r_*=0`$ since $`a-c=r_*a/(1-a)`$ and $`\sqrt{r_*}\,a/(1-a)\le\sqrt c<1`$.

For example, if $`c(t)\to c<1`$ with $`c>0`$ along each member of a sequence of densities and $c\uparrow1$, then $`r_*=o((1-c)^2)`$ implies (26) with the norm divided by $1-c$ tending to zero in the additional density limit. This uses $`a-c\le\sqrt c\sqrt{r_*}`$. Hence an exponent strictly larger than the bulk prediction needs a specific leading cancellation by older response. Exponential decay of $B$ alone as in (20) does not exclude this, because the integrand is amplified by $n(s)/n(t_j)$. Equation (25) constrains the slow contribution. Its size and the number of modes responsible remain undetermined.

## 7. Sharp order at low density

Let $\alpha\downarrow0$. Equation (13) gives $`1-r_*=O(\sqrt\alpha)`$ and $`\|w_t-g_t\|\le\sqrt{\alpha/2}`$. Moreover $`\|\dot g_t\|\le C\sqrt\alpha`$ uniformly, from

```math
 \dot g_t=I_t k_t-I_t L_t w_t+(r-1-p)g_t ,
\tag{27}
```

(7), $p\le\sqrt2\alpha$ and $`\|k_t\|\le p+\sqrt{\alpha/2}`$. All constants in this section are independent of sufficiently small $\alpha$. We also have $`\|f_t\|\le C\sqrt\alpha`$ by integrating $`\|v_t\|=\sqrt r\,n`$ with the lower rate bound in (13).

Here is a uniform lower bound on the initial change of direction over times of order $1/\sqrt\alpha$. Use $d\mu_0=d\mu/\alpha$ and consider

```math
 S=\{-1/4\le x\le-1/8,\ W(g_0)<-3\}.
```

Its $\mu_0$ measure is a fixed positive constant. On $S$, $`\sqrt\alpha\,g_0=-x/\sqrt2`$ is strictly between $1/16$ and $1/4$. For $0\le t\le b/\sqrt\alpha$, $`\|g_t-g_0\|\le Cb`$ and $`\|w_t-g_0\|\le C(b+\sqrt\alpha)`$. Thus the $L^2(\mu_0)$ norm of $`\sqrt\alpha(g_t-g_0)`$ is at most $Cb$, and the Gaussian $`W(w_t)-W(g_0)`$ has variance at most $C^2(b+\sqrt\alpha)^2$. By Chebyshev on the indicated finite $x$ interval, first choosing $`b>0`$ small, then $\alpha$ small, at each such time at least half of $S$ in measure satisfies

```math
 0<\sqrt\alpha\,g_t\le1/4,\qquad L_t w_t\le-2 .
```

Here $`|\langle f_t,w_t\rangle|\le C\sqrt\alpha`$. On this subset $I_t=1$, $k_t\ge0$ and $1+p-r\le 2\sqrt\alpha$ for small $\alpha$. Hence (27) gives $\dot g_t\ge1$ there for almost every time. It follows that $`\int_0^\infty\|\dot g_t\|^2dt\ge C_0\sqrt\alpha`$ for some $`C_0>0`$. As $r(0)=1$, (13) gives
$`r_*\le1+2\sqrt2\alpha-2C_0\sqrt\alpha`$.
This proves the two-sided order. It also shows $`\liminf_{t\to\infty}c(t)\ge C_1\alpha`$ for some absolute $`C_1>0`$ at sufficiently small $\alpha$. Indeed $(1-\sqrt{r(t)})^2\le(105\alpha)^{1/4}c(t)^{3/4}$ by (23) with its explicit moment constant. In particular the zero-density single-pair calculation by itself misses the order of the terminal correction.

## 8. Finite-time construction and dependence on density

Here are details to avoid assuming solvability or convergence of a terminal approximation. Work on a separable probability space of countably many independent normals, and use $H=L^2(\mu_0)$ with $`\mu_0=e^x dx\,dP`$. Choose a linear isonormal family $W_0$ on $H$ by mapping an orthonormal basis to the normals. On the nonnegative cone in $H$ define

```math
 b(F)=x+\sqrt\alpha W_0(F)+\alpha\|F\|_H^2/2,\quad
 Q(F)=(-b(F)-F)_+,\quad P(F)=\alpha\int Q(F)d\mu_0 ,
```

```math
 \mathcal V(F)=Q(F)+P(F)F+\sqrt\alpha\,J(Q(F)),\qquad
 (J(Q),a)_H=\int Q W_0(a)d\mu_0 .
\tag{28}
```

The letter $J$ in (28) denotes a linear map, distinct from the killing coefficient in (4). It is needed only on functions supported in the indicated cavity sets $`\{b(F)<0\}`$ or their finite unions. Equation (7) gives boundedness of this linear functional there. For $`\|F\|_H,\|\widetilde F\|_H\le R`$, the difference of the two forces vanishes outside the union of two such sets, each of $\mu_0$ measure one. On their union the absolute difference is bounded by

```math
 |F-\widetilde F|+\sqrt\alpha|W_0(F-\widetilde F)|
 +\alpha R\|F-\widetilde F\|_H .
```

The Gaussian term has $L^2$ norm there at most a constant times $`\|F-\widetilde F\|_H`$ by the tilt calculation, also for non-unit arguments. This proves local Lipschitz bounds for $Q,P,\mathcal V$, including variation of $\alpha$ on compact subintervals of $(0,\infty)$ by the same estimate. Also $`\|Q\|_H\le\sqrt2`$, $0\le P\le\alpha$ and $`\|\mathcal V(F)\|_H\le C_\alpha(1+\|F\|_H)`$.

**Euler construction.** Start at $F_0=0$ and take steps
$`F_{i+1}=F_i+\eta\mathcal V(F_i)`$ with $`0<\eta<1/(1+\alpha)`$. We show the iterates stay nonnegative. Use $`q_i=Q(F_i)`$, $`I_i=1_{\{b(F_i)+F_i<0\}}`$, $`p_i=P(F_i)`$ and $`c_i,\kappa_i`$ as before. For $`i>j`$ put $G^J_{j+1,j}=1$ and use the triangular recursions

```math
 \begin{split}
 G^J_{i+1,j}&=(1-\eta(\kappa_i+J_i))G^J_{ij}
       +\eta^2\sum_{j<l<i}M_{il}G^J_{lj},\\
 M_{il}&=\int I_i G^I_{il}I_l\,d\mu .
 \end{split}
\tag{29}
```

These are causal, since row $i$ of the propagators uses only earlier rows of $M$. Write $`G_{ij}=G^0_{ij}`$. Inductively,

```math
 F_i=\eta\sum_{j<i}G_{ij}q_j,\qquad
 \kappa_i=\eta\sum_{j<i} M_{ij}.
\tag{30}
```

Indeed, given the first formula up to $i$, the scalar gap at that step is a function of $x$ and finitely many Gaussian coordinates $`W_0(q_j)`$. Differentiating in $x$ gives slope $`1-\eta\sum_{j<i}G^I_{ij}I_j`$, by the linear recursion or by the discrete Duhamel identity
$`G^I_{ij}=G_{ij}-\eta\sum_{j<l<i}G^I_{il}I_lG_{lj}`$.
Integration by parts gives the second formula of (30). The slope is strictly positive, since it evolves from 1 by the homogeneous recursion with killing $I$, using earlier row sums, and is at least $(1-\eta(1+\alpha))^i$. Thus each gap has a null zero set. Differentiation along a unit Gaussian coordinate $W_0(a)$ gives gap derivative $`\sqrt\alpha\,\eta\sum_{j<i} G^I_{ij}(q_j,a)_H`$. Gaussian integration by parts in (28) and the discrete Duhamel identity then give

```math
 \mathcal V(F_i)=q_i-\kappa_i F_i+\eta\sum_{l<i}M_{il}F_l .
```

This yields the first formula of (30) at $i+1$ by (29). All differentiations concern finite Lipschitz functions of the input coordinates and use the same integrable bounds as in Section 1. The zero row at time 0 initiates the induction. In (29) all coefficients are nonnegative because $c_i\le\alpha$ when $F_i\ge0$. Equation (30) bounds all propagators by 1 by induction, and gives $F_{i+1}\ge0$. In particular $0\le M_{ij}\le\alpha$.

The linearly interpolated iterates converge uniformly in $H$ on each compact time interval to a nonnegative solution of $\dot F=\mathcal V(F)$. Indeed the linear growth estimate bounds them uniformly there, and the integral-equation error of an interpolant is $O(\eta)$ by local Lipschitz continuity. Comparing two interpolants by Gronwall proves the Cauchy property, uniqueness and continuous dependence on $\alpha$.

**Passage to the kernels.** On a compact time triangle the deterministic $G_{ij}$ have increments $O(\eta)$ in either index. The first follows from (29), the second by propagating an impulse from $j-1$ one step to $j$, which gives

```math
 G_{i,j-1}=(1-\eta\kappa_j)G_{ij}+\eta^2\sum_{j<l<i}G_{il}M_{lj}\qquad(i>j).
```

Here injection in column $j$ is at step $j+1$. With diagonal values 1 and interpolation there is a uniformly convergent subsequence by compactness. Call the limit $G$. In (30) the first formula passes to $`F_t=\int_0^tG(t,s)Q(F_s)ds`$ by uniform convergence. The gap $`b(F_i)+F_i`$ converges in $L^2$ on bounded $x$ strips to the continuous-time gap at any converging sequence of grid times. On each strip the mass of a gap interval of length $\epsilon$ is at most a strip-dependent constant times $\epsilon$, uniformly for small mesh by the slope bound. Thus the limiting gaps have no atom at zero. Active indicators converge in $L^1(\mu)$ as well. For $`x<-K`$ the entire mass is at most $\alpha e^{-K}$, and for $`x>K`$ the active mass is bounded by the integral of $\alpha e^x$ times a Gaussian lower-tail probability with uniformly bounded variance and nonnegative shift, which tends to zero uniformly as $K\to\infty$.

These arguments also give continuity of the limiting indicators in $L^1$ and uniform convergence on compact time grids (otherwise extract a convergent sequence of offending times). To pass $G^I$ to the limit use the discrete Duhamel identity. Iterating it gives ordered sums of products of $G$ and intermediate indicators. Terms of order $m$ are bounded by $T^m/m!$ on a triangle of size $T$. For fixed $m$, product differences of the indicators are bounded by sums of individual differences, so these are convergent Riemann sums in $L^1$ on strips of finite measure. The limit is $`G_I=G-G_I I G`$. Multiplying by the endpoint indicators and using the same tail bounds gives convergence of (29) for $M$ and then (4) for $G$. The Duhamel relation is precisely (4) for $G_I$. This proves (4)–(6) with $W=\sqrt\alpha W_0$ on $V$. The Gaussian process $W(F_t)$ has the continuous version given by integrating $W(\dot F_t)$ in time. The scalar equation likewise has an absolutely continuous version by the integral representation.

**Independence of the representation.** Any regular solution yields (28) by (10). For this assertion extend $W/\sqrt\alpha$ isometrically from $V$ to the whole $H$ using extra independent normals if needed, first enlarging the sample space by an independent sequence. The extension on the complement is independent of the driving family. The scalar gap is measurable in $x$ and that family by uniqueness of the scalar Lipschitz Volterra equation, so the extra Gaussian projections of $q_t$ vanish. This proves (28) also on the complement. The Euler observable laws do not depend on the choice of isonormal family. More explicitly, at step $i$ the vectors $`q_0,\ldots,q_i`$ are given by the scalar recursion in $`x,W_0(q_0),\ldots,W_0(q_{i-1})`$. Their Gram matrix is determined by integration against the centered Gaussian law with the previously determined covariance. This determines the enlarged Gaussian law, also for singular covariance, and (29) fixes the next deterministic coefficients. Taking the limit gives uniqueness of the finite-time observables. In this argument the Gaussian space can always be taken separable since the continuous time family is generated in mean square by a countable dense set.

A consequence is that $r(t)$ and $n(t)$ are continuous in density at fixed finite time. On the zero-residual-energy region $`r_*=\inf_{t\ge0}(r(t)+2\sqrt\alpha\,n(t))`$ by (13). Thus if the critical density itself has vanishing residual energy and zero rate, the rate approaches zero through that region by upper semicontinuity, independently of any contact scaling. Neither critical hypothesis is assumed in the finite-time argument. Section 10 will show that the zero-rate hypothesis follows from the other one at a boundary of the positive-residual-energy region.

## 9. A density comparison and a second critical bound

This bound uses the energy at the putative transition instead of the scaling of the final contact number. All estimates are for DMFT with the same time units. Fix an arbitrary reference density $`\alpha_0>0`$, use a subscript 0 for its solution, and let $\alpha$ be nearby. Write $\delta=|\log(\alpha/\alpha_0)|$ and

```math
 H_0(t)=\int_0^t\exp\left(2\int_s^t p_0(u)du\right)ds .
```

There are constants $`C,\epsilon>0`$ uniform in this neighborhood such that

```math
 \int_0^t |n_\alpha(s)-n_0(s)|^2ds\le C\delta^2 H_0(t)
 \quad\text{if}\quad \delta\sqrt{t H_0(t)}\le\epsilon .
\tag{31}
```

To see this, shift the initial gap coordinate to $z=x+\log\alpha$. Both problems now live in $`L^2(e^z dz\,dP)`$ with a single fixed isonormal family $W$ on the whole space. This coupling is legitimate by Section 8. Explicitly, $T_\alpha F(z)=F(z-\log\alpha)$ multiplies the norm in (28) by $\sqrt\alpha$, so choose $`W_0(F)=W(T_\alpha F)/\sqrt\alpha`$ there. The translated equations for either parameter $\beta=\alpha,\alpha_0$ are

```math
 h_\beta=z-\log\beta+W(f_\beta)+\|f_\beta\|^2/2+f_\beta,\qquad
 \langle\dot f_\beta,d\rangle=\langle q_\beta,d\rangle+
 \int q_\beta W(d)e^z dz\,dP+p_\beta\langle f_\beta,d\rangle .
```

Use $\Delta$ for the difference of the two solutions. Put $`Y=\|\Delta f\|^2`$, $`X(t)=\int_0^t\|\Delta q\|^2ds`$. Testing with $\Delta f$ and polarizing the displacement terms gives the exact identity

```math
 \tfrac12 Y'=\langle\Delta q,\Delta h\rangle+
 \log(\alpha/\alpha_0)\Delta p+\tfrac12(p_\alpha+p_0)Y .
\tag{32}
```

The first pairing is integrated only over the union of active sets. It is at most $-X'$ by the scalar negative-part inequality. This union has measure at most $\alpha+\alpha_0$ by (7), so $|\Delta p|\le K\sqrt{X'}$ for a common constant $K\ge1$. Young's inequality gives

```math
 (Y+X)'\le K^2\delta^2+(2p_0+K\sqrt{X'})(Y+X).
```

An integrating factor and Cauchy–Schwarz yield
$Y(t)+X(t)\le K^2\delta^2 H_0(t)\exp(K\sqrt{tX(t)})$.
At a first crossing of $K\sqrt{tX(t)}=1$ this would imply $1\le e K^4\delta^2 t H_0(t)$. Since $t H_0(t)$ is increasing, choosing $`\epsilon<1/(\sqrt e K^2)`$ excludes a crossing throughout the interval in (31). Thus $Y+X\le e K^2\delta^2 H_0$, which proves (31) by the reverse triangle inequality. Here $e$ in the numerical constants is Euler's number.

**Conditional application.** Take $`\alpha_0=\widehat\varphi_J/2`$ and assume just the following two-sided critical decay estimate, for some $`b>0`$:

```math
 n_0(t)\asymp t^{-b}\qquad\text{or equivalently}\qquad e_0(t)\asymp t^{-2b}.
\tag{33}
```

For large $T$ such that

```math
 \delta\sqrt{2T H_0(2T)}\le\epsilon,\qquad
 \delta\sqrt{H_0(2T)/T}\le\epsilon_1 T^{-b}
\tag{34}
```

with $\epsilon_1$ sufficiently small, (31) and monotonicity of $n_\alpha$ imply
$`n_\alpha(T/2)\le C_1 T^{-b}`$ and $`n_\alpha(T)\ge C_2 T^{-b}`$. For the first inequality take a point of small difference on $[T/4,T/2]$, and for the second on $[T,2T]$. Average (13) on $[T/2,T]$ to get

```math
 r_*(\alpha)\le\frac2T\log\frac{n_\alpha(T/2)}{n_\alpha(T)}
             +2\sqrt\alpha\,n_\alpha(T/2)
 \le C_3(T^{-1}+T^{-b}).
\tag{35}
```

This yields the following bounds, where $\gtrsim$ allows a positive constant independent of $\delta$. As $\delta$ is asymptotically proportional to the distance in scaled density, the power exponents are the same in either variable.

* For $`b>1`$, pressure is integrable by (7), so $H_0(t)=O(t)$. Taking $T$ a small constant times $\delta^{-1/b}$ gives $\tau_E\gtrsim\delta^{-1/b}$. Also $e_\alpha(\infty)=O(\delta^2)$ on either side by the bound at $T/2$.
* For $b=1$, put $`P=\limsup_{t\to\infty}t p_0(t)<\infty`$. For each $`P'>P`$ different from $1/2$, direct integration gives $H_0(t)=O(t^{\max(1,2P')})$ for large $t$. Choose $T$ a small constant times $\delta^{-2/(1+\max(1,2P'))}$. Then $\tau_E\gtrsim T$, so any power exponent is at least $\min(1,2/(1+2P))$.
* For $`0<b<1`$, $H_0(t)\le t\exp(Ct^{1-b})$ at large times. Taking $T$ a sufficiently small constant times $`[\log(1/\delta)]^{1/(1-b)}`$ gives $`\tau_E\gtrsim[\log(1/\delta)]^{b/(1-b)}`$.

Thus every two-sided critical power law (33) would imply divergence. The estimate for $`b>1`$ is a lower bound on the time scale even if a very slow component has very small weight. None of these implications establishes (33).

## 10. Stability and divergence at a continuous transition

A positive terminal rate is stable under small density changes. This yields divergence at a continuous transition independently of the critical decay and contact laws. The Hilbert space and coupling in Section 9 are used throughout this section. In this representation (10) holds for every vector of the whole space. Its adjoint term is defined by duality on functions supported on the cavity set. Use the original notation for a fixed reference density, with $x=z-\log\alpha$.

### 10.1. A positive rate fixes the terminal contact set

Suppose $`r_*>0`$. Then $f_t\to F\ge0$ in norm, with

```math
 \limsup_{t\to\infty}\frac{\|F-f_t\|}{n(t)}
 \le\frac{1}{\sqrt{r_*}} .
\tag{36}
```

Indeed the remaining length is $`\int_t^\infty\sqrt r\,n\,ds=\int_t^\infty(-n')/\sqrt r\,ds`$. Set $`b_F=x+W(F)+\|F\|^2/2`$, $`h_F=b_F+F`$ and $`K=\{h_F=0\}`$. The force at $F$ vanishes by (28), hence $h_F\ge0$ almost everywhere. Up to null sets $`K\subset U_F=\{b_F<0\}`$ since $F\ge0$ and $b_F$ has no atom at zero. On $K$,

```math
 \|1_K h_t\|\le C n(t)
\tag{37}
```

by (36), the tilt at $F$, and the formula for the difference of the gaps. Also $`\mu(\{I_t=1\}\setminus K)\to0`$. In detail, $`U_t\to U_F`$ in symmetric difference by convergence on bounded strips and the same uniform tail estimate as in Section 8. On $U_F$ the gap converges in $L^2$, and $`h_F>0`$ on $U_F\setminus K$.

It remains to exclude a macroscopic set of contacts approached from the positive side. Fix a sequence with $`c(t_j)\to c_0`$, so $`0<c_0<1`$ by Sections 4–5, and a fixed lag $`L>1`$. From $\partial_tG=pG-B$ and (17),

```math
 G(t_j,t_j-L)\longrightarrow 1-c_0\int_0^L d_{c_0}(s)ds\ \ge\ 1-c_0 .
```

On $`\{I_{t_j}=0\}`$ the integral of $G-G_I$ at those arguments tends to zero. Indeed $`G-G_I=G_I I G`$, and the integral is at most $`\int_{t_j-L}^{t_j}\mu(I_{t_j}=0,I_s=1)ds`$ by (15)–(16). Thus except on a set of vanishing measure in that inactive set, $`G_I(t_j,t_j-L)\ge(1-c_0)/2`$. With $`d_j=g_{t_j-L}`$, integrate (11) over the subinterval $`[t_j-L-\delta_0,t_j-L]`$ using the restart bound in Section 4, where $\delta_0$ is the short interval used in (16). All other contributions are nonnegative. Hence on these inactive paths

```math
 A_{t_j}(d_j)\ge C_0(1-c_0)n(t_j-L)
```

with $`C_0>0`$ independent of $L$. For any fixed $`R>0`$, Gaussian integration by parts with the clipped function $\min(0,\max(-R n(t),h_t-R n(t)))$ gives

```math
 \int_{\{0<h_t<Rn(t)\}} A_t(d_j)d\mu\le C R n(t)\quad(t=t_j).
```

Indeed the function is supported where $`b_t<R n(t)`$, a set of mass $\alpha e^{Rn(t)}$ with the same Gaussian tilt, and $`\|f_t\|`$ stays bounded. For each fixed $R$ the constant is independent of $R,L$ for sufficiently large $j$. The endpoints have zero measure by the slope bound. It follows from (37) that

```math
 \limsup_j\mu(K\cap\{I_{t_j}=0\})
 \le C/R^2+C'R e^{-r_*L}/(1-c_0).
```

Take $L\to\infty$ and then $R\to\infty$. Every sequence has a subsequence with a limiting contact mass. We have proved for the entire trajectory that

```math
 I_t\longrightarrow 1_K\quad\text{in }L^1,\qquad
 c(t)\longrightarrow c_\infty=\mu(K)\in(0,1).
\tag{38}
```

### 10.2. An exact terminal eigenvalue that includes slow directions

Assume $n(t)\to0$ and $f_t\to F$ strongly. The second property is automatic at positive rate by (36). Use $K$ as in Section 10.1. Let $H_K$ be the subspace of the coupled Hilbert space supported on $K$. For $d\in H_K$ define $T_F d$ in the whole space by

```math
 \langle T_F d,a\rangle=\langle d,a\rangle+\int_K d\,L_F a\,d\mu,\qquad
 L_F a=W(a)+\langle F,a\rangle .
```

By (7) at $F$, $`\|T_F\|\le1+\sqrt\alpha`$. Define the positive self-adjoint operator $`\mathcal A_F=T_F^* T_F`$ on $H_K$. It is formed from the linearized gap variation on the limiting contacts. The following statement concerns this DMFT operator, without an identification of its spectral multiplicities with those of a microscopic Hessian.

**The half-rate $`r_*`$ is the smallest eigenvalue among those of $\mathcal A_F$ admitting a nonzero nonnegative eigenvector.** At positive rate it is the only such eigenvalue, and a corresponding eigenvector is strictly positive almost everywhere on $K$. In particular this test for a slow direction uses no eigenvalue-counting measure. There is also a variational bound, with a constant uniform for $\alpha$ in any fixed compact subinterval of $(0,\infty)$,

```math
 C_1\sqrt{r_*}\le
 \sigma:=\inf_{\substack{d\in H_K,\ d\ge0\\\|d\|=1}}\|T_F d\|
 \le\sqrt{r_*}.
\tag{39}
```

Thus $\sigma=0$ characterizes zero rate in this setting. If $\sigma$ vanishes with a power as the density approaches jamming through positive-rate states, the exponent of the time is twice that power.

To prove the statement, extract a sequence of differentiability times $t_j\to\infty$ such that $`\|\dot g_{t_j}\|\to0`$ by (13) and $`g_{t_j}\rightharpoonup g`$ weakly by boundedness. The active sets have vanishing mass outside $K$ by the argument after (37), which uses only strong convergence and zero residual energy. Thus $g\ge0$ and $g\in H_K$. In addition (10) gives $`w_{t_j}\rightharpoonup T_Fg`$. Indeed for each fixed test vector $a$, $`1_{U_t}L_t a`$ converges strongly to $`1_{U_F}L_F a`$ by the tilt, convergence of $f_t$, and symmetric difference convergence of the sets. The Gaussian fourth moments are uniformly bounded on these sets, so integrals of squares on their differences vanish.

We record a uniform estimate. For any nonnegative unit vector $d$ supported on a cavity set $U_F$ with
$`|\int d L_F d\,d\mu|\ge1/2`$,
one has $`\int d\,d\mu\ge m>0`$. The part where $`|L_F d|>M_0`$ contributes at most $`(\alpha\mathbb E[Z^2 1_{\{|Z|>M_0\}}])^{1/2}`$ for a standard normal $Z$. Choose $M_0$ to make this less than $1/4$, then take $m=1/(4M_0)$. The constant is uniform in the density range indicated above and in $F$.

If $`r_*=0`$, (10) and $`\|w_t\|\to0`$ allow this estimate for $g_t$ with $F$ replaced by $f_t$. Hence $\langle g,1_K\rangle\ge m$ by Cauchy–Schwarz on the support outside $K$. Thus $g\ne0$ and $T_Fg=0$. Since $\mathcal A_F$ is positive semidefinite, this proves the minimality claim and (39) at zero rate.

For $`r_*>0`$, (38) applies. For every measurable $E\subset K$ of positive measure, (16) gives
$`\langle 1_E,g\rangle\ge\eta(\mu(E)-C\eta)>0`$ for sufficiently small $`\eta>0`$. Thus $g$ is strictly positive almost everywhere on the positive-measure set $K$. Now the normalized force equation reads $`\dot g_t=r(t)g_t-I_t(w_t+L_t w_t)`$. Test it against any $d\in H_K$. In this pairing $I_t$ can be dropped with an error tending to zero by (38), since $`\|d(1-I_t)\|\to0`$ and $`\|1_K L_t w_t\|`$ is bounded by the tilt at $F$ and $f_t\to F$. Also $L_t$ can be replaced there by $L_F$ since the difference is a constant of magnitude at most $`\|f_t-F\|\|w_t\|`$. Weak convergence now gives

```math
 r_*\langle d,g\rangle=\langle T_F d,T_F g\rangle .
\tag{40}
```

This is the eigenvalue equation, and every other nonzero nonnegative eigenvector has strictly positive inner product with $g$. Self-adjointness forces its eigenvalue to agree. In particular the eigenvalue can be strictly below the trace edge only with the history deficit quantified in (25).

For (39), the unit vector $`g/\|g\|`$ gives the upper bound. For an admissible $d$ with $`\|T_F d\|\le1/2`$, testing against $d$ gives the hypothesis of the uniform estimate, so $`\int_K d\,d\mu\ge m`$. By (16) and (38), the mass in $K$ where $`g_t<\eta`$ is at most $C\eta+o(1)$, with $C$ uniform on the given density interval by the proof of (16). Cauchy–Schwarz shows that for a fixed sufficiently small $\eta$, $\langle g,d\rangle\ge\eta m/2$. Now (40) gives $`\|T_Fd\|\ge\sqrt{r_*}\langle g,d\rangle/\|g\|`$, where $`\|g\|\le1`$. The case $`\|T_Fd\|>1/2`$ uses $`r_*<1`$. This proves (39).

### 10.3. Openness and the critical consequence

There exist a neighborhood of $(\alpha,F)$ and a number $`\lambda>0`$ such that for each parameter and nonnegative state in this neighborhood the velocity in (28), in the shifted coordinates, satisfies

```math
 \|\mathcal V\|\ge\lambda\|Q\|.
\tag{41}
```

Otherwise choose parameters and states approaching $(\alpha,F)$ with nonzero force and velocity-to-force ratio tending to zero. Their unit force vectors have a weakly convergent subsequence. Their active sets have vanishing mass outside $K$ by the same strip and gap argument as in Section 10.1, which also works when the constant shift $-\log\alpha$ varies. The Gaussian tail argument in Section 10.2 again bounds the integrals of the unit forces below by $m$. Their limit $d$ is thus nonzero, nonnegative and supported on $K$. Passing to weak limits in (28) as above gives $T_Fd=0$, contradicting (39).

Choose a ball about $F$ of radius $\rho$ and a parameter interval where (41) holds. By finite-time continuity in the common coordinates, all sufficiently nearby densities reach $`\|f_t-F\|<\rho/3`$ and $`n(t)<\lambda\rho/3`$ at one common large time. Continuity here follows also by applying the local Lipschitz estimates in Section 8 directly with the shift $-\log\alpha$. Until any exit the remaining path length is at most $n(t)/\lambda$, by $`-n'=\|\dot f\|^2/n`$ and (41). An exit is impossible. Thus $`r_*\ge\lambda^2`$ throughout a smaller density interval.

In particular the set of positive rates is open. Suppose the jamming density is approached by densities with positive residual energy and the residual energy **at** jamming is zero. Openness forces $`r_*(\widehat\varphi_J)=0`$. Upper semicontinuity from Section 8 proves

```math
 \lim_{\widehat\varphi\uparrow\widehat\varphi_J}r_*(\widehat\varphi)=0,
 \qquad
 \lim_{\widehat\varphi\uparrow\widehat\varphi_J}\tau_E=+\infty .
\tag{42}
```

This needs neither a power law at jamming nor a hypothesis about the contact number. It allows zero rates below jamming. A discontinuous onset with positive residual energy at the threshold itself is not covered by this implication. In the special case $\widehat\varphi_J=4$, (14) supplies the endpoint hypothesis and (2) bounds a power exponent from above by 2.

## Verification scope

Run the accompanying Python 3 script with `python3 verify_all.py`. It uses exact integer and rational arithmetic, with explicit exceptions also under optimization. The checks cover Gaussian moment identities, the triangular response and restart formulas for all seven-step switching masks at three parameter choices, the dissipation and normalization algebra, the Catalan recursion, the rate deficit, the density comparison identity and the terminal gap expansion. Two deliberate errors must be rejected. The finite masks and matrices test identities only. The existence, compactness, asymptotic estimates and eigenvector arguments are analytical and require the proof above.
