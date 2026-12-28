# A single optical mode has a strict phase–loss gap at 90% transmission (OP-0039, issue #10890)

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status.** Full solution. The answer is **no**. The upper bound is analytic. A separate construction shows how close to one both ratios can get.

## 1. Result

Write $p=9/10$ for the nominal intensity transmission and $q=1-p=1/10$. For a pure probe $|\psi\rangle=\sum_{n=0}^N c_n|n\rangle$ of norm one define

```math
s(\psi,N)=\frac12\left(\frac{F_{\phi\phi}}{36N}
                  +\frac{9F_{\eta\eta}}{100N}\right),\qquad S_N=\sup_\psi s(\psi,N).
```

Both derivatives are at $(\phi,\eta)=(0,p)$ with the probe held fixed. The receiver has just the transmitted mode.

> **Theorem 1.** For every $N\ge1$ and arbitrary complex coefficients, $S_N\le 1-10^{-44}$. In particular $\limsup_N S_N<1$.
>
> **Theorem 2.** There are pure probes for which the liminf of **each** ratio is greater than $0.9999906$. Consequently
>
> $$0.9999906<\liminf_N S_N\le\limsup_N S_N\le 1-10^{-44}.$$

The constants need not be sharp. Theorem 1 settles the question by itself.

**Idea.** After a phase change on the discarded mode, the two normalized derivatives of a purification are a vector and $i$ times that vector. If both output QFIs were nearly maximal, a certain partial trace onto the discarded mode would have to be small. This partial trace is the attenuation of a commutator on the input. Purity forces two displaced matrix elements of the commutator to have large integrated magnitude. An analytic interpolation estimate transfers that constraint through the attenuation with constants independent of $N$.

## 2. Information lost on tracing out a mode

Use annihilation operators $b,a$ on the transmitted and discarded modes $B,E$, respectively. On a single mode we also write $a$ for the annihilation operator and $\hat n=a^\dagger a$. At the nominal point the isometry is

```math
U|n\rangle=\sum_{\ell=0}^n\sqrt{\binom n\ell p^{n-\ell}q^\ell}
  |n-\ell\rangle_B|\ell\rangle_E,\qquad \Psi=U\psi.
```

The probe density operator is $P=|\psi\rangle\langle\psi|$. Write $\mu=\langle\hat n\rangle_P$ and $V=\operatorname{Var}_P\hat n$. The map $\Lambda_q(A)=\operatorname{Tr}_B U A U^\dagger$ transmits fraction $q$ to $E$. The state in the question is the other marginal, with $p$ replaced by $\eta$ and the input amplitudes multiplied by $e^{in\phi}$.

For a derivative vector $v$ of a purification let $\Pi_B$ be real orthogonal projection onto the real subspace of vectors $H_B\Psi$ with $H_B$ Hermitian. The inner product is $\operatorname{Re}\langle u|v\rangle$. Tensor identities on unused factors are implicit. The symmetric logarithmic derivative $L$ of the transmitted state $\rho$ satisfies

```math
2\operatorname{Re}\langle H_B\Psi|v\rangle
=\operatorname{Tr}(H_B\dot\rho)
=\operatorname{Re}\langle H_B\Psi|L\Psi\rangle .
```

Thus $\Pi_B v=L\Psi/2$ and $F=4\|\Pi_B v\|^2$. For a kernel of $\rho$, the kernel-to-kernel derivative vanishes by the purification formula, and the corresponding block of $L$ can be set to zero. All projections here can be taken in the two cutoff spaces.

Set $n_B=b^\dagger b$, $n_E=a^\dagger a$ and

```math
T=\frac{q n_B-p n_E}{\sqrt{pq}}\Psi,\qquad
\|T\|^2=\mu,\qquad
v_\eta=\frac{T}{2\sqrt{pq}},\qquad
v_\phi=i\sqrt{p/q}\,T . \tag{1}
```

Indeed the multiplier in $T$ is $(qn-\ell)/\sqrt{pq}$ with $\ell|n\sim\operatorname{Bin}(n,q)$. Differentiating the binomial amplitudes gives $v_\eta$. Multiplying each loss branch by $e^{-i\ell\phi/q}$ leaves the transmitted state unchanged and gives $v_\phi$. In particular

```math
pq F_{\eta\eta}=\|\Pi_B T\|^2,\qquad
\frac{q}{4p} F_{\phi\phi}=\|\Pi_B(iT)\|^2,\qquad
D:=\mu-Ns(\psi,N)=\tfrac12\big(\|T-\Pi_B T\|^2+\|iT-\Pi_B(iT)\|^2\big). \tag{2}
```

This gives the two individual bounds by $\mu/N$. More generally take a branch phase $e^{-ih\ell\phi}$ and subtract the mean generator by a global phase. Projection cannot increase norm, so

```math
F_{\phi\phi}\le4\min_h\big[(1-hq)^2 V+h^2pq\mu\big]
=\frac{4p\mu V}{qV+p\mu} . \tag{3}
```

For $\mu>0$ the minimum occurs at $h=V/(qV+p\mu)$. Both QFIs vanish for vacuum. Hence approach to one would require $\mu/N\to1$ and $V/\mu\to\infty$. Since $V\le N\mu$, we also have $1-s\ge9/[2(N+9)]$.

### A trace norm bound

Put $Y=\operatorname{Tr}_B |T\rangle\langle\Psi|$. For every Hermitian $H_E$, the vector $iH_E\Psi$ is real orthogonal to the range of $\Pi_B$ because operators on the two modes commute. Its real inner products with $T$ and $iT$ are $\operatorname{Im}\operatorname{Tr}H_EY$ and $\operatorname{Re}\operatorname{Tr}H_EY$, respectively. Choose a unitary $H+iK$ on $E$ with $\operatorname{Re}\operatorname{Tr}[(H+iK)Y]=\|Y\|_1$ by polar decomposition. Its Hermitian parts satisfy $H^2+K^2=I$. Applying Cauchy–Schwarz to the two residuals in (2) gives

```math
\|Y\|_1\le\sqrt{2D}\,(\|H\Psi\|^2+\|K\Psi\|^2)^{1/2}=\sqrt{2D}.
```

Define the input and attenuated operators

```math
C=aP,\qquad X=[C,a^\dagger]=aPa^\dagger-\hat nP,\qquad Z=\Lambda_q(X).
```

**Lemma 1.** $Y=\sqrt{p/q}\,Z=3Z$. In particular $\|Z\|_1\le\sqrt{2D}/3$.

*Proof.* Write $\sigma=\Lambda_q(P)$. The binomial coefficients give $bU=\sqrt p\,Ua$, $aU=\sqrt q\,Ua$ and $(n_B+n_E)U=U\hat n$. Thus $\operatorname{Tr}_B(n_B|\Psi\rangle\langle\Psi|)=p\Lambda_q(aPa^\dagger)$, by cycling $b^\dagger$ in the partial trace. Consequently

```math
Z=\Lambda_q(aPa^\dagger)-p\Lambda_q(aPa^\dagger)-n_E\sigma
=q\Lambda_q(aPa^\dagger)-n_E\sigma .
```

The numerator in $\sqrt{pq}\,Y$ is $qp\Lambda_q(aPa^\dagger)-p n_E\sigma=pZ$. $\square$

The discarded mode has so far been used only to bound a projection error. The argument requires neither a loss record nor a common measurement.

## 3. Two large matrix elements before attenuation

Use the full oscillator space for displacement, embedding all finite matrices by zero. Write

```math
W(z)=e^{za^\dagger-\bar z a},\quad A(z)=W(z)^\dagger A W(z),\quad
A_{jk}(z)=\langle j|A(z)|k\rangle,\quad d\nu(z)=d^2z/\pi .
```

We will use three elementary facts,

```math
W(z)^\dagger a W(z)=a+z,\qquad
\int |A_{jk}(z)|\,d\nu(z)\le\|A\|_1,\qquad
(\Lambda_q A)(\sqrt q\,z)=\Lambda_q(A(z)). \tag{4}
```

For completeness, the first identity follows by commuting $a$ through the exponential. For the second, the displaced vectors $W(z)|k\rangle$ resolve the identity with measure $\nu$. Here is a generating function proof. Put $e(u)=\sum_{n\ge0}u^n|n\rangle/\sqrt{n!}$. Normal ordering gives $W(z)e(u)=e^{-|z|^2/2-\bar z u}e(z+u)$. The Gaussian integral of
$\langle e(v)|W(z)e(u)\rangle\langle W(z)e(w)|e(y)\rangle$
is $e^{\bar v y+\bar w u}$, by $\int e^{-|z|^2+Az+B\bar z}\,d\nu=e^{AB}$. Compare coefficients of $u^k\bar w^k$, justified by Gaussian domination on compact parameter sets. Cauchy–Schwarz on each rank-one term of a singular value decomposition now gives the integral bound. For the last identity, $Ue(u)=e(\sqrt p\,u)\otimes e(\sqrt q\,u)$ intertwines the displacements with $W(\sqrt p\,z)\otimes W(\sqrt q\,z)$ on a total set. Trace out $B$.

**Lemma 2.** For every allowed input,

```math
\int\left(|X_{00}(z)|+\tfrac12|X_{10}(z)|\right)d\nu(z)
\ \ge\ \frac{\mu}{\sqrt N}-4 . \tag{5}
```

*Proof.* Suppress $z$ in the entries and write $p_j=P_{jj}(z)$. The two entries are

```math
X_{00}=p_1+z P_{01},\qquad
X_{10}=\sqrt2 P_{21}-P_{10}+z(p_1-p_0).
```

Purity gives $|P_{01}|=\sqrt{p_0p_1}$. Hence
$|P_{01}|+|p_1-p_0|/2\ge(p_0+p_1)/2$.
The terms without $z$ cost at most $1+(\sqrt2+1)/2<4$ after integration by (4).

For a number input $n$, with $u=|z|^2$, we have $p_0=e^{-u}u^n/n!$ and $p_1=p_0(n-u)^2/u$ for $u>0$, by $W(z)|1\rangle=(a^\dagger-\bar z)W(z)|0\rangle$. Radial integrals for general inputs average these formulas with weights $|c_n|^2$ since angular integration removes all cross terms. In the number case,

```math
\int |z|p_0\,d\nu=\frac{\Gamma(n+3/2)}{n!}\ge\sqrt{n+1/2},\qquad
\frac{\int |z|p_1\,d\nu}{\int |z|p_0\,d\nu}
=n+\frac32-2n+\frac{n^2}{n+1/2}=1+\frac1{4n+2}.
```

The inequality follows from $(n!)^2\le\Gamma(n+1/2)\Gamma(n+3/2)$ by Cauchy–Schwarz. Both integrals therefore exceed or equal $n/\sqrt N$, proving (5). $\square$

This is the step where a retained reference could change the conclusion. The reduced probe on one mode would then be allowed to have $|P_{01}|<\sqrt{p_0p_1}$.

## 4. A quantitative bound through attenuation

We next prove an estimate uniform in the input cutoff.

**Lemma 3.** With $X,Z$ as in Lemma 1,

```math
\int\left(|X_{00}|+\tfrac12|X_{10}|\right)d\nu
\le (75\sqrt\mu)^{11/12}(13\|Z\|_1)^{1/12}. \tag{6}
```

*Proof.* For $|t|<1$ use two generating functions of displaced entries,

```math
F_A(t,z)=\sum_{k\ge0}t^k A_{kk}(z),\qquad
G_A(t,z)=\sum_{k\ge0}\sqrt{k+1}\,t^k A_{k+1,k}(z).
```

They converge locally uniformly in $L^1(d\nu)$ by (4). Write $\|\cdot\|_{L^1}$ for this function norm. At $r=|t|$,

```math
\|F_A(t)\|_{L^1}\le\frac{\|A\|_1}{1-r},\qquad
\|G_A(t)\|_{L^1}\le\frac{\|A\|_1}{(1-r)^{3/2}} . \tag{7}
```

Indeed $\sum\sqrt{k+1}\,r^k\le(\sum(k+1)r^k\sum r^k)^{1/2}$.

**Input estimate.** The commutator is essential because $\|X\|_1$ itself can be of order $N$. We have $X(z)=[C(z),a^\dagger]$ since the scalar displacement drops out. Hence

```math
\begin{aligned}
 F_X(t,z)&=(1-t)\sum_{k\ge0}\sqrt{k+1}\,t^k C_{k,k+1}(z),\\
 G_X(t,z)&=\sum_{k\ge0}(k+1)t^k(C_{k+1,k+1}(z)-C_{kk}(z))\\
          &=(1-t)\partial_t F_C(t,z)-F_C(t,z).
\end{aligned} \tag{8}
```

These matrix elements are well defined since displacements of finite number states have finite number moments of every order. Using $\|C\|_1=\sqrt\mu$ and summing the differentiated geometric series gives

```math
\|F_X(t)\|_{L^1}+\tfrac12\|G_X(t)\|_{L^1}
\le\sqrt\mu\left[\frac{|1-t|}{(1-r)^{3/2}}
 +\frac{1}{2(1-r)}+\frac{|1-t|}{2(1-r)^2}\right]. \tag{9}
```

**Attenuated estimate.** For $|w|<1$ and $t=p+qw$ we have

```math
F_Z(w,\sqrt q\,z)=F_X(t,z),\qquad
G_Z(w,\sqrt q\,z)=\sqrt q\,G_X(t,z). \tag{10}
```

By (4) it suffices to apply attenuation to matrix units at the origin. Only $|n\rangle\langle n|$ contributes to $F$, with binomial generating function $(p+qw)^n$. For $G$ only $|n+1\rangle\langle n|$ contributes. The coefficient of $w^k$ is

```math
\sqrt{k+1}\sqrt{\binom{n+1}{k+1}\binom nk}\,q^{k+1/2}p^{n-k}
=\sqrt q\sqrt{n+1}\binom nk q^kp^{n-k}.
```

Finite linear combinations extend by trace norm continuity, since each generating function pairs with a bounded operator and the channel is trace norm continuous. Accounting for $d\nu(\sqrt q\,z)=q\,d\nu(z)$ in (7) gives

```math
\|F_X(t)\|_{L^1}+\tfrac12\|G_X(t)\|_{L^1}
\le\|Z\|_1\left[\frac1{q(1-|w|)}+\frac1{2[q(1-|w|)]^{3/2}}\right]. \tag{11}
```

**Interpolation.** Set $s_0=x+iy$, $h=|s_0+1|$ and $t=1-2/(s_0+1)$. The half-plane $x>0$ maps into the unit disk. The subdomain $x>9=p/q$ maps into the disk $|t-p|<q$. In fact

```math
1-|t|\ge\frac{1-|t|^2}{2}=\frac{2x}{h^2},\qquad
q(1-|w|)\ge\frac{q(1-|w|^2)}2=\frac{2(x-9)}{h^2}\quad(x>9). \tag{12}
```

Take measurable $u,v$ of modulus at most one, chosen so that $u X_{00}=|X_{00}|$ and $v X_{10}=|X_{10}|$ pointwise. They stay fixed throughout the interpolation. Define the scalar analytic function

```math
J(s_0)=\left(\frac2{s_0+1}\right)^3
 \int\left[u(z)F_X(t,z)+\tfrac12 v(z)G_X(t,z)\right]d\nu(z).
```

By (9), (11) and (12),

```math
\begin{aligned}
|J(s_0)|&\le \sqrt\mu\left[\frac{4\sqrt2}{x^{3/2}h}+\frac{2}{xh}+\frac{2}{x^2}\right] &&(x>0),\\
|J(s_0)|&\le\|Z\|_1\left[\frac4{(x-9)h}+\frac{\sqrt2}{(x-9)^{3/2}}\right] &&(x>9).
\end{aligned} \tag{13}
```

The first bound is uniform on the closed strip $1/4\le x\le37/4$. Since $h\ge x+1$, the first bracket at $x=1/4$ is below $75$ and the second at $x=37/4$ is below $13$. At $s_0=1$ we have $t=0$, the prefactor is one and the interpolation weight of the right boundary is $(1-1/4)/(37/4-1/4)=1/12$. The three-lines inequality gives (6).

For clarity, with positive upper bounds $M_L,M_R$ on the two lines, divide $J$ by $M_L^{1-\theta}M_R^\theta$ where $\theta=(s_0-1/4)/9$. Multiply the quotient by $\exp(\delta(s_0-1)^2)$ for $\delta>0$. On tall rectangles the horizontal sides tend uniformly to zero, and the vertical sides are bounded by $\exp(\delta(33/4)^2)$. Apply the maximum modulus principle, then let $\delta\downarrow0$. Zero bounds follow by continuity. $\square$

## 5. Proof of Theorem 1

For $N<10^4$, (3) gives $1-s\ge9/[2(N+9)]>10^{-44}$. For $\mu/N<99/100$, (2) suffices. Otherwise (5) is at least $(19/20)\sqrt N$. Combining (6) with Lemma 1 and $\mu\le N$ yields

```math
\frac{19}{20}\le 75^{11/12}
 \left(\frac{13}3\sqrt{\frac{2D}{N}}\right)^{1/12},\qquad
1-s\ge \frac DN\ge
\frac{9(19/20)^{24}}{2\cdot13^2\cdot75^{22}}>10^{-44}. \tag{14}
```

The estimate holds pointwise, so taking the supremum and then the limsup preserves the gap. No interchange of optimization and limits is required. $\blacksquare$

## 6. A near-saturating family using only the transmitted mode

For all sufficiently large $N$, put

```math
K=\lfloor N^{1/4}\rfloor,\qquad d=\lfloor\sqrt{4\pi N}\rfloor,\qquad
n_j=N-jd,\qquad
|\psi_N\rangle=\frac1{\sqrt K}\sum_{j=0}^{K-1}|n_j\rangle . \tag{15}
```

Use $|N\rangle$ for any initial cutoffs where $(K-1)d>N$. We have $Kd=o(N)$, $K\to\infty$, $d^2/N\to4\pi$ and $n_j/N\to1$ uniformly. The exact mean and variance are $N-(K-1)d/2$ and $d^2(K^2-1)/12$. This family meets both moment conditions of §2.

Use a different measurement for each parameter. For a real bounded statistic $g$ of a fixed measurement, at the nominal point,

```math
F_{xx}\,\mathbb E[g^2]\ \ge\ (\partial_x\mathbb E[g])^2 . \tag{16}
```

Indeed for POVM density $M$, write the derivative as the integral of $g\operatorname{Re}\operatorname{Tr}(\rho L_x M)$ and apply Hilbert–Schmidt Cauchy–Schwarz to $M^{1/2}\rho^{1/2}$ and $M^{1/2}L_x\rho^{1/2}$ with the first factor weighted by $g$. This includes discrete outcomes.

Both measurements below give a real variable $\theta$ taken modulo $2\pi$. For each fixed integer $k\ge0$ we show

```math
\mathbb E[e^{ik\theta}]\longrightarrow m_k=e^{-\pi k^2/18},\qquad
\frac{\partial_x\mathbb E[e^{ik\theta}]}{b_x}
\longrightarrow ikm_k,\qquad
b_\phi=d,\qquad b_\eta=\frac{2\pi N}{pd}. \tag{17}
```

### 6.1. Transmissivity

Count the transmitted photons $r$. Use $\theta=2\pi(r-pN)/(pd)$, with **nominal** $p$ fixed even when differentiating. The count law averages $\operatorname{Bin}(n_j,\eta)$ uniformly. For $h=2\pi k/(pd)$, a component contributes

```math
e^{-ihpN}(1-\eta+\eta e^{ih})^{n_j}.
```

At $\eta=p$ the oscillatory term $e^{ihp(n_j-N)}=1$. Since
$\log(q+pe^{ih})=iph-pqh^2/2+O(|h|^3)$,
$n_j|h|^3=o(1)$ and $n_jpqh^2/2\to\pi k^2/18$, the component tends to $m_k$. Its derivative is the component times $n_j(e^{ih}-1)/(q+pe^{ih})$. Dividing this multiplier by $b_\eta$ gives $ik+o(1)$. All estimates are uniform in $j$.

### 6.2. Phase

Use the POVM $|e_\alpha\rangle\langle e_\alpha|\,d\alpha/(2\pi)$ on the transmitted cutoff space, where $|e_\alpha\rangle=\sum_{r=0}^N e^{ir\alpha}|r\rangle$ and $0\le\alpha<2\pi$. Its integral is the identity by Fourier orthogonality. Set $\theta=d\alpha$. For $u=kd$,

```math
\mathbb E[e^{ik\theta}]=\sum_{r=0}^{N-u}\rho_{r+u,r}
=\frac{e^{iu\phi}}K\sum_{j=k}^{K-1}
  \sum_{\ell\ge0}\sqrt{P_{n_j}(\ell)P_{n_j+u}(\ell)}, \tag{18}
```

where $P_n$ is the mass function of $\operatorname{Bin}(n,q)$ extended by zero. This follows directly by tracing out the lost photons. In particular the derivative is exactly $iu$ times the moment.

Here are details of the overlap limit in (18). For any of these $n=n_j$, let $\sigma_n=\sqrt{npq}$, $y_\ell=(\ell-nq)/\sigma_n$, and $\gamma(y)=e^{-y^2/2}/\sqrt{2\pi}$. On $|y_\ell|\le M$ with $M$ fixed,

```math
\sigma_n P_n(\ell)=\gamma(y_\ell)+o(1),\qquad
\sigma_n P_{n+u}(\ell)=\gamma(y_\ell-\Delta)+o(1),\qquad
\Delta=k\sqrt{4\pi q/p}.
```

Indeed for $a=\ell/n$ in this window, Stirling's formula gives
$P_n(\ell)=(1+O(n^{-1}))e^{-n H(a)}/\sqrt{2\pi n a(1-a)}$,
where $H(a)=a\log(a/q)+(1-a)\log((1-a)/p)=(a-q)^2/(2pq)+O(|a-q|^3)$. Apply the same estimate with $n+u$ since $\sigma_{n+u}/\sigma_n\to1$ and $qu/\sigma_n\to\Delta$. The errors are uniform because $\min_j n_j/N\to1$. Thus the central sum is a Riemann sum of mesh $1/\sigma_n$ with arbitrary offset. Outside the window Cauchy–Schwarz and Chebyshev bound the overlap by $\sqrt{\Pr_n(|y_\ell|>M)}\le1/M$. Letting $M\to\infty$ gives

```math
\int_{\mathbb R}\sqrt{\gamma(y)\gamma(y-\Delta)}\,dy
=e^{-\Delta^2/8}=m_k .
```

The fraction $(K-k)/K$ tends to one. This proves (17) for phase as well.

### 6.3. Explicit statistic and numerical certificate

Use $g(\theta)=\sum_{k=1}^{20} c'_k\sin(k\theta)$ for **both** measurements. In order of increasing $k$ the integer coefficients are

```text
 19893370  -9788707   6354511  -4592355   3503466
 -2755337   2205528  -1782638   1446682  -1173292
   946603   -755767    593157   -453451    333189
  -230611    145578    -79297     33446     -8273
```

Put
```math
A=\sum_k c'_k k m_k,\qquad
B=\tfrac12\sum_{j,k}c'_jc'_k(m_{|j-k|}-m_{j+k}).
```

By (17) and the sine product identity, $\partial_x\mathbb E[g]/b_x\to A$ and $\mathbb E[g^2]\to B$. In both cases the squared derivative scale divided by the single-parameter bound tends to $\pi/9$,

```math
\frac{d^2}{36N}\to\frac\pi9,\qquad
\frac{pq}{N}\left(\frac{2\pi N}{pd}\right)^2\to\frac\pi9 .
```

The verifier encloses $B>0$ and

```math
0.9999906294 < \frac{\pi A^2}{9B} < 0.9999906295 . \tag{19}
```

Only the 41 moments $m_0,\ldots,m_{40}$ enter. Equation (16) proves Theorem 2. $\blacksquare$

The spacing in (15) equalizes the two limiting Fourier profiles. The statistic uses only a finite number of harmonics, so (17) requires no convergence claim for the full Fisher information of a sequence of distributions. The value in (19) is a lower certificate for the limiting sensitivities. It does not assert optimality of either measurement.

## 7. The individual linear limits are tight

The loss limit is exact at every cutoff. For $|N\rangle$ the count $r$ has score $(r-pN)/(pq)$, with second moment $N/(pq)$. The phase QFI is zero.

For phase alone take $m=\lfloor N^{3/4}\rfloor$ with $2m<N$, and real amplitudes $c_j=h_j/\|h\|_2$ where $h_j=\max(0,m-|j-(N-m)|)$. Extend by zero to all integers. Direct sums give

```math
\sum_j h_j^2=m(2m^2+1)/3,\qquad
\sum_j(h_{j+1}-h_j)^2=2m,\qquad
\sum_j c_j c_{j+1}=1-\frac3{2m^2+1}.
```

Hence $\langle a\rangle/\sqrt N\to1$ by bounding the factors $\sqrt{j+1}$ on the support. Also

```math
\begin{aligned}
\|(a-a^\dagger)\psi\| &=
\left\|\left(\sqrt{j+1}\,(c_{j+1}-c_{j-1})
        +(\sqrt{j+1}-\sqrt j)c_{j-1}\right)_{j\ge0}\right\|_2\\
&\le 2\sqrt{N+1}\sqrt{\frac6{2m^2+1}}+\frac1{\sqrt{N-2m}}\longrightarrow0 .
\end{aligned}
```

The first term uses two unit shifts and the second uses $j\ge N-2m$ wherever $c_{j-1}\ne0$. Write $Q_a=(a-a^\dagger)/(2i)$ and similarly $Q_b$ on the transmitted mode. At phase zero both means vanish. The relations $bU=\sqrt p\,Ua$, $b^2U=pUa^2$ and $[b,b^\dagger]=1$ give

```math
\partial_\phi\langle Q_b\rangle=\sqrt p\,\langle a\rangle,\qquad
\langle Q_b^2\rangle=p\langle Q_a^2\rangle+q/4 .
```

One may measure the compression of $Q_b$ to levels $0,\ldots,N$. The top amplitude is zero, so the first two moments are unchanged. Equation (16) gives $F_{\phi\phi}\ge(1-o(1))\,4pN/q$. Together with (2), this proves asymptotic tightness for phase. Thus separate optimization indeed permits each ratio to tend to one.

## 8. Reproducing the finite benchmark

For comparison, take the proposal's $N=4096$, $d=256$, equal amplitudes on $n_j=3072+jd$ for $0\le j<5$, width $W=1024$, and band $I=\{230,\ldots,485\}$. The following checks use the same bounds as the proposal with a separate implementation.

**Phase.** Write $w_\ell=\|v_\ell\|^2$ for the mass of loss $\ell$, where $v_\ell={}_E\langle\ell|\Psi\rangle$ at zero phase. For nonzero mass let $P_\ell$ be the normalized branch projector as a function of phase, and $V_\ell$ the variance of $n_j$ in that branch. Its derivative $\dot P_\ell$ has two opposite eigenvalues $\pm\sqrt{V_\ell}$ and is otherwise zero, by resolving the derivative of the unit vector into the parallel and orthogonal parts. This includes the zero-variance case. Also $V_\ell\le W^2/4$ by centering on the midpoint of the interval.

Each $\ell\in I$ has a distinct output residue $-\ell\bmod d$. On that residue choose the observable $A=2\dot P_\ell$ at phase zero. The direct sum has norm at most $W$. In $2\operatorname{Tr}(A\dot\rho)-\operatorname{Tr}(\rho A^2)$, a lower bound on QFI by $\operatorname{Tr}\rho(A-L)^2\ge0$, a branch in $I$ contributes $4w_\ell V_\ell$. Outside $I$ the same residues recur. The trace norm bound $\|\dot P_\ell\|_1\le W$ gives at worst $-3w_\ell W^2$. Thus

```math
F_{\phi\phi}\ge4\sum_{\ell\in I}w_\ell V_\ell-3W^2\Pr(\ell\notin I).
```

**Transmissivity.** In the count distribution only, view $n$ as a hidden uniform label. The score for $r$ is the conditional mean of $(r-pn)/(pq)$ given $r$, by differentiation of the mixture. The law of total variance gives count information $\mu/(pq)-\mathbb E[\operatorname{Var}(n\mid r)]/q^2$. The conditional mean minimizes squared error. Decoding $n$ by the nearest $pn_j$ to $r$ has error at most $W$ and succeeds for $|r-pn|<pd/2$. Hence

```math
pq F_{\eta\eta}/N\ge\mu/N-9W^2\Pr(|r-pn|\ge pd/2)/N .
```

**Arithmetic.** Use integer masses $a_{j\ell}=\binom{n_j}\ell 9^{n_j-\ell}10^{N-n_j}$ with common mixture denominator $5\cdot10^N$. To obtain $w_\ell V_\ell$, divide
$\sum_{j<k}a_{j\ell}a_{k\ell}(n_j-n_k)^2$
by $\sum_j a_{j\ell}$ and then by the mixture denominator. Flooring the first quotient is conservative. The verifier finds

```math
F_{\phi\phi}/(36N)\ge0.630450053,\qquad
9F_{\eta\eta}/(100N)\ge0.874997277,\qquad
S_{4096}\ge0.752723665 .
```

Both statistics act only on the transmitted mode. Neither assumes correct identification of the actual branch.

## 9. Scope and relation to previous work

* Ohno Bezerra, Albarelli and Demkowicz-Dobrzanski, [J. Phys. A **58**, 265303 (2025)](https://doi.org/10.1088/1751-8121/ade516), [author manuscript](https://arxiv.org/pdf/2504.02893v2), p. 3 and §§4.1–4.2, give the motivating numerical conjecture and moment conditions. See also [Ohno Bezerra's thesis](https://arxiv.org/abs/2607.03636), §5.2. Theorem 1 rules out exact asymptotic compatibility at the point in OP-0039. Theorem 2 shows that very high scores remain possible. Finite-cutoff normalizations used in numerical optimization can differ from those here.
* Albarelli and Demkowicz-Dobrzański, [Phys. Rev. X **12**, 011039 (2022)](https://doi.org/10.1103/PhysRevX.12.011039), §IV.C and Appendix H.3, obtain a compatible asymptotic channel bound. That bound need not be attainable under the single-mode restriction.
* The relation between lost information and a complementary direction on the environment is familiar from Faist et al., [PRX Quantum **4**, 040336 (2023)](https://doi.org/10.1103/PRXQuantum.4.040336). Section 2 gives the projection argument needed here directly. The quantitative obstruction in §§3–5 uses displaced rank-one matrix elements and analytic interpolation through optical loss.

The result concerns probe compatibility with separate local measurements. It leaves the exact optimal limsup, convergence of $S_N$, and the optimum with a retained mode undetermined here.

## 10. Verification

Run `python3 -I verify_all.py`. The Python standard library suffices. All decisions use integers or rational numbers. The complete stdout is in `verification_output.txt`.

* **A** solves small complex SLD systems exactly. For amplitudes proportional to $a_n/\sqrt{n!}$, factor $\sqrt{p^i/i!}\sqrt{q^\ell/\ell!}$ out of the joint amplitude at $(i,\ell)$. The remaining entries are proportional to $a_{i+\ell}$. The resulting linear systems are over $\mathbb Q(i)$. The code compares two derivative calculations, checks the full SLD and projection residuals, and tests vacuum, absent levels and the false loss-flag model.
* **B–C** check the displacement and attenuation algebra, radial moments, strip bounds, and the rational gap (14). They include checks on matrix units and negative controls for lost factors and insufficient constants.
* **D** verifies finite Fourier identities and encloses (19). Machin's formula $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by taking the argument of $(5+i)^4(239-i)$, with $0<4\arctan(1/5)-\arctan(1/239)<\pi/2$. Alternating sums enclose both arctangents and $e^{-\pi/18}$. The verifier raises the latter to integer squares, rounding outwards at 150 decimal places. All signed sums use the appropriate endpoints.
* **E** works downwards from $\ell=n$ in each binomial law and checks the finite example by pairwise squared differences. **F** checks the separate tightness construction in §7.

The all-cutoff reasoning, the analytic interpolation theorem and the limiting arguments are written proofs. Finite examples are consistency checks. The verifier is not a formal proof assistant.

