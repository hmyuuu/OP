# Roadmap Target

**Collection** · [3D Ising](https://openrsi.foundation/openrsi-physics/ising-3d/)  
**Track and block** · Track 1 — Proof  
**Problem ID** · PC-10886 (event label for this unnumbered row)  
**Focus** · Quantitative bounds on high-temperature magnetic amplitude ratios

## Roadmap checklist

- [x] **Framework and every input.** The simple cubic nearest-neighbor ferromagnet has spins $\pm1$, unit bonds, free boxes, dimensionless uniform field $h$ and $`0\le\beta<\beta_c`$. The proof uses [Lee–Yang zeros](https://doi.org/10.1103/PhysRev.87.410), positivity of spin weights, exact Fourier and polynomial identities, and [Jiang–Newman, Theorems 1 and 2](https://arxiv.org/abs/2210.03602). No numerical value for $\beta_c$ or scaling exponent enters.
- [x] **A priori controllable error estimate.** Write $\chi_j$ for the zero-field $j$-th pressure derivative and $\theta$ for the first Lee–Yang zero modulus in the thermodynamic limit. Before comparison, the enclosures are
  $`A=\chi_4^2/(\chi_2\chi_6)=1/8\ \pm 1/8`$ and
  $`B=\theta^2(-\chi_4)/(6\chi_2)=\pi^2/24\ \pm \pi^2/24`$.
  The half-widths are deterministic worst-case bounds. The analytic argument uses the full zero product with zero truncation error. The bounds apply at each subcritical temperature and to every critical accumulation value.
- [x] **Non-MC and non-bootstrap compliance.** No Monte Carlo or bootstrap numbers, fitted parameters or empirical truncation choices enter.
- [x] **Benchmark comparison and remaining open gap.** The exact independent-spin case tests both upper endpoints. The manuscript compares with the weaker moment bounds and gives additional finite checks. The critical limits, their precise values and a three-digit match to the roadmap table remain open here.

---

# [PC-10886] Solution: Sharp bounds on the sixth-order magnetic response and normalized Lee–Yang edge (3D Ising Track 1)

Huai-Ming Yu

## 1. Statement and error convention

Use the dimensionless pressure $`p_\Lambda(h)=|\Lambda|^{-1}\log Z_\Lambda(h)`$ with

```math
 Z_\Lambda(h)=\sum_{\sigma\in\{-1,1\}^\Lambda}
  \exp\left(\beta\sum_{\langle u,v\rangle\subset\Lambda}\sigma_u\sigma_v
              +h\sum_{v\in\Lambda}\sigma_v\right).
```

Here $\Lambda$ is a nonempty free cube of the simple cubic lattice, each nearest-neighbor bond counted once. Define $`\chi_j=p_\Lambda^{(j)}(0)`$ and let $\theta$ be the modulus of the closest zero. For the infinite lattice take the same derivatives of the limiting pressure, with $\theta$ the Taylor radius at zero. We use the same symbols in both settings. The temperature parameter $\beta_c$ is defined by the onset of spontaneous magnetization.

**Theorem.** In every finite cube at finite $\beta\ge0$, and on the infinite lattice throughout $`0\le\beta<\beta_c`$,

```math
 \boxed{\ \chi_2\chi_6\ \ge\ 4\chi_4^2,\qquad
      \theta^2(-\chi_4)\ \le\ \frac{\pi^2}{2}\chi_2\ }. \tag{1}
```

Both constants are best possible over the stated temperature range, including its uncoupled endpoint. Both inequalities are strict for $`\beta>0`$ in cubes containing a bond and in the subcritical bulk. We give a nonnegative remainder for each. The non-strict finite inequalities work on arbitrary finite ferromagnetic Ising graphs in uniform field.

The combinations $A$ and $B$ above are invariant under a change of field units and an overall rescaling of pressure. In more conventional variables (1) gives

```math
 R=\frac{\chi_2\chi_6}{\chi_4^2}\ge4,\qquad
 r_6=10-R\le6,\qquad
 0<\theta\sqrt{\frac{-\chi_4}{6\chi_2}}\le\frac{\pi}{\sqrt{12}}. \tag{2}
```

The $r_6$ convention is [4, Eq. (4.21)]. The edge here is scaled using the first two nonzero magnetic derivatives, so its normalization is explicit. The bounds on $A,B$ hold without assuming any critical exponent, universality, or convergence as $\beta\uparrow\beta_c$. In particular they hold for both limsup values. They are worst-case enclosures, with no statistical interpretation. They give no positive lower bound on a limiting $A$ or $B$. No numerical estimate of an exponent is claimed.

The method combines two consequences of the same finite spin measure. The zeros give a product in the field. Nonnegative weights give $|Z(h+i t)|\le Z(h)$ for real $h,t$. We integrate the logarithmic difference against two nonnegative kernels. The resulting contributions from zeros far from the origin are exact inverse powers. We have to control the signs of the remaining terms for zeros closer than one imaginary shift.

## 2. Zeros and a shift in imaginary field

List the positive ordinates of the imaginary zeros as $\alpha_j$, with multiplicity, **including all periodic copies**. By the Lee–Yang theorem [1] and even exponential-type factorization [2, Eq. (25)],

```math
 \frac{Z(h)}{Z(0)}=\prod_{j\ge1}(1+h^2/\alpha_j^2),
 \qquad S_k=\frac1{|\Lambda|}\sum_j \alpha_j^{-k}\quad(k=2,4,6).
```

Indeed pairing opposite zeros cancels the genus-one exponential factors, and evenness removes the possible linear exponential. The inverse squares are summable. Differentiation at zero gives

```math
 \chi_2=2S_2,\qquad -\chi_4=12S_4,\qquad \chi_6=240S_6. \tag{3}
```

For real $x$, $`y>0`$ define

```math
 K_y(x)=\frac12\log\frac{(x^2+(y+\pi)^2)(x^2+(y-\pi)^2)}
                                  {(x^2+y^2)^2}.
```

For any $`a>0`$ set $`y_j=\alpha_j/a`$. Then

```math
 \sum_j K_{y_j}(x)=\log |Z(a(x+i\pi))|-\log Z(ax)\le0. \tag{4}
```

At a zero on this line the logarithmic singularity is integrable. For $y\ge2\pi$ the absolute value of $K_y(x)$ is bounded by $C/y^2$ uniformly in $x$. This follows by the centered second difference of $\tfrac12\log(x^2+y^2)$, whose second derivative in $y$ has absolute value at most $1/y^2$. Thus we can integrate the sum against either of the integrable bounded kernels below.

## 3. Two nonnegative Fourier kernels

Define the inverse-power tests and their Laplace polynomials by

```math
\begin{array}{ll}
 P_4(y)=\frac1{3y^2}-\frac1{y^4}, & N_4(t)=(2t^2-t^4)/6,\\
 P_6(y)=\frac1{y^6}-\frac4{5y^4}+\frac2{15y^2},
 & N_6(t)=(t^6-16t^4+16t^2)/120.
\end{array}
```

For either index $j=4,6$, suppress the index when no ambiguity arises. We have

```math
 P(y)=\int_0^\infty e^{-yt}\frac{N(t)}{t}\,dt,\qquad
 H(t)=\frac{N(t)}{4\sinh^2(\pi t/2)},\qquad
 W(x)=\frac1{2\pi}\int_{\mathbb R} e^{itx}H(t)\,dt. \tag{5}
```

The value at $t=0$ is removable. Both $H$ and $W$ are real even Schwartz functions. In particular $`\int_{\mathbb R}W(x)\cos(tx)\,dx=H(t)`$.

**Kernel sign.** Both $W_4$ and $W_6$ are strictly positive for $`x>0`$. For such $x$, close the Fourier contour upwards. The poles are at $2in$ for positive integers $n$. To justify the expansion, first shift to height $2m+1$ using vertical sides at real parts tending to infinity, where the denominator grows exponentially. On the shifted horizontal line its modulus is $4\cosh^2(\pi\mathrm{Re}t/2)$, so the remaining integral is $O((1+m^6)e^{-(2m+1)x})$. The principal coefficient of the reciprocal denominator at each double pole is $1/\pi^2$ and there is no simple-pole term. With $q=e^{-2x}$,

```math
 W_j(x)=\frac1{\pi^2}\sum_{n=1}^\infty q^n[iN_j'(2in)-xN_j(2in)]
       =\frac{c_j}{\pi^2}\frac{q}{(1-q)^{d_j}}\,[xD_j(q)-E_j(q)]. \tag{6}
```

Here $`(c_4,d_4)=(4/3,5)`$ and $`(c_6,d_6)=(8/15,7)`$. The coefficient lists below run from constant to highest degree.

| $j$ | $D_j$ | $E_j$ |
|---|---|---|
| 4 | $3,21,21,3$ | $5,9,-9,-5$ |
| 6 | $6,90,264,264,90,6$ | $12,78,66,-66,-78,-12$ |

In fact $`-N_j(2in)/c_j`$ is $2n^4+n^2$ or $n^6+4n^4+n^2$, respectively. The polynomial $`-iN_j'(2in)/c_j`$ is $4n^3+n$ or $3n^5+8n^3+n$. Summing powers by $`q\,d/dq`$ gives the two lists.

Both $D$ are positive on $[0,1]$ and $E(1)=0$. The derivative of $x-E(q)/D(q)$ in $x$, multiplied by $D(q)^2$, is

```math
 D^2+2q(E'D-ED')=
 \begin{cases}
 (1-q)^4(9+6q+9q^2),& j=4,\\
 36(1-q)^6(1+2q+2q^2+2q^3+q^4),& j=6 .
 \end{cases} \tag{7}
```

The difference starts at zero at $x=0$ and increases strictly. Equation (6) proves the sign. In particular $`I_j=\int_{-1}^1 W_j(x)\,dx>0`$.

## 4. Exact remainder for each zero

Put $`F(y)=P(y)+\int_{\mathbb R}W(x)K_y(x)\,dx`$. We will prove

```math
 F_6(y)\ge0\quad(y>0),\qquad
 F_4(y)\ge0\quad(y\ge\pi/2),\qquad
 F_j(y)=0\quad(y\ge\pi). \tag{8}
```

For positive $b,c$ we use
$`\tfrac12\log[(x^2+b^2)/(x^2+c^2)]=\int_0^\infty(e^{-ct}-e^{-bt})\cos(tx)\,dt/t`$,
obtained by differentiating with respect to $b$. For $y\ne\pi$ this gives

```math
 \int_{\mathbb R} W K_y
 =-\int_0^\infty \frac{H(t)}t
  [e^{-(y+\pi)t}+e^{-|y-\pi|t}-2e^{-yt}]\,dt. \tag{9}
```

Fubini applies to each difference for fixed positive parameters. At $y=\pi$ take the limit using local integrability of $\log|x|$ on the left and exponential decay of $H$ on the right. When $y\ge\pi$, the bracket equals $4\sinh^2(\pi t/2)e^{-yt}$ and the claim follows from (5).

For $`0<y<\pi`$, use $`[4\sinh^2(\pi t/2)]^{-1}=\sum_{n\ge1}n e^{-n\pi t}`$. The bracket in (9) is $O(t)$ at zero and $N(t)/t=O(t)$ there. These estimates give absolute convergence after summing the absolute values with the bracket kept together. Hence

```math
 F(y)=P(y)-\sum_{n\ge1} n\,[P((n+1)\pi+y)+P((n+1)\pi-y)-2P(n\pi+y)]
     =\mathrm{pv}\sum_{k\in\mathbb Z}(k+1)P(y+k\pi). \tag{10}
```

For the last identity truncate at $n=M$ and reindex, using evenness. The endpoint terms omitted by taking a symmetric sum at $M$ are $O(M^{-1})$. The principal value is necessary for the odd inverse first power.

Let $u=\cot y$ and $`C_m(y)=\mathrm{pv}\sum_{k\in\mathbb Z}(y+k\pi)^{-m}`$. The cotangent partial fraction expansion [3] gives $C_1=u$ and termwise differentiation gives $`C_{m+1}=(1+u^2)\partial_u C_m/m`$. Write $`P(y)=\sum_m p_m y^{-m}`$. Substituting $k+1=(\pi-y)/\pi+(y+k\pi)/\pi$ in (10) gives

```math
 \pi F=(\pi-y)L(u)+M(u),\qquad
 L=\sum_m p_m C_m,\qquad M=\sum_m p_m C_{m-1}.
```

The recurrence yields

| $j$ | $L_j(u)$ | $M_j(u)$ |
|---|---|---|
| 4 | $-(1+u^2)u^2$ | $-u(u^2+2/3)$ |
| 6 | $(1+u^2)u^2(u^2+1/5)$ | $u^3(u^2+13/15)$ |

At $y=\pi/2$ both remainders vanish. For $`0<y<\pi/2`$, $`F_6>0`$. For $`\pi/2<y<\pi`$ put $`z=\tan(\pi-y)>0`$, so $u=-1/z$. The two signs reduce respectively to

```math
 \frac{z(3+2z^2)}{3(1+z^2)}-\arctan z\ge0,\qquad
 \arctan z-\frac{z(15+13z^2)}{15+18z^2+3z^4}\ge0 .
```

Both differences vanish at zero. Their derivatives are $`2z^4/[3(1+z^2)^2]`$ and $48 z^6/(15+18z^2+3z^4)^2 $. This proves (8) on the full required domains. In particular the fourth-order kernel cannot be used with an arbitrary scale$-a$.


## 5. Summation and the choice of scale

Equations (4) and (8) give a sum of two nonnegative terms with no approximation,

```math
 \frac1{|\Lambda|}\sum_l P_j(\alpha_l/a)
 =\frac1{|\Lambda|}\sum_l F_j(\alpha_l/a)
  +\frac1{|\Lambda|}\int_{\mathbb R} W_j(x)
        \log\frac{Z(ax)}{|Z(a(x+i\pi))|}\,dx . \tag{11}
```

Use any $`a>0`$ for $j=6$, and $`0<a\le2\theta/\pi`$ for $j=4$. Only finitely many terms of the $F$ sum can be nonzero. The scale choices below are algebraic rules applied to the same system under study. They require no input estimate of a critical observable.

For the sixth-order case divide by $a^6$ and let $b=a^{-2}$. This gives the nonnegative quadratic

```math
 S_6-\frac45 bS_4+\frac2{15} b^2 S_2\ge0 .
```

Its minimum on the positive half-line occurs at $`b=3S_4/S_2`$. Thus $`S_6 S_2\ge(6/5)S_4^2`$. For the fourth-order case choose the largest admissible $a=2\theta/\pi$. This gives $`a^2 S_2/3-a^4 S_4\ge0`$. Applying (3) proves (1). In particular the two selected scales are

```math
 a_6=\sqrt{2\chi_2/(-\chi_4)},\qquad a_4=2\theta/\pi,\qquad a_4\le a_6. \tag{12}
```

These formulas involve the unknowns only inside a proof of inequalities valid for every allowed $a$. They do not fit a scale to observations.

## 6. A strict correction on the cubic lattice

We quantify the second term in (11) in the original model. Let $`G_{uv}=\langle\sigma_u\sigma_v\rangle_0`$. At zero field the four-spin cumulant $U_4$ is nonpositive. One quick proof expands two copies in integer edge multiplicities, each of weight $`\prod_e\beta^{n_e}/n_e!`$. A spin insertion prescribes the odd-degree vertices. At fixed total multiplicities, color the labeled edge copies by the two currents. Exchanging colors on paths toggles the paired endpoints in both currents. Thus for four distinct marks with all sources in one current and none in the other, each pairing product counts exactly the allocations in which each component of the union meets both designated pairs evenly. Of the three pairings, one is feasible if the marks are paired in separate components and three if all are together. Subtracting their sum from the four-spin moment gives a nonpositive result. With repeated marks use $\sigma_u^2=1$, in particular $`U_4(u,u,v,w)=-2G_{uv}G_{uw}`$.

Retaining just the terms with the first two marks equal gives

```math
 -\chi_4\ge\frac2{|\Lambda|}\sum_u\left(\sum_v G_{uv}\right)^2
 \ge 2\chi_2^2 . \tag{13}
```

Also $\chi_2\ge 1+2|E(\Lambda)|\tanh\beta/|\Lambda|$. Indeed all correlations are nonnegative by the high-temperature graph expansion, and toggling a specified bond in the even graph gives a weight ratio at least $\tanh\beta$ for its endpoint pair. Therefore $`0<a_4\le a_6\le1/\sqrt{\chi_2}<1`$ for a coupled cube.

Condition at real field $ax$ on the spins outside the larger parity class of the bipartite cube. The spins within this class are independent. The modulus of the single-site expectation of $e^{i\pi a\sigma_v}$ at local field $t_v$ equals $\sqrt{1-\sin^2(\pi a)\mathrm{sech}^2 t_v}$. For $|x|\le1$ we have $|t_v|\le a+6\beta$. Bounding the conditional product and then averaging gives

```math
 \frac1{|\Lambda|}\log\frac{Z(ax)}{|Z(a(x+i\pi))|}
 \ge \frac14\sin^2(\pi a)\mathrm{sech}^2(a+6\beta).
```

Consequently with $`J_j(a,\beta)=I_j\sin^2(\pi a)\mathrm{sech}^2(a+6\beta)/4`$ we obtain

```math
 \begin{aligned}
 \frac{a_6^6}{240}\left(\chi_6-\frac{4\chi_4^2}{\chi_2}\right)&\ge J_6(a_6,\beta),\\
 \frac{a_4^2\chi_2}6\left(1-\frac{12B}{\pi^2}\right)&\ge J_4(a_4,\beta).
 \end{aligned} \tag{14}
```

This step uses the coordination number and bipartiteness of the simple cubic lattice. Both right sides are positive at fixed $`\beta>0`$ in the stated finite setting. There is no uniform critical gap claimed in (14).

## 7. Thermodynamic and critical limits

Take nested free cubes exhausting $\mathbb Z^3$. For each fixed $`\beta<\beta_c`$, [2, Theorem 1] gives convergence of the first zero modulus to the strictly positive analyticity radius of the limiting pressure. [2, Theorem 2] gives convergence of each required field derivative at zero. The hypotheses are precisely uniform field, finite-range nearest-neighbor ferromagnet on these boxes and subcritical temperature. By (13) and (1), the denominators stay positive. Equations (1), (12) and (14) pass to the limit, with $\chi_2\ge1+6\tanh\beta$ and $`a_4>0`$. Hence the strict correction survives at each fixed positive subcritical coupling. Only now take $\beta\uparrow\beta_c$. Every accumulation point belongs to the closed rectangle in the checklist.

The proof controls the full zero sum and takes exact limits. It has no numerical discretization error. If a decimal version of the edge bound is desired, the verifier uses $m=16$ terms of each arctangent in Machin's formula. Before evaluating, the error for $\pi$ is bounded by

```math
 \delta_m=\frac{16\,5^{-(2m+1)}+4\,239^{-(2m+1)}}{2m+1}.
```

The code uses the tighter signed alternating-series brackets. Squaring positive endpoints and dividing by 12 propagates the enclosure. This is the only numerical truncation in the stated bulk bounds. No inferred error on a critical limit is assigned from finite-volume data.

**Independent check of the finite zero.** On the eight-site cube take $w=e^{2\beta}$ in $`\{1,2,3,5,9\}`$. These integers give exact spin weights and cover uncoupled through strongly aligned finite systems. Remove the common bond factor and sum $w^{\#\text{aligned bonds}}$ at fixed number $k$ of positive spins to obtain $c_k$. The verifier enumerates spins and checks the result by a two-layer transfer calculation. The evenness $`c_k=c_{8-k}`$ gives the field polynomial

```math
 Z(ih)\ \propto\ c_4+2\sum_{j=1}^4 c_{4-j} T_j(\cos 2h)
```

with Chebyshev polynomials $T_j$. For $`w>1`$ the certificate brackets the largest root $`x_*`$ between $l,r$ by a sign change and positive nonconstant coefficients after shifting by $l$. The polynomial is therefore increasing on $`[l,\infty)`$. To enclose $\theta$, find $a,b$ in $[0,3/2]$ satisfying $`\cos(2a)>r`$ and $`\cos(2b)<l`$. Use the cosine series through degree 32 with signed next-term error at most $3^{34}/34!$ on this domain. The code requires $`b-a<10^{-10}`$ and propagates both endpoints through $B$. The uncoupled root is evaluated exactly. None of these tests approximates the thermodynamic limit.

## 8. Comparisons after the bounds

**Elementary zero moments.** Without (4), Cauchy–Schwarz gives $`S_6S_2\ge S_4^2`$ and the support condition gives $`\theta^2 S_4\le S_2`$. Those imply $A\le3/10$ and $B\le1$. The additional sign constraint improves these upper endpoints to $1/4$ and $`\pi^2/12<0.822468`$.

**Sharpness and finite checks.** At $\beta=0$, $p(h)=\log(2\cosh h)$ gives $\chi_2=1$, $\chi_4=-2$, $\chi_6=16$ and $\theta=\pi/2$. Both upper endpoints are attained. This checks optimality over the whole temperature interval. It gives no evidence of saturation in the critical limit. The verifier also enumerates the three-dimensional $2\times2\times2$ cube with 12 bonds at rational Boltzmann weight ratios. It evaluates the first-zero bound there using the zero polynomial and rational angle brackets. The comparison points are algebra tests only.

**Critical series benchmark.** For context only, Campostrini, Pelissetto, Rossi and Vicari [4, Table 4] reported the high-temperature series estimate $r_6=2.056(5)$ from improved Hamiltonians. Its central value corresponds to $A=1/(10-2.056)$, about $0.126$, inside the enclosure. Neither the estimate nor the choices used to improve the models enter any calculation of our bounds. The series comparison does not certify a number for the nearest-neighbor model. No independently normalized numerical edge benchmark is used.

**Scope.** This is a proof of restrictions on magnetic amplitude ratios. Existence of the critical ratios, their universality across models, and high-precision critical data remain unresolved by this argument. In particular it is neither a registered prediction nor a claim for the precision-match row. The inequalities apply in other dimensions as well, with the local-field bound in Section 6 adjusted to the degree.

## References

1. T. D. Lee and C. N. Yang, [Statistical Theory of Equations of State and Phase Transitions. II. Lattice Gas and Ising Model](https://doi.org/10.1103/PhysRev.87.410), Physical Review 87 (1952).
2. J. Jiang and C. M. Newman, [Thermodynamic limit of the first Lee–Yang zero](https://arxiv.org/abs/2210.03602), Theorems 1 and 2 and Eq. (25).
3. NIST Digital Library of Mathematical Functions, [cotangent partial fractions, Eq. 4.22.3](https://dlmf.nist.gov/4.22.E3).
4. M. Campostrini, A. Pelissetto, P. Rossi and E. Vicari, [25th-order high-temperature expansion results for three-dimensional Ising-like systems on the simple cubic lattice](https://doi.org/10.1103/PhysRevE.65.066127), [arXiv:cond-mat/0201180](https://arxiv.org/abs/cond-mat/0201180), Eq. (4.21) and Table 4.

