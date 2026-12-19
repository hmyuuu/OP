# PC-344 — How large can the fixed-boundary mechanical Leggett–Garg signal be?

**Scope.** This is a theoretical partial result. It gives a sharp large-amplitude optimization, a countercheck of the motivating numerical example, and a conditional experimental design with noise and counting bounds. It supplies no experimental data. Whether an apparatus can implement the required negative-result instrument remains open.

Let $\theta=\omega t$, $\sigma_0^2=\hbar/(2m\omega)$ and

```math
 R=\frac{|p_0|}{m\omega\sigma_0}
   =\frac{\sqrt 2|p_0|}{\sqrt{\hbar m\omega}}
   =\frac{A_{\rm cl}}{\sigma_0}.
```

Use positive initial momentum by reflection. The sign can be reversed at **all** times with no effect. Write $`K=C_{12}+C_{23}+C_{34}-C_{14}`$. Each correlation is measured on fresh preparations, with no measurements at the omitted times.

## Results

1. **Ideal coherent oscillator, sharp half-lines.** For $R\ge1000$, optimizing over *all* ordered times including unequal gaps and any number of cycles gives

```math
   M-\frac{106}{R^2}\ \le\ R\max(K-2)\ \le\ M+\frac{20}{R^2},
   \qquad 1.975907979<M<1.975907982 .
   \tag{1}
```

   A construction uses three equal gaps $`\omega\Delta t=4x_*/R^2`$ centered on a zero crossing, with $`x_*\simeq1.358495128`$. At $R=8000$ the optimum lies in $(2.00024698,2.00024700)$. A violation survives at arbitrarily large momentum. Its size and the required timing both change drastically.
2. **Source check.** At the nominal million-amu input and table times of [Bose, Home & Mal, arXiv:1509.00196v1, p. 3, Table I and preceding text](https://arxiv.org/pdf/1509.00196v1), $`|K-2|<10^{-7000}`$ under the stated coherent evolution and half-line projection. Even optimizing the times at that momentum gives $`K<2.000251`$. The listed $2.5$ is incompatible with these assumptions.
3. **Independent Gaussian uncertainty of the boundary.** Let the rms uncertainty be $r\sigma_0$ per measurement. For $R\ge7800$, $0.19\le r\le0.20$, the excess is **at most $10^{-38}$** for all times in the ideal dynamics, and also through $\omega t=20$ in the heating model below. In that model at $0.06\le\Gamma/\omega\le0.08$, the same bound holds even at perfect resolution if the phase gaps are all at least $0.016$ through phase 20. The suppression has a sharp logarithmic law for every fixed $`r>0`$ in the coherent model,

```math
   \lim_{R\to\infty}\frac{\log\max(K-2)}{(Rr)^{2/3}}
       =-(\pi/4)^{2/3}.
   \tag{2}
```

4. **A much finer resolution window.** For $R\ge7800$, $0\le Rr\le 1$, $0\le R^2\theta_1\le1$, and **each** scaled gap $`R^2(\theta_{i+1}-\theta_i)\in[5,6]`$,

```math
       1.17 < R\sqrt V\,(K-2) < 2.71 .
   \tag{3}
```

   Here the initial quadrature variance $V=1$ for the coherent state. The bound allows $1\le V\le2$ and Gaussian momentum diffusion at $0\le\Gamma/\omega\le0.08$. For the million-amu example at $R=8000$, the gaps are about 39–47 fs and the rms edge error budget is about 16 fm. These parameters suffice for the specified window with an assumed instantaneous device. No claim of such a device follows from the heating rate.

### Relation to the literature

The quantitative comparison is to the linked preprint and its postmeasurement states (S7)–(S8). See also the [journal article](https://doi.org/10.1103/PhysRevLett.120.210402). The discrepancy in the high-momentum regime has precedent. [Mawby & Halliwell, Sec. V and concluding discussion on p. 9](https://doi.org/10.1103/PhysRevA.107.032216) report finding no large-momentum LG4 violations in their search. Equation (1) resolves how a narrow signal can evade a search and bounds its size. [Das et al.](https://doi.org/10.1103/PhysRevLett.132.030202) allow a different second boundary in a two-time test. That freedom changes this problem. The [coherent-light test](https://arxiv.org/abs/2302.08803) and [flux-qubit test](https://doi.org/10.1038/ncomms13253) involve other systems and instruments. The latter illustrates the importance of controls for invasiveness. For the general assumptions see [Emary, Lambert & Nori](https://arxiv.org/abs/1304.5133).

## 1. What is measured

For four jointly distributed signs the expression $`q_2(q_1+q_3)+q_4(q_3-q_1)`$ is always $2$ or $-2$. This gives the bound $2$ under consistent preparations, noninvasiveness and setting independence. It also gives the same bound for any signing of a cycle with an odd number of negative edges, by flipping some vertex signs.

In the negative-result model one randomly chooses which half to leave dark, with equal probabilities. The no-scatter operation for dark side $s$ is the projector $`P_{i,s}=(1+sQ_i)/2`$, with the other runs discarded. Given a retained run the joint probabilities are $`\langle P_{i,s}P_{j,t}P_{i,s}\rangle`$. Indeed the extra setting factor $1/2$ cancels the total retention probability $1/2$. Equivalently one combines the two no-scatter samples with their **unconditional** frequencies per setting. Equally weighting two separately normalized conditional correlations would generally give the wrong result. Since $`\sum_s s P_{i,s}Q_jP_{i,s}=\{Q_i,Q_j\}/2`$,

```math
 C_{ij}=\mathrm{Re}\langle Q_iQ_j\rangle .
 \tag{4}
```

These identities hold conditionally on external classical forces and the edge placements. The jitter model draws a fresh independent Gaussian offset at each measurement, uses a sharp projector relative to that offset and averages the data. It models uncertainty in where illumination starts. A smooth no-click amplitude, finite-duration pulse, inefficiency, or a correlated drifting boundary needs its own analysis.

Use dimensionless initial quadratures $`X=x/\sigma_0,\ P=p/(m\omega\sigma_0)`$, so $[X,P]=2i$. Their means are $0,R$, with symmetrized covariance $V I$. For thermal broadening take a displaced Gaussian with $V=1+2\bar n$. In a unitary realization conditional on a classical white force,

```math
 X_\theta=X\cos\theta+P\sin\theta+
  2\sqrt\gamma\int_0^\theta\sin(\theta-s)\,dW_s,\qquad
 \gamma=\Gamma/\omega .
 \tag{5}
```

Here $W$ has independent Gaussian increments of variance $ds$, and the momentum has the cosine kernel. The force adds $`4\gamma\,d\theta`$ to the sum of quadrature variances, hence $`\gamma\,d\theta`$ phonons. A Gaussian momentum kick of variance $`4\gamma\,d\theta`$ multiplies position coherences by $`\exp[-\gamma(X-X')^2 d\theta/2]`$ from the characteristic function of the kick. This specifies the decoherence model. There is no friction or readout backaction between pulses in addition to (5).

Subtract the edge errors from the positions before taking signs. The real covariance is

```math
 B_{ij}=V\cos(\theta_i-\theta_j)+
  4\gamma\int_0^{\min(\theta_i,\theta_j)}
      \sin(\theta_i-s)\sin(\theta_j-s)\,ds+r^2{\bf1}_{i=j}.
```

The first two terms form a positive semidefinite matrix. Set $`u_i=\sqrt{B_{ii}}`$. For a pair $`i<j`$ use

```math
 a=R\sin\theta_i/u_i,\quad b=R\sin\theta_j/u_j,\quad
 z=c+iy=\frac{B_{ij}+i\sin(\theta_j-\theta_i)}{u_i u_j},\quad
 D=|b-a|,\quad S=a+b .
```

### A one-dimensional integral for the pair

Let $\Phi$ denote the standard normal distribution function and put $U=1-2|\Phi(a)-\Phi(b)|$. This is the correlation from a single shared standard normal added to both means. With square roots positive on the real interior,

```math
 \begin{split}
 C_{ij}&=\mathrm{Re}F(z),\qquad F(1)=U,\\
 F'(z)&=\frac{2}{\pi\sqrt{1-z^2}}
       \exp\left[-\frac{D^2}{4(1-z)}-\frac{S^2}{4(1+z)}\right].
 \end{split}\tag{6}
```

To derive this, multiply the ordered exponentials of the two standardized positions with Fourier variables $s,t$. Their commutator is scalar, so the product equals the exponential of their sum times $\exp(-iyst)$. The Gaussian expectation is $`\exp[i(as+bt)-(s^2+t^2+2zst)/2]`$. For $`|\mathrm{Re}z|<1`$ it has an integrable complex Gaussian inverse, with covariance having unit diagonals and off-diagonal $z$. This follows by diagonalizing in the sum and difference coordinates. Fourier inversion works first for smooth test functions, then for signs by bounded smooth approximation and the continuous single-time laws. Differentiation in $z$ gives the mixed spatial derivative of this density. Integrating against two signs gives four times its value at the origin, which is (6). For real $z\uparrow1$ the shared-normal limit gives $U$. Integrals ending there converge since the exponential has modulus at most one along paths used below. At degenerate real endpoints use the corresponding perfectly correlated or anticorrelated signs.

We will also use a tail estimate. If one mean has magnitude $m$, the probability of its minority sign is at most $e^{-m^2/2}$ by the normal exponential moment. Replacing that sign by its dominant value costs at most $2e^{-m^2/4}$ in (4), by Cauchy–Schwarz applied to the difference acting on the initial state. Mixed states and classical averaging obey the same bound. Consequently $|C-C_{\rm ref}|\le4e^{-m^2/4}$ for any classical reference pair with the same one-time marginals.

### Source numbers

Take the rounded SI inputs $`m=1.66053906660\,10^{-21}`$ kg, $`\hbar=1.054571817\,10^{-34}`$ J s, $`\omega=2\,10^6\ {\rm rad/s}`$, $`p_0=3.3\,10^{-21}`$ kg m/s. The source period fixes the angular-frequency convention. They give $`7885<R<7887`$. The stated $`1.5\,\mu{\rm s}`$ start and $`2.4\,\mu{\rm s}`$ spacing give phases $3,7.8,12.6,17.4$. The signs are $+,+,+,-$ and every absolute mean exceeds 260. Substituting all dominant signs gives $K=2$ with error at most $`16e^{-16900}<10^{-7000}`$. This check needs no oscillatory quadrature. The bound on retiming follows from (1).

## 2. Proof of the ideal optimum (1)

Here $V=1,\ \gamma=r=0$. Fold each phase modulo $\pi$ to $\alpha_i\in[-\pi/2,\pi/2]$, flipping the observable for an odd multiple of $\pi$. Transfer these flips to the four coefficients in $K$, whose product remains $-1$. All the $U$'s for the folded means are simultaneously realizable by one common normal, so their signed sum is at most 2. We bound the remaining terms $R(C-U)$. Absolute phase order after folding need not be the time order. Either sign of the imaginary part of $z$ gives the same real part. Periodicity and continuity permit maximization on a compact phase torus, with coincident phases realizable at different cycles.

If either $|\sin\alpha_i|$ or $|\sin\alpha_j|$ exceeds $0.01$, the tail estimate gives

```math
 R|C-U|\le4R\exp(-R^2/40000)<10^{-6}
```

for $R\ge1000$. For all other pairs $`|\alpha_i|,|\alpha_j|<0.0101`$. Set

```math
 \delta=|\alpha_j-\alpha_i|,\quad m'=(\alpha_i+\alpha_j)/2,\quad
 d=\delta/2,\quad k=\tan d,\quad
 \lambda=\frac{D^2}{8k}=\frac{R^2}4\sin\delta\cos^2m',\quad
 \mu=S^2k/8 .
```

For $\delta=0$ the correction is zero. Otherwise choose $z=e^{i\delta}$. Substitute $w=(1+z)/(1-z)$ into the integral of (6) from $z$ to 1. The new contour starts at $i/k$ and goes horizontally to the right. Indeed its inverse lies in the strip of (6), and the limit at infinity agrees with the real-axis limit by a vertical connection whose integral tends to zero (the integrand is $`O(|w|^{-3/2})`$). The differential becomes $dw/((1+w)\sqrt w)$ apart from $2/\pi$ and the exponential. With $w=(u+i)/k$, define

```math
 E=e^{-(a^2+b^2)/4},\qquad J=\frac1{\cos m'\cos d}.
```

Since $R\sqrt k=J\sqrt{2\lambda}$, we have

```math
 R(C-U)=-\frac{2\sqrt{2\lambda}}\pi EJ\,\mathrm{Re}
 \int_0^\infty
 \frac{\exp[-\lambda(u+i)-\mu/(u+i)]}{(u+i)^{1/2}(u+i+k)}\,du .
 \tag{7}
```

In particular $EJ\le1$. In fact $-\log\cos v\le\sin^2v$ here, whereas $(a^2+b^2)/4=R^2(\sin^2m'\cos^2d+\cos^2m'\sin^2d)/2$ dominates the sum of those two sine squares. The same argument gives $EJ(1+S^2/8)\le J$ using $E\le e^{-S^2/8}$.

Define the real function

```math
 f(x)=-\frac{2\sqrt{2x}}\pi\mathrm{Re}\int_0^\infty
          \frac{e^{-x(u+i)}}{(u+i)^{3/2}}\,du,\qquad f(0)=0 .
```

For $\lambda\ge6$, (7) has magnitude at most $`2\sqrt2/(\pi\sqrt\lambda)<0.368`$. For $`0<\lambda\le6`$,

```math
 |R(C-U)-EJ f(\lambda)|\le
 \frac{2\sqrt2}{\pi}\frac{J k}{\sqrt{\lambda}}
 <\frac5{R^2}.
 \tag{8}
```

Indeed the integrand change after taking out $e^{-\lambda(u+i)}$ is at most $k+\mu$, using $|1-e^{-v}|\le |v|$ for $\mathrm{Re}v\ge0$ and $|u+i|,|u+i+k|\ge1$. Integrate $e^{-\lambda u}$. Finally $k=2\lambda J^2/R^2$ and $`J^3<1.001`$ on this domain.

### The scalar optimization

For reproducibility the following series, derivative identities and interval checks suffice. Put $k_0=\sqrt{2/\pi}$. Then

```math
 \begin{split}
 f(x)&=4k_0 x-\frac{4\sqrt x}{\pi}
 \left[1+\sum_{n\ge1}
 \frac{(-1)^{\lfloor(n-1)/2\rfloor}x^n}{n!(2n-1)}\right],\\
 f'(x)&=f(x)/x+2(\cos x-\sin x)/(\pi\sqrt x),\\
 f''(x)&=\frac{\cos x-\sin x-2x(\sin x+\cos x)}{\pi x^{3/2}}.
 \end{split}\tag{9}
```

For example, integration by parts in the defining integral gives $2e^{-ix}/\sqrt i-2\sqrt{\pi x}\mathrm{erfc}(\sqrt{ix})$ before taking the real part. This follows by deforming the integral of $e^{-xw}/\sqrt w$ to the positive ray minus the segment from 0 to $i$. Here $\mathrm{erf} z=2\int_0^z e^{-s^2}ds/\sqrt\pi$ and $\mathrm{erfc}=1-\mathrm{erf}$. Expanding the exponential and integrating termwise gives (9).

The accompanying rational checks prove the following strict inequalities on $0\le x\le6$.

| Domain | Bound |
|---|---|
| All | $`-0.400<f<0.527`$ |
| Outside $(1.1,1.55)$ | $`f<0.51`$ |
| Outside $(3.8,4.5)$ | $`f>-0.38`$ |
| $[1.25,1.5]$ | $`f>0.513`$ |
| $[3.75,4.5]$ | $`f<-0.363`$ |

Here is the certificate method. For $x\le0.01$ the absolute bracket in (9) is bounded by $1/(1-x)$. Use mesh $0.01$ on the rest, keeping 48 terms with absolute tail $\le 2\cdot6^{49}/49!$ by the ratio bound. On a cell with left end $l$, add to the endpoint range on each side

```math
 \frac{0.01^2}{8}\frac{2+4l}{3l^{3/2}} .
```

This follows from (9) and the linear interpolation remainder, obtained by subtracting a multiple of the quadratic vanishing at both endpoints and applying Rolle's theorem twice. The displayed curvature bound decreases with $l$. No sample-only inference is used.

On $[1.1,1.55]$ the function is strictly concave, and on $[3.8,4.5]$ strictly convex, directly by (9). For the second interval both sine and cosine are negative and $`2x>1`$. There is a unique $`x_*`$ in
$(1.3584951277,1.3584951278)$ satisfying

```math
 f'(x_*)=f'(3x_*),\qquad M=3 f(x_*)-f(3x_*).
```

The derivative difference has opposite signs at the bracket ends and is strictly decreasing there. The bounds for $M$ in (1) use $`|f'|<2`$ on $[1.1,4.5]$ and the bracket width.

### Why unequal gaps cannot increase the leading constant

If $R(K-2)\le1.969$ the desired upper bound already holds. Otherwise there must be three positive edges and one negative after folding. Indeed three negatives give at most $3(0.400)+0.527+20/R^2$. Moreover every positive edge must have $\lambda\in(1.1,1.55)$ and the negative edge $\lambda\in(3.8,4.5)$. A single exception bounds the sum by

```math
 \max\{2(0.527)+0.400+0.51,\ 3(0.527)+0.38\}+20/R^2 <1.969,
```

including the large- $\lambda$ and distant cases. This uses $`0<EJ\le1`$ and (8).

Relabel along the positive path so the negative edge joins its ends. On each edge $`0.999\,R^2\delta/4\le\lambda\le R^2\delta/4`$. If any of the three displacements reversed direction, the end separation in $R^2/4$ units would be at most $`2(1.55)/0.999<3.8`$. Thus the path is monotone. With $`\lambda_1,\lambda_2,\lambda_3`$ along it and $\lambda_4$ at the ends, we have $`\lambda_4\le\sum_{j=1}^3\lambda_j`$. In fact on any interval $[p,q]$ of length $\delta$,

```math
 \sin\delta\cos^2((p+q)/2)=\int_p^q\cos^2 s\,ds+(\sin\delta-\delta)/2,
```

and $`\sin(\delta_1+\delta_2)\le\sin\delta_1+\sin\delta_2`$ here.

The signed profile values must now be positive (even one nonpositive term would leave at most $3(0.527)+20/R^2$), so their multipliers $EJ$ can be dropped for the upper bound. Supporting tangents to the three concave terms at $`x_*`$ and the concave term $-f$ at $`3x_*`$ give

```math
 R(K-2)\le M+ f'(x_*)\Big(\sum_{j=1}^3\lambda_j-\lambda_4\Big)+20/R^2
 \le M+20/R^2 .
```

The common slope $`f'(x_*)`$ is negative, from (9) or the checked bracket and concavity.

For the lower bound center three equal phase gaps $`4x_*/R^2`$ at $\pi$. All folded means are ordered, so the common-normal contributions telescope exactly to 2. Each folded phase has magnitude below $9/R^2$ and all gaps are below $17/R^2$. The four $\lambda$'s differ from $`x_*,x_*,x_*,3x_*`$ respectively by at most $600/R^4$ using $1-\sin v/v\le v^2/6$ and $\sin^2m'\le m'^2$. Also $1-EJ\le1-E\le81/(2R^2)$. Thus the total loss in the scaled signal is bounded by

```math
 4\left(5/R^2+0.527\cdot81/(2R^2)+1200/R^4\right)<106/R^2 .
```

This completes (1).

## 3. A uniform obstruction with independent boundary errors

We first prove the finite bound in result 3, allowing (5) with $1\le V\le2$, $0\le\gamma\le0.08$, $0\le\theta_i\le20$. For $\gamma=0$ no time restriction is needed. The key is to construct **one classical four-variable Gaussian** matching the quantum sign correlations closely. Comparing just the four individual pairs to unrelated classical pairs would not suffice.

As before, fold the phases, flipping rows and columns of the real covariance and the corresponding signs. This does not fold elapsed diffusion times. Before any changes the real covariance is at least $r^2 I$. Its diagonal square roots and the momentum standard deviations are at most 3 since $`2+4(0.08)20+0.2^2<9`$.

For one edge write $`u=u_i,\ v=u_j`$ with $`i<j`$, $`a=R\sin\alpha_i/u,\ b=R\sin\alpha_j/v`$. The real correlation $c$ now includes any folding flips. Up to conjugation take $y=|\sin\delta|/(uv)$, with $`\delta=|\alpha_i-\alpha_j|`$. If $\max(|a|,|b|)\ge20$, leave $c$ unchanged. The error against $F(c)$ is at most $`4e^{-100}<e^{-89}`$. For all remaining edges the folded phases have magnitude below $0.008$. In particular $`\cos m'>0.999`$. Put

```math
 h=1-c,\quad \Delta=uvh,\quad t=y/h,\quad
 \lambda_0=D^2/(4h),\quad \eta_0=S^2/[4(2-h)],\quad H=\lambda_0+\eta_0 .
```

The following bounds will control the complex integral.
* $\Delta\ge r^2$ by Cauchy–Schwarz on the signal covariance, since $\sqrt{(u^2-r^2)(v^2-r^2)}\le uv-r^2$.
* $v\ge u$ by monotonicity of $`\int_0^\theta\sin^2 s\,ds`$. Propagating from the earlier time in (5), the folded raw cross covariance equals $(u^2-r^2)\cos\delta$ plus a term of magnitude at most $3u|\sin\delta|$. Future force increments are independent. In particular this covariance is positive, $`0<h\le1`$, $`t<0.45`$, and

```math
  v-u\le(\Delta-r^2)/u+3|\sin\delta| .
```

* Completing a square gives $a^2,b^2\le2H$. Thus

```math
 R\cos m'|\sin\delta|
 \le |ua-vb|\le 2\sqrt{H\Delta}+\sqrt{2H}\left((\Delta-r^2)/u+3|\sin\delta|\right).
```

In the last inequality use $u\le v$. Divide by $\Delta$. With $p=r/\sqrt\Delta\le1$, we have $p+r(1-p^2)/(\sqrt2 u)\le1$, since $r/u\le0.2$. Hence for $H\le200$,

```math
 t\le\frac{2\sqrt H}{r(0.999 R-3\sqrt{2H})}.
 \tag{10}
```

In particular $`t<0.02`$ there and $`t<0.013`$ for $H\le90$.

Along the vertical segment $c+i s y$, $0\le s\le1$, the real exponential decay in (6) is at least $H/(1+t^2)$ since $h\le2-h$. If $`H>90`$, keep $c$ as it is. The decay exponent exceeds 89, by (10) up to 200 and by $`t<0.45`$ thereafter. The integrated prefactor is at most $`2y/(\pi\sqrt h)<1`$, using $y\le0.016,\ h\ge r^2/9$. Thus the error is below $e^{-89}$.

For $H\le90$ the correlation can be matched **exactly** by changing $c$ by at most $1.5y$. To see this, write $g=F'$, and assume $`y>0`$ since $y=0$ is immediate. The ratio $g(c+i s y)/g(c)$ has modulus at most $e^{Ht^2}$ and an argument of absolute value at most $(H+1/2)st$. The two reciprocal terms in the exponent contribute at most $Hst$, and the square root contributes half the difference of two arctangents. Integration of the imaginary part gives

```math
 \frac{|\mathrm{Re}F(c+iy)-F(c)|}{y g(c)}
 \le e^{Ht^2}(H+1/2)t/2<0.61.
```

For the real steps $c\pm s y$, $0\le s\le A=1.5$, the ratio is bounded below by
$`(1+At)^{-1}\exp[-Hst/(1-At)]`$, by bounding both denominators in (6). Both normalized real excursions therefore have magnitude at least

```math
 \frac{1-e^{-A m_0}}{(1+At)m_0}>0.67,\qquad m_0=Ht/(1-At).
```

Use the continuous value at zero. The lower bound follows by using $H=90,\ t=0.013$ in the integral. Strict monotonicity and continuity give a matching real covariance.

Implement each change symmetrically off diagonal in the **raw** covariance. On changed edges $R\cos m'|\sin\delta|\le |ua-vb|\le6\sqrt{180}$. Each row has at most two changes, so its absolute change sum is at most $`3\cdot6\sqrt{180}/(0.999R)<r^2`$. By $`2|x_i x_j|\le x_i^2+x_j^2`$ the modified matrix is positive definite. A real Gaussian with it and the old means gives a common classical law. Undoing flips preserves the error bound. Therefore

```math
 K\le 2+4e^{-89}<2+10^{-38}.
 \tag{11}
```

This also limits any test using only pair choices and binary products on independent retained runs. Per pair the product probabilities differ from that classical law by at most $e^{-89}/2$. Coupling the draws shows that even $n$ such runs increase rejection probability above the corresponding classical value by at most $ne^{-89}/2$. This statement concerns the products, without imposing a bound on other statistics such as changes in one-time marginals.

### Can waiting whole cycles replace the short gaps?

Here is a second use of the same argument. For $R\ge7800,\ 1\le V\le2,\ 0.06\le\gamma\le0.08,\ \theta_4\le20$, **(11) holds even for $0\le r\le0.20$** if all three successive phase gaps are at least $0.016$. More generally it suffices that all times with absolute standardized mean below 20 are near *distinct* multiples of $\pi$. This rules out simply reusing the ideal optimal phases on separate half-periods at the benchmark heating rate within this horizon.

Keep only the times with absolute standardized mean below 20, called active here. Set every other sign deterministically to its dominant sign in the classical model. The error on any edge touching an omitted vertex is at most $4e^{-100}$ by replacing each such sign in (4) and keeping the one-time marginals at active vertices. The active folded phases all have magnitude below $0.008$, so the stated gap condition indeed implies distinct crossings. Any elapsed phase $\tau$ between them is at least $\pi-0.016$ with $`|\sin\tau|<0.016`$.

The raw covariance restricted to these vertices has smallest eigenvalue at least $0.37/4$, even without jitter. To prove this, write the two-dimensional phase-space vector in a frame rotating back by the elapsed angle. Its centered classical Gaussian representation for the symmetrized covariance is a sum of independent increments, starting with covariance at least $I$ at the first active time. Each later increment has covariance with eigenvalues $2\gamma(\tau\pm|\sin\tau|)$, by integrating $4\gamma$ times the outer product of a rotating unit vector over the interval (integrate the double-angle sine and cosine). Both are at least $`0.12(\pi-0.032)>0.37`$. The cumulative sum matrix has inverse given by first differences with initial zero, of norm at most 2 by the triangle inequality. Thus the stacked vector covariance dominates $(0.37/4)I$. Selecting a unit quadrature at each time has orthonormal rows, and flipping signs and adding jitter preserve the bound.

For an active pair the diagonal difference satisfies

```math
 v^2-u^2=2\gamma\left[\tau-(\sin 2\theta_j-\sin 2\theta_i)/2\right]>0.37 .
```

The earlier symmetrized position-momentum covariance from (5) is $2\gamma\sin^2\theta_i\le0.16$. Thus

```math
 \Delta\ge u(v-u)-0.16|\sin\delta|
 \ge \sqrt{1+0.37}-1-0.16(0.016)>0.16 .
```

Here $u\ge1$, and $u(v-u)=(v^2-u^2)/(1+v/u)$ increases with $u$ at fixed variance difference. The raw covariance is still positive. Now $t\le0.016/0.16$, and using $v-u\le\Delta/u+3|\sin\delta|$ in the proof of (10) yields

```math
 t\le\frac{2\sqrt{H/0.16}+\sqrt{2H}}{0.999R-3\sqrt{2H}}
 \quad(H\le200).
```

This is again below $0.013$ for $H\le90$ and $0.02$ for $H\le200$. The vertical and real integral bounds therefore apply without change. The raw corrections have row sums at most $`3(0.016)<0.37/4`$, so all active signs have a common Gaussian model up to the same errors. This proves the claim. At the example frequency, $0.016/\omega=8$ ns. The result gives a necessary short gap in this model, without claiming that an 8 ns gap suffices.

## 4. Sharp logarithmic rate for fixed jitter

For (2) take $V=1,\gamma=0$ and fixed $`r>0`$. Write $W=(Rr)^{2/3}$, $T=(\pi/4)^{2/3}$. Fold the phases as before. Discard from the covariance adjustment all edges with $`\max(|a|,|b|)>3\sqrt W`$, incurring $O(e^{-9W/4})$ error per edge. On all other edges the phases are $O(\sqrt W/R)$ with constants allowed to depend on $r$. Here $u=v=\sqrt{1+r^2}$,

```math
 c=\frac{\cos\delta}{1+r^2},\qquad
 t=\frac{\sin\delta}{r^2+1-\cos\delta}
 \le (1+o(1))\frac{2\sqrt{\lambda_0}}{Rr}.
```

The inequality follows by inserting $D=2R\cos m'\sin(\delta/2)/u$. In this range $H=O(W)$, $t=O(W^{-1})$ uniformly. Fix $`0<\epsilon<T`$. Where $`H>(T-\epsilon)W`$, leave the covariance alone. The same vertical integration as for (11) costs at most $`O(\exp[-(T-\epsilon)W+o(W)])`$.

On the remaining edges define $`P_0=t(\lambda_0-\eta_0 h/(2-h))`$. Then $|P_0|\le Ht\le2(T-\epsilon)^{3/2}+o(1)$, bounded by a constant $`P_{\max}<\pi/2`$ for all large $R$. Direct expansion of (6) gives, uniformly on bounded complex $s$,

```math
 \frac{g(c+s y)}{g(c)}=\exp[-sP_0+o(1)].
 \tag{12}
```

Indeed the log-prefactor changes by $O(|s|t)$, and the reciprocal expansions after their linear terms have error $O(H|s|^2t^2)$. For $`y>0`$, dividing by $y g(c)$, the real change on the vertical step is

```math
 \mathrm{Re}\left(i\int_0^1 e^{-isP_0}\,ds\right)+o(1)
   = (1-\cos P_0)/P_0+o(1).
```

The smaller absolute excursion along the two real steps of length $A y$ is $`(1-e^{-A|P_0|})/|P_0|+o(1)`$. Choose $A$ larger than the maximum of $-\log(\cos p)/p$ on $[0,P_{\max}]$, with value zero at zero. The latter excursion strictly exceeds the vertical change in absolute value with a uniform positive margin by compactness. Again each edge matches a real covariance. The raw corrections now have row sums $O(A\sqrt W/R)=o(r^2)$. The common Gaussian argument proves the limsup in (2) after sending $\epsilon$ down to zero.

For the liminf choose $`q>T`$ close enough to $T$ that $`\cos(2q^{3/2})<0`$, and let

```math
 \delta=2r\sqrt{qW}/R,\quad
 (\theta_1,\theta_2,\theta_3,\theta_4)=
 (3\pi/2,\ 2\pi-\delta/2,\ 2\pi+\delta/2,\ 5\pi/2).
```

The means are increasing so the four $U$'s telescope to 2. Every edge except 23 differs from its $U$ by $`O(e^{-R^2/[4(1+r^2)]})`$ by the tail estimate. On 23, $S=0$, $\lambda_0\sim qW$ and $`P_0=t\lambda_0\to2q^{3/2}`$. The real distance to the common-normal value satisfies

```math
 U-F(c)=(1+o(1))\,g(c)h/\lambda_0 .
```

For this identity integrate $g(c+s)$ from $0$ to $h$, using $v=\lambda_0 s/(h-s)$. After extracting $g(c)h/\lambda_0$, the integrand is $e^{-v}(1+v/\lambda_0)^{-3/2}(1+s/(2-h))^{-1/2}$, dominated by $e^{-v}$. Equation (12) on the vertical step therefore gives

```math
 C_{23}-U=\frac{g(c)h}{\lambda_0}
          \left[-\cos(2q^{3/2})+o(1)\right]>0
```

eventually. Its logarithm divided by $W$ tends to $-q$ by (6). Letting $q\downarrow T$ proves (2), including eventual positivity. This fixed- $r$ statement does not assert uniformity as $r\to0$.

## 5. Finite-resolution window with diffusion

We next prove (3). Let $`q_i=R^2\theta_i`$, so $0\le q_i\le19$, and $`L=q_j-q_i`$ for an edge. Write $\nu=Rr\in[0,1]$. Define

```math
 {\cal G}(B,d)=\frac{\sqrt2}{\pi}\mathrm{Re}\left[
 2\sqrt B\,e^{-d^2/(4B)}
   +\sqrt\pi\, d\mathrm{erf}\left(\frac d{2\sqrt B}\right)\right],
 \quad G(L,\nu)={\cal G}(\nu^2-iL,L).
```

We establish a uniform finite-amplitude error, on all four edges,

```math
 \left|R\sqrt V(1-C_{ij})-G(L,\nu)\right|<0.0002 .
 \tag{13}
```

This also avoids evaluating highly oscillatory position integrals at macroscopic momentum.

**Step 1.** Set $B=R^2(1-z)$ (a scalar here), $d=RD$, $`B_0=(\nu^2-iL)/V,\ d_0=L/\sqrt V`$. The force contribution to every entry of $B_{ij}$ has magnitude at most $`4(0.08)19^3/(3R^6)<732/R^6`$ by $|\sin x|\le |x|$ and Cauchy–Schwarz. Thus both $u_i^2$ and $`u_i u_j`$ belong to $[V+\nu^2/R^2,V+\nu^2/R^2+732/R^6]$. It follows that

```math
 |R a-q_i/\sqrt V|\le10/R^2,\quad |d-d_0|\le20/R^2,\quad
 |B-B_0|\le183/R^2.
```

For the first estimate use the sine remainder $19^3/(6R^4)$ in the scaled mean and the derivative bound $1/2$ for the reciprocal square root. For the last use $1-\cos(L/R^2)\le L^2/(2R^4)$, $|R^2\sin(L/R^2)-L|\le972/R^4$ and the bound on $`u_i u_j`$. The resulting numerator in units of $R^{-2}$ is at most $`162+(1464+972)/R^2+19(1+732/R^4)<183`$. On the connecting segment $`2.49<|B|<19`$, $\mathrm{Re}B\ge0$, $0\le d\le19$.

**Step 2.** Integrate (6) along the straight segment from $z$ to $1$ and use $w=R^2(1-z')$ as variable. Then

```math
 R(1-C)=2R|\Phi(a)-\Phi(b)|+
 \frac{\sqrt2}\pi\mathrm{Re}\int_0^B
 e^{-d^2/(4w)} w^{-1/2}
 \underbrace{(1-w/(2R^2))^{-1/2}
 e^{-S^2/[4(2-w/R^2)]}}_{\mathcal A(w)}\,dw .
```

The first term differs from $k_0 d$ by less than $3000/R^2$ since $|a|,|b|\le19/R$ and $1-e^{-x^2/2}\le x^2/2$. In the integral $|{\cal A}-1|\le741/R^2$. Indeed the inverse square root differs from 1 by at most $19/R^2$ by integration of its derivative, and the exponential has modulus at most one and differs from 1 by at most $S^2/2\le722/R^2$. The cost of replacing this factor by 1 is less than $3000/R^2$ using $\int_0^{|B|}w^{-1/2}dw=2\sqrt{|B|}$. The remaining integral is

```math
 2\sqrt B\,e^{-d^2/(4B)}
       -\sqrt\pi\,d\mathrm{erfc}(d/(2\sqrt B)),
```

by differentiation or substitution, with the boundary on the imaginary axis obtained by continuity. Combining with $k_0d$ gives ${\cal G}(B,d)$.

**Step 3.** Differentiating the expression inside the real part with its prefactor gives a $B$-derivative $`\sqrt2\,e^{-d^2/(4B)}/(\pi\sqrt B)`$ and a $d$-derivative $k_0\mathrm{erf}(d/(2\sqrt B))$. Their moduli are below $0.30$ and 6 on the segment. For the latter integrate along the straight radius in the error function, where the integrand has modulus at most one. Combining these estimates and using $`\sqrt V\,{\cal G}(B_0,d_0)=G(L,\nu)`$ gives error at most

```math
 \sqrt2(6000+0.30\cdot183+6\cdot20)/R^2<0.0002.
```

**Step 4.** By (9), $G(L,0)=k_0 L-f(L/4)$. The derivative with respect to $\nu^2$ has magnitude at most $\sqrt2/(\pi\sqrt L)$, below $0.202$ on $L\in[5,6]$ and $0.117$ on $[15,18]$. Denote $R\sqrt V(1-C_{ij})$ by $D_{ij}$. By the profile table and (13),

```math
 \begin{array}{ll}
 -0.7292<D_{ij}-k_0 L<-0.3108 &\text{for the three adjacent pairs},\\
  0.2458<D_{14}-k_0 L<0.5172 &\text{for the end pair}.
 \end{array}
```

The linear pieces cancel in $`D_{14}-D_{12}-D_{23}-D_{34}`$, giving (3). Also $`21<\sum D_{ij}<29`$ over the four pairs.

### A numerical point and what it would take to observe it

Take the source-scale levitated oscillator $m=10^6$ amu, $`\omega=2\,10^6\ {\rm rad/s}`$, $R=8000$, $q_1=1$, equal scaled gaps $5.434$, $\nu=1$. Then $\sigma_0\simeq126$ pm, $`A_{\rm cl}\simeq1.008\,\mu{\rm m}`$, $p_0/\sqrt{\hbar m\omega}\simeq5657$, $r\sigma_0\simeq15.75$ fm and $\Delta t\simeq42.45$ fs. The last measurement occurs about 135 fs after preparation. The mean positions during this sequence are all within $0.003\sigma_0$ of the boundary despite the micrometre orbit. The result tests the sign of the center of mass near a crossing. It does not imply a measurement of a micrometre-separated superposition.

For a heating benchmark, [Delić et al.](https://arxiv.org/abs/1911.04406) report a 143 nm silica sphere, $\Omega_x/(2\pi)\simeq305$ kHz, $\bar n_x\simeq0.43$ and $\Gamma_x/(2\pi)\simeq21$ kHz. The ratio $21/305$ lies in the window of (3). Taking that ratio in (5) gives $`1/\Gamma\simeq7.26\,\mu{\rm s}`$ for our frequency, compared with $`1/\omega=0.5\,\mu{\rm s}`$. This is a one-phonon heating time. The transfer of a dimensionless rate to another object, instantaneous preparation of the momentum kick, harmonicity and white-force extrapolation to femtosecond separations are model assumptions. The cited experiment supplies a rate scale and a thermal comparison, without demonstrating the required dark-side readout.

At this point the rational verifier encloses $G(5.434,1)$ in $(3.95036,3.95038)$ and $G(16.302,1)$ in $(13.30771,13.30773)$. It uses $B=\nu^2-iL,\ z_0=L^2/(4B)$ and the series

```math
 G(L,\nu)=\frac{2\sqrt2}{\pi}\mathrm{Re}\left[\sqrt B
 \left(1-\sum_{n\ge1}\frac{(-z_0)^n}{n!(2n-1)}\right)\right].
```

This follows by expanding the exponential and error function. Here $|z_0|\le4.5$, allowing the same tail bound as in (9). With (13) the resulting intervals are

| Initial variance | Excess $K-2$, any $0\le\gamma\le0.08$ |
|---|---|
| $V=1$ | $(0.0001819,\ 0.0001822)$ |
| $V=1.86$ | $(0.0001333,\ 0.0001336)$ |

**An example of a prespecified counting test.** On independent, identically distributed attempts choose a pair uniformly, choose the dark side by an independent fair bit, and keep the no-scatter runs. Record all attempts and outcomes. For the decision statistic use the first 50,000 retained runs in which the two signs differ. Reject if at least 25,650 are from pair 14. Let $`p_{ij}=(1-C_{ij})/2`$ be the mismatch probability given retention on that pair. Under the ideal protocol each pair has the same retention probability, so conditional on a retained mismatch the probability of label 14 is

```math
 p=\frac{p_{14}}{\sum p_{ij}}
   =\frac12+\frac{K-2}{2\sum (1-C_{ij})}.
```

If the denominator vanishes there is no rejection. Otherwise these labels are independent Bernoulli trials by independent thinning. A fixed attempt cap with no rejection on failure to reach the mismatch target preserves size. The following power estimate assumes the target is reached without a cap.

Under the classical bound $p\le1/2$, whereas (3) and $`\sum D_{ij}<29`$ give $`p>0.520`$ throughout the window. For $n$ Bernoulli trials the probability of a one-sided mean deviation of $`d>0`$ is at most $\exp(-2nd^2)$. Indeed the centered log moment generating function vanishes with its derivative at zero and its second derivative is a tilted Bernoulli variance at most $1/4$. Apply the exponential Markov inequality at parameter $4d$ or $-4d$. With threshold $0.513$, the false-positive probability is below $5\cdot10^{-8}$, and the power exceeds $0.992$. The mean attempt count is $16R\sqrt V\cdot50000/\sum D_{ij}$, below $305$ million at $R=8000,V=1$.

These are sampling guarantees conditional on the model. A setting-dependent missed scatter, unequal retention, disturbance in the nominally dark branch, biased timing or a change of preparation between pairs can invalidate the inference. For example if the four actual product means each differ from the intended values by at most $b$, the inferred $K$ can shift by $4b$. At the coherent benchmark a systematic allowance of $4b\ge0.0001819$ would consume the certified lower margin. Independent calibration and disturbance controls are necessary. Extending the mechanical coherence time alone cannot supply the spatial and temporal selectivity used above.

## Verification and limits

Run `python3 -I -S -B verify_all.py` with ordinary Python 3.8 or later. The accompanying output is its unedited stdout. It checks the numerical enclosures, interpolation bounds, finite error budgets, example and sampling inequalities, and requires a deliberately false half-unit excess to fail. It uses integer square roots rounded outwards, exact fractions, and $\pi=16\arctan(1/5)-4\arctan(1/239)$ with alternating remainders (the identity follows by the tangent addition formula and the first-quadrant choice). The sine and cosine polynomial errors are bounded by $|x|^{101}/101!$, and positive exponential sums give lower bounds. The analytic derivations and the physical instrument assumptions are separate from these arithmetic checks.

The fixed-blur obstruction concerns independent Gaussian placements of otherwise perfect projectors. Correlated offsets, other optical instruments, other preparations, optimized time-dependent boundaries and alternative macrorealism witnesses are outside that obstruction. Neither the ideal optimization nor the conditional counting calculation demonstrates an experiment or excludes all implementations of PC-344.
