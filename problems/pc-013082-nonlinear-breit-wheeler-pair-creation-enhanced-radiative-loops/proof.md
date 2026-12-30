# A unique width crossing for each polarization of the photon bubble chain in a constant crossed field

**PC-013082 · Partial Result**

## 1. Result and physical interpretation

Consider spinor QED with one electron species, mass $m$, metric $(+---)$, $\hbar=c=1$, a prescribed constant null field and an incident future null $k$ with $\chi=|e|\sqrt{-(Fk)^2}/m^3>0$. Study the transverse Dyson sum whose proper kernel is **exactly the renormalized one-loop Furry polarization**. Retain both the invariant multiplying the Maxwell tensor and the mode-dependent invariant at complex virtuality. Set
$$
 \lambda=\alpha,\qquad a=\chi^{-2/3},\qquad g=\lambda/a,\qquad
 0<\lambda\le 1/128,\quad 64\lambda\le g\le4.                     \tag{1}
$$
Thus $0<a\le1/64$. The asymptotic limit at fixed $g>0$ means $\lambda\downarrow0$. Choose the field's null direction $n$ so $Fn=F^*n=0$, $nk=n\cdot k>0$. Vary $l=k+m^2g y\,n/(2nk)$. Then $\chi_l=\chi$, $l^2/m^2=g y$ and $b=a l^2/m^2=\lambda y$. Mode $d=-1$ is along $Fk$ and $d=2$ along $F^*k$, where the star denotes the dual. The polarization vectors have norm squared $-1$.

Write the dimensionless modal propagator with trivial factors removed as
$$
 D_d(y)=1/[y-G_d(a,\lambda y)].
$$
Section 2 specifies the continuation. Let $K_d=\lim_{a\downarrow0}G_d(a,0)$ and $W_d=-\Im K_d$. Define $w_0=-\Im G_d(a,0)$ and $w_p=-\Im Y_d$ for the pole $Y_d$.

**Theorem.** Throughout (1) the following hold.

1. There is exactly one pole in $|\lambda y|\le1$ for each mode. It is simple, $|Y_d|<0.63$, $\Re Y_d>0$, $w_p>0.20$. With $Z_d$ its residue,
   $$
    \left|D_d(y)-\frac{Z_d}{y-Y_d}\right|<0.45\lambda^2             \tag{2}
   $$
   throughout the disk, extending the difference at the pole by removal.
2. $w_0<W_d$ and $w_p>w_0$. At fixed $\lambda$, $w_p$ is strictly increasing in $g$. It equals $W_d$ at exactly one $g=g_d^*(\lambda)$ in the interior. Below this point $w_p<W_d$, above it $w_p>W_d$.
3. Put $T=\log(1/\lambda)$ and $c=(\log 3+2\gamma_E)/3$. As $\lambda\downarrow0$,
   $$
   \frac1{g_d^*}=\frac{W_d}{2\pi}
   \left[T-\log T+\log\frac{2\pi}{W_d}+\frac89+\frac d3-c+
          \frac{\pi}{3\sqrt3}+o(1)\right].                        \tag{3}
   $$
4. On the real band $|\lambda y|\le1$ the spectral density $\rho=-\Im D_d/\pi$ is positive. At fixed $g$, replacing it by a symmetric Lorentzian with the correct center, width and real residue has integrated absolute error
   $$
   \int_{-1/\lambda}^{1/\lambda}
   \left|\rho(y)-\frac{(\Re Z_d) w_p}{\pi |y-Y_d|^2}\right|\,dy
      =\frac{2}{9\pi}\lambda\log(1/\lambda)+O_g(\lambda).          \tag{4}
   $$
   Keeping the complex residue as in (2) reduces the error to at most $0.90\lambda/\pi$.

Section 5 also bounds the finite-band propagation amplitude at positive times, giving a two-time decay estimate within $6\lambda^2$ of $w_p$.

For the exact rational benchmark $\lambda=1/137$, these enclosures are rounded out from the certificate. The two middle widths are at $g=1$.

| $d$ | $W_d$ | $w_0$ | $w_p$ | $g_d^*$ |
|---|---|---|---|---|
| $-1$ | $[.3036898468,.3036898469]$ | $[.2988277329,.2988277330]$ | $[.3000475182,.3000475183]$ | $[3.2011272149,3.2011272153]$ |
| $2$ | $[.4555347702,.4555347703]$ | $[.4505847427,.4505847428]$ | $[.4527804082,.4527804083]$ | $[1.9932957869,1.9932957873]$ |

The rate corresponding to the **pole component alone** along the incident ray is
$$
     \Gamma_{p,d}=\frac{m^2g}{k^0}w_p .                           \tag{5}
$$
Indeed the extra phase in the amplitude is $-m^2gY_d\,n\cdot X/(2nk)$, with convention $e^{-il\cdot X}$. On $X^\mu=k^\mu t/k^0$ the modulus squared gives (5). This is a light-front prescription with time converted on the incident ray. It does not presume a free photon is an exact in-medium eigenstate. At one loop the optical theorem gives the pair rate $m^2g w_0/k^0$ for the on-shell photon. The pole calculation controls a contribution to attenuation. A mixture of polarizations has separate pole exponents.

### Diagram content

This sums successive proper one-loop insertions on the propagating photon. For a formal classification give each closed electron loop a multiplicity $N$ with $eF$ fixed. Count regulated connected photon two-point graphs with no tadpole subgraphs before overall subtractions, allowing the one-loop subtraction in each two-leg block. At order $e^{2L}$ in quantized-photon vertices, collapse each closed fermion loop to a vertex of degree $r$ including external legs. There are $L-1$ internal photon edges and $\sum r=2L$. In this sector $r\ge2$, so $N^L$ requires every $r=2$. Connectivity forces a path. This proves completeness at maximal flavor power in this sector. The unit coefficient of an ordered chain also follows by expanding the inverse quadratic photon kernel. At power $N^{L-1}$, $\sum(r-2)=2$. After suppressing degree-two vertices the tadpole-free possibilities are a four-leg loop with a chord, or two three-leg loops joined by two lines, one external leg on each. The chord includes self-energy and vertex placements on one fermion loop. Each line can carry a chain. This counting excludes one-point attachments by definition and asserts no large-$\chi$ suppression of the omitted terms. In particular an internal chain on that chord is outside (5).

The starting propagator and leading $K_d$ are established results. The contributions developed here are the uniform pole and remainder estimates, the comparison and crossing law, the spectral estimate and the certified finite-field evaluation.

## 2. Physical input and analytic continuation

We take as external physics input the renormalized crossed-field expressions in [Phys. Rev. D 102, 053005, Appendix (A.1)–(A.7)](https://arxiv.org/pdf/2003.06909#page=15), with the sign fixed by the denominator in (A.6). Specifically the denominator before scaling is $l^2(1-\widehat\Pi)-\Pi_d$. For the on-shell optical theorem and survival exponent see [arXiv:1406.7235, Eqs. (4), (18)–(20)](https://arxiv.org/pdf/1406.7235#page=5). No assumption of one-loop dominance is imported. We use standard complex analysis (contour rotation, residues, analytic implicit functions), dominated convergence, Fubini, the contraction theorem, Euler's beta and gamma identities, Stirling estimates on vertical strips and Mellin inversion of the exponential. Details of the estimates follow.

Set
$$
 x=u(1-u),\quad 0<u<1,\quad r=a x^{-2/3},\quad \zeta=r-bx^{1/3},
 \quad \omega=e^{i\pi/3},\quad \kappa=\frac2{3\pi}.
$$
Integrals with $du$ run from zero to one. Define
$$
 f(z)=\omega\int_0^\infty e^{-t^3/3-\omega zt}\,dt,\quad
 H(z)=\int_0^z f(v)\,dv,\quad M(h)=3^{h/3-1}\Gamma(h/3)
      =\int_0^\infty t^{h-1}e^{-t^3/3}\,dt\quad(h>0).
$$
This is the outgoing branch of $i\int_0^\infty e^{-i(zs+s^3/3)}ds$ rotated to $s=e^{-i\pi/6}t$. For real $z$ the arc vanishes by a bound of order $R\int_0^{\pi/6}e^{-(C R^3-|z|R)\theta}d\theta$ for some $C>0$. The rotated representation continues it to complex arguments. Put
$$
 L=\log a+c+i\pi/3,\qquad B(q)=\mathrm B(q,q)=\Gamma(q)^2/\Gamma(2q).
$$
An explicit form of the scaled self-energy is
$$
 \begin{aligned}
 G(a,b)={}&\kappa\int x^{-1/3}(1+d x)f'(\zeta)\,du\\
 &-3\kappa b\left[\frac{L+10/9}{6}-\int x H(\zeta)\,du\right].
 \end{aligned}                                                     \tag{6}
$$
We suppress the mode index where convenient.

In the cited input the integration variable is $v=1/x$ from $4$ to infinity. Its transverse weight is $(v+d)v^{-13/6}/\sqrt{v-4}$ with prefactor $4\lambda\chi^{2/3}m^2/(3\pi)$, and the scalar weight is $v^{-5/2}/\sqrt{v-4}$ with prefactor $-4\lambda/\pi$. Changing variables and using both halves of $0<u<1$ gives (6) for $(\Pi_d+l^2\widehat\Pi)/(m^2g)$. To see the subtraction explicitly, write $f_1(z)=\int_z^\infty(f(v)-1/v)\,dv$ initially for $z>0$. Then
$$
 f_1(z)=\log z+c+i\pi/3-H(z).
$$
In fact $H(z)=\int_0^\infty e^{-t^3/3}(1-e^{-\omega zt})\,dt/t$. Insert $t^s$, take the finite part at $s=0$ and in the second term replace $e^{-t^3/3}$ by $1$. For real $z\to+\infty$ the replacement costs at most $\int_0^\infty t^2 e^{-zt/2}dt/3=O(z^{-3})$ at $s=0$. The difference $M(s)-\Gamma(s)(\omega z)^{-s}$ tends to $c+\log(\omega z)$. This gives the constant and the identity by differentiation. Hence $f_1(\zeta)-\log(1-bx/a)=\log a-\tfrac23\log x+c+i\pi/3-H(\zeta)$ by continuation from $b=0$. The logarithms must be continued together. Now $\int x\,du=1/6$ and $\int x\log x\,du=-5/18$ give (6). On compact $b$ sets the factor $e^{-rt/2}$ in the rotated integrals bounds derivatives uniformly after allowing $e^{|b|t}$, and $H(r)=O(1+\log(1+r))$. This proves analyticity in $b$ and permits local differentiation under the integral for $a>0$ (extra powers of $t$ against $e^{-rt/2}$ compensate endpoint powers from $a$ derivatives).

Dominated convergence gives
$$
 K_d=-\kappa\omega^2 M(2)[B(2/3)+dB(5/3)] .                       \tag{7}
$$
This agrees with the cited (A.9) and gives $K_2=3K_{-1}/2$, $\Re K_d=W_d/\sqrt3$.

## 3. Uniform control in a complex disk

Write $G_n=[b^n]G(a,b)$ and $h=\log(1/a)$. All decimal bounds used here are rational. Section 7 explains the numerical certificates. We use $M(1)=M(4)<1.29$, $.93<M(2)<.94$, $M(3)=1$, $B(1/3)<5.3$, $.75<c<.76$, $|c+i\pi/3|<1.4$ and $|K_d|<.527$. For $r\ge0$,
$$
 |f^{(j)}(r)|\le M(j+1),\qquad |f'(r)-f'(0)|\le\min(r,2).
$$
Split the $u$ integral at distance $\eta=a^{3/2}$ from either end. In the middle integrate $a(1/x+2)$, and at the ends use $x\ge\min(u,1-u)/2$ and $1+dx\le3/2$. Thus
$$
 |G_0-K_d|\le E(a)=\kappa a(3h+2+9\sqrt[3]2).
                                                                  \tag{8}
$$
This increasing bound is below $.086$ at $1/64$ and $.014$ at $1/512$.

Since $f''(0)=-1$ and $|H(r)|\le M(1)r$,
$$
 \begin{split}
 |G_1|&\le\kappa[4/3+(h+1.4+10/9)/2+4.5a],\\
 |G_1-P|&\le3.51a,\qquad
 P=\kappa(4/9+d/6-L/2).                                         \tag{9}
 \end{split}
$$
Indeed the second error is at most $\kappa a[M(4)(3/2) B(1/3)+3 M(1)]$. Here the $-L/2$ term comes from the Maxwell invariant.

For $n\ge2$, expansion of (6) using $x^{1/3}\le q=2/3$ and $M(n+2)=(n-1)M(n-1)$ gives
$$
 |G_n|\le A_n=
 \frac{\kappa q^{n-1}M(n-1)}{n!}\left[\tfrac43 q(n-1)+n/2\right].
$$
The two estimates use $\int(1+dx)\,du\le4/3$ and $3\int x\,du=1/2$, respectively. The recurrence $M(j+3)=jM(j)$ implies $M(j)\le1.5(j-1)!$ for integers $j\ge1$. Hence $A_n\le q^{n-1}/[2(n-1)]$. Summing the first terms through 40 with this last majorant thereafter gives
$$
 \sum_{n\ge2}A_n<.24,\qquad \sum_{n\ge2}nA_n<.56,\qquad
 \sum_{n\ge2}\binom n2 A_n<.43.                                 \tag{10}
$$
In particular, on $|b|\le1$,
$$
 \lambda|G_b|\le\lambda J(\log(4/\lambda))\le.015,\qquad
 |G_{bb}|/2<.43,\qquad
 J(t)=\kappa[4/3+(t+1.4+10/9)/2+4.5/64]+.56 .                   \tag{11}
$$
Here $h\le\log(4/\lambda)$ and the product with $\lambda$ is largest at $1/128$ by differentiation.

The map $b\mapsto\lambda G(a,b)$ sends the unit disk strictly into itself by (8), (11), with Lipschitz constant at most $.015$. Its unique fixed point is $b_p=\lambda Y$, where
$$
 |Y|\le(.527+.086)/.985<.63,\qquad
 |Y-K_d|\le E(a)+.015\cdot.63<.096.                              \tag{12}
$$
In particular $|b_p|<.005$, and (7) gives the stated quadrant and width bounds. The residue is $Z=(1-\lambda G_b(a,b_p))^{-1}$. For $F(y)=G(a,\lambda y)$ put $s(y)=(F(y)-F(Y))/(y-Y)$, with derivative at $Y$. Then $|s|\le.015$ and $|s(y)-s(Y)|\le.43\lambda^2|y-Y|$ by the integral Taylor remainder. Subtracting $Z/(y-Y)$ from $1/[(y-Y)(1-s(y))]$ proves (2) since $.43/.985^2<.45$.

## 4. Signs, monotonicity and the two competing corrections

### Absorption

Write $I(v)=\Im f(v)$ for real $v$. Integration by parts gives $f''=vf-1$. Hence $I''=vI$, $I(0)=\sqrt3 M(1)/2>0$, $I'(0)=-\sqrt3 M(2)/2<-.8$ and $I(+\infty)=0$ by the rotated integral. This implies $I>0$ and $I'<0$ for $v\ge0$. A first zero would have strictly negative slope by uniqueness of the ODE and would lead to a decreasing negative branch, contradicting the limit. Positive curvature then precludes a nonnegative slope. The signs persist down to $-2/3$ since there $|I|\le\int_0^\infty e^{-t^3/3+t/3}dt<2$ by $3t\le t^3+2$, so $|I'(v)-I'(0)|\le v^2$ on that segment. From section 2,
$$
 \int_0^\infty I(v)\,dv=\pi/3,\qquad
 \pi/3-\Im H(\zeta)=\int_\zeta^\infty I(v)\,dv \quad(\zeta\text{ real}).
$$
Consequently
$$
 -\Im G=\kappa\int x^{-1/3}
 \left[(1+dx)(-I'(\zeta))+3b x^{4/3}\int_\zeta^\infty I(v)\,dv\right]du .
$$
For $0\le b\le1$ both terms are nonnegative and the first is positive. For $b<0$, $\zeta>|b|x^{1/3}$ and $-I'(\zeta)=\int_\zeta^\infty vI(v)dv$ (the slope tends to zero). Since $1+dx\ge3x$ the sum is again positive. Thus $\rho=(-\Im G)/(\pi|y-G|^2)>0$ in the band.

### On-shell loss relative to the leading term

Put $r_m=4^{2/3}a$. By changing variables from $u$ to $r$ in the derivative at $b=0$,
$$
 \partial_a\Im G_0=3\kappa\int_{r_m}^\infty
        \frac{1+d x}{\sqrt{1-4x}}I(r)\,dr,\qquad x=(a/r)^{3/2}.  \tag{13}
$$
The weight is at least one since $(1-x)^2\ge1-4x$. Its excess is at most $\tfrac32 v^{-3/2}/\sqrt{1-v^{-3/2}}$ with $v=r/r_m$, using $1-\sqrt{1-z}\le z$. The integral of this majorant on $[1,\infty)$ is at most $3\pi/2$ by replacing $v^{-3/2}$ in the denominator by $v^{-1}$ and putting $v=t^{-2}$. Therefore
$$
 3\kappa(\pi/3-1.5r_m)\le\partial_a\Im G_0
 \le3\kappa(\pi/3+1.5r_m\,3\pi/2).
$$
The lower bound exceeds $.62$ throughout, the upper is below $.70$ for $a\le1/512$, and
$$
 W_d-w_0=\tfrac23 a+O(a^2)>0 .                                 \tag{14}
$$

### Gain due to propagation

Let $S=(G(a,b_p)-G_0)/b_p$. Equations (9)–(12) imply
$$
 |S-P|\le3.51a+.24|b_p|,\qquad \Re S>.34,\quad \Im S<-.05 .
$$
For $a\le1/512$ the bounds improve to $\Re S>.62$ and $\Im S<-.09$. The minimum real part in (9) occurs for $d=-1$ at the largest allowed $a$. Since $Y-G_0=\lambda Y S$,
$$
 w_p-w_0=\lambda[w_p\Re S-(\Re Y)\Im S]>0 .                     \tag{15}
$$
At $g=64\lambda$ the gain is at most $.015\cdot.63<.62/64$ by (11), less than the loss (14) using (13). At $g=4$, $a=\lambda/4\le1/512$, so (12) improves to $|Y-K_d|<.0235$, giving $w_p>.28$ and $\Re Y>.15$. The gain exceeds $\lambda(.28\cdot.62+.15\cdot.09)>.70\lambda/4$, greater than the loss.

### Strict monotonicity

We give the details because neither the small Lipschitz constant nor the signs at the ends alone imply uniqueness of the crossing. First,
$$
 |G_0'(a)|\le \kappa(6+3h).                                     \tag{16}
$$
In its integral the absolute integrand after removing $\kappa$ is at most $(1/x+2)\min(1,16/r^3)$ by the rotated integral for $f''$. Use the first bound on the middle with cutoff $\eta=a^{3/2}/4$ to get $3h+2\log4+2$. The ends cost at most $16(1+2\eta)\eta^2/a^3=1+2\eta$.

For $|b|\le.005$ one has
$$
 \left|G_a(a,b)-G_0'(a)+\frac{\kappa b}{2a}\right|
 \le 22\kappa |b|<.024 .                                        \tag{17}
$$
Indeed on the segment $[r,\zeta]$, $|f'''|,|f|\le2$ since the extra factor in the integral is at most $e^{t/100}$ and $3t\le t^3+2$. The first line of (6) then costs at most $2(3/2)B(1/3)|b|$ in units of $\kappa$, the $H$ term at most $6|b|$. The explicit $1/a$ term has **positive** imaginary part in $G_a$ at $b=b_p$ since $\Im Y<0$.

At fixed $\lambda$, $Y_a=G_a/(1-\lambda G_b)$ at the pole. With $t=\log(4/\lambda)$,
$$
 |Y_a-G_a|\le\frac{\lambda J(t)}{.985}
       [\kappa(6+3t)+.024+2\kappa\cdot.63]<.09 .                 \tag{18}
$$
Here $|b_p|/a=g|Y|\le4\cdot.63$. The bound increases with $\lambda$ because both linear factors in $t$ have positive coefficients and $t\ge\log512>2$, so it suffices to check $1/128$. By (13), (17) and (18), $\Im Y_a>.62-.024-.09>0$. Since $da/dg=-\lambda/g^2$, $w_p$ is strictly increasing in $g$. Together with the two end signs this proves the claimed unique crossing.

## 5. Crossing asymptotics and spectral error

At fixed $g$, (8)–(12) give $Y=K_d+O_g(\lambda T)$ and $S=P+O_g(\lambda)$. In particular the first correction to the width is
$$
 w_p=W_d-\frac{2\lambda}{3g}
 +\lambda\kappa W_d\left[\frac{\log(g/\lambda)}2+
   \frac49+\frac d6-\frac c2+\frac{\pi}{6\sqrt3}\right]
 +O_g(\lambda^2 T^2).                                            \tag{19}
$$
This follows from (14) and (15). The term with $\pi/(6\sqrt3)$ uses the phase of the scalar subtraction. One cannot substitute a moving $g_d^*$ directly into this fixed-$g$ estimate. Instead at the crossing, (13), (15), (11) and (12) imply $.62a\le.63\lambda J(\log(4/\lambda))$, so $a=O(\lambda T)$. Hence $h=T+O(\log T)$, $Y=K_d+O(\lambda T^2)$, $S=P+O(\lambda T)$ and $a^2/\lambda=o(1)$. Dividing the equality of loss and gain by $\lambda$ gives, with $B_* = 8/9+d/3-c+\pi/(3\sqrt3)$,
$$
 1/g_d^*=\frac{W_d}{2\pi}[h+B_*+o(1)].
$$
Now $h=T-\log(1/g_d^*)$ gives (3) by one substitution.

At fixed $g$, (9)–(12) also give
$$
 Z=1+\lambda P+O_g(\lambda^2T^2),\qquad
 \Im Z=-\lambda/9+O_g(\lambda^2T^2).
$$
Indeed $|G_b(a,b_p)-G_1|\le.86|b_p|$. The odd term in $-\Im[Z/(y-Y)]/\pi$ is $-(\Im Z)(y-\Re Y)/(\pi|y-Y|^2)$. The integral of $|y-\Re Y|/|y-Y|^2$ over the band is $2T+O(1)$ by the logarithmic primitive on each side of the center and the uniform bounds on $Y$. By (2) and the reverse triangle inequality the integral of the absolute discrepancy from the symmetric profile differs from the integral of the modulus of the odd term by at most $.90\lambda/\pi$. This proves (4), including its coefficient. These finite-band bounds imply no global contour closure or pure exponential law at arbitrary times.

### A finite-time test that does not assume pole saturation

Use the positive spectral weight in the band to form
$$
 A(\tau)=\int_{-1/\lambda}^{1/\lambda}\rho(y)e^{-iy\tau}\,dy,\quad
 \tau=m^2g t/(2k^0),\quad
 w_{12}=-\log\left|A(2)/A(1)\right| .
$$
An overall normalization of the amplitude cancels here. Equivalently $m^2g w_{12}/k^0$ is the mean logarithmic decay rate of $|A|^2$ between these times. The band and weight are part of the definition of this diagnostic.

**Corollary.** Throughout (1),
$$
 |A(\tau)-Z e^{-iY\tau}|\le1.5\lambda^2/\tau\quad(\tau>0),
 \qquad |w_{12}-w_p|\le6\lambda^2 .
$$
In particular $w_0<w_{12}<W_d$ for **both** polarizations at $\lambda=1/137,\ g=1$. This last statement retains the non-pole part of the selected spectrum.

To prove it, extend (10) by $\sum_{n\ge3}\binom n3 A_n<.15$ (through 40 as before, then use $n^2q^{n-1}$ with successive ratio below $.71$). With $F,s$ as in section 3 let
$$
 U_2(y)=\frac{s(y)-s(Y)}{y-Y}
       =\int_0^1(1-v) F''(Y+v(y-Y))dv.
$$
Then $|U_2|\le.43\lambda^2$, $|U_2'|\le.15\lambda^3$ and $|s'|\le.43\lambda^2$ by differentiation. The remainder $R=D-Z/(y-Y)=U_2/[(1-s(y))(1-s(Y))]$ satisfies
$$
 |R'|\le\lambda^3(.15/.985^2+.43^2\lambda/.985^3)<.16\lambda^3 .
$$
Integration by parts of $-\Im R/\pi$ on the band now costs at most $(2\cdot.45+2\cdot.16)\lambda^2/(\pi\tau)$.

For the pole profile alone on the full real line, the transform of $-\Im[Z/(y-Y)]/\pi$ equals $Z e^{-iY\tau}$ for $\tau>0$. Indeed write the profile as $[\bar Z/(y-\bar Y)-Z/(y-Y)]/(2\pi i)$ and close below, using the elementary Jordan contour estimate for each rational term. The omitted oscillatory tails converge. By (9)–(12)
$$
 .985<|Z|<1.016,\qquad |\Im Z|\le
 \lambda(1/9+3.51/64+.86\cdot.005)/.985^2<.176\lambda.
$$
On either tail $|y-\Re Y|\ge.995/\lambda>w_p$. Each of the even and odd components about $\Re Y$ decreases in magnitude outwards. Integration by parts of each costs at most twice its endpoint magnitude divided by $\tau$. Together both tails cost at most
$$
 \frac{4\lambda^2}{\pi\tau}
 \left[\frac{1.016\cdot.63}{.995^2}+\frac{.176}{.995}\right].
$$
Adding these bounds gives the first assertion. Since $e^{-.63}>.53$, $e^{-1.26}>.28$, the relative amplitude errors at both times are below $2.9\lambda^2$. Taking logarithms costs at most $2(2.9)\lambda^2/(1-2.9\lambda^2)<6\lambda^2$. Section 1's enclosures then imply the claimed strict ordering. Only the elementary pole profile was extended outside the band.

## 6. A certified endpoint expansion for the complex kernel

A Taylor expansion of $f'(a x^{-2/3})$ at $a=0$ inside (6) would encounter $\int du/x$. The following Mellin calculation retains endpoint contributions, including the half-integer powers. It also gives explicit complex error bounds at finite $a$.

Define
$$
 U(h,p)=\int x^{p-1}du\int_0^\infty t^{h-1}e^{-t^3/3}
      \big(e^{-\omega r t}-{\bf1}_{h=0}\big)\,dt .
$$
Here $h$ is a nonnegative integer local to this section. For $h=0$ the inner integral is $-H(r)$. Expanding only in $b$ gives
$$
 \begin{split}
 G_n={}&-\frac{\kappa\omega^{n+2}}{n!}\left[
 U(n+2,(n+2)/3)+d\, U(n+2,(n+5)/3)
 -3n\,U(n-1,(n+5)/3)\right]\\
 &-\mathbf1_{n=1}\kappa(L+10/9)/2.                               \tag{20}
 \end{split}
$$
Omit the $3n$ term entirely at $n=0$. In the scalar contribution use $\omega^3=-1$. Mellin inversion gives
$$
 U(h,p)=\frac1{2\pi i}\int_{\Re s=\sigma}
 \Gamma(s)M(h-s) B(p+2s/3)(\omega a)^{-s}\,ds,                    \tag{21}
$$
with $\sigma=1/4$ for $h>0$ and $\sigma=-3/4$ for $h=0$. For the latter use inversion of $e^{-z}-1$ by crossing the pole at zero, with $p=2$. On the initial lines $h-\sigma>0$, $p+2\sigma/3>0$, and $|\arg\omega|<\pi/2$ makes the exponential inversion absolutely integrable. Thus both integrations may be exchanged with inversion.

### Residues

Move the line to $1/4-R$, $R=12$. On fixed vertical strips the gamma functions supply exponential decay by Stirling's estimate, the beta ratio is polynomially bounded for large imaginary part, and $(\omega a)^{-s}$ costs at most $a^{-\Re s}e^{\pi|\Im s|/3}$. This justifies discarding horizontal segments. The poles crossed can only be $s=-j/2$, $0\le j<2R$, omitting $j=0$ for $h=0$. Put $v=p-j/3$ and let $H_m^{(1)}=\sum_{\nu=1}^m1/\nu$, $H_0^{(1)}=0$.

* For $j=2m$ and $v$ outside the nonpositive integers the contribution is $C_m B(v)$, where $C_m=(\omega a)^m(-1)^m M(h+m)/m!$.
* For $j=2m$, $v=-k$ a nonpositive integer, it is
$$
 3\binom{2k}k C_m
 \left[H_m^{(1)}-L-\tfrac13H_{(h+m)/3-1}^{(1)}
                  +\tfrac43(H_k^{(1)}-H_{2k}^{(1)})\right].
$$
* For $j=2m+1$ only $v=-k$ contributes. The term is
$$
 3\binom{2k}k (\omega a)^{m+1/2}
          \Gamma(-m-1/2) M(h+m+1/2).
$$

To check the double pole, writing $\epsilon=s+j/2$ gives
$$
 B(-k+2\epsilon/3)=\binom{2k}k
 \left[3/\epsilon+4(H_k^{(1)}-H_{2k}^{(1)})+O(\epsilon)\right].
$$
Multiply by the gamma Laurent expansion at $-m$, by $M(h+m-\epsilon)$ and by $(\omega a)^{m-\epsilon}$. In (20) $3p-h$ is divisible by 3. Thus $(h+m)/3$ at a double pole is a positive integer and $\Gamma'/\Gamma$ there equals $H_{(h+m)/3-1}^{(1)}-\gamma_E$. The Euler constants combine into $c$. For odd $j$ the argument of the gamma in $M$ is a half-integer, so the product reduces by recurrence to a rational times $\pi/\sqrt3$. These are the formulas in `pieces`. As a check the $n=0$, $j=2$ terms yield $G_0=K_d+\kappa a(3L-3-d)+O(a^2)$, consistent with (14).

### Bound on the displaced integral

Put $q_0=p+1/6$. An absolute bound on the remainder of the residue sum for each $U$ is
$$
 \boxed{\displaystyle
 a^{11}\frac{40[1+M(h+12)]}{\prod_{j=1}^{12}(j-1/4)}
 \prod_{j=1}^{8} 2\max\left(1,\left|1+\frac{1/2}{q_0-j}\right|\right)} .   \tag{22}
$$
Indeed $|\Gamma(1/4+i\tau)|\le10e^{-5\pi|\tau|/12}$ by rotating the defining gamma integral through $\operatorname{sign}(\tau)5\pi/12$, using $\Gamma(1/4)<5$ by splitting at one and $\cos(5\pi/12)>1/4$. Gamma recurrence back to the new line costs the displayed reciprocal product. For $M$ use its real integral and split at one to bound the modulus by $1+M(h+12)$. Also $|B(q_0+2i\tau/3)|\le B(q_0)\le2$ since $q_0\ge5/6$ (split at $1/2$ and use $x\ge\min(u,1-u)/2$). To shift its argument down by 8 use $B(z-1)/B(z)=2(z-1/2)/(z-1)$, bounding each ratio of moduli by the larger of its value at zero imaginary part and its limit at infinity. No $q_0-j$ vanishes. The remaining integral of $e^{-\pi|\tau|/12}$ with measure $d\tau/(2\pi)$ is $12/\pi^2<2$, and $a^{12-1/4}\le a^{11}$. This proves (22) also for the subtracted case. The bound is applied in both real and imaginary directions.

## 7. How the verification works

`verify_all.py` uses only Python integers and standard library rational arithmetic. Intervals have endpoints on a $10^{-60}$ grid. Products use all four corners with floor and ceiling, reciprocals check for exclusion of zero, and roots use integer inequalities. Complex values are rectangles. All printed decimals round outward. No floating point transcendental function is used.

* The code uses Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ with the alternating remainder, and $\log x=2\sum_{j\ge0}z^{2j+1}/(2j+1)$, $z=(x-1)/(x+1)$ after reduction to $1\le x\le2$. The tail after 70 terms is at most $3/3^{141}$. It computes $\Gamma(1/3),\Gamma(2/3),-\Gamma'(1)=\gamma_E$ by integrating the degree-550 Taylor polynomial of $e^{-t}$ exactly on $[0,125]$ against $t^{-2/3},t^{-1/3},-\log t$. Each absolute weight has integral below 800 there, so the Taylor error is bounded by $800\cdot125^{551}/551!$. Beyond 125 the weights are bounded by $t$ and $126(3/8)^{125}$ suffices since $e>8/3$. The reflection identity supplies a check.
* `universal` checks the arithmetic margins in sections 3–4, including the sums in (10), and their third derivative extension in section 5, with the first three tails bounded by $\sum_{n\ge41} n(2/3)^{n-1}$. The third derivative uses the geometric bound given in section 5. The exponential lower bounds use Taylor polynomials through degree nine. In `solve` the kernel through degree eight in $b$ uses (20)–(22). The solver checks $|b|<.01$ by the sum of absolute coordinate bounds at every evaluation. The remaining series errors in $G$ and $G_b$ are at most $.24(.01)^9$ and $.56(.01)^8$ by (10). Twelve fixed point iterations from zero enclose the exact twelfth iterate including evaluation errors. A final inflation by $.63(.015)^{12}$ covers its distance from $Y$. Differentiating the polynomial and including its tail encloses $Z$.
* For each mode 33 bisections in $[1,4]$ use strict signs of $-\Im Y-W_d$. The verifier retests both final endpoints. The analytic monotonicity proof makes a grid search unnecessary. A separate residual check evaluates $G(a,\lambda Y)-Y$ over the certified mode $-1$ box at $g=1$. Zero must be included for the original expression and excluded for each of six deliberate formula changes. These tests probe sensitivity to the selected mutations. They cannot validate the physical input.

### Independent absorptive check

At $a=1/137$, `airy_integrals` computes $\Im G_0$ from the ODE in section 4, without any Mellin residues. Set $x_0=48^{-3}$, $R_0=48^2 a$ and $I'(R_0 z)=\sum c_n z^n$. The equation $I''=vI$ gives
$$
 c_0=I'(0),\quad c_1=0,\quad c_2=R_0^2 I(0)/2,\qquad
 c_n=R_0^3 c_{n-3}/[n(n-2)]\quad(n\ge3).
$$
For $x\ge x_0$, $z=(x_0/x)^{2/3}\le1$. The uniform error beyond degree 299 is at most $2\sum_{n=300}^{302}|c_n|$ by the ratio test in each residue class. For $x<x_0$ monotonicity of $I'$ bounds its magnitude by $|I'(R_0)|$, itself bounded by the same series at one. The verifier checks this last bound is below $10^{-18}$.

To integrate the polynomial exactly up to interval rounding, let
$$
 J_t=48^t\int_{x\ge x_0} x^{t/3-1}du,\qquad s_0=\sqrt{1-4x_0}.
$$
The desired two integrals for $t=2,5$ use $48^{-t}\sum_{n<300}c_n J_{t-2n}$ with the two errors above multiplied by $B(t/3)$. For $p=t/3>0$,
$$
 J_t=48^t B(p)-2\sum_{j\ge0}\binom{2j}j\frac{x_0^j}{p+j}
$$
by the binomial series for the omitted ends. The tail after 18 terms is bounded by $2(4x_0)^{18}/(1-4x_0)$. Also $J_0=2\log((1+s_0)/(1-s_0))$. For $p<0$ integration of the derivative of $x^p\sqrt{1-4x}$ gives
$$
 J_t=((4p+2)x_0 J_{t+3}-2s_0)/p .
$$
The two independent enclosures of the imaginary part must overlap with their full difference contained in $(-10^{-16},10^{-16})$.

## 8. What is missing for the card

The proper kernel in (6) contains no exchanged quantum photon within the electron loop. Repeating it solves the reducible photon problem. This alone gives no estimate of the imaginary part of the omitted irreducible kernel, including internal photon chains, unstable electron and positron propagators and the vertex terms required for a consistent Ward identity. For context, [Phys. Rev. D 102, 053005](https://arxiv.org/abs/2003.06909) studies internal chains in the **electron** self-energy, and [Phys. Rev. D 105, 033005](https://doi.org/10.1103/PhysRevD.105.033005) develops the propagator structure further. No bound for the full photon kernel is inferred here from electron power counting.

For instance, if a diagonal proper correction $\Delta(y)$ in the same normalization were analytic with $|\Delta|\le\epsilon$ on a closed circle and its interior centered at $Y$ of radius $r$ inside the band disk, then $\epsilon<.985r$ would preserve one pole there by Rouché's theorem, and its displacement would be at most $\epsilon/.985$ by (11). Already at $g=1$ an error of order $10^{-3}$ in normalized width matters to the propagation gain. We have no such bound for the missing diagrams. A complete treatment must also resolve which cuts count as pair creation, specifying inclusivity over additional radiation and multiplicities, and relate that observable to propagation beyond the selected band. Thus neither the completeness of the leading large-$\chi$ class in one-flavor QED nor the full requested pair rate is established.

