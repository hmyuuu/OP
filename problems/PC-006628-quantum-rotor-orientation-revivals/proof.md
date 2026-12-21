# PC-6628 · A conditional test of persistent nanorotor reversals

## Result and limits

A signed orientation measurement could establish excess late-time reversals against a **specified and independently calibrated** classical release law. Here is one finite-spin certificate. It also gives a reason to insist on distributional calibration.

Write $x(t)=\mathbf n_2(t)\cdot\mathbf z$ for the projection of the **directed** intermediate axis on a fixed laboratory axis, $u=\nu_0t$, and $Q,C$ for the quantum and classical means of $x$. Use the asymmetric top and pair of release laws defined below. They match the entire initial pose distribution, the joint law of the two axial momentum projections, and the first and symmetrized second moments of the angular momenta.

* For **every** $900\le u\le1050$, $`|C(u)|<0.0173`$. This is an upper bound for the Euler flow including the error from using the laboratory direction.
* The following enclosures for $Q$ give at least nine sign changes of the ensemble mean in the same interval. Each sign-adjusted mean exceeds 0.467. The calculation uses the full free rigid-body Hamiltonian in each occupied sector.
* A second classical preparation with the same initial pose distribution, axial projections and momentum moments gives **all ten sign-adjusted means above 0.72**. It changes the transverse momentum distribution and its correlations with pose. Thus even this strong sign pattern, combined with those initial calibration summaries, would be insufficient to exclude general classical dynamics.

| $u$ | Time in ns at the example scale | Certified $Q(u)$ |
|---:|---:|---:|
| 905 | 432.106 | [−0.47548, −0.46728] |
| 920 | 439.268 | [0.52713, 0.53533] |
| 935 | 446.430 | [−0.56823, −0.56003] |
| 951 | 454.069 | [0.58817, 0.59637] |
| 966 | 461.231 | [−0.63106, −0.62286] |
| 981 | 468.393 | [0.62346, 0.63166] |
| 996 | 475.555 | [−0.60611, −0.59791] |
| 1012 | 483.194 | [0.56273, 0.57093] |
| 1028 | 490.834 | [−0.53552, −0.52732] |
| 1043 | 497.996 | [0.47149, 0.47969] |

The times are design choices from a model calculation. They must be fixed before seeing confirmatory data. Late recurrence suffices for the test. The result does not require an unbroken oscillation of equal amplitude since release.

This is a partial answer. There are no measured traces here. The preparation uses a finite spin mixture with a thermal scale set by its variance. It is a special model, distinct from the trapped displaced Gibbs state of [Ma, Khosla, Stickler and Kim, Eqs. (1)–(7)](https://arxiv.org/html/2007.10065v1). That paper motivates the separatrix comparison and gives approximate ensemble formulas as well as numerical examples. Here the classical bound is uniform on a late interval, and the quantum calculation has an explicit state error bound. Neither calculation uses the Gaussian-in-time decay approximation, an interpolation of quantum gaps across spins, or a tunnelling probability as a proxy for the observable. The two other supplied sources give broader context on [quantum rotations](https://arxiv.org/abs/2102.00992) and [roto-translational optomechanics](https://arxiv.org/abs/2507.20905). No claim of apparatus performance is needed.

## 1. Matched release models

Let $`d>0`$ and $`(A_1,A_2,A_3)=(2,3,4)d`$, so $`I_1:I_2:I_3=1.5:1:0.75`$. Measure angular momenta in units of $\hbar$, denoting space and body components by $\mathbf J,\mathbf L$. The physical mean spin is $`J_0=\hbar j_0`$. Take

```math
 j_0=99846,\qquad j=j_0+129(h-6),\quad
 \Pr(h)=2^{-12}{12\choose h},\qquad 0\le h\le12.
```

Then $99072\le j\le100620$, $\mathbb E j=j_0$, $\mathrm{Var}(j)=j_0/2$, and $u=2d\hbar j_0t$. Both even and odd $j$'s occur.

**Quantum release.** Use the incoherent mixture of $|j,m=j,k=j\rangle$ on $SO(3)$, where $`m=J_z,\ k=L_2`$. It is the stretched state in both indices. In Euler angles about the two chosen axes its wavefunction has modulus proportional to $\cos^{2j}(\theta/2)$, from the highest-weight rotation matrix element (the product of $2j$ spin-half overlaps). Here $\cos\theta=x(0)$. Thus the other two Euler angles are independent and uniform, and

```math
 B=\cos^2(\theta/2)=\exp[-X/(2j+1)],\qquad X\sim\mathrm{Exp}(1).
```

Indeed the Haar marginal of $B$ is uniform and the squared wavefunction gives density $(2j+1)B^{2j}$. In particular $`\mathbb E[x(0)\mid j]=j/(j+1)`$.

**Classical release.** Draw the same $j$ and pose. Write $\mathbf n=\mathbf n_2(0)$, let $\mathbf e$ be the unit projection of $\mathbf z$ into the plane perpendicular to $\mathbf n$, and let $\mathbf f$ be a perpendicular unit vector in that plane. Choose the convention that if $\mathbf e$ has components $(\cos\psi,\sin\psi)$ along body axes 1 and 3 then $\mathbf f$ has $(-\sin\psi,\cos\psi)$. Null sets at the poles can be ignored. Put

```math
 \mathbf J=j\mathbf n+a\mathbf e+b\mathbf f,\qquad
 a=j\tan(\theta/2),\qquad b=\pm a
```

with an independent fair sign. This gives $`J_z=L_2=j`$ identically. The transverse body momentum has uniform azimuth $\phi$, independent of $X$, and squared length $`r^2=L_1^2+L_3^2`$ with

```math
 Y=r^2/j^2=2(e^{X/(2j+1)}-1),\qquad \mathbb E Y=1/j.
```

The same squared length occurs transverse to the lab axis. At fixed $j$ both transverse covariance matrices are $j\mathbf 1_2/2$, and transverse space–body cross moments vanish by the independent lab azimuth. These are exactly the quantum moments by axial symmetry and the Casimir $j(j+1)$. In particular the mean kinetic energies agree. The operational match uses common measurable summaries. A classical joint law for all noncommuting projections cannot be inferred from them.

Each component has unconditional variance $j_0/2$ in its own frame. Define $`k_BT_{\rm eff}=\hbar^2 j_0/(2I_2)`$ by the axial variance. Then $`\hbar\nu_0/(k_BT_{\rm eff})=2/3`$. At a nominal spin frequency $`f=J_0/(2\pi I_2)=1`$ GHz, $\nu_0=2\pi f/3$, $T_{\rm eff}\simeq24.0$ mK and $`I_2\simeq1.676\,10^{-39}\ {\rm kg\,m^2}`$. For a scale illustration, a uniform ellipsoid of assumed density $`2200\ {\rm kg\,m^{-3}}`$ and semiaxes $l(1,\sqrt5,\sqrt7)$ has $I_2=32\pi\sqrt{35}\rho l^5/15$, giving semiaxes about $1.81,4.04,4.78$ nm. A polar marker or intrinsic asymmetry is needed to distinguish the ends. The ideal ellipsoid only illustrates inertia. Real moments after marking, alignment, preparation of the mixture and motional isolation need separate validation.

## 2. Quantum certificate for the laboratory observable

Within a fixed $`j>0`$ block, the projection of the direction operator $\mathbf n_2$ is $`\mathbf J L_2/[j(j+1)]`$. To see this, its three components form a vector under space rotations. On the space spin- $j$ index the vector representation occurs once in $`j\otimes j^*=0\oplus1\oplus\cdots\oplus2j`$, so the projected operator is $\mathbf J$ times a matrix on the body index. Contracting with $\mathbf J$ gives $L_2$, which determines the matrix. Equivalently this is the diagonal-in- $j$ direction-cosine identity for Wigner matrices. Free evolution preserves $j,m$, and the initial mixture has no inter- $j$ coherences. Thus only this projection contributes. In particular for $m=j$ the exact observable is $L_2/(j+1)$.

Remove the scalar $A_2\hbar^2 j(j+1)$. In time $v=uj/j_0$ the generator is $`M=(L_3^2-L_1^2)/(2j)`$. Using the body ladder operators $`L_3\pm iL_1`$ gives changes of $k$ by two. In the occupied block $k=j-2i,\ 0\le i\le j$, the initial state is the endpoint $e_0$, the observable is diagonal with entries $(j-2i)/(j+1)$, and $M$ is a real symmetric tridiagonal matrix with zero diagonal and links

```math
 b_i=\frac{\sqrt{(2i+1)(2i+2)(2j-2i)(2j-2i-1)}}{4j},\qquad 0\le i<j .
```

The matrix commutes with reflection $i\mapsto j-i$ and anticommutes with $D_{ii}=(-1)^i$. These identities permit a short certificate even though each block has about $10^5$ coordinates.

### A posteriori error bound

For each $j$, the program proposes up to 56 real weighted vectors $w_l$ and frequencies $E_l$ and forms

```math
 p(v)=\sum_l e^{-iE_l v}w_l .
```

Only the following checks are needed. No completeness or orthogonality assumption about the proposals enters.

```math
 \|w_l\|\le1,\quad \|(M-E_l)w_l\|\le10^{-10},
 \qquad \|p(0)-e_0\|\le0.002 .
```

Unitarity and integration of the inhomogeneous Schrödinger equation give

```math
 \|p(v)-e^{-ivM}e_0\|\le0.002+56|v|10^{-10}.
```

This includes the entire omitted spectrum. For $|v|\le1060$, including a complex phase error of $10^{-12}$ per term, set $`\delta=0.002+56(1060\,10^{-10}+10^{-12})`$. The expectation error for an observable of norm at most one is at most $(2+\delta)\delta$, also after averaging over $j$. The program checks this plus half a last decimal unit of the reported centers is below 0.0041.

### How the checks work

1. The floating-point search shoots from the first site and solves the reflection condition at the center by Newton iteration. Its seeds and output are untrusted. The program constructs rational vectors anew by a three-term recurrence on the left half, reflects them with either sign, and scales them approximately by endpoint value divided by squared norm.
2. With $S=2^{72}$ the exact integer square root gives $`B_i=\lfloor S b_i\rfloor`$. The resulting matrix $M_B$ with links $B_i/S$ differs in norm by at most $2/S$ from $M$ by the maximum absolute row sum. For $w=U/S,\ E=e/S$, the checked squared residual numerator is the sum of squares of $`B_{i-1}U_{i-1}+B_iU_{i+1}-eU_i`$, with missing terms zero. Reflection doubles the half sum and leaves a possible center row. The test requires $`\|(M_B-E)w\|\le10^{-10}-2/S`$.
3. Every positive frequency has partner $(-E,Dw)$. Their sum at even sites is $2\cos(Ev)w_i$ and at odd sites $-2i\sin(Ev)w_i$. The code checks a zero mode has no odd sites. At zero time the test of the summed vector is exact. To evaluate phases it takes the Taylor polynomial of $e^{ix}$ through degree 20 at $x=Ev/2^{16}$, $|x|\le1/6$, using rationals. The real-axis integral remainder is bounded by $|x|^{21}/21!$. Each rounding contributes at most $2/S$ in complex norm. Each of 16 squarings takes an error $\epsilon\le1$ to at most $3\epsilon+2/S$. The resulting bound is below $10^{-12}$.
4. The two reflected sites have opposite observable entries. Their squared moduli are subtracted with exact integer arithmetic, and any unpaired center has observable zero. The binomial average is rational. The printed intervals follow by checking each center within $0.000005$ of that average and adding the error above.

## 3. A uniform classical dephasing bound

### 3.1 Exact Euler clock and a period estimate

Fix $j$ and one initial condition. Let $R=|\mathbf L|=j\sqrt{1+Y}$, $w=uR/j_0$, $y=L_2/R$, and

```math
 p=(L_1+L_3)/\sqrt2,\quad q=(L_1-L_3)/\sqrt2,\quad
 s=2|pq|/R^2,\quad \zeta=\tfrac12\log|p/q| .
```

Use a prime for $d/dw$. Euler's equations give $p'=yp,\ q'=-yq,\ \zeta'=y,\ y'=-s\sinh(2\zeta)$ and

```math
 y^2=1-s\cosh(2\zeta),\qquad (y')^2=(1-y^2)^2-s^2 .
```

Here $s$ is constant. Cases $s=0,1$ have probability zero in the matched classical model. Write $y_s$ for the solution starting at its positive maximum $\sqrt{1-s}$. Reflection in each turning point gives $`y_s(w+P)=-y_s(w)`$, with consecutive zeros separated by the **half-period**

```math
 P(s)=2\int_0^{\sqrt{1-s}}\frac{dy}{\sqrt{(1-y^2)^2-s^2}}
 =\frac{2}{\sqrt{1+s}}K\!\left(\frac{1-s}{1+s}\right).
```

Here $K(m)=\int_0^{\pi/2}(1-m\sin^2 z)^{-1/2}dz$ uses the parameter convention. If $\zeta$ denotes its initial value, the released trajectory is $y_s(w+F)$ where

```math
 F=\int_0^\zeta\frac{dz}{\sqrt{1-s\cosh(2z)}} .
```

This phase matters because two samples with the same energy need not be at a crest at release.

We use the explicit estimate, with $L=\log(8/s)$,

```math
 |P(s)-L|\le \frac{s^2(L+2)}{1-s^2}. \tag{1}
```

For a derivation put $z=s^2,\ G(z)=P(\sqrt z)$. Differentiating the expression for $P$ gives
$(z(1-z)G')'=3G/16$. Indeed $m(1-m)K''+(1-2m)K'-K/4=0$ follows by expanding the integrand and integrating the powers of sine, whose resulting consecutive series coefficients have ratio $((n+1/2)/(n+1))^2$. Substitute $m=(1-\sqrt z)/(1+\sqrt z)$.

For completeness let $\eta=2s/(1+s)$. Substituting $t=\tan z'$ in the defining integral for $K(1-\eta)$ gives the integrand $`[(1+t^2)(1+\eta t^2)]^{-1/2}`$ on the positive half-line. On $t\ge1$ subtract $1/(t\sqrt{1+\eta t^2})$, whose integral is $\mathrm{arsinh}(1/\sqrt\eta)$. The remaining two integrals tend by domination to $\mathrm{arsinh}(1)$ and $\log2-\mathrm{arsinh}(1)$. Thus $G-L\to0$ as $z\downarrow0$. Splitting the original transformed integral at $1,1/\sqrt\eta$ bounds $K\le 2+\log(1/\sqrt\eta)$, so $G\le2L$. The ODE now implies $z(1-z)G'\to-1/2$ by integrability and the coefficient of $\log z$. Therefore

```math
 (G-L)'=\frac{-1/2+(3/(16z))\int_0^zG(r)\,dr}{1-z}.
```

Using $`\int_0^z L(r)\,dr=z(L(z)+1/2)`$, where $L(z)=\log(8/\sqrt z)$ in this computation, and integrating once gives (1).

### 3.2 Controlled replacement by a smoothed square wave

Let $c=|\cos(2\phi)|$, where $\phi$ is the initial body azimuth from axis 1. Then $s=cY/(1+Y)$, $\cosh(2\zeta)=1/c$, and $\zeta$ depends only on $\phi$. Use the domain

```math
 .001\le X\le40,\qquad c\ge.001 .
```

The omitted probability is at most $.002+e^{-40}$, since $`\Pr(c<\epsilon)=2\arcsin(\epsilon)/\pi\le\epsilon`$. On this domain

```math
 Y<1/2400,\quad |\zeta|<4,\quad
 v=uj/j_0\in(893,1059),\qquad
 P_0=\log\frac{8j}{cX}\in(9.8,27.5).
```

Also $|F-\zeta|\le Y/2$. Indeed $(1-b)^{-1/2}-1\le b$ for $0\le b\le1/2$, and integration gives at most $s|\sinh(2\zeta)|/2$. Set $v_0=v+\zeta$. Then $|w+F-v_0|\le530Y$.

For $q_0=X/(2j+1)$, the ratio

```math
 \frac{s}{cX/j}=\frac{2j}{2j+1}\frac{e^{q_0}-1}{q_0(1+Y)}
```

lies between $1/((1+1/(2j))(1+Y))$ and 1. Hence $0\le L-P_0\le1/(2j)+Y$ and $`L<28`$. Write $`\mathbb E_*`$ for integration on the retained domain without renormalizing. From (1), $s\le Y$ and $\mathbb E Y=1/j$,

```math
 \mathbb E_*|P-P_0|\le\frac{1}{j}\left(\frac32+
 \frac{30/2400}{1-1/2400^2}\right)<1.52/j . \tag{2}
```

Introduce an independent auxiliary $W$ of density $\tfrac12\mathrm{sech}^2 W$. It is a mathematical integration variable. Define

```math
 g(P_0,v_0)=\mathbb E_W\,\mathrm{sgn}\cos\!\left(\frac{\pi(v_0+W)}{P_0}\right).
```

At distance $b\in[0,P/2]$ from a nearest zero, the magnitude $f(b)$ of $y_s$ is between $`\sqrt{1-s}\tanh(\sqrt{1-s}\,b)`$ and $\tanh b$. This follows from $1-s-f^2\le f'\le1-f^2$ with $f(0)=0$. Concavity of $\tanh$ on the positive axis bounds the difference from $\tanh b$ by $s$.

To compare, move the argument of $y_s$ to $`Pv_0/P_0`$. Its slope is at most one in absolute value. The nearest zero now corresponds to the same half-integer multiple of the period as for $`v_0/P_0`$, with distances differing by at most $|P-P_0|/2$. For an isolated jump, smoothing the sign function with $W$ gives precisely a signed hyperbolic tangent. The adjacent jumps can change it by at most $`2\Pr(|W|\ge P_0/2)\le4e^{-P_0}`$. Consequently

```math
 |y_s(w+F)-g(P_0,v_0)|\le530Y+
 \left(\frac{|v_0|}{P_0}+\tfrac12\right)|P-P_0|+s+4e^{-P_0}.
```

The multiplier is below 110. Since $4e^{-P_0}=cX/(2j)$, the integrated error is bounded by

```math
 \frac{530+110(1.52)+1.5}{99072}<0.00705245 . \tag{3}
```

Finally $`|x-y|\le\|\mathbf z-\mathbf J/R\|=\sqrt{2(1-1/\sqrt{1+Y})}\le\sqrt Y`$ at **all** times by conservation of $\mathbf J$. Its mean is below $1/314$.

### 3.3 Cancellation of the radial integral

It remains to control the mean of $g$, including very small separatrix energies. Drop $`|W|>6`$ at cost at most $2e^{-12}$. Fix $\phi,W,j,u$ on the retained domain and set $A=v+\zeta+W\ge882$. The integral is

```math
 \int_{.001}^{40}e^{-x}\mathrm{sgn}\cos\!\left(\frac{\pi A}{\log(8j/(cx))}\right)dx . \tag{4}
```

This step uses independence of radial variable and angle. Expand the square wave in its odd cosine series with coefficients of absolute value $4/(\pi m)$ for odd positive $m$. For rigor first multiply by $`\rho^m,\ 0<\rho<1`$. This is convolution with the positive unit-mass Poisson kernel, bounded by one, and converges at every continuity point as $\rho\uparrow1$. Jump locations in (4) have measure zero.

Take the real part of the integral of $e^{-z}\exp(i m\pi A/\log(8j/(cz)))$. Rotate the integration segment to angle $\alpha=1.2$ radians with circular end arcs. The principal logarithm is analytic there, with positive real part for the log in the denominator. For $z=r e^{i\beta}$ the integrand has absolute value

```math
 e^{-r\cos\beta}\exp\!\left[-\frac{m\pi A\beta}
 {(\log(8j/(cr)))^2+\beta^2}\right].
```

Thus on the rotated ray an interval with upper log bound $p$ and integrated $e^{-r\cos\alpha}$ bound $M$ contributes at most

```math
 \frac4{3.14}M\frac{z_p}{1-z_p^2},\qquad
 z_p=\exp[-3.14(882)\alpha/(p^2+\alpha^2)].
```

Here we summed the odd powers and discarded the factors $1/m$. The pairs $(p,M)$ for the four intervals with endpoints $.001,.01,.1,1,40$ are
$(27.5,.009),(25.2,.09),(22.9,.9),(20.6,25/9)$.
These follow by monotonicity and $`\cos(1.2)>.36`$. The sum is below 0.00426803.

On each arc integrate the second exponential in $\beta$ using $p=27.5$ and extending the bound to infinity. This supplies another $1/m$. With $\sum_{m\ge1}m^{-2}\le2$, both arcs together cost at most

```math
 \frac8{3.14}\frac{27.5^2+\alpha^2}{3.14(882)}
 (.001+40e^{-14.4})<0.00071258 .
```

Both estimates are uniform in $\rho$, so dominated convergence on the original segment proves the bound on (4). Adding the tails, (3) and the direction error gives

```math
 |C(u)|\le .00426803+.00071258+.00201229+.00705245+.00318472
 <.0173 .
```

The argument holds separately at each allowed $j$. Its classical part also applies to any mixture of such spins within the certified range.

**Gaussian check.** Keeping the same conditional sampling of pose and direction given $Y,j$, replace the transverse pair by two independent $N(0,j/2)$ components. The density of $Y$ changes from $(j+1/2)(1+Y/2)^{-2j-2}$ to $j e^{-jY}$. Both dominate $j e^{-(j+1)Y}$, hence total variation is at most $1/(j+1)$. Any bounded orientation mean changes by at most $2/(j+1)$. Even with this addition the bound remains below 0.0173. This variation slightly changes the pose marginal.

## 4. Why pose and variance calibration alone can fail

Here is an explicit torque-free classical counterexample. Retain the same law of $j$ and the **entire same initial pose**, including the two uniform Euler angles. Keep $\mathbf J=j\mathbf n+a\mathbf e+b\mathbf f$ and $a=j\tan(\theta/2)$. Only the law of $b$ changes. All moment calculations in this section condition on $j$.

Set

```math
 P_*=15.34\,j/j_0,\qquad D_*=8j^2e^{-P_*},\qquad
 C_\psi=|\cos2\psi|,\quad S_\psi=|\sin2\psi|.
```

One has $`15.2<P_*<15.5`$ and $`.15j<D_*<.20j`$. On the event $`G=\{C_\psi\ge1/5,\ a^2\le4j\}`$ choose

```math
 |b|=\frac{\sqrt{a^2+C_\psi D_*}-aS_\psi}{C_\psi},
 \qquad \mathrm{sgn} b=\mathrm{sgn}(\cos2\psi\sin2\psi)
```

with arbitrary sign at a zero of the sine. Expanding the body components gives

```math
 L_1^2-L_3^2=(a^2-b^2)\cos2\psi-2ab\sin2\psi
 =-\mathrm{sgn}(\cos2\psi)\,D_* .
```

The law has concentrated separatrix energies. Also $`\Pr(G)>.869`$, since $`2\arcsin(.2)/\pi<.13`$ and $X\le7.9$ implies $a^2\le4j$, with $`e^{-7.9}<.001`$.

The second moment budget allows this choice. Squaring the expression and using $`\sqrt{a^2+C_\psi D_*}\ge a`$ yields

```math
 b^2\le a^2\frac{1-S_\psi}{1+S_\psi}+\frac{D_*}{C_\psi}.
```

The angle $2\psi$ folded to the first quadrant is uniform there, independent of $a$. The angular average of $`(1-S_\psi)/(1+S_\psi)`$ is $4/\pi-1$ by integrating $2/(1+\sin z)-1$. The average of $1/C_\psi$ restricted to $C_\psi\ge.2$, without renormalizing, is $2\log(5+\sqrt{24})/\pi$. Since $\mathbb E a^2=j/2$,

```math
 \mathbb E[b^2\mathbf1_G]\le(j/2)(4/\pi-1)+.20j(2/\pi)\log10<j/2.
```

On the complement take either sign fairly with $`b^2=(j/2-\mathbb E[b^2\mathbf1_G])/\Pr(G^c)`$. Thus $\mathbb E r^2=j$ again. Rotation of $\psi$ through $\pi/2$ preserves the prescription and rotates the transverse vector by a quarter turn. Both transverse body variances and their covariance match. The uniform independent lab azimuth gives the same lab moments and zero transverse space–body cross moments. Both axial projections still equal $j$. These equalities do not fix higher moments or pose–momentum correlations.

On $G$, $Y\le9/j$, $`s=D_* /(j^2+r^2)<.2/j`$ and $`\cosh(2\zeta)=r^2/D_*\le60`$, hence $`|F|<2.5`$. Now $`L=P_*+\log(1+Y)`$, so (1) gives $`|P-P_*|<.0001`$. Number the table rows $i=0,\ldots,9$, let $m=59+i$ and $\sigma_i=(-1)^m$. The ten delays obey $|u_i-15.34m|\le1.1$. Consequently

```math
 |w+F-mP|\le1.1\,j/j_0+1059Y/2+2.5+68(.0001)<3.7 .
```

The distance to the nearest zero exceeds $`P/2-3.7>3.8`$ with the sign at the $m$-th crest. Section 3.2 gives $`\sigma_i y>\tanh(3.8)-s>.998`$ and the tilt error is below .01. Including an adverse contribution from every sample outside $G$ yields

```math
 \sigma_i\,\mathbb E x(u_i)>.869(.988)-.131>.72 .
```

This example defeats a sign-and-threshold test based on moments alone. It does not reproduce every quantum amplitude. Its point is that a calibration which excludes such concentrations or correlations is essential.

## 5. A test using measured orientations

1. Independently characterize the inertias, rotation and timing scale, angular spread, release torques, signed readout and decoherence. A measurement even under $`\mathbf n_2\mapsto-\mathbf n_2`$, such as pure alignment $x^2$, cannot supply these signs. Use a polarity-sensitive channel and check it with opposite known orientations. Verify the classical transverse law on separate releases, including its shape near $`L_1^2=L_3^2`$. For example, for the body contribution it suffices to control the joint law of $`j,L_1,L_3`$ with $L_2=j$ and bound the lab tilt separately. The law of all transverse linear projections determines the pair by its characteristic function. Finite noisy calibration would need its own uncertainty analysis. A discrepancy of $\epsilon$ in total variation of the full classical release law costs at most $2\epsilon$ in the mean for deterministic free evolution. A quantum trace distance of $\epsilon$ has the same cost. Such tolerances must be established independently.
2. Pre-register the ten delays, their signs $\sigma_i=(-1)^{i+1}$ starting at $i=0$, and all exclusions. Randomize delay order and use a fresh release with a single final readout each time. The following illustration assumes independent bounded readings in $[-1,1]$, timing error $|\Delta u|\le.025$ independent of the release state, and a combined systematic deviation of the expected reading from its corresponding ideal mean at the actual delay at most .04. This budget must include model or calibration errors and any unaccounted environmental effects. It is an assumption, not an experimental estimate.
3. The classical bound is uniform across these timing errors. For the quantum signal $|dQ/du|\le1$. Indeed in sector $j$ the commutator of $M$ with $L_2/(j+1)$, multiplied by $i$, is up to sign $`\{L_1,L_3\}/[j(j+1)]`$. Its norm is at most one by $`(L_1\pm L_3)^2\ge0`$ and the Casimir. Multiplying by $j/j_0$ and averaging proves the claim. Thus each sign-adjusted mean reading is below .06 under the specified classical null and at least .40 under the quantum model. The timing allowance is about 12 ps at the example scale. A systematic error in the clock scale alone would have to stay within roughly $2.4\times10^{-5}$ at the last delay to fit that allowance.
4. Take **512 releases per delay**. Require all ten sign-adjusted sample means to exceed .23. For a one-sided error of .17 in a mean of bounded readings, Hoeffding's bound is $`\exp[-512(.17)^2/2]`$. A union bound over ten gives less than .0062 under either model for any wrong individual threshold decision. In particular, under the null the probability of declaring persistence is below .0062, and under the stated alternative the probability of missing it is below .0062. These are conditional sampling guarantees. They exclude neither calibration failure nor other dynamical mechanisms. If times are chosen after viewing data, use independent holdout releases.

An observation meeting these requirements would establish persistence relative to the calibrated classical law. It would not by itself isolate tunnelling from all other quantum contributions. Applying the test to a general thermal trap requires its actual released state, a defensible classical uncertainty set and data. The single temperature ratio in the question supplies none of these on its own.

## Reproduction

From the directory containing the three deliverables run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_all.py
~~~

The successful standard output is saved verbatim in `verification_output.txt`. The program uses only the Python standard library. It checks the numerical inequalities of the analytic proof with integers and fractions. For $0\le x\le40$ it bounds $e^x$ below by its series through degree 100 and above by adding the term of degree 101 divided by $1-x/102$. The only floating-point search proposes modes, which are subsequently certified. The mathematical reductions are given above for review.

The normal run requires the residual check to reject an injected error of approximately $10^{-3}$ in the endpoint of a proposed mode. To expose this as a failing run use `python3 -I -B -S verify_all.py --negative-control`. The expected failure is `ValueError: mode residual exceeds 1e-10`. Running with `-O` or `-OO` is also rejected.

