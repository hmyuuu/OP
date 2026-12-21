# Equal-time energy in the driven rough circle

## Results and scope

**The limsup for the specified launch curve remains open here.** I prove a sharp upper growth bound, a sufficient condition for growth of the mean, and restrictions on how the flow could break down.

Use the radius $R=1+0.03\cos(20t)$, wall speed $U=R'/2$, period $P=\pi/10$, $`R_*=0.97`$, and write $\langle\cdot\rangle$ for a period average. Put

```math
 \rho=R'/R,\qquad L=\log(R/R_*),\qquad
 \kappa=\tfrac29\langle \rho U e^{2L/3}\rangle.
```

The following statements concern the exact elastic first-contact dynamics. A regular prefix has finitely many hits, all transverse, with the disk strictly inside between hits.

**1. Upper envelope.** A single constant $C$ works for all prescribed angles and all physical times $T$ on their regular prefixes, including impacts.

```math
 E(T)\le \tfrac34\kappa^2 e^{-4L(T)/3} T^2+C(1+T).
 \tag{1}
```

Here $`0.020411295<\kappa<0.020411296`$. Whenever the flow exists on regular prefixes through $T$ for almost every launch angle, (1) also holds with $M(T)$ in place of $E(T)$. Under this hypothesis for each $T$,

```math
 \limsup_{T\to\infty}\frac{M(T)}{T^2}
 \le \tfrac34\kappa^2<0.00031247 .
```

The bound allows arbitrary changes of regime. The relative normal speed at impacts is separately $O((1+T)^{1/3})$. Some actual elastic trajectories with other initial data attain the leading term of (1) asymptotically.

**2. A sufficient finite entrance condition.** In a sufficiently fast rolling region, a smooth arc of post-impact data crossing the strip in Section 6 contains an accelerating orbit. For all large $T$ an interval of parameter length at least $c/T$ on that arc has energy at least $c'T^2$ at the *same time* $T$. Thus a crossing by a regular finite iterate of the given launch curve would imply $M(T)\ge c'' T$ for all large $T$, subject to almost-everywhere existence. The strip threshold here is existential. I have not established such a crossing for the specified launches.

**3. A criterion using one launch plus stability.** If even one regular launch has $E(t)/t^{2/3}\to\infty$ and $\limsup E(t)/t=\infty$, the same linear lower bound on the mean follows, subject to almost-everywhere existence. Section 7 proves this by showing that such a trajectory must enter and stay in the strip. I do not prove these two growth hypotheses for any prescribed angle.

**4. Regularity.** All prescribed launches are regular through $31P$. Over all finite impact indices combined, at most countably many angles encounter a nontransverse contact. Any finite accumulation of transverse hits must satisfy the simultaneous degeneracies in Section 4. In particular its phase lies within $0.14$ radians before or at minimum radius, the limiting slip relative to the wall is zero, and the limiting energy is below $8.81989$. Such accumulation really occurs for other initial data, as shown in Section 4.1. I have not ruled out a positive-measure set reaching this particular type of accumulation from the prescribed launches.

### Comparison

The question is [PC-90137, proposal 1702](https://github.com/OpenRSI-Foundation/physics-commons/issues/1702). The [pinned proposal notes](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/2915e884df34b9891ef12969db72b82a4df403d0/rough/README.md) give an exponential prefix estimate and a first-impact check at $T=0.0675$. The polynomial estimate (1) and the regularity results above address longer times. [R. S. Pinto, arXiv:2612.00185v1](https://arxiv.org/pdf/2612.00185v1), §§V–VII, X and Appendix B, gives rolling drift and slip amplification using approximations, and numerical evidence including a fit in collision count. The strip result below uses the full wall amplitude and controls a set of elastic trajectories in physical time. Its leading coefficient agrees with the continuous rolling calculation of §VIII B there, which concerns dissipative contact. No contact continuation is used here. [S. Oliffson Kamphorst and S. Pinto de Carvalho, arXiv:chao-dyn/9811023v1](https://arxiv.org/pdf/chao-dyn/9811023), §5, use conserved angular momentum for a specular particle. In this problem the jump of angular momentum is $-2R(b+s-U)/3$.

## 1. Exact variables and estimates on a flight

The energy is $E=|v|^2/2+s^2/4$ with outgoing values at a hit. The observable is $`M(T)=(2\alpha)^{-1}\int_{-\alpha}^{\alpha}E(T,\theta)\,d\theta`$ with $\alpha=3/20$. The launch point is $(R(0),0)$.

At a hit write $n,b$ for the radial and counterclockwise components. The update is $n^+=2R'-n$, $b^+=b-2(b+s-U)/3$, $s^+=s-4(b+s-U)/3$. Between hits the Cartesian velocity and $s$ are constant. Start the numbering at the inward launch, time $t_0=0$, with $s=0$, $n=-30\cos\theta$, $b=30\sin\theta$, $|\theta|\le 3/20$. Write

```math
 w_i=R_i(R'_i-n_i^+),\quad h_i=t_{i+1}-t_i,\quad
 K=(RR')',\quad k=K',\quad V_i=|v_i^+|.
```

Then $w_0=30R(0)\cos\theta$. At arrival $`w_{i+1}=R_{i+1}(n^-_{i+1}-R'_{i+1})`$. For the moment allow zero on arrival. A first return exists when $`w_i>0`$ because the squared gap $|x|^2-R^2$ is negative just after departure, and becomes positive eventually for $`V_i>0`$. At rest the radius is initially increasing and returns to its starting value. Any flight lasts at most $P$ if $V_i=0$. For $`V_i>0`$ one always has $`V_i h_i\le2.06`$.

With $h=h_i$, the squared gap has initial derivative $-2w_i$ and second derivative $2(V_i^2-K)$. Integration gives

```math
 \begin{aligned}
 2w_i &= h(V_i^2-\bar K_i),\qquad
 \bar K_i=2\int_0^1(1-z)K(t_i+zh)\,dz,\\
 w_i-w_{i+1}&=h^2\int_0^1 z(1-z) k(t_i+zh)\,dz .
 \end{aligned} \tag{2}
```

In particular $`|w_i-w_{i+1}|\le C\min(h^2,h)`$, the second bound also following by integration by parts. Constants $C$ below may change between uses.

For interpolation between impacts let the active tangential coordinate be the conserved angular momentum divided by the allowed radius, $b_{\rm act}=(x\times v)/R(t)$. Let $`b_{\rm inact}=b_{\rm act}/3-2s/3+2U/3`$. These exchange roles continuously at a hit. Label the continuous pair $`b_+,b_-`$ so $+$ is active first, and write

```math
 b_\pm=u\pm q,\qquad
 \dot b_{\rm act}=-\rho b_{\rm act},\qquad
 \dot b_{\rm inact}=-\rho b_{\rm act}/3+2U'/3 .
 \tag{3}
```

In particular $s=U-u\pm2q$ on the corresponding active flight. The labels track alternating tangential velocities even when a velocity changes sign.

We use the bounds

```math
 w_i h_i\le C\quad(h_i\le1),\qquad
 |w_{i+1}^2-w_i^2|\le C h_i,\qquad w_i\le C\sqrt{1+t_i}. \tag{4}
```

Indeed $`w_i\le1.03(V_i+0.6)`$, and the same bound holds at arrival. For $`h_i>1`$ both endpoint values are bounded. Combine these facts with (2). The variables $(u,q)$ are bounded on finite prefixes independently of impact count by (3) and the elementary linear growth inequality. Hence a lower bound on $w_i$ on a finite horizon precludes accumulation there by (2).

## 2. A common interval of regularity

Here $K=-12\cos(20t)-0.36\cos(40t)$ and $k=240\sin(20t)(1+0.12\cos(20t))$. The integral of $k_+=\max(k,0)$ over a period is 24. With $B=1.03$ take

```math
 F(w)=w^2/B^2-2.4w/B-24\log w \quad(w\ge5),
 \qquad F(w)=F(5)\quad(0\le w<5).
```

It is increasing above 5 and convex. For $w_i\ge5$, by $`V_i\ge w_i/B-0.6`$ and $\max K\le12.36$,

```math
 4/h_i\ge 2((w_i/B-0.6)^2-12.36)/w_i=F'(w_i)
```

using the right derivative. By (2), $`w_i-w_{i+1}\le(h_i/4)\int_{t_i}^{t_{i+1}}k_+`$. Thus by convexity, $`F(w_i)-F(w_{i+1})\le\int_{t_i}^{t_{i+1}}k_+(t)\,dt`$, also true if $`w_i<5`$. Now $`w_0>30.55`$ and $`F(30.55)-F(5)>31\cdot24`$. Thus no arrival through $31P$ can have $w\le5$. This proves the claim by (4) and (2).

## 3. The exceptional set for a contact at a finite index

Here is a functional independence argument to treat the given curve itself. I give details of the elementary one-variable differential argument behind the use of [J. Ax, *On Schanuel's conjectures*](https://doi.org/10.2307/1970774).

**Lemma.** For analytic germs $`f_1,\ldots,f_j`$ of one complex variable linearly independent over $\mathbb Q$ modulo constants, the field $`D=\mathbb C(f_l,z_l:1\le l\le j)`$, $`z_l=\exp f_l`$, has transcendence degree at least $j+1$.

To see this, use ordinary formal differentials over $\mathbb C$ on $D$. In a transcendence basis these are vectors of partial derivatives, extended to the finite algebraic extension by implicit differentiation (characteristic zero). The partial derivatives commute since their commutators vanish on the basis and hence on the algebraic extension. The closed forms $`\omega_l=dz_l/z_l-df_l`$ are linearly independent over $\mathbb C$. In fact a constant relation gives $`\sum c_l\,dz_l/z_l=dg`$ for $`g=\sum c_l f_l`$. For each nonzero integral vector $m$ use $`z^m=\prod z_l^{m_l}`$, which is nonconstant, as first basis variable $X$. Take the $X$ component and field trace down to the rational function field of the basis. This replaces $g$ by its trace and the logarithmic derivatives by those of the norms, as follows by summing over embeddings. The coefficient of $X^{-1}$ in a derivative of a rational function is zero. In a logarithmic derivative it is the integral order at $X=0$. Thus $c$ annihilates an integer vector $v$ with $`v\cdot m=[D:\mathbb C(\text{basis})]`$, by the norm of $X$. These vectors span over $\mathbb Q$, since otherwise some nonzero integral $m$ is perpendicular to all of them. Hence $c=0$.

The forms are independent over $D$ as well. Otherwise express one as a combination of an independent subset with coefficients $a_l\in D$. Take the exterior derivative, giving $`\sum da_l\wedge\omega_l=0`$, and insert ordinary germ differentiation in the first slot. All $\omega_l$ vanish on that derivation, so $`\sum a_l'\omega_l=0`$. Independence persists over the larger field of meromorphic germs by a nonzero minor. Thus the $a_l$ are constant, a contradiction. Finally the derivation is nonzero and annihilates all $j$ independent forms, proving the dimension bound.

**Claim.** No open analytic family of positive-duration flights starting on the launch curve can end in an identically tangent hit. Here preceding hits are transverse. We work on a small real open interval and use its complexified germs. Set $\xi=e^{i\theta}$ and $`z_l=e^{20i t_l}`$, now with $l$ indexing hits. If times $`t_1,\ldots,t_j`$ are rationally independent modulo constants, then $`\xi,z_1,\ldots,z_j`$ are algebraically independent. Indeed, each successive duration is algebraic over the previous data and $z_l$, by

```math
 R_l^2=R_{l-1}^2+2R_{l-1}n^+_{l-1}h_{l-1}+V_{l-1}^2 h_{l-1}^2. \tag{5}
```

Incoming components are $`(R_{l-1} n^+_{l-1}+V_{l-1}^2 h_{l-1})/R_l`$ and $`R_{l-1} b^+_{l-1}/R_l`$. All updates are rational. Apply the lemma to $20i t_l$. The resulting field has transcendence degree at least $j+1$ and is contained in an algebraic extension of $`\mathbb C(\xi,z_1,\ldots,z_j)`$, forcing independence. This reasoning uses that the preceding squared speeds are nonzero as germs, as established at the preceding induction steps. Below, squared speeds in this algebraic argument are sums of squares without complex conjugation.

Here are the details justifying independence inductively, including that the speeds in (5) are not identically zero. The first time is nonconstant by (5) and the varying $\cos\theta$. Whenever independence holds through $j$, view $z=z_j$ as a free indeterminate over the earlier data and put $p=3/200$. As $z\to\infty$, $R_j\sim pz$, $R'_j\sim20ipz$, and

```math
 h_{j-1}\sim \pm pz/V_{j-1},\qquad
 n_j^-=O(1),\quad b_j^-=O(z^{-1}),\quad
 n_j^+\sim2R'_j,\quad b_j^+\sim R'_j/3,\quad
 V_j^2\sim -C_0 z^2,\qquad C_0=(37/9)400p^2=0.37 .
 \tag{6}
```

These are just leading terms of the two quadratic roots in (5), valid for either sign and with the earlier field held fixed. Equivalently expand the square root as a formal series at infinity. This excludes identical tangency and proves nonconstancy of $V_j^2$. Initially $V_0^2=900$.

If $`t_{j+1}=\lambda t_j+d`$ with $\lambda$ rational and $d$ a rational linear combination of earlier times plus a real constant, then $`z_{j+1}=D_0 z^\lambda`$ with $D_0=e^{20id}$ algebraic over earlier data, of modulus one on the real interval. For $\lambda\ne1$, the right side of (5) for the new flight has leading term

```math
 -C_0(\lambda-1)^2p^2 z^4/V_{j-1}^2.
```

The left side forces $|\lambda|=2$. Comparing coefficients and taking absolute values on the real interval would give $`V_{j-1}^2=C_0(\lambda-1)^2`$, impossible by (6) or the initial speed. For $\lambda=1$, the duration is $`d>0`$. Dividing out $p^2 z^2$ gives

```math
 D_0^2=1+80i d-(37/9)400d^2 .
```

The squared modulus on the right is strictly greater than one for real $`d>0`$. This proves the induction. Fractional powers, if present, may be handled by using a common root of $z$ as indeterminate. The argument applies to the incoming data at the last hit without needing to continue through a tangency.

To pass from identities to null sets, on regular finite itineraries all preceding times are locally analytic by transversality. The first-root designation persists by the strict initial slope and strict interior gap away from the flight endpoints. At a putative tangent return the analytic gap has finite order $m\ge2$ in duration, since the periodic $R^2$ cannot equal a quadratic on an interval. Locally its derivative of order $m-1$ has a unique analytic zero as a function of angle. Plug this graph into the gap and first derivative. Their common zeros are isolated by the claim. For each fixed index and order these local charts have a countable subcover in angle-duration space. Taking the countable union proves the exceptional-set assertion. In particular a full phase volume argument is unnecessary here. First-contact times and energies on regular prefixes are Borel measurable by the same charts, splitting at $`t_i\le T<t_{i+1}`$ to use the outgoing value.

## 4. Necessary conditions for an infinite collision sequence in finite time

Suppose $`t_i\uparrow t_*<\infty`$ with all hits transverse. I show that at $`t_*`$ one must have

```math
 b_+=b_-=b=\sqrt{RR''}>0,\qquad
 0\le k\le \tfrac43(\rho b^2+b U'). \tag{7}
```

All quantities in (7) are limits. The following proof includes the endpoint $`k(t_*)=0`$.

The limits of the two coordinates exist by (3) and the finite prefix bounds, and $w_i\to0$ by (2). The last sign of $k$ on the left of $`t_*`$ must be positive by (2). Consequently $`20t_*`$ modulo $2\pi$ lies in $(0,\pi]$. Write $`\delta_i=t_*-t_i`$, $`k_0=k(t_*)`$. For each label $p$ put

```math
 D_p=b_p^2-RR'',\qquad
 H_p=2 b_p\{\rho(b_p-b_{\rm other}/3)+2U'/3\}.
```

Then

```math
 (R^2D_p)'=R^2(-k+{\bf1}_{p\ {\rm inactive}} H_p). \tag{8}
```

Write $D_i$ for the active value at $t_i$. Using $`V_i^2-K(t_i)=D_i-2R_i'w_i/R_i+w_i^2/R_i^2`$, (2) gives

```math
 D_i=\frac{2w_i}{h_i}+h_i\int_0^1(1-z)^2 k(t_i+zh_i)\,dz+O(w_i).
 \tag{9}
```

Both limit deficits are nonnegative. If both were positive then $`h_i=O(w_i)`$ and $`w_{i+1}\ge w_i(1-C h_i)`$, contradicting $w_i\to0$ and summability.

Take arbitrarily late indices $i$ such that $`M=h_i=\max_{j\ge i}h_j`$ (here $M$ denotes only a length), passing to a fixed active label $A$ on a subsequence. Let $B$ denote the other label and $r=h_{i+1}/M$. Telescoping (2) gives $`w_i=O(M\delta_i)`$, improved to $O(M\delta_i^2)$ if $k_0=0$. Thus $`D_A(t_*)=0`$. In particular $`R''(t_*)\ge0`$ and the phase is in $[\pi/2,\pi]$. Use $`H_A,H_B`$ without argument for the limiting values below.

**Case $`k_0>0`$.** From (8),

```math
 D_i-D_{i+2}=k_0(M+rM)-H_A rM+o(M).
```

Use (9) and $h_{i+2}\le M$ to bound this difference above by
$`2(w_i-w_{i+2})/M+k_0 M/3+o(M)`$. Equation (2) therefore gives

```math
 (H_A-k_0)r\ \ge\ k_0(1-r^2)/3+o(1). \tag{10}
```

In particular $r$ stays away from zero, $`D_B(t_*)=0`$ by (9), and $`H_A\ge k_0`$. For equal magnitudes $`|b_A|=|b_B|=\sqrt{RR''}`$ the $\rho$ term in $H_A$ is nonpositive and $U'\ge0$, so $`b_A>0`$.

If $`b_B=-b_A`$, write $H_B=-J$ with $J\ge H_A$. Take a longest $B$ flight $j$ in this tail, $h_j=m\le M$. Let $a,d$ denote the total remaining lengths of $A,B$ flights from $j$ inclusive. By (8), (9) and the telescoped (2),

```math
 (k_0+J)a+k_0 d+o(a+d)=D_j
 \le \frac{k_0+o(1)}{3}\left(\frac{M a}{m}+d+m\right)+o(a+d).
```

Since $m\le d$, absorbing the errors gives $`r\le m/M\le k_0/[3(k_0+J)]+o(1)`$. This contradicts (10) because for $`0\le r\le 1/[3(1+J/k_0)]`$, one has $`3(H_A/k_0-1)r+r^2<1`$ (substitute the upper endpoint). This proves (7) in this case.

**Case $k_0=0$.** Now the terminal phase is $\pi$ and $`k(t)=(\lambda+o(1))(t_*-t)`$ with $`\lambda=-k'(t_*)>0`$. At this phase $`H_p=(4/3)b_p U'`$ with $U'=6$. If $b_A$ were negative, (8) would give $`D_i\ge(\lambda/2+o(1))\delta_i^2`$, whereas (2), (9) give

```math
 D_i\le (\lambda+o(1))\left(\frac{\delta_i^2}{6}
       +\frac M3(\delta_i-M/4)\right)+o(\delta_i^2)
 \le(5\lambda/12+o(1))\delta_i^2.
```

Indeed $`2w_i=(\lambda+o(1))\sum_{j\ge i} h_j^2(\delta_j-h_j/2)/3`$ and $`\sum_{j\ge i}h_j(\delta_j-h_j/2)=\delta_i^2/2`$. Thus $`H_A>0`$.

For use below, if $`h_{i+1}=O(M\delta_i)`$, the two-step argument of (10) gives

```math
 (H_A+o(1))h_{i+1}
 \ \ge\ \lambda M(\delta_i/3-M/4)+o(M\delta_i). \tag{11}
```

In detail the drop of $D_A$ from (8) is $`\lambda M(\delta_i-M/2)-(H_A+o(1))h_{i+1}+o(M\delta_i)`$, since $`D_A(t_i)=O(\delta_i^2)`$ and the integrating factor changes by $O(M)$. The upper bound from (9) is
$`\lambda M(\delta_i-M/2)/3+\lambda M(\delta_i-M/4)/3+o(M\delta_i)`$.
If the limiting $D_B$ is positive, $`h_{i+1}=O(w_{i+1})=O(M\delta_i^2)`$, contradicting (11). So $`D_B(t_*)=0`$.

Suppose $`b_B=-b_A`$ so $`H_B=-H_A`$. Use the same longest $B$ flight $j$ and lengths $m,a,d$ as above, $\delta_j=a+d$. Equations (8), (9) give

```math
 \begin{aligned}
 (\lambda/2+o(1))\delta_j^2+(H_A+o(1))a
 &=D_j\\
 &\le\frac{\lambda+o(1)}{3}
 \left(\frac{M}{m}\delta_j a+\delta_j^2/2
                   +m(\delta_j-m/4)\right)+o(\delta_j^2).
 \end{aligned}
```

Here the first term on the right bounds the $A$ contribution to $2w_j/m$, and the second bounds the $B$ contribution. As $`m(\delta_j-m/4)\le3\delta_j^2/4`$, this implies $m=O(M\delta_j)$. At $j+1$ the active label is $A$, so $D_{j+1}\ge0$ for large $j$ by (9). Integrating (8) to the limit gives $d-m=O(\delta_j^2)$ because $`H_A>0`$. Hence $a\sim\delta_j$. Now use simply $`2w_j\le(\lambda+o(1))M\delta_j^2/6`$ and (9) to get

```math
 H_A h_{i+1}\le H_A m\le(\lambda/6+o(1)) M\delta_j
 \le(\lambda/6+o(1)) M(\delta_i-M).
```

This contradicts (11), since $`\delta_i/3-M/4-(\delta_i-M)/6\ge\delta_i/12`$. This completes (7).

Finally (7) gives $`240(1-0.12)\sin(20t_*)\le8\sqrt{12}`$. On the allowed half of the positive sine lobe this puts the phase in $(\pi-0.14,\pi]$. Here $b^2\le11.64$, $|R'|\le0.084$, $|U|\le0.042$, $s\to U-b$, and $`\frac12(R'^2+b^2)+\frac14(U-b)^2<8.81989`$. The relative slip tends to zero. These conditions alone give no measure bound for accumulation on the prescribed launch curve.

### 4.1 A genuine accumulating elastic orbit for other data

Fix $`t_*=P/2`$, $`b_*=\sqrt{R_*R''(t_*)}`$, $`H_*=8b_*`$ and $\lambda=4224$. There are post-impact data arbitrarily close in time to $`t_*`$ with infinitely many transverse first returns accumulating at $`t_*`$. They have

```math
 \delta_{i+1}\sim\frac{\lambda}{12H_*}\delta_i^2,\qquad
 w_i\sim\frac{\lambda}{12}\delta_i^3 .
```

No launch at time zero is claimed in this construction.

Prescribe the terminal values $`b_+=b_-=b_*`$ and integrate (3) backwards on a proposed alternating time partition. Define the $w_i$ backwards by the second identity of (2) with terminal value zero. This part does not yet impose the gap equation. To see the backward step, suppose a later partition has already been specified starting at distance $e$ from the terminal time. Its first interval has the label opposite to the one we will prepend, and the remaining distance after that first interval is $O(e^2)$. For the very last auxiliary interval we allow that remaining distance to be zero. Try a preceding start at distance $\delta$ with

```math
 e=y\delta^2,\quad y\in[c_*,C_*],\qquad
 c_*=\lambda/(24H_*),\quad C_*=\lambda/(6H_*).
```

The length is $`h=\delta-e>0`$. For uniform error estimates over the later partitions, (3) gives $`b_p=b_*+O(\delta)`$ by bounded coefficients, and the terminal integral of (2) from distance $e$ gives $O(e^3)$ for the later $w$, since $k=O(e)$ and lengths sum to $e$. From (8), the new active deficit is

```math
 D_i=\lambda\delta^2/2-H_*e+O(\delta^3).
```

Indeed this label is inactive for total length $e+O(e^2)$ after its own flight. The new $w_i$ is $\lambda\delta^3/12+O(\delta^4)$ by (2). The exact right side of (9), with $O(w_i)$ replaced by $`2R_i'w_i/R_i-w_i^2/R_i^2`$, is $5\lambda\delta^2/12+O(\delta^3)$. The difference of the two sides is consequently

```math
 \delta^2\{\lambda/12-H_*y+O(\delta)\}.
```

Varying $\delta$ at fixed $e$ is continuous. For sufficiently small $e$ the two endpoint signs are opposite, so the gap equation can be solved by a single backward step, preserving the partition bounds. All $w$ before the terminal time are positive by (2).

For each $N$, start with an auxiliary last interval from distance $\delta_N=\exp(-A2^N)$ to zero, with label given by the parity of $N$, and prepend $N$ solved flights. The bounds $`c_*\le\delta_{i+1}/\delta_i^2\le C_*`$ ensure $`|\log\delta_i+A2^i|\le \max(|\log c_*|,|\log C_*|)`$ by backward iteration. Choose $A$ large once so all the smallness conditions hold, including those for trial endpoints. By successive subsequences and the diagonal argument take limits at every fixed index of the times, tangential variables and $w_i$. Each limiting distance is positive, the distances decrease to zero, and each fixed flight satisfies both equations (2) and the exact tangential propagation since eventually it was a solved flight. Strict positivity of its outgoing and arriving $w$ follows by retaining the next terms of the positive sum in (2). The displayed asymptotics follow from the uniform estimates and the gap equation.

To realize the reduced data as actual flights, choose a starting point on the circle, use radial component $R'-w/R$ and recover $s$ from the two labels. The gap equality and angular momentum give the prescribed arrival position radius and incoming tangential component. Integrating the gap derivative gives the prescribed incoming relative normal speed by (2). To see that the return is first, the squared gap divided by elapsed flight time $`l>0`$ is

```math
 -2w_i+ l V_i^2 -2\int_0^l(1-v/l)K(t_i+v)\,dv .
```

Its second derivative is $`-2\int_0^1 z^2 k(t_i+zl)\,dz<0`$, and its derivative at the return is $`2w_{i+1}/h_i>0`$. Thus it is strictly increasing up to its zero. This completes the construction using only elastic impacts.

## 5. A uniform sharp physical-time envelope

### 5.1 Removing the leading oscillation

Linear interpolation of $w$ over each complete flight gives $|w'|\le C\min(h,1)$ by (2). Use $a=w/R$ and $Z=(u,q,a)$. Define the weights by

```math
 A_\pm=a^2+(u\pm q)^2,\qquad
 f_\pm=A_\mp/(A_++A_-).
```

Take the average of the two right sides in (3), written in $(u,q,a)$ with $a'=-\rho a$ for the moment, with weights $`f_+,f_-`$. Write it as $-\rho F(Z)+U'G(Z)$. Explicitly, putting $D=u^2+q^2+a^2$,

```math
 F=\left(\tfrac23 u(1-2q^2/D),\ \tfrac13 q(1-2u^2/D),\ a\right),
 \quad G=\left(\tfrac13,\ \tfrac{2uq}{3D},\ 0\right).
 \tag{12}
```

Let $\Phi_l$ be the flow for parameter $l$ of $F$, and $Y=\Phi_{L(t)}(Z)$, $`y=(Y_1,Y_2)`$. This change is invertible and homogeneous of degree one, with $`Y_3=w/R_*`$. At the origin extend the flow by zero. Differentiation estimates are used only away from zero. Existence for bounded positive and negative parameters and uniform comparison of norms follow from $|F(Z)|\le C|Z|$ and the same estimate backwards. Derivatives of order $j$ of the flow are $O(|Z|^{1-j})$ by smoothness and homogeneity. Write $\pi_2$ for horizontal projection, and

```math
 B(t,Y)=U'(t)\pi_2 D\Phi_L(Z)G(Z),\qquad Z=\Phi_{-L}(Y).
```

We will need the following precise cancellation. On an interval $I$ of length at most $P$ on which $|y|\ge N\ge1$,

```math
 y(\sup I)-y(\inf I)=\int_I B(t,Y(t))\,dt
 + O\left(\frac{|I|+1+\sup_I w}{N}
              +\int_I\frac{w}{N}|w'|\,dt\right).
 \tag{13}
```

For an even number of complete consecutive flights the first error can be improved to

```math
 O\left(\frac{|I|}{N}
 +\big|w(\sup I)Q(\sup I)-w(\inf I)Q(\inf I)\big|\right),
 \tag{14}
```

with the function $Q$ below evaluated along the trajectory.

To prove this, differentiate $y$. The averaged breathing term cancels by the flow identity $`D\Phi_L F=F\circ\Phi_L`$. The contribution from $w'/R$ is $O(w|w'|/N)$, since the horizontal components are even in $a$ and their second derivatives are $O(1/N)$ along the segment to $a=0$ when the horizontal size is comparable to $N$. More generally the horizontal map is uniformly comparable in norm to $(u,q)$, by (12) and integration of its bounded logarithmic rates. The remaining difference between actual and averaged derivatives is

```math
 \pm A_\pm Q(t,Z),\qquad
 Q=\frac{\pi_2 D\Phi_L(Z)(V_+(t,Z)-V_-(t,Z))}{2D},
 \tag{15}
```

where $V_\pm$ are the two instantaneous right sides from (3) including $a'=-\rho a$. On each flight $|Q|,|dQ/dt|,|d^2 Q/dt^2|\le C/N$ by homogeneity, bounded wall derivatives and $|Z'|+|Z''|\le C(1+|Z|)$ there. The function $Q$ itself is continuous through impacts.

On a full flight of length $h\le1$,

```math
 \int_{t_i}^{t_{i+1}} A_{\rm act}\,dt=w_i+w_{i+1}+O(h).
 \tag{16}
```

Indeed $`A_{\rm act}(t)=(w(t)^2+R_i^2 b_{\rm act}(t_i)^2)/R(t)^2`$. Replacing $w(t)$ by $w_i$ costs $O(h)$ in the integral by (2),(4). At departure
$`A_{\rm act}(t_i)=V_i^2+2w_i\rho_i-(R'_i)^2`$.
Multiply by $h(1-\rho_i h+O(h^2))$ from integrating $R_i^2/R^2$. The two terms $`2w_i\rho_i h`$ and $`-2w_i\rho_i h`$ cancel by (2), and $w_i h\le C$. This proves (16). The integral of $A_{\rm act}$ times the centered time $t-t_i-h/2$ is $O(h)$. After freezing $w$, the constant term integrates to zero and the remainder is $O((1+V_i^2)h^3)$. The centered second moment is also $O(h)$. Taylor expansion of $Q$ around the midpoint and (2) now give

```math
 \int A_{\rm act} Q\,dt=w_i Q_i+w_{i+1}Q_{i+1}+O(h/N).
 \tag{17}
```

For $`h>1`$ all of $w,b_{\rm act}$ are bounded on that flight and integration over any piece costs at most $C$ times its length divided by $N$. Short end pieces cost $O((1+w)/N)$ by (16) and bounded variation of $w$ there. Alternating (17) proves (13),(14). In (14) a long complete flight can also be included as both endpoint terms are $O(1/N)$. The cancellation does not require comparable flight times or a lower bound on either $A_\pm$.

If the prefix ends inside a flight, use its true next first root for the interpolation, even if that root is tangent. For an observation in this flight (including its departure) let $\sigma$ be the active sign, $b=u+\sigma q$, $`\delta=b_{\rm act}(t_i)-b`$, and $s=U-u+2\sigma q$. The label $b$ is an interpolation, so the speed in the energy must still be taken from departure. The exact split is

```math
 \begin{aligned}
 2b^2+(s-U)^2 &= 3u^2+6q^2,\\
 4E(t)&=3u^2+6q^2+2(n_i^+)^2+4b\delta+2\delta^2
                          +2U(s-U)+U^2 .
 \end{aligned}
```

For clarity, the following bound works at all sizes with $d=|(u,q)|$.

```math
 |4E(t)-3(u^2+2q^2)|\le 260+10d+5w^2 .
```

Indeed $`|\delta|\le \|R'\|_\infty V_i h_i/R_*<1.3`$. For $h_i\le1/3$, (2) gives $`|w-w_i|\le 240(1.12)h_i^2/6<7`$. For $`h_i>1/3`$ both nonnegative endpoints are at most $`1.03(3\cdot2.06+0.6)<7`$, so the same difference bound holds. Hence $`|n_i^+|\le8+w/R_*`$ and $`2(n_i^+)^2\le256+4w^2/R_*^2`$. Use $`|b|\le \sqrt2\,d`$, $`|s-U|\le\sqrt5\,d`$, and $|U|\le0.3$ in the split above.

Dividing the difference of squares by the sum of the square roots gives

```math
 \sqrt{E(t)}=\frac{\sqrt3}{2}\sqrt{u^2+2q^2}+O(1)
                    +O\left(\frac{1+w^2}{d}\right)
 \qquad (d\ge1).
 \tag{18}
```

In particular $\sqrt E\le C(1+|y|+w)$ by horizontal comparability. At a hit use the new departing flight throughout.

### 5.2 Bounding the normal velocity separately

In fact the $w_i$ in (4) satisfy

```math
 w_i=O((1+t_i)^{1/3}).
```

We need uniformity even when the tangential variables are much larger than $w$. Start a pair of flights with $w=w_i$ sufficiently large. Write $`H=h_i+h_{i+1}`$. Each length is $O(1/w)$ by (2) and $V_i\ge w/1.03-0.6$. The estimates (15)–(17) on this pair hold with $N=cw$ for some constant $`c>0`$, since $|Z|\ge cw$ is all that the estimates for $Q$ use. The extra derivative from $w'$ is bounded directly by $C|w'|$. The endpoint difference of $wQ$ is $O(H)$ by $|Q|+|Q'|\le C/w$. Thus

```math
 |Y(t_{i+2})-Y(t_i)|\le C H.
```

Here we use the two-flight cancellation only at the endpoints.

Freeze $`A_+,A_-`$ at the beginning of the pair. The lengths in their respective order are $(2w/A_\pm)(1+O(1/w))$. Indeed (2) gives this relative accuracy for the first flight as $A_{\rm act}\ge c w^2$ and $`V_i^2-A_{\rm act}=O(w)`$. Over one flight both $b$ coordinates change by at most a constant, since $`V_i h_i\le2.06`$ and $U$ is bounded. Also $a$ changes by $O(1)$, so each $\sqrt{A_\pm}$ changes by $O(1)$, proving the second approximation. Equation (2) then yields

```math
 w_{i+2}^2-w_i^2
  =-\tfrac13 k(t_i)w(h_i^2+h_{i+1}^2)+O(H/w)
  =-\tfrac23 k(t_i) H\,\mathcal S(R_i,Y_i)+O(H/w),
```

where, at fixed $Y$, $`Z=\Phi_{-\log(R/R_*)}Y`$, $`w=R_*Y_3`$ and

```math
 \mathcal S(R,Y)=w^2\frac{A_+^{-2}+A_-^{-2}}{A_+^{-1}+A_-^{-1}}.
```

The bounds $|\mathcal S|+|\partial_R\mathcal S|\le C$, $|\partial_Y\mathcal S|\le C/w$ are uniform. In detail, $w^2/A_\pm$ are bounded and their $Y$ derivatives are $O(1/w)$ by the bounded differential of the flow. Under variation of $\log R$ at fixed $Y$, $b_\pm$ have derivatives bounded by $C\sqrt{A_\pm}$ because in (12) the term from the other velocity is bounded by $`C A_\pm\sqrt{A_\mp}/(A_\pm+A_\mp)`$. This proves the $R$ bound for $w^2/A_\pm$. The function $(p^2+q^2)/(p+q)$ has bounded partial derivatives for $`p,q>0`$, giving the stated estimates.

Write $K(t)=\widehat K(R(t))$, possible here since $\cos(40t)=2\cos^2(20t)-1$. The bounded correction

```math
 C_1(R,Y)=\tfrac23\int_{R_*}^R \widehat K'(v)\mathcal S(v,Y)\,dv
```

has $Y$ derivative $O(1/w)$. Over the pair its increase is $`\tfrac23 H k(t_i)\mathcal S(R_i,Y_i)+O(H/w)`$, by the endpoint bound on $Y$ and the fixed- $Y$ derivative estimates. Thus $w^2+C_1$ changes by $O(H/w)$ and its $3/2$ power by $O(H)$ above a fixed large threshold. Summing along either parity gives the claimed bound, since a pair starting below threshold can only reach bounded $w$ by (2),(4) and the bounded endpoint velocities for long flights. The same bound holds for the interpolation, as the change over any single flight is bounded.

### 5.3 Averaging one wall cycle

First set the third component to zero. Write $\phi_l$ for the planar flow, and $F,G$ also for their planar restrictions. In this plane put

```math
 m=\frac{u^2-q^2}{u^2+q^2},\quad n=\frac{2uq}{u^2+q^2},\qquad
 F=m(2u/3,-q/3),\quad G=(1/3,n/3).
```

Here $n$ is only a direction coordinate. Direct differentiation gives

```math
 H=DF\,G-DG\,F=\tfrac29 m^2(m,n).
 \tag{19}
```

For any field $J$ put $`(\phi_l)_*J(y)=D\phi_l(\phi_{-l}y)J(\phi_{-l}y)`$. Differentiating the flow composition gives $`\partial_l(\phi_l)_*G=(\phi_l)_*H`$. Integration by parts for fixed $y$ yields the planar mean

```math
 \mathcal B(y)=\langle B(t,(y,0))\rangle
       =-\langle \rho U(\phi_L)_*H(y)\rangle .
 \tag{20}
```

For $`b>0`$ write $`\|v\|_b=(v_1^2+bv_2^2)^{1/2}`$. We use two weights, $\beta=5/2$ for the size of $y$ and $\gamma=8/3$ for its averaged velocity. I first prove

```math
 \|\mathcal B(y)\|_\gamma\le\kappa \qquad (y\ne0).
```

Along $\phi_l$ one has $m'=m n^2$ and $(n^2)'=-2m^2 n^2$. The entries of $J=DF$ are

```math
 J=\tfrac13
 \begin{pmatrix}
 2(m+n^2)&-2(1+m)n\\
 -(1-m)n&n^2-m
 \end{pmatrix}.
```

For a variational vector $(X,Y)$ the derivative of half its squared $\gamma$-norm is $`J_{11}X^2+(J_{12}+\gamma J_{21})XY+\gamma J_{22}Y^2`$. Since $-1\le m\le1$, $J_{22}\le5/12$ by completing the square, and $2(1+m)+\gamma(1-m)\le2\gamma$. Thus the mixed term is at most

```math
 \tfrac{2\gamma}{3}|nXY|
 \le \tfrac{4\gamma}{9}n^2X^2+\tfrac{\gamma}{4}Y^2 .
```

So the logarithmic norm growth rate is at most $2/3+2n^2$, using $`2/3+4\gamma/9=50/27<2`$. We have $`0\le L\le\log(103/97)<1/16`$. Put $\xi=n^2$ at the starting direction $\phi_{-L}(y)$. Since $n^2$ decreases weakly, (19) gives

```math
 \|(\phi_L)_*H(y)\|_\gamma
 \le \tfrac29 e^{2L/3}
       (1-\xi)\sqrt{1+5\xi/3}\,e^{\xi/8}
 \le \tfrac29 e^{2L/3}.
```

Indeed for $0\le\xi\le1$,

```math
 (1-\xi)\sqrt{1+5\xi/3}
 \le (1-\xi)(1+5\xi/6)
 \le 1-\xi/8\le e^{-\xi/8}.
```

Now (20) and $\rho U\ge0$ give the claimed norm bound. At either horizontal ray $D\phi_L$ is diagonal with entries $e^{2L/3},e^{-L/3}$ and $\mathcal B=(-\kappa,0)$. Equations (19) and (20) also give

```math
 \mathcal B(-1,r)=(-\kappa+O(r^2),\,2\kappa r+O(r^2)).
 \tag{21}
```

The horizontal column of $D\phi_L$ has second entry $O(r^2)$ there because homogeneity and reflection symmetry imply that the second component of $\phi_L(u,q)$ is $e^{-L/3}q+O(q^3/u^2)$ near a ray. The ratio $q/u$ at $\phi_{-L}(-1,r)$ is $-e^L r+O(r^2)$, giving the stated derivative.

**Phase comparison.** In the full three-dimensional flow, uniformly in $a$, for $`y=\pi_2\Phi_L(u,q,a)`$ we have

```math
 \sqrt{u^2+2q^2}\le e^{-2L/3}\|y\|_\beta .
 \tag{22}
```

In fact let $`(u_l,q_l,a_l)=\Phi_l(u,q,a)`$, $`D_l=u_l^2+q_l^2+a_l^2`$ and $`\chi_l=u_l^2/D_l\in[0,1]`$ off the origin. Directly from (12),

```math
 \begin{aligned}
 (e^{-4l/3}q_l^2)'&=-\tfrac23(1+2\chi_l)e^{-4l/3}q_l^2,\\
 \big(e^{-4l/3}(u_l^2+\beta q_l^2)\big)'
 &=-\tfrac23\big[4\chi_l+\beta(1+2\chi_l)\big] e^{-4l/3}q_l^2 .
 \end{aligned}
```

The first line bounds $e^{-4l/3}q_l^2$ by $q^2$. The loss in the second line integrated from $0$ to $L$ is at most $(23/3)Lq^2\le(23/48)q^2$. Therefore $`e^{-4L/3}\|y\|_\beta^2\ge u^2+(97/48)q^2\ge u^2+2q^2`$. The origin is immediate. Equality in (22) holds on the horizontal ray $q=0$ even for nonzero $a$.

### 5.4 Long-time conclusion and the remainder in (1)

Fix $`0<\eta<\kappa`$. On a late period $I=[t,t+P]$ where $`\|y(s)\|_\beta\ge\eta s`$, use $N=\eta t/\sqrt\beta$ in (13), since $`|y|\le\|y\|_\beta\le\sqrt\beta\,|y|`$. In this section constants can depend on $\eta$. Write $`W_0=1+\sup_I w=O(t^{1/3})`$. The oscillation of $y$ on $I$ is bounded by a constant by (13), applied also to subintervals. In fact $w|w'|\le C$ by (2),(4). Both tangential labels and $w$ vary by only $O(1)$ even on a full flight overlapping the period, by (3), $`V_i h_i\le2.06`$ and bounded $U$. Consequently $|Z|\ge c t$ on these flights and $w\le C W_0$ there.

Use a continuous endpoint correction, for flight sign $\sigma=\pm1$ and $`z=(s-t_i)/h_i`$,

```math
 \widetilde y(s)=y(s)+\sigma((1-z)w_iQ_i-z w_{i+1}Q_{i+1}).
```

The signs alternate so both definitions agree at each hit. The correction is $O(W_0/t)$. Put $p=\widetilde y(t)$, $e=p/|p|$ and $r=|e_2|$. From (13), homogeneity and evenness in the third component,

```math
 \Delta\widetilde y=P\mathcal B(p)+O(W_0/t)
```

over the period. Indeed one can freeze $y$ at $p$ with error $O(1/t)$ and set $Y_3=0$ at cost $O(W_0^2/t^2)$.

Let $`v=\nabla\|p\|_\beta=(p_1,\beta p_2)/\|p\|_\beta`$. The two weights give a uniform directional estimate. By weighted Cauchy–Schwarz,

```math
 \begin{aligned}
 v\cdot\mathcal B(p)
 &\le \|\mathcal B(p)\|_\gamma
        \sqrt{v_1^2+v_2^2/\gamma}\\
 &\le \kappa\sqrt{1-(1-\beta/\gamma)
                       \frac{\beta p_2^2}{\|p\|_\beta^2}}
 \le \kappa(1-r^2/32).
 \end{aligned}
```

Here $1-\beta/\gamma=1/16$, $`\beta p_2^2/\|p\|_\beta^2\ge r^2`$ and $\sqrt{1-z}\le1-z/2$ for $0\le z\le1$. For $r$ bounded below by any fixed positive number this strict loss absorbs the coarse error and the $O(1/t)$ Taylor error in the norm increment for all sufficiently late periods. Indeed the increment vector is bounded and the norm Hessian is $O(1/|p|)$.

For $r$ small we need the finer estimate

```math
 v\cdot\Delta\widetilde y=P v\cdot\mathcal B(p)
          +O(W_0 r/t+W_0^2/t^2).
 \tag{23}
```

The same formula holds for either horizontal unit vector in place of $v$. In each case $|v_1|\le1$ and $|v_2|\le\beta r$.

**Freezing the field.** Freezing in the projected integral of $B$ costs $O(r/t+W_0^2/t^2)$. First remove the third argument by evenness. In the horizontal plane the first component is even in the second variable and homogeneous of degree zero, so its gradient vanishes on the horizontal ray. The Hessian is $O(t^{-2})$ on the segments from $p$ to $y(s)$, and the gradient at $p$ is $O(r/t)$ by smoothness on the unit circle. The second component has gradient $O(1/t)$.

**Short flights.** For small $r$ both tangential magnitudes on the overlapping flights are at least $ct$. Indeed, $w/|p|=o(1)$, the inverse flow preserves the horizontal axis and is uniformly continuous on compact sets of directions and phases, and the labels change by $O(1)$ on each such flight. Thus $h\le C W_0/t^2$ by (2), $|w'|\le Ch$, and the integrated contribution from $w'$ is $O(W_0^2/t^3)$. In (15), $|v\cdot Q|\le C(r+1/t)/t$. The first component of $Q$ vanishes at $q=0$ since the difference of the two fields there points along $q$ and $D\Phi_L$ preserves that direction. The ratio $|q|/|(u,q)|$ is $O(r+1/t)$ by (12), the inverse change and bounded oscillation.

**Endpoint terms.** Differentiating the correction replaces the unsigned term $A_{\rm act}Q$ in (15) by

```math
   (A_{\rm act}-b)Q+bQ-(w_i Q_i+w_{i+1}Q_{i+1})/h,
   \qquad b=(w_i+w_{i+1})/h .
```

Pointwise $`|A_{\rm act}-b|\le C W_0`$ by (2), the departure identity used in (16), and $`h(1+V_i^2)\le C W_0`$. Hence the projected first term contributes $O(W_0(r+1/t)/t)$. For a complete flight the integral of the last two terms has norm at most $`C(W_0 h^2+|w_i-w_{i+1}|h)/t`$, by the trapezoid error for $Q$ and $|Q'|+|Q''|\le C/t$. On the at most two cut flights, subtract $Q(s)$ from the two endpoint values to bound the integrand by $C W_0/t$. Summation using $h\le C W_0/t^2$ gives $O(W_0^2/t^3)$.

This proves (23). Write $\Delta=\Delta\widetilde y$. By smoothness of $\mathcal B$ at both horizontal rays and the coarse estimate, $|\det(e,\Delta)|=O(r+W_0/t)$. The exact identity

```math
 \|p+\Delta\|_\beta^2
 =(\|p\|_\beta+v\cdot\Delta)^2
    +\frac{\beta\det(p,\Delta)^2}{\|p\|_\beta^2}
```

shows that the error in passing from the projection to the norm increment is $O((r+W_0/t)^2/t)$, because $`\|p\|_\beta+v\cdot\Delta\ge ct`$ at late times. With $`A=P\kappa/32>0`$, the norm increment is therefore at most

```math
 P\kappa-Ar^2+C\left(r^2/t+W_0r/t+W_0^2/t^2\right).
```

For late periods $C/t\le A/2$ and $`C W_0r/t\le Ar^2/2+C^2 W_0^2/(2At^2)`$. Combining both direction ranges gives

```math
 \|\widetilde y(t+P)\|_\beta-\|\widetilde y(t)\|_\beta
 \le P\kappa+O(W_0^2/t^2)=P\kappa+O(t^{-4/3}).
```

Since $`4/3>1`$, the error sums to a bounded amount on any sequence of consecutive periods starting beyond a fixed late time $t_0$, independently of the first phase. If $`\|y(T)\|_\beta>\eta T`$, start at the last equality $`\|y(s)\|_\beta=\eta s`$ in $[t_0,T]$, or at $t_0$ if there is none. Continuity gives the required lower threshold thereafter. Use $s=t_0$ in the latter case. The starting size is at most $\kappa s+O(1)$ by $`\eta<\kappa`$ or the finite-time bounds. Sum the complete periods from $s$ using the continuous correction, which costs $O(1)$ at the two ends. A leftover interval of length less than $P$ costs $O(1)$ by (13). Including the cases below threshold and $T\le t_0$ yields

```math
 \|y(T)\|_\beta\le\kappa T+O(1).
```

**Energy and mean.** Use the all-size error bound preceding (18), (22), $`d\le\|y\|_\beta`$ and Section 5.2. Uniformly over all regular prefixes,

```math
 \begin{aligned}
 4E(T)&\le 3e^{-4L(T)/3}\|y(T)\|_\beta^2
                 +C(1+\|y(T)\|_\beta+w(T)^2)\\
 &\le 3e^{-4L(T)/3}\kappa^2T^2+O(1+T).
 \end{aligned}
```

Indeed the bounded speed error costs $O(1+T)$ on squaring, and $w^2=O((1+T)^{2/3})$. This proves (1) without dividing by a possibly small speed. All constants can be chosen for a bounded set of initial data at the wall. In particular they are independent of launch angle, phase and impact count for the prescribed family. At each $T$ for which the prescribed dynamics exist almost everywhere, finite-index nontransverse contacts affect at most a countable set by Section 3. With no continuation past accumulation this leaves regular prefixes almost everywhere. Section 3 also gives measurability. Integration against $d\theta/(2\alpha)$ gives

```math
 M(T)\le \tfrac34\kappa^2 e^{-4L(T)/3}T^2+C(1+T)
```

with the same $C$ as in (1). Dividing by $T^2$ and using $L(T)\ge0$ gives the stated conditional limsup. This requires no uniform choice of the exceptional null set in $T$.

## 6. Elastic trajectories near the fastest rolling ray

I prove the existence and width assertion here. This also verifies sharpness of the leading term of (1) as a general elastic bound. Fix any $`0<w_-<w_+<\infty`$. At a post-impact section, take two flights per step starting with $+$ active. Define

```math
 y=\pi_2\Phi_L(u,q,w/R),\qquad x=-1/y_1>0,\qquad r=x y_2 .
```

In this section $x$ is a scalar inverse speed. One may choose the starting hit for the label $+$ afresh. The following entrance condition is sufficient. For some sufficiently small fixed $`d>0`$ and sufficiently small $`\epsilon>0`$ depending on $`d,w_-,w_+`$, a compact $C^1$ parameter arc lies in

```math
 0<x<\epsilon,\quad |r|\le 2d,\quad w_-\le w\le w_+,
 \tag{24}
```

with $r$ at its endpoints $\le-d$ and $\ge d$, respectively. The time on the arc can vary smoothly in a bounded interval. An interior parameter yields an orbit with

```math
 \sqrt{E(t)}=\tfrac{\sqrt3}{2}\kappa e^{-2L(t)/3}t+O(1).
 \tag{25}
```

For the common-time width conclusion no monotonicity of the arc or its later iterates is needed.

### 6.1 Two-flight expansion and periodic coordinate changes

All expansions below hold on a slightly larger compact range $`w_-/2\le w\le2w_+`$, $|r|\le4d$, uniformly in phase modulo $P$. Remainders after factoring out the indicated power are smooth with bounded derivatives there. The two physical tangential speeds have magnitudes comparable to $1/x$ by (12) and small $d$. Both gaps are strictly convex ($`V_i^2>\max K`$), and the unique positive first-root durations are of order $x^2$. More precisely, let $`(u_0,q_0)=\phi_{-L}(-1,r)`$ and

```math
 A(t,r,w)=2w\left((u_0+q_0)^{-2}+(u_0-q_0)^{-2}\right)>0.
```

Write $B_0(t,r)=B(t,(-1,r,0))$. Over two hits, with $\Delta$ denoting end minus start,

```math
 \begin{aligned}
 \Delta t&=x^2 A+O(x^3),&\Delta w&=O(x^4),\\
 \Delta y&=x^2 A B_0+O(x^3),\\
 \Delta x&=x^4 A B_{0,1}+O(x^5),&
 \Delta r&=x^3 A(B_{0,2}+rB_{0,1})+O(x^4).
 \end{aligned} \tag{26}
```

For details, divide out the trivial root and substitute $h=x^2 b$ in $`2w=h(V_i^2-\bar K_i)`$. The limiting equation is $`2w=b(u_0\pm q_0)^2`$ with nonzero derivative. The implicit function theorem gives a smooth extension, first for one hit and then the other using the scaled tangential coordinates. Formula (2) gives the $w$ estimate. For $\Delta y$, (14) has endpoint difference $O(x^3)$ since $Q'=O(x)$ and $w'=O(x^2)$ on the flights. Also $y$ varies by $O(x)$ within the pair by (3). Smoothness, homogeneity and evenness allow $B_0$ in the integral. The remaining formulas follow by substitution. Smooth Taylor remainders are justified by the smooth scaled map just constructed, including after division by powers of $x$ whose lower coefficients vanish. No estimate on iterated derivatives over many hits has yet been used.

For transparency I describe the finite averaging steps that put (26) in a form suitable for taking derivatives. Use a lifted phase $\tau$ with

```math
 \partial_t\tau=\Omega(r,w)/A(t,r,w),\quad
 \tau(0,r,w)=0,\qquad \Omega=1/\langle 1/A\rangle.
```

Then $\tau(t+P)=\tau(t)+P$ and the new phase increment is $x^2\Omega+O(x^3)$. The $\tau$-means of the leading coefficients for $x,r$ in (26) are

```math
 f(r,w)=\Omega\mathcal B_1(-1,r),\qquad
 g(r,w)=\Omega(\mathcal B_2(-1,r)+r\mathcal B_1(-1,r)).
```

The mean is taken at fixed slow coordinates. Add $x^2 b_x(\tau,r,w)$ to $x$ and $x b_r(\tau,r,w)$ to $r$ to remove the oscillatory parts at powers 4 and 3 respectively. Indeed a correction $x^p b$ contributes $x^{p+2}\Omega\partial_\tau b+O(x^{p+3})$ to its increment. Choose a periodic primitive of the negative oscillatory coefficient divided by $\Omega$. Reexpressing in the new variables does not change these two leading terms or the leading phase increment.

Next use corrections with powers $3,2,2,1$ in $x,r,w,\tau$ respectively to remove the oscillatory coefficients of powers $5,4,4,3$ respectively. The same primitive rule applies simultaneously because substitutions into the leading $x,r,\tau$ increments cost at least two additional powers, and the $w$ increment starts at power 4. These are smooth invertible changes near $x=0$, by the triangular limiting derivative with unit diagonal. Denote the resulting variables by $X,S,W,\psi$. They satisfy $X=x+O(x^2)$, $S=r+O(x)$, $W=w+O(x^2)$, $\psi=\tau+O(x)$, and

```math
 \begin{array}{ll}
 \Delta X=X^4 f(S,W)+X^5 f_1(S,W)+O(X^6),&
 \Delta S=X^3 g(S,W)+X^4 g_1(S,W)+O(X^5),\\
 \Delta W=X^4 j(S,W)+O(X^5),&
 \Delta\psi=X^2\Omega(S,W)+X^3 h(S,W)+O(X^4).
 \end{array} \tag{27}
```

All omitted functions are periodic in the lifted phase and smooth down to zero. In particular by (21), with $`a_0(W)=\kappa\Omega(0,W)>0`$,

```math
 f(0,W)=-a_0(W),\qquad g(0,W)=0,\qquad g_S(0,W)=a_0(W).
 \tag{28}
```

### 6.2 Staying in the strip and attaining the upper envelope

Work while $|S|\le3d$ in the enlarged $W$ range. Shrink $d$ and then $\epsilon$ so that

```math
 c X^4\le X-X_{\rm next}\le C X^4,\qquad
 |W_{\rm next}-W|\le C X^4,\qquad
 |S_{\rm next}|\ge(1+c X^3)|S|-C X^4 .
 \tag{29}
```

The $W$ displacement in total is at most $C' X_{\rm initial}$, so exit through the $W$ boundary is excluded. The constants here and below are positive and independent of step count. Also $`X_i\asymp(X_0^{-3}+i)^{-1/3}`$ by taking inverse cubes, where $i$ now counts pairs. Each physical time increment lies between $c X_i^2$ and $C X_i^2$ by (26). Infinite residence therefore takes infinite physical time.

At $|S|\ge d/2$ the sign is preserved and the magnitude grows by at least $c'X^3|S|$ until exit, so exit occurs by divergence of $\sum X_i^3$ if the orbit stays in this band. The two endpoint parameters of (24) exit on opposite sides. Exits through the two sides are relatively open on the parameter interval because a boundary equality moves strictly outward on the next step, and the map is smooth on a neighborhood of the strip. Hence a parameter in the interior never exits. Moreover every infinite resident has $`|S_i|\le C'' X_i`$. Otherwise (29) from that index on forces growth by a factor at least $1+cX_i^3/2$ at each step until exit, because $X_i$ decreases.

Along this orbit $w$ is bounded, $r=O(x)$, and $|y|\asymp t$ at large times, using (29), the time increments, and (3) between hits. Between section hits the extra change in $y$ is $O(x)$, so $y_2$ is bounded and the direction ratio in (23) is $O(1/t)$. Apply (23) with horizontal projection and bounded $w$. By (21) the first component of $\widetilde y$ changes by $-P\kappa+O(1/t^2)$ per period. Summation gives $y_1=-\kappa t+O(1)$, $y_2=O(1)$. The inverse flow has bounded differential and sends $`(y_1,0,w/R_*)`$ to $(e^{-2L/3}y_1,0,w/R)$. Hence $u=e^{-2L/3}y_1+O(1)$, $q=O(1)$ and $|(u,q)|\asymp t$. Since

```math
 0\le\sqrt{u^2+2q^2}-|u|
   =\frac{2q^2}{\sqrt{u^2+2q^2}+|u|}=O(1/t),
```

(18) gives (25) at all late times, including impacts. Squaring proves sharpness of the phase-dependent leading term in (1) for these other data.

Arcs satisfying (24) exist among free post-impact initial data, e.g. take a fixed small $x$, fixed $w$ in the interval and vary $r$ from $-d$ to $d$ at time zero, inverting the displayed coordinate definitions.

### 6.3 The width estimate

A pointwise accelerator need not imply a mean lower bound. To control variations along the arc, use the differential variables

```math
 (\delta\log X,\ \delta S,\ \delta W,\ X\,\delta\psi).
```

The derivative of one step, with the last weight updated at the end, has matrix

```math
 I+X^3\{J(W)+O(|S|+X)\},\quad
 J=
 \begin{pmatrix}
 -3a_0 & f_S & f_W &0\\
 0&a_0&0&0\\
 0&0&0&0\\
 2\Omega&\Omega_S&\Omega_W&-a_0
 \end{pmatrix}_{S=0}.
 \tag{30}
```

This follows by differentiating (27). For example the periodic remainder in the $S$ row has phase derivative $O(X^5)$ before division by $X$, and the phase row uses $X_{\rm next}/X=1+X^3 f+O(X^4)$. This is the reason for removing the second set of periodic terms.

The eigenvalues are distinct, $`-3a_0,a_0,0,-a_0`$. An explicit smoothly varying equivalent norm is the maximum of the Euclidean lengths of the four spectral projections, each projection being $\prod_{\mu\ne\lambda}(J-\mu I)/(\lambda-\mu)$. The change of this norm with $W$ costs a factor $1+O(X^4)$ per step. In this norm the derivative bound is

```math
 1+a_0 X^3+O(X^3 |S|+X^4)
 \ \le\ (X/X_{\rm next})\exp(C(X^3|S|+X^4)).
```

The sum of $X^4$ is bounded by (29), and summing its last inequality bounds $\sum X^3|S|$ by a constant on every finite resident segment. Thus the derivative over $i$ steps in the displayed weights is at most $`C X_0/X_i`$.

Since the initial arc is compact with $X_0$ bounded away from zero, this bounds the ordinary parameter derivative of $S_i$ by $C_{\rm arc}(1+i)^{1/3}$ up to and including a first exit step. The infinite resident found above has $|S_i|\le d/2$ after choosing $\epsilon$ small. For each $N$, parameters within $c_{\rm arc}(1+N)^{-1/3}$ of that parameter stay through $N$ steps. Indeed, extend the connected interval about it with all $`|S_i|<3d`$ through $N$. At any interior boundary some $|S_i|$ must reach $3d$, impossible at smaller distance by integrating the derivative bound. Reduce the constant to stay inside the original parameter interval.

Choose $N=\lceil C_{\rm arc}'(1+T)^3\rceil$ with the constant large enough that every such trajectory passes physical time $T$ before step $N$, by the lower duration bound. Conversely the upper duration bound implies that the pair containing $T$ has index at least $c_{\rm arc}' T^3$ for all sufficiently large $T$. Throughout either flight in the pair, $|(u,q)|\ge c/X_i$ with $X_i$ the pair's starting inverse speed. Indeed at the section this follows from $|y_1|=1/x$ and horizontal comparability, and the labels change by $O(1)$ over the pair. With $w$ bounded, (18) and $\sqrt{u^2+2q^2}\ge |(u,q)|$ give $\sqrt{E(T)}\ge c/X_i-O(1)\ge c' T$ for large $T$, including impacts. Thus a parameter interval of length at least $c_1/T$ has energy at least $c_2T^2$ at this common time. For a finite regular image of a launch interval use launch angle as parameter. When the observable exists almost everywhere, its nonnegative integrand gives $`M(T)\ge c_1c_2T/(2\alpha)`$, with $2\alpha=0.3$.

## 7. A growth test on a single trajectory that implies a mean bound

Here is another way to apply the width result. For **any** regular trajectory from finite initial data satisfying

```math
 \frac{E(t)}{(1+t)^{2/3}}\longrightarrow\infty,
 \tag{31}
```

there is the following dichotomy. Either $E(t)=O(1+t)$, or the trajectory satisfies (25) and eventually stays in the rolling region of Section 6 with $w$ bounded above and bounded away from zero. In the latter case, if it belongs to the stated angular family, then **assuming almost-everywhere existence**, $M(T)\ge cT$ for every sufficiently large $T$. Thus one cannot infer divergence just from a lone trajectory attaining arbitrarily large energy, but sufficiently persistent superlinear growth of one trajectory does suffice here.

**Proof.** Use the continuous endpoint correction of Section 5.4 and sample every period. In this section lengths and directions are Euclidean. The all-size error bound preceding (18), together with (22), gives

```math
 E(t)\le C(1+\|y(t)\|_\beta^2+w(t)^2)
       \le C'(1+|y(t)|^2+(1+t)^{2/3}).
```

Thus $|y|/t^{1/3}\to\infty$ under (31). Let $p=\widetilde y(t)$, $N=|p|$, $`d=w(t)/R_*`$, $e=p/N$, $z=e_1$. We have $d/N\to0$. On the next period the oscillation of $y$ is $O(1)$ by (13), applied until a possible first drop to half the starting size, which it excludes for large $t$. Every overlapping flight has $|Z|\ge c N$ by bounded change of the labels and $w$ per flight. The correction is $o(1)$.

For fixed $(p,d)$ let $\mathcal D(p,d)=\langle B(s,(p,d))\rangle$ averaging over $s$. We have the vector estimate

```math
 \Delta p=P\mathcal D(p,d)+O(1/N) . \tag{32}
```

Indeed, on whole flights the correction cancels the endpoint terms of (17), and $w|w'|\le C$. For a cut portion of a flight with $h\le1$, use the last decomposition in the proof of (23). The bound $`|A_{\rm act}-b|\le C(1+w_i)`$ holds on the whole flight and the endpoint differences of $Q$ are $O(h/N)$. The integrated error is $O((1+w_i)h/N)=O(1/N)$ by (4). For $`h>1`$ the active quantities are bounded, as is the length of the portion integrated. Finally freeze the arguments of $B$ using bounded oscillation of $y,w$ and first derivatives $O(1/N)$ with respect to $Y$. This retains the third coordinate in the mean.

To analyze its direction, use (12) in all three coordinates. With $D=u^2+q^2+a^2$, put $\nu=2uq/D$, $f=1-2q^2/D$. Direct differentiation gives

```math
 DF\,G-DG\,F=\tfrac29(1-\nu^2)(f,\nu,0).
 \tag{33}
```

Hence $\mathcal D$ is given by the same transport average as (20), now with (33), $\Phi_L$ and horizontal projection. By homogeneity one may evaluate at $(e,d/N)$. Denote the period average of $\rho U(1-\nu^2)$ at the inverse images $\Phi_{-L}(e,d/N)$ by $J\ge0$. For sufficiently small $|d/N|$,

```math
 |\mathcal D|\le C J,\qquad
 (\mathbf e_1-z e)\cdot\mathcal D\ge c(1-z^2)J ,
 \tag{34}
```

where $\mathbf e_1=(1,0)$. For the second inequality first take $d=0$. With $(u,q)=\phi_{-L}(e)$, the determinant of $e$ and $D\phi_L(f,\nu)$ equals
$`\det(D\phi_L)\det((u,q),(f,\nu))=\det(D\phi_L)q`$
by homogeneity. The determinant of the flow differential is positive, and $q/e_2$ is positive and bounded away from zero by the multiplicative $q$ equation. The quotient $`\det(e,D\phi_L(f,\nu))/e_2`$ extends smoothly across $e_2=0$ by reflection symmetry, also for the projected three-dimensional transport. Thus it stays positive uniformly for small $|d/N|$, by compactness in direction and $L$. Taking the negative weighted average gives (34), since $`(\mathbf e_1-ze)\cdot v=-e_2\det(e,v)`$. At $d=0$ the only directions with $J=0$ have $u^2=q^2$ since $m'=m n^2$ preserves the zero set and $\rho U$ is positive except at isolated times. Thus $J$ is bounded below away from those directions when $d/N\to0$.

From (32)–(34),

```math
 \Delta z\ge c(1-z^2)J/N-C/N^2,\qquad
 \Delta\log N\le C J/N+C/N^2.
 \tag{35}
```

In particular $z$ converges to one of $-1,-1/\sqrt2,1/\sqrt2,1$. To justify convergence, the steps tend to zero, and on each closed interval avoiding those four points the increments are eventually at least a positive constant times $1/N$. Distinct lower and upper limits would require repeated downward crossings of such an interval, impossible. A limit elsewhere is excluded by $\sum 1/N=\infty$, since (32) gives bounded increments of $p$.

The limit $+1$ would give a strictly negative limiting increment of $N$ by (20), so is impossible. For either limit $\pm1/\sqrt2$, (35) implies $`\Delta(\log N-C_2 z)\le C_3/N^2`$ for a sufficiently large fixed $C_2$. Exponentiating, $N^2\exp(-2C_2z)$ can increase by at most a constant per period. Thus $N^2=O(t)$. The endpoint correction is $o(1)$, and $y$ varies by $O(1)$ per period. The energy inequality at the start of this proof gives $E(t)=O(1+t)$ at all times.

For limit $-1$, (32) gives $\Delta N\to P\kappa$, so $N\sim\kappa t$. The same horizontal direction and asymptotics hold between samples by bounded oscillation. Inverting $\Phi_L$ with $w/t\to0$ gives $u=-e^{-2L/3}\kappa t+o(t)$ and $q=o(t)$, uniformly between samples. Thus both tangential magnitudes are at least $ct$ at late impacts. By (2),

```math
 h_i\le C w_i/t_i^2,\qquad |w_{i+1}/w_i-1|\le C h_i/t_i^2 .
```

The latter errors are summable as the intervals are disjoint and eventually short. The positive $w_i$ therefore converge to a positive finite number. This orbit eventually lies in the interior of the strip with $r\to0$, satisfying the infinite residence hypothesis of Sections 6.2–6.3. Choose $`w_-,w_+`$ bracketing the limit and then a sufficiently late finite impact. If the orbit is in the given family, a small compact interval about its launch parameter maps smoothly inside the inequalities (24) by transversality. The sign crossing in Section 6.2 served only to produce an infinite resident, which we already have. The derivative and width proof in Section 6.3 now applies directly, also one-sided if the launch parameter is an endpoint. This proves the dichotomy and the assertion about the mean.

## 8. Verification and remaining issues

The coefficient in (1) can be checked without evaluating trigonometric functions numerically. In wall phase $v$,

```math
 \kappa=\frac{R_*^{-2/3}}{25}
  \left\langle \sin^2 v\,(1+0.03\cos v)^{-1/3}\right\rangle_v.
```

Expand the last factor by the binomial series. Odd moments vanish. Integration by parts gives $`\langle\sin^2 v\cos^{2j} v\rangle_v=m_j`$, where $m_0=1/2$ and $`m_{j+1}/m_j=(2j+1)/(2j+4)`$. Absolute binomial coefficients are at most one, so the omitted tail starting at degree 24 has magnitude at most $0.03^{24}/(1-0.03)$ before the prefactor. Cubing positive rationals brackets $`R_*^{-2/3}`$.

The companion standard-library verifier uses exact rational arithmetic and polynomial identities. In particular it checks the two active signs in (18), the weighted variational inequality after (20), the three-coordinate phase comparison (22), the directional loss and norm remainder in Section 5.4, and the arithmetic of the conditional mean. It also checks the launch and terminal estimates, bracket, spectrum, and series enclosure. Deliberately incorrect inputs must fail. The analytic estimates, convergence arguments and existence results are proved above. No simulation or formal verification of the full dynamics is claimed.

The remaining problems are to control the measure of the simultaneous degeneracy (7) on this particular curve, and to obtain a genuine large-time lower bound or a uniform-in-time mean upper bound for this ensemble. In particular (1) can coexist with either answer to the original limsup question. The entrance condition is only sufficient, and the existence result for other initial data is not evidence of an intersection with this curve.
