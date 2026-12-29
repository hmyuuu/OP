# A secular decrease of periapsis ending in a spatial binary collision

**Partial Result for [PC-10765](https://openrsi.foundation/openrsi-physics/commons/p/PC-010765/)**

    Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

A terminal problem for diffusion has two parts. A decreasing periapsis must overcome an actual radial gap. Even intersecting ellipses then require synchronization, with singular forces during close returns. We construct solutions of the full equations exhibiting both effects. The time to collision diverges, the three initial axes are prescribed exactly, and the eccentricity gain is measured **before** the final encounter, when the planets are far apart. The initial radial gap is positive and tends to zero. Its leading decay rate comes from the third planet. The two inner planets also exchange energy at close returns. An explicit cotangent sum separates that effect from the radial drift.

Use gravitational constant one, masses $1,\rho b_1,\rho b_2,\rho b_3$ with fixed $b_j>0$, and length units with initial $a_1=1$. Put
$$
 Q_1=a_1(1+e_1),\qquad q_2=a_2(1-e_2),\qquad
 \lambda=(1+\rho b_1)^{-1},\qquad D=q_2-\lambda Q_1 .
$$
The statements use **osculating Jacobi elements**. For Jacobi positions $z_1,z_2$ we have $x_2-x_1=z_2-\lambda z_1$, so $D>0$ implies $|x_2-x_1|\ge D$ for all anomalies on the instantaneous ellipses. The reverse implication from radial overlap to collision would be invalid.

**Theorem 1.** Fix $0<\epsilon\le1/20$, $|\cos\theta|\le1/10$ with $0<\theta<\pi$, and $0<e_3^*\le1/4$. Set
$$
 R=1+\epsilon,\quad a^*=(1,A,B),\qquad
 e^*=(\epsilon,1-R/A,e_3^*),\qquad P_j=2\pi(a_j^*)^{3/2}.
$$
Take $A\ge16$, $B\ge65536\max(A,\epsilon^{-2})$ and pairwise irrational period ratios. These sufficient conditions allow the hierarchy in the question, for example $A^{23/12}<B<2A^{23/12}$ with $A$ sufficiently large and the countable resonances removed. The axes are fixed once and for all.

Let $p/N$ be **lower** continued fraction convergents of $\alpha=P_2/P_1$, selected as $\rho\downarrow0$ so that
$$
 N\longrightarrow\infty,\qquad \rho N^3\log(2N)\longrightarrow0.
 \tag{1}
$$
Such a selection exists for every allowed $\alpha$ and all small $\rho$, for instance the last lower convergent with $N\le\rho^{-1/4}$. Set
$$
 s_0=P_2/2,\qquad T=(N-1/2)P_2,\qquad H=\rho N P_2 .
$$
There are constants $C_1,C_2$ independent of the selection and of $\rho$ with
$$
 0<C_1\le 2\epsilon b_3/B^3,\qquad
 C_2\ge 3A^2 b_3/(4B^3)>C_1,
 \tag{2}
$$
and, for all sufficiently small $\rho$, a Newtonian solution on $[-T,0)$ with the following properties.

1. At $-T$ the axes equal $a^*$ **exactly**. Uniformly on $[-T,-s_0]$ the axes, eccentricities and mutual inclination of the inner pair, together with the outer axis and eccentricity, tend to their prescribed values $a^*,e^*,\theta$. All eccentricities there are in $(0,1)$.
2. Uniformly for $s_0\le s\le T$,
   $$
   Q_1(-s)=R+\rho C_1 s+o(H),\qquad
   q_2(-s)=R+\rho C_2 s+o(H).
   \tag{3}
   $$
   In particular $D(-T)=(C_2-C_1)H+o(H)>0$. At $-s_0$ both apsidal radii are $R+O(\rho)$. At both endpoints of this interval the physical separation is between $2A-2R-o(1)$ and $2A+o(1)$. Its minimum on the interval is comparable to $1/N$, with constants allowed to depend on the fixed data.
3. With $\Delta f=f(-s_0)-f(-T)$,
   $$
   \liminf_{\rho\downarrow0} A\,\Delta e_2/H\ \ge C_2,\qquad
   \liminf_{\rho\downarrow0}
   \frac{\lambda Q_1(-T)-A(1-e_2(-s_0))}{H}\ \ge C_1.
   \tag{4}
   $$
   Thus the increase alone more than closes the initial gap if the initial axes and inner apoapsis are used as the yardstick. The law of the actual moving radii is (3).
4. The first collision is an isolated binary collision of bodies 1 and 2 at time zero, at limiting distance $R$ from body 0, with
   $$
   |x_1(t)-x_2(t)|\sim
   \big(9\rho(b_1+b_2)/2\big)^{1/3}|t|^{2/3}.
   \tag{5}
   $$

**Theorem 2.** For Lebesgue almost every allowed $A$, for every allowed $B$ with the stated irrationalities, one can make the selection for **all sufficiently small** $\rho$ with
$$
 T=\rho^{-1/3+o(1)},\qquad H=\rho^{2/3+o(1)},\qquad
 \Delta a_j=o(H)\quad(1\le j\le3),\qquad
 A\,\Delta e_2=C_2 H+o(H).
 \tag{6}
$$
The norm of the normalized second angular momentum consequently drops by
$e_2^* C_2 H/(A\sqrt{1-(e_2^*)^2})+o(H)$. The endpoint cancellation of the axis changes in (6) does not bound every intermediate oscillation by $o(H)$.

The construction works with arbitrarily small positive $\epsilon$ and inclination as close to polar as desired. Section 9 checks proximity to the **formal inner quadrupole saddle** for a range of mass ratios. No expansion in $1/[A(1-e_2)]$ is used for the inner pair.

**Theorem 3** in Section 8 gives a 13-dimensional graph of impacts on the fixed-axis section, transverse to variation of two specified elements. It describes how much freedom remains to match an incoming orbit.

**Limit of the result.** The limiting Kepler pair is at radial contact. The eccentricity gain vanishes with $\rho$ and the time is $o(1/\rho)$. We have no transition chain from a fixed positive gap and no proof of Arnold diffusion into the constructed collision data.

## 2. Reference motions and exact equations

Let $X,Y,Z$ be an orthonormal right-handed frame and $U=Y\cos\theta+Z\sin\theta$. At physical time zero the limiting independent Kepler orbits in heliocentric coordinates have data
$$
 r_1=r_2=RX,\quad v_1=\sqrt{2/R-1}\,Y,\quad
 v_2=\sqrt{2/R-1/A}\,U,\qquad
 h_3=(X-Y+Z)/\sqrt3.
 \tag{7}
$$
Here $h_3$ is the unit normal of orbit 3. Use any fixed periapsis direction in that plane and any fixed initial mean anomaly. The first ellipse is at apoapsis and the second at periapsis. By their radial ranges this is their unique common point, and the velocities are independent. Orbit 3 stays far from both.

We integrate **backward** in $s=-t$. Write $y_j=x_j-x_0$ for heliocentric positions, $w_j$ for velocities in $s$, and $g(y)=y/|y|^3$. Subtracting the star's acceleration gives exactly
$$
 y_j''=-g(y_j)+\rho F_j,\qquad
 F_j=-b_jg(y_j)+\sum_{k\ne j,\ k\ge1} b_k
 \big[g(y_k-y_j)-g(y_k)\big].
 \tag{8}
$$
Reversing time and choosing the barycentre at rest recovers the desired solution. Reference positions $y_j^0(s)$ are the Kepler motions from (7) with $w_j^0(0)=-v_j$. The true colliding pair has no regular velocity data at zero.

Use auxiliary heliocentric elements with Kepler parameter one, denoted by hats when necessary. On a compact region of nondegenerate elliptic states away from the star they are smooth functions of individual states. In particular $\widehat a^{-1}=2/|y|-|w|^2$, $\widehat e^2=1-|y\times w|^2/\widehat a$. On the same region Jacobi positions and velocities differ from the heliocentric ones by $O(\rho)$ by the barycentric formulas. The Jacobi Kepler parameters are $1+\rho\sum_{i=1}^j b_i$. Thus corresponding elements differ by $O(\rho)$ uniformly, even at a close 1–2 passage with bounded velocities. Reversing both velocities preserves the mutual inclination. Constants throughout may depend on the fixed data.

## 3. Constructing the singular endpoint

Vary the reference axes $u=(u_1,u_2,u_3)$ in a small fixed closed box about $a^*$. Keep $R$ and the directions in (7) fixed, replacing the first two speeds by $\sqrt{2/R-1/u_j}$. Keep the outer eccentricity, plane, apsidal direction and initial mean anomaly fixed. At $\rho=0$ these data give axes $u$ and apsidal radii $R,R$.

**Endpoint lemma.** For small positive $\rho$ there is a continuous family in $u$ of ejections in backward time up to $s_0$. The only collision on the closed segment is at zero. The states at $s_0$ differ from the corresponding $u$-Kepler states by $O(\rho\log(2/\rho))$, uniformly. In addition
$$
 \widehat Q_1(s_0)=R+O(\rho),\qquad \widehat q_2(s_0)=R+O(\rho).
 \tag{9}
$$

*Proof.* Let $d=y_1-y_2$, $\mu=\rho(b_1+b_2)$ and let $L$ collect $(b_1y_1+b_2y_2)/(b_1+b_2)$ and $y_3$, with $V=L'$. Then
$$
 d''=-\mu g(d)+f(d,L,\rho),\qquad L''=G(d,L,\rho).
$$
The mutual forces cancel in the centre of mass and the common indirect acceleration cancels in the difference. Hence $G,f$ are smooth near the endpoint with $f(0,L,\rho)=0$. Put $d=rn$, $|n|=1$, $J=d\times d'$, $E=|d'|^2/2-\mu/r$ and $W=\sqrt{2E+2\mu/r-|J|^2/r^2}$. Use $r$ as independent variable on the expanding branch. Then
$$
 \begin{aligned}
 n_r&=(J\times n)/(r^2 W),&
 J_r&=r n\times f/W,\\
 E_r&=n\cdot f+(J\times n)\cdot f/(r W),&
 L_r&=V/W,\qquad V_r=G/W,\qquad s_r=1/W .
 \end{aligned}\tag{10}
$$
Indeed $d'=Wn+J\times n/r$. The equations preserve $|n|=1$, $J\cdot n=0$ and imply the original acceleration for $r>0$ by angular momentum and work, since $W>0$.

At $r=0$ take $s=0,J=0$, $n$ in the direction of $w_1^0(0;u)-w_2^0(0;u)$, and $E$ half the squared length of this difference. Take $L,V$ from the reference data. Thus $n(0)$ and the first component of $V(0)$ are perpendicular to $X$. Initially $E$ is uniformly positive.

Allow all endpoint data $(n(0),E(0),L(0),V(0))$ to vary locally, keeping $n(0)$ unit and $J(0)=s(0)=0$. In the integral equations set $K(r)=J(r)/r^2$ with $K(0)=0$. In particular
$$
 K(r)=r^{-2}\int_0^r t\,n(t)\times f(tn(t),L(t),\rho)\ W(t)^{-1}\,dt,
 \qquad W^{-1}=(2E+2\mu/r-r^2|K|^2)^{-1/2}.
$$
The integrands for $n,E$ are now $K\times n/W$ and $n\cdot f+r(K\times n)\cdot f/W$. On a small fixed sup-norm ball of continuous paths around the constant data, $E$ stays positive and the expression for $1/W$ and its first two state derivatives are uniformly bounded. For fixed $\rho$ take their continuous limits at $r=0$. Allow ambient $n$ in this construction. The $K$ integrand and its first two state derivatives are $O(t^2)$ because $f(0,L,\rho)=0$. Consequently the integral operator maps the ball into itself for small $r_0$, with state derivative norm $O(r_0)$, including after dividing the $K$ integral by $r^2$. Its fixed point is $C^1$ in the endpoint parameters, by the implicit function theorem or the convergent geometric series for the linearized operator. For fixed paths the differences from $\rho=0$ in $1/W$ and its first state derivatives are bounded by $C\min(1,\rho/r)$. Integrating, with $t^2/r^2\le1$ in the $K$ equation, gives convergence in operator value and first derivative uniformly on the ball. More precisely the kernel discrepancy in the integral is bounded in norm by $C\int_0^{r_0}(\rho+\min(1,\rho/t))\,dt=O(\rho\log(2/\rho))$, and the fixed point discrepancy obeys the same bound by contraction. The derivative convergence follows by the uniform second derivative bound and the linearized equations. This regularity concerns endpoint data, with no differentiation in $\rho$.

The resulting bounds on a fixed small interval $[0,r_0]$ are
$$
 W\ge c>0,\quad |J|\le Cr^3,\quad
 |n-n(0)|+|E-E(0)|\le Cr^2,\quad
 |L-L(0)|+|V-V(0)|+s\le Cr .
 \tag{11}
$$
Indeed $|f|\le Cr$ gives $K=O(r)$ and hence the bounds by direct integration. At $\rho=0$ the reference family gives the regular Kepler branch by uniqueness. Compared to $\rho=0$ at fixed $u$, the error at $r_0$ including time and reconstructed velocities is $O(\rho\log(2/\rho))$. The remaining zero-mass arc to $s_0$ is free of coincidences, uniformly after narrowing the box, since orbit 2 does not return to periapsis there. Smooth dependence, allowing for the time change at $r_0$, proves the state estimate. Finally $W\sim\sqrt{2\mu/r}$ as $r\downarrow0$ for each $\rho>0$, giving (5).

For (9) one must avoid losing a logarithm when $N$ grows very slowly. On $\sqrt\rho\le r\le r_0$, (11) gives $W=|w_1^0(0;u)-w_2^0(0;u)|+O(r^2+\rho/r)$. Thus the individual states there lie near the two reference apsides. We have
$$
 |y_j|=R+O(r^2),\quad \sigma_j=w_j\cdot y_j/|y_j|=O(r),\quad
 n\cdot y_j/|y_j|=O(r)\quad(j=1,2).
$$
Indeed the centre moves by $s V_{\rm centre}(0)+O(r^2)$ and the relative displacement is $rn(0)+O(r^3)$, both tangent to first order. The relative velocity is $Wn+O(r^2)$.

Near either fixed noncircular apsis the appropriate apsidal radius is a smooth function of radius, radial speed $\sigma$ and squared transverse speed. It equals the radius at $\sigma=0$ for all nearby transverse speeds and is even in $\sigma$. Thus it equals the radius plus $\sigma^2$ times a smooth function. At $r=\sqrt{\rho}$ its error from $R$ is $O(\rho)$. Its velocity gradient has radial component $O(r)$ and transverse component $O(r^2)$. In (8) the only singular force in $F_j$ is proportional to $n/r^2$, with radial projection $O(1/r)$. The derivative in $s$ of the apsidal radius is therefore $O(\rho)$ by Kepler invariance. Integrate through $r_0$ and on the remaining regular segment to obtain (9). $\square$

## 4. Returns and shooting the three axes

Here the reference is the **nominal** $a^*$ motion. Write $d_0(s)=|y_1^0-y_2^0|$. Split $[s_0,T]$ into $N-1$ blocks
$s=kP_2+\tau$, $|\tau|\le P_2/2$, $1\le k<N$. The inner phase in cycles at each centre is $\phi_k=k\alpha\bmod1$, represented in $[-1/2,1/2]$. Put $l_j=w_j^0(0)$ for $j=1,2$, and $w=l_1-l_2$. Near the only coincidence of the phase variables,
$$
 y_1^0-y_2^0=P_1 l_1\phi+w\tau+O((|\phi|+|\tau|)^2).
 \tag{12}
$$
The linear part has rank two. Away from $(0,0)$ the distance has a positive lower bound on closed subsets of the phase block by unique intersection. Locally $d_0\asymp\sqrt{\phi^2+\tau^2}$.

If $p'/N'$ is the preceding convergent then $|pN'-p'N|=1$, and the errors $N\alpha-p$, $N'\alpha-p'$ have opposite signs, with
$$
 1/(N+N')<|N'\alpha-p'|<1/N,\qquad |\alpha-p/N|<1/N^2 .
$$
These follow by writing $\alpha=(p x+p')/(N x+N')$ with complete quotient $x>1$ and using the convergent recurrence. For $0<k<N$ we have $\|k\alpha\|_{\mathbb R/\mathbb Z}\ge |N'\alpha-p'|$. Indeed expand $(k,m)$ in the integer basis $(N,p),(N',p')$. The second coefficient cannot vanish, and either the first is zero or the two coefficients have opposite signs, so the absolute errors add. This gives spacing at least $1/(2N)$ between different phases and from zero. Ordered by distance to zero, the $j$-th absolute phase is at least $j/(4N)$. The preceding denominator gives a phase within $1/N$ of zero. Consequently
$$
 \min d_0\asymp N^{-1},\quad
 \int_{s_0}^T(1+d_0^{-2})\,ds=O(N\log(2N)),\qquad
 \int_{s_0}^T(1+d_0^{-3})\,ds=O(N^2).
 \tag{13}
$$
For instance integrate the local bound in $\tau$ first, obtaining $O(|\phi|^{-1})$ and $O(|\phi|^{-2})$ respectively, then sum.

Set $E_\rho=\rho(\log(2/\rho)+N\log(2N))$. By (1), $N^2 E_\rho=o(1)$, using $N\le \rho^{-1/3}$ eventually for the first term. For fixed $K$ take $|u-a^*|\le K E_\rho$. The endpoint lemma gives an $O_K(E_\rho)$ error from the nominal state at $s_0$. For the state $\mathcal Y=(y_j,w_j)_{j=1}^3$ we claim
$$
 \sup_{s_0\le s\le T}|\mathcal Y(s;u,\rho)-\mathcal Y^0(s)|
 \le C_K N E_\rho=o(1/N).
 \tag{14}
$$
On a compact neighbourhood of the nominal Kepler tori the derivative of the unperturbed product flow $\Phi^v$ has norm at most $C(1+|v|)$. For each ellipse separately differentiate the flow identity after subtracting an integer number of its smooth periods, choosing that integer locally fixed at the state of evaluation. The residual time at that state is bounded and the integer is $O(1+|v|)$. No common period is needed. While the deviation stays below a sufficiently small constant times $1/N$, the 1–2 distance is at least $d_0/2$, and all other separations are bounded below. Differentiate $\Phi^{s-t}(\mathcal Y(t))$ in $t$ and integrate from $s_0$ to $s$. The initial discrepancy costs $O_K(NE_\rho)$, and (8), (13) bound the integral by $C\rho N^2\log(2N)$. This improves the assumed deviation strictly for small $\rho$ and proves continuation and (14). The minimum separation assertion follows, and the endpoint bounds hold since planet 2 is at nominal apoapsis there.

For an axis, invariance under the reference force gives
$d\widehat a_j/ds=2\rho\widehat a_j^2 w_j\cdot F_j$. Thus for the map $\mathcal A(u)$ of **Jacobi** axes at $s=T$,
$$
 |\mathcal A(u)-u|\le C E_\rho.
$$
At $s_0$ compare with the $u$-Kepler state, then use (13), the distance bound and the $O(\rho)$ conversion. The constant is independent of $K$ once (14) holds, since the compact sets and the ratio bound $d_0/2$ are fixed. Choose $K>C$ and then $\rho$ small. The continuous map $u\mapsto a^*+u-\mathcal A(u)$ carries the closed ball into itself, so a Brouwer fixed point imposes the three axes exactly. All further estimates hold for any such fixed point.

For any of the smooth one-orbit Kepler invariants $I$ used below define $\mathcal L_I(\mathcal Y)=\nabla_{w_j}I\cdot F_j(\mathcal Y)$. Its state derivative is bounded by $C(1+d_0^{-3})$ on straight segments between nominal and true states. Thus uniformly in $s$,
$$
 \widehat I(s)-\widehat I(s_0)
 =\rho\int_{s_0}^{s}\mathcal L_I(\mathcal Y^0(v))\,dv+o(H).
 \tag{15}
$$
The substitution error is at most $C\rho N E_\rho N^2=o(H)$. No averaging theorem across an orbit crossing is invoked.

## 5. Which averages survive the close returns?

The nonsingular terms in (15) have ordinary time averages equal to the separate uniform mean-anomaly averages. Only single phases or pairs occur, so pairwise irrationality suffices. Integrate each Fourier monomial and use uniform approximation of continuous functions. The error in a prefix integral up to $s\le T$, after subtracting its mean times the interval length, is uniformly $o(N)$ by separating bounded times from large times.

For the inner interaction use blocks as in (12). A block integral continuous off $\phi=0$ and bounded by $C(1+|\log|\phi||)$ has the same averaging property for the sampled phases with error $o(N)$ uniformly in prefixes of whole blocks. Indeed cut off $|\phi|<\delta$, use irrational rotation equidistribution on the continuous part, then use the spacing in Section 4. The sum of the absolute omitted values divided by $N$ is at most
$$
 C\delta(1+|\log\delta|)+O(\log(2N)/N)
$$
by summing $1+\log(4N/j)$ up to $4N\delta+1$. The integral tail likewise vanishes. The mean of a block divided by $P_2$ is the double phase mean whenever absolutely integrable, by the shift $\phi\mapsto\phi+\tau/P_1$.

**Apsidal radii.** At the simultaneous apsides, $\nabla_{w_j}I=0$ for $I=Q_1,q_2$ by the argument for (9). The direct inner contribution to $\mathcal L_I$ is bounded locally by $C/\sqrt{\phi^2+\tau^2}$. Its absolute integral over even a partial block satisfies the logarithmic bound and hence is $O(\log(2N))$ for sampled phases. The inner pair contribution including the indirect term has zero double mean. Indeed negate both phases and use $S=\operatorname{diag}(1,-1,-1)$. The positions become $Sy_j$, velocities $-Sw_j$, forces $SF_j$ for these terms, and the velocity gradients become $-S\nabla_{w_j}I$. The integrand changes sign. The central mass correction has zero mean by the same argument.

**Axes.** For $\widehat a_j$ the gradient need not vanish. Each smooth forcing term averages to zero by integration in the planet's own phase, since for fixed other position it is the work of a conservative force around a closed ellipse. For the inner direct force the two block integrals are
$$
 B_1(\phi)=\frac{-4b_2}{P_1|w|}\,\pi\cot(\pi\phi)+R_1(\phi),\qquad
 B_2(\phi)=\frac{4A^2 b_1}{P_1|w|}\,\pi\cot(\pi\phi)+R_2(\phi).
 \tag{16}
$$
Here $R_j$ are odd, continuous off zero with the logarithmic bound. To verify the coefficient, replace the displacement by its linear part in (12) and the velocity by $l_j$. The error near zero is $O((\phi^2+\tau^2)^{-1/2})$, by the derivative bound on $g$ and the quadratic Taylor remainder. Extend the linearized integral to the whole real line, at bounded additional cost for small $\phi$. If $b$ is the orthogonal projection of $l_1$ onto $w^\perp$, it is also the projection of $l_2$ and is nonzero. Translating the time variable along $w$ gives
$$
 \int_{\mathbb R}g(P_1 l_1\phi+w\tau)\,d\tau
 =\frac{2 b}{|w|P_1\phi |b|^2}.
$$
Integrate $(1+x^2)^{-3/2}$ and use oddness of the longitudinal component. Dot with $l_j$ and use opposite force signs in (8). Finally $\pi\cot(\pi\phi)=1/\phi+O(\phi)$ and the symmetry just used, with $\tau\mapsto-\tau$, makes each full block odd. This proves (16), including zero mean for each remainder. There is no absolute-integrability assertion for the pole.

Define
$$
 S_N=\sum_{k=1}^{N-1}\pi\cot(\pi k\alpha),\qquad
 \eta_N=N^2|\alpha-p/N|.
$$
The rational grid $kp/N$ gives zero sum by pairing. No $k$ crosses an integer when changing $p/N$ to $\alpha$, because $k|\alpha-p/N|<1/N$. For a lower convergent every summand decreases, so $S_N<0$ for $N>1$. For either sign,
$$
 |S_N|\le 40\eta_N N.
 \tag{17}
$$
Indeed, if the grid point has distance $j/N$ to an integer, the segment stays at least $j/(2N)$ away, by the spacing at the irrational endpoint for $j=1$ and the shift bound for $j\ge2$. Use $|\sin\pi x|\ge2\|x\|_{\mathbb R/\mathbb Z}$, $\pi^2<10$, displacement $\le\eta_N/N$, multiplicity at most two, and $\sum_{j\ge1}j^{-2}<2$.

Only complete blocks occur in the endpoint differences. Converting (15) back to forward time and Jacobi elements gives
$$
 \frac{(\Delta a_1,\Delta a_2,\Delta a_3)}{H}
 =\frac{4 S_N}{P_1 P_2 |w| N}(b_2,-A^2 b_1,0)+o(1).
 \tag{18}
$$
The forward difference is the negative of the backward integral. In particular $S_N<0$ gives a nonnegative leading contribution to $\Delta a_2$ as needed in (4).

## 6. The nonzero drift and the two threshold inequalities

Use **forward** velocities here. Write $\mathcal T_j$ for the double average of the component along the unit orbital normal of the torque per unit mass from
$b_3[g(y_3-y_j)-g(y_3)]$, evaluated on the reference ellipses. The averaged axis rate from this smooth force is zero. By differentiating $G_j^2=a_j(1-e_j^2)$ for specific angular momentum magnitude $G_j$, the mean forward eccentricity rate per unit $\rho$ is
$$
 -G_j\mathcal T_j/(a_j^* e_j^*),\qquad
 G_j=\sqrt{a_j^*(1-(e_j^*)^2)}
$$
at the reference data. Thus define the **exact** constants
$$
 C_1=G_1\mathcal T_1/\epsilon,\qquad
 C_2=-G_2\mathcal T_2/e_2^*.
 \tag{19}
$$
Indeed the mean forward rates of $Q_1,q_2$ are $-C_1,-C_2$. Negating velocities changes the signs for (15). The integrable inner contributions average to zero as proved in Section 5. Equations (9) and (15), including the uniform prefix estimates, give (3) since $s_0$ is fixed and $\rho=o(H)$.

We bound the exact torque by a controlled tidal expansion for **body 3 only**. For $a=a_j^*$, $e=e_j^*$ let $P,F$ be the forward periapsis and transverse unit vectors in that orbital plane. Thus $(P,F)=(-X,-Y)$ for 1 and $(X,U)$ for 2. With $h=h_3$,
$$
 \left|\frac{\mathcal T_j}{b_3}+
 \frac{15a^2e^2(h\cdot P)(h\cdot F)}
 {4 B^3(1-(e_3^*)^2)^{3/2}}\right|
 \le 1536 a^3/B^4.
 \tag{20}
$$
For details, put $n_3=y_3/|y_3|$. The linear force is
$|y_3|^{-3}(3n_3 n_3^{\mathsf T}-I)y_j$.
Averaging the matrix over orbit 3 gives
$(I-3hh^{\mathsf T})/[2B^3(1-(e_3^*)^2)^{3/2}]$. Indeed in true anomaly $f_3$ the $|y_3|^{-3}$ weighted mean-anomaly measure is
$(1+e_3^*\cos f_3)\,df_3/[2\pi B^3(1-(e_3^*)^2)^{3/2}]$ by the area law. For the inner orbit, in eccentric anomaly $E$, the components $(x,z)$ in $(P,F)$ are $a(\cos E-e,\sqrt{1-e^2}\sin E)$ with weight $1-e\cos E$. Thus
$\langle xz\rangle=0$, $\langle x^2-z^2\rangle=5a^2e^2/2$. The average of $(y_j\cdot h)(y_j\times h)\cdot(P\times F)$ is this last difference times $(h\cdot P)(h\cdot F)$, giving the displayed coefficient and sign.

For the error use $|D^2g(y)[v,v]|\le24 |v|^2/|y|^4$ by twice differentiating. The segment from $y_3$ to $y_3-y_j$ stays at radius at least $B/2$, since $|y_3|\ge 3B/4$ and $|y_j|\le2a\le B/4$. Taylor's remainder in the force is at most $192 |y_j|^2/B^4$. Taking torque gives (20).

The normal products are $-1/3$ for 1 and $(\sin\theta-\cos\theta)/3\ge1/4$ for 2. In both cases $1536 a/B\le e^2/16$ by the hypotheses ($e_2^*\ge9/10$). Also $(1-(e_3^*)^2)^{-3/2}<6/5$, $G_1\le1$ and $G_2=\sqrt{R(1+e_2^*)}>1$. Hence
$$
 0<C_1\le (5\cdot(6/5)/4+1/16)\epsilon b_3/B^3,\qquad
 C_2\ge (15/16-1/16)(9/10) A^2 b_3/B^3 .
$$
This proves (2).

From (18), $\Delta a_2=O(H)$ with $\liminf\Delta a_2/H\ge0$. Expanding the exact identity $e_2=1-q_2/a_2$ at the two endpoints, using $a_2(-T)=A$, gives
$$
 A\Delta e_2=C_2 H+(R/A)\Delta a_2+o(H).
 \tag{21}
$$
The second numerator in (4) equals $A\Delta e_2-D(-T)$, and $\lambda=1+O(\rho)$. This proves (4). Together with the actual ejection and its continuation in Sections 3–4 this proves Theorem 1. In particular the threshold comparison does not stand in for the collision proof.

## 7. Eliminating the leading change of energy

We include the measure argument to specify the quantifiers in Theorem 2. On each integer strip of $\alpha$ write its continued fraction as $[d_0;d_1,d_2,\ldots]$ with convergents $p_n/N_n$ indexed from zero. At even $n$ they are lower convergents, and
$\eta_{N_n}<1/d_{n+1}$. Conditional on any prefix through $n$, the tail coordinate $z=[0;d_{n+1},\ldots]\in(0,1)$ maps to
$(p_n+p_{n-1}z)/(N_n+N_{n-1}z)$. Its absolute derivative is $(N_n+N_{n-1}z)^{-2}$, varying by a factor at most four. Under normalized Lebesgue measure, therefore,
$$
 (4m)^{-1}\le\Pr(d_{n+1}\ge m\mid d_0,\ldots,d_n)\le 4/m.
$$
Summability gives $d_j\le j^2$ eventually almost surely. For each large integer $k$, look at even $n$ between $k-\lfloor\sqrt{k}\rfloor$ and $k$. The probability that **none** has $d_{n+1}\ge\lceil\log k\rceil$ is at most
$(1-1/(4\lceil\log k\rceil))^{\lfloor\sqrt{k}/3\rfloor}$ by successive conditioning. This is summable in $k$. The first Borel–Cantelli lemma gives a good index in every such block eventually. No independence hypothesis is needed.

Take $k$ maximal with $N_k\le L=\rho^{-1/3}/\log(2/\rho)$ and take such a good $n$, $N=N_n$. Denominators grow at least as fast as Fibonacci numbers, so $k=O(\log L)$. From $N_{j+1}/N_j\le 1+d_{j+1}$,
$$
 0\le\log(L/N)\le O(\sqrt{k}\log k)=o(\log L).
$$
It follows that (1) holds, $N=\rho^{-1/3+o(1)}$ and $\eta_N=o(1)$. Apply (17), (18), (21) to obtain (6). The map $A\mapsto A^{3/2}$ preserves null sets in either direction locally here. The normalized angular momentum statement follows by differentiation of $\sqrt{1-e_2^2}$. This proves Theorem 2.

A deterministic family with the same conclusion uses
$\alpha=[M;1,2,3,4,\ldots]$ with large integer $M$ and the last even index below the cutoff $L$. The digit and denominator estimates then follow directly. For an explicit hierarchy take any positive odd integer $j$ and use
$$
 M=10^{18j},\quad A=\alpha^{2/3},\quad B=1.44\cdot10^{23j},\quad
 b_1=b_2=b_3=1,\quad\epsilon=1/100,\quad\theta=\pi/2,\quad e_3^*=1/5 .
$$
Then $10^{12j}<A<10^{12j}+1$ and $A^{23/12}<B<2A^{23/12}$. The verifier uses $j=3$, for which both $B/A^{11/6}$ and $A^2/B$ exceed 500. Each individual choice is held fixed as $\rho$ decreases. Also $\sqrt B=1.2\cdot10^{(23j-1)/2}\sqrt{10}$, so $B^{3/2}$ is irrational. If $B^{3/2}/\alpha$ were rational, $\alpha^2$ would be rational, say $a/b$. But $|\alpha^2-p_n^2/N_n^2|\ge1/(bN_n^2)$ since $\alpha$ is irrational, contradicting $\eta_{N_n}\to0$ on the even indices. Thus all period conditions hold.

## 8. A collision graph on the fixed-axis section

There is also a local matching result. A **fast phase and an eccentricity** suffice to hit collision locally. This gives a target in the unaveraged problem with a quantitative domain in the other variables.

**Theorem 3.** At $-T$ use Jacobi elements with the three axes fixed, a positively oriented periapsis frame for each orbit (three local rotation coordinates), eccentricities and mean anomalies, with angles in radians. Centre these 15 coordinates on any solution produced in Section 4. Split them into
$$
 x=(\delta\ell_1,\delta e_2),\qquad y\in\mathbb R^{13}
$$
with $y$ collecting the remaining increments. There exist constants $c,C>0$ independent of small $\rho$ such that over $|y|\le c/N$ there is a $C^1$ graph $x=\chi_\rho(y)$ with $\chi_\rho(0)=0$, $\|D\chi_\rho\|\le C$. Its initial data undergo a first binary 1–2 collision at time $O(|y|)$ relative to the nominal time zero. The graph is transverse to the two-dimensional plane of control variations. For a possibly smaller constant $c'>0$, the graph over $|y|\le c'H$ retains a positive initial radial gap, positive $\Delta e_2$ and a strictly positive second numerator in (4), measured at the same two pre-impact times. These are open sign conditions with margins of order $H$. We assert local uniqueness for the collision branch constructed below.

*Proof.* First obtain a local collision condition on the states at $-s_0$, allowing the time of impact to vary. In (10) allow arbitrary nearby endpoint data $(n(0),E(0),L(0),V(0))$ with $n(0)\in S^2$, and keep $J(0)=0$. They have 15 real parameters. We need $C^1$ dependence on these data, including convergence of the derivatives as $\rho\to0$.

This is the parameter dependence proved for (10)–(11), followed by smooth evolution in a compact regular region.

Evaluate the ejection at age $s_0+\delta$, converting to a forward state by velocity reversal. Dependence through the regular segment from $r_0$ is smooth, so these 16-parameter maps converge in $C^1$ on a fixed small neighbourhood. Here $\delta$ is the physical collision time relative to zero. At $\rho=0$ the endpoint data parameterize precisely coincident positions with nonzero relative velocity near (7). Indeed $(n,E)$ parameterize the relative velocity and $L,V$ give all remaining position and velocity data. At fixed age the regular Kepler flow transports this 15-dimensional submanifold diffeomorphically, and changing age supplies a sixteenth direction since the relative velocity at coincidence is nonzero. Thus the limit is locally an embedding of rank 16 into the 18-dimensional state space.

By taking a nonsingular 16-coordinate projection and using the inverse function theorem on a smaller common neighbourhood, the images are graphs there, with $C^1$ convergence to the limit graph. For clarity, the inverse on a fixed smaller ball follows by preconditioning with the inverse derivative at the centre and using a contraction with derivative norm below $1/2$. Subtract the two graph coordinates to obtain defining maps $F_\rho$ to $\mathbb R^2$. The age shift on the graph also has a uniformly bounded derivative. At the nominal state the differential of $F_0$ can, by a fixed invertible linear change of output, be taken to be
$$
 \delta\mathcal Y\longmapsto
 \Pi_{w^\perp}\,\delta(y_1-y_2)(0)
 \tag{22}
$$
in an orthonormal basis of $w^\perp$, where the variation is transported by the forward free Kepler flow from $-s_0$ to zero. Indeed the latter map is onto and its kernel consists precisely of variations cancelled at coincidence by varying the age. Hence it has the same kernel as the differential of the graph equations. This construction uses only trajectories without other collisions on the terminal segment, by the same clearance as in Section 3.

Next transport variations from $-T$ to $-s_0$. Use smooth **heliocentric** elements with Kepler parameter one on a fixed neighbourhood of the reference ellipses, lifting the periodic anomalies as necessary. Write $z$ for the elements including the axes. The equations in forward time have form
$$
 \dot z=\nu(a)+\rho f_*(z,\rho),
$$
where only the anomaly entries of $\nu$ are nonzero, equal to $a_j^{-3/2}$. While the element deviations from the central true orbit stay below a sufficiently small constant times $1/N$, (13)–(14) and smooth coordinate changes give
$\|D_z f_*\|\le C(1+d_0(-t)^{-3})$. The initial conversion from fixed-axis Jacobi elements has bounded derivative and its **heliocentric axis rows** are $O(\rho)$ since the conversion is the identity at $\rho=0$.

For a unit initial coordinate variation let $M$ bound its propagated element norm up to a time in the interval. Integrating the variational equations first in the axis rows and then in all other rows gives
$$
 \sup|\delta a|\le C\rho+C\rho N^2 M,\qquad
 \sup|\delta z(t)-\delta z(-T)|\le C\rho N+C\rho N^3 M.
 \tag{23}
$$
Indeed the only unperturbed shear is bounded by a constant times $|\delta a|$ per unit time. By (1) the supremum norm $M$ itself is bounded uniformly, taking it to be the actual supremum. Integrate the derivative bound along straight segments of initial increments in a ball of radius $c_0/N$. For small fixed $c_0$ this strictly improves the deviation condition. Equivalently one first stops the whole ball at the first exit from the tube and uses the bound there. Thus all these trajectories exist up to $-s_0$ and (23) holds on the ball. Their states there converge uniformly to the nominal reference state at $-s_0$, since the central state does by (14). Their element derivatives converge to the natural inclusion of the fixed-axis variations, by (23) and the initial conversion.

Compose this transport, returned to forward Cartesian states, with $F_\rho$. The resulting two equations $P_\rho(x,y)=0$ have $P_\rho(0,0)=0$ by construction. Their full derivatives are uniformly bounded. By (22)–(23), the two $x$ columns converge uniformly on the ball to
$$
 \Pi_{w^\perp}(P_1 v_1/(2\pi)),\qquad A X .
 \tag{24}
$$
The mean anomaly derivative is velocity divided by mean motion. Varying $e_2$ at fixed mean anomaly, axis and frame moves the periapsis position by $-A X$ per unit variation, and the relative position subtracts it. These two columns are orthogonal, with lengths strictly positive by (7). In particular the projected first velocity has squared norm $|v_1\times v_2|^2/|v_1-v_2|^2$.

Write $D_*$ for this invertible two-column matrix. On $|x|\le c_0/(2N)$ and $|y|\le c/N$ the map $x\mapsto x-D_*^{-1}P_\rho(x,y)$ is a contraction with constant below $1/2$ for small $\rho$, and its value at $x=0$ is $O(|y|)$. Taking $c$ small gives the claimed graph and derivative bound. The age estimate follows from the uniform inverse on the terminal graph. Finally $H=o(1/N)$ and all functions in the sign tests have uniformly bounded derivatives in these initial coordinates at both comparison times by (23). The strict margins in (2)–(4) then persist on the smaller ball. $\square$

## 9. Relation to the inner secular saddle

Proximity to the inner quadrupole saddle concerns the initial data in a **truncated model**. At the limiting contact pair the higher multipoles of the inner interaction need not be small.

For example, take $b_1/b_2\le2$. In the isolated 1–2 quadrupole reduction write $L_1$ for the circular action, $\Gamma_2$ for the second angular momentum magnitude and $\xi=L_1/\Gamma_2$. In Jacobi conventions $L_j=\mu_j\sqrt{M_j a_j}$, $\Gamma_j=L_j\sqrt{1-e_j^2}$, where $M_j$ is cumulative mass through $j$ and $\mu_j=m_j M_{j-1}/M_j$. Hence $\xi$ at the initial state tends to $(b_1/b_2)/G_2$ and is at most $5/2$ for small $\rho$. With fixed total inner angular momentum magnitude and fixed $\Gamma_2$, the inclination cosine $c$ at eccentricity $e=e_1$ obeys
$$
 c\sqrt{1-e^2}=c_0+\xi e^2/2
$$
by the cosine rule, where $c_0$ is its circular value. Our data give $|c_0|<1/8$ for small $\rho$.

Up to an overall nonzero factor and an additive constant the averaged inner quadrupole is
$$
 1-6e^2-3(1-e^2)c^2+15 e^2(1-c^2)\sin^2 g_1 ,
$$
where $g_1$ is measured from the mutual node. Indeed the averaged quadrupole is proportional to the average of $-|y_1|^2+3(y_1\cdot h_2)^2$ by the outer tensor used in (20), with $h_2$ the second unit normal. The in-plane diagonal moments in periapsis coordinates are $a_1^2(1/2+2e^2)$ and $a_1^2(1-e^2)/2$, giving the formula up to scale. The absence of the second apsidal angle fixes $\Gamma_2$. At the circular point the coefficients in $e\cos g_1,e\sin g_1$ are
$$
 -6-3\xi c_0,\qquad 9-15c_0^2-3\xi c_0.
$$
They have opposite signs. These variables agree up to a common nonzero linear scaling and possible orientation with regular canonical Cartesian coordinates of radius $\sqrt{2L_1(1-\sqrt{1-e^2})}$, so this is a hyperbolic equilibrium after reduction. Taking $\epsilon$ small places the initial data close in the regular eccentricity variables. No persistence of the associated invariant manifolds up to the collision region is inferred.

## 10. Comparison with prior work and outstanding step

* [Why are inner planets not inclined?](https://arxiv.org/pdf/2210.11311#page=6), Theorem 4, comments 3–4 and the following discussion on pp. 6–8, provides finite-itinerary diffusion with the hierarchy chosen as the tolerance decreases. Its near-polar mechanism motivates the problem. The fixed-axis terminal estimate here does not follow by setting its target angular momentum to zero.
* [A counterexample to the theorem of Laplace–Lagrange on the stability of semimajor axes](https://arxiv.org/abs/2303.05979) studies large outer-axis drift. The effect in (6) concerns cancellation of endpoint axis changes and inward periapsis motion.
* [The evolution of the orbit distance in the double averaged restricted 3-body problem with crossing singularities](https://arxiv.org/abs/1206.2584) treats a signed orbit distance through a crossing in averaged restricted dynamics. Here a bound on the exact Newtonian trajectory and a singular endpoint construction supply synchronization.
* [Degenerate billiards in celestial mechanics](https://arxiv.org/abs/1612.08907) and [Variational approach to second species periodic solutions of Poincaré of the 3 body problem](https://arxiv.org/abs/1104.2288) give context for singular limits of near encounters. [Asymptotic density of collision orbits in the Restricted Circular Planar 3 Body Problem](https://arxiv.org/abs/1805.00800) concerns exact impacts in a restricted planar model.
* [Selfsimilarity in the Birkhoff sum of the cotangent function](https://arxiv.org/abs/1206.5458) studies pole sums for a golden rotation. Here only the elementary convergent estimate (17) is needed. The pole in (16) is derived from the work of the two moving planets.

The contribution is the simultaneous fixed-axis shooting, uniform apsidal law (3), signed energy correction (18) and transverse matching directions (24) for collision orbits of the unrestricted spatial equations. To resolve the card by this route one would still have to carry diffusion from a region separated independently of $\rho$ and prove that its exit data meet a collision family with the necessary phases and actions. The estimates here lose control when the accumulated phase error becomes comparable to the closest return spacing. In particular they do not justify concatenating arbitrarily many terminal segments.
