# Nonperiodic frequencies in total nodal counts of a mixing planar billiard

**PC-11716 (PC-011716) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

A symmetry doublet can act as a choice between two different weights at **the same** wavenumber. The difference can be forced to grow on a positive fraction of the spectrum even when the angle between the two choices tends to zero arbitrarily fast. We use this to produce a single fixed basis whose nodal trace has singular support on the whole line.

Write
$$
 C_{\mathcal B}(K)=\sum_{k_j\le K}\nu(u_j),\qquad
 \mu_{\mathcal B}=C_{\mathcal B}',\qquad
 T_{\mathcal B}(t)=\widehat\mu_{\mathcal B}(t)
 =\sum_j \nu(u_j)e^{-it k_j}.
$$
Here the basis is real orthonormal, $-\Delta u_j=k_j^2 u_j$ with Dirichlet conditions, and $\nu$ counts **all** components of the nonzero set in the open table. Extend the staircase by zero to negative arguments. Use $\widehat f(t)=\int e^{-itK}f(K)\,dK$. All transforms can be taken in tempered distributions. Indeed Weyl growth and the nodal domain area bound give $C(K)=O((1+K)^4)$ for $K\ge0$.

**Theorem 1.** There is a bounded connected piecewise smooth planar billiard with mixing, almost everywhere hyperbolic specular dynamics and no regular periodic lengths in $(0,3/10)$, with the following properties.

1. There are fixed real eigenbases $\mathcal B,\mathcal D$ such that for **either** $F=C_{\mathcal B}$ or $F=C_{\mathcal B}-C_{\mathcal D}$, every nonzero Schwartz function $p$, and every $0<a<b<\infty$,
   $$
   \lim_{X\to\infty}\frac{1}{X^2}
    \int_{aX}^{bX}|(p*F)(K)|\,dK=+\infty. \tag{1}
   $$
   This remains true with $F$ replaced by $F-S$ for any smooth Weyl term $S$ of finite symbol order as specified below. The same conclusion holds for $p*F'$.
2. Both $T_{\mathcal B}$ and $T_{\mathcal B}-T_{\mathcal D}$ have singular support $\mathbb R$. On no open interval do they belong locally to $H^{-3/2}$. Off zero this holds for the transforms of the staircases as well.
3. For any prescribed countable dense set $D\subset\mathbb R\setminus\{0\}$ we can arrange the following strengthening with the same bases. For each $t\in D$, replace $p$ in (1) by
   $$
     p_{t,L}(x)=L^{-1}e^{itx}\rho(x/L),\qquad
     \rho\in\mathcal S,\quad \int \rho\ne0. \tag{2}
   $$
   For each fixed $0<\epsilon<1$ the divergence is uniform over $0<L\le X^{1-\epsilon}$, with $L$ held fixed during the integration. Thus even tests resolving a shrinking neighborhood of a selected nonperiodic length can detect the effect.
4. The two bases differ only by rotations in mutually orthogonal symmetry pairs on a density-zero set of modes. Each angle can be required to lie below any prescribed positive bound depending on the pair. There are also two fixed bases with **one-sided** cumulative difference divided by $K^2$ tending to $+\infty$.

Here a smooth Weyl term is any smooth $S$ of polynomial growth with
$|S^{(m)}(K)|\le C_m(1+|K|)^{d-m}$ for all $m\ge0$, for some finite $d$. A cutoff near low energy is harmless. The symbol condition excludes oscillations hidden in what is called the smooth term.

**Consequence for the question.** Choose a nonzero $\widehat p\in C_c^\infty((0,3/10))$, or add its reflected conjugate for a real probe. An expansion localized in time at zero and at signed periodic lengths, smooth elsewhere, would give rapid decay for this probe. Even an off-length remainder of $O(K)$ in the smoothed staircase, or $O(X^2)$ in absolute integral on a fixed relative window, is impossible by (1). This applies also to a formula asserted after one fixed Schwartz smoothing with a multiplier nonvanishing somewhere in the gap, by applying a further smooth time cutoff there. A polynomially bounded remainder that is $O(K)$ at positive infinity keeps that bound under the extra convolution. No basis-independent choice of classical amplitudes can eliminate the difference in (1).

The card leaves the accuracy and smoothing open. We prove an obstruction to a length-supported trace and to the indicated finite accuracy. Section 10 also treats unmodulated averages on growing scales, and Section 11 gives an almost-sure obstruction for independent binary choices. The results leave open an orbit term with error merely $o(K^2)$ in a fixed off-length probe, a formula for an ensemble mean, or a formula for simple spectra or a stipulated symmetry basis. Neither a universal leading growth constant nor a positive orbit expansion is derived here.

## 2. The tables and the paired sector

In $(-1,1)^2$ remove the closed quarter-disks of radius $3/10$ at the four corners and one closed central body. The latter has smooth radial function $r(\theta)$, invariant under the dihedral symmetries of the square, with
$$
  3/4 < r(\theta) < 39/50,\qquad
  r^2+2(r')^2-rr''>0.
$$
This nonempty open subset of the invariant $C^\infty$ space is a Baire space. One can start with the constant $19/25$. The central boundary is strictly convex with positive curvature. The gaps make the table and each open quadrant of it connected. All outer arc endpoints are right-angle corners. Write $\Omega$ for the open table.

Unfold flat reflections. Central copies are at $2\mathbb Z^2$, and disks of radius $3/10$ are at $(1,1)+2\mathbb Z^2$. Distinct obstacles have separation greater than $3/10$, by the center distances $2,2,\sqrt 2$ for the three types of pairs. There is finite horizon. For a line of primitive rational direction $(p,q)$ with $p^2+q^2\ge2$, the perpendicular spacing of the central lattice rows is $2/\sqrt{p^2+q^2}$, so a row is within $1/\sqrt 2<3/4$. For horizontal and vertical lines the alternating rows cover the transverse coordinate strictly since $3/4+3/10>1$. Irrational lines are dense modulo the lattice. Every forward line therefore hits an obstacle interior if continued straight, and compactness of initial positions modulo the lattice and directions gives a uniform bound.

Take the torus of side **four** so folding to the original square is well-defined on positions and velocities almost everywhere. In each coordinate use the period-four triangular wave equal to $x$ on $[-1,1]$ and $2-x$ on $[1,3]$, acting on velocity by its slope. This is a finite-horizon dispersing billiard on the torus with disjoint smooth positively curved scatterers, mixing by [the finite-horizon flow theorem, Corollary 1.3](https://arxiv.org/abs/1506.02836), after scaling. The folded system is a measure-preserving factor and inherits mixing. The usual dispersing hyperbolicity holds almost everywhere, since the folding is locally isometric on regular pieces, with the same derivative growth along regular trajectories. Singular orbits hitting corners or grazing have measure zero. A periodic regular ray must have a curved collision by finite horizon. Unfold from one such collision to the next. They are on distinct lifted bodies by convexity. Even if there is only one curved collision per period, the intervening length exceeds $3/10$. This proves the stated gap.

Use the sector $E$ odd in $x$ and even in $y$. With $\sigma(x,y)=(y,x)$, each real normalized mode $u\in E$ has partner $v=u\circ\sigma$ in the opposite sector. They are orthogonal and rotation through a right angle swaps them up to sign. For every angle the pair
$$
 (u_\theta,v_\theta)=(\cos\theta\,u+\sin\theta\,v,
                      -\sin\theta\,u+\cos\theta\,v) \tag{3}
$$
therefore has equal nodal counts within the pair. The sector count is
$$
 N_E(K)\sim c K^2,\qquad c=|\Omega|/(16\pi). \tag{4}
$$
Indeed the quarter table has mixed conditions on its new sides, bracketed between pure Dirichlet and pure Neumann, with the same leading Weyl term. We need no simplicity across different sectors.

Fix $I=[4/5,9/10]$. The segment $(0,s)$, $s\in I$, is interior for the entire family. For a sector mode set
$$
 a_u(s)=\partial_x u(0,s),\qquad b_u(s)=v(0,s)=u(s,0).
$$
The key shape statement is the following.

**Lemma 2.** On a residual set of these tables the sector $E$ has simple spectrum, and for every sector mode all zeros of $a_u$ in $I$ are simple and have $b_u\ne0$.

Symmetry-preserving variations force a sum of products in the first variation. Individual products cannot simply be set to zero. Sections 3–5 prove the lemma by using a logarithmic term in a second variation.

## 3. Sector simplicity and a hypothetical persistent defect

Use outward normals from the table. On a small arc $J$ strictly inside one octant of the central boundary an arbitrary smooth compactly supported normal velocity $h$ is allowed, repeated on its eight symmetry images. Radial and normal speeds differ by a smooth nonzero factor. Deformations may be extended equivariantly in a thin collar, fixed near the axes under study and the outer boundary.

We recall the perturbation facts used here. Pulling back the Dirichlet forms and the mass forms gives uniformly coercive shifted forms on a fixed $H_0^1$, smooth in any smooth finite-dimensional variation. The inverse of a bounded invertible form operator is differentiable by the inverse identity. A contour projection around an isolated finite cluster of the compact solution operator consequently varies smoothly, as does a local normalized simple eigenvector after fixing its sign. The same statements hold on the invariant sector. Local elliptic regularity gives continuous dependence of all interior jets and smooth boundary jets on compact regular patches, with differentiation along the variations. This argument uses no shape differentiability at a moving corner.

For a simple sector eigenvalue $\lambda=k^2$, the Eulerian derivative satisfies
$$
 P\dot u=\dot\lambda u,\quad \dot u|_{\partial\Omega}=-h\partial_nu,
 \quad (\dot u,u)=0,\quad P=-\Delta-\lambda . \tag{5}
$$
Here and below extend $h$ by symmetry and by zero. These equations follow by differentiating the interior equation, the moving boundary value and normalization. The first-order splitting matrix for a sector cluster with orthonormal frame $u_i$ at the multiple value is
$$
 -\int_{\partial\Omega}h\,\partial_n u_i\,\partial_n u_j\,d\ell .
$$
Indeed differentiate the equation for a smooth cluster frame with its finite matrix on the right, then test against the original frame and use Green's identity. At a scalar matrix the derivative of the frame cancels. A nonscalar symmetric derivative splits the cluster for small nonzero parameter.

Write
$$
 A_f(z)=(\partial_nf(z),\partial_nf(\sigma z)),\qquad z\in J,
$$
where the second entry uses the normal at the image. Products of two sector normal traces sum over the eight images to four times the dot product of these two-vectors. If every splitting matrix were scalar, two orthonormal members $u,w$ would have pointwise orthogonal $A_u,A_w$ of equal length. On a smaller open arc $A_u\ne0$ by boundary uniqueness. There $A_w=\pm R A_u$ with fixed sign and $R(\alpha,\beta)=(-\beta,\alpha)$. The first coordinate and zero boundary values imply $w=\mp u\circ\sigma$ by boundary uniqueness, impossible by parity. Boundary uniqueness here follows by extending a difference with both traces zero by zero across the patch and applying interior unique continuation. Thus a cluster can always be split. Isolate finitely many clusters up to a gap beyond a given index, preserve the gaps already opened and repeat, decreasing the sum of multiplicity excesses. This proves openness and density of simplicity through each finite index.

On the open set where a fixed indexed mode is simple, $a_u(s)$ is real analytic in a neighborhood of $I$, and not identically zero, by the zero Dirichlet trace on the axis and uniqueness. We explain the two possible persistent defects.

* If a multiple zero in $I$ occurred throughout an open set, pass to a smaller open set with a smoothly moving zero $s=s(\Omega)$ of constant order $m\ge2$. Here is the reduction. The condition of having a zero in $I$ of order at least $m$ is closed relative to simplicity by compactness. Near any fixed shape the orders are bounded, since otherwise a limit point would have every derivative zero. Choose the largest order with an interior occurrence there and remove the next closed set of empty interior. At a shape in the remaining open set there are finitely many candidate zeros. Each continues as a simple root of $a_u^{(m-1)}$ on a slightly enlarged interval, by ordinary implicit differentiation. Nearby all order-$m$ candidates must lie in these branches, by compactness. The finitely many closed conditions that a branch lies in $I$ and is a zero of order $m$ cover a neighborhood. One has interior. This proves the reduction, including possible endpoints. Smoothness here and below means along all the indicated finite-dimensional variations. Differentiating $a_u(s)=0$ now gives $\partial_x\dot u(0,s)=0$.
* Once multiple zeros have been excluded on an open dense set, a common zero of $a_u,b_u$ persisting on an open set similarly gives a branch of simple roots of $a_u$ with $b_u(s)=0$ throughout a smaller open set. Implicit differentiation gives
  $$
    \dot u(s,0)-\frac{b_u'(s)}{a_u'(s)}\,\partial_x\dot u(0,s)=0.
  $$

In either case we have throughout an open set a varying functional on the sector
$$
  f\longmapsto \alpha\,\partial_x f(0,s)+\beta f(s,0),
  \qquad (\alpha,\beta)\ne(0,0), \tag{6}
$$
annihilating $u$ and every $\dot u$ at the current shape. In the first case the coefficients are $1,0$. In the second they are $-b_u'/a_u',1$. The root velocities and coefficient velocities depend linearly on finitely many interior jets of $\dot u$, with smooth spatial factors. Compose (6) with the orthogonal parity projection onto $E$ and call the resulting distribution $G$. It is nonzero, supported on the two reflected point pairs, with delta or first derivative sources. The two kinds of sources cannot cancel, since their supports are disjoint and the indicated jets survive the projection.

## 4. A local calculation at a Dirichlet eigenvalue

Work at a shape in the alleged open set with **analytic central boundary**. Such a shape exists by approximation of $r$ in the smooth topology by its invariant trigonometric polynomials. The variations used for derivatives still range over smooth bumps. Let $\Pi$ be projection onto the full $\lambda$-eigenspace, and $R_0$ the Dirichlet inverse of $P$ on its orthogonal complement, zero on the eigenspace. Define the reduced Poisson operator $U$ by
$$
 (Uf)|_{\partial\Omega}=f,\qquad P Uf\in\operatorname{ran}\Pi,
 \qquad \Pi Uf=0,\qquad \Lambda f=\partial_n Uf .
$$
Use smooth data supported on regular arcs. Subtracting the reduced inverse of $P$ applied to a lifting, and removing the eigenprojection, gives existence and uniqueness. The coefficient of $e$ in $PUf$ for a normalized basis member of the eigenspace is $\int f\partial_n e$. Green's identity gives symmetry of $\Lambda$. These operators commute with the symmetries.

For arclength coordinates $z,w$ on a small analytic arc, the off-diagonal kernel with respect to arclength measure satisfies
$$
 \Lambda(z,w)=-\frac1{\pi(z-w)^2}
           +\frac{\lambda}{2\pi}\log|z-w|+O(1). \tag{7}
$$
It is smooth between disjoint regular patches. We give details to justify the logarithm even at resonance.

Orient an analytic unit-speed parametrization so its local holomorphic extension $\Phi(x+iy)$ takes $y>0$ inside. In these coordinates the equation after multiplication by $|\Phi'|^2$ uses $-\Delta-q$, $q=\lambda|\Phi'|^2$, $q(x,0)=\lambda$, and the outward derivative is $-\partial_y$ at $y=0$. For $w$ in a smaller patch take, with a fixed smooth cutoff equal to one nearby,
$$
 Q_w(x,y)=\frac{y}{\pi d^2}-\frac{\lambda}{2\pi}y\log d,
 \qquad d^2=(x-w)^2+y^2 .
$$
The first term has boundary value $\delta_w$, the second zero. Since $\Delta(y\log d)=2y/d^2$, the interior residual $P Q_w$ after cutoff and transfer back is uniformly bounded. In fact the only possible leading remainder is a smooth factor times $(\lambda-q)y/d^2=O(1)$. Cutoff derivatives are separated from the pole. Thus
$$
 Q_w-R_0(P Q_w)-\Pi Q_w
$$
gives the Poisson kernel. To interpret this equality, superpose first against smooth data in $w$. The cutoff half-plane Poisson integral and log correction then give an $H^1$ lifting with the prescribed trace (the log term and its first derivatives are locally integrable uniformly after superposition). Apply the defining uniqueness of $U$. The projection integrals of the individual $Q_w$ exist by local $L^1$ integrability. The interior residuals depend continuously on $w$ in every finite $L^p$ by dominated convergence, and the cutoff poles vary continuously in $L^1$ by translation. The reduced correction has uniformly bounded first derivatives on a smaller closed patch by the $L^2$ reduced inverse bound, local boundary elliptic estimates and $W^{2,p}$ regularity with $p>2$. For example first use local $H^2$ and then bootstrap with the bounded residual. The projection is smooth there with bounded coefficients. Taking the off-pole normal derivative gives (7).

For clarity, the smooth-kernel assertions used below can also be obtained from the Dirichlet reduced Green kernel. In the two variables $P_x R_0=P_y R_0=\delta_{\rm diag}-\Pi$ in kernel notation. Away from the diagonal, including two separated smooth boundary patches, the kernel is smooth up to the respective boundaries. One justification is to localize the inverse between separated patches. For $L^2$ inputs in the first it maps to every local Sobolev order in the second by the displayed equation and boundary estimates. The adjoint has the reverse estimates. To see joint smoothness, on each output patch pass down enough derivatives for the local Sobolev embedding to be Hilbert–Schmidt. This puts the kernel in $H^m_x L^2_y$ and $L^2_x H^m_y$ for arbitrary $m$. Smooth patch extensions and the Fourier norm inequality give joint Sobolev regularity to any fixed order. The same argument holds for interior patches. Green's identity gives $Uf=-\int \partial_{n_w}R_0(\cdot,w) f(w)\,d\ell_w$, including the indicated reduction at resonance. These observations justify smoothness off the diagonal and smooth dependence of interior jets on the boundary data kernel.

## 5. Ruling out the persistent defect

Since $\Pi G=0$ by sector simplicity and (6), let $W=R_0G$. Then $PW=G$, $W$ has zero boundary values, lies in the parity sector distributionally and annihilates $u$ under pairing. It is smooth away from the sources in the interior and up to regular boundary arcs. The inverse on point distributions can be defined by transposition or by cutting off local fundamental solutions and solving for the smooth error. In particular $W$ is locally integrable, including the first derivative poles in two dimensions.

Put $A=A_u,\ B=A_W$. From (5) and Green's identity,
$$
 0=\langle G,\dot u\rangle=\int h\,\partial_nu\,\partial_nW\,d\ell,
 \qquad A(z)\cdot B(z)=0 \quad (z\in J). \tag{8}
$$
The identity holds throughout the alleged open set. The integrations with point sources are equivalently the transposed Green identities, or follow from smooth approximation of the sources with the eigenprojection removed.

Fix $z$, and vary by $h$ supported away from $z$ and its images. No boundary evaluation point or normal at these points moves. We claim that differentiation of (8) gives, for $z\ne w$ in a sufficiently small arc,
$$
 \Lambda(z,w)\,[A(w)\cdot B(z)+A(z)\cdot B(w)]=H(z,w), \tag{9}
$$
where $H$ is smooth **across** the diagonal. Here are the details.

* Equation (5) implies $\dot u=U(-h\partial_nu)$, since parity and normalization remove the full projection. Thus $\dot\lambda$ and all the interior jets needed in (6) are integrals against smooth functions of the boundary source coordinate $w$.
* Differentiate $PW=G$ at fixed interior points in the distribution sense. Then
  $$
    P\dot W=\dot G+\dot\lambda W,\qquad
    \dot W|_{\partial\Omega}=-h\partial_nW,\qquad
    \langle\dot W,u\rangle=-\langle W,\dot u\rangle .
  $$
  These derivatives exist by the simple **sector** inverse after adding the sector eigenprojection to $P$. For example subtract cutoff fundamental solutions of $P$ with the moving sources in fixed interior disks, differentiate those explicitly as distributions, and use the smooth inverse on the remaining regular data. Accidental eigenvalues in other sectors need not persist. The moving boundary term in the last pairing is zero. Now
  $$
    \dot W=U(-h\partial_n W)+R_0(\dot G+\dot\lambda W)
                       -\langle W,\dot u\rangle u .
  $$
  To check the formula, subtract $U(-h\partial_n W)$ from $\dot W$. The difference has zero boundary trace. Applying $R_0 P$ to that difference removes its eigenprojection and kills the term $P U(-h\partial_nW)$. The remaining projection is the stated multiple of $u$ by parity and the differentiated pairing. The last two summands give smooth kernels on the patch for their normal derivatives as functions of $h$. For the middle term, $\dot G$ consists of finitely many fixed point jets with coefficients smooth as kernels in $w$, by the root and coefficient differentiation in Section 3. Each application of $R_0$ gives smooth traces there. For the last term use $\langle W,\dot u\rangle=-\int(-h\partial_n u)\partial_n(R_0W)\,d\ell$, by transposition and the projection convention.
* At $z$, the same-arc part of the varied normal derivative of $u$ has kernel $-\Lambda(z,w)\partial_nu(w)$. At $\sigma z$ the same-image part has exactly the same scalar kernel, by isometry, multiplying $\partial_nu(\sigma w)$ with the same minus sign. The other images are separated and contribute smooth kernels. The identical statement holds for $W$ with the smooth additions just proved. Testing the differentiated dot product with arbitrary bumps away from $z$ gives (9). Terms supported only at $z=w$ play no role.

On a subarc where $A\ne0$, write $B=f RA$ by (8). The bracket in (9) becomes
$$
 D(z,w)=(f(z)-f(w))\det(A(z),A(w)).
$$
It vanishes to second order on the diagonal with coefficient
$-f'(z)\det(A(z),A'(z))$ in $(w-z)^2$. The leading inverse-square term of (7) times $D$ extends smoothly by division. After subtracting that term, (9) is smooth yet has the form
$$
  -\frac{\lambda}{2\pi} f'(z)\det(A(z),A'(z))
       (w-z)^2\log|w-z|+O((w-z)^2).
$$
A smooth function of this size has zero constant and linear Taylor terms and bounded quotient by $(w-z)^2$. Since $\lambda>0$, the displayed coefficient must vanish. The determinant cannot vanish identically on any subarc where $A\ne0$, since then $A/|A|$ would be constant there and a nontrivial linear combination of $u,v$ would have both traces zero. Thus $f'$ vanishes by continuity. On a smaller arc we have $\partial_nW=-f\,\partial_nv$ with constant $f$. By zero boundary values and continuation, $W=-fv$ in the connected interior minus the finite sources. The two functions are locally integrable, hence equal as distributions. This contradicts $PW=G\ne0$.

There is therefore no open persistence of either defect. Closedness of the two bad conditions relative to simplicity follows by compactness of $I$. First remove multiple zeros and then common zeros, and intersect over the countably many indices. This proves Lemma 2. Fix any table in this residual set from now on.

## 6. Many sign changes on a positive fraction of the spectrum

The half-table $\Omega_+=\Omega\cap\{x>0\}$ with specular reflection on the cut is also a mixing factor by folding. It has piecewise smooth boundary with corners. Take a full Dirichlet basis there adapted to reflection in $y=0$. Its even-in-$y$ members are the restrictions of the modes $u\in E$, times $\sqrt2$ for normalization. By (4) they have asymptotic fraction $1/2$ in this half-table basis.

Use [boundary quantum ergodicity, Theorem 1, Dirichlet case](https://arxiv.org/abs/math/0301349) on the half-table. For a density-one subsequence the scaled normal traces $g=h\partial_n(\sqrt 2u)$, $h=1/k$, on the flat patch have limiting tangential phase measure a positive constant times
$$
  ds\,\mathbf{1}_{|\eta|\le1}\sqrt{1-\eta^2}\,d\eta .
$$
Here the displayed trace is for the even members. Removing a density-zero exceptional set in the full half-table removes relative density zero in this sector. Only smooth cutoffs inside the flat patch are used. We recall the sign-change argument to specify exactly what is needed from the theorem. It is the odd trace mechanism of [Section 5 of the work on quantum unique ergodicity and nodal domains](https://arxiv.org/abs/1505.02548), applied here with density-one boundary ergodicity.

Take a nonnegative nonzero smooth cutoff $\psi$ supported inside any open subinterval of $I$, and extend $g\psi$ by zero along the line. The Fourier energy measures in the variable $\eta=h\xi$, normalized to mass one by Plancherel, converge weakly to
$$
 \frac{2}{\pi}\mathbf{1}_{[-1,1]}(\eta)\sqrt{1-\eta^2}\,d\eta .
$$
Indeed apply the boundary theorem to multiplication by $\psi^2$ for the mass and to $\psi\,b(hD_s)\psi$ for compactly supported smooth $b$. The limiting mass is positive and equals the mass of the limiting density, giving tightness. By translation and Plancherel, the normalized correlation of $g\psi(s)$ with $g\psi(s+5h)$ consequently tends to
$$
 \frac{2}{\pi}\int_{-1}^1\cos(5\eta)\sqrt{1-\eta^2}\,d\eta
 =\sum_{\ell=0}^\infty\frac{(-25/4)^\ell}{\ell!(\ell+1)!}<0. \tag{10}
$$
For the equality, the normalized even moments are
$(2\ell)!/(4^\ell\ell!(\ell+1)!)$ by integration by parts. The series alternates with decreasing magnitudes from $\ell=2$ on, and the partial sum through index 8 is negative. A trace of only one sign would give a nonnegative correlation.

Using arbitrarily many disjoint fixed subintervals yields
$$
 m(u)=\#\{s\in\operatorname{int}I:a_u(s)=0\}\ \longrightarrow\ \infty \tag{11}
$$
on a set of relative density one in $E$. One can use the common density-one set of the theorem, or diagonalize over a countable list of cutoffs. The outward trace differs from $a_u$ only by a nonzero factor. No rate for quantum ergodicity is assumed.

## 7. A lower bound on the loss of total domains

Fix one mode $u$ and its partner $v$. We show that for all sufficiently small positive $\theta$
$$
 \nu(u)-\nu(u_\theta)\ \ge\ \lceil m(u)/2\rceil . \tag{12}
$$
All smallness choices here may depend on the mode.

First, a compact core argument controls possible changes elsewhere on the table. Each nodal domain of a mode of eigenvalue $\lambda$ has area bounded below by a positive number $A_\lambda$ independent of the mode, by Faber–Krahn. Indeed the mode restricted to a single domain and extended by zero has Rayleigh quotient $\lambda$. This follows by truncating away from zero within that domain and using the weak eigenvalue equation, or by the usual nodal restriction lemma. The Dirichlet modes are continuous up to this boundary (at the right-angle endpoints one can reflect across the flat side). The nodal set has area zero by interior analyticity. There are finitely many domains. Choose in each a connected compact core, together missing area less than $A_\lambda$ in the whole table. For instance take finitely many interior closed balls capturing the required area and join them by interior paths within each component. Include any finite list of specified interior points as well. On this finite union all signs persist under small rotation. Every new domain meets some core by the area bound, and every core lies in one new domain. Hence mergers certified between old cores bound the loss from below even if critical points elsewhere also change. This argument includes the domains at the wall.

Read along the axis segment in increasing $s$. Its $m+1$ open intervals separated by the $m=m(u)$ interior zeros label old domains on the **right**. Each interval has a single label, since the sign of $u/x$ persists in a right collar of any compact subinterval. Adjacent labels differ by simplicity and the sign change. No domain crosses the axis. There is no alternating subsequence $A B A B$ for distinct labels. Indeed the two contacts of $A$ can be joined by a simple arc otherwise in its right-hand domain, using small transverse segments at the contacts and an interior path. That arc separates the two $B$ contacts in the right half-plane by the Jordan curve theorem. Holes in the table cannot restore such a connection.

A word on $d$ distinct labels with these properties has length at most $2d-1$. If the first letter occurs $r$ times, the $r$ blocks following successive occurrences have disjoint alphabets, with at least $r-1$ nonempty. Apply induction to those blocks to obtain $r+2(d-1)-(r-1)=2d-1$ as an upper bound. Thus $d-1\ge\lceil m/2\rceil$.

At an interior zero $s_i$, write $u=x\,a(x,s)$, with $a(0,s)=a_u(s)$. The derivative $\partial_s a(0,s_i)\ne0$ gives a transverse crossing. By Lemma 2, $v$ is nonzero of fixed sign on a small disk there. Of the four sectors, the two opposite sectors of that sign merge under (3) for small positive $\theta$. For a direct path take short rays from the crossing strictly inside the two corresponding tangent sectors. Along them $u$ has the desired sign except at the center, where the perturbation supplies it. Include the outer endpoints of the rays in the old cores. These choices can be made for all crossings before choosing the angle.

Each merger joins a right label and the **reflected** copy of the other adjacent label on the left. Project these edges to the $d$ labels by forgetting the side. The projected graph is connected by the original word, so choose edges projecting to a spanning tree. The $d-1$ lifted edges form a forest, since a cycle would project to a closed trail of distinct tree edges. They certify at least $d-1$ independent identifications of cores. This proves (12), including the trivial $m=0$ case.

By the quarter-turn symmetry, the difference $\delta_u$ between the pair weights at angle zero and at a chosen sufficiently small positive angle satisfies
$$
  \delta_u=2(\nu(u)-\nu(u_\theta))\ge 2\lceil m(u)/2\rceil . \tag{13}
$$
For each pair fix such an angle, respecting any smaller positive upper bound. Complete the parity basis in the two remaining sectors and keep those modes fixed. Taking all the high choices versus all the low ones proves the one-sided assertion of Theorem 1 by (4), (11) and (13), even just using pairs in $[K/2,K]$.

## 8. One pair of fixed bases for all probes

We give the selection argument in detail. In fact the bases for (1)–(2) can both agree with the original symmetry basis **outside a density-zero set of modes**. They have the same $K^4$-scale count up to $o(K^4)$, regardless of whether the normalized count converges.

Let $t_j$, $j\ge1$, enumerate $D$. In the unit interval choose disjoint open subintervals $J_j=(2^{-j-1},2^{-j})$ and nonnegative $\chi_j\in C_c^\infty(J_j)$, bounded by one and equal to one on some nonempty inner interval. Reserve $(1/2,1)$ for Section 10. Use the density-one sector subsequence from (11), called good pairs, with counting function $N_g(Y)=cY^2+o(Y^2)$. Count one level per pair.

For each large dyadic $R$, partition $[R,2R)$ into $n_R$ equal cells of width $W_R=R/n_R$, with
$$
 n_R\to\infty,\qquad n_R\le\log R,\qquad
 n_R\sup_{R\le Y\le2R}|N_g(Y)-cY^2|/R^2\to0 .
$$
For instance cap the integer part of the reciprocal square root of the normalized supremum by $\lfloor\log R\rfloor$, treating zero as infinity. For a cell starting at $q$ put
$\chi_{q,j}(K)=\chi_j((K-q)/W_R)$. For each fixed $j$, uniformly over these cells the plateau contains at least $c_j R W_R$ good pairs for all large $R$, for some $c_j>0$. This follows by subtracting the two counting laws at the plateau endpoints, using a smaller closed interval if necessary.

For the sparse version take integers $b_R\to\infty$, $1\le b_R\le\log R$, such that $\delta_u\ge b_R^2$ for every good pair in the shell, possible by (11)–(13) after discarding finitely many shells. Reduce $n_R$ if necessary to be at most $\lfloor\sqrt{b_R}\rfloor$ before forming the cells. This preserves all its required properties. Mark every $b_R$-th good pair in spectral order in the shell. At most $O(R^2/b_R)$ pairs are marked. On each fixed $j$ plateau there are at least $c_j R W_R/(2 b_R)$ marked pairs eventually. Hence
$$
 \sum_{\rm marked}\delta_u\chi_{q,j}(k_u)\ \ge\
                    (c_j/2)b_R R W_R . \tag{14}
$$
Only marked pairs are eligible for rotation. Their union has natural density zero by dyadic summation and Weyl's law.

For each cell and each $j\le\lfloor\log R\rfloor$ consider the complex sum
$$
 Z_{q,j}=\int e^{-it_j k}\chi_{q,j}(k)\,d\mu(k).
$$
Switching a marked low pair to high adds a vector of modulus $\delta_u\chi_{q,j}(k_u)$ and phase $-t_jk_u$. Some coordinate, real or imaginary, has sum of absolute projections at least half the sum of the moduli. Choose the two complementary assignments maximizing and minimizing this coordinate, resolving ties oppositely. Their sums differ by at least that half in modulus. Give $\mathcal B$ the assignment of larger absolute sum and $\mathcal D$ the other one. This includes the contributions of **all** fixed modes in forming the two sums. Thus for either $d\mu=dC_{\mathcal B}$ or $d\mu=dC_{\mathcal B}-dC_{\mathcal D}$,
$$
   |Z_{q,j}|\ge(c_j/8)b_R R W_R \tag{15}
$$
eventually for each fixed $j$. All decisions are compatible because the supports are disjoint. Keep unused pairs in the symmetry basis. This defines two bases once for the entire spectrum, without reference to the eventual smoothing function or observation cutoff. The crude individual bound $O(k^2)$ proves the asserted $o(K^4)$ comparison.

## 9. From the cell sums to smoothed staircases

Fix $0<a<b$ and $t=t_j$. Use all whole cells within $[aX,bX]$ from the dyadic partitions. Only a bounded number of dyadic shells are involved, with $R\asymp X$, and together the whole cells have total width $(b-a)X-o(X)$, since $n_R\to\infty$. For either measure in (15) choose complex unit scalars multiplying the respective cutoffs to align the sums on the positive real axis. Write $g_X$ for the resulting sum of cutoffs. It has support inside $[aX,bX]$, with
$$
 \|g_X^{(m)}\|_\infty\le C_{j,m,a,b}(\log X/X)^m,\qquad
 X^{-2}\left|\int e^{-itk}g_X(k)\,dF(k)\right|\to\infty . \tag{16}
$$
Here $dF=F'$ denotes a signed measure. The second assertion follows by summing (15), since the minimum $b_R$ in the finitely many comparable shells tends to infinity. Replacing $F$ by $F-S$ preserves (16). Integrate the smooth contribution by parts $M$ times against the nonzero frequency $t$, giving $O_{M,t}(X^{d-M}(\log X)^M)$ from the derivative bounds on $S'$ and $g_X$.

Let $V=F-S$ and use $p_{t,L}$ in (2). We will transfer (16) with a bounded test supported in precisely the same window. In a bilinear integral pairing, convolution acting on $V'$ moves to the other side as
$$
  e^{-itk} f(k)\ \longmapsto\
    e^{-itk}\int \rho(z) f(k+Lz)\,dz .
$$
Let $A(z)=\sum_{\ell=0}^{M-1} a_\ell z^\ell$, $a_\ell=\int y^\ell\rho(y)\,dy/\ell!$, and choose $B(z)=\sum_{\ell<M} b_\ell z^\ell$ with $AB=1\bmod z^M$, possible since $a_0\ne0$. Set
$$
 f_X=B(L\partial_K)g_X,\qquad h_X(K)=e^{-itK}f_X(K).
$$
Both $\|h_X\|_\infty,\|h_X'\|_\infty$ are uniformly bounded for $L\le X^{1-\epsilon}$. Taylor expansion of each derivative to degree $M-1-\ell$ in the term with $b_\ell$ gives
$$
 \int \rho(z) f_X(k+Lz)\,dz
   =g_X(k)+O_M((L\log X/X)^M). \tag{17}
$$
All absolute moments needed for the remainder are finite. For $|k|\le 2(b+1)X$, total variation of $V'$ is $O(X^P)$ for some fixed $P$, by the area bound, Weyl law and symbol bounds. Choose $M\epsilon>P+2$. Outside that region $g_X(k)=0$ and the integral on the left is $O_N((L/|k|)^N)$ for arbitrary $N$, by support of $f_X$ and the Schwartz tail. Summation over outer dyadic annuli gives $O_N(X^{P-N\epsilon})$ for $N>P$ sufficiently large. The integrated error is therefore $o(1)$, uniformly in the stated range. We obtain
$$
 \int e^{-itk}g_X(k)\,dV(k)
   =\int h_X(K)\,(p_{t,L}*V')(K)\,dK+o(1)
   =-\int h_X'(K)\,(p_{t,L}*V)(K)\,dK+o(1).
$$
The two bounded tests and (16) prove the divergence for both density and staircase. A fixed nonzero $p\in\mathcal S$ has $\widehat p(t_j)\ne0$ for some $j$ by density. Take $L=1,\ \rho(x)=e^{-it_jx}p(x)$, proving (1). The same reasoning covers ordinary approximate identities $L^{-1}p(x/L)$ as $L\downarrow0$ if $\int p\ne0$, since for a fixed $t_j$ the demodulated envelopes $e^{-it_j L x}p(x)$ then have uniformly bounded moments and mass bounded away from zero.

If the weighted trace belonged locally to $H^{-3/2}$ on any open interval, take a nonzero smooth compactly supported multiplier $\widehat p$ in that interval. Then
$\int(1+K^2)^{-3/2}|(p*F')(K)|^2\,dK<\infty$. On $[X,2X]$ the weighted squared integral is $o(1)$, while $\int_X^{2X}(1+K^2)^{3/2}\,dK=O(X^4)$. Cauchy–Schwarz now bounds the absolute integral of $p*F^\prime$ there by $o(X^2)$, contradicting (1). For the staircase use $it\widehat F=\widehat{F'}$ away from zero, or apply the same argument directly. This proves Theorem 1.

## 10. Ordinary averages on growing scales

The preceding proof handles smoothing centered at a fixed nonzero time. A widening unmodulated average can remove every fixed nonzero time. We record separately what can be proved close to time zero.

**Theorem 3.** The same two bases can be chosen so that, for $F$ as in Theorem 1, $P_L(x)=L^{-1}p(x/L)$ with $p$ Schwartz of nonzero integral, any fixed $0<a<b$, $0<\epsilon<1$, and $0<L\le X^{1-\epsilon}$,
$$
 \frac1{X^3}\inf_{\deg Q\le4}
    \int_{aX}^{bX}|(P_L*F)(K)-Q(K)|\,dK
       \ \longrightarrow\ \infty \tag{18}
$$
uniformly in $L$. The polynomial can be fitted separately on every window. Moreover for every $\eta>0$ and every fixed symbol $S$ as in Section 1,
$$
 X^{-3+\eta}\int_{aX}^{bX}|(P_L*(F-S))(K)|\,dK
       \ \longrightarrow\ \infty . \tag{19}
$$
This also holds with $|(P_L*F)(K)-S(K)|$ in the integrand. These bounds concern slow fluctuations. They do not increase the order of the proved obstruction at a **fixed nonzero** length.

**Proof.** Allocate disjoint subintervals of the reserved half of each cell to one real test and a sequence of frequency tests. For the real test choose a nonzero $\chi_*=\partial^4\zeta$, where $\zeta$ is a real smooth bump compactly supported in the assigned subinterval. The moments of $\chi_*$ of orders zero through three vanish by integration by parts. Its modulus is bounded below by a positive constant on an inner interval. For the frequency tests take ordinary cutoffs as in Section 8 and use frequencies $t_{R,j}=R^{-1+\gamma_j}$ for $\gamma_j=1/(j+1)$, $1\le j\le\lfloor\log R\rfloor$. Repeat the same two complementary assignments in the corresponding supports. Use frequency zero for the real test. The proof of (14)–(15) uses the sum of moduli, so the signed cutoff works with a modified positive constant. The estimates are independent of the phases. No previously assigned mode needs changing.

For each $X$ keep the whole cells of a single shell giving the largest total width inside $[aX,bX]$. That width is at least $c_{a,b}X$ eventually, as there are only boundedly many shells. Their common width $W=W_R$ satisfies $W\asymp X/n_R$. Align the sums as in Section 9, separately for the test being used. For its current frequency $t$ the resulting $g_X$ satisfies
$$
 \left|\int e^{-itk}g_X(k)\,dF(k)\right|\ \ge\ c_* b_R X^2,
 \qquad \|g_X^{(m)}\|_\infty=O_m(W^{-m}). \tag{20}
$$
Constants can depend on the fixed test. With $P_L$ as kernel the envelope in (17) is now $\rho(y)=e^{-itLy}p(y)$. For the real test it is just $p$. For (19) fix $j$ so $0<\gamma_j<\min(\eta,\epsilon)$, giving $tL=o(1)$ uniformly. In both cases the zeroth moment stays bounded away from zero for large $X$, all absolute moments are bounded and the inverse coefficients through any fixed order are uniformly bounded. The proof of (17), including the integrated error, applies verbatim. The derivative of the transferred test is bounded by
$$
             \|h_X'\|_\infty=O(|t|+W^{-1}). \tag{21}
$$

For the real test, $g_X$ still has zero moments through degree three after translations and dilations. So do its derivatives and $h_X=B(L\partial_K)g_X$. Thus $\int h_X' Q=0$ for every polynomial of degree at most four, with no coefficient bounds. By (20)–(21) and integration by parts as in Section 9, the integral in (18) is bounded below by a positive constant times $b_R X^2 W$. Since $b_R/n_R\to\infty$, (18) follows.

For the selected frequency test the contribution of $S'$ to (20) is
$O_M(X^d (tW)^{-M})=o(1)$ for sufficiently large fixed $M$, as $tW\gg X^{\gamma_j}/\log X$. The same bound applies to $\int h_X' S=-\int h_X S'$ if subtracting a symbol after smoothing, because the envelope $f_X$ obeys the same derivative bounds. Equation (21) is now $O(X^{-1+\gamma_j})$. The absolute integral in (19) is at least a positive constant times $b_R X^{3-\gamma_j}$, which suffices. This proves Theorem 3.

In particular, after an ordinary average of nonzero mass even the best quartic growth polynomial cannot give $O(K^2)$ accuracy in window mean for this basis. For a low-pass test with compact Fourier support and $L\to\infty$, the Fourier support eventually lies entirely in the gap around zero, including zero itself. This is an obstruction to the corresponding accuracy of a polynomial zero-time prediction when all positive periods have been removed.

## 11. Independent random choices

**Theorem 4.** Keep the same table, pair angles and sparse marked set. Make independent fair choices between the two bases of each marked pair, keeping all other pairs in the symmetry basis. Almost surely $T$ is nowhere locally $H^{-1}$ and has singular support $\mathbb R$. This statement uses a binary probability law, without any Haar-random basis claim.

**Proof.** For a fixed nonzero Schwartz $p$, view $Y_R=p*\mu$ restricted to $[R,2R]$ as a random vector in the real Hilbert space underlying complex $L^2$. It is a deterministic mean plus independent random signs times vectors
$$
        v_u=\tfrac12\delta_u p(\cdot-k_u)
$$
for the marked pairs. The series converges absolutely there for fixed $R$, by Schwartz decay and polynomial counting. For large dyadic $R$, at least $c'R^2/b_R$ marked pairs lie in $[5R/4,7R/4]$ by the same counting and thinning argument. A translate there captures at least half the squared $L^2$ norm of $p$ in the window. Consequently
$$
  M_R=\mathbb E\|Y_R\|^2\ge \sum_u\|v_u\|^2
       \ \ge\ c_p R^2 b_R^3.
$$
Also $\mathbb E\|Y_R\|^4\le3M_R^2$. To see this, give the mean its own independent sign, which leaves the norm law unchanged by joint sign symmetry. For vectors $v_i$ including that mean, expanding the fourth moment gives $M_R^2+4\sum_{i<j}\langle v_i,v_j\rangle_{\mathbb R}^2\le3M_R^2$, first for finite sums and then by convergence. Cauchy–Schwarz on the event $\|Y_R\|^2\ge M_R/2$ gives probability at least $1/12$ for that event. The probability of infinitely many such events is at least $1/12$, without assuming independence between shells. Thus
$$
       \limsup_{R\ {\rm dyadic}}\|Y_R\|^2/R^2=+\infty
$$
with positive probability. This last event is unchanged by altering finitely many signs since each fixed translate decays rapidly on distant windows. The independent tail zero-one law gives probability one.

Choose one nonzero smooth multiplier supported inside each bounded interval with rational endpoints, and apply this conclusion to the countable collection of inverse transforms. Local $H^{-1}$ on any open set would imply $\|Y_R\|^2/R^2\to0$ for a probe supported inside that set. This contradiction proves Theorem 4. The same reasoning applies to the staircase transform off zero.

## 12. Inputs, relation to prior work and verification boundary

* The [live question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011716/) specifies a fixed real basis, with no simplicity hypothesis. The [posing paper, Section 1](https://arxiv.org/abs/1110.1521) discusses the irregular case while investigating an integrable right triangle. The [separable trace construction](https://arxiv.org/abs/nlin/0606050) and [model for boundary intersection counts](https://arxiv.org/abs/1006.5656) concern different regimes or observables. Counting a wall contact as one domain would not justify (12).
* The two specialized dynamical inputs are [finite-horizon dispersing dynamics](https://arxiv.org/abs/1506.02836) and [Dirichlet boundary quantum ergodicity for ergodic billiards with corners](https://arxiv.org/abs/math/0301349). Section 6 credits the earlier [negative-correlation argument](https://arxiv.org/abs/1505.02548). No random wave conjecture, quantitative equidistribution rate, or assumed transversality is used.
* Other background consists of the leading Weyl law, min–max bracketing, Faber–Krahn, interior analyticity and uniqueness, local elliptic regularity, standard compact-operator spectral projections, elementary planar topology, Baire category, Fourier analysis and the independent tail zero-one law. Generic regularity in [unconstrained domains](https://arxiv.org/abs/2610.18619) does not imply Lemma 2 in this family. The shape argument is given explicitly for that reason.
* The proposed contributions are the symmetry-constrained noncoincidence argument, the total-domain merger estimate for actual paired modes, and the resulting basis constructions and smoothing obstructions. The search found no prior instance of these conclusions. It cannot certify priority.
* The verifier checks finite algebra, strict inequalities, the alternating series enclosure and finite combinatorial instances. In particular it tests the log correction and the second variation independently, and checks the sign of the shift in the smoothing argument. It does not certify the analytic theorems, construct a numerical representative of a residual set, solve a PDE, or establish a limit by finite sampling. Those steps require the mathematical arguments above and expert review.
