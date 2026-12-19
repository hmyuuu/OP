# Entropy and capacity across one interface (PC-90143)

## Results and scope

Write $e=c_{\rm eff}$, $k=c_{\rm cap}$, $`c_\Sigma=c_L+c_R`$. I obtain two partial results.

1. For the conformal strip regulator with the sewing and finiteness properties specified below, **without a replica continuation**,

```math
   2 e^2\ \le\ c_\Sigma k. \tag{1}
```

   This works with interacting theories and unequal central charges. It also holds with an averaged lower limit in place of $k$. For $`0<e<c_\Sigma/2`$ it leaves a gap to the conjecture.
2. At classical order, for the Einstein walls specified in Part II, including asymmetric walls and a class with a turning trajectory of several scalars, I get **strict** $`k>e`$ and a quantitative bound. In the symmetric single-scalar case put $B=e/c_{LR}$, $u=B-1$, $a=\min(u,\pi/2)$. Then

```math
    B-\min\{a+\cos a-1,\ A_*\}\ \le\ k/e\ < B,\qquad 0<A_*\le 4/9. \tag{2}
```

   In particular $k/e\ge 2-\cos u$ for $0\le u\le\pi/2$. The **order** of the guaranteed gap at small $u$ and the **additive constant** $`A_*`$ at large $u$ are sharp in the scalar response problem. The result for unequal sides is (10). The classical interpretation requires a differentiable physical replica branch and specified boundary behavior. No claim of a dual for every mathematical wall is made.

These do not settle [Kusuki, Suzuyama and Tang (KST), Eq. (4)](https://arxiv.org/abs/2610.02309v1) for arbitrary unitary interfaces. For the normalized reduced state on the right of the single cut, $S=\langle-\log\rho_R\rangle$ and $C=\mathrm{Var}(-\log\rho_R)$ use natural logs on the support. The normalization is $(S,C)=(e,k)\ell/6+o(\ell)$ with $\ell=\log(L/\epsilon)$. At a fixed cutoff $F(n)=\log\mathrm{Tr}\rho_R^n$ gives $S=-F'(1)$, $C=F''(1)$ whenever the derivatives exist.

## I. An entropy rate bound in the folded CFT

### Geometry and hypotheses

Use the conformal excision regulator. For the Euclidean strip $|\Re w|\le L$, time $\Im w$, set

```math
z=\tan(\pi w/(4L)),\qquad |z|\ge \tan(\pi\epsilon/(4L)),\qquad
W=-\log\tan(\pi\epsilon/(4L))=\ell+O(1).
```

The strip goes to the disk, the interface to the imaginary diameter, and the excision is local on scale $\epsilon$. Fold the left side onto the right across this diameter. In $\log z$ the right half annulus is a rectangle of length $W$ and height $\pi$. The two factors on its middle time slice are precisely the two sides. The long edges carry the folded boundary condition and its adjoint. The short edges have fixed product boundary conditions, including the choice at the excision. The past and future ends of the original strip become outer corners. Keep the boundary-changing ground-state fields there and fixed conformal corner data at the excision. This map retains the physical outer boundaries. For background on closely related constructions see [Capizzi, Murciano and Calabrese, §2](https://arxiv.org/abs/2205.04722) and [Cardy and Tonni, §3.5](https://arxiv.org/abs/1608.01283).

Here are the precise strip inputs. They suffice independently of any path-integral formalism.

* Assume ordinary conformal sewing in both directions with homogeneous corner insertions. Weyl and corner scale factors multiplying the state are scalars, and changes of spatial coordinate on the cut act separately on the two factors. In particular after dilating the rectangle to unit length the normalized ket has the form

```math
  |\Psi(t)\rangle=Z(t)^{-1/2}e^{-tH/2}|b\rangle,\quad
  t=\pi/W,\quad H=H_L+H_R,\qquad Z(t)=\|e^{-tH/2}b\|^2 .
```

  Indeed the bottom edge with its two corners is fixed and the angular evolution lasts $t/2$. The $H_i$ are strip Hamiltonians on unit length, bounded below. We can shift their zeros. The boundary vector may be distributional. Require $`0<Z(t)<\infty`$ and $`\mathrm{Tr}e^{-tH_i}<\infty`$ for $`t>0`$.
* In the crossed channel use the unit-width strip Hamiltonian $`\pi(L_0-c_\Sigma/24)`$ with the folded condition on the two sides, $L_0\ge0$. Require finite propagated end-vector norms and at most power-law prefactors under global rescaling. This standard BCFT Casimir term follows from the Schwarzian of the exponential map of a unit strip to a half plane, $`\{\exp(\pi w),w\}=-\pi^2/2`$, with one Virasoro generator after doubling. Propagation now lasts $1/t$. Removing a fixed positive evolution at each end and applying the operator norm bound on the remainder gives

```math
  g(t)=\log Z(t)\le A/t+O(1+|\log t|),\qquad A=\pi c_\Sigma/24 . \tag{3}
```

  This uses only the lower spectral bound, even if the vacuum amplitude vanishes. Homogeneous corner weights and the scale anomaly of a fixed set of right angles contribute at most logarithms to $g$.

These hypotheses are meant for conformal strip quantization, for example compact BCFTs with trace-class heat kernels and finite sewn amplitudes. For a different regulator one needs universality of the two coefficients under this replacement. No assumption about uniform replica asymptotics is made.

### Finite-cutoff estimate

For the Schmidt probabilities of $\Psi(t)$ let $S(t)$ and $C(t)$ be the entropy and variance in the question. At fixed $t$,

```math
|S'(t)|^2\le C(t)g''(t),\qquad
g''(t)=\mathrm{Var}_{\Psi(t)}H . \tag{4}
```

In fact $\dot\Psi=-(H-\langle H\rangle)\Psi/2$, and
$S'=2\Re\langle\dot\Psi,(K_R-S)\Psi\rangle$. Apply Cauchy–Schwarz. Related real-time rate bounds appear in [Shrimali et al.](https://doi.org/10.1103/PhysRevA.106.042419).

For clarity about infinite rank, on any compact positive $t$ interval the matrix of the ket is a differentiable trace-class operator from the conjugate left space to the right space. Factor out a fixed positive time of right heat evolution (trace class) from a Hilbert–Schmidt ket. Norm differentiability of the remainder follows by leaving some extra heat evolution on both sides. Thus $`\sum_i\sqrt{p_i}`$ is uniformly bounded. One can differentiate $`\mathrm{Tr}[-\rho\log(\rho+\delta)]`$ first for $`\delta>0`$ by analytic functional calculus and cyclicity. Its gradient acting on the ket converges uniformly in norm to $(K_R-1)\Psi$, with the kernel immaterial. Indeed on $`p\le b<1/2`$ the squared tail is bounded for $`0<\delta<1/2`$ by a constant times $`\sum\sqrt p\,\sup_{0<x\le b}\sqrt x(1+|\log x|)^2`$, and on $`p>b`$ convergence is uniform. The values converge by the same estimate. Normalization removes the constant. This proves (4) including zero eigenvalues.

### Taking the limit

Suppose $S(t)=D/t+o(t^{-1})$, $D=\pi e/6$. Shift $H\ge0$ so $g$ is decreasing and convex. At a fixed $`t_0>0`$ and $t\downarrow0$,

```math
\begin{aligned}
\int_t^{t_0}-xS'(x)\,dx
 &=t S(t)-t_0 S(t_0)+\int_t^{t_0} S(x)\,dx
 =D\log(1/t)+o(\log(1/t)),\\
\int_t^{t_0} x^2g''(x)\,dx
 &= [x^2g'(x)-2xg(x)]_t^{t_0}+2\int_t^{t_0}g(x)\,dx
 \le 2A\log(1/t)+O(1).
\end{aligned}
```

The bracket is bounded since $g(t_0)\le g(t)\le O(1/t)$ and $`0\le -g'(t)\le 2[g(t/2)-g(t)]/t`$. By (4) and integral Cauchy–Schwarz, the square of the first integral is bounded by the second integral times $`\int_t^{t_0} C(x)\,dx`$. For $`A>0`$ this yields

```math
\liminf_{T\to\infty}\frac{1}{\log T}\int_{W_0}^{T}
 \frac{6 C(\pi/W)}{W}\,\frac{dW}{W}\ \ge\ \frac{6D^2}{2\pi A}
 =\frac{2e^2}{c_\Sigma},\qquad W_0=\pi/t_0 . \tag{5}
```

With the capacity limit this is (1), also valid by the same product estimate for $A=0$ and finite $k$. There has been no differentiation of an asymptotic for $S$ or a replica partition function. One may discard exactly decoupled pure spectator factors before applying the argument, using the remaining central charges. The homogeneous cut saturates (1).

**Why the estimate alone cannot finish the problem.** The abstract heat evolution and (3) even admit examples saturating (1) with $`k<e`$. On each side take levels $m^2/2$ of multiplicity $N^m$, $m=0,1,\ldots$, $N\ge 2$. Pair identical basis elements with ket coefficient $\exp(bm/2)$ before propagation, $`b>0`$. Put $d=\log N$, $l=d+b$. Then $Z=\sum_m e^{lm-tm^2}$, with $\log Z\sim l^2/(4t)$. Under the norm distribution $X=\sqrt t(m-l/(2t))$ tends through fourth moments to density $e^{-X^2}/\sqrt\pi$ by Gaussian Riemann sums (tails uniformly bounded by the corresponding decreasing tail integrals plus one mesh cell). The surprisal is $\log Z-bm+tm^2=\log Z+(l^2-2bl)/(4t)+dX/\sqrt t+X^2$. Hence $tS\to dl/2$, $tC\to d^2/2$. These saturate $D^2\le 2A\lim tC$ for $A=l^2/4$. This example has no asserted CFT sewing or locality and is **not a counterexample**. A full proof needs information beyond these coarse strip estimates.

## II. A stronger classical wall theorem

### Model, physical inputs and statement

Use the normalization of [Basu and Jejjala (BJ), Eqs. (6)–(10), Supplements S1–S5 and S9](https://arxiv.org/abs/2611.29699v1), with any finite number of real canonical scalars in a flat target. Write the background as

```math
ds^2=dr^2+f(r)(dv^2+\cosh^2 v\,d\tau^2),\qquad
f=e^{2A},\quad h=A',\quad
\phi'_0=qT,\quad |T|=1,\quad q>0,\quad \Phi=q^2 .
```

Here $\tau$ is logarithmic scale, $r\in\mathbb R$, and a prime is $d/dr$ unless indicated. The equations are $`R_{ij}=\partial_i\phi\cdot\partial_j\phi+Vg_{ij}`$ and $\nabla^2\phi=\nabla V/2$. Substitution gives

```math
\Phi=f^{-1}-h',\qquad V=-f^{-1}-h'-2h^2,\qquad
\phi_0''+2h\phi_0'=\nabla V/2 . \tag{6}
```

Take smooth walls with $s=\sqrt{f(0)}$ a global minimum, $f\to\infty$ and $h\to \pm a_\pm$ at the corresponding ends, $`a_\pm>0`$. A normal frame $N_i$ can be transported on this line with $`T'=\sum_i\kappa_i N_i`$, $`N_i'=-\kappa_i T`$. Denote the normal Hessian of $V$ by $V_{NN}$. There is no $r$-reflection requirement. Use the dimensionless half lengths

```math
B_\pm=s\int_0^\infty \frac{dr}{f(\pm r)},\quad
\mathcal H(b,c)=\frac{2bc}{b+c},\qquad
u_i=B_i-1,\quad
m(u)=\min\{a+\cos a-1,A_*\},\quad a=\min(u,\pi/2).
\tag{7}
```

For equal sides the identification $B=e/c_{LR}$ uses $e=3s/(2G)$ and $`c_{LR}=3/(G\int_{\mathbb R}dr/f)`$, the smooth-wall transport formula used by BJ, see also [Bachas et al.](https://arxiv.org/abs/2212.14058). The comparison below uses $B_i$ directly.

Here are the physical and regularity hypotheses of this partial result.

* Take a scale-invariant, $\tau$-independent, time-reflection-even quotient response in the bulk of the long cylinder. Assume a dominant differentiable physical replica branch near 1, with the central geodesic selected. At classical order assume the [cosmic-brane relation](https://arxiv.org/abs/1601.06788) for the actual real-index refined entropy $F-nF'$, with leading term $`\ell N_*(n)/(4G)`$ and an error whose value and first derivative at 1 are $o(\ell)$. Here $`N_*`$ is the lapse on the brane. This last control can equivalently be imposed just at the level of the regulated length response and endpoint corrections. These hypotheses require more than integer replica data. Since $(F-nF')'=-nF''$, this gives $e=3s/(2G)$ and $`k/e=-\partial_n\log N_*(1)`$ in the order of limits of the question at classical order.
* Use a diagonal, tangent-fixed gauge with first variations of $`\log\sqrt{g_{rr}},\log\sqrt{g_{vv}},\log\sqrt{g_{\tau\tau}}`$ denoted by $\eta,b,a$, and $`\delta\phi=\sum N_i\sigma_i`$. Locally the radial shift removes the tangential scalar variation since $`q>0`$, and a $v$ shift removes the mixed component by radial integration. Assume this gauge is admissible with the following boundary behavior. The metric is regular off the cone, $a$ is continuous at the tip, and the transverse cone has deficit $2\pi(1-1/n)$ with no additional localized source or scalar charge. Allow logarithmic transverse first variations. A displacement of the tip has zero effect on $`N_*'(1)`$ because both background transverse derivatives vanish. Thus

```math
  k/e=-a(0,0). \tag{8}
```

* Keep both physical boundary arcs fixed. In this gauge the conformal length element on a radial slice is $`\sqrt{g_{vv}/g_{\tau\tau}}\,dv`$, so $`I(r)=\int_{\mathbb R}(b-a)\mathrm{sech}v\,dv`$ tends to zero at each radial end. Assume bounded angular endpoint behavior of $a,b,\eta$ and their first $v$ derivatives locally uniformly in $r$ at $|v|\to\infty$, and locally integrable tip behavior with continuous $I$ there. Use the source-preserving finite-energy solution for the master fields specified below. In particular we exclude extra boundary terms from mixed scalar quantizations. The radial energy space, the normal stability requirement and sufficient conditions are given explicitly after (14).

For a single monotone scalar there is no normal stability condition. For multiple scalars a simple sufficient stability test is

```math
\tfrac12 V_{NN}-3\kappa\kappa^{\mathsf T}\succeq0 \tag{9}
```

along the trajectory. A weaker quadratic form condition suffices. Under these hypotheses $`B_i>1`$ and

```math
\boxed{\displaystyle
 \frac{k}{e}\ \ge\ \mathcal H(B_+,B_-)-\mathcal H(m(u_+),m(u_-))
 \ >\ 1+\frac{(B_+-B_-)^2}{(B_++B_-)(B_++B_--2)}
 .} \tag{10}
```

The continuous convention for $\mathcal H$ at a zero argument is zero. Under (9) or with one scalar, $`k/e<\mathcal H(B_+,B_-)`$. In particular (2) follows. The sharpness claims refer to the associated response problem independently of existence or dominance of nonlinear replica saddles.

### From the equations to an angular integral

Set $y=\sinh v$, $t_v=\tanh v$, $`\Delta=\partial_v^2+t_v\partial_v`$, and

```math
\mathcal L=2-\Delta=2-\partial_y((1+y^2)\partial_y).
```

Use its positive realization on $L^2(dy)$ by closure of the energy $Q(w)=\int(2|w|^2+(1+y^2)|w_y|^2)dy$ on smooth compactly supported functions. The even function

```math
w_0(y)=1-|y|\arctan(1/|y|),\qquad w_0(0)=1
```

lies in this form domain with $`\mathcal Lw_0=\pi\delta_0`$ and $Q(w_0)=\pi$, by differentiation, the derivative jump and $O(y^{-2})$ decay. All inner products in $y$ below use $dy$.

Put

```math
\chi=a+b,\quad J=\chi'-2h\eta,\quad W=a_v+t_v(a-b),\quad
R=W_v+t_vW-\chi,\qquad
\zeta=f\Phi\eta+2fq\kappa^{\mathsf T}\sigma .
```

Write $`D=2\pi s\delta_0(r)\delta_0(v)`$. The linearized equations, distributionally, give

```math
\begin{aligned}
 (fJ)'&=\mathcal L\eta-D, &W'&=h\partial_v\eta,\\
 R+fhJ+\zeta&=0, &
 (f(b-a)')'&=-(\partial_v^2-t_v\partial_v)\eta-D .
\end{aligned}\tag{11}
```

Here are derivation details to fix the source and signs. Let $`E_{ij}=R_{ij}-\partial_i\phi\cdot\partial_j\phi-Vg_{ij}`$. For a metric $\gamma+N^2d\tau^2$ its Ricci components on the base are $`\mathrm{Ric}(\gamma)_{ij}-N^{-1}\nabla^\gamma_i\nabla^\gamma_jN`$ and in the fiber $-N\Delta_\gamma N$ (from $`\Gamma^\tau_{i\tau}=\partial_i\log N,\ \Gamma^i_{\tau\tau}=-N\partial^iN`$). For $\gamma=P^2dr^2+Q_1^2dv^2$ its Gaussian curvature is $`-[(Q_{1,r}/P)_r+(P_v/Q_1)_v]/(PQ_1)`$. Substituting $P=1+\delta\eta$, $Q_1=\sqrt f(1+\delta b)$, $N=\sqrt f\cosh v(1+\delta a)$ with $\delta=n-1$ yields

```math
\begin{aligned}
 f\,\delta E_{rr}&= -f\chi''-f'\chi'+f'\eta'-\Delta\eta+(f''+2)\eta,\\
 \delta E_{rv}&=-W'+h\eta_v,\\
 \delta E_{\tau\tau}/\cosh^2v-\delta E_{vv}
   &=(f(b-a)')'+(\partial_v^2-t_v\partial_v)\eta,\\
 f\,\delta E_{rr}-\delta E_{vv}-\delta E_{\tau\tau}/\cosh^2v
   &=2R+f'\chi'-(f''-2)\eta+4fq\kappa^{\mathsf T}\sigma .
\end{aligned}
```

Here $\delta E$ denotes the coefficient of $\delta$. In the first row the variations of the radial kinetic term and of $V$ cancel by (6), $\delta V=2q\kappa^{\mathsf T}\sigma$. The cone contributes its deficit times the transverse metric times the invariant transverse delta to Ricci (integrate the transverse Gaussian curvature over a small disk). Thus the first-order $rr,vv,\tau\tau$ sources are $D/f,D,0$. Motion of the cone multiplies a deficit already of first order. Using $f''-2=4fh^2-2f\Phi$ gives (11).

Differentiate the constraint in (11) and use $R'=-h\mathcal L\eta-J$, $hD=0$ and (6). This gives $\zeta'=f\Phi J$ and hence

```math
 -(\zeta'/\Phi)' +\mathcal L\eta=D . \tag{12}
```

The last equation of (11) integrated against $\mathrm{sech}v$ gives $(fI')'=-2\pi s\delta_0(r)$, because the angular term is a total derivative. These integrations can be done with cutoffs tending to infinity and in the weak sense through the cone. The coordinate $x=s\int_0^r f^{-1}dr$ has endpoints $`-B_-,B_+`$. The piecewise affine $I$ vanishes at both, is continuous and has slope jump $-2\pi$. Consequently

```math
 I(0)=\pi\mathcal H(B_+,B_-) .
```

This obtains the asymmetric harmonic mean directly from the arc response.

Next $R=-\mathcal La+(2+y\partial_y)(a-b)$. Since $`w_0-y\partial_yw_0=1/(1+y^2)`$, integrating the constraint against $w_0$ gives

```math
 \pi a(r,0)+I(r)=\langle w_0,\zeta\rangle+h\langle w_0,\zeta'/\Phi\rangle .
```

Boundary terms vanish by the angular hypotheses and decay of $w_0$. At zero one can average over $`|r|<\epsilon`$ and send $\epsilon\to0$. The derivative term tends to zero because $h=O(r)$ and $\langle w_0,\zeta'\rangle$ is locally square integrable by (14). The first pairing has a continuous trace by the same estimate. Therefore

```math
 \frac{k}{e}=\mathcal H(B_+,B_-)-l(\zeta),\qquad
 l(u)=\frac{1}{\pi}\langle w_0,u(0,\cdot)\rangle . \tag{13}
```

No split of the cone flux between the two sides, axis matching equation or value for the boundary lapse has been prescribed.

### Transverse scalar response and stability

On real test functions introduce the norm

```math
 P(u,u)=\frac1\pi\int_{\mathbb R}
 \left(\frac{\|\mathcal L^{-1/2}u'\|^2}{\Phi}
          +\frac{\|u\|^2}{f\Phi}\right)dr . \tag{14}
```

Use the completion of smooth compactly supported functions. $l$ is continuous by the one-dimensional trace bound on the pairing with $w_0$ near $r=0$, using $`Q(w_0)<\infty`$. Denote its Riesz vector by $G$ in this space, so $P(G,u)=l(u)$. The symbol $G$ hereafter in the form calculation denotes this vector, independent of Newton's constant.

For a single scalar, $\eta=\zeta/(f\Phi)$, and applying $\mathcal L^{-1}$ in (12) gives simply $\zeta=2sG$. For more scalars the normal projection of the scalar equation is

```math
 -(f\sigma')'-\Delta\sigma+f(\tfrac12 V_{NN}+\kappa\kappa^{\mathsf T})\sigma
 =-2fq\kappa\eta .
```

Indeed the second radial derivative of $`\sum N_i\sigma_i`$ has normal part $\sigma''-\kappa\kappa^{\mathsf T}\sigma$, and the varying metric contributes $-2\eta q\kappa$ to the normal Laplacian of the background. No delta appears for a scalar without a tip charge. Eliminating $\eta=\zeta/(f\Phi)-2\kappa^{\mathsf T}\sigma/q$ gives the normal form

```math
 M(\sigma,\sigma)=\frac1\pi\int dr\,dy\left[
 f|\sigma'|^2+(1+y^2)|\sigma_y|^2+
 f\sigma^{\mathsf T}(\tfrac12 V_{NN}-3\kappa\kappa^{\mathsf T})\sigma\right].
```

Define $`B^*\sigma`$ by

```math
 P(B^*\sigma,u)=\frac1\pi\int dr\,dy\,\sigma^{\mathsf T}(\kappa/q)u .
```

The source-preserving energy assumption used here is that $\zeta$ belongs to (14), and $\sigma$ to the closure of test vectors in the norm given by the first two terms of $M$ plus the integrals of $`(1+f\|V_{NN}\|+f|\kappa|^2)|\sigma|^2`$ with the same measure. This makes $`B^*`$ bounded by weighted Cauchy–Schwarz. We use (12) with no growing angular homogeneous component, i.e. the angular inversion in this energy class. In detail $\eta$ is locally in $r$ square integrable in $`dr\,dy`$ by the defining relation, and (12) may be paired with $\mathcal L^{-1}u$ by angular graph-norm approximation. For this approximation the unitary change to $v$ multiplying by $\sqrt{\cosh v}$ gives $-\partial_v^2+9/4+\mathrm{sech}^2v/4$, with smooth compactly supported core by cutoff and mollification. In $r$ the equations then extend by the stated form closures. Thus

```math
 \zeta=2sG+2B^*\sigma,\qquad M(\sigma,\xi)=-2P(B^*\xi,\zeta) .
```

The weaker stability requirement is $`D_N(\xi)=M(\xi,\xi)+4P(B^*\xi,B^*\xi)\ge0`$ for all normal trials. It depends only on the background and is automatic under (9). Pairing the second equation with $\sigma$ proves

```math
 l(\zeta)=2s\,l(G)-D_N(\sigma)/(2s)\le 2s\,l(G).
 \tag{15}
```

Under (9), $`2s\,l(\zeta)=P(\zeta,\zeta)+M(\sigma,\sigma)>0`$. Indeed equality would give $\zeta=0$ and $\sigma=0$ under (9), contradicting $l\ne0$. With one scalar $`l(G)>0`$ directly. The lower bound therefore reduces to the same geometry for all these models.

The turning case is nonempty at the background level. For example take the BJ Janus $f=(1+\beta\cosh 2r)/2$, $`0<\beta<1`$, $q=\sqrt{(1-\beta^2)/2}/f$. Use arc length $`d\lambda=q\,dr`$ and a short circular arc of curvature $`K>0`$ in a plane as $\phi_0(\lambda)$, so $\kappa=Kq$. In signed normal distance $n_\perp$ near the arc set

```math
 V=-2+2Kq(\lambda)^2 n_\perp+M_0 n_\perp^2,\qquad M_0>3K^2\sup q^2 .
```

The arc can be made simple by reducing $K$ and $q(\lambda)$ extends smoothly to both ends by the change $z=e^{-2|r|}$ there ($d\lambda/dz$ has a nonzero finite limit on each side). This defines a smooth potential near the closed arc, extendible with a cutoff. It has exactly (6) since $q'+2hq=0$, and obeys (9). There is genuine coupling. In the linear energy problem, elimination gives a coercive form $D_N$ for this example (the angular derivative form has gap at least $1/4$ by the conjugation above), hence a unique solution by Riesz. It has $\sigma\ne0$, since otherwise $(\kappa/q)G=KG$ would vanish as a distribution. Thus (15) is strict. This construction concerns backgrounds and the reduced linear problem only.

### A one-sided estimate using conformal distance

On each side use outward distance $r\ge0$ in this subsection, suppressing the side index. Define

```math
 \theta=\int_0^r\frac{dr'}{\sqrt f},\quad 0\le\theta<b_*,\qquad
 p(\theta)=s/\sqrt f,\quad \omega=p+\ddot p=s\sqrt f\,\Phi .
```

Dots denote $\theta$ derivatives. Indeed $\dot p=-s h$ in outward coordinates. We have $`0<p\le1`$, $p(0)=1$, $\dot p(0)=0$, $`p(b_*)=0`$, $`\dot p(b_*)<0`$, $`\omega>0`$, $`B=\int_0^{b_*}p\,d\theta`$. The interval is finite by the end hypotheses and $\omega$ is integrable by (6). The oscillator formula

```math
 p(\theta)=\cos\theta+\int_0^\theta\sin(\theta-t)\omega(t)\,dt
```

shows $`b_*>\pi/2`$, $`B>1`$. These conclusions use the wall equation and the global minimum.

Let $w(\theta,y)$ be any angular test profile with $w(0)=w_0$. On a half-line integrate $-\partial_r\langle w,u\rangle/\pi$ for smooth compactly supported $u$ free at zero. Cauchy–Schwarz in (14) gives

```math
 |l(u)|^2\le P_i(u,u)\,\frac{R_i[w]}s,\qquad
 R_i[w]=\int_0^{b_*}\omega(\theta)
 \frac{Q(w)+\|\dot w\|^2}{\pi}\,d\theta . \tag{16}
```

Here $P_i$ is the half of the integral on side $i$. The derivative term uses $`f\|\partial_r w\|^2=\|\dot w\|^2`$. Local weak differentiability in $L^2(dy)$ and finite trial energy suffice. Sum the lower estimates on the two $P_i$ and take the supremum $l(u)^2/P(u,u)=l(G)$ over nonzero full-line trials. This gives

```math
 2s\,l(G)\le \mathcal H(R_+[w_+],R_-[w_-]). \tag{17}
```

This step is equivalent to the two one-sided compliances in the [pinned proposal's conditional comparison, §3](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/d02f54f985d7ecb33c681b95bd3dea9ec7242204/interface/response.md). It needs no split into angular waves.

**First trial.** Use BJ's kernel (S61)–(S64) but travel at unit speed in actual conformal distance, stopping at $\pi/2$.

```math
 w=w_z=\int_z^1\frac{t^2\,dt}{y^2+t^2},\qquad
 z=\sin(\min\{\theta,\pi/2\}) .
```

For $`0<z<1`$ direct differentiation gives

```math
 \mathcal Lw_z=\frac{2z^3(1-z^2)}{(y^2+z^2)^2},\quad
 \|\partial_z w_z\|^2=\pi z/2,\quad
 Q(w_z)/\pi=(1-z^2)\int_z^1\frac{t(t+2z)}{(t+z)^2}dt
 =1-3z/2+z^3/2.
```

For the integrals one can differentiate $`\int_{\mathbb R}[(y^2+t^2)(y^2+z^2)]^{-1}dy=\pi/[tz(t+z)]`$ in $z$, obtained by partial fractions. The derivative norm gives $L^2$ continuity through zero. The combined trial cost density is $1-\sin\theta$ up to $\pi/2$, then zero. Integration by parts twice gives the exact simplification

```math
 R_i[w]=\int_0^{\pi/2}(p+\ddot p)(1-\sin\theta)\,d\theta
       =\int_0^{\pi/2}p\,d\theta-1 . \tag{18}
```

To control the right hand side just by $B$, note first that $\dot p\ge-\sqrt{1-p^2}$. On every component where $`\dot p<0`$, $p^2+\dot p^2$ starts at most one and has derivative $`2\dot p\,\omega<0`$. Hence $\arccos p$ increases at speed at most one (integrate first on components where $`p<1`$, then pass to their endpoints). Write $p(\pi/2)=\sin\alpha$, $0\le\alpha\le\pi/2$. Before this point $p(\theta)\le\cos((\theta-\alpha)_+)$, and afterwards $p(\pi/2+t)\ge\sin(\alpha-t)$ for $0\le t\le\alpha$, with $`b_*\ge\pi/2+\alpha`$. Thus

```math
 \int_0^{\pi/2} p\le \alpha+\cos\alpha,\qquad
 \int_{\pi/2}^{b_*} p\ge1-\cos\alpha .
```

With $u=B-1$, (18) is bounded by $`\min\{\alpha,u\}+\cos\alpha-1`$. Its maximum over $\alpha$ is $a+\cos a-1$ as in (7).

**Second trial.** Use $w=e^{-\theta\sqrt{\mathcal L}}w_0$ and the probability measure

```math
 d\nu(\lambda)=\frac{\lambda}{\pi}\,d\langle w_0,E_{\mathcal L}(\lambda)w_0\rangle,\qquad
 A_*=\int\lambda^{-1/2}\,d\nu(\lambda)
```

where $E_{\mathcal L}$ denotes the spectral resolution. The trial has cost density $`\int 2e^{-2\sqrt\lambda\,\theta}d\nu`$. For $`g=2e^{-2\sqrt\lambda\,\theta}`$,

```math
 \int_0^{b_*}\omega g
 =[\dot p g-p\dot g]_0^{b_*}+\int_0^{b_*}p(g+\ddot g)
 \le \dot g(0)+\int_0^\infty (g+\ddot g)
 =\frac1{\sqrt\lambda}.
```

Here $p\le1$, the outer-end contribution is nonpositive, and $`g+\ddot g>0`$. Integrating this inequality **after** the cancellation at each $\lambda$ (Tonelli on the nonnegative cost) gives $`R_i[w]\le A_*`$. BJ's $a_{\rm sp}$ in (S52) is this constant. The estimate here dispenses with the factor $`\max s\sqrt f\,\Phi`$, which need not be small.

For an elementary bound on $`A_*`$, $`\mathcal Lw_0=\pi\delta_0`$ implies

```math
 \int\frac{\lambda}{\lambda+t}\,d\nu=\pi(\mathcal L+t)^{-1}(0,0)
 \le\frac{\pi}{2\sqrt{9/4+t}}\qquad(t\ge0).
 \tag{19}
```

Indeed evaluation at zero is unchanged by the unitary conjugation following (14). Drop the nonnegative potential $\mathrm{sech}^2v/4$ and use the full-line Green kernel $e^{-m|v|}/(2m)$ at $m=\sqrt{9/4+t}$. The diagonal inequality follows by maximizing twice the evaluation minus the energy. For the $4/9$ bound use the corresponding **heat kernel** comparison, since resolvent order alone need not give order of powers $3/2$. The conjugated heat kernel is bounded at zero by $e^{-9t/4}/\sqrt{4\pi t}$ by the parabolic maximum principle applied to nonnegative mollified delta data (the extra bounded potential is nonnegative). Passing to delta data follows by smoothing at positive time, or by the Gaussian heat-kernel convolution series for a bounded potential. Therefore

```math
 A_*=\pi(\mathcal L^{-3/2})(0,0)
 \le\frac{\pi}{\Gamma(3/2)}\int_0^\infty
 t^{1/2}\frac{e^{-9t/4}}{\sqrt{4\pi t}}\,dt=\frac49 .
```

Taking the cheaper trial on each side proves the first inequality of (10) by (13), (15), (17). Since $`m(u)<u`$ for $`u>0`$, strict monotonicity of $\mathcal H$ and subtraction of $`\mathcal H(B_+-1,B_--1)`$ give the second. For equal sides the new bound is strictly stronger than $k/e\ge1$ throughout the open range. In particular any sequence of these symmetric one-field walls with $B\to\infty$ has $k/(eB)\to1$.

### Sharpness in the scalar response problem

For symmetric scalar walls $`J_0=2s\,l(G)=B-k/e`$. If $`\omega\ge w>0`$ on $[0,T]$ on both sides, then

```math
 J_0\ \ge\ w\int\frac{\tanh(T\sqrt\lambda)}{\sqrt\lambda}\,d\nu . \tag{20}
```

To see this, restrict the variational supremum in (17) to trials supported in $[-T,T]$ in signed conformal distance, with zero trace at the two ends. On each side (14) becomes

```math
 \frac{s}{\pi}\int\left(\|\mathcal L^{-1/2}\dot u\|^2+\|u\|^2\right)
             \frac{d\theta}{\omega} .
```

Replace $\omega$ by $w$, increasing the comparison energy. For trace $U$ at zero the minimizing extension in each spectral component is $U_\lambda \sinh(\sqrt\lambda(T-\theta))/\sinh(\sqrt\lambda T)$ on the positive side, reflected on the other. The half energy per squared trace is $s\coth(T\sqrt\lambda)/(\pi w\sqrt\lambda)$ by integration by parts. Optimizing the pairing with $w_0/\pi$ gives (20). One may first truncate the spectrum, then take monotone limits. For fixed truncation the extensions are ordinary Hilbert-space $H^1$ functions with zero outer traces, approximable by compact smooth trials by smoothing, finite tensor sums and angular $L^2$ density since $\mathcal L^{-1/2}$ is bounded.

* **Long throats.** For BJ Janus above, $s^2=(1+\beta)/2$, and as $\beta\downarrow0$, $f\to1/2$ and $\Phi\to2$ on every compact radial interval. Hence $\omega\to1$ uniformly on every fixed conformal interval, and $B\to\infty$ (integrate over arbitrarily long fixed intervals). First use (20) on such an interval, then let $T\to\infty$. The second trial gives the opposite estimate, so $`J_0\to A_*`$. In particular $`k/e=B-A_*+o(1)`$ for this family at the response level. The derivatives defining the classical coefficient are at fixed $\beta$ throughout.
* **Near transparency.** The next family of smooth backgrounds has a gap of order $u^2$ as $u\downarrow0$. Set $s=1$ and choose $`0<\delta\ll1`$. Take smooth nonincreasing $D(\theta)$ equal to $1-\delta^3$ up to $\delta$, equal to $\delta^3$ from $\delta+\delta^3$ onwards, with a smooth monotone interpolation. Solve $\ddot p=-(1-D)p$ from $(1,0)$ to its first zero $`b_*`$, so $\omega=Dp$. Reflect evenly. Up to $\delta$, $p=\cos(\delta^{3/2}\theta)$, and $\omega\ge1-2\delta^3$. We have $`\dot p<0`$ while $`\theta>0`$ and $`p>0`$. At $\delta+\delta^3$ the data are $(1+O(\delta^5),O(\delta^3))$ by bounded acceleration. Thereafter $p$ is a sinusoid of frequency $\sqrt{1-\delta^3}$, so its first zero is simple, $`b_*=\delta+\pi/2+O(\delta^3)`$ and $B=1+\delta+O(\delta^3)$ by integration.

  These data realize a scalar background. Put $dr=d\theta/p$, $f=p^{-2}$, $q^2=p^2D$, $d\phi_0/d\theta=\sqrt D$, and define $V$ on the trajectory by (6). The scalar equation follows by differentiating $V$ using $`q>0`$. The simple zeros put the ends at infinite distance with finite nonzero limiting $|h|$. Near either end $p$ is analytic, $D$ constant, and $\phi_0$ affine in $\theta$. Thus $V$ extends smoothly there. In fact $V=-(2-D)p^2-2\dot p^2$ on the tail, so $\dot V=-2Dp\dot p$ and the limiting $V_{\phi\phi}/2$ equals $`-\dot p(b_*)^2`$. If $`a_\infty=|\dot p(b_*)|`$, then $`p=a_\infty(b_*-\theta)+O((b_*-\theta)^3)`$, so the scalar tail is proportional at leading order to $e^{-a_\infty |r|}$ with no logarithmic source (the Breitenlohner–Freedman branch).

  Since $\tanh x\ge x/(1+x^2)$ for $x\ge0$ by differentiating $(1+x^2)\sinh x-x\cosh x$, (19) and (20) imply

```math
  J_0\ge(1-2\delta^3)\delta\left(1-\frac{\pi}{2\sqrt{9/4+\delta^{-2}}}\right).
```

  Hence $1-\cos u\le k/e-1=u-J_0\le(\pi/2)u^2+O(u^3)$. This proves sharpness of the power, leaving room in the leading constant.

### Comparison and remaining gap

[KST, Eqs. (4), (17) and S2–S4](https://arxiv.org/abs/2610.02309v1) give the conjecture and specific free, perturbative and brane results. [Gramaglia et al.](https://arxiv.org/abs/2611.39186v1) compare transmission to entropy. Their inequality alone does not imply (1). The rate estimate here controls capacity using strip evolution and just the one-copy norm growth. It gives a positive bound whenever $`e>0`$ in its domain.

[BJ, S3–S5](https://arxiv.org/abs/2611.29699v1) supply the one-field response, angular kernel, spectral constant and a positive geometry-dependent remainder for reflection-symmetric walls. The [PC-90143 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1783) and its [pinned mathematical note](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/d02f54f985d7ecb33c681b95bd3dea9ec7242204/interface/response.md) already obtain the harmonic matching and the non-strict version of the last bound in (10) conditionally on the one-field source, axis and endpoint system. Here (11)–(13) derive matching via the full angular arc, (15) includes normal fluctuations, and (18)–(20) give bounds in terms of the half lengths alone with sharp limiting tests. This does not remove all gravitational input assumptions, show stability of every wall, or justify using a gravitational saddle for a general CFT. The general inequality and a general counterexample both remain open in this work.

### Verification scope

Run `python3 verify_all.py` with Python 3.8 or newer. The accompanying standard-library verifier uses exact rational checks of the finite-dimensional and differential identities, including a direct linearization of Ricci from metric jets, and negative controls. The limit arguments, form estimates, and physical assumptions are addressed in the text. Finite checks alone cannot certify them.

### Reproducible enclosure for the sharp constant

The verifier certifies

```math
 0.406637418866 < A_* < 0.406637418867 .
```

Here are the analytic details behind its finite checks. With $m=\sqrt{9/4+x^2}$, put $P_m=\pi(\mathcal L+x^2)^{-1}(0,0)$. The resolvent formula also used in the [proposal's worked example, §3](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/d02f54f985d7ecb33c681b95bd3dea9ec7242204/interface/example.md) gives

```math
 P_m=\frac\pi4\left[\frac{\Gamma(d)}{\Gamma(d+1/2)}\right]^2,\quad
 d=\tfrac14+\tfrac m2,\qquad
 P_{m+2}=\left(\frac{2m+1}{2m+3}\right)^2P_m .
```

For a derivation set $z=\tanh v$ in the conjugated homogeneous equation and write its solution as $(1-z^2)^{m/2}U(z)$. Then $(1-z^2)U''-2(m+1)zU'-(m+1/2)^2U=0$. The even solution normalized to value one and the odd solution normalized to derivative one have coefficients of $z^{2j}$ and $z^{2j+1}$ respectively

```math
 \frac{(d)_j^2}{(1/2)_j j!},\qquad
 \frac{(d+1/2)_j^2}{(3/2)_j j!}
```

by the recurrence, with rising factorials. The ratio of the coefficients tends by Stirling to $2\Gamma(d+1/2)^2/\Gamma(d)^2$. The ratio of the series has that limit at $1$ by positivity and divergence of the denominator (coefficients grow as a positive constant times $j^{m-1}$). Even after restoring the prefactor the odd solution grows there, by summing indices of order $(1-z^2)^{-1}$. Thus the decaying solution with value one has derivative minus this ratio at zero. The derivative jump for the reflected Green kernel gives the formula. Existence of the decaying half-line solution also follows by minimizing the positive conjugated energy with unit trace.

To bound $r(m)=2P_m/\pi\sim1/m$, the verifier constructs two rational functions $`T(m)=\sum_{i=0}^{16}c_i m^{-i-1}`$, $c_0=1$. It computes the polynomial

```math
 m^{17}(m+2)^{17}\left[(2m+3)^2 T(m+2)-(2m+1)^2T(m)\right].
```

It verifies the sign for $m\ge128$ by domination of the lower coefficients by the leading term. Positive sign gives $T/r$ increasing along steps of two to 1, hence a lower bound, and negative gives an upper bound. How the candidate coefficients were chosen is immaterial. Sixty-four backward steps suffice. Monotonicity of $P_m$ follows from (19) and its spectral integral. The code uses rational square-root endpoints, Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ (by tangent addition) and $\log(4/3)=2\mathrm{artanh}(1/7)$ with alternating or geometric remainders.

Finally, (19) gives $`(1-P_m)/x=\int x/(\lambda+x^2)\,d\nu`$. For $x=e^z$ the integrand is $(2\sqrt\lambda)^{-1}\mathrm{sech}(z-\tfrac12\log\lambda)$. Integrating in $z$ and multiplying by $2/\pi$ gives $`A_*`$. Sampling on $z=jh$, $h=\log(4/3)$, with weight $h$ has relative error at most $`4r_0/(1-r_0)`$ where $r_0=e^{-\pi^2/h}\le(10/27)^{34}$. Indeed the Fourier transform of $\mathrm{sech}$ is $\pi/\cosh(\pi\xi/2)$ (shift the contour up by $i\pi$ across the pole at $i\pi/2$). Periodize with period $h$ and sum the absolute nonconstant Fourier coefficients relative to the constant one using $\mathrm{sech} x\le2e^{-x}$ for $`x>0`$. Exponential decay justifies periodization and absolute Fourier convergence, uniformly in the translation. The bound survives positive integration in $\nu$. Truncate at $|j|\le112$, bounding omitted terms before the weight by $\min(4x/9,1/x)$ and geometric sums. All rounding in the certificate is outward.
