# A threshold expansion for the spinless neutral atom

**Physics Commons PC-12918** · [Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012918/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Claim and normalization

This is a proposed proof, for expert review. All estimates below are pointwise in the charge. Put \(h=Z^{-1/3}\), use position \(x=Z^{1/3}x_{\rm physical}\), and multiply the total energy by \(h^7\). Write \(V=\Phi_1>0,\ p=\sqrt V,\ \sigma=p^3/(6\pi^2)\), and
\[
 H=-h^2\Delta-V,\quad P=1_{H<0},\qquad
 J(f)=\tfrac12\iint f(x)f(y)/|x-y|\,dx\,dy .
\]
Write \(\rho_D=h^3 D(x,x)\) for normalized densities. Use the **signed** sum of negative eigenvalues. Constants in estimates are independent of \(h\), and \(L_h=1+|\log h|\). A fixed power of \(L_h\) in an error with a strict power margin is harmless.

Here are the two assertions we prove. In the second, \(S(Z)\) is exactly the sum in the question.
\[
\begin{split}
 h^7 E(Z)&=h^3\operatorname{Tr}HP-J(\sigma)-h^2 X_0+o(h^{5/2}),
 & X_0&=\frac1{8\pi^3}\int V^2, \tag{1}\\
 h^3\operatorname{Tr}HP&=c_0+c_1h+c_2h^2+h^7 S(Z)+o(h^{5/2}). \tag{2}
\end{split}
\]
The constants in (2) need not be computed by regularizing singular phase integrals. We show \(h^7S=o(h^2)\), so uniqueness and the established three-term atomic expansion identify the three constants in (1)–(2) combined. In particular the Scott coefficient here is \(1/8\). This yields the asserted formula since \(h^{5/2-7}=Z^{3/2}\).

The proof uses three separations of scales.

* For the trace, only a bounded interval of binding energies needs second-order radial quantization. The complementary, smooth trace is compared to shifted hydrogen by differentiating in the potential. An extra argument is needed where even this smooth cutoff is narrow on the local energy scale.
* For the density, smooth the spectral edge **separately on each spatial annulus**. Quantize only the layer removed. Its classical contribution cancels before estimating the discrepancy. A cutoff of the projector in position space then suffices for exact neutrality.
* For the lower bound, use a local fluctuation inequality and group the two spectral factors by the larger excitation energy. Here we only aim at an error strictly smaller than the shell scale. This permits discarding very small and very large probes.

Sections 2–4 give the local estimates, §§5–6 prove (2), §7 treats the density and §§8–9 prove (1). External inputs and related work are specified at the end.

## 2. Geometry and local spectral facts

### 2.1 Scales

On \(r=|x|\asymp R\) put
\[
 k=\min(R^{-1/2},R^{-2}),\quad q=Rk,\quad
 \epsilon=h/q,\quad m=q^3,\quad \tau=R/k .
\]
Thus \(k\asymp p\). We use the classical neutral TF asymptotics \(V=r^{-1}-c+O(r^{1/2})\) at zero, \(c>0\), and \(V\sim C r^{-4}\) at infinity, with symbol bounds (each logarithmic derivative costs a constant). These follow also by differentiating the TF equation and using the Sommerfeld asymptotic. In particular the rescaled potentials have bounded derivatives of every fixed order on fixed enlarged annuli. Write
\(V_C=1/r-c,\ V_t=V_C+t(V-V_C)\), \(0\le t\le1\).
Here \(V-V_C=O(\sqrt r)\) with the same derivative convention near zero and is bounded globally. For \(e\) denoting positive binding energy write
\[
 F_e(x)=r^2(V(r)-e),\quad x=\log r,\qquad
 Q=F_e-\lambda^2,\quad \lambda=h(\ell+1/2).
\]
In radial formulas only, \(x\) denotes log radius. We also use \(V_t\) in place of \(V\), always explicitly indicated.

For \(V\), \(F_e\) has one nondegenerate maximum \(M(e)\) on its positive part. Here is a check. With dots denoting logarithmic derivatives, set \(b=-\dot V/V\) and \(s=2r^2\sqrt V/(3\pi)\). Then
\(\dot b=b(b-1)-s,\ \dot s=s(2-b/2)\). The singular Sommerfeld solution bounds \(V\) strictly from above by comparison, so \(s<12\). Thus \(b<4\), since reaching 4 would force blowup. It starts at 1 and increases to 4, since every stationary point would be a strict maximum and the limiting slope is 4. Consequently \((2-b)V\) decreases strictly on its positive part, and \(\dot F_e=r^2((2-b)V-2e)\). The potentials are analytic at positive radii. For \(V_t\) and \(e\ge e_0\) with \(e_0\) sufficiently large and fixed, the positive well is on \(r\lesssim 1/e\) and the same conclusions follow by scaling \(r\) by \(1/e\) and using the Coulomb expansion.

Define, when \(\lambda<\sqrt{M(e)}\),
\[
 A(e,\lambda)=\pi^{-1}\int \sqrt{Q_+}\,dx,\quad
 T_f(e,\lambda)=\int_{Q>0}\frac{r^2 f(r)}{\sqrt Q}\,dx,\quad
 T=T_1,\qquad -A_e=T/(2\pi).
 \tag{3}
\]
Set \(A=0\) outside the well. Let \(\lambda_c=\sqrt{M(0)}\). We use the TF aperiodicity theorem in the form
\[
 |A_{\lambda\lambda}(0,\lambda)|\ge c_*>0,\qquad 0<\lambda<\lambda_c .
 \tag{4}
\]
A change of TF length and potential units only changes the positive constant. This is the non-elementary, computer-assisted input on the classical flow.

### 2.2 Local Weyl facts

On a fixed subannulus with \(\epsilon\) sufficiently small use the interior local Weyl law at energies \(|E|\le c_*' k^2\) for a sufficiently small fixed \(c_*'>0\). The diagonal remainder is \(O((k/h)^3\epsilon)\). We also use the interior off-diagonal version with the same remainder for \(|x-y|\le c'R\), with the symbol frozen at the midpoint. In fact only \(|x-y|\le (h/k)\epsilon^{-1/2}\) is needed. In particular
\[
 \rho_P=\sigma+O(k^3\epsilon),\qquad
 1_{|H|\le u k^2}(x,x)\le C(k/h)^3(u+\epsilon)
 \quad (0\le u\le c_*'). \tag{5}
\]
The estimates apply to either endpoint convention by taking limits.

We need the following smooth version as well. In units \(R,k^2\) take a smoothed step with transition in a fixed small energy interval about 0 and width \(\delta\), obtained from a fixed smooth profile constant outside a compact interval. If \(\delta/\epsilon\ge c h^{-\nu}\) for some fixed \(\nu>0\), the normalized local diagonal has a Weyl term, a second coefficient times \(\epsilon^2\), and error \(O(\epsilon^4)\), all in units \(k^3\). The second coefficient stays bounded independently of \(\delta\). For fixed smooth functions with transition meeting a turning surface we use just ordinary smooth functional calculus on a fixed compact set.

For precision, the short-time justification is as follows. Localize the spectral measure by a fixed energy cutoff equal to one on the transition and use ordinary smooth calculus for the complementary fixed smooth pieces. In the transition replace the measure by its convolution with a Schwartz function at scale \(\epsilon\) whose Fourier transform is one near zero and supported in sufficiently small times. Against the step this costs \(O_N((\epsilon/\delta)^N)\) by the vanishing moments, with bounded normalized local mass on the compact energy support. The convolved diagonal measure has the ordinary local expansion in powers of \(\epsilon\), uniformly on that interval. Indeed in the short-time parametrix the time and the momentum radius are a nondegenerate stationary pair at time zero and the energy sphere, with the momentum direction a compact parameter. No nonzero short return occurs there. The coefficients agree as distributions with the smooth functional calculus coefficients by testing against fixed smooth functions, again by the moments. Thus odd coefficients vanish (real scalar Schrödinger operator with Weyl symbol independent of \(\epsilon\)), and the even coefficients are smooth there. This proves the stated uniform assertion without estimating four derivatives of a narrow step by constants.

These are interior applications. After rescaling, \(|\partial_\xi (|\xi|^2-V/k^2)|\) on the relevant spheres is bounded below and the spheres have uniformly positive curvature. For clarity on locality, one may extend the coefficients smoothly from a slightly larger annulus with uniform bounds. Fixed compact spectral cutoffs between interior spatial cutoffs agree with the extended calculus modulo \(O(\epsilon^\infty)\) by the resolvent identity with nested cutoffs and the almost analytic formula (each separated commutation gains \(\epsilon\) with a fixed additional inverse power of the imaginary part). Local elliptic regularity gives kernel bounds. For short times the compact-energy parametrix then stays in the extension region, by taking the time support sufficiently small. A lower energy cutoff below the local symbol can be removed by interior ellipticity. In the applications to negative states this last point follows directly by iterating the forbidden-region equation on nested cutoffs, with polynomially many states by the CLR bound, and at most polynomial losses in \(h^{-1}\) in local elliptic estimates. If \(\epsilon\) is not polynomially small compared with \(h\), the same estimate for deep states can be made in local units by summing dyadic negative energy bands with the elliptic gain at large energy. Below we use the small-parameter statements on polynomial ranges, or use a crude bound at the innermost radii as specified below.

We use the Lieb–Thirring kinetic inequality in the form
\(\int\rho_D^{5/3}\le C h^3\operatorname{Tr}(-h^2\Delta)D\) for \(0\le D\le1\).
Both the normalized mass and this kinetic energy are bounded for \(P\), by CLR and Hölder with \(V\in L^{5/2}\). For negative projectors of \(V_t\) use \(V_t\le V\). These bounds also give \(\int\rho_D/r\le C\) when mass and kinetic energy are bounded, by splitting at 1.


## 3. Estimates in the radial well

We give details of the uniformity needed from one-dimensional analysis. The radial equation for the reduced wave \(u(r)\), with \(u=r^{1/2}v(\log r)\), becomes
\[
 -h^2v''-Qv=0,\qquad \int |u|^2dr=\int r^2|v|^2dx.
\]
In particular the number \(N_\ell(e)\) of eigenvalues strictly below \(-e\) is the negative index of \(-h^2\partial_x^2-Q\) on the line, by the quadratic form on compactly supported functions and the min-max principle. This accounts for the half unit in \(\lambda\), including at \(\ell=0\).

Use these parameter ranges.

1. For \(V\), \(0\le e\le 2e_0\), small \(\lambda\), the turning radii are comparable to \(\lambda^2\) and \(S=(\lambda+e^{1/4})^{-1}\), respectively. Constants may depend on \(e_0\). The momentum scales in log radius at the two ends are \(\lambda\) and \(1/S\), up to constants.
2. For \(V_t,\ e\ge e_0,\ \lambda\sqrt e\) small, the radii are comparable to \(\lambda^2,S=1/e\) and the end scales are \(\lambda,\sqrt S\).
3. For \(V\) in the remaining compact range away from \(\lambda=0\), separated turns have bounded geometry. When \(D=M(e)-\lambda^2\) is small positive, rescale \(x-x_{\max}\) by \(\sqrt D\) and \(Q\) by \(D\). The two turns are again uniformly simple, with small parameter \(h/D\).

In the first two ranges take log collars of small fixed width around the turns. Dividing \(Q\) there by the square of the respective momentum scale yields a simple zero with slope bounded away from zero, with all needed derivatives bounded. Between collars \(Q\asymp r^2 V\) in range 1 and \(Q\asymp r\) in range 2, with symbol bounds. These assertions follow by scaling the endpoints, using the asymptotics in §2, and by compactness on the intermediate part. In particular the positive region between collars can be covered by \(O(L_h)\) unit-size intervals on the power ranges below. On each, \(\sqrt Q\) is comparable to a number \(p_j\gtrsim\lambda\). Derivatives in \(x\) preserve these estimates. For parameter derivatives, the same is true with the operators
\[
 \lambda\partial_\lambda,\quad
 (\lambda^4+e)\partial_e\ \text{in range 1},\qquad
 e\partial_e\ \text{in range 2}.
 \tag{6}
\]
Indeed \((\lambda^4+e)r^2\lesssim r^2 V\) in range 1, and \(er^2\lesssim r\) in range 2. The implicit function theorem gives bounded log-endpoint derivatives with these operators. Integrals at a simple endpoint can be differentiated in a translated coordinate with the square-root singularity fixed. In range 3 the analytic Morse coordinate gives
\(Q=D-y^2\), and \(y=\sqrt D\sin\theta\) removes both singularities. Integrals with analytic weights then extend analytically to \(D=0\) from the well side by evenness.

In particular \(T\asymp S^3\) in range 1, \(T\asymp S^{3/2}\) in range 2, and \(T\asymp1\) in range 3. The same upper bounds hold after fixed products of (6) in the first two ranges, and ordinary differentiation in the third. For example the contributions to \(T\) per log interval are \(O(r^{3/2})\) in the Coulomb region and \(O(r^3)\) in the TF tail, summing geometrically to the outer scale. Also in range 1
\[
 |\partial_\lambda^j A|\le C_j\lambda^{1-j},\qquad 1\le j\le3 . \tag{7}
\]
For the first derivative the integrand in absolute value is \(\lambda/(\pi\sqrt Q)\). The inverse momenta on the interior intervals sum to \(O(1/\lambda)\) by geometric summation from each end, and the two collars satisfy the same bound. Differentiate this formula using (6). In particular \(A_\lambda(0,\cdot)\) is bounded.

Here and below a test on an annulus is supported in \([R/2,2R]\) up to fixed changes, with supremum plus total variation bounded by a constant. Smooth tests have bounded derivatives in log radius. For \(e\ll k^2\) and either potential in its stated range, the following hold.
\[
 \|T_f(e,\cdot)\|_\infty+\operatorname{Var}_\lambda T_f(e,\cdot)
 \le C\tau,\qquad T_f=0\quad(\lambda>Cq).
 \tag{8}
\]
Extend by zero for an empty well. To see this away from the maximum, on the support take \(y=F_e/q^2\), with \(|dy/dx|\asymp1\). After a partition the integral divided by \(\tau\) is a translate of the integrable kernel \(1_{0<s<C}/\sqrt s\) paired with a bounded-variation weight of bounded support. Its variation in \(\lambda^2/q^2\) is bounded by the product of the two norms. Near the maximum on a compact annulus use the Morse coordinate above. For each \(\theta\), \(\sqrt D\sin\theta\) is monotone in \(\lambda\), proving (8). A maximum in range 2 cannot meet the test if \(eR\) is sufficiently small.

In range 1 or 3, when comparing to \(e=0\), on the same side of the circular cutoff and for \(e\) small compared with \(D_0=M(0)-\lambda^2\) near that cutoff, one has
\[
 |T_f(e,\lambda)-T_f(0,\lambda)|
 \le C\tau\left((e/k^2)^{1/2}
       +1_{\rm near\ maximum}(e/D_0)^{1/2}\right). \tag{9}
\]
The second term is needed only on a compact spatial annulus with \(\lambda\) near \(\lambda_c\). On a monotone patch the root in normalized coordinates moves by \(O(e/k^2)\). Integrate on a strip of that width using the square-root bound and on its complement use the difference estimate \(C(e/k^2)s^{-3/2}\). In the Morse patch one can first take the test to be an interval indicator. The endpoints in the sine coordinate move by \(O(e/D_0)\) after division by \(\sqrt D\), and the arcsine distribution is \(1/2\)-Hölder. The smooth Jacobian causes no larger error. Superposition proves (9) for bounded variation. For smooth tests in range 2 with \(eR\ll1\), the same monotone change of variable, now differentiating the weight, gives \(|e\partial_e T_f|\le C\tau\).

### 3.1 Uniform phase and mass estimates

The following estimates include the precision of the quantization rule, as an unspecified \(O(h)\) error in its phase would be insufficient for (2). Throughout, an expression \(\lfloor a\pm b\rfloor\) means a sandwich by the two floors. One may enlarge \(b>0\) throughout to include ties.

* In ranges 1 and 2 with \(h/\lambda\) polynomially small, and on separated compact wells, one has
\[
 N_\ell(e)=\left\lfloor A(e,\lambda)/h+1/2+hB(e,\lambda)
       \ \pm C L_h^2(h/\lambda)^2\right\rfloor . \tag{10}
\]
Here the coefficient is independent of \(h\), with
\[
 |B|+|\lambda B_\lambda|+|(\lambda^4+e) B_e|
 \le C(1+|\log\lambda|)/\lambda \tag{11}
\]
in range 1, and with \(e\partial_e\) instead in range 2 (a log of the ratio of end radii suffices there). In range 3, including arbitrarily close to the circular orbit, (10) holds with bounded smooth \(B\) and error \(O(h^2)\). We use (10) only for nonempty wells. For all \(\lambda\ge h/2\) on the power ranges here the crude error in \(N_\ell-A/h\) is \(O(L_h)\).
* For a normalized bound state of energy \(-e\), with \(h/\lambda\) polynomially small and in the circular case \(h/D\) polynomially small, its radial test integral is
\[
 \int f |u|^2\,dr
 =\frac{T_f}{T}+O\left(C L_h^2\frac{\tau}{T}\theta^\alpha\right),\qquad
 \theta=\begin{cases} h/\lambda &\text{separated},\\ h/D &\text{near circular},\end{cases} \tag{12}
\]
where \(\alpha=1/3\) for bounded variation and \(1\) for smooth tests. We need this only where \(e\ll k^2\) on the test annulus. For a compact annulus meeting the circular patch \(\tau\asymp1\).

Here are derivations to fix both the uniformity and the level indexing. The crude estimate follows by dividing the allowed region at the maximum and at \(Q=h^2\). In \(Q\ge h^2\) the Prüfer angle using variables \(Q^{1/4}v,hQ^{-1/4}v'\) differs in increment from \(\int\sqrt Q/h\) by at most \(\int |Q'|/(4Q)=O(L_h)\). The remaining allowed intervals have length \(O(L_h)\) and frequency at most one. In a forbidden interval there is at most one zero. Apply Sturm oscillation, or take the limit from finite Dirichlet intervals.

For a separated turn divide by its squared momentum scale \(p_*^2\), and put \(\eta=h/p_*\). In the oriented Airy coordinate
\(s=\operatorname{sgn}(Q)(\tfrac32|\int_{\rm turn}^x\sqrt{|Q|}/p_*|)^{2/3}\)
the equation after the half-density substitution is
\[
 \eta^2 w''+(s+\eta^2 g(s))w=0 .
\]
The coordinate is a smooth diffeomorphism on a fixed collar with uniform bounds and inverse bounds, by factoring the simple zero. Here \(g\) is half the Schwarzian of the inverse coordinate, with the same uniform smoothness. Make one more change \(z=s+\eta^2 d(s)\) with
\(d+2s d'=g,\ d(s)=\int_0^1 g(st^2)\,dt\).
Since \(z(z')^2=s+\eta^2g+O(\eta^4)\), the transformed equation has potential \(z+O(\eta^4)\) in the same sign convention. This construction commutes with the bounded parameter differentiations in (6).

For clarity, in a smaller fixed collar the recessive solution is a constant times
\(\sqrt\pi\,\eta^{-1/6}\operatorname{Ai}(-z/\eta^{2/3})\) up to \(O(\eta^3)\) times its envelope, also in the derivative envelope. On the oscillatory side the envelopes for the function and \(\eta\) times its derivative are respectively \((|z|+\eta^{2/3})^{\mp1/4}\), and on the forbidden side include \(\exp(-2|z|^{3/2}/(3\eta))\). Indeed use the Airy pair with Wronskian of magnitude \(1/\eta\), integrating from a fixed negative point toward positive \(z\). The Green kernel times the input envelope divided by the output envelope is bounded by \(C\eta(|s|+\eta^{2/3})^{-1/2}\) for the equation with leading coefficient one. Multiplication by the perturbation \(O(\eta^2)\) and iteration gives the assertion. At the starting point the solution coming from the forbidden end is positive increasing towards the turn, up to the bounded logarithmic derivative of the coordinate factor. The growing Airy coefficient relative to the recessive one is therefore exponentially small there by the opposite derivative signs, with its contribution bounded by the recessive envelope at the starting point and exponentially small on the smaller collar. This also explains why no boundary phase at \(r=0\) enters.

At the allowed edge of a collar the usual two-term Airy asymptotics give increasing phase
\(\int\sqrt Q/h+\pi/4+\eta b_*+O(\eta^2)\), measured from that turn, with smooth bounded \(b_*\). To specify the phase convention, in the allowed region use \(dy=\sqrt Q\,dx,\ W=Q^{1/4}v\), and the angle of \((hW_y,W)\) measured from the first axis, reversing the derivative for propagation from the right. The common leading amplitude has no first-order angular modulation in these coordinates. Indeed the Airy value after removal of its \(z^{-1/4}\) amplitude is \(\sin\varphi+\eta b(z)\cos\varphi+O(\eta^2)\), where \(\varphi=2z^{3/2}/(3\eta)+\pi/4\). Differentiating in phase gives \(\cos\varphi-\eta b(z)\sin\varphi+O(\eta^2)\) at a fixed positive edge. The change from \(z\) to \(s\) contributes an additional smooth phase of order \(\eta\) and relative amplitude and frequency errors \(O(\eta^2)\). The lift of this angle counts zeros from the forbidden side, starting with the first zero at phase \(\pi\), by the ordinary indexed Airy zero asymptotics and continuation for the small perturbation. Equivalently one can start at a bounded Airy argument and lift through the successive simple zeros.

In the intervening region \(h^2W_{yy}+(1+h^2G)W=0\), with \(G=\{x,y\}/2\) (Schwarzian). On an interval of scale \(p_j\) in \(y\), \(|\partial_y^i G|\le C_i p_j^{-2-i}\). The angle satisfies
\(\varphi_y=1/h+hG\sin^2\varphi\).
Its increment is the action increment plus \(h\int G/2\,dy\), up to \(O(L_h^2(h/\lambda)^2)\). Indeed replace the angle in the oscillatory part by its free evolution (error bounded by the square of \(h\int |G|\)), and integrate by parts once on each interval. The amplitude varies relatively by \(O(L_h h/\lambda)\) from the first-order system. Adding the two lifted angles at a common point gives (10), with \(B\) the sum of the two edge coefficients divided by their scales and the integrated coefficient, all divided by \(\pi\). The floor counts zeros by the Sturm matching rule. More explicitly, the integer parts of the two angles divided by \(\pi\) count the two Dirichlet half-interval indices, and their fractional parts contribute one more when their sum exceeds one, by the sign of the sum of outward logarithmic derivatives. Limits cover a node at the match. The formula for \(B\) gives (11) by (6) and the interval estimates on \(G\), including the moving endpoints. Choices of collar or matching point give the same first phase coefficient by the angle evolution, so the coefficient can be taken smooth across patches.

For use at a shrinking well we detail a different comparison. The analytic Weber change of coordinate at a nondegenerate maximum puts \(Q(x)(dx/dy)^2=a-y^2\), with \(a=2A\) by integration. We include the local construction to justify the auxiliary parameter derivatives. In the analytic Morse coordinate \(z\), \(Q=D-z^2,\ dx=w(z)\,dz\), where \(w\) is positive and analytic uniformly on a smaller fixed patch. Set
\[
 c(D)=\tfrac2\pi\int_{-1}^1w(\sqrt D\,u)\sqrt{1-u^2}\,du,\qquad
 w_\xi=(1-\xi)c(D)+\xi w .
\]
The analytic equation \((D-z^2)B'-3zB=c(D)-w(z)\) has a uniformly analytic solution near zero. For a monomial \(w=z^j,\ j\ge1\), start with \(B=z^{j-1}/(j+2)\), then cancel the successive terms of degree \(j-2,j-4,\ldots\) in the same way. Each new coefficient has size at most \(|D|\) times the preceding one. The constant left over is forced by integration with weight \(\sqrt{D-z^2}\), since the weighted left side is a derivative. This gives convergent power series with parameters on a smaller polydisk. Flow in \(\xi\) from 0 to 1 with velocity \((D-z^2)B/w_\xi\), starting at \(z=u\). The velocity is \(O(|D|+|z|^2)\), so the flow exists there after shrinking the patch. The equation for \(B\) says exactly that this flow transports the density \(c(D)\sqrt{D-u^2}\) to \(w(z)\sqrt{D-z^2}\) between the endpoints. Taking \(y=\sqrt{c(D)}u,\ a=Dc(D)\) gives the desired squared identity, which extends through the endpoints by analyticity. Thus all coordinate derivatives are uniform in the compact auxiliary parameters, up to \(D=0\).

After the half-density change the potential is \(a-y^2+h^2g(y)\). There is a smooth bounded solution of
\[
 2(a-y^2)d'-2y d + b=g(y),\qquad
 b=\pi^{-1}\int_{-\pi/2}^{\pi/2}g(\sqrt a\sin t)\,dt .
\]
Indeed solve for each monomial \(y^n\) by starting with \(-y^{n-1}/(2n)\) for \(n\ge1\), then removing terms of degree \(n-2,n-4,\ldots\) successively. The successive absolute coefficients are at most the preceding one times \(|a|\), and the remaining constant is the displayed arcsine average by integration. Thus the power series converges with derivatives on a smaller fixed neighborhood. With \(z=y+h^2d(y)\) the result is \(a+h^2 b-z^2+O(h^4)\). By the index comparison with the harmonic oscillator the phase correction is \(h b/2\) with error \(O(h^3)\). To justify the local comparison, bracket by Dirichlet and Neumann conditions at fixed forbidden points inside the coordinate patch. The exteriors have nonnegative form, and coordinate changes give bounded Robin coefficients in the derivative condition. For energies near the well bottom the oscillator eigenvalues on the interval with either condition differ exponentially little from the full-line ones. This follows by cutting off the eigenfunctions in the fixed forbidden collars in both directions and using the min-max principle. Exponential smallness there follows from the weighted energy identity with a small linear exponential weight in the collars, constant at the endpoints (a bounded Robin term is absorbed by the trace inequality with factor \(h^2\)). The polynomial dimension \(O(1/h)\) does not affect exponential smallness. This argument works uniformly with the \(O(h^4)\) potential bounded above and below by constants times \(h^4\). One may use smooth partitions of unity between overlapping phase estimates, taking a convex combination of the central phases since the exact index satisfies both sandwiches.

For (12) compare the squared wave with half its squared allowed amplitude times \(Q^{-1/2}\). On the intervening intervals integration of the double-frequency oscillation against a BV weight costs \(O(h/p_j)\) relative to the scale of the absolute integral with unit test, by integration by parts. In the Airy zone the strip \(|s|\le\eta^{2/3}\) costs \(O(\eta^{1/3})\). On the remaining allowed part the first asymptotic error is bounded after integration by \(C\int_{\eta^{2/3}}^1\eta s^{-2}\,ds\), and integration of the oscillation costs the same. For smooth tests there is a better estimate across the whole turn. The primitive from \(-\infty\) of the squared normalized Airy function is
\[
 \pi\eta^{1/3}\big[\operatorname{Ai}'(-u)^2+u\operatorname{Ai}(-u)^2\big],
 \qquad u=z/\eta^{2/3}.
\]
It differs from \(\sqrt{z_+}\) by \(O(\eta/(|z|+\eta^{2/3}))\) from the Airy asymptotics. Integration by parts gives \(O(\eta(1+|\log\eta|))\) for a smooth cutoff crossing the turn. The \(O(\eta^2)\) coordinate displacement costs \(O(\eta^2)\) against smooth weights by changing variables, and at most \(O(\eta)\) against BV weights by the square-root primitive. The derivative and amplitude factors in these integrals are smooth on the collars after removal of their fixed dimensional scales. Beyond the collars the forbidden tails are exponentially small by comparison with decaying exponentials (the forbidden gap in log coordinates is bounded below by a constant times \(\lambda^2\) there for separated turns). In the shrinking case use the rescaled simple-turn argument with parameter \(h/D\), continuing the forbidden bound across the fixed exterior. On summing, the scale of a test integral before normalization is at most \(C\tau\), and that for unit weight is \(T\), by the geometric sums above. Dividing gives (12). Fixed forbidden separations of the test from the orbit cause only exponentially small errors. All of these applications have polynomially many levels and polynomial ranges of radii.


## 4. Summing a spectral layer

Here we record details used twice. Let \(W\) be a width in binding energy, \(W\ll k^2\) on the test annulus, and let \(g(e)\), supported on \(0\le e\le 2W\), be bounded with bounded variation. We sum over strictly negative eigenvalues with this weight. In range 2 we require \(g=0\) for \(e\le e_0\). The classical radial answer for a single angular channel before its degeneracy is
\[
 \frac1{2\pi h}\int_0^{2W}g(e)T_f(e,\lambda)\,de. \tag{13}
\]
This follows by integrating both signs of radial momentum. With measure \(2\lambda\,d\lambda\) and factor \(1/(2\pi)\) instead of \(1/(2\pi h)\), it gives the normalized three-dimensional phase integral after angular integration. The normalized channel weight is \(h^3(2\ell+1)=2h^2\lambda\). By (8) replacing the continuum by the midpoint lattice in the classical term costs at most \(C h q\,W\tau\) after summation.

Here is a uniform crude bound \(C(1+W\tau/h+L_h)\) for the absolute quantum contribution per channel for \(\lambda\lesssim q\). Compare the localized trace of \(1_{[-2W,0]}\) to \(C W\) times the imaginary part of the resolvent at \(iW\). Impose Dirichlet conditions at the boundaries of a larger fixed annulus. The resolvent difference has rank at most two by the two boundary values and norm at most \(2/W\). Its localized trace cost after multiplication is bounded. For the finite interval, in any energy window \([-v,v]\) with \(W\le v\le c k^2\), the count is bounded by \(C(v\tau/h+L_h)\). Indeed the same log-coordinate Prüfer estimate as above holds on the interval with either sign of the spectral parameter. On the annulus the function \(r^2(V\pm v)\) is monotone with derivative comparable in log radius to \(q^2\), or has only a nondegenerate maximum on a compact patch, by taking \(c\) small. The action difference is bounded by \(Cv\tau\) by (8) or the same changes of variables. Farther out in energy the interval count below \(v\ge ck^2\) is at most \(C(1+R\sqrt v/h)\) by comparison with the free Dirichlet operator and the potential lower bound. Sum dyadic resolvent tails with weights \(C(W/v)^2\). This proves the crude bound, which also covers (13). Channels with \(\lambda>Cq\) on the test for sufficiently large \(C\) contribute \(O(h^\infty)\) in total on the polynomial small-\(\epsilon\) ranges used below. The centrifugal barrier dominates on a larger annulus. Iterating the cutoff energy identity in the radial equation gains \(O((h/q)^2)\) in squared norm per nested cutoff, and the total number of negative states is \(O(h^{-3})\).

We give more precise summation details for channels retained away from a circular crossing. Write \(s=A(e,\lambda)/h\), \(t(e)=T(e,\lambda)/(2\pi)\), so \(ds/de=-t/h\). Let \(U(e)=\lambda^4+e\) in range 1, \(U=e\) in range 2, and \(U=1\) on compact patches. Then \(t\gtrsim\tau\) on channels meeting the annulus (also for \(\lambda\le Cq\) with \(W\ll k^2\)), and
\[
 h/(tU)\lesssim h/\lambda
\]
in the separated ranges. For range 2 this uses \(\lambda\sqrt e\lesssim1\). On the compact patches the bound is \(Ch\). Thus \(t\) varies by at most a constant factor on a unit \(s\)-interval. By (10) at most a bounded number of levels fall on such an interval, whence
\[
 \sum_{\rm layer}\tau/T\ \lesssim 1+W\tau/h . \tag{14}
\]
This follows by integrating \(\tau/T\) in \(s\) on whole intervals and bounding the two end intervals separately. Formula (10) also allows replacement of the exact level locations by the half-integer mesh in \(s\). In detail, outside strips of width \(b_h=C L_h^2 h/\lambda\) about half-integers the index is precisely \(\lfloor s+1/2\rfloor\). Differences of indices across a whole strip give exactly one level there. For a weight of bounded variation the error of moving points in complete strips is bounded by the sum of its variations on those strips, plus endpoint terms if a strip is cut. We use the following consequences.

* **Deep layer.** In range 2 with \(WR\ll1\), smooth annular \(f\), the difference from (13) is
\[
 O\left(L_h^2 (1+W\tau/h)h/\lambda+\tau W^{3/2}\right). \tag{15}
\]
Indeed (12) and (14) handle the mass error. The supremum plus total variation of \(gT_f/T\) is \(O(\tau W^{3/2})\) by the derivative bounds in §§2–3, integrating \(e^{1/2}\). Either use the strips or integrate the bounded count discrepancy against this weight. The integral in \(s\) is exactly (13).

* **Neutral edge.** Use \(W=h^{1-\nu}/\tau\), \(\nu=1/100\), and \(g(e)=g_0(e/W)\), with \(g_0\) smooth, equal to 1 near 0 and zero near and above 2. Suppose \(\lambda\ge h^{7/25}\) and, on compact circular patches, \(D_0\ge h^{7/25}\), with \(W\ll D_0\) there. We only use this assertion with \(W=o(1)\). Put \(s_0=A(0,\lambda)/h\) and \(\beta(s)=\lfloor s+1/2\rfloor-s\). The quantum answer minus (13) is
\[
 \frac{T_f(0,\lambda)}{T(0,\lambda)}\beta(s_0)
 +O\left(
 L_h^2 h^{-\nu}
 \left[\theta^{1/3}+\sqrt{W/k^2}+
  1_{\rm circ}\sqrt{W/D_0}\right]
 +h^{1/2}+1_{\operatorname{dist}(s_0,\mathbb Z+1/2)\le C h^{2/3}}
 \right). \tag{16}
\]
Here \(\theta=h/\lambda\) or \(h/D_0\) in the circular patch. In the tail, a channel near \(\lambda_c\) is already excluded by \(\lambda\le Cq\). Apply (12), (14), (9) to replace the numerator by \(T_f(0,\lambda)\), also in (13). For the remaining smooth weight \(a(s)=g(e)T_f(0,\lambda)/T(e,\lambda)\), any fixed \(j\) derivatives have bounds
\[
 |a^{(j)}(s)|\le C_j(\tau/T)\left(\frac h{tU}+\frac h{tW}\right)^j .
\]
This follows by repeatedly applying \(-h\partial_e/t\) and (6). In particular the parenthesis is \(O(h^\nu)\). The sum of the suprema of \(\tau/T\) over unit intervals is \(O(1+h^{-\nu})\) by (14)'s integral argument. The point displacement therefore costs \(O(L_h^2 h/\lambda)\), with the possible cut strip at \(s_0\) covered by the indicator in (16). At the other end the weight vanishes. For the mesh discrepancy integrate the measure \(d\beta\) against \(a\). The endpoint is \(a(s_0)\beta(s_0)\). Integrate the remaining integral against mean-zero periodic primitives repeatedly, always choosing zero mean. The integral after 60 derivatives costs \(O(h^{59\nu})\), and all endpoint derivatives of positive order cost \(O(h/\lambda)\) since \(g_0\) is constant there. A tie can be taken on either side within the indicated error. This proves (16).

## 5. The deep, smooth part of the trace

Take a fixed smooth nondecreasing \(G(e)\) zero for \(e\le e_0\), one for \(e\ge 2e_0\). Let \(F(-e)=-\int_0^e G(v)\,dv\) for positive \(e\), and zero on nonnegative energies. We claim
\[
 h^3\operatorname{Tr} F(H)=d_0+d_1 h+d_2h^2+o(h^{5/2}). \tag{17}
\]
At \(V_C\) the eigenvalues are \(c-1/(4h^2 n^2)\) of multiplicity \(n^2\). Thus the normalized trace is the right-endpoint sum with spacing \(h\) of \(x^2 F(c-1/(4x^2))\), a smooth function on the closed half-line of compact support, equal to \(-1/4+\text{const}\cdot x^2\) near zero. Euler–Maclaurin proves (17) there. Differentiation along \(H_t=-h^2\Delta-V_t\) gives
\[
 -h^3\operatorname{Tr}(V-V_C)G(-H_t).
 \tag{18}
\]
This is ordinary trace differentiation, since the perturbation is bounded and the function cuts off below the essential spectrum with a fixed gap. It suffices to prove a constant plus a constant times \(h^2\) expansion for (18) uniformly in \(t\).

Use a smooth dyadic partition. Outside a fixed ball all contributions are \(O(h^\infty)\) by the fixed forbidden gap, applying the cutoff identity on nested exteriors. On any remaining compact set away from zero ordinary smooth calculus applies. On small annuli factor out \(R^{1/2}\) from the perturbation, giving uniformly smooth tests. In these units the classical size is \(R^2\) and the second coefficient including its power of \(h\) is bounded by \(C R^2\epsilon^2=Ch^2 R\), by §2.2 applied to a fixed transition in the original energy variable (the coefficient itself is defined by the smooth calculus at each fixed \(R\)). Both coefficient sums converge. It remains to control the errors.

For \(R\ge h^{16/25}\) the normalized transition width divided by \(\epsilon\) is comparable to \(R^{3/2}/h\ge h^{-1/25}\). The integrated remainder on a small annulus is \(O(R^2\epsilon^4)=O(h^4)\).

For \(R\le h^{11/10}\) discard the second term, and use the ordinary sharp local Weyl remainder averaged over the fixed transition by writing the step as an integral of projectors. This costs \(O(hR^{3/2})\) per annulus down to \(R=h^{9/5}\). Below that radius the entire weighted trace costs \(O((h^{9/5})^{6/5+1/2})\) by the kinetic bound and Hölder. The leading term there is smaller. All these errors are \(o(h^{5/2})\).

In between, temporarily use \(G_*(e/W)\) with a fixed step from zero to one between 1 and 2 and
\[
 W=h^{47/50} R^{-3/2}.
\]
Here \(W\to\infty,\ WR\to0\) uniformly and \(W\tau/h=h^{-3/50}\). This step gives the classical answer up to \(O(h^2R+h^4)\) by §2.2. The original second term is also negligible here. For the difference of steps use (13)–(15). Its support is in \(e_0\le e\le 2W\). In the band \(\lambda\le Cq\) we have \(\lambda\sqrt e\lesssim\sqrt{WR}=o(1)\). Omit \(\lambda<q h^{8/25}\) by the crude estimate. At the retained lower endpoint \(h/\lambda\lesssim h^{13/100}\). After multiplication by the normalized channel weights and \(R^{1/2}\), the errors, up to log powers, are bounded by
\[
\begin{array}{ll}
 h^{47/50}R^{3/2}h^{16/25} &\text{omitted channels},\\
 h^{47/50}R^{3/2}(h/\sqrt R) &\text{phase, mass and angular quadrature},\\
 hR^{3/2}(WR)^{3/2} &\text{variation in (15)} .
\end{array}
\]
For the second line use the integral-size bound \(\sum_{\lambda\le Cq} h\lambda(h/\lambda)\le Chq\). The smallest powers at \(R=h^{16/25}\) are respectively \(2.54,2.58,2.89\), and the bounds decrease toward smaller radii. Thus the difference of the steps restores its own classical contribution with sufficient accuracy. Integration of (18) proves (17). This intermediate annulus argument is important because a fixed negative-energy smoothing is not uniformly broad in local units all the way to the Coulomb center.


## 6. The shallow trace and its endpoint

Let \(\psi=1-G\) on the positive half-line. The remaining signed trace is
\[
 -2h^2\sum_{\lambda<\lambda_c}\lambda\int_0^{2e_0}\psi(e)N_\ell(e)\,de . \tag{19}
\]
In a channel extend the binding integral only over the nonempty well, denoting the upper endpoint by \(e_b\), the lesser of \(2e_0\) and the circular bottom energy determined by \(M(e_b)=\lambda^2\). All coefficients involving that endpoint are multiplied by \(\psi(e_b)\) when appropriate. For \(\lambda<h^{4/5}\) replace \(N\) by \(A/h\), at total cost \(O(h^{13/5}L_h)\) by the crude estimate in §3.

For the other channels put \(\mu(s)=\operatorname{dist}(s,\mathbb Z)^2-1/12\). We claim
\[
\begin{split}
 -\int_0^{e_b}\psi N_\ell\,de={}&
 -\frac1h\int_0^{e_b}\psi A\,de
 -h\int_0^{e_b}\psi B\,de\\
 &+\frac{h}{2t(0)}\mu(A(0,\lambda)/h)
 -\frac{h\psi(e_b)}{2t(e_b)}\mu(0)
 +O\big(L_h^C h^2/\lambda^2\big).
 \tag{20}
\end{split}
\]
As in §4, \(t=T/(2\pi)\), with its limiting value at a collapsing well. To verify the phase correction, change to \(s=A/h\), using increasing integration limits \(s_b,s_0\) and weight \(w=h\psi/t\). This weight has \(\sup|w|+\operatorname{Var} w=O(h)\) by the estimates on \(t\), in particular \(|(1/t)_e|\lesssim(\lambda^4+e)^{-1/4}\) for small \(\lambda\). Put \(d=hB\). Its supremum and variation are \(O(L_h^2h/\lambda)\) by (11). Replacing the shifted floor by the unshifted floor plus \(d\) in the integral costs \(O(L_h^C h^2/\lambda^2)\). Indeed on each complete interval with integer endpoints a constant displacement \(|d|<1/4\) gives integral difference exactly \(d\) for the unweighted floors. Freeze the displacement and weight there. The displacement error is bounded by the oscillation of \(d\) times \(C\sup|w|\), by monotonicity in the shift. The weight error is bounded by \(C\sup|d|\) times its local variation. The two end intervals cost \(O(\sup|dw|+\sup|d|\sup|w|)\). The additional uncertainty in (10) costs its uniform size times \(O(1)\) since the interval length is \(O(1/h)\). This proves the replacement including partial last periods.

Now \(\beta=-\mu'/2\) almost everywhere. Integrating once gives the two boundary terms in (20). The lower endpoint either has \(s_b=0\) or vanishing weight. The remaining integral is \(O(h^2)\) by a bounded primitive of the mean-zero \(\mu\), since \(\sup|w_s|+\operatorname{Var}w_s\le Ch^2\). Indeed \(w_s=-h^2(\psi/t)_e/t\). Its size divided by \(h^2\) is \(O((\lambda^4+e)^{1/2})\) near zero, with integrable derivative \(O((\lambda^4+e)^{-1/2})\), and all other regions are regular. This proves (20).

The sum of its remainder in (19) is \(O(h^3 L_h^{C+1})\). Extend the two smooth coefficients of order \(h\) and the \(\mu\) term in (20) down to the first channel. The bound on \(B\) makes the extra cost \(O(h^{2+4/5}L_h^C)\), and \(1/T(0)\lesssim\lambda^3\) near zero. For the smooth coefficients, multiplying by \(\lambda\) gives at most logarithmic size and variation bounded by a log power on \([h/2,\lambda_c]\), by (11) and the smooth endpoint dependence. Their midpoint sums times spacing thus give constants to error \(O(h L_h^C)\), also allowing the first omitted half-cell at the origin and a jump at \(\lambda_c\).

The leading midpoint sum has integrand
\(f_*(\lambda)=-2\lambda\int_0^{e_b}\psi A\,de\), extended by zero above \(\lambda_c\). It vanishes quadratically there, by the Morse coordinate and \(M'(e)<0\). Near 0, (7) gives a finite first derivative at zero, bounded second derivative and \(|f_*'''|\lesssim1/\lambda\). The midpoint sum with spacing included is its integral plus a constant times \(h^2\) and \(O(h^3 L_h)\). For example apply midpoint Euler–Maclaurin on complete cells away from the two endpoint cells, with third derivative in \(L^1\), and use the linear Taylor approximation at zero and quadratic bound at the other end. There is no order \(h^2\) dependence on the last fractional cell.

Thus (17)–(20) give (2), so far with shell expression
\[
 2\pi h^3\sum_{0<\lambda<\lambda_c}
 \frac{\lambda}{T(0,\lambda)}\mu(A(0,\lambda)/h). \tag{21}
\]
Replacing the argument \(\lambda\) in \(A,T\) and the cutoff by
\(\lambda'=h\sqrt{\ell(\ell+1)}\), leaving the prefactor \(\lambda\) unchanged, costs \(O(h^3)\). Drop \(\ell=0\), allow at most a bounded number of changed endpoint terms, and use \(|\lambda-\lambda'|\le Ch^2/\lambda\), bounded \(A_\lambda,(1/T)_\lambda\) and Lipschitz continuity of \(\mu\). Since \(a_\ell=A(0,\lambda')/h,\ b_\ell=h^3 T(0,\lambda')/\pi\), this is exactly \(h^7S(Z)\). A zero-width allowed interval is excluded.

For later use, the phase points \(A(0,\lambda)/h\) on **any** subinterval of the half-shifted angular lattice have interval discrepancy in unnormalized counts \(O(h^{-2/3})\). Here is a proof avoiding upper curvature bounds at zero. For harmonic \(j\le h^{-1/3}\) the derivative in the lattice index is monotone, bounded by \(Cj\), with absolute slope at least \(cjh\), by (4), (7). Remove strips where this derivative is within \(\sqrt{jh}\) of integers, costing \(O(j+\sqrt{j/h})\) indices. On the other \(O(j)\) pieces the monotone first derivative estimate costs \(O((jh)^{-1/2})\) per piece. Erdős–Turán with cutoff \(\lfloor h^{-1/3}\rfloor\) gives the claim. Interval endpoints can be included by limits. Partial summation against the bounded-variation weight \(\lambda/T\) and mean-zero BV function \(\mu\) shows that (21) is \(O(h^{7/3})=o(h^2)\). No sharp shell size estimate is needed.

## 7. Charge in the actual negative projector

For any annular test as in §3, take
\[
 h^{27/50}\le R\le h^{-3/25},\qquad
 W=h^{99/100}/\tau.
\]
We prove the following *weak*, uniform estimate, for the actual projector, including sharp radial intervals inside an annulus.
\[
 R^{-1/2}\left|\int f(\rho_P-\sigma)\right|
 \le C h^{127/100}L_h^C . \tag{22}
\]
We retain the error accounting since a bound for the sawtooth model density alone would not imply this statement.

First remove the layer of (16) from \(P\). The remainder is a smooth step to which §2.2 applies, costing \(O(m\epsilon^2)\) in normalized mass relative to its phase volume. In this range \(q\gtrsim h^{27/100}\), \(W\lesssim h^{18/100}\), \(W/k^2=h^{-\nu}\epsilon\). On each fixed compact annulus \(W=O(h^{99/100})\). The omitted layer restores the missing phase volume by (13), with angular quadrature cost \(O(hq W\tau)\).

Use the crude bound of §4 on \(\lambda<h^{7/25}\), and within \(O(h^{7/25})\) of \(\lambda_c\) on the compact patches where \(\lambda\) can be near \(\lambda_c\) and the test can meet the orbit. For clarity, if \(\lambda>Cq\) use the forbidden estimate instead. If \(\lambda\le Cq\) and \(\lambda\ge\lambda_c/2\), then \(R\) is confined to a fixed compact set. The crude errors are
\[
 O(L_h h^{1-\nu+14/25})\quad\text{and}\quad
 O(L_h h^{1-\nu+7/25})\quad\text{respectively}.
\]
After \(R^{-1/2}\) these have minimum exponents \(1.28\) and \(1.27\). The second estimate includes any classically empty channels at that end. For all other meeting channels the assumptions of (16) hold.

The weighted sawtooth in (16) costs \(O(h^{4/3}q)\) before \(R^{-1/2}\), by §6 and summation by parts. Indeed \(\lambda T_f(0,\lambda)/T(0,\lambda)\) has supremum plus variation \(O(q)\) on \(0<\lambda\le Cq\), by (8), \(\sup(1/T)+\operatorname{Var}(1/T)\lesssim q^3\) there for small \(q\), and \(\tau q^3\lesssim1\). The near-tie indicator has the same count bound \(O(h^{-2/3})\) and gives the same estimate even without cancellation.

The mass and numerator errors in (16), summed with \(2h^2\lambda\), are at most a log power times
\[
 h^{1-\nu}q^2\big[(h/q)^{1/3}+
                  (h^{1-\nu}/q)^{1/2}\big]
\]
plus on compact patches \(C h^{1-\nu}(h^{1/3}+h^{(1-\nu)/2})\). Here use the elementary integral bounds for \(\lambda^{-1/3}\), \(D_0^{-1/3}\) and \(D_0^{-1/2}\) with the stated endpoint exclusions. The \(h^{1/2}\) error contributes \(O(h^{3/2}q^2)\). Since \(q/\sqrt R\le1\), all terms meet (22).

For \(h^{9/5}\le R<h^{27/50}\) or \(h^{-3/25}<R\lesssim h^{-19/50}\), use (5), giving \(C h q^2/\sqrt R\) after the weight. In the inner range this is \(Ch\sqrt R\), in the outer range \(Ch R^{-5/2}\). Below \(h^{9/5}\) the kinetic bound gives normalized mass \(O(R^{6/5})\) on each annulus, hence weighted error \(O(R^{7/10})\). In particular even that sum has exponent \(1.26>1.25\).

Let \(R_*=h^{-19/50}\). Take a real smooth radial cutoff \(0\le f_*\le1\) equal to one up to \(R_*\), zero past \(2R_*\), varying on scale \(R_*\), and set \(D_*=f_*P f_*\) (this cutoff is unrelated to the midpoint integrand in §6). We obtain
\[
 h^3\operatorname{Tr}D_*<1,\qquad
 J(\rho_{D_*}-\sigma)=o(h^{5/2}),\qquad
 0\le h^3\operatorname{Tr}H(D_*-P)=o(h^{5/2}). \tag{23}
\]
For the mass, on the middle annuli (22) loses at most \(h^{-3/50}\) without the weight. Outside them the unweighted errors are \(O(hR)\) inside and \(O(hR^{-2})\) outside, together with the tiny core. All are smaller after summation than the omitted classical mass \(\gtrsim R_*^{-3}=h^{57/50}\). For the Coulomb assertion, for a radial signed density \(d\),
\[
 2J(d)=\int_0^\infty\left|\int_{|x|\le s}d\right|^2 ds/s^2 .
\]
An annulus of inner radius comparable to \(R\) with all partial charges bounded by \(B\) thus costs at most \(CB/\sqrt R\) in the square root norm. Apply the triangle inequality, using \(f_*^2\) times interval indicators and adding the omitted classical tail \(O(R_*^{-7/2})\). The sum is \(o(h^{5/4})\).

For the last assertion in (23), the cutoff identity gives the lost negative energy plus \(h^2\int|\nabla f_*|^2\rho_P\). Bound the lost energy using a larger exterior cutoff equal to one beyond \(R_*\) and zero before \(R_*/2\). The same identity and nonnegative kinetic energy bound it by \(\int_{r>R_*/2} V\rho_P\) plus a cutoff error on the transition annulus. To avoid any assumption about the far exterior mass, on \(R_*/2<r<h^{-4/5}\) use (5), and beyond use bounded total normalized mass and \(\sup V=O(h^{16/5})\). The bound is \(O(R_*^{-7}+h^{16/5}+h^2R_*^{-5})=o(h^{5/2})\). This proves (23) without an assumption on the sign of the original rank discrepancy.


## 8. Exchange and the neutral upper bound

For a projection or contraction \(D\) write
\[
 X_h(D)=\frac{h^4}{2}\iint\frac{|D(x,y)|^2}{|x-y|}\,dx\,dy .
\]
We show \(X_h(P)=X_0+o(h^{1/2})\) and the same for \(D_*\). On \(h\lesssim R\lesssim h^{-4/15}\) set \(y=x+hu/k\). For \(|u|\le B=\epsilon^{-1/2}\) the normalized kernel \((h/k)^3 P(x,y)\) equals
\[
 K_x(u)=(2\pi)^{-3}\int_{|\xi|<p(x)/k} e^{i u\cdot\xi}\,d\xi
 \quad\text{up to }O(\epsilon).
\]
This follows from §2.2, since the change in the momentum radius is \(O(\epsilon |u|)\) and the radius derivative of the ball transform is \(O((1+|u|)^{-1})\). We have \(|K_x|\lesssim(1+|u|)^{-2}\). The error in the squared integral with weight \(1/|u|\) up to \(B\) is \(O(\epsilon \log(2+B)+\epsilon^2 B^2)\). For the unweighted integral it is \(O(\epsilon B+\epsilon^2 B^3)\). By \(P^2=P\), (5) and Plancherel the full unweighted integrals differ by \(O(\epsilon)\). Hence the weighted tails together are \(O(B^{-2}+\epsilon+\epsilon^2B^2)\). This last use of the projector identity avoids any long-distance kernel expansion. For \(D_*\) the inner integral is unchanged in this region and the tail only decreases relative to \(P\). The integrated error is \(O(\sum_R R^3 k^4\epsilon L_h)=O(h L_h)\).

Here and in §9 the following elementary local estimate is useful. Write \(\mathcal M\) for the centered Hardy–Littlewood maximal operator. In a region with \(x\) restricted to a set \(U\), and \(y\) at distances \(<|x|/2\), the exchange contribution is bounded by
\(C\int_{U'} \rho_P^{4/3}\) where \(U'\) is the corresponding fixed enlargement. Indeed at fixed \(x\) split at distance \(a\). Use \(|P(x,y)|^2\le P(x,x)P(y,y)\) and \(\int|P(x,y)|^2dy=P(x,x)\). The normalized bound is
\(C\rho_P(x)(h^{-2}a^2\mathcal M(1_{U'}\rho_P)(x)+h/a)\).
Optimize and apply the maximal inequality. The complementary distant pairs cost \(O(h\int\rho_P/r)=O(h)\). For \(r\lesssim h\) the local cost is \(O(h^{3/5})\) by Hölder and the kinetic bound. For \(r\gtrsim h^{-4/15}\), the cutoff kinetic identity gives
\[
 h^3\operatorname{Tr}(-h^2\Delta)\, fP f
 \le \int V f^2\rho_P+h^2\int|\nabla f|^2\rho_P=O(h^{16/15})
\]
for a cutoff to a slightly enlarged exterior. Hence the exterior \(4/3\) integral is \(O(h^{8/15})\) by interpolation with bounded mass. The classical tails satisfy the required estimate directly. Finally the homogeneous integral is \(p(x)^4/(8\pi^3)\), by the Fourier transform \(4\pi/|\xi|^2\) and the overlap volume \(\pi(4p+s)(2p-s)^2/12\) of momentum balls a distance \(0\le s\le2p\) apart, with the factor \(1/2\) in \(X_h\). This proves the exchange claim.

For a contraction of trace at most \(Z\) the Hartree–Fock expression is a variational upper bound on the neutral energy. In the finite-rank case needed here, round occupations by moving two fractional occupations oppositely to an endpoint, randomly preserving their means. The product for that pair decreases in expectation, all others are unchanged. Include one dummy fraction to reach an integer if necessary, then discard the dummy. The pair coefficients (direct minus exchange) are nonnegative by antisymmetry. This gives a mixture of determinants of at most \(Z\) particles, and missing particles can be placed arbitrarily far away at arbitrarily small cost by first approximating the orbitals by compactly supported ones. Consequently (23) and completing the direct square give
\[
 h^7 E(Z)\le h^3\operatorname{Tr}HD_*-J(\sigma)
    +J(\rho_{D_*}-\sigma)-h^2 X_h(D_*)
 =h^3\operatorname{Tr}HP-J(\sigma)-h^2 X_0+o(h^{5/2}). \tag{24}
\]

## 9. Interacting lower bound at the fixed TF field

Let \(\Psi\) be a normalized ground state or a minimizing state within \(o(h^{5/2})\) in normalized units, with one-body matrix \(\gamma\). Set \(Q=1-P\) in this section, \(D_p=Q\gamma Q,\ D_b=P(1-\gamma)P\). The kinetic energy in normalized units is bounded since the nuclear integral over the unit ball is bounded by a constant times the \(3/5\) power of kinetic energy by Hölder and Lieb–Thirring, and outside by the mass. The interaction is positive. The Lieb–Oxford inequality, \(\int\rho_\gamma^{4/3}=O(1)\) and (24) imply
\[
 h^3\operatorname{Tr}|H|(D_p+D_b)=h^3\operatorname{Tr}H(\gamma-P)\le Ch^2 . \tag{25}
\]
Indeed the direct completion also gives \(+J(\rho_\gamma-\sigma)\), which can be dropped. We use no sharper initial excitation estimate.

For the proof put \(n_0=h^{-3}\sigma\), \(W_N=\sum_{i<j}|x_i-x_j|^{-1}\) in scaled coordinates, and define the interaction relative to the TF background by
\[
 I=\langle W_N\rangle-\int (|\cdot|^{-1}*n_0)(x)\gamma(x,x)\,dx+J(n_0).
\]
The exact normalized energy is \(h^3\operatorname{Tr}H\gamma-J(\sigma)+h^6 I\). It suffices to show
\[
 h^4 I\ge -X_h(P)-o(h^{1/2}). \tag{26}
\]

### 9.1 A local inequality

For a ball of center \(z\) and radius \(a\) let \(\chi\) denote its indicator as a multiplier. Write \(N_\chi=d\Gamma(\chi)\) for its number operator, \(g=\operatorname{Tr}\chi\gamma,\ g_0=\int\chi n_0\). By the ball decomposition of \(1/|x-y|\) (integrate the overlap volume over \(da/a^5\)), \(2I\) is a fixed positive constant times the integral with measure \(dz\,da/a^5\) of
\[
 F=\operatorname{Var}_\Psi N_\chi+(g-g_0)^2-g .
\]
With the same constant, \(2X_h(P)\) is the integral of \(h^4\operatorname{Tr}(\chi P\chi P)\). Two elementary lower bounds give \(F\ge-\min(g,2gg_0)\), since \(N_\chi(N_\chi-1)\ge0\).

Let \(B=P\chi Q,\ b=d\Gamma(B),\ v=\operatorname{Tr}BB^*,\
 u=\|b\Psi\|,\ U=\|\chi(\gamma-P)\chi\|_1\), with trace norm. Then
\[
 F\ge-\operatorname{Tr}(\chi P\chi P)
    -C\left[U+\operatorname{Tr}\chi(D_p+D_b)+\sqrt v\,u\right]. \tag{27}
\]
To prove it use \(Y=b-b^*\), and expand the nonnegative square of \((N_\chi-g+Y)\Psi\). This gives
\(\operatorname{Var} N_\chi\ge\langle[Y,N_\chi]\rangle-\|Y\Psi\|^2\).
The commutator in the reference projection has trace \(2v\).
Its one-body matrix is \([B-B^*,\chi]=P\chi+\chi P-2\chi P\chi\), since \(B-B^*=[P,\chi]\). In taking its trace against \(\gamma-P\), the last term is bounded by \(2U\), and
\(2\operatorname{Re}\operatorname{Tr}(\gamma-P)P\chi
=\operatorname{Tr}(\gamma-P)\chi-\operatorname{Tr}\chi(D_p+D_b)\)
by block expansion. Also \(\|b^*\Psi\|^2-u^2=\operatorname{Tr}\gamma[B,B^*]\le v\).
Thus \(\|Y\Psi\|^2\le v+4\sqrt v\,u+4u^2\). For \(u\le\sqrt v\) absorb the last term, and for \(u>\sqrt v\) use the trivial variance bound zero in place of the entire lower estimate for the variance. Subtract \(g\) and use \(v=\operatorname{Tr}\chi P-\operatorname{Tr}\chi P\chi P\). In the trivial branch \(|g-\operatorname{Tr}\chi P|\le U\). This proves (27).

### 9.2 Spectral grouping

For centers \(|z|\asymp R\), \(a\le cR\), \(h\le R\le h^{-4/15}\), let an overbar mean integration in those centers divided by \(R^3\). Put
\[
 l=ak/h,\quad n=l^3,\qquad \eta=h/(k\sqrt m),\quad
 d=\epsilon+\eta .
\]
Here \(d=o(1)\) uniformly, since \(\eta=hR^{-1/4}\) inside 1 and \(hR^{7/2}\) outside. We claim
\[
 v\le C n,\quad
 \overline{\operatorname{Tr}\chi(D_p+D_b)}\le C n d,\qquad
 \overline U+\overline u\le C L_h n d . \tag{28}
\]
For any positive trace class matrix the averaged local trace is at most \(C(a/R)^3\) times its global trace. By (25) the part of either excitation matrix compressed to \(|H|\ge s k^2\) therefore costs at most \(C n\eta^2/s\) on average. Compression to \(|H|\le s k^2\) costs \(C n(s+\epsilon)\) by (5) and Pauli. Use \(s=d\), bounding the positive matrix by twice the sum of the two compressions. This proves the diagonal bound. Also \(v\le\operatorname{Tr}\chi P\le Cn\).

For clarity we give both estimates on a mixed block. Let \(P_i\le P,\ Q_j\le Q\) be spectral subprojections, and put \(p_i=\operatorname{Tr}\chi P_i,\ q_j=\operatorname{Tr}\chi Q_j,\ b_i=\operatorname{Tr}\chi P_i D_b P_i,\ a_j=\operatorname{Tr}\chi Q_j D_p Q_j\). Each of
\[
 \|\chi P_i\gamma Q_j\chi\|_1,\qquad
 \|d\Gamma(P_i\chi Q_j)\Psi\|
\]
is bounded by either \(\sqrt{p_i a_j}\) or \(\sqrt{q_j b_i}\), using a bound only when its factors are finite. For the first bound, factor the positive matrix \(\gamma\) through its square root and use Hilbert–Schmidt Cauchy–Schwarz. For the second choice use \(1-\gamma\) instead. For the many-body norm insert an orthonormal basis of the ball between \(P_i\) and \(Q_j\). In the resulting sum of creation times annihilation use the operator norm of each creation and Cauchy–Schwarz over the basis. Alternatively anticommute first, using \(P_iQ_j=0\), and bound the annihilator by its operator norm. This proves the two choices, including by finite-basis limits. The full \(P\) has finite rank, so the ball-basis sums also converge by projecting the finitely many occupied-side vectors.

Group the two sides by dyadic \(|H|/k^2\) between \(\epsilon\) and a fixed small constant in (5). When the larger scale is \(s\), take that side in its dyadic band, the other in all bands up to this size (break ties consistently). The narrower side has local trace at most \(Cns\). The other costs \(Cn\eta^2/s\) in averaged excitation. Thus each group costs \(Cn\eta\) by Jensen. The central pair costs \(Cn\epsilon\). For the unbounded positive tail use the first choice with all of \(P\). For the remaining deep negative part use the second with only the bounded positive window. Both cost \(Cn\eta\). Summing these groups and the diagonal estimate proves (28).

### 9.3 Integration

All the following costs include \(h^4\). For \(a\ge h^{1/3}\) use \(F\ge-g\), with cost \(O(h^{2/3})\) by the total mass. For \(a\ge c|z|\) the same bound costs \(O(h\int\rho_\gamma/r)=O(h)\), since a point in the ball satisfies \(r\le C a\). For the other balls \(r\asymp |z|\) and \(g_0\le C(ak/h)^3\). Using the minimum bound and integrating first for fixed particle position gives at most \(C\int k(r)\rho_\gamma\) on any enlarged excluded region, since \(h\int_0^\infty\min(1,(ak/h)^3)\,da/a^2=C k\). For \(|z|<h\) this costs \(O(h^{7/10})\) by Hölder with \(\rho_\gamma\in L^{5/3}\). For \(|z|>h^{-4/15}\) it costs \(O(h^{8/15})\) by mass. Dyadic endpoint changes by fixed factors are harmless.

On the remaining annuli for \(l<h^{1/3}\) the same integral with the upper limit restricted costs at most \(C h^{2/3}\int k\rho_\gamma=O(h^{2/3})\). For the rest apply (27)–(28), retaining the negative exchange term, which can be extended to all balls. The error on an annulus is at most
\[
 C m k L_h d \int_{h^{1/3}}^{k h^{-2/3}}
       (1+l^{3/2})\frac{dl}{l^2}
 \le C m k L_h d\,h^{-1/3}(1+\sqrt k),
\]
with an empty interval interpreted as zero. Here \(h^4 R^3 n\, da/a^5=mk\,dl/l^2\). The sum of \(mk d(1+\sqrt k)\) is \(O(h)\). Inside 1 the terms before the last factor are \(h R^{1/2}\) and \(h R^{3/4}\). Outside they are \(hR^{-4}\) and \(hR^{-3/2}\). All losses are \(o(h^{1/2})\). This proves (26), hence (1) using (24) and the variational principle for \(P\).

Combining (1) and (2) as in §1 completes the proposed proof. The density estimate and the intermediate annuli in (17) have the tightest margins.


## 10. Inputs, scope and comparison

The following are external inputs. No four-term expansion, small Coulomb discrepancy for the exact negative projector, or sub-shell correlation bound is assumed.

1. [The Scott conjecture for large Coulomb systems, §§1.4, 2.2–2.3](https://arxiv.org/pdf/2204.10081) gives the background for neutral TF theory and the established three-term expansion, in particular (1.15). The kinetic convention there is \(-\Delta/2\). Spatial dilation by 2 halves the entire energy to give the convention here at spin multiplicity one. See also [The mathematics of large atoms](https://www.numdam.org/item/JEDP_1995____A11_0.pdf) for the target oscillation. The known expansion is used only to identify coefficients. The usual CLR count, kinetic Lieb–Thirring and Lieb–Oxford inequalities, min-max principle, one-dimensional Sturm oscillation and the standard maximal inequality are used in their ordinary three- or one-dimensional settings as indicated.
2. [Aperiodicity of the Hamiltonian flow in the Thomas-Fermi potential](https://ems.press/journals/rmi/articles/5282), also stated explicitly as [Theorem 0.1 of Interval Arithmetic in Quantum Mechanics](https://empslocal.ex.ac.uk/people/staff/mrwatkin/zeta/seco4.pdf), supplies (4). Its interval computation is external. The elementary monotone first derivative estimate and Erdős–Turán inequality in §6 are standard exponential sum results.
3. For the interior spectral kernel we use [Pointwise Spectral Asymptotics out of the Diagonal near Boundary, Theorem 1.1, equations (1.2)–(1.3)](https://arxiv.org/pdf/2107.04807) in dimension three, with the local reduction in §2.2. We use standard smooth semiclassical functional calculus and the short-time Fourier integral parametrix. For the stationary phase method see [Universality for free fermions and the local Weyl law, §§2–3](https://arxiv.org/pdf/2109.02121). We use only interior compact-energy calculus, without applying a global confining-potential theorem to the Coulomb operator.
4. For comparison with the local coordinate constructed in §3.1 see [The Weber equation as a normal form, Propositions 2–3 and §3](https://arxiv.org/pdf/1510.05322). The external Airy facts used there are the recessive and oscillatory expansions including differentiated remainders and the indexing of zeros. See [DLMF §9.7](https://dlmf.nist.gov/9.7) and [§9.9](https://dlmf.nist.gov/9.9).
5. Useful comparisons are the older [radial trace preprint, section on the WKB eigenvalue sum theorem](https://web.ma.utexas.edu/mp_arc/e/93-310.amstex), the [radial density preprint](https://web.ma.utexas.edu/mp_arc/e/93-311.amstex), [Weyl sums and atomic energy oscillations](https://ems.press/journals/rmi/articles/5221) and [A number-theoretic estimate for the Thomas–Fermi density](https://empslocal.ex.ac.uk/people/staff/mrwatkin/zeta/seco3.pdf). In particular the last estimate concerns a modeled sawtooth correction. The passage from a localized layer of the spectral projector to its endpoint term in §§4 and 7 is needed to handle the actual charge. The trace argument uses energy separation and coefficient identification in place of estimating a singular global second coefficient channel by channel.
6. A related public [PC-7046 draft on particle–hole variance](https://github.com/iyau76/physics-commons-solutions/blob/e696d28754c5b07a4922f43d9d6b484665f48a80/PC-7046/papers/correlation.tex) also uses the smaller spectral band in an anticommutator estimate. Its reference is a self-consistent Hartree operator. Section 9 gives the needed weaker precision directly at the fixed TF field with the TF background in the square. Neither this draft nor any linked companion drafts are assumed as theorems. No priority is claimed for the band idea.

The proposed new result is the combined pointwise expansion. The parts most in need of independent analytic review are the uniform two-term angle estimate and weak mass estimates in §3.1, the shrinking-transition local calculus in §2.2 and its use in §5, and the two summations in §§6–7. The accompanying exact verifier checks finite algebra and power counting. It does not establish the asymptotic estimates or certify the cited theorems.

