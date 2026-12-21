# Review of PC-90385, submission #3464

**Verdict — Confirmed correct.** I find the local criterion, strict KL estimate, converse sequence and failure of the stronger endpoint estimate valid in the stated class. The one missing factor I found is in a line of the *cited* stationary estimates. The correct bound follows immediately from the preceding stationary equation, and I supply the derivation below. It does not change a conclusion of #3464.

I reviewed [the submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/3464) against [the original question, #3374](https://github.com/OpenRSI-Foundation/physics-commons/issues/3374), whose adoption as PC-90385 is recorded [here](https://github.com/OpenRSI-Foundation/physics-commons/issues/3374#issuecomment-7862747618). Line references without a filename point to [the combined proof at c6ca8022e5cd588a53388b73a3bb35b867a832a8](https://github.com/DelicateNorman/cooling-entropy-endpoint/blob/c6ca8022e5cd588a53388b73a3bb35b867a832a8/submission/proof.md). I checked that joining the 20 section files as specified by [render.py](https://github.com/DelicateNorman/cooling-entropy-endpoint/blob/c6ca8022e5cd588a53388b73a3bb35b867a832a8/render.py) reproduces that text. I used the mathematical text as the authority. The problem site returned its JavaScript shell, so I used the accepted issue's complete statement for the quantifiers.

For each sufficiently near-elastic **fixed** $`\alpha<1`$, define $\tau=\theta\lambda$, $`\beta=2/[c(2-c)]`$ and $n$ as in lines 42–50. The threshold is eventual domination by a positive constant times

```math
 w_*(x)=e^{\tau x}(1+x)^{-p_*},\qquad
 p_*=\beta-1+\frac{2n}{n-1}=\beta+1+\frac{2}{n-1}.
```

Within finite nonnegative nondecreasing weights, its failure allows $d[w]\to0$ and $P/D\to+\infty$. Sufficiency uses only eventual comparison, wherever the weighted variation is defined. These are statements about strictly positive radial probabilities with energy $3/2$ and individually compact smooth perturbations, evaluated at time zero. They give no common support radius, uniform neighborhood as $\alpha\uparrow1$, or global monotonicity claim.

## Primary sources and priority

I opened all seven references in [§20, lines 441–455](https://github.com/DelicateNorman/cooling-entropy-endpoint/blob/c6ca8022e5cd588a53388b73a3bb35b867a832a8/submission/proof.md#L441-L455), including the pinned mathematical files. I used the published profile theorems as mathematical inputs. The checks below address their hypotheses and conclusions and rederive the unpublished estimates used here.

1. [Zhang and Cui, proposal, revision abef400](https://github.com/DelicateNorman/granular-entropy-threshold/blob/abef4001a400eac55af997c0e701620991ce6ec5/proof.md#L27-L172). Lines 27–52 fix the rate, drift and KL sign. Lines 56–85 give the split law, root and limit. Lines 89–116 use one-sided control on $-\log F$ at a liminf sequence and two independent core moments. In lines 120–141 the pedestal supplies a lower logarithm except on an angular set shrinking with the shell width. The split fractions have no atom at one. Choose the width before taking the radius large. Lines 147–172 count the two placements once, control background loss by the strict exponential margin and integrate by parts on the dilated shell. This gives the obstruction strictly below the root. The present converse can also be verified directly without that obstruction.
2. [Titov, #3452](https://github.com/OpenRSI-Foundation/physics-commons/issues/3452), revision 943fbc79a3071317d084c03a9c43dac3fa23ebcb. I checked [the main argument](https://github.com/DTitovAI/physics-commons-research/blob/943fbc79a3071317d084c03a9c43dac3fa23ebcb/pc-90385-cooling-entropy-threshold/proof.md), [the tails](https://github.com/DTitovAI/physics-commons-research/blob/943fbc79a3071317d084c03a9c43dac3fa23ebcb/pc-90385-cooling-entropy-threshold/tails.md) and [the quadratic form](https://github.com/DTitovAI/physics-commons-research/blob/943fbc79a3071317d084c03a9c43dac3fa23ebcb/pc-90385-cooling-entropy-threshold/coercivity.md). The main proof, lines 7–19 and 73–114, establishes the infimum and explicitly leaves equality open. Its $u_0$ must lie strictly above $\theta$ and below $s$. That step cannot be reused at equality.
3. [Mischler and Mouhot, Part II, Theorem 1.1, p. 8](https://arxiv.org/pdf/math/0607536#page=8). This supplies a smooth radial profile with zero momentum, prescribed mass and two-sided exponential bounds. It supplies neither the exact slope nor the polynomial equivalent. Positivity follows from the lower bound.
4. [Mischler and Mouhot, physical cross-section, pp. 3–4](https://arxiv.org/pdf/math/0701449#page=3) and [Theorem 1.1(i)–(ii), p. 10](https://arxiv.org/pdf/math/0701449#page=10). In (1.3)–(1.7) the physical scattering density is constant in dimension three. Dividing by its integral rescales collision and dilation together. Symmetrizing the one-label weak formula produces the factor $1/2$. For $G_l(v)=l^3G(lv)$ the energy divides by $l^2$ and the dilation coefficient by $l$, by homogeneity of the rate. Use $l^2=2E(G)/3$ at mass one. The family for (1.21) tends to a nondegenerate Maxwellian in arbitrarily high fixed $W^{k,1}$ and an exponentially weighted $L^1$. Thus $l$ has a positive finite limit. Sobolev embedding and dilation give local $C^1$ and every polynomially weighted $L^1$ convergence to $\pi^{-3/2}e^{-|v|^2}$. Uniqueness at positive dilation transfers to fixed energy for $`\alpha<1`$. Only the limiting Maxwellian and convergence are used at elasticity.
5. [Trizac, Barrat and Ernst, (22), (25)–(29), p. 5](https://arxiv.org/pdf/0706.4275#page=5). Use dimension 3, $\nu=\sigma=\theta_{\rm friction}=1$, $q=1-c$. Their stretched exponential power is 1, and (26) gives volume power $-1+2q^2/(1-q^2)=2/d-3$. Their friction parameter is unrelated to the split root. The speed Jacobian adds two. This prediction predates #3464.
6. [Ernst, Trizac and Barrat, (3.16)–(3.18), p. 7](https://arxiv.org/pdf/cond-mat/0610159#page=7) and [Appendix B, pp. 17–18](https://arxiv.org/pdf/cond-mat/0610159#page=17). The calculation starts with a tail form and approximates the bulk by a mass at zero. For $\sigma=1$ its correction coefficient is $`(D_{\rm space}-1)/[\beta_{\rm paper} b_{\rm paper}(1-q^2)]`$. With unit stretched power and slope $\lambda$ this agrees with $2/(\lambda d)$ here. The actual stationary partner and relative error in lines 69–84 require a separate argument.
7. [Zhang and Cui, #3461](https://github.com/OpenRSI-Foundation/physics-commons/issues/3461). The displayed corrected derivative there is right. For the claimed supercritical strengthening, assume $`P>-\eta H`$ along a contradicting sequence with $`\eta<\min(2\rho,1-q)`$. The preliminary bound still forces $H\to0$. Titov's last estimate gives $`\limsup P/H\le-2\rho D_*-(1-q)(1-D_*)\le-\min(2\rho,1-q)`$, a contradiction. This requires the strict split margin.

**Duplicate check.** I searched open and closed Commons issues, including comments, for “PC-90385”, “90385”, “granular” with “entropy”, “nearly elastic” and “tail weight”. I read the matching issues and checked the discussions of #3374, #3452 and #3464. The four relevant issues were filed on 19 December 2026 UTC in order #3374 (02:53), #3452 (08:20), #3461 (08:36), #3464 (08:46). The answer to the original limit is already in #3452. The new mathematical content here is the fixed-inelasticity tail equivalent with error, attainment, the monotone-weight criterion and the endpoint distinction between $D$ and $H$. The submission credits the earlier solution.

I also searched the web and arXiv literature for the issue identifier, title phrases, homogeneous cooling, entropy monotonicity, inelastic hard-sphere tails and the algebraic prefactor. [Megías and Santos, (6)–(10)](https://arxiv.org/pdf/2010.03357#page=3) use the instantaneous thermal scale. [Their §3.3.2](https://arxiv.org/pdf/2010.03357#page=13) and [the related molecular-dynamics study](https://arxiv.org/pdf/2011.12792) report evidence from selected data. I checked both [García de Soria et al., (11)–(14), (30)](https://arxiv.org/pdf/1508.06838#page=3) and the published version (IDUS Seville repository, §IV, pp. 10–11). The latter includes a heuristic minimizer argument assuming regularity and decay. Its unforced rescaled equation has prescribed dilation $B/2$. Neither this argument nor the attraction and separate Lyapunov functional in Mischler–Mouhot (iv)–(v) gives the endpoint result with the datum-dependent drift. I found no other matching solution. This search cannot establish absolute priority.

## Checks of the inherited estimates

The following line references are to the three files in [2]. They are important because the local estimate uses compactness in two different weighted spaces.

**Tails, lines 3–21.** Jensen's inequality and centering bound $\nu$ between $x$ and $\sqrt{x^2+3/2}$. Positivity on bounded sets and profile convergence give $\nu\asymp1+x$. Since $1-2Z^2$ is uniform on $[-1,1]$, the scattering sphere has center $C=(1-c/2)v+(c/2)w'$ and radius $c|v-w'|/2$. A uniform cosine gives density $y/(c|C|)$ after multiplying by the rate. Averaging $1/|C|$ over the relative cosine gives the reciprocal of $\max((1-c/2)x,ct/2)$. Hence $`K\le C_0y/(x+t)\le C_0`$. With signed normal projections $A,B$, the first squared output is

```math
 x^2-A^2+((1-c)A+cB)^2
 =x^2+\frac{c}{2-c}B^2-d\left(A-\frac{1-c}{2-c}B\right)^2.
```

Reversing the normal gives rate weight $2|A-B|$ against uniform projections. Both the asymmetric support bound and the translated square follow.

**Tails, lines 24–39, exact correction.** [Line 31](https://github.com/DTitovAI/physics-commons-research/blob/943fbc79a3071317d084c03a9c43dac3fa23ebcb/pc-90385-cooling-entropy-threshold/tails.md#L31) writes $-\nu/\zeta$ on the right. For the stated conclusion insert the missing $1/x$. Indeed

```math
 (\log(x^3F))'=\frac{(xm)'}{xm}
 =\frac{b/m-\nu}{\zeta x}\ge-\frac{\nu}{\zeta x}.
```

The printed weaker estimate alone on $x\ge1$ would give a quadratic exponent. The corrected one has right side $-1/\zeta+O(x^{-2})$. Integration yields $F(x)\gtrsim x^{-3}e^{-x/\zeta}$ and a lower comparison on forward unit intervals. These intervals on a separated liminf sequence identify the Laplace abscissa with the liminf, since smaller exponents are integrable and any larger one gives unbounded interval contributions.

If the abscissa were smaller than $1/\zeta$, take $z$ between it and $\min(1/\zeta,\lambda/\sqrt\kappa)$. Testing stationarity with the truncated exponential gives line 35 by $`p_n'\le p_n`$ and $\nu\ge x$. Integrating $K$ up to $x+\sqrt\kappa t$ and using $`p_{n+1}(a+b)\le p_{n+1}(a)e^b`$ gives line 37. The coefficient of $\int xp_n m$ contributed by the top Taylor term is $O(1/(n+1))$. Absorb it, split at $2C+1$ in $`\int xp_n m\le C\int p_n m`$, and pass by monotone convergence. This contradicts the abscissa. As $z\uparrow1/\zeta$, the same full exponential estimate bounds $M'/M$ by $C/(\lambda-z)$. Taking $z=\lambda-1/x$ and using the unit intervals gives the polynomial upper factor for $F$. The asymmetric support gives the corresponding bound on $b$. No constant from this argument is needed uniformly at elasticity.

**Main proof, lines 122–129.** For $y/2\le x\le y$ integrate the corrected derivative backwards, using $y/x\le2$ for the speed ratio. At fixed $`\kappa<1`$ the width at most $\sqrt\kappa t$ against $e^{\lambda\sqrt\kappa t}m(t)$ is integrable. Below $y/2$ the sum $x+t$ exceeds $y$ by a fixed fraction. Above $y$ bounded $K$ costs $C A(y)$ where $A(y)=\int_y^\infty m$. Thus $b\le C(m+A)$. Splitting $\int_y^\infty A$ at $y+C'\log(2+y)$ makes the far piece $O(A(y))$ by the polynomial bounds, including the lower bound on $[y,y+1]$. Integrating stationarity at power zero yields $yA(y)\le C(1+\log(2+y))A(y)+\zeta ym(y)$. Absorption gives $A\lesssim m$, then $b/m=O(1)$ and $|j|/m=O(1+y)$. This proof precedes and justifies the sharper tail expansion.

**Tails, lines 41–61.** Write $b_0\in(0,1)$ for Titov's tail ratio parameter to distinguish it from the present $\beta$. For $T(R)=\int_R^\infty x^{p+1}m$, the integrated loss is $L=G+p\zeta\int_R^\infty x^pm-\zeta T'$. The boundary sign follows from $T'=-R^{p+1}m(R)$. At the first upward contact $T(R)=\epsilon T(b_0R)$, $`T'(R)\ge\epsilon b_0T'(b_0R)`$, so $`-\zeta T'(R)\le\epsilon b_0L(b_0R)\le(b_0+O(R^{-2}))T(R)`$. The integral drift is $O(p\zeta/R)T(R)$. Consequently $G(R)\ge(1-b_0-o(1))T(R)$. The initial closed interval $`[R_0,R_0/l]`$ is controlled by weighted convergence to the Gaussian for fixed parameters. Its positive denominator has a positive minimum there.

**Tails, lines 63–76.** For maximum input $M\ge R$ and smaller input $u\le\eta M$, integration of $C_0y^p$ up to $M\sqrt{1+\eta^2}$ gives $2C_0(1+\eta^2)^{(p+1)/2}/(p+1)$ times $T(R)$. For $`u>\eta M`$ the partner tail contributes $O_p((\eta R)^{-2})$ by energy. In the strip $`(1-\delta)R\le M<R`$, small $u$ permits at most $\eta^2M$ length above $R$. Since $\delta=\eta^2=k\epsilon$ and $1-\delta\ge b_0$, the contribution is $O_p(k)T(R)$. Other contributing pairs lie in $[lR,R]^2$ for $l=\eta/2$ by the energy bound. For $lR\le z\le R$ first contact implies $T(z)\le\epsilon T(b_0 z)$. Subtract $T(z)$ on the right at cost $1/(1-\epsilon)$, and use $x^p\le z^p$ on $[b_0z,z]$. This gives (6) for $d\rho=xm(x)dx$ without a factor $l^{-p}$. At lower thresholds use the whole restricted mass, at higher ones zero. Layer cake gives the claimed integration order.

**Tails, lines 78–94.** In the translated normal variable the domain contains $[-1/2,1/2]$ and is contained in $[-2,2]$ once $`\gamma/(b_0 l)<1/2`$. On symmetric intervals pairing signs replaces the absolute value by the maximum of $x|Z|$ and $(1-\gamma)t|Y|$. Rescaling by $1/2$ or $2$ changes the length and maximum by at most a factor two each, and the event changes in the favorable direction. Thus $`D_S/4\le K_S\le4D_S`$. The surrogate is increasing in each speed since $1-dX^2\ge0$. On its support at threshold $R$, $xt\ge lR^2/\sqrt2$. Changing to $\rho$ costs only one $1/l$. Applying (6) twice and using $`D_R(x/b_0,t/b_0)=D_{b_0R}(x,t)/b_0`$ gives $`C_{b_0,p}\epsilon^2G(b_0R)/l`$. Compare the kernels on the two original squares. Since $G\le L$, this is $`O_{b_0,p}(\epsilon/l)T(R)`$. Choose $p$ large, $k$ small, then $\epsilon$ small, $R_0$ large, and finally $\alpha$ sufficiently near one. The contact is impossible. Bounding $U(R)$ by $R^{-p}T(R)$ and $U(b_0R)$ below by $`R^{-p}[T(b_0R)-T(R)]`$ transfers the joint comparison. For fixed inelasticity use the exponential bounds directly.

**Coercivity, lines 16–33.** The rate-weighted two-output measure has marginals $2a$ and $2b$. Restricted Cauchy–Schwarz uses the geometric mean of their relative bounds. For $`x>R`$, the high-partner portion vanishes by moments. The nearly uncut outputs cost $O(\sqrt{\delta+\eta^2})$ by their interval length and $K\le C$. Outputs below fixed $Y$ cost $O(\sqrt{Y/R})$. In the remaining range let $d_3=1/(1-\delta)$ and $`1<d_1<d_2<d_3`$. Partners below 1 have uniformly positive mass. For $`x\in[d_1y,d_2y]`$ their first sphere covers $y$ in its interior uniformly for large $y$, since $`1/d_2>1-c`$. The restricted output ratio is at most

```math
 C\,U(d_3y)/[U(d_1y)-U(d_2y)]\longrightarrow0 .
```

The joint comparison applies twice. Bounded inputs and very large outputs force large partners. On compact rectangles $m(x)\asymp x^2$ and $b(y)\asymp y^2$, by stationarity near zero and positivity away from it. The partner integral is at most $`Cy\int m(t)/t\,dt`$. After normalization the kernel is $O(x)$, square integrable also at zero. The sphere endpoints are null in $y$, and the ends of the partner integral vanish uniformly. Dominated convergence on rectangles and removal of tails give compactness and norm convergence in the indicated coordinates.

**Coercivity, lines 35–50.** The multipliers for changing to $W$ converge strongly with their adjoints, sufficient on either side of a compact limit by finite-rank approximation. The loss kernel converges in Hilbert–Schmidt norm by $D_1\le x+t$ and the moments. The functional $Z/\zeta$ is bounded using moments through order six and a positive mean cubed relative speed. Its other factor has squared dual norm $\int(b-a)^2/W\le\int|b-a|\to0$ by tightness and local convergence. The two moment constraints converge strongly in dual coordinates.

For unit vectors in those coordinates, weak loss of norm costs $`(1-\|g_1\|_{W_1}^2)/2`$. At elasticity, pre/post exchange and label symmetry give $-\tfrac14$ times the rate-weighted square of the change in the pair sum of $g_1$. Conditional on center and relative lengths, the incoming and outgoing first squared speeds are independent uniform draws on the same interval about $S/2$. The half-width approaches $S/2$ on sets of positive conditional measure when the center length approaches half the relative length. Their nested overlaps force $q(z)+q(S-z)$ constant a.e. for almost every $S$, with $q(z)=g_1(\sqrt z)$. Subtract the partial derivatives in $z,w$ in the resulting distributional identity on the open quadrant to get $q'(z)=q'(w)$. Thus $q$ is affine. The two constraints remove this mode by positive variance of squared speed. Equality is impossible with or without norm loss. This establishes the strict tangent constant required by (4).

## Line-by-line check of the submitted argument

### Model and stationary law

**1–27.** The local sign quantifier matches #3374. Eventual comparison suffices because the missing bounded-interval term for $`w_*`$ is at most $`C\|f-F\|_1\le C\sqrt{2D}`$. Equality in the power comparison includes a positive constant multiple. A further logarithmic divisor is eventually increasing as a weight and gives ratio tending to zero.

**29–50.** The normal cosine has density $2z$, so its mean square is $1/2$. Pair energy drops by $2c(1-c)(u\cdot e)^2$. After the weak half factor the loss is $(1-\alpha^2)|u|^3/8$ per incoming pair. Dilation adds $2\zeta_f(3/2)$, giving the stated $1/24$ and positive sign. The cold fractions have densities $2y/d$ on $[1-c,1]$ and $2y/c^2$ on $[0,c]$. Their sum of lengths exceeds one almost surely by noncollinearity. Hence $`\Phi(0)>0`$. Convexity, $\Phi(1)=0$ and left derivative 1 imply a unique interior crossing with negative derivative. In the common interior,

```math
 \Phi'(s)=1-\left(\frac{1-s^2}{d}+1-\frac{s^2}{c^2}\right),\qquad
 \Phi''(s)=2s(1/d+1/c^2).
```

At $c=1$, $3\Phi(s)=(1-s)(1-2s-2s^2)$. Continuity gives the claimed limit and separation from both cutoffs, then $n\to\sqrt3$ and $`p_*\to4+\sqrt3`$.

**52–65.** The speed Jacobian, first-label gain, partner interchange and $j=(xm)'$ give $b-a=\zeta j$ with no extra two. All three input bullets follow from the estimates above. In particular $j/m=3+xF'/F$ has a continuous extension at zero.

**67–78.** Stationarity gives $(\log m)'=(b/m-\nu)/(\zeta y)-1/y=-\lambda+O(1/y)$. Forward integration gives exponential domination with slope $\lambda/2$. In the backward strip the integrated $O(1/y)$ costs a bounded factor. The support gives both $y-x\le\kappa t^2/y$ and $y-x\le\sqrt\kappa t$. The former bounds the length, the latter the exponential. The remaining integral is finite because $`\sqrt\kappa<1`$. Below $y/2$, $x+t\ge y+(1/\sqrt\kappa-1)y/2$, so all polynomial factors are absorbed.

**80–86.** For $x\ge y$, either $x-y$ or $t$ above $\log^2 y$ costs $o(1/y)$. In the retained rectangle $v$ lies on the sphere, the minimum radius in speed is $`(1-c)x+O(t)<y`$ and the whole directional average applies. Since $`(1-c/2)x>ct/2`$, the kernel is exactly $\beta y/x$ a.e. For $z=x-y$ the integrated logarithmic error including $y/x$ is $O(z/y)$, uniformly small there. Integration gives $\beta\int_0^\infty e^{-\lambda z}dz+O(1/y)$. Reinsertion uses $\nu-y=O(1/y)$ and yields $(\log m)'=-\lambda+(\beta-1)/y+O(y^{-2})$. The log remainder has a finite limit with $O(1/y)$ error. Exponentiation gives (1) with a finite positive constant. No exchange of the high-speed and elastic limits occurs.

### Entropy decomposition and moving scale

**88–101.** The integrated drift is $-\zeta_f\int j(r-1)$ since $f\nabla\ell=F\nabla r$ and $r-1$ is compactly supported. Combine the stationary part with $b\ell-ar\ell$ using $b-a=\zeta j$. This gives $-a\phi-b\psi$ under the integral. Expanding the loss frequency leaves $-mN_h r\ell$ and retaining the drift variation gives (2). Differentiating the symmetric cubic moment doubles $1/24$ in $Z$.

**102–117.** Maximize $1-r+z\log r$ at $r=z$ for $`z>0`$ or take the supremum 1 at $z=0$. Since $\phi(z)/(z-1)^2$ extends continuously at 1 and 0, bounded clipping suffices even for deep holes. Expanding the two gains against $mr_0+e$ gives a nonnegative difference. Replacing $\ell$ by $\ell_+$, then using a full partner in both placements, adds only a nonnegative excess-excess term.

**119–138.** The two linear inputs use the correct source and target norms. Failure of every strict bound permits $`D>0`$, $\delta\to0$, $P\ge-o(1)D$. The weight dominates $e^{\tau x/2}$ eventually, giving all needed moments. With incident directions averaged in $K$, the integral over $y$ before the partner-speed average is $O((1+x+t)^2)$ by bounded $K$, support, $\int\log^+m_f\le1$, and the integrable logarithm at zero. Thus $G\lesssim1+x$ and $I=o(1)$. Bounded clipping gives $\int a g_0^2\lesssim\int\nu|h|=o(1)$. Conditional Cauchy–Schwarz controls the clipped gain by this quantity. The remaining terms are $o(1)+o(H)$ by $r\ell=\phi(r)+r-1$ and the moment bounds. Consequently $(1-o(1))H\le o(1)+o(D)$, proving $H\to0$. Inferring this directly from the distance would be unjustified for spikes.

**140–159.** Since $\phi(r)\ge\phi(r_0)$, $k\ge1/(1+x)$ and $\nu\asymp1+x$, $c_0D\le E(X)\le H$. Dominated convergence gives continuity for each datum. At $X_0=\log(1/H)/(2\tau)$ one has $B\ge2\tau X_0$, whereas $B\le\log(1/(c_0D))$ for all $X$. These give opposite signs in (5) for $X_0$ and sufficiently large $X$. No uniqueness is needed. The minimum defining $\Lambda$ tends to infinity, is $o(\log X)$ for $X\ge X_0$, and gives $\delta e^\Lambda\le\sqrt\delta$. Equation (5) now gives $B\sim\tau X$.

**160–173.** On the clipped interval $`g_0^2\lesssim\phi(r_0)`$. On $S$, $`(r-K_0)_+\lesssim\phi(r)`$ and the density defining $E$ dominates $ka\phi(r)$. For any polynomially bounded test $u$ and set $A$,

```math
 \int_A |u h|/\sqrt E\le C\left(\int_A u^2(m+m_f)\right)^{1/2}.
```

This follows by Cauchy–Schwarz from $|r-1|^2\lesssim(1+r)\phi(r)$. It gives uniform tail tightness and $\sigma=O(\sqrt E)$ via $D_1\le x+t$. It need not give $\sigma H=o(E)$. Reserving the full $\sigma H_S$ in (6) resolves that issue.

**175–186.** Divide the integrand by $`w_*`$ and take a supremum over $x=X+z$, $z\ge0$. The remaining factor $`(1+z)^{p_*+2}e^{-\tau z}`$ is bounded. Since $`X^{p_*+1}e^{-\tau X}=e^\Lambda E`$, the stated integral is $o(E)$. For $z\ge s_0X$ any fixed polynomial is absorbed by the extra exponential. Consequently the far part of $I$ is $o(E)$ and its permitted right side is nonnegative because $`E_S\le H_S`$.

### Uniform excess estimate

**188–198.** The integral of $D_E$ is one. In the specified output range $k$ is bounded below and $a\gtrsim e^{-\lambda y}$ for $y\ge1$. Factoring $\max(1,e^{\lambda y-B})$ out of the estimate for $r$ leaves a logarithm bounded by $`C_\gamma\sqrt{D_E}`$. Below 1 use the integrable reference logarithm. On compact speed intervals $m_f\to m$ in $L^1$, giving likelihood convergence in measure away from zero and hence on the interval. The integral of $\sqrt{m_f}$ over a set is at most the square root of its length. This proves uniform integrability of the positive log. Bounded $K$ and removal of large partners yield uniform $G\to0$ for bounded $x$.

**200–204.** Partners above $x^{1/4}$ cost $o(1)$ uniformly by the exponential moment. The retained output support is within $(1-\gamma/2)X$ for large $x,X$. The square-root error has integral $O(\sqrt x)$ over output length $O(x)$ before division by $\nu$. For the cold coupling write the outputs as the partner plus vectors of lengths $|u|U,|u|V$, with $\big||u|-x\big|\le t$. Each shift is at most $2t$. The relative rate is at most $1+x^{-3/4}$ after division by $\nu$. This proves (7). The infimum of $B/(\lambda x)$ on the lower range tends to $\theta/(1-\gamma)$.

**206–217.** Convexity with $\Psi(1)=0$ makes $\Psi(u)/(1-u)$ nonincreasing. Strict negativity of $\Phi$ between the roots permits the chosen $`q<1`$. Below $1-\epsilon$ the order- $x$ margin absorbs $O(x^{1/4}+\log x)$. Near one, integrating bounded split densities gives a quadratic positive part, also valid above one. The square in line 214 after multiplying by $O(x)$ costs at most $C\epsilon T_0+O(\log^2(2+x)/x+x^{-1/2})$, using $`T_0^2/x\le\lambda\epsilon T_0`$. Choosing $\epsilon$ small and using the compact argument yields the uniform vanishing additive error.

**219–227.** Entropy duality gives $`rT_0\le\phi(r)+e^{T_0}-1`$. The integral of the exponential error is $O(E\int_{B/\lambda}^\infty(2+x)^{\beta-M}dx)=o(E)$ for the specified $M$. The uniform error costs $o(E)$ since $k$ is bounded below on this incoming range. Then $qH_S$ fits (6) with $`\xi<(1-q)/2`$ for late data.

**229–243.** Below $\theta X/2$ the preceding small-output bounds cost $O(1+\sqrt X)$. On $[\theta X/2,3X]$, $a\asymp X^\beta e^{-\lambda y}$ implies $\phi(r)\lesssim e^L X^2D_E/k$. For $`l>L_++2`$, $\phi(e^l)\ge e^l l/2$. When $L\ge0$, $l\ge1+L$ supplies a divisor. When $`L<0`$, $e^L\le1/(1+|L|)$ supplies it.

**245–250.** Taking logarithms yields the three terms displayed. Integrating $\log^+(XD_E)$ costs at most $X$. After $y=Xv$, the singularities in the other two terms are bounded by translates of $\log^+(C/|v|)$ on a bounded interval. The bound is uniform in the centers, including when the two centers approach one another. This gives (8) without an extra $\log X$. Both the entropy factor $l$ and the integrated treatment of $1/k$ matter.

**252–257.** The part $`t>X`$ is exponentially small even with the polynomial error bound. For $t\le X$ the support lies below $3X$. Equation (8) costs $O(X)/\nu(x)=O(1)$ since $x\asymp X$. The two shifts cost at most $4\lambda t$. Multiplication by $1+t/x$ on both the shift error and the $O(x)$ ideal ramp needs only the first two partner moments. This proves (9).

**258–272.** Let $u=\tau x-C_X$ and $A=1/d+1/c^2$. Direct integration of the two linear speed densities yields the following exact identity in the common interior,

```math
 \lambda x\Psi(C_X/(\lambda x))-J
 =(n-1)u-2\log X+\frac{A u^2}{\lambda x}
 \left(\theta-\frac{u}{3\lambda x}\right).
```

Indeed $\Phi'''=2A$. Substitution of (5) gives $`u=\tau z+(p_*-\beta-1)\log X-\Lambda`$. The coefficient of $\log X$ is $`(n-1)(p_*-\beta-1)-2=0`$. The bounded cubic factor gives the uniform remainder in (10). Fix a smooth interval first, then shrink $\gamma$ to make the quadratic error at most $a_0|z|/4+o(1)$. This leaves a saving on the negative side and a controlled positive part.

**274–288.** For small $\gamma$ the leading part of $J$ is at least $`(\lambda(1-\gamma)-\tau)X>0`$. A small fixed $s$ makes $T\asymp X$. The $z_+$ term can absorb all positive-side linear growth. After subtracting $s(\Lambda+|z|)$ there is still a fixed positive multiple of each of $\Lambda,|z|$ available. Now $\sigma T=O(Xe^{-B/2})=o(1)$ and $kT\le C(1+|z|)$. A sufficiently small common $\xi$ works, with the bounded errors absorbed by $\Lambda$. The multiplier stays positive.

**290–302.** Multiplying entropy duality by $a$ gives the asserted bound for $\nu e T$. By (1), $ae^T\le CE e^{-s\Lambda-s|z|}$, integrable with total $o(E)$. Line 181 controls $\int\nu e z_+$. The difference $`E_S-\int_Ska\phi`$ here is bounded by a constant times $X^{\beta+1}e^{-\lambda(1-\gamma)X}=o(E)$ since $B\sim\tau X$. This establishes (6) on the middle range and closes all three ranges without bounding $H/E$.

### Weak limit and strict sign

**304–313.** The normalized clipped sequence is bounded in $L^2(a)$. On a fixed compact interval $k=1$ eventually, hence $\int e=O(E)$ there. Since $h=mg_0+e$, the polynomial tail estimate above gives convergence against continuous polynomial-growth tests. Both constraints pass. Such tests include $j/m$. On bounded squares, finite sums of product tests approximate $`D_1,D_3`$ uniformly. The signed variations divided by $\sqrt E$ have bounded total variation and uniformly vanishing polynomial tails. Therefore the product limits in lines 309–310 hold. The cubic-moment bilinear remainder is $O(E)$, multiplied by a drift pairing of size $O(\sqrt E)$.

**315–325.** Compactness turns the linear gain into strong convergence in $L^2(b)$. For the quadratic term, conditional Cauchy–Schwarz gives the squared bound in line 321, which is $O(E^2)$ since $x+t\lesssim \nu(x)\nu(t)$. This vanishes after normalizing by $E$. On each compact subinterval away from zero the bad sets have measure tending to zero. Testing the bounded normalized clipped sequence against any fixed $L^2$ function restricted to these sets proves that the removed part tends weakly to zero.

**327–337.** Taylor remainders on the good sets contribute $O(\epsilon)$ after normalization by $E$, by Cauchy–Schwarz and local comparability of the weights. The cross term converges by weak times strong convergence. Weak lower semicontinuity handles the negative square. On excluded sets the upper bound by $Cb(z-1)^2/E$ is uniformly integrable by strong convergence. The same bound controls both ends as $N\to\infty$. The order of limits stated in the proof is valid. Since $b\lesssim m\lesssim a$, $g\in L^2(W)$. The good sets avoid $S$, so $`D_*\le1-\omega`$.

**339–351.** The frequency term is $`-\int hN_h-\int m\phi N_h`$ with second term at most $\sigma H$. Equation (6) absorbs it on $S$. Off $S$, $`H-H_S=E-E_S`$. The resulting upper limit is at most

```math
 \mathcal B(g)+D_*-1+(1-\xi)\omega
 \le -2\rho D_*-\xi(1-D_*)\le-\min(2\rho,\xi).
```

Here $`0\le D_*\le1`$, $\xi\le1$ and $`\omega\le1-D_*`$. This contradicts $P/E\ge-o(1)$ even when $g=0$. Negating the original failure sequence gives some neighborhood and some $`\eta>0`$ for the bound by $D$.

### Converse and sharpness

**353–363.** Put $`a_R=w(R)/w_*(R)`$ along a subsequence tending to zero. With $`L_R=\min(R,a_R^{-1/2})`$ and the zero convention, $L_R\to\infty$ and $`L_Ra_R\le\sqrt{a_R}`$. The main mass $p$ decays faster than every inverse power. The floor has mass $O(p/R)$ and second moment $O(pR)$. The correction matrix has columns $(1,E_i)$ with nonzero determinant $`E_2-E_1`$, so both coefficients are $O(pR^2)$. Dividing the smooth speed changes by $4\pi x^2$ is legitimate since they vanish near zero. The only negative part lies on a compact set where the reference is bounded below.

**365–370.** On the core the quadratic entropy costs $O(p^2R^4)$. On the positive tail $\phi(1+s)\le s\log(1+s)$ and $\ell\le CR$, giving $D=O(pR)$. Monotonicity up to $R$ gives $`pw(R)=L_Ra_R(R/(1+R))^{p_*}=o(1)`$. The core weight is bounded separately. This handles a jump immediately to the right of $R$.

**372–387.** On the main bump, dividing its bounded shape times $p$ by $m(x)\gtrsim R^{\beta-1}e^{-\lambda x}$ gives the upper log in line 381, including near zeros of the shape. The output ramp starts at $C_R/\lambda=\theta R+O(\log R)$, inside the floor. For $y$ above this cutoff up to $R-1$, divide $p/R^2$ by $m(y)\lesssim R^{\beta-1}e^{-\lambda y}$ to get the lower log. Below the cutoff only the core can be negative, and its log is uniformly small.

**389–401.** For $t\le\sqrt R$, $`(R-3)^2+R<(R-1)^2`$ for large $R$. Both outputs are covered. Each speed changes by at most $4+2t$ from its cold value at $R$. The Lipschitz ramps times the rate, and the rate error times an $O(R)$ log, cost $O(R)$ after partner integration. Beyond $\sqrt R$ the exponential tail beats all necessary powers. Symmetry cancels the weak half factor. Subtracting the incident log from the sum of the two outgoing ramps leaves $\lambda R\Phi(C_R/(\lambda R))-2\log R$ up to bounded error per collision. Since $0\le\log L_R\le\log R$ eventually, the Taylor remainder is uniformly $O(\log^2 R/R)$. The coefficient identity

```math
 (n-1)(p_*-\beta+1)-2n
 =(n-1)(p_*-\beta-1)-2=0
```

leaves $+(n-1)\log L_R$ here, versus $-(n-1)\Lambda$ in the sufficient direction. A merely sublogarithmic error would not handle arbitrary slow divergence.

**403–415.** Subtracting the stationary weak equation gives the two drift terms with the signs displayed because $r-1-\ell=\psi(r)$. The floor costs $(p/R)O(R)O(R)=O(pR)$. A bounded core input with partner below $\theta R/4$ cannot reach $\theta R/3$ eventually. The small logs there give $O(p^2R^4)$ after integrating the rate. Above the cutoff exponential decay absorbs the accompanying powers. Quadratic collisions are bounded by $O((pR^2)^2R^2)$. The fixed drift costs $O(pR+p^2R^4)$ by $|j|/m\lesssim1+x$ and the respective linear and quadratic bounds on $\psi$. The cubic moment varies by $O(pR^3)$ and $\int|j(r-1)|=O(pR^2)$, so the variable drift costs $O(p^2R^5)$. All these bounds are $O(pR)$ or smaller.

**417–421.** The remaining lower bound divided by $pR$ tends to infinity. Strict positivity of KL for these nontrivial mass-preserving data and $D\le CpR$ prove the stated divergence. The construction does not require a common lower bound on the bad ratio on any interval.

**423–439.** The eventual ratio of exponential-polynomial weights gives precisely $`s>\theta`$ or $`s=\theta,\ p\le p_*`$. At $s=0$ use a nondecreasing polynomial majorant. Hence $s_{\rm loc}=\theta$ is attained and the required limit follows. For the second claim the mass $p_R=e^{-\tau R}R^{p-1}$ has weighted cost $O(1/R)$, with the same lower calculation now losing at most $O(\log R)$ per collision. On a positive-length part of the bump, $\ell\ge(\lambda-\tau)R-O(\log R)$, $\nu\ge R-4$ and $\phi(r)\gtrsim r\ell$, giving $H\gtrsim p_RR^2$. The proven local sign and the lower bound for $P$ squeeze $-P/H$ to zero. Thus there is no uniform positive constant multiplying $H$ even locally at these endpoint weights.

## Numerical review and reproducibility

The [guide](https://github.com/DelicateNorman/cooling-entropy-endpoint/blob/c6ca8022e5cd588a53388b73a3bb35b867a832a8/README.md) and [audit](https://github.com/DelicateNorman/cooling-entropy-endpoint/blob/c6ca8022e5cd588a53388b73a3bb35b867a832a8/audit.md) correctly limit both diagnostics to the angular calculation. There is no official problem checker. I replayed the pinned code in a disposable copy with assertions enabled, Python 3.14.7 here versus the authors' 3.12.3, python-flint 0.9.0 and mpmath 1.3.0. Both standard outputs agreed byte for byte with the pinned outputs. The original sources were left unchanged. See `verification_output.txt` for the raw output, exact mutation commands, tracebacks, exit codes and SHA-256 checks.

- [submission/check.py](https://github.com/DelicateNorman/cooling-entropy-endpoint/blob/c6ca8022e5cd588a53388b73a3bb35b867a832a8/submission/check.py), lines 6–30. The survivor integrals give both positive parts on the stated common interior. Strict endpoint signs and 320 rational bisections leave width $2^{-322}$ before the Arb hull. Lines 33–45 correctly convert the stationary power and count, including the elastic identities. Lines 46–72 use 450 bits, $R=2^{128}$ and $\lambda=7/3$. The test checks a finite shell residual, offsets of $\pm1/4$, and both signs of $\log\log R$. Lines 73–82 print the positive slow offset and run four laws.
- [audit.py](https://github.com/DelicateNorman/cooling-entropy-endpoint/blob/c6ca8022e5cd588a53388b73a3bb35b867a832a8/audit.py), lines 5–19. The two integration endpoints come from $\sqrt{1-dz^2}=t$ and $cz=t$, with impact density $2z$. Lines 20–38 use 110 decimal digits, $\lambda=\sqrt2$, $R=2^{104}$, two separate log densities and a finite-power root. The result passes the $10^{-24}$ tolerance. Lines 39–44 give 20 significant digits and five for the correction. I bounded the roots independently to verify those roundings.

**Independent method.** `verify_review.py` uses only the standard library. It integrates quadratics in the output speed by one exact Simpson panel per label, brackets $\theta$ by strict rational signs and recovers $n$ by an exact two-step centered derivative for a cubic. It then compares the derivative to the survivor count. Rational intervals use integer square roots and a positive atanh series for the logarithms with an explicit geometric remainder. The script checks the exact cubic transition identity at $z=-1000,0,1000$ and separately encloses the shell residual. The second diagnostic's finite-power correction is isolated by opposite signs and 40 bisections of $[-2\cdot10^{-29},0]$. Its derivative in the power is positive since the cut is below $\theta$ and the active count exceeds one. Each final bracket has width below $2\cdot10^{-41}$.

| $c$ | $\theta$ rounded | $n$ rounded | $`p_*`$ rounded | Upper bound on absolute shell residual | Finite power minus $`p_*`$ at $2^{104}$, rounded |
|---|---:|---:|---:|---:|---:|
| 0.95 | 0.325008460300 | 1.779568923854 | 5.570532960379 | 4.4761e−35 | −1.45549e−29 |
| 0.99 | 0.357457993355 | 1.741940422298 | 5.695834251394 | 5.2029e−35 | −1.77763e−29 |
| 0.9999 | 0.365938810574 | 1.732150796232 | 5.731677715759 | 5.4150e−35 | −1.87484e−29 |
| 1 | 0.366025403784 | 1.732050807569 | 5.732050807569 | 5.4172e−35 | −1.87587e−29 |

All 16 printed Arb intervals contain my enclosures. All 12 rounded quadrature values agree. In all four cases the slow-offset slope error is at most $1.2529\cdot10^{-35}$, below $10^{-30}$. Both quarter-power and both slow offsets have the specified signs and magnitudes above one. The three incorrect balances per law are separated from zero by more than one in the expected directions $(+,-,+)$. The angular sample $c=1$ tests the cold limit only. No numerical elasticity range for the analytic theorem follows from these samples.

**Controls.** Four freshly altered copies failed by assertion with exit 1. I changed the speed Jacobian, floor cost, active count, and quadrature floor power separately. In the independent script, nine individual mutations to the energy coefficient, support identity, Jacobian, count, floor, incoming power, output threshold, collision frequency power and offset sign each give exit 1. The normal run checks these rejections internally and exits 0. The optional pinned mode reads only the five listed files in a user-supplied copy and never executes them.

~~~sh
python3 -IB verify_review.py
python3 -IB verify_review.py --pinned-dir /path/to/clean/pinned-copy
python3 -IB verify_review.py --mutate moving-scale
~~~

The last command is an expected failure. No downloaded program, paper or dependency is required for the standalone run. Numerical controls test the finite identities. The analytic estimates above are what justify the profile and entropy assertions.

## Editorial notes

- The factor $1/x$ in Titov's tails line 31 is the only correction needed to reproduce the cited estimate. Adding the one-line derivative calculation at #3464 line 62 would make this dependency transparent.
- At line 138, “before averaging” is clearest if it specifies before integrating against $m_f(t)$, with incoming directions already averaged in $K$. The conditional sphere factor alone can be singular at a small center.
- In the submitted interval script, lines 61–63 negate an upper-tolerance test. An inconclusive ball could also fail that test. Direct signed lower bounds on the erroneous residuals would make the rejection claim self-contained. The independent enclosures establish those stronger bounds for all twelve cases.

VERDICT: Confirmed correct
