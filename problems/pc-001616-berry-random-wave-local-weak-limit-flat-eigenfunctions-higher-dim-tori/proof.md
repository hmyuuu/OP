# Fourth moments, large values and mass fluctuations for the three-dimensional shell

**PC-001616 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

The principal result is that every three-dimensional limit with growing shell size retains the full fourth moment. The analytic step is a bound on the fourth moment **above a threshold** from fluctuations of a ball average at a radius proportional to that threshold. A separate count of integral orthogonal frames gives sharper estimates on average and a four-dimensional result in §8. Section 9 treats joint laws of two observations in both dimensions.

## 1. Results and normalization

Write \(S_m=\{a\in\mathbb Z^3:|a|^2=m\}\), \(N=N_m=|S_m|\), \(r=\sqrt m\) and \(\omega_a=a/r\). When \(N>0\), let \(x\) be uniform on the unit three-torus and put
\[
 F_m(y)=N^{-1/2}\sum_{a\in S_m} e^{2\pi i a\cdot x} e^{i\omega_a\cdot y}.
\]
This is exactly the field of the question at \(x+y/(2\pi r)\). In the convention \(x+y/r\) replace \(y\) by \(2\pi y\) throughout. All randomness is from the base point. Write \(\sigma\) for probability area on \(S^2\). The target real Gaussian field \(G\) has covariance
\[
 C(u)=\int e^{i\omega\cdot u}d\sigma(\omega)=\sin |u|/|u|,\qquad C(0)=1.
\]
Write \(C_m\) for the same transform of the empirical probability measure \(\nu_m\) of the directions. The laws are stationary, have mean zero and have covariance \(C_m\). All fields satisfy \((\Delta+1)F=0\).

**Theorem 1 (large values and moments of actual limits).** For arbitrary complex \(|b_a|\le1\), put \(F_{m,b}\) equal to the above sum with each term multiplied by \(b_a\). Uniformly in the shell and the multipliers,
\[
 \Pr(|F_{m,b}(0)|>t)\ll_\epsilon t^{-5+\epsilon}\quad (t\ge1).
 \tag{1}
\]
Consequently, all local \(C^k\) norms on fixed compact balls are uniformly bounded in \(L^p\) for \(1\le p<5\). For the original fields, on **every** sequence with \(N_m\to\infty\), the laws are tight in \(C^\infty_{\rm loc}\). Every subsequential limit has **all joint moments through total degree four**, including arbitrary fixed derivatives and sites, equal to those of \(G\). Its one-point tail is \(O(t^{-5})\). Almost every translation-ergodic component separately has mean zero and covariance \(C\). These assertions apply on a set of density one in the requested indexing.

An arithmetic consequence, with repetitions and order counted, is
\[
 \sup_{v\in\mathbb Z^3}\#\{(a_1,\dots,a_j)\in S_m^j:\ \sum a_i=v\}
 \ll_{j,\epsilon} N^{j-5/2+\epsilon}\quad(j\ge5).
 \tag{2}
\]
In particular the exponents for five and six are \(5/2+\epsilon\) and \(7/2+\epsilon\).

**Theorem 2 (sharp average of the fourth-order error).** Let \(X_m\) count ordered zero sums of four shell points with no opposite pair. For \(R\to\infty\),
\[
 \sum_{1\le m\le R^2} X_m \asymp R^3(\log R)^3 .
 \tag{3}
\]
If the first two terms are required to sum to a vector of norm at most \(H\), the upper bound is \(O(HR^2\log^3(2R))\) for \(1\le H\le 2R\). In particular on a density-one set the error from Gaussian pairings evaluated with the **shell covariance** is \(O_\epsilon(N^{-1+\epsilon})\), uniformly in the four observation sites and in derivatives of any orders. This last rate does not include the replacement of \(C_m\) by \(C\).

**Theorem 3 (variance across growing windows).** There is a single density-one set of indices on which, for every \(\epsilon>0\),
\[
 \sup_{T\ge1}\frac1{|B_T|}\int_{B_T}|C_m(u)-C(u)|^2\,du
 \ll_\epsilon N^{-1+\epsilon}.
 \tag{4}
\]
Let \(w\) be a radial bounded probability density of bounded support on \(\mathbb R^3\), or a radial Gaussian, \(w_T(y)=T^{-3}w(y/T)\), and \(M_T(F)=\int w_T(y)F(y)^2\,dy\). Then on the same set,
\[
 \sup_{T\ge1}|\operatorname{Var} M_T(F_m)-\operatorname{Var} M_T(G)|
 \ll_{w,\epsilon} N^{-1+\epsilon}.
 \tag{5}
\]
In particular, for the uniform ball the equivalent is \(9/(4T^2)\) whenever \(T\to\infty\), \(T\le N^{1/2-\delta}\) for fixed \(\delta>0\). For the standard Gaussian window the reference variance is exactly \((1-e^{-4T^2})/(2T^2)\). The radius here is measured in the \(y\) coordinates. Formula (5) is an absolute bound even beyond this range of relative agreement.

### Relation to previous results and external inputs

* The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001616/), [Local Weak Limits of Laplace Eigenfunctions](https://arxiv.org/abs/1712.03431) and [Local limits of high energy eigenfunctions on integrable billiards](https://arxiv.org/abs/2502.01291) give the setting.
* We use [Spatial statistics for lattice points on the sphere I](https://arxiv.org/pdf/1606.05880), introduction and Theorem 1.1. For \(m\not\equiv0,4,7\bmod8\), \(N=m^{1/2+o(1)}\), the directions equidistribute, and for each \(0<s<2\) their ordered, distinct-point Riesz \(s\)-energy is \(O_s(N^2)\). Only the upper bound for this energy is needed. These are unconditional inputs. The lower bound on \(N\) can be ineffective.
* We use [Random waves on T³](https://arxiv.org/pdf/1708.07015), Theorem 1.6 and §2.1, for \(X_m\ll_\epsilon N^{7/4+\epsilon}\) and the uniform \(m^{o(1)}\) upper bound for points in any plane section of a reduced shell. These results already give pairings for the prelimit fourth moments. Weak convergence alone would give only a one-sided fourth-moment bound on a limit. Section 2 addresses this distinction.
* For comparison, [Additive energies on spheres](https://arxiv.org/pdf/2105.06925), Theorems 1.3 and 1.4, give exponents \(11/3\) for the six-term zero sum and \(14/5\) for five terms, up to subpower factors, in a framework also treating subsets. Our comparison is for the **whole** three-dimensional shell. [Central limit theorem for Planck-scale mass distribution of toral Laplace eigenfunctions](https://arxiv.org/pdf/1712.03318), Theorem 1.3 and §6, gives a three-dimensional variance asymptotic in a restricted power range. [Average variance bounds for integer points on the sphere](https://arxiv.org/pdf/2402.12822) treats counts in spherical caps. Section 5 uses a direct plane-lattice calculation for a smooth pair kernel. Neither paper's variance theorem is needed here.

We use standard Fourier inversion, Plancherel, Poisson summation for smooth compactly supported functions, basic lattice geometry, Sobolev compactness and standard facts on weak limits and ergodic decomposition. The arguments below give the local Fourier estimate and the arithmetic averaging steps explicitly. No restriction conjecture, squarefree condition or randomization of coefficients is assumed.

## 2. From local mass fluctuations to an integrable fourth moment

### 2.1. Two deterministic estimates

For a smooth complex solution \(f\) of \((\Delta+1)f=0\) on \(B_{3T}\), \(T\ge1\), put \(A_T=|B_{3T}|^{-1}\int_{B_{3T}} |f|^2\). Then
\[
 \sup_{B_T}|f|^2\le c_0 T^2 A_T,\qquad
 |B_T|^{-1}\int_{B_T}|f|^4\le c_1 T A_T^2 .
 \tag{6}
\]
Here and below constants do not depend on \(T\). To see the extension estimate needed for (6), use ordinary area \(dS\) on the unit sphere. Cover it by finitely many pieces on each of which \(|\omega+\omega'|\ge1\). On each piece the convolution of restricted area with itself has bounded density, since \(dS*dS\) has density \(2\pi/|z|\) for \(0<|z|<2\) by polar coordinates, and vanishes outside. Cauchy–Schwarz on the addition fibers bounds the squared modulus of the density of \((h\,dS)*(h\,dS)\) by a constant times the density of \((|h|^2dS)*(|h|^2dS)\) on that piece. Integration and Plancherel applied to the square give \(\|\int e^{iy\cdot\omega} h\,dS\|_4\ll\|h\|_2\) after partitioning and using the triangle inequality. The infinity bound with the same right side is immediate.

Take \(g=\eta(y/T)f\) with \(\eta=1\) on \(B_1\), supported in \(B_2\). Multiplication of the equation by a cutoff squared times \(\bar f\), integration by parts and absorption of the cross term give \(\|\nabla f\|_{L^2(B_{2T})}\ll\|f\|_{L^2(B_{3T})}\) using a cutoff of gradient \(O(1/T)\). Hence
\[
 \|g\|_2+T\|(\Delta+1)g\|_2\ll\|f\|_{L^2(B_{3T})}.
\]
Use Fourier variables in radians. Polar inversion, Minkowski and the extension estimate at radius \(\rho\) bound \(\|g\|_q\) for \(q=4,\infty\) by a constant times
\[
 \int_0^\infty \rho^{2-3/q}\|\widehat g(\rho\,\cdot)\|_{L^2(S^2)}\,d\rho
 \ll \|f\|_{L^2(B_{3T})}
 \left(\int_0^\infty\frac{\rho^{2-6/q}}{1+T^2(1-\rho^2)^2}\,d\rho\right)^{1/2}.
\]
The integral is \(O(T^{-1})\) by splitting at \(1/2,2\) and scaling around 1. Raising to the appropriate powers gives (6).

For any stationary such field with \(\mathbb E A_T\le1\), choose \(T=t/\sqrt{2c_0}\) for sufficiently large \(t\), increasing \(c_0\) to at least 1. A value exceeding \(t\) anywhere in \(B_T\) forces \(A_T>2\). By stationarity, (6), and \(A_T^2\le4(A_T-\mathbb E A_T)^2\) there,
\[
 \mathbb E[|f(0)|^4 {\bf1}_{|f(0)|>t}]
 \le 4c_1 T\,\operatorname{Var}(A_T).
 \tag{7}
\]
A pointwise Chebyshev estimate for \(A_T\) alone would miss the factor obtained by integrating the fourth power on the ball.

### 2.2. Variance at all radii

For \(m=4^k m_0\) with \(4\nmid m_0\), the shell is \(2^k S_{m_0}\), by reduction modulo 4. The map \(x\mapsto 2^k x\) preserves Haar probability. Thus for (1) we may and do reduce the shell, transporting the multipliers. Representability then excludes \(7\bmod8\). In particular \(m^{o(1)}=N^{o(1)}\) in the reduced problem.

Write \(d(h)=\#\{(a,b)\in S_m^2:a-b=h\}\). For \(h\ne0\), \(d(h)\ll_\eta N^\eta\) for every \(\eta>0\), by the plane \(2a\cdot h=|h|^2\). Also
\[
 \sum_{h\ne0}d(h)^2=2N^2-3N+X_m,\qquad
 \sum_{h\ne0}(d(h)^2-2d(h))_+\le X_m .
 \tag{8}
\]
Indeed the four entries from two representations are \((a,-b,-c,d)\) with \(a-b=c-d=h\). For a fixed first pair the two paired choices of \((c,d)\) are \((a,b),(-b,-a)\), coinciding just for \(a=-b\). There are \(N\) coincidences. At \(h=0\) every tuple is paired.

Let \(K_T(z)\) be the squared modulus of the normalized transform of the ball \(B_{3T}\). It is bounded by \(C(1+T|z|)^{-4}\) by integration in polar coordinates. Parseval in \(x\) and \(|b_a|\le1\) give
\[
 \operatorname{Var}(A_T(F_{m,b}))\le N^{-2}\sum_{h\ne0} d(h)^2 K_T(h/r).
\]
For \(0<s<2\), \(N^{-2}\sum_{h\ne0}d(h)K_T(h/r)\ll_s T^{-s}\) by the Riesz energy input. For \(T\le N^{1/10}\), (8) thus gives \(O_s(T^{-s}+N^{-1/4+1/40})=O_s(T^{-s})\). For \(T>N^{1/10}\), use instead the plane bound on one factor of \(d(h)\), giving \(O_{s,\eta}(T^{-s+10\eta})\). Together,
\[
 \operatorname{Var}(A_T(F_{m,b}))\ll_\epsilon T^{-2+\epsilon}\qquad(T\ge1).
 \tag{9}
\]
The mean is at most 1. Equations (7) and (9) prove (1). For (2) take the Fourier coefficient at \(v\) of the \(j\)-th power of the unnormalized sum. Its modulus is bounded by \(N^{j/2}\mathbb E|F_m(0)|^j\). Integrate (1) up to the trivial maximum \(\sqrt N\) and adjust \(\epsilon\). This also proves \(\int |F_m(0)|^5\,dx\ll_\epsilon N^\epsilon\), without claiming a uniform endpoint bound.

## 3. What survives in a local limit

Each derivative only adds bounded multipliers. Integrating the pointwise \(L^p\) estimates for derivatives on enlarged fixed balls and using local Sobolev embedding (with sufficiently many extra derivatives) proves the claimed bounds on \(C^k\) norms. Compact inclusions on smaller balls, Markov's inequality and a diagonal choice with summable error probabilities give tightness. Weak limits are stationary real Helmholtz fields by continuity and closedness.

For three weighted evaluations \(Z_j\) with unit-bounded multipliers, expansion of the product and integration in \(x\) give \(|\mathbb E Z_1 Z_2 Z_3|\le N^{-3/2}\sum_{a\in S_m}d(-a)\ll_\eta N^{-1/2+\eta}\). Four evaluations satisfy
\[
 \left|\mathbb E\prod_{j=1}^4 Z_j-
 \sum_{\text{three pairings }(ij)(kl)}\mathbb E(Z_i Z_j)\mathbb E(Z_k Z_l)\right|
 \le (X_m+3N)/N^2 .
 \tag{10}
\]
Indeed the sum over pairings overcounts the three pairwise intersections of size \(N\), with empty triple intersection. This works for complex weights by multilinearity, and conjugates may also be absorbed by changing the multipliers and reversing frequencies. Site phases and derivative factors have modulus at most one. Equidistribution gives convergence of all fixed covariances of the original jets. The pointwise bound on \(X_m\) makes the right side of (10) tend to zero. Choosing any \(4<p<5\) in (1) gives uniform integrability of these products by Hölder. Thus the Wick identities hold for the **limiting law itself**.

For a limit \(F\), the identities give \(\operatorname{Cov}(F(y)^2,F(z)^2)=2C(y-z)^2\). Since \(|C(u)|\le\min(1,1/|u|)\), averaging over a ball gives \(\operatorname{Var}(A_T(F))\ll T^{-2}\). Equation (7) gives the asserted weak fifth-power tail without the epsilon. For fixed \(u,v\), the stationary observable \(F(y+u)F(y+v)\) has covariance at separation \(h\) equal to
\[
 C(h)^2+C(h+u-v)C(h+v-u).
\]
It tends to zero at infinity, as does the covariance of \(F(y+u)\). Their ball averages therefore converge in \(L^2\) to their respective expectations, by integrating the covariances. Conditional expectation on the invariant sigma field leaves the conditional means of these averages unchanged. It follows that the conditional first and second moments are the deterministic ones. Apply this first on a countable dense set of sites, then use continuity and integrability of local suprema squared on almost every component. This proves the component assertion.

In fact **conditional third moments vanish** as well. For sites \(u,v,w\), put \(Y_y=F(y+v)F(y+w)-C(v-w)\). Its covariance has a Fourier representation by a finite measure absolutely continuous with respect to \(\sigma*\sigma\), by the displayed formula for the product covariance. The first term uses weight 1 on the pair of directions and the second uses the phase \(e^{i(\omega-\eta)\cdot(v-w)}\). The convolution has a density by §2.1. Take a real even smooth Fourier multiplier \(\chi_j\) bounded by one, equal to one on the unit sphere and supported within distance \(1/j\) of it, and let \(p_j\) be its inverse transform. Then
\[
 F(u)=\int p_j(y) F(u+y)\,dy\quad\text{in }L^2,
 \qquad \left\|\int p_j(y)Y_{-y}\,dy\right\|_2\longrightarrow0 .
\]
Indeed the squared errors are computed by integrating \(|1-\chi_j|^2\) against \(\sigma\) and \(|\chi_j|^2\) against the product covariance measure, respectively. For any bounded invariant variable \(Z\), stationarity now gives
\[
 \mathbb E[Z F(u)Y_0]
 =\mathbb E\left[ Z F(u)\int p_j(y)Y_{-y}\,dy\right]\longrightarrow0 .
\]
Use the zero conditional first moment to conclude. The argument passes from a countable dense set to all triples since local suprema have finite third moments. It makes no fourth-moment assertion on individual components.

The energies with bounded reduced part have count \(O_B(\log(2X))\) up to \(X\) for each bound \(B\). The number of representable energies up to \(X\) is \(\gg X\) by the three-square theorem. The explicit density selection in §6 gives the stated indexing.

## 4. Counting the fourth-order error

### 4.1. Orthogonal frames and a congruence lattice

For a zero sum \((x_1,x_2,x_3,x_4)\) define \(u=x_1+x_2,\ v=x_1+x_3,\ w=x_1+x_4\). Equal norms imply pairwise orthogonality, as follows for example by expanding \((x_1+x_2)\cdot(x_1+x_3)\) using \(|x_4|^2=|x_1+x_2+x_3|^2\). The inverse has numerators
\[
 u+v+w,\quad u-v-w,\quad -u+v-w,\quad -u-v+w
 \tag{11}
\]
and denominator two. Thus the conditions are exactly \(u,v,w\ne0\), orthogonality, \(u+v+w\in2\mathbb Z^3\), and \(|u|^2+|v|^2+|w|^2=4m\). Ordering is preserved.

For a primitive vector \(a\), let \(\Lambda_a=a^\perp\cap\mathbb Z^3\). It has covolume \(|a|\), by adjoining a vector with dot product one with \(a\) to a basis. For primitive \(b\in\Lambda_a\), put \(g=\gcd(a\times b)\), using positive content. Then
\[
 g\mid |a|^2,\qquad c=\pm(a\times b)/g
\]
are the divisibility condition and the only two possible primitive third directions. The first follows from \(a\times(a\times b)=-|a|^2 b\). For each \(d\mid |a|^2\) the lattice
\[
 \Lambda_a(d)=\{b\in\Lambda_a:a\times b\equiv0\bmod d\}
\]
has index \(d\) in \(\Lambda_a\). Indeed reduction maps \(\Lambda_a/d\Lambda_a\) bijectively to the kernel of the dot product modulo \(d\) by the same basis argument. The cross condition makes \(b\) a scalar multiple of \(a\bmod d\), by taking a linear combination of the minors with Bézout coefficients for \(a\). There are exactly \(d\) such residues, all in the kernel. This proof includes composite \(d\).

We record two elementary counting facts. In a planar lattice of determinant \(D\) and shortest vector length \(\lambda\), a disk of radius \(B\) in any translate has count
\[
 \pi B^2/D+O(1+B/\lambda).
 \tag{12}
\]
Slice along a shortest primitive vector. The rows are spaced \(D/\lambda\gg\lambda\) by reduction of a second basis vector. Rounding on each row costs \(O(1+B\lambda/D)\) altogether. Replacing the sum of chord lengths by their integral divided by the spacing costs \(O(B)\) before division by \(\lambda\), by bounded variation. The same estimate applies to annuli by subtraction. In a sublattice of \(\mathbb Z^3\) in a plane through zero, the number of ambient primitive vectors of norm \(\le B\) is \(O(1+B^2/D)\). If only one line is present it gives at most two. Otherwise some vector lies off the shortest line so \(B\ge D/\lambda\) and (12) suffices.

For integer \(d\ge1\) the number of residues \(a\bmod d\) primitive modulo \(d\) (no prime dividing \(d\) divides all coordinates) with \(|a|^2\equiv0\bmod d\) is
\[
 d^2\prod_{p\mid d}(1-p^{-2})\quad(4\nmid d),\qquad 0\quad(4\mid d).
 \tag{13}
\]
For odd \(p\) there are \(p^2\) zeros including zero over the field. For example, summing the quadratic character of \(-x^2-y^2\) over \(x,y\) gives zero. The \(y=0\) term cancels the other \(p-1\) terms since \(\sum_x\chi(x^2+1)=-1\), obtained by factoring \(z^2-x^2=1\). Each nonzero zero lifts with \(p^2\) choices at each step by the nonzero gradient. Modulo two there are three primitive zeros and modulo four none. Use the Chinese remainder theorem.

### 4.2. Upper bound

Order the primitive directions by length, with dyadic bins \(A\le B\le C\) (bin \(A\) means \([A,2A)\)). Allow a constant factor for permutations and ties. For such a frame \(g\asymp AB/C=:D_0\), \(g\le 4A\). For each candidate \(g\) in this range, (13) and counting lifts in a box bound the number of primitive \(a\) by
\[
 O(g^2(1+A/g)^3)=O(A^3/g).
\]
For each \(a\), the primitive \(b\)'s are at most \(O(1+B^2/(Ag))=O(B^2/(Ag))\) by (12) and the index calculation. Summing and allowing both signs for \(c\) gives
\[
 \ll A^2 B^2\sum_{g\asymp D_0}g^{-2}\ll ABC .
\]
If the range contains an integer then \(D_0\gg1\). The positive integer lengths of the three multipliers give at most \(O(R^3/(ABC))\) choices since each vector is bounded by \(2R\). With the short-side constraint replace one \(R\) by \(H\), allowing the possible positions of that side. Summing the three dyadic parameters proves both upper bounds. Dropping parity only enlarged the count.

### 4.3. Lower bound

Choose dyadic \(A\) between \(R^{1/20}\) and \(R^{1/10}\), and \(B\) between \(R^{9/20}\) and \(R^{11/20}\). For primitive perpendicular \(a,b\) in these bins take \(c=(a\times b)/g\). Then \(|c|\le4AB=o(R)\). Take each of \(u,v,w\) to be a positive **even** multiple of its direction with length \(\le R\). This ensures integrality in (11) and \(m\le R^2\). It gives at least a constant times \(R^3g/(A^2B^2)\) distinct tuples per pair for large \(R\). Their ordered primitive directions are recoverable.

For each odd \(d\le A^{1/4}\) the number of primitive \(a\) in the bin with \(d\mid |a|^2\) is \(\gg A^3/d\), uniformly. In detail, impose first the good residues of (13), then Möbius invert common factors \(k\), necessarily coprime to \(d\). For \(k\le\sqrt A\) each good residue of \(a/k\) has count equal to the volume of the fixed unit annulus times \((A/(kd))^3\), with error \(O((A/(kd))^2)\) by the unit-cube boundary estimate. Summed errors are \(O(A^2)\). The factor \(\sum_{k\le\sqrt A,(k,d)=1}\mu(k)/k^3\) is bounded below by \(1/\zeta(3)-O(A^{-1})\). Discarding the residue condition in the remaining absolute tail costs \(O(\sum_{\sqrt A<k\le2A}(A/k)^3)=O(A^2)\). This proves the claim.

For each such \(a\), count primitive \(b\) in the bin whose residue is a unit multiple of \(a\bmod d\). These \(\phi(d)\) classes force \(d\mid g\). Here \(\phi\) is Euler's totient. Again invert common factors \(k\) coprime to \(d\) in \(\Lambda_a\). Primitivity there is ambient primitivity since the lattice is saturated. For \(k\le\sqrt B\), (12) applied to cosets of \(d\Lambda_a\) gives main term
\[
 \frac{3\pi B^2\phi(d)}{|a|d^2}
 \sum_{\substack{k\le\sqrt B\\ \gcd(k,d)=1}}\frac{\mu(k)}{k^2}
\]
and error \(O(\phi(d)(\sqrt B+(B/d)\log(2B)))\). The sum is bounded below by \(1/\zeta(2)-O(B^{-1/2})\). The remaining absolute tail without restrictions on residues is \(O(B^{3/2}/A+B\log(2B))\) by (12), summed up to \(2B\). Both errors are \(o(B^2\phi(d)/(Ad^2))\) uniformly, since \(d^2\le A^{1/2}\), \(A\le R^{1/10}\), \(B\ge R^{9/20}\). Thus there are \(\gg B^2\phi(d)/(Ad^2)\) such \(b\).

Use \(g=\sum_{d\mid g}\phi(d)\) and retain these odd divisors. The sum of \(g\) over the bin pair is at least a constant times
\[
 A^2B^2\sum_{\substack{d\le A^{1/4}\\d\ {\rm odd}}}
 \frac{\phi(d)^2}{d^3}\gg A^2 B^2\log A .
\]
For the last inequality, in each sufficiently large dyadic interval the mean over odd \(d\) of \(\sum_{p\mid d}1/p\) is bounded by an absolute constant, by counting multiples and summing \(O(1/p^2+1/(pD))\) in a bin of size \(D\). At least half therefore have bounded sum, hence \(\phi(d)/d\) bounded below by a positive constant via the Euler product. This gives a constant contribution per bin. The sum over the \(\gg(\log R)^2\) disjoint bin pairs proves (3).

## 5. An averaged pair estimate from parallel lattice planes

Here we establish the analytic input for (4) directly. Empty shells have zero contribution. For \(T\ge0\) use the kernel \(K(z)=e^{-T^2|z|^2}\) and write
\[
 k_T=\int K(\omega-\eta)\,d\sigma(\eta)=\frac{1-e^{-4T^2}}{4T^2},\quad
 k_0=1,\qquad
 D_m(T)=\sum_{a,b\in S_m} K((a-b)/r)-N_m^2 k_T .
\]
By rotational invariance and the Fourier transform of a Gaussian, for \(T>0\)
\[
 D_m(T)=N_m^2\int_{\mathbb R^3}
 (4\pi T^2)^{-3/2}e^{-|u|^2/(4T^2)}|C_m(u)-C(u)|^2\,du\ge0.
 \tag{14}
\]
We prove uniformly for \(T\ge1\), \(R\ge2\),
\[
 \sum_{R^2\le m\le4R^2} D_m(T)\ll R^3 .
 \tag{15}
\]
In fact the computation includes \(0\le T<1\). Smooth the radius with a fixed nonnegative \(W\in C_c^\infty((1/2,3))\) at least one on \([1,2]\). The diagonal contribution to the weighted full pair sum is \(O(R^3)\) by counting lattice points.

### 5.1. Replacing individual affine lattices by area

Fix a nonzero difference \(h=a-b\), write \(h=g v\) with primitive \(v\) and \(g>0\), and set \(s=|h|\). A solution requires \(2a\cdot h=s^2\), equivalently \(a\cdot v=g|v|^2/2\). The right side is integral exactly when \(s^2\) is even, and then the equation is soluble by primitivity. With \(z=a-h/2\) the solutions form a translate of \(\Lambda_v\) in its plane and \(r^2=|z|^2+s^2/4\). The weight there is
\[
 W(r/R)\exp(-T^2 s^2/r^2).
\]
Its integral on the plane is
\[
 A_T(s)=2\pi\int_{s/2}^\infty W(r/R)\exp(-T^2s^2/r^2)\,r\,dr.
 \tag{16}
\]
Here \(A_T(s)\) denotes a deterministic plane integral, separate from the ball average in §2. After division of the plane coordinates by \(R\) the weight has fixed bounded support and all derivatives uniformly bounded. Indeed \(r/R\) stays in a compact subinterval of \((0,\infty)\) on the support, and powers of \(Ts/R\) from differentiation are absorbed by the exponential.

Write \(\lambda(v)\) for the shortest nonzero length in \(\Lambda_v\). The planar dual lattice is a quarter-turn of \(\Lambda_v\) divided by \(|v|\), as is seen on any lattice basis. Poisson summation therefore gives main term \(A_T(s)/|v|\) and absolute error at most
\[
 C_J\frac{R^2}{|v|}\left(\frac{|v|}{R\lambda(v)}\right)^J
 \ll_J R\,\lambda(v)^{-J},\qquad J>3.
 \tag{17}
\]
For the first bound sum the Fourier decay using that the number of points within \(l\) times the shortest dual length is \(O((1+l)^2)\) by packing, with dyadic \(l\). For the second use \(|v|\le6R\). For \(U\ge1\),
\[
 \sum_{0<|v|\le U,\ v\ {\rm primitive}}\lambda(v)^{-J}
 \le\sum_{b\in\mathbb Z^3\setminus\{0\}} |b|^{-J}
       \#\{0<|v|\le U:v\cdot b=0\}\ll_J U^2
\]
by planar unit separation. Summing (17) first over \(v\) with \(U=6R/g\), then over \(g\), costs \(O(R^3)\).

### 5.2. Summing the plane areas

Since \(1/|v|=\gcd(h)/|h|\), the remaining sum is
\[
 \sum_{q\ge1}\frac{\phi(q)}q
 \sum_{z\in L_q\setminus\{0\}}\frac{A_T(q|z|)}{|z|},\qquad
 L_q=\begin{cases}
 \mathbb Z^3&q\ {\rm even},\\
 \{z\in\mathbb Z^3:\sum z_i\ {\rm even}\}&q\ {\rm odd}.
 \end{cases}
 \tag{18}
\]
This follows by expanding the content into totients and using \(|qz|^2\equiv q\sum z_i\bmod2\). Write \(\delta_q=1/\operatorname{covol}(L_q)\), either 1 or \(1/2\).

For clarity, the needed summation estimate for either lattice \(L\) of density \(\delta\) is
\[
 \sum_{z\in L\setminus\{0\}}\frac{f(|z|/U)}{|z|}
 =4\pi\delta U^2\int_0^\infty t f(t)\,dt+
 O(\min(1,U^2)).
 \tag{19}
\]
It holds for a uniformly rapidly decreasing family of smooth functions on \([0,\infty)\) with the same property for each derivative. For \(U<1\) use decay and unit separation. For \(U\ge1\) split off a smooth neighborhood of zero of radius 2, where both contributions are bounded, and take a smooth dyadic partition outside it. On \(|z|\asymp B\), \(B\ge1\), the function after scaling \(z=Bz'\) has all fixed-order derivatives \(O(1/B)\) by the uniform bounds on \(t^j f^{(j)}(t)\). Poisson summation on this annulus gives an error \(O_J(B^{2-J})\) for \(J>3\), summable. The integral in (19) is the polar integral.

Take \(H=R/\max(1,T)\), \(f(t)=R^{-2}A_T(Ht)\). These functions satisfy the stated bounds. In (16) scale \(r=Rz\). Derivatives of the lower endpoint have bounded factors, the integrand vanishes near \(z=0\), and for \(T\ge1\) the exponential becomes \(e^{-t^2/z^2}\). For \(T<1\) the support in \(t\) stays bounded. Thus (19) with \(U=H/q\) gives total error
\[
 \ll R^2\sum_{q\ge1}\min(1,H^2/q^2)\ll R^3 .
\]
The main term in (18) is
\[
 4\pi\mathfrak c\int_0^\infty s A_T(s)\,ds
 =16\pi^2\mathfrak c\, k_T\int_0^\infty W(r/R)r^3\,dr,\qquad
 \mathfrak c=\sum_{q\ge1}\frac{\delta_q\phi(q)}{q^3}.
 \tag{20}
\]
Here \(\int_0^{2r}s e^{-T^2s^2/r^2}ds=2r^2 k_T\). The series converges absolutely. Subtract \(k_T\) times the same full pair calculation at \(T=0\). Its weighted count at zero is exactly \(\sum_m W(\sqrt m/R)N_m^2\). The main terms cancel, giving (15) by (14). This argument retains the parity constraint and all imprimitive differences.

## 6. Density selection and the variance formula

For a dyadic block \(R^2\le m<4R^2\), keep the dyadic radii \(1,2,4,\ldots\) up through the first one at least \(R^2\). By (3) and (15),
\[
 \sum_m \left(X_m+\sum_{\text{these }T}D_m(T)\right)\ll R^3\log^3(2R)
\]
on the block. Discard those \(m\) for which the expression in parentheses exceeds \(R\log^6(2R)\), at most \(O(R^2/\log^3(2R))\) of them. Also discard \(m\) divisible by \(4^{\lceil\log_2\log(2R)\rceil}\), a proportion tending to zero. Restrict to representable \(m\). On the remaining set \(N=R^{1+o(1)}\) by the reduced-shell bounds. The union over the dyadic blocks has relative density one, since the blocks grow geometrically and the total representable count has positive lower density. This is density in **distinct eigenvalue indices**, with no multiplicity weighting.

For \(1\le T\le R^2\), the Gaussian density in (14) is at most 8 times that for the next dyadic radius. For \(T\ge R^2\), the off-diagonal terms in the definition of \(D_m(T)\) are at most \(N^2e^{-R^2/4}\) altogether by integer separation. Consequently on this set
\[
 X_m+\sup_{T\ge1} D_m(T)\ll_\epsilon N^{1+\epsilon}.
 \tag{21}
\]
This proves the assertion following (3) by (10), and (4) by lower bounding the Gaussian density on \(B_T\).

Set \(K_{w,T}(z)=|\int e^{iy\cdot z}w_T(y)dy|^2\) and \(k_{w,T}=\iint K_{w,T}(\omega-\eta)d\sigma(\omega)d\sigma(\eta)\). Radiality ensures the single integral against \(\sigma\) is constant on the sphere. Thus
\[
 \iint K_{w,T}(\omega-\eta)d\nu_m(\omega)d\nu_m(\eta)-k_{w,T}
 =\int (w_T*\widetilde w_T)(u)|C_m(u)-C(u)|^2\,du,
 \quad \widetilde w_T(u)=w_T(-u).
\]
For bounded compactly supported \(w\), the density on the right is \(O_w(T^{-3})\) supported in \(B_{c_w T}\), where we may take \(c_w\ge1\). Apply (4). For a fixed radial Gaussian use (14), enlarging the width by a fixed factor if necessary. On integrating (10) at \((y,y,z,z)\), the mean-square term cancels, giving
\[
 \operatorname{Var} M_T(F_m)=2\iint K_{w,T}(\omega-\eta)d\nu_m(\omega)d\nu_m(\eta)
 +O((X_m+3N)/N^2).
\]
The Gaussian pairing formula gives exactly \(2k_{w,T}\) for \(G\). This proves (5).

For the uniform unit ball the convolution \(w*\widetilde w\) at distance \(s\le2\) is \( (3/(4\pi))(1-3s/4+s^3/16)\), by integrating two spherical caps of height \(1-s/2\). Thus the variance of \(M_T(G)\) is
\[
 \frac6{T^2}\int_0^2 \sin^2(Ts)(1-3s/4+s^3/16)\,ds
 =\frac{9/4+o(1)}{T^2}.
\]
The polynomial integrates to \(3/4\), and the oscillatory cosine integral tends to zero. In the stated growing range choose \(\epsilon<2\delta\). For the Gaussian with covariance \(I\), the kernel is \(e^{-T^2|z|^2}\), giving the formula of Theorem 3.

## 7. The unresolved distributional step

These are statements about the deterministic equal-coefficient fields. In particular, for fixed finite linear combinations of evaluations the limit has the correct first four moments, and there is no loss of fourth moment at infinity. At order six the peak at \(x=0\) already warns against passing unbounded tests to the limit. For example on \(|x|\le 1/(6r)\) the real sum is at least \(\sqrt N/2\), so for every fixed threshold \(B\) and \(\sqrt N>2B\),
\[
 \mathbb E\big[|F_m(0)|^6{\bf1}_{|F_m(0)|>B}\big]\ge c N^3/r^3 .
\]
There is a positive upper density of energies with \(N\gg r\). Indeed \(\sum_{m\le R^2}N_m\asymp R^3\) by volume, and \(\sum_{m\le R^2}N_m^2\ll R^4\) by (20) at zero and dyadic summation. Subtract the contribution from \(N_m<c'R\) for a sufficiently small \(c'>0\) and apply Cauchy–Schwarz. This prevents sixth-moment uniform integrability on any density-one sequence. The peak sets have vanishing volume and this argument does not contradict weak Gaussian convergence.

Precisely, tightness reduces the remaining three-dimensional problem to convergence in density of the characteristic functions of all finite vectors of values to their Gaussian counterparts. One may take rational sites and rational test vectors, by a countable diagonal extraction, equicontinuity in test vectors from the second moments, and determination of a continuous function by its values on a dense set. The moment identities here give only finitely many derivatives at the origin. They do not establish that characteristic-function convergence, even on a sparse sequence. Dimensions \(d\ge4\) also remain unresolved here.

## 8. A second partial result in dimension four

Use the same definitions of \(S_m,N_m,F_m,\nu_m,C_m\) in \(\mathbb R^4\), with \(\sigma\) probability area on \(S^3\) and \(C=\widehat\sigma\) in radians. All positive \(m\) occur. Write \(X_m(H)\) for the number of ordered zero quadruples without opposite pairs with \(|x_1+x_2|\le H\). Here \(M_T\) uses the uniform probability on the four-ball.

**Theorem 4.** In dimension four,
\[
 \sum_{m\le R^2}X_m(H)\ll H^2 R^4\qquad(1\le H\le 2R).
 \tag{22}
\]
Moreover, uniformly for \(Y,T\ge1\),
\[
 \frac1Y\sum_{1\le m\le Y}\mathbb E|F_m(0)|^4\ll1,\qquad
 \frac1Y\sum_{1\le m\le Y}\operatorname{Var} M_T(F_m)\ll T^{-2}.
 \tag{23}
\]
For each \(\alpha>0\) there is a set of **lower density at least \(1-\alpha\)** on which all local limits have covariance \(C\), finite fourth moments and, almost surely in their translation-ergodic decompositions, the same covariance \(C\) and mean zero. Constants on this set may depend on \(\alpha\). In particular no such limit is concentrated at the zero field. We do not assert fourth-order Wick identities in this dimension.

The only additional number-theoretic input used below is the [four-square formula](https://web.maths.unsw.edu.au/~mikeh/webpapers/paper18.pdf)
\[
 N_n=8\sum_{d\mid n,\,4\nmid d}d .
 \tag{24}
\]
As a comparison, [Additive energies on spheres](https://arxiv.org/pdf/2105.06925), Theorem 1.2, gives an individual upper bound with exponent \(2+1/3-1/1392\) up to subpowers in terms of the subset size. Equation (23) concerns the normalized whole-shell fourth moment **on average**. Its order is sharp since the second moment is one.

### 8.1. A weighted count of primitive perpendicular pairs

For primitive orthogonal \(a,b\in\mathbb Z^4\) let \(g(a,b)\) be the positive content of their six minors \(a_i b_j-a_j b_i\). With the same dyadic convention, we claim
\[
 \sum_{|a|\asymp A,\ |b|\asymp B}^{*} g(a,b)\ll A^3 B^3,\qquad 1\le A\le B ,
 \tag{25}
\]
where the star imposes primitivity of each vector and orthogonality. Contracting the minors with \(a\) shows that \(g\mid n=|a|^2\). The lattice of \(b\)'s in \(\Lambda_a=a^\perp\cap\mathbb Z^4\) with \(d\) dividing all minors, for \(d\mid n\), has determinant \(|a|d^2\). Indeed the full kernel modulo \(d\) has \(d^3\) elements and the solutions are exactly the \(d\) multiples of \(a\), as in §4. Write \(\ell(a)\) for the shortest nonzero length of \(\Lambda_a\). For each such \(d\), the number of ambient primitive \(b\)'s of length \(<2B\) in this sublattice is
\[
 \ll 1+\frac{B^2}{d\,\ell(a)^2}+\frac{B^3}{A d^2}.
 \tag{26}
\]

Here are details of the rank issue in (26). If the points span a line there are at most two primitive points. In rank two take the plane \(P\) they span. Its saturated lattice \(P\cap\mathbb Z^4\) has determinant \(\gg\ell(a)^2\) by planar reduction. Two independent vectors satisfying the congruence have wedge divisible by \(d\), since both reduce to multiples of \(a\). The index of their span in the saturated lattice is the content of their wedge, by integer basis reduction (equivalently, extend a basis of the saturated lattice to a unimodular basis). Thus the determinant of the congruence lattice in \(P\) is \(\gg d\ell(a)^2\), using a basis of that lattice. In either rank two or rank three, if the ball contains a full independent set for the lattice in question, the number of points is \(O(B^j/\det L)\) in rank \(j\). The independent vectors give a covering radius \(O(B)\) even for the sublattice they generate, by rounding coordinates. Disjoint nearest-point cells up to boundaries, each of volume \(\det L\), then fit in a ball of radius \(O(B)\). This proves (26).

Put \(s(n)=\sum_{d\mid n}d^{-1}\), and let \(\tau(n)\) be the divisor count. Expanding \(g\) into totients as before and using (26) gives for fixed \(a\) the bound
\[
 \ll (A^2+B^3/A)s(n)+B^2\tau(n)\ell(a)^{-2}.
\]
First, \(\sum_{|a|\asymp A}^{\rm primitive}s(|a|^2)\ll A^4\), since (24) gives \(N_n\le8n s(n)\) and
\[
 \sum_{n\le L}s(n)^2\le L\sum_{j,k\ge1}\frac{1}{jk\,\operatorname{lcm}(j,k)}\ll L
\]
by extracting \(\gcd(j,k)\) and summing the resulting inverse cubes and inverse squares. Second, the \(a\)'s with \(\ell(a)\le A^{1/8}\) number \(O(A^{7/2})\). There are \(O(A^{1/2})\) candidate short integer vectors, each perpendicular to \(O(A^3)\) points by unit separation in a hyperplane. On the remaining vectors \(\ell(a)^{-2}\le A^{-1/4}\). Using the elementary divisor bound \(\tau(n)\ll_\epsilon n^\epsilon\) (from \(k+1\le p^{k\epsilon}\) for large primes and a bounded factor for each remaining prime), the sum of \(\tau(n)/\ell(a)^2\) is \(O(A^4)\). Since \(A\le B\), this proves (25).

### 8.2. Frames and mass

Order the primitive directions of the three sides of (11) in bins \(A\le B\le C_0\). The third lies in the orthogonal complement of the first two, a planar lattice of determinant \(|a||b|/g(a,b)\). Indeed the primitive wedge \((a\wedge b)/g\) represents their saturated plane lattice, and the Hodge star is a signed permutation of the integer wedge coordinates preserving length and primitivity. It represents the saturated orthogonal plane up to sign. By the planar primitive count following (12) the choices for the third direction are
\[
 \ll 1+C_0^2 g/(AB)\ll C_0^2 g/(AB).
\]
Hence (25) gives \(O(A^2B^2 C_0^2)\) primitive frames. If the short side has bin \(L\) among the three, necessarily \(L\le H\), and the positive multipliers have \(O(HR^2/(AB C_0))\) choices. Summing the resulting \(O(HR^2 AB C_0)\) geometrically, with the short bin capped at \(H\) and the others at \(2R\), proves (22).

We need the analogous total for **pairs** of distinct points with \(|a-b|\le H\), which is \(O(R^3H^3)\) for \(1\le H\le 2R\). For \(a-b=jv\), \(v\) primitive of length \(V\le H\), the perpendicular bisector has lattice determinant \(V\) if soluble. The rank-three lattice contains three independent vectors of lengths at most \(V\), obtained using a fixed nonzero coordinate \(v_i\) and the vectors \(v_i e_k-v_k e_i\), \(k\ne i\). Thus the same covering-radius argument bounds this translate's count by \(O(R^3/V)\). Sum over \(j\le H/V\) and over primitive \(v\), using \(\sum_{0<|v|\le H}|v|^{-2}\ll H^2\).

On a block \(R^2\le m<4R^2\) first restrict to \(8\nmid m\). Formula (24) gives \(N_m\gg R^2\). Equations (8) and (11) work in any dimension. In particular for nonzero differences of length at most \(H\le4R\), summing \(d(h)^2\) over the block costs
\[
 \ll R^3 H^3+H^2R^4\ll H^2 R^4 .
 \tag{27}
\]
To see this with the cutoff, in (8) each unpaired tuple is counted at \(h=x_1+x_2\), while the paired terms cost at most twice the pair count. Take \(H=4R\), add the zero difference after normalization and obtain the first bound of (23) on the block.

The squared transform of four-ball probability is \(\ll (1+|z|)^{-4}\). For instance the axial marginal is proportional to \((1-t^2)_+^{3/2}\), whose second weak derivative is integrable. The variance is the sum over nonzero \(h\) of \(N_m^{-2}d(h)^2\) times this transform squared at \(Th/\sqrt m\). Using (27) in dyadic bins of lengths \(H\ge1\) gives a block sum
\[
 \ll \sum_{H\ {\rm dyadic}} H^2(1+TH/R)^{-4}\ll R^2/T^2,
\]
where bins are stopped at the diameter, and the geometric sums split at \(R/T\). Both estimates extend to arbitrary cutoffs on \(8\nmid m\) by dyadic summation. If \(8\mid m\) all coordinates are even, by squares modulo 8. Divide by four repeatedly to obtain \(m=4^k n,\ 8\nmid n\) with the same field law as \(n\). Summing the nonnegative bounds with cutoffs \(Y/4^k\) proves (23).

### 8.3. Angular input and the lower-density assertion

For completeness, equidistribution on a density-one set in four dimensions follows from the following short argument. Let \(P\) be any homogeneous harmonic polynomial of positive degree \(l\) in four variables, and \(R\ge2\) an integer. With \(e(t)=e^{2\pi i t}\), the sum
\[
 \Theta(\theta)=\sum_{x\in\mathbb Z^4} P(x)e^{-\pi |x|^2/R^2} e(\theta|x|^2)
\]
is \(O_P(R^{2+l})\) uniformly. Choose a reduced fraction \(a/q\) with \(q\le R\), \(|\theta-a/q|\le1/(qR)\) by pigeonholing, and put \(w=R^{-2}-2i(\theta-a/q)\). Split into residues modulo \(q\) and Poisson sum. In the \(e(-x\cdot\xi)\) convention the transform of \(P(x)e^{-\pi w|x|^2}\) is
\[
 (-i)^l w^{-2-l}P(\xi)e^{-\pi|\xi|^2/w}.
\]
This follows by differentiation of the Gaussian, since all terms contracting a pair of indices vanish by harmonicity. Each complete sum \(\sum_{b\bmod q} e((ab^2+hb)/q)\) has modulus \(\le\sqrt{2q}\), by squaring and summing first over one variable at fixed difference, which forces twice the difference to vanish modulo \(q\). Thus the four-dimensional product is \(O(q^2)\), against a Poisson prefactor \(q^{-4}\). The zero dual frequency vanishes. With \(u=qR|w|\le\sqrt5\) the resulting upper bound is
\[
 \ll_P R^{2+l}u^{-2-l}\sum_{0\ne h\in\mathbb Z^4}
 |h|^l e^{-\pi |h|^2/u^2}\ll_P R^{2+l}.
\]
Parseval in \(\theta\) now gives
\[
 \sum_{R^2\le m<4R^2}\left|\sum_{a\in S_m} P(\omega_a)\right|^2\ll_P R^4 .
\]
On \(8\nmid m\) the sum of squared **normalized** discrepancies is \(O_P(1)\) per dyadic block. The dilation reduction costs at most a further logarithm up to \(Y\). Thus each harmonic average tends to zero in density. A countable harmonic basis and uniform approximation of continuous functions by restrictions of polynomials give equidistribution on a single density-one set. Explicitly, for the first \(j\) tests at tolerance \(1/j\), choose increasing cutoffs after which their union of bad sets has proportion at most \(1/j\) in every prefix. At each integer use the largest activated \(j\). The bad sets are nested as \(j\) increases, so the discarded proportion tends to zero.

Finally, by (23) the nonnegative statistic
\[
 Q_m=\mathbb E|F_m(0)|^4+\sum_{j\ge0}2^j\operatorname{Var} M_{2^j}(F_m)
\]
has bounded prefix averages. Take the equidistributing set above intersected with \(Q_m\le C_*/\alpha\) for a sufficiently large absolute \(C_*\). Markov gives the claimed lower density. Local smooth tightness follows from unit second moments of values and bounded second moments of every derivative, by Sobolev compactness. Along this set the fourth bound ensures uniform integrability of products of two evaluations, hence the first two moments of any limit are the desired ones. By lower semicontinuity its fourth moment is bounded and \(\mathbb E(M_{2^j}-1)^2\le(C_*/\alpha)2^{-j}\). To deduce the conditional **two-site** assertion, the same bound up to an absolute factor holds for the centered ball averages of \(F_m(y+u)F_m(y+v)\). Each nonconstant Fourier coefficient before averaging is bounded in modulus by \(d(h)/N_m\), exactly the coefficient for the square, so Parseval proves the comparison. Their centering constants converge to \(C(u-v)\), and lower semicontinuity passes the bound to every limit. Conditional expectation as in §3 gives the covariance identity, and the conditional mean vanishes by decay of \(C\) (the axial marginal is integrable). Continuity and local second moments justify the countable extension. This completes Theorem 4.

## 9. Convergence in total variation for two observations

The component conclusion has a distributional consequence beyond moment matching. Use either the dimension-three regime \(N_m\to\infty\) of Theorem 1 or a fixed lower-density set from Theorem 4. A real observation \(L\) means a fixed finite real linear combination of partial derivatives at fixed sites, including values. Write \(L_y F=L(F(y+\cdot))\).

**Theorem 5.** Suppose \(F_m\) converges in local smooth law along a subsequence in one of these regimes, with limit \(F\). For any two observations \(L,K\) whose \(2\times2\) covariance matrix for the Berry field is positive definite,
\[
 {\cal L}(LF_m,KF_m)\ \longrightarrow\ {\cal L}(LF,KF)
 \quad\text{in total variation},
 \tag{28}
\]
and the law on the right has a Lebesgue density. In particular this holds at every two distinct sites. It holds for a single observation of positive Berry variance by adding an independent direction in the covariance space and projecting. Consequently in each regime any such two-observation family is relatively compact in total variation along sequences going to infinity as specified. Its probabilities of sets of Lebesgue measure tending to zero tend to zero uniformly in the sequential sense. No Gaussian form of these densities is assumed.

### 9.1. A deterministic rank lemma

Let \(f,g\) be real, globally defined smooth solutions of the unit-frequency Helmholtz equation on Euclidean space, linearly independent as functions. If \((f,g)\) has differential of rank at most one everywhere, then \(f\) depends on just one linear coordinate.

Indeed all solutions are analytic, since \(e^t f(y)\) is harmonic in one more variable. The function \(f\) cannot be constant. On a regular patch of \(f\), use \(f\) as one coordinate. The rank assumption makes \(g=h(f)\) there, with \(h\) analytic. If \(h\) is affine on any open interval in the patch, the constant term must vanish by the equations, contradicting independence by analytic continuation. Shrink the patch so \(h''\ne0\). Then
\[
 |\nabla f|^2=b(f),\qquad b(s)=\frac{s h'(s)-h(s)}{h''(s)}>0 .
\]
The unit normal \(n=\nabla f/\sqrt{b(f)}\) is itself a gradient, of a primitive of \(1/\sqrt b\) evaluated at \(f\). Its derivative is symmetric and \((Dn)n=0\) by unit length. Its flow therefore consists locally of straight lines.

Parametrize a small connected regular level patch by points \(z\), with normal coordinates \(z+t n(z)\). The restrictions \(U(t),V(t)\) of \(f,g\) are independent of \(z\) for small \(t\), since \(U'=\sqrt{b(U)}\) with common initial value and \(V=h(U)\). At fixed \(z\) let \(S\) be \(Dn(z)\) on the tangent plane and \(P(t)=\det(I+t S)\). The volume factor in these coordinates relative to initial surface area times \(dt\) is \(P(t)\) near zero, by differentiating the coordinate map. Since \(\partial_t\) is unit normal to each slice, the equations become
\[
 (P U')'+P U=0,\qquad(P V')'+P V=0.
\]
Thus \(P(t)(U V'-V U')\) is constant. The constant cannot vanish, since on an interval with \(U\ne0\) a zero Wronskian would give \(V=cU\), hence proportional functions on an open patch. For fixed \(z\) the restrictions along the entire straight line are real analytic on all of \(\mathbb R\), so the constant identity extends even across possible singularities of the coordinate map. Any nonzero eigenvalue of the real symmetric \(S\) would give a real root of \(P\), impossible. Thus \(S=0\) at each \(z\). The normal is constant on the patch, and \(f\) locally depends on a single linear coordinate. Its derivatives in perpendicular directions vanish globally by analyticity. This proves the lemma.

### 9.2. Almost sure full rank

On almost every ergodic component the conditional covariance of the original fields is \(C\) by §§3 and 8. This extends by differentiation to all fixed observations. Indeed local suprema of each derivative have finite second moments under the limit, by the derivative second-moment bounds on the shells, local Sobolev estimates and lower semicontinuity. Countably many balls and derivative orders give the required integrability on almost every component. One may first extend the value covariance from dense sites by continuity and then differentiate under the expectation.

Put \(f(y)=L_yF\), \(g(y)=K_yF\). The matrix of spatial averages of \(f^2,fg,g^2\) over growing balls converges in probability on each such component to the positive definite Berry matrix. The same holds for the spatial average of \(\nabla f\,\nabla f^{\mathsf T}\) with limiting matrix
\[
 \int_{S^{d-1}}\omega\omega^{\mathsf T}
       |L(e^{i\omega\cdot(\cdot)})|^2\,d\sigma(\omega).
\]
This too is positive definite, since the continuous weight is positive on some open set. For the averages one need only use the mean ergodic theorem in its elementary form. In \(L^2\) the closed span of differences of translates is the orthogonal complement of invariant functions. Averages of a difference tend to zero in norm by the vanishing relative volume of the boundary strip. Approximate integrable observables by bounded ones and use contraction in \(L^1\).

Passing to a further sequence of radii gives almost sure convergence of both matrices. Proportional functions or a vanishing function would make the first matrix singular at every radius. Dependence of \(f\) on just one linear coordinate would make the second singular at every radius. Singularity is closed. Hence the deterministic lemma implies that some two-by-two minor of the differential is nonzero somewhere almost surely. Analyticity makes the rank two almost everywhere. Here we use the elementary zero-set property of a nonzero analytic function, obtained locally by slicing in a direction with some nonvanishing derivative and applying the one-variable result and Fubini.

### 9.3. From rank to total variation

For clarity, if smooth maps \(H_n\to H\) in \(C^1_{\rm loc}(\mathbb R^d,\mathbb R^2)\) and \(H\) has rank two almost everywhere, their pushforwards of any fixed smooth compactly supported probability density converge in total variation to an absolutely continuous measure. Cover the regular set by coordinate neighborhoods where the map augmented by \(d-2\) unchanged coordinates is a diffeomorphism. One can take small convex balls on which the augmented derivative, after multiplication by a fixed inverse linear map, differs from identity by less than \(1/2\) in operator norm, also for all large \(n\). The maps are then injective with a uniform lower Lipschitz bound. A finite subcover of a compact regular subset and smooth cutoffs decompose the density into pieces supported strictly inside these balls, leaving arbitrarily small mass. For each piece use change of variables in the augmented map. The inverse functions converge at each point interior to the limiting image by the local inverse theorem (or the contraction mapping applied on a smaller ball about its preimage). Off the image, compact support inside the chart makes the densities eventually zero. Jacobians are bounded away from zero and images of the supports lie in a common compact set. Dominated convergence gives convergence in \(L^1\), preserved under projecting to two coordinates. Let the omitted mass tend to zero.

By the standard Skorokhod representation theorem on the Polish space \(C^\infty_{\rm loc}\), couple the convergent field laws to converge almost surely there. Apply the preceding fact sample by sample to \(y\mapsto (L_yF_m,K_yF_m)\) and its limit, using §9.2. Integrate the total variation bound by dominated convergence. Mixing over the auxiliary \(y\) has left each unconditional law unchanged by stationarity. This proves (28). For two distinct sites \(|C(u-v)|<1\) since the corresponding phase is nonconstant on the sphere. A positive-variance scalar can always be augmented since the first derivatives at zero already have a positive definite \(d\)-dimensional covariance matrix. Finally the sequential uniform assertion follows by tightness and extraction of a convergent field subsequence, since the limiting density assigns vanishing mass to sets of vanishing volume.

## 10. An equivalent averaged target and the open boundary

In either dimension, let \(\mu_m\) be the field law and let \(\bar\mu_J\) be its probability average over the first \(J\) **distinct** represented energies. The same smooth tightness proof works uniformly over all energies and dimensions with \(d\) fixed. The density-one Berry assertion is equivalent to \(\bar\mu_J\Rightarrow\mu_{\rm Berry}\). Here is the short argument, included to specify which averaging step still matters.

The forward implication follows by averaging bounded continuous tests. Conversely take the compact closure of the laws by tightness. Every limit of their empirical distributions (probabilities on this compact set of laws) has barycenter \(\mu_{\rm Berry}\) if the averaged assertion holds. All laws in the closure are stationary. The Berry law is ergodic because its covariance tends to zero, giving mixing first for finite Gaussian cylinders by characteristic functions and then for all events by approximation. Thus it is extreme among stationary probabilities. Indeed any two-term convex decomposition has invariant Radon–Nikodym derivatives with respect to it, hence constant ones. If the empirical limit were nontrivial, some test from a countable separating family would have nonconstant law-integral. Splitting at an intermediate value would give a nontrivial two-term decomposition of the barycenter. Therefore the empirical distributions converge to a point mass at the Berry law. This is convergence in density in any compatible weak metric, and the nested-set argument of §8.3 extracts a density-one sequence.

In dimension four, **every limit of the averages** already has covariance \(C\), fourth moment bounded by an absolute constant and the component covariance conclusion, without choosing \(\alpha\). Indeed (23) gives uniform integrability at order two for the mixtures. Angular convergence in density gives convergence of their covariances. For the ball average of \(F_m(y+u)F_m(y+v)\) centered at \(C(u-v)\), the second moment under the mixture is bounded by \(O(T^{-2})\) plus the prefix average of \(|C_m(u-v)-C(u-v)|^2\), which tends to zero by boundedness and angular convergence in density. Apply lower semicontinuity and conditional expectation as before. In dimension three the uniform bounds of Theorem 1 and the prelimit moment calculations give the same conclusions through fourth order for every limit of the averages, including the Wick identities.

Theorems 1–5 are partial results. They give constraints on the laws in the question and, in (28), a stronger mode of convergence **conditional on a field subsequence converging**, without identifying its limiting law. In particular absolute continuity in two coordinates and the moment identities do not supply the characteristic functions missing in §7. There is no full Gaussian limit or counterexample claimed in any dimension of the card.
