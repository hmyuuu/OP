# Fixed-depth lower bounds for resonances from arithmetic length spectra

**Partial Result for [PC-14882](https://openrsi.foundation/openrsi-physics/commons/p/PC-014882/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statements

Put \(R=1/h\), \(D_\gamma(R)=N(1/R,\gamma)\) with exactly the closed energy rectangle and multiplicities of the card. Use Lebesgue measure in \(R\). The results concern orientable surfaces \(X=\Gamma\backslash\mathbb H^2\) as in the card with

* \(\delta>3/4\),
* for a fixed totally real field \(K\subset\mathbb R\), every hyperbolic absolute trace \(n\) lies in \(\mathcal O_K\) and satisfies \(|\sigma(n)|\le2\) for every embedding \(\sigma:K\to\mathbb R\) other than the distinguished inclusion.

These conditions cover convex cocompact subgroups of the modular group and of groups derived from quaternion algebras under the dimension restriction. For the latter see [the trace characterization in §3, Theorem 3.1](https://msp.org/apde/2010/3-2/apde-v3-n2-p05-p.pdf). Boundedness at the other embeddings implies the stated bound 2 by considering all powers. Section 8 gives a specific example with \(\delta>5/6\), including a finite certificate.

Write the spectral parameter as \(\lambda=t-i\nu\), so \(s=1/2-i\lambda\). Fix \(0\le b<(1-\delta)/2\) such that all high-frequency resonances have \(\nu\ge b\). One can take \(b=0\) or, by the essential gap theorem, some surface-dependent \(b>0\). Set
\[
 p_0=2\delta-\tfrac32,\qquad p=p_0+2b,\qquad I=[T,T+H].
\]
All estimates are uniform in the stated ranges for sufficiently large \(T\). Constants can depend on the surface and fixed parameters. Each depth is fixed independently of \(T,H\).

**Theorem 1 (first moment).** Suppose
\[
 \gamma>\tfrac32-\delta,\qquad T^\kappa\le H\le T,\qquad
 \frac{\delta}{3\delta-1}<\kappa\le 1 .
\]
Then
\[
 \boxed{\quad \frac{1}{H}\int_I D_\gamma(R)\,dR\ \gg T^p .\quad} \tag{1}
\]
In particular, already the *unweighted* count of poles of frequency in \([T,2T]\) in a fixed strip \(\nu\le V\), for any \(V>3/4-\delta/2\), is \(\gg T^{2\delta-1/2+2b}\). This exponent exceeds one. The proof yields an oscillatory spectral asymptotic for integral traces as well (§4).

**Theorem 2 (individual windows).** Fix \(0<\alpha\le1\) and allow every \(T^\alpha\le H\le T\).

1. For \(\gamma>\delta/\alpha-p_0\),
   \[
   \left(H^{-1}\int_I D_\gamma(R)^2\,dR\right)^{1/2}\gg H^p. \tag{2}
   \]
2. For \(\gamma>2\delta/\alpha-p_0\) there is a \(c>0\) such that, for every \(\epsilon>0\),
   \[
   |\{R\in I:D_\gamma(R)\ge cH^{p/2}\}|\gg_\epsilon H^{1-\epsilon}. \tag{3}
   \]
3. For \(\gamma>6\delta/\alpha-p_0\) and every \(0<q<p/6\),
   \[
   \boxed{\quad |\{R\in I:D_\gamma(R)\ge H^q\}|\gg_q H .\quad} \tag{4}
   \]
   This gives a positive proportion even in each interval of any prescribed polynomial length, with depth allowed to depend on that power.

For instance, on the surface of §8, take \(H=T\) and \(b=0\). Depth \(\gamma=1\) suffices for an average \(\gg T^{1/6}\), depth 2 for a set of measure \(\gg_\epsilon T^{1-\epsilon}\) of centers with count \(\ge T^{1/12}\), and depth 6 for a positive fraction with count \(\ge T^{1/36}\). A set of measure \(m\) also gives \(\gg m\) centers spaced at least 2 apart by maximal packing. For large \(T\) their counted frequency windows are disjoint.

**Scope.** We have \(p<\delta-1/2\) under our choice of \(b\). None of these estimates gives a positive lower bound for \(R^{-\delta}D_\gamma(R)\), nor a limit. The results use arithmetic structure and leave the general card open.

### Relation to prior work

The starting point is [Lower bounds for resonances of infinite-area Riemann surfaces](https://msp.org/apde/2010/3-2/apde-v3-n2-p05-p.pdf), abbreviated [W]. Its Theorem 1.3 gives a sequence of disks in a logarithmically growing region with exponent \(2\delta-3/2-\epsilon\). Its §3 already treats a shorter averaging interval and a second moment. We use that separation idea in (2). The central additions here are a phase chosen from the trace field for the first moment, and fourth-moment bounds for *sums* of lengths combined with frequency localization for (3)–(4). These give fixed-depth counts and quantitative abundance. The [essential-gap lower bound](https://arxiv.org/pdf/1011.6264), Theorem 1.2, establishes infinitude of poles in specified strips. The [Fourier-decay counting theorem](https://arxiv.org/pdf/2610.17276), Theorem 1.2, concerns upper bounds. Priority is a literature assessment, subject to further review.

## 2. Inputs, coordinates and the positive length measure

Here are the external spectral inputs used below.

* By [W], §1 and (3) in §2, there are \(O((1+r)^2)\) resonances in \(|\lambda|\le r\), and the positive-time wave trace below holds. The finitely many poles with \(\nu<0\) are eigenvalues at \(t=0\), the leading one simple at \(s=\delta\). See also [the spectral summary in §1](https://arxiv.org/pdf/2610.17276) and [the essential gap theorem, Theorem 1](https://arxiv.org/pdf/1612.09040).
* In each fixed depth \(V\), the number with \(|t-u|\le1,\ \nu\le V\) is \(O_V((1+|u|)^\delta)\). See [Fractal Weyl laws for asymptotically hyperbolic manifolds](https://arxiv.org/pdf/1206.2255), Theorem 1 and the correspondence on p. 3, or [the local bounds (1.3)–(1.5)](https://arxiv.org/pdf/1512.00836). Conjugation gives both signs of \(t\).
* For the short-interval range of (1) only we use [arXiv:2301.03023v3](https://arxiv.org/pdf/2301.03023), Theorem 1.1. For fixed \(0\le v<(1-\delta)/2\), and \(Y\ge1\),
  \[
   \#\{ |t|\le Y,\ 0\le\nu\le v\}\ll_\epsilon Y^{3\delta-1+4v+\epsilon}. \tag{5}
  \]
  This is its cumulative bound at \(\sigma=1/2-v\). At the endpoint the local bound suffices. For \(H\asymp T\) and all of Theorem 2 this input is unnecessary.

We use standard elementary group and number theory, and the one-dimensional stationary phase theorem for the optional asymptotic. Details of the estimates for the lower bounds are included.

In these conventions the outgoing branch near energy 1 is
\[
 z=R^{-2}(\tfrac14+\lambda^2)
   = R^{-2}(t^2+\tfrac14-\nu^2-2it\nu),\qquad t>0.
\]
It comes from \(\operatorname{Im}\lambda>0\), and the change is locally biholomorphic, preserving pole multiplicities. For fixed \(2V<\gamma\), each pole with \(0\le\nu\le V\) and \(|R-t|\le 1/4\) is counted for large \(R\). Indeed \(|t^2-R^2|\le R/2+1/16\) and \(2t\nu\le 2V(R+1/4)\). Conversely the rectangle implies \(t^2\ge R^2-R-1/4\), then \(\nu=O_\gamma(1)\), then \(|t-R|\le 1/2+O_\gamma(R^{-1})\). This proves the disjointness assertion and avoids any assumption on poles on a moving edge.

Let \(u\) denote length. Define the atomic measure, with the primitive geodesic convention of [W],
\[
 dG(u)=\sum_{\ell\ {\rm primitive}}\sum_{j\ge1}
  \frac{\ell}{2\sinh(j\ell/2)}\,d\delta_{j\ell}(u).
\]
Here the outer sum is over geodesics, including multiplicities. For smooth \(\phi\) supported compactly in \(u>0\), [W, (3)] with zero cusps gives
\[
 \int\phi\,dG
 =\sum_{\lambda}\int\phi(u)e^{-\nu u-it u}\,du+\int B(u)\phi(u)\,du,\qquad
 B(u)=\frac{\operatorname{area}(\mathrm{core})}{4\pi}
        \frac{\cosh(u/2)}{\sinh^2(u/2)} . \tag{6}
\]
The frequency in [W] has the opposite sign. Indeed its exponential in this notation is \(e^{(s-1/2)u}\). For the multiplicity convention see also [Wave 0-Trace and length spectrum, (1.1) and Theorem 1.1](https://arxiv.org/pdf/math/0606223). All spectral sums count resonance multiplicities. In particular \(B=O(e^{-u/2})\) for \(u\ge1\). Test functions here avoid the origin.

### A length estimate on shrinking intervals

For \(f\ge0\) smooth, compactly supported, nonzero, \(L=2\log T+O(1)\), \(T^{-\eta}\le w\le 1\), and
\[
 0\le\eta<\frac{2\delta-1}{3\delta-1}<\tfrac12,
\]
one has, uniformly,
\[
 \int f((u-L)/w)\,dG(u)
 = (1+o(1))\int f((u-L)/w)e^{(\delta-1/2)u}\,du
 \asymp wT^{2\delta-1}. \tag{7}
\]
To prove this, separate the leading eigenvalue in (6). The other finitely many eigenvalues are smaller by a fixed power. For \(0\le\nu\le4\), integration by parts gives \(O_J(w T^{-2\nu}(1+w|t|)^{-J})\) per pole. Partition \([0,v_*]\), \(v_*=(1-\delta)/2\), into finitely many intervals \([v,v']\) of mesh at most \(d\). Use (5), summing dyadically above \(w^{-1}\) with \(J\) large. After division by \(w\) each contribution is
\[
 \ll T^{-2v+\eta(3\delta-1+4v'+\epsilon)}
 \le T^{\eta(3\delta-1+4d+\epsilon)} .
\]
This is \(o(T^{2\delta-1})\) for small enough \(d,\epsilon\). For \([v_*,4]\) use the local bound summed up to \(Y\), with exponent \(1+\delta=3\delta-1+4v_*\), and the same estimate. For \(w\) bounded below, use just the local bound throughout. More generally, without (5) the local bound alone gives (7) for \(\eta<(2\delta-1)/(1+\delta)\), by bounding all depths through 4 together by \(O(w\, w^{-(1+\delta)})\). For \(\nu\ge4\), the same integration by parts on the rescaled variable gives a bound
\[
 C_J w e^{-\nu(L-C_f)}(1+\nu)^J(1+w|t|)^{-J}.
\]
Split depth into layers \(4+j\le\nu<5+j\), \(j\ge0\). The exponential is \(O(T^{-8}e^{-j})\) for large \(T\). On each layer the quadratic bound summed on \(|t|\lesssim 1/w\) and dyadic tails costs \(O((1+j)^2 w^{-2})\) against the frequency weight, so all polynomial factors are summable. The smooth term is \(O(w/T)\). This proves (7) without a short-interval prime geodesic assumption.

## 3. A phase adapted to traces — proof of Theorem 1

There is a fixed \(a>0\) in \(\mathcal O_K\) for which every absolute trace \(n\) satisfies
\[
 \|a n\|_{\mathbb R/\mathbb Z}\le1/16.
\]
For \(K=\mathbb Q\) take \(a=1\). Otherwise choose a nonzero algebraic integer with all nondistinguished embeddings smaller in absolute value than \(1/(32([K:\mathbb Q]-1))\), and choose its sign. This follows by the lattice pigeonhole principle on the Minkowski embedding of \(\mathcal O_K\), taking the first coordinate arbitrarily long. Now use integrality of the field trace of \(an\). For every atom \(u\),
\[
 n=2\cosh(u/2)=e^{u/2}+e^{-u/2}.
\]
Thus \(F(u)=2\pi a e^{u/2}\) satisfies \(\operatorname{Re}e^{iF(u)}\ge1/2\) on all sufficiently long atoms. It also satisfies \(F'=F/2,\ F''=F/4\).

Let \(U=T+H/2,\ L=2\log(U/(\pi a)),\ w=H/T\). Use (7) with \(\eta=1-\kappa\). Take \(f\) as there, supported in \((-1/64,1/64)\). On the support of \(\phi(u)=f((u-L)/w)e^{iF(u)}\) one has \(|F'(u)-U|\le H/16\) and \(F''\asymp T\). By (7) the real part of the left side of (6) is \(\gg wT^{2\delta-1}\). The smooth term is negligible.

We record the spectral estimates explicitly. Put \(J_I=[T+H/4,T+3H/4]\). For \(t\in J_I\), \(0\le\nu\le4\), the integral per pole has modulus at most
\[
 C T^{-1/2} T^{-2\nu}. \tag{8}
\]
Indeed the amplitude has supremum plus total variation \(O(T^{-2\nu})\). The interval \(|F'-t|\le\sqrt T\) has length \(O(T^{-1/2})\). Integrate by parts once on the two remaining pieces, using monotonicity of \(F'-t\).

For \(t\notin J_I\) and \(\nu\le4\) we have \(|F'-t|\gg H+|t-U|\). In \(y=(u-L)/w\) the phase derivative is bounded below in modulus by \(c w(H+|t-U|)\), while every higher derivative is \(O_j(Tw^2)\), hence \(O_j(w(H+|t-U|))\). Repeated integration by parts costs
\[
 \ll_J wT^{-2\nu}[w(H+|t-U|)]^{-J}.
\]
The sum is \(O_A(T^{-A})\) for each fixed \(A\), since \(wH\ge T^{2\kappa-1}\), \(\kappa>1/2\), and there are \(O(T^2)\) poles here up to \(|t|\le 4T\), with polynomial growth on dyadic tails. This includes the finite eigenvalues. For \(\nu>4\), take the absolute bound \(O(w e^{-\nu(L-C)})\) up to \(|t|\le4T\), and on larger \(|t|\) use the same integrations with the extra amplitude factor \((1+\nu)^J\) and exponential \(e^{-\nu(L-C)}\) in place of \(T^{-2\nu}\). The total is \(O(wT^{-6})\) by quadratic growth, summing first in unit depth layers. This argument for deep poles also works with any fixed sufficiently large cutoff.

Choose
\[
 \tfrac34-\tfrac\delta2 < V < \min(4,\gamma/2).
\]
The local upper bound and (8) show that the part in \(J_I\) with \(V<\nu\le4\) is \(O(HT^{\delta-1/2-2V})=o(wT^{2\delta-1})\). Consequently
\[
 \sum_{t\in J_I,\ 0\le\nu\le V} T^{-2\nu}\gg H T^{2\delta-3/2}. \tag{9}
\]
Each term is at most \(T^{-2b}\). Each pole contributes to the exact count throughout the interval \([t-1/4,t+1/4]\subset I\). Integration proves (1).

## 4. An oscillatory asymptotic when traces are integral

This additional statement is independent of the arguments in §§5–7. Suppose \(K=\mathbb Q\), \(a=1\), and let \(f\in C_c^\infty(\mathbb R)\) be fixed. For any fixed \(V>3/4-\delta/2\),
\[
\begin{aligned}
 &\sum_{t>0,\ 0\le\nu\le V}
 f(2\log(t/T)) \left(\frac{t}{\pi}\right)^{-2\nu}
 \sqrt{\frac{4\pi}{t}}\,
 \exp\!\left(i\left[2t-2t\log(t/\pi)+\frac{\pi}{4}\right]\right)\\
 &\hspace{12mm}=
 (T/\pi)^{2\delta-1}\int_{\mathbb R}f(y)e^{(\delta-1/2)y}\,dy
 +o(T^{2\delta-1}).
\end{aligned} \tag{10}
\]
Indeed take \(L=2\log(T/\pi)\) and test (6) with \(e^{iF(u)} f(u-L)\). On the length side \(e^{iF(u)}=1+O(T^{-1})\) at the atoms, so (7) with \(w=1\) gives the right side, by linearity and domination by a fixed nonnegative smooth majorant. The proof of §3 discards frequencies outside an enlarged compact band \(t/T\in[c,C]\subset(0,\infty)\) containing all possible stationary ratios in its interior, and depths beyond \(V\) (increase the auxiliary cutoff 4 if needed). On the band apply one-dimensional stationary phase with large parameter \(T\), variable \(y=u-L\), phase \(2e^{y/2}-(t/T)y\) and amplitude \(e^{-\nu y}f(y)\). The critical point is \(y=2\log(t/T)\) with second derivative \(t/(2T)\). The standard expansion has remainder \(O(T^{-3/2}T^{-2\nu})\) including the extracted depth factor, uniformly by compactness of the ratios and depths and nondegeneracy. One can take a single enlarged \(y\)-interval containing all critical points, extending the smooth amplitude by zero. The summed error \(O(T^{\delta-1/2})\) is smaller than the displayed scale. This proves (10), which retains a phase and a depth weight absent from the card.

## 5. Moments of the length sum

In the rest of the proof let \(M\to\infty\), \(L=2\log M\), and fix a nonzero nonnegative \(\psi\in C_c^\infty((0,1))\). First take \(W(u)=\psi(u-L)\). Later we will allow
\[
 W(u)=\int_{[0,1]^k}\psi(u-L-y_1-\cdots-y_k)\,dy_1\cdots dy_k . \tag{11}
\]
Write \(dG=\sum_u g_u\,d\delta_u\) after grouping equal lengths. Set
\[
 a_u=g_u W(u),\qquad S(r)=\sum_u a_u e^{iru},\qquad E=\sum_u a_u^2 .
\]
For \(k=0\), (7) gives \(\sum a_u\gg M^{2\delta-1}\). The absolute traces \(n\) are uniformly separated since the norm of a nonzero difference is a nonzero integer and the other conjugates are bounded. Thus there are \(O(M)\) lengths and their spacing is \(\gg1/M\). In particular
\[
 E^{1/2}\gg M^{p_0}. \tag{12}
\]

We use the following elementary averaging facts. Fix a smooth probability density supported in the interior of \(J_I\), obtained by scaling a fixed bump by \(H\). Denote expectation against it by \(\mathbb E\). For frequencies separated by \(\Delta\), the mean square of their exponential sum is between \(1/2\) and \(2\) times the sum of squared coefficient moduli when \(H\Delta\) is sufficiently large. Indeed the kernel is 1 on the diagonal and bounded off it by \(C(1+H|x-y|)^{-2}\). Each off-diagonal row sum is \(O((H\Delta)^{-2})\) by ordering, and one uses \(2|cd|\le |c|^2+|d|^2\). If instead every interval of length \(1/H\) contains at most \(D\) frequencies with repetitions, the upper estimate holds with factor \(C'D\) by the same row sums in bins. These arguments allow translation of the band by arbitrary \(T\).

We need two fourth-moment estimates.

**Narrow length interval.** When \(k=0,\ M=H^{1/2}\), we have
\[
 \mathbb E|S|^2\asymp E,\qquad
 \mathbb E|S|^4\ll_\epsilon H^\epsilon E^2 . \tag{13}
\]
To see the second claim, take traces \(n,m\asymp M\) corresponding to \(u,v\). Then
\[
 e^{(u+v)/2}=nm+O(1).
\]
In any bin of width \(1/H\) in \(u+v\), the left side varies by \(O(M^2/H)=O(1)\). The products \(nm\) are uniformly separated when distinct by the norm argument. For each possible product there are \(O_\epsilon(M^\epsilon)\) ordered pairs. Here and below we use the following elementary number field estimate.

In a fixed number field the number of ideal divisors of a nonzero integral principal ideal of absolute norm \(\le Z\) is \(O_\epsilon(Z^\epsilon)\). Indeed at most the field degree many prime ideals lie over each rational prime, so the ordinary divisor bound to that degree suffices. The ordinary bound follows by absorbing \(e+1\) into \(p^{\epsilon e}\) for all sufficiently large primes and using constants at the remaining finitely many primes. For any such divisor ideal, generators bounded by a fixed power of \(Z\) in every embedding have \(O((1+\log Z)^{[K:\mathbb Q]})\) possibilities. Each modulus is also bounded below by an inverse power by the norm. Partition their logarithms into unit cubes. In one cube the ratios are units with bounded conjugates, a finite set by lattice discreteness. Apply this with \(Z\) a large constant times \(M^2\) to \((n)\mid(nm)\). The bin estimate for \(S^2\) now proves (13).

**Broad length interval.** Given \(0<\rho<1/6\), set
\[
 M=H^\rho,\quad k=\lfloor c_0\log H\rfloor,\quad
 A=C M e^{k/2},\quad D=A/M ,
 \qquad 6\rho+4c_0<1,\quad c_0<4\rho, \tag{14}
\]
with \(c_0>0\) and an absolute constant \(C\) large enough that \(x=e^{u/2}\in[M,A]\) on the support of (11). We claim
\[
 E^{1/2}\gg M^{p_0},\qquad
 \mathbb E|S|^2\asymp E,\qquad \mathbb E|S|^4\ll E^2. \tag{15}
\]
For the first assertion apply (7) to each translate in (11) with the weight \(e^{-u/4}\) (absorb the bounded-offset exponential in \(\psi\)). All centers tend uniformly to infinity. This gives
\[
 \sum a_u e^{-u/4}\gg M^{p_0}
 \left(\int_0^1 e^{p_0 y/2}\,dy\right)^k .
\]
The parenthesis exceeds 1. On the other hand \(\sum_{W(u)\ne0}e^{-u/2}\ll 1+k\) by trace spacing in unit length intervals. Cauchy–Schwarz proves the bound. The second assertion follows from spacing \(\gg A^{-1}\). The rest of the proof of (15) occupies §6.

## 6. Pair frequencies for the broad interval

### Separation of distinct sums

For \(x=e^{u/2}, y=e^{v/2}\) put \(n=x+x^{-1},\ m=y+y^{-1}\). Then
\[
 Q=xy+(xy)^{-1},\quad P=x/y+y/x
\]
are the roots of
\[
 z^2-nm z+(n^2+m^2-4)=0 . \tag{16}
\]
Under nondistinguished embeddings both roots have bounded modulus, since the conjugates of \(x,y\) there are on the unit circle. At the real place \(Q\gg M^2,\ Q\ll A^2,\ P\ll D\). Thus the large and small roots lie in disjoint ranges for large \(H\) since \(D=o(M^2)\) by (14).

Compare two pairs with \(Q\ne Q'\). If the polynomials have no common root their resultant
\[
 (Q-Q')(Q-P')(P-Q')(P-P')
\]
is a nonzero algebraic integer of \(K\), bounded at all other places, hence bounded below in absolute value here. Thus \(|Q-Q'|\gg A^{-4}D^{-1}\). If they share the small root, subtraction in (16) puts that root in \(K\), and both large roots are in \(\mathcal O_K\). Then \(|Q-Q'|\gg1\) by the norm argument. As \(Q=2\cosh((u+v)/2)\) has derivative \(O(A^2)\) in \(u+v\), distinct sums have spacing at least \(c A^{-6}D^{-1}\), in particular \(\gg A^{-6}D^{-2}\). By (14) the product of this last bound with \(H\) tends to infinity.

### A bound for each atom

We show
\[
 g_u\ll_\epsilon e^{\epsilon u}\qquad(\epsilon>0). \tag{17}
\]
All conjugacy classes of the given length have representatives whose axes meet a fixed compact set, by compactness of the convex core. Such matrices have entries \(O(e^{u/2})=O(n)\) in any fixed basis, by conjugating the diagonal translation with bounded matrices. Choose the sign to have trace \(n\). Each class accounts for at most a constant times \(u e^{-u/2}\) in (6), since the centralizer on its axis is cyclic by discreteness. It suffices to bound the number of such matrices by \(O_\epsilon(n^{1+\epsilon})\).

Fix a group element \(C_1\) diagonal with entries \(\xi,\xi^{-1}\), \(\xi>1\), in an eigenbasis, and another \(C_2\) with both off-diagonal entries nonzero there, possible by nonelementarity. Work with any lifts in \(\mathrm{SL}_2\), so every product has signed trace in \(\mathcal O_K\), also for the identity lifts. For \(g=(g_{ij})\), the trace of \(C_1g\) has \(O(n)\) possibilities by separation. Along with \(\operatorname{tr}g=n\) this fixes \(g_{11},g_{22}\) by a nonsingular linear system over \(F=K(\xi)\). The diagonal entries of \(C_2\) are fixed in \(F\) by the same argument.

The two traces of \(C_2g,C_1C_2g\) likewise determine the two diagonal entries of \(C_2g\). After subtracting known terms one gets
\[
 U_1=(C_2)_{12}g_{21},\qquad U_2=(C_2)_{21}g_{12}
\]
in \(F\), with a fixed common integer denominator and all conjugates \(O(n)\) by the trace bounds and the fixed linear systems. Their product is the fixed value
\[
 ((C_2)_{11}(C_2)_{22}-1)(g_{11}g_{22}-1).
\]
If nonzero, after clearing denominators the generator estimate in §5 over \(F\) gives \(O_\epsilon(n^\epsilon)\) possibilities. Each determines \(g\). If zero, the matrix shares an endpoint with \(C_1\) and must be diagonal. Indeed conjugation by powers of \(C_1\) in one direction would otherwise give distinct triangular matrices converging in the group of real matrices, contrary to discreteness. This gives (17), including powers and both orientations.

### Exact coincidences

Each \(x\) is an algebraic integer unit quadratic over \(K\). It cannot lie in \(K\), since its other conjugates would all have modulus 1 and its absolute norm would be \(x>1\). If two polynomials (16) are identical their positive trace pairs are identical up to order, by their product and sum of squares. If different polynomials give the same \(Q\), subtraction gives \(Q\in K\). For a pair with \(Q\in K\), the two quadratic fields \(K(x),K(y)\) coincide. Otherwise there would be an automorphism over \(K\) inverting only \(x\), taking \(Q\) to \(P\ne Q\). Moreover \(xy\notin K\) by the same unit norm argument, so this common field is \(K(xy)\), determined by \(Q\).

In each such field there are \(O(1+\log A)\) possible \(x\)'s. Indeed for \(x_1>x_2\) in the field the ratio is a unit \(z>1\), whose other real-place value above the distinguished embedding of \(K\) is \(1/z\), with modulus 1 at all remaining places. Thus \(z+z^{-1}\in\mathcal O_K\) and \(z+z^{-1}-2\gg1\) by taking the norm. This gives a fixed spacing in \(\log x\) independent of the quadratic field.

Group the coefficients of \(S^2\) by identical sums. For sums with \(Q\notin K\), the sum of squares of the grouped coefficients is at most \(2E^2\). For \(Q\in K\) each sum has \(O(1+\log A)\) ordered representations, since fixing \(x\) fixes \(y\). Write \(E_F=\sum_{K(x)=F} a_u^2\). By Cauchy–Schwarz these exceptional sums contribute at most
\[
 C(1+\log A)\sum_F E_F^2
 \ \ll_\epsilon\ (1+\log A)^2 A^\epsilon E.
\]
Here \(W\) is bounded uniformly, and (17) with a suitably small exponent bounds each \(a_u^2\). Since \(E\gg H^{2\rho p_0}\) and \(p_0>0\), this is \(O(E^2)\) by choosing \(\epsilon\) small. Apply the separated-frequency upper estimate of §5 to the grouped sum. This proves (15).

## 7. From moments to the exact windows — proof of Theorem 2

Use \(M=c_1 H\) with \(c_1>0\) sufficiently small for (2), \(M=H^{1/2}\) for (3), and (14) for (4). Write \(M\asymp H^\rho\) with \(\rho=1,1/2\) or a fixed number in \((0,1/6)\), respectively. In (4) choose \(\rho\) sufficiently close to \(1/6\) that \(\rho p>q\) and \(\gamma>\delta/(\alpha\rho)-p_0\), then \(c_0\) as in §6. In all cases choose fixed
\[
 \delta/(\alpha\rho)-p_0 < 2V<\gamma .
\]
This implies \(V>b\) and \(T^\delta M^{-2V}=o(M^{p_0})\). Take \(W\) with \(k=0\) for (2) and (3). Apply (6) to \(W(u)e^{iru}\), \(r\in J_I\). The smooth term is \(O(M^{-1})\) since \(\|W\|_1=\|\psi\|_1\). Writing \(z=-\nu+i(r-t)\), each spectral term equals
\[
 e^{Lz}\left(\int \psi(y)e^{zy}\,dy\right)
        \left(\int_0^1 e^{zy}\,dy\right)^k . \tag{18}
\]

Here is a uniform truncation argument. For \(\nu\ge0\), the last factor in modulus is bounded by \(\min(1,2/|r-t|)^k\) (use 1 at equality of frequencies). The middle integral is \(O_J((1+\nu)^J(1+|r-t|)^{-J})\) by integration by parts. For \(\nu\ge V_1>V\) the total is \(\ll T^2 M^{-2V_1}\) by quadratic counting in unit bins of \(t-r,\nu-V_1\), absorbing the polynomial in depth by \(M^{-2(\nu-V_1)}\). Take \(V_1\) large so this is negligible. For \(V<\nu<V_1\) use the fixed-depth local bound in the frequency bins to get \(O(T^\delta M^{-2V})=o(M^{p_0})\). The finitely many \(\nu<0\) have \(t=0\), and give \(O_A(T^{-A})\) for any \(A\) by integration by parts, since \(L+k=O(\log T)\).

For \(0\le\nu\le V\) one can also discard \(|t-r|>H^\zeta\), any fixed \(0<\zeta<1\), with error \(o(M^{p_0})\) by choosing \(J\) large depending on \(\alpha,\zeta\). In the broad case one can instead discard \(|t-r|>B_0\) for a large **constant** \(B_0\). Indeed for \(B_0>2\) this costs \(O(T^\delta(2/B_0)^k)\) by the same local bound with \(J=4\). It suffices that \(c_0\log(B_0/2)>\delta/\alpha+1\). In the retained sums \(t\asymp T\), so \(\nu\ge b\). We obtain
\[
 |S(r)|\le o(M^{p_0})+
 C M^{-2b}\sum_{\substack{0\le\nu\le V\\ |r-t|\le B}}(1+|r-t|)^{-4},
 \qquad B=H^\zeta\ \text{or}\ B_0. \tag{19}
\]
All errors are uniform in \(r\). The fixed radius here is the reason for using the growing convolution power in (11).

Partition the frequency line into half-open bins of length \(1/4\), retaining those meeting the \(B\)-neighborhood of \(J_I\). They lie inside \(I\) for large \(T\). Let \(d_j\) count the retained depth range in each whole bin, \(r_j\) its midpoint. Throughout that bin, \(D_\gamma\ge d_j\) by §2. The sum in (19) is bounded by \(C\sum_j d_j(1+|r-r_j|)^{-4}\). Its square integrates over \(J_I\) to at most \(C'\sum_j d_j^2\) by weighted Cauchy–Schwarz and bounded kernel row sums.

For (2), separation and the small choice of \(c_1\) give \(\mathbb E|S|^2\gg E\gg M^{2p_0}\). Since the averaging density is \(O(1/H)\), (19) and the squared estimate imply \(\int_I D_\gamma^2\ge\frac14\sum_j d_j^2\gg HM^{2p}\).

For (3) and (4), the second and fourth moments (13), (15) give
\[
 |\{r\in J_I: |S(r)|\ge c_2 M^{p_0}\}|
 \gg
 \begin{cases}
 H^{1-\epsilon'} &\text{in (3), for any }\epsilon'>0,\\
 H &\text{in (4)} .
 \end{cases}
\]
Indeed the part where \(|S|^2\) is below half its mean contributes at most half the mean, and Cauchy–Schwarz on the complement gives the claim. The threshold constant comes from (12) or (15) and is independent of \(\epsilon'\). For each such \(r\), a bin within \(B+1\) has \(d_j\gg M^p\) by (19) and bounded row sums. Each bin serves a set of measure at most \(2B+2\). For (3) take \(\zeta,\epsilon'>0\) with \(\zeta+\epsilon'\le\epsilon\). For (4) the loss is constant and \(M^p/H^q\to\infty\). Counting the full measure of the disjoint bins proves both assertions.

## 8. A certified example

Use the projective images of
\[
 A=\begin{pmatrix}1&2\\0&1\end{pmatrix},\qquad
 B=\begin{pmatrix}1&0\\2&1\end{pmatrix}.
\]
The subgroup they generate is free on \(A,B\) and is the three-cusp group \(\Gamma(2)\), with peripheral generators \(A,B^{-1},(AB^{-1})^{-1}\). See [Proposition 4.2 and the displayed presentation on p. 789](https://afst.centre-mersenne.org/item/10.5802/afst.1751.pdf). Let \(\chi(A)=1,\ \chi(B)=-1\) define an additive character. Its values on the three peripheral generators are \(1,1,-2\), so the kernel contains no parabolic elements.

Take
\[
 \Gamma=\langle A^j B A^{1-j} : -9\le j\le10\rangle .
\]
It lies in this kernel, is torsion free, is non-elementary (the generators at 0 and 1 do not commute), and has infinite index since \(\chi\) is onto. It has integral traces. We use two classical Fuchsian group facts here. Finitely generated Fuchsian groups are geometrically finite, hence in this case convex cocompact by absence of cusps. The Poincaré critical exponent equals the limit-set dimension for such a group, as recalled in [§1 of the arithmetic gap paper](https://arxiv.org/pdf/1011.6264). The quotient has infinite area by the index.

For a word in \(A^{\pm1},B^{\pm1}\), its height is its \(\chi\)-value. A word returning to zero with all prefix heights in \([-10,10]\) belongs to \(\Gamma\). For each letter \(g\) moving \(i\) to \(j\), insert the factor \(A^i g A^{-j}\). These telescope. Each is the identity or one of the displayed generators or inverses.

Here is the finite inequality certified by **verify_all.py**. Let \(S=2^{40}\). For each of the \(4\cdot3^9=78732\) reduced words \(w\) of length 10 put
\[
 n_w=\|w\|_F^2,\qquad
 u_w=\max\{m\in\mathbb Z_{\ge0}:m^6 n_w^5\le S^6\}.
\]
The norm is the Frobenius norm of the integer matrix product. Build a matrix \(P\) indexed by (even height from \(-10\) to 10, preceding letter). For each input column, append each word for which the first letter does not cancel the preceding one and the shifted prefix heights remain within the allowed range. Add \(u_w/S\) to the row at the new height and last letter. With \(e=(0,A)\), the exact calculation gives
\[
 \boxed{\quad 1210805/10^6\ \le\ (P^{16})_{e,e}<1210806/10^6 .\quad} \tag{20}
\]
The computation groups words by first and last letters, total height and minimum and maximum prefix height. These data determine every allowed transition. The integer weights add within each group. The verifier checks the rounding inequality on both sides for every norm and takes 16 integer matrix steps before dividing by \(S^{16}\). A second implementation starts at each even height, prunes invalid prefixes immediately and updates the Gram matrix of the two matrix columns by elementary column operations. It rounds by testing integer bits and agrees with the first construction in all \(44^2\) entries.

Each return path gives an allowed word in \(\Gamma\) of length 160. Concatenations of return paths stay reduced even at the joins. Different word choices are distinct group elements by freeness and the fixed partition into blocks. For the basepoint \(i\in\mathbb H^2\),
\[
 e^{d(i,gi)}\le 2\cosh d(i,gi)=\|g\|_F^2 .
\]
By submultiplicativity of the Frobenius norm, the contribution of a concatenation to the Poincaré series at \(s=5/6\) is at least the product of its exact block weights \(n_w^{-5/6}\), each at least \(u_w/S\). Thus the sum of exact weight products for one return is strictly larger than 1. This finite sum with exponent \(s\) in place of \(5/6\) remains larger than 1 for some \(s>5/6\) by continuity. Arbitrarily many concatenations give divergence at that \(s\). This proves \(\delta>5/6\), including the strict inequality.

## 9. Verification and open boundary

The integer calculation is needed only for the explicit example. The verifier also checks the two identities in (16) as Laurent polynomial identities, an example of an exact repeated sum, the group rewriting, sample energy margins and exponent inequalities. Its deliberate mutations test failures in those checks and in the loop bound. It does not machine-prove the trace formula, spectral input theorems, moment estimates or limiting arguments, and it does not use numerical pole data.

The first moment (1) and the window sets (3)–(4) leave room for a smaller growth exponent than \(\delta\) and for exceptional intervals. Formula (10) has cancellation and depth weights. Neither an asymptotic for the unweighted local count nor a counterexample to the requested positive limit follows here.
