# A signed Euclidean test for the pion–dilaton cone and an anomaly obstruction to a free order parameter

**PC-012444 · Partial Result**

## 1. Scope and claims

Work in the strong sector with electroweak sources switched off. Write \(v=F_\pi\), \(f=F_D\), \(r=v/f>0\). I study the **exact massless limit** of the proposed mechanism. The light fields are three pions and a dilaton, with no other gapless local sector. I assume a flat dilaton potential and the specified leading derivative action, with canonical radial kinetic term,
\[
 {\cal L}_2=\tfrac12(\partial\chi)^2+
 \tfrac{r^2}{2}\chi^2(\partial n)^2,\qquad
 \chi=f e^{-D/f},\quad U=n^0{\bf1}+i\tau^a n^a,\quad n^A n^A=1 .
 \tag{1}
\]
Here \(\tau^a\) are Pauli matrices. At the vacuum \((\chi,n)=(f,e_0)\) the axial transformation with \(T^a=\tau^a/2\) shifts \(v n^a\) by \(v\) times its parameter. The scale improvement in flat space is
\((\eta_{\mu\nu}\Box-\partial_\mu\partial_\nu)\chi^2/6\).
Since \(\chi=f-D+\cdots\), its one-particle term is \(f(\eta_{\mu\nu}q^2-q_\mu q_\nu)/3\) for the \(D\) state. Thus (1) uses the two conventions of the card. Below, the radial fluctuation points along **increasing** \(\chi\).

**From now on all quantities are in units of \(v\)**, including Euclidean coordinates in units of \(v^{-1}\). In particular \(f=1/r\). Define \(K=1-r^2\), the dimensionless tangential sectional curvature at the vacuum. Let \(P^a\) be a Hermitian isovector pseudoscalar normalized to unit pion overlap. Write
\[
 {\cal D}_{XY}(t)=
 \langle(\Delta_E X^a)(t,\boldsymbol 0)(\Delta_E Y^a)(0)\rangle ,
 \qquad \Delta_E=\sum_{\mu=1}^4\partial_\mu^2,
 \tag{2}
\]
at fixed \(a\), without a sum. Use reflection-positive continuation of Hermitian Minkowski operators. For a product at fixed relative positions, differentiate its **common translation**. This is a point correlator in the translation variable, with no spatial integration.

The results are as follows.

1. The simplest test uses a pair of separated bilinears. Let \(S,P^a\) be the scalar and pion components of the same chiral four-vector, with \(\langle S\rangle=1\) in the chosen units. At spatial separation \(L\) put \(T_L=P^a(0) S(\ell)\), \(|\ell|=L\), averaged over \(\pm\ell\). Under the soft matching and clustering conditions in §4,
   \[
    r^2=\frac{\pi^4}{12}\lim_{L\to\infty}\lim_{t\to\infty}
           t^8{\cal D}_{2P-T_L,\,2P-T_L}(t).
   \]
   There is a fixed-\(L\) version for a scaling multiplet. Neither requires knowing its scaling dimension.
2. A three-pion projection gives
   \[
    \liminf_{t\to\infty}\pi^6 t^{10}{\cal D}_{PP}(t)\ \ge\ K^2 .
    \tag{3}
   \]
   A finite-distance bound with explicit remainder is given in (14). For a chiral four-vector source with zero soft pion–dilaton overlap, the lower bound in (3) improves to \(6K^2\).
3. For a bilinear chiral four-vector with nonzero radial response, a separate construction using products at spatial separation \(L\) gives
   \[
    \boxed{r^2=1+\frac{\pi^6}{15}
     \lim_{L\to\infty}\lim_{t\to\infty} t^{10}{\cal D}_{X_L Y_L}(t)} .
    \tag{4}
   \]
   The two operators and their subtractions are specified in §4. This recovers the sign of the curvature. It requires neither a stress-tensor insertion nor an assigned scaling dimension for the bilinear.
4. A mixed quark-number anomaly gives a separate, finite-distance **lower** bound on \({\cal D}_{PP}\). In particular a dimension-one scalar primary with pion overlap cannot furnish this multiplet in an exact unitary conformal theory on a regular symmetry-breaking branch matching the anomaly by the pions alone. There is a quantitative obstruction also for families approaching dimension one, detailed in §§5–7.

The first three statements diagnose grouping at two derivatives. The fourth limits one proposed dynamical explanation of it. These results leave the nonperturbative value of the ratio open for every specific gauge group.

### Inputs and logical status

I assume a local, unitary, parity- and charge-conjugation-invariant relativistic theory, a translation-invariant broken vacuum with unbroken vector isospin, and the usual continuum spectral representation and asymptotic massless particle states. Use state norm \(2E(2\pi)^3\delta^3(\boldsymbol p-\boldsymbol p')\). I use as external results the Källén–Lehmann representation, Euclidean reflection positivity, and on-shell reduction with the usual invariance under local changes of field coordinates. The Euclidean estimates below also follow directly by inserting intermediate states.

I assume the usual low-momentum EFT expansion in this vacuum. Heavy effects are absorbed into matched local coefficients. Higher terms obey derivative counting, including powers times logarithms. More precisely, the leading three-particle form factors below hold up to \(o(1)\) in phase-space mean square as the total energy goes to zero. A vanishing constant two-particle form factor leaves \(O(p^2)\) up to logs. For the equalities of asymptotic coefficients I assume the integrated spectral expansion by this counting, including a higher-multiplicity remainder subleading to the displayed terms. In position space I use the long-distance expansion at separated, noncoincident scaled points. Confinement and EFT validity are hypotheses throughout. The finite-window inequality only needs the stated projected error on that window. Additional assumptions for separated products, anomaly matching and short distances are given where used. No interchange of a family limit with an infrared limit is implicit.

## 2. An angular projection that removes the unknown source term

Put \(n=(\cos\theta,\hat u\sin\theta)\) and choose coordinates
\[
 f+h=\chi\cos(r\theta),\qquad \boldsymbol\phi=\hat u\,\chi\sin(r\theta).
\]
They are nonsingular near the vacuum, with unit tangent normalization. In the radial and polar directions the metric is Euclidean. The excess coefficient of \(d\hat u^2\) is
\(\chi^2[r^2\sin^2\theta-\sin^2(r\theta)]\).
Its leading term is \(-K|\phi|^4/[3(1+h/f)^2]\). Consequently
\[
 {\cal L}_2=\tfrac12[(\partial h)^2+(\partial\phi)^2]
 -\frac{K}{6(1+h/f)^2}
 [\phi^2(\partial\phi)^2-(\phi\cdot\partial\phi)^2]+\cdots ,
 \tag{5}
\]
where the omitted interactions contain at least six pion fields. In particular there is no three-leg vertex and no \(hh\phi\phi\) vertex at this order. The metric at \(K=0\) is exactly flat in these coordinates.

Take any spin-zero source of the indicated quantum numbers. Denote its matched nonderivative terms through degree three by
\[
 X^a=z_X\phi^a+u_X h\phi^a+\tfrac12 d_X h^2\phi^a
            +\tfrac12 C_X\phi^a\phi^2+\cdots .
 \tag{6}
\]
Here and below coefficients are real, with phases of the states fixed by the fields. They can equivalently be defined by soft matrix elements with the pole graph below removed. With two external species \(a,a,b,b\), \(a\ne b\), and all momenta incoming, the four-pion vertex divided by \(i\) from (5) is
\[
 \frac{K}{3}\,[2p_1\cdot p_2+2p_3\cdot p_4
                 -(p_1+p_2)\cdot(p_3+p_4)] .
\]
The first two terms come from the two choices of differentiated pair and the last from the cross term. With one off-shell \(a\) of virtuality \(s\), three massless legs, and \(s_{bb}\) the invariant mass squared of the \(b\) pair, this is \(K(s_{bb}-s/3)\). The extra propagator and vertex give a relative minus sign to the source contact graph. Thus, with \(x=s_{bb}/s\), the soft vacuum-to-particle form factors are
\[
 \begin{array}{ll}
 \phi^a h: &u_X,\\
 \phi^a h h: &d_X,\\
 \phi^a\phi^b\phi^b\ (b\ne a): & C_X-z_X K(x-1/3),\\
 \phi^a\phi^a\phi^a: &3C_X .
 \end{array} \tag{7}
\]
In the last line the three pole terms sum to zero since the three pair invariants sum to \(s\). At this order there are no other graphs. A tree with an additional interaction from (5) would require more external particles. A loop of two-derivative vertices costs at least two extra soft powers by four-dimensional counting.

For clarity, the invariant phase-space convention is
\(
 d\Phi_n=(2\pi)^4\delta^4(q-\sum p_i)\prod d^3p_i/[(2\pi)^3 2E_i].
\)
Rest-frame integration gives \(\Phi_2(s;0,m^2)=(1-m^2/s)/(8\pi)\). Factoring off the pair with measure \(ds_{bb}/(2\pi)\) gives
\[
 \Phi_3(s)=\frac{s}{256\pi^3},\qquad
 d\mu(x)=2(1-x)dx,\qquad
 \mathbb E x=\tfrac13,\quad \mathbb E(x-\tfrac13)^2=\tfrac1{18}.
\]
The projection \(-18\mathbb E[(x-1/3){\cal F}_{abb}]\) therefore tends to \(z_X K\), independent of the direct cubic term. Here the average integrates over the entire normalized three-body phase space, using the indicated marginal for \(x\). This includes the other pair invariant when higher terms depend on it. The sign in (7) matters for this amplitude projection.

## 3. Spectral consequences

In the normalization with one-particle density \(z_X^2\delta(s)\), each continuum contributes \((2\pi)^{-1}\int d\Phi_n\,{\cal F}_X^*{\cal F}_Y\) divided by its identical-particle factorials. The factors for \(abb,aaa,ahh\) are respectively \(2/2!,1/3!,1/2!\), including both choices of \(b\). Thus the two-particle density tends to \(u_Xu_Y/(16\pi^2)\). The three-particle term is
\[
 \rho^{(3)}_{XY}(s)=\frac{s}{512\pi^4}
 \left(\frac{K^2}{18}z_X z_Y+\frac52 C_X C_Y+
                      \frac12 d_X d_Y+o(1)\right).
 \tag{8}
\]
For example \(5/2=1+9/6\). Positivity applies to a diagonal correlator even if higher channels have unknown strength.

The two Laplacians kill the one-pion pole and multiply the continuum by \(s^2\) away from contact. The Euclidean scalar propagator and its moments are
\[
 G_s(t)=\frac1{4\pi^2t^2}\int_0^\infty e^{-u-st^2/(4u)}du,\qquad
 \int_0^\infty s^jG_s(t)\,ds
 =\frac{4^j j!(j+1)!}{\pi^2t^{2j+4}}.
 \tag{9}
\]
The first formula follows by a Schwinger parameter in the Fourier transform of \(1/(p_E^2+s)\), the second by two gamma integrals. In particular the numerical factors at \(j=2,3\) are \(192,9216\). It follows that
\[
 \lim_{t\to\infty}t^8{\cal D}_{XY}=\frac{12}{\pi^4}u_Xu_Y ,
 \tag{10}
\]
and **on the kernel \(u_X=u_Y=0\)**,
\[
 \lim_{t\to\infty}\pi^6 t^{10}{\cal D}_{XY}
 = K^2 z_Xz_Y +45 C_X C_Y+9 d_X d_Y .
 \tag{11}
\]
Indeed, on this kernel the two-body density is \(O(s^2)\) up to logs and the four-body phase space already scales as \(s^2\). The assumed integrated power counting controls the remaining terms. For a leading \(o(1)\) correction one can split the integral at small fixed \(s\), use (9) below the split and exponential suppression above it. Equation (3) follows from (8) and positivity alone by keeping the \(abb\) projection. If \(u_P\ne0\), the left side of (3) is infinite.

### A finite-distance version

Let \(z_P=1\) and suppose on \(0<s\le \lambda^2\) the projected amplitude \(k(s)=-18\mathbb E[(x-1/3){\cal F}_{abb}(s)]\) satisfies \(|k(s)-K|\le e_\lambda\). The same isospin convention is used for both \(b\)'s. Orthogonal projection in \(L^2(d\mu)\) gives
\[
 \rho_{PP}(s)\ \ge\ \frac{s}{9216\pi^4} (|K|-e_\lambda)_+^2 .
 \tag{12}
\]
For \(t\lambda\le1\), restricting (9) to \(u\ge1/2\) gives
\[
 G_s(t)\ge \frac{e^{-1}}{4\pi^2t^2}>\frac1{12\pi^2t^2}
 \quad(0<s\le\lambda^2).
 \tag{13}
\]
Integrating \(s^3\) gives
\[
 \boxed{|1-r^2|\le e_\lambda+
       \frac{\sqrt{442368}\,\pi^3 t}{\lambda^4}
          \sqrt{{\cal D}_{PP}(t)}} .
 \tag{14}
\]
Thus a right side at most \(19/100\) suffices for the ten-percent target. This is an implication, with no assumed numerical estimate of the remainder. For a sequence with \(e_\lambda\le B\lambda^{2\alpha}\) on a common window, \(\alpha>0\), and \({\cal D}_{PP}(t)\to0\) at fixed \(t>0\), the bound forces \(r\to1\). Taking \(\lambda={\cal D}_{PP}(t)^{1/(4\alpha+8)}\) once small gives \(|K|=O({\cal D}_{PP}(t)^{\alpha/(2\alpha+4)})\). At a zero of the norm take \(\lambda\downarrow0\) directly.

## 4. A signed test using only the strong-sector chiral multiplet

Use a real chiral four-vector \(M=(S,P^a)\), for example the renormalized \((\bar q' q',\bar q'i\gamma_5\tau^a q')\) with a common normalization and a choice of orientations. Assume nonzero pion overlap and choose \(z_P=1\). Chiral equivariance fixes its zero-derivative matching to \(g(\chi)n^A\) since the stabilizer of each \(n\) fixes just its span. This uses the full scalar, including its vacuum value. Thus \(g(f)=1\). No power-law ansatz for \(g\) is needed.

For any such four-vector with arbitrary \(z=g(f)\), put \(p=|\phi|\). Using \(\chi=\sqrt{(f+h)^2+p^2}\) and \(\theta=\arctan(p/(f+h))/r\) gives
\[
 \frac{X^a}{\phi^a}
 =\frac{g(f+h)}{1+h/f}
   +p^2\left(\frac{g'(f)}{2f}-\frac{z}{3f^2}-\frac z6\right)
   +O(hp^2,p^4)
\]
at zero derivatives, with the quotient interpreted as the common coefficient. In particular
\[
 u=g'(f)-z/f,\quad
 d=g''(f)-2g'(f)/f+2z/f^2,\quad
 C=u/f-zK/3 .
 \tag{15}
\]
For \(u=0,z=1\), (11) becomes \(6K^2+9d^2\). The value \(6K^2\) is attained for \(g(\chi)=\chi/f\) to second order at \(f\). This observation does not assert that a microscopic bilinear has that matching.

### 4.1 Matching separated products

At a common time take \(\ell\) spatial of length \(L\). Besides \(T_L^a=P^a(0)[S(+\ell)+S(-\ell)]/2\), use the even products
\[
 A_L^a=P^a(0)\sum_{A=0}^3 M^A(+\ell) M^A(-\ell),\qquad
 B_L^a=\tfrac12 P^a(0)\sum_{b=1}^3 P^b(+\ell)P^b(-\ell).
 \tag{16}
\]
An average over spatial directions is allowed. These are gauge singlets made from separated gauge singlets. \(A_L\) is the pion component of a chiral four-vector. \(B_L\) is only required to transform under vector isospin.

The following inputs make precise what is needed from locality and clustering.

* At each fixed \(L\), use the soft expansion of the products as sources at their center. The undifferentiated coefficients obey (6), and their matching as functions of constant background fields respects chiral symmetry. The first derivative correction is at least quadratic in soft momenta. In covariant matching the only displacement is \(\ell\), and a scalar term linear in momentum would be odd under \(\ell\to-\ell\). Terms with \(\ell\) can grow with \(L\). No uniform momentum expansion in \(L\) is used.
* Use the expectation in constant nearby vacua for the undifferentiated matching in the coordinates of (5), with soft external-leg graphs treated as in (7). For formulas taking \(L\to\infty\), assume the expectation of the separated product clusters into the product of the expectations with convergence of derivatives through the required order, two for \(T_L\) and three for (4). In the derivative expansion unsuppressed products arise with no exchanged fluctuation, while a massless contraction across the separation is \(O(L^{-2})\). The differentiable clustering assumption makes explicit the control required beyond this power count.

For extended products the spectral insertion at a time separation is still a sum over states. Its leading soft integrands depend only on Lorentz invariants as in (7). Thus the leading moments (10) and (11) apply. One may see this by rescaling every spatial momentum by \(1/t\) in the state sum with weight \(\exp(-t\sum E_i)\). The factors from the Laplacians are \(s^2\) even for a nonlocal source. At fixed \(L\) the extra two powers of momenta in the two-body amplitude on the kernel suppress its square by \(t^{-4}\) up to logarithms. This argument needs no boost-invariant spectral density for the full extended source.

### 4.2 Canceling the order parameter response at the two-particle threshold

At large \(L\) the matching function of \(T_L\) tends to \(g^2 n^a n^0\). To linear order in \(\phi^a\), \(n^0=1+O(\phi^2)\). Thus \(u_T\to 2g'(f)-r\), whereas \(u_P=g'(f)-r\). The source \(H_L=2P-T_L\) has \(u_H\to-r\), even when \(g'(f)=0\). In physical terms, \(2g-g^2\) is stationary at \(g=1\), leaving only the radial variation of the angular normalization. By (10),
\[
 \boxed{\mathcal R=\frac{\pi^4}{12}
    \lim_{L\to\infty}\lim_{t\to\infty}t^8{\cal D}_{H_L H_L}(t)=r^2 .}
 \tag{16a}
\]
The band is \(81/100\le\mathcal R\le121/100\). A useful alternative involves at most three local bilinear insertions at once. Since \(S=g(f)+g'(f)h+\cdots\), its one-particle pole has residue \(g'(f)^2\), measurable as \(\lim_{t\to\infty}4\pi^2 t^2\langle S(t) S(0)\rangle_c\). Since \(u_T-u_P\to g'(f)\), expansion of \([g'(f)-u_P]^2\) gives
\[
 r^2=g'(f)^2+\frac{\pi^4}{12}\lim_{L\to\infty}\lim_{t\to\infty}
 t^8\big(3{\cal D}_{PP}(t)-2{\cal D}_{P T_L}(t)\big).
 \tag{16b}
\]
Here \(S\) in \(T_L\) retains its vacuum value. There is no pion–dilaton subtraction in (16a) or (16b).

**Fixed separation.** There is a stronger form if the branch has exact spontaneously broken scale symmetry and \(M\) is a scaling multiplet of dimension \(y\). Assume dilatations map the constant vacua along \(\chi\), and separated products transform homogeneously with their positions rescaled. Keep normalization constants fixed at the reference vacuum. Define
\[
 Z(L)=\langle S(0)S(\ell)\rangle-\langle P^a(0)P^a(\ell)\rangle ,
 \qquad B(L)= Z(L)+L Z'(L).
\]
No sum over \(a\) is used. An infinitesimal axial rotation of the vacuum rotates the two factors in \(T_L\) with opposite signs, giving angular derivative \(Z(L)\) at the north pole. Explicitly the rotation sends \(P^a\) to \(P^a+\theta S\) and \(S\) to \(S-\theta P^a\) at first order. At radius \(\chi\) that derivative is \((\chi/f)^{2y}Z(L\chi/f)\) by the scale assumption. Converting angle to \(\phi^a\) divides it by \(1+h/f\) at \(\phi=0\). Differentiating once in \(h\) therefore yields
\[
 z_T=Z(L),\qquad u_T=r[(2y-1)Z(L)+LZ'(L)],\qquad u_P=r(y-1).
\]
Form \(H_L^*=2Z(L)P-T_L\) with the measured coefficient held constant in the operator. The unknown \(y\) cancels and \(u_{H^*}=-rB(L)\). At any fixed nonzero separation with \(B(L)\ne0\),
\[
 \boxed{r^2=\frac{\pi^4}{12 B(L)^2}
             \lim_{t\to\infty}t^8{\cal D}_{H_L^* H_L^*}(t).}
 \tag{16c}
\]
This needs no differentiated cluster limit. Ordinary clustering gives \(Z(L)\to1\), so \(B(L)\) cannot vanish on an entire large-\(L\) tail, since \(B=(LZ)'\). For approximate scaling one may instead bound the mismatch \(|u_{H^*}+r B|\le\epsilon\). If the right side of (16c) is measured in an interval \([m_-,m_+]\subset[0,\infty)\), the reverse triangle inequality encloses \(r\) between \(\max(0,\sqrt{m_-}-\epsilon/|B|)\) and \(\sqrt{m_+}+\epsilon/|B|\). This requires a separate error estimate and still assumes the massless threshold.

### 4.3 Calibrating the cubic term

For (4) assume \(g'(f)\ne0\) for the original multiplet. It holds, for example, for \(g=(\chi/f)^y\) with \(y>0\). The limiting functions for \(A_L,B_L\) are respectively \(g^3 n^a\) and \(\tfrac12 g^3 n^a\sum_b(n^b)^2\). Hence
\[
 (z_A,u_A)\to(1,3g'(f)-1/f),\qquad
 (z_B,u_B,d_B,C_B)\to(0,0,0,1).
 \tag{17}
\]
In particular \(W_L=A_L-z_A P\) has \(z_W=0\) and \(u_W\to2g'(f)\ne0\). For each sufficiently large fixed \(L\) define
\[
 X_L=P-\frac{u_P}{u_W}W_L,\qquad
 Y_L=B_L-\frac{u_B}{u_W}W_L .
 \tag{18}
\]
All the subtractions are observable. \(z_A\) is the ratio of the \(A,P\) and \(P,P\) pion pole coefficients in the zero-momentum limit, equivalently the ratio of the leading \(t^{-2}\) coefficients without the Laplacians. Likewise \(u_i/u_W\) is the ratio of the \(i,W\) and \(W,W\) limits in (10). Use the exact fixed-\(L\) ratios before the \(t^{10}\) limit. Even a small fixed error in both subtractions can leave a term growing as \(t^2\) in that limit.

Now \(u_X=u_Y=0,\ z_X=1,\ C_X=-K/3\) exactly by (15). The coefficients \(d_X\) stay bounded, and \((z_Y,d_Y,C_Y)\to(0,0,1)\). Substitution into (11) gives \(-15K\), proving (4). As a check, for the limiting pure cubic probe the free contraction of two \(\phi^a\phi^2/2\)'s has coefficient \(5/2\) times \(G_0^3\). Applying both Laplacians gives \(45/(\pi^6 t^{10})\), as in (11).

If \(Q\) denotes the double limit in (4) multiplied by \(\pi^6\), the card's band is exactly
\[
                 -57/20\ \le Q\ \le 63/20 .
 \tag{19}
\]
This is a sign-sensitive test in the exact limit. It is not an estimate from existing lattice data. Infinite volume, massless states, and removal of the two-particle term are essential. At fixed positive dilaton mass the thresholds and the long-distance test change.

## 5. An anomalous current that detects failure of a free pion operator

Consider two massless Dirac flavors in a common complex color representation of dimension \(d_R\), with the chiral pattern in the problem and a conserved quark-number current. Use \(J_\mu=\bar q'\gamma_\mu q'/d_R\) and \(V^a_\lambda=\bar q'\gamma_\lambda T^a q'\). The normalization of \(J\) sets the **local** mixed \(U(1)SU(2)_L^2\) anomaly to one left doublet of unit charge, since there are \(d_R\) copies. The right anomaly has the opposite sign. No assertion about the minimal charge of a color singlet is needed. We assume strong-sector \(G\)-parity, the usual charge conjugation followed by a vector isospin rotation by \(\pi\).

Use the following external anomaly-matching input. In the convention preserving the nonabelian background symmetries the mixed anomaly is the difference of the second Chern forms normalized by \(1/(8\pi^2)\) in the fundamental trace, up to orientation. Assume it is matched in the ordinary Goldstone realization, with no extra sector sharing that anomaly. The zero-background dual current starts with the Goldstone–Wilczek form \(\operatorname{tr}(U^{-1}dU)^3/(24\pi^2)\), up to orientation. For the normalization, identify the left connection transported by \(U\) with \(A_1=U^{-1}A_L U+U^{-1}dU\) and let \(A_0=A_R\), in anti-Hermitian convention. With \(a=A_1-A_0,\ A_t=A_0+ta\), the exterior derivative of \(2\int_0^1\operatorname{tr}(a F_t)dt\) is \(\operatorname{tr}(F_1^2-F_0^2)\) by the Bianchi identity. At zero background \(F_t=(t^2-t)a^2\), giving \(-\operatorname{tr}a^3/3\). This gives the stated coefficient. An invariant three-form on the angular orbit is proportional to its volume form. Its coefficient cannot vary with \(\chi\) by closure, and there is no invariant angular two-form to combine with \(d\chi\). At the three-pion, three-derivative order parity requires an epsilon tensor and Bose symmetry gives the alternating isospin tensor. This excludes an independent invariant improvement of that order. These arguments concern local background anomalies, independently of possible global anomalies.

Using \(\operatorname{tr}(\tau^a\tau^b\tau^c)=2i\epsilon^{abc}\), the required separated-point operators in \(v=1\) units start with
\[
 J_\mu=\frac{\epsilon_{\mu\nu\rho\sigma}}{2\pi^2}
 \partial_\nu\phi^1\partial_\rho\phi^2\partial_\sigma\phi^3+\cdots,
 \qquad
 V^1_\lambda=\phi^2\partial_\lambda\phi^3-\phi^3\partial_\lambda\phi^2+\cdots .
 \tag{20}
\]
An overall Euclidean phase or orientation is immaterial. The vector current normalization follows from the unit adjoint rotation of canonical pions. \(J\) is \(G\)-odd and an isosinglet, so at least three pions are needed. The dilaton is even. The vector current is \(G\)-even and requires at least two pions. This lowest-field counting will isolate an anomaly term even though sources with coincident positions could have additional contact terms.

Set \(y=R e_2\), \(x\in\mathbb R^4\), \(s_x=|x|\), and form the separated Euclidean correlation
\[
 F(x;R)=\langle J_4(0)P^1(x)V^1_3(y)\rangle .
\]
For \(R/4\le s_x\le R/2\) the leading large-\(R\) behavior is, up to a constant phase \(|\sigma|=1\),
\[
 F(x;R)=\sigma\,\frac{1}{8\pi^8}\frac{x_1}{s_x^4 R^7}
               +o(R^{-10}) .
 \tag{21}
\]
Indeed use \(P^1=\phi^1+\cdots\) and \(G_0(z)=1/(4\pi^2|z|^2)\). A derivative at the origin contracted to \(P\) gives \(x_\nu/(2\pi^2 s_x^4)\). A derivative contracted to the undifferentiated field at \(y\) gives \(\delta_{\rho2}/(2\pi^2R^3)\), and the mixed derivative to the other field gives \(\delta_{\sigma3}/(2\pi^2R^4)\) for that assignment. The two terms in \(V\) add by antisymmetry, producing \(2/(2\pi^2)^4\). The leading infrared dimensions of the three insertions in canonical fields are \(6,1,3\). Extra fields, derivatives or integrated irrelevant interactions cost additional inverse powers at separated scaled points. All local renormalizations of the leading terms are already fixed in (20) and by the pole normalization. It suffices to assume the error in (21) in scaled annular \(L^1\).

## 6. A dipole integral and a quantitative obstruction

Let \(\eta(u)\) equal 1 below \(1/4\), 0 above \(1/2\), and \(1-3w^2+2w^3\) with \(w=4u-1\) in between. Write
\[
 H(b,R)=\int_{\mathbb R^4}F(x;R)\,
          \Delta_E[x_1\eta(s_x/b)]\,d^4x,\qquad 0<b\le R .
\]
Only the annulus \(b/4\le s_x\le b/2\) enters because \(x_1\) is harmonic. This \(C^1\) cutoff has bounded piecewise second derivatives and no surface delta functions. In four dimensions \(\Delta_E(x_1\eta(s_x/b))=x_1[\eta''/b^2+5\eta'/(b s_x)]\), where the primes act on the argument. The angular average of \(x_1^2\) is \(s_x^2/4\). Thus the integral of the leading dipole \(x_1/s_x^4\) against this Laplacian equals
\[
 \frac{2\pi^2}{4}\int_0^\infty [u\eta''(u)+5\eta'(u)]du=-2\pi^2 .
\]
In particular
\[
 |H(R,R)|=\frac{1+o(1)}{4\pi^6 R^7},\qquad
 \lim_{b\downarrow0}H(b,R)=0\quad\text{if}\quad
 s_x^3 F(x;R)\longrightarrow0 .
 \tag{22}
\]
The second statement follows by annular scaling at fixed \(R\), with uniform angular control or the corresponding mean bound. Subtracting the two cutoffs and integrating by parts gives the sum rule
\[
 H(R,R)-H(b,R)=
 \int x_1[\eta(s_x/R)-\eta(s_x/b)]
 \langle J_4(0)(\Delta_E P^1)(x)V^1_3(y)\rangle d^4x .
 \tag{23}
\]
It avoids all operator coincidences even before sending \(b\) to zero. Contact terms cannot supply its right side.

### Finite-separation inequality

Here no short-distance limit or expansion is needed. Take \(0<b\le R/2,\ 0<d\le b/16\), put \(\rho=|x-x_2 e_2|\), \(w_0=x_1[\eta(s_x/R)-\eta(s_x/b)]\), and \(M=\sup_{b/4\le s_x\le R/2}|F(x;R)|\). Let \(N(d,R)\) be the supremum of the reflection-positive norm of the pair \(J_4(0)V^1_3(y)\) for reflection planes with normal \(\nu\perp e_2\), \(|\nu|=1\), at \(\nu\cdot x=q/2\), \(d\le q\le R/2\). The norm squared is the four-current correlator of the pair and its reflected adjoint, including vector reflection matrices. These separations lie in a compact set avoiding coincidences. Assume that the norms are finite. Then
\[
 \boxed{|H(R,R)-H(b,R)|
 \le \frac{832\pi}{3} R M d^2+
       \frac{\pi^2 R^5}{64}\,N(d,R)\sqrt{{\cal D}_{PP}(d)}} .
 \tag{24}
\]

To prove it, multiply \(w_0\) by \(\xi(\rho)\), zero below \(d\), one above \(2d\), and \(3u^2-2u^3\) for \(u=\rho/d-1\) between. In the tube \(\rho\le2d\),
\[
 |w_0|\le2d,\quad |\nabla w_0|\le2,\quad
 |\Delta_E w_0|\le432d/b^2,\quad
 |\nabla\xi|\le3/(2d),\quad |\Delta_E\xi|\le9/d^2 .
\]
Indeed the two radial transition annuli have disjoint interiors, \(|\eta'|\le6,\ |\eta''|\le96\), and the transverse Laplacian has the term \(2\xi'/\rho\). Hence
\(|\Delta_E[(1-\xi)w_0]|\le(432/256+6+18)/d\le26/d\).
The tube inside the support has volume at most \(R(4\pi/3)(2d)^3\). Integrating against \(F\) bounds the discarded term as in (24).

On the remaining support integrate by parts. Take \(\nu=(x-x_2 e_2)/\rho,\ q=\rho\). The reflected \(P\) insertion lies at distance \(\rho\) from \(P\), and both currents are on the other side of the plane. Reflection positivity and Cauchy–Schwarz bound the absolute integrand without the weight by \(N(d,R)\sqrt{{\cal D}_{PP}(\rho)}\). For a local \(P\), this diagonal correlator is decreasing by (9) and positivity. Finally \(\int |w_0\xi|\le(R/2)\operatorname{vol} B_4(R/2)=\pi^2 R^5/64\). This proves (24) without assuming a sign for the three-point function.

For example put \(H_*=1/(4\pi^6 R^7)\). If \(|H(R,R)|\ge3H_*/4\), \(|H(b,R)|\le H_*/4\), and the tube error is at most \(H_*/4\), then
\[
              N(d,R)\sqrt{{\cal D}_{PP}(d)}
                 \ \ge\ \frac{4}{\pi^8 R^{12}} .
 \tag{25}
\]
The size of this bound is secondary. Its important feature is a strictly positive right side at **fixed** finite separations.

## 7. What the obstruction excludes

### 7.1 The short-distance end

There are two distinct settings for the inner limit in (22).

**Exact conformal branch.** Assume a unitary four-dimensional CFT, a scalar primary \(P\) of dimension \(1\le\Delta_P<2\), and a dimension-three current \(J\), with the CFT short-distance operator product expansion (OPE) valid in the broken state against \(V(y)\). In particular assume power counting of the summed OPE in this matrix element. In \(J_\mu P\) any scalar operator coefficient must be proportional to \(x_\mu\) times a radial function. Such a contribution to this component vanishes since a scalar–vector two-point function is proportional to \(y_3=0\), including the case when parity forces it to vanish altogether. Non-scalar bosonic operators have dimension at least two by the four-dimensional unitarity bounds, including descendants of nonidentity scalars. Thus \(F=O(s_x^{-1-\Delta_P})\) at fixed \(R\), sufficient for (22). Only the indicated bound on the annular integral is essential.

**Asymptotically free microscopic example.** For a simple gauge group, two Dirac fermions in the same nontrivial complex representation, and the nonsinglet pseudoscalar density normalized at fixed scale, one obtains the inner limit under the usual renormalization-group improved short-distance OPE. This is an additional physical input. To see the sign of the logarithm take \(\beta_0=(11C_A-8T_R)/3>0\), with quadratic Casimirs \(C_A,C_R\) and index \(T_R\). There is no lower-dimensional gauge-invariant isovector. At dimension three, contraction of one quark line in \(J_\mu P\) gives the commutator of \(\gamma_\mu\) with \(\not x\) times \(\gamma_5\), hence the pseudotensor multiplied by \(x^\nu/s_x^4\). In this parity-odd three-point component a scalar or pseudoscalar term vanishes. Chiral symmetry of the massless Wilson coefficients selects chirality-flipping bilinears. The tensor is the only remaining dimension-three structure. With
\(\mu\,dO/d\mu=-\gamma_O^{(0)}g_{\rm YM}^2 O/(16\pi^2)+\cdots\),
the external one-loop inputs are \(\gamma_T^{(0)}=2C_R\), \(\gamma_P^{(0)}=-6C_R\), \(\gamma_J=0\), and
\(\mu\,dg_{\rm YM}/d\mu=-\beta_0g_{\rm YM}^3/(16\pi^2)+\cdots\).
The RG factor converting the fixed-scale \(P\) to the high-scale \(P\) in the OPE and the high-scale tensor back to fixed scale is proportional to
\[
 [g_{\rm YM}^2(1/s_x)]^{(\gamma_T^{(0)}-\gamma_P^{(0)})/(2\beta_0)}
 \ \asymp\ [\log(1/(s_x\Lambda))]^{-4C_R/\beta_0}.
\]
With bounded perturbative matching at the high scale and power-suppressed higher operators this gives \(s_x^3 F\to0\). For instance \(SU(4)\) fundamental has \(\beta_0=40/3,\ C_R=15/8\), giving exponent \(9/16\). This illustrates a short-distance check only. There is no claim that this theory has a massless dilaton. The finite inequality (24) also works if the OPE is left unassumed and both annuli are measured.

### 7.2 Exact endpoint and nonuniform limits

In a unitary CFT a scalar primary saturating \(\Delta_P=1\) has a null Laplacian descendant. For example, with symmetric-vacuum two-point coefficient one, applying both Laplacians at noncoincident points gives
\[
 16\Delta_P^2(\Delta_P^2-1)|x|^{-2\Delta_P-4}.
 \tag{26}
\]
This follows from \(\Delta_E |x|^{-m}=m(m-2)|x|^{-m-2}\). Use the external CFT shortening theorem (null states vanish as local operators), and assume this local operator identity holds also in the broken vacuum of the same theory. Then (23) vanishes identically for separated cutoffs. Taking \(b\) small and \(R\) large contradicts (22). Independently, (3) would have required \(r=1\). Thus even a flat leading metric cannot make an exactly free local order parameter consistent with these anomaly and branch assumptions. This argument uses a current matrix element at separated points and needs no factorization theorem for a spectator CFT.

For a family approaching dimension one there is a distinct, quantitative alternative. Suppose in the same \(F_\pi\) units and unit pole normalization that

* a **common** \(R\) and \(b\) satisfy the two annular inequalities before (25),
* \(M\) is uniformly bounded for that annulus, and \(N(d,R)\) is uniformly bounded for each fixed, sufficiently small \(d>0\).

Choose \(d\) once so the tube error is uniformly small. Then (25) forbids \({\cal D}_{PP}(d)\to0\). In particular, take CFT primaries \(P_0\) normalized as in (26), with pion overlaps \(z_0\) bounded away from zero in the chosen units. If the broken-state two-point functions of
\[
 \frac{\Delta_E P_0}{4\Delta_P\sqrt{\Delta_P^2-1}}
\]
stay bounded at every fixed positive separation along \(\Delta_P\downarrow1\), then \({\cal D}_{PP}(d)\to0\) for \(P=P_0/z_0\), a contradiction. Equivalently, under the other bounds the normalized descendant correlator at the chosen \(d\) must grow at least as a constant times \(1/(\Delta_P-1)\). **Equation (26) alone does not bound a broken-state correlator.** The alternative explicitly allows loss of uniformity, extra states, a vanishing overlap, or a change in anomaly realization. A large-color limit need not have a common infrared annulus in \(F_\pi\) units.

Taken together, (14) and (25) distinguish two issues. A uniformly small pion Laplacian norm and a controlled three-pion expansion would dynamically force equality at two derivatives. The microscopic mixed anomaly prevents that norm from vanishing in a family with the stated regularity. This does not constrain every route to small curvature. For example the norm can receive higher-order spectral weight even at \(K=0\).

### 7.3 Remaining gap

The construction problem requires a gauge representation and a demonstrated dynamical reason for (19), or a universal exclusion. Neither follows here. Chiral and scale invariance allow every \(r>0\) in (1). The four-vector matching function and the regularity properties of the family are dynamical. In particular a scalar of engineering dimension one in a low-energy Lagrangian need not be a dimension-one primary of an exact CFT. The anomaly result does not exclude a composite radial field with nontrivial short-distance interactions, a singular approach to an endpoint, or a mechanism at finite \(m_D\). No fixed nonzero mass is sent through the infinite-distance formulas, and no estimate of its corrections is claimed.

## 8. Relation to published work and verification boundaries

* The problem and normalizations are those of [Physics Commons PC-012444](https://openrsi.foundation/openrsi-physics/commons/p/PC-012444/). The open ratio question is discussed in [arXiv:2312.13761, §8.2](https://arxiv.org/html/2312.13761v3). The linear-model observation and the two-flavor extrapolation are prior work in [arXiv:2505.08658](https://arxiv.org/pdf/2505.08658). Its pion normalization must be converted before comparison.
* The geometric interpretation of Higgs couplings is established in [arXiv:1511.00724](https://arxiv.org/abs/1511.00724). The proposed additional results here are the source projection, signed separated-product formula and quantitative dipole obstruction. No priority claim beyond the source comparison is assumed.
* For the external mixed anomaly and gauged winding current see [arXiv:1807.07666, §4.1](https://arxiv.org/pdf/1807.07666). Only the continuous mixed local anomaly is used here. The representation factor follows by counting the doublets in the triangle.
* For the four-dimensional scalar bound and its free endpoint see [arXiv:0807.0004](https://arxiv.org/abs/0807.0004). For the perturbative bilinear dimensions see [the tensor-current renormalization analysis, §2](https://doi.org/10.1140/epjc/s10052-018-6022-7) and [arXiv:hep-ph/9410240](https://arxiv.org/pdf/hep-ph/9410240). The one-loop color factor for one exchanged gauge boson is \(T^A_R T^A_R=C_R{\bf1}\).
* The companion verifier checks the finite algebra, phase-space moments, independent contractions, source elimination, anomaly coefficient and cutoff estimates. It does not prove the external QFT results, the spectral or clustering hypotheses, or the existence of the required gauge vacuum.

