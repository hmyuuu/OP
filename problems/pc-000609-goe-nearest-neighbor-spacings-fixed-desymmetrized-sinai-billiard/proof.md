# Certified spacings and the sharp angular truncation threshold for the Dirichlet Sinai sector

**PC-609 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statements

Put \(a=1/2\), \(T=\{0<y<x<1\}\), \(D=T\cap\{r<a\}\) and \(\Omega=T\cap\{r>a\}\). All physical boundaries carry Dirichlet conditions. Use the unmodified scaling

\[
 c=\frac{1/2-\pi/32}{4\pi},\qquad
 g_j=c(\lambda_{j+1}-\lambda_j),\qquad
 F_N(s)=N^{-1}\#\{1\le j\le N:g_j\le s\}.
\]

Here and below eigenvalue lists repeat multiplicities and start at 1. The comparison CDF \(F\) is the unit intensity bulk GOE law.

**Theorem 1 (finite spectrum).** The first 1,025 levels are simple. In units of \(\pi^2\), level \(i\) lies within \(6/2^{22}+10^{-6}/\pi^2\) of the integer at position \(i\) in the verifier's table CENTERS divided by \(2^{22}\). The uniform CDF distance for the first 1,024 gaps lies in \([0.04972802,0.04972934]\). The proof in §§2 and 4–7 uses the standard inputs in §9 and the reproducible integer certificate.

**Theorem 2 (sharp truncation for the ordered gaps).** In \(H^1_0(T)\), retain the Dirichlet energy form and require that in \(D\) the first \(m\) angular components vanish identically. These are the components in the orthonormal functions
\(e_l(\theta)=\sqrt{8/\pi}\sin(l\theta)\), \(l=4,8,\ldots,4m\). Call this space \(Y_m\), with eigenvalues \(\mu_j(m)\) in its \(L^2\) closure. It contains the zero extensions from \(H^1_0(\Omega)\). Write

\[
 L=4(m+1),\quad d=L-K/2,\quad
 n=\#\{j:\lambda_j\le K^2\},\quad u_j=\lambda_j-\mu_j(m)\ge0,
\]
\[
 U=\max_{j\le n}u_j,\qquad V=\max_{j<n} c|u_{j+1}-u_j|.
\]

For \(d\ge0,\ d=o(K)\), along any sequence \(K\to\infty\), both \(U\) and \(V\) are \(O(K^{-p})\) for every fixed \(p>0\) **if and only if**
\[
 d/[K^{1/3}(\log K)^{2/3}]\longrightarrow\infty .
\]
More precisely, when this ratio tends to infinity,
\[
 \log U\sim\log V\sim -\frac83\frac{d^{3/2}}{\sqrt K}.
\]
These assertions concern worst errors over the ordered prefix. They impose no level separation or nondegeneracy assumption. They quantify the cost of this specific relaxation. No lower bound for all possible algorithms is intended.

**Consequence for PC-609.** The relaxed prefix through index \(n\) gives the same limiting CDF question in that regime. Indeed the two empirical CDFs on its first \(n-1\) gaps sandwich one another with horizontal displacement \(V\), extending them by zero for negative arguments. For arbitrary prefix length \(N\), one may take any deterministic \(K\to\infty\) with \(\lambda_{N+1}\le K^2\), for instance \(K=10\sqrt{N+1}\) eventually by Weyl's law. The bound still holds with the same \(V\). Continuity of \(F\) then gives equivalence, including at zero. This reduces the spectral computation to the finite inertia problem in §4. It leaves the statistics of those inertias unresolved.

**Theorem 3 (rate obstruction, §8).** The true discrepancy obeys \(\liminf_{N\to\infty}N^{3/4}\sup_s(F(s)-F_N(s))>0.52442702\). This statement is independent of the angular approximation and of the computer-assisted spectral counts.

## 2. A one-sided spectral approximation with an explicit reverse bound

All forms below are closed restrictions of the triangle Dirichlet form \(q\), with compact embedding. Write \(q_E=q-E\|\cdot\|^2\). For a fixed \(K\), suppose \(a<R<1\) and \(L\ge KR\). Let

\[
 b=\exp\left(-\int_a^R \sqrt{L^2-K^2 r^2}\,\frac{dr}{r}\right),\qquad
 W=3M K^2 b^2,
\]
where \(M\) bounds the number of triangle eigenvalues at most \(K^2\).

For any normalized eigenvector in \(Y_m\) of energy \(k^2\le K^2\), each angular component \(f_l\) of order \(l\ge L\) solves the unbroken radial equation up to \(r<1\). This follows by testing against that component across the circle. The finite-energy solution is proportional to \(J_l(kr)\). In \(x=\log r\) it satisfies \(f''=(l^2-k^2 e^{2x})f\). Taking the positive regular solution, both it and its derivative stay positive up to the turning radius by convexity. Its logarithmic derivative dominates \(\sqrt{l^2-k^2e^{2x}}\). Indeed the derivative of \((f')^2-(l^2-k^2e^{2x})f^2\) is \(2k^2e^{2x}f^2\) and its limit at minus infinity is zero. Thus \(|f_l(a)|\le b|f_l(R)|\). The minimum interior energy with prescribed value at \(R\) is \(l|f_l(R)|^2\), by harmonic extension. Therefore on the full low spectral subspace, for every unit vector \(u\),

\[
 \sum_{l\ge L} l|u_l(a)|^2\le M K^2 b^2.
\]

Here the factor \(M\) comes from Cauchy–Schwarz in the eigenbasis and min–max on \(T\). All angular sums are over multiples of four.

Lift this trace by the function \(w\) harmonic separately inside \(a\) and in \(a<r<3/4\), zero at and beyond \(3/4\), using only the high components. Its modal energy multiplier is
\(l[1+\coth(l\log(3/2))]\le3l\), by the radial powers \(r^{\pm l}\). Thus \(w\in Y_m\), \(q(w)\le W\), \(\|w\|\le\sqrt W\) by the triangle Poincaré bound. For \(u\) in the spectral subspace up to \(E\le K^2\),
\[
 q_E(u-w)\le q(w).
\]
Indeed the low spectral part has nonpositive shifted form and the high part is just the high projection of \(-w\). This quadratic estimate avoids losing half the exponent.

If \(W<1\) and \(E+\delta<(L/a)^2\) with \(\delta>W/(1-\sqrt W)^2\), the map \(u\mapsto(u-w)|_\Omega\) is injective on that subspace and its nonzero images have Rayleigh quotient below \(E+\delta\). The full corrected shifted form there is strictly negative, the trace vanishes, and the interior contributes a nonnegative shifted form by the angular energy alone. Here the condition on \(E+\delta\) ensures that discarding the interior cannot introduce a kernel. Writing \(N_X(E)\) for a strict count below \(E\), we have in particular
\[
 N_\Omega(E)\le N_{Y_m}(E)\le N_\Omega(E+\delta). \tag{1}
\]
This holds with different \(m\)'s at different tests.

For Theorem 2 take \(R=L/K\) when \(d>0\). Set
\[
 I(L,K)=\int_a^{L/K}\sqrt{L^2-K^2r^2}\,dr/r
 =L\operatorname{arcosh}(L/(Ka))-\sqrt{L^2-K^2a^2}.
\]
Uniformly for positive \(d=o(K)\), substitution \(v=L-Kr\) gives
\(I=(4/3+o(1))d^{3/2}/\sqrt K\).
If \(I/\log K\to\infty\), we have \(W=O(K^4 e^{-2I})\) by triangle counting. Apply the subspace argument with \(E=\mu_j(m)\), \(\delta=2W\), for each \(j\le n\). The condition on \((L/a)^2\) holds for large \(K\). This gives the upper estimate for \(U\), hence for \(V\). For later use, \(u_1\le C e^{-c_0 K}\) for some \(c_0>0\) throughout the regime of the theorem. Use a fixed frequency above \(\sqrt{\lambda_1}\) and fixed \(R=3/4\) in this same argument.

## 3. A lower bound from the first omitted channel

We give the details because an upper bound on the neglected trace alone does not establish sharpness. Constants in this section can be changed from line to line and are independent of \(K\) along the stated sequences. Let
\(\Delta\to\infty\), \(\Delta=o(K)\), \(\kappa=K-\Delta\), \(I_*=I(L,\kappa)\). We first prove that whenever
\[
 (I_*+\log K)/\Delta\longrightarrow0,
\]
one has
\[
 U\ge K^{-C}e^{-2I_*}. \tag{2}
\]

### 3.1. A collar function and its high energy tail

On \([a,9/10]\) solve the radial equation of order \(L\) at frequency \(\kappa\) with \(f(a)=0,\ f_r(a)=1\). Then
\[
 |f|+|f_r|\le K^C e^{I_*}.
\]
To see this, use \(x=\log r\), \(p=L^2-\kappa^2 e^{2x}\), and \(B_0=|f_x|^2+(1+|p|)|f|^2\). Its logarithmic derivative is bounded above almost everywhere by
\[
 \frac{|p+1+|p||}{\sqrt{1+|p|}}+\frac{|p'|}{1+|p|}
 \le 2\sqrt{p_+}+2+\frac{|p'|}{1+|p|}.
\]
The last term integrates to \(O(\log K)\) by monotonicity. The turning point is inside the collar for large \(K\).

For a positive integer \(h\le K\) choose \(\chi=1\) up to \(7/10\) and zero from \(9/10\) on, with derivatives through order \(2h\) bounded by \((C h)^j\) at order \(j\). Convolve the indicator of the half-line ending at \(4/5\) with \(2h+2\) normalized boxes of half-width \(1/[10(2h+2)]\). Differentiating separate factors proves the bound by total variation. Define \(v=\chi f e_L\) on the exterior, with zero continuation past the collar. For \(A_\Omega=-\Delta_\Omega\) we claim
\[
 \|(A_\Omega-\kappa^2)^h v\|\le K^C e^{I_*}(C_1 K h)^h. \tag{3}
\]
The powers are legitimate by the Dirichlet form characterization. The function vanishes on the boundary, each positive shifted power vanishes near the inner circle, and the factors on the radial sides are sines. The box smoothing supplies the required weak derivatives.

For an explicit estimate conjugate the radial operator by \(\sqrt r\), writing \(y=\sqrt r f\) and \(P=(L^2-1/4)/r^2-\kappa^2\), so \(y''=P y\). One application of \(-\partial_r^2+P\) to \(F y+G y'/K\) gives the coefficient pair
\[
 (-F''-2(P/K)G'-(P'/K)G,\ -2K F'-G'').
\]
On the collar the derivatives of \(P/K,P'/K\) of order \(j\) are bounded by \(K C_2^{j+1}j!\), directly from the powers of \(r\). At step \(i\) norm each coefficient by the maximum of its derivative suprema divided by \((C_3 h)^j\), \(0\le j\le2(h-i)\). Multiplication by either of these two potential coefficients costs \(O(K)\), since the Leibniz sum is bounded by \(KC_2\sum_{b\ge0}(2C_2/C_3)^b\) for large fixed \(C_3\). Each differentiation costs \(C_3 h\) with the corresponding loss of derivative order. Starting at \((\chi,0)\), the loss of two orders per step therefore costs at most \(C_1 K h\), proving (3).

Let \(P_K\) be the exterior spectral projection through \(K^2\). Put \(h=\lfloor c_1\Delta\rfloor\) with \(C_1 c_1<1/2\). On the high spectrum \(x>K^2\), \(x-\kappa^2\ge K\Delta\), and \((1+x)/(x-\kappa^2)^h\) is decreasing. Equation (3) gives
\[
 \|(1+A_\Omega)(1-P_K)v\|\le K^C e^{I_*}2^{-h}.
\]
In particular this error is smaller than every inverse power of \(K\).

### 3.2. From the boundary flux to a loss in the eigenvalue sum

Take \(\phi=\psi(r)e_L\) on \(T\), with a fixed smooth radial bump supported in \((1/3,2/3)\) and equal to one near \(a\). It belongs to \(Y_m\), with \(\|\phi\|=O(1)\), \(q(\phi)=O(K^2)\). For exterior operator-domain vectors define
\[
 B(z)=q_\Omega(z,\phi)-\langle A_\Omega z,\phi\rangle_\Omega .
\]
Here and in the proof take real vectors. This functional costs at most \(CK\|(1+A_\Omega)z\|\) by Cauchy–Schwarz. Ordinary integration by parts on the collar gives \(B(v)=-a\). Consequently \(|B(P_Kv)|\ge a/2\) eventually. The unit vector \(u=P_Kv/\|P_Kv\|\) satisfies
\( |B(u)|\ge K^{-C}e^{-I_*}\).

Extend the exterior low subspace by zero to \(T\), call it \(Z\), and subtract the \(L^2\) projection of \(\phi\) on \(Z\) to give \(w\). Then \(w\in Y_m\), \(w\perp Z\), \(q(w)\le C_4 K^2\) and \(q(u,w)=B(u)\), since \(A_\Omega u\) lies in the low subspace. Take an orthonormal basis of \(Z\) starting with \(u\) and replace only this vector by the normalization of \(u-tw\), where \(t=B(u)/(C_4 K^2)\). The trace of the energy on this orthonormal family drops by at least
\[
 \frac{B(u)^2}{C_4 K^2(1+t^2\|w\|^2)}.
\]
The denominator factor in parentheses is bounded by Cauchy–Schwarz for \(q\). The variational principle for sums of the first \(n\) eigenvalues now proves (2), since \(n=O(K^2)\). Also \(V\ge c(U-u_1)/(n-1)\) by telescoping.

If \(d/[K^{1/3}(\log K)^{2/3}]\to\infty\), choose \(\Delta=\sqrt{d(I+\log K)}\), where \(I=I(L,K)\). Then \(I+\log K=o(\Delta)\), \(\Delta=o(d)\) and \(I_*\sim I\). The lower bound and §2 give the stated logarithmic equivalents, since \(I=o(K)\). Otherwise take a subsequence on which that ratio is bounded, and use \(\Delta=K^{1/4}\). Here \(I_*=O(\log K)\), proving inverse-polynomial lower bounds for both errors on this subsequence. This finishes Theorem 2.

## 4. Counting by a finite constrained resolvent

Let \(C\) extract the first \(m\) angular coefficients of the trace at \(a\) on \(H^1_0(T)\). This is continuous and onto by annular lifts. The form on \(\ker C\) is the orthogonal direct sum of the form on \(Y_m\) and the first \(m\) Dirichlet angular channels inside \(D\). Indeed one can subtract the low interior components, extended by zero using their zero trace. Both the form and mass cross terms vanish by angular orthogonality.

At \(E=k^2=\pi^2 t\) with \(t\) nonintegral, the full triangle shifted form is invertible as a map from the form space to its dual, by its sine spectrum. Form
\[
 H_E=C(-\Delta_T-E)^{-1} C^*.
\]
When this matrix is nonsingular, the form space splits into \(\ker C\) and the range of \((-\Delta_T-E)^{-1}C^*\), orthogonal for \(q_E\). The second form is represented by \(H_E\), so negative indices add. Hence
\[
 N_{Y_m}(E)=\#\{x>y>0:\ x,y\in\mathbb Z,\ x^2+y^2<t\}
 -n_-(H_E)-\sum_{i=1}^m \#\{b\ge1:\ j_{4i,b}<z\},\quad z=k/2. \tag{4}
\]
The free count follows by antisymmetrizing the unit square sine basis. Here \(j_{l,b}\) are the positive zeros of \(J_l\). Adjacent orders strictly interlace, the lower order having the first zero. Thus at a nonzero test value of each function the difference of their counts is one exactly when their signs differ. For order \(4m+1>z\) the count is zero by the radial equation in §2. This gives the reverse sign scan in the code. Elimination with separated pivots certifies nonsingularity and the negative index by symmetric congruence.

### 4.1. Choice of cutoff in the certificate

For each endpoint \(t=h/2^{22}\), \(5<t<3584\), choose the first \(1\le m\le35\) with
\[
 L^2\ge10t R^2+p^2,\qquad
 (R,p)\in\{(2/3,62),(3/4,44),(7/8,32)\}
\]
for at least one pair. In (1) take \(K=k\). Then \(b^2\le(a/R)^{2p}\le2^{-50}\). Enumeration gives \(M\le1600\) and \(K^2<35840\). Consequently \(W<10^{-6}\) and \(W/(1-\sqrt W)^2\le4\cdot1600\cdot35840\cdot2^{-50}<10^{-6}\). Also \((L/a)^2>E+10^{-6}\). Thus (1) applies with \(\delta=10^{-6}\).

The two integer tests for center \(h_i\) use \(h_i-6,h_i+6\). Counts \(i-1,i\) in (4) imply respectively a lower bound \(\pi^2(h_i-6)/2^{22}\) and a strict upper bound \(\pi^2(h_i+6)/2^{22}+10^{-6}\) on the true \(\lambda_i\). The code symmetrizes by padding both ends. Positivity of all interval gaps separates these levels from one another. For simplicity of the **last** level one must also exclude a coincident next level, so an extra count above its upper bound is used below.

## 5. Evaluation of the trace matrix

Here we derive the normalization and errors of the periodic Green function calculation. Let \(A=48\), \(\tau=1/(\pi^2 A)\), and \(G\) be the resolvent kernel on the square torus of side 2. For a displacement \(X\),
\[
 G(X)=\frac1{4\pi^2}\sum_{v\in\mathbb Z^2}
 \frac{e^{(t-|v|^2)/A}}{|v|^2-t} e^{i\pi v\cdot X}
 +\int_0^\tau\frac{e^{k^2s}}{4\pi s}
 \sum_{p\in\mathbb Z^2} e^{-|X-2p|^2/(4s)}\,ds. \tag{5}
\]
This is the Fourier coefficient identity obtained by integrating the periodic heat kernel only to \(\tau\). It holds above the ground state as well. Odd reflection across the axes and antisymmetry under interchange of coordinates give the triangle problem on the torus. Periodicity and oddness give zero at the outer walls. A sine trace density of order a multiple of four has exactly these symmetries. Extending the arc density with them and applying the torus resolvent therefore gives the same solution on the sector by uniqueness. Equivalently the weak equation on all eight sectors has both sides multiplied by eight for extended tests. Using full-circle angular measure \(d\theta/(2\pi)\) and orthonormal sines instead of the sector normalization changes the trace matrix by a common positive factor. The sector quadratic pairing integrates twice in angle with sector sine normalization \(8/\pi\) and has one eightfold extension in the source angle. Extending the test angle too and dividing by eight makes its coefficient \(1/\pi\) in the full double integral. The normalized full-circle pairing has coefficient \(2/(2\pi)^2\), giving ratio \(2\pi\). We compute its inertia with this convention and with an additional multiplier \(4\pi\).

### 5.1. Angular projection

The singular part of \(G\) is \(-Y_0(k|X|)/4\) (the Bessel function of the second kind). The difference is a regular solution of the Helmholtz equation on \(|X|<2\), expandable there in \(J_b(k|X|)e^{ib\arg X}\) for integer \(b\). Denote its coefficients after multiplication by \(4\pi\) by \(C_b\). Reflection and quarter turns give real coefficients, equal at opposite orders and zero off multiples of four. For \(l,r\in\{4,8,\ldots,4m\}\), the resulting matrix entry is
\[
 -\pi J_l(z)Y_l(z)\,\mathbf 1_{l=r}
 + J_l(z)J_r(z)(C_{|l-r|}-C_{l+r}). \tag{6}
\]
For the singular term use the cylindrical addition formula with unequal radii then let them agree. The logarithmic singularity is integrable, with a uniform integrable bound by a constant plus the absolute log of angular distance for nearby radii. For the regular term the coefficient for the exponential pair \(e^{il\theta-ir\phi}\) comes from order \(l-r\) at \(X=a(e^{i\theta}-e^{i\phi})\). This follows by expanding the plane wave in each angle, with factors \(i^l(-i)^r\) equal to one at these orders, or directly by the regular addition formula. Passing to sines subtracts the opposite-order coefficient. The regular expansion converges on this compact set by separation on any slightly larger concentric circle inside radius 2 avoiding radial zeros.

For \(b=4j\), define
\[
 F_j=\frac{e^{t/A}}{\pi}\sum_{v=(x,y)\in\mathbb Z^2}
 \frac{e^{-|v|^2/A}\operatorname{Re}(x+iy)^{4j}}
 {t^{2j}(|v|^2-t)},\qquad
 W_0=\sum_{i\ge1}\frac{(t/A)^i}{i!\,i}.
\]
Use the zeroth power 1 even at the origin. Then
\[
 C_{4j}=F_j+\mathbf 1_{j=0}\,[\log(t/A)+\gamma+W_0]+\epsilon_{4j}. \tag{7}
\]
Indeed the coefficient at order \(b\) is read from the leading term \((k|X|/2)^b/b!\) of the angular harmonic. The plane-wave terms in (5) yield \(F_j\), even though the two summands in (5) need not separately solve the homogeneous equation. The \(p=0\) heat term is radial. After multiplication by \(4\pi\) it behaves as \(-2\log|X|+\log(4\tau)-\gamma+W_0+o(1)\), by splitting off the factor 1 from \(e^{k^2s}\). Adding \(\pi Y_0(k|X|)\) gives the displayed constant. All other images contribute \(\epsilon\).

### 5.2. Image error

For each nonzero image the absolute contribution to \(\epsilon_b\) is at most
\[
 \int_0^\tau e^{k^2s-|p|^2/s}
     (|p|/(ks))^b\,ds/s .
\]
This follows from the leading angular term of \(\exp(X\cdot p/s)\). Differentiation near zero is justified by Gaussian domination. The base of the power exceeds one, since \(1/\tau>473\) and \(k<190\). In either product in (6) we can replace \(b\) by \(l+r\), then use \(|J_l(z)|\le(z/2)^l/l!\) from the Poisson integral. The two resulting factorial terms are bounded together by \(\exp(|p|/(2s))\). Thus **the total error per matrix entry**, including both signs, is at most
\[
 2e^{75}\sum_{p\ne0}\int_{473}^{\infty} e^{-|p|^2 u/2}\,du/u <2^{-180}.
\]
Indeed for squared norm \(n\ge1\) there are at most \(9n\) vectors, and the geometric sum gives less than \(e^{-161}\). The verifier uses this entrywise error after multiplication by the Bessel functions.

### 5.3. Removing logarithms from the diagonal

Write \(b_i=(-z^2/4)^i/(i!)^2\), \(H_i=\sum_{s=1}^i1/s\), and
\((a_0,b_0',c_0,d_0)=\sum_{i\ge0} b_i(1,i,H_i,iH_i)\).
Then \(J_0=a_0\), \(J_1=-2b_0'/z\). With
\(D_l=-\pi Y_l+[\log(t/A)+\gamma+W_0]J_l\) and \(C=\log(16/(\pi^2 A))-\gamma+W_0\), one obtains
\[
 D_0=CJ_0+2c_0,\qquad D_1=CJ_1+2(a_0-2d_0)/z .
\]
These follow from the order-zero series and its derivative, keeping the coefficient of \(J_l\) in the definition of \(D_l\) fixed when differentiating. Both sequences recur by \(X_{i+1}=(2i/z)X_i-X_{i-1}\). Consequently the code uses the diagonal term \(J_lD_l\) and the difference of the two \(F\)'s for all entries.

## 6. Error ledger for the integer computation

The verifier uses only integer operations. The following bounds describe its rounding and truncation conventions. All thresholds used for the counts have exact dyadic \(t\). The table of centers is a list of proposals, obtained by searching counts at reduced precision. It has no assumed accuracy.

### 6.1. Ball operations and elementary functions

A Ball represents \([v-e,v+e]/S\), \(S=2^{512}\). All divisions by positive integers and shifts round downward. Radii for products use the expansion about the two midpoints, with the cross term included. For division of \((v,e)\) by \((w,f)\), write \(b=\lfloor Sv/w\rfloor\). The change in the scaled quotient from input uncertainty is at most \((Se+(|b|+1)f)/(|w|-f)\). The two extra units in the code cover all final roundings. Every denominator and pivot that requires separation is checked. Integer square root needs one unit. Ledger inequalities involving exponentials use floors of positive partial sums as lower bounds.

* The elementary arctangent identity for \(\pi\) uses 128 terms for each of \(1/5,1/239\). Floors cost at most 128 units and the alternating remainder is below one. For the logarithm take 270 odd terms of twice the inverse hyperbolic tangent of \((x-1)/(x+1)\), checked in modulus at most \(1/2\). The omitted geometric bound is below one unit.
* Euler's constant is evaluated as \(\operatorname{Ein}(512)-9\log 2-E_1(512)\), with \(0<E_1(512)<e^{-512}/512\). Use the alternating entire series through 2048 at scale \(2^{1408}\). Its first omitted absolute term is bounded by \(512^{2049}/2049!\). Each floor error in the factorial recurrence propagates by a product at most \(e^{512}\) (bound a product of length \(b\) by \(512^b/b!\)). The accumulated absolute rounding before conversion is below \(2\cdot2048^2 e^{512}/2^{1408}<2^{-512}\), using e.g. \(e<3\). Four units cover these errors and conversion. The constant logarithm uses \(\log(512/(\pi^2 A))-5\log 2\).
* In §5.3 use \(z^2/4\le2240\), \(iH_i\le i^2\). All four tails past 272 are bounded by \(5\cdot273^2\cdot2240^{273}/(273!)^2\) by the term ratio. The two tails in the exponential and \(W_0\) past 460 are bounded by \(2\cdot75^{461}/461!\). Both bounds are less than \(1/S\). All recurrence roundings after these series are propagated as balls.

### 6.2. Accelerated lattice sums

Put \(B=4096\), \(U_0=2^{368}\), \(0\le j\le70\) and
\[
 b_{nj}=e^{-n/48} B^{-2j}\sum_{x^2+y^2=n}\operatorname{Re}(x+iy)^{4j}.
\]
Compute \(\sum_n b_{nj}/(n-t)\) in units \(1/U_0\), **before** multiplying by \((B/t)^{2j}e^{t/A}/\pi\). This last factor is propagated as a ball. For each vector the summand in \(b_{nj}\) has modulus at most \(e^{-n/48}(n/B)^{2j}\le1\). For \(n>B\) maximize the bound with exponent 140 at \(n=6720\). Shells through 32768 are enumerated in one octant with orbit sizes 1, 4 or 8. The quadratic recurrence in the code has roots \((x\pm iy)^4\).

At scale \(2^{2048}\), 300 positive terms plus the constant evaluate \(e^{1/48}\) with fewer than 602 units of error. Indeed each factorial step contracts by at least a factor 48, and the omitted tail is below one unit. Inverting and successively multiplying with floors gives less than \(2^{26}\) units of error at any retained shell, since the exact and rounded steps are at most one after rescaling and each step adds fewer than 605 units. The absolute normalized angular sum without the exponential is at most \(2^{18}8^{140}\) by counting all points in the enclosing square. Thus each stored \(b_{nj}\) is within two units at scale \(U_0\).

* **Near shells.** For \(n\le8192\) floor \(U_0/(n-t)\) and take the integer dot product, shifting once. At most one denominator has absolute value below \(1/2\), and its reciprocal is at most \(2^{22}\) in modulus. The others cost at most two each. The sum of absolute stored weights after rescaling is below \(2^{19}\) by the vector count. These bounds give total rounding below \(2^{25}\) units.
* **Far shells.** For \(8192<n\le32768\) expand in \(t/B\) through degree 255. Coefficient \(i\) from a shell is \((b_{nj}/n)(B/n)^i\). Its successive floors have error at most three units because \(B/n<1/2\). Stopping at a stored 0 or \(-1\) and omitting the remainder costs at most four units per coefficient, including previous errors. Summing over shells and using Horner evaluation with \(t/B\le7/8\) costs below \(2^{21}\) units including shifts. The discarded geometric remainder per lattice vector is bounded by
\[
 e^{-170} 2^{140}(7/16)^{256},
\]
since its exact magnitude is bounded by \(e^{-n/48}(n/B)^{2j}(t/n)^{256}/(n-t)\), decreasing above 8192. There are fewer than \(2^{18}\) retained vectors, and the ledger bounds the combined remainder below one unit.
* **Infinite tail.** Above 32768, \(9n/(n-t)<11\). The logarithmic derivative of \(e^{-n/48}(n/B)^{140}\) is at most \(-1/64\) there. The remaining sum is bounded by \(11\cdot65\, e^{-682} 2^{420}<1/U_0\).

The radius \(2^{36}/U_0\) in the verifier covers the combined errors. In particular this estimate does not assume any cancellation across shells. The separate image error in §5.2 is added to the final entry.

## 7. Uniform comparison with the bulk GOE law

### 7.1. An interval calculation for the reference CDF

Use the classical bulk GOE formula [equations (1.2)–(1.4)](https://arxiv.org/pdf/math-ph/0604027). The spacing density is the second derivative of the even sine-kernel determinant on an interval of length \(s\). Centering the interval and scaling the even subspace onto \([0,1]\) gives
\[
 E(s)=\det(I-K_s),\qquad
 K_s=\int_0^s v_u\otimes v_u\,du,\qquad
 v_u(x)=\cos(\pi u x/2).
\]
Indeed the kernel equals \(s/2\) times the sum of the two normalized sinc functions at \(s(x\pm y)/2\), with \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\). Since \(E'(0)=-1\), \(F(s)=1+E'(s)\). The derivative is the rank-one determinant difference
\[
 E'(s)=\det(I-K_s-v_s\otimes v_s)-\det(I-K_s).
\]
This follows by trace-norm differentiability and affineness of the determinant along a rank-one direction.

For \(0\le s\le5\), truncate the cosine at degrees \(0,2,\ldots,48\). Taylor's inequality gives uniform error \(\eta=(55/7)^{50}/50!<2^{-65}\). Each outer product changes by at most \(3\eta\) in trace norm, and each of the two operators subtracted from the identity changes by at most \(18\eta\). All these positive operators have trace at most 7. The determinant error for each is at most \(18e^7\eta\). To see the Lipschitz bound, compress to finite dimension and differentiate along the line segment. The adjugate of identity minus a positive matrix of trace at most 7 has norm at most \(e^7\) by bounding products of \(|1-\lambda|\) by products of \(1+\lambda\). Pass to the trace-norm limit. The two errors sum to less than \(2^{-45}\), the padding used by the code.

In the monomial basis \(x^{2i}\), \(0\le i<25\), let \(G_{ij}=1/(2i+2j+1)\), \(c_i=(-1)^i(\pi s/2)^{2i}/(2i)!\), and \(C=\operatorname{diag}(c_i)\). The truncated operator has matrix \(sCGCG\), with one Gram factor from the integral in \(u\) and one from the spatial variable. Its determinant difference is the single bordered determinant
\[
 \det\begin{pmatrix} I-sCGCG & c\\ c^T G & 0\end{pmatrix}.
\]
Expansion by the border proves the identity even for a singular upper-left block. Ordinary interval Gaussian elimination computes this determinant. No empirical fitting or spacing surmise enters the comparison.

### 7.2. Taking a supremum over all thresholds

With the exact gaps sorted as \(x_1\le\cdots\le x_N\), continuity and monotonicity of \(F\) give
\[
 D^+=\sup_s(F_N-F)=\max_i(i/N-F(x_i)),\qquad
 D^-=\sup_s(F-F_N)=\max_i(F(x_i)-(i-1)/N).
\]
The formulas also hold for ties by taking the appropriate end of each tied group. Independently sorting lower and upper endpoints brackets each order statistic. The verifier evaluates the reference CDF at such endpoints, using monotonicity for the intervening interval. A block of ranks \([i,j]\) can be discarded if \(j/N-F(\mathrm{low}_i)\) and \(F(\mathrm{high}_j)-(i-1)/N\), bounded outward, are both at most the corresponding established lower bounds. The recursion checks all remaining ranks. It also checks that all gap bounds lie in \((0,5]\).

The 1,025th level gets an additional strict count of 1,025 in (4) at \(t=(h_{1025}+16)/2^{22}\). This test energy exceeds the certified upper bound on that level. By (1) the next true eigenvalue cannot be below this test, completing the simplicity proof.

### 7.3. Results of the finite certificate

The integer run yields 1,355 free pairs through \(t=3584\). It certifies the following enclosures with outward decimal rounding.

| Quantity | Lower | Upper |
|---|---:|---:|
| \(\lambda_1\) | 55.14632276 | 55.14635300 |
| \(\lambda_{1025}\) | 33309.47973444 | 33309.47976468 |
| Mean of the 1,024 gaps | 1.03842617 | 1.03842618 |
| Minimum | 0.01933826 | 0.01934020 |
| Maximum | 3.20255626 | 3.20255820 |
| \(D^+\) | 0.02179949 | 0.02180053 |
| \(D^-\) | 0.04972802 | 0.04972934 |
| \(\sup_{s\ge0}|F_{1024}(s)-F(s)|\) | **0.04972802** | **0.04972934** |

For example, exactly 526 gaps are at most one, compared with \(F(1)\in[0.54817339,0.54817340]\). The thresholds in the transcript serve as additional checks. The supremum proof uses the ordered jumps. No independence or random sampling assumption is made, and the distance is not assigned a sampling p-value.

## 8. A restriction on convergence rates for the actual billiard

**Theorem 3.** With the specified leading Weyl normalization, let \(D_N^-=\sup_{s\ge0}(F(s)-F_N(s))\). Then
\[
 \liminf_{N\to\infty} N^{3/4}D_N^- \ge
 \frac{1+\sqrt2+\pi/8}{16\pi^2\sqrt{2\pi}\,c^{5/4}}
 > 0.52442702. \tag{8}
\]
In fact this holds for any comparison law on the nonnegative axis of mean one. This controls a moving worst threshold and does not give a positive limiting discrepancy.

### 8.1. A corridor estimate in this symmetry sector

For every large real \(X\), let \(n=\lfloor\sqrt X/\pi\rfloor\), \(w=\sqrt{X-\pi^2 n^2}\). Thus \(0\le w\le\sqrt{2\pi}\,X^{1/4}\). We claim
\[
 \limsup_{X\to\infty}X^{-1/4}\operatorname{dist}(X,\operatorname{spec}(-\Delta_\Omega))
 \le 2\pi\sqrt{2\pi}. \tag{9}
\]
Let \(e(x)=\sqrt2\sin(n\pi x)\), and choose a smooth real \(b\) on \([0,1]\) vanishing on a neighborhood of \([0,1/2]\), with \(b(1)=0\). Use
\[
 e(x)b(y)-b(x)e(y)
\]
on \(\Omega\). This function vanishes on the walls and symmetry cuts and in a neighborhood of the disk. Its squared norm on the sector is \(\|b\|^2-|\langle b,e\rangle|^2\) by antisymmetry and extension to the unit square. Applying \(-\Delta-X\) replaces \(b\) by \(-b''-w^2 b\), so the residual norm is at most \(\|b''+w^2b\|\). These are operator-domain trial functions by integration by parts.

Along any sequence with bounded \(w\), take a fixed nonzero such \(b\). The norm stays bounded away from zero and the residual is bounded. Along sequences with \(w\to\infty\), take
\(b(y)=\chi(y)\sin(w(1-y))\), with \(\chi\) smooth, vanishing near \([0,1/2]\) and unrestricted at 1. Then \(\langle b,e\rangle=o(1)\) since \(n\pi\pm w\to\infty\). The norm tends to \(\|\chi\|/\sqrt2\) by oscillatory averaging. The residual divided by \(w\) is at most \(\sqrt2\|\chi'\|+o(1)\). The infimum of \(\|\chi'\|/\|\chi\|\) is \(\pi\), by the mixed Dirichlet–Neumann problem on the interval of length \(1/2\). In particular multiply \(\sin(\pi(y-1/2))\) on this interval by smooth cutoffs near the left end, converging in \(H^1\). The spectral theorem bounds distance by the residual divided by the norm. Taking the infimum and passing to subsequences proves (9).

At the midpoint of any gap the distance equals half its length. Hence, using the leading Weyl law at \(\lambda_{N+1}\) and absorbing finitely many low gaps,
\[
 G_N=\max_{j\le N} g_j\le
 (4\pi\sqrt{2\pi}\, c^{3/4}+o(1))N^{1/4}. \tag{10}
\]

### 8.2. A boundary term that must appear in the CDF error

Use the [two-term Weyl theorem for piecewise smooth domains, Theorem 3.3.9 and Remark 3.3.10](https://metaphor.ethz.ch/x/2025/fs/401-4444-25L/l4.pdf#page=108). The nonperiodicity hypothesis here follows from the [piecewise concave case in Remark 1.3(ii)](https://nms.kcl.ac.uk/yuri.safarov/Publications/fil_saf.pdf#page=3). All three straight pieces have zero curvature, and the circle is dispersing, with the domain on the exterior. The finitely many corners are transverse. The cited condition concerns zero Liouville measure of periodic phase points, allowing the parallel-wall families. With perimeter \(P_\Omega=1+\sqrt2+\pi/8\), the strict counting function satisfies
\[
 N_\Omega(X)=c X-\frac{P_\Omega}{4\pi}\sqrt X+o(\sqrt X).
\]
This also holds with the inclusive count by squeezing between the strict counts at \(X\) and \(X+1\). Evaluating these bounds at \(\lambda_{N+1}\) handles any multiplicity. Telescoping gives
\[
 \frac1N\sum_{j=1}^N g_j-1
 =\left(\frac{P_\Omega}{4\pi\sqrt c}+o(1)\right)N^{-1/2}.
\]
But by integration of the survival functions this difference equals
\(\int_0^\infty(F-F_N)\,ds\le G_N D_N^-\), since the integrand is nonpositive beyond \(G_N\). Combining with (10) proves (8). Integer square roots in the verifier enclose the coefficient between 0.52442702 and 0.52442703.

## 9. Scope, dependencies and prior work

The finite theorem uses standard Sobolev traces and gluing on Lipschitz domains, the variational and spectral theorems, Fourier separation, the periodic Gaussian heat kernel, and the stated bulk GOE identity. For the cylindrical identities see the published mathematical reference on [Bessel series](https://dlmf.nist.gov/10.8), [recurrences](https://dlmf.nist.gov/10.6), [integrals](https://dlmf.nist.gov/10.9), [interlacing](https://dlmf.nist.gov/10.21) and [addition formulas](https://dlmf.nist.gov/10.23). The exponential-integral convention is [equation 6.2.4](https://dlmf.nist.gov/6.2). Theorem 2 also uses the variational principle for eigenvalue sums. The two-term Weyl input is needed only for Theorem 3. None of the cited theorems is proved by the Python run.

The [original spectral statistics study](https://doi.org/10.1103/PhysRevLett.52.1) and [periodic-disk quantization by the KKR method](https://www.sciencedirect.com/science/article/pii/0003491681901895) precede this work. Angular determinants, Gaussian splitting and numerical level comparisons are established methods. Compare also the [small-scatterer quantization study](https://arxiv.org/abs/chao-dyn/9710012) and [multipole convergence for scattering](https://doi.org/10.1137/20M1370914). The proposed contributions here are the two-sided high-frequency law for the ordered errors of the specified relaxation, the certified complete prefix with a rigorous uniform bulk comparison, and the one-sided rate constraint for the fixed sector. Priority is not established by a literature search.

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-000609/) asks for convergence at every fixed threshold. Theorem 1 has fixed sample size. Theorem 2 bounds the error in replacing the ordered spectrum, without deriving its distribution. Theorem 3 rules out certain fast uniform rates and is compatible with convergence. Proving or refuting convergence, including control of the fraction of zero gaps as the sample grows, remains open here.
