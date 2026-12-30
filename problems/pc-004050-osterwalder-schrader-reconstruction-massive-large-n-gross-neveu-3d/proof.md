# Reflection forms on the free Dirac null space in the massive three-dimensional Gross–Neveu model

**PC-4050 (PC-004050) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

The free limit of a positive-time fermion Gram matrix can have a large kernel. Even an arbitrarily accurate absolute estimate on its entries can miss a negative eigenvalue in this kernel. Here is a way to determine the scales of **all** its eigenvalues for a family of exact, interacting Gross–Neveu integrals. The regulator cuts off Euclidean frequency as well as spatial momentum. In fact it violates reflection positivity on its full test space.

We use a joint limit. The mass in the reference Dirac operator is one, by choice of units. Take side length and ultraviolet scale both equal to \(L\to\infty\), with \(N\) integral and
\[
             L^{-M}\le \lambda=N^{-1/2}\le L^{-30},
             \qquad 30\le M<\infty \text{ fixed}.                    \tag{1}
\]
The exponents give ample room in elementary determinant estimates. No optimality is claimed. The bare action and the tuning are in §2. Section 9 gives a comparison criterion involving only fermionic moments. Theorem 3 in §10 identifies the joint continuum limit of a larger collection of rescaled local fields and proves its growth, symmetry, clustering and reflection properties.

**Theorem 1.** Choose any fixed finite-dimensional space of smooth compactly supported linear spinor and conjugate-spinor tests in \(t>0\), involving finitely many fixed flavors. Use the exterior algebra on the tests, with complex coefficients. Along (1) the exact normalized reflection form is strictly positive on this algebra for all sufficiently large \(L\). This includes arbitrary mixed degrees, overlapping supports within a half, and linear combinations depending on \(L,N\) in the chosen algebra. For an adapted basis described below the matrix has the form
\[
             \operatorname{diag}(\lambda^{d_j})
             [G+o(1)]\operatorname{diag}(\lambda^{d_j}),\qquad G>0. \tag{2}
\]
Here \(G\) is an explicit continuum matrix, independent of the cutoff profiles. The changes of basis and their inverses stay bounded. Thus the ordered eigenvalues in any fixed basis are comparable, in order, to \(N^{-d_j}\). For the eigenvalue statement we take the test space split by field type and by the free null space as below. An arbitrary subspace inherits positivity by inclusion.

The integers \(d_j\) can be computed without any functional integral. Write the linear space as \(A\oplus H\), where \(H\) is its free null space. A letter in \(H\) is a smeared Dirac equation. On words with \(r\) such letters apply the following operation \(P_k\) for \(0\le k\le\lfloor r/2\rfloor\).

* Choose \(k\) disjoint pairs of opposite-type equation letters. Pair the underlying smearings pointwise in spin and flavor and put **minus** this scalar test in a symmetric tensor factor for each pair.
* Retain all unpaired letters in their original exterior order. Sum with the signs for bringing the oriented pairs to the front, spinor first in each pair. Count each matching once. In particular \(P_0\) is the identity.

Choose a basis adapted to the increasing kernels of \(P_k\), with the next map after the last defined to be zero. If \(k\) is the largest index with nonzero image on a basis vector, then
\[
                             d_j=r-k.                               \tag{3}
\]
Before using this basis take the fermionic Wick polynomial with the **actual same-side two-point function** as subtraction (§5). For example, a product of \(r\) independent unbarred equation letters has squared norm of order \(N^{-r}\). An equation letter paired with its barred counterpart with nonzero scalar overlap has, after subtraction, squared norm of order \(N^{-1}\). A linear combination cancelling that overlap has scale \(N^{-2}\) if it is nonzero and has exactly two equation letters and no others.

The main point is strict positivity of the entire rescaled form, even after cancellations between contact terms. The proof uses the continuum of masses in the scalar bubble, an injectivity argument in a free Fock space, and control of graphs left after two-point subtraction. Merely testing the scalar bubble or proving convergence to free fermions would leave the exponents in (3) undetermined.

**Boundary of the claim.** The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004050/) asks about a continuum construction at fixed sufficiently large finite \(N\), on the whole test space. Neither the order of quantifiers nor the renormalization assertion is the same here. We make no identification of (1) with that construction. The [1991 ultraviolet construction](https://doi.org/10.1103/PhysRevLett.66.3233) motivates the question. There are conflicting secondary accounts. An [older monograph, near reference 119](https://webspace.science.uu.nl/~ferna107/papers/root.pdf#page=410) attributes all the axioms to a preprint, whereas [arXiv:1203.3991v2, §3.5, p. 24](https://arxiv.org/pdf/1203.3991#page=24) reports that most remained unverified. We do not use either assertion as a theorem. Background on the leading scalar propagator is in [hep-lat/9208022, §I](https://arxiv.org/pdf/hep-lat/9208022), and on free Dirac positivity in [arXiv:0705.0712](https://arxiv.org/abs/0705.0712). The arguments needed here are given below.

## 2. A local quartic integral and its exact scalar representation

Let \(s\) be the spin dimension. Use Hermitian Euclidean Clifford matrices \(\gamma_\mu\), \(\mu=0,1,2\), with anticommutator \(2\delta_{\mu\nu}\). Let \(D=\gamma\cdot\partial+1\), \(C=D^{-1}\). On the periodic three-torus of side \(L\) write
\[
 \int_k^L=L^{-3}\!\!\sum_{k\in(2\pi/L)\mathbb Z^3},\qquad
 \int_k=\int d^3 k/(2\pi)^3 .
\]
Use the Fourier convention \(e^{ikx}\) for inversion. Take a smooth real radial profile \(0\le\chi\le1\), one on the unit ball and zero outside radius two. Write \(c_k=\chi(k/L)\). Keep only modes with \(c_k>0\), and extend the covariance by zero on the others. Define
\[
 C_L(k)=(1+i\gamma\cdot k/c_k)^{-1}=v(k)-i\gamma\cdot u(k),\quad
 v(k)=\frac{c_k^2}{|k|^2+c_k^2},\quad u(k)=\frac{c_k k}{|k|^2+c_k^2}.
\]
In particular \(C_L^* C_L=vI\), \(\|C_L\|\le1\), and \(\operatorname{tr}C_L=sv\). Set
\[
 T=s\int_k^L v(k),\quad a=T+b_L,\quad L^{-1}\le b_L\le B,\quad b_L\longrightarrow b\ge0 .
\]
With \(J=\sum_{i=1}^N\bar\psi_i\psi_i\) use the action
\[
 \sum_i\langle\bar\psi_i,(i\gamma\cdot k/c_k+b_L/a)\psi_i\rangle
                   -\frac1{2Na}\int J(x)^2\,dx .                    \tag{4}
\]
The bilinear notation denotes the Fourier pairing, without conjugating the independent barred variables. Use weight \(e^{-S}\) and the convention \(\langle\psi\bar\psi\rangle=C_L\) for the reference Gaussian. This is an attractive local Gross–Neveu interaction with a positive bare mass. In particular the scalar integration below does not replace the quartic by a long-range interaction.


Let \(\sigma\) be a real field on modes up to \(5L\), with Lebesgue coordinates in a real orthonormal Fourier basis. Use another smooth radial profile \(0\le\rho\le1\), one up to radius four and zero outside radius five. Let \(\phi=\rho(-i\partial/L)\sigma\), \(U\) multiplication by \(\phi\) compressed to the retained fermion modes, and \(X=C_L U\). Up to constants the scalar weight is
\[
 e^{-a\|\sigma\|_2^2/2-N\lambda\operatorname{Tr}X}
                          \det(1+\lambda X)^N,\qquad
 R=(1+\lambda X)^{-1}C_L .                                         \tag{5}
\]
The trace includes spin and momenta for one flavor. Conditional fermion moments are signed Wick sums with \(R\) diagonal in flavor. Products with the determinant are understood by minors at singular matrices. Indeed \(\operatorname{Tr}X=T\int\phi\), and integrating the linear source \(-\lambda(J+NT)\) gives \(\lambda^2\int(J+NT)^2/(2a)\) in the exponent. The profile is one on every mode of \(J\). This proves (4)–(5).

For \(\theta(t,\mathbf x)=(-t,\mathbf x)\) use the antilinear order-reversing involution
\[
 \Theta\psi_\alpha(x)=-\sum_\beta\bar\psi_\beta(\theta x)(\gamma_0)_{\beta\alpha},
 \qquad
 \Theta\bar\psi_\alpha(x)=-\sum_\beta(\gamma_0)_{\alpha\beta}\psi_\beta(\theta x),
 \qquad \Theta\phi(x)=\phi(\theta x).
\]
Write \(Q(F,G)=\langle(\Theta F)G\rangle\). The reflected adjoint of the Dirac kernel is the original kernel, by \(\gamma_0\gamma_j\gamma_0=-\gamma_j\) for spatial \(j\). More precisely, with \(J_0 f(x)=\gamma_0 f(\theta x)\), \(J_0 C_L^*J_0=C_L\) and \(J_0 U^*J_0=U_{\theta\phi}\). Thus reflection conjugates the determinant by cyclic interchange of factors and takes \(R^*\) to \(R_{\theta\phi}\) under \(J_0\). Wick expansion gives Hermiticity of \(Q\), including all Grassmann signs. No pointwise sign of the determinant is required. Compact tests are embedded in the central fundamental cell for large \(L\).

## 3. The scalar Hessian, its kernel, and its mass spectrum

The quadratic part of (5) is a Gaussian with precision \(B_L(q)\) on \(\sigma\) and covariance \(K_L(q)=\rho(q/L)^2/B_L(q)\) on \(\phi\), where
\[
 B_L(q)=a+s\int_k^L [v(k)v(k+q)-u(k)\cdot u(k+q)].
\]
The trace loop vanishes beyond \(4L\). Since \(|u|^2+v^2=v\), translation of the sum gives
\[
 B_L(q)=b_L+\frac s2\int_k^L
       \big(|u(k)-u(k+q)|^2+|v(k)+v(k+q)|^2\big).                   \tag{6}
\]
In particular \(b_L\le B_L\le b_L+2T\).

**Kernel estimates.** For fixed bounded sets of position differences, both position kernels \(C_L(x),K_L(x)\) converge off zero to \(C(x),K(x)\) and satisfy
\[
             |C_L(x)|+|K_L(x)|\le c (|x|+L^{-1})^{-2}.             \tag{7}
\]
Here and below the argument distinguishes Fourier symbols from position kernels. The limiting scalar symbol at \(z=|q|^2\) is
\[
 K(z)=\frac1{B(z)},\qquad
 B(z)=b+\frac{s}{8\pi}(z+4)\int_2^\infty\frac{du'}{z+u'^2}.        \tag{8}
\]

Here are details to justify the estimates for joint removal of the cutoffs. First replace all grid integrals in the precision by continuum integrals, denoting the resulting smooth symbol by \(\widetilde B_L\). For every fixed integer \(p>3\) the error on the grid is \(O_p(L^{-p})\), uniformly in \(q\). Indeed for a derivative of order \(j\),
\[
 |\partial^j u(k)|\le c_j\langle k\rangle^{-1-j},\qquad
 |\partial^j v(k)|\le c_j\langle k\rangle^{-2-j},
 \qquad \langle k\rangle=(1+|k|^2)^{1/2}.
\]
These follow by differentiating on the plateau and rescaling on the transition annulus. Derivatives of order \(p\) in \(k\) of the loop integrands have uniformly bounded \(L^1\) norms. In each product distribute the decay exponents between two Hölder norms, possible since the sum of exponents exceeds three. The same bound holds for the \(T\) integrand. Integration by parts and summation over nonzero images in Poisson summation give the error asserted.

Uniformly for \(|q|\le 6L\) and \(Q_*=1+|q|\),
\[
 \widetilde B_L(q)\asymp Q_*,\qquad
 |\partial_q^j\widetilde B_L(q)|\le c_j Q_*^{1-j}\quad(j\ge1).
                                                                    \tag{9}
\]
For the upper bound integrate (6) inside \(|k|\le2Q_*\) using the pointwise bounds, and outside using \(c Q_* \langle k\rangle^{-2}\) for the difference of the \(u\)'s. The \(v\) terms are bounded in squared integral. Their positive sum also gives a constant lower bound. For large \(|q|\) integrate on \(|q|/64<|k|<|q|/32\) in the plateau. There \(|u(k)|\ge 1/(2|k|)\) and \(|u(k+q)|\le 1/|k+q|\), giving the linear lower bound. The same proof works up to \(10L\), increasing the fixed denominators if needed.

For derivatives of order \(j\ge2\) split each loop factor into smooth dyadic shells, including a bounded low shell. For shell radii \(1\le S\le R_*\), put all derivatives on the larger shell by translating the integration variable. Its differentiated supremum is \(O(R_*^{-1-j})\) and the smaller shell has integral \(O(S^2)\). Overlap requires \(R_*\gtrsim Q_*\). Summing first in \(S\), then in \(R_*\), gives (9). A difference quotient of step \(Q_*/4\) with the second derivative remainder gives the first derivative bound. Thus \(\rho^2/\widetilde B_L\) and \(C_L\) have symbol estimates of order \(-1\) to every fixed derivative order. The grid error after inversion and Fourier summation is \(O_p(L^{3-p})\) by (9) and the grid approximation.

On fixed momentum sets (6) now converges by the tail bound just used. In the limit the two squares combine to \((|q|^2+4)/[(1+k^2)(1+(k+q)^2)]\). Using \(1/(ab)=\int_0^1[ta+(1-t)b]^{-2}dt\) and radial integration gives for the denominator integral
\[
 \frac1{8\pi}\int_0^1\frac{dt}{\sqrt{1+t(1-t)z}}
 =\frac1{4\pi\sqrt z}\arctan(\sqrt z/2)
 =\frac1{4\pi}\int_2^\infty\frac{du'}{z+u'^2}.
\]
This proves (8). In position space a continuum shell of radius \(R_*\) is bounded by \(c_p R_*^2(1+R_*|x|)^{-p}\) by rescaling and integration by parts. On fixed bounded sets the noncentral periodic images sum to \(O_p(L^{-p})\) over all shells for \(p>3\). Summing central shells up to \(O(L)\) proves (7) and gives uniformly small high-shell tails away from zero, proving convergence.


**Spectrum.** In the plane cut along \((-\infty,-4]\), \(B\) maps the upper half-plane into itself, since the imaginary part of \((z+4)/(z+u'^2)\) equals \((u'^2-4)\operatorname{Im}z/|z+u'^2|^2\). It is positive on the real interval \((-4,\infty)\). With \(\eta=s/(8\pi)\) the boundary values for \(w>4\) are
\[
 B(-w+i0)=b+\eta\,\frac{4-w}{2\sqrt w}
       \left(\log\frac{\sqrt w+2}{\sqrt w-2}-i\pi\right),\quad
 K(z)=\int_4^\infty\frac{\nu(w)\,dw}{z+w},\quad
 \nu(w)=\frac{\eta(w-4)}{2\sqrt w\,|B(-w+i0)|^2}>0 .              \tag{10}
\]
Indeed the boundary formula follows by integrating (8). There are no zeros off the cut by the preceding sign test and conjugation. A Cauchy contour about the cut gives the stated density from \(-\operatorname{Im} K/\pi\). The large arc vanishes since the arctangent formula gives \(K=O(|z|^{-1/2})\) uniformly on the slit large circle. Near \(-4\) the integral in (8) has a nonzero logarithmic leading term, so even at \(b=0\) the small arc contributes \(O(1/|\log\epsilon|)\) for radius \(\epsilon\). In that case the density has an integrable singularity of order \(1/[(w-4)\log^2(w-4)]\). There is no missing threshold atom.

## 4. Replacement estimates for the exact integral

Let \(\mathbb E_0\) denote the Gaussian of §3 on the finite scalar space and normalize all integrals initially by its partition function \(Z_0\). Write \(\mathcal U=\{\|\sigma\|_2\le L^5\}\). The number of real scalar and one-flavor fermion coordinates is \(O(L^6)\) each. Fourier Cauchy–Schwarz gives \(\|\phi\|_\infty\le c L^{3/2}\|\sigma\|_2\le c L^7\) on \(\mathcal U\). There,
\[
 N\log\det(1+\lambda X)-N\lambda\operatorname{Tr}X
       =-\tfrac12\operatorname{Tr}X^2+O(L^6\lambda L^{21}).
\]
This is the norm-convergent logarithm series since \(\|\lambda X\|\le c\lambda L^7\). The linear terms cancel exactly. Consequently the density relative to the Gaussian differs from one by \(O(L^{-3})\) uniformly on \(\mathcal U\), including a possible phase.

**Tail check, also for external insertions.** For any finite matrix \(Y\),
\[
 |\det(1+Y)|\le
 \exp\{\operatorname{Re}\operatorname{Tr}Y+\tfrac12\operatorname{Tr}Y^*Y\}.
\]
Apply \(\log x\le x-1\) to squared singular values. Moreover
\(\operatorname{Tr}X^*X\le T\|\phi\|_2^2\le T\|\sigma\|_2^2\) by Parseval, dropping the input projection in the Hilbert–Schmidt norm. For a moment with \(f\) active flavors, fixed independently of \(L\), use this inequality on \(N-f\) determinants. On the others combine each determinant with its whole conditional Wick minor. For \(d_0\) one-flavor modes the norm of a determinant times an exterior power of the inverse of \(1+\lambda X\) is bounded by \((1+\lambda\|U\|)^{d_0}\), by complementary singular values. The test norms and \(\|C_L\|\) are bounded. This argument applies before splitting a Wick minor into separate pairings.

The leftover linear trace has magnitude at most \(f\lambda d_0\|U\|\). Including the minor bounds, the absolute integrand is bounded by a fixed constant times
\[
 \exp\{-b_L\|\sigma\|_2^2/2+c_f\lambda L^{6+3/2}\|\sigma\|_2\}.
\]
Completing a square, reserving \(b_L\|\sigma\|_2^2/8\) for the tail and integrating a Gaussian, the integral outside \(\mathcal U\) divided by \(Z_0\) is at most
\[
              O\big(\exp[-c L^9+O_f(L^6\log L)]\big).
\]
Here \(B_L\le cL\) follows from (6), and \(b_L\ge L^{-1}\). The same negligibility holds under the Gaussian with any fixed polynomial factors of polynomially bounded coefficients, by Gaussian moments or the same bound. In particular the partition function relative to \(Z_0\) is \(1+O(L^{-3})\), real by reflection and positive for large \(L\). Exact two-point functions on fixed smears are bounded since \(\|R\|\le2\) on \(\mathcal U\). One can apply the tail estimate to linear combinations of full moments with any fixed polynomial growth in \(L\), including all rescalings in (2). On the good set, replacing the normalized weight by the Gaussian is valid to \(o(1)\) on functions bounded in Gaussian \(L^1\). We will verify this bound **after** the cancellations. An absolute \(O(L^{-3})\) error on unscaled moments would not suffice.

## 5. Null letters and two-point subtraction

Work first on the continuum half-space. For rows \(h\) and columns \(l\), smooth compactly supported in \(t>0\) with flavor indices included, write
\[
 H(h)=\int h D\psi,\qquad
 \bar H(l)=\int(\bar\psi\overleftarrow D)l,\qquad
 \bar\psi\overleftarrow D=-\partial_\mu\bar\psi\,\gamma_\mu+\bar\psi .
\]
The involution sends these fields to their opposite type with the same reflection matrices as ordinary fields. We use \(H\) also for their linear span when no confusion is possible.

For \(E=(1+|\mathbf p|^2)^{1/2}\) the positive-time kernels
\(C(t,\mathbf p)\gamma_0\) and \(-\gamma_0 C(-t,\mathbf p)\) equal \(e^{-Et}\) times the projections
\[
 P_+(\mathbf p)=\tfrac12[1+(1-i\boldsymbol\gamma\cdot\mathbf p)\gamma_0/E],
 \qquad
 P_-(\mathbf p)=\tfrac12[1-\gamma_0(1-i\boldsymbol\gamma\cdot\mathbf p)/E].
                                                                    \tag{11}
\]
These formulas follow by differentiating \(e^{-E|t|}/(2E)\). Contracting \(\Theta\psi\) against \(\psi\) transposes the first kernel with exchanged spatial arguments, and contracting \(\Theta\bar\psi\) against \(\bar\psi\) gives the second. Hence both blocks are positive, and a null test annihilates the entire corresponding cross kernel. The equations of motion give null tests since \(DC=CD=1\) is supported on the diagonal.

Conversely, for a null row \(f\), the row \(h=f C\), with integration over the first variable of \(C\), vanishes on the negative half-space by (11) and polarization against arbitrary point evaluations there. It solves \(hD=f\) in kernel composition notation. This smooth convolution is real analytic outside \(\operatorname{supp} f\), directly from \(C=(1-\gamma\cdot\partial)e^{-|x|}/(4\pi |x|)\), where the differential operator acts on the entire scalar kernel. It therefore vanishes on the unbounded complementary component, which contains a strip up to some positive time. Thus \(h\) has compact support in \(t>0\). For a column use \(Cl\) with the same reasoning. This proves the characterization and uniqueness of the preimages by invertibility of \(D\). Enlarge a given test space to include its field-type components if necessary, then split into \(A\oplus H\) by type. The free one-particle map on \(A\) is injective.

For a word \(F\) use \(W_L F\) for the signed sum over partial pairings within the word replacing each paired couple by **minus** the exact interacting two-point function. Leave the unpaired letters in order. It is an invertible triangular linear map with unit diagonal by degree. Its inverse and itself are uniformly bounded on each fixed space by §4. On the reflected side use the reflected prescription. In the conditional Wick evaluation of \(Q(W_L F,W_L G)\) this subtracts the exact two-point function from each same-side pair, leaving all cross pairs unchanged. For a fixed full matching this follows by summing independently over whether each internal pair was precontracted. We use this identity on \(\mathcal U\) only.


## 6. Separating the contact term before taking the limit

We give the pair estimates explicitly. Averages marked by a subscript \(g\) use the exact scalar weight restricted to \(\mathcal U\) and renormalized there. They need not be averages under a positive measure. Use \(\mathring Y=Y-\langle Y\rangle_g\) for same-side pairs and \(\mathring Y=Y\) for cross pairs. Exact same-side subtraction differs from this rule by a superpolynomially small number by §4. Pair kernels in the table are integrated against the underlying tests, i.e. \(h,l\) for equation letters. Orientation is spinor followed by barred spinor.
\[
\begin{array}{c|l}
 \text{pair}&\text{conditional pair after the subtraction of §5}\\ \hline
 A,\bar A & \mathring R\\
 H,\bar A & -\lambda\,\mathring{(\phi R)}\\
 A,\bar H & -\lambda\,\mathring{(R\phi)}\\
 H,\bar H & -\lambda\,\mathring{(\phi I)}
                    +\lambda^2\,\mathring{(\phi R\phi)}
\end{array}                                                        \tag{12}
\]
There are uniformly \(O_p(L^{-p})\) errors on fixed smears for every \(p\). In the first term of the last line \(I\) denotes the identity kernel. Its cross smearing is identically zero. For same-side smearing that term is
\(-\lambda\int h(x)l(x)(\phi(x)-\langle\phi(x)\rangle_g)\,dx\).

To check (12), in the uncut algebra one has
\[
 DR=I-\lambda\phi R,\quad RD=I-\lambda R\phi,\quad
 DRD=D-\lambda\phi+\lambda^2\phi R\phi.
\]
With the cutoff use the two resolvent identities and
\(R=C_L-\lambda C_L U C_L+\lambda^2 C_L U R U C_L\).
Here \(DC_L\) and \(C_LD\) are bounded multipliers, equal to one on \(|k|\le L\). On the **outside smears** replacing these by the identity costs \(O_p(L^{-p})\) in \(L^2\) for arbitrary \(p\), by rapid decay, also with one extra derivative. The multiplication operators can be bounded by \(cL^7\) on \(\mathcal U\), and \(R\) already includes the internal projections. No cutoff is dropped on a rough internal product. The free \(I,D\) terms disappear under subtraction or separated supports. This proves the table. Its errors remain negligible in all fixed products even after dividing by fixed powers of \(\lambda\), by the lower bound in (1).

**Algebra of cancellations.** Fix the counts of \(A,H\) letters to be \(a_0,r\) on a side. The codomain of \(P_k\), in a fixed order convention, is
\[
 \operatorname{Sym}^k S\otimes\bigwedge^{a_0}A\otimes
                         \bigwedge^{r-2k}H ,
\]
where \(S\) spans the scalar products of underlying opposite-type equation tests, with the flavor sum included. Identifications with exterior words include their shuffle signs. Applying the one-pair operation to the residual word and multiplying into the symmetric factor gives \((k+1)P_{k+1}\). Pair removals have even degree, so their order creates no extra sign. This proves nesting of the kernels. For each \(a_0,r\), choose bases of complements of \(\ker P_k\) in \(\ker P_{k+1}\), including \(\ker P_0=0\). Images under \(P_k\) of the chosen vectors at that level are independent.

Selecting \(j\) first terms of the last line of (12) on one side is precisely \(P_j\) followed by evaluation on copies of the centered scalar field. The remaining pairs use only the other terms. This factorization holds before the scalar integration, because the contact is a commuting number and the remaining pair expression is multilinear alternating in the remaining letters. Moving a complete pair past the opposite word has positive sign. Reflection gives the same operation on the other side, by reversal and the two factors of \(-\gamma_0\) in the scalar pairing.

With \(j\) contacts the power contributed on this side is \(\lambda^{j+r-2j}=\lambda^{r-j}\). On a basis vector at level \(k\), every term with \(j>k\) vanishes algebraically. Dividing the vector by \(\lambda^{r-k}\) therefore leaves no negative powers. For the leading contribution take \(j=k\), and for each remaining equation letter use a fermion carrying an extra factor \(-\phi\) at its own point. We next justify that all coefficients left over are bounded after integration.

## 7. Convergence of the rescaled matrix

In (12) after stripping the displayed powers replace \(R\) by \(C_L\). On \(\mathcal U\), \(\|R-C_L\|\le c\lambda L^7\), so even with two multiplications by \(\phi\) the individual error is \(O(\lambda L^{21})\). Center the replacement variables with respect to \(\mathbb E_0\). For the single scalar or a single multiplication with fixed smears this changes the center by \(o(1)\) since (7) integrated against smooth bounded tests on a fixed compact set bounds the Gaussian variance. For a single multiplication next to \(C_L\), the latter applied to the other smooth test is uniformly bounded by Fourier decay. For the double multiplication **first subtract its Gaussian mean**, which in general need not be bounded. In kernel notation the centered variable on one side is
\[
 \int h(x) C_L(x-y)l(y)
       [\phi(x)\phi(y)-K_L(x-y)]\,dx\,dy.                            \tag{13}
\]
The difference between the good-set and Gaussian means of the raw variable equals its centered good-set expectation. This is \(o(1)\) by §4 once (13) is bounded in Gaussian \(L^2\). For a cross pair the bracketing subtraction is absent and the two supports are separated.


**Uniform moment bound.** Expand any fixed even absolute moment of the centered building blocks by the real Gaussian pairing rule, with conjugates as necessary. The same proof handles their joint products. A scalar contact supplies one vertex with a scalar slot. An ordinary letter has a fermion slot and a residual equation letter has one slot of each kind. A vertex has at most one edge of either kind. By (13) a scalar pairing parallel to a same-side fermion edge is forbidden. Cross edges have bounded kernels by separation, so delete them for upper bounds, retaining the integrations. Each remaining component is a path, an isolated vertex, or an alternating even cycle of length at least four.

On the common compact integration region each edge is bounded by a constant times \(g(x)=|x|^{-2}\mathbf 1_{|x|\le R_0}\), with \(R_0\) large enough. Paths integrate by \(g\in L^1\). For an \(n\)-cycle the integral is bounded by the volume times \(g^{*n}(0)\), finite by the convolution inequality with \(g\in L^{n/(n-1)}\) for \(n\ge4\). Explicitly one may first convolve \(n-1\) factors into \(L^n\), then pair with the last. These estimates apply to absolute values, prove the required moment bounds, and give integrable majorants for passage to the limit by (7). The same bounds with no fermion edges cover pure scalar tests. Hölder's inequality now controls products when one factor is replaced with a uniformly small error on \(\mathcal U\). The Gaussian tail outside \(\mathcal U\) is negligible by the moment bounds. This also proves the assertion about the change of center in (13) without estimating a divergent constant by an absolute density error.

It follows that all \(j<k\) contributions on either side tend to zero after rescaling. For \(j=k\) we obtain the following **explicit rule for \(G\)**.

1. Take \(P_k\) of each vector. Interpret each scalar test as a smeared field \(\phi\). Use a free fermion for each \(A\), and \(-\phi\psi\) or \(-\bar\psi\phi\) smeared with the underlying test for each remaining \(H\). Denote this last type of letter by \(B_f\), with \(f\) its underlying test. The minus sign in a scalar contact is already in \(P_k\).
2. Pair fermions with \(C\), with the usual alternating signs, and scalars with \(K\) of (8). Omit same-side \(A,A\) pairs and omit a scalar edge parallel to a same-side fermion edge. These are precisely the Gaussian mean subtractions in (12). There is no omission across the plane.
3. Integrate the resulting kernels and sum. The preceding argument proves absolute convergence term by term. In particular no choice of extension of the singular product \(C(x)K(x)\) at zero enters this rule.

This proves convergence in (2). We have yet to exclude a kernel of \(G\).

## 8. Why the continuum matrix is strictly positive

Give each point fermion in \(t>0\) its one-particle vector from (11), with spatial Fourier phase and factor \(e^{-Et}\), in the direct sum by type and flavor. Give a point scalar the vector
\[
 e^{-t\sqrt{|\mathbf p|^2+w}}e^{i\mathbf p\cdot\mathbf x}
 \quad\text{in}\quad
 L^2\!\left(\frac{d^2\mathbf p}{(2\pi)^2}
          \frac{\nu(w)\,dw}{2\sqrt{|\mathbf p|^2+w}}\right),\quad w>4 .
\]
Signs of Fourier phases are fixed by the cross kernel, with a change of \(\mathbf p\) if needed. Both point-vector norms are bounded on any compact subset of \(t>0\). Their inner products give precisely the cross kernels by (10)–(11).

Define a vector for each positive-side expression in rule 1 of §7. Sum over its internal partial matchings allowed by rule 2, contracting matched slots and putting the remaining fermions in exterior Fock space and the remaining scalars in symmetric Fock space. Use exterior products whose inner product is the determinant, and symmetric products whose inner product is the permanent. Internal signs are the signs of bringing contracted fermions forward in oriented pairs. The integrations are norm convergent by the same path and cycle estimates, since all remaining point vectors are bounded. Taking inner products gives exactly rule 3. Indeed internal matchings on the two sides can be fixed first. Reversal in \(\Theta\) makes the signed sum of cross fermion matchings the determinant in the original positive orders, and each scalar permutation has positive sign. Thus \(G\) is a Gram matrix.

We need two separation facts.

* The one-particle vectors of all spin, type and flavor components at any finite set of distinct positive points are independent. A null combination of these point sources would give a convolution with \(C\) vanishing in \(t<0\), as in §5. This convolution is analytic on the connected complement of the finite set. It is locally integrable even at the points. Thus it vanishes as a distribution, so applying \(D\) gives zero source. Consequently the point spaces are in algebraic direct sum even for the whole family of points. Modulo the finite-dimensional image of \(A\) they remain independent outside a finite exceptional set. To see this, intersect that image with the algebraic span of all point spaces. A basis of the intersection involves only finitely many points. Discard those points.
* For a symmetric compactly supported integrable Hilbert-valued coefficient of \(d\) scalar points in \(t>0\), its integral against the \(d\)-fold scalar point vectors determines it uniquely. In spectral variables the resulting function is a Fourier–Laplace transform, up to a nonzero normalization. If zero in the tensor space, it vanishes almost everywhere for the independent variables \((\mathbf p_j,E_j)\) on the open region \(E_j>\sqrt{|\mathbf p_j|^2+4}\), by the strictly positive density in (10). Continuity and analyticity of the transform of a compactly supported coefficient imply it is identically zero. This follows one real coordinate at a time on a product of open intervals, followed by Fourier uniqueness. Test with scalar functionals for the Hilbert-valued assertion. For \(d=0\) the map is the identity.

Consider any nonzero combination of the level images \(P_k\) of the adapted vectors. They form an independent family in the direct sum indexed by \((a_0,h,k)\), where \(h=r-2k\) counts the residual equation letters. Choose the maximum scalar count \(d=h+k\) occurring and, at that count, the maximum fermion count \(f=a_0+h\). Project the proposed Fock vector onto exactly \((d,f)\) open slots of the two kinds. No internal matching can contribute to this projection, since it decreases at least one count and never increases the other.

After undoing the scalar transform, fix the \(d\) scalar points, distinct and outside the exceptional set, almost everywhere. The fermion coefficient lies in the exterior algebra of the direct sum of the image of \(A\) and the point spaces at these points. Project it according to **which subset of the scalar points carries a fermion**. A subset of size \(h\) specifies \(k=d-h\) and \(a_0=f-h\). In this projection the coefficient, in independent spin and flavor components and an exterior basis of \(A\), is exactly the evaluation of the corresponding tensor in
\[
                \operatorname{Sym}^k S\otimes\bigwedge^{a_0}A
                                      \otimes\bigwedge^h H .
\]
For clarity, symmetrizing the scalar slots sums over all allocations of the scalar-only tests to the complement of the subset. Permuting the occupied points back to their point order introduces the exterior sign on the \(H\) tests. This gives the symmetrized scalar-only evaluations times the alternating component evaluations of the \(H\) tests, with a common nonzero combinatorial factor and \((-1)^h\). The injections of \(S\) and of the underlying \(H\) tests into ordinary functions induce injections of their symmetric and exterior tensors into functions of independent variables. For instance, on each finite-dimensional test space component evaluations span the dual, and their tensor products separate tensors. Almost-everywhere equality is sufficient by smoothness. The case of no scalar points just uses exterior powers of the injection of \(A\).

If the projected vector vanished, every maximal tensor would therefore be zero, a contradiction. This proves \(G>0\). In finite dimension convergence now implies uniform positive lower and upper bounds on the rescaled form. Undoing the diagonal scaling and the uniformly bounded invertible changes of basis proves the eigenvalue assertion by min–max and completes Theorem 1.


## 9. A sufficient continuum estimate and the open boundary

We spell out a version involving only **connected fermion functions**. This avoids assuming an auxiliary-field measure for the continuum construction. Let \(S_N\) be normalized reflection-Hermitian even alternating moments on the same smears and let \(S_N^*\) be the reference family (4) with \(L=N^{1/60}\), \(b_L=b+L^{-1}\). Connected functions are defined by the signed partition expansion with even blocks, in the original order within blocks. Assume for each fixed test family the following as \(N\to\infty\), after any cutoff removals defining \(S_N\).

* On a cross two-point block with \(r'\) equation letters the difference \(S_{N,2}-S^*_{N,2}\) is \(o(\lambda^{r'})\).
* On every block of size \(2p\ge4\) with \(r'\) equation letters the difference of connected functions is \(o(\lambda^{r'})\). Include blocks entirely on one side.

These are sufficient conditions, deliberately stated before projecting out any contact cancellations. There is no comparison assumption on same-side two-point functions. Use the two-point subtraction appropriate to each family.

**Corollary 2.** Under these assumptions the same rescaled Gram limit \(G\) holds for \(S_N\). In particular every fixed finite test algebra eventually has strictly positive form. If its same-side two-point functions stay bounded, the same eigenvalue orders hold as well.

**Proof.** In the signed partition formula the Wick subtraction removes exactly the internal two-point blocks. Expand every remaining block as reference plus difference. Fix a disjoint collection of difference blocks and sum the rest. The remaining factor is the two-point-subtracted reference moment on the remaining letters, with the exterior signs of extracting the fixed blocks. For each removed letter separate its type \(A,H\) and its side. Suppose \(s_1,s_2\) equation letters were removed from the respective original levels \((r_1,k_1),(r_2,k_2)\). The difference factors together are \(o(\lambda^{s_1+s_2})\) for a nonempty collection. Their normalized coefficients are uniformly small on a fixed finite basis.

To use cancellations in the remaining reference factor, sum over the choices of the positions removed, keeping the block pattern and side/type counts fixed. Equivalently apply the exterior coproduct that splits a word into the removed and remaining slots, with shuffle signs, then evaluate the ordered difference tensors on the removed slots. Applying \(P_j\) on the remaining slots before this evaluation amounts to first applying \(P_j\) to the original word and then splitting off the removed slots from the unpaired letters. Both count the same disjoint choices, with the same sign since complete pairs are even. Thus on side \(i\) no level above \(k_i\) survives. By §§6–7 the remaining reference factor on these residual tensors is \(O(\lambda^{\sum_i(r_i-s_i-k_i)})\), also valid if an exponent is negative. This can equally be read off by expanding in the adapted basis of the residual kernel spaces. The product vanishes after division by \(\lambda^{\sum_i(r_i-k_i)}\). Only the all-reference term survives. This proves the corollary.

For example, with ordinary tests only, plain convergence of the relevant connected functions suffices. At the other extreme the condition on a fully differentiated connected \(2p\)-point block asks for \(o(N^{-p})\), regardless of the total degree of the polynomials in the Gram matrix. The comparison estimate is **not proved** for the card's continuum distributions. In particular local counterterms in a comparison of two schemes cannot be ignored just because opposite half-spaces are disjoint.

**Why the quantifiers matter.** For each sufficiently large but fixed cutoff in (1), positivity actually fails on some positive-time linear tests. Translation invariance makes the exact two-point operator diagonal in momentum, and it tends to \(C_L\) in operator norm on the retained modes up to \(o(1)\) by §4 and the good-set resolvent bound. The bounds used there apply uniformly to unit \(L^2\) tests. At a momentum with nonzero time component and bounded norm, for example the first positive time frequency with zero spatial momentum, the two-point block is nonzero. The reflection kernel couples this frequency to its negative with an invertible spin reflection and has zero diagonal on the two separate time frequencies. Hermiticity therefore gives a block of the form
\(\left(\begin{smallmatrix}0&U_1\\U_1^*&0\end{smallmatrix}\right)\)
with \(U_1\ne0\), which has a negative direction. All retained Fourier coefficients can be prescribed by smooth tests supported in any positive open box inside the cell. Otherwise a nonzero trigonometric polynomial would vanish on that box. Thus this is a genuine finite-cutoff witness. Its tests vary with the cutoff. It gives no negative direction at fixed smearing in the continuum.

Theorem 1 resolves arbitrarily deep free null directions in a joint limit, and Corollary 2 isolates comparison estimates for finite test spaces. Even proving those estimates for the continuum family would leave the need for positivity at **one fixed \(N\) on all tests**, including unbounded degree and all allowed flavors. The ordinary, unscaled, fixed-flavor joint moments here converge to the free Dirac moments by §§3–4 and the resolvent bound. Their limit cannot establish interacting reconstruction. Alternation, translations and reflection Hermiticity hold at these cutoffs, and the limiting kernels (7)–(10) have rotationally covariant continuum forms. No uniform restoration of Euclidean covariance, reconstruction growth bounds, clustering, or full reflection positivity for the specific fixed-\(N\) continuum construction is inferred. The answer to PC-4050 remains open in this work.


## 10. A continuum hierarchy for the rescaled local fields

There is a second consequence, now concerning convergence as distributions of several variables. It gives a non-Gaussian family satisfying the positivity, covariance, statistics, growth and cluster conditions in the question in a **different scaling regime**. It also explains the role of the extra scalar in §8.

**Theorem 3.** In (1)–(4), use fixed external flavor labels. Consider these local fields of the original integral.
\[
 \psi,\quad \bar\psi,\qquad
 \Xi_L=\lambda^{-1} D\psi,\quad
 \bar\Xi_L=\lambda^{-1}\bar\psi\overleftarrow D,\qquad
 Y_L=-\frac{\lambda}{a}(J+NT).
                                                                    \tag{14}
\]
For any fixed list of \(n\) such fields the joint moments converge on Schwartz tests flat on the pair diagonals (all jets zero there). To evaluate on the torus, multiply each coordinate by a fixed smooth window equal to one for \(|x|\le L/16\) and zero for \(|x|\ge L/8\), obtained by dilation. The limits are the moments, away from coincidences, of
\[
               \psi,\quad\bar\psi,\qquad
             -\phi\psi,\quad-\bar\psi\phi,\qquad \phi,              \tag{15}
\]
where the fermion is free of mass one and the independent scalar is generalized free with covariance (8). Products here are specified by the pairing formula below. There exists an extension of this family to all Schwartz tests which is reflection positive, Euclidean covariant under translations and the spin cover of proper rotations, graded symmetric and clustering. For one fixed component list its growth satisfies
\[
 |S_n(F)|\le c^n(n!)^2
 \max_{|\alpha|\le n}\sup_{x\in\mathbb R^{3n}}
       (1+|x|)^{4n}|\partial^\alpha F(x)|.                         \tag{16}
\]
This is a linear-order factorial bound of the form used in [Axioms for Euclidean Green's Functions II, §IV.1](https://doi.org/10.1007/BF01608978). We give direct proofs of the listed properties. No use of a scalar-only reconstruction theorem for fermionic fields is needed.

For example at four distinct points, with flavors \(i\ne j\), the connected function of \(\Xi_i(x),\bar\psi_i(y),\Xi_j(z),\bar\psi_j(w)\) is
\[
                         C(x-y) C(z-w) K(x-z)                       \tag{17}
\]
with the two sets of spin indices separate. Each disconnected pairing either violates flavor or contains a mixed two-point function with a single scalar, hence vanishes. The right side is nonzero for suitable components. This non-Gaussian behavior comes from a composite in an independent free system. It is no evidence of scattering of the elementary fermions in the card's theory.

### 10.1. Identification from the finite integral

We supply the estimates for joint tests here because products of disjointly supported linear smears alone do not control passage to a diagonal.

First the scalar insertion \(\phi\) in (5) can be used for \(Y_L\) in (14) on flat tests up to vanishing errors. Conditional on the Grassmann variables, completing the Gaussian square gives mean \(Y_L\) exactly and covariance \(a^{-1}\rho^2(-i\partial/L)\). Equivalently insert \(Y_L\)'s by taking the corresponding \(\phi\)'s with all partial pair subtractions at this last covariance. This identity follows by expanding the Gaussian source exponential, also for mixed fermion observables. In each subtraction the multiplier \(\rho^2\) can be replaced by one on a smooth joint test with a superpolynomial error, since it is one below \(4L\). The resulting delta gives zero. We detail the error estimates in the next paragraphs.

In the integral with scalar insertions, use the tail argument of §4. On \(\mathcal U\) use the **unsubtracted** resolvent identities of §6, dividing by \(\lambda\) for each equation letter. The terms \(I,D,\phi I\) are supported on the diagonal, with at most one derivative, and vanish on these tests. Up to superpolynomial errors the remaining contractions are exactly those of (15) with the conditional fermion kernel \(R\) and the scalar from (5). In particular two equation letters leave \(\phi R\phi\), with positive sign.

For the superpolynomial errors just invoked, it suffices to use rough polynomial bounds at fixed \(n\). Expand the windowed test in a multiple Fourier series on the torus. Its coefficients are bounded by
\(c_{p,n} L^{-3n}(1+\sum|k_i|)^{-p}\)
for any fixed \(p\), by integration by parts and uniform \(L^1\) derivative bounds. On each product of Fourier waves, the raw conditional moment on \(\mathcal U\), or any product in its fixed-order expansion, costs at most a polynomial in \(L,1+\sum|k_i|\). Indeed the waves have norm \(L^{3/2}\), each \(D\) costs at most \(1+|k_i|\) up to a constant, the inverses of \(\lambda\) cost at most \(L^M\), and multiplication by \(\phi\) is bounded by \(cL^7\). A covariance subtraction on two waves costs at most \(L^3/a\), with or without the profile. On the tail use the full minors before splitting, with the extra scalar factors bounded by powers of \(cL^{3/2}\|\sigma\|_2\) and wave volume factors. Each multiplier replacement in the good region is exact unless some exterior frequency exceeds \(L\). Summing there with arbitrarily large \(p\) beats every fixed polynomial. This proves the claims, including for tests with coinciding support projections.

For the next replacement, \(R\to C_L\), the small error is a **fixed** power of \(L\). Here the rough wave bound would be insufficient. For a pair of composite letters let \(m=(x+y)/2\), \(u=(y-x)/2\) and use the deterministic distribution
\[
 T_L(F)=\int dx\,dy\ C_L(x-y)K_L(x-y)
 \left[F(x,y)-\zeta(y-x)\big(F(m,m)+u\cdot(\partial_2-\partial_1)F(m,m)\big)\right],
                                                                    \tag{18}
\]
where \(\zeta\) is a fixed smooth real radial function, one near zero and zero outside the unit ball. Kernels in (18) are periodized, and tests and Taylor subtraction are on the central Euclidean region, extended by zero for tests. Only \(|x-y|\le L/4+2\) is needed. Use the same oriented order for every fermion pair, with the spinor first. On this pair write the conditional contraction as the sum of
\[
         \phi(R-C_L)\phi,\qquad
         C_L(x-y)[\phi(x)\phi(y)-K_L(x-y)],\qquad T_L .              \tag{19}
\]
The replacement of \(C_L K_L\) by \(T_L\) is exact on the flat test because every pair involves distinct slots. In a product all the pair distributions act on disjoint sets of variables, and restriction or differentiation at one diagonal preserves flatness at any disjoint one. Other pairs simply use \(R=C_L+(R-C_L)\), with one factor \(-\phi\) for each composite endpoint.

For product tests on unit boxes at arbitrary locations in the window, the first summand of (19) costs \(O(\lambda L^{21})\) times the product of test suprema on \(\mathcal U\). The second is bounded in every fixed Gaussian moment by §7. The third is bounded by a constant times the two test norms with up to two derivatives, by the order-two Taylor remainder and \(|x-y|^{-4}\) bound near the diagonal. All estimates are uniform in the locations. Indeed (7) holds throughout \(|x|\le L/4+2\) by the same image estimate. For the path and cycle argument just use the union of the boxes of bounded total volume, bounding each edge of length greater than one by a constant and deleting it. The one-factor and scalar-only cases have the same bounds. This gives uniform product estimates by Hölder, and §4 justifies replacing the good-set density by the Gaussian with \(o(1)\) error.

For general tests partition each slot by a smooth partition into translates of bounded boxes. On each product box use a Fourier series on slightly larger boxes, multiplying the waves by smooth cutoffs one on the smaller supports. The sum of the absolute coefficients times the individual \(C^2\) norms of these localized waves is bounded uniformly in \(L\), and tails are summably small. In detail, integration by parts with \((1-\Delta)^4\) in each slot gives a bound
\(c_{F,n}\prod_i\langle m_i\rangle^{-5}\langle k_i\rangle^{-8}\)
for integer box indices \(m_i\) and fixed-box Fourier indices \(k_i\), by Schwartz decay. Wave norms with two derivatives cost \(O(\langle k_i\rangle^2)\). The window derivatives are uniformly bounded. This expansion is used **after** (19), so no flatness is required of its factors. It proves the claimed small errors for joint tests.

The remaining Gaussian expectation expands by pairings. A scalar and fermion edge joining the same two vertices can occur only as the separate component \(T_L\), since the second summand of (19) deletes this pairing. Everything else converges by the path and cycle bounds and (7). The terms \(T_L\) converge by dominated convergence in (18) to \(T_\infty\) obtained with \(C,K\). First take fixed boxes and then use the summable bound above. This establishes Theorem 3's convergence claim and specifies an extension on all tests, by using \(T_\infty\) for each double edge. Convergence of the original unsubtracted fields on unrestricted tests is not asserted.


### 10.2. Bounds and reflection for the extension

The limiting rule independently pairs all fermion slots with \(C\) and all scalar slots with \(K\), inserting a minus sign on each composite vertex, the fermion matching sign, and (18) with limiting kernels on each double edge. These double edges are isolated two-vertex components. The midpoint Taylor prescription commutes with interchange of the two coordinates and with Euclidean motions, since \(u\) and \(\partial_2-\partial_1\) both change sign under interchange. Thus covariance and the reflected adjoint identities of the kernels extend to this prescription. Alternation of all odd fields, including exchanges between the two kinds of spinors, follows from the matching signs. Scalar slots commute. Normalization is \(S_0=1\).

For growth, (7) and the explicit free kernel give the small-distance estimates. Formula (10) gives for \(r=|x|>0\)
\[
               K(x)=\frac1{4\pi r}\int_4^\infty e^{-\sqrt w r}\nu(w)\,dw .
\]
This follows by Fourier transformation of each massive resolvent, justified on Schwartz smears by (10), or by its heat integral. For \(r\ge1\) this is \(O(e^{-2r}/r)\) since \(\int e^{-\sqrt w}\nu(w)\,dw<\infty\). Consequently every simple edge is bounded by \(g_0(x)=c|x|^{-2}e^{-|x|/2}\). Choose a root vertex in each graph component and reserve a weight \((1+|x_{\rm root}|)^{-4}\) for it from the right of (16). For disjoint double edges expand each Taylor remainder by its integral second-derivative formula near zero. The variables at which derivatives are taken differ from the original ones by at most one. Thus the root weights still work at a cost of a constant per component. On the transition annulus use the separate first-order terms with bounded coefficients. At most two derivatives per double edge are used, for a total of at most \(n\), and the relative-coordinate integrals cost only a constant per double edge by \(\int_{|x|\le1}|x|^{-2}dx<\infty\) and the exponential tail.

The root integrals are finite. Each path costs at most \(\|g_0\|_1\) per edge in relative coordinates. A cycle of length \(l\ge4\) costs at most \(\|g_0\|_{4/3}^4\|g_0\|_1^{l-4}\) by the convolution inequality. All graph bounds are exponential in \(n\). Each species has at most \(n\) slots, so the number of pairings is at most \((n!)^2\). This proves (16). In particular replacing the radial weight by sums of coordinate monomials of degree at most \(4n\) costs at most \((1+3n)^{4n}\), still of factorial growth. Finite spin or fixed finite flavor sums add at most an exponential factor.

For clustering translate one block of a product test by a spatial vector \(v\), leaving the other fixed. Graphs without any connection between blocks factor exactly in block order. For compact supports a connecting edge has length at least \(|v|-O(1)\). For a connecting double edge the Taylor correction vanishes for large separation. One may reserve an exponential factor \(O(e^{-|v|/4})\) from a connecting edge and integrate the remainder as above. For general Schwartz tests the graph bounds are uniform under independent block translations. Indeed assign the root weight relative to its own block's shift, keeping the same integrable relative-coordinate bounds, with shifts of at most one in Taylor remainders. Equivalently apply the proof of (16) using products of weights in the untranslated test variables. Approximation by compact tests proves clustering.

Finally, take arbitrary compact positive-time polynomials of the fields (15). Use the internal-matching construction of §8, now allowing all internal contractions and using \(T_\infty\) for internal double edges. The double-edge vertices have no open slots, so derivatives in their prescription act only on test functions. The other integrations against point vectors converge by the same estimates on compact sets. Across the reflection plane a double edge is the ordinary product of the two cross kernels. Indeed the test vanishes near that diagonal and so do its derivatives. Pairing the vectors therefore gives the exact reflection form of the extension. This proves positivity, including mixed degrees. The argument works on joint smears by direct integration or the smooth tensor expansion of §10.1. Schwartz functions supported at positive times follow by compact approximation and (16). If support at the boundary is allowed with zero extension smooth, first translate the supports a small distance inward. This completes the proof of Theorem 3.

### 10.3. Relation to the open question

In (14) both the growing normalization of the equation field and the scalar density sum over flavors matter. Holding just the original linear fields fixed loses (17). The estimates control a simultaneous removal of infrared and ultraviolet cutoffs with rapidly increasing \(N\). In particular the log-determinant estimate in §4 is not small when \(N\) is fixed as \(L\) increases. No exchange of these limits, uniqueness of a renormalization trajectory, or positivity for the interacting fixed-\(N\) Schwinger functions follows. Theorem 3 addresses the continuum fluctuations in this explicitly stated joint regime only.

