# A zero right derivative for the magnetic Scott function

**PC-012133 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and conventions

I obtain, in the normalization of the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012133/),

\[
                 0\le \tfrac14-S(\kappa)=o(\kappa)
                 \qquad(\kappa\downarrow0).                         \tag{1}
\]

I also obtain a restriction on possible lowering fields. Fix **any** \(L<\infty\), \(L>0\). If the magnetic field in the hydrogenic variational problem is required to vanish outside \(|x|\le L\kappa^{-2}\) in Scott coordinates, the optimized coefficient equals \(1/4\) for all sufficiently small \(\kappa\) depending on \(L\). Here one can use the physical curl cost. The same statement holds for a support restriction on the vector potential with full derivative cost. The support restriction is imposed before removing the infrared cutoff.

The proof gives a uniform estimate for the weak-field hydrogenic trace, including amplitudes that go to zero arbitrarily fast compared with the inverse square root of the support radius. This last regime needs a separate argument. The result leaves open a deficit of size \(o(\kappa)\) from fields extending still farther, as well as the possibility of a transition at positive coupling. In particular I do **not** conclude constancy on any unrestricted interval.

### Normalization and external reduction

Use \(p=-i\nabla\), the Pauli matrices \(\sigma\), \(V(x)=1/|x|\), and write

\[
 H_A=(\sigma\cdot(p+A))^2-V,\quad H=H_0,\quad
 b(A)=\|\nabla A\|_2,\quad m(u)=\min(u,0).
\]

All traces include both spins and **are signed**. We use the full derivative in \(b\). Its square equals the squared curl norm in Coulomb gauge. For unrestricted fields minimizing the full derivative cost gives the same answer by gauge invariance and orthogonal projection. We first treat compact potentials with full derivative cost. Section 7 passes to compact magnetic fields and the curl cost by a localized gauge change.

Let \(\chi=\cos\theta\), where \(\theta\) increases smoothly from 0 to \(\pi/2\) on \(1<|x|<3/2\) and is constant elsewhere. Use the normalized step \(g(u)/(g(u)+g(1-u))\) with \(u=2(|x|-1)\), \(g(u)=e^{-1/u}\) for \(u>0\) and zero otherwise. Set \(\chi_N(x)=\chi(x/N)\) and
\[
 T_N(A)=\operatorname{Tr} m(\chi_N H_A\chi_N),\qquad
 W_N=-\frac{2}{15\pi^2}\int \chi_N^2 V^{5/2}.
\]
We use [arXiv:1105.0521](https://arxiv.org/abs/1105.0521), Theorem 2.4, (2.12)–(2.13), and its nonmagnetic limit (discussion after (4.20)). They give
\[
 S(\kappa)=\lim_{N\to\infty}\inf_A
     \{T_N(A)-W_N+b(A)^2/\kappa\},\qquad
 \lim_N(T_N(0)-W_N)=1/4.                                         \tag{2}
\]
Indeed take their cutoff \(\phi(x)=\chi(2x)\) and radius \(2N\). The full derivative cost dominates the cost in (2.12) and coincides with it on the recovery sequence in (2.13). One may use \(H^1\) potentials throughout. Their \(2S_{\rm paper}\) equals the card's \(S\). In Hartree units put \(y=2x\), \(A_{\rm Hartree}(x)=2A(y)\). The Hamiltonian, including Coulomb terms, and the integrated squared curl both acquire a factor two, so \(\kappa=8\pi Z/c^2\) is unchanged. Compare [arXiv:2204.10081](https://arxiv.org/abs/2204.10081), (3.43)–(3.44), Theorem 3.18 and Remarks 3.19. The small-coupling interval used here is the common validity interval for (2) and the atomic asymptotics. No numerical endpoint is needed.

Hereafter infima of signed traces can equivalently be taken over finite rank positive contractions of finite form energy by the spectral variational principle. For localized forms one can use smooth test vectors by approximation (the localization map is multiplication by the cutoff). All the vector potentials below are real. The estimates also hold by form approximation for compactly supported \(H^1\) potentials. Sobolev and Hardy inequalities control the multipliers in the forms. Write \(C\) for finite constants that can change from line to line.

### Main trace estimates

Use \(F_\mu(A)=\operatorname{Tr}m(H_A+\mu)-\operatorname{Tr}m(H+\mu)\), \(\mu>0\). For compactly supported \(H^1\) potentials the projections below \(-\mu\) have finite rank, for example by the form bound \(H_A\ge p^2/2-V-C|A|^2\) and the usual bound-state count with the shift. The following two estimates will be proved.

* **Compact fields.** For fixed \(0<c<\infty\), as \(R\to\infty\) and \(b(A)\to0\) jointly,
\[
 \liminf_{\mu\downarrow0} F_\mu(A)\ \ge
                 -o(1)\,b(A)^2\sqrt R
 \quad (\operatorname{supp} A\subset B_{cR},\ b(A)>0),  \tag{3}
\]
uniformly over those fields. For \(R\ge1,\ b(A)\le1\) there is also the bound with \(C_c\) in place of \(o(1)\).
* **Unrestricted fields.** For dyadic \(N\to\infty\) and any sequence with \(b=b(A)\to0,\ Nb^2\to\infty\),
\[
                  T_N(A)-W_N\ge 1/4-o(b).                          \tag{4}
\]
There is no support assumption in (4). Constants in the proof of (4) multiplying \(1/\sqrt R\) at the matching radius are independent of \(K\) after taking the large-radius limit.

I use three analytic inputs beyond (2) and standard operator inequalities. They are the threshold Besov resolvent estimate in §2, smooth local spectral asymptotics in §§2 and 4, and the sharp magnetic local lower bound in §6. In particular the weaker remainder \(O(h^{-2+\epsilon})\) of Theorem 2.2 in arXiv:1105.0521 alone would not suffice for the proof of (4). The proof of (3) is independent of the sharp magnetic bound. The distinction matters for checking the dependencies.

## 2. Local spectral estimates down to zero width

Use the unitary change \(x=r y\), \(r\ge1\), and multiply energies by \(r\). Write
\[
 h=r^{-1/2},\quad D_h=-ih\nabla_y,\quad d_h=\sigma\cdot D_h,\quad
 G=D_h^2-|y|^{-1},\quad a(y)=\sqrt r\, A(ry),\quad \nu=r\mu .
\]
Then \(rH_A\) in these coordinates is \(G+L_h(a)+|a|^2\), where \(L_h(a)=d_h(\sigma\cdot a)+(\sigma\cdot a)d_h\). The \(L^2\) norm of the gradient of \(a\) is unchanged.

Local estimates refer to a fixed compact annulus in \(y\), allowing enlargement by a fixed amount away from zero. For \(r=1\) we also allow a fixed ball containing the origin (the core). Let \(E_e={\bf1}_{[-e,e]}(G)\), \(0<e\le1\), and \(T={\bf1}_{(-\infty,1]}(G)\). For a local smooth cutoff \(\zeta\) and \(J=D_h^\alpha\), \(|\alpha|\le2\) (only \(\le1\) in the core), we need
\[
 \|\zeta J E_e\|_{2\to2}^2\le C\min(1,e/h),\qquad
 \| (J E_e)(y,\cdot)\|_2^2\le C h^{-3}e.                            \tag{5}
\]
For \(T\) the same bounds hold with \(e=1\). Rows of kernels include spin indices, and the row bounds are local essential suprema.

**Proof.** Apply [arXiv:1106.4654](https://arxiv.org/abs/1106.4654), Theorem 1.3, with decay exponent 1 at \(z=ie/r\). The attractive Coulomb potential is covered by Condition 1.1. One can use \(-\langle x\rangle^{-1}\) for the smooth part, with an \(L^2_{\rm loc}\) difference of order \(|x|^{-3}\) at infinity. The Besov norm on a ball of radius \(Cr\) costs at most \(C\sqrt r\) times the \(L^2\) norm by (2.1) of that paper. Removing each weight \(f_{|z|}^{1/2}\) costs at most \(C r^{1/4}\). Thus the localized resolvent of \(H\) has norm at most \(Cr^{3/2}\), that of \(G\) at \(ie\) at most \(C/h\). Since \(E_e\le2e\,\operatorname{Im}(G-ie)^{-1}\), this proves the undifferentiated operator bound. Interior elliptic estimates applied successively to \(G^j E_e\) give the differentiated bounds, with the same gain, since \(\|\zeta G^j E_e\|\le e^j\|\zeta E_e\|\).

For clarity, the pointwise bound for \(e<h\) needs more than ordinary Sobolev embedding. We give the argument. On a slightly larger annulus extend the potential smoothly to a bounded smooth potential, equal to the Coulomb potential there, and call the extended operator \(\widetilde G\). We use the smooth local Weyl law with \(O(h^{-2})\) remainder, including fixed semiclassical derivatives on the two sides, for energies near zero. See [arXiv:1608.03963](https://arxiv.org/abs/1608.03963), Theorem 2.1.6(ii), Remark 2.1.7. The energy surface has \(|\xi|\) bounded away from zero locally, so the momentum microhyperbolicity hypothesis holds in finitely many patches. This gives squared row norms \(O(h^{-2})\) on intervals of width \(h\) there. It yields
\[
 \|[J(1+(\widetilde G/h)^2)^{-m}](y,\cdot)\|_2\le C_m h^{-1}
\]
for sufficiently large fixed integer \(m\), by summing those intervals. Outside a fixed energy neighborhood of zero the extra powers absorb the \(O(h^{-3/2})\) row bound for a sufficiently high inverse elliptic power, from scaled Sobolev embedding. Now
\[
 \|(1+(\widetilde G/h)^2)^m\zeta E_e\|\le C_m(e/h)^{1/2}
 \qquad (e\le h).
\]
Indeed commuting each \(G\) through a smooth localized differential operator with bounded semiclassical coefficients gains a factor \(h\), and each \(G\) reaching \(E_e\) gains \(e\). The remaining local derivatives of every fixed order satisfy the operator bound already proved. Taking \(\zeta=1\) near the evaluation point proves (5). For \(h\le e\) small the local Weyl bound for \(G\) itself gives \(C h^{-3}(e+h)\). For the rest and for \(T\) use local elliptic estimates and scaled Sobolev on a fixed bounded energy interval. The spectrum below a sufficiently large fixed negative energy is negligible on the annulus. Indeed its count is \(O(h^{-3})\) by the hydrogen spectrum, and iterated cutoff energy estimates in a slightly larger forbidden annulus give \(O(h^M)\) there for each normalized eigenfunction, to any fixed order \(M\). Each iteration uses the positive lower bound on \(-V-\lambda\) there and the \(h^2|\nabla\zeta|^2\) cutoff error. Polynomial derivative losses are harmless since \(\lambda\ge-C h^{-2}\).

In the core \(h=1\), local \(H^2\) estimates for \(u=E_e v\) and \(Gu\) give local \(C^{0,1/2}\) bounds \(C\sqrt e\|v\|_2\). These estimates follow by the cutoff energy identity, Hardy's inequality to absorb \(1/|y|\), then the Laplace equation. In \(\Delta u=-Gu-u/|y|\) subtract the explicit term \(-u(0)|y|/2\) from \(u\). The remaining right hand side is locally \(L^4\) with the same bound since \(|y|^{-1/2}\in L^4_{\rm loc}\). Interior \(W^{2,4}\) bounds give the required first derivative rows. For \(T\) the spectrum involved at \(h=1\) is bounded. This proves (5).

## 3. A relative energy inequality and compactness

Let \(\Gamma\) be a finite rank positive contraction of finite form energy and let
\[
 P={\bf1}_{G<-\nu},\quad Q=\Gamma-P,\quad
 d=\operatorname{Tr}(G+\nu)Q,\quad Z=T-P,\quad U=1-T.
\]
Use \(0<\nu<1/8\). The defects \(M_-=P(1-\Gamma)P,\ M_+=(1-P)\Gamma(1-P)\) are positive contractions. We have
\[
 Q^2\le M_-+M_+,\qquad d=\operatorname{Tr}|G+\nu|(M_-+M_+)\ge0.       \tag{6}
\]
This follows by expanding \(Q^2\) and using \(\Gamma^2\le\Gamma\). In particular the squared matrix elements of the \(P\)-to-\((1-P)\) block of \(Q\), weighted by the energy difference, sum to at most \(d\), counting that block once. Throughout, spectral sums on continuous subspaces mean spectral integrals, equivalently the joint calculus of left and right multiplication by \(G\) on Hilbert–Schmidt operators.

For \(a\) supported on one of the patches in §2 write \(\alpha=\|a\|_{H^1}\), \(\beta=\|a\|_2\). We claim
\[
\begin{split}
 |\operatorname{Tr} L_h(a)\Gamma|
 &\le C h^{-3/2}\sqrt{\alpha\beta+h^2\alpha^2}\sqrt d
       +C h^{-3/5}\alpha d^{4/5}+O(h^{-3}\nu\alpha),\\
 \operatorname{Tr}|a|^2\Gamma
 &\le C h^{-3}\beta^2+C h^{-6/5}\alpha^2 d^{3/5}.
\end{split}\tag{7}
\]
The trace of \(L_h(a)P\) vanishes by the spin sum and a real spatial eigenbasis. We detail all the estimates for \(Q\).

**Diagonal blocks in \(T\).** Let \(M=M_-\) or \(Z\Gamma Z\), and \(\rho\) the sum of the densities of \(M\) and \(d_h M d_h\). On the patch one has \(\rho\le C h^{-3}\) by (5). Split the rows of \((1,d_h)^{\mathsf T} M^{1/2}\) with the spectral split of \(|G+\nu|\) at \(s\in(0,1/2)\) on the left of \(M^{1/2}\). The small-energy rows have squared norm \(\le C h^{-3}(s+\nu)\). The squared norm of the remaining rows, integrated on the patch and then in \(s\), is \(\le C d\) by the local \(L^2\) operator bound on \(T\) and layer cake. Wherever \(\rho>C' h^{-3}\nu\), integrating up to \(c h^3\rho\) with \(c\) small and \(C'\) large gives at least \(c' h^3\rho^2\) pointwise by the triangle inequality. Hence
\[
                \|\rho\|_{L^2(\mathrm{patch})}
                 \le C h^{-3/2}\sqrt d+C h^{-3}\nu .
\]
Use \(2|u||d_h u|\le |u|^2+|d_hu|^2\) and pair with \(|a|\).

**Opposite sides of the threshold in \(T\).** For spectral values \(\lambda<-\nu\le\lambda'\le1\), decompose by the larger absolute energy in dyadic ranges \((e/2,e]\) down to \(4\nu\), with a top range for energies larger than a fixed constant. Equivalently use dyadic \(e=1,1/2,\ldots\) with the top range extended to infinity and stop with a bottom box of size at most \(8\nu\). In the non-bottom ranges \(\lambda'-\lambda\gtrsim e\). Each range is a disjoint union of at most two rectangles. For such rectangles the Hilbert–Schmidt norm of the corresponding block of \(L_h(a)\) is at most
\[
 C h^{-3/2} e^{1/2}\min\{\,\beta\min(1,\sqrt{e/h}),\quad
                                      (h/e)\alpha\,\}.             \tag{8}
\]
For the first bound, put the \(a\)-weighted rows on one side in Hilbert–Schmidt norm and the other localized factor in operator norm, using (5) on both. For the second bound commute with \(G\) and divide by the spectral gap between the rectangles' sides in the two spectral variables. In \([G,L_h(a)]\), the commutator with \(d_h\) is a smooth multiplier of order \(h\) on the annulus. In \([D_h^2,\sigma\cdot a]\) write each summand as \(D_{h,j}(-ih\sigma\cdot\partial_j a)+(-ih\sigma\cdot\partial_j a)D_{h,j}\). After integration by parts at most two derivatives act on either spectral factor, so (5) gives \(C h^{-3/2}e^{1/2} h\alpha\) before division. The top range uses the bounds for \(T\). In the core \(h=1\) the first bound suffices. All form commutations follow first for smooth \(a\), then by \(H^1\) approximation.

Sum the squares in (8) divided by the gap. The dimensionless sum is bounded by
\[
 C\beta^2\sum_{e\le h}e/h
   + C\sum_{h<e\le1}\min\{\beta^2,(h/e)^2\alpha^2\}
 \le C'\alpha\beta ,
\]
using \(\min(u^2,v^2)\le uv\). Apply (6) and Cauchy–Schwarz. In the bottom box use the trace norm bound \(C h^{-3}\nu\|a\|_1\) from factoring \(|a|^{1/2}\) on each side and (5), together with \(\|Q\|\le1\). This proves the asserted estimate for these blocks with no logarithm in \(h\).

**High positive energy.** The \(U,T\) block is bounded by \(C\sqrt d\,\|L_h(a)T\|_{\rm HS}\le C\sqrt d\,h^{-3/2}(\beta+h\alpha)\), with the first constant absorbing both orientations. For \(M=U\Gamma U\), a cutoff equal to 1 on the patch satisfies
\[
 \operatorname{Tr} (1+D_h^2)\zeta M\zeta\le C d.
\]
The deep Coulomb spectrum depends on \(h\), so the estimate requires a local argument to obtain the form bound by \(\langle u,Gu\rangle\) for vectors in \(U\). The local elliptic estimate gives
\(\|(1+D_h^2)\zeta u\|\le C(\|Gu\|+\|u\|)\)
by the interior estimate on the annulus (in the core use Hardy at \(h=1\)). Interpolate this estimate on the spectral subspace \(U\) with the \(L^2\) multiplication bound, using the positive scales \(G|_U\) and \(1+D_h^2\). This gives the required square-root bound. The kinetic Lieb–Thirring inequality now gives \(\|\rho_{\zeta M\zeta}\|_{5/3}\le C h^{-6/5} d^{3/5}\). Pair with \(|a|^2\), then use Cauchy–Schwarz in the form \(L_h(a)\) and \(\|a\|_5\le C\alpha\). The second line of (7) follows by splitting \(\Gamma^{1/2}\) on the left into \(T,U\), bounding the first density by that of \(T\) and using the preceding estimate for \(U\). This completes (7).

### Returning to physical Scott coordinates

Now \(P_\mu={\bf1}_{H<-\mu}\) and \(D=\operatorname{Tr}(H+\mu)(\Gamma-P_\mu)\), so \(d=rD\). Write \(L(A)=H_A-H-|A|^2\). Suppose \(A\) is supported in \(B_{cR}\). Split \(A\) by a smooth additive dyadic partition into a core and patches \(r\) up to \(C_c R\), of bounded overlap, with derivatives \(O(1/r)\). For each piece \(\alpha_r\le C b\) by the scale invariance and Sobolev's inequality \(\|A\|_6\le Cb\). The same holds if \(b\) is an upper bound for the gradient norm. Put \(B=b^2\sqrt R\). Multiplying (7) by \(r^{-1}\) and summing yields
\[
\begin{split}
 |\operatorname{Tr}L(A)\Gamma|
 &\le C_c\sqrt{BD}+C_c b R^{1/10}D^{4/5}+o_\mu(1),\\
 Y(A):=\operatorname{Tr}|A|^2\Gamma
 &\le C_c B+C_c b^2 R^{1/5}D^{3/5}.
\end{split}\tag{9}
\]
The first term comes from summing \(r^{1/4}\sqrt{\alpha_r\beta_r+h_r^2\alpha_r^2}\sqrt D\), \(h_r=r^{-1/2}\). For \(Y\) use bounded overlap and sum \(\sqrt r\,\beta_r^2\) for the low part. For fixed \(R,b\) the \(o_\mu(1)\) is uniform in the fields and states. In what follows all limits in \(\mu\) are taken first, so errors can be made arbitrarily small relative to any prescribed positive \(B\).

Young's inequality, \(b\le1\), and \((b R^{1/10})^5=b^3 B\) imply
\[
 \operatorname{Tr}(H_A+\mu)\Gamma-\operatorname{Tr}m(H+\mu)
              \ge D/2-C_c B-o_\mu(1).                              \tag{10}
\]
This proves the rough bound following (3).

**Compactness at the matching radius.** Suppose now \(R\to\infty,\ b\to0,\ D=O(B)\). Write \(f_R(y)=\sqrt R\, A(Ry)/b\). Along a subsequence \(f_R\) converges strongly in \(L^2\) and weakly in \(H^1\) to \(f\) by compact support and Rellich's theorem. Approximate \(f\) in \(H^1\) by smooth \(f_j\) supported in a fixed ball away from the origin for each \(j\), with a possibly shrinking inner hole. This is possible by first smoothing and then cutting out the point at \(H^1\) cost \(O(\sqrt{\text{radius}})\) for each smooth function. Put \(A_j(x)=b f_j(x/R)/\sqrt R\). Then
\[
 \lim_{j\to\infty}\limsup_{R\to\infty}
 \frac{|\operatorname{Tr}L(A-A_j)\Gamma|+Y(A-A_j)}{B}=0              \tag{11}
\]
in the iterated sense just specified. Indeed the high-energy terms divided by \(B\) are \(O(b^{3/5}+b^{6/5})\). In the low terms the radii \(r\le\delta R\) cost at most \(C(\delta^{1/4}+\sqrt\delta)\) after division, by the geometric sums in (9). For the remaining bounded number of scales, \(\beta_r/b\le C_\delta\|f_R-f_j\|_2\) for the difference and \(h_r\to0\). Take \(R\to\infty\), then \(j\to\infty\), then \(\delta\downarrow0\). Cauchy–Schwarz and (9) give the same conclusion for \(|Y(A)-Y(A_j)|/B\).

## 4. Smooth response at the matching scale

Here \(h=R^{-1/2}\), \(G=D_h^2-V\), \(f\) is any fixed real smooth vector field on a compact annulus, \(0\le t\le K\), and
\[
 G_t=G+t h\,L_h(f)+t^2 h^2|f|^2,\qquad
 \mathcal F_\nu(t)=\operatorname{Tr}m(G_t+\nu)-\operatorname{Tr}m(G+\nu).
\]
We prove
\[
       \lim_{h\to0}\limsup_{\nu\downarrow0}\ 
                  \sup_{0\le t\le K} h\,|\mathcal F_\nu(t)|=0 .      \tag{12}
\]

**Smooth spectral inputs.** The local two-term Weyl law for the integrated projector with observable, under the zero-measure periodic-point hypothesis, is used in the form of [arXiv:1608.03963](https://arxiv.org/abs/1608.03963), §2.1.3–4, in particular (2.1.46). For a smooth Weyl observable \(q_0+h q_1\) supported over the annulus, the coefficients of the trace at energy \(E\) are the phase integrals
\[
 (2\pi h)^{-3}\!\int \operatorname{tr}
 \left[(q_0+h q_1){\bf1}_{g<E}
          -h q_0 g_1\delta(E-g)\right]\,dy\,d\xi,\quad
 g=|\xi|^2-V,\quad g_1=2t f\cdot\xi\, I_2.                         \tag{13}
\]
The error is \(o(h^{-2})\) for \(E\to0\). Here the principal symbol is scalar and the spin term starts at order \(h^2\). The coefficient follows also by expanding the smooth functional calculus to first order in Weyl quantization, with derivative of the step equal to minus the surface delta in the symbol variable. The first Poisson bracket of a scalar symbol with its resolvent vanishes, and integrated product brackets vanish by integration by parts. The local spectral formula takes the resulting distributional coefficients at a regular energy.

We record the checks on using this local theorem for the present noncompact singular problem.

* On each annulus the momentum on the energy surface is nonzero. Momentum cutoffs can be inserted by ellipticity, and the deep negative spectrum is negligible by the forbidden-region argument in §2, also for \(G_t\) since \(G_t\ge D_h^2/2-V-C_f K^2 h^2\). Ordinary local Weyl bounds apply to all fixed local derivative observables used below.
* At zero energy the angular momentum \(y\times\xi\) is conserved. When it is nonzero the orbit stays at radius at least \(|y\times\xi|^2\), and \((y\cdot\xi)^{\cdot}=2|\xi|^2-1/|y|=1/|y|>0\). There are no returns to the same phase point. The radial set has surface measure zero.
* More explicitly, in the finite-time proof of the two-term law, first exclude a small angular neighborhood of that radial set. On the remaining compact portion, for any fixed time bound \(T_0\), the rays stay in a smooth bounded region away from zero. There are no fixed points for times between the short-time cutoff and \(T_0\), uniformly also for energies sufficiently close to zero. Propagation there uses only the smooth operator in that region, by the local parametrix and unitarity. The short-time Tauberian remainder on the excluded patch after division by \(h^{-2}\) is bounded in limsup by a constant times its surface measure. On the good patch one gains \(1/T_0\). These are the localized positive spectral-measure bounds of §1.2 and (2.1.25)–(2.1.28) of the same reference, applied by polarization for the observable. For fixed patches derivatives of their symbols only affect lower-order errors in those bounds. Let the excluded measure tend to zero and \(T_0\) tend to infinity after the semiclassical limit. This argument gives the stated sequential uniformity for \(E\to0\), with \(t\) in a compact set since it enters only in uniformly smooth lower-order terms. It also handles either convention at eigenvalues.

Take \(q_0=2 f\cdot\xi\,I_2,\ q_1=\sigma\cdot\operatorname{curl} f+2t|f|^2 I_2\), representing \(h^{-1}\partial_t G_t\). The first integral is odd and the spin trace of the curl vanishes. For the other coefficient use
\[
       2\!\int \xi_i\xi_j\delta(E-g)\,d\xi
                   =\delta_{ij}\!\int {\bf1}_{g<E}\,d\xi .
\]
It follows by integrating \(\partial_{\xi_i}(\xi_j{\bf1}_{g<E})\). The terms proportional to \(t\) cancel exactly. Thus \(\operatorname{Tr}(\partial_tG_t){\bf1}_{G_t<-\nu}=o(h^{-1})\). For positive \(\nu\) the signed sum is locally absolutely continuous in \(t\) with this derivative almost everywhere by the variational principle or isolated-eigenvalue perturbation theory. The family has common form domain, with bounded count below \(-\nu/2\) for each fixed \(h,\nu\), using compact support of \(f\). At differentiability points the minimizing projector gives the derivative by the two one-sided trial inequalities, even in case of a zero shifted level. Integrating proves (12).

Two other uses of smooth local asymptotics will be needed. Write \(P_t={\bf1}_{G_t<-\nu}\). On a fixed annulus the density is \(O(h^{-3})\), and the local current paired with a real test \(w\) satisfies
\[
 \big|\operatorname{Tr}(L_h(w)+2t h f\cdot w)P_t\big|
                                    \le C h^{-2}\|w\|_1 .           \tag{14}
\]
Here \(w\) is supported on that annulus. Use the form of \(L_h\) with one derivative on spectral rows. The leading momentum integral of the covariant current vanishes after translation. For fixed scalar cutoff \(\psi\) there,
\[
 \operatorname{Tr}(G_t+\nu)\psi P_t\psi
   =-\frac{2h^{-3}}{15\pi^2}\int\psi^2(V-\nu)_+^{5/2}+O(h^{-1}).      \tag{15}
\]
This uses the local first Riesz mean, Theorem 2.1.6 and Remark 2.1.13(ii) of the survey, plus the cost \(h^2\operatorname{Tr}|\nabla\psi|^2 P_t\). In (14)–(15) one may take the leading symbol to be \(|\xi+t h f|^2-V\) and the subprincipal spin matrix \(t h\,\sigma\cdot\operatorname{curl} f\), which has trace zero. There is no order \(h^{-2}\) term in (15). The sharp \(O\) bounds use only short times. In particular their constants can be taken independent of the fixed smooth profile and of fixed \(K\) for all sufficiently small \(h,\nu\) depending on them. Indeed \(t h f\to0\) in every fixed smooth seminorm and the local microhyperbolicity bounds are uniform. This last uniformity concerns the size of the \(O\) constants, not the onset of the estimates.

## 5. Uniformity at arbitrarily small amplitudes

Equation (12) gives a relative error \(o(t^2/h)\) for \(t\) bounded below. To establish (3) we also need
\[
 \liminf_{h\to0}\ \liminf_{\nu\downarrow0}
                  \frac{\mathcal F_\nu(t_h)}{t_h^2/h}\ge0
                  \quad\text{whenever } 0<t_h\to0 .                \tag{16}
\]
The field profile \(f\) is still fixed and smooth away from 0. All estimates below use the scaled variables of §3. Write \(L=L_h(f)\), \(Y_0=\operatorname{Tr}|f|^2 P\), and \(d\) as in (6). We give the response argument with explicit spectral truncations.

### Small diagonal terms

For \(0<t<1/2\), suppose \(d\le C_f t^2/h\). For either of the two defects in (6) and any fixed cutoff \(\zeta\) near the support of \(f\),
\[
 \|\zeta M_\pm^{1/2}\|_{\rm HS}^2+
 \|\zeta d_h M_\pm^{1/2}\|_{\rm HS}^2
          \le C_f t^2 h^{-2}(1+|\log t|),\qquad \nu<t^2h/4 .        \tag{17}
\]
In fact split at \(|G|=t^2 h\). Below this level (5) suffices. Above it the squared operator norm of \(\zeta J{\bf1}_{|G|>t^2h}|G+\nu|^{-1/2}\), \(J=1,d_h\), is at most \(C h^{-1}(1+|\log t|)\). Sum \(C e^{-1}\min(1,e/h)\) over dyadic bands, using orthogonality of the inputs and (5). The high positive subspace uses the interpolation estimate in §3. Multiply by \(d\) to conclude. In particular the two diagonal terms in \(t h\operatorname{Tr}LQ\) have size \(O_f(t^3 h^{-1}(1+|\log t|))\).

Also,
\[
   |\operatorname{Tr}|f|^2 Q|
           \le C_f\big(h^{-3/2}\sqrt d+ h^{-3} \nu+d\big).           \tag{18}
\]
For this bound use the diagonal density argument of §3 on \(T\) with multiplier \(|f|^2\) and use (8) for that multiplier. Its commutator is \([D_h^2,|f|^2]\), with the identical \(h\) gain. The \(U,T\) cross term uses \(\||f|^2 T\|_{\rm HS}\le C_f h^{-3/2}\), the \(U,U\) term boundedness of \(f\) and \(\operatorname{Tr}U\Gamma U\le d\). Thus (18) is \(o(h^{-3})\) as \(\nu\to0\) then \(h\to0\), uniformly for \(d=O_f(1/h)\).

### Truncated susceptibility

Fix \(0<\epsilon<1/4,\ \nu<\epsilon h/4\). In spectral notation set
\[
 X_\epsilon=\int_{\lambda\le-\epsilon h,\ \lambda'\ge\epsilon h}
     \frac{\|dE_G(\lambda')L\, dE_G(\lambda)\|_{\rm HS}^2}
          {\lambda'-\lambda}.
\]
This notation integrates against the squared Hilbert–Schmidt block measure, defined on rectangles by \(\|E_G(I')L E_G(I)\|_{\rm HS}^2\). The negative input here is finite rank. From (8) and the \(U,T\) estimate, \(X_\epsilon\le C_f h^{-3}\) independently of \(\epsilon\).

Two useful bounds on omitted pairs follow. First, for the off-diagonal block across \(-\nu\) with both absolute energies \(<t^2 h\), the unweighted trace pairing with \(Q\) is at most \(C_f h^{-3}t^2 h\) as for the bottom box of §3. Second, if \(t^2<\epsilon\) and \(\nu<t^2 h/4\), the rest of the omitted off-diagonal pairs have squared block integral divided by gap at most
\[
              C_f h^{-3}\epsilon(1+|\log\epsilon|).                 \tag{19}
\]
For the proof take the larger absolute energy of size \(e\ge t^2 h\). The gap is \(\gtrsim e\), and at least one absolute energy is \(\le\epsilon h\). In \(T\) put the smaller side in the row bound of (5) with width \(\min(e,\epsilon h)\) up to constants, the larger in the operator bound. After removing \(C_f h^{-3}\) this costs \(\min(e,\epsilon h)e^{-1}\min(1,e/h)\) per band. Sum below \(\epsilon h\), between \(\epsilon h\) and \(h\), and above \(h\). For the \(U\) output use the row bound on \(L E_{\epsilon h}\) and gap bounded below. These estimates include any states with \(-\nu\le\lambda'<0\).

### Bounding \(X_\epsilon\) by a graph trial space

The key inequality for every fixed \(\epsilon\) is
\[
             \limsup_{h\to0}\limsup_{\nu\downarrow0}
                               h^3(X_\epsilon-Y_0)\le0 .           \tag{20}
\]
Define \(K_\epsilon:P\to 1-P\) by the same truncation as \(X_\epsilon\), with kernel \(L_{\lambda'\lambda}/(\lambda'-\lambda)\). It has energy norm
\[
 \|K_\epsilon\|_{\mathcal E}^2:=
 \|(G+\nu)_+^{1/2}K_\epsilon\|_{\rm HS}^2
 +\|K_\epsilon (-(G+\nu))_+^{1/2}\|_{\rm HS}^2=X_\epsilon .
\]
It has operator norm \(\le C_f/(\epsilon h)\). Indeed \(LP\) is bounded uniformly by (5) for \(T\) and smoothness of \(f\), and one may integrate the two restricted semigroups with decay \(e^{-2\epsilon h u}\) for \(u\ge0\) to implement division by the gap.

For fixed small \(s>0\) take the orthogonal projection \(\Gamma_s\) onto the graph over \(P\) of \(-s h K_\epsilon\). Its \(P,P\) block is \(M=(1+s^2 h^2 K_\epsilon^* K_\epsilon)^{-1}\), its lower off-diagonal block \(-s h K_\epsilon M\), and its \(1-P,1-P\) block \(s^2 h^2 K_\epsilon M K_\epsilon^*\). There is an exact energy identity. Set \(u=s h,\ K=K_\epsilon\), let \(D_+\) and \(D_-\) denote \(|G+\nu|\) on the output and input subspaces, and write \(L_{\rm cut}=D_+K+K D_-\) for the truncated block. Then
\[
 d_s=u^2\operatorname{Tr}(D_+ K M K^*+D_-K^* K M)
          =u^2\operatorname{Re}\operatorname{Tr}(L_{\rm cut}^* K M),
\]
where the first trace denotes the sum of traces on the respective subspaces. Here \(1-M=u^2 K^* K M\), and the off-diagonal energy of \(u L\) is exactly \(-2d_s\). Since \(M\) commutes with \(K^*K\) and \((1+u^2\|K\|^2)^{-1}\le M\le 1\) on the input, we get
\[
 \frac{u^2 X_\epsilon}{1+C_f(s/\epsilon)^2}\le d_s\le u^2 X_\epsilon.
\]
Equations (17)–(18) apply with \(t=s\). Consequently
\[
 \mathcal F_\nu(s)\le s^2 h^2(Y_0-X_\epsilon)
  + C_f(s^2/h)\{(s/\epsilon)^2+s(1+|\log s|)+o(1)\}.
\]
For each fixed \(s,\epsilon\) the last \(o(1)\) goes to zero in the iterated limits. By (12) the left side divided by \(s^2/h\) tends to zero. Let \(s\downarrow0\) after those limits to obtain (20).

For (16), only trial states with negative relative energy need attention. Equation (10) in scaled units gives \(d\le C_f t^2/h\) for these, taking \(\nu\) sufficiently small for each \(h,t\). Equivalently this follows directly from (7) with \(a=t h f\) and Young's inequality. Pair the truncated off-diagonal block and the remainder (19) against \(Q\). By (6) their combined absolute contribution with both orientations is at most
\[
       2t h\sqrt d\sqrt{X_\epsilon+C_f h^{-3}\epsilon(1+|\log\epsilon|)} .
\]
Complete the square with \(d\). The bottom box, (17), and (18) contribute errors \(o(t^2/h)\) for \(t=t_h\to0\). The resulting lower bound divided by \(t^2/h\) is
\[
      h^3(Y_0-X_\epsilon)-C_f\epsilon(1+|\log\epsilon|)-o(1).
\]
Take the iterated limits, use (20), then let \(\epsilon\downarrow0\). This proves (16) without differentiating a trace across an accumulating sequence of eigenvalues.

**Conclusion of (3).** If (3) fails, pass to a sequence with a negative relative energy at most \(-c_0 B\), \(c_0>0\), along arbitrarily small \(\mu\) at each \(R\). By (10), \(D=O(B)\). Apply (11). For a sufficiently accurate fixed smooth approximation the same states would have relative energy at most \(-c_0 B/2\) along a subsequence for the smooth fields. In the coordinates \(r=R\) their scaled potentials are \(b f_j=t h f_j\) with \(t=b/h\), and \(R B=t^2/h\). Along a subsequence \(t\) converges in \([0,\infty]\). For a positive finite limit or limit zero, (12) and (16), respectively, give a contradiction.

If \(t\to\infty\), integrate along the scaled potentials \(s b f_j\), \(0\le s\le1\). The short-time current estimate (14) applies uniformly with \(t h f\) replaced by \(s b f_j\). Indeed one treats \(|\xi+s b f_j|^2-V\) as the principal symbol and \(s b\,\sigma\cdot\operatorname{curl} f_j\) as the subprincipal one. All fixed seminorms are bounded uniformly, \(b\to0\), and the leading current integral still vanishes by translation. For the forbidden-region argument one uses the lower bound \(D_h^2/2-V-C_j b^2\). The derivative with respect to \(s\) therefore costs \(O_j(b h^{-2})\) in scaled trace, which divided by \(R B=b^2 h^{-3}\) is \(O_j(h/b)\to0\). This excludes the final case and proves (3).

## 6. From compact fields to arbitrary fields

### A fixed smooth annular cutoff and the external sharp bound

Put \(\psi_s=(\chi_{2s}^2-\chi_s^2)^{1/2}\), supported on \(s\le |x|\le 3s\). Its successive pieces are \(\sin\theta(x/s),1,\cos\theta(x/(2s))\) on the two transitions and their intervening plateau. We use
\[
 \operatorname{Tr}m\!\left(\psi_s(H_A-C_0 s^{-2})\psi_s\right)
 \ \ge\ W_{2s}-W_s-C s^{-1/2}
                  -C\int_{s/2<|x|<4s}|\nabla A|^2                 \tag{21}
\]
for any fixed \(C_0\ge0\) and large \(s\).

For precision, the external input is the local magnetic lower bound of [arXiv:1108.4188v4](https://arxiv.org/abs/1108.4188v4), §3 (3.8) and Theorem 4.1(i), as stated also in [Microlocal Analysis and Sharp Spectral Asymptotics](https://www.math.utoronto.ca/ivrii/Victor_Ivrii_Microlocal_Analysis%2C_Sharp_Spectral_Asymptotics_and_Applications.pdf), Chapter 27, (27.2.80), Theorem 27.2.29(i) and the rescaled application (27.3.10). For fixed smooth data in dimension three the required signed inequality is
\[
 \operatorname{Tr}m\big(\psi[(\sigma\cdot(D_h+a))^2-v]\psi\big)
    +C h^{-2}\|\nabla a\|_2^2
 \ \ge\ -\frac{2h^{-3}}{15\pi^2}\int\psi^2 v_+^{5/2}-C h^{-1}.
\]
This is the \(O(h^{-1})\) remainder, with a fixed sufficiently small auxiliary coupling. The cutoff in Proposition 3.2 of the preprint can be taken as \(\psi_1\) after a fixed dilation to the prescribed ball. Indeed one can take the scaling function proportional to distance to the two boundary spheres within the annulus, smoothed on the plateau and zero outside, with Lipschitz constant \(\le1/2\). At distance \(d\) from an edge, derivatives of order \(j\le2\) are bounded by \(C\psi d^{-2j}\) and \(\psi=O(d^m)\) for every \(m\). The potential \(v\) is a smooth bounded extension of \(1/|y|\) there, positive on the patch, and can be chosen compactly supported. A fixed dilation only changes constants. One may subtract the mean of the scaled \(a\) on the larger annulus by a phase, then cut it off there. Poincaré's inequality bounds the new gradient cost by \(C\int_{1/2<|y|<4}|\nabla a|^2\). For \(C_0>0\) write the shifted scaled potential on the patch as the convex combination of \(v,v+1\) with weights \(1-C_0h^2,C_0h^2\), extending the addition smoothly. Concavity of the signed trace costs only \(O(h^{-1})\) in the Weyl comparison. Now divide by \(s=h^{-2}\). This proves (21), with fixed data independent of the Scott coupling. We take the quoted sharp local theorem as external, including its treatment of rough magnetic fields.

For the zero-field reference define
\[
 I_R=\operatorname{Tr}\chi_R^2 m(H),\qquad
                   I_R=W_R+1/4+O(R^{-1/2})                         \tag{22}
\]
for dyadic \(R\). To see this, \(I_R\le T_R(0)\) follows by dropping the positive part and using the variational principle. Testing with \({\bf1}_{H<0}\) gives the opposite bound up to the cutoff kinetic cost \(\operatorname{Tr}|\nabla\chi_R|^2{\bf1}_{H<0}=O(R^{-1/2})\) by (5). All such tests can be done first with \(P_\mu\) and then passed to the limit. The local traces are finite by (5) and the lower bound of \(H\). Thus (2) gives the limit. On the other hand \(I_{2s}-I_s=W_{2s}-W_s+O(s^{-1/2})\) by (15) with zero magnetic field and subtraction of the cutoff kinetic cost. Summation to infinity gives the rate.

### Matching at radius \(R\)

Set \(h=R^{-1/2}\), \(b(A)\le K h\) with \(K\) fixed. Let
\(0\le J_R\le C_0 R^{-2}{\bf1}_{R\le |x|\le 3R/2}\).
We prove
\[
 \operatorname{Tr}m\big(\chi_R(H_A-J_R)\chi_R\big)
                         \ge I_R-C h-o_K(h),                       \tag{23}
\]
where \(C\) is independent of \(K\). The small remainder means that for each fixed \(K\) the limsup of the deficit divided by \(h\) is at most the same \(C\).

Multiply \(A\) by a cutoff equal to 1 on \(B_{3R/2}\) and supported in \(B_{2R}\), obtaining \(A_c\) with \(b(A_c)\le C K h\) by Sobolev. From (3) the global relative trace for \(A_c\) is bounded below in the \(\mu\)-limit by \(-o_K(h)\). We can include \(-J_R\) at cost \(\le C h+o_K(h)\). Indeed for any trial contraction the \(T,U\) split on the annulus at scale \(R\) gives
\[
             \operatorname{Tr}J_R\Gamma\le C h^4(h^{-3}+R D)
                              =C h+C h^2 D.                       \tag{24}
\]
The low density is bounded by (5), the high mass by \(d=RD\). Thus by (10) any trial contraction giving a negative relative trace including \(-J_R\) has \(D\le C_K h+o_\mu(1)\). This proves the claim using (24) again.

We explain carefully how to restrict this global comparison to the inner volume. Use the partition
\[
 \chi_R^2+\eta_1^2+\eta_2^2=1,\qquad
 \eta_1=(\chi_{4R}^2-\chi_R^2)^{1/2},\quad \eta_2=(1-\chi_{4R}^2)^{1/2}.
\]
For any sequence of radii we may pass to a subsequence so that
\(a_c(y)=\sqrt R\,A_c(Ry)=h f_R(y)\) with \(f_R\) converging strongly in \(L^2\) by the \(H^1\) bound and support. Approximate the limit by a fixed smooth vector field \(f_*\) supported on a compact annulus with \(L^2\) error \(\delta\). Take \(P_*\) in physical coordinates to be the projector below \(-\mu\) for the field whose scaled potential is \(h f_*\). For a finite rank inner test \(0\le\gamma\le1\) complete it to the contraction
\[
                 \Gamma=\chi_R\gamma\chi_R+\eta_1 P_*\eta_1
                                             +\eta_2 P_\mu\eta_2 .
\]
The completion is adapted to the field in the overlap. Completing everywhere by \(P_\mu\) could leave a quadratic cost of order \(K^2 h\).

For the \(\eta_2\) term the energy of \(H_{A_c}+\mu\) is exactly
\(\operatorname{Tr}\eta_2^2 m(H+\mu)+\operatorname{Tr}|\nabla\eta_2|^2P_\mu\), with the last term \(O(h)\) in the \(\mu\)-limit. For \(\eta_1\), (15) for the smooth field and for zero field, and (5) for the zero-field cutoff cost, give the same comparison with error \(C h\) when the Hamiltonian uses that smooth field. Replacing it by \(A_c\) adds at most
\[
 C h^2\big(h^{-2}\|w\|_1+h^{-3}\|w\|_2^2\big),
 \qquad w(y)=h(f_R-f_*)(y)
       \quad\text{on the overlap},
\]
where the norms are taken just on \(1\le|y|\le6\). Indeed use (14) with multiplier \(\eta_1(Ry)^2 h(f_R-f_*)\) and the density bound for the square. The real cutoff commutes through the form current with the two derivative terms canceling. The prefactor \(h^2=1/R\) restores physical energy. This error divided by \(h\) has limsup at most \(C(\delta+\delta^2)\) by finite volume. The constants in (14)–(15) are independent of the fixed approximant in these limsups. Dropping \(-J_R\) in the completion gives an upper bound for its cost.

Subtract the two completion energies from the global lower bound with \(-J_R\), take \(\mu\downarrow0\) for each inner test and then take its infimum. The unshifted reference follows by local trace convergence. Taking \(R\to\infty\) and then \(\delta\downarrow0\) proves (23) along the extracted subsequence, hence in general by the subsequence criterion. All constants multiplying \(h\) that survive this argument depend only on the cutoffs and \(C_0\).

### Removing the support condition

Take dyadic \(N>R\). Since
\(\chi_N^2=\chi_R^2+\sum_{s=R,2R,\ldots,N/2}\psi_s^2\), the exact localization identity for \(\chi_N H_A\chi_N\) has a subtracted error
\[
 |\nabla\chi_R|^2+\sum_s|\nabla\psi_s|^2-|\nabla\chi_N|^2
       =\sum_s |\nabla_x\theta(x/s)|^2 .
\]
The last equality uses the disjoint transitions and the sine–cosine identity. On the first transition \(\chi_R^2+\psi_R^2=1\), and on later ones \(\psi_{s/2}^2+\psi_s^2=1\). Hence the error is bounded by \(\chi_R^2 J_R+\sum_s C_0 s^{-2}\psi_s^2\) with \(J_R\) as above and a universal \(C_0\). By the signed trace variational principle, (21)–(23), geometric summation and bounded overlap,
\[
            T_N(A)-W_N\ge 1/4-C h-o_K(h)-C b^2
                   \qquad (b\le K h).                             \tag{25}
\]
Given the sequence in (4), choose the largest dyadic \(R\le(K/b)^2\) for fixed \(K\ge1\). Eventually \(R<N\) and \(b/K\le h<\sqrt2 b/K\). The limsup of the deficit divided by \(b\) is at most \(C\sqrt2/K\). Sending \(K\) to infinity proves (4).

## 7. Consequences for the Scott function

For any sequence \(\kappa\downarrow0\), choose dyadic \(N\) arbitrarily large at each coupling, in particular \(N\ge\kappa^{-4}\), so the finite-cutoff infima in (2) are accurate to \(o(\kappa)\) at \(\kappa,2\kappa\) and a fixed larger admissible coupling \(\kappa_*\). Choose tests within \(o(\kappa)\) of the infimum at \(2\kappa\). Comparing the same fields at \(\kappa_*\) gives
\[
       ((2\kappa)^{-1}-\kappa_*^{-1})b^2
                \le S(2\kappa)-S(\kappa_*)+o(\kappa)=O(1).
\]
In fact \(b=o(\kappa)\). Otherwise on a subsequence \(b\ge c\kappa\), so \(Nb^2\to\infty\) and (4) applies. Using the zero-field upper bound one obtains \(b^2/(2\kappa)\le o(b)+o(\kappa)\), a contradiction. Comparing the same fields at \(\kappa\) now gives
\[
                  0\le S(\kappa)-S(2\kappa)\le o(\kappa).
\]
Sum at \(\kappa/2,\kappa/4,\ldots\), using continuity at zero from Theorem 1.1 of arXiv:1105.0521 and bounding the normalized errors by their supremum over \(0<u\le\kappa\). This proves (1). The argument works for every sequence and gives \(S'_+(0)=0\).

There is also a consequence for positive couplings. Put \(s(v)=S(1/v)\). This is concave nondecreasing as a limit of infima of affine functions in (2). By (1),
\[
 0\le s'_+(v)\le s'_-(v)\le
       2\{s(v)-s(v/2)\}/v=o(v^{-2}).
\]
Thus both one-sided slopes of \(S\) tend to zero. Concavity also shows that if a deficit occurs, then \(S\) is strictly decreasing **after** the first drop, within the interval of validity. Indeed a flat segment of \(s\) forces constancy from there to \(+\infty\), hence value \(1/4\). This qualitative last observation alone gives no test for the existence of a drop.

### Support-restricted infimum

For a field supported where \(\chi_N=1\) with a neighborhood to spare, we use the inequality
\[
 T_N(A)\ \ge\ I_N+\liminf_{\mu\downarrow0}F_\mu(A)-C N^{-1/2}.         \tag{26}
\]
Complete a localized test \(\chi_N\gamma\chi_N\) by
\(\sqrt{1-\chi_N^2}\,P_\mu\sqrt{1-\chi_N^2}\) in the global comparison. This time the completion sees zero field. Its only extra cost is the squared cutoff gradient against \(P_\mu\), bounded as in (22). Pass to \(\mu\downarrow0\) for each test. This proves (26) with a constant independent of \(A\).

Set \(R=L\kappa^{-2}\). If the dyadic liminf of the restricted infima in (2) were strictly below \(1/4\) for a sequence \(\kappa\downarrow0\), we could choose \(N\gg R\) arbitrarily large at each coupling and fields in \(B_R\) giving energy strictly below \(1/4\) by at least half that positive gap. Choose \(N\) also so the errors in (22), (26) are smaller than a quarter of the gap and the unrestricted infimum at a fixed admissible \(\kappa_*>0\) differs from its finite limit by at most one. Then
\[
 b^2(\kappa^{-1}-\kappa_*^{-1})\le 1/4-S(\kappa_*)+1 .
\]
Hence \(b\to0\). For nonzero \(b\), (3) and (26) imply an energy including field cost at least
\[
             1/4+\frac{b^2}{\kappa}\big(1-o(1)\sqrt L\big)
                         -O(N^{-1/2}),
\]
a contradiction, and the zero field cannot realize the gap either. The limsup is bounded by the zero field. The proof works also along general \(N\to\infty\). The reference estimate (22) at a general \(N\) follows by the same telescoping along \(N,2N,4N,\ldots\), and the other comparisons in this paragraph do not require dyadic radii. This proves the support-restricted assertion.

**Support of the magnetic field itself.** Suppose instead \(\operatorname{curl} A\) is supported in \(B_R\), with cost \(b_0^2/\kappa\) where \(b_0=\|\operatorname{curl} A\|_2\). Start in Coulomb gauge with \(\|\nabla A\|_2=b_0\), \(\|A\|_6\le C b_0\), as in (1.5)–(1.6) of arXiv:1105.0521. On the simply connected exterior of \(B_R\), \(A=\nabla u\) since there it is curl free (it is also smooth there by harmonicity). Take a smooth radial \(\eta\) vanishing inside \(3R/2\), equal to one outside \(2R\), with derivative bounds \(C_j R^{-j}\). Let \(\bar u\) be the mean on \(3R/2<|x|<2R\). The vector potential
\[
                A'= A-\nabla[\eta(u-\bar u)]
\]
is gauge equivalent and supported in \(\overline B_{2R}\). The transition terms satisfy
\[
 \|\nabla A'\|_2\le C\big(b_0+R^{-1}\|A\|_{2,\mathrm{tr}}
                 +R^{-2}\|u-\bar u\|_{2,\mathrm{tr}}\big)\le C'b_0
\]
by Poincaré and Hölder on that transition annulus. The phase commutes with all spatial cutoffs. For an initial potential in the homogeneous Sobolev class the Coulomb-gauge comparison in (2) follows also by approximation with large-radius cutoffs, unchanged on the test ball and convergent in gradient norm by the \(L^6\) tail bound. The comparison at \(\kappa_*\) in Coulomb gauge gives \(b_0\to0\). Apply (26) and (3) to \(A'\) with \(c=3\), retaining the original cost. The loss is \(o(1)b_0^2\sqrt R\) and the same contradiction follows. This support conclusion uses (2), (3), the zero-field estimate (22) and (26) only. It is independent of (21) and of the unrestricted derivative result.

## 8. Scope and checks

The result improves the endpoint information from monotonicity and continuity, and from a Lipschitz bound of the type discussed in the cited monograph, Remark 27.3.21. The key additional estimates are the compact comparison (3) and the vanishing first-order gain (4). The argument does not identify a sign for a smaller gain in the remaining far region. In particular, no uniform positive lower threshold for the **unrestricted** problem follows from thresholds depending on \(L\). A bound replacing the factor \(o(1)\sqrt R\) in (3) by a constant uniformly in radius and controlling all relevant amplitudes would be substantially stronger.

The companion program checks exact algebra, geometric sums, scaling and finite-dimensional identities used in the proof. It neither proves the analytic estimates nor certifies the external theorems. The proof, in particular the uniform small-amplitude argument and the use of the sharp local magnetic theorem in (21), requires expert review.
