# Approaching unit central charge from above

**Partial Result for PC-13569**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Scope and results

Write \(g\) for the least nonvacuum Virasoro primary dimension, \(s=h-\bar h\) for spin and \(\Delta=h+\bar h\). Work with the compact, unitary bosonic local CFTs in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013569/), with equal chiral central charges \(c\). We use the ordinary CFT axioms, including a finite modular invariant torus trace at every positive temperature, radial quantization with positive inner product and convergent sphere OPEs obeying locality and crossing. Finiteness of the trace is important if one tries to formulate a purely spectral variant. No parity, twist gap, rationality, restriction on higher currents, or smooth family of theories is assumed.

Let
\[
 a=(c-1)/12,\qquad B=|\eta(i)|^2 Z(i),\qquad
 N(d)=\#\{\text{scalar Virasoro primaries with }\Delta<d\},
\]
including the vacuum and counting multiplicities. A current approaching left chirality will mean a primary with weights \((1+e,e)\), \(e\to0\). We use the reflected definition on the right. A circle \(Z_R\), \(R\ge1\), has Fock momenta
\[
 (P,\bar P)=\tfrac12(mR+n/R,mR-n/R),\qquad
 (h,\bar h)=(P^2,\bar P^2),\quad m,n\in\mathbb Z.
\]
Its partition function is the sum of \(q^h\bar q^{\bar h}/|\eta|^2\) over this lattice. In particular its first positive dimension is \(1/(2R^2)\).

### Theorem 1. A thermal bound and the bounded-count alternative

For \(0<a\le 1/100\) and \(4a\le d\le1\),
\[
 \boxed{\quad N(d)\ \ge\ \frac{\sqrt d}{32}e^{-4\pi a/d}\,B.\quad} \tag{1}
\]
For example, with \(d_0=\min(g,1)\) one obtains the explicit constraint
\[
 d_0\le \max\left\{\frac{c-1}{3},\frac{1024 e^{2\pi}}{B^2}\right\} .
\]
Indeed if \(d_0\ge4a\) we have \(N(d_0)=1\) by the strict cutoff, and \(4\pi a/d_0\le\pi\).

Thus along any sequence \(c\to1^+\), after passage to a subsequence, either \(B\to\infty\) and the number of nonvacuum scalars below **every** fixed positive cutoff diverges, or \(B\) stays bounded. In the latter case one may extract a further subsequence with a limiting torus spectrum. If \(M\) counts the vacuum and all primaries tending to zero on it, the limiting partition function has the form
\[
 Z_0=\tfrac12\sum_{\nu=1}^{2M} Z_{R_\nu}. \tag{2}
\]
The number of approaching spin-one primaries on **each** side is exactly
\(1+\#\{\nu:R_\nu=1\}\). Statements about such numbers refer to isolated clusters in bounded energy ranges after extraction. These primaries have \(e>0\) at every sufficiently large sequence index.

In particular, for any fixed \(d>0\), finite \(K\), and \(\gamma>0\), there is a right neighbourhood of 1 containing no theory with \(N(d)\le K\) and with even one of the two spin-one sectors empty for \(0<e<\gamma\). This conclusion allows arbitrarily small \(g\). The neighbourhood obtained this way is non-effective.

### Theorem 2. Rigidity under a uniform primary gap

Along a sequence \(c\to1^+\), suppose \(\liminf g>0\). Every subsequence has a further subsequence of one of the following types.

| Limiting torus trace | Limit of \(g\) | Approaching currents per side |
|---|---|---|
| \(Z_1\) | \(1/2\) | 3 |
| \(Z_2\) | \(1/8\) | 1 |
| \((Z_2+Z_R)/2,\ 1<R\ne 2\) | \(1/(2\max(2,R)^2)\) | 1 |

In the third row the lightest scalar is eventually unique. Its unit-normalized identical four-point function at \((\infty,1,1/2,0)\) must tend to infinity. In particular, boundedness of this **one** correlator suffices to leave only the first two rows.

In the first row let \(e_i\), \(i=1,2,3\), be the three small antiholomorphic weights of the approaching left currents. For every permutation \((i,j,k)\),
\[
 \boxed{\quad\frac{(e_j-e_k)^2}{e_i^2+\tfrac23(c-1)}\ \longrightarrow\ 1 .\quad} \tag{3}
\]
The reflected statement holds independently. Ordered increasingly, \(e_1=o(e_3)\), \(e_2/e_3\to1\), \(c-1=o(e_3^2)\), and all three are eventually distinct. In particular even an exact twofold degeneracy among the three approaching currents on a single side rules out this row.

Consequently every closed subinterval of \((1/8,1/2)\) is forbidden for \(g\) once \(c>1\) is sufficiently close to 1. A sequence with \(g\) bounded away from zero and all small spin-one excesses \(e=O(\sqrt{c-1})\) on one side must have \(\limsup g\le1/8\). These are restrictions on full CFTs. The argument does **not** assume convergence of the CFTs as operator algebras.

### Theorem 3. Extra conclusion for a regular circle limit

For the \(Z_2\) row only, impose the extra assumption in §7 of convergence of specified low-energy matrix elements to the radius-two boson, including normalized descendants whose original norms go to zero. For the two small weights \(e,\tilde e\) on opposite sides,
\[
 c-1=o(e^2),\qquad \tilde e/e\to1 .
\]
There must be genuine spin-zero Virasoro primaries with chiral weights
\(1+2\sqrt e+o(\sqrt e)\) and \(1-2\sqrt e+o(\sqrt e)\). Thus in either pure-circle case with regular matrix elements, the largest chiral excess on each side must be much larger than \(\sqrt{c-1}\). The extra regularity is **not** inferred from the torus trace.

The argument below separates torus compactness, sphere constraints for a small set of correlators, and the additional hypothesis of Theorem 3. None of the alternatives is asserted to be realizable at \(c>1\).

## 2. A uniform thermal estimate

For the range in (1), the ordinary Virasoro character formula above one gives
\[
 A(t)=|\eta(it)|^2 Z(it)
 =\sum_p e^{-2\pi t(\Delta_p-a)}(1-e^{-2\pi t})^{b_p},
 \qquad A(1/t)=t A(t), \tag{4}
\]
where \(b_p\) counts zero chiral weights, so it is 2 for the vacuum, 1 for nonvacuum chiral primaries and 0 otherwise. This uses the Kac determinant. In the convention \(c=1+6(b+1/b)^2\), choose \(b\) on the unit circle with \(0<\arg b<\pi/2\). The possible zeros \(((b+1/b)^2-(rb+s/b)^2)/4\) at positive integral \(r,s\) are nonreal for \(r\ne s\) and nonpositive for \(r=s\). The vacuum singular vector is at level one and the submodule it generates has highest weight one.

There is no exact spin-one chiral primary. A Hermitian one would give a Heisenberg current with unit double pole after rescaling. Its Sugawara tensor commutes with the residual tensor \(T-T_J\), which acts on the vacuum with central charge \(x=c-1\). This follows by contracting the current in \(\tfrac12:JJ:\) and using that \(J\) is primary. For \(0<x<1/2\) the residual vacuum Gram determinant at level six on words \((6),(4,2),(3,3),(2,2,2)\) is
\[
 \tfrac34 x^4(2x-1)(5x+22)^2(7x+68)<0 .
\]
This contradicts positivity even if further null relations are allowed.

Here are details of the estimate, including deliberately loose constants. Let \(F(x+it)=\sqrt t\,|\eta(x+it)|^2 Z(x+it)\), a modular invariant, and \(S(t)\) be the scalar part of (4). Differentiating (4) at 1, with expectation weighted by its summands at 1, gives
\[
 \mathbb E\Delta=a+\tfrac1{4\pi}+\mathbb E b/(e^{2\pi}-1)<1/10 .
\]
All nonscalars have \(\Delta\ge1\), so \(S(1)\ge0.9B\). At \(t\ge\sqrt3/2>6/7\) the modulus of the nonscalar part at nonzero \(x\), before the factor \(\sqrt t\), is at most \(1.04(A(t)-S(t))\). Indeed changing the vacuum factors costs at most \(((1+e^{-2\pi t})/(1-e^{-2\pi t}))^2\). The scalar part has real part at least \(S(t)\) since its sole modified term is the vacuum with factor \(|1-q|^2\).

* For \(6/7\le t\le1\), (4) gives \(A(t)\le (7/6)e^{2\pi a/6}(1-e^{-2\pi})^{-2} B<1.2B\), whereas \(S(t)\ge0.9 e^{-2\pi a/6}(1-e^{-5})^2 B>0.87 B\). Thus \(\Re F>\sqrt t\,B/2\).
* We can take \(B\ge32\), since otherwise (1) follows from the vacuum. For \(t\ge1\), the vacuum at 1 contributes less than \(1.1\). The nonvacuum scalars alone imply \(t A(t)=A(1/t)\ge e^{-2\pi a}(0.9 B-1.1)>0.8 B\). Each nonscalar term satisfies \(w_p(t)\le w_p(1)/t\), since its logarithmic derivative is at most \(-2\pi(1-a)+4\pi/(e^{2\pi}-1)<-1\). Consequently \(\Re F\ge(0.8-2.04/10)B/\sqrt t>B/(2\sqrt t)\).

For \(B\ge32\) we therefore have \(\Re F>0\) everywhere and \(\Re F\ge B/4\) wherever the fundamental-domain height is at most 4. At fixed \(0<t\le1\), at most half of \(x\bmod1\) escapes above that height. Escape requires integers \(k>0,l\) with \(k<1/\sqrt{4t}\) and \(|kx+l|<\sqrt{t/4}\) by the imaginary part formula. Each \(k\) costs at most \(2\sqrt{t/4}\) of the unit interval. Thus the horizontal average of \(\Re F\) is at least \(B/8\). It equals
\[
 \sqrt t\left(S(t)+2e^{-2\pi t} e^{2\pi at}\right).
\]
Indeed the vacuum average replaces \((1-e^{-2\pi t})^2\) by \(1+e^{-4\pi t}\), and no chiral spin-one subtraction contributes. Subtracting at most \(2.2\) gives
\(\sqrt t A(t)\ge B/8-2.2>B/20\).
By (4), \(A(Y)\ge B/(20\sqrt Y)\) for \(Y\ge1\).

Set \(Y=2/d\). From (4),
\[
 A(Y/2)/A(Y)=2 A(2/Y)/A(1/Y)\le 8 e^{2\pi a/Y}.
\]
For the tail at \(\Delta\ge d\), comparing directly to \(Y/2\) costs at most
\((1+e^{-\pi Y})^2 e^{-\pi Y(d-a)}\).
Since \(d\ge4a\), the fraction of \(A(Y)\) in this tail is at most
\[
 8 e^{2\pi a/Y}(1+e^{-\pi Y})^2 e^{-3\pi/2}<1/10 .
\]
The remaining terms have spin zero and each is at most \(e^{2\pi aY}\). This gives (1) by \(0.9/(20\sqrt2)>1/32\). In particular (1) works at cutoffs shrinking proportionally to \(c-1\) down to \(d=(c-1)/3\).

## 3. Extracting the torus limit and retaining the vacuum subtraction

Take \(B\) bounded. At each fixed \(t\ge1\), (4) is uniformly bounded by comparison to \(t=1\), and the same holds for \(t<1\) by inversion. On bounded energy ranges every primary costs a positive amount at 1. Diagonal extraction thus gives locally finite multisets of limiting primaries with integer multiplicities. One can, for example, order by energy, pass to limits in the extended half-line, and retain spin and both zero-weight flags on each finite branch. For any fixed \(t>0\), the bound at \(t/2\) gives uniformly exponentially small tails. This also controls the absolute character sums at complex \(\tau\) locally uniformly. The limit is modular invariant.

In reducing \(Z_0\) by \(|\eta|^2\) denote a Fock coefficient at **weights** \((u,v)\) by \(d_{u,v}\) (the subscripts here are squared momenta). A nonchiral primary contributes one positive monomial even when a weight tends to zero. An exactly chiral one retains its factor \(1-q\) or \(1-\bar q\), and the original vacuum retains both. At \(c=1\) these are genuine nonnegative sums of irreducible characters. In fact at momentum \(P\in\tfrac12\mathbb Z_{\ge0}\) a Fock character telescopes into the Virasoro characters at \(P,P+1,\ldots\), and at other nonnegative momenta it is irreducible. The retained zero-weight difference is just the irreducible vacuum character on that side. In particular \(d_{0,0}=M\), including any extra primaries tending to the vacuum.

**External input.** We use the modular portion of [arXiv:2609.16111](https://arxiv.org/pdf/2609.16111), §§2–3, especially (2.3)–(2.6), (3.51) and (3.57). Its hypotheses (A1)–(A4) hold by the preceding paragraph. For clarity about \(M>1\), the finite-comb reduction uses quadratic total variation growth, Fourier self-duality, discrete support with quantized coefficients, and integral spin. The unique-vacuum axiom first enters the normalization (3.58). Here one may also obtain the required growth directly. With independent positive left and right inverse temperatures \(t,u\) the reduced limiting trace \(A_0(t,u)\) transforms by
\[
 A_0(t,u)=(tu)^{-1/2} A_0(1/t,1/u)
\]
by analytic continuation in the two variables (absolute convergence follows at their minimum). Thus \(A_0(t,t)=O(t^{-1})\) and \(A_0(t,1),A_0(1,t)=O(t^{-1/2})\) as \(t\downarrow0\), by positivity and boundedness on the inverted side. The first estimate counts all originally nonchiral monomials up to \(\Delta\le1/t\). The last two count the originally chiral terms since their subtraction on the zero side now costs a fixed factor. This bounds absolute reduced mass in a momentum ball of radius \(L\) by \(O(1+L^2)\). There is no assumption of a unique limiting vacuum in this use of the reduction.

In the notation of that paper, its \(d_{P,\bar P}\) is our \(d_{P^2,\bar P^2}\). The conclusion through (3.57), with radii folded by duality, is
\[
 Z_0=\tfrac12\sum_{R\ge1} m_R Z_R,\qquad
 m_R\in\mathbb Z,\quad m_R\ge0\ (R>1),\qquad \sum_R m_R=2M
\]
with finite support. Recall the remaining sign test. For a prime \(p\) avoiding that support, \(d_{p^2,0}=m_1\), since \(mn=p^2,\ R^2=n/m\) leaves only \(R=1,p\) for \(R\ge1\). On the other hand **every** \(d_{s,0}\) for integer \(s\ge2\) is nonnegative by (4). Negative terms on this axis can occur only at \(s=1\). Thus \(m_1\ge0\). In particular the orbifold-type negative coefficient at radius one is impossible. At the first shell,
\[
 d_{1,0}=m_1=-1+\#\{\text{left currents approaching chirality}\}
\]
and similarly on the right. This proves (2) and the counting claims. It also proves the neighbourhood assertion by contradiction using (1) at a fixed smaller cutoff.

If \(g\) is bounded below, then (1) implies \(B\) is bounded and \(M=1\). Write the two radii with repetitions. The common number of approaching currents is \(r=1,2\) or 3. The dimension of the space of **original primary** branches approaching \((4,0)\) is
\[
 b_4=d_{4,0}=\#\{R_\nu\in\{1,2\}\}, \tag{5}
\]
since \(mn=4\). There are no extra subtractions on this shell. We now impose sphere crossing before making any assumption about a limiting operator algebra.

## 4. A chiral limit of four-point functions

Choose radial-Hermitian orthonormal spin-one fields \(J_i\) for those branches, diagonalizing the weights. In the formulas, \(i,j,k,l\) are labels, and the sequence index is suppressed. Radial adjunction at 1 is used for all matrix elements. For spin-one fields the three-current tensor in this convention can be imaginary. Norms below use modulus squares. The interchange sign for three primaries in the standard positions is \((-1)^{s_1+s_2+s_3}\), from the three-point formula. In particular a current cannot occur in the product of two identical \(J_i\)'s. This includes an approaching current at finite sequence index.

Write
\[
 G_{ijkl}(z,\bar z)=\langle J_i(\infty)J_j(1)J_k(z,\bar z)J_l(0)\rangle .
\]
We record the compactness argument in detail since an unproved general compactness conjecture for CFTs would be a serious extra assumption here.

**Identical fields.** Divide \(G_{iiii}\) by its value \(D_i\) at \(z=\bar z=1/2\). For \(|z|,|w|<1\) with \(w\) the independent continuation of \(\bar z\), the unnormalized expansion is
\[
 (z^{-2h_i}w^{-2e_i})\sum_v
 |\langle v|J_i(1)|J_i\rangle|^2 z^{h_v}w^{\bar h_v} . \tag{6}
\]
The sum includes descendants in an orthonormal energy basis. The choice of adjoint makes the two insertions at 1 in the corresponding bra and ket matrix elements conjugates. In particular spin does not give an alternating sign in (6). At positive equal arguments the stripped series is increasing. This bounds the normalized correlator at every fixed real \(0<x\le1/2\). Crossing \(x\mapsto1-x\) does so up to 1. Comparison at a larger radius gives uniform tails and derivative bounds on interior compact sets away from zero. The independent-variable crossing identity follows from the Euclidean one by analyticity. Its \(w\) derivative at the crossing point vanishes. Thus, for the positive probability weights there in (6),
\[
 \langle\bar h_v\rangle=2e_i\longrightarrow0 .
\]
Only states with \(\bar h_v\to0\) can contribute to a subsequential limit. This follows first at bounded energies by positivity and then at any smaller-than-unit radius by uniform tails. All surviving \(h_v\) are nonnegative integers by spin.

Here and below the resulting holomorphic functions extend meromorphically across the sphere. We give the analytic details to justify using pole data. For \(|z|<1\) the preceding argument gives convergence after extraction by grouping bounded-energy states and using the trace bounds of §3. At 1 use the crossed chart, and at infinity use dilation by \(1/z\) interchanging the variable insertion and that at 1. The prefactor at infinity is \(z^{h_i-h_j-h_k-h_l}w^{e_i-e_j-e_k-e_l}\), tending to \(z^{-2}\). Consistent phases come from the integer spins. To cover the unit-circle boundaries as well, use the symmetric radial frame at \(-1,1,\rho,-\rho\), with \(z=4\rho/(1+\rho)^2\) up to a choice of ordering. The inverse branch with \(|\rho|<1\) covers the plane cut along \([1,\infty)\). For example the cross-ratio of \((-1,1,\rho,-\rho)\), in the ordering mapped to \((\infty,1,z,0)\), is exactly this \(z\). In this frame the pair of insertions on the inner circle creates a state whose coefficients scale as \(\rho^{h_v-h_k-h_l}\bar\rho^{\bar h_v-e_k-e_l}\). A reflected outer pair gives the sum of squared coefficients at positive radius, up to fixed kinematic factors. Those factors and the primary Jacobians are bounded on compact subsets away from collisions, with bounded inverses. At a fixed larger real radius below 1 the squared sum is controlled by the real-argument correlator already bounded above. Cauchy–Schwarz gives the same normal-family estimate for general outer pairs when their reflected norms are bounded. Thus locally one has normal convergence after extraction in independent variables also in this chart. Independence of \(w\) extends from the first chart by uniqueness. The cut away from the collision is covered by the inverted chart. These charts also cover the two equilateral configurations where the elementary unit-radius expansions alone would be insufficient. This is just radial OPE convergence, with uniformity here supplied by the real-axis bounds. Integer spins give single-valued Euclidean functions.

The only possible pole at zero for the identical limit is a double pole with coefficient \(\lim 1/D_i\). The uniform gap isolates the vacuum, and no spin-one state couples. The pole at 1 is the same, and the limit is bounded at infinity. If \(D_i\) diverged on a subsequence, the limit would be constant and by inversion \(f(z)=z^{-2}f(1/z)\) would vanish. That contradicts its value 1 at \(1/2\). Since \(D_i\) is bounded below by the vacuum term, we can now pass to the unnormalized limit. Its poles and inversion fix it to be
\[
 G_{iiii}\ \longrightarrow\ z^{-2}+(1-z)^{-2}+1 . \tag{7}
\]

**Mixed currents.** The \(ii,jj\) channel is bounded at every fixed real \(0<x<1\) by Cauchy–Schwarz and the identical estimates. Its limit is chiral since every bounded energy contribution with nonvanishing right weight vanishes on the identical sides. Crossing bounds the reflected \(ij,ji\) channel and shows its limit is chiral too. More explicitly, for \(G_{ijji}\) crossing about 1 pairs the two \(j\)'s and the two \(i\)'s. The positive coefficients in its direct expansion then have no surviving nonzero right weights. Indeed after stripping the external powers the \(w\) derivative of the limiting series vanishes, and every summand of that derivative is nonnegative on the positive axis. All other pairings are bounded and chiral by the same norm comparison, including in the symmetric frame. We can pass to a common subsequence for the finite current set. Bounded low-energy matrix elements can be extracted simultaneously by (6) and its reflected versions.

In what follows, a coefficient at shell \(H\) in a chiral limit means the limiting inner product of the two OPE vectors projected onto **all** states approaching \((H,0)\). This is exact by the uniform tails, local finiteness and the integer-power expansion after taking the limit. It need not equal a sum over a basis of primaries alone.

## 5. Stress saturation, shell four and the splitting law

The constant coefficient at zero in (7) is 2. The normalized stress tensor alone contributes \(2h_i^2/c\to2\) by the Ward identity. Thus the projection of the identical OPE onto the rest of shell two tends to zero in norm. This observation allows extra spin-two primaries in the original theory.

For \(i\ne j\), let \(u_{ij}\) be the sum of squared limiting three-current coefficients in \(J_j J_i\). No other state gives a simple pole at zero. At 1 the identical pair gives just the unit double pole, and the function decays at infinity by the absence of an identity in the \(ij\) channel there. Hence
\[
 G_{ijji}\ \longrightarrow\ (1-z)^{-2}+u_{ij}/z .
\]
The constant at 1 is the inner product of the shell-two identical projections. Each is exhausted by the same stress direction, so \(u_{ij}=2\). In particular \(r=2\) is impossible by antisymmetry. For \(r=3\), the squared coupling for three distinct labels tends to 2 and the other current triples vanish.

Here are the needed descendant computations. A word \(I=(n_1,\ldots,n_l)\) stands for \(L_{-n_1}\cdots L_{-n_l}\). With ket weight \(h\), insertion \(j\) at 1 and bra \(k\), its three-point multiplier is
\[
 W(I;h,j,k)=\prod_{b=1}^l\left(h+\sum_{a>b} n_a+n_b j-k\right). \tag{8}
\]
This follows by commuting the negative modes to the bra using the primary transformation law. The same real factors apply to a reflected projection. For any independent words with Gram matrix \(G\), the norm contribution relative to the squared primary coupling is \(W^t G^{-1}W\).

At shell four in \(J_iJ_i\), (7) gives total squared norm 3. Vacuum words \((4),(2,2)\) have limiting matrix and amplitudes
\[
 G=\begin{pmatrix}5&3\\3&9/2\end{pmatrix},\qquad W=(3,3)^t,
 \qquad W^tG^{-1}W=7/3 .
\]
Current modules do not couple to the identical pair. Any other possible contributing primary below shell four would have limiting weight 2 or 3 on the axis. At these weights the \(c=1\) left Verma Gram matrices at the required levels are positive definite (neither momentum is half-integral). The spin-two coefficient tends to zero by stress saturation and spin three is forbidden by exchange. Right descendants of positive level cannot reach the axis. The remaining \(2/3\) must come from spin-four primaries. Thus \(b_4\ge1\). Combining (5) and \(r\ne2\) proves the table, since the lowest nonvacuum term lies below dimension one. In particular the table allows a half-sum at this stage.

### Resolving the self-dual case

For \(Z_1\), \(b_4=2\), and there are no original primary branches approaching \((2,0)\) or \((3,0)\) since only squares occur on that axis. Denote the two-dimensional space of approaching spin-four primaries by \(E\), varying with the sequence index. The projections of \(J_iJ_i\) into \(E\) have limiting Gram matrix with diagonal \(2/3\) and off-diagonal \(-1/3\). Indeed \(G_{iijj}\to z^{-2}+2/(1-z)\) by crossing, giving shell-four coefficient 2 before subtracting \(7/3\). The matrix has rank two. For a mixed \(J_jJ_k,\ j\ne k\), its limiting inner products with all the identical projections into \(E\) are zero. To see this, \(G_{iijk}\) has no poles and decays at infinity. At zero the identical outer pair kills the current residue, at 1 the current contraction is zero by the three-label antisymmetry, and no double pole is possible without matching both pairs. The vacuum module has zero mixed coefficient, and the current modules have zero identical coefficient. Hence the mixed projection into \(E\) tends to zero in norm, since two of the identical projections have a nonsingular limiting Gram matrix.

The remaining shell-four directions that couple to a mixed pair come from the third current module. At level three of a primary of weight \(h\), set
\[
 U_h=L_{-1}^3-2(h+1)L_{-2}L_{-1}+h(h+1)L_{-3}.
\]
The state it creates is killed by \(L_1\), orthogonal to the two \(L_{-1}\) descendants at this level, and has squared norm for unit input
\[
 \lambda(h,c)^2=h(h+1)(h+2)\{6(h-1)^2+2(h+1)(c-1)\}. \tag{9}
\]
These identities follow from the Virasoro commutator or the verifier. In computing the norm, modulo \(L_{-1}\) descendants one has \(L_{-2}L_{-1}\equiv-L_{-3}\), so the factor multiplying \(L_{-3}\) is \((h+1)(h+2)\).

Define \(A_i=U_{h_i}J_i/\lambda(h_i,c)\). On the ordinary descendant span \((1,1,1),(1,2)\), (8) and its Gram matrix at \(h=j=k=c=1\) give \(W^tG^{-1}W=5/4\). In \(G_{kjjk}\) the total shell-four norm squared is 3. The vacuum and \(E\) give zero in the limit, and the ordinary descendants give \(2\cdot5/4\). Consequently
\[
 |\langle A_i|J_j(1)|J_k\rangle|^2\longrightarrow\tfrac12
 \qquad(i,j,k\text{ distinct}). \tag{10}
\]
Let \(P(h,j,k)\) be the linear combination of (8) for \(U_h\). In terms of \(x=h+j-k\),
\[
 P=x(x+1)(x+2)-2(h+1)(1+h+2j-k)x+h(h+1)(h+3j-k).
\]
It vanishes identically for \(j=k\) and has gradient \((0,-3,3)\) at \((1,1,1)\). Thus \(P(h_i,h_j,h_k)=(e_k-e_j)(3+o(1))\), including when the difference is unusually small. The left side of (10) equals the original squared current coupling times \(P^2/\lambda^2\) by radial reflection. Using (9), \(\lambda_i^2=(36e_i^2+24(c-1))(1+o(1))\). This proves (3). For the largest \(e_3\), \(0\le e_2-e_1\le e_3\), so (3) forces the claimed hierarchy. All assertions apply on the other side by exchanging the chiral variables, without identifying the theories with their reflections.

## 6. Why a mixed-radius limit requires a divergent scalar correlator

For the last row the larger radius is unique and its two opposite primitive momenta enter with weight \(1/2\). The other radius has strictly larger gap. Hence just one original scalar \(X\) tends to the lowest dimension, by integrality and (2). Its limiting chiral weight \(h_X\) is positive and less than 1.

Suppose its unit-normalized identical four-point function stays bounded at \(1/2\) on a subsequence. The same radial comparison and crossing as in §4 bound it on compact real intervals. Consider
\[
 H=\langle X(\infty)J(1)J(z,\bar z)X(0)\rangle .
\]
In the channel about 1 its coefficients are inner products of \(JJ\) and \(XX\) projections. The latter have bounded norms on bounded energy ranges and the former have a chiral limit. Hence this channel has a holomorphic limit, with double pole 1, no simple pole, and regular constant \(2h_X>0\) from stress saturation. Here the variable is \(1-z\), so the pole is \((1-z)^{-2}\). The direct reflected channel is bounded by crossing and positive. The same symmetric-frame argument as in §4 applies. For the \(JX\) pair, the reflected real-radius estimate comes from this very \(H\) by crossing. In the other channel the separate reflected norms are the identical-field ones. In its expansion the right exponent is \(\bar h_v-e-\bar h_{X,\mathrm{seq}}\). Independence of the right variable forces surviving states to have \(\bar h_v\to h_X\). For example at fixed positive \(z\), apply \((w\partial_w)^2\) to the **unstripped** series. Each term is nonnegative on the real positive axis after differentiation, and their sum tends to zero. Uniform convergence of derivatives follows by comparison at a larger radius.

The left exponent in this channel tends to \(s_v-1\). Since \(0<h_X<1\), surviving spins satisfy \(s_v\ge0\). A simple pole would require the unique light scalar itself, whose \(XJX\) coupling is zero by exchange. Thus the limit is regular at zero and by inversion decays at infinity. Its only possible form is \((1-z)^{-2}\), contradicting the positive regular constant at 1. This proves divergence along the whole extracted subsequence. It completes Theorem 2.

## 7. What regular low-energy matrix elements would force at radius two

This section uses a separate, stronger assumption. We specify it to make the boundary of the result testable. Let \(J,\widetilde J\) be the two approaching currents, of weights \((1+e,e)\) and \((\tilde e,1+\tilde e)\). Use the unit states
\[
 K=\bar L_{-1}J/\sqrt{2e},\quad
 \widetilde K=L_{-1}\widetilde J/\sqrt{2\tilde e},
 \quad A=U_{1+e}J/\lambda(1+e,c)
\]
and the reflected \(\widetilde A\). Work in the \(Z_2\) row, where \(Z_2\) denotes the radius-two circle.

**Regularity hypothesis.** After any further subsequence one can pass to orthonormal identifications of the indicated limiting shells with those of the radius-two circle, respecting radial conjugation up to field phases, with the following properties.

* The two currents limit to unit Heisenberg currents. \(A\) and the two original spin-four primary branches \(W_b\) limit to an orthonormal basis of the chiral weight-four Virasoro primaries. The reflected assertion also holds. \(K,\widetilde K\) and the three original scalar primaries \(S_b\) tending to \((1,1)\) limit to an orthonormal basis of that primary space.
* The three-point matrix elements among these fields used below converge to their circle values, in the frame with outer bra at infinity and other insertions at 1 and 0. This includes derivatives normalized **before** taking the limit.

These dimensions agree with the spectrum. At \((1,1)\), \(d_{1,1}=4\) from the lattice, one unit is the original vacuum cross term, and no chiral spin-one subtraction occurs, leaving three scalar branches. The two additional states are precisely the unit descendants from the approaching currents. At \((4,0)\), (5) gives two original primaries and (9) supplies the third limiting direction. Regularity is natural for a limit retaining normalized states and their OPEs, but is an assumption, not a compactness theorem.

We use the elementary free-boson rules in this normalization. The current zero modes act by \(Q_L=\sqrt2 P,\ Q_R=\sqrt2\bar P\) on vertex states, up to independent orientation signs. The neutral weight-four primary line lies in the vacuum Fock space, and the two charged lines are the vertices with momenta \((\pm2,0)\). The neutral line couples nontrivially to \(JJ\), since \(JJ\) is neutral and its primary projection has norm squared \(2/3\) by §5. In the marginal space the neutral unit state is \(N=J\widetilde J\), and there are four unit vertices of momenta \((\pm1,\pm1)\). These statements follow by the lattice formula and Fock telescoping. Vertex charges add and the three-vertex amplitude for matching charges has modulus one by the normalized exponential OPE. Only these rules and the current Ward identities are needed.

### 7.1 A norm equality

The limit of \(A\) is purely charged. Indeed \(\langle A|J(1)|J\rangle=0\) already in the sequence by the vanishing triple \(JJJ\) and (8). The vector \(Q_L A\) has norm \(2\sqrt2\) and is orthogonal to \(A\), since the circle value of the three-point function with two identical \(A\)'s and \(J\) vanishes by odd total spin (choose the real basis up to phase). Thus it belongs to the limiting span of the \(W_b\)'s.

For one such \(W_b\) with weights \((4+\omega,\omega)\) set
\[
 C=\langle W_b|J(1)|J\rangle,\quad
 D=\langle W_b|K(1)|K\rangle,\qquad t=\omega-2e .
\]
Differentiating the right factor \((\bar z_1-\bar z_2)^t\) once at each insertion gives exactly \(D=t(1-t)C/(2e)\) in the displayed descendant convention. In particular \(t C=O(e)\). Equation (8) gives
\[
 \langle W_b|J(1)|A\rangle=
 \frac{P(1+e,1+e,4+\omega)}{\lambda(1+e,c)} C
 =\frac{12e}{\lambda(1+e,c)}(C-2D)+o(1). \tag{11}
\]
Indeed the gradient at \((1,1,4)\) is \((12,24,-12)\), so the linear term is \(12(e-t)\). The remainder times \(C\) is \(O((e+|t|)^2|C|)=o(e)\), and \(\lambda\) is at least of order \(e\). The left hand side limits to the \(W_b\) component of \(Q_L A\), since the energies agree on the left.

Project (11) onto the charged part of the limiting \(W_b\) span. The \(C\) vector is neutral. The projection of \(D\) has norm at most the full charged weight-four projection from \(KK\). If \(u,v\) denote the squared moduli of the \(K\) coefficients at \((1,1),(1,-1)\), radial reality up to phase gives the same values at opposite momenta. Thus \(2u+2v\le1\). Each of the two charged outputs has amplitude of modulus at most \(2\sqrt{uv}\) by the two allowed orders. The neutral component of \(K\) cannot contribute to those charges. It follows that the squared projected norm is at most \(8uv\le1/2\). By (9), \(\limsup 24e/\lambda\le4\), giving
\[
 2\sqrt2\ \le\ \limsup (24e/\lambda)/\sqrt2\ \le\ 2\sqrt2 .
\]
The argument applies after arbitrary subsequences. Equality forces \(u=v=1/4\), zero neutral component, and \(\lambda/e\to6\), or \(c-1=o(e^2)\). Reflection gives the same conclusion for \(\widetilde J\) and \(\widetilde K\).

### 7.2 The marginal primaries must split

Write \(h(S_b)=\bar h(S_b)=1+d_b\), \(t_b=d_b-e-\tilde e\) and \(v_b=\langle S_b|J(1)|\widetilde J\rangle\). At finite index, replacing the two inner fields by \((K,\widetilde J),(J,\widetilde K),(K,\widetilde K)\) gives respectively the vectors with components
\[
 \frac{t_b}{\sqrt{2e}}v_b,\qquad
 -\frac{t_b}{\sqrt{2\tilde e}}v_b,\qquad
 -\frac{t_b^2}{2\sqrt{e\tilde e}}v_b . \tag{12}
\]
This is differentiation of the two independent three-point powers with the bra at infinity. In the limit \(v\) is the component vector of \(N\), with norm one because both \(K\)'s are charged. The first two limiting vectors have norm \(\sqrt2\). Indeed up to insertion-order signs they are the projections of \(Q_R K\) and \(Q_L\widetilde K\) onto the \(S_b\) span. Each charge action has norm \(\sqrt2\) by §7.1, is orthogonal to its input by conjugate balance, and is orthogonal to the other descendant by the identically vanishing \(J\widetilde J\widetilde J\) or \(JJ\widetilde J\) three-point function and its derivatives. Comparing the first two norms gives \(\tilde e/e\to1\).

The third vector limits to a multiple of \(v\) because two charged marginal vertices can produce only the neutral component in the marginal shell. Its inner product with \(v\) tends to \(-2\) by the first norm in (12) and the ratio just proved. Consequently for each index with nonzero limiting \(v_b\), \(t_b^2/e\to4\). Both signs of \(t_b/\sqrt e\) must occur after extraction, since the first vector in (12) is orthogonal in the limit to \(v\). Each sign carries half the limiting squared mass. Since \(e+\tilde e=o(\sqrt e)\), selecting the nearest \(d_b/\sqrt e\) to each sign of 2 proves Theorem 3, independently of subsequence choices.

## 8. Verification, relation to prior work and open boundary

The finite certificate in `verify_all.py` implements the Virasoro commutator on words, checks the level-six determinant as a degree-at-most-eight identity, the level-three norm and Ward relations by exact polynomial interpolation bounds, and the Gram projections by Schur complements. It checks the thermal inequalities with rational bounds \(3<\pi<22/7\), positive Taylor lower sums and \(e^x\le1/(1-x)\) for \(0\le x<1\). It tests the radius classes, charge arithmetic and seven deliberate mutations. The checker does not establish the analytic limits, CFT axioms, general representation theorems or the cited torus classification. Those dependencies must be evaluated with the proof.

* [The motivating question](https://arxiv.org/pdf/2611.06907), introductory discussion, and the [Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013569/) ask for the actual infimum. The [integral modular analysis](https://arxiv.org/abs/2611.07011), [candidate search](https://arxiv.org/abs/2604.01275), [scalar crossing analysis](https://arxiv.org/abs/2611.03217) and [Virasoro bootstrap study](https://arxiv.org/abs/2611.03565) provide context. No numerical exclusion or truncation from them is used.
* The substantial external theorem is the discrete \(c=1\) modular reduction [arXiv:2609.16111, §§2–3](https://arxiv.org/pdf/2609.16111). Its §4 rules out half-sums for a genuine limiting CFT. Applying that conclusion automatically to a convergent torus trace would beg a compactness question. Here we retain the half-sum until the sphere test in §6. Standard inputs include the Virasoro Kac determinant, the unitary \(c=1\) character formula in the same reference, the eta transformation, the Virasoro and current Ward identities, and [radial OPE convergence](https://arxiv.org/abs/1208.6449). No other compactness theorem is invoked.
* The proposed advance is the combination of (1), the one-sided sign test on the inherited Fock coefficients, the chiral four-point compactness argument and its shell-four constraints, including (3). Section 7 gives a further conditional obstruction. These results concern limiting sequences and do not assign a numerical width to the excluded neighbourhoods.

The argument leaves open growing light spectra, bounded counts with extra would-be vacua, both pure-circle gapped limits subject to the restrictions above, and a mixed-radius limit with singular scalar correlators. It neither constructs a theory in \(1<c<8/7\) nor eliminates all sequences approaching one. The known bracket \(1\le c_*\le8/7\) is unchanged. This is a **Partial Result**.
