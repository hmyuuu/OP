# What survives flattening the cap in PC-008015?

**Partial Result · Physics Commons PC-8015**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and scope

Consider even \(N\), \(D=2Q=N-2\), \(n=N_A\), and the cut
\(t=\sin^2(\vartheta_0/2)=n/N\). Write \(j=Q-m\) for an orbital index, and
\(K=nQ-L_z^A\). We study in particular
\[
 K=T_n+s,\qquad T_n=\lfloor(n-1)^2/2\rfloor,\quad s=0,1,\ldots,s_* .
\]
These are the usual even and odd Moore–Read edge origins and bounded offsets. Indeed the repeated exponents \(0,0,2,2,\ldots\) sum to \(T_n\) on their first \(n\) entries. This choice of labels makes no assumption about the eigenvectors. In magnetic lengths the cut circumference is \(2\pi\sqrt{2Dn(N-n)/N^2}\), diverging when \(n\to\infty\) with \(n\le N/2\).

Here are the conclusions.

1. **Curvature estimates for spectra and eigenstates.** Replace the spherical cap by a radius-\(\sqrt n\) Bargmann disk and use the *same full occupation coefficients* for the input state. On \(K=O(n^2)\) the projected two-body BW matrices differ in norm by \(O(n^4/N)\) in the units of §2. For the exact entanglement Hamiltonians, even eigenvalues of the reduced state as small as \(\exp(-n^2)\) have \(o(1)\) **logarithmic** error if \(n^4=o(N)\). This estimate holds for arbitrary input coefficients. We give a relative gap estimate for the corresponding eigenprojections. An additive trace bound alone could lose this entire window.
2. **Nonempty edge sectors after taking the infinite sphere limit.** At each fixed \(n\ge2,\ K\ge T_n\), the largest (unconditioned) Schmidt probability in that sector has strictly positive liminf for any rotationally invariant sequence of the two-body ground states. The proof involves a density obstruction for symmetric polynomials with an excessive order of vanishing on all \(n\)-fold diagonals. It requires neither a model wavefunction nor a bulk spectral gap.
3. **A joint reduction.** On suitably slow growing cuts along a subsequence one can replace the full input by a *single* locally normal limiting plane state for all the sector comparisons, after taking logs in bounded windows above the sector bottoms. The limiting state need not be unique. The polynomial rate in item 1 concerns changing the geometry with the coefficients held fixed. We have no polynomial rate for changing the coefficients.
4. **Extensive contact in the edge window.** For sufficiently large \(n\), on the entire disk sector the weighted pair contact is at least \(10^{-5} n\). At least \(\lfloor n/5\rfloor\) BW levels lie below or at \(128n\). The same conclusions hold on the sphere throughout \(n\to\infty,\ n\le N/2\), including a hemisphere. In particular no low entanglement eigenvector there can approach zero weighted contact per particle. This statement addresses a local pair observable integrated against the BW weight. It gives no equality of its values.
5. **Certified differences at finite size.** At the half cut, six sectors at \(N=6,8\) have affine-invariant three-level mismatches exceeding \(0.04\), as well as distinct leading eigenlines. At \(N=8,n=4,s=2\) the mean squared overlap of the three-dimensional spaces exceeds \(0.9678\) while the leading squared overlap is below \(0.7914\).

Items 1 and 4 do not assume a singlet. Items 2 and 3 use rotation invariance. A unique ground state is automatically a singlet. We do **not** prove uniqueness or singlet character at all sizes. The invariant ground-space mixture also satisfies those estimates with reduced-state eigenvalues in place of Schmidt probabilities. A mixture is a separate assertion and does not establish the pure-state claim for a symmetry-breaking choice in a degenerate multiplet.

The open comparison is now between two **disk** operators in the slow-cut limit. No estimate here bounds their difference by a vanishing quantity. In particular the finite examples do not preclude convergence. The problem and reference conventions are the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008015/) and [the posing paper, Sec. IV and Appendices A–C](https://arxiv.org/html/2312.07604v2). We use its lowest-band identification and affine free dispersion. All estimates below are derived here.

## 2. Operators and their common coordinates

Use \(dA=d^2z/\pi\), \(x=|z|^2\), and write the sphere stereographic coordinate as \(\sqrt{a/D}\,z\), where \(a=D/(N-n)\). Then \(0\le x\le n\) and
\[
 d\mu=a(1+ax/D)^{-2}dA,\qquad
 g(x)=(1+ax/D)^{-D/2},\qquad
 w_S=\frac{1-x/n}{1+ax/D}.
\]
Here \(d\mu\) is \(D\) times normalized spherical area, \(g\) is the one-particle LLL envelope up to a phase, and \(w_S\) is the cosine difference divided by \(2t\). The disk analogues are \(dA,\ e^{-x/2},\ w=1-x/n\). The contact form for a pair identifies its two arguments and integrates the squared wavefunction at coincidence against just one area element and one weight. Sum over unordered pairs. Call the resulting projected operators \(B_S,B_P\). In particular the overall factor including the contact coupling has been removed. The free BW term is affine in \(K\) at fixed \(n\) and is a scalar in each block. All intrablock statements are unaffected by it. For comparisons across blocks its prescribed dispersion must be retained separately.

Identify the two orthonormal bases by the labels of the normalized restrictions of \(z^jg\). Use every \(j\ge0\) in the cap BW band, as appropriate to the upper cap in the reference convention. Only \(j\le K\) can occur. Physical sphere orbitals have \(0\le j\le D\). The reduced state is extended by zero on the other configurations. Its logarithm is taken only on its support.

Let \(c_u\) be the full normalized bosonic amplitudes in the spherical orbital occupation basis. The plane lift places exactly these amplitudes on full plane monomials \(z^j e^{-x/2}/\sqrt{j!}\). Denote by \(p_j\) the probability that orbital \(j\) is in the cap, and use a prime for the disk. Direct radial integration, or differentiation of the binomial tail, gives
\[
 p_j=\Pr\{\operatorname{Bin}(N-1,n/N)>j\},\qquad
 p'_j=\Pr\{\operatorname{Pois}(n)>j\},\qquad q_j=1-p_j,\quad q'_j=1-p'_j .
\]
A sector coefficient matrix with inside occupations \(u\) and outside occupations \(v\) is
\[
 C_{uv}=c_{u+v}\prod_j\binom{u_j+v_j}{u_j}^{1/2}
                  p_j^{u_j/2}q_j^{v_j/2},\qquad \rho=CC^* .
\]
This follows by splitting each creation operator into two orthogonal restrictions, as in the [real-space spectrum literature](https://arxiv.org/abs/1111.2811). We use the sector block without probability renormalization. Fixed total axial momentum makes these blocks reducing. An ancillary column index handles a purification of an invariant mixture.

## 3. Relative curvature control for the logarithm

Below \(n\to\infty,\ K=O(n^2),\ n^4/N\to0\). The estimates also hold at fixed \(n,K\) as \(N\to\infty\). Let \(S\ge1,\ J=\lceil 16(n+\log N)\rceil\), and set
\[
 \epsilon=C_0\left(\frac{K^2+n(n+1)^2+(n+S)(J+1)^2}{N}+N^{-3}\right).
\]
Constants can be enlarged universally. Let \(\sigma_i,\sigma'_i\) be the decreasing singular values in the two geometries, padded by zeros. Then, for \(\epsilon\le1\),
\[
 e^{-\epsilon}(\sigma_i-e^{-S})\le \sigma'_i
       \le e^\epsilon \sigma_i+e^{-S}. \tag{1}
\]

**Proof.** For \(j\le\max(K,J)\) the ratio of spherical and plane probability densities in the radial variable \(x\) on the disk is
\[
 \frac{D+1}{D}a^{j+1}\prod_{i=0}^{j-1}(1-i/D)
  (1+ax/D)^{-D-2}e^x .
\]
Its log is bounded in absolute value by \(C(n+j+1)^2/N\) by Taylor's inequality for the logarithm. The same bound applies to \(\log(p'_j/p_j)\). Hence the log of the diagonal row multiplier of \(C\) is \(O((K^2+n(n+1)^2)/N)\), using \(\sum u_j j^2\le K^2\).

For \(j\le J\), comparison of individual binomial and Poisson masses at \(i\le j\) gives the same bound for \(\log(q'_j/q_j)\). Indeed their ratio is
\(\prod_{b=1}^i(1-b/N)(1-n/N)^{N-1-i}e^n\).
When both outside probabilities exceed \(1/2\), the inside estimate and the mean value theorem improve this to \(C(J+1)^2\max(p_j,p'_j)/N\). Combining the two cases gives
\[
 |\log(q'_j/q_j)|\le C(J+1)^2\max(-\log q_j,-\log q'_j)/N .
\]
For \(j>J\) both inside probabilities are at most \((en/(j+1))^{j+1}\) by the exponential moment bound. Even summed with \(N\) occupations the resulting log error is \(O(N^{-3})\).

Discard a column if **either** outside cost \(-\sum v_j\log q_j\) or its primed version exceeds \(L=8(S+n)\). The two costs \(A,A'\) satisfy
\(|A-A'|\le o(1)(A+A')+O(N^{-3})\), so each discarded column has cost at least \(L/2\) in both geometries for large \(N\). On the retained matrix the column multipliers also obey the claimed log budget.

For the discarded matrix, factor half the outside probability out of the sum of squared entries. The rest is bounded by \(2^n\) times the total probability under a different splitter with outside probabilities \(\sqrt{q_j}\), since \(1-\sqrt{q_j}\ge p_j/2\). Thus the discarded squared Frobenius norm is at most \(2^n e^{-L/4}\le e^{-2S}\) in each geometry. On the retained columns use the singular value min-max principle for left and right diagonal multipliers and their inverses. Perturbing by the discarded matrices proves (1).

For \(\lambda_i=\sigma_i^2\ge e^{-S}\), the log error is \(O(\epsilon+e^{-S/2})\) as \(S\to\infty,\epsilon\to0\), in either direction. In particular \(S=n^2\) works in the stated regime. The number of levels in a window is preserved when its endpoints have the corresponding margin.

**Eigenstates.** For a positive simple singular value put
\[
 h_i=\min_{j\ne i}\frac{|\sigma_i-\sigma_j|}{\sigma_i+\sigma_j},
\]
including a zero in the comparison. The angle sine of the corresponding left lines is \(O((\epsilon+e^{-S/2})/h_i)\) when that ratio is small and \(\lambda_i\ge e^{-S}\). The same conclusion for a fixed-size cluster uses the minimum separation from outside the cluster and a constant depending on its size.

Here are details to avoid an inverse *absolute* probability in this assertion. Along the retained path \(M(t)=e^{tX}M(0)e^{tY}\), the real diagonal log multipliers satisfy \(\|X\|+\|Y\|\le\epsilon\). The derivative of \(R=MM^*\) is \(XR+RX+2MYM^*\). For a normalized left vector \(i\), its components along other left vectors \(j\) in the differentiated eigenvector equation have numerators
\((\sigma_i^2+\sigma_j^2)X_{ji}+2\sigma_i\sigma_j Y^{\rm right}_{ji}\)
in the instantaneous singular bases and denominators \(\sigma_i^2-\sigma_j^2\). The column norm after division is at most \((\|X\|+\|Y\|)/h_i(t)\). For a cluster use only the off-block entries of the differentiated spectral projection equation, valid also at internal crossings. The relative separations stay at least \(h_i/2\) by min-max if the errors are small enough. For deletion and restoration, the Hermitian matrix with \(M,M^*\) in opposite off-diagonal blocks changes by at most \(e^{-S}\). Expanding a perturbed eigenvector in the old eigenbasis bounds its outside component by the perturbation divided by the remaining absolute gap, at least a constant times \(h_i e^{-S/2}\). Its left component is the left singular vector divided by \(\sqrt2\). This proves the estimate, including comparison of any uniformly bounded observable under the orbital identification.

**Physical comparison of bounded observables.** In the coordinates of §2 apply the one-particle unitary multiplying by \((d\mu/dA)^{1/2}\) to put both wavefunctions in the same spatial measure. The ratio of the images of corresponding normalized orbitals, away from their common zeros, is \(\exp(O(n^2/N))\) uniformly in the orbital index by the uniform envelope and normalization estimates of §4. The difference map on the orbital Hilbert space therefore has norm \(O(n^2/N)\), since the differences for distinct indices have different angular momenta and are orthogonal. Telescoping the tensor products of the two isometries and restricting to bosons adds at most \(O(n^3/N)\) in state norm. In particular the line comparison above also controls physical expectation differences of uniformly bounded local observables pulled back to the same coordinates. Singular contact densities are not covered by this argument.

## 4. Curvature on the BW side

On the disk let \(b_j=\int_0^n e^{-x}x^j dx\), \(f_j=e^{-x}x^j/b_j\). In pair degree \(l\), evaluation at coincidence has just one angular channel. The contact block is positive of rank one with norm
\[
 c_l=\int_0^n w(x)\sum_{j=0}^l f_j(x) f_{l-j}(x)\,dx
 \le 2+(l+1)/n .
\]
The ordered product basis gives this formula and the nonzero vector is symmetric. For \(j<n\), \(b_j/j!\ge 1/2\) since the Poisson mass at \(n+k\) dominates that at \(n-1-k\) for \(0\le k<n\), by pairing the factors around \(n\) in the factorial ratio. Thus \(f_j\le2 e^{-x}x^j/j!\) for these indices and their density sum is at most two. For \(j,l-j<n\), the integral of the sum is at most
\(4\int_0^\infty e^{-2x}(2x)^l/l!\,dx=2\).
Whenever either index is at least \(n\), the corresponding density is increasing and \(w f_j\le1/n\) for that index. Integrate the other density to one.

For each normalized orbital, replacing the envelope and measure by their spherical counterparts changes its normalization integral by a factor \(\exp(O(n^2/N))\), uniformly even for \(j\gg n\). This uses identical monomials in the scaled coordinate. The coincident pair radial integral has the same bound, including the extra weight denominator. All entries in each real pair block are nonnegative, so the absolute quadratic form of the difference is bounded by \(C(n^2/N)c_l\) times the squared norm, by taking entrywise absolute values of the vector. Summing over pairs and using \(\sum_{i<j}(j_i+j_j)=(n-1)K\) yields
\[
 \|B_S-B_P\|\le C(n^2/N)(n^2+K)=O(n^4/N). \tag{2}
\]
This gives the same absolute eigenvalue error and, for an isolated fixed-size cluster of gap \(g\), an \(O(n^4/(Ng))\) projection error by the eigenbasis expansion used above. A further energy multiplier multiplies the absolute error by its magnitude. Equations (1)–(2) separate geometric errors from any physical failure of BW.

## 5. A filling obstruction from diagonal vanishing

For a nonzero symmetric polynomial \(F\) in \(m\) variables let \(d_j(F)\) be its order along a generic \(j\)-fold diagonal. Equivalently substitute \(z_i=w+u_i\) in \(j\) slots and take the least total degree in the \(u_i\) with nonzero coefficient polynomial in \(w\) and the remaining variables. Put \(d_0=d_1=0\). The orders are nondecreasing. Symmetry makes \(d_2\) even.

**Lemma.** For each fixed \(n\ge2\) there are \(\eta>0,C<\infty\) such that
\[
 d_n(F)>T_n\quad\Longrightarrow\quad
 \deg F\ \ge (1/2+\eta)m^2-Cm . \tag{3}
\]
For \(m<n\) the right side can be made nonpositive. The threshold is sharp for the limiting coefficient \(1/2\). For even \(m\), symmetrize the product of squared Vandermondes on two equal groups. This is nonzero on distinct real inputs, has degree \(m(m-2)/2\), and the least possible sum of the two internal pair costs for \(n\) coinciding variables is \(T_n\). Nonnegative leading terms on real data attain that order.

**Proof.** Call polynomials satisfying the premise bad. Let \(c\) be the liminf of their minimum total degrees divided by \(m^2\), for \(m\to\infty\). Suppose \(c\le1/2\). Along a realizing sequence pass to a subsequence with constant vector
\((\min(d_j,T_n+1))_{j\le n}\). Among all realizing sequences take one maximizing the sum of these entries. Entries below the clipping threshold are the actual orders.

A projection on a group of \(j\) slots takes a nonzero coefficient of internal degree \(d_j\) in the above substitution. One can leave the center indeterminate and take coefficients in it later. All nonzero scalar coefficients in the free variables left over are symmetric and inherit all lower bounds on diagonal orders in those variables. This follows directly by doing a substitution in disjoint variables first. Their degrees never increase.

Consequently there is a fixed \(\delta>0\) such that for all sufficiently large members, every nonzero coefficient obtained by projecting groups and taking center coefficients while removing at most \(\delta m\) slots has the same clipped orders. Here we need only sequences of disjoint group extractions of sizes at most \(n\). Otherwise along a subsequence an increase would occur after removing \(o(m)\) slots. The resulting bad polynomials still attain \(c\) by the degree upper bound and the definition of the liminf. This contradicts maximality. The same stability holds with earlier centers left indeterminate by taking any nonzero scalar coefficient in them.

There must be a first \(k<n\) with \(d_{k+1}-d_k\ge k\), because otherwise \(d_n\le(n-1)(n-2)/2\le T_n\). This argument also works with the clipped vector. In particular \(d_j\le a_j=(j-1)(j-2)/2\) for \(1\le j\le k\). Set \(a_0=0\). For \(k=1\) the actual increment is at least 2. Write \(b=k\) for \(k\ge2\) and \(b=2\) for \(k=1\).

Project \(t=\lfloor\alpha m\rfloor\) disjoint groups of size \(k\) at centers \(w_1,\ldots,w_t\), choosing a nonzero simultaneous coefficient of order \(d_k\) in each. Here \(\alpha>0\) is fixed with \(2n\alpha<\delta\) and \(2n\alpha<1/2\). Stability ensures this is possible. Write \(z\) for the \(M=m-kt\) free variables. The result factors as
\[
 \prod_{i<h}(w_i-w_h)^{bk}
 \prod_{i=1}^t\prod_{j=1}^M(w_i-z_j)^b\ G(w,z). \tag{4}
\]
Indeed a single projected block costs at least \(b\) zeros against each other particle by the \((k+1)\)-order. Before extracting another block's leading coefficient one can divide out the previous factors. They have nonzero constant term in the new internal variables over the field of generic centers and remaining variables. The quotient thus retains the lower bound \(d_k\) there. Taking the leading coefficient evaluates these factors at the new center. Equivalently, do any chosen pair of blocks first to obtain the indicated pair factor and then extract the others. Distinct linear factors are relatively prime.

A nonzero highest-total-\(w\)-degree coefficient of \(G\) is inherited as a scalar coefficient of the projection up to linear combination. Indeed the highest \(w\)-part of the prefactor is a polynomial only of \(w\), and one can use a graded monomial order and the leading term. Thus at least one such coefficient is bad and has degree at least \((c-o(1))M^2\) in \(z\). Counting total degree gives
\[
 \deg F\ \ge\ t d_k+bk\binom t2+btM+\deg_w G+(c-o(1))M^2. \tag{5}
\]
The two middle costs before \(\deg_w G\) sum to
\(\frac b{2k}(m^2-M^2)-O(m)\). This contradicts \(c\le1/2\) if \(k=1\), or if \(c<1/2\). Otherwise (5) forces \(\deg_w G=o(m^2)\).

We show why this last possibility fails. Write \(n=qk+r,\ 0\le r<k\). For \(r>0\) project a further \(t\) disjoint groups of size \(r\) at centers \(y_1,\ldots,y_t\) at internal order \(d_r\). Stability applies to the whole coefficient of (4) before division. By the same leading coefficient argument all its displayed factors specialize directly, and the remaining nonzero polynomial \(G_1\) still has \(w\)-degree \(o(m^2)\). Now bring any \(q\) of the \(w\)'s to any one \(y_j\). The internal degrees already taken and the displayed zeros among these groups cost exactly
\[
 qd_k+d_r+k^2\binom q2+kqr\ \le\ T_n .
\]
For the inequality subtract the expression with \(a_k,a_r\) in place of \(d_k,d_r\) from \(\binom n2\). The saving is \(q(k-1)+\max(0,r-1)\ge\lfloor n/2\rfloor\). Since \(F\) is bad, \(G_1\) must vanish on this coincidence. To see this with all coefficients present, scale all selected center differences and internal displacements by the same parameter. Each internal coefficient of the indicated multidegree has to vanish to at least the remaining order in the center differences. The other factors are generically nonzero. When \(r=0\) the identical argument says \(G\) vanishes whenever any set of \(q=n/k\) of its centers coincide, with \(q\ge2\).

For clarity, the required lower bound on degree follows from elementary interpolation. Take \(h=\lfloor t/2\rfloor\) and \(l=\lfloor h/q\rfloor\). For \(r>0\) use the first \(l\) distinct generic \(y\)'s as a grid. For \(r=0\) reserve \(l\) of the \(w\)'s as distinct generic grid points, leaving at least \(t-l\) free. In either case, setting **any** \(h\) free \(w\)'s to grid values forces zero by pigeonhole, independent of the other free variables. For \(r=0\) the reserved matching center contributes one to the multiplicity. For a graded lexicographic leading monomial, at least one exponent among every such \(h\) variables must be at least \(l\). Otherwise division by their monic univariate grid polynomials preserves that leading monomial in the remainder, whereas interpolation gives zero remainder. In the \(r=0\) case take the leading monomial over the field of the reserved centers. For \(r>0\), no \(w\) was reserved, so at least \(t-h+1\) exponents are at least \(l\), including when \(q=1\). For \(r=0\), at least \(t-l-h+1\) exponents are at least \(l\), and \(q\ge2\) implies \(l\le t/4\). Both counts force degree \(\Omega(t^2)\), a contradiction. This proves (3).

This proof uses a common technique of fusing particle groups. For related clustering filtrations see [the earlier quasihole-counting construction](https://arxiv.org/abs/cond-mat/0601678). The maximal-order subsequence and grid argument here allow arbitrary symmetric polynomials without unique fusion, an assumed root partition or a prescribed parent zero-mode ideal.

## 6. From polynomial density to actual Schmidt probability

Fix \(n,K\) as in item 2 while \(N\to\infty\). Write expectations in a rotationally invariant ground state \(\Psi\). For mixtures, norms of operator strings on \(\Psi\) mean the corresponding root mean squares in a purification. Two useful bounds are
\[
 \langle N_j\rangle=N/(D+1),\qquad \sup_N\langle N_j^2\rangle<\infty
 \quad\text{for each fixed }j . \tag{6}
\]
For the first use irreducibility of the one-particle rotation representation. For the second use normalized area and the full projected field \(\psi(x)\). The ground energy of the unweighted contact is at most \(N(N-1)\), by averaging condensate trials over unit vectors of the \(d=D+1\) dimensional orbital space. The fourth moment at a point is \(2d/(d+1)\), from the symmetric two-copy average \(2P_{\rm sym}/[d(d+1)]\) and the evaluation vector's squared norm \(d\). Thus \(\|\psi(x)^2\Psi\|^2\le2N(N-1)\) by invariance. The field commutator at the same point is \(d\), so \(\|\psi^\dagger(x)\psi(x)\Psi\|=O(N)\) uniformly. Also
\(\|\psi(x)\psi(y)\Psi\|^2\) is bounded by \(O(N^2)\) by commuting the two middle fields in the density product, using Cauchy–Schwarz and the kernel bound \(d\). The normalized orbital \(j\) has \(L^1\) norm \(O_j(D^{-1/2})\), by integrating
\(\sqrt{(D+1)\binom Dj} t^{j/2}(1-t)^{(D-j)/2}\) over normalized area \(dt\,d\phi/(2\pi)\). Smearing both annihilators proves (6).

Put \(U=\prod q_j^{N_j/2}\), using the outside probabilities. The sector trace is
\[
 \sum_{\sum u_j=n,\ \sum ju_j=K}
   \frac{\prod p_j^{u_j}}{\prod u_j!}\ \|U\prod a_j^{u_j}\Psi\|^2. \tag{7}
\]
Suppose along a subsequence it tends to zero. Every fixed \(p_j,q_j\) has a strictly positive limit. Call a bounded-coefficient annihilator polynomial on a fixed finite list of modes small when its norm after \(U\) on \(\Psi\) tends to zero. By (7) all degree-\(K\) strings of length \(n\) are small. Multiplication by further fixed annihilators preserves smallness if a little damping is spent. Precisely, \(\|U^{1/2}A\Psi\|\to0\) follows by interpolation between \(U\) and \(U^{1/4}\), since \(U^\gamma A\) is uniformly bounded for every fixed \(\gamma>0\). Then \(U a_j U^{-1/2}\) is bounded for fixed \(j\) by the geometric occupation factors. This reasoning also applies to finite products. All assertions of boundedness for weighted strings follow from \(\sup_{l\ge0}(l+1)^p q^{\gamma l}<\infty\) for fixed \(p,\gamma>0\) and \(q<1\).

**Rotation propagation with the outside weight.** For \(L=L_\pm/\sqrt D\), both \([L,A]\) are small whenever \(A\) is. For a singlet, \(L\Psi=L^\dagger\Psi=0\). For an invariant mixture use the total generators of the representation and its dual on the invariant purification, whose ancillary terms commute with all physical operators. With \(B=[L,A]\), move the generator in \(\langle LA\Psi,U^2 B\Psi\rangle\) to obtain
\[
 \|UB\Psi\|^2
 \le \|UA\Psi\|\left(\|U[L^\dagger,B]\Psi\|+
       \|U^{-1}[L^\dagger,U^2]B\Psi\|\right).
\]
The first norm is bounded since only fixed adjacent modes enter. For the second, the coefficient of \(a_i^\dagger a_j\) in the generator is at most \(\sqrt{\max(i,j)}\) for adjacent indices. Commuting the diagonal weight gives a scalar bounded by \(C_n|p_i-p_j|\) multiplying \(a_i^\dagger a_j U B\), as \(q_j\ge q_0\) is bounded below. Move \(a_j\) through \(U\) and \(B\) to the right. The resulting norm is bounded by
\(C_{A,n}p_i^{-1/2}\|a_j\Psi\|\), since \(\|a_i^\dagger U B\|\le C_{A,n}p_i^{-1/2}\) by geometric damping. The sum is uniformly finite. Indeed for adjacent tails \(p_h,p_{h+1}\) up to index \(D\),
\(p_h/p_{h+1}\le 1+(h+2)(N-n)/(n(D-h))\le C_n(h+2)^2\)
for \(h<D\), by comparing successive binomial masses. Also \(p_h\le(en/(h+1))^{h+1}\) in the tail. Equation (6) now suffices. The propagation estimate follows.

The derivation lowering the sum of indices from \(l\) to \(l-1\) on length-\(n\) strings is surjective with bounded right inverse for each fixed \(l\) at large \(D\). In the limit its coefficients are \(\sqrt j\) up to sign, hence the simultaneous derivative on symmetric Bargmann polynomials. Integrate in their center coordinate holding differences fixed to see surjectivity. A nonsingular minor persists. Consequently all strings of index sum \(\le T_n\) are small. In the other direction set
\[
 P(z)=\sum_{j=0}^D \sqrt{\binom Dj D^{-j}}\, a_j z^j .
\]
The commutator with \(L_+/\sqrt D\) gives \(-\partial_z P\) by the spin ladder formula. Repeated commutation therefore shows that every fixed Taylor coefficient in \(w\) of every internal coefficient of degree \(\le T_n\) in \(\prod_{i=1}^n P(w+u_i)\) is small. This uses the whole weight space at \(K\), without assuming smallness at nearby cuts.

**Contradiction to filling.** For fixed \(m,d'\), take the homogeneous degree-\(d'\) part of
\[
 U\prod_{i=1}^m P(z_i)\Psi .
\]
It is a symmetric polynomial with vector coefficients. Its diagonal coefficients of internal degrees \(\le T_n\) tend to zero by propagation and multiplication by the remaining fixed annihilators. If \(d'<(1/2+\eta)m^2-Cm\), (3) makes the linear map taking these diagonal coefficients injective. It has a bounded left inverse in this fixed finite dimensional scalar polynomial space, also on tensoring with the identity. Thus all the individual weighted strings of this \(m,d'\) go to zero, since each fixed orbital prefactor tends to \(1/\sqrt{j!}\).

Choose a large fixed integer \(R\). The commuting occupation statistic \(X=\sum_{j<R}(R-j)N_j\) has mean at least \(R(R+1)/2\) and bounded second moment for this fixed \(R\). Whenever
\[
 X>H_R=(R+C)^2/(4(1/2+\eta)),
\]
the occupied prefix has particle number \(m\) and degree \(d'=Rm-X<(1/2+\eta)m^2-Cm\), by completing the square. Take \(R\) so that \(H_R<R(R+1)/2\). Cauchy–Schwarz bounds the probability of this event below uniformly. By (6) we can also impose \(m\le M_0\) with \(M_0\) fixed and the outside cost \(-\sum N_j\log q_j\le M_1\) with \(M_1\) fixed, retaining positive probability. For the latter use \(\sum p_j=(N-1)n/N\), \(q_0\) bounded below, and Markov's inequality. One of finitely many prefix configurations then has probability bounded below along a subsequence on this event. Annihilating that prefix and applying \(U\) has squared norm bounded below by this probability times \(e^{-M_1}\), directly in the occupation basis. This contradicts the preceding weighted-string conclusion.

Thus (7) has positive liminf. The sector dimension is bounded by the number of partitions of \(K\), proving item 2. This is a fixed-sector statement, with no uniform lower bound asserted in \(n\).

## 7. A joint limit with one infinite input state

Pass to a single subsequence of the lifted sphere inputs on which every finite set of plane modes has a trace-norm limit. This is possible by (6). On \(b\) modes the mass above \(M\) particles is at most \(2b/M\), and discarding that part changes the state in trace norm by at most \(2\sqrt{2b/M}+2b/M\), by projecting a purification. Finite dimensional compactness and diagonal extraction give a consistent locally normal state \(\omega\). Its individual mean occupations are one by uniform integrability in (6). No finite total particle number is required of \(\omega\).

Split its orbitals into the disk and exterior with the Poisson probabilities of §2. For fixed \(n\) the disk output is well defined in trace norm by using the first \(b\) modes and vacuum beyond them. The probability of any later transmitted particle is bounded by \(2\sum_{j\ge b}p'_j\) uniformly for the inputs and their limit. Projecting onto vacuum there and using the same purification estimate bounds the truncation error, since the reduced output on the earlier modes is unchanged by tracing the later ones. The sum tends to zero. Contractivity of the finite-mode channel now proves convergence to the disk output of \(\omega\).

For fixed \(n,K\) the spherical sector also converges to that output block \(\rho_\omega(n,K)\). For example, take a fixed large \(S\) in the retained-column proof of (1), and use the diagonal multipliers tending to the identity on that part, then send \(S\) to infinity. Write \(\lambda_1>0\) for the disk block's top eigenvalue, positive by §6. The spherical top probability therefore converges to it. To treat the logarithm rigorously, for any continuous function \(f\) on \([0,\infty)\) tending to zero at infinity define
\[
 {\cal F}_f(\rho)=g(\rho/\|\rho\|),\qquad
 g(y)=f(-\log y)\ (y>0),\quad g(0)=0 .
\]
At fixed \(n,K\) these filtered operators converge in norm, by polynomial approximation on \([0,1]\). This is filtering the entanglement energy relative to the block minimum. There is no need for a full-rank hypothesis. Absolute block minima also converge, so offsets across different sectors at fixed \(n\) are retained.

Here is a precise diagonal version. Choose a finite set of offsets, an arbitrary finite window height \(W_n\) for each \(n\), and positive tolerances \(\xi_n\downarrow0\). For each \(n\), the limiting disk blocks have finite dimension. Use at that \(n\) every distinct finite level up through \(W_n\) above each bottom, keeping coincident levels together. Enlarge the comparison window slightly to avoid eigenvalues on its upper boundary. The positive probabilities so selected have a positive minimum and their distinct clusters have positive separations at this \(n\). Zero probabilities stay outside the enlarged window under sufficiently small perturbations. Continuity of finite matrix eigenvalues and isolated projections, together with (2), lets us select \(N_n\) successively from the same subsequence, \(N_n>n^6\), so that

* all selected entanglement energies, **including** their block minima, change by less than \(\xi_n\), and the corresponding projections by less than \(\xi_n\) in norm,
* the same holds for the BW spectra and cluster projections at the chosen disk window, with any prescribed finite energy scaling depending on \(n\), and
* all these comparisons use the common orbital coordinates of §2.

A disk degeneracy may split inside its cluster. The claim concerns the projection of the entire cluster. A common fitted scale on either side can be handled by tightening the tolerances at each \(n\). This proves item 3. It gives a joint large sphere and large boundary sequence on which low spectral and projection comparisons between the two spherical Hamiltonians agree to vanishing error with those made using one \(\omega\) and the disk BW operator. If a disk discrepancy persists, it persists on that sequence. Convergence of an identified family of disk levels and their isolated projectors would likewise transfer. The construction supplies no rate for \(N_n\) and does not address a fixed nonzero cut angle.

## 8. A uniform contact bound on the entire window

We give an independent argument for item 4. All integrals in the plane use \(dA\). In a normalized \(n\)-particle disk LLL state write \(\rho_1(z)\) for the spatial density and \(h(z)\) for the ordered pair coincidence density. Thus \(\langle B_P\rangle=\frac12\int w h\). Since a truncated gamma density \(f_j\) has mean at most \(j+1\),
\[
 \int w\rho_1\ge n-(K+n)/n=n/2+O(1).
 \tag{8}
\]
The bound is uniform over the sector. We need a strict improvement on allowing one particle per unit area at negligible contact.

Consider a radius-2 disk about \(y\) wholly inside the original disk. Use the local LLL orbitals in this disk. Translation to its center includes the usual phase, obtained by multiplying the holomorphic part \(F(y+u)\) by \(\exp(-\bar y u-|y|^2/2)\) and using the envelope \(e^{-|u|^2/2}\). Denote the local annihilators by \(a_j\), the corresponding number operators by \(N_j\), and put \(b_j^o=\int_0^4 e^{-x}x^j dx\). These operators are on the spatially split Fock space, and the local state can be purified. Define \(H_y=\int_{|z-y|\le2}h(z)dA(z)\).

Expansion of the coincident two fields into angular channels \(0,1,2\) gives, for absolute \(C\),
\[
 \|a_0^2\Psi\|^2+\|a_0a_1\Psi\|^2+
 \|(a_1^2+\gamma a_0a_2)\Psi\|^2\le C H_y,\qquad
 \gamma=2b_1^o/\sqrt{b_0^o b_2^o}.
\]
Indeed each squared channel carries the positive radial integral \(\int_0^4 e^{-2x}x^jdx\) and the fixed orbital denominators. Let \(V\) lower the occupation in mode 1 by two with unit coefficient for \(N_1\ge3\), and give zero otherwise. Then
\[
 \langle(N_1-2)_+\rangle\le
 \langle V\Psi,a_1^2\Psi\rangle\le C\sqrt{H_y}\,(1+\sqrt{1+\langle N_2\rangle}).
\]
For the cross term move \(a_2\) to the first slot as \(a_2^\dagger\). The image of \(V\) has \(N_1\ge1\), so the other slot is bounded by \(\|a_1a_0\Psi\|\). The elementary integer inequality
\(2N_0+N_1-2\le2N_0(N_0-1)+N_0 N_1+(N_1-2)_+\)
now proves
\[
 2\langle N_0\rangle+\langle N_1\rangle
 \le 2+C H_y+C\sqrt{H_y}\sqrt{1+\langle N_2\rangle}. \tag{9}
\]

The first two means equal \(b_0^o\rho_1(y)\) and
\(b_1^o(\rho_1(y)+\partial_y\partial_{\bar y}\rho_1(y))\).
To verify the second identity expand the translated single-field amplitude in \(u\). The coefficient of \(u\bar u\) in its squared modulus including the envelope is the norm squared of the holomorphic first coefficient minus the norm squared of the constant term. This works for vector amplitudes after integrating the other particles. Also \(\int\langle N_2(y)\rangle dA(y)\le4n\) over allowed centers, by bounding it by the whole patch number and interchanging the integrals.

Choose a smooth cutoff \(v\) equal to \(w\) at distances at least 4 from the boundary, zero within 3, and between 0 and \(w\) elsewhere, using a fixed smooth function of the distance. It has \(\|w-v\|_\infty=O(n^{-1/2})\) and \(\|\Delta v\|_\infty=O(n^{-1/2})\). Integrate (9) against \(v\). For \(|z-y|\le2\) and \(v(y)>0\), \(v(y)\le C w(z)\) by the distances to the boundary. Thus \(\int vH_y\le C\langle B_P\rangle\). Integration by parts, (8), and Cauchy–Schwarz give
\[
 (2b_0^o+b_1^o)n/2-O(\sqrt n)
   \le n+C\langle B_P\rangle+C\sqrt{n\langle B_P\rangle}.
\]
Here \(2b_0^o+b_1^o=3-7e^{-4}>2\). This proves the positive extensive lower bound, uniformly even on superpositions in the sector.

For the upper bound start with one particle in every \(j=0,\ldots,n-1\). Move one particle down by \(\binom n2-K=n/2+O(1)\) indices. There are order \(n\) distinct such occupation vectors, each with all occupations at most two. Their one-body densities are at most \(4\), by the Poisson estimate in §4. Their ordered pair density is bounded by twice the squared one-body density by expanding the number-state expectation. Hence each trial has contact \(O(n)\). Positivity bounds the largest Rayleigh quotient on any fixed number of these orthogonal trials by the trace of the compression, giving the required min-max upper bounds. Apply (2) to transfer both bounds. This estimate does not control the differences of adjacent extensive energies.

### A direct spherical extension including fixed angle

In fact no flattening hypothesis is needed for the extensive bounds if \(n\le N/2\). Use the sphere metric of radius \(\sqrt D/2\), so the area divided by \(\pi\) is \(d\mu\). Here \(u=\sin^2(\vartheta/2)\), \(w_S=1-u/t\), and \(\int_A w_S\,d\mu=Dt/2\). The truncated beta mean of \(u\) for \(j\le D\) is at most \((j+1)/(D+2)\). For the extended band \(j>D\) the same inequality follows from \(u\le1\). Hence (8) holds verbatim with this measure and weight, since \(t(D+2)=n\).

About each allowed center use the rotated local stereographic variable \(z\) with \(|z|^2=D\tan^2(\text{angular separation}/2)\), and the patch \(|z|\le2\). Its geodesic radius is at most 2. In the local gauge the analytic field has envelope \((1+|z|^2/D)^{-D/2}\) and measure \((1+|z|^2/D)^{-2}dA\). This also holds for extended orbitals on the patch since the change of chart acts on the holomorphic factor by a fractional linear substitution times a holomorphic power, with only a phase left after the envelope change. The pole excluded from the cap creates no singularity on an interior patch. The local moments are now
\[
 b_j^o(D)=\int_0^4 x^j(1+x/D)^{-D-2}dx\longrightarrow b_j^o .
\]
Likewise the three contact moments converge to the strictly positive ones in (9), with exponent \(-2D-2\). The estimate (9) therefore has uniform constants. At the patch origin the squared envelope has first derivative \(-1\) in \(|z|^2\) and the metric is Euclidean. This gives the same first two occupation identities with \(\Delta_{\rm sphere}/4\) for the complex mixed derivative.

The distance from the north pole to the boundary is \(r_0=\sqrt D\arcsin\sqrt t\asymp\sqrt n\). At radial distance \(r\le r_0\), \(w_S=1-\sin^2(r/\sqrt D)/t\). Its gradient is \(O(n^{-1/2})\) and its Laplacian is \(O(n^{-1})\) by the degree-one spherical harmonic formula. On this angular range the weight is comparable to \((r_0-r)/r_0\), by the sine difference identity. In the cutoff annulus the distance function has bounded Laplacian, since the radial curvature factor there is \((2/\sqrt D)\cot(2r/\sqrt D)=O(1/r_0)\). These facts justify all cutoff, weight comparison and integration-by-parts estimates above. The patch area is at most 4. The strict margin \(2b_0^o(D)+b_1^o(D)>2\) persists uniformly. This proves the lower bound.

For the same occupation trials as before it suffices to bound \(p_{n-1}\) below by a constant. Center \(Z\sim\operatorname{Bin}(N-1,t)\) at its mean, writing \(Y=Z-\mathbb E Z\), with variance \(V\ge n/4\). Expansion of the fourth power of independent centered Bernoulli summands gives \(\mathbb E Y^4\le3V^2+V\). Interpolation of the first, second and fourth absolute moments gives \(\mathbb E|Y|\ge V^{3/2}/\sqrt{\mathbb E Y^4}\). Since \(\mathbb E Y_+=\mathbb E|Y|/2\), Cauchy–Schwarz gives \(p_{n-1}=\Pr(Y>0)\ge1/[4(3+1/V)]\), using \(\mathbb E Z=n-t\). The normalized restricted orbital density sum up to \(j=n-1\) is bounded by \((D+1)/(D p_{n-1})\) by the full-sphere addition formula, which here is just the binomial theorem. The same trace trial argument gives the upper bound. Thus these spectral estimates include fixed angles through the equator, even though the log comparison (1) uses small caps.

### Constants and number of levels

For both geometries and all sufficiently large sizes, the first three radial contact integrals on the patch are greater than \(1/5\), \(b_0^o,b_1^o\le11/10\), and \(b_2^o\ge1\), using the spherical versions when applicable. These strict limiting margins follow from the elementary integrals in (9). Thus the separate squared norms for the three channels in their displayed order are bounded by \(7H_y,2H_y,7H_y\), and \(\gamma\le 11/5\). In (9) we may take the coefficient of \(H_y\) to be 16 and the square-root coefficient to be 6, since \(\sqrt7+(11/5)\sqrt2<6\).

For \(v(y)>0\) and \(z\) in the patch, the ratio of the two distances to the outer boundary is at most 3 in the direction \(y\) over \(z\). The weight ratio \(w(y)/w(z)\) is at most 6 in both geometries. On the sphere factor the difference of sine squares as the product of sines of the sum and difference of the two radii divided by \(\sqrt D\). The sum factor has ratio at most 2 by monotonicity up to \(\pi/2\) and concavity. The difference factor has ratio at most 3 by the same argument. On the disk use the corresponding linear factors. Hence \(\int v H_y\le48\langle B\rangle\), including the factor of two for ordered pairs, and \(\int v(1+\langle N_2\rangle)\le 5n\). Since \(3-7e^{-4}>14/5\), the integrated inequality gives, with \(b=\langle B\rangle/n\),
\[
  39/100\ \le\ 768 b+6\sqrt{240b}
\]
for sufficiently large \(n\). At \(b=10^{-5}\) the right side is less than \(39/100\). This gives the stated explicit lower bound. We do not estimate the onset size.

For the upper bound the sphere probability estimate gives \(p_{n-1}\ge1/16\) for \(V\ge1\). Thus the trial density is at most \(2\cdot 2\cdot16=64\) in both geometries. Each trial has contact at most \(\int\rho_1^2\le64n\). There are \(M=n-(\binom n2-K)=n/2+O(1)\) distinct orthogonal trials. The compression to their span is positive with trace at most \(64nM\), so at least \(\lfloor M/2\rfloor\) of its eigenvalues are at most \(128n\). By min-max the full operator has at least that many, which exceeds \(\lfloor n/5\rfloor\) for large \(n\). The normalization here is the weighted interaction alone as in §2.

## 9. Reproducible finite-volume test

Use the hemisphere \(t=1/2\) with normalized spherical area. The area convention in this section multiplies the pair matrices of §2 by \(D\), leaving their eigenvectors and the diagnostics unchanged. For \(j=0,\ldots,D\) the full radial functions before normalization are \(x^{j/2}(1-x)^{(D-j)/2}\), where now \(x=\sin^2(\vartheta/2)\). Define
\[
 b_j(t)=\int_0^t x^j(1-x)^{D-j}dx,\quad
 c_l(t)=\int_0^t x^l(1-x)^{2D-l}W(x)dx.
\]
On the full sphere take \(t=1,W=1\). For cap BW take \(W=1-2x\). The ordered second-quantized coefficient of \(a_c^\dagger a_e^\dagger a_b a_a\) is
\(c_{a+b}/(2\sqrt{b_a b_b b_c b_e})\) if \(a+b=c+e\), and zero otherwise. The cap formula also applies at \(j=D+1\), for which \(b_j(1/2)=\log2-\sum_{i=1}^j2^{-i}/i\). The verifier uses the full cap band in the block, and forms the exact reduced matrix by the splitting formula in §2. Physical high-index rows are zero.

Order the probabilities \(\lambda_1\ge\lambda_2\ge\lambda_3\) and BW energies \(b^{\rm BW}_1<b^{\rm BW}_2<b^{\rm BW}_3\). In the following display only, abbreviate these energies by \(E_i\), and write \(u_i,v_i\) for the respective normalized eigenvectors. The diagnostics are
\[
 r_H=\frac{\log(\lambda_1/\lambda_2)}{\log(\lambda_1/\lambda_3)},\quad
 r_B=\frac{E_2-E_1}{E_3-E_1},\quad F_1=|\langle u_1,v_1\rangle|^2,
\quad X=\frac{\langle u_1,B_S u_1\rangle-E_1}{E_2-E_1},
\quad A_3=\tfrac13\sum_{i,j\le3}|\langle u_i,v_j\rangle|^2 .
\]
Use the same energy units in numerator and denominator of \(X\). This is the excess of the integrated local BW contact in the entanglement ground state in units of one BW gap. It tests an observable independent of phases. The two ratios are invariant under positive scale and offset, even if refitted in each sector. A positive scale is required for preserving low-energy ordering.

| \(N,n,K\) | \(s\) | \(r_H\) | \(r_B\) | \(F_1\) | \(X\) | \(A_3\) |
|---|---:|---:|---:|---:|---:|---:|
| 6,3,3 | 1 | .21110 | .37766 | .94182 | .05824 | 1 |
| 6,3,4 | 2 | .19477 | .50258 | .72495 | .28907 | .67345 |
| 8,4,4 | 0 | .73441 | .69063 | .96570 | .04192 | .97782 |
| 8,4,5 | 1 | .75841 | .84279 | .94940 | .06292 | .91919 |
| 8,4,6 | 2 | .68123 | .73418 | .79132 | .28027 | .96788 |
| 8,4,7 | 3 | .46373 | .21691 | .62176 | 1.08230 | .94279 |

The table is rounded. The interval endpoints and unconditioned \(\lambda_1\)'s are in the stdout artifact. In the last row the BW ground state has probability between \(0.000020825\) and \(0.000020826\) outside the physical band. Thus imposing a hard spherical cutoff can change even the leading vector. The lowest three are simply the first three in energy, without an assertion that all three belong to a separated conformal branch. In the first row the whole sector has dimension three, so \(A_3=1\) is automatic.

### Certificate logic

The script uses signed integers scaled by \(2^{256}\) with outward multiplication, division and integer square roots, and exact rational moments. Logarithms use binary range reduction and 90 terms of \(2\operatorname{atanh}((x-1)/(x+1))\). The geometric remainder is below one last-place unit, verified by \(4\cdot2^{256}(100/299)^{181}<1\) and the checked range. The initial shifts and integer inverse iterations only generate guesses.

For each real symmetric matrix, interval symmetric elimination at separators counts the negative pivots of the shifted matrix. No pivot can contain zero. Congruence preserves inertia. Counts \(1,2,\ldots\) establish one eigenvalue in each target interval, including the bottom interval. For a normalized candidate with center \(e\), residual upper bound \(r\), and distance \(d\) to the nearest separator, an eigenvalue is within \(r\), and the outside component has norm at most \(r/d\) by expansion in the exact eigenbasis. The script requires \(10^{16}r<d\) and widens vector components by \(2r/d\) for an allowed overall sign. It applies this first to the full \(L_z=0\) contact matrix. Every total-spin multiplet here has integer spin and meets this block. The lowest eigenvalue is simple there, so its vector has definite total spin. The verified norm of its raising operator image is below one, excluding every nonzero spin since \(L(L+1)\ge2\). This certifies the unique full ground state. The enclosed vector is then propagated through the two cap matrices, using the negative reduced matrix to select largest probabilities. Interval enclosures certify all six inequalities and the displayed finite results.

The six intentional failures change the contact weight, annihilation multiplicity, splitting coefficients, cut orientation, proposed eigenvector and spectral separators. The finite arithmetic checks on the fusion budget, patch coefficient and binomial moments are additional checks. The analytic arguments for unbounded sizes are written proofs, not claims of formal machine verification.

## 10. What remains

The geometry reduction does not replace the lifted coefficients by a known analytic state. Even for a limiting \(\omega\), one must compare the low logarithmic spectrum of its disk restriction with the spectrum of the projected weighted pair contact. Matching a first velocity would still leave intrablock splitting ratios, projection errors and the relative offsets between sectors. The positive probability theorem does not bound the second and third weights uniformly or locate an entanglement gap. The extensive lower bound does not prove convergence of contact densities. No extrapolation of the table, assumption of screening, or inference of eigenline agreement from subspace counting is used.

