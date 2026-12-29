# A quadratic boundary energy cutoff for bulk reconstruction in compact two-dimensional CFT

**PC-13575 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Consider a compact unitary solution of open–closed sewing with one elementary boundary. For bulk energy at most $E$, the disk pairing with boundary states of weight at most $C(1+E)^2$ is injective. In explicit local coordinates, with a change of basis on the bulk side and a positive radial weight on the open side, the squared singular values lie between $1/2$ and $5/4$, uniformly in the number and separation of levels. The proof uses high even powers of a cylinder with a small hole. Cutting the resulting torus twice in perpendicular directions reduces the required operator norm estimate to a four-point function on a **fixed square torus**. This avoids a thermal state-counting loss.

Consequences include a finite set of external probes for reconstruction from annuli and three-holed spheres, a lower bound on nonzero annulus residues, and a Gaussian limit with uniform error for the boundary energy of heavy bulk quasiprimaries. The order $E^2$ is necessary for retaining a fixed fraction of the norm in the specified radial sampling scheme. The theorem concerns uniqueness and quantitative reconstruction **assuming a compact sewing realization exists**. It gives necessary tests for existence. It leaves the passage from disk crossing to such a realization open.

## 1. Setting and main theorem

The question is [Physics Commons PC-13575](https://openrsi.foundation/openrsi-physics/commons/p/PC-013575/), posed in [Conjecture 3.1, §3.8](https://arxiv.org/pdf/2611.06907). Fix the central charge $c_L=c_R=c>1$ and the normalized boundary data of that question. We specify the class in which we prove the result. Only oriented surfaces and the one given boundary label $A$ are involved.

* The closed and open Hilbert spaces are $\mathcal H,\mathcal V$. Write $D=L_0+\bar L_0,\ J=L_0-\bar L_0,\ H=L_0^{\rm op}$. Both energies are nonnegative with finite heat traces at all positive times, and both vacua are unique. Spins are integral. The Virasoro actions are unitary, with null vectors removed. Use unit sphere vacuum norm and disk vacuum amplitude $g>0$. Boundary correlators divided by $g$ use the orthonormal convention of the question.
* Assume reflection-positive conformal sewing with the state–field correspondence, the Virasoro Ward identities and convergent factorization. In detail, on flat cylinders of circumference $L$ the closed evolution over distance $b$ is $\exp[-(2\pi b/L)(D-c/12)]$. Reversal gives the adjoint, gluing gives Hilbert contraction and periodic gluing gives the trace. Insertions through disjoint analytic coordinate disks with positive collars define continuous Hilbert tensors, locally bounded in Hilbert norm as the charts vary in compact nonsingular analytic families. We use this in particular on the cylinder and on the square torus with four disks. One may equivalently obtain such tensors by leaving positive heat collars on all legs of convergent sewings. The physical circle state $|A\rangle$ may be distributional, with $r^D|A\rangle\in\mathcal H$ for $0<r<1$ and vacuum component $g$.
* We use the convention of local insertions normalized by vacuum filling. In a chart $f$, sewing a round $A$ hole of coordinate radius $q<1$, divided by its vacuum propagation factor, inserts $g^{-1}q^D|A\rangle$ at the chart. The vacuum there fills the chart exactly. Indeed, cut at the chart circle, propagate radially from $q$ to 1 and divide by the scalar for the vacuum term, including $g$ and the Casimir factor. This convention also divides out the scalar from matching metrics at that circle. A radius rescaling of a chart acts by the corresponding power of $D$. For a Möbius chart on the sphere the normalized hole is equivalently the disk with correlators divided by its empty value. All the periodic cuts below are in flat metrics with matching lengths. Constant rescaling of a flat torus has zero Weyl anomaly. Local insertions are transported with their charts. These conventions keep the cylinder Casimir energy in traces and remove it from normalized disk correlators.
* For the reconstruction conclusions assume ordinary analytic sewing in moduli, including open-strip sewing on bordered surfaces and determination of correlators by factorization on pants and disks. We spell out the use of this hypothesis in §5. A common choice of anomaly trivialization and sphere normalization is understood. We identify theories by isomorphisms preserving the correlators of the indicated bulk and boundary, without prescribing other boundary labels.

These are hypotheses on a **realization**. In particular compactness of the *closed* theory and higher-surface sewing are additional to the card's input. No extended chiral algebra, finite number of primaries, bound on multiplicity growth beyond heat trace finiteness, or prior injectivity of a disk map is assumed.

Use the right half-plane with open radial origin 0 and output at infinity. Let $B$ be the normalized disk map of a closed state inserted at 1 in the chart
$$
 C(z)=(1-z)/(1+z).
$$
Its entries against open states are disk pairings in the radial outgoing coordinate. Thus $B\Omega=\Omega_{\rm op}$. Individual columns are understood coefficientwise, with $e^{-tH}B$ defined on finite-energy states for $t>0$ by open radial evolution. The local germ suffices for descendant insertions. Let $P_E$ and $Q_R$ denote projections onto $D\le E$ and $H\le R$ respectively, including descendants. Put
$$
 K=L_1+\bar L_1,\qquad
 M_t=(\sinh t)^D\exp((\cosh t)K),\qquad W_t=e^{-tH}B M_t .
$$
Here $K$ lowers energy, so that $M_t$ is invertible on each $P_E\mathcal H$.

**Theorem 1.** There is $0<\kappa<1$, depending on the realization, such that for every $E\ge0$, $n=\max(1,\lceil E\rceil)$, $0<t\le\kappa/n$, and $R\ge(5E+3)/t$,
$$
 \tfrac12 P_E\ \le\ P_E W_t^* Q_R W_t P_E\
 \le\ \tfrac54 P_E .                                                     \tag{1}
$$
In particular $Q_R B P_E$ has full column rank for $t=\kappa/n$ and $R=(5E+3)n/\kappa$. At any fixed energy $d\le E$, for any vector $v$ of that energy, even a descendant,
$$
 \|Q_R Bv\|^2\ \ge\ \tfrac12(\sinh t)^{-2d}\|v\|^2 .                       \tag{2}
$$
Section 4 gives a sufficient scalar test at a chosen scale and its half for (1) and (2), using only ordinary and perforated tori. Section 5 proves the reconstruction statement. Section 6 quantifies the scale selected by $W_t$.

The gap between a pointwise nonvanishing statement and (1) is important. Compactness on each fixed finite-energy space would give some finite cutoff if the pairing were already known to be injective. It gives neither this growth rate nor uniform conditioning in the displayed coordinates.

## 2. A local insertion bound by two cuts

Fix $\eta=1/16$. On a flat cylinder with coordinate $X=x+iy$, $-1\le x\le1$, $y\bmod 2\pi n$, use at $X=0$ the chart
$$
 f_n(\xi)=2n\,\operatorname{arctanh}(\eta\xi/n).
$$
These charts, including their limit $2\eta\xi$, form a compact analytic family. On $|\xi|\le2$ they are univalent and have modulus at most $4\eta/(1-4\eta^2)<1/2$, by the power series and the inverse hyperbolic tangent identity. Denote the cylinder operator with input $v$ in this chart by $U_n(v)$. In particular $U_n(\Omega)=e^{-(2/n)(D-c/12)}$.

**Lemma 2 (uniform local bound).** There is a finite $C_0$, independent of $n\ge1$, such that
$$
 \|U_n(v)\|_{\rm op}\le C_0\|v\|.
$$
More precisely let $Z(b)=\operatorname{Tr} e^{-b(D-c/12)}$, $b_n=2\pi(\pi-1/n)$. Let $F_n(v)$ be the scalar on the flat torus with periods $4,4i$ with four insertions, at $0,2,2i,2+2i$, of $v$ and its successive reflections across $y=1$ and $x=1$, with the reflected charts. Then
$$
 \|U_n(v)\|_{\rm op}
 \le Z(b_n)^{1/(4n)} F_n(v)^{1/4}.                                      \tag{3}
$$
This description uses reflected input states, including conjugation. For a real round-hole difference all four insertions are the same geometric decoration.

**Proof.** Work first with finite-energy $v$. Use positivity of $U_n(v)^*U_n(v)$ to get
$$
 \|U_n(v)\|_{\rm op}^{2n}\le \operatorname{Tr}\!\left[(U_n(v)^*U_n(v))^{n}\right].
$$
The resulting torus has periods $4n,2\pi n i$, with $2n$ alternating insertions at spacing 2. Cut along $y=\pm1$. The strip containing the row is an operator $S$ on the circle of length $4n$. The empty complement is a cylinder of length $2\pi n-2$ on that circle. Its Hilbert–Schmidt norm is $Z(b_n)^{1/2}$, since doubling its length gives $2(2\pi)(2\pi n-2)/(4n)=b_n$. Hilbert–Schmidt Cauchy–Schwarz bounds the trace by $Z(b_n)^{1/2}\|S\|_2$, where $\|\cdot\|_2$ denotes Hilbert–Schmidt norm.

Double the row strip by reflection to compute $\|S\|_2^2$. The new $y$-period is 4. Cut perpendicular to the first cuts, halfway between consecutive insertions in $x$. There are $2n$ cells of length 2 and circumference 4. Each contains a pair of insertions related by the first reflection. The transfer operators alternate between a cell $T$ and its adjoint, up to the isometries identifying the cuts. In particular all have squared Hilbert–Schmidt norm $F_n(v)$, by the second reflection. The trace of their product has modulus at most the product of their Hilbert–Schmidt norms, by two Hilbert–Schmidt factors and operator norm bounds for the rest. Hence
$$
  \|S\|_2^2\le F_n(v)^n,\qquad
  \|U_n(v)\|_{\rm op}^{2n}\le Z(b_n)^{1/2}F_n(v)^{n/2}.
$$
This proves (3). The four disjoint charts have uniform collars, so $0\le F_n(v)\le C_4\|v\|^4$ with $C_4<\infty$ by the torus tensor assumption. The $b_n$ range over a compact positive interval. Density proves the assertion for all $v$. ∎

In particular a local insertion of fixed shape, scaled down with the time available on either side, costs a bounded **operator** norm. Taking the Hilbert–Schmidt norm directly on the original long circle would introduce a volume-dependent factor.

## 3. Identification of the two disk channels

Use $z=\exp(X/n)$ and $w=(z-1)/(z+1)$. The local coordinate of Lemma 2 gives $w=\eta\xi/n$ exactly. In the sphere with states at 0 and infinity remove $|w|<a$, where
$$
 a=\tanh(t/2),\qquad q=na/\eta,\qquad s=e^{-t}=(1-a)/(1+a).
$$
For $q<1$ the normalized insertion differs from filling by
$$
 v(q)=g^{-1}q^D|A\rangle-\Omega .
$$
The positive closed gap $\delta=\min(\operatorname{spec}D\setminus\{0\})$ gives, for $0<q\le1/2$,
$$
 \|v(q)\|\le (2q)^\delta\|v(1/2)\| .                                     \tag{4}
$$
The same bound holds with $|q|$ for complex $q$ on a branch of $\log q$, by spectral calculus.

The map to the right half-plane is
$$
 u=(w+a)/(w-a)=(s-z)/(1-sz).
$$
It sends the two punctures to $s,s^{-1}$ and intertwines $z\mapsto1/\bar z$ with $u\mapsto1/\bar u$. At the first puncture we have the germ identity
$$
 C^{-1}(u/s)=\frac{\sinh(t) z}{1-\cosh(t)z}.
$$
In the state convention $z\mapsto \lambda z/(1-bz)$ acts by $\lambda^D e^{bK}$ for real parameters and $\lambda>0$. This follows by exponentiating the vector field $z^2\partial_z$ and its antiholomorphic partner, followed by dilation. Radial transport of the open output from $s$ to 1 adds $e^{-tH}$. Reflecting and gluing gives $G_t=W_t^*W_t$ as a form on finite-energy states. The overall scalar is fixed by the vacuum matrix element 1 on both sides.

The ends $x=\pm1$ of the scaled cylinder correspond to $|z|=e^{\pm1/n}$. Retaining their radial heat factors gives the exact equality of forms
$$
 e^{-D/n}(G_t-I)e^{-D/n}=e^{-c/(6n)} U_n(v(q)).                           \tag{5}
$$
Indeed the filled cylinder has operator $e^{-2D/n+c/(6n)}$, and the end collars act on the two external states independently. The same Casimir factor multiplies the insertion and filling, as the insertion was vacuum-normalized.

It follows, writing $\epsilon_E(t)=\|P_E(G_t-I)P_E\|_{\rm op}$, that
$$
 \epsilon_E(t)\le e^{2E/n-c/(6n)}Z(b_n)^{1/(4n)}F_n(v(q))^{1/4}
 \le e^{2E/n} C_0(2q)^\delta\|v(1/2)\| .                                 \tag{6}
$$
For $n=\max(1,\lceil E\rceil)$ choose $\kappa\le\eta/8$ so small that
$$
 e^2 C_0 (4\kappa/\eta)^\delta \|v(1/2)\|\le1/4.                         \tag{7}
$$
This works uniformly for all $0<t\le\kappa/n$. We have left slack for complex times. More precisely, on the disk $|z'-t|\le t/2$, the right side of (5) compressed and conjugated by $e^{D/n}P_E$ defines a holomorphic continuation of $P_E(G_t-I)P_E$ with norm $\le1/4$. Use $q'=n\tanh(z'/2)/\eta$, which has positive real part there and $|q'|\le2\kappa/\eta$. The latter follows from $|\tanh w|\le2|w|$ for $|w|\le1/4$ by the elementary series bounds for sinh and cosh. This continuation uses linearity of $U_n$ and the convergent state series for $v(q')$. No complex surface positivity is assumed.

## 4. Cutting off the open channel

For fixed $D=d$, let $N(d)$ be the norm of $K$ out of that eigenspace, set to zero on missing levels. From $[K,K^*]=2D$ and $K$ lowering energy by one we have $N(d)=0$ for $d<1$ and $N(d)^2\le N(d-1)^2+2(d-1)$ for $d\ge1$. Indeed apply $K K^*$ on the target at $d-1$ when it exists. Induction gives $N(d)\le d$, and the images of distinct energy spaces are orthogonal. Thus $\|KP_E\|\le E$.

With $\lambda=2\cosh(t/2)$, the exact change of scale is
$$
 M_{t/2}^{-1}M_t
 =\lambda^D e^{(\cosh t-\lambda\cosh(t/2))K}
 =\lambda^D e^{-K}.                                                       \tag{8}
$$
Here $K\lambda^D=\lambda^D\lambda K$. For $t\le1$ the norm on $P_E$ is at most $(3e)^E$. Write $W_t=e^{-tH/2}W_{t/2}M_{t/2}^{-1}M_t$. Since $(3e)^2<e^5$,
$$
 \|(I-Q_R)W_tP_E\|^2\le (1+\epsilon_E(t/2)) e^{5E-tR}.                    \tag{9}
$$
For the parameters in Theorem 1 the bound is at most $(5/4)e^{-3}<1/4$. Subtracting the tail from the full Gram proves (1). For $v$ of energy $d$, take the input $M_t^{-1}v$. Its energy-$d$ component is $(\sinh t)^{-d}v$. Dropping the open damping can only increase the norm, proving (2). ∎

**A scalar certification criterion.** One may bypass (7). For any $n\ge1,\ 0<t\le1,\ n\tanh(t/2)<\eta$, evaluate the first bound in (6) at $t,t/2$ with this same $n$. If both bounds are $\le1/4$, (1) and (2) hold at the stated $E,R$. Here $F_n(v(q))$ is the alternating sum over the 16 subsets of the square's four sites. Insert the normalized $A$ hole at selected sites and fill the others, with sign $(-1)^{4-\#\mathrm{selected}}$. This follows by multilinearity and reflection of the real geometric insertion, and explains why this combination must be nonnegative. The empty term and $Z(b_n)$ are ordinary tori. Each can also be obtained by filling one normalized shrinking hole, by (4) and sewing on a fixed collar. Thus the criterion uses scalar functions determined by the open theory in a realization. It does not supply certified errors for evaluating those functions from a truncated list of boundary OPE coefficients.

## 5. What can be reconstructed

**Theorem 3.** Within the class of §1 the normalized boundary data determine at most one bulk and marked boundary up to equivalence. For a realization, up to bulk energy $E$ it suffices to use annuli and three-holed spheres with external open states of weight $\le R$ as in Theorem 1 to recover the spectrum, the disk couplings to these probes, and all bulk three-point coefficients among those bulk states. The assertion concerns the external states. The open-channel internal sums, modulus dependence and spectral resolution are exact. Couplings to additional boundary states can be read by permitting one additional probe at a time.

### Obtaining the functions

On a disk, the primary data specify the two- and three-point functions in unit open normalization. Descendants are fixed by stress-tensor contours. Sewing with the inverse two-point form and an open propagator then fixes bordered correlators. More explicitly, a connected orientable surface with physical boundary on each boundary component can be cut into disks along proper arcs ending on these boundaries. One can first join distinct components, then cut the handles, and subdivide the resulting disks into vertices with at most three open legs, counting marked inputs. Equivalently thicken a trivalent ribbon graph spine with external legs at the markings. Use positive long strips at the edges to get a domain of convergent open plumbing. Strip lengths give the real sewing parameters, with a boundary puncture counted as an external leg. Disks and the unmarked annulus have their direct formulas. For stable surfaces this plumbing describes a neighborhood of the nodal degeneration into three-point disks, as can also be seen by doubling the disks and taking the real smoothing parameters at the nodes. Continue equality of analytic functions on connected marked moduli, or use convergent open cuts at the target surface. Local-coordinate changes act by the known Virasoro representation and the common anomaly factors. These uses of analytic sewing are part of §1.

With unnormalized disk amplitudes each disk vertex supplies $g$, each inverse metric $g^{-1}$, giving $g^\chi$ for the surface before any chosen external normalization. The empty annulus is the open trace with no such factor. Reading it in closed evolution of length $\ell$ on circumference $2\pi$, and removing $e^{\ell c/12}$, its large-$\ell$ limit is $g^2$. Indeed its normalized closed expression before dividing by $g^2$ is $\langle A|e^{-\ell D}|A\rangle$. Heat damping and the unique vacuum give the limit. Positivity fixes $g$. This also fixes all disk and hole normalizations used above.

### Annular coefficients and ranks

Take the cap dual to the disk pairing $B$, with one open insertion, and its reflection. Contract the closed legs through a tube of length $\ell$ and twist $\theta$. Use the chart $C$ for the puncture on the cap and the corresponding radial coordinate at the boundary mark. After removing known scalar factors, including $g^2$ and the Casimir factor, the resulting matrix on $Q_R\mathcal V$ is
$$
 \mathcal A_R(\ell,\theta)=
 \sum_{d,j} e^{-\ell d+ij\theta} A_{d,j},\qquad
 A_{d,j}=Q_R B P_{d,j} B^* Q_R,                                         \tag{10}
$$
where $P_{d,j}$ is the simultaneous bulk projection. This notation for $B^*$ denotes the adjoint of each finite block. The cap coefficients themselves need no summability without collars. They are square summable after positive closed propagation for sufficiently long tubes by sewing the reflected cap. Hence (10) is absolutely convergent there, also off diagonal by Cauchy–Schwarz.

The coefficients are unique. At zero twist the trace is a positive exponential sum. For a nonzero remainder its smallest exponent is the limit of minus the logarithm divided by $\ell$. Multiply by the corresponding exponential and take the limit, using the twist dependence to get the finite spin Fourier series at that energy. Subtract and iterate. Absolute convergence at a fixed long length dominates these limits. No finite accumulation of levels is allowed. This is an exact determination argument, with no numerical separation promise.

By (2), every level through $E$ occurs and $\operatorname{rank} A_{d,j}=\dim P_{d,j}\mathcal H$ there. Every positive eigenvalue of that residue is at least $(\sinh t)^{-2d}/2$. These conclusions follow by applying (2) to the column map, then using the equality of nonzero squared singular values and nonzero Gram eigenvalues. A factor $X_{d,j}$ with $A_{d,j}=X_{d,j}X_{d,j}^*$ and full column rank gives all its columns up to a unitary basis choice. For example the range of $A_{d,j}$ with its standard Hilbert metric and the restriction of $A_{d,j}^{1/2}$ furnish such a factor. The mixed annulus with a new probe gives the missing row by multiplication with a right inverse of $X_{d,j}^*$.

For specificity the Virasoro decomposition can be chosen inductively. At energy $d$, construct the descendants of all already found lower primaries, with inner products from the two commuting Virasoro algebras, taking the quotient by nulls. Their disk columns are determined from the earlier primary columns. In the doubled Ward identity a disk with one bulk and one boundary insertion has three chiral legs. Moving negative stress modes to the other legs by contours and evaluating translation derivatives of the three-point function reduces to primary data. For a boundary descendant only its own primary family is needed, whose base weight is $\le R$. The contour argument uses reflection of the stress tensor only. Subtract these known orthonormal descendant outer products from $A_{d,j}$. The complement is primary since positive modes are adjoints of negative modes and lower energy. Its positive Gram factor gives exactly the remaining primary columns, including possible degeneracies. This avoids interpreting descendants at integer resonances as independent primaries. In the existence class the resulting bases are realized by unitary changes on primary multiplicity spaces, extended to descendants. Conjugations can also be transported through the disk pairing by reflecting its marked cap. Full column rank makes that transport unique.

### A necessary test using only functions of the open data

Suppose the scalar criterion in §4 passes and $R\ge(5E+3)/t$. Denote by $A^{\rm prim}_{d,j}$ the residues after the descendant subtractions just described. In addition to positivity the open probe space must satisfy the following joint spectral constraint.
$$
 \Xi=\sum_{d\le E,j}(\sinh t)^{2d}
 e^{-tH} A^{\rm prim}_{d,j} e^{-tH},\qquad
 \operatorname{spec}\Xi\subset\{0\}\cup[1/2,5/4],\qquad
 \operatorname{rank}\Xi=\sum_{d\le E,j}\operatorname{rank} A^{\rm prim}_{d,j}.
$$
Indeed $K$ kills the direct sum of primary spaces. If $Y$ is $Q_R W_t$ restricted to this sum then $\Xi=YY^*$ and (1) applies to $Y^*Y$. This tests the relative alignment of different residues, which separate positivity tests miss. There is also a count check independent of descendant subtractions. For every $d\le E$, the coefficient of $e^{-bd}$ in $e^{-bc/12} Z(b)$ must equal $\sum_j\operatorname{rank}A_{d,j}$, with absent coefficients read as zero. The torus function here can be obtained by the shrinking-hole prescription of §4. Failure of any of these tests rules out a realization in §1, conditional on exact evaluation of the indicated functions.

### Three closed legs

Attach three such caps by independent long twisted tubes to a sphere with three fixed puncture charts. The resulting bordered sphere is known by the open construction above. In a convention with cap vectors prepared as adjoints of rows, the coefficient at the three specified energies and spins is the sphere trilinear tensor evaluated on the three vectors $X_{d_i,j_i}^* u_i$ as $u_i$ run over the corresponding open probes. Orient twists consistently with the incoming states. This follows by expanding the three propagators. Positive collars make the central tensor Hilbert and the three damped vectors Hilbert, so absolute convergence follows by Cauchy–Schwarz on the triple index. Successive Fourier and exponential extractions are justified as in (10). Each $X^*$ is onto, with right inverse $X(X^*X)^{-1}$. Thus these evaluations determine the full tensor, in the same choices of basis as the annuli. In particular its primary components give the bulk OPE after the usual coordinate factors. The argument also determines the bilinear pairing by inserting the vacuum.

For two compact realizations one can use the smaller of their two positive $\kappa$'s at each energy. Equivalently, use all open rows and fix each primary basis once in increasing energy order. Equality of full column Grams then gives a consistent isometry on the algebraic finite-energy spaces, extending to a unitary. The disk and sphere data agree under it. Sewing now gives equality on arbitrary surfaces of the specified type. In particular there is no freedom to append an invisible sector within the hypotheses. This proves Theorem 3. ∎

## 6. Location and width of the boundary energy distribution

The quadratic scale has a sharper interpretation. Let $\mathcal Q_d=\ker K\cap\ker(D-d)$ be nonzero. This includes every Virasoro primary at $d$. We only need this single lowering operator to vanish. Restrict $W_t$ to $\mathcal Q_d$, writing $Y$ for the restriction and $G=Y^*Y$. Choose $n=\lceil d\rceil$, $t=\kappa/n$ for $d\ge1$. The following is an operator statement, uniform over a possibly growing multiplicity space. Write $\Phi$ for the standard normal distribution function.

**Theorem 4.** As $d\to\infty$ through those levels,
$$
 \sup_x\left\|G^{-1/2}Y^*
 {\bf1}\!\left\{\frac{2tH-2d}{\sqrt{2d}}\le x\right\}
 YG^{-1/2}-\Phi(x)I\right\|_{\rm op}
 =O(d^{-1/2}).                                                          \tag{11}
$$
In particular the window is centered at $d/t$ with width of order $\sqrt d/t$. A cutoff $o(d^2)$ retains a vanishing fraction of this weighted norm. This is a sharpness statement about (1) at the chosen scale, without a claim of optimality for algebraic rank alone.

**Proof.** Write $m=2d$, $G(z')$ for the compression of the continuation in §3 of $G_{z'}$ to $\mathcal Q_d$. Since $K$ vanishes there,
$$
 G(z')=(\sinh z')^m\, (B|_{\mathcal Q_d})^* e^{-2z'H} (B|_{\mathcal Q_d})
$$
as an analytic identity near $t$. The branch is real positive on the real axis. The open sum converges locally normally in the right half-plane by positive damping and Cauchy–Schwarz. On the disk of radius $t/2$ the continuation has norm at most $5/4$, while $G=G(t)\ge3I/4$. Cauchy's estimate or the Taylor series on that disk gives, for $|u|\le\sqrt m/4$ and $z'=t(1-iu/\sqrt m)$,
$$
 \|G^{-1/2}G(z')G^{-1/2}-I\|\le C |u|/\sqrt m .
$$
Consequently the operator characteristic function in (11) is
$$
 e^{-iu\sqrt m}\left(\frac{\sinh t}{\sinh z'}\right)^m
       G^{-1/2}G(z')G^{-1/2}.                                          \tag{12}
$$
For clarity, put $r=u/\sqrt m$ and $p(z)=\log(\sinh z/z)$, analytic near zero with $p'(z)=O(|z|)$. The logarithm of the scalar factor is
$$
 L=-iu\sqrt m-m\log(1-ir)+m[p(t)-p(t(1-ir))].
$$
The last term is bounded by $C m t^2|r|$ and $t\le 2\kappa/m$. Taylor expansion with geometric remainder for $|r|\le1/4$ gives
$$
 |L+u^2/2|\le C (|u|^3+|u|)/\sqrt m,\qquad
 \Re L\le -u^2/4+C .
$$
For the real-part bound use $\Re\log(1-ir)=\tfrac12\log(1+r^2)$. Integrating the exponential along the segment from $-u^2/2$ to $L$, (12) differs from $e^{-u^2/2}I$ by at most
$C e^{-u^2/4}(|u|+|u|^3)/\sqrt m$. All constants are independent of the dimension of $\mathcal Q_d$.

Evaluate on any unit vector. This gives a probability law with finite first moment, by damping at $t/2$. The [Berry–Esseen smoothing inequality, Appendix A.6](https://www.weizmann.ac.il/math/sarigo/sites/math.sarigo/files/uploads/transferoperatorcourse-bonn.pdf) bounds its Kolmogorov distance to the normal by a universal constant times the integral of the characteristic-function error divided by $|u|$ on $[-T,T]$, plus $1/T$ times the bounded normal density supremum. Take $T=\sqrt m/4$. The result is $O(m^{-1/2})$ uniformly on unit vectors, hence also in operator norm for the self-adjoint distribution functions. ∎

## 7. Exact example and comparison with existing results

A check at $c=2$ uses two free compact bosons with Neumann gluing and a self-dual first circle. In the [convention of equations (2.1)–(2.2)](https://arxiv.org/pdf/hep-th/0203213) of chiral weight $p^2/2$, the circle has $p_{L,R}=(m\pm w)/\sqrt2$ at that radius. Set $w=m$ to obtain a purely holomorphic vertex of weight $d=m^2>0$. The second circle may be a spectator. By doubling, chiral insertions are ordinary chiral fields in the open plane. Equivalently the computation below needs only the chiral two-point function and the Möbius action in its global module.

Use divided derivatives $|k\rangle=L_{-1}^k|0_d\rangle/k!$ with $|0_d\rangle$ a unit weight-$d$ primary. Their squared norms are $N_k=\binom{2d+k-1}{k}$ by the global commutators. For the coherent series $|z\rangle=\sum z^k|k\rangle$, a Möbius map $f$ sends it to $f'(z)^d |f(z)\rangle$. Ignoring a common phase, the row $k$ generating functions for $B$ and $W_t$ in the divided bases are respectively
$$
 2^d(1+z)^{-2d}C(z)^k,\qquad
 (1-s^2)^d(1-sz)^{-2d}\left(\frac{s-z}{1-sz}\right)^k .                  \tag{13}
$$
The second map is a disk automorphism and preserves the kernel $(1-\bar z z')^{-2d}$ with the indicated derivative factors. Thus the uncut Gram is the identity in orthonormal bases. On the primary the output energy is $d+k$ with probability
$$
 \binom{2d+k-1}{k}(1-s^2)^{2d}s^{2k}.
$$
This exhibits the quadratic scale along an actual unbounded sequence. The verifier checks finite compressions of (13), including off-diagonal descendant overlaps, and probabilities by exact binomial tails. The general proof does not use free-field asymptotics.

**Scope relative to prior work.** The nondegeneracy idea for disk pairings is already explicit in [§2 of arXiv 0707.0388](https://arxiv.org/pdf/0707.0388). [arXiv 2112.01563](https://arxiv.org/abs/2112.01563) studies recovery of amplitudes by shrinking holes and open-channel evaluation of perforated surfaces. [arXiv 2506.19817](https://arxiv.org/abs/2506.19817) and [§3.8 of the source](https://arxiv.org/pdf/2611.06907) describe the reconstruction program. [arXiv 2612.41365](https://arxiv.org/abs/2612.41365) studies numerical reconstruction by truncated sewing. [JHEP 08 (2022) 156](https://doi.org/10.1007/JHEP08(2022)156) concerns asymptotic averages of primary OPE data. The contribution here is the two-cut norm bound, its uniform finite-energy consequence for the full disk matrix, and the resulting individual-state distribution theorem including open descendants. The estimates are independent of level spacings. They do not guarantee stability of extracting exponentials from noisy annulus values.

The source also discusses the point/ZZ example and a noncompact Liouville bulk. The present argument requires a normalizable closed vacuum, finite thermal traces and positive-collar sewing. It neither rules out noncompact completions nor proves that boundary four-point crossing implies the analytic hypotheses. Even in the compact case a construction from the seed alone, including positivity and higher-genus consistency, remains open.
