# Compensation by spins outside the resonating hexagons

**PC-16190 / PC-016190 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. What is being tested

Use $J=1$ and count every bond once. Write $R$ for the hard rings and $M$ for the 32-site pattern. The [comparison in Figs. 4, 8 and 9 of the source paper](https://arxiv.org/pdf/2509.13746v3) reports a splitting below $10^{-4}$ per site on 864 spins within generalized projected RVB. My question is how much of this competition one can explain using local quantum mechanics, without a projected-fermion approximation.

I obtain three results.

1. **A competition on the scale of the binding energies.** For two explicit decouplings of the same nearest-neighbor Hamiltonian, exact optimization inside every motif favors $R$ by $0.01707219$ per site. The extra second-order response of $M$ recovers $0.01445520$. The extra third-order response contributes another $0.00363591$, which reverses the sign of the truncated comparison. The key terms couple the resonating part of $M$ to the quarter of the sites outside it. They account for 95.22% of its gain through cubic order at unit argument.
2. **A full-coupling necessity test.** At fixed ranges of *other* bond means, separable states on the indicated up-tetrahedron contacts are bounded above the reported energy scale by several thousandths per spin. This holds for arbitrary mixed states. The bounds show which contacts must carry quantum correlations if another calculation reproduces the same energies and bond patterns.
3. **A separate, delayed splitting.** In the $M$ expansion the free tetrahedral singlets are unsplit through order five. A particular three-doublet interaction first appears at order six. I bound its coefficient and distinguish its much smaller scale from the $M$ versus $R$ comparison.

Only result 2 bounds observables of arbitrary states directly at the isotropic point. Results 1 and 3 are theorems about Taylor coefficients. In particular the two reference Hamiltonians differ. At unit coupling both paths give the same operator, whose absolute ground energy is of course unique as a number. To speak of two optimized energies still requires a prescription for retaining the two orders, such as separate constraints or an analysis of ordered branches.

### Relation to prior work

The flippable supertetrahedron, its residual tetrahedra and a discussion of longer dimer loops already occur in [the quantum dimer study, Secs. V–VII](https://arxiv.org/pdf/cond-mat/0508504). The [isolated truncated tetrahedron](https://arxiv.org/abs/cond-mat/9206011) was studied much earlier. The [hard-ring construction](https://arxiv.org/pdf/2210.07235) uses the frustrated coupling of two spin pairs, a variational dressing and a numerical linked-cluster calculation. The [XXZ study](https://arxiv.org/abs/2612.15644) develops evidence for hexagonal order. The [published comparison](https://doi.org/10.1103/dsr3-sjt6) already discusses inversion breaking and second-neighbor exchange.

Here the comparison uses the physical spin Hilbert spaces of both sets of motifs, the full spectra accessed by the connector spins, and one common rule for turning on all missing bonds. Expansion order counts powers of these bonds, distinct from the number of clusters or powers of a trial-state parameter. The contributions claimed here are the matched response calculation, the conditional contact bounds and the order-six coefficient for the specified decoupling. None relies on a conjecture about optimal dimer counting or on published numerical diagonalizations.

## 2. The two partitions

Let $e_0=0$ and $e_1,e_2,e_3$ be the three primitive coordinate vectors. Spin $(x,i)$ lies on down tetrahedron $D_x$ and up tetrahedron $U_{x+e_i}$. Make each tetrahedron a complete graph. Use periodic $x\in(\mathbb Z/L)^3$, $N=4L^3$, with $6\mid L$ for the comparison. The ring associated with $z$ and a three-element face $F\subset\{0,1,2,3\}$ has sites

$$
   (z-e_i-e_j,j),\qquad i,j\in F,\quad i\ne j .
$$

Swapping $i,j$ gives a down bond. Holding $i$ fixed gives an up bond. They alternate around the ring.

**R.** Use any exact cover by these rings with the periods of Fig. 9a, namely $2e_1,3e_2,2(e_3-e_2)$. The verifier generates all such covers. The cell coordinate is $(x_1\bmod2,(x_2+x_3)\bmod3,x_3\bmod2)$. There are 48 spin labels and 48 ring candidates in the quotient. Branch on every admissible ring covering the first free spin. This gives 12 labeled covers, without quotienting by symmetries. Every tetrahedron contains a pair from each of two rings. The four cross bonds sum to the dot product of their pair spins.

**M.** Call a coordinate special if its three parities coincide. At each special $z$ take all four faces together. This gives a 12-site truncated tetrahedron $T_z$ with sites labeled by ordered pairs $ij$, $i\ne j$. The edges are the six bridges $ij,ji$ and the twelve edges of the four triangles of fixed $i$. Each active spin belongs to two hexagons. At each special $q$ also take $Q_q=D_q$ as a separate complete tetrahedron. Each nonspecial $x$ has, for each $j$, exactly one $i\ne j$ with $x+e_i+e_j$ special. Indeed the three choices give the three nonzero classes modulo the subgroup $\{000,111\}$ of the parity cube. This proves disjointness and coverage. There are two $T$ and two $Q$ per 32 sites. A choice of strong opposite bonds on each $Q$ can distinguish its two parity classes. No such choice is imposed on the unperturbed singlet spaces.

The six bridges of a $T$ are the blue bonds of Fig. 4 and its triangles are cyan. A nonspecial down tetrahedron joins two bridges on different $T$'s by four gray bonds. On an up tetrahedron the remaining spin next to triangle $i$ belongs to $Q_{z-2e_i}$ and couples to the triangle by the three pink bonds. The black dimers and the remaining gray bonds lie inside $Q$. These identifications use the two principal levels of order and the illustrated bond classes. They impose no form on the many-spin amplitudes.

Write $H_X(\lambda)=H_{0X}+\lambda V_X$ for $X=R,M$. Keep all internal edges of each motif in $H_{0X}$. Thus $V_X$ is a sum of contacts $V_l=A_l\cdot B_l$, where each vector is the total spin on one side of a contact.

| Contact | Spins on each side | Number divided by $N$ | Tetrahedra |
|---|---|---:|---|
| $RR$ | pair, pair | $1/2$ | half up, half down |
| $TT$ | bridge, bridge | $3/16$ | down |
| $TQ$ | triangle, single | $1/4$ | up |

In particular the $Q$ tetrahedra have six internal bonds apiece. The inter-motif graph is simple and triangle-free. For $M$, a $TT$ step changes $z$ by $e_k+e_l-e_i-e_j$ for four different indices, switching the common parity. A $TQ$ step preserves it. The six $TT$ steps are distinct. The four $T$ neighbors of a given $Q$ have the same parity and distinct positions. There are no $QQ$ steps. For $R$, the verifier checks every template on $L=6$. Any larger allowed torus covers this labeled graph locally. In detail the six ring contacts project bijectively at each lifted ring because they occur on its six distinct edges. Parallel edges or a triangle upstairs would give parallel incidences or a closed three-step walk downstairs. The same local argument applies to the infinite periodic tiling.

## 3. Full-coupling test using bond means

This section stands independently of perturbation theory. All bond variables below are **minus** the mean $\langle{\bf S}_i\cdot{\bf S}_j\rangle$ on a class. Read the following centers from [Fig. 4](https://arxiv.org/html/2509.13746v3/pyro-44.png) and [Fig. 9b](https://arxiv.org/html/2509.13746v3/hard-hexagon.png). They serve as inputs to a sensitivity test. The boxes of half-width $0.001$ used below are stipulated tolerances, with no statistical interpretation.

| Pattern | Down strong | Up internal | Gray | Pink |
|---|---|---|---|---|
| $R$ | $d=.5039$ | $u=.3834$ | $g=.0095$ | $p=.0318$ |
| $M$ | $b=.5825$ on bridges, $k=.6179$ on $Q$ dimers | $c=.1443$ | $g=.0003$ | $p=.1076$ |

For $M$ the gray mean combines the four weak bonds of each down tetrahedron, including those inside $Q$. Direct counting gives

$$
 e_R=-(d+u)/2-g-p,\qquad
 e_M=-(3b+k)/8-3c/4-g-3p/4 .
$$

The centers give $-.48495$ and $-.48490$. Even rounding each bond mean by $0.00005$ permits $0.00015$ changes per energy. The sign of this subtraction has no evidentiary value.

### 3.1. Hard rings

Consider one ring with alternating sums of three down and three up bonds $D,U$, and $A$ the spin of one up pair. For **every** ring density matrix,

$$
 \langle K\rangle\ \ge\ -2.952+\tfrac43\,|\langle A\rangle|^2,
 \qquad K=1.1D+U . \tag{1}
$$

Here and below all terminating decimal constants in inequalities are exact rationals. The field coefficient and the weighting in (1) are witness choices. Rotate the state so $m=\langle A^z\rangle=|\langle A\rangle|\in[0,1]$. For $t=j/64$, $0\le j\le64$, the verifier proves positive definiteness of

$$
 K+2.952\,I+\tfrac43[(t^2-1/(4\cdot64^2))I-2t A^z]
$$

in all seven magnetization sectors by rational elimination. Taking the closest $t$ gives (1) since $2tm-t^2=m^2-(m-t)^2$. Two-site rotations give the same result for the other up pairs.

Suppose the reduced state on the two entire rings at each up contact is separable across the rings. For each product component, $-\langle A\cdot B\rangle\le (|\langle A\rangle|^2+|\langle B\rangle|^2)/2$. Apply (1) before mixing. Each ring occurs three times among the contact endpoints. Hence

$$
 4p\le C_R=\tfrac34[2.952-3(1.1d+u)] .
$$

Only these pairwise reduced states have been constrained. Arbitrary correlations elsewhere are allowed.

### 3.2. Overlapping hexagons

For one up contact let $s$ denote its single $Q$ spin, $s'$ its strong partner in $Q$, $P_s=1/4-s\cdot s'$ the dimer singlet projector, and $L$ the triangle spin. Assume separability of the two spins versus the three spins in this five-spin marginal. No independence among different contacts is needed. Resolve the triangle into $\ell=1/2,3/2$ by local projection. It preserves the observables in the bound after averaging and preserves separability. In a product component of fixed $\ell$,

$$
 -\langle s\cdot L\rangle+a\langle P_s\rangle
 \le \ell|\langle s\rangle|+a\langle P_s\rangle
 \le (a+\sqrt{a^2+\ell^2})/2 .
$$

The last quantity is the top eigenvalue of $aP_s+\ell s^z$ by the two-dimensional opposite-spin block and the two aligned states. At $a=.8$ the bounds are at most $.872,1.25$ respectively. The mean spin-$3/2$ weight is $(\langle L^2\rangle-3/4)/3=1/2-2c$ after averaging. Each strong $Q$ dimer appears twice. Consequently

$$
 3p\le C_M=.872+.378(1/2-2c)-.8(1/4+k) .
$$

This detects the quantum role of the nominally unused sites from local bond data alone.

### 3.3. Energy and contact consequences

Eliminate the pink mean entirely from the energy lower bounds by replacing $p$ by $C_R/4$ or $C_M/3$. The resulting affine lower bounds attain minima on corners of a box. The energy floors below therefore use **no pink data**.

| Separability assumption | Other means fixed at centers | Other means within $.001$ |
|---|---:|---:|
| All indicated $RR$ up contacts | $-.479199375$ | $-.480380625$ |
| All indicated $TQ$ contacts | $-.468597300$ | $-.470608300$ |

For example any state at or below $-.4847$ in the respective box violates the corresponding separability condition. These constrained energy bounds leave the gain from any particular gate or optimizer undetermined.

One can also count contacts. Subtract the local right side from the left side of each contact inequality before averaging. The excess is at most 2 for $R$ by $A\cdot B\ge-2$ and (1). For $M$ it is at most $.8$ since $-s\cdot L\le .75+.5P_{3/2}$, $P_s\le1$ and the offset is $.872+.378P_{3/2}$. Separable contacts have nonpositive excess. At the centers the mean excesses are $.0230025$ and $.0652108$. Even allowing **all** means including pink to vary by $.001$, the fraction of entangled up contacts exceeds $.0071$ and $.0758$ respectively. These conservative bounds allow spatial inhomogeneity.

## 4. What the inter-motif bonds buy

### 4.1. Exact weak-coupling comparison

Let $P$ project on the product of the motif ground spaces, $E_0$ be the unperturbed ground energy, and $G=(1-P)(H_0-E_0)^{-1}(1-P)$ with the inverse on the complement. The six-spin $R$ and 12-spin $T$ have unique singlet grounds by the certificates in Sec. 6. Each $Q$ has energy $(S(S+1)-3)/2$, hence two ground singlets and triplet gap one. No vector spin connects singlets, so $PVP=0$. In particular, the bare values below are also the minima over products of arbitrary motif singlets for the physical Hamiltonian. Any state supported on the tensor product of the local singlet spaces has zero external mean.

On any fixed compatible finite torus, the low eigenvalues divided by $N$ have common coefficients

$$
  e_X(\lambda)=b_X-\chi_X\lambda^2+c_X\lambda^3+O_L(\lambda^4).
$$

To see this, eliminate the orthogonal complement of $P$ in the eigenvalue equation near $E_0$. The first terms beyond $E_0P$ are $-\lambda^2PVGVP+\lambda^3PVGVGVP$. Energy dependence first feeds back at order four since the shift is $O_L(\lambda^2)$. The complement has a positive unperturbed gap, so this inverse expansion is valid for sufficiently small $\lambda$ at each fixed size.

A contact visited just once at a motif with no other incident visits leaves a triplet there. The resolvents preserve each motif's spin and energy, hence such a term vanishes. Simplicity and absence of triangles leave only one repeated contact through third order. On $Q$ only a single physical spin occurs in that contact. Every sequence of operators on that spin interspersed with total-spin projections acts as a scalar after projection to the singlet space. Indeed the other three spins must have total spin $1/2$ at the start. All operators are identity on the copy index of this spin $1/2$, which labels the two ground singlets. Thus there is no choice of $Q$ wave function in this calculation.

For each contact let $x_l=V_l|\Phi\rangle$ with $|\Phi\rangle$ any normalized product ground vector, and $r_l=Gx_l$. The table lists sums per site of $\|x_l\|^2,\langle x_l,r_l\rangle,\|r_l\|^2,\langle r_l,V_lr_l\rangle$ respectively, rounded here. The squared correction measures the squared first-order wave function correction per site. The last column is signed.

| Contacts | Variance | $\chi$ | Squared correction | $c$ |
|---|---:|---:|---:|---:|
| $RR$ | .053343899 | .016211901 | .004945155 | −.002463583 |
| $TT$ | .006773682 | .001571631 | .000374895 | −.000185342 |
| $TQ$ | .072233067 | .029095470 | .011846681 | −.005914148 |
| $M$ total | .079006748 | .030667102 | .012221575 | −.006099490 |

The distinction already appears in the matrix elements. Singlet isotropy gives $\|x_l\|^2=\langle A^2\rangle\langle B^2\rangle/3$. The bridge total spin is strongly suppressed, whereas a triangle has at least spin $1/2$ and couples to a single spin whose squared length is exactly $3/4$. The $Q$ partner costs exactly one unit to excite. By contrast the $RR$ process needs two pair-spin excitations, and $TT$ suffers strong suppression on both ends. Including energy denominators accentuates the difference between $TQ$ and $TT$.

With $E_R,E_T$ the isolated ground energies, $b_R=E_R/6$ and $b_M=(E_T-3/2)/16$. The table evaluates **polynomials** at one. The displayed digits summarize the enclosing intervals in the transcript.

| Quantity | Bare | Through second order | Through third order |
|---|---:|---:|---:|
| $M-R$ per spin | +.017072191 | +.002616991 | −.001018916 |

More specifically, $b_R=-.467129273$ and $b_M=-.450057082$ to the shown precision. The two cubic values are $-.485804757$ and $-.486823673$. The $TQ$ share $(\chi_{TQ}-c_{TQ})/(\chi_M-c_M)$ lies between $.952212779$ and $.952212781$. The difference of the two gains is almost as large as the entire isolated-motif penalty. Counting hexagons alone would miss where this compensation occurs.

### 4.2. An observable check and its limitation

The negative derivative of the cubic polynomial at one is $W^{[3]}=2\chi-3c$. The derivative has a direct interpretation near zero by the eigenvalue derivative formula, as the Taylor approximation to $-\langle V\rangle/N$ through **quadratic** order in $\lambda$. It is useful to compare this with the external bond sum at the figure centers. For this illustration alone set all gray means in $M$ equal to the displayed gray value.

| Per site | $R$ | $M$ |
|---|---:|---:|
| External gain polynomial $W^{[3]}$ | .03981455 | .07963267 |
| External gain at centers | .04130000 | .08092500 |
| Internal energy cost at centers above $b_X$ | .02347927 | .04608208 |
| Net gain at centers | .01782073 | .03484292 |

The two external sums at the centers are $g+p$ and $3(g+p)/4$. The interior costs are $-(d+u)/2-b_R$ and $-(3b+k)/8-3c/4-g/4-b_M$. For any state its energy is exactly the isolated minimum plus the internal cost minus the external gain. Thus the larger response also comes with a larger cost. The local calculation independently reproduces the approximate doubling of the external sum. The near factor two in the polynomials is numerical, with $W_M^{[3]}-2W_R^{[3]}$ between $.0000035$ and $.0000037$.

There is an informative failure at finer resolution. The $TT$ polynomial alone predicts an external gain of about $.00370$ versus $.000225$ from the uniform gray center. The $TQ$ polynomial gives about $.07593$ versus $.08070$. The two errors partially cancel. Neither the polynomial nor the figure precision resolves a splitting of $10^{-4}$. No extrapolation error is inferred from the agreement in the sums.

## 5. What selects the residual tetrahedral singlets?

This section concerns only the $M$ path. Take $L$ a multiple of 12 to avoid short winding loops in the rescaled lattice. Equivalently the local coefficients below can be defined on the infinite graph. Each $Q$ ground space has dimension two. Use the normalized trace to split operators on each doublet into identity and traceless parts.

### 5.1. Onset of splitting

The effective operator from complement elimination is scalar on the product of the doublets through order five. At order six it has a nonzero component traceless on each of three $Q$'s. Here is a support argument that also deals with the energy dependence of the elimination.

Expand the complement resolvent at a scalar spectral parameter near $E_0$, inserting local spectral projections. In a word with $n$ contacts, any $Q$ supporting a traceless factor must be addressed on at least two different legs by the copy-index argument of Sec. 4. Its four neighbors are distinct $T$'s. Two $Q$'s have at most one common $T$ since all nonzero directed differences $2(e_i-e_j)$ are distinct. Thus two nontrivial $Q$'s require at least four $TQ$ contacts and at least three distinct $T$'s. Each visited $T$ requires at least two incidences.

* With at most five $TQ$ contacts and no $TT$ this incidence count fails.
* With four $TQ$ and one $TT$, both nontrivial $Q$'s must share one $T$, with two other $T$'s each needing a further incidence. Those two have the same common parity. A $TT$ step switches it.

The remaining possible one-doublet traceless part vanishes after summation by the full tetrahedral permutation symmetry at that $Q$. Specifically for a permutation $\pi$, the unimodular transformation $e_i\mapsto e_{\pi i}-e_{\pi0}$ about the chosen down center, accompanied by $i\mapsto\pi i$, permutes the lattice and preserves the partitions. On $T$ coordinates there is the additional shift $2e_{\pi0}$ when that center is the origin. The special parity subgroup is preserved. Tracing out the other doublets leaves an invariant operator. On the singlet doublet the transpositions have the three different paired-singlet lines as their negative eigenspaces, and these lines have mutual absolute overlaps $1/2$. An operator commuting with the transpositions must be scalar. This reasoning holds as a function of the scalar spectral parameter, so substituting the lower-order energy shifts cannot create traceless terms at order six from lower orders.

### 5.2. A definite sixth-order contribution

Three nontrivial $Q$ factors at order six require two distinct legs on each and no $TT$. There are exactly three distinct $T$'s, each visited twice, since fewer would give a four-cycle. The graph must be a simple alternating $Q,T$ hexagon. A triple fixes at most one such loop by uniqueness of shared neighbors. The $TQ$ graph has two parity components, each a diamond graph with steps $2e_i$ from $Q$ to $T$. There are $N/4$ such unoriented hexagons. For instance each $Q$ lies on 12, from six unordered choices of its legs and two choices of the third direction. This count is also checked on $L=12$.

On each visited $Q$ write $B_{ij}=P_Q\,s_i\cdot s_j\,P_Q$ for its two legs and $\bar B_{ij}=B_{ij}+I/4$. The eigenvalues of $B$ are $-3/4,1/4$. The part of the sixth-order operator traceless on exactly three doublets is

$$
 K_6\sum_{\text{diamond hexagons}}\ \bigotimes_{Q\text{ on loop}}\bar B_{i_Q j_Q},
 \qquad .0006292<K_6<.0006952 . \tag{2}
$$

In particular its norm divided by $N$ is less than $.00002173$ by the triangle inequality. Each loop contributes to a different support, so the operator is nonzero. This establishes a splitting at order six without identifying the complete order-six Hamiltonian. Terms supported on two doublets are outside (2).

To prove the coefficient, let $L_i$ be the spin on triangle $i$ of $T$, $|0\rangle$ its ground state, and $\Pi_\delta$ the projection at excitation energy $\delta$. Set $w_\delta=\|\Pi_\delta L_i^z|0\rangle\|^2$. Symmetry under permutations of the four triangles and $\sum_i L_i|0\rangle=0$ give, for distinct triangles,

$$
 \langle0|L_i^\alpha\Pi_\delta L_j^\beta|0\rangle
   =-\delta_{\alpha\beta}w_\delta/3 .
$$

On a $Q$ the corresponding contraction is $\delta_{\alpha\beta}B_{ij}/3$ with gap one, by singlet isotropy. In each ordering a motif is in a triplet between its two visits and must return to its ground space on its last visit. No proper nonempty subset of the edges has zero boundary. There are five negative resolvents and three negative triangle factors. Summing the common spin component gives $3/3^6=1/243$ with positive sign. Thus if the six vertices have alternating gaps $1,\delta_1,1,\delta_2,1,\delta_3$, define

$$
 F(\delta_1,\delta_2,\delta_3)=
 \sum_{\sigma\in S_6}\prod_{r=1}^5
 \left(\sum_{v\in\partial \{\sigma_1,\ldots,\sigma_r\}}d_v\right)^{-1},
$$

where $\sigma$ orders edges, $d_v$ is the gap at vertex $v$, and the boundary contains the odd-degree vertices. Then $K_6=\sum_{\delta_1,\delta_2,\delta_3} w_{\delta_1}w_{\delta_2}w_{\delta_3} F/243$. There is no factorial since the resolvent expansion sums ordered words.

### 5.3. Enclosing the 720-order sum

Write $W=\sum w_\delta$, $a=\sum\delta w_\delta$, $h=\sum w_\delta/\delta$. The verifier encloses these by calculating a norm, a first moment and an inverse moment on one 12-spin cluster. With $f(m,t)=m^3F(t,t,t)/243$ one has

$$
 f(W,a/W)\le K_6\le f(\sqrt{ah},\sqrt{a/h}).
$$

The lower bound follows by Jensen since a product of reciprocal positive affine forms is log-convex and hence convex. For the upper bound assign a time to each of the six edges, fix one time at zero and integrate the product of $\exp(-d_v|t_{v-1}-t_v|)$ at the vertices over the other five times. Ordering the times and integrating over successive gaps gives exactly $F$, with unit Jacobian in every ordering. By convolution and Fourier inversion the weighted expression for $K_6$ becomes

$$
 \frac1{243}\int_{\mathbb R}
 \left[\frac{2}{1+\omega^2}
       \sum_\delta \frac{2\delta w_\delta}{\delta^2+\omega^2}\right]^3
 \frac{d\omega}{2\pi}.
$$

The functions are integrable with integrable transforms. By concavity of $x/(x+\omega^2)$ under the weights $w_\delta/(\delta h)$ with $x=\delta^2$, the sum is bounded above by $2ah/(a+h\omega^2)$. This is the transform of a single mass $\sqrt{ah}$ at gap $\sqrt{a/h}$. Inserting the outward-rounded arguments $(.38524,1.5196)$ and $(.39208,1.4930)$ on the two sides gives (2) by rational summation, since $f$ increases in mass and decreases in gap.

The doublet selection scale is logically separate from the binding at orders two and three. It does not bound the total sixth-order correction or the splitting between the two proposed crystals.

## 6. How to audit the exact computation

The only numerical certificates are generated inside [verify_all.py](verify_all.py). The program uses Python integer arithmetic and rational fractions. The written spin and graph arguments specify what the finite calculations certify. In particular the code does not fit spectra to published data.

### 6.1. Spectral isolation

For a motif let $D=4H_{\rm motif}=\sum(2\,{\rm swap}-I)$. On a computational basis vector an antiparallel bond contributes a flipped vector with weight 2 and diagonal $-1$, a parallel bond contributes diagonal $+1$. All total spins are integral, hence every multiplet has an $m=0$ representative. The dimensions there are 20 and 924 for $R,T$. The check counts eigenvalues of $D$ below $-9,-21$ respectively, obtaining one in each case and no equality.

For speed on $T$ use the commuting involutions from simultaneous bitwise XOR of the two labels $ij$ by 1 or 2, and global spin reversal. These are actual symmetries of $D$. On each orbit, summing signed translates of a representative over the order-eight group gives one vector per character when nonzero. Orthogonality and the dimension check establish completeness. The matrix in each basis is the quadratic form of $D$ minus the threshold times the Gram form. Fraction-free symmetric elimination stores successive leading minors as pivots. With no zero leading minor the sign changes from the initial 1 count the negative directions by congruence. Each division is checked for zero remainder. The same elimination checks (1).

To generate a candidate use a polynomial filter on alternating ring singlets or the six bridge singlets, round the vector, then apply $\prod_{j=1}^{n/2}(4S_{\rm tot}^2-4j(j+1))$ to remove nonsinglets. Its quality is tested independently of the filter. For the resulting normalized vector $v$, the raising operator kills it exactly, the Rayleigh value $\beta$ lies more than one below the threshold and $\|(D-\beta)v\|<10^{-27}$. There is an eigenvalue within that residual by the spectral theorem. It is the only one below threshold, and the norm outside its eigenspace is below $10^{-27}$. Up to phase the ground-vector error is below $2\cdot10^{-27}$. This proves the asserted local uniqueness and singlet assignment. The implementation retains integer vectors and divides by their squared norms in contractions.

### 6.2. Resolvent polynomials

For identical partners use $s=D_1+D_2$, $b=2\beta$. For $TQ$ use $s=D_T$, $b=\beta_T-4$ since $Q$ costs one. For the inverse moment use $s=D_T$, $b=\beta_T$. In each case the required inverse is $4/(s-b)$ up to the certified local eigenvalue errors. All sources are spin one on each touched motif. The interval $[l,u]$ for $s$ adds the relevant thresholds and upper bounds (one per bond for $D$), omitting $Q$ when it is already absorbed into $b$. Thus $|s|\le 42$ and $s-b>1$.

For degree $d$, construct the polynomial

$$
 q(s)=2[128(u-l)]^d T_d((2s-u-l)/(u-l))
$$

by the Chebyshev recurrence. Take $p_d=0$ and $p_j=\lfloor b p_{j+1}\rfloor-q_{j+1}$ down to $j=0$. With $D_* =q_0-bp_0$ this gives

$$
 \left|1-\frac{(s-b)p(s)}{D_*}\right|
 \le \frac{2[128(u-l)]^d+64^d}{|D_*|} .
$$

Indeed the constant coefficient cancels exactly, the rounding errors in the other coefficients are at most one each, and $|T_d|\le1$ on the rescaled interval. This is an operator norm bound by spectral calculus. The code checks the right side below $10^{-16}$ for the pairs and $10^{-17}$ for the single inverse moment.

Here are conservative error allowances. For a physical contact $\|V_l\|\le 2$ by spin addition. The product-ground vector error is below $4\cdot10^{-27}$, hence the source error below $8\cdot10^{-27}$. Both exact and approximate vectors stay in the triplet sectors after one application. The exact inverse has norm below 4 there, and replacing the shift in $4/(s-b)$ costs less than $8\cdot10^{-27}$. Including the polynomial error, the error of $r_l$ is below $10^{-15}$ and both norms are below 9. The errors of the variance, susceptibility, squared correction and cubic term are each below $10^{-13}$ per contact, by the triangle inequality, e.g. the cubic error is below $2(9+9)10^{-15}$. For the single-triangle moments use $\|L_i^z\|\le3/2$, $\|H_T-E_T\|<11$ and the same inverse bound. The same $10^{-13}$ allowance suffices. Summing uses only the displayed densities. The denominator in the $TQ$ gain fraction exceeds $.036$, so the $10^{-10}$ radius printed for that fraction also suffices. Final decimal interval endpoints are rounded outwards.

### 6.3. Spin reduction of the pair calculation

For one end of a contact define the zero-component vectors $X_i=D^i(2A^z)v$. The three Cartesian components produced by the same rule transform as a vector and have Gram matrix $\delta_{\alpha\beta}G_{ij}$, where $G_{ij}=\langle X_i,X_j\rangle$. A vector operator $A$ between two such spin-one copies acts on their vector indices by the spin-one generators times one reduced matrix element. This follows also because the only invariant rank-three tensor in three vector indices is proportional to $\epsilon_{\alpha\beta\gamma}$. To find the reduced element take the $+1,+1$ matrix element of $A^z$. It equals $W_{ij}/4$, with

$$
 W_{ij}=\langle S_{\rm tot}^+X_i,\,2A^z S_{\rm tot}^+X_j\rangle .
$$

The raising factor is $\sqrt2$ for each spin-one zero component. This formula requires no orthonormality of the copies. At a $Q$ end the vector $2s^z v_Q$ has norm one and its normalized raised partner has the marked spin up, so $G'=1,W'=2$.

Let primes indicate the other end. With normalized ground vectors the uncorrected source is $1/4$ times the sum of the three paired Cartesian components at indices $0,0$. In the corrected vector the $4$ from the inverse cancels this $1/4$. The coefficients of the resulting paired sum are $C_{ij}/D_*$, where $C_{ij}=\binom{i+j}i p_{i+j}$ by the binomial theorem, zero outside the polynomial. For $TQ$ this becomes the column $C_i=p_i$. Thus

$$
\begin{aligned}
 \|x\|^2 &= 3G_{00}G'_{00}/16,\\
 \langle x,r\rangle &\simeq 3\sum_{ij} C_{ij}G_{0i}G'_{0j}/(4D_*),\\
 \|r\|^2 &\simeq 3\,{\rm tr}(C G' C^t G)/D_*^2,\\
 \langle r,V_l r\rangle &\simeq -6\,{\rm tr}(C W' C^t W)/(16D_*^2).
\end{aligned}
$$

Here the first identity holds for the supplied vectors and the last three use the polynomial inverse. The factor $-6$ is the norm squared 3 of the paired Cartesian sum times the eigenvalue $-2$ of the dot product of two spin-one generators in their singlet. Independent of this reduction, the verifier applies the four cross bonds explicitly to the 12-spin ring pair, evaluates the inverse polynomial on the full pair, and demands identical rational results for all four entries.

## 7. Open boundary

The response coefficients and conditional energy floors isolate a concrete mechanism for competition. The sites outside the overlapping rings provide a large singlet-to-triplet response, and local separability there is inconsistent with simultaneously keeping the other reported correlations and the low energy. The hard-ring state also requires inter-ring entanglement on the stated data. This rules out an explanation in terms of independent resonating units alone.

There is no volume-uniform continuation estimate here up to $\lambda=1$, no control of competing branch changes, and no comparison of fully reoptimized wave functions beyond projected RVB. The weak-coupling data neither prove that either ordered branch survives nor fix its unit-coupling error. Even the sign change of successive truncations cautions against assigning a winner. A discriminating test would keep both orders on the same compatible tori while relaxing the ansatz and separately record the bridge–bridge, triangle–single and ring–ring energies, the motif costs and the total energy. Whether the sub-$10^{-4}$ tie itself persists is open.
