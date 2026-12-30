# A resolved first band of particle–hole excitations in the dilute Fermi gas

**PC-1340 (PC-001340) · Proposed Full Solution**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

The answer to the existence question on the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001340/) is affirmative in the following joint limit. The window ends before the two-pair threshold. We will get an error smaller even than the elementary interaction splitting inside the first band.

Take any fixed, nonzero, nonnegative radial compactly supported $V\in L^2(\mathbb R^3)$, periodized in the box. Use fixed length units, for instance the scattering length $a$ of $V$, and the corresponding inverse-square energy units. Write

$$
 B_R=\{k\in\mathbb Z^3: |k|^2\le R^2\},\quad
 n=|B_R|,\quad N=2n,\qquad
 L=R^{47/8},\quad g=L^{-1},\quad u=(2\pi/L)^2,\quad
 c=\frac{8\pi a}{4\pi^2}g .
$$

Let $R$ run through positive integers. Thus $N\asymp R^3$ and $\rho a^3\asymp R^{-117/8}$. Use the full antisymmetric $N$-body space with two spin states. We give the fixed $N_\uparrow=N_\downarrow=n$ version as well. Define

$$
 I_q=\{(p,h): |h|^2=R^2,\ |p|^2=R^2+1,\ p-h=q\},
 \qquad d_q=|I_q|.
$$

**Theorem.** For all sufficiently large $R$ the ground state is simple. In $0<E_j-E_0\le 3u/2$, the complete ordered list of gaps divided by $u$, with multiplicity, is the ordered union of the following lists up to a uniform error $O(gR^{-3/8})$ per entry. Include every $q$ with $d_q>0$.

| Predicted gap in units of $u$ | Full spin multiplicity per $q$ | Balanced sector multiplicity per $q$ |
|---|---:|---:|
| $1-cd_q$ | 3 | 1 |
| $1$ | $4(d_q-1)$ | $2(d_q-1)$ |
| $1+cd_q$ | 1 | 1 |

The same result holds for the gaps of the explicit bosonic quadratic in Section 2. In particular the two ordered spectra in this window match to $O(u g R^{-3/8})=o(L^{-3})$. The interaction expectation in **every** normalized eigenstate in the window, including the ground state, is $\asymp u R^{1/8}$. This verifies the exclusion condition using the actual potential energy.

For example $h=(R,0,0)$ and $p=(R,0,1)$ always contribute. For $R=5^k$ and $q=(0,0,1)$, $d_q=4(2k+1)$ by the sum-of-two-squares formula applied to $h_1^2+h_2^2=R^2$, $h_3=0$. Thus even a single transfer can have growing collective multiplicity. The error resolves the coefficient $8\pi a/L^3$ multiplying $d_q$ in physical energy. Replacing $8\pi a$ by the bare integral of $V$ would give a wrong coefficient.

The proof uses two squares, one in interaction energy and one in kinetic energy, with the same linear correction for all vectors in a trial subspace. The bound on a common second-order shift exceeds $g$. Only its variation across the first band needs to be small. We use no thermodynamic error estimate. Section 9 also gives the comparison with actual fermionic pair operators and exact free kinetics.

## 2. The quadratic refinement and its frequencies

Use canonical bosons for individual particle–hole pairs
$i=(p,\alpha;h,\beta)$ with $h\in B_R$, $R<|p|\le 10R$, and spins $\alpha,\beta\in\{\uparrow,\downarrow\}$. Write $q_i=p-h$, $\epsilon_i=|p|^2-|h|^2$, $D=\operatorname{diag}(\epsilon_i)$. This is a finite momentum cutoff on the renormalized interaction. Free modes beyond it could be adjoined without affecting the window. For $j=(p',\gamma;h',\delta)$ put

$$
 \begin{aligned}
 A_{ij}&=c\,\mathbf{1}_{q_i=q_j}
  (\delta_{\alpha\beta}\delta_{\gamma\delta}
       -\delta_{\alpha\gamma}\delta_{\beta\delta}),\\
 B_{ij}&=\tfrac c2\,\mathbf{1}_{q_i=-q_j}
  (\delta_{\alpha\beta}\delta_{\gamma\delta}
       -\delta_{\alpha\delta}\delta_{\gamma\beta}).
 \end{aligned}
$$

Use the quadratic, in units of $u$,

$$
 \mathbb B=\sum_{ij}(D+A)_{ij} b_i^\dagger b_j
 +\tfrac12\sum_{ij} B_{ij}(b_i^\dagger b_j^\dagger+b_j b_i).
 \tag{1}
$$

In the balanced version keep only $\alpha=\beta$, $\gamma=\delta$ and double the displayed $B_{ij}$ on these indices.

Here is the connection with the quasi-bosonic procedure. The same-spin-preserving pair creators correspond to $a^\dagger_{p,\alpha}a_{h,\alpha}$ on the sea, with the usual hole convention. The anomalous term in the balanced version creates an up and a down pair with opposite transfers, with the low-momentum scattering vertex $c$. This is the contact version of the pair term in [arXiv:2505.22340, §2.2, equations (2.16)–(2.21)](https://arxiv.org/abs/2505.22340). In the full space the two allocations of the holes to the particles give opposite fermionic signs. The antisymmetrized $B$ splits the coefficient equally between them. Substituting fermionic pair creators gives the same two-pair creation on the sea, since interchanging the two hole operators changes sign. The refinement retains the normal particle–hole scattering block $A$ of the same vertex. Section 4 derives it from the contact interaction. It is essential at the splitting scale. The pair labels need no independent-boson assumption on multipair fermionic states in our proof.

For clarity, the spectral calculation for (1) follows. Put

$$
 \mathcal H=\begin{pmatrix}D+A&B\\ B&D+A\end{pmatrix},
 \quad J=\operatorname{diag}(1,-1)
$$

with identity blocks understood. A row of $A$ or $B$ has $O(R^3)$ possible columns, since the transfer fixes $p'$ given $h'$. Hence $\|\mathcal H-\operatorname{diag}(D,D)\|\le CgR^3=o(1)$ and $\mathcal H>0$. The bosonic gaps are sums with occupation multiplicities of the positive roots of $\det(\mathcal H-tJ)=0$. Indeed, in real position and momentum coordinates the two positive matrices are $D+A+B$ and $D+A-B$. A linear change of position with inverse transpose on momentum reduces the kinetic matrix to the identity, then an orthogonal change diagonalizes the position matrix. The squared frequencies are eigenvalues of
$(D+A-B)^{1/2}(D+A+B)(D+A-B)^{1/2}$, also obtained by adding and subtracting the two block equations. The constant drops out of gaps. Equivalently, the negative index of $\mathcal H-tJ$ for $t>0$ counts frequencies strictly below $t$, by congruence with $1-t\mathcal H^{-1/2}J\mathcal H^{-1/2}$.

For $0\le t\le 3/2$ remove the particle block indices with $\epsilon_i=1$ and the remaining principal submatrix is $\ge 1/2-o(1)$. The rectangular coupling from the removed space has norm squared $\le Cg^2 R^{4+1/16}$ by row and column sums. For a fixed transfer at most $C R^{1+1/16}$ unit-energy pairs occur by the shell estimate below. Completing the square on the remaining indices therefore reduces the frequency count to the matrix

$$
 (1-t)I+A_{11}+O_{\rm op}(g^2 R^{4+1/16}),
 \tag{2}
$$

where subscript $11$ denotes compression to $\epsilon=1$. This brackets every ordered frequency by the same norm error and excludes any other frequency in the window. All frequencies exceed $3/4$ for large $R$, so no sum of two enters. At each $q$, $A_{11}$ is $c$ times the all-ones matrix on $I_q$ tensored with $X\mapsto\operatorname{tr}(X)1_2-X$ on spin matrices, restricted to diagonal matrices in the balanced version. This gives the table.

## 3. Normalization, scattering, and elementary bounds

Scale to the unit three-torus with plane waves $e_k(x)=\exp(2\pi i k\cdot x)$. Subtract the free sea energy and divide by $u$. Denote the result by

$$
 H=K+\sum_e W_e,\qquad
 K=\sum_i\frac{-\Delta_i}{4\pi^2}-2\sum_{k\in B_R}|k|^2,\qquad
 W(x)=\frac{L^2}{4\pi^2} V(Lx).
$$

Here and below $e$ is an unordered coordinate pair, and compactly supported scaled kernels are periodized. These operators have the usual form realization and compact resolvent for each fixed $N,L$. Indeed the pair forms are infinitesimally kinetic-form bounded by truncation and the three-dimensional Sobolev inequality in one coordinate with the other fixed. The torus form domain embeds compactly in $L^2$.

Let $f$ solve $-2\Delta f+V f=0$ on $\mathbb R^3$, $f\to1$ at infinity. We use

$$
 0<f\le1,\qquad
 1-f(X)=\int\frac{V(Y)f(Y)}{8\pi |X-Y|}\,dY,\qquad
 \int Vf=8\pi a .
 \tag{3}
$$

For example minimize $\int(2|\nabla w|^2+V|1-w|^2)$ in $\dot H^1$ for $w=1-f$. Coercivity, weak lower semicontinuity and strict convexity give existence and uniqueness, and truncation gives $0\le w\le1$. Newton inversion gives (3), using uniqueness of the decaying finite-energy solution. Strict positivity of $f$ follows by the local Harnack inequality for nonnegative solutions with $L^p_{\rm loc}$ potential, $p>3/2$, or by the radial equation away from the origin and uniqueness of its initial value problem at any positive radius. Positivity almost everywhere suffices. Radial symmetry gives the exterior solution $1-a/|X|$. In particular $\int V>\int Vf$ for nonzero $V$.

On the support of $W$ write $w(x)=1-f(Lx)$ using the nearest image. Put

$$
 G=W(1-w),\qquad U=G w,\qquad
 \mathcal G=\sum_e G_e,\qquad \mathcal U=\sum_e U_e .
$$

Only the values of $w$ on that support are needed. With hats denoting unit-torus Fourier coefficients,

$$
 \widehat G(0)=c,\quad \|W\|_1+\|G\|_1+\|U\|_1\le Cg,\quad
 \|G\|_2\le Cg^{-1/2},\quad
 |\widehat G(t)-c|\le Cg^3 |t|^2 .
 \tag{4}
$$

The last bound uses evenness and the second moment. All constants may depend on fixed $V$.

Use the determinant basis of momentum and spin. A defect is a particle outside or a hole inside the doubly filled ball. Its depth is $\big||k|^2-R^2\big|$. On a determinant $K$ is the sum of the depths, with equally many particles and holes. Each particle costs at least one. Set

$$
 M=\lfloor R^{1/4}\rfloor,\quad P=\mathbf{1}_{K\le M},\quad Q=1-P,\quad
 F=\mathbf{1}_{K\le1},\qquad S=cn^2 .
$$

The sea $\Omega$ is the sole $K=0$ state. The rest of $F$ has the orthonormal basis $a^\dagger_{p,\alpha}a_{h,\beta}\Omega$ from the table. Its total momentum is nonzero, so invariant forms have no sea to first-band matrix element. Every determinant in $P$ has at most $2M$ defects, all occupied momenta $\le 2R$ in magnitude.

We record three estimates used below.

* For $|k|\le 10R$, each given squared radius has at most $C R^{1+1/16}$ spin orbitals. Fix one component and use $r_2(m)\le4\tau(m)$ for $m>0$ and $r_2(0)=1$. Here $\tau(m)\le C_\eta m^\eta$ for every $\eta>0$ by prime factorization, and the two-squares bound follows from unique factorization in the Gaussian integers. Thus the shell of depth $\le M$ has size $D_M\le C R^{21/16}$.
* For freely summed defect momenta in this ball with depths $d,d'$, we have

$$
 \sum_k (1+d)^{-1}\le C R^{1+1/8},\qquad
 \sum_{k,k'}(1+d+d')^{-2}\le C R^{2+1/4}.
 \tag{5}
$$

Indeed the depth sums after removing the shell counts cost at most $C\log(2R)$ in either case.
* On a band of $D_*$ spin orbitals the fermionic field at a point for each spin has norm at most $\sqrt{D_*}$ by the canonical anticommutation relations. A pair kernel of $L^1$ norm $b$ compressed to this band therefore has **summed** interaction norm $\le C bD_*^2$, by integrating the normal-ordered product of four fields. This includes the contact measure of mass $b$ on coincidence. The summed one-body potential from a single fixed point has norm $\le CbD_*$. These bounds hold on arbitrary particle sectors of the band.

## 4. The normal block

Let $T$ be the unit contact interaction $\sum_e\delta(x_i-x_j)$ understood only as a matrix between finite Fourier sums. Write $A_F=0\oplus A_{11}$ on $F$. We claim

$$
 \|P(\mathcal G-cT)P\|\le C g^3 R^8,\qquad
 \|P(cT-S)P\|\le CgR^{21/8},\qquad
 F(cT-S)F=A_F .
 \tag{6}
$$

For the first estimate each two-body entry before antisymmetrization has error $O(g^3 R^2)$ by (4). A diagonal determinant matrix element sums $O(N^2)$ direct and exchange terms. A distinct determinant must differ by substitution of two occupied orbitals, since momentum and spin projection preclude a single substitution. Its entry uses only a bounded number of terms. All four changed orbitals have depth $\le M$, and three determine the fourth momentum. Thus the absolute row sum costs at most $C(N^2+D_M^3)$ times the entry bound. Symmetry gives the norm estimate.

The diagonal of $T$ is $N_\uparrow N_\downarrow=n^2-(N_\uparrow-n)^2$, since direct and exchange cancel for like spins. Its deviation from $n^2$ in $P$ is at most $M^2$. The off-diagonal entries coincide with those of the contact using just the depth-$M$ shell, as all changed orbitals belong to it. The norm of this latter interaction after removing its diagonal is at most twice its norm, bounded by $CD_M^2$ by Section 3. This proves the second bound.

For the last identity, normal order $T$ about the sea. The scalar is $n^2$ and the one-body contraction at every spin orbital is $2n-n=n$ (direct minus exchange), giving zero after summing deviations at fixed $N$. Between one-pair states the remaining vertex has the antisymmetrized matrix element

$$
 \langle p\alpha,h'\delta\mid \delta_{\rm contact}\mid
                 h\beta,p'\gamma\rangle_{\rm direct-exchange}
 =\mathbf{1}_{p-h=p'-h'}
 (\delta_{\alpha\beta}\delta_{\delta\gamma}
     -\delta_{\alpha\gamma}\delta_{\delta\beta}).
$$

In fact the normally ordered term with operators
$a^\dagger_{p\alpha}a^\dagger_{h'\delta}a_{p'\gamma}a_{h\beta}$
becomes particle creation, hole creation, hole annihilation, particle annihilation in that order after moving the last factor two places to the left inside the normal ordering. The four antisymmetric placements cancel the usual factor $1/4$ in the antisymmetrized vertex. This also gives $-1$ on a spin-flip diagonal, as required by the change of spin populations. Momentum separates the sea. This proves (6).

## 5. An exact variational identity

For real $|z|\le M/2$ write $R_z=Q(K-z)^{-1}Q$ for the inverse **on $Q$ only** and set

$$
 Y=R_z\mathcal G P,\qquad
 \mathcal D(z)=P(\mathcal U-\mathcal G R_z\mathcal G)P .
$$

Products are well-defined on the finite input band by (4). For $\phi=P\psi$, $\xi=Q\psi$, direct expansion gives

$$
\begin{aligned}
 \langle\psi,(H-z)\psi\rangle={}&
 \langle\phi,(K-z+\mathcal G+\mathcal D(z))\phi\rangle\\
 &+\|(K-z)^{1/2}(\xi+Y\phi)\|^2
 +\sum_e\|W_e^{1/2}(\xi+w_e\phi)\|^2 .
\end{aligned}
 \tag{7}
$$

The square root acts on $Q$. Indeed $W(1-w^2)=G+U$ and the mixed term remaining after the interaction square is $2\operatorname{Re}\langle\xi,\mathcal G\phi\rangle$. This construction uses positivity even when the short-range interaction is very large.

We will prove, uniformly in $z$, with $b_0=\langle\Omega,\mathcal D(0)\Omega\rangle$ and $r=gR^{-3/8}$,

$$
 \|\mathcal D(z)\|\le Cg^2R^{65/8},\qquad
 \|F(\mathcal D(z)-b_0)F\|\le Cr ,
 \tag{8}
$$

$$
 \sum_e\|W_e^{1/2}(w_e\phi-Y\phi)\|^2
 \le Cr\|\phi\|^2\qquad(\phi\in F).
 \tag{9}
$$

The distinction between the two bounds in (8) matters. A bound on the absolute second-order energy at its natural scale would be too large for the splitting.

Split $Q$ into $X$ with all occupied momenta of magnitude $\le10R$ and $Z$ with at least one larger. Write $Y_X=XY$, $Y_Z=ZY$ and

$$
 \mathcal D_Z=P(\mathcal U-\mathcal G Z R_z\mathcal G)P,\qquad
 \mathcal D_X=-P\mathcal G X R_z\mathcal G P .
$$

All momentum projections commute with $K$. We regard ranges of projections as subspaces whenever convenient.

## 6. The high intermediate states

In a first-quantized calculation keep the coordinate labels until the final antisymmetrization. The high component from $G_eP$ has both momenta of the pair above $2R$ in magnitude, since their sum has magnitude $\le4R$ and one exceeds $10R$. All other momenta are $\le2R$. Consequently the high pair is unique, the contributions from different labelled pairs are orthogonal even with a diagonal kinetic multiplier, and these outputs automatically have $K>M$. The latter follows from the kinetic change computed below. On the labelled space use the diagonal momentum cut and inverse on these outputs, without any antisymmetrizing projection between factors. Their sum is the antisymmetric output $Y_Z\phi$. Denote the individual summands by $Y_e\phi$ in this section.

Consider a plane wave with incoming pair momenta $m,n'$ and free cost $s\in[0,M]$ including spectators. Write

$$
 \mathcal T_{m,n'}=\{t:\max(|m+t|,|n'-t|)>10R\},\qquad
 d(t)=2|t|^2+2t\cdot(m-n')+s-z .
$$

On this set $|t|>8R$ and $d(t)\ge C^{-1}|t|^2$. In position space $Y_e$ multiplies this particular wave by

$$
 y_{m,n',s,z}(x)=\sum_{t\in\mathcal T_{m,n'}}
             \frac{\widehat G(t)}{d(t)}e_t(x),\qquad x=x_i-x_j .
$$

The two facts we need are

$$
 \sup_{x\in\operatorname{supp} W}|y_{m,n',s,z}(x)-w(x)|
       \le C g R\log(2R),\qquad
 \sum_{t\in\mathcal T_{m,n'}}\frac{|\widehat G(t)|^2}{d(t)^2}
       \le Cg^2/R .
 \tag{10}
$$

The second follows by summing $|t|^{-4}$. For the first compare with the full nonzero-mode series with denominator $2|t|^2$. The excluded modes have $|t|\le12R$ and cost $O(gR)$. On retained modes the change of inverse denominator is at most $CR|t|^{-3}$. Through $|t|\le L$ this costs $O(gR\log(2L))$ and above $L$ it costs $O(R\|G\|_2 L^{-3/2})=O(gR)$ by Parseval. The full series is the convolution of $G$ with the zero-average kernel having coefficients $1/(2|t|^2)$ off zero. This kernel equals $\pi/(2|x|)+O(1)$ near zero. Indeed its negative Laplacian is $2\pi^2(\delta_0-1)$, and subtracting the singular term with a smooth local cutoff leaves a smooth Poisson problem. On the support of $W$, the singular convolution is exactly $w$ by (3) and scaling. The bounded remainder costs $O(g)$. These comparisons use absolutely convergent convolved series for each $L$ by Cauchy–Schwarz.

### 6.1. High-state matrix bounds

By uniqueness of the labelled high pair, $\mathcal D_Z$ is the sum over $e$ of the low matrix of $G_e(w_e-Y_e)$, where $w_e$ acts by multiplication and $Y_e$ already contains the rightmost $G_e$. Each labelled two-body entry, for fixed ordered spectators and preserved total pair momentum, is bounded by

$$
 Cg^2 R\log(2R)
 \tag{11}
$$

by integrating (10) against $G$. The only spectator dependence beyond the identity on spectators is through $s$. For fixed incoming and outgoing pair momenta, changing $s-z$ by $\ell$ changes the entry by at most $C|\ell|g^2/R$, from the difference of the two inverse denominators, the uniform Fourier bound in (4) and the $|t|^{-4}$ sum. The analogous two-body entries of $Y_Z^*Y_Z$ are $\le Cg^2/R$ by Cauchy–Schwarz and (10).

For precision about the passage to determinants, expand both normalized determinants by their permutations. For a fixed coordinate pair the other $N-2$ orbitals have to agree as ordered spectators. For each common spectator set the $(N-2)!$ orders and the $\binom N2$ choices of labels together give a factor $1/2$ after division by $N!$. There are at most four orders of the two remaining orbitals on the two sides. The spectator energy is unchanged by their order. Thus there are $O(N^2)$ summands on the diagonal and $O(1)$ per double substitution. A single substitution is impossible as in Section 4. The row count from (6) gives

$$
 \|\mathcal D_Z\|\le Cg^2 R^7\log(2R),\qquad
 \|Y_Z P\|^2\le Cg^2R^5 .
 \tag{12}
$$

Compare a first-band diagonal at $z$ to the sea diagonal at zero. At most $O(N)$ occupied pairs have been removed or added. For all common pairs the direct and exchange signs agree and only $s-z$ has changed, by at most $1+|z|$. The sea itself obeys the same bound. There are at most $C R^{2+1/8}$ first-band states in total and hence at most that many off-diagonal entries per row. Using (11) and the variation bound gives, with $b_Z=\langle\Omega,\mathcal D_Z(0)\Omega\rangle$,

$$
 \|F(\mathcal D_Z(z)-b_Z)F\|
 \le Cg^2\big[(R^3+R^{2+1/8})R\log(2R)
                       +(1+M)R^5\big]\le Cr .
 \tag{13}
$$

### 6.2. Interaction norm of the high trial correction

For a fixed $e$, group the incoming Fourier coefficients of $\phi$ by ordered spectator orbitals, both labelled spins and the total momentum of $e$. At fixed relative position the groups are orthogonal after integrating spectators and the common translation of the two coordinates. Within a group at most $C R^3$ incoming relative momenta occur. Applying Cauchy–Schwarz in this sum and (10) gives

$$
 \sum_e\|W_e^{1/2}(w_e\phi-Y_e\phi)\|^2
 \le C R^6\|W\|_1 R^3(gR\log(2R))^2\|\phi\|^2
 \le Cg^3 R^{11}\log^2(2R)\|\phi\|^2 .
 \tag{14}
$$

It remains to bound the contributions from different high pairs inside each interaction square. For fixed $e$, the high labels outside $e$ still distinguish the summands $Y_f\phi$, $f\ne e$, after multiplication by $W_e^{1/2}$. With two such outside labels the pair $f$ is determined. With one such label there are at most two choices. Orthogonality in the outside coordinates therefore gives

$$
 \sum_e\left\|W_e^{1/2}\sum_{f\ne e}Y_f\phi\right\|^2
 \le 2\sum_f\left\langle Y_f\phi,\sum_{e\ne f}W_e\,Y_f\phi\right\rangle
 \le Cg R^6\|Y_Z\phi\|^2 .
 \tag{15}
$$

For the last step fix the two coordinates and spins of $f$. Its remaining $N-2$ coordinates are still antisymmetric and supported in the $2R$ band. Interactions within them cost at most $CgR^6$ and interactions with either fixed coordinate cost $CgR^3$ by Section 3. Then integrate over $f$ and use the labelled orthogonality. No antisymmetry between a high and a low coordinate of an individual summand was used.

## 7. The bounded intermediate momenta

We give the counting argument in detail because a bound that ignores how many defects can be removed from the output loses powers of $R$. In $X\mathcal G P$ the diagonal is absent. A transition has four distinct changed spin orbitals, each toggling a defect. Call $j$ the number of newly created defects, so $4-j$ old defects are erased. Each determinant entry has modulus at most $Cg$ by (4) and the two-body rule. Total momentum conservation determines one changed momentum from the other three and the types of change. Spin and type choices cost bounded factors. Erasing four defects with none created cannot reach $X$.

For a matrix of these transitions, with output free energy $k>M$, we use the following bound for the norm squared after multiplication on the left by $(K-z)^{-b/2}$, $b=1,2$,

$$
 Cg^2\ \max_{\rm output}\#\{\text{inputs}\}\ 
       \max_{\rm input}\sum_{\rm outputs} (1+k)^{-b}.
 \tag{16}
$$

This is Cauchy–Schwarz on each output row, then summation. Here and below $k-z\ge k/2$ on $X$.

For $b=1$ on $P$, the following are upper bounds up to constants.

| $j$ | Inputs per output | Weighted outputs per input |
|---:|---:|---:|
| 4 | $M^4$ | $R^{7+1/8}$ |
| 3 | $M^3$ | $M R^6$ |
| 2 | $M^2 R^3$ | $M^2 R^3$ |
| 1 | $M R^6$ | $M^3$ |

For the middle column, at most $2M+4$ defects occur in an output. Choose the $j$ new ones among them, then choose $4-j$ erased defects freely up to the momentum constraint, if any are needed. For the last column choose erased defects from the input and freely choose $j-1$ of the created ones. For $j=4$ use the depth of one free new defect in the denominator by (5), and $O(R^6)$ for the two other free ones. This proves

$$
 \|\mathcal D_X(z)\|\le Cg^2 M^4 R^{7+1/8}
 \le Cg^2 R^{65/8},
 \tag{17}
$$

by summing the four operator bounds before squaring, or by the four-term Cauchy inequality.

### 7.1. Restriction to the first band

The sea column is disjoint from all first-band columns in total momentum. From a one-pair input only $j=2,3,4$ are possible and lead respectively to $2,4,6$ output defects. Thus their Gram matrices add without cross terms on this band.

For $j=3$ the reverse count is now $O(1)$, and the forward weighted count is $O(R^{4+1/8})$ by applying (5) to one of two free new momenta. For $j=2$ the reverse count is $O(R^3)$ and the forward weighted count $O(R^{1+1/8})$, using the one free new momentum. Both estimates hold also for $b=2$. Their contributions in (16) are $O(g^2 R^{4+1/8})$.

For $j=4$ and $b=2$ the reverse count is $O(1)$ for either the sea or a one-pair input. Use two free new momenta in (5) and count the third freely. This gives

$$
 \|Y_X F\|^2\le Cg^2 R^{5+1/4}.
 \tag{18}
$$

For $j=4$ and $b=1$ we compare with the sea, including the change in the cutoff. Enumerate unordered sets $D'$ of four defects accessible from the sea by two-body replacement with all momenta $\le10R$, and write $e(D')$ for their total depth. Each such set consists of two holes and two particles, $e(D')\ge2$. Put $v(D')$ equal to the sea transition amplitude. It has modulus at most $Cg$. For an input with one pair of defects $I$, precisely the same four-defect creations are allowed except those meeting $I$, with the same squared amplitude. Indeed the two active incoming orbitals remain occupied and the outgoing ones empty if the defects are disjoint, and the spectator permutation gives only a common sign. The output depth becomes $1+e(D')$. Therefore the diagonal of the positive Gram contribution is

$$
 \sum_{D'\cap I=\varnothing}|v(D')|^2
 \frac{\mathbf{1}_{e(D')+1>M}}{e(D')+1-z}.
 \tag{19}
$$

As usual the quotient is taken as zero when its indicator vanishes. The corresponding sea expression at zero uses all $D'$ and the weight $\mathbf{1}_{e>M}/e$.

* Removing the blocked sets costs $\le Cg^2R^{4+1/8}$ in the sea expression. Fix one of the two blocked orbitals, choose two free momenta, one weighted by its depth as in (5), and determine the last.
* On the common terms the inverse-denominator difference is $\le C(1+M)/(1+e)^2$. The same bound applies to the additional level $e=M$ passing the cutoff in (19). The sea column at nonzero $z$ also obeys this bound for its change. The sum costs $\le Cg^2(1+M)R^{5+1/4}$ by the two-depth count used for (18).
* For an off-diagonal Gram entry the two different one-pair inputs must have equal total momentum and spin projection. They cannot share a defect, since the other momentum and spin would then agree too. The common output contains both pairs of defects, leaving just one extra particle and one extra hole. One free momentum determines the other. Thus the entry is bounded by $Cg^2 R^3$ even discarding the denominator. The row sum is at most $Cg^2R^{5+1/8}$ by the first-band count.

Writing $b_X=\langle\Omega,\mathcal D_X(0)\Omega\rangle$, these estimates imply

$$
 \|F(\mathcal D_X(z)-b_X)F\|
 \le Cg^2 R^{11/2}=Cr .
 \tag{20}
$$

Together (12), (13), (17) and (20) prove (8), with $b_0=b_Z+b_X$.

Finally $Y_X\phi$ is antisymmetric in the $10R$ band, so the field bound and (18) imply

$$
 \sum_e\|W_e^{1/2}Y_X\phi\|^2
 \le Cg^3R^{11+1/4}\|\phi\|^2\qquad(\phi\in F).
$$

Combining with (12), (14), (15), and using $\log^2(2R)\le C R^{1/4}$, proves (9) since $g^3R^{11+1/4}\le r$. The norm estimates above are independent of the dimension of the trial subspace.

## 8. Counting the true eigenvalues

Let $\mu=S+b_0$ and consider real $z$ with $|z-\mu|\le 7/4$. Then $|z|\le M/2$ for sufficiently large $R$, since $S\asymp R^{1/8}$ and (8) gives $b_0=o(1)$. On $P$ put

$$
 B_z=P(K-z+\mathcal G+\mathcal D(z))P,\qquad
 T_F=FKF+A_F .
$$

Equations (6) and (8) imply

$$
 \|B_z-P(K+S-z)P\|\le C R^{-13/4},\qquad
 \|F B_z F-[(\mu-z)F+T_F]\|\le Cr .
 \tag{21}
$$

Indeed the errors for the first bound are $gR^{21/8}$, $g^3R^8$ and $g^2R^{65/8}$. For the second use $g^3R^8\le r$. On $P-F$ the free cost is at least two, so the corresponding diagonal block of $B_z$ is $\ge1/8$ for large $R$. Eliminating that block by a square costs at most $C R^{-13/2}\le Cr$ on $F$.

Let $N_H(z)$ denote the number of eigenvalues of $H$ strictly below $z$, with multiplicity, and let $N_F(t)$ count the eigenvalues of $T_F$ on $F$ strictly below $t$. Uniformly on the indicated interval,

$$
 N_F(z-\mu-Cr)\ \le\ N_H(z)\ \le\ N_F(z-\mu+Cr).
 \tag{22}
$$

For the right inequality use (7), dropping the squares. A strictly negative subspace for $H-z$ projects injectively to a strictly negative subspace of $B_z$, whose index is bounded by (21) and the elimination just made. For the left inequality use the injective linear map $\phi\mapsto\phi-Y\phi$ on $F$. The kinetic square in (7) vanishes and the interaction square costs at most (9). This proves (22) by the variational principle, without differentiating an energy-dependent operator or assuming an overlap with true eigenvectors.

The eigenvalues of $T_F$ are zero once and the table in Section 1 by Section 2. Their nonzero entries are $1+o(1)$ uniformly. Bracketing with (22) locates each ordered eigenvalue of $H$ through this list within $Cr$ of $\mu$ plus the respective entry, and excludes further eigenvalues below $\mu+7/4$. For example, test just below and just above each shifted entry with the norm margin and let any extra margin decrease to zero. Thus the lowest eigenvalue is simple, equals $\mu+O(r)$, and the window relative to the true ground state includes exactly the asserted excited list. Subtract the lowest eigenvalue and multiply by $u$. The estimates commute with fixing the spin populations, or one can apply the identical argument entirely on the balanced sector. The comparison with (1) follows from (2), since its error is smaller than $r$.

## 9. Keeping the fermionic pair algebra

One can also compare to the customary form with exact free kinetics and interactions quadratic in **actual** particle–hole operators. This removes a possible ambiguity concerning the use of independent bosons. On the antisymmetric $N$-body space cut to $|k|\le10R$ define

$$
 C_i^\dagger=a^\dagger_{p,\alpha}a_{h,\beta},\qquad
 H_{\rm pair}=K+\mathcal V,\qquad
 \mathcal V=\sum_{ij}A_{ij}C_i^\dagger C_j
       +\tfrac12\sum_{ij}B_{ij}(C_i^\dagger C_j^\dagger+C_j C_i).
 \tag{23}
$$

Take the same two spin conventions as in (1). The free part satisfies $[K,C_i^\dagger]=\epsilon_i C_i^\dagger$ and annihilates the sea. This is the additive free pair energy on products of pair creators, including products subject to Pauli constraints. Simply substituting $C$ for $b$ in the free number term of (1) would overcount the energy on multipair states.

**Claim.** The same gap theorem, with the same error, holds for (23).

To see this, first note

$$
 \|\mathcal V\|\le Cg R^6,\qquad \|P\mathcal V P\|\le Cg D_M^2,
 \qquad F\mathcal V F=A_F .
 \tag{24}
$$

Indeed each spin term is the integral of a product of four band fields at one point, since the momentum delta is exactly that integral. For example the creator field for a pair is the product of the outside creation field and inside annihilation field, with phase $e_{-q_i}$ in its mode expansion. The same norm bound as in Section 3 applies to each order of the fields. For compression to $P$ all four legs can be restricted to the depth-$M$ shell. An annihilated defect must be present in the input, and a created defect must occur in the output, as these products are already normally ordered in defects. Finally $C_j$ on a one-pair basis vector gives the sea times the Kronecker delta, and the anomalous terms have zero compression to $F$.

The complement of $P$ in this cutoff space is exactly $X$. For $|z|\le 7/4$ let $D_z=X(K-z)X$ on $X$. The block $D_z+X\mathcal V X$ is positive and $\ge D_z/2$ for large $R$, by (24) and $gR^6=o(M)$. Eliminating it gives the exact correction on $P$

$$
 -P\mathcal V X(D_z+X\mathcal V X)^{-1} X\mathcal V P .
 \tag{25}
$$

We justify the use of Section 7 for the version of (25) with $D_z^{-1}$. In $X\mathcal V P$ the normal term replaces one pair by another. Distinct modes linked by $A$ cannot share a spin orbital, by momentum and spin projection, so this gives $j=2$ in the counting there. Each transition has only boundedly many orderings. Pair annihilation cannot increase $K$. Double creation gives $j=4$, with exactly the spectator-independent amplitudes of the two-pair creation part of $cT$ up to determinant signs, by the two allocations in Section 2. These statements also hold in the balanced convention. These are all the properties used in (16)–(20). Hence the free-inverse version has norm $O(g^2R^{65/8})$, its compression to $F$ is a scalar independent of $z$ up to $O_{\rm op}(r)$, and
$\|D_z^{-1} X\mathcal V F\|^2\le C g^2R^{5+1/4}$.

By the block lower bound, the norm of (25) is at most twice the free-inverse bound. On $F$ its difference from the free-inverse correction costs at most

$$
 2\|\mathcal V\|\|D_z^{-1} X\mathcal V F\|^2
 \le C g^3 R^{11+1/4}\le Cr .
$$

Indeed $\|D_z^{-1} X\mathcal V X\|=o(1)$, so the perturbed inverse applied to the same columns has norm at most twice the free one, and the resolvent identity gives the estimate. Equations (24)–(25) now give (21) for this Schur complement with $S=0$ and $b_0$ replaced by the free-inverse correction on the sea at zero. Both eliminations are exact for the negative index. The counting argument of Section 8 on $|z|\le7/4$ gives the claim, since the new scalar is $o(1)$ and the entire first band lies inside this interval for large $R$. Only gaps are compared between the three models.

## 10. Size of the interaction and scope

Keep the same length units and boxes. Apply the just-proved ground-state estimate to $2V$ as well. With $E_0^{\rm sc}(V)$ the scaled ground energy after free subtraction,

$$
 E_0^{\rm sc}(2V)-E_0^{\rm sc}(V)
 =\frac{8\pi}{4\pi^2}\,[a(2V)-a(V)]\,gn^2+o(1).
$$

The coefficient is strictly positive. Subtract the scattering equations after cross multiplication and integrate, using their exterior radial forms, to obtain
$8\pi[a(2V)-a(V)]=\int V f_{2V}f_V>0$.
For any normalized eigenvector of $H$ in the stipulated window or at its bottom, the variational principle for $2V$ now gives

$$
 \left\langle\sum_e W_e\right\rangle
 \ge E_0^{\rm sc}(2V)-E_0^{\rm sc}(V)-3/2\ \gtrsim R^{1/8}.
$$

The reverse order bound follows from $K\ge0$. Restoring $u$ proves the claimed divergence of the potential-to-gap ratio. Also, the difference between the bare and scattering predictions for the absolute sea shift is itself of order $R^{1/8}$ in gap units.

This answers the card's existence question with an explicitly specified quadratic refinement. It leaves open a fixed-density thermodynamic excitation theorem, higher bands with competing multipair representations, and accuracy beyond the stated first-band error. No claim about those regimes is needed for the comparison. The result uses the elementary scattering, Fourier, fermionic and variational arguments above, together with standard Sobolev, compactness, elliptic and number-theoretic facts specified in the text. No external many-body spectral theorem or conjectured quasiparticle approximation enters the proof.

### Public context

The [workshop report](https://doi.org/10.4171/OWR/2025/46) is the card's source. [The Huang-Yang conjecture for the low-density Fermi gas](https://arxiv.org/abs/2505.22340) explains the pair operators, scattering replacement and use of squares in ground-energy analysis. [The second order Huang-Yang formula to the 3D Fermi gas: the Gross-Pitaevskii regime](https://arxiv.org/abs/2410.16620) concerns a different finite-volume scaling and the ground energy. These provide context for the choice of comparison. The argument here extracts a common shift by comparing determinant columns and controls both sides of a spectral count.

