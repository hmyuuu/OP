# PC-11614 · Generic Strong Unextendibility in the Affine Fourier Families of Order Ten

## Result and scope

Write $`d=(1,d_1,d_2,d_3,d_4)`$, $D=\mathrm{diag}d$, and use the normalized $H(D)$ in the question. Call a ray **common** if its unit vectors are unbiased to both $I$ and $H(D)$.

**Theorem.** Outside a proper algebraic subset of the four phase parameters, **no two common rays are mutually unbiased**. In particular the maximum number of pairwise mutually unbiased bases containing the prescribed pair is exactly three, and every third basis is strongly unextendible. Each common ray belongs to a unique third basis. These conclusions hold also for the transpose family.

Here “outside a proper algebraic subset” means that one can exclude the zero set of a nonzero polynomial in the parameters and then restrict to unit phases. This implies the conclusions for Haar almost every choice, and for all algebraically independent phases. In fact the conclusion about pairs of rays only requires excluding the zero set of a nonzero **rational-coefficient** polynomial of degree at most $2^{50}$.

**Sharpness.** The parameters admitting two mutually unbiased common rays have real Hausdorff dimension exactly three. Section 7 certifies this by showing a sign change for two analytic branches near the Fourier point. Existence of such a pair is only a necessary condition for four bases.

**Additional subfamilies.** Prescribe equalities among the five entries by any partition of the positions into classes of size at most three. Keep the class containing position zero at 1. Generically **within each such family**, no two common rays are mutually unbiased and the maximum is again three bases. This includes the curves with multiplicities 3 and 2. On each of these curves there are at most $2^{47}$ possible exceptional values, all algebraic. These are upper bounds, with no assertion that the exceptional values admit a fourth basis.

The proof is computer assisted. The table gives six separate certificates. In a pattern, digit $j$ means the parameter $t_j$ with $t_0=1$. Use the indicated initial segment of

```math
(t_0^*,t_1^*,t_2^*,t_3^*,t_4^*)=
 \left(1,\frac{3+4i}{5},\frac{-5+12i}{13},\frac{8-15i}{17},\frac{-7-24i}{25}\right).
```

The last three numerical columns refer to the entire parameter box $`t_j=t_j^*e^{\eta_j}`$, $|\eta_j|\le10^{-22}$, with $\eta_0=0$. For physical counts take unit phases. The complex counts include nonphysical solutions. A dash means the third bases were not enumerated.

| Pattern | Free phases | Partitions in orbit | Complex solutions | Common rays | Third bases |
|---|---:|---:|---:|---:|---:|
| 01234 | 4 | 1 | 42,180 | 1,200 | 120 |
| 00123 | 3 | 10 | 42,000 | 1,800 | 180 |
| 00012 | 2 | 10 | 41,220 | 1,480 | 148 |
| 00112 | 2 | 10 | 41,820 | 1,560 | 156 |
| 01221 | 2 | 5 | 41,660 | 1,320 | — |
| 00011 | 1 | 10 | 40,880 | 1,760 | — |

The exclusion of mutually unbiased common rays holds throughout these boxes on the unit torus. Uniqueness of the third basis through each ray holds both there and generically for the first four rows. The physical ray counts are local. We draw no conclusion about their constancy outside the boxes.

**The existential question remains open.** A lower-dimensional exceptional set can still contain parameters admitting a quadruple. The argument gives no general exclusion for a partition of type 4 and 1.

### Relation to earlier work

[Yang, Liu, Li and Deng, Theorems A and B and §4](https://arxiv.org/pdf/2611.21188) prove the product-triple and undeformed Fourier obstructions, note by compactness that an open neighborhood of $(I, F_{10})$ admits no four MUBs, and pose the affine extension problem. [Sun, §§4 and 6](https://arxiv.org/pdf/2610.12180) introduces the logarithmic potential $\Phi_H$ (Varchenko's master function), critical-algebra identity, and Varchenko $|\chi|$ citation (with an input-dependent weight condition to be verified per family), and constructs the clock/skew third basis (Corollary 6.2). OpenAI Codex, [*Local classification of mutually unbiased triples at the Fourier pair in dimension ten*](https://projectdiderot.com/papers/231ef5d0-16c0-41fc-98a8-73852d03267d) (Diderot preprint `OA:231ef5d0`, 13 December 2026) gives a local classification near $D = I$ and an explicit small neighborhood excluding four bases. We do not rely on a numerical catalogue from any of these works. The step enabling a generic statement here is a complete count of the **complex** fibre, together with elimination of a particular nonphysical locus before projecting the overlap equations.

## 1. Reciprocal equations

Use coordinates $`x=(u_0,\ldots,u_4,v_0,\ldots,v_4)`$ in the complex torus, with $u_0=1$. All site indices are modulo 5. Let $\omega=e^{2\pi i/5}$, and let $a=0,1$ index the two blocks, so $`x_{0j}=u_j`$, $`x_{1j}=v_j`$. Define

```math
p_{hj}=d_j^{-h}(u_j+(-1)^h v_j),\qquad
 q_{hj}=d_j^h(u_j^{-1}+(-1)^h v_j^{-1}).
```

The nine equations are

```math
F_{hs}=\sum_j p_{h,j+s}q_{hj}-10\,\mathbf1_{s=0}=0,
 \quad (h,s)=(0,0),\ldots,(0,4),(1,1),\ldots,(1,4).\tag{1}
```

The omitted equation at $h=1,s=0$ follows from $`\sum_h p_{hj}q_{hj}=4`$. Equivalently the two five-term Fourier sums of $`p_h,q_h`$, with opposite signs in the character, have product 10 at every frequency, by Fourier inversion in the lag variable. For phases, $`q_h=\overline{p_h}`$ when $x$ is unimodular. The Fourier sums of $p_h$, divided by 10 and with frequencies relabeled, are the entries of $`H(D)^*x/\sqrt{10}`$. Thus the unimodular solutions correspond exactly to common rays via $x/\sqrt{10}$. The equations continue algebraically to arbitrary nonzero complex $d_j$.

Put $`L(x,y)=\sum_i x_i/y_i`$, and $G(x,y)=L(x,y)L(y,x)$. For physical solutions, mutual unbiasedness is $G=10$, and orthogonality is $L(x,y)=L(y,x)=0$. These are scale invariant conditions. In fact two further mutually unbiased bases would require 100 cross pairs with $G=10$.

**Symmetries.** Use the following maps on rays, written before normalization of the first entry.

```math
T(u_j,v_j)=\omega^j(u_j,v_j),\quad S(u_j,v_j)=(v_j,u_j),\quad
 J(u_j,v_j)=(d_j/v_j,-d_j/u_j).
```

They preserve (1). Indeed $T$ multiplies the lag sums by $\omega^s$, $S$ changes both signs for $h=1$, and $J$ takes
$`(p_0,q_0,p_1,q_1)`$ to $`(-q_1,-p_1,q_0,p_0)`$, reversing lags. Acting on both arguments, $T$ and $S$ preserve the unnormalized ratio sum, and $J$ interchanges the forward and reverse sums. Thus each preserves $G$ and simultaneous vanishing of both sums, even after normalization. On rays $J^2=S^2=1$, $S$ commutes with both maps, and $JT=T^{-1}J$. The twenty expressions $T^k J^b S^a$, $0\le k<5$, $0\le a,b\le1$, therefore suffice. They preserve physicality when the parameters are phases.

**An excluded algebraic locus.** Delete solutions for which, at some four sites, $`v_j=u_j`$ at all four, or $`v_j=-u_j`$ at all four. This finite union of closed sets is invariant under the symmetries. It contains no physical solution. Indeed for one of the two signs the lag-zero sum would be at least $4\cdot4>10$, since each term is a squared modulus. For the positive choice of equality with exceptional site $m$, the five $h=0$ equations alone suffice after substituting the equalities. Both $p_1$ and $q_1$ vanish away from $m$, so the four remaining equations are automatic. This five-variable system is independent of $d$. The negative choice is carried to the positive one by $J$.

## 2. Why the list can be certified complete

Let $A$ have columns indexed by $(h,k)$, with

```math
A_{(a,j),(h,k)}=(-1)^{ah}d_j^{-h}\omega^{jk}.
```

The entrywise reciprocal matrix $A^{[-1]}$ satisfies $A^t A^{[-1]}=10I$ by character orthogonality. Take the twenty linear forms consisting of the ten coordinates and the ten entries of $A^t x$, with weights $-1$ and $+1$, respectively. On the projective complement consider the multivalued function

```math
\Phi=\sum_{h,k}\log (A^t x)_{hk}-\sum_i\log x_i.
```

Its differential is well defined. In the affine chart $x_0=1$ the vanishing of the nine derivatives implies vanishing of the tenth by homogeneity. The equation is $A(A^t x)^{[-1]}=x^{[-1]}$. Multiplying by $10A^{-1}$ gives the ten Fourier product equations above. Conversely (1) implies none of the Fourier factors vanishes and gives exactly this critical point condition.

We use [Varchenko, *Quantum Integrable Model of an Arrangement of Hyperplanes*, Lemmas 4.1 and 4.2](https://sigma-journal.com/2011/032/sigma11-032.pdf#page=16). For an essential affine arrangement whose projective completion has nonzero weight sum on every dense edge, the critical points are isolated and their total multiplicity is the absolute Euler characteristic of the complement. The nine affine coordinate hyperplanes already give essentiality, and the assigned weight at infinity is $-1$ as required. In particular the absolute Euler characteristic is an upper bound for the number of distinct solutions. This use of the theorem concerns distinct points only. No identification of the local multiplicities of the two presentations is needed.

The following finite checks establish the hypotheses. For a subset $B$ of forms let $r(B)$ denote its rank. A nonempty projective intersection corresponds to rank below ten. Its full set of containing hyperplanes is a flat, meaning that adding any outside form increases rank. A zero-weight flat contains equal numbers of the two types. An independent such nonempty flat has at least two members and is decomposable. For every dependent zero-weight flat of rank below ten, the verifier finds a coloop, a member whose removal decreases rank. Its normal spans a direct summand separate from all the other normals, so this localization also decomposes and the edge is not dense. In each of the six cases there are exactly 100 dependent flats to check, of size 12 and rank 9. Inclusion-exclusion gives

```math
\chi=\sum_{B\subseteq[20]}(-1)^{|B|}(10-r(B)),
```

since the corresponding projective space has Euler characteristic $10-r(B)$, including zero for the empty intersection. The negatives of these sums appear in the complex column of the table.

### Exact ranks throughout the parameter boxes

If $B$ contains coordinate forms on $E$ and Fourier forms on $C$, then $r(B)=|E|+\mathrm{rank} A_{E^c,C}$. The routine `rank_table` determines all square minors of orders 1 to 5. When a column block has more columns than represented sites, those columns are dependent. Other small candidate zeros are checked symbolically by a signed permutation expansion. For each phase monomial separately, the five coefficients of powers of $\omega$ must be equal, which proves vanishing identically. The test is sufficient even when one parameter is fixed at 1.

The remaining determinants are separated from zero by integer arithmetic. Throughout, $Q=10^{40}$ and an integer pair represents its complex value divided by $Q$. Rounding downward in each real component costs less than $2/Q$ in modulus. The routine `fifth` uses
$\omega=(\sqrt5-1)/4+i\sqrt{(5+\sqrt5)/8}$.
Integer square roots give an error below $5/Q$ for this number and below $50/Q$ for all five stored powers by successive multiplication. Thus each stored matrix entry differs from its true value throughout the box by less than $10^{-20}$, including the factor $e^{-\eta_j}$. For last-row expansion an error bound satisfies

```math
E_0=0,\quad E_m\le m(2 E_{m-1}+10^{-20}\,2^{m-1}(m-1)!)+2/Q.
```

Indeed true entries have modulus below 2 and the same holds for stored entries. This gives error below $10^{-14}$ through order 5. Each accepted nonzero determinant has stored real-plus-imaginary absolute sum at least $10^{-7}$.

For orders above 5 use the complementary minor identity for the inverse. At the central phase point $10 A^{-1}=\overline A^t$. Throughout the complex box, entrywise reciprocation of $A(d)$ equals conjugation of $A(1/\bar d)$, and $1/\bar d$ remains in the box. Hence a larger minor is nonzero exactly when its complementary minor is. The determinant of the full matrix is nonzero directly. For every remaining rectangle or singular square, deleting one index on the longer side and maximizing the resulting ranks gives its rank, since some such deletion preserves a maximal nonsingular submatrix. This explains all $2^{20}$ rank entries and avoids any inference of characteristic-zero vanishing from a modular computation.

## 3. Certifying all the roots

The seed lists are embedded in `verify_all.py`. They were found using numerical Newton iterations and continuation around loops in complex parameter space. Neither the search nor an assumption about its completeness enters the certificate. Every seed can be treated as an arbitrary integer tuple. Each record stores nine complex coordinates, with real and imaginary parts scaled by $10^{13}$ and rounded to signed integers. The normalized first coordinate is implicit.

Put $R=10^{14}$ and $P=10^{22}$. Given a refined rational center $c$ with $c_0=1$, set $`x_i=c_i e^{z_i}`$, $z_0=0$, and take the closed polydisc $`\Vert z\Vert _\infty\le1/R`$. Parameter changes satisfy $`\Vert \eta\Vert _\infty\le1/P`$. Write $f(z,\eta)$ for (1) in these variables. Each of its nine rows has twenty terms besides the possible constant, each of the form

```math
w_\nu\exp(z_k-z_j+\eta_{\alpha}-\eta_{\beta}),
```

where the phase difference is zero for $h=0$. In the five-variable restriction from §1, repeated coordinates use the same logarithmic variable.

The function `evaluate` computes integer arrays $`f_0,A_0`$ representing $f(0,0)$ and its logarithmic Jacobian at scale $Q$, by rounding each coefficient $w_\nu$ down componentwise before summing. The errors per row, at scale $Q$, are at most 40 for the value and 80 in absolute row sum for the Jacobian. The integer $W_j$ for row $j$ sums the real-plus-imaginary absolute values of the rounded coefficients with 2 added per term. It bounds $`Q\sum_{\nu\mathrm{ in }j}|w_\nu|`$.

The approximate inverse $B/Q$ computed in `invert` is simply a proposed rational matrix. The following check validates it independently of rounding in the inversion and refinement. Write $N(a)=|\Re a|+|\Im a|$ and in row $i$ put

```math
l_i=\sum_j N(B_{ij}),\qquad m_i=\sum_j N(B_{ij})W_j.
```

The integer test in `check` verifies, with the last two terms rounded upward,

```math
R\big(N((Bf_0)_i)+40l_i\big)
 +\sum_k N((Q^2 I-BA_0)_{ik})+80l_i
 +4m_i R/P +16m_i/R < Q^2/16.\tag{2}
```

For $\mathcal T(z)=z-(B/Q)f(z,\eta)$, the left side divided by $Q^2$ bounds
$`R|\mathcal T_i(0)|+\sup_z\sum_k|\partial_k\mathcal T_i(z)|`$.
Indeed the change in an exponential at $z=0$ is bounded by $4/P$, and its change from the central value anywhere in the box by $8/R$, using $|e^a-1|\le 2|a|$ here. Differentiating contributes a factor of at most two to the row sum. Consequently $\mathcal T$ is a contraction taking the polydisc into the polydisc of radius $1/(16R)$. Its derivative bound implies $(B/Q)D_z f$ is invertible. There is a unique root in the box and it is simple.

For 70 orbits (1,400 solutions) in each row the verifier also certifies a root on the five-variable restriction at the same center. The restricted solution embeds into the full polydisc, so full uniqueness proves that those roots lie exactly on the excluded locus throughout the complex box. The numerical test suggesting which four entries to equate merely chooses the proposed certificate. Discarding any of these rays on the strength of near equality alone would be invalid.

### Separation and the physical count

The verifier applies the twenty expressions of §1 to each center and checks that the resulting normalized enclosures are disjoint. Here are details of the precision needed. For each stored normalized image $y$ (in ordinary units) and its actual root $Y$,

```math
|Y_j-y_j|\le (5/R)|y_j|,\qquad
 |Y_j^{-1}-\widetilde{y_j^{-1}}|\le (5/R)|\widetilde{y_j^{-1}}|.\tag{3}
```

The tilde denotes the fixed-point reciprocal computed by `cdiv`. To see the slack, before rounding, the normalized image changes by an exponential with exponent of modulus at most $2/(16R)+2/P$, including normalization. The same bound holds on inversion. At the central parameters, each input coordinate has modulus between $1/(2\cdot10^4)$ and $10^4$ by the checked $N$ bounds. The unnormalized $J$ calculation costs at most $4/Q$ in modulus per entry, with exact pre-normalization moduli at least $10^{-4}$ for $J$, or $1/(2\cdot10^4)$ without it. Thus relative errors before normalization are below $10^5/Q$. The quotient incurs at most four times this relative error plus a rounding error of $2/Q$ in absolute units. Its exact modulus is at least $10^{-9}$ by the input bounds. Multiplication by a stored fifth root and final rounding, and also taking the stored reciprocal, keep relative rounding errors below $10^{12}/Q$ using the checked bounds on stored images. These estimates imply (3).

For integer pairs $`(a_j,b_j)=Q(\Re y_j,\Im y_j)`$, `separate` sorts the values

```math
h=\sum_{j=0}^9 ((j+33)a_j+(59-2j^2)b_j),\qquad
 w=\sum_{j=0}^9 (|j+33|+|59-2j^2|)(|a_j|+|b_j|).
```

The possible error in $h$ is at most $5w/R$. Consecutive values have $`R(h'-h)>10(w+w')`$. There are precisely $-\chi$ distinct solutions, exhausting the upper bound from §2. This is why the argument controls even complex branches that could otherwise enter from infinity.

For unit phases $x\mapsto1/\bar x$ acts on the solutions by (1), conjugating and reversing lags. For each representative center, either some squared modulus differs from 1 by more than $1/100$, excluding physicality, or every such difference is less than $1/(100R)$. In the latter case the image of the true root under the involution has logarithmic coordinates relative to the same center given by $`-\bar z_j-\log |c_j|^2`$. Their moduli are at most $1/(16R)+2/(100R)<1/R$, so uniqueness forces the root to be fixed. Every orbit has twenty members of the same physical status. This proves the local common-ray counts.

## 4. Excluding overlaps

Remove the 70 certified restricted orbits (1,400 solutions). For each unordered pair of remaining distinct orbits fix one representative and use all twenty images of the other. Within each orbit use its representative and its nineteen nonidentity images. Symmetry and scale invariance make this exhaustive. If there are $n$ remaining orbits, this takes $10n(n-1)+19n$ tests. In every case the verifier excludes $G=10$. In the first four rows it also excludes simultaneous vanishing of both $L$'s across orbits and at all within-orbit positions other than

```math
T^k\ (1\le k\le4),\qquad S,\qquad T^k J\ (0\le k\le4).\tag{4}
```

The orbit numbering in the verifier is $5(2b+a)+k$ for $T^k J^b S^a$. Thus (4) has indices 1 through 5 and 10 through 14. The list (4) is invariant under conjugation by the symmetry group, so a change of representative preserves the list of allowed relative positions.

Here is the integer exclusion test. The scale $s$ is $5\cdot10^8$ initially or $10^{12}$ for a finer test. For an image with stored coordinates and reciprocals, let $`m,n'`$ be their respective maximum absolute real or imaginary components at integer scale $Q$. Both are at least $Q$. The routine `pack` multiplies each integer component by $s$, divides by the relevant maximum and rounds down. Thus the packed arrays approximate the actual coordinates times $Qs/m$ and the actual reciprocals times $`Qs/n'`$. Each packed component has absolute value at most $s$ and error below
$1+5\sqrt2\thinspace s/R<1.2$ by (3).

For a complex product, the two real dot products pair the first vector’s entries $(r,t)$ with $(u,-v)$ and $(v,u)$ from the second. Integer dot products compute the two scaled sums as $a+ib$ and $c+id$. Each component contains twenty signed real products, hence has modulus at most $20s^2$ and error at most $20(2.4s+1.44)<49s$. A component exceeding $100s$ in absolute value excludes simultaneous vanishing. The product has component errors at most

```math
2(2\cdot20s^2\cdot49s+(49s)^2)<4000s^3.
```

For packed vectors with scale products $`t=m_1 n'_1`$ and $`u=m_2 n'_2`$, the target is $10Q^4s^4/(tu)$. The code requires that either the real part differ from the floor of the target by more than $4100s^3$, or the imaginary part exceed that threshold in absolute value. The extra allowance covers the floor. Successive integer divisions of a positive integer by $t$ and $u$ give the same floor. Every inconclusive first test gets a mandatory finer test. Within an orbit the finer test is used directly. All comparisons use Python integers. Across the six rows the script performs 242,866,492 overlap tests up to the stated symmetries.

## 5. Passage from local certificates to generic results

Fix one of the six patterns, with $m$ free variables. Work over $`(\mathbb C^*)^m`$, treating reciprocals as algebraic operations. Consider the incidence set of two solutions of (1), both outside the excluded locus, with $G=10$. All its equations and open conditions are defined over $\mathbb Q$. Its projection to the parameters is constructible by [Chevalley's theorem](https://www.math.cit.tum.de/fileadmin/w00ccg/algebra/people/kemper/kemper.chevalley.pdf). By §§2–4 the projection misses an entire complex open set. A dense constructible subset of an irreducible variety contains a nonempty Zariski open subset, which would meet that complex open set. Therefore the projection has proper Zariski closure. The excluded locus never contained physical solutions, so outside this closure no two common rays are mutually unbiased. The essential ingredient is controlling nonphysical complex solutions as well (once those are controlled, excluding either a complex open box or a box on the real torus suffices, because the unit torus is Zariski-dense).

For clarity, a degree bound follows from affine Bézout and the degree inequality for projections, as in [Heintz's inequalities, restated as Fact 2.5 in Freitag–Sanchez](https://pure.manchester.ac.uk/ws/portalfiles/portal/49100380/EffectiveNFCP.pdf#page=8). Introduce inverses for the 18 ray coordinates and $m$ parameters via $18+m$ quadratics. The two copies of (1) add ten equations of degree at most two and eight of degree at most four. The overlap equation adds one of degree at most four. Removing the forbidden locus is an open condition, so in taking closure one only loses components of this closed system. The sum of component degrees of the projected closure is at most

```math
2^{18+m}2^{10}4^9=2^{46+m}.
```

For any irreducible component of dimension $r<m$, select $r$ algebraically independent coordinate functions on it and one further coordinate. The closure of this projection is an irreducible hypersurface of degree at most the component degree. Pull back its equation. Multiplying over components gives a nonzero polynomial of the stated bound (take 1 for the empty set). It may be chosen rational, since the subspace of vanishing polynomials of this bounded degree is invariant under all automorphisms of $\mathbb C$ over $\mathbb Q$, hence its unique reduced row echelon basis has rational entries. In one variable the degree directly bounds the number of points. For the two multiplicities 3 and 2, this uses $m=1$. A nonzero polynomial vanishes on a Haar-null subset of the unit torus by induction and Fubini.

For the first four rows apply the same constructibility argument to the unwanted orthogonality relation, requiring both $L$'s to vanish and the second ray to differ from every image in (4). Also exclude any nontrivial stabilizer of a remaining ray by projecting the corresponding equalities. These incidences are defined over $\mathbb Q(\omega)$ and miss the same complex box. Thus generically the twenty images are distinct and there are no further orthogonal pairs. The algebraic-independence statement follows as well, since the exceptional equations have algebraic coefficients (one may multiply conjugates).

## 6. Consequences for bases and transfer to the other patterns

For unit phases there always exists a common ray. Apply the [Idel–Wolf unitary Sinkhorn theorem](https://arxiv.org/pdf/1408.5728) to $`H(D)^*`$. With diagonal unitaries $`L_0,R_0`$ putting its row sums at one, $R_0\mathbf1$ and $`H(D)^* R_0\mathbf1=L_0^{-1}\mathbf1`$ are unimodular. For any common ray $x$, the ten vectors in

```math
\mathcal B(x)=\{T^kx,T^kJx:0\le k<5\}
```

after unit normalization form a third basis, as in Sun's construction. Within each clock orbit this follows by summing the five characters with equal site weights. Between the two clock orbits the contribution at each site vanishes, since $`d_j/(u_jv_j)-d_j/(v_ju_j)=0`$. Hence the maximum is exactly three wherever no two common rays are mutually unbiased. Indeed any ray unbiased to all three bases would already contradict it with any ray of the third basis.

In the cases with the orthogonality check, the additional neighbor $Sx$ in (4) is always orthogonal by the $(0,0)$ equation, which says $`\sum_j(u_j/v_j+v_j/u_j)=0`$. With the free twenty-element action the orbit consists of two disjoint ten-cliques $\mathcal B(x)$ and $S\mathcal B(x)$, with just the perfect matching $y\leftrightarrow Sy$ between them. Indeed $S$ is central and the ten maps generated by $T,J$ form a subgroup of index two. The allowed list (4) consists of its nine nonidentity elements and $S$. There are no orthogonality edges to other orbits. Every clique of size at least three lies entirely on one side. The third basis through each ray is therefore unique, giving the last column of the table.

The change $`d_j\mapsto d_{aj+b}/d_b`$ for $`a\in\mathbb F_5^*`$, $b\in\mathbb F_5$, preserves pair equivalence by permuting sites, relabeling the Fourier columns and changing column phases. It induces an invertible monomial change of free parameters, so proper algebraic exceptional sets stay proper. In dimension one this is just identity or inversion, preserving the cardinality bound. The routine `partitions` enumerates all partitions by first-occurrence labels and verifies the six disjoint orbits of sizes $1,10,10,10,5,10$. This proves the assertions about every equality pattern of maximum part at most three. More generally multiplying $d_j$ by $\epsilon_j\omega^{cj}$, with independent signs $\epsilon_j$ and $\epsilon_0=1$, just swaps some coordinate pairs and permutes the second group of columns. The conclusions transport under these changes too.

Finally the antiunitary $`v\mapsto\overline{H(D)^*v}`$ sends the two prescribed bases to $H(D)^t$ and $I$, respectively. It preserves every overlap modulus and transports all the results at the same parameter value.

## 7. Sharpness of the obstruction on pairs of rays

Let $E$ be the set of physical phase parameters for which two common rays **are** mutually unbiased. It has real Hausdorff dimension exactly three. Thus a proof that merely tries to rule out every such pair must fail on a set of codimension one.

For the upper bound, §5 places $E$ in the zero set of a nonzero polynomial restricted to the phase torus. The restriction is a nontrivial trigonometric polynomial. Its squared modulus is real analytic. At a zero some derivative of finite positive order is nonzero, since the torus is connected. Taking the first such order, a derivative of one order less vanishes with nonzero gradient there. The zeros are therefore covered by countably many smooth hypersurface patches by the implicit function theorem and second countability. This gives dimension at most three.

For the lower bound, write $`d_j=e^{i\theta_j}`$ and let $\alpha=2\arctan(10^{-12})$. The projection of $E$ onto angles 1, 3 and 4 contains a box. For **every** choice

```math
|\theta_1|,|\theta_3|,|\theta_4|\le 10^{-26}
```

there is at least one $\theta_2\in(-\alpha,\alpha)$ for which the two rays exist. Projection in these local angle coordinates is Lipschitz, giving dimension at least three.

Here is the certificate for that claim. The routine `sharpness` starts from two explicit integer vectors at scale $10^9$, refines them, and applies (2) with $(R,P)=(10^6,10^{11})$ centered at $d_j=1$. This covers the entire indicated box with $|\theta_2|\le\alpha$, since $\alpha<2\cdot10^{-12}$. The estimate on $|e^a-1|$ in §3 still applies. The checked near-unit center condition and the involution argument of §3 give two physical solutions, depending continuously on the angles by uniform contraction and analytically by invertibility of the Jacobian. No completeness assertion at the Fourier point is needed.

On the two faces $\theta_2=\pm\alpha$, use the exact centers

```math
d_2^\pm=\frac{10^{24}-1\pm 2\cdot10^{12}i}{10^{24}+1},\qquad
 d_1=d_3=d_4=1.
```

For each of the two rays use (2) again with $(R,P)=(10^{18},10^{26})$. The verifier checks each new ray center differs coordinatewise from its corresponding original center by less than $10^{-8}$. Each original center modulus exceeds $0.99$. The logarithm of the center ratio therefore has modulus below $3\cdot10^{-8}$ by the series for $\log(1+w)$. Adding the new logarithmic root radius still puts each root inside its original uniqueness box of radius $10^{-6}$. Thus both face checks concern the original continuous branches.

If $c,b$ are the two refined centers at a face, integer evaluation gives

```math
\pm\left(\left|\sum_j c_j\overline{b_j}\right|^2-10\right)>3\cdot10^{-11},
```

where the sum runs over all ten coordinates and the sign agrees with the face. Replacing centers by true roots changes this expression by less than $2\cdot10^{-14}$. In fact the center moduli are below 2, the ten summands acquire exponential factors with exponent of modulus at most $2\cdot10^{-18}$, and the sum changes by at most $160\cdot10^{-18}$ from an initial modulus at most 40. The squared-modulus change is bounded by $(80+160\cdot10^{-18})160\cdot10^{-18}$. Thus the signs persist over both faces. The intermediate value theorem along each segment proves the claim. At the zero the rays are automatically distinct because the target is 10 and a coincident pair gives 100.

This proves sharpness only for the obstruction involving two rays (whereas near $D = I$ four MUBs are already excluded by the compactness remark of Yang et al. §4 and the Diderot local classification cited above). The argument produces no pair of additional bases. In particular this lower bound says nothing about the dimension or nonemptiness of the locus of quadruples.

## 8. Verification and limitation

Run the standalone standard-library verifier in Python 3.12 or later with assertions enabled.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt) (~5–7 min, ~58 MB RAM). The script contains the integer guesses in compressed form after the executable definitions. It requires no other input files. The optional `--generic` switch checks just the first row. The full run also checks that the contraction test rejects a doubled coordinate and that the overlap test cannot falsely exclude orthogonality for an actual clock translate. To see an uncaught negative control, run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py --control`. It should exit with a nonzero status at the failed contraction assertion.

A further control documents a real obstruction to extrapolating the argument. For pattern 00001 at the displayed center, the coordinate forms with zero-based indices $5,6,7,8$ and Fourier forms with indices $3,4,8,9$ form a rank-seven flat of weight zero. Removing any member preserves rank seven, and adding any outside form gives rank eight. These eight forms are a circuit, hence indecomposable. This is a dense edge of weight zero, so the unbalanced-arrangement argument does not apply there. More generally, the proof gives no test covering all parameters inside the proper algebraic exceptional sets found by projection. Whether any of those parameters admit a quadruple remains unresolved.
