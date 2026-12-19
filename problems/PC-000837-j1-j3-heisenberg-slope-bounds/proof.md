# PC-837. A negative slope at the proposed crossing and bounds on the size of a kink

**Partial result.** The thermodynamic energy is already strictly decreasing at $g=3/4$. In fact, on $[0.74945,0.90]$ both one-sided derivatives are strictly negative. At $3/4$ they are both below $-0.000718$. At $0.757$ they are both below $-0.009465$. The sum of **all** downward derivative jumps in $(0.65,0.90)$ is less than $0.835227$, and in $`[0.75,0.90)`$ it is less than $0.690949$. This allows a jump between two negative slopes. I do not establish either existence of a kink or differentiability on the interval.

All terminating decimals used as bounds here are exact rationals. The computer-assisted steps are local operator inequalities and finite contractions. The link to derivatives uses no finite-size extrapolation, smoothness assumption, or identification of a phase.

## Setting and connection to the proposal

Take $J_1=1$, $J_2=0$, and $J_3=g$. Write $`S_i=\boldsymbol\sigma_i/2`$. Let $A_L$ and $B_L$ denote the operators per spin obtained by summing $`S_i\cdot S_{i+d}`$ on the $L\times L$ torus for $d$ running over the two positive coordinate vectors and twice those vectors, respectively, and dividing by $L^2$. Thus the Hamiltonian per site is $`A_L+gB_L`$. Let $e(g)$ be the limit of its least eigenvalue over even $L\ge6$.

[Yi Tang's proposal, Physics Commons #38](https://github.com/OpenRSI-Foundation/physics-commons/issues/38) asks for a strictly positive derivative jump somewhere in $(0.65,0.90)$. [Liu et al., Sec. II.1.3 and Appendix C](https://arxiv.org/html/2309.13301v2#S2.SS1.SSS3) report a crossing near $0.75$ of differently initialized finite PEPS calculations and a periodic $4\times4$ curvature estimate near $0.757$. They also describe a sign change of the third-neighbor correlation near $0.52$ on their finite system. [Wu et al., Table I](https://arxiv.org/html/2205.07910v2) use several finite-system diagnostics around $0.70$. [Günal, Zhao and Keleş, Sec. III.2](https://arxiv.org/html/2610.26135v1#S3.SS2) find a magnetic instability at $0.84$ in a truncated flow. [O’Brien and Fradkin, Secs. IV.2 and V](https://arxiv.org/html/2606.00211v2#S5) give evidence for continuity in a large- $N$ continuum description.

The sign result here applies to the microscopic thermodynamic problem even at a point of nondifferentiability. It excludes coexistence at the Liu or Günal couplings with a minimizing branch of zero or positive third-neighbor correlation sum. It does not locate the sign change near $0.52$, exclude such a branch at $0.70$, or contradict a crossing of two decreasing branches. The cited phase estimates do not give certified bounds on the derivative jump. For related use of semidefinite and variational bounds on spin observables, see [Wang et al.](https://arxiv.org/abs/2310.05844). The comparison below is with explicit elementary bounds, without a claim of optimality among all possible certificates.

## From local certificates to thermodynamic statements

For clarity, each bond has spectrum $`\{-3/4,1/4\}`$ by the singlet and triplet decomposition. The limit exists by tiling. For any fixed square of side $m\ge 5$, tile all but $O(mL)$ sites by its disjoint copies and retain just the internal bonds with open boundaries. The difference in norm per spin is at most $C(1+|g|)(1/m+m/L)$, since only a strip of width two at each edge and the uncovered sites can contribute lost bonds. The retained minimum is the sum of independent box minima. For fixed $m$ the limiting upper and lower energies therefore differ by at most $2C(1+|g|)/m$. Let $m$ grow. The limit is concave by the variational principle.

For any sequence of states take limiting pairs $(a,b)$ of expectations of $`(A_L,B_L)`$ along subsequences with $L\to\infty$. The set $K$ of all such pairs is compact, being the intersection of the closures of the bounded tails. Then

```math
 e(g)=\min_{(a,b)\in K}(a+gb).
```

Indeed each limit is variational and a subsequence of finite minimizers realizes equality. A minimizing pair gives a supporting line. Conversely the largest and smallest $b$ among minimizing pairs are $`e'_-(g)`$ and $`e'_+(g)`$, respectively. For example, the right difference quotient is at most every active slope at $g$, and at least the slope of a minimizer at $g+h$. As $h\downarrow0$ a convergent subsequence of the latter minimizers limits to a minimizer at $g$. The left quotient works with inequalities reversed. This also proves that the limit asked about in PC-837 is exactly $`e'_-(g)-e'_+(g)`$. Expectations of translation-invariant infinite states enter $K$ by restricting to boxes and closing the boundaries at vanishing cost per spin.

The following are the certified inputs, proved below. Each lower bound is for $e(t)$.

| $t$ | Strict lower bound $-c_t$ |
|---:|---:|
| 0 | $-0.691667$ |
| 0.32 | $-0.593226$ |
| 0.41 | $-0.583293$ |

For $g\ge0$, each of the following six affine functions bounds $10^6 e(g)$ from above. Write $U(g)$ for their minimum divided by $10^6$.

```math
\begin{array}{r}
-360738 -284790g\\
-294815 -383141g\\
-257804 -434311g\\
-230068 -470160g\\
-211992 -492223g\\
-189666 -517928g
\end{array}
```

For every $(a,b)\in K$, $a\ge e(0)$ and $b\ge e(0)$. The latter follows by splitting distance-two bonds into the four coordinate parity classes, each an ordinary nearest-neighbor square torus of side $L/2$. The limit above works for odd sizes too. Equivalently one can apply the same local $g=0$ certificate with all offsets doubled.

Consequently, throughout $[0.65,0.90]$,

```math
 -0.691667 < e'_+(g)\le e'_-(g)
 < \min_{t\in\{0,0.32,0.41\}}\frac{U(g)+c_t}{g-t}.
 \tag{1}
```

Indeed for an active pair, $e(t)\le e(g)-(g-t)b$. At $g=0.75$ the third circuit gives $e(0.75)\le-0.58353725$. Subtracting the lower bound at $0.41$ and dividing by $0.34$ gives the claimed negative slope. The small energy difference is why the residual estimates in the proof matter.

Let $`V(x)=e'_-(x)-e'_+(0.90)`$. By monotonicity of one-sided slopes, any finite sum of jumps in $[x,0.90]$ is at most $V(x)$, by telescoping. The same holds for the supremum of these sums. In particular this bounds both a single putative kink and the total jump size even when smooth curvature is also present.

| $x$ | Strict upper bound on $e'_-(x)$ | Strict upper bound on $V(x)$ |
|---:|---:|---:|
| 0.65 | 0.143560 | 0.835227 |
| 0.70 | 0.069930 | 0.761597 |
| 0.74945 | $-0.000015$ | 0.691652 |
| 0.75 | $-0.000718$ | 0.690949 |
| 0.757 | $-0.009465$ | 0.682202 |
| 0.80 | $-0.058725$ | 0.632942 |
| 0.84 | $-0.098061$ | 0.593606 |
| 0.90 | $-0.147975$ | 0.543692 |

In particular, a positive $\delta$ certified by $`2e(g)-e(g-h_n)-e(g+h_n)\ge\delta h_n`$ for a sequence $h_n\downarrow0$ would have to be smaller than the variation bound for any $x$ at or below the putative kink. The slope bounds propagate to larger $g$ by concavity. Also every minimizing pair in the full interval has $`a< -0.0333`$. Indeed $`a=e(g)-gb<U(g)+0.691667g`$, and the last circuit plus this linear correction is increasing and equals $-0.0333009$ at $0.90$.

For an elementary benchmark, write $T$ for the sum of four spins neighboring a central spin in either bond graph. Then $T^2\le6I$ by the pair bound, and $D=\boldsymbol\sigma_0\cdot T$ satisfies $D^2+D=T^2$ by Pauli multiplication and $`[T_x,T_y]=iT_z`$ cyclically. Thus $D\ge-3I$ and summing the stars with the double counting removed gives $a,b\ge-3/4$. A product of independent $2\times2$ square singlets gives $e(g)\le-1/2$. In each square take the two diagonal pairs in spin one and couple these to total spin zero. Their spin dot product is the sum of the four edge terms and equals $-2$. All inter-square terms vanish by zero single-spin means. These estimates alone give $V(0.65)\le3/4+(1/4)/0.65=59/52$, with no negative sign conclusion at $0.75$. Even using the six certified upper lines with the star lower bound would only give $`3/4+(0.75+U(0.65))/0.65>1.06`$ as the upper estimate.


## Proof of the three lower bounds

The witness is a sum of local squares up to a small, explicitly bounded remainder. The matrices are supplied as integer factors. No semidefinite solver, eigenvalue tolerance or conjecture about representability of local moments enters the verification.

### Symmetry and moment bookkeeping

On a sufficiently large torus take any state and average over translations, square symmetries, simultaneous spin rotations and time reversal. These preserve the two energies. Spin rotation averaging may equivalently use a uniformly oriented orthonormal frame, choosing the first axis uniformly on the sphere and the next uniformly on its perpendicular circle. Time reversal is simultaneous conjugation by $iY$ at every site together with complex conjugation in the $Z$ basis. It negates each Pauli matrix. Products on distinct sites are Hermitian with real expectations, so odd-length words average to zero. It suffices to prove the bound on these averaged states. Supports below fit without identifications on the tori in the limit.

Multiply Pauli words before taking expectations, using $\sigma_j^2=I$, $XY=iZ$ and cyclic permutations, with the sign reversed in the opposite order. Afterward there is at most one Pauli per site. For an even word any odd axis multiplicity forces expectation zero by a $\pi$ spin rotation about a suitable coordinate axis. Axis permutations preserve the remaining moments since signs can be chosen to make a proper rotation and all counts are even.

Here is a useful exact compression for words of length $2k\le6$. For a pairing of the sites use the moment with a different axis assigned to each pair, the same axis on its two sites. Then the moment of any given word equals the sum of these paired moments over all pairings that match equal axes. This includes the empty word, of value one. To see the identity, if all occurring axes occur twice there is a unique matching. Otherwise an axis occurs $2r$ times with $r\ge2$ and an unused axis is available. Rotate the first axis into the sum of itself and the unused one divided by $\sqrt 2$. Multiplying the expanded identity by $2^r$ and moving the two unmixed terms to the left gives $2^r-2$ times the original moment. The other nonzero terms split the $2r$ indices into two nonempty even sets, increasing the number of used axes. Apply induction to these terms. Each original matching occurs $2^r-2$ times since the $r$ pairs have exactly that many nonconstant binary assignments. This proves the identity.

For length eight, retain the word itself up to axis permutation, without a pairing expansion. In all cases identify translates and square images. For paired moments only the unordered partition into unordered pairs matters. For eight-letter words order the transformed sites and rename axes in order of first occurrence. The verifier uses lexicographically minimal keys after subtracting the least site in each image. Every retained variable is an actual Pauli expectation of absolute value at most one.

### Operators in the certificate

Use coordinates in $`\{-2,-1,0,1,2\}^2`$ with lexicographic order. Distances in the selection rules below are **squared** Euclidean distances. Write

```math
 D_{ab}=\sum_{\alpha=X,Y,Z}\alpha_a\alpha_b,\qquad
 C_{ab}=X_aY_b-Y_aX_b .
```

The scalar list consists of $I$ and $D_{ab}$ with $`a<b`$ at distance at most 4. The second list consists of

* $i Z_a$ on each site,
* $C_{ab}$ on the same pairs as for $D$,
* $`i Z_a D_{bc}`$ for each allowed triple, taking each distinguished site $a$ and ordering $`b<c`$,
* $`C_{ab}D_{cd}`$ for each allowed quadruple, choosing each two-element subset as the ordered $`a<b`$ and ordering the rest $`c<d`$.

Here $i$ multiplying an operator is the imaginary unit. Enumerate the subsets and the inner choices lexicographically within each type. A specification $(r,d,s,q)$ admits triples with squared radii at most $r$, maximum squared separation at most $d$ and sum of the three squared separations at most $s$. Quadruples lie in $`\{-1,0,1\}^2`$ and have sum of the six squared separations at most $q$.

We give the orbit rule to specify the factors unambiguously. For the scalar list use sign triple $(+,+,+)$. For the second list take five groups, in order

```math
 (+,+,+),\quad (+,+,-),\quad (-,-,+),\quad (-,-,-),\quad (+,-).
```

The first two signs are the multipliers for negating the first and second spatial coordinates. The third is for interchanging the coordinates. If it is absent use only the four independent sign flips. Each choice is a group character since in the eight-element case the first two signs are equal. On a label $u$, apply each transformation, flipping coordinates before interchanging, multiply by the character, restore ordered pairs and include a minus sign for reversing $C$. Sum like terms. Keep only lexicographically least representatives of orbits, skipping zero sums. Divide by the coefficient of the representative to obtain $P_u$. Each surviving coefficient is $\pm1$ since stabilizer contributions either cancel or agree. The representative has coefficient $+1$.

All $P_u$ in one group transform by its character. With $O_u$ the unprojected operator of the representative and $m_u$ its orbit size this gives

```math
 \mathrm{Re}\langle P_u^\dagger P_v\rangle
 =m_u\mathrm{Re}\langle O_u^\dagger P_v\rangle .
```

Indeed each signed term on the left contributes equally by applying the inverse spatial transformation to both operators. This justifies reducing the left orbit in the verifier.

For each group the supplied integer array $F$ has one row per kept representative in the above order. With $N=10^{12}$, expand

```math
 \mathcal Q=\sum_{\text{groups}}\sum_j
 \left\langle
 \left(\sum_u (F_{uj}/N)P_u\right)^\dagger
 \left(\sum_v (F_{vj}/N)P_v\right)
 \right\rangle\ge0 .
```

Since the factors are real, the expansion uses row dot products times the real Gram entries, doubling the off-diagonal terms. In the averaged state the energy at $t$ is
$`\frac32(m_1+t m_2)`$ where $`m_j=\langle X_0 X_{(j,0)}\rangle`$. This uses two forward bonds, three spin axes and the $1/4$ normalization. Subtract these two coefficients from the expansion. Write the result as

```math
 \mathcal Q-\langle A_L+t B_L\rangle
 = C + \sum_\nu r_\nu m_\nu .
```

Thus the energy is at least $`-C-\sum_\nu |r_\nu|`$. Only the exact coefficient expansion and the Pauli norm bound are needed.

| $t$ | Specification | Rows in the six groups | Columns in the six factors | $C$ rounded up | $`\sum_\nu \lvert r_\nu\rvert`$ rounded up |
|---:|---|---|---|---:|---:|
| 0 | 4,5,10,16 | 19,108,104,95,92,200 | 3,15,14,14,14,32 | 0.691664069 | 0.000002592 |
| 0.32 | 4,5,10,16 | 19,108,104,95,92,200 | 2,17,15,16,16,32 | 0.593224702 | 0.000000295 |
| 0.41 | 5,5,10,32 | 19,216,213,204,202,423 | 2,34,33,30,33,66 | 0.583287223 | 0.000005238 |

Each row gives the claimed strict bound already on sufficiently large tori and hence in the limit, since the displayed upper sum lies strictly below $c_t$. The dual factors were found by numerical semidefinite optimization followed by least-squares adjustment to reduce coefficient errors. The integer witnesses permit independent checking even when the search itself only converges approximately.


## Proof of the circuit bounds

Use tori of side $2M$ with $M\ge 4$, divided into $M^2$ cells of side two. In each cell the bits, from most significant to least significant, represent $(0,0),(1,0),(0,1),(1,1)$ in that order. Write $X,Y,Z$ for Pauli matrices and $J=iY$. In the following formulas all entries of the circuit data in the verifier are divided by $N=10^{12}$.

Each of the six lists contains 16 real input amplitudes $w$, two real numbers $(C,S)$, a complex $16\times16$ array $R$ and a complex $16\times16$ matrix $U$. The two complex arrays are in row-major order with alternating real and imaginary parts. First consider ideal data. Normalize $w$ by its Euclidean norm. Take $C=\cos\phi$, $S=\sin\phi$, take all entries of $R$ to have unit modulus and take $U$ unitary. Apply the following operations.

1. Start with independent cells, each in state $w$. Apply a diagonal unitary across each horizontal cell edge directed to the right. Its **bra** phase on labels $a,c$ is $R_{ac}$, so its ket phase is the conjugate. Use the same rule upwards with the array obtained by exchanging the two middle bits of both labels. All these operations commute.
2. Apply $U$ separately to every cell.
3. Rotate each physical spin about $y$ by $\phi(m+n)+\pi(x+y)$ for cell $(m,n)$ and bit position $(x,y)$ within that cell. Here a rotation by $\theta$ acts on spin expectations by the rotation matrix with $xz$ block $`\left(\begin{smallmatrix}\cos\theta&\sin\theta\\-\sin\theta&\cos\theta\end{smallmatrix}\right)`$ and with $y$ unchanged.

The last rotation need not have a commensurate pitch. Omitting the effect of wraparound in computing relative rotation angles changes the energy per spin by $O(1/M)$ since only $O(M)$ bonds are affected and their norms are bounded. The bulk value therefore gives an upper bound on the thermodynamic energy. This is a trial state construction with no assertion of spiral order in an energy minimizer.

Here is the exact local contraction used to evaluate it. In directions $d=0,1,2,3$ (right, left, up, down) set $T_d$ equal to the horizontal array, its transpose, the vertical array and its transpose, respectively. Define

```math
 F_d(a,b)=\sum_k w_k^2 T_d(a,k)\overline{T_d(b,k)},\qquad
 P_D(a,b)=w_aw_b\prod_{d\notin D} F_d(a,b).
```

The first index is the bra. A single-cell observable $O$ has expectation
$`\sum_{a,b}P_\emptyset(a,b)(U^\dagger O U)_{ab}`$ before the final rotations. For a pair in direction $d=0,2$, replace $P_\emptyset$ by

```math
 P_{\{d\}}(a,b)P_{\{d+1\}}(c,f)
 T_d(a,c)\overline{T_d(b,f)}
```

and multiply the two transformed observable entries at $a,b$ and $c,f$. Indeed, phases acting only on exterior cells cancel. Each external neighbor is then summed independently because two adjacent cells in the square grid have no common external neighbor. This proves the formulas even for entangled cells.

For internal nearest-neighbor edges the Pauli bilinear is $`-(X_i X_j+J_i J_j+Z_i Z_j)`$. Across cells use

```math
 \eta (C X_i-S Z_i)X_j-J_i J_j+
 \eta (S X_i+C Z_i)Z_j .
```

Here $\eta=-1$ on nearest bonds and $+1$ on third-neighbor bonds. This follows from the relative rotations and $`J_i J_j=-Y_i Y_j`$. The internal edges are $01,02,13,23$. The outgoing nearest edges are $10,32$ to the right and $20,31$ upwards. All four matching positions couple at distance two in each forward direction. Divide both bond sums by 16, accounting for four physical spins per cell and $\mathbf S=\boldsymbol\sigma/2$. Denote the computed nearest and third-neighbor results by $A,B$.

### Certifying the rounded data

The verifier uses exactly normalized input weights via the integer denominator $`\sum_k w_k^2`$ (before rescaling). It checks, with $\epsilon=10^{-9}$,

```math
 |C^2+S^2-1|\le\epsilon,\qquad
 \max_{a,c}\big||R_{ac}|^2-1\big|\le\epsilon,\qquad
 \|U^\dagger U-I\|_\infty\le\epsilon
```

where the last norm is the maximum absolute row sum, upper bounded using the sum of absolute real and imaginary parts. Normalize the angle pair and each phase to length one. Replace $U$ by its unitary polar factor. Each replacement changes the corresponding vector or operator by at most $\epsilon$ in Euclidean or operator norm. For $U$ this follows from the singular values lying in $[\sqrt{1-\epsilon},\sqrt{1+\epsilon}]$ by the row bound for the Hermitian defect. These replacements specify valid ideal data.

For a single bond the reduced formula uses at most seven two-cell phases and two copies of $U$ on the ket and as many on the bra. For a pair the seven phases consist of six external gates and one shared gate. The rounded contraction is evaluated **after** removing exterior unitaries for the ideal circuit, so errors accumulate only on this finite set. Each of the three rotated Pauli products has norm at most $1+\epsilon$ and changes by at most $\epsilon$ on correcting $(C,S)$, since $X,Z$ anticommute. Telescoping the product, each summand changes by at most $19\epsilon(1+\epsilon)^{18}$. Thus the error per bond type per spin is bounded by
$`2(3/4)19\epsilon(1+\epsilon)^{18}<10^{-6}`$.
Consequently $A+10^{-6}+(B+10^{-6})g$ is a rigorous affine upper bound for $g\ge0$. All contractions use Gaussian integers with the common denominators restored at the end. For example, with $Z_w$ the sum of squares of the input integers, the internal numerator has denominator $16(Z_wN^2)^5$ including the spin and cell normalization. A cross-cell numerator has denominator $16(Z_wN^2)^8N^3$ from eight input cells, seven phases on each side, two local matrices on each side and one relative rotation. Display rounding plays no role in the inequalities.


## Reproduction and scope

The accompanying standalone verifier embeds all numerical witnesses. Its data blocks contain little-endian signed 64-bit integers, compressed with zlib and encoded in base85. The scalar and five other factors for each lower certificate are concatenated in row-major order. Only the data are compressed. All calculations after unpacking use exact integers or rational numbers.

Run the following command from the delivery directory with an ordinary Python 3 interpreter.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 verify_all.py > verification_output.txt
```

The script checks the lower expansions, norm and energy bounds for the six circuits, and the rational consequences in (1). It rejects optimized Python execution and tests rejection of a tighter unsupported lower claim and a phase set to zero. The symmetry identities, local circuit interpretation and passage to infinite volume are mathematical arguments above. The remaining question is whether the range of active slopes has **positive** width anywhere in the proposed interval. A strict sign for the whole range and an upper bound on its width leave that question open.
