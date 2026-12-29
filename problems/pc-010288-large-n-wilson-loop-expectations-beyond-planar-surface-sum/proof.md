# A finite surface sum for two-dimensional Wilson loops at every coupling

**PC-010288 · Partial Result · part (ii)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Choose a spanning tree in the planar dual, rooted at infinity. At each tree crossing a cyclic sequence of incoming sides determines exactly where copies of the next plaquette can occur. A repetition of direction makes one square. A change of direction makes none. The weight of the whole sequence is one mixed free cumulant. Off the dual tree the ordinary signed Catalan weights suffice. This gives a finite sum of genus-zero edge-plaquette maps for each walk, including walks with opposite traversals and arbitrary self-intersections. The sum is independent of the tree even as a polynomial in the face moments.

We also give a quantitative refinement limit. After matching the one-winding tension, the leading error in the planar limit is quadratic in the microscopic area. For any fixed string on a fixed coarse grid the two-parameter error after including that correction is $O(N^{-2}+s^3)$, where $s$ is the matched microscopic area. This includes simultaneous limits with no restriction on the relative rates.

## 1. Statement and local rules

Write $\operatorname{tr}=\operatorname{Tr}/N$. Use free boundary conditions, one Haar variable per undirected bond with inversion on reversal, and density proportional to

$$
 \prod_p \exp\{2N\beta \operatorname{Re}\operatorname{Tr} Q_p\},
$$

where $p$ runs once over the geometric unit squares present in the finite graph. This counts both orientations as in the question. Consider any finite string $\mathcal L$ of fixed closed lattice walks in $\mathbb Z^2$, with repeated steps and spurs allowed, and any increasing exhaustion by finite subgraphs. Choose a filled rectangular grid $R$ containing the walks. It is eventually present.

Here are all numbers needed for a square. Put $m_0=1$, $m_{-n}=m_n$ and, for $n\ge1$,

$$
 m_n=
 \begin{cases}
 \beta\,{\bf1}_{n=1},&0\le\beta\le1/2,\\[2mm]
 \displaystyle\sum_{j=0}^{n}(-1)^j
 \frac{n}{n+j}\binom{n+j}{2j} C_j t^j,
 &\beta>1/2,\quad t=(2\beta)^{-1},
 \end{cases}
 \qquad C_j=\frac{1}{j+1}\binom{2j}{j}.                    \tag{1}
$$

For negative $\beta$ use $(-1)^n m_n(|\beta|)$. For a nonempty cyclic list of signs $\epsilon$ define $c(\epsilon)$ by triangular inversion

$$
 m_{\sum_i\epsilon_i}
   =\sum_{\pi\in NC(k)}\prod_{B\in\pi} c(\epsilon|_B),
 \qquad k=|\epsilon|.                                      \tag{2}
$$

Here $NC(k)$ consists of set partitions with no two blocks interlacing on the circle. The one-block term has coefficient one. The weights are cyclically invariant by induction, and also invariant under reversing the list. For example $c(+,-)=1-m_1m_{-1}$ and $c(+,+)=m_2-m_1^2$.

### The maps

Fix a spanning tree $D$ of the dual of $R$ (including the exterior vertex), rooted at the exterior. Denote the primal edge crossing the parent arc of square $p$ by $e_p$. The other primal edges form a spanning tree $T$. Indeed, a primal circuit of such edges would cut off a dual vertex from the exterior, and the count follows from Euler's formula.

Use a connected oriented spherical map with faces colored yellow and blue, each edge separating the colors. Equivalently, take the following connected bipartite **dual ribbon graph**. Each vertex has a specified cyclic order. Thicken the graph compatibly with these orders and cap its boundary circles. Require a sphere.

* One yellow vertex is distinguished, with ordered sides spelling the walk $\ell$, with its first side marked. Every other yellow vertex spells a square of $R$, in either sense, once around. Arbitrarily many copies are initially allowed.
* Each side is an edge of the ribbon graph, incident at its other end to a blue vertex labeled by that lattice bond. The directed labels read **at the yellow ends** must alternate forward and backward around the blue vertex.
* At a blue vertex over $e_p$ call an incidence **new** if its yellow end is a copy of $p$. All other incidences are **old**, coming from the marked vertex or copies of the parent square. Require at least one old incidence and no two cyclically adjacent new incidences. Give this vertex weight $c_p(\epsilon)$, using the directions of just the old incidences with respect to any fixed orientation of $e_p$. For (1) the orientation does not matter.
* At a blue vertex over a bond of $T$, give degree $2r$ weight $(-1)^{r-1} C_{r-1}$. There is no old/new restriction here. Yellow vertices have weight one.

Take isomorphism classes preserving the orders, labels and root. Each counts once. In permutation terms the sides have yellow and blue rotations $a,b$. Connectedness is transitivity, and the sphere test is

$$
 \#a+\#b+\#(ab)=2+\#\{\text{sides}\},                         \tag{3}
$$

where $\#$ on permutations counts cycles. The tail of side $i$ equals the head of $b(i)$ and thus the tail of $ab(i)$. So every map vertex has a well-defined lattice label. In the primal picture the internal yellow faces map homeomorphically to squares and each blue polygon maps to one bond, with alternating boundary. Excising a small open disk inside the marked face and extending its boundary walk across the collar gives a spanning disk, even for a non-simple facial walk. These are edge-plaquette maps in the sense of [1, §2], with a different selection and weighting.

**Theorem 1.** Let $F_{R,D}(\ell)$ be the sum of the products of the blue weights above, with value one on the empty walk. Then

$$
 \lim_{N\to\infty}\mathbb E\prod_{\ell\in\mathcal L}\operatorname{tr}Q_\ell
     =\prod_{\ell\in\mathcal L}F_{R,D}(\ell).                         \tag{4}
$$

For each $\ell$ of length $L$ there are at most $L$ copies of each square in any summand. In particular this is a finite sum throughout both phases and at criticality. It requires no choice between different conventions for convergence of the original small-coupling expansion.

More generally the formula works for independent central plaquette increments whose normalized moments converge in probability to constants, possibly different at different squares. Here central means invariant under conjugation. For non-symmetric laws orient $e_p$ so that it starts the chosen positive traversal of $p$ and use the corresponding moments in (2). For fixed $R$ the result is independent of $D$ as a formal polynomial in the separate variables $m_{p,j}$, $0<|j|\le L$, with $m_{p,0}=1$.

Here a loop that visits a bond in both directions uses a single common edge variable. The proof occupies §§2–5. Sections 6–7 give the refinement theorem and its proof.

## 2. Reduction to a fixed rectangle and independent variables

Every square outside $R$ can be joined in the full dual lattice to infinity avoiding $R$ and crossing no bond of $R$. For the finitely many present outside squares take a forest of paths toward absent squares, for instance by distance to absence in this exterior dual. In increasing distance order integrate the edge toward the parent. It is in exactly one remaining action factor, occurs just once there, and does not occur in the observable. Haar invariance makes the integral a scalar that cancels between numerator and denominator. Remaining unused edges integrate to one. This proves the reduction at each $N$, even with holes and additional edges in the exhaustion.

In $R$ let $d_p$ be the other three sides from the tail to the head of $e_p$, and set

$$
 U_p=Q_{e_p}Q_{d_p}^{-1}.
$$

Change variables at the pivots $e_p$ in parent-first order. No later face uses an earlier pivot. The substitution is a Haar translation conditional on the remaining variables, and cyclicity of trace puts the face factor in $U_p$ alone. Thus the $U_p$ are independent central matrices with the one-square laws, independent also of the ordinary Haar matrices on $T$. To read a word one may substitute

$$
 e_p^+\longmapsto U_p d_p,\qquad
 e_p^-\longmapsto d_p^{-1} U_p^*.                            \tag{5}
$$

Here and below a path in a product denotes its holonomy. The order of (5) terminates. One can also set all $T$ edges to identity by vertex gauge transformations chosen using only their values. Conditional on them, the $U_p$ are independently conjugated and keep their laws.

## 3. One-square law with the normalization checked

We include a derivation to fix the factor of two at the transition [3]. By the Weyl integration formula the eigenangle density relative to product uniform measure is proportional to

$$
 \exp\{2N\beta\sum_i\cos\theta_i\}\prod_{i<j}|e^{i\theta_i}-e^{i\theta_j}|^2.
$$

Indeed at a diagonal matrix with distinct eigenvalues the differential of conjugation on the off-diagonal $(i,j)$ plane multiplies areas by the squared eigenvalue distance. The diagonal angle coordinates have constant volume, and the ordering and eigenbasis factors are constant after integration. The repeated-eigenvalue locus is null as the zero set of a nontrivial real analytic discriminant. The limiting energy to maximize on circle probabilities is

$$
 J(\nu)=2\beta\int\cos\theta\,d\nu+
        \iint\log|e^{i\theta}-e^{i\phi}|\,d\nu\,d\nu .
$$

The interaction equals $-\sum_{n>0}|\widehat\nu(n)|^2/n$. Indeed expand $\log|1-r e^{ix}|$ for $r<1$ and take $r\uparrow1$. It is bounded above by $\log 2$ and below by $\log|1-e^{ix}|+\tfrac12\log r$, which justifies the limit also at infinite negative energy by reverse Fatou. This gives strict concavity on finite-energy probabilities. For $0\le\beta\le1/2$ completing the square gives density $(1+2\beta\cos\theta)/(2\pi)$.

For $\beta>1/2$ put $x=\sin(\theta/2)$ on $[-\pi,\pi]$. Use the symmetric candidate whose pushforward has density

$$
 \rho_t(x)=\frac{2}{\pi t}\sqrt{t-x^2}\,{\bf1}_{|x|\le\sqrt t}.
$$

Pairing $\phi$ and $-\phi$ gives the one-point variational potential (half the first variation)

$$
 \beta(1-2x^2)+\log 2+\int \log|x-y|\rho_t(y)\,dy .
$$

The Cauchy transform of $\rho_t$ is $2(z-\sqrt{z^2-t})/t$ with the root asymptotic to $z$. This follows by the beta integral giving moments $C_j(t/4)^j$ of even order $2j$, then summing the Catalan series and continuing off the interval. The derivative of the log potential in the interior is the real boundary value $2x/t$ (subtract the value of the density at $x$ locally to evaluate the principal value). Hence the displayed potential is constant on the support and decreases outward on either side, with continuity at both endpoints. Concavity proves optimality against **all** competitors, since the first variation is evaluated pointwise on the circle. Expanding $\cos(2n\arcsin x)=\sum_{j=0}^n(-1)^j\frac{n}{n+j}\binom{n+j}{2j}(4x^2)^j$ by the cosine recurrence gives (1). Rotation by $\pi$ covers negative coupling.

For completeness the empirical law concentrates at this maximizer $\nu_*$. On any closed set of measures the upper bound for $N^{-2}$ times the log of the unnormalized integral is, in the limit superior, at most the supremum of $J$. To see this replace the logarithm by its maximum with $-K$, including the diagonal at cost $K/N$, then let $K$ increase. The continuous truncated functionals decrease on a compact set, so their suprema decrease to the desired supremum by a subsequence of maximizers. For the denominator restrict to the support and change to product $\nu_*$. Jensen's inequality yields a lower bound tending to $J(\nu_*)$, since the interaction has factor $1-1/N$ and the relative entropy cost is $H(\nu_*|\mathrm{uniform})/N$. Both candidate densities are bounded and have finite energy. Uniqueness now gives convergence in probability, hence in every finite $L^p$ for normalized moments. This also proves the Haar case at $\beta=0$.

## 4. The two trace identities used in the enumeration

### 4.1. Independence at large rank

For a fixed family as in §2, normalized word traces converge in probability to the tracial moments of free unitaries with the indicated marginal moments. Here is one proof. Add one independent conjugation-invariant matrix at a time, conjugating the added one by an extra independent Haar $H$. Center polynomials in the added matrix and in the previous family by their own sample normalized traces. Conditional on the original matrices, an alternating trace

$$
 \operatorname{tr}(H A_1 H^* B_1\cdots H A_r H^* B_r)
$$

with each factor $A_i,B_i$ centered and uniformly bounded in operator norm has second absolute moment $O_r(N^{-2})$ for fixed norm bounds. Indeed in the trace times conjugate trace there are $k=2r$ pairs of $H,H^*$. In the unitary integration formula [4, Cor. 2.4 and Prop. 2.6] each pair of permutations contributes a Weingarten factor $O_k(N^{-k})$ and the normalization $N^{-2}$. Index identifications make disjoint traces of the $A$-factors and disjoint traces of the $B$-factors, including adjoints. Explicitly, one permutation pairs the inner indices on the two sides of the $A$'s, the other pairs the outer indices with the two trace cycles inserted on the $B$ side. Each family has $k$ factors used once. A singleton trace vanishes, so each family contributes at most $k/2$ unnormalized traces of size $O(N)$. This proves the estimate.

For clarity, the integration estimate just used follows from a finite Gram matrix. Averaging conjugation by $H^{\otimes k}$ projects orthogonally onto the commutant, spanned for $N\ge k$ by the tensor permutations. To see the spanning assertion, an operator commuting with all such tensor powers also commutes with $M^{\otimes k}$ for every matrix $M$ by differentiation, complex linearity, exponentiation and continuity. Diagonal phases force its value on $e_1\otimes\cdots\otimes e_k$ to be a linear combination of permutations of this vector. Applying arbitrary $M$ proves the assertion on all simple tensors. The permutation Gram matrix has entries $N^{\#(\sigma^{-1}\pi)}$, hence is $N^k(I+O_k(N^{-1}))$. Writing the projection in this basis gives precisely the two index permutations with inverse Gram coefficients $O_k(N^{-k})$.

Expanding centers and combining neighbors from the same algebra gives the assertion by induction on word length. For an alternating centered word with ends in the same algebra, cyclically combine the ends and center their product, reducing length. These reductions uniquely specify the limit and are the defining vanishing rule for freeness. All traces of unitary words have modulus at most one, so products of traces converge in expectation to products of the limits. Denote the limiting trace by $\tau$.

### 4.2. Noncrossing rules

We recall the elementary cumulant argument behind the use of (2). For arbitrary entries define multilinear cumulants by the same recursion with the trace of their ordered product on the left. A unit in a block of size greater than one gives zero, by removing its singleton term and inducting. Replacing two adjacent entries by their product in a cumulant gives a sum over partitions of the expanded list which become one block upon joining these two positions. This follows by grouping the expanded moment according to the partition after the join and contraction. Blocks away from the contraction stay fixed, and induction identifies the sum for each proper contracted partition. The same grouping works block by block.

In a free family, the moment is the sum over noncrossing partitions having just one algebra per block, using its own cumulants. In fact this prescription respects multiplication of neighbors in the same algebra by the preceding contraction rule. It respects insertion of a unit, and vanishes on centered alternating lists because every noncrossing partition has an interval block, necessarily a singleton in a monochromatic partition of such a list. Uniqueness by the preceding reductions proves the prescription.

Consequently in $\tau(U^{\epsilon_1}W_1\cdots U^{\epsilon_k}W_k)$, with $U$ free from the $W$ algebra, fix a partition $\pi$ of the $U$ positions. Write $\sigma$ for its permutation with each block in forward cyclic order and $\gamma=(1\ \cdots\ k)$. Its contribution is

$$
 \prod_{B\in\pi}c(\epsilon|_B)
 \prod_{C\,\in\,\operatorname{Cycles}(\sigma^{-1}\gamma)}
        \tau\!\left(\prod_{i\in C}^{\to} W_i\right).
                                                               \tag{6}
$$

Indeed, draw each block as a star in the disk. The complementary regions carry the $W$ positions, with $i$ followed by $\sigma^{-1}(i+1)$, taking indices cyclically. The allowed partitions there sum independently to moments. This also permits empty words.

For Haar unitaries the only nonzero cumulants are alternating lists of length $2r$, of value $(-1)^{r-1}C_{r-1}$. Pure single-direction lists vanish by induction. For a mixed list contract an adjacent opposite pair. In length two its moment is one. In length greater than two the contracted cumulant is zero by the unit rule. Besides the full block, only two circular interval blocks separating the pair can join into one. By induction both must alternate and have even size, forcing alternation on the entire circle (each of the two intervals has opposite end signs). In length $2r$ this gives $h_1=1$, $h_r=-\sum_{j=1}^{r-1}h_j h_{r-j}$, as asserted.

## 5. From the trace identity to actual maps

Start with the marked yellow disk of the dual ribbon graph. Unattached sides are stubs. Each boundary component of the thickened partial graph has a cyclic list of stubs, initially just $\ell$. Read in the direction of the vertex rotations, so that one follows $a$ at yellow and $b$ at blue. At every stage the graph is connected and planar. Empty lists contribute one. A boundary circle with no current pivot stub passes unchanged to the next step.

Process $e_p$ in parent-first order. For each current boundary circle take all its stubs labeled by $e_p$ and choose a noncrossing partition of them. For each block put one blue star in the complementary disk, incident to its old stubs. Around the star the old cyclic order is the **reverse** of their boundary order. Between consecutive old stubs with equal direction put one new incidence, of the opposite direction, leading to a fresh yellow copy of $p$. Between unequal directions put nothing. These choices are forced by alternation and the prohibition on consecutive new incidences. This includes a one-element block, which produces one new square. The remaining three sides of each new square become stubs. The result is again planar and connected.

To check the actual paths, write one boundary as $e_p^{\epsilon_1}G_1\cdots e_p^{\epsilon_k}G_k$. Substitution (5) gives the interspersed words

$$
 W_i=d_p^{[\,\epsilon_i=+\,]}\, G_i\, d_p^{-[\,\epsilon_{i+1}=-\,]} .
$$

These are based at the tail of $e_p$. In (6), after $G_{j-1}$ comes a transition to $G_i$ where $i=\sigma^{-1}(j)$. The intervening path is

$$
 d_p^{-[\,\epsilon_j=-\,]}d_p^{[\,\epsilon_i=+\,]}
  =\begin{cases}
    d_p^{\epsilon_j},&\epsilon_i=\epsilon_j,\\
    1,&\epsilon_i\ne\epsilon_j
   \end{cases}                                                \tag{7}
$$

after path cancellation. In the case of two positive signs the boundary traverses the rest of the new square after a negative pivot side. With two negative signs the traversal is reversed. For unequal signs it passes directly to the next old stub at the same lattice vertex. This is exactly the boundary walk after attaching the stars. Cyclic cancellation across the start of a trace is permitted. In particular a mixed block cannot in general be replaced by a function of its size or total winding.

By §§2 and 4 the unused variables form a free family in the limit. Apply (6) separately to each resulting trace, without any independence assumption about different words in the remaining variables. After all pivots the remaining stubs have labels in $T$. On each boundary apply the monochromatic partition rule for the free Haar family, drawing one blue star for each alternating block with a common bond. This exhausts the stubs and gives exactly the stated weights.

**Inverse construction.** In any admissible completed graph, build the same connected subgraph starting at the root. When $p$ is reached all old incidences over $e_p$ are available, since their yellow vertices have already been included. All blue vertices there touch these old incidences. Every copy of $p$ is attached at exactly one such vertex through its unique $e_p$ side, and none could have been introduced earlier. Deleting everything still to come leaves the stars and pendant squares just described. A regular neighborhood of the pre-step connected graph in the sphere has disk complements. A star lies in one such disk, so it cannot link different boundary circles. Disjointness forces noninterlacing and the reversed order at the center, as is seen by following the two sides of each radial band. Pendant squares occupy exactly the slots in (7). The same disk argument recovers the final Haar stars. Conversely the cyclic orders so recovered determine the entire ribbon graph. Marking the initial side kills all automorphisms since it fixes the orbit of $a,b$. This proves a bijection, including maps with repeated vertices in their facial walks.

If $n_p$ counts copies and $l_p$ counts marked occurrences of $e_p$, then

$$
 n_p\le l_p+n_{\mathrm{parent}(p)},\qquad n_{\mathrm{exterior}}=0 .
$$

The bound follows from the available old stubs. The $e_p$ along an ancestor path are distinct, so $n_p\le L$. The total number of old stubs at a given pivot obeys the same bound. There are finitely many maps, and §4 proves (4).

Finally one may realize arbitrary circle probabilities by deterministic diagonal spectra tending to them with independent Haar conjugations. Equivalently, first use smooth central densities (smooth the conjugated spectra by independent small central noise). The change of tree for a fixed action follows from §2. In more detail, for each $N$ one can convolve with a smooth probability supported within operator distance $1/N$ of identity, with no effect on limiting moments. Thus tree independence holds for arbitrary limiting measures. The first $L$ positive complex moments fill an open neighborhood of zero by small real trigonometric perturbations of the uniform density. Taking negative moments as their conjugates amounts to an invertible complex-linear substitution of real and imaginary coordinates into the formal pairs. Polynomial identity on that real open set gives the claimed formal identity.

### Checks on the geometry and the transition

At $\beta=1$, for example, (2) gives $c(+,+,-,-)=11/256$ and $c(+,-,+,-)=-13/256$. In the first case the star carries two new incidences and in the second it carries none.

For a single square traversed twice, the two singleton stars and the one double-old star give $m_1^2$ and $m_2-m_1^2$ after the tree sums. Thus the result above the transition is $(1-t)^2$, whereas the small-coupling polynomial is identically zero. For a traversal immediately followed by its inverse the opposite pair can instead be one blue digon **with no square**. Its contribution $1-m_1m_{-1}$ combines with the two-singleton contribution to give one. In a two-square grid take the commutator of the neighboring square loops based at a shared vertex. With the common edge in $T$ and both outer pivots based at the shared vertex up to tree transport, it is a commutator of free increments. Its value is $2m_1^2-m_1^4$, since the two opposite pairings cross. The vanishing winding on each square does not determine the answer.

One can see the dependence of individual maps on the tree already in this commutator. Use two horizontally adjacent squares, both circuits counterclockwise from the lower shared vertex. Cross the two bottom edges with the dual tree. At $\beta=1$ the sum of 133 maps is $207/256$. Moving the right pivot to the far right vertical edge gives 151 maps with the same sum. The exact enumeration is detailed in §8.

## 6. Refinement and the first correction

Fix a finite rectangular coarse grid and a string on its edges. Subdivide into a rectangular fine square grid with $M_p$ microfaces inside coarse square $p$ (rectangular coarse faces work as well). Read each original edge along its subdivision. Boundary conditions are as above, with the entire refinement present. Write $P$ for the polynomial of Theorem 1 on the **coarse** grid, multiplied over the string. For $\beta>1/2$ set

$$
 t=\frac1{2\beta},\qquad s=-2\log(1-t/2),\qquad A_p=M_p s .
$$

For $n>0$ put $h=1+2w$ and define

$$
 \begin{aligned}
 H_n(A)&=\frac1n[w^{n-1}](1+w)^n e^{-nAh/2},\\
 J_n(A)&=\frac{A}{12}[w^{n-1}](1+w)^n e^{-nAh/2} w(1+w)h .
 \end{aligned}                                                  \tag{8}
$$

Extend by reflection of $n$, with $H_0=1,J_0=0$. In evaluating $P$ use $A=A_p$ for the variables of $p$. Write $DP(H)[J]$ for the coefficient of $x$ in $P(H+xJ)$.

**Theorem 2.** Uniformly for bounded $A_p$ as $s\downarrow0$, the finite-rank string expectation on the refined graph is

$$
 \boxed{\quad P(H)+s^2 DP(H)[J]+O(N^{-2}+s^3).\quad}             \tag{9}
$$

Constants may depend on the fixed string, coarse grid and area bound. In the planar limit the error reduces to $O(s^3)$. For a square mesh of spacing $\delta$ one can set $s=\delta^2$ exactly, i.e. $\beta=1/[4(1-e^{-\delta^2/2})]$. Whenever the coarse areas converge, simultaneous limits and both iterated limits agree for the fixed grid paths. For the mesh-first order the existence of the inner limit is proved in §7. Formula (8) gives the usual continuum simple-loop moments in [2, (1.27)] by expanding the exponential. The single winding gives $e^{-A/2}$ and the double winding gives

$$
 e^{-A}(1-A)+s^2 A e^{-A}/12+O(N^{-2}+s^3).
$$

So the planar order $s^2$ is sharp at positive area. No uniform claim is made for strings whose coarse combinatorial complexity grows.

### 6.1. Exact blocking

At finite $N$, integrating the interior of each coarse face puts the central convolution of $M_p$ one-square densities on its perimeter, up to constants. To see this, two disks with central densities on boundary products and a shared simple path with Haar product $V$ give the integral of $f(AV)g(V^{-1}B)$, equal to $(f*g)(AB)$ by translation. Extra variables along the shared path integrate out. Build a rectangle by successive squares along rows, where the shared path consists of one or two consecutive sides. Coarse edge products of disjoint Haar chains are themselves independent Haar under the reference measure. This proves blocking also when the observed walks backtrack. Use §2 on the coarse grid, gauging $T$ to identity. The observable is a fixed product of traces of a fixed word system in independent matrices $V_p$, each a product of $M_p$ independent Wilson increments. In particular at fixed refinement its large-rank value is $P$ evaluated on the moments of products of free copies.

### 6.2. A scalar calculation for those moments

For a variable $X$ with nonzero mean use

$$
 \psi_X(z)=\sum_{n\ge1}\tau(X^n)z^n,\qquad
 S_X(w)=\frac{1+w}{w}\psi_X^{\langle-1\rangle}(w)
$$

with compositional inverse. We include the short multiplicativity argument. For free $X,Y$ take $a=\psi_X^{\langle-1\rangle}(w)$, $b=\psi_Y^{\langle-1\rangle}(w)$, $F=(1-aX)^{-1}-1-w$ and $G=(1-bY)^{-1}-1-w$. Both are centered and $O(w)$. Direct multiplication gives

$$
 (1-aX)\left(1-\frac{FG}{w(1+w)}\right)(1-bY)
 =\frac{1-ab(1+w)XY/w}{1+w}.
$$

Invert and trace. On the left the inverse has trace $(1+w)^2$, since every other term after centering is alternating. Thus $S_{XY}=S_X S_Y$. Series reversion by Lagrange inversion yields

$$
 \tau((X_1\cdots X_M)^n)
  =\frac1n[w^{n-1}](1+w)^n S_X(w)^{-Mn}                       \tag{10}
$$

for free copies.

The symmetric density for $t<1$ in §3 gives, by summing the Poisson kernel and using the moments of $x^2$,

$$
 1+2\psi(z)=\frac{1+z}{1-z}\,
 C\!\left(\frac{-tz}{(1-z)^2}\right),\qquad
 C(v)=1+v C(v)^2,\quad C(0)=1 .
$$

Put $w=\psi(z)$, $y=(1-z)/(1+z)$ and $k=\log S(w)$ with real constant term. Then $hy+t(1-y^2)h^2/4=1$. Substituting $z=w e^k/(1+w)$ and canceling the common factor $h^2-1$ gives the exact local equation

$$
 t=\frac{2\sinh k}{h}-\frac{2(\cosh k-1)}{h^2}.
$$

The branch tending to zero is analytic near $(s,w)=(0,0)$ by the implicit function theorem. Since $t=2(1-e^{-s/2})$, comparison through cubic order gives

$$
 k=\frac{h s}{2}+\frac{h-h^3}{48}s^3+O(s^4)
   =\frac{h s}{2}-\frac{w(1+w)h}{12}s^3+O(s^4).
$$

In (10), $M=A/s$. At any fixed coefficient order the result is $H_n(A)+s^2 J_n(A)+O(s^3)$ uniformly for bounded $A$, by analyticity on a fixed small circle in $w$. Inverse moments agree by reflection. Polynomial substitution proves (9) at infinite rank. The absence of the linear correction uses the exact choice of $s$.

## 7. Rank-uniform comparison under refinement

We give the estimate because an error for a fixed word in microscopic plaquettes alone need not survive $M_p\to\infty$. In fact, for each fixed integer $r\ge1$ the difference between the finite-rank answer and its planar value **at the same refinement** is

$$
 O_r(N^{-2}+t^r)\qquad\text{if }\sum_p M_p t\text{ is bounded}.  \tag{11}
$$

### 7.1. A uniform small-increment bound

For one increment $U$ and any fixed $j\ge1$,

$$
 \mathbb E\operatorname{tr}|U-I|^j\le C_j' t^{j/2},
       \qquad 0<t\le1,\quad N\ge1.                             \tag{12}
$$

Here is a direct conditional proof that avoids any uniform asymptotic assumption on eigenvalues. Condition on all eigenangles but one, put $a=\sqrt t$ and $d_i=|1-e^{i\theta_i}|$ for the others. Up to normalization the remaining density is

$$
 e^{-N(1-\cos\theta)/t}\prod_i|e^{i\theta}-e^{i\theta_i}|^2 .
$$

On $[-a,a]$ the uniform average of each log distance is at least $\log\max(a,d_i)-C$. For $d_i\ge2a$ use the triangle inequality. Otherwise use that the fraction where the chord is $<a u$ is at most $C_0 u$ for $0<u<1$, by circle arc length. Integration of the negative log tail gives the bound. By Jensen’s inequality the normalizing integral with respect to Lebesgue measure is at least $2a e^{-C_1N}\prod_i\max(a,d_i)^2$. At $v=|\theta|/a$ the numerator is at most

$$
 e^{-2Nv^2/\pi^2}(1+v)^{2(N-1)}\prod_i\max(a,d_i)^2.
$$

Beyond a fixed numerical $v_0$ the density of $v$ is thus bounded by $e^{-Nv^2/\pi^2}$ upon enlarging $v_0$. This bounds every fixed scaled moment uniformly. Average over angles to obtain (12).

### 7.2. Expansion on a fixed trace space

Use formal products of normalized traces of words in the coarse $V_p,V_p^*$ of total length at most $L'$, the maximum needed after the tree substitution. Include the constant, identify cyclic rotations and ignore empty traces. There are finitely many such symbols. Evaluations on unitary inputs have modulus at most one. No linear independence at any particular rank is required.

Let $q=N^{-2}$. A single update $V_p\mapsto U V_p$, conditional on the coarse inputs, acts on the column of evaluations by

$$
 B_p(t,q)=I+\sum_{j=1}^r t^j B_{p,j}(q)                        \tag{13}
$$

up to a uniform entrywise error $O_r(t^{r+1})$, with all entries polynomial in $q$ independent of $N$. We prove this assertion explicitly.

Set $D_0=(U-U^*)/2$ and $E_0=(U+U^*)/2-I$, so

$$
 U^{\pm1}=I+E_0\pm D_0,\qquad 2E_0=D_0^2-E_0^2 .
$$

Give $D_0,E_0$ degrees $1,2$. Any product of normalized traces containing these letters to total degree $d$ among bounded unitary letters has expected absolute value $O(t^{d/2})$. Indeed $|D_0|\le |U-I|$, $|E_0|=|U-I|^2/2$. Apply normalized Schatten Hölder inside each trace with exponents $d$ and $d/2$ respectively, filling unused exponent by an identity, then (12). The case $d=0$ is immediate.

For the skew-Hermitian Lie algebra use an orthonormal real basis $\{X\}$ for $-N\operatorname{Tr}(XY)$ and derivative $\partial_X$ under $U\mapsto e^{vX}U$ at $v=0$. Haar integration by parts gives

$$
 \mathbb E[\langle X,D_0\rangle f]=t\mathbb E[\partial_X f],
 \qquad \partial_X D_0=(XU+U^*X)/2,                           \tag{14}
$$

since the log density is $N\operatorname{Re}\operatorname{Tr}U/t$ up to a constant. The contraction rule $\sum_X X_{ij}X_{kl}=-\delta_{il}\delta_{jk}/N$ follows by complexifying the trace pairing (or using matrix units). Hence

$$
 \sum_X\operatorname{tr}(X A X B)=-\operatorname{tr}(A)\operatorname{tr}(B),
 \qquad
 \sum_X\operatorname{tr}(X A)\operatorname{tr}(X B)=-q\operatorname{tr}(AB).
                                                                    \tag{15}
$$

Expand the updated word. For a term already carrying $t^j$, discard it if $2j+d\ge2r+2$ by the bound just proved. Eliminate $E_0$ using $2E_0=D_0^2-E_0^2$ until only $D_0$ remains or the term is discarded. Each replacement either increases degree or reduces the number of $E_0$ at the same degree. If a $D_0$ remains, expand one such occurrence as $\sum_X X\langle X,D_0\rangle$ and apply (14) to the rest, including the trace with the inserted $X$. The derivative acts only on the other $D_0$ occurrences. Expand $U,U^*$ there and contract the two $X$ insertions by (15). This raises $j$ by one and never increases the number of coarse letters. If the derivative has no target the term vanishes. Iterate. Each integration gains a power of $t$, so the procedure is finite even when the weighted degree stays fixed. Surviving terms are precisely of the type (13), with constant term the unchanged word. All discarded bounds have constants independent of the input and rank, since only boundedly many contractions with $0\le q\le1$ occur. This proves (13).

### 7.3. Accumulation

Start every $V_p$ at identity and use independent increments. Expectations of the evaluation column obey the recursion (13) with additive errors of norm $O_r(t^{r+1})$. In a fixed matrix norm subordinate to the maximum norm,

$$
 \|B_p(t,q)\|\le 1+C_r t,\qquad
 \|B_p(t,q)-B_p(t,0)\|\le C_r t q .
$$

For $M=\sum M_p$ steps, iteration and telescoping cost at most $C'_r e^{C_r Mt} M(t^{r+1}+tq)$. Thus the deterministic product at $q=0$ approximates the finite answer to $O_r(t^r+q)$. Holding the refinement fixed and sending rank to infinity in this same estimate compares that product to the exact planar answer to $O_r(t^r)$. Subtraction proves (11). Taking $r=3$ gives (9). For fixed rank, $r=1$ also gives existence as $t\downarrow0$ with $A_p$ tending to constants. Group the updates by face. Each matrix power converges to $\exp(A_p B_{p,1}(q))$ since $s/t\to1$, and the accumulated error tends to zero. Continuity at $q=0$ or (9) then identifies the iterated limit.

## 8. Verification and scope

The accompanying program uses rational arithmetic. For the two-square tests it numbers the horizontal bonds 1,2 along the bottom and 3,4 along the top, directed to the right. The vertical bonds 5,6,7 point up from left to right. It independently constructs the two rotations in (3). The signed excess of internal square copies is fixed by balance at the bottom edges. With the size bound of §5 this leaves finitely many choices of the two multiplicities at each square. The program labels those copies and divides by the factorial of each multiplicity, justified by the trivial rooted automorphism group.

At each bond two bijections, positive to negative and negative to positive, enumerate exactly the alternating rotations. Unused stubs are temporarily capped by leaves. Once all pivot rotations have been assigned the graph is connected by the old-incidence rule. Its regular neighborhood embeds in the final thickened graph, so a positive-genus partial choice can be discarded. The final tests use (3) and transitivity. The comparison calculation uses tree gauge and vanishing of centered alternating words, without any map generation. Unequal face laws and formal non-reflection-symmetric moment values test direction conventions.

Additional tests check (1), the critical join, (10), and the cubic Taylor coefficients giving (8). For (13)–(15) the program implements the trace splitting and joining algorithm on one-increment observables. At $q=0$ the target is the product from (1). At $q=1$ and net winding $n$ it is the series of $I_{|n|}(1/t)/I_0(1/t)$ from the circle integral [10]. The latter uses coefficients $a_0=1$, $a_j/a_{j-1}=((2j-1)^2-4n^2)/(8j)$ after removing the common exponential and square-root prefactor. Mutated rules must fail eight exact equality tests. These are finite checks of identities. The infinite-volume, large-rank and remainder arguments are analytic.

### Relation to earlier work

* The small-coupling map formula in [1] and two-dimensional analysis in [2] motivate the question. The selection rule here depends on a dual tree. We make no assertion of termwise agreement with their non-separability restriction, nor of absolute convergence of their original series at larger coupling.
* The one-square law [3], analytic methods for self-intersecting contours [5], lattice string weights [6], and free product calculus [7] predate this work. In particular [8, equations (32)–(34)] already organizes powers of simple loops by noncrossing plaquette visits and treats both phases. A calculation of such powers alone is insufficient to distinguish the construction here. The distinctive step is the incidence restriction and exact sphere-map bijection in §5 for mixed traversals on the original lattice, with a polynomial identity for changes of tree. The separate estimate (11) yields an explicit correction for arbitrary fixed coarse strings under joint refinement. The finite-rank representation-theoretic expansion in [9] uses different summation data.
* The argument in §2 uses that a pivot has only one remaining incident plaquette. This fails in general in higher dimension. **Part (i) remains unresolved here.** No determination of the convergence threshold in any dimension is required or claimed.

### References

1. [Surface sums for lattice Yang–Mills in the large-$N$ limit](https://arxiv.org/html/2411.11676v2), especially Definition 2.1 and Theorem 3.4.
2. [Surface sums in two-dimensional large-$N$ lattice Yang–Mills](https://arxiv.org/html/2508.13827v2), especially §1.6.
3. [Possible third-order phase transition in the large-$N$ lattice gauge theory](https://doi.org/10.1103/PhysRevD.21.446), Phys. Rev. D 21 (1980), 446.
4. [Integration with respect to the Haar measure on unitary, orthogonal and symplectic group](https://arxiv.org/pdf/math-ph/0402073), Corollary 2.4 and Proposition 2.6, [journal version](https://doi.org/10.1007/s00220-006-1554-3).
5. [Computation of the Wilson loop functional in two-dimensional U(∞) lattice gauge theory](https://doi.org/10.1016/0370-2693(81)91203-X), Phys. Lett. B 105 (1981).
6. [U(N) Gauge Theory and Lattice Strings](https://arxiv.org/abs/hep-th/9306110), §§4.4–4.6.
7. [On the multiplication of free $n$-tuples of non-commutative random variables](https://arxiv.org/abs/funct-an/9604011).
8. [Extended Body Propagators II](https://arxiv.org/abs/2612.21126), pp. 25–26, preprint, comparison only.
9. [Universal dualities for Wilson loops in lattice Yang–Mills](https://arxiv.org/abs/2604.16252), preprint, comparison only.
10. NIST Digital Library of Mathematical Functions, [10.32.3](https://dlmf.nist.gov/10.32.E3), [10.40.1](https://dlmf.nist.gov/10.40.E1) and [10.17.1](https://dlmf.nist.gov/10.17.E1), for the independent circle check.
