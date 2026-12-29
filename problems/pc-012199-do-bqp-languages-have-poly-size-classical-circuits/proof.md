# How small can the Schmidt tails of a quantum decision circuit be?

**PC-12199 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

We give a deterministic simulation theorem and a converse construction at the level of power laws. In a line circuit, charge each two-qubit gate the squared Schmidt tail past rank $r$ of the **true state just after the gate**, across the bond on which it acted. A total charge $B$ permits recovery of bounded-error decision bits in time polynomial in the circuit dimensions, $r$ and $2^{O(B)}$. The simulator needs only an upper bound on the charge. It uses oversampling in rank, unnormalized truncation and a family of shifted schedules. The theorem extends to arbitrary gates on pairs of wires with a sum over paths in a tree.

In the opposite direction, for every fixed $0<\alpha<1$, every BQP language has a uniform nearest-neighbor circuit of polynomial gate count $T$ whose state after every gate has squared distance at most $T^{-\alpha}$ from a product state supported on at most four computational basis strings. The circuit has one final output measurement and constant bias. A commutator accumulates a phase of order $1/m^2$ per cycle while keeping the flag-one amplitude $O(1/m)$ at the entrances to controlled computations. Thus even simultaneously imposing these small tails on *all* bipartitions and in the computational basis leaves the original containment problem intact.

We also give a finite-set characterization of a negative answer to PC-12199. On logarithmic batches from a common polynomial-size balanced set, every small quantum circuit would almost always either fail to give the right batch with high probability or incur large total charge, for each fixed tree. The set need not be efficiently found. Whether such sets exist for a BQP language remains open.

## 1. Model and statements

Use polynomial-time uniform circuits on the basis input $|x,0\ldots0\rangle$, with unitary gates from a fixed finite alphabet of one- and two-qubit gates and final computational-basis readout. Gate entries are computable to $b$ bits in time polynomial in $b$. The alphabet for the constructions is specified in §4. All charges refer to **elementary** gates in the stated alphabet. No promise on the input string is allowed in a language decision. The gap is success probability at least $2/3$ for each string. In a nonuniform assertion a polynomial bound is common to all lengths, and a circuit can be chosen independently at each length.

Write $w$ for width, $T$ for gate count, and $\psi_t$ for the exact state after gate $t$. Place the wires at distinct vertices of a tree $\mathcal T$ of maximum degree three with at most $2w$ vertices. Extra vertices have physical dimension one. An edge $e$ gives a bipartition. Write $p_{t,e,j}$ for the squared Schmidt coefficients in decreasing order, padded by zeros. For integer $r\ge1$ define

$$
 d_r(t,e)=\sum_{j>r}p_{t,e,j},\qquad
 B_r(x,\mathcal T)=\sum_{t=1}^T\sum_{e\in P_t}d_r(t,e),
 \tag{1}
$$

where $P_t$ is the tree path joining the gate's two vertices, empty for a one-qubit gate. In a nearest-neighbor line circuit this charges just the bond acted on. Put $N=\max(1,\sum_t |P_t|)$. For the basis version let $d_r^{\rm bas}(t)$ be the mass outside the $r$ most probable basis strings and $B_r^{\rm bas}=\sum_{t=1}^T d_r^{\rm bas}(t)$.

**Theorem 1 (simulation).** Given a circuit, tree, positive integer $r$ and positive integer stride $L$, a deterministic algorithm of bit cost $\operatorname{poly}(w,T,r,4^L)$ returns a bit for each designated output. On **each** input with $B_r\le L/4096$, it correctly returns every designated bit whose correct value has marginal probability at least $2/3$. The same holds with $B_r^{\rm bas}$ in place of $B_r$, without a tree. The algorithm need not test the inequality. More precisely, it produces $L$ subnormalized or slightly perturbed vectors $y_h$ in compressed form with

$$
 \frac1L\sum_{h=0}^{L-1}\|\psi_T-y_h\|^2
 \le B_r/L+2^{-16}.
 \tag{2}
$$

**Consequences.** For polynomial-size decision families, polynomial $r$ and $B_r=O(\log(n+2))$ on all inputs suffice for P/poly, even with a nonuniform tree per length. Take a polynomial upper bound on $r$ and an integer stride of order $\log(n+2)$ with a sufficiently large constant. With a uniform circuit and efficiently supplied tree this gives P. A tree chosen by a polynomial-size Boolean circuit from the input also suffices for P/poly. For a uniform polynomial-size line family, a pointwise bound $O(\log(T+2)/T)$ on the charged tails suffices for P when $T\ge1$. So does an $O(\log^2(n+2))$ bound on the sum of the corresponding von Neumann entropies in bits. Indeed $p_j\le1/j$ implies $d_r\log_2(r+1)\le H(p)$, and one may take $r=n+2$. The sum is over gate-path incidences, without charging idle cuts.

For arbitrary two-qubit connectivity, a balanced binary tree with wires at the leaves has fewer than $2w$ vertices and paths of length $O(\log(w+1))$. Thus for polynomial $r$, even without a layout hypothesis the pointwise condition $d_r=O(1/T)$ on **all** cuts suffices for P for a uniform polynomial-size family. Only the cuts of this one explicit tree are needed.

**Theorem 2 (coherent construction).** For any $L_0\in{\rm BQP}$ and fixed $0<\alpha<1$ there is a polynomial-time uniform family deciding $L_0$ with nearest-neighbor gates on a line, $T=\operatorname{poly}(n)$, $T\to\infty$, such that for every input and every elementary prefix there exists a normalized product vector $v$ supported on at most four basis strings with

$$
 \|\psi_t-v\|^2\le T^{-\alpha}.
 \tag{3}
$$

In particular $d_1(t,e)\le T^{-\alpha}$ for **every bipartition**, and $d_4^{\rm bas}(t)\le T^{-\alpha}$. A single vector works for all cuts at a given input and time. There are no intermediate measurements, resets, postselection, repeated external trials or classical decoding of a small bias.

Thus, under the single-run convention, a P/poly theorem for the families in (3) for **any one** fixed $\alpha<1$ in this range is equivalent to an affirmative answer to PC-12199. At exponent one the containment follows unconditionally, even with the logarithmic slack of Theorem 1. Also, for each fixed $q>1$ one can simultaneously make $\sum_t(\max_e d_1(t,e))^q$ and $\sum_t(d_4^{\rm bas}(t))^q$ tend to zero, by taking $\alpha>1/q$. For the first sum the maximum can range over all cuts. At $q=1$, a logarithmic bound on either sum gives deterministic simulation by Theorem 1 on a line. These are power-law statements. They leave a gap between logarithmic and arbitrarily small positive polynomial total charge.

Section 5 gives the nonuniform finite-set characterization. Section 6 places the results in context.

## 2. A comparison with the unknown exact trajectory

Use Euclidean norm on vectors and Frobenius norm on their matricizations. A superscript $\ast$ denotes conjugate transpose. We first bound a **single** truncation. Let $X$ be a unit vector written as a matrix across the current cut. Split its singular value decomposition as $X=A+F$, taking the first $r$ terms in $A$. Then $\|F\|_F^2=d_r$, and the nuclear norm of $A$ is at most $\sqrt r$ by Cauchy–Schwarz. Let $Y$ be the matrix actually being compressed, $\|Y\|_F\le2$. Suppose the output is $Z=Y-R$ with

$$
 \langle Z,R\rangle_F=0,\qquad \|R\|_{\rm op}\le3/\sqrt K.
 \tag{4}
$$

Keeping the largest $K$ singular values of $Y$ gives these conditions, even with ties. Section 3 implements sufficient conditions without exact singular vectors. Expanding the square yields

$$
\begin{aligned}
 \|X-Z\|_F^2-\|X-Y\|_F^2
 &=2\operatorname{Re}\langle X,R\rangle_F-\|R\|_F^2\\
 &\le 6\sqrt{r/K}+2\operatorname{Re}\langle F,R\rangle_F-\|R\|_F^2\\
 &\le 6\sqrt{r/K}+d_r .
\end{aligned} \tag{5}
$$

The head bound follows by inserting each singular vector pair of $A$ into $R$. The last step subtracts the nonnegative $\|F-R\|_F^2$. This negative residual term is why the simulator does **not** renormalize. The subspaces of $X$ and $Y$ need have no alignment. In the basis case use the same proof with the $\ell_1$ norm of the head and the $\ell_\infty$ norm of the deleted coordinates.

For each $h=0,\ldots,L-1$ do the following simulation from scratch. Maintain a separate counter on each edge, initially zero. Apply each gate, increment the counters on its path, and compress precisely those path edges whose new count is $h$ modulo $L$, in any fixed order. Use

$$
 K=2^{40}rN^2 .
$$

If the basis version is used, use one counter advanced by every gate and $N=\max(1,T)$. Each gate raises the basis support by at most a factor four. In the tree version each gate raises the bond dimensions on its path by at most a factor four and leaves the others unchanged. To see this, expand the gate in the four matrix units on the first qubit tensored with the corresponding two-by-two blocks on the second. Carry the common summand index along the path by copying it at internal vertices. A compression on an edge resets its dimension to at most $K$ without increasing any other dimension, as detailed below. Consequently all dimensions throughout are at most $D=K4^L$, including before a compression and at the two incomplete ends of a schedule.

Let $S_h$ be the sum of the exact charges at the selected incidences. Unitaries preserve distance. Consecutive compressions at the same time use the same exact state as comparator. In exact arithmetic, (5) telescopes to
$\|\psi_T-y_h\|^2\le S_h+6N\sqrt{r/K}$.
Allow now a perturbation of norm at most

$$
 \delta=2^{-24}/(1+T+N)
$$

at each gate and just before each compression. Each ideal compression is contractive in norm on its argument. Thus all simulator norms are bounded by $1+2^{-24}<2$, and each perturbation adds at most $7\delta$ to squared error by the triangle inequality. The total overhead is at most $6\cdot 2^{-20}+7\cdot 2^{-24}<2^{-16}$. Every incidence belongs to exactly one schedule, so $\sum_h S_h=B_r$, proving (2).

If $B_r\le L/4096$, at least three quarters of the offsets have $S_h\le2^{-10}$. Each such final vector is within $1/30$ of the exact vector, since $2^{-10}+2^{-16}<1/900$. For the projection $P$ onto output one, the difference between the two quadratic forms is at most $(1+\|y_h\|)\|\psi_T-y_h\|<1/10$. Threshold the unnormalized form at $1/2$ and take majority over offsets for each bit. This works simultaneously on every promised bit. The set of good offsets may change with the input.

## 3. Bit implementation without a spectral gap

Here are details to make the simulation a deterministic bit algorithm. They also justify the repeated use of (4) on computed matrices. All stored numbers can be complex rationals. Throughout this section dimensions, including products of a constant number of bonds, are polynomial in $w,T,D$. Approximate gate entries by dyadics to operator error at most $\delta/2$ (entry error at most $\delta/8$ suffices in dimension four). This costs at most $\delta$ in state norm. In the basis simulation combine equal strings, sort by squared modulus with deterministic tie breaking and delete all but the first $K$. The common denominators grow by at most the sum of the gate precisions. For the tree simulation we give more detail because a sequence of exact algebraic singular value decompositions would not by itself prove the bit bound.

### 3.1. An elementary rational rotation procedure

For a rational $d$-by-$b$ matrix $M$, apply exactly unitary rational row operations so the off-diagonal part of the resulting row Gram matrix has Frobenius norm at most a prescribed rational $\eta>0$. For $d=1$ do nothing. Otherwise, while this test fails, choose a largest off-diagonal modulus $|g_{ij}|$ of $G=MM^{\ast}$ by comparing squared moduli. It exceeds $\eta/d$. A two-row unitary can diagonalize that principal two-by-two block. Use a rational unitary close enough to reduce $|g_{ij}|$ by at least a factor two. The other off-diagonal entries involving these two rows and a third index have invariant combined squared norm. Hence the total off-diagonal squared norm falls by at least $3|g_{ij}|^2/2$, a fraction at least $1/d^2$ of its previous value. This gives polynomially many rotations in $d$ and $\log(2+H/\eta)$ when $H\ge\max(1,\|M\|_F^2)$.

For clarity, rational unitaries of the required bit size can be found by the following procedure. Make the pivot real positive with a diagonal phase, then use a real plane rotation. Its double-angle cosine and sine can be chosen proportional to $(g_{ii}-g_{jj},2|g_{ij}|)$ with the sign of the sine chosen for the rotation convention. The vector being normalized has length at least $2\eta/d$. A half-angle is obtained by taking the square root for the larger component and using the double-angle sine for the smaller. Both the phase and the plane rotation use unit-circle points. After a signed coordinate permutation placing the larger absolute coordinate first and positive, approximate $s=y/(1+x)$ by a dyadic and use the exact rational point

$$
 ((1-s^2)/(1+s^2),\,2s/(1+s^2)).
$$

Undo the permutation. Its speed in $s$ is at most two. Using operator error at most $\eta/(8dH)$ for the combined unitary changes the conjugated block by at most $\eta/(4d)$, which suffices. Bisection for square roots and ordinary division give these approximations in polynomial time. Signs and comparisons for the phase use rational components, and for the rotation the larger half-angle component is determined by the sign of the diagonal difference. Nontrivial normalizations here divide by numbers bounded below by $\eta/d$ or an absolute constant. The **output** rotation needs only $O(\log(2+dH/\eta))$ bits per entry, independent of the denominator of $M$. Exact rational comparisons suffice to stop the iteration. Row permutations may then sort the diagonal in decreasing order.

Two consequences will be used. With rows so ordered, the matrix of rows after row $k$ has squared operator norm at most

$$
 \|M\|_F^2/(k+1)+\eta,
 \tag{6}
$$

since its Gram matrix differs from the diagonal by operator norm at most $\eta$. Also, if $\operatorname{rank}(M)\le k$, all these discarded diagonal entries are at most $\eta$. Otherwise the first $k+1$ rows would have a positive definite Gram matrix, since the smallest diagonal entry of that block would exceed $\eta$. Thus in this rank-bounded case the Frobenius norm discarded is at most $\sqrt{d\eta}$. Empty tails always have norm zero.

### 3.2. Compressing one tree edge

A vertex has a tensor with a physical index and one index for each adjacent edge. Contract equal edge indices by summation. Orient each of the two halves toward the edge to be compressed. Sweep from the leaves, treating the physical and incoming indices together as a row index, and the outgoing index of dimension $b$ as the column index. At a vertex with local matrix $M$, use §3.1 to get $UM$, retain its first $\min(d,b)$ rows $R_0$, store the corresponding columns of $U^{\ast}$ as an isometry, and pass $R_0$ to the next vertex by contraction. This replaces $M$ by that isometry times $R_0$. It never increases the outgoing dimension. Its local Frobenius error is at most $\sqrt{d\eta}$ by the rank-bounded case. For the last vertices on each side pass the factors to a center matrix on the chosen edge, multiplying one factor by the transpose of the other as dictated by tensor contraction.

Now both maps from the center to physical half-spaces are isometries, by composition. Thus the center has the state norm as Frobenius norm. Its singular values are the physical Schmidt coefficients in amplitude units. Apply §3.1 to its rows with $\eta=1/K$, retain at most the first $K$ rows and absorb the corresponding inverse columns and retained block into the adjacent tensors. The retained and deleted pieces are orthogonal. By (6) the squared operator norm deleted is at most $4/(K+1)+1/K<9/K$. Left and right isometries preserve these facts, including with a transpose on the right. This is (4) exactly for the state *after* the preparatory sweep. All preparatory errors together count as one perturbation before (4). No other edge grew.

### 3.3. Bounds on precision and storage

We spell out polynomial bounds to exclude hidden dependence on a tiny pivot, a condition number or the full Hilbert-space dimension. The Frobenius norm of a contracted pair of tensors is at most the product of the norms by Cauchy–Schwarz. This also bounds propagation of a local error by the product of the norms of the other tensors.

Let $P=16(w+T+N+D+2)^6$. There are fewer than $P$ vertices, and every local matrix dimension in the above operations is at most $P$. Count as one update a local gate expansion at one vertex, a vertex factorization and absorption, a center factorization and absorption, or an ordinary contraction. There are fewer than $J=100P^2$ such updates in one run, since at most $T+N$ gate or compression steps each use a constant number of passes over the tree. Internal row rotations preserve Frobenius norm. The product over stored tensors of $\max(1,\|\cdot\|_F)$ starts at one. Each update multiplies this upper bound by at most $P^2$. Indeed a carried index duplicates at most four copies, the endpoint blocks of a gate have bounded norm, passing a factor of norm at most the old local norm leaves an isometry of norm at most $\sqrt P$, and contractions obey the product bound. The same estimates hold if temporary factors are counted in place of their sources. Hence $F_0=P^{2J+4}$ bounds the product, with room for intermediate matrices. Take $H=F_0^2$ and in each preparatory sweep take

$$
 \eta=(\delta/(JF_0))^2/P .
$$

The sum of propagated errors is at most $\delta$ by telescoping the local replacements. The bit lengths of all these tolerances are polynomial in $w,T,D$. The center uses its own larger tolerance as above.

For an explicit denominator accounting, store one common positive integer denominator per tensor. A contraction can use the product of the input denominators and consumes those tensors. A row rotation need only multiply the current denominator by its own common denominator. In a factorization the incoming denominator passes to the retained block, and the isometry is formed from the rotations alone. Thus only the fresh rotation bits are duplicated. A gate expansion uses the old denominator once at each affected vertex and the new gate precision adds polynomially many bits. Consequently the **sum** of stored denominator bit lengths grows by at most a polynomial over all updates. Numerators have in addition at most $O(\log F_0)$ magnitude bits per entry. Gram matrices and rotation calculations are temporary and do not enter the stored data except via the short rotations. Finally the quadratic forms are exact contractions of the tree with its conjugate and one local projector, with squared bond dimensions. This proves the claimed bit cost. Unrolling the algorithm for a polynomial bound on its runtime gives bounded-fan-in Boolean circuits of polynomial size, with the circuit description and tree hardwired if necessary.

## 4. Accumulating a decision phase with a rarely occupied flag

We prove Theorem 2. The distinction between a gate count for one weak trial and the total gate count for a bounded-error decision matters here.

### 4.1. A phase conditioned on an active flag

Let $f$ be the characteristic function of $L_0$. Fix an even integer $m\ge4096$ and put $u=1/m$. Use an amplified decision unitary $U$ on a work register initially $|z_x\rangle=|x,0\ldots0\rangle$ with a fresh designated output wire initially zero. It has wrong-output probability at most $m^{-8}$. For example, copy the basis input by CNOTs, run independent copies of the original circuit and compute a reversible majority on an odd number $k\ge144\lceil\log_2 m\rceil$ of answers, choosing the least such odd integer. The exponential tail bound $\exp(-k/18)$ suffices. Garbage can stay in the register. The size and width are polynomial in $n+1$ and $\log m$. Use the usual BQP basis of Hadamard, phase $T_{\pi/8}=\operatorname{diag}(1,e^{i\pi/4})$, its inverse and CNOT, with $X$ also allowed. Reversible majority has a polynomial implementation in this basis. To see this, retain all intermediate bits in a classical majority circuit, using Toffoli for AND into a fresh zero. A Toffoli can be implemented by conjugating a doubly controlled sign by Hadamards on its target and using the identity
$4abc=a+b+c-(a\oplus b)-(a\oplus c)-(b\oplus c)+(a\oplus b\oplus c)$
to phase the parities, undoing each parity computation.

Use two more qubits, a flag $a$ initially zero and a readout $c$ initially $|+\rangle$. The physical operation $D$ runs $U$ controlled on the flag, applies CZ between the work output and $c$, then inverts the controlled computation. For each fixed $x$, call the four-dimensional subspace with work fixed to $|z_x\rangle$ clean. On it compare this operation with

$$
 D_f\,|a,c,z_x\rangle=(-1)^{acf(x)}|a,c,z_x\rangle .
$$

On flag zero the completed operation is exactly the identity on that subspace. On flag one and readout one the error vector has norm twice the norm of the wrong-answer component of $U|z_x\rangle$. The other readout has zero error. The flag and readout sectors remain orthogonal, so the operator difference **restricted to this clean input subspace** has norm at most $2u^4$. We will compare completed operations only on ideal clean states.

The finite alphabet includes controlled versions of the listed one-qubit work gates, CZ, SWAP, and controlled $V,V^{\ast}$ for the choice $V=(I+X)/2+i(I-X)/2$, so $V^2=X$. One controlled CNOT with flag $a$, work control $b$ and target $d$ is implemented in the following time order.

1. Apply $V$ to $d$ controlled by $b$.
2. Apply CNOT from $a$ to $b$.
3. Apply $V^{\ast}$ to $d$ controlled by $b$.
4. Repeat the CNOT.
5. Apply $V$ to $d$ controlled by $a$.

The exponent of $V$ is $b-(a\oplus b)+a=2ab$. This is the square-root construction of [Elementary gates for quantum computation, §6](https://arxiv.org/pdf/quant-ph/9503016). On dormant flag zero and basis work, the only possible nonbasis work wire inside this sequence is $d$, and it is restored. The inverse has the same property. Every prefix of a physical $D$ on $|0\rangle_a|\gamma\rangle_c|z_x\rangle$ therefore gives a product vector supported on at most four strings, for arbitrary single-qubit $\gamma$. The central CZ does nothing on this dormant input since the work output is zero. Bring nonadjacent pairs together by adjacent SWAPs and restore their locations. A partial routing permutation preserves both properties.

### 4.2. A cycle and its error

Let $X,Y,Z$ be the Pauli matrices with $XY=iZ$. Set $A=\exp(iuX)$ and $C=\exp(iuY)$ on the flag. Compose matrices rightmost first. The cycle on the ideal clean subspace is

$$
 A D_f C D_f A^{-1} D_f C^{-1} D_f .
 \tag{7}
$$

At readout value $c$ put $s=(-1)^{cf(x)}$. The two conjugations turn $Y$ into $sY$, so (7) is the group commutator

$$
 e^{uP}e^{uQ}e^{-uP}e^{-uQ},\qquad P=iX,\quad Q=isY .
$$

The constant, linear and quadratic terms are $I,0,u^2[P,Q]$, with $[P,Q]=-2isZ$. This follows by multiplying the four series to degree two. The norm of the terms of degree at least three is at most $(4u)^3 e^{4u}/6$ by the multinomial expansion. Thus the cycle differs from $W_s=\exp(-2is u^2 Z)$ by at most

$$
 (4u)^3e^{4u}/6+2u^4e^{2u^2}\le32u^3
 \quad(0<u\le1/4096).
$$

For example both exponentials are less than two by the geometric series. The estimate holds on superpositions of readout values since the blocks are orthogonal.

Use [the constructive Solovay–Kitaev theorem](https://arxiv.org/abs/quant-ph/0505030) for the four single-qubit pulses with accuracy $u^4$ in operator norm. Add to the alphabet the fixed inverse-closed dense generating set for $\mathrm{SU}(2)$ consisting of determinant-one versions of Hadamard and the $\pi/8$ gate and their inverses. These act only on the flag. Their finite words have length $\operatorname{polylog}(m)$ and can be generated uniformly. Inside such a word the flag can rotate far from zero, but no other wire is touched.

The implemented cycle differs on the clean subspace from the block operator $W$ with blocks $W_s$ by at most

$$
 32u^3+4u^4+4(2u^4)\le44u^3 .
$$

Indeed telescope against the ideal pulse and $D_f$ sequence on the right and use the physical unitaries on the left. Every argument to a difference involving $D$ is then clean. No error bound on $D$ for a dirty work register has been used.

### 4.3. Every prefix and the output gap

Run $q=3m^2/4$ cycles. The reference after $j$ cycles is $W^j$ on the initial superposition. It has flag zero and clean work, and only its readout qubit may be in superposition. By induction, at each cycle boundary the physical vector is within $44ju^3\le33u$ of this reference.

For an interior prefix, start from the reference at the preceding boundary. For the purpose of comparing prefixes, omit each **completed** compiled pulse in that cycle, incurring at most $u+u^4\le2u$ per pulse since $\|\exp(iuX)-I\|\le u$ and likewise for $Y$ and the inverses. Keep all completed physical $D$ operations, which fix the dormant reference. Keep the partial word or partial $D$ currently in progress. On this comparison trajectory its output is a product vector supported on at most four strings by §4.1 or because only the flag is rotating. The total distance is at most $(33+8)u<48u$. This argument includes prefixes inside decompositions and routing. Initial preparation and final Hadamard on the readout satisfy the same bound.

For $f(x)=0$ the two readout branches gain the same phase. For $f(x)=1$ they gain phases $e^{-2iqu^2}$ and $e^{2iqu^2}$, respectively. After a Hadamard the ideal probability of one is respectively zero or $\sin^2(2qu^2)=\sin^2(3/2)$. The latter is at least $(3/2-(3/2)^3/6)^2=(15/16)^2$ by the alternating series. The physical probability differs by at most $96/m$ by the norm bound, so both decisions meet the gap. This is one circuit and one measured bit.

The total elementary gate count, including all amplification, compilation and routing, satisfies

$$
 q\le T\le C_0 m^2 (n+2)^a(1+\log_2 m)^b
 \tag{8}
$$

for fixed constants $C_0,a,b$ independent of $m$. Take $m=2^j(n+2)^d$ for positive integers $j,d$ with $2d(1-\alpha)>a\alpha$. Then $(48/m)^2T^\alpha$ tends to zero. Increasing $j$ makes it at most one for all lengths, since exponential decay in $j$ dominates the polynomial in $j$ and the remaining negative power of $n+2$ dominates its logarithms. The fixed integers can be built into a uniform generator. For a product vector the matricization at every cut has rank one. Projecting onto its left factor, or onto its basis support, shows that the corresponding discarded mass is at most the squared approximation error. This proves (3).

**An entropy version.** The construction can simultaneously ensure entropy at most $T^{-\alpha}$ across every cut for any prescribed $\alpha<1$ in the stated range. For $p=(48/m)^2$ the entropy is at most $h_2(p)+pw$ by separating the largest weight and bounding the conditional entropy by $w$ bits. Here $h_2$ is binary entropy, increasing up to $1/2$, and $h_2(p)\le p\log_2(e/p)$. Width is polynomial in $n+2$ and $\log m$, so the same choice with a sufficiently increased $d$ and then $j$ absorbs these extra factors in (8). In particular a sum of any fixed power greater than one of the maximum cut entropies can tend to zero.

### 4.4. An explicit family reaching the logarithmic bound

It is useful to separate two questions. Can the true trajectory have very large rank throughout a significant fraction of the charged gates? Can (3) coexist with superlogarithmic charge even when the simulator may take an arbitrary polynomial rank? Both answers are yes.

On an ancillary line prepare a flag having probability $p$ of being measured as one, followed by $n$ pairs of zero qubits. For a prescribed small $p_0$ below, a single-qubit rotation with sine $\sqrt{p_0}$ compiled to operator accuracy $p_0$ gives $p=\Theta(p_0)$. Every prefix of this preparation is product. Move the flag to the right past each pair in turn. Before passing a pair, apply a Hadamard to its left member controlled by the adjacent flag, then CNOT from the left member to the right. Move past the pair by two SWAPs. With the flag now at the far right, the branch with flag zero has all pairs zero, and the branch with flag one has $n$ Bell pairs on consecutive wires. Keep the input wires untouched outside this array and use the first input bit as output, for $n\ge1$. The example concerns trajectory cost only.

Stably sort the pair members from $L_1,R_1,\ldots,L_n,R_n$ into $L_1,\ldots,L_n,R_1,\ldots,R_n$ by adjacent interchanges of $R_i,L_j$ with $i<j$. There are $n(n-1)/2$ such interchanges. At a cut after position $k$ among the $2n$ pair wires let $c_k$ count the pairs straddling it. A swap on that cut increases $c_k$ by two, since $L_i$ is already on the left and $R_j$ still on the right. Other counts are unchanged. At the start $c_k\le1$, and at the end $c_k=\min(k,2n-k)$. Thus for $\Theta(n)$ central cuts with $n/2\le k\le3n/2$, there are $\Omega(n)$ swaps on each whose post-gate count is at least $n/4$.

At any such incidence the active branch has $2^{c_k}$ equal squared Schmidt coefficients. Projecting the flag onto one acts on one side of the cut, cannot increase rank and is contractive. Consequently

$$
 p(1-r/2^{c_k})\ \le\ d_r(t,e)\ \le\ p .
$$

Indeed any rank-$r$ approximation after projection captures at most $r/2^{c_k}$ of the active norm squared relative to that branch, by projecting onto its left support. The best squared error before projection is $d_r$ by the singular value decomposition. The upper bound discards the active branch and applies also throughout pair preparation and routing. The normalized dormant product vector, with its phase chosen to agree, has squared distance $2-2\sqrt{1-p}\le2p$ from the full state after flag preparation.

For $p_0=\log_2(n+1)/n^2$ and large $n$, compilation costs only $\operatorname{polylog}(n)$ gates. Hence $T=\Theta(n^2)$ and for **every** polynomial rank allowance $r\ge1$,

$$
 B_r=\Theta(\log n),\qquad
 \sum_t\sum_{e\in P_t}\sqrt{d_r(t,e)}=\Theta(n\sqrt{\log n}).
$$

In particular a positive fraction of gates have exponential exact rank on their own cuts. Alternatively, for fixed $\alpha<1$ choose rational $\lambda$ with $2\alpha<\lambda<2$ and $p_0=n^{-\lambda}$. Now $2p\le T^{-\alpha}$ for large $n$, yet $B_r=\Theta(n^{2-\lambda})$ for every polynomial $r$. These examples separate sufficient conditions on representations. They give no lower bound on the complexity of the output bit.

## 5. A simultaneous obstruction on finite test sets

The preceding upper bound works on individual inputs without deciding whether the tail condition holds. This yields a nonuniform consequence with quantifiers over both representations and circuits. The small test set below is independent of the circuit and tree. We use the fixed finite alphabet of §4. Logarithms in this section have base two.

**Theorem 3.** For a total Boolean language $f$, the following are equivalent.

1. $f\notin{\rm P/poly}$.
2. For every positive integer $a$, at infinitely many $n\ge2$ there is a set $S\subseteq\{0,1\}^n$ of distinct strings, half labeled one by $f$, with $2\le |S|\le n^{O_a(1)}$, having the following property. Put $b=\lceil(a+2)\log_2 n\rceil$ and sample $x_1,\ldots,x_b$ independently and uniformly from $S$. For **each** quantum circuit of width and gate count at most $n^a$ on that batch with $b$ designated output bits, and **each** tree as in §1, the probability of the joint event below is at most $n^{-a}$.

   * The circuit assigns probability at least $2/3$ to the entire string $(f(x_1),\ldots,f(x_b))$.
   * At least one of $B_{n^a}(x_1,\ldots,x_b,\mathcal T)$ and $B^{\rm bas}_{n^a}(x_1,\ldots,x_b)$ is at most $a\log_2 n$.

The notation in the second item treats the concatenated batch as one input. The probability outside the event is over the batch, while the success probability inside is over the circuit measurement. The event does not require the circuit to decide anything on other inputs.

**Proof.** Suppose first that $f\notin{\rm P/poly}$. Fix $a$, write $\epsilon=n^{-a}$ and $\beta=\epsilon/(64b)$. For each of the two simulations use stride $\lceil4096a\log_2 n\rceil$ and rank parameter $n^a$. Each produces a deterministic string predictor of size polynomial in $n$ by Theorem 1. Choose one polynomial size bound $s=s(n)$ large enough for either predictor, with all but one input block fixed arbitrarily and an extra $O(b)$ gates for testing equality to a fixed label string or its variants. Allow an additional constant factor for two tests and output selection. All descriptions are hardwired. The bound can be chosen using $a$ alone for the fixed model.

We need a balanced set on which every classical single-bit circuit of size at most $s$ has agreement at most $1/2+5\beta$. Here is a proof including the support bound. Use a fixed complete bounded-fan-in basis, with constants allowed. Let $A$ be the number of size-at-most-$s$ circuits on $n$ inputs, so $\log_2 A=O((s+1)\log_2(n+s+2))$ by listing gates and predecessors. Let $M=\lceil(\ln A+2)/\beta^2\rceil$, with $\ln$ the natural logarithm. This is polynomial.

For infinitely many $n$ the exact circuit complexity of $f_n$ exceeds the cost of a majority of $k=\lceil(n+2)/\beta^2\rceil$ size-$s$ circuits plus a table patch on $M$ exceptions. This cost is polynomial, for instance $O(ks+k^2+Mn+1)$ using a counting circuit and equality tests, so the assertion follows from noncontainment. Restrict to sufficiently large such $n$, with $M<2^n$. For every excluded subset of size at most $M$ there is a distribution on its complement under which each size-$s$ circuit agrees with $f_n$ with probability at most $1/2+\beta$. Otherwise the finite minimax theorem applied to the zero-one agreement matrix gives a mixture of those circuits with pointwise agreement greater than $1/2+\beta$ throughout the complement. Sampling $k$ independently and taking majority fails at any one point with probability at most $\exp(-2k\beta^2)$, whose product with $2^n$ is less than one. Hardwire a successful sample and patch the excluded inputs, a contradiction.

Draw $M$ points sequentially, always using such a distribution excluding the points already drawn. For any fixed circuit, each conditional agreement probability is at most $1/2+\beta$. Its agreement count is stochastically dominated by a binomial with that parameter and $M$ trials. For instance generate each indicator by thresholding a fresh uniform variable at its conditional probability, then draw the point conditionally on the indicator. Thresholding at the larger fixed parameter gives the domination. The probability of average agreement exceeding $1/2+2\beta$ is at most $\exp(-2M\beta^2)$. A union bound over $A$ circuits is less than one. Fix a successful distinct sample. The constant predictors imply that deleting the excess majority label to obtain balance removes at most $4\beta M$ points. On the remaining balanced set every agreement is bounded by $(1/2+2\beta)/(1-4\beta)\le1/2+5\beta$ for $\beta\le1/20$.

Let $G$ be either deterministic string predictor. Replace the $b$ independent fair comparison bits one at a time by the true labels, and test equality of the resulting string to $G$ on the batch. The initial acceptance probability is $2^{-b}$. An increase $\Delta>0$ at position $i$ gives a single-bit predictor of agreement at least $1/2+\Delta$ after hardwiring. Indeed sample the other inputs and the remaining fair bits, using the true labels on earlier positions. If $G$ matches every comparison bit except possibly $i$, predict $G_i$, otherwise guess a fair coin. Subtracting $1/2$ from its agreement gives exactly the change in the equality test. Fix all randomness and other inputs by averaging, including their needed labels as constants. This fits the size bound $s$ and uses independence of the input blocks. Thus each increase is at most $5\beta$. The probability of getting the full string right is at most $2^{-b}+5b\beta$. If the joint event in the theorem occurs, at least one of the two predictors is correct on all bits by Theorem 1. A union bound gives

$$
 2(2^{-b}+5b\beta)\le 2\epsilon(1/4+5/64)<\epsilon .
$$

Conversely, if $f\in{\rm P/poly}$, evaluate $b$ copies of the classical circuit reversibly, keeping garbage, with polynomial size and width. On basis inputs, use $X$, CNOT and the five-gate Toffoli implementation of §4.1. At elementary boundaries inside this implementation at most the target is in superposition, so the basis support is at most two. The batch is correct with certainty. Fix $a$ sufficiently large to absorb the polynomial cost and the $O_a(\log n)$ copies for all large $n$. Then the event has probability one for every set, contradicting item 2. This proves the equivalence.

For $f\in{\rm BQP}$ there are uniform polynomial circuits answering the batch with probability at least $2/3$ on every tuple, by amplifying to error at most $1/(3b)$ per copy. For sufficiently large fixed $a$ their size fits $n^a$. Thus a negative answer would force high charge with probability at least $1-n^{-a}$ on these tests for the separating language and every such implementation and fixed tree within the size bound. The same sets work for all the circuits, though the exceptional tuples may differ. Nothing here interchanges the probability and the quantifier over trees. No efficient sampling claim for the sets is made.

**A sufficient condition using only finite sets.** To apply the contrapositive, fix $a$ and the size bound $s$ used above, and take $M(n)$ from the proof. Suppose that for all sufficiently large $n$ and every balanced set of at most $M(n)$ distinct inputs, some circuit and tree of the indicated sizes achieve the joint event with probability strictly greater than $n^{-a}$. Then $f\in{\rm P/poly}$. This follows because the forward implication produced its sets within that very bound. The circuit and tree here can depend on the whole set, with no algorithm for finding them. For such a criterion it is essential to use the size bound from the proof. A much smaller set might itself fit into a lookup table in the allowed circuit size.

## 6. Relation to earlier results and limitations

* [Efficient classical simulation of slightly entangled quantum computations](https://arxiv.org/pdf/quant-ph/0301063) develops the matrix-product simulation and discusses approximate Schmidt decompositions in its closing remarks. [Classical simulation of quantum many-body systems with a tree tensor network](https://arxiv.org/abs/quant-ph/0511070) gives the tree extension under bounded entanglement along the edges. Theorem 1 uses those representations. Its quantitative step is (5) against the unknown exact state, combined with separate edge counters and the common shift. It does not require bounded exact ranks, a supplied approximation, or an observed error bound for the simulator's own discarded vectors.
* [Simulating Quantum Circuits with Sparse Output Distributions](https://arxiv.org/abs/1310.6749) exploits approximately sparse outputs for particular circuit families. The basis variant here charges a whole trajectory, and allows arbitrary two-qubit gates.
* [Universal quantum computation with little entanglement, §III, Observations 1–2](https://arxiv.org/pdf/1204.3107#page=2) controls a computation on a branch of small probability and estimates a scaled probability by repeating trials. Its discussion explicitly distinguishes small instantaneous entanglement from accumulated cost. Section 4 keeps the controlled computation, and adds coherent phase accumulation and a prefix analysis through a finite gate decomposition. This gives a constant final decision gap in a single trajectory whose **entire** elementary length enters (3).
* The finite minimax and hybrid arguments in §5 are standard tools. The application uses input-wise recovery under either of two trajectory conditions and gives one balanced set for all circuits and layouts within the size bound. It claims neither an explicit hard set nor hardness on uniform random binary inputs.
* [The Acrobatics of BQP, §1.1](https://arxiv.org/pdf/2111.10409#page=4) poses the ordinary containment question. [Quantum Advantage has Few Complexity Implications, Theorem 4.1](https://arxiv.org/pdf/2611.05303#page=23) proves an average-case separation relative to a classical oracle. All results here concern ordinary circuits.

In particular, (3) does not imply the logarithmic charge bound. Even on a line it gives only the upper estimate $T^{1-\alpha}$ at rank one. Conversely, failing the sufficient condition for one implementation proves no classical lower bound. A classical circuit could use a different computation altogether. Theorem 3 makes the universal quantifiers needed for a separation explicit. Neither direction of PC-12199 is proved in general.
