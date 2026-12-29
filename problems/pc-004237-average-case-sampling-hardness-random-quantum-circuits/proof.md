# Sampling random circuits with global white noise under two kinds of access

**PC-4237 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Write $N=2^n$, $u_i=1/N$, $p_i=|\langle i|U|0^n\rangle|^2$, and $w_f=(1-f)u+fp$. All errors are total variation, ${\rm TV}(v,w)=\tfrac12\sum_i|v_i-w_i|=\sum_i(v_i-w_i)_+$. We evaluate the **output distribution conditional on the circuit**, integrating all private randomness, including any sample calls. Probability statements about accuracy are then over the independent Haar gates.

The two results distinguish a classical sampler whose random seed can be queried from a device that only gives independent outcomes.

* In the seeded model of the [original Theorem 4](https://arxiv.org/pdf/2111.14907#page=69), a sampler within $\varepsilon F$ of $w_F$ gives one within $\varepsilon+\eta$ of $p$ on **every** good instance, for any inverse-polynomial slack $\eta$. This improves $4\varepsilon+1/{\rm poly}(n)$ and removes both the additional exceptional fraction and the anticoncentration hypothesis. The dependence on $1/F$ remains linear up to logarithms. Section 2 proves this and identifies the scope of optimality. Section 3 gives a signed-mixture application to local noise.
* For ordinary independent draws and partial circuit information, we compute a **sharp error curve** on an explicit polynomial-depth, anticoncentrating, nearest-neighbor Haar architecture. It includes both sampling from scratch and increasing fidelity. The lower bound allows unlimited computation, a circuit-dependent summary, adaptive access to whole circuit blocks, and a probability of reading all of them. Sections 4–8 give the proof, including the moment estimate for the circuit.

For the access theorem, fix polynomially bounded integer functions $b,t\ge0$ and $B\ge1$. Use the following architecture for all sufficiently large $n$.

$$
 d=\lceil n^{3/4}\rceil,\qquad r=2(n+b+1),\qquad
 T=r(t+d+2),\qquad L=n^4 T^{20}.
$$

Use $B$ independent consecutive blocks, each of $L$ brickwork steps on a line. One step first covers edges starting at odd sites, then those starting at even sites, omitting edges past the boundary. Every two-qubit gate is independently Haar on $U(4)$. The exponents are deliberately loose to allow an elementary proof. The architecture depends on the budgets. For example, one can set $b=t=B=n$.

**Theorem 1 (access tradeoff).** Fix any $0\le G\le F\le1$, possibly varying with $n$. A procedure may use

1. any **fixed** $b$-bit summary of the circuit, computed before the private coins and sample replies, with no restriction on its computation,
2. up to $t$ independent draws from $w_G$, and
3. adaptive reads, each revealing any chosen entire block of gates.

There is no other circuit-dependent input. All procedures and summary maps are measurable. Write $Q_U$ for the output law and $h=h(U)$ for the probability that the procedure reads every block on that run. Put

$$
 \Delta=F-G,\qquad a=F-(1-h)G=\Delta+hG .
$$

Define

$$
 {\cal R}_{F,G}(h)=
 \begin{cases}
 a\exp(-1+h/a)-h,& a>h,\\
 0,&a\le h .
 \end{cases}                                                     \tag{1}
$$

For each procedure, with probability $1-o(1)$ over $U$,

$$
 {\rm TV}(Q_U,w_F)\ \ge
 {\cal R}_{F,G}(h(U))-O\big(\Delta n^{-1/12}+2^{-n/32}\big).       \tag{2}
$$

For sufficiently large $n$ the failure probability is at most $3N^{-3}$. The bounds are uniform in the procedure for the given budgets. The quantifier is per procedure. We do not take a simultaneous intersection over all decoders.

For $t\ge1$, every prescribed full-read probability $h\in[0,1]$ attains (1) within the displayed error with high probability, using one draw on the branch that skips all blocks. This upper bound allows unrestricted computation. For $t=0$ the sharp statement uses $G=0$, since uniform draws are free. Taking $G>0$ with zero draws still gives a valid lower bound. The family satisfies $\mathbb E\sum_i p_i^2\le(2+o(1))/N$.

**Consequences for the card's range $F\ge1/{\rm poly}(n)$.**

* If every run skips at least one block, the optimal error is $(F-G)/e+o(F-G)$ for inverse-polynomial $F-G$. The skipped block may depend on the transcript. In particular, an algorithm generating $w_F$ from scratch, even with the summary and all but one block, fails the card's $\varepsilon F$ requirement on a $1-o(1)$ fraction for every fixed $\varepsilon<1/e$. This holds also at $F=1$.
* With only draws of fidelity $G$ and the same restricted circuit access, the optimal ideal error is $(1-G)/e+o(1)$. Simply returning a draw achieves this. The seeded reduction of Section 2 fundamentally uses a different interface.
* With draws from an **approximate** white-noise sampler of TV error at most $\varepsilon F$, $0\le\varepsilon\le 1/e$, and at least one unread block on each run, the sharp worst-case ideal error on typical circuits is $(1-F)/e+\varepsilon F+o(1)$. Section 8 constructs a single admissible family of reply laws attaining the obstruction even with zero exceptional fraction.
* With unrestricted reads, (2) still constrains **how often** all blocks must be read. From scratch the curve is $F\exp(-1+h/F)-h$ for $h<F$. At any fixed $\varepsilon<1/e$, achieving $\varepsilon F$ requires $h\ge(c_\varepsilon-o(1))F$ on typical successful instances, where $e^{c_\varepsilon-1}-c_\varepsilon=\varepsilon$ on $[0,1]$. The function decreases strictly up to its endpoint, so the root in this interval is unique. Thus the expected number of inspected blocks there is at least $(c_\varepsilon-o(1))FB$.
* The budgets are fixed before choosing the architecture. Reading all its blocks is polynomial time in the ordinary finite-input model. Neither the read bound nor the seeded reduction establishes PH-hardness with the full input. In particular, this work does not close the average-case counting precision gap.

## 2. A pointwise reduction with optimal distributional coefficient

The source oracle is a deterministic function of the instance and a uniform seed of polynomial length. An NP verifier may evaluate this function on guessed seeds. Thus the oracle notation is ${\rm NP}^{O}$, which reduces to ordinary NP for a polynomial-time classical sampler. An opaque device that supplies fresh random outputs does not grant this access. The reduction works on any finite alphabet, including $q^n$ outcomes. It uses the given instance verbatim and needs no rounding or perturbation of the gates.

**Theorem 2.** Let $Q$ and $D$ be seeded laws, or let $D$ be uniform on a known finite alphabet. Let $F\in(0,1]$ and $0<\eta<1$ be known rationals. There is a bounded-time randomized procedure with the above NP access whose law $S$ satisfies, for every probability vector $p$,

$$
 {\rm TV}(S,p)\ \le
 \frac{{\rm TV}(Q,Fp+(1-F)D)}F+\eta .                            \tag{3}
$$

Time on the querying machine, including writing queries, is
$F^{-1}{\rm poly}(m,1/\eta,\log(1/F))$, with $m$ bounding input, seed, output and rational bit lengths. This is oracle time. Each query has a polynomial-time verifier in its query length. We include a construction to make the dependence on $F$ explicit.

### 2.1. Geometry

Put $B_i'=(1-F)D_i$, $v_i=(Q_i-B_i')_+$, and $M=\sum_i v_i\ge F$. Propose $i\sim Q$, accepting with probability $(1-B_i'/Q_i)_+$. The accepted sublaw is $v$. Since $M\ge F$,

$$
 \sum_i(v_i/M-p_i)_+
 \le\sum_i(v_i/F-p_i)_+
 = F^{-1}\sum_i(Q_i-B_i'-Fp_i)_+ .
$$

This one-sided estimate avoids a second normalization penalty. It also handles arbitrary error in the negative part of $Q-B'$.

The coefficient 1 is best possible for postprocessing based only on $Q,D,F$. With $D=Q=(1/2,1/2)$, take $p_\pm=(1/2\pm\varepsilon,1/2\mp\varepsilon)$ for $0<\varepsilon\le1/2$. Both input errors are $F\varepsilon$ and the two targets are $2\varepsilon$ apart. The same seeded map can be used in both cases. At least one output error is at least $\varepsilon$. This minimax claim does not restrict algorithms using extra information about $p$ from the circuit.

### 2.2. Counting a seed fiber

For a nonempty fiber of size $s$ in $\{0,1\}^m$ and integer $K\ge1$, find an integer $j$ with

$$
                  2^{j-4}\le s^K\le 2^{j+4}                    \tag{4}
$$

except with prescribed probability $\rho$. Emptiness is one exact NP question. Pad or use the actual seed length in each denominator.

Hash the $K$-fold Cartesian power to $\ell$ bits with a uniform binary Toeplitz matrix plus a uniform offset. The diagonals require $mK+\ell-1$ random bits for positive dimensions. On any nonzero difference of inputs, the row outputs use successively fresh diagonal bits at the first nonzero column, with diagonal index row minus column. They are jointly uniform. The offset therefore gives pairwise independence. Ask NP whether any tuple in the power hashes to zero. For the number of hits, the mean is $s^K/2^\ell$ and the variance is at most the mean. At mean at most $1/8$ the yes probability is at most $1/8$. At mean at least 8 the no probability is at most $1/8$. Repeating independently $v$ times and taking a majority makes either error at most $2^v8^{-v/2}$ by a union bound over subsets of failures.

Bisect with yes endpoint 0 and no endpoint $mK+4$, stopping at adjacent endpoints. Amplify for total failure at most $\rho$ over all bisections, also conditional on the previous answers. In the absence of these errors the final yes endpoint $j$ satisfies (4), even if decisions in the intermediate range were inconsistent. This takes $K\,{\rm poly}(m,\log K,\log(1/\rho))$ writing time. The verifier can check all $K$ seeds and the hash directly. A unary length field can be included for $K$.

### 2.3. Adaptive rejection and the time bound

For a single proposal let $h_0=2^{-J}$ be the largest dyadic power at most $\eta F/64$. Draw a uniform midpoint $V$ of the $2^J$ equal cells in $[0,1]$. Compare $V$ with $z=B_i'/Q_i$, accepting above $z$. Handle zero numerator directly. At stages $k=0,\ldots,J$ use (4) with $K=16\cdot 2^k$ on the numerator and denominator counts. Use exact values for known factors. Divide the two enclosures, taking $K$-th roots and including all rational factors. The ratio of upper to lower endpoints is at most

$$
                  2^{16/K}=2^{2^{-k}}\le1+2^{-k}.
$$

The last inequality follows by convexity on $[0,1]$. For comparing an endpoint with $V$, the querying machine need only write a question about the comparison after raising both sides to the $K$-th power. Integers then have polynomially many bits in $K,m,J$, so a deterministic check inside NP suffices. No real arithmetic oracle is being assumed.

Decide when $V$ is strictly outside the enclosure. Reject unresolved comparisons at the last stage. Allocate each count failure probability $h_0/(2(J+1))$. Except on a set of probability at most $h_0$, reaching the end of stage $k$ unresolved implies $|V-z|\le2^{-k}$, since the lower endpoint is at most 1. The probability of this interval on the midpoint grid is at most $2^{1-k}+h_0$. At the last stage this costs at most $3h_0$. Including grid rounding, each conditional acceptance probability differs from the exact one by at most $5h_0$.

Let $\tilde v$ be the resulting accepted sublaw and $\tilde M$ its mass. Then $\|\tilde v-v\|_1\le5h_0$, $\tilde M\ge F-5h_0>F/2$, and

$$
 {\rm TV}(\tilde v/\tilde M,v/M)
 \le\|\tilde v-v\|_1/M\le5h_0/F .
$$

The first inequality follows by inserting $\tilde v/M$ and bounding $|M-\tilde M|$ by the same norm. A stage $k\ge1$ is reached with probability at most $2^{2-k}+2h_0$, even allowing earlier counting errors. Thus the expected sum of the $2^k$ costs in one proposal is $O(J+1)$. Repeating fresh proposals until acceptance has expected cost at most $2/F$ times this one-proposal bound including the polynomial factors, by conditioning on reaching each proposal. A uniform bound is computable by summing the stage cost bounds of the fixed counting implementation with the preceding reach probabilities. Cap the total querying time at $2/\eta$ times a uniform upper bound on this expectation, returning a default label on timeout. Markov's inequality adds at most $\eta/2$ in TV. This proves (3). In particular no union bound over circuit instances is needed.

Taking $D=u$ gives the stated improvement for PC-4237. Conversely mixing an ideal approximation with uniform scales its TV error by exactly $F$ with an exact mixing coin. Finite fair-bit implementations can round that coin and sample the finite uniform law to any inverse-polynomial slack. Thus there is no loss of a constant factor in either direction, up to adjustable slack.

## 3. A sampling-to-sampling application beyond white noise

This section is independent of Theorem 1. It illustrates why arbitrary seeded backgrounds in (3) matter.

**Corollary 3.** Take any fixed Haar two-qubit diagram with $s$ specified single-qubit depolarizing locations on outputs of gates, at most one per gate output, of known rational strength $0\le\gamma<1$. The channel is the identity with weight $1-\gamma$ plus replacement of that qubit by $I/2$ with weight $\gamma$. Write

$$
                   \Gamma=\left(\frac{1+\gamma/2}{1-\gamma}\right)^s .
$$

Suppose a seeded sampler for this locally noisy distribution has TV error at most $\xi$ except on fraction $\delta$. For any $0<\tau\le1$, an ideal sampler using the same oracle and NP as in Theorem 2 has error at most

$$
                \Gamma(\xi+\tau)+\eta
      \quad\text{except on fraction at most }\delta/\tau .        \tag{5}
$$

Its mean error is at most $\Gamma(\xi+\delta)+\eta$. Time is polynomial for polynomial $\Gamma$, input sizes and $1/\eta$. The gate encoding must allow exact signed permutations of the rows, as does coordinatewise symmetric dyadic rounding of the real and imaginary parts. The target and good-instance guarantee may be defined using the underlying exact Haar gates.

**Proof.** Write $I,X,Y,Z$ for conjugations by the four Paulis in this paragraph. Their average $J$ replaces the qubit by $I/2$, as seen on the single-qubit Pauli basis. Since $J^2=J$, the inverse channel is

$$
 \frac{I-\gamma J}{1-\gamma}
 =\frac{(1-\gamma/4)I-(\gamma/4)(X+Y+Z)}{1-\gamma}.
$$

Insert it after each noise location and expand. This is the familiar [probabilistic error cancellation expansion](https://arxiv.org/pdf/1612.02058#page=11). For each path $\lambda$, the inserted Pauli commutes through its local noise and folds into the preceding gate by left multiplication. Use $XZ$ for $Y$ up to phase. Every fixed path transformation preserves product Haar measure, even though the different transformed instances need not be independent. This gives the exact vector identity

$$
   p_U=\sum_\lambda c_\lambda w^{\rm loc}_{U_\lambda}
       =A P_+-C P_-,\qquad
       A=(\Gamma+1)/2,\quad C=(\Gamma-1)/2 .
$$

Indeed $\sum c_\lambda=1,\ \sum|c_\lambda|=\Gamma$. Here $P_\pm$ mix the true noisy laws with normalized absolute weights restricted to each sign. If $C=0$ the conclusion is immediate.

Form analogous seeded mixtures $Q_\pm$ of the oracle laws. Up to arbitrary rounding slack, use (3) with $Q=Q_+$, $D=Q_-$, $F=1/A$. The error before slack is bounded by

$$
 A\,{\rm TV}(Q_+,P_+)+C\,{\rm TV}(Q_-,P_-)
 \ \le\ \sum_\lambda |c_\lambda|\,{\rm TV}(Q_{U_\lambda},w^{\rm loc}_{U_\lambda}).
$$

The fraction of absolute path weight on bad instances, normalized by $\Gamma$, has mean at most $\delta$ by Haar invariance. Markov's inequality proves (5), and averaging directly gives the mean bound.

For finite seeds, generate each sign-conditioned path sequentially. A two-state recursion sums the remaining product weights according to the parity of the remaining negative factors, starting from weights $1,0$ for an empty suffix. At each location assign a symbol weight equal to its absolute coefficient times the required suffix weight and normalize. The rationals have polynomial bit length by clearing the common denominator at each step. Rounding the three cumulative thresholds in each four-way choice to within $\eta/(12s\Gamma)$ changes each step by at most $\eta/(4s\Gamma)$ in TV by coupling the uniforms. A union bound costs at most $\eta/(4\Gamma)$ per mixture. Allocate the remaining slack in (3).

For example, $\gamma\le1/2$ and $s\gamma=O(\log n)$ give polynomial $\Gamma$ by $\log\Gamma\le(5/2)s\gamma$. Given any desired ideal error $\varepsilon_0$ and failure fraction $\delta_0$, one may take $\xi,\tau\le\varepsilon_0/(4\Gamma)$, $\delta\le\delta_0\tau$, and $\eta\le\varepsilon_0/2$. For inverse-polynomial or constant targets these can be chosen inverse polynomial. Thus a PH-hardness premise for **ideal sampling** in the seeded model transfers to sufficiently accurate local sampling in this regime. A reduction at a fixed level of PH can substitute the seeded procedure with its random tape supplied as input, adding only a fixed number of oracle levels. No premise about estimating individual ideal probabilities enters (5). This is a conditional implication, with an explicit accuracy loss depending on $\Gamma$.

## 4. A moment bound for the circuit blocks

The chosen depth gives the following estimate. Fix all gates outside a single block. If $H$ denotes a full Haar unitary on $N$ dimensions and $P(p)$ is any polynomial of degree at most $T$ in the output probabilities, then

$$
 \left|\mathbb E_{\rm block} P(p)-\mathbb E_H P(p)\right|
 \le N^{-4T}\|P\|_{\rm coef},                                     \tag{6}
$$

where the norm sums absolute monomial coefficients in the given expansion, including the constant. This holds uniformly in the outside gates for sufficiently large $n$. We give details to avoid assuming exact Haar output from a finite circuit. The permutation-space method is related to [Lemma 17 of the original local design proof](https://arxiv.org/pdf/1208.0692#page=13). Much better depth bounds are known, including [Corollary 1, equation (22)](https://arxiv.org/pdf/2203.16571#page=8).

### 4.1. Local fixed spaces

For an interval $S$, let $P_S$ be the Haar average on that interval of the representation $V\mapsto V^{\otimes T}\otimes\overline V^{\otimes T}$, tensored with identity on the other sites. This is the orthogonal projection onto the fixed vectors, by invariance and inversion symmetry of Haar measure. Grouping tensor factors by site identifies these vectors locally with vectorized operators commuting with $V^{\otimes T}$.

For local dimension $D=2^{|S|}\ge T$, the local range is spanned by the unit vectors $v_\pi^S$ obtained by vectorizing tensor-factor permutations and dividing by $D^{T/2}$, for $\pi\in S_T$. To see spanning, a commuting operator evaluated on $e_1\otimes\cdots\otimes e_T$ must, by diagonal phases, give a linear combination of its permutations. Subtract that combination of permutation operators. The difference commutes also with $A^{\otimes T}$ for every complex matrix $A$. Indeed, differentiation for $e^{isK}$, $K$ Hermitian, gives commutation with the sum of the $K$'s on the factors. Exponentiating gives commutation for positive definite matrices, and polar decomposition and continuity suffice. Applying arbitrary $A$ to the distinct basis vectors now shows the difference annihilates every simple tensor.

These vectors factor over sites. Their pairwise inner products equal $D^{\#\mathrm{cycles}(\pi^{-1}\sigma)-T}$, by counting fixed basis tensors. A permutation with cycle deficit $k$ is a product of $k$ transpositions, by splitting cycles. Hence for $D\ge1024T^2$, the Gram matrix differs from identity in operator norm by at most

$$
                    \beta=\sum_{k\ge1}1024^{-k}=1/1023
$$

by the absolute row sums.

### 4.2. A gap on groups of sites

Let $\ell=\lceil\log_2(1024T^2)\rceil$. Partition the line into consecutive groups of $\ell$ or $\ell+1$ qubits. This is possible eventually since $T$ grows polynomially and $\lfloor n/\ell\rfloor\ge\ell$, so the remainder can be distributed one site at a time. On each group the column map $V:e_\pi\mapsto v_\pi$ is within $\beta$ in norm of an isometry $W$ by polar decomposition and the Gram bound. Its norm is below 2.

On two or three consecutive groups the permutation column map is a tensor product of the respective maps restricted to the equal-index subspace. Replacing the maps by their isometries changes that column map by at most $k2^{k-1}\beta$ for $k=2,3$, by telescoping. If a map is within $s<1$ of an isometry, its singular values differ from 1 by at most $s$ and its polar isometry is within $2s$ of the comparison isometry. Thus the corresponding range projections differ by at most $4s$. In the isometric model the projections on two adjacent pairs of groups commute and their product is exactly the projection on three equal indices, with zero action outside the specified local spans. For three neighboring groups $A,B',C$ this proves

$$
 \|P_{AB'}P_{B'C}-P_{AB'C}\|\le(16+16+48)\beta<1/10.             \tag{7}
$$

All inclusions of the triple range into the two pair ranges are exact before approximation.

Let $E_j=I-P_{\text{groups }j,j+1}$. On the complement of the triple range the two pair projections have product norm at most $1/10$. Their sum has norm at most $1+1/10$, as follows by multiplying the row operator of the two projections by its adjoint in the two possible orders and bounding the off-diagonal blocks. Hence
$(E_j+E_{j+1})^2\ge(9/10)(E_j+E_{j+1})$, including on the common zero space. On squaring $H_c=\sum E_j$, each adjacent anticommutator is therefore at least $-(E_j+E_{j+1})/10$, and disjoint ones are positive semidefinite. This gives $H_c^2\ge(4/5)H_c$.

### 4.3. Comparison with actual gates

Write $H_S=\sum_{e\subset S}(I-P_e)$ over nearest-neighbor edges and $H_n$ for the whole line. On any interval of $m\ge2$ sites and dimension $D=2^m$ we claim

$$
             I-P_S\ \le\ C_0 T^2 D^2 m^4 H_S                   \tag{8}
$$

for an absolute constant $C_0$. To verify it, let $v$ be any vector and $E=\langle v,H_S v\rangle$. Any one edge unitary moves $v$ in the representation by at most $2\sqrt E$, by subtracting the fixed projection. A product of $j$ edge unitaries moves it by at most $2j\sqrt E$ by telescoping with unitaries on the left.

For a Hermitian $K$ denote the derivative of the representation of $e^{isK}$ at zero by $\mathcal D_K$. Its norm is at most $2T\|K\|$ and it is real linear in $K$. For a one-site $Z$, $\mathcal D_Z$ annihilates the range of an adjacent edge projection, so $\|\mathcal D_Z v\|\le2T\sqrt E$. Any nonidentity Pauli string $P$ is a conjugate of a single $Z$ by $O(m^2)$ nearest-neighbor gates. Start at one site of its support, extend $Z$ to each additional site by a controlled NOT with that site as control and the starting site as target, using swaps and undoing them for nonadjacent gates. Rotate the resulting $Z$'s by one-site basis changes. Those changes can be implemented on an edge. Conjugating the derivative and applying the product displacement bound to the inverse circuit gives
$\|\mathcal D_Pv\|\le C_1 Tm^2\sqrt E$. The identity derivative is zero.

Every unitary on $S$ is $e^{iK}$ with $\|K\|\le\pi$, by the spectral theorem. In the Pauli expansion of $K$, the sum of squared coefficients is $D^{-1}{\rm tr}(K^2)\le\pi^2$, hence their absolute sum is at most $\pi D$. Integrating the derivative from 0 to 1, the displacement of $v$ is at most $\|\mathcal D_Kv\|\le C_1\pi DTm^2\sqrt E$. Average its square over the unitary group to get $2\|(I-P_S)v\|^2$ on the left. This proves (8).

For the full line (8) identifies the kernel of $H_n$ with the global Haar range. The kernel of $H_c$ is the same, since every edge is covered by some group pair and the global range is fixed by all pairs. On each pair, $D=O(T^4)$ and $m=O(\log T)$. Each edge is counted at most twice, so (8) gives $H_c\le O(T^{10}\log^4 T)H_n$. The preceding gap bound implies

$$
                   H_n\ge T^{-12}(I-P_{[n]})
$$

for all sufficiently large $n$.

### 4.4. From the gap to (6)

In one brickwork step, successively apply the $n-1$ edge projections to a unit vector orthogonal to the global range. Write $s_j$ for the norm lost in the displacement at projection $j$, so $\sum_j s_j^2$ is the decrease of squared norm. The distance of the original vector to the range of the $j$-th projection is at most $\sum_{k\le j}s_k$. Its energy is thus at most $n^2\sum_j s_j^2$. This yields a contraction factor at most $\exp[-T^{-12}/(2n^2)]$ on that complement. Independence multiplies the moment maps. After $L$ steps the norm difference from the global projection is at most $\exp(-n^2T^8/2)\le N^{-4T}$ eventually. Fixed outside unitaries preserve this bound.

Each output monomial of degree $k\le T$ is a matrix element between unit vectors of the $k$-copy moment representation. Pad to $T$ with normalized vectorized identities, which are fixed unit vectors for the extra copies. This proves (6) by linearity. In particular the mean collision probability is at most $2/(N+1)+N^{1-4T}$, using the Haar second moment derived next.

## 5. A bounded test on typical outputs

Write $\psi=U|0^n\rangle$, $X_i=N|\psi_i|^2$, $X=X_1$ under full Haar measure. A Haar vector can be produced by normalizing independent complex standard Gaussians, by rotation invariance. The squared moduli before normalization are independent exponentials of common rate by polar coordinates. Changing variables to their sum and proportions gives a Jacobian proportional to the sum to power $N-1$, hence uniform proportions on the simplex. In particular

$$
 \Pr_H(X>x)=(1-x/N)^{N-1}\quad(0\le x\le N),\qquad
 \mathbb E_H X^k=\frac{k!N^k}{N(N+1)\cdots(N+k-1)}\le k!.       \tag{9}
$$

The first formula follows by rescaling the remaining simplex. The second follows by integrating the tail. Its density is at most 1 and equals $e^{-x}+O(1/N)$ uniformly on $[0,1]$, by expanding the logarithm. Write

$$
 L_H(c)=\mathbb E_H(c-X)_+=c-1+(1-c/N)^N=c-1+e^{-c}+O(1/N)
 \qquad(0\le c\le1).
$$

The exact identity follows by integrating the distribution function from 0 to $c$.

Let $R=16n$. In the circuit ensemble, with probability at least $1-2N^{-3}$ for large $n$, all $X_i\le R$. Indeed (6) transfers the $n$-th moment with error at most $N^{n-4T}$. Use (9), Markov's inequality and a union bound. We only use this event once, independently of the choice of procedure.

For $0<c\le1$ we construct a degree at most $d$ real polynomial $P_c(x)$ with values in $[0,1]$ on $[0,R]$. The test favors low-probability outcomes. Uniformly there,

$$
 \big|(c-x)_+-(c-x)P_c(x)\big|
 \le C_2\frac{\sqrt R}{d}\,(\sqrt x+\sqrt c).                    \tag{10}
$$

Also $\|P_c\|_{\rm coef}\le C_3^{d+1}$ for an absolute constant. To see this, set $x=R\sin^2(\theta/2)$ with $\theta\in[0,\pi]$ and define $\theta_c$ likewise. On the circle convolve the indicator of $[-\theta_c,\theta_c]$ with the nonnegative kernel

$$
 \frac{1}{2\pi(d+1)}
 \left|\sum_{j=0}^d e^{ij\theta}\right|^2 .
$$

It has integral one by orthogonality. The result is an even trigonometric polynomial with cosine coefficients bounded in absolute value by 2. Replacing $\cos(j\theta)$ by its polynomial in $1-2x/R$ gives $P_c$. The recurrence $C_{j+1}(y)=2yC_j(y)-C_{j-1}(y)$, starting from $1,y$, bounds the coefficient norm by an absolute exponential since $\|1-2x/R\|_{\rm coef}\le3$.

At distance $s>0$ from the nearest boundary, the convolution error is at most $C/(ds)$. Indeed the geometric sum has modulus at most $\pi/|\theta|$ for $0<|\theta|\le\pi$, and we integrate its normalized square beyond $s$. Here $s=|\theta-\theta_c|$ and
$|x-c|\le(\sqrt x+\sqrt c)\sqrt R\,s/2$. This proves (10), also at equality by continuity of the weighted error.

For a Haar output vector, write

$$
 \mu_f(c)=\mathbb E_H[(1-f+fX)P_c(X)],\qquad
 \lambda(c)=\mathbb E_H[(c-X)P_c(X)] .
$$

Below, $N^{o(1)}$ denotes a bound whose logarithm is $o(\log N)$, uniformly for the fixed polynomial budgets and all $c$. For $Z=\max_i X_i$, (9) gives

$$
    \|Z\|_k\le N^{1/k}k\quad(k\text{ a positive integer}),        \tag{11}
$$

where $\|\cdot\|_k$ denotes the $L^k$ norm. Consequently
$\max_i(|P_c(X_i)|+|P_c'(X_i)|)$ has $L^k$ norm $N^{o(1)}$ for any polynomially bounded $k\ge n$. This follows from the coefficient bound times $(d+1)(1+Z)^d$, using (11) at order $dk$ and $d\log n=o(n)$. The same bound holds with an additional factor $1+Z$. Under Haar measure $\Pr(Z>R)\le N\exp[-(N-1)R/N]$ by (9). By Cauchy–Schwarz, contributions outside $Z\le R$ to these first moments are $O(N^{-4})$. Thus uniformly

$$
 -O(N^{-4})\le \mu_f\le1+O(N^{-4}),\qquad
 |\lambda(c)-L_H(c)|=O(n^{-1/4}).                                 \tag{12}
$$

For the latter, use (10) and $\mathbb E\sqrt X\le1$.

Put $\kappa=n^{-1/12}$, and use a grid ${\cal C}$ consisting of $\kappa,1$ and all multiples of $1/n$ in that interval. For every point of this grid and all sufficiently large $n$,

$$
       \mu_0-\mu_1=\lambda(c)+(1-c)\mu_0\ \ge0 .                 \tag{13}
$$

Indeed $L_H(c)\ge c^2/(2e)-O(1/N)$ by the density estimate, and $\kappa^2\gg n^{-1/4}$. This sign will keep the noisy-sample contribution exact even when $F-G$ is very small.

## 6. A concentration estimate uniform over fixed summaries

A subprobability kernel $K$ assigns to each tuple of $t$ labels a nonnegative vector of mass at most one. We can pre-draw and pad all samples. For fixed $K$ put

$$
  q_i(\psi)=\mathbb E_{Y\sim w_G^{\otimes t}}K_i(Y),\qquad
  M(\psi)=\sum_i q_i(\psi),\qquad
  H_K=\{i:\mathbb E_H q_i>N^{-1/2}\}.
$$

Then $|H_K|\le\sqrt N$. Define

$$
 D_K(\psi)=\sum_{i\in H_K}q_i(\psi)+
             \sum_{i\notin H_K}q_i(\psi)P_c(X_i).
$$

Test value 1 on the heavy set prevents a kernel concentrated on a few fixed labels from spoiling the concentration estimate.

**Lemma 4.** With all gates outside one block fixed, for any fixed $K$ independent of the remaining block, each statistic

$$
 M,\qquad D_K,\qquad W_f=\sum_i (w_f)_iP_c(X_i)
$$

differs from its full Haar mean by at most $N^{-1/16}$, except with conditional probability at most $N^{-r/8}$ for sufficiently large $n$. The bounds are independent of the outside unitaries and the particular kernel. The assertion includes $t=0$.

**Proof.** We first prove a useful spherical inequality. For a smooth real function $A$ on the real unit sphere in $2N$ dimensions and even $2\le k\le N$,

$$
 \|A-\mathbb E_H A\|_k
 \ \le C\sqrt{k/N}\,\|\,|\nabla_S A|\,\|_k .                     \tag{14}
$$

Let $g,g'$ be independent real standard Gaussian vectors. Extend $A$ radially to nonzero vectors. Jensen bounds the left side by $\|A(g)-A(g')\|_k$. Integrate along $g\cos s+g'\sin s$ for $0\le s\le\pi/2$, a path avoiding zero almost surely. At each time its derivative is an independent standard Gaussian relative to the position, by orthogonal rotation. The conditional derivative of the function therefore has the moments of a one-dimensional Gaussian times the spherical gradient norm divided by the radius. The $k$-norm of the one-dimensional Gaussian is at most $\sqrt k$ by the even moment recursion. The radius is independent of direction, with inverse $k$-th moment $1/[(2N-2)(2N-4)\cdots(2N-k)]$ by integrating the radial Gaussian density. Minkowski's inequality over the path proves (14).

For a unit tangent vector $v$, the directional derivative of $(|\psi_i|^2)_i$ has absolute sum at most $2\sum_i|\psi_i||v_i|\le2$. The product rule for the $t$ draws and the subprobability property then give $\sum_i|\partial_v q_i|\le2t$. Thus $M,q_i$ have gradient norms at most $2t$. For $Z_q=\max_{i\notin H_K}q_i$ (zero for an empty maximum), (14) implies

$$
 \|Z_q\|_{2r}\le N^{1/(2r)}
       \big(N^{-1/2}+2Ct\sqrt{2r/N}\big)=N^{-1/2+o(1)}.           \tag{15}
$$

Here $2r\le N$ eventually. Differentiate $D_K$. The terms differentiating $q_i$ are bounded in norm by $2t(1+\max_i|P_c(X_i)|)$. The other terms are bounded by

$$
  2N\max_i|P_c'(X_i)|\left(\sum_{i\notin H_K}q_i^2|\psi_i|^2\right)^{1/2}
  \le 2\sqrt N\max_i|P_c'(X_i)|\sqrt{Z Z_q}.
$$

By Hölder with exponents $2,4,4$ for the derivative factor and the two square roots, (11) and (15) give an $L^r$ bound $N^{1/4+o(1)}$ on the gradient. By (14),

$$
                 \|D_K-\mathbb E_H D_K\|_r\le N^{-1/4+o(1)}.     \tag{16}
$$

The estimate for $M$ is at least as strong. The statistic $W_f$ is the special case of returning one draw at fidelity $f$, with no heavy coordinates since its means are $1/N$.

Transfer these even moments via (6). Each $w_G(i)$ has coefficient norm at most 1 as a polynomial in $p$. Summing across $N^t$ transcripts costs at most $N^t$ for the total coefficient norm of the $q_i$, because the kernel has mass at most 1 per transcript. Substituting $Np_i$ into $P_c$ costs at most $C_3^{d+1}N^d$. Centering by the Haar mean and raising to power $r$ therefore costs at most $N^{2T}$ eventually, also for $W_f$ with a single draw. The degrees are at most $T$. The centered moment error is at most $N^{-2T}$, so (16) and Markov's inequality at threshold $N^{-1/16}$ give the stated $N^{-r/8}$ bound. This proves the lemma.

## 7. How much a sample transcript can reveal

**Lemma 5.** For every kernel above and $c\in{\cal C}$,

$$
      \mathbb E_H D_K\ \ge\ \mu_G(c)\,\mathbb E_H M
                                     - N^{-1+o(1)}.              \tag{17}
$$

**Proof.** First give the heavy labels the polynomial test too. This can only decrease the statistic on $Z\le R$ and changes the asserted lower bound by at most $O(N^{-4})$ elsewhere by (11)–(12). Because Haar output probabilities are exchangeable, the expectation of $\sum_i q_iP_c(X_i)$ and of $M$ are unchanged by averaging the kernel over simultaneous permutations of all input and output labels. Also average over permutations of input positions, valid because the replies are iid conditional on $\psi$. After both averages, on **any ordered distinct tuple** the kernel assigns total mass $\alpha$ uniformly to the observed labels and mass $\beta'$ uniformly to the others, for constants $\alpha,\beta'\ge0$ with $\alpha+\beta'\le1$. Transitivity on distinct tuples and the stabilizer on the complement give the constant masses and uniformity among unobserved labels. Averaging over input positions gives uniformity among observed labels. For $t=0$ put $\alpha=0$.

Under Haar averaging, a repeated input occurs with probability at most

$$
 \binom{t}{2}\mathbb E_H\sum_i w_G(i)^2
 =\binom{t}{2}\left(\frac{1-G^2}{N}+\frac{2G^2}{N+1}\right).
$$

On the typical maximum event the statistic is bounded by 1. Therefore for its expectation we may replace the symmetrized rule by one using mass $\alpha$ on a uniform input position and $\beta'$ on a fresh uniform label, at a cost $O(t^2/N+t/N+N^{-4})$. The $t/N$ term is the TV distance between uniform and uniform on the complement on a distinct tuple. For the mean mass the same bound holds. The replacement expectation is $\alpha\mu_G+\beta'\mu_0$, at least $(\alpha+\beta')\mu_G$ by (13). This proves (17). Only the Haar mean was symmetrized. Concentration holds for the original, possibly highly asymmetric, rule.

## 8. Adaptive reads, the error curve and its attainment

Fix one of the $2^b$ possible summaries. Pre-draw the $t$ sample replies. On each run that omits a block, assign the run to the smallest index of an omitted block. For each $j$, retain only runs assigned to $j$, obtaining a subprobability kernel $K_j$ on the tuple. **For fixed gates outside $j$ this kernel does not depend on block $j$.** Simulate until the first attempted read of $j$, discarding the run immediately if that occurs. Otherwise the entire run and the assignment are determined by the outside data, tuple and private coins. Algorithms can be taken total on every input, or a nonterminating branch on an unused summary can be given zero submass. The advice is held fixed in this argument, never conditioned upon.

For each $j$ apply Lemmas 4 and 5 conditionally and integrate over the other gates. A union bound over $j$, grid points and **all summary values** costs at most $O(B(n+2)2^b N^{-r/8})=o(1)$. Include the events for $W_F,W_0,W_1$ and the maximum bound from Section 5. The union bound for the statistics is at most $N^{-3}$ eventually because $r=2(n+b+1)$. Including the maximum event gives total failure at most $3N^{-3}$. On this single good event the actual circuit-dependent summary can be used. A fresh randomized message correlated with the private run is outside this model.

Write $M_j,D_j,H_j$ for the quantities of Sections 6–7 for the selected kernels. On the good event,

$$
 \sum_j M_j=1-h,\qquad
 D_j\ge \mu_G M_j-O(N^{-1/16})
$$

for each grid test. For that circuit, set the test equal to 1 on $\bigcup_j H_j$ and to $P_c(X_i)$ elsewhere. It belongs to $[0,1]$, so its expectation under $Q_U$ minus its expectation under $w_F$ is at most TV, by summing positive differences. Its $Q_U$-expectation is at least $\sum_j D_j$, since on full reads its contribution is nonnegative. Its $w_F$-expectation is at most $W_F+BR/\sqrt N$, using $|H_j|\le\sqrt N$. We conclude, for every grid point,

$$
 \begin{split}
 {\rm TV}(Q_U,w_F)
 &\ge (1-h)\mu_G(c)-\mu_F(c)-O(N^{-1/32})\\
 &=\mathbb E_H\big[(a(1-X)-h)P_c(X)\big]-O(N^{-1/32}).          \tag{18}
 \end{split}
$$

The polynomial factors in $n$ have been absorbed in the smaller exponent. This reasoning does not assume independence of the block-read events or uniformity of the skipped index.

If $a\le h$, (2) is immediate. Otherwise let $c_*=1-h/a\in(0,1]$. The positive part of the linear function in (18) has exponential-distribution integral

$$
 a\,L_\infty(c_*),\qquad
 L_\infty(c)=\int_0^c(c-x)e^{-x}\,dx=c-1+e^{-c}.
$$

This equals (1). Note the important inequality $a c_*=\Delta-h(1-G)\le\Delta$. If $c_*<\kappa$, the curve is at most $a c_*^2/2\le\Delta\kappa/2$. Otherwise choose a grid point within $1/n$. By (12), the Lipschitz bound 1 for $L_H$, and $|\mu_0|\le1+O(N^{-4})$, (18) is at least

$$
      aL_\infty(c_*)-O(a n^{-1/4}+N^{-1/32}).
$$

Here $a\le\Delta/\kappa$. Both cases imply (2). The grid is needed because $h$ itself can depend on the circuit.

### Matching upper bound

On a branch of probability $1-h$ output one $w_G$ draw without reading any block. On the other branch read everything and compute the target. Set $u'_i=(1-h)w_G(i)$ and $v_i=(w_F(i)-u'_i)_+$. When $h>0$, $\sum_i v_i\ge h$. Return a sample of $v/\sum_i v_i$ on this branch. The resulting law adds mass only where there was a deficit and never overshoots there. Its exact TV error, also for $h=0$ by omitting that branch, is

$$
     \sum_i (u'_i-w_F(i))_+
       =\frac1N\sum_i (a(1-X_i)-h)_+.                            \tag{19}
$$

This is an information-theoretic strategy on exact gate data. It can use arbitrary computation to evaluate probabilities. For a finite implementation, if the computed ideal vector is within $\zeta$ of the true one in TV, (19) for the computed vectors changes by at most $2\zeta$, since positive excess is the maximum over subsets. Using the true reply law on the partial branch and comparing with the true target costs at most another $2\zeta$ by the triangle inequality. This permits arbitrary slack with sufficiently accurate gate inputs.

The expression is zero for $a\le h$. Otherwise write $L_U(c)=N^{-1}\sum_i(c-X_i)_+$. On the same good event as above, uniformly on the grid,

$$
 \begin{split}
 L_U(c)&=c W_0-W_1+O(n^{-1/4})\\
       &=\lambda(c)+O(n^{-1/4})=L_\infty(c)+O(n^{-1/4}).
 \end{split}
$$

The first step uses (10) and $N^{-1}\sum_i X_i=1$. Both functions are 1-Lipschitz, so the estimate extends to $[\kappa,1]$. For $c_*<\kappa$, convexity and $L_U(0)=0$ give $L_U(c_*)\le(c_*/\kappa)L_U(\kappa)$, with $L_U(\kappa)=O(\kappa^2)$. Multiplication by $a$ gives the same error bounds as before. This completes Theorem 1.

The leading constant at $h=0$ is thus exactly $1/e$. For $G=0$, full reads on fraction $F$ suffice for zero error, and any fixed relative saving below this fraction incurs positive error on the $F$ scale. With $h=1$ the lower bound vanishes, as required for unrestricted access.

### Ordinary draws with the card's approximation promise

**Corollary 6.** Let $t\ge1$ and require that on every run at least one block remains unread. Replace the source of replies by any law $S_U$ within $\varepsilon F$ of $w_F$ on every circuit. The target is now $p$. For $0\le\varepsilon\le 1/e$ the worst-case optimal typical error is

$$
        (1-F)/e+\varepsilon F
       +O\big(((1-F)+\varepsilon F)n^{-1/12}+N^{-1/32}\big).
$$

More precisely, one procedure achieves the upper bound on a common high-probability set for every such source, and one admissible source gives the corresponding lower bound with high probability for each procedure. The probabilities here are over circuits. No efficiency of the source is required in this ordinary-draw model.

**Proof.** Returning one reply costs at most $\varepsilon F+(1-F){\rm TV}(p,u)$. The estimate for $L_U(1)={\rm TV}(p,u)$ above gives $1/e+O(n^{-1/4})$ on a set of probability $1-o(1)$. This upper bound also holds on its intersection with any promised good set of instances.

Put $v_n=1/e+n^{-1/8}$, $g=F(1-\varepsilon/v_n)$. On the event $L_U(1)\le v_n$, take $S_U=w_g$. Otherwise take $S_U=w_F$. This is always admissible because ${\rm TV}(w_g,w_F)=(F-g)L_U(1)$, and the fallback event has probability $o(1)$. On the first event the entire transcript is distributed identically to the experiment with fixed source fidelity $g$. Apply Theorem 1 with target fidelity 1, source $g$ and $h=0$, then intersect with that event. One may enforce the read restriction on every transcript by stopping before a last-block read. The leading lower bound is

$$
           (1-g)/e=(1-F)/e+\varepsilon F/(1+e n^{-1/8}).
$$

Since $1-g\le(1-F)+e\varepsilon F$, the stated error follows. The source is specified independently of the decoder. In particular this construction does not hide any failed circuits inside the allowed exceptional fraction.

## 9. Scope of the contribution and source guide

The seeded improvement concerns the original white-noise equivalence, including its error, exceptional fraction and assumptions. The access theorem concerns a separate obstruction to replacing the seeded oracle by ordinary samples or to using only a partial description. Its proof uses a bounded test of low output probabilities, controls arbitrary output kernels after assigning test value 1 on a small set, and transfers high moments before selecting the circuit summary. It gives a sharp high-probability tradeoff rather than only a bound on mean error. The gate budgets and the distinction between fixed summaries and sample-dependent messages are essential to the statement.

The following sources specify the comparison points. The analytical proofs above do not require a conjecture about the precision of random-circuit counting, a conjectured output law, or numerical simulation.

* [Random quantum circuits transform local noise into global white noise](https://arxiv.org/pdf/2111.14907#page=68), Appendix C, Conjectures 1–2, Theorem 4, equations (392)–(394), and Corollary 1. The seeded interface, approximate counting approach and converse by mixing are prior work. Equations (392)–(393) give the $4\varepsilon$ coefficient and additional failure slack for anticoncentrating ensembles.
* [Local random quantum circuits are approximate polynomial-designs](https://arxiv.org/pdf/1208.0692#page=13), Lemma 17, and [Random quantum circuits are approximate unitary $t$-designs in depth $O(nt^{5+o(1)})$](https://arxiv.org/pdf/2203.16571#page=8), Definitions 1–2 and Corollary 1. The invariant space, near orthogonality of permutation vectors and polynomial design depth are background. Section 4 proves a sufficient version so that the architecture and moment normalization are explicit.
* [Error mitigation for short-depth quantum circuits](https://arxiv.org/pdf/1612.02058#page=11), supplementary sections IV–V, equation (45) and depolarizing example. The signed expansion and its cost are prior work. Section 3 uses the two conditional sign laws to produce an actual sample with NP access.
* [Hardness and Complexity Transition of Noisy Random Circuit Sampling](https://arxiv.org/pdf/2607.20804#page=6), Definition 6, Conjecture 1, Theorems 2–4 and Lemma 5. Its weak local-noise hardness route starts with ideal average-case probability estimation. [On the complexity of random circuit sampling under general single-qubit noise](https://arxiv.org/pdf/2612.34989#page=9), Theorem 4 and Appendix E, distinguishes the counting-based logarithmic dissipation regime from a direct sampling argument at small constant total dissipation. Equation (5) specifies our different oracle and accuracy costs for depolarizing noise.
* [Exponential improvements to the average-case hardness of BosonSampling](https://arxiv.org/pdf/2411.04566v2#page=31), Appendix B, Corollary 2. The RCS estimation result has additive scale $2^{-n-O(n^\alpha)}$ for fixed $\alpha>0$ in its stated depth regime. Nothing above takes $\alpha$ to depend on $n$ or infers constant-TV sampling hardness from that precision.

**Open part.** An ordinary classical algorithm with the full description may inspect every block on every run. A PH-hardness proof for such algorithms at constant scaled TV and the card's exceptional fraction remains open here.
