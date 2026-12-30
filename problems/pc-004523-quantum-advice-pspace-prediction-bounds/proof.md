# Sharp average prediction bounds for quantum circuits in nearly matching deterministic space

**Partial Result · Physics Commons [PC-4523 (PC-004523)](https://openrsi.foundation/openrsi-physics/commons/p/PC-004523/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and scope

All decision languages below are total, with explicit binary inputs and no oracle. Logarithms are binary. A predictor has at most $s$ unitary gates on at most three wires each, with arbitrary complex entries, clean ancillas, an arbitrary input-independent mixed advice state and one final computational-basis output bit. The circuit and state can depend on the length. Even if more advice is supplied, only the reduced state on the at most $3s+1$ advice wires touched or read matters. Fixed universal gate sets are included.

**Theorem 1.** For each fixed integer $k\ge1$, put $s=n^k$. There is a language $H_k$ complete for PSPACE under polynomial-time many-one reductions and decidable in

$$
  \mathrm{DSPACE}\big(s\log^2(2s)\big)
$$

such that at every sufficiently large length $n$, simultaneously for every such predictor $C$,

$$
 \left|\Pr_{x\text{ uniform},C}[C(x)=H_k(x)]-\tfrac12\right|
 \le O\left(\sqrt{\frac{s\log(2s)}{2^n}}\right).                    \tag{1}
$$

For $k\ge2$ this order is best possible even against classical circuits, up to absolute constants. The construction and upper bound on advantage also work for any polynomially bounded, space-efficiently computable $s\ge n$ (computing the budget must fit the displayed space).

Moreover, for **every** sufficiently large $n$, truth of any quantified Boolean formula of bit length at most $\lfloor n/16\rfloor$ reduces to predicting $H_k$ at that one length. The reduction is randomized polynomial time and nonadaptive. Each individual query is exactly uniform. Expected error at most $1/256$ on a uniform input suffices for success above $2/3$ on each formula. The queries can be correlated. This part is a reduction between explicit decision tasks. A predictor can simply be run on the generated strings.

Consequently, for **each** $k$, BQP = PSPACE if and only if some standard BQP-model uniform polynomial-size quantum predictor (without advice) achieves uniform average error at most $1/256$ for $H_k$ at all sufficiently large lengths. The forward direction uses amplification. In the reverse direction run the reduction with fresh predictor executions, handle finitely many exceptions by hardwiring, and use TQBF completeness. Equation (1) rules out all sizes through $n^k$, even allowing nonuniformity and advice. It leaves larger polynomials for that same $H_k$ open. In particular, the quantifiers proved here are $\forall k\,\exists H_k$, and the construction does **not** supply one language defeating all polynomials. The circuit bound is measured at the encoded length, with no such bound claimed for an arbitrary encoding of TQBF itself.

**Technical result.** For $K\ge16,\ N=2^j,\ 0\le j\le K,\ D\le2^K$, a sign vector computable coordinate by coordinate from $O(K\log K)$ fair bits satisfies, for any fixed Hermitian contractions $A_i$ of dimension $D$,

$$
 \Pr\!\left[\left\|\sum_{i<N}\sigma_i A_i\right\|>80\sqrt{KN}\right]
 \le 2^{-5K}.                                                    \tag{2}
$$

Here and below matrix norm without a subscript is operator norm. The generator is independent of the matrices. It is the binary case of Lemma 4 below. Section 7 derives a further application to strong matrix samplers with $O(\varepsilon^{-2}\log(2D/\delta))$ samples and $m+O(K_0\log^2 K_0)$ seed bits, $K_0=\lceil\log(2D/(\varepsilon\delta))\rceil+16$, for an $m$-bit domain. That application is independent of the completeness argument.

### Why the space and precision matter

With $K$ of order $s\log s$, direct $O(K)$-wise independent signs at $2^n$ positions would normally use $O(nK)$ seed bits. Replacing all gates by additive approximations at the exponentially small scale in (1) would also cost order $sn$ bits for a straightforward grid. We address both losses. We preserve *block averages of matrix squares* while reducing the number of positions, and expand the bra and ket independently on a coarse grid. The latter gives a convex combination of bounded cross terms with **zero** approximation error. Advice is controlled in operator norm. Finally a bitwise trace test avoids storing high powers. The uniform reduction uses a code of the quantified-formula truth table at all positions, so that decoding works even if a predictor is wrong everywhere on the particular strings used by the many-one reduction.

## 2. Matrix moments

For a random $D\times D$ matrix write

$$
 \|X\|_{[a]}=(\mathbb E\,\tau |X|^a)^{1/a},\qquad \tau=D^{-1}\operatorname{Tr}.
$$

We use the Schatten triangle and Hölder inequalities, also on the probability space, and monotonicity of these normalized moments. In particular,
$\Pr[\|X\|>u]\le D(\|X\|_{[a]}/u)^a$.
All random variables in the argument can have finite support.

**Lemma 2 (centered sums).** For independent, centered Hermitian matrices $Y_1,\ldots,Y_t$ with $\|Y_i\|_{[2p]}\le M$, $p$ a positive integer,

$$
 \left\|t^{-1}\sum_iY_i\right\|_{[2p]}\le 2pM/\sqrt t.
$$

Expand the trace. A word with any singleton index has zero expectation by conditioning on the other matrices, even with interleaving factors. A surviving word has at most $p$ labels. An ordered list of $p$ labels allowing repetitions and a map from the $2p$ positions to that list give at most $t^p(2p)^{2p}$ possibilities. Each expected normalized trace has absolute value at most $M^{2p}$ by Hölder. Taking roots gives the claim.

**Lemma 3 (variance bound).** Let $X_i$, $1\le i\le q$, be independent centered Hermitian matrices with $\|X_i\|\le R$. Suppose

$$
 \left\|q^{-1}\sum_i\mathbb E X_i^2\right\|\le2,\qquad
 4pR^2/\sqrt q\le1.
$$

Then $\|q^{-1/2}\sum_iX_i\|_{[2p]}\le5\sqrt p$. The same conclusion holds for $R\le1$ without either extra condition.

Here is a derivation to specify exactly the noncommutative estimate being used. With fixed Hermitian $B_i$, fair independent signs and $S=\sum_i\sigma_i B_i$,

$$
 \mathbb E_\sigma\tau S^{2p}\le(2p-1)^p\tau\left(\sum_i B_i^2\right)^p. \tag{3}
$$

For $p=1$ expand directly. Otherwise write the left side as $\sum_i\mathbb E\sigma_i\tau B_i S^{2p-1}$. Condition on all signs except $i$, writing $U,V$ for the two values of $S$. Telescope $U^{2p-1}-V^{2p-1}$ using $U-V=2B_i$. With $a=2p-2$, the resulting terms are $\tau B_i U^l B_i V^{a-l}$ for $0\le l\le a$. In eigenbases of $U,V$, the weights are squared absolute matrix elements of $B_i$. Scalar weighted AM–GM bounds the term above by

$$
 (l/a)\tau B_i^2|U|^a+(1-l/a)\tau B_i^2|V|^a .
$$

Summing in $l$, taking expectations and applying Hölder gives at most
$(2p-1)(\tau(\sum B_i^2)^p)^{1/p}(\mathbb E\tau S^{2p})^{1-1/p}$.
This proves (3), including the zero case.

Subtract independent copies inside the norm by conditional Jensen, insert signs by symmetry of independent differences, then use the triangle inequality and (3) conditionally. The resulting bound is

$$
 \left\|q^{-1/2}\sum X_i\right\|_{[2p]}
 \le2\sqrt{2p-1}\left\|q^{-1}\sum X_i^2\right\|_{[p]}^{1/2}.
$$

The last norm before its square root is at most 3 by Lemma 2 on $X_i^2-\mathbb E X_i^2$ with $M=2R^2$, or at most 1 directly if $R\le1$. This proves Lemma 3.

## 3. Reducing the number of positions with random shifts

**Lemma 4.** Let $K,j,D,N$ be integers as in (2), $1\le b\le K$, $G=\mathbb F_2^b$, $h=\lceil\log K\rceil$, $H=256h$. There is an explicit generator of $Z_0,\ldots,Z_{N-1}\in G$ from $O(K\log K)$ bits. For any fixed centered functions $A_i:G\to\mathrm{Herm}(D)$ with $\|A_i(z)\|\le1$ and $\mathbb E_z A_i(z)=0$ under uniform $z$,

$$
 \Pr\left[\left\|N^{-1/2}\sum_i A_i(Z_i)\right\|>
 80\sqrt K\,w(b)\right]\le2^{-5K},\qquad
 w(b)=\begin{cases}1& b\le H,\\2^{b/8}&b>H.\end{cases}             \tag{4}
$$

One output can be evaluated in time polynomial in $K$ and $O(K\log K)$ space. Taking $b=1,\ A_i(z)=(-1)^z A_i$ proves (2).

**Construction.** Keep the current log number of positions $j$, initially the one given, and let $L=\max(H,b)$. When $j\ge2L$, set

$$
 r=\lceil j/2\rceil,\quad q=2^{j-r},\quad p=\lceil4096K/r\rceil.
$$

Draw fresh $4p$-wise independent uniform shifts $y_i\in G$ at the $2^j$ positions. Group consecutive runs of $q$ into one position each. For the analysis replace the current functions by

$$
 B_a(z)=q^{-1/2}\sum_{i=aq}^{(a+1)q-1} A_i(z+y_i).
                                                                    \tag{5}
$$

Set $j=r$ and repeat. At termination draw fresh $2p_*$-wise independent uniform labels, with $p_*=K$ for $b\le H$ and $p_*=\lceil64K/b\rceil$ otherwise. The label at each original position is its terminal ancestor's label plus every shift on the path. Identity (5) preserves the normalized sum exactly. No function or matrix is accessed by the generator.

**Invariant.** After $v$ reductions the functions are centered, have norm at most $2^{j/32}$, and on every aligned dyadic interval $I$ of length at least $2^{\lfloor j/2\rfloor}$ satisfy

$$
 \frac1{|I|}\sum_{i\in I}\mathbb E_z A_i(z)^2
 \preceq (1+v/K)\mathbf 1.                                        \tag{6}
$$

Here aligned means starting at a multiple of the interval length. Initially these properties hold. There are at most $K$ reductions. Condition on the past satisfying them. Centering after (5) holds identically by translation.

First analyze a step using fully independent shifts. For fixed $a,z$, the run in (5) is covered by (6). Lemma 3 at parameter $2p$ gives
$\|B_a(z)\|_{[4p]}\le5\sqrt{2p}$, with randomness over shifts. In fact

$$
 8p\,2^{j/16}/\sqrt q\le 8p\,2^{1/2-3j/16}\le1 .
$$

We used $j\ge512h,\ p\le8192K$. Also $5\sqrt{2p}\le640\sqrt K\le K^4\le2^{r/64}$. Thus the chance of exceeding $2^{r/32}$ at one $a,z$ is at most $2^{K-pr/16}\le2^{-255K}$.

Put $Y_a=\mathbb E_z B_a(z)^2-\mathbb E_y\mathbb E_z B_a(z)^2$. Independence and centering give

$$
 \mathbb E_y\mathbb E_z B_a(z)^2
   = q^{-1}\sum_{i\text{ in run }a}\mathbb E_z A_i(z)^2 .
$$

Thus on any new interval the expected energy is at most the old bound. The $Y_a$ are independent under full independence, centered and satisfy $\|Y_a\|_{[2p]}\le 100p$ by Jensen, triangle and the $4p$ estimate. On an interval of $t\ge2^{\lfloor r/2\rfloor}$ runs, Lemma 2 bounds the $2p$ norm of their average by $200p^2/\sqrt t$. Since

$$
 K\cdot200p^2/\sqrt t \le 2^{35}K^3\,2^{-r/4}\le2^{-r/8}
$$

for $r\ge256h,\ h\ge4$, the probability of a deviation above $1/K$ is at most $2^{K-pr/4}$.

Both probability bounds use only expectations of trace powers that are **unchanged** by $4p$-wise independence. Expanding the first trace uses at most $4p$ shifts per term. Each factor of the second trace is an average of products involving at most two shifts, or a deterministic constant. The power $2p$ again uses at most $4p$ shifts. This reasoning transfers the moments, without assuming independence of the new functions. There are at most $2^{2K}$ position-label pairs and $2^{K+1}$ intervals at a step. A union bound over steps, using conditional failure bounds for the first failure, suffices.

**Termination.** If there was a reduction then $j\ge H$, and (6) on the full interval and $4p_*2^{j/16-j/2}\le1$ permit Lemma 3. If there was none use its $R\le1$ case. Under full independence the terminal normalized sum has $[2p_*]$ norm at most $5\sqrt{p_*}$. Its moment transfers to the terminal labels by expansion. For $b\le H$ the failure bound is $2^K16^{-2K}=2^{-7K}$. Otherwise $p_*\le K$ and the bound is at most $2^{K-bp_*/4}\le2^{-15K}$. Together with all earlier steps this gives (4).

**Implementation.** At $2^j$ positions use a field of binary degree the smallest power of two at least $\max(j,b,1)$. Evaluate a polynomial with $a$ independent uniform coefficients at distinct embedded indices and project to $b$ bits. Vandermonde interpolation gives $a$-wise independence (full independence if $a$ exceeds the count). A concrete field tower starts with $\mathbb F_2$ and a trace-one element $c=1$. Adjoin $u$ satisfying $u^2+u+c=0$, replace $c$ by $cu$, and iterate. The map $x\mapsto x^2+x$ has kernel of size two and image exactly the trace-zero subspace, so these extensions are fields. The relative trace of $u$ is 1 and transitivity preserves absolute trace one for $cu$. Use coordinates of $a+bu$ in that order recursively. For a definite seed convention, embed an index by its low-to-high bits padded at the end with zeros and project to the first $b$ bits. Read consecutive coefficient vectors starting with the constant coefficient, concatenating stages in their order of execution. Naive recursive arithmetic costs polynomial time in the degree and linear scratch space by reusing temporaries.

Each reduction consumes $O(pj)=O(K)$ bits since $b\le j$. There are $O(\log K)$ reductions. The last cost is $O(p_*\max(j,b,1))=O(K\log K)$ because $j<2L$. One coordinate needs just its indices along the path, evaluating the relevant polynomials by Horner's rule. This proves the resource claims.

**Two confidence parameters.** For Section 7, whenever $16\le l\le K$ is an integer and $D\le 2^l$, (4) holds with $80\sqrt l\,w(b)$ and failure $2^{-5l}$, retaining the $O(K\log K)$ seed cost. Change **only** $p_*$, to $l$ or $\lceil64l/b\rceil$ in the two cases. The earlier invariant failures still sum to at most $2^{-8K}$. Lemma 3 at termination needs only $p_*\le K$, and the last two probability estimates use $2^l$ in place of the dimension bound and $l$ in place of $K$ in the threshold. This gives terminal failure at most $2^{-7l}$.

## 4. An explicit PSPACE-complete encoding with uniform decoding

Write the $n$-bit input as $(c,u)$ with $c$ a bit. We will decide

$$
             H_k(c,u)=R_n(u)\oplus c B_n(u) .                       \tag{7}
$$

The mask $R_n$ will be selected in Section 5. Here we specify $B_n$ and a small set on which $R_n$ must be zero.

Use $a=\lceil\log(16n)\rceil,\ Q=2^{2a},\ F=\mathbb F_Q,\ d=\lfloor n/(8a)\rfloor$. Fix any conventional fully parenthesized binary encoding of TQBF with polynomial-time syntax checks and an $O(m\log(2m))$-space evaluation stack for length $m$. For definiteness use $n\ge1024$ and set the language to zero at smaller lengths. Construct $F$ using the lexicographically first monic irreducible binary polynomial of degree $2a$, found in polynomial time in $n$ by trial division. Use the polynomial basis with the constant coefficient first. Let $S\subset F$ be the elements whose last $a$ bits vanish. Use the first $2a(d+1)$ bits of $u$ for $z\in F^d,\ y\in F$, and call the remaining bits $v$. We have $2a(d+1)\le n/4+2a$, so $|v|\ge n/2$ for these lengths.

On $S^d$ interpret the $ad$ free bits as a purported formula string followed by a delimiter 1 and zero padding, using the last 1 as delimiter. The value is the TQBF answer, with malformed inputs assigned 0. Take the unique tensor Lagrange extension $P$ to $F^d$ of individual degrees below $2^a$. Its total degree is at most
$\Delta=d(2^a-1)<Q/8$.
Let $\lambda$ read the constant coefficient in $F$, and define

$$
              B_n(u)=\lambda(yP(z)).
$$

Evaluation by enumerating grid points, multiplying the ordinary univariate Lagrange factors and accumulating one field element uses $O(n\log n)$ space including formula evaluation. One can recursively parse a length-$O(n)$ formula and store input offsets and assignment bits on its evaluation stack.

Require $R_n(u)=0$ if $v=0^{|v|}$. Embed a length-$m$ formula with $m\le\lfloor n/16\rfloor$ in the grid, taking $c=1,y=1,v=0$. There is room since $ad\ge n/8-a\ge\lfloor n/16\rfloor+1$. This is a deterministic many-one reduction from the total TQBF language, for instance at $n=16(m+64)$. It uses only the public encoding.

**Uniform recovery.** Given the target grid point $z_0$, draw a uniform direction $w\in F^d$, including zero. For each $t\ne0$ in $F$ set $z_t=z_0+tw$. Choose a uniform offset in $F$ to permute the enumeration of all $y$ by addition for this $t$. For each such $y$ choose fresh uniform $v$ and a fair first bit $c$, and query both $(c,z_t,y,v)$ and $(1-c,z_t,y,v)$ in that order. Every individual query at a fixed slot is uniform, because $t\ne0$, the offset is independent of $w$, and the last bits and first bit are uniform. The XOR of the correct answers is exactly $\lambda(yP(z_t))$.

For each $t$, decode the closest word of the form $(\lambda(yb))_{y\in F}$, breaking ties deterministically. Distinct words differ in exactly $Q/2$ positions by invertibility of multiplication by a nonzero scalar. Thus a wrong field symbol costs at least $Q/4$ erroneous pairs. Interpolate the polynomial of degree at most $\Delta$ on the $Q-1$ nonzero points allowing $e=\lfloor(Q-1)/4\rfloor$ errors. Specifically solve the homogeneous linear equations $U(t)=b_t E(t)$ for a nonzero pair with $\deg E\le e,\ \deg U\le e+\Delta$, where $b_t$ is the decoded symbol. If at most $e$ symbols are wrong, a solution exists using their locator polynomial, and $E=0$ would force $U=0$. Every solution has $U=E\,P(z_0+Tw)$ as polynomials in $T$, by agreement on at least $Q-1-e>e+\Delta$ points. Divide before evaluating at zero. On decoding failure use any fixed output.

If the expected uniform bit error is $\eta$, the expected number of erroneous pairs is at most $2\eta Q(Q-1)$. The expected number of wrong symbols is at most $8\eta(Q-1)$. By Markov the failure probability is at most $32\eta\le1/8$ at $\eta\le1/256$. No independence between errors is used, only the individual marginal error guarantee. There are $2Q(Q-1)$ nonadaptive queries and all decoding work is polynomial. This recovery is for the embedded formulas. It does not assert local recovery of the mask.

## 5. Finding a mask against continuously parametrized circuits and quantum advice

Let $N=2^{n-1}$. Work on $W=n+2(3s+1)$ wires, using $a_0=3s+1$ advice wires and as many clean wires. Relabel unused wires and pad circuits by identities. Write $J_x$ for the isometry inserting the basis input $x$ and the clean zeros beside the advice. Let $Z_o$ read the output sign at wire $o$, with bit 0 mapped to $+1$.

### 5.1 A finite family giving exact convex domination

Put $\ell=\lceil\log(64s)\rceil$. At each gate consider all matrices with real and imaginary coordinates in $[-1,1]\cap2^{-\ell}\mathbb Z$ and norm at most $1+1/s$. For each actual unitary, independently round each coordinate to either adjacent grid point with probabilities preserving its mean. Every possible corner differs in Frobenius norm by at most $8\sqrt2\,2^{-\ell}<1/s$, hence is retained. The operator-norm test is exact by nonnegativity of all principal minors of $(1+1/s)^2I-G^*G$, in constant dimension.

Round independently across gates and independently on the **two** sides of the measurement. Let $G,F$ here denote the resulting products of grid gates. Both products have norm at most $(1+1/s)^s\le e<3$. Form the matrix on advice

$$
 M_x=J_x^*G^* Z_o F J_x,\qquad
 \mathcal D(M)=\begin{pmatrix}0&M\\ M^*&0\end{pmatrix}.
$$

Its norm is at most 9 and $\|\mathcal D(M)\|=\|M\|$ by squaring. The expectation of $M_x$ equals $J_x^*U^*Z_o U J_x$ for the original circuit product $U$, by independence and linearity. The distribution of the pair is common to all $x$. A norm bound on every signed sum for these pairs therefore holds for the original circuit, *even if the bound is smaller than the grid spacing*. Rounding just once on both sides would not justify this identity.

Choose $K$ to be the smallest power of two at least $2048s\ell$. There are at most $2^K$ tests including the output choice. Indeed one gate uses at most $128(\ell+2)$ coordinate bits, two arity bits and $3\lceil\log W\rceil$ wire bits, and there are $2s$ gates. Also $W\le9s$ and $D=2^{a_0+1}\le2^K$. We can enumerate all pairs even with unrelated topologies.

For each test the Hermitian contractions indexed by $u$ are

$$
 A_u=
 \begin{cases}
 0 & v=0^{|v|},\\[2mm]
 \mathcal D\left(M_{(0,u)}+(-1)^{B_n(u)}M_{(1,u)}\right)/18 &\text{otherwise}.
 \end{cases}
$$

The sign generator (2) at $j=n-1$, followed by a union bound, gives one seed for which all

$$
       T=\sum_u \sigma_u\,18 A_u
       \quad\text{satisfy}\quad \|T\|\le 1440\sqrt{KN}.             \tag{8}
$$

The same seed is used for all tests. Select the lexicographically first seed for which every pair satisfies

$$
        \operatorname{Tr} T^{2K} \le D (1440^2 K N)^K .             \tag{9}
$$

Such a seed exists by (8). Since $T$ is Hermitian, a passing seed ensures $\|T\|\le D^{1/(2K)}1440\sqrt{KN}\le\sqrt2\,1440\sqrt{KN}$. Take $R_n(u)$ to be the sign bit of that seed at $u$ off the exceptional slice, and zero on the slice.

For any advice density matrix $\rho$, $|\operatorname{Tr}\rho M|\le\|M\|$. Undo the dilation and use the exact convex domination. Dividing by $2N$ to average over inputs and by 2 to turn sign correlation into success advantage gives the explicit bound

$$
       \frac{1440\sqrt{2KN}}{4N}+\tfrac12\,2^{-|v|}.
$$

The second term includes every exceptional input. This proves (1) because $K=O(s\log(2s))$.

### 5.2 Bit complexity of (9)

It remains essential to find that seed within the claimed space. All entries of $T'=2^{2s\ell}T$ are Gaussian integers. For one requested entry enumerate $u$, evaluate its sign and code bit, and enumerate pairs of gate paths with a common final basis state. The paths start at the specified input, clean bits and advice indices. Multiply the conjugated left and right grid numerators and the final output sign. Each local gate branches at most eight ways on a basis state. A path is encoded by at most $3s$ branch bits. Its current basis configuration takes $W$ bits. The products and running signed sums use $O(n+s\ell)$ bits, since there are at most $2N\,8^{2s}$ terms per entry, each bounded in magnitude by $(2\cdot 2^\ell)^{2s}$. No table has to be stored.

The exact comparison is now

$$
 \operatorname{Tr}(T')^{2K}\ \le\
    D\left(2^{4s\ell}\,1440^2 K N\right)^K.                         \tag{10}
$$

Both sides are nonnegative integers below $2^P$ for $P=100K^2$, even for a failing seed, by $\|T\|\le18N$ and $D\le2^K$. To make the space accounting explicit, compute bits modulo $2^P$ throughout and compare from the highest bit down. A requested bit of a real or imaginary component of an entry of a square is evaluated by the following recursion.

* For columns from 0 through the requested bit, add to a signed carry the signed sum of products of two child bits whose indices sum to that column, over the shared matrix index and the real/imaginary expansion of complex multiplication.
* Return the parity in the requested column. For the next column use floor division of the signed total by 2. Recompute child bits when needed.

These are the ordinary convolution identities in the integer residue ring, so negative entries require no sign oracle. At most $2DP$ unit terms occur per column and the carry is bounded in magnitude by $2DP+2$ by induction. Stack frames use $O(\log D+\log P)$ bits for counters, indices, saved bits and carry. Trace addition is the same algorithm using diagonal bits. The right side uses scalar squaring and a shift, since $K$ and $D$ are powers of two. Both recursions have depth $O(\log K)$, and leaves are evaluated as above. Counters for the pair, seed, coordinate evaluation and base entries plus the stack cost

$$
 O(K\log K+n\log n)=O(s\log^2(2s)).
$$

All loops are finite. No time bound of the same order is asserted. This establishes membership, completing Theorem 1 apart from sharpness.

**What happens at larger circuit sizes.** In fact the sequence of masks alone belongs to P/poly. Hardwire the selected seed and evaluate a single coordinate by Section 3, testing the exceptional slice separately. This takes $\mathrm{poly}(s)$ gates. For unrestricted polynomial-size nonuniform circuits, correct computation of $H_k$ is equivalent to correct computation of $B_n$, with the same bounded-error convention. One direction applies (7) with this mask circuit, and the other takes the XOR of amplified executions on both values of $c$. Thus even the particular mechanism giving (1) has an explicit limitation. There is no corresponding efficient uniform seed selection proved here.

## 6. Matching order for classical prediction

We include the argument for $s=n^k,\ k\ge2$ to avoid needing a quantitative circuit synthesis theorem for approximate functions. Classical approximation at this scale has a substantial prior literature, including [Optimal bounds for the approximation of Boolean functions and some applications](https://www.sciencedirect.com/science/article/pii/S0304397596002174). This direction is a benchmark for (1).

For any Boolean truth table of signs $f$, reserve $m$ prefix bits with $2^m$ the largest power of two at most $c_0s\log s$ for a sufficiently small fixed $c_0>0$. Write inputs as $(a,z)$. On the suffix there exist four-wise independent random signs $h(z)$ each realization of which is computable with $o(n^2)$ gates. Here are details of that cost. Embed the suffix in a binary field of degree $d'$ the next power of two at least $n$, use a random degree-at-most-three polynomial, and take one nonzero binary linear functional of the result. Independence follows by interpolation. Hardwire the field polynomial and coefficients. A multiplication of two degree-below-$d'$ binary polynomials before reduction takes $O((d')^{\log_2 3})$ gates by splitting each into halves and calculating the two end products and the product of the two sums. Reduction modulo a fixed irreducible polynomial is a fixed binary linear map with $O(d')$ inputs and outputs. Partition the inputs into groups of $\lfloor(\log d')/2\rfloor$ bits, precompute all subset XORs in each group with one gate per new subset, and combine one per group for each output. This costs $O((d')^2/\log d')$ gates. A constant number of these operations suffices.

For $M=2^{n-m}$ put $X_a=\sum_z f(a,z)h(z)$. Then $\mathbb E X_a^2=M,\ \mathbb E X_a^4=3M^2-2M$, so Hölder gives $\mathbb E|X_a|\ge\sqrt{M/3}$. Choose one realization good for the sum over all prefixes and output $h(z)\operatorname{sign}(X_a)$, taking sign zero to be $+1$. This gives advantage at least $1/(2\sqrt{3M})$.

The $m$-bit prefix table costs $O(2^m/m)$ gates. Split the bits so the smaller block has $l=\lfloor\log(m/2)\rfloor$ bits. Precompute all its minterms and all subsets of these minterms as ORs using $O(2^{2^l})$ gates. Generate all minterms of the remaining bits by extending prefixes at cost $O(2^{m-l})$. Combine each with the desired small-block function by AND and take their OR. This proves the cost. Classical gates with retained inputs fit constant overhead using clean targets and reversible gates on at most three wires. Choosing $c_0$ small enough fits all work within $s$. Thus every function admits advantage $\Omega(\sqrt{s\log s/2^n})$ in the stated range, matching (1). This is a nonuniform existence argument.

## 7. Further consequence of the shift construction

**Theorem 5 (strong matrix sampler).** For $D\ge1,\ 0<\varepsilon,\delta\le1/2$ and $m\ge1$, put $\kappa=16+\lceil\log(2D/(\varepsilon\delta))\rceil$. There is an explicit sampler producing

$$
 t=O\left(\varepsilon^{-2}\log(2D/\delta)\right)
$$

$m$-bit strings with $m+O(\kappa\log^2\kappa)$ random bits by the direct construction below. Writing $\mathbb E f_i$ for expectation at an independent uniform point, for **any** fixed $t$ functions $f_i$ on those strings, taking values in complex $D\times D$ contractions,

$$
 \Pr\left[\left\|t^{-1}\sum_i(f_i(Z_i)-\mathbb E f_i)\right\|>\varepsilon\right]\le\delta .
$$

Each output is evaluable in time polynomial in $m+\kappa$.

**Proof.** Use Hermitian dilations, which double the dimension and preserve the norm of the error. Take $K=512\kappa,\ l_0=16+\lceil\log(2D/\delta)\rceil$ and let $t$ be the smallest power of two at least $2^{26}l_0/\varepsilon^2$. Then $\log t\le5\kappa$. Start with one uniform vertex on the binary cube of the next even length $m'\ge m$, identified with the pair of residues modulo $2^{m'/2}$. Use the degree-eight graph with moves

$$
   (x,y)\mapsto (x+2y+i,y),\quad (x,y)\mapsto (x,y+2x+i),\qquad i=0,1
$$

and their inverses, with arithmetic on each coordinate modulo $2^{m^\prime/2}$. By [Expander Graphs and their Applications, Construction 8.1 and Theorem 8.2](https://www.ias.edu/sites/default/files/math/csdm/05-06/shoory_expander_graphs_and_their_applications.pdf#page=69), the second adjacency eigenvalue is at most $5\sqrt2$. Add eight stay labels. The resulting lazy transition has norm at most $31/32$ on mean-zero functions, since its spectrum is nonnegative and $(1+5\sqrt2/8)/2<31/32$.

For each position start with the same implicit list of endpoints of **all** walks of length $64\kappa$, truncating vertices to $m$ bits, indexed by $B=256\kappa$ move bits. The grand average applies that transition power to the average of the lifted $f_i$. By the scalar spectral estimate entrywise, the expected squared Frobenius error from its uniform mean is at most $2D(31/32)^{128\kappa}\le 2D\,2^{-4\kappa}$, using $(31/32)^{32}<1/2$. Markov bounds the probability of error above $\varepsilon/8$ by $128D\,2^{-4\kappa}/\varepsilon^2<\delta/2$.

Reduce the columns per position in stages. With $H=256\lceil\log K\rceil$, if $B>H$ set $B'=\lceil B/2\rceil$, otherwise take $B'=0$. Partition each list by the first $B'$ bits, and choose one item from each group by using fresh independent seed bits for Lemma 4 with $b=B-B'$ bits, on $t\,2^{B'}$ groups. Conditioned on earlier choices the group functions are fixed, and their centered versions divided by two meet the hypotheses. The log number of groups is at most $5\kappa+256\kappa\le K$. Use the two-parameter version with $l=l_0+B'\le K$. Except with probability $2^{-5l}$ the grand average changes by at most

$$
 160\sqrt{l/t}\,2^{-B'/2}w(b)\le160\sqrt{l/t}\,2^{-3B'/8}.
$$

Indeed $b\le B'$ at nonfinal stages, and $w(b)=1$ at the last stage. Replace $B$ by $B'$ and continue until one item remains in each row. All $B'$ are distinct nonnegative integers, and $\sum_{a\ge0}\sqrt{1+a/l_0}\,2^{-3a/8}\le\sum_{a\ge0}(1+a)2^{-3a/8}<25$. Thus the total additional error is at most $4000\sqrt{l_0/t}\le(4000/8192)\varepsilon$. The added failure probability is at most $\sum_{a\ge0}2^{-5(l_0+a)}<\delta/2$. There are only $O(\log K)$ stages by halving. Reconstruct any final walk label going backwards through the stages, computing just the chosen suffix at the current group each time. This proves the seed and evaluation bounds without enumerating the initial lists.

## 8. Context, dependencies and limits

* The comparison problem is the oracle-free total-language question in [Physics Commons PC-4523](https://openrsi.foundation/openrsi-physics/commons/p/PC-004523/). Standard background used is TQBF completeness, BQP amplification, and the inclusion BQP in PSPACE, also covered by [Quantum Computing: Lecture Notes](https://arxiv.org/abs/1907.09415). The card's conditional and oracle results, [arXiv:2611.02819](https://arxiv.org/abs/2611.02819) and [arXiv:2611.05303](https://arxiv.org/abs/2611.05303), are not hypotheses.
* [Quantum Analog of Shannon's Lower Bound Theorem](https://arxiv.org/abs/2308.13091) concerns almost-all-function counting. [Limitations of Quantum Advice and One-Way Communication](https://arxiv.org/abs/quant-ph/0402095) gives background on the advice model. Our claim concerns a deterministic space construction, uniform average *prediction* with very small advantage, and continuous gates with advice simultaneously. It does not bound the number of sign patterns at arbitrarily small pointwise bias.
* [Pseudorandomness for concentration bounds and signed majorities](https://arxiv.org/abs/1411.4584), especially Section 1.3, motivates iterative dimension reduction. The point of (5)–(6) is to retain spectral control of local sums of squares with bounded independence, while the functions may take noncommuting values and depend on the position. The proof above supplies its own moment estimates. The only matrix-analysis background required there is standard finite-dimensional spectral theory, Schatten Hölder, triangle and convexity.
* For the extra application compare [Near-Optimal Averaging Samplers and Matrix Samplers](https://drops.dagstuhl.de/storage/00lipics/lipics-vol339-ccc2025/html/LIPIcs.CCC.2025.6/LIPIcs.CCC.2025.6.html) and [Matrix Samplers and Quantum-Proof Extractors](https://arxiv.org/abs/2610.37122). In the regime $\delta\le\varepsilon$, the latter gives overhead $O_\alpha(\log(D/\delta))$ with $O_\alpha(\varepsilon^{-2-\alpha}\log^{1+\alpha}(D/\delta))$ samples for fixed positive $\alpha$. Section 7 gives a different tradeoff, keeping the sampling order of independent draws while spending two extra logarithmic factors in the seed overhead. For example, at $D=2^r,\ \varepsilon=\delta=2^{-r}$, Section 7 uses $O(4^r r)$ samples and $m+O(r\log^2(2r))$ bits. The expander eigenvalue bound is an external dependency only in Section 7.
* Related constructions of complete problems with error correction are discussed in [Non-deterministic Quasi-Polynomial Time is Average-Case Hard for ACC Circuits](https://chen-lijie.github.io/documents/Che19-journal-version.pdf), Theorem 3.7 and Section 9. We use elementary finite-field interpolation and include the decoding and mask arguments. Neither coding, fixed-exponent diagonalization by itself, nor the classical approximation benchmark is claimed as new. The proposed contributions are the quantitative joint result (1), Lemma 4 and its sampler consequence. A literature comparison cannot certify priority.
* The resource growth in Section 5 is the outstanding obstruction. Choosing a budget growing faster than every power of $n$ would lose the polynomial-space guarantee. Completeness transfers polynomial-time solvability without preserving the exponent. Nothing here settles strict inclusion, even if all the quantitative estimates are accepted.

## 9. Checking

The companion `verify_all.py` runs small exact checks of the moment identities, limited-independence transfer, normalization, constants, finite-field decoding, gate expansion, integer comparison and classical benchmark, with deliberate mutations. It uses no network or external packages. The unbounded-size proofs, the expander theorem and the novelty assessment remain matters for mathematical review.

