# Finding and sampling spatial records without listing the branches

**PC-13256 · A partial solution with a complexity obstruction**

There are three different answers depending on the input and the requested identification.

* For an explicit one-dimensional matrix product state (MPS), one can **discover** a complete common refinement of all exact records in a bounded-interval search class, or certify that there is no such common refinement. Neither the observables nor their bases nor a bound on the number of branches are inputs. Sampling a branch to total variation error $\epsilon$ costs polynomial time even in $\log(1/\epsilon)$. A supplied compatible family also works. See §§1–3.
* For imperfect records I give a search and sampling theorem under a geometric separation condition. It includes a quantitative version of compatibility, an orthogonal decomposition of the **same** state close to the sampled ensemble, and a guarantee on the law after coarsening to any eligible exact family. A separate stability result in §5.1 recovers the entire ideal branch ensemble under a singular value assumption and even allows two copies. No smallest branch weight is assumed. The bounds in §4 do not need the gap in §5.1.
* For arbitrary compact tensor network input, even a one-site estimate or a constant-accuracy sampler for **specified** records would give a randomized one-sided polynomial-time algorithm for SAT. The reduction works with *normalized nonnegative* networks of constant bond dimension on a grid, a fixed local quench, exponentially many branches and product final branches. It uses hardness of extracting information from the supplied representation. The obstruction is conditional on the complexity assumption. See §6.

The results concern the supplied short-step state. Section 7 distinguishes equal-time pruning from simulation over many steps. Section 8 gives an exact MPS experiment and relates the claims to the sources.

## 1. What is to be identified?

Write $\psi$ for the unit vector, allowing the input tensors to specify a nonzero ray. A record tuple consists of disjoint regions $`F_1,\ldots,F_r`$, $r\ge2$, and a Hermitian operator $A_j$ on each, extended by identity. Require

```math
(A_j-A_1)\psi=0 \qquad (1\le j\le r).
\tag{1}
```

Different copies commute, so all powers agree on $\psi$ by factoring the difference of powers. Polynomial interpolation on the union of their spectra gives equality of their spectral projectors on $\psi$ for each label, and conversely. Missing outcomes have zero projector. Numerical eigenvalues are just labels.

A family is compatible when $\psi$ is the sum of vectors on each of which every copy of every tuple has its prescribed joint eigenvalues. Combine equal strings and delete zeros. The remaining vectors are orthogonal. Applying one spectral projector per tuple, in any order, picks out the unique vector for that string. These statements use no commutation off the span of the branches. A record with many outcomes may equivalently be treated as the list of binary tests for its outcomes.

Fix a search class of tuples of supports. For example, take all disjoint triples of intervals of length at most $k$, or impose a separation test as in §4. We seek the **finest joint decomposition induced by all records in the class**, without arbitrary splitting of the joint eigenspaces. For a specified probe set $S$ we may restrict to tuples having at least one copy off $S$, and choose such a copy as representative. This restriction is unnecessary if every tuple already has one. A record with more than a fixed minimum number $r$ of copies is included through its $r$-subtuples when those qualify. One can keep a copy off $S$ in the subtuples. A polynomial list of allowed support tuples of fixed arity also works.

Compatibility within an undisclosed family does not identify that family. For instance the [public challenge by Qingyun Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/2958) uses the crossing records of Riedel. To see the ambiguity directly, let $g_\pm=(|000\rangle\pm |111\rangle)/\sqrt2$, $u=g_+^{\otimes3}$ and $v=g_-^{\otimes3}$. On the span of $u,v$, each row $XXX$ is logical $Z$ and each column $ZZZ$ is logical $X$ since it flips all three signs. On $(3u+4i v)/5$ the two distributions are $(9,16)/25$ and $(1,1)/2$. They differ in total variation by $7/50$ even up to permutation. The rows and columns anticommute across the two families and have no common eigenvector. One can append a separately evolving spin and put the probe there. No state-only estimator can meet error below $7/100$ for both hidden targets. This example by itself does not obstruct estimating a correlator or choosing *some* family.

For any compatible family and $`O=O_1\cdots O_N`$ supported on $S$, suppose each tuple has some record off $S$. Put $v_h$ for the unnormalized joint vector, $`p_h=\|v_h\|^2`$. For distinct strings, a projector from an off- $S$ copy for a differing coordinate commutes with $O$, fixes one vector and kills the other. Thus

```math
\langle\psi,O\psi\rangle=\sum_{h:p_h>0}p_h
                 \frac{\langle v_h,O v_h\rangle}{p_h}.
\tag{2}
```

This is the equal-time identity in [Riedel, PRL 118, 120402](https://doi.org/10.1103/PhysRevLett.118.120402). Each record must avoid the **union** of the probed supports for its chosen copy. Counting operators alone can fail for multisite probes.

## 2. Discovery and certification for exact MPS data

**Theorem 1.** Let the state be a nonzero open-boundary MPS on $n$ sites, maximum bond $D$, with Gaussian rational entries of total bit size $B$. Fix the local dimension $d$, interval bound $k$ and tuple arity bound $r$. Given the support class of §1, one can decide joint compatibility of *all* its records in polynomial time in $n,D,B$ and the list size. On success one returns a list of $m=O_{d,k}(n)$ local Hermitians, with their witnesses, whose measurement gives the finest joint decomposition. For any prefix of the list the branch MPS has bond at most $C_{d,k}D$. The result includes overlapping intervals for different tuples, degeneracies and arbitrarily many independent branch labels.

**Finding the candidate space.** For each support tuple use real coordinates in a rational Hermitian basis (diagonal units, symmetric units and imaginary antisymmetric units). Form the real positive semidefinite Gram matrix of the quadratic form

```math
\sum_{j>1}\|(A_j-A_1)\psi\|^2 .
```

Its entries require only expectations on one or two intervals. They are rational even if the normalized amplitudes are not, by dividing by the MPS norm squared. They are obtained by successively contracting the physical indices of bra and ket with the local operators, propagating a pair of bond indices. A bounded-support operator can simply be expanded in matrix units. Compute a rational kernel basis by elimination. This real span is exactly (1). If every basis tuple acts with matching scalar eigenvalues on a vector, the same is true of every real linear combination. Conversely the basis tuples are themselves records. Thus a polynomial finite list captures even a continuum of possible bases.

**Reducing the list.** For each representative interval separately keep a maximal linearly independent subset of the representative matrices, remembering an entire witness tuple for each retained matrix. There are at most $d^{2k}$ retained there. Every discarded representative is a known linear combination on its interval. Whether the *other* copies agree still needs checking. A site belongs to at most $k(k+1)/2$ distinct intervals, so at most
$L=d^{2k}k(k+1)/2$
retained representatives touch it. There are $O(n)$ in total. For a chosen outcome an interval projector is a sum of at most $d^{2k}$ products of one-site matrix units. Realize the sum index by a bond confined to that interval, padding the exterior with identity. Across any cut at most $L$ factors contribute. This proves the claimed bond bound, without a truncation and in any order. The same argument for superoperators on doubled sites uses $d^{4k}$ in place of $d^{2k}$.

**Testing the answer without evaluating histories.** Write $H_i$ for the retained representatives and $P_{i,a}$ for their spectral projectors, with $a$ an eigenvalue. Formally set

```math
K_h=P_{m,h_m}\cdots P_{1,h_1},\qquad
v_h=K_h\psi,\qquad \rho_*=\sum_h v_h v_h^\dagger .
```

These definitions make sense before compatibility is known. The vectors sum to $\psi$ and their squared norms sum to one by completeness at each step. Compute $`\rho_*`$ by successive applications of the local maps
$`\mathcal D_i(X)=\sum_a P_{i,a}X P_{i,a}`$.
These maps are **rational**. On the local matrix space $\mathcal D_i$ is the Hilbert–Schmidt orthogonal projection onto $`\{X:H_i X=X H_i\}`$, by block diagonalization. A rational column basis $U$ of this nullspace gives $U(U^\dagger U)^{-1}U^\dagger$. Also compute $`\rho_{i,t}=\sum_h h_i^t v_hv_h^\dagger`$ for $t=1,2$ by replacing just the $i$-th map by $`X\mapsto H_i^t\mathcal D_i(X)`$.

Check that each of the following nonnegative quantities is zero.

1. For each retained $i$, check
   $`\mathrm{tr}(H_i^2\rho_* -2H_i\rho_{i,1}+\rho_{i,2})=\sum_h\|(H_i-h_i)v_h\|^2`$.
2. For every original basis tuple and each copy $A_j$ with representative $A$, check
   $`\mathrm{tr}((A_j-A)^2\rho_*)=\sum_h\|(A_j-A)v_h\|^2`$.

If these hold, the retained representatives have the specified eigenvalues on every output vector. Linear dependence supplies scalar action for discarded representatives, and the second test supplies agreement for every witness. This is a joint decomposition for the whole search class. Conversely, if such a decomposition exists, the retained eigenvalue strings separate its distinct joint strings by the same linear dependence. The products $K_h$ therefore select its components and both tests vanish. In particular a failed test certifies impossibility of the specified common refinement. This proves Theorem 1.

One can also run the test directly on a supplied finite rational list. If only *some* family is requested, start empty and greedily accept basis tuples passing the joint test with those already accepted. Incompatibility is monotone under adding requirements. This yields a maximal compatible **sublist of that basis**. The result can depend on the order, and maximality here is limited to that finite list. To ensure a nontrivial choice when one exists, process the tuples with positive variance first. If all basis representatives have zero variance, every linear combination for each tuple has $\psi$ as an eigenvector.

**Bit cost.** All local eliminations above have bounded dimension. A contraction of polynomially many rational tensors with polynomial entries per tensor has a common denominator given by multiplying one common denominator per tensor. Each term has polynomial bit length and the logarithm of the number of terms is polynomial. The same bound applies to partial contractions. Using reduced fractions and the bounded bonds just proved therefore gives polynomial bit cost. This reasoning applies to the explicit local maps, without expanding an exponential field of joint eigenvalues.

## 3. Sampling and numerical accuracy

Sample one projector at a time. For current nonzero unnormalized prefix $w$ use conditional probabilities $`\|P_{i,a} w\|^2/\|w\|^2`$ and replace $w$ by the selected projection. These ratios telescope to $p_h$. Store the MPS with its norm, so no normalizing square roots are required for expectations. Complexity is independent of the number of nonzero strings.

Here are details making this a bit algorithm even for irrational projectors. They also specify the norm in which the branch state is returned. For any $`0<\epsilon<1`$ one can use **exact rational projective measurements** with the same local outcome labels such that their history vectors $\widehat v_h$ satisfy

```math
\left(\sum_h\|\widehat v_h-v_h\|^2\right)^{1/2}\le\epsilon .
\tag{3}
```

Indeed the map $`w\mapsto\sum_a|a\rangle P_{i,a} w`$ is an isometry. Replacing every local projector within operator norm $\delta$ changes this map by at most $\sqrt{d^k}\delta$. Telescope the isometries with earlier labels untouched and take $\delta=\epsilon/(\max(1,m)\sqrt{d^k})$. By Cauchy–Schwarz, (3) gives TV error at most $\epsilon$, and error at most $2\epsilon$ in the expectation of any label-dependent norm-one observable on the normalized outputs, weighted by their respective probabilities. It also gives $`\sum_h p_h\|\widehat u_h-u_h\|^2\le4\epsilon^2`$ for the unit directions (arbitrary at zeros), by adding and subtracting $`\|\widehat v_h\|\widehat u_h`$. No division by the smallest branch probability occurs in these bounds.

For completeness, the following elementary construction gives the local replacements.

* Clear denominators and take the square-free characteristic polynomial by a gcd with its derivative. Its degree is bounded and all roots are real. With coefficient bit length $b$, the root bound $`1+\max_{j<s}|a_j/a_s|`$ for degree $s$ is $2^{O(b+1)}$. Distinct roots have separation at least $2^{-O(b+1)}$ because the nonzero integer discriminant is the product of squared differences times $a_s^{2s-2}$, with all other factors bounded above. Isolate roots by recursively isolating the derivative roots and bisecting between successive extrema and the exterior bounds. Rolle's theorem gives strict interlacing for a simple real-rooted polynomial. The same separation argument for the product with its derivative lets rational points sufficiently near the extrema serve as endpoints. Handle exact zero at a bisection point directly. All constants here depend only on local size.
* For each distinct eigenvalue $\lambda$, interpolate $`\prod_{\mu\ne\lambda}(H_i-\mu I)/(\lambda-\mu)`$. Approximating roots with $O(b+1+\log(1/\delta))$ bits after the point, with a sufficiently large dimension-dependent factor, suffices for any fixed constant times $\delta$ in the entries. This follows by the separation bound and the bounded number of products and divisions. Multiplicities are also obtained by rounding the projector traces at error below $1/2$.
* From each projector select as many columns as its rank, maximizing the absolute determinant of the concatenated square matrix using the approximations. For the exact projectors the matrix of **all** columns has product with its adjoint $I$. By the determinant expansion in minors (Cauchy–Binet), some square minor has magnitude at least the inverse square root of the number of minors. Such a minor must use the required ranks. Hence sufficiently accurate approximations give a choice bounded away from singularity by a dimension-only constant. Orthogonalize the chosen approximate columns in order, subtracting $zz^\dagger/(z^\dagger z)$ projections, and sum the resulting rank-one projectors by group. This uses rational operations, gives an exact resolution of identity, and is Lipschitz here with dimension-only constant. Indeed column lengths are bounded and the product of the successive residual lengths equals the absolute determinant, bounding every divisor away from zero, also along the segment to the exact columns. At the exact columns the procedure recovers the original projectors.

Thus the bit cost is polynomial in the input size and $\log(1/\epsilon)$. Rational conditional choices are exact in expected polynomial time by drawing a uniform integer under a common denominator (reject out-of-range bit strings, success probability at least $1/2$). Capping repetitions after $\lceil\log_2(\max(1,m)/\epsilon)\rceil$ attempts per measurement adds at most $\epsilon$ failure probability by a union bound. Exact spectral outcomes can be named by local polynomial and root order even when sampled approximately.

For $`\|O_j\|\le1`$ a sampled normalized expectation has real and imaginary parts in $[-1,1]$. For example each part has variance at most one, so averaging $\lceil16/e^2\rceil$ independent samples gives probability at most $1/8$ of a deviation in either coordinate at threshold $e/\sqrt2$ since the sum of the two variances is at most one. To obtain failure $\alpha$, take coordinate medians of independent such batches. The probability that half or more batches are bad is at most $2^b(1/8)^{b/2}$ for $b$ batches, giving $O(e^{-2}\log(1/\alpha))$ samples in addition to any systematic error above. The same simultaneous guarantee on polynomially many observables costs a logarithmic factor by a union bound.

## 4. Imperfect records, including unknown bases

Here is a second, gap-free result. The tolerance specifies a search class. A threshold alone need not identify a unique hidden family.

**Geometry.** Require for any two regions of a tuple that *every* eligible tuple has a region disjoint from their union. Include the case of a tuple against itself. This is the no-pair-cover condition of [Riedel](https://arxiv.org/abs/1608.05377) with at least three copies. For example use at least three intervals per tuple with successive intervals separated by at least $k$ unused sites, all of length at most $k$. Any eligible interval then meets at most one copy of a given tuple. The proofs below use just the stated disjointness condition.

An $\eta$-record is a tuple of binary orthogonal projectors $P$ with

```math
\|(P-Q)\psi\|\le\eta
\tag{4}
```

for every two copies $P,Q$ in that tuple. Its square is the probability of disagreement of those disjoint tests. For multi-outcome measurements one may use their outcome indicators. All constants implicit below depend only on $d,k,r$. Take $`0<\eta<1`$ rational.

**Theorem 2.** With the input of Theorem 1 and this geometry, in polynomial time in the input size and $1/\eta$ one can find $m=O(n)$ binary tests with $3\eta$ witnesses and sample their sequential measurement. Write $`v_h=K_h\psi`$, $`p_h=\|v_h\|^2`$ as before. No strings need be enumerated.

1. For **every** eligible $\eta$-record, even one not specified during the search, there is a bit $f(h)$ computable from the string and the record such that for every copy $P$

```math
   \sum_h\|(P-f(h)I)v_h\|^2 \le C\eta^2 .
   \tag{5}
```

   The measured records themselves obey this with their own output bits. Thus a typical sampled state has consistent predictions, with no factor counting joint branches. If representatives are chosen off $S$, the sampled mean for $O$ on $S$ is exactly the input expectation. More generally it has bias $O(|S|\eta)$ for norm-one $O$ if each measured tuple has a copy off $S$.
2. There exists an orthogonal decomposition $`\psi=\sum_h w_h`$ on the **original system** with

```math
   \mathrm{TV}(p,(\|w_h\|^2)_h)=O(n\eta^2),
   \qquad \sum_h\|v_h-w_h\|^2=O(\sqrt n\,\eta).
   \tag{6}
```

   The algorithm produces the approximating MPS vectors $v_h$. It need not construct the $w_h$. They satisfy (5) with right side $`O(\eta^2+\sqrt n\,\eta)`$ by the triangle inequality. These statements concern approximate eigenvectors. No exact nontrivial records are asserted for generic perturbed inputs.
3. If there is a specified compatible family of exact records in this class, the law of its labels decoded from the samples is within $O(n\eta)$ in TV of its true Born law. More generally this holds with additive $O(\xi)$ if the family is exact on a unit vector $\phi$ with $`\|\psi-\phi\|\le\xi`$ and meets (4) on $\psi$ (automatic for $\xi\le\eta$). This compares laws **after coarsening**. A finer normalized output is not generally close to a coherent sum of all finer outputs with the same coarse label.

Here and below an additive error bound larger than the trivial bound is simply uninformative.

### 4.1 Searching a continuum with boundedly many measurements per interval

Construct an operator-norm $\eta$-net of rational orthogonal projectors in each local dimension $s\le d^k$. Round the real and imaginary entries of an orthonormal frame of each possible rank to a mesh at most $\eta/(16s)$ in $[-1,1]$ and enumerate all such grid matrices $V$ of full column rank. Use $V(V^\dagger V)^{-1}V^\dagger$ and include the zero projector. The frame perturbation in operator norm is at most $\eta/8$ by the Frobenius bound. A unit vector in the original range is within $\eta/8$ of the new range, and one in the new range is within $(\eta/8)/(1-\eta/8)$ of the old one by the lower singular value bound. The sum bounds the difference of the projectors by expanding $P-Q=P(I-Q)-(I-P)Q$. Size and bit cost are polynomial in $1/\eta$ at fixed dimension.

On each support tuple choose a representative region once, off $S$ if desired. Enumerate the Cartesian product of its nets and retain all tuples meeting (4) at $3\eta$, by rational MPS contraction. This covers every $\eta$-record copywise within $\eta$. At each representative interval take a maximum-volume basis drawn from the candidate representatives, using the real Hilbert–Schmidt inner product. In detail, find the rank, then maximize the Gram determinant among rank-sized subsets. This is polynomial because rank is bounded by $d^{2k}$. Keep one witness tuple per basis member. Every candidate representative is a linear combination of those there with coefficients of absolute value at most one, since replacing a basis column by the candidate multiplies the volume by the absolute value of that coefficient.

Color the retained intervals in increasing left-endpoint order, reusing a color when its previous interval has ended. At most $L$ from §2 are needed, since every conflict with an earlier interval still active occurs at the new left endpoint. Measure by color layers. Within a layer supports are disjoint. The bond, exact rational sampling and time estimates of §§2–3 apply.

### 4.2 Why local errors do not proliferate with the number of strings

For the unnormalized vectors $z_g$ after any prefix, track

```math
E(P,Q)=\left(\sum_g\|(P-Q)z_g\|^2\right)^{1/2}
```

for pairs from the same tested tuple, including arbitrary records being compared. Let $M$ bound all these errors, initially $3\eta$. A test $R$ disjoint from the pair preserves $E(P,Q)$ by completeness. Otherwise choose a copy $R'$ disjoint from both. If the test used $R'$ the same preservation would hold. The two lists of children differ in Euclidean direct-sum norm by $\sqrt2 E(R,R')$, since the two outcomes have opposite differences. As $`\|P-Q\|\le1`$, the new error is at most $E(P,Q)+\sqrt2 M$. In particular a single arbitrary test multiplies the maximum by at most $1+\sqrt2$.

A layer may contain order $n$ tests, but for a **fixed** pair, commute the tests meeting it to the beginning of that layer. There are at most $2k$ of them. All the others leave that error unchanged. Thus after any $b$ layers or partial layers,

```math
M\le 3(1+\sqrt2)^{2kb}\eta .
\tag{7}
```

The reordering may be different for each pair. It changes no final labeled vector within that layer. This bounded-depth estimate is the reason to reduce the measurement list before using approximate copies.

For a retained representative $P_i$ consider the root mean square error against its own bit $h_i$ in (5). It is zero immediately after its measurement, which may be put last in its layer. In subsequent layers tests missing $P_i$ preserve that error, and each test hitting it increases it by at most $\sqrt2 M$ by the same replacement, now avoiding $P_i$ alone. At most $k$ tests per subsequent layer hit it. This gives $O(\eta)$ root mean square error by (7), and adding $E$ gives the copies' bound.

For an omitted net representative $`P=\sum_i c_iP_i`$ on one interval put $`s_h=\sum_i c_i h_i`$. Then the root mean square residual for $P-s_h I$ is $O(\eta)$ by the coefficient bound and bounded rank. Round $s_h$ to the nearer bit, with a fixed tie rule. On each eigenspace of $P$ the residual increases by at most a factor two, since a misclassified eigenvalue is at distance at least $1/2$ from $s_h$. This gives a decoder for the representative and hence its copies by (7). For an arbitrary eligible record use any covering net tuple, adding at most $\eta$ in root mean square by operator norm. This also describes how to decode given a covering index or the matrices to sufficient accuracy for rounding a frame (one can use a finer mesh with slack). No numerical recognition of an unknown exact zero is needed here.

For the correlator, sum the changes of $`\sum_g\langle z_g,O z_g\rangle`$ over the measurements. A test off $S$ gives zero change. At a hit, comparison with a copy off $S$ costs at most $2\sqrt2 M$ by the two isometries and Cauchy–Schwarz. There are at most $L|S|$ hits. In particular a sampler chosen for one probe set can also serve others having the required witnesses, with the stated bias bound.

## 5. From sequential outputs to orthogonal branches and Born laws

This section addresses two potential gaps. An ensemble nearly predicting every record need not visibly be orthogonal, and accuracy of single bits alone would not prove a guarantee for the joint law.

**An elementary sequential projection bound.** For orthogonal projectors $T_j$ and a vector $z$, put $z_0=z$, $`z_j=T_jz_{j-1}`$, $`a_z^2=\sum_j\|(I-T_j)z\|^2`$, $`F_z=\|z\|^2-\|z_{\rm end}\|^2`$. Then

```math
F_z\le4a_z^2,\qquad \|z-z_{\rm end}\|^2\le a_z^2 .
\tag{8}
```

Indeed $`F_z=\sum_j\|z_{j-1}-z_j\|^2`$ and each difference lies in the kernel of $T_j$. Therefore
$`F_z+\|z-z_{\rm end}\|^2=2\mathrm{Re}\langle z,z-z_{\rm end}\rangle\le 2a_z\sqrt{F_z}`$,
giving both inequalities by completing the square. This is a form of the [quantum union bound](https://arxiv.org/abs/2103.07827).

**Orthogonalization with the sum fixed.** Let $a^2$ be the sum of the left sides of (5) for the $m$ measured representatives with their own bits. Then $`a=O(\sqrt n\,\eta)`$. It suffices to consider $a\le1/4$, since for larger $a$ one can take a single nonzero $w_h=\psi$ with trivial bounds. Write $V$ for the matrix of columns $v_h$, $G=V^\dagger V$, $D_p=\mathrm{diag}p$, and $b=V^\dagger\psi$. These are mathematical objects only. For norms use $`\|\cdot\|_1`$ for trace norm of matrices and $`\|\cdot\|_F`$ for Frobenius norm.

Apply the measurement isometry $`W:z\mapsto\sum_j |j\rangle K_j z`$ again to each column. In this expression $j$ ranges over full strings. By (8) the total weight of wrong strings is at most $4a^2$, and the sum of the squared changes on the correct strings is at most $a^2$. Thus $WV$ is within $\sqrt5 a$ in Frobenius norm of the matrix of orthogonal columns $|h\rangle v_h$. Both have Frobenius norm one. Factoring the difference of Gram matrices gives

```math
\|G-D_p\|_1\le2\sqrt5 a .
```

Here $`\|X^\dagger Y\|_1\le\|X\|_F\|Y\|_F`$ follows by maximizing the trace pairing over unitaries and applying Cauchy–Schwarz. Moreover $`p_h=\langle K_h^\dagger v_h,\psi\rangle`$. Applying (8) in reverse measurement order to $v_h$ gives $`\|b-p\|_2\le a`$.

The system dimension $J$ might be smaller than the number of strings. Keep the $J$ largest masses (or all if fewer). The tail $t$ is at most $4a^2$. Indeed the success probability of rereading the string is $`\sum_h p_h s_h\ge1-4a^2`$ with $`s_h=\|K_h v_h\|^2/p_h`$ for positive masses and zero otherwise. We have $0\le s_h\le1$ and $`\sum_h s_h\le\sum_h\mathrm{tr} K_h^\dagger K_h=J`$. Under these constraints the top $J$ masses maximize this linear objective. Renormalize the kept masses to $q$ and zero the others, so $`\|p-q\|_1=2t`$.

Choose any orthogonal columns $y_h$ of lengths $\sqrt{q_h}$ summing to $\psi$. This is possible by first using orthogonal coordinate directions and then a unitary carrying their unit sum to $\psi$. The components along $\psi$ of the columns of $V$ and $Y$ have coefficient rows $b^\dagger$ and $q^\dagger$. After projecting off $\psi$ the Gram matrices are

```math
A=G-bb^\dagger,\qquad B=D_q-qq^\dagger .
```

Their trace norm distance is at most $2\sqrt5 a+2t+2(a+2t)$, since $`\|b\|_2,\|q\|_2\le1`$.

For clarity, two column matrices $X,Z$ in a common output space with Gram matrices $A,B$ can be aligned by a unitary on that space with squared Frobenius error at most $`\|A-B\|_1`$. Maximizing the real cross trace by singular value decomposition gives $`\|ZX^\dagger\|_1=\|\sqrt B\sqrt A\|_1`$ by polar decomposition on the supports. This is at least $\mathrm{tr}(\sqrt B\sqrt A)$, so the error is at most $`\|\sqrt A-\sqrt B\|_F^2`$. To bound this last quantity, put $T=\sqrt A-\sqrt B$. Pair $`A-B=\sqrt A\,T+T\sqrt B`$ with $\mathrm{sign}T$. This gives $\mathrm{tr}|T|(\sqrt A+\sqrt B)\ge\mathrm{tr}T^2$ by taking diagonal elements in a $T$ eigenbasis, and the pairing is at most $`\|A-B\|_1`$.

Apply this alignment only on $\psi^\perp$, fixing $\psi$. The resulting columns $w_h$ remain orthogonal and sum exactly to $\psi$. Their squared distance from $V$ is at most
$2\sqrt5 a+2t+2(a+2t)+(a+2t)^2=O(a)$.
This proves (6), including the stronger $O(a^2)$ TV estimate. As in (3) it controls average squared normalized-state error as well. The exponential matrices in this existence argument never enter the algorithm.

**Joint law for an eligible target family.** Let $A$ now denote the measured list and $B$ a list of binary target measurements satisfying (4). Reduce an exact target by taking a real linear basis of its binary representatives on each interval as in §2. On the exact state their eigenvalue strings determine all the other labels. Thus $B$ has bounded incidence and can be ordered in at most $L$ layers. Let $`W_A,W_B`$ be the measurement isometries, identifying label registers in the same order on both sides. We claim

```math
\|W_B W_A\psi-W_A W_B\psi\|=O(n\eta).
\tag{9}
```

Move the $B$ tests one at a time to the left across the $A$ list, keeping internal orders. At each adjacent interchange the prefix is an initial segment of $B$ followed by an initial segment of $A$, at most $2L$ partial or full layers. Disjoint swaps cost zero. At a hit replace the $A$ test by a copy missing the $B$ test. They now commute. Replacing before or after the $B$ test costs at most $\sqrt2 M$ each with (7) for at most $2L+1$ layers. Suffix isometries preserve the error. Each $B$ test meets at most $kL$ representatives of $A$, proving (9).

In $`W_BW_A\psi`$ the probability of any $B$ string different from the predicted bits $f(h)$ is $O(n\eta^2)$ by (5) and (8) on the list of predicted projectors for each $v_h$. In $`W_AW_B\psi`$ the marginal of $B$ is its original sequential law. By (9) those two $B$ marginals are within $O(n\eta)$ in TV, proving the decoded-law assertion. Replacing $\psi$ by $\phi$ in the original $B$ law costs at most $\xi$ by isometry. Extend the decoder arbitrarily on inconsistent strings when undoing the linear reduction, since such strings have ideal mass zero. This finishes Theorem 2.

The distinction between exact search and tolerance search matters. An arbitrarily small perturbation can destroy exact records, for instance by making a two-region reduced density matrix full rank. Then equality of operators on the state forces $P\otimes I=I\otimes Q$ there, allowing only constants. Theorem 2 permits extra fine labels and gives testable predictions and joint-law bounds even when the exact kernel dimension changes.

### 5.1 Stronger recovery of a nearby exact decomposition with a gap

The following result also applies to **two copies**. Drop the geometry of §4. Suppose the entire exact search class on some unit vector $\phi$ is compatible and $`\|\psi-\phi\|\le\xi\le\eta`$. The algorithm is still given only $\psi$ and the search class. For each support tuple define the real linear operator

```math
\mathcal L_\phi:(A_1,\ldots,A_s)\longmapsto
             ((A_j-A_1)\phi)_{2\le j\le s}
```

with input norm the direct sum of local Hilbert–Schmidt norms and output norm the direct sum of vector norms. Let $`\gamma>0`$ lower-bound every **nonzero** singular value over these operators. Zero maps impose no condition. Use the net and maximum-volume selection of §4.1 unchanged. Put

```math
\Delta=\sqrt{r-1}\,(3\eta+\xi)/\gamma,\qquad K=d^{2k}.
```

**Corollary.** If $`\eta+2K\Delta<1/2`$, there is an injective naming of the complete exact branches of $\phi$ by measured strings. Write $w_h$ for these exact vectors with zeros at unused names. Then

```math
\left(\sum_h\|v_h-w_h\|^2\right)^{1/2}
     \le \xi+2\sqrt2\,m\Delta .
\tag{10}
```

Thus (3)'s TV and normalized-state bounds hold with this right side. Neither $\phi$ nor $\gamma$ is needed to run the search. A useful quantitative guarantee requires the right side to be small. In particular inverse-polynomial gaps and sufficiently accurate polynomial-precision input suffice. The gap here belongs to the ideal linear record tests. No Hamiltonian level spacing is needed.

**Proof.** A retained projector tuple $P$ has $`\|\mathcal L_\phi P\|\le\sqrt{r-1}(3\eta+\xi)`$, since the difference of two projectors has norm at most one. Orthogonal projection in tuple space onto the kernel gives an exact Hermitian tuple $H$ with each $`\|H_j-P_j\|\le\Delta`$ by singular value decomposition. Each eigenvalue of $H_j$ is within $\Delta$ of zero or one, as follows by testing $P_j-\lambda I$ on an associated unit eigenvector. Threshold at $1/2$ on all copies. This is a common spectral function, so §1 gives an exact record $\bar P$ on $\phi$, with $`\|\bar P_j-P_j\|\le2\Delta`$.

These corrected tests are all in the compatible ideal family. They cannot merge distinct ideal branches. Indeed for any ideal binary record with representative $Q$, (4) holds on $\psi$ and there is a net tuple within $\eta$ on each copy passing the search. Its representative is a combination $`\sum c_i P_i`$ of at most $K$ retained representatives on the same interval, with $|c_i|\le1$. Hence

```math
\left\|Q-\sum c_i\bar P_i\right\|\le\eta+2K\Delta<1/2 .
```

On every ideal branch the eigenvalue of $Q$ is obtained by rounding the same combination of corrected bits. This recovers every ideal outcome indicator from those bits, proving injectivity. The ideal sequential isometry therefore produces exactly the $w_h$. Each binary isometry changes by at most $2\sqrt2\Delta$ under the correction. Telescoping and adding the input distance proves (10). This estimate permits exponentially many nonzero labels and gives their weighted vector error for a single common naming.

## 6. A conditional obstruction for compact tensor networks

**Theorem 3.** Consider a uniform classical polynomial-time algorithm on arbitrary compact tensor networks on a rectangular grid, with the promise in the question. Either of the following guarantees implies a one-sided randomized polynomial-time algorithm for Boolean satisfiability (hence $\mathrm{NP}=\mathrm{RP}$ using SAT completeness).

* Sample the specified joint binary labels within TV $1/8$.
* Estimate a one-site projector expectation to additive error $1/4$ with success probability at least $2/3$.

Both conclusions hold with the input promised exactly normalized, nonnegative rational, virtual dimension at most two and physical dimension two. The quench is a fixed parallel layer of bounded-range terms. This is a worst-case statement about the supplied **description**. An efficiently accessible product description of the same initial state is not given.

**Encoding.** First consider a Boolean formula in conjunctive normal form with $n$ variables and exactly one satisfying assignment $x$. This promise is removed in the reduction below. Use one column per variable and one row per clause. A vertical virtual bit is free at the top and copied unchanged down its column. Each row has a horizontal bit starting at zero. At site $(j,i)$ with vertical bit $a$, change the horizontal bit $b$ deterministically to $b\lor \ell_{ji}(a)$, where $\ell_{ji}(a)$ says whether any occurrence of variable $i$ in clause $j$ is true at $a$. Require horizontal output one at the right boundary. All these tensors are zero-one transition indicators with physical output $|0\rangle$. There is exactly one internal configuration for each satisfying assignment, since all horizontal bits are determined.

At the bottom cap the $i$-th vertical bit $a$ by the physical seed vector

```math
u_a=(24|a\rangle+7|1-a\rangle)/25 .
```

Append two blank physical rows below with trivial bonds. The contracted state on the seeds is $`\sum_{x\ {\rm satisfying}}\bigotimes_i u_{x_i}`$. Under the unique-solution promise it is a normalized product without any normalization oracle. Construction of the grid has never required knowing $x$.

**Quench.** In each terminal triple let $U$ flip both blanks conditional on seed one. This is a Hermitian involution, so $`H=(\pi/2)\sum_i(I-U_i)`$ gives the parallel copies at time one by its two eigenvalues. It is a time-independent local Hamiltonian. Even along the step the state is a product over cells of size at most three, with bounded Schmidt rank in the ordering by cells and area-law entanglement on the grid. The state is nonstationary. The endpoint grid can equally be supplied directly by passing the seed's physical output bit down two more equality tensors. All virtual dimensions are still at most two.

Each seed now has three agreeing singleton $Z$ records. The $2^n$ branches are computational product vectors, all of positive mass. Each bit equals $x_i$ with probability $576/625$ and disagrees with probability $49/625$. A one-site probe leaves two witnesses. If a larger fixed number of copies is desired, replace the two blank rows by any fixed larger number. These steps exhibit branching with especially simple individual states. No loss of compactness is needed *within the short step* on which the sampler is requested. For staggered creation one can also apply the cells one after another with local time-dependent pulses. The reduction does not assume hardness of evolving an explicitly supplied list of the seed amplitudes.

A sampler within TV $1/8$ still predicts each bit with probability at least $`576/625-1/8>3/4`$. A successful one-site estimate for $|1\rangle\langle1|$ determines that bit by thresholding at $1/2$. For either oracle, independent repetitions with majority recover all bits with probability at least $3/4$ in polynomial time. For example $40n+1$ repetitions per bit suffice by variance at most $1/(4(40n+1))$ for the fraction correct and gap at least $1/6$, then a union bound. Verify the proposed assignment directly. The correlator conclusion applies even if the algorithm is free to choose its own decomposition. For the sampling conclusion the known records specify the target unambiguously.

**Removing the promise.** Here is the isolation argument of [Valiant and Vazirani](https://doi.org/10.1016/0304-3975(86)90135-0) in the form needed. For an arbitrary instance with $n_0$ variables, try each $j=1,\ldots,n_0+1$ with an independent uniformly random binary $j\times n_0$ matrix $M$ and $j$-bit offset $b$. Require $Mx+b=0$ modulo two. Each assignment survives with probability $2^{-j}$ and any two distinct assignments survive together with probability $2^{-2j}$, since their nonzero difference has an unbiased dot product with each row and the offset is independent. Encode parity by chains of Boolean XOR gates with a truth-table constraint per gate and prescribed outputs. Each old assignment has at most one extension and it exists exactly on survival.

If the formula has $`s>0`$ solutions, some $j$ has $`2s\le 2^j<4s`$. By subtracting all pair collisions from the single survival probabilities, the chance of exactly one survivor is at least
$s2^{-j}(1-(s-1)2^{-j})\ge1/8$.
Run the recovery procedure on each restricted formula with a polynomial timeout at its promised runtime bound. There is no reliance on the algorithm on zero or multiple solutions, where even the normalization promise may fail. Accept only a directly verified witness to the original formula. A satisfiable instance succeeds with probability at least $3/32$ per round, so eight independent rounds exceed $1/2$. An unsatisfiable formula is never accepted. This proves the reduction.

This construction specializes the general tensor-contraction obstacle studied by [Schuch, Wolf, Verstraete and Cirac](https://arxiv.org/abs/quant-ph/0611050). Exact contraction hardness alone would not justify an additive-error obstruction with normalized input and product branches. Here the hardness survives those restrictions, though it exploits a redundant network encoding with hidden classical constraints. It says nothing adverse about Theorem 1, or about inputs supplied with efficient conditional contractions.

## 7. When pruning can be repeated

**Sufficient condition.** Let the time grid have polynomially many steps. At each history evolve its normalized vector by the specified common unitary for the next step, then apply a compatible decomposition found on that vector. The decomposition may depend on history. Suppose that at the final time every two distinct leaves are separated by a projector commuting with the desired $O$, acting as one on one leaf and zero on the other. For example all earlier labels may still be recorded on final copies off $S$. By linearity and completeness the sum of unnormalized leaf vectors is the exact evolved state. By telescoping, multiplying along a sampled path gives its leaf's squared norm. The separation condition kills every off-diagonal term as in (2). The Monte Carlo bound of §3 applies independently of the tree size. If the implemented transition at each exact history has TV error at most $\beta_j$ uniformly, the path-law error is at most $`\sum_j\beta_j`$ by coupling until the first mismatch. An error guarantee on one exact input vector alone does not ensure that uniform condition on recursively computed data.

Here is one explicit polynomial **bit-cost** regime for the exact trajectory construction. Suppose each step is a bounded-depth nearest-neighbor circuit with rational entries, each requested short-step search passes Theorem 1, and each selected conditional state after pruning has Schmidt ranks at most a known polynomial $R$. Assume also that the local spectral projectors used are rational of polynomial bit height uniformly along trajectories, as for copies in fixed rational bases. A rational Hermitian with rational spectral projectors has rational eigenvalues by taking the trace on each spectral block. Clearing denominators gives Gaussian integer entries and hence integral eigenvalues, by the monic characteristic polynomial with integer coefficients. Thus §3 can isolate them exactly by rounding, then interpolate. Condition on unnormalized rays throughout.

A short circuit and one projection list grow bond by only a constant factor. To restore bond $R$ without bit-size drift, use the following exact recompression. For a cut $i$ write the amplitude table $M_i(x,y)$ for prefix and suffix words. From an MPS find independent prefix contraction rows by extending a basis for the preceding cut by all one-letter choices and eliminating dependent rows. This spans by linearity. Do the same backwards for suffix columns. On these two small lists the product table has the full rank of $M_i$, because the remaining rows and columns are linear combinations. Choose word lists $`X_i,Y_i`$ giving an invertible minor $`B_i=M_i(X_i,Y_i)`$ of full rank. With $`X_0,Y_n`$ each just the empty word, output the letter matrices

```math
\big[\psi_{\rm path}(x s y)\big]_{x\in X_{i-1},\,y\in Y_i}\, B_i^{-1}
\quad (i<n)
```

and omit the inverse for the last letter. Here $\psi_{\rm path}$ denotes the current **unnormalized** state. The formula follows by substituting
$`M_i(x,:)=M_i(x,Y_i)B_i^{-1}M_i(X_i,:)`$
successively at each cut. Each actual amplitude has polynomial bit length by expanding the original polynomial-size circuit of rational gates and selected projectors along this path, using the common denominator argument of §2. The minors and their inverses therefore have polynomial bit length by determinant bounds, irrespective of earlier MPS gauges. This proves polynomial cost per step and path under the stated hypotheses. The bit-height and rank promises here are additional to the one-step theorem.

**An actual gap in required MPS size.** Start a chain with $m$ adjacent triples each in $((3|0\rangle+4|1\rangle)/5)|00\rangle$. Copy one seed to its blanks per step with the involution above. The singleton triples can be found without supplying bases. After a copy, its two sampled alternatives are product states. A conditional path stays product between steps. After all copies, permute sites by adjacent swaps so the first copy from each triple lies to the left of a cut and the other two to its right. This takes $O(m^2)$ local gates, each realizable by the same involution formula. The records move with the swaps. At step endpoints use the created triple labels, keeping earlier labels in the history. Throughout an individual gate a path can have entanglement only within that gate's bounded support.

The coherent state across the final cut has $2^m$ Schmidt terms with each squared coefficient at most $(16/25)^m$. A rank- $R$ normalized approximation has squared overlap at most $R(16/25)^m$, by projecting onto its left Schmidt support and bounding the trace there by rank times the largest reduced eigenvalue. Thus even constant squared overlap requires exponential MPS bond in the fixed spatial ordering. Sampling uses polynomial time for fixed-order observables with the required disjoint witnesses. The example is a local circuit, equivalently a piecewise local Hamiltonian, and the lower bound concerns MPS in that ordering.

**Why equal-time redundancy alone is insufficient for a trajectory.** Run a copy pulse on $|+\rangle|00\rangle$, then the same pulse again. The midpoint has three exact records. The exact final seed has $\langle X\rangle=1$. Pruning at the midpoint gives final $\langle X\rangle=0$, even though two copies avoided the seed at the time of pruning. Fresh independent triples can be created in the second step so that even the total count of instantaneous branches grows. Such an example does not satisfy a no-recombination tree promise. It explains why that promise or control of the backwards-evolved probe is substantive. It does not contradict (2).

## 8. Reproducible experiment and comparison

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B verify_all.py` in this directory. The saved `verification_output.txt` is its stdout. The verifier uses integer operations and fractions, a fixed random seed for the path benchmark and explicit exceptions. It refuses optimized Python.

For a less trivial weight distribution than independent copies, let $b_0=0$ and use the seed amplitudes

```math
\prod_{i=1}^m T_{b_{i-1},b_i},\qquad
T=\tfrac15\begin{pmatrix}3&4\\4&3\end{pmatrix}.
```

The coherent MPS passes $b_i$ as a two-dimensional bond. Insert two blanks per seed and apply the copy Hamiltonian of §6. In the laboratory frame conjugate each cell's quench by a tensor product of different real rational rotations, also rotating the initial state. Thus the endpoint is a rotated sum of words $`(b_1 b_1 b_1)\cdots(b_m b_m b_m)`$ with correlated probabilities. The code checks every initial and final amplitude for two cells against a separate dense formula. Scalar tensor denominators cancel in expectation ratios and the full norm is checked.

The finder is a specialization of the kernel method for simple qubit axes. For each pair it contracts the entire real Pauli correlation matrix $C$ and solves $(I-CC^T)a=0$, $b=C^Ta$. This is the zero-residual equation for $a\cdot\sigma$ and $b\cdot\sigma$, since the disagreement quadratic form has identity diagonal blocks and off-diagonal blocks $-C,-C^T$. Nonconstant matching qubit projectors have this traceless form after taking twice the projector minus identity. Pairs inside a triple have one common axis by the remaining copy. Pairs across triples cannot match since their reduced state has full rank, as all four bit combinations occur with positive probability and the other copies kill coherences. The program searches all pairs, checks orientations and recovers the matching cliques without receiving the cells or rotations in the finder. It then samples one representative per triple off the two probes via left and right MPS contractions.

For zero-based sites 0 and 4 the lab observable is $`Z_0 X_4`$. In a branch its expectation is the product of the recovered $z$ and $x$ axis components times $`(-1)^{b_1+b_2}`$. This sign has mean $(9-16)/25=-7/25$. Direct MPS contraction gives $-19992/105625$.

| System | Verification |
|---|---|
| 12 sites, 4 triples | All 16 paths, all copies, total mass one, weighted mean exactly the direct result |
| 108 sites, 36 triples | All 5,778 pairs searched, $2^{36}$ possible strings, 4,096 paths sampled without enumerating them |
| Large-sample check | Every path weight equals the independent Markov product. Mean $-202419/1081600$, absolute error $57477/27040000$ (about 0.00213) |

No pass condition depends on a favorable Monte Carlo fluctuation. One rational pinching test uses $H=X+Z$ on half a Bell pair. Its eigenvalues are $\pm\sqrt2$ but its pinching map is $(\rho+H\rho H/2)/2$. A zero representative on a third spin and a Bell-minus projector on the pair agree on the initial state. They give squared disagreement $1/4$ after this pinching. This negative control shows why discarded representatives' other copies must still be checked. Two further negative controls reject simultaneous $Z,X$ labels for a Bell pair (old-label squared residual $1/2$) and reject pruning when the product $XXX$ probes every copy of a biased triple ($24/25$ becomes zero). Additional checks cover noncommuting tilted measurements of a triple at three tolerances and small clause grids with zero, one and multiple solutions. The experiment exercises a specialization. It omits the general high-dimensional net search. The asymptotic claims rest on the proofs above.

**Scope relative to the literature.** The [problem entry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-013256) asks for identification as well as pruning. [Riedel's original paper](https://arxiv.org/abs/1608.05377) defines the record relation, gives a geometric compatibility theorem and proposes the pruning identity and sampling program. The algorithm here uses those definitions and adds the finite search, compatibility test, bounded-bond implementation and error analysis. [Taylor and McCulloch](https://arxiv.org/abs/2308.04494) discuss a criterion based on the complexity of distinguishing and interfering branches, including nonuniqueness and future evolution. [Riedel's later perspective](https://arxiv.org/abs/2506.15663) distinguishes finding instantaneous branches from justifying a tree and bounded entanglement. I do not solve identification under those circuit-complexity definitions.

The prior comparison listed in the [problem data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/c34284739ba7c932297d5a40e049d41107e48bf8/data/commons/p/662.json), [Cedillo Vayson de Pradenne and Cotler, Theorem F.3](https://arxiv.org/abs/2609.30148), optimizes overlap with a fixed number of bounded-bond components up to interference slack. Here the stronger spatial record hypothesis permits implicitly exponentially many labels, without optimizing over branch amplitudes or assuming local bases are given. The targets and hypotheses differ. The results leave open more general efficiently accessible networks, imperfect records under weaker assumptions than §§4–5, and the emergence or persistence of a useful tree in generic Hamiltonian dynamics. They do not give a state-only procedure for guessing an unspecified hidden family.
