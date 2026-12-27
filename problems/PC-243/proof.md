# How far can a shorter proof simulate a quantum witness?

**Partial result for [Physics Commons PC-243](https://openrsi.foundation/openrsi-physics/commons/p/PC-000243/).** The unrelativized inclusion question remains open here. This note determines, up to universal constant factors, the worst-case number of coherent calls to a verifier needed to replace its witness. It also gives a finite family of hard oracles. No computational assumption is made.

For example, consider distinguishing the identity from a reflection about an unknown $n$-qubit state. For one classical message of $m$ bits and controlled access the answer is

```math
 \boxed{\displaystyle
 \Theta\!\left(\sqrt{\frac{2^n}{\min\{2^n,\,1+(m-n)_+\}}}\right).}
 \tag{1}
```

Here $u_+=\max(u,0)$. Even $n$ classical bits give no asymptotic improvement over no proof. This contradicts the proposed small-message bound in [Aaronson–Kuperberg, §4, footnote 4](https://theoryofcomputing.org/articles/v003a007/v003a007.pdf) under the paper's worst-case verification quantifiers. For instance, take $m=\lfloor n/2\rfloor$. The lower bound holds even for normalized vectors with entries proportional to $0,+1,-1$, with at least $2^n/8$ nonzero entries. The signs matter. Every nonnegative flat state with that support size already has constant overlap with the uniform state.

The distinction from average-case reasoning has an operational test. Give Merlin $n$ independent public random bits before the $m$-bit reply. Now $1+(m-n)_+$ in (1) becomes $1+m$, even for worst-case targets. The theorem below interpolates between these cases, including quantum replies, degenerate accepting spaces, and noisy verification.

Section 7 gives a single quantum oracle with a sharp witness-length threshold. On a unary language with a unique perfectly accepting witness, a polynomial-time verifier can save logarithmically many qubits. Even with polynomial classical communication in the model below, a larger asymptotic saving is impossible for that oracle.

## 1. Model and theorem

Let $N=2^n,\ D=2^q\le N,\ M=2^m,\ K=2^k$, with nonnegative integer bit counts. More than $n$ reply qubits can be truncated to $n$ for the order of the bound. A unitary $V$ acts on an $N$-dimensional witness and a workspace initialized to zero. Write $J_0$ for adjoining that workspace, $\Pi$ for the known acceptance projector and $`A=J_0^\dagger V^\dagger\Pi VJ_0`$. Fix $1\le r\le N$ and $`0\le b<a\le1`$. Distinguish

* **YES** — at least $r$ eigenvalues of $A$ are at least $a$. The rest are unrestricted.
* **NO** — all eigenvalues of $A$ are at most $b$.

Arthur announces a uniform $k$-bit string $c$, independent of the oracle. Merlin, knowing the instance and $c$, sends one $m$-bit string $i$ and one $q$-qubit register. There is no shared entanglement. Arthur has arbitrary private workspace and may query $V,V^\dagger$, including controlled versions, with unit cost per call. All other operations are oracle independent and free. We count worst-case calls. Require acceptance at least $2/3$ for some reply strategy on YES and at most $1/3$ for every strategy on NO, averaged over $c$ and the verifier's internal randomness. In particular $k=0$ is an ordinary one-message proof. No efficient representation of a general oracle is assumed.

**Theorem.** Set

```math
 \Delta=\arcsin\sqrt a-\arcsin\sqrt b,\qquad
 x=\min\{D,KMD^2/N\},\qquad y=\min\{m,(k+m-n)_+\},
 \qquad F=\min\{N,r+x+y\}.
```

The optimal query complexity is

```math
 \displaystyle T=\Theta\!\left(\frac1\Delta\sqrt{\frac N F}\right).
 \tag{2}
```

The constants are independent of all parameters. For $r=1$ the lower bound uses only the signed states specified above. The public-challenge upper bound is a query construction with fixed, possibly expensive subspaces. For $k=0$ we give explicit encodings.

In particular, with $r=1$, constant gap and a purely quantum reply, $k=m=0$, the cost is $`\Theta(\min\{\sqrt N,N/D\})`$. An additional $n-q$ classical bits reduce it to $\Theta(\sqrt{N/D})$. At $D=N$ only the angular gap remains. These transitions follow from the cost of specifying where a useful quantum register sits in the larger space.

**Proof idea.** The lower bound freezes the algorithm on the NO oracle and averages its query states over time. One must find a single marked subspace that has small overlap with every possible reply. For classical messages the key is to label random signs so cheaply that two far-apart sign strings receive identical labels. Their difference has small overlap with all the query states. For quantum messages one must also control a continuum of inputs. Splitting the space according to the spectrum of the image of the identity makes this possible. In the other direction we first encode a useful subspace, then amplify from it by testing a sequence of contractions in reverse order. This avoids assuming that the supplied quantum register can be prepared again.

## 2. Reducing the lower bound to simultaneous overlap

Let $P$ be an unknown real orthogonal projector of rank $r$, extended complex linearly. Write $R(\theta)$ for the real planar rotation taking $|0\rangle$ to $\cos\theta|0\rangle+\sin\theta|1\rangle$ and $\theta_v=\arcsin\sqrt v$. Use the two oracles

```math
 V_0=I\otimes R(\theta_b),\qquad
 V_P=(I-P)\otimes R(\theta_b)+P\otimes R(\theta_a).
```

Measuring the last qubit for 1 gives acceptance operators $bI$ and $bI+(a-b)P$. Each query difference, also for inverses and controls, has norm at most $2\sin(\Delta/2)\le\Delta$ on the marked space and vanishes off it.

Purify private operations, store measurement outcomes coherently and pad skipped queries with inactive controls. For each $c,i$, average the reduced $N$-dimensional query states just before the $T$ calls on the **NO** path, tracing out everything else. This defines a trace-preserving positive linear map $\Phi_{ci}$ from reply density matrices to query density matrices. Zero calls cannot suffice. Define

```math
 g_{ci}(P)=\max_{\|u\|=1}\mathrm{Tr}\big(P\Phi_{ci}(uu^\dagger)\big).
```

A telescoping difference of the two circuits with a NO prefix uses only these NO-path states. For a fixed reply the final vector distance is at most $`\Delta\sum_t\sqrt{p_t}`$, where $p_t$ is the NO-path marked weight at call $t$. Cauchy–Schwarz bounds this by $\Delta T\sqrt{g_{ci}(P)}$. Probabilities differ by at most twice the vector distance, by expanding the difference of quadratic forms. Mixed replies cannot improve a linear maximum. Compare the optimal YES reply strategy to the **same** strategy on NO and average over $c$. Thus

```math
 \frac13\le 2\Delta T\sqrt{K^{-1}\sum_c\max_i g_{ci}(P)}.
 \tag{3}
```

We prove that for every such array of maps some $P$ satisfies

```math
 K^{-1}\sum_c\max_i g_{ci}(P)\ \le\ 2^{52} F/N.
 \tag{4}
```

The large constant simplifies the proof. For $k\le n$ the bound will hold simultaneously for all $c,i$. For $`k>n`$ we use an average. This distinction is why a count of all labels alone gives the wrong answer for long public challenges.

## 3. Finite signs, projections and entropy

All logarithms in the probability arguments are natural. Matrix norms without subscripts are spectral norms. The following details make the counting argument self-contained. We write $W^t$ for real transpose.

**Nets and tails.** In a real normed space of dimension $d$, a ball of radius $R$ has a radius- $s$ net of size at most $(1+2R/s)^d$. Pack disjoint open balls of radius $s/2$ around a maximal separated set and compare volumes. The same bound holds for the unit sphere with $R=1$ and centers on the sphere. A seminorm may be treated on the quotient by its kernel. A $1/2$-net $\mathcal U$ of the complex reply sphere has size at most $25^D$. For any nonnegative Hermitian form its maximum on the sphere is at most four times its maximum on this net, by applying the triangle inequality to its square root.

Let $Z,Z'$ be independent matrices of independent uniform signs. Both $Z$ and $X=(Z-Z')/\sqrt2$ have independent entries of variance one with moment generating function at most $e^{t^2/2}$, since $\cosh t\le e^{t^2/2}$ by the power series. If $w$ is a vector of such entries and $B$ is real positive semidefinite with norm at most $`\gamma>0`$, then

```math
 \Pr\{w^t B w>2\,\mathrm{Tr}B+4\gamma z\}\le e^{-z}\quad(z\ge0).
 \tag{5}
```

Indeed for a standard normal vector $h$, completing the square gives
$`\mathbb E_h e^{\sqrt{2\lambda}\,h^t B^{1/2} w}=e^{\lambda w^t B w}`$.
Taking expectation first over $w$ bounds the moment by
$`\prod_j(1-2\lambda b_j)^{-1/2}`$, using orthogonal invariance of the Gaussian and integrating each eigenvalue $b_j$. At $\lambda=1/(4\gamma)$ its logarithm is at most $`2\lambda\,\mathrm{Tr}B`$ by $-\ln(1-u)\le2u$ for $0\le u\le1/2$. Markov's inequality proves (5). In particular for a rank- $d$ orthogonal projection the moment at $1/4$ is at most $2^{d/2}$.

**A label for a quadratic form.** For a uniform sign vector $w$, $B$ as above, and $t\ge1$, there is a finite label of entropy at most $e^{-t}$ such that equal labels for $w,w'$ imply

```math
 ((w-w')/\sqrt2)^t B ((w-w')/\sqrt2)
 \le 256\big(2\,\mathrm{Tr}B+\gamma(2t+2)\big).
 \tag{6}
```

For clarity, entropy is $H=-\sum p\ln p$. We use the chain rule by expanding joint probabilities, $H\le\ln(\text{number of possibilities})$, and subadditivity. The last two follow by comparing with the uniform law and the product of marginals, respectively, using $\sum p\ln(p/q)\ge0$ from $\ln u\le u-1$.

Split the positive eigenvalues into $(\gamma 2^{-j-1},\gamma 2^{-j}]$, $j\ge0$. For a nonempty band let $d$ be its dimension and $R^2=128(d+t+j)$. Record zero if the projected vector has norm at most $R$. Otherwise record the shell $l\ge1$ with norm in $(2^{l-1}R,2^l R]$ and an index of a radius- $R$ covering ball in that shell's outer ball. There are at most $2^{(l+2)d}$ indices. By the projection moment bound the shell probability $p_l$ is at most $e^{-v_l}$ with $v_l=16\cdot4^{l-1}(d+t+j)$. Including the zero symbol's entropy via $`-p_0\ln p_0\le1-p_0`$, the entropy is at most

```math
 \sum_{l\ge1} p_l(1+\ln(1/p_l)+(l+2)d\ln2)
 \le \sum_{l\ge1}3 v_l e^{-v_l}
 \le 2e^{-8(d+t+j)} .
```

Use monotonicity for $`p_l\le e^{-v_l}`$, $3v\le e^{v/2}$ for $v\ge16$, then a geometric series. Summing over $j$ costs at most $e^{-t}$. Equal labels give projected difference norm at most $2R$ on each band. Sum the squared bounds after dividing by two, using $`\sum_j\gamma 2^{-j}d_j\le2\,\mathrm{Tr}B`$ and $`\sum_j2^{-j}=\sum_j j2^{-j}=2`$. This proves (6).

**Rank from a collision.** Suppose $r\le N/512$. Use $N\times\ell$ sign matrices with $\ell=1$ for $r=1$ and $\ell=2r$ otherwise. Except with probability at most $e^{-N\ell/256}$, the difference $X$ above satisfies

```math
 P\ \preceq\ (2^{18}/N)XX^t
 \tag{7}
```

for a rank- $r$ projector $P$. For $r=1$ it can be taken onto a signed flat vector of support at least $N/8$.

To see this, expose the columns in order. Conditional on the past, the squared length of a new column is distributed as $`2\,\mathrm{Bin}(N,1/2)`$. Its lower tail below $N/2$ is at most $(16/27)^{N/4}$ by applying Markov to $3^{-\mathrm{Bin}(N,1/2)}$. Its squared projection onto the earlier span exceeds $N/4$ with probability at most $2^{\ell/2}e^{-N/16}$. Thus the conditional probability of residual squared length below $N/4$ is at most $e^{-N/32}$, since $\ell\le N/256,\ N\ge512$. A union over subsets bounds the chance of more than $\ell/4$ bad columns by $2^\ell e^{-N\ell/128}\le e^{-N\ell/256}$. For $\ell=1$ a good column gives the claimed support directly.

Otherwise keep the $p\ge3\ell/4$ good columns. Their successive residual lengths can only increase upon deleting the others. The Gram matrix divided by $N$ has determinant at least $4^{-p}$ by orthogonalization and trace at most $2p$ by the entry bound. If fewer than $r$ eigenvalues reached $2^{-18}$, at least $p/3$ would be smaller, giving determinant at most $`2^{-6p}e^{2p}<4^{-p}`$ using $u\le e^u$ on the remaining factors. Adding back columns increases the left Gram operator $XX^t$ in positive order. Its top $r$ eigenvectors give (7). A fixed rule for ties suffices.

For any joint label of $Z$ of entropy at most $N\ell/1024$, two independent labels agree with probability $\sum p_i^2\ge e^{-H}$ by concavity of the logarithm. This exceeds the failure bound for (7), so some collision also has the stated rank property.

**Short route to the classical lower bound in (1).** For $k=q=0,r=1$ one can skip the spectral splitting below. Apply (6) to the real parts of the $M$ time-averaged NO-path density matrices, with $\gamma=1,\ t=4+(m-n)_+$, and just one column. The joint label entropy is at most $Ne^{-4}$, so the collision probability is at least $\exp(-Ne^{-4})$. The binomial estimate above bounds the probability of $`\|X\|^2<N/2`$ by $`(16/27)^{N/4}<e^{-N/8}`$. Thus some collision has $`\|X\|^2\ge N/2`$. Normalizing this difference produces a signed state on at least $N/4$ coordinates with squared overlap at most

```math
 \frac{512(4+2t)}N
```

against **every** one of the mixed query states. Substituting in (3) with 2 in place of $\Delta$ for a reflection, and using the one-query floor, proves the lower half of (1). In particular, allowing the algorithm to vary its query state at every time does not generate a separate classical message for each time.

## 4. Proving the simultaneous overlap bound

If $`r>N/512`$ or $F=N$, (4) follows from $g_{ci}\le1$, and the uniform vector works when $r=1$. Otherwise use the matrices of §3. Suppress the label $c,i$ when working with one map. For real $N\times\ell$ matrices put

```math
 \rho(u)=\mathrm{Re}\,\Phi(uu^\dagger),\qquad
 B_\Phi(W)=\max_{\|u\|=1}\sqrt{\mathrm{Tr}(W^t\rho(u)W)}.
```

The real part is positive semidefinite on real vectors and has trace one. This is a seminorm of $W$. For fixed $W$ the squared expression under the maximum is a nonnegative Hermitian form in $u$, even for complex witnesses, because $WW^t$ is real symmetric. If $Q$ is a real projection with $`\|Q\rho(u)Q\|\le\gamma`$ for every $u$, (5) on the $\ell$ columns and the reply net give

```math
 \Pr\{B_\Phi(QZ)^2>4[2\ell+4\gamma(4D+z)]\}\le e^{-z}.
 \tag{8}
```

Indeed $25^D\le e^{4D}$. The same holds for $X$. Integrating gives $\mathbb E B_\Phi(QZ)^2\le80(\ell+\gamma D)$.

**Long challenges, $`k>n`$.** Use $Q=I,\gamma=1$ in (8) for $X$. For each challenge take a union over the $M$ strings, replacing $z$ by $z+m$. The mean of $`K^{-1}\sum_c\max_i B_{\Phi_{ci}}(X)^2`$ is at most $`4[2\ell+4(4D+m+1)]\le100(r+D+m)`$. With probability greater than $1/2$, (7) holds, so the conditional expectation is at most twice this bound. For some good $X$ apply (7) inside each trace to get (4), since $x=D,y=m$.

**Short challenges, $k\le n$.** Here $s=(k+m-n)_+=y$. Set

```math
 C=2^{16},\qquad \beta=\min(1,CKMD/N),\qquad
 t=4D+s+12,\qquad S^2=\ell+\beta D .
```

In particular $\beta D\le Cx$. We will jointly label the random sign matrix $Z$ at small entropy cost. There are two parts to the label for each map.

1. Let $`A_\Phi=\mathrm{Re}\,\Phi(I_D)`$. It has trace $D$ and dominates every $\rho(u)$. If $`\beta<1`$, let $Q_0$ project onto its eigenvalues at most $\beta$. If $\beta=1$, use $Q_0=I$ since each $\rho(u)$ already has norm at most one. For each $u\in\mathcal U$, apply (6) to the block diagonal matrix with $\ell$ copies of $`Q_0\rho(u)Q_0`$, of trace at most $\ell$ and norm at most $\beta$. The total entropy over all maps and net points is at most

```math
 KM\,25^D e^{-t}\le N e^{-12},
```

since $KM/N\le e^s$. Equal labels give by the net bound

```math
 B_\Phi(Q_0X)^2\le4\cdot256(2\ell+\beta(2t+2))\le2^{32} F .
 \tag{9}
```

Indeed $2t+2\le34D+2s$, $2\ell\le4r$ and $`34C<2^{22}`$.

2. For $`\beta<1`$, split the rest into spectral projections $Q_j'$ for $(2^j\beta,2^{j+1}\beta]$, $j\ge0$, of dimensions $`d_j>0`$, omitting empty bands. This time use **one label for the whole reply sphere** in each band. In the seminorm $B_\Phi$ on the $d_j\ell$-dimensional space, set $R_j=2^{-j}S$ and record

```math
 h=\left\lfloor B_\Phi(Q_j'Z)/R_j\right\rfloor
```

and a radius- $R_j$ covering index in the ball of radius $(h+1)R_j$. This takes at most $(2h+3)^{d_j\ell}$ choices given $h$. From (8) with $\gamma=2^{j+1}\beta$, $\mathbb E h\le16\cdot2^{2j}$. An integer $h\ge0$ of mean $\mu$ has entropy at most $1+\ln(1+\mu)$ by comparison with the geometric law of that mean, using $\mu\ln(1+1/\mu)\le1$ and handling zero separately. Concavity of the logarithm bounds the total band entropy by

```math
 1+\ln(1+\mu)+d_j\ell\ln(2\mu+3)
 \le d_j\ell(10+4j)\le10\cdot2^j d_j\ell .
```

As $`\sum_j2^j\beta d_j\le D`$, the total over all maps is at most $10KM\ell D/\beta=10N\ell/C$ when these labels are used. Equal labels yield

```math
 \sum_j B_\Phi(Q_j'X)\le\sqrt2\sum_{j\ge0}R_j<3S.
 \tag{10}
```

The joint entropy is at most $`N e^{-12}+10N\ell/C<N\ell/1024`$. Use a collision satisfying (7). Equations (9)–(10), $S^2\le CF$ and the triangle inequality give $B_\Phi(X)^2\le2^{34}F$ for every map at once. Equation (7) now gives $g_{ci}(P)\le2^{52} F/N$, proving (4). By (3) this proves the lower half of (2).

The entropy saving in step 1 replaces a union bound over classical strings. Step 2 deals with the directions on which a quantum reply could concentrate too strongly for that saving. It charges their dimension only once per classical string. This accounts for the $KMD^2/N$ term.

## 5. Encoding a useful reply

Let $H$ project onto the eigenspace of $A$ for eigenvalues at least $a$. We will specify isometries $J$ taking a $D$-dimensional reply into the original witness and private registers. Their squared overlap is $`\|(H\otimes I)J\|^2`$. Unused reply qubits can be kept in private registers. Choice of an isometry may depend on $c,i$, never on the unknown $H$. A good reply means the corresponding norm is large, without requiring Arthur to know the maximizing vector.

**Three constructions.**

* A maximally entangled state of witness and reference always gives at least $r/N$ on YES.
* Fix a known subspace of power-of-two dimension $L\ge D$, with an identified orthonormal basis. Suppose a unit vector $\psi$ in the high eigenspace has squared projection $w$ there. Within it, partition the basis into $M'=\min(M,L/D)$ equal blocks, indexed by the classical reply. Write each block as $\mathbb C^D\otimes\mathbb C^B$, $B=L/(M'D)$. Send the quantum register to the first factor and purify the maximally mixed second factor with a reference. Some block has projected mass at least $w/M'$. For that unnormalized component of $\psi$, its reduced matrix on the first factor has trace at least $w/M'$ and rank at most $B$, by writing its coefficient matrix with $B$ columns. Its largest eigenvalue divided by $B$ bounds the achievable squared overlap from below. Thus we obtain at least

```math
 \frac{w}{M'B^2}=\frac wL\min(D,MD^2/L).
 \tag{11}
```

* In any such $L$-space, allowing $`L<D`$ when the quantum reply is ignored, let $u=m-\log_2 L\ge16$. Take $B$ the largest power of two at most $\min(L,u/16)$. Give a block index in at most $\log_2 L$ bits. Some block of size $B$ has mass at least $wB/L$. Approximate the normalized component by rounding the real and imaginary coordinates after scaling by $4\sqrt B$. The rescaled error in Euclidean norm is at most $\sqrt2/8$. Renormalization at most doubles this, giving squared inner product at least $1/2$. The integer vector has sum of absolute coordinates at most $`4\sqrt2 B+B<7B`$ by Cauchy–Schwarz. A sign and a unary magnitude with terminator per coordinate cost at most $11B$ bits in total. Pad to fixed length and decode invalid strings to a fixed state. This yields

```math
 \frac{wB}{2L}\ge\frac{w}{64L}\min(L,u).
 \tag{12}
```

Zero projected mass is harmless since the desired bound would then be zero.

For $k=0$, use $L=N,w=1$ in these constructions. Select the construction by the largest of $r,x,\min(y,N)$, with the first construction as fallback when the classical term wins but $`y<16`$. Since their sum is at least $F$, this gives squared overlap at least $F/(192N)$. In particular (12) uses the bits left after addressing a block and costs no extra factor of $n$.

### Public subspaces

Cap the challenges at $K'=\min(K,N)$ by ignoring extra bits. This leaves $x,y$ unchanged. Put $L_0=\min(N,4096N/K')$. For any power of two $L_0\le L\le N$, there exist $K'$ fixed $L$-dimensional real subspaces with the following property, also for complex unit vectors. For each $\psi$, at least $15/16$ of them have

```math
 w=\|\mathrm{proj}_{\text{subspace}}\psi\|^2\ \ge L/(1600N).
 \tag{13}
```

For $L=N$ this is immediate. Otherwise $`N\ge K'>4096`$. Draw independent $L\times N$ sign matrices $G_c$. With positive probability both of the following hold.

* All have norm at most $8\sqrt N$. For each transpose use a $1/2$-net of size $5^L$ on the real input sphere. At a fixed net point the squared norm exceeds $16N$ with probability at most $2^{N/2}e^{-4N}$ by the projection moment argument of §3 (each coordinate is an independent variance-one subgaussian sum). The union bound $K'5^L2^{N/2}e^{-4N}$ is less than $1/4$.
* Every stack of $K'/16$ matrices has least singular value at least $\sqrt p/5$, where $p=K'L/16\ge256N$ is its row count. For a real unit vector each row product $Y$ has second moment one and fourth moment at most three by expansion. Thus $\mathbb E e^{-Y^2/4}\le1-1/4+3/32\le e^{-5/32}$ by $e^{-v}\le1-v+v^2/2$ for $v\ge0$. The probability that the squared stack norm on that vector is below $p/4$ is at most $e^{-3p/32}$. The upper tail above $4p$ is at most $2^{p/2}e^{-p}$. Use a real $1/8$-net and union over stacks. The failure bound $2\cdot 2^{K'}17^N e^{-3p/32}$ is less than $1/4$. The net upper bound gives full norm at most $16\sqrt p/7$, so the lower bound extends with coefficient $`1/2-2/7>1/5`$.

Singular value bounds extend to complex vectors by splitting real and imaginary parts. Take the row spans, padding to dimension $L$ if necessary. A stack of $K'/16$ violations of (13) would have squared norm on $\psi$ less than $64N(K'/16)L/(1600N)=p/25$, a contradiction.

For the quantum term choose $L=\max(L_0,D)$. Then $\min(D,MD^2/L)\ge x/4096$, by the definition of $L_0$ or by $L=D$. For the classical term with $y\ge32$ choose $L$ to be the larger of $L_0$ and the smallest power of two at least $\min(N,m)$. If $L=L_0$, $u=m-\log_2 L\ge y-12$. Otherwise $`\log_2 L\le1+\log_2 m\le m/2`$. Hence $u\ge16$ and $\min(L,u)\ge\min(y,N)/2$. Fix any one high unit vector before drawing the challenge. By (11)–(13), choosing again by the largest term and falling back to $r/N$ for a winning $`y<32`$, some reply on at least $15/16$ of challenges has squared overlap at least

```math
 p_*=\frac{F}{3\cdot1600\cdot4096\,N}.
 \tag{14}
```

Only one of the constructions is needed for given parameters. The prover picks the block and state after seeing the challenge.

## 6. Detecting the overlap with one copy

We show that an isometry $J$ from §5 with squared overlap at least $`p_*>0`$ suffices in $`O(1/(\Delta\sqrt{p_*}))`$ calls. This step must allow an unknown quantum input, and intermediate eigenvalues on YES. Simply repeating verification on independent copies would change the reply budget.

**Phase filters.** Include $J_0$ and all private registers in the initial embedding $E$ obtained from $J$. Write $`P_0=J_0J_0^\dagger,\ Q=V^\dagger\Pi V`$, extending operators trivially on references. Use

```math
 W=(2P_0-I)(I-2Q).
```

For a unit eigenvector of $A$ of eigenvalue $v$, let $e$ be its clean embedding. If $`0<v<1`$, put $f=(Qe-ve)/\sqrt{v(1-v)}$. Then $P_0f=0$, and $Q$ on $e,f$ has diagonal $v,1-v$ and off-diagonal $\sqrt{v(1-v)}$, since $Q^2=Q$. These planes are orthogonal for an orthonormal eigenbasis, by the same inner products. On each plane $W$ has phases $\pm2\theta_v$. At $v=0,1$ the clean eigenvector has phase $0,\pi$ respectively. This describes the entire spectral support of the clean input. Let $H'$ project onto phases of circular distance at least $2\theta_a$ from zero. Then $`\|H'E\|^2=\|(H\otimes I)J\|^2`$. On NO the embedding is supported on distances at most $2\theta_b$.

For each $j\ge0$ there is a coherent filter with pass map $F_j$ using $O((j+8)/\Delta)$ calls, with failure probability at most $\epsilon_j=2^{-j-8}$ on high phases and pass probability at most $\epsilon_j$ on low phases. The map preserves phase subspaces and appends work registers. To see this, form the uniform superposition of times $0,\ldots,T_0-1$ with $T_0$ the next power of two at least $256\pi/\Delta$, apply the corresponding powers of $W$ by controlled powers of two, and apply the inverse discrete Fourier transform. For an eigenphase $\omega$, the amplitude at grid angle $\eta$ is the average of $e^{it(\omega-\eta)}$. At circular distance $`d>0`$ its absolute value is at most $\pi/(T_0d)$ by the geometric sum and $\sin(d/2)\ge d/\pi$. The probability of error in angle at least $\Delta$ is at most $`\sum_{l\ge128}2/(4l^2)<1/16`$, grouping circular distances in grid steps. Compare distance from zero to $`\theta_a+\theta_b`$. Take a coherent majority of $j+8$ such trials, retaining the records. Conditional on one eigenphase they are independent, so the probability of at least half errors is at most $2^{j+8}(1/16)^{(j+8)/2}=\epsilon_j$. Orthogonality extends both estimates to superpositions. Filters are only required to be contractions on other phases.

**Recursive amplification.** Let $U_j$ be a unitary routine with all ancillas initially clean and a designated success subspace, and $K_j$ its success map from the $D$-dimensional input, retaining all work. Start with $`K_0=F_0 E`$. Write $`S_j=K_j^\dagger K_j,\ B_j=I-\frac43 S_j`$. Construct the next routine so that

```math
 K_{j+1}=F_{j+1}K_j(3I-4S_j)=3F_{j+1}K_jB_j .
 \tag{15}
```

Indeed, writing $T_j$ for the isometry implemented by $U_j$ on clean input and $\Pi_j$ for its success projector, apply $I-2\Pi_j$ and then $`2T_jT_j^\dagger-I`$ to $T_j$. Projecting onto success gives $`2K_j(I-2S_j)+K_j`$. The second reflection uses $U_j^\dagger$, a reflection about **all** clean inputs, and $U_j$. Append the next filter on the original phase register, requiring both success flags. Previous records are untouched by this filter. This realizes (15) with three uses of the preceding routine or its inverse. The cost $`C_{j+1}\le3C_j+O((j+9)/\Delta)`$ gives $C_j=O(3^j/\Delta)$ by summing the geometric series with linear weights.

**The final test runs backwards.** Take the least $L$ with $`9^L p_*\ge8`$. For $j=L-1,L-2,\ldots,0$, implement $B_j$ as the amplitude of continuing, accepting on any departure from the clean subspace. Specifically, prepare a coin of probability $2/3$ for 1, apply $`U_j^\dagger(I-2\Pi_j)U_j`$ on that branch, undo the coin preparation and test that the coin and all ancillas are clean. The clean block is $`\frac13 I+\frac23(I-2S_j)=B_j`$. Only that outcome continues, so final rejection on input $u$ has probability

```math
 \|Cu\|^2,\qquad C=B_0B_1\cdots B_{L-1}.
 \tag{16}
```

There is no assumption that the factors commute and no postselection of the experiment. The cost is at most $`2\sum_{j<L}C_j=O(3^L/\Delta)`$.

On NO every success map has range supported on low phases by (15), because right multiplication only changes the input. Each $B_j$ is a contraction, as $0\preceq S_j\preceq I$. Hence $`\|K_j\|^2\le (9/256)^j/256`$. The acceptance probability is at most

```math
 \sum_{j<L}\|I-B_j^\dagger B_j\|
 \le \frac83\sum_{j<L}\|K_j\|^2\le\frac8{741}<1/3
```

by telescoping the squared norm losses.

On a good YES challenge choose the label of §5. Expand (15) without changing the order of the factors to obtain $`K_L=3^L F_L\cdots F_0 E C`$, with identity actions on prior records understood. The high phases remain orthogonal to all other phases. Their retained squared norm is at least the initial one times $`\prod_{j=0}^L(1-\epsilon_j)\ge127/128`$. As $K_L$ is a contraction,

```math
 1\ge 9^L(127/128)\|H'E C\|^2
 \ge 9^L(127/128)p_*\,\sigma_{\min}(C)^2 .
```

The last inequality follows from $CC^\dagger\succeq\sigma_{\min}(C)^2 I$ since $C$ is square. Merlin sends a right singular vector for the least singular value of $C$. Equation (16) gives acceptance at least $1-16/127$. Even multiplied by $15/16$ this exceeds $2/3$. Minimality of $L$ gives $`3^L<3\sqrt{8/p_*}`$, proving the upper half of (2).

## 7. Consequences and limits

**Reflection oracle.** For identity versus $I-2P$ with controlled access, the lower proof goes through with query difference 2 in place of $\Delta$. For the upper proof a Hadamard test with one controlled call has acceptance operator $P$, i.e. $a=1,b=0$, and can be inverted at the same cost. Taking $k=q=0,r=1$ gives (1) since $`0<x\le1`$. Taking $k=n,q=0,r=1$ gives the asserted challenge advantage. With $k=0,m=n$, all $2^n$ possible NO-path query density matrices can be simultaneously avoided up to constant times $1/N$ in squared overlap. Selecting a message after seeing the target does not evade this worst-case obstruction.

### One oracle with a sharp witness-length threshold

There is a **single** controlled unitary oracle $`\mathcal O=(O_n)_{n\ge1}`$, each block identity or reflection about one of the signed vectors above, for which the unary language

```math
 \mathcal L=\{1^n: O_n\ne I\}
```

has the following properties. A query may address a block of specified length, with coherent control. The verifier is polynomial-time uniform with no oracle-dependent advice.

* An $n$-qubit witness gives perfect completeness and zero soundness error in one query. The accepting space on YES is one dimensional.
* For every efficiently computable $0\le d(n)\le n$ with $d(n)=O(\log(n+1))$, even $n-d(n)$ qubits **alone** suffice in polynomial time.
* Every polynomial-time verifier of the challenge-and-reply form of §1 deciding this language must have $(n-q(n))_+=O(\log(n+1))$, even with polynomially many classical reply and public challenge bits. Here lengths are specified by the uniform verifier at input length $n$.

For the first claim use the Hadamard test. For the second, let $J$ append $d$ qubits maximally entangled with a private reference. With $P$ the marked projector (zero on NO), $S=J^\dagger(P\otimes I)J$ has largest eigenvalue at least $4^{-d}$ on YES by (11). In each trial take a balanced control, apply the reflection on branch 1 between the embedding and its inverse, undo the control preparation and continue only with clean ancillas and control. The continuation block is $I-S$. Accept on any failure to continue. An eigenvector of largest eigenvalue survives $4^d$ trials with probability at most $(1-4^{-d})^{2\cdot4^d}\le e^{-2}$, while NO continues with certainty. These trials need only one copy and exact Hadamards, controlled queries and clean tests.

For the last claim consider the countable set of candidate uniform polynomial-time verifiers for which $`(n-q(n))_+/\log_2(n+1)`$ is unbounded. We need only an existence enumeration. Handle one verifier per stage. Beyond any previously fixed oracle lengths one can choose $n$ where its polynomial query budget is less than

```math
 \frac1{12\cdot 2^{26}}\sqrt{\frac{2^n}{1+2^{q(n)}+m(n)}} .
```

Indeed $m(n)$ is polynomial and the deficit exceeds arbitrarily large multiples of $\log_2(n+1)$ along a subsequence. Freeze every as yet unspecified block through the maximum of $n$ and its circuit's query lengths at input $1^n$, initially taking identity except at $n$. All calls to the other blocks are now fixed free operations in the single-block query model. By (3)–(4) for reflections, $F\le1+2^{q(n)}+m(n)$, so the verifier must fail on the identity or on one of the allowed reflections at $n$. Freeze a failing choice. No future stage changes that computation. Fill unused blocks with identity and reject nonunary strings. This yields the claimed threshold for one oracle, with no assertion that the infinite sequence of blocks is efficiently generated.

**A black-box barrier and an ordinary circuit upper bound.** For one message with $q=0$ and $r=1$, any procedure valid for *every* verifier of constant gap with only $\mathrm{poly}(n)$ classical bits needs exponentially many coherent calls in the worst case. This allows arbitrary private computation. For example, the hard YES verifier can have one accepting eigenvector and perfect completeness. A circuit-aware QCMA verifier for a promise problem is free to exploit the input description and even to verify an entirely different certificate. Equation (3) has a common NO-path map because the instance is hidden in the oracle. That reasoning cannot be applied to different visible input strings.

Conversely, the one-message upper bound can be run on actual circuits by substituting the verifier and its inverse. In particular at fixed thresholds $2/3,1/3$, giving up $d$ out of $n$ proof qubits and adding $d$ classical bits costs $O(2^{d/2})$ verifier uses, by (11) with $B=1$. Only the block address, clean reflections and filters are needed in this specialization. The construction is uniform with polynomial extra work per call in $n$ and the verifier size. Indeed $L=O(n+1)$ in §6, each filter uses $O(n+1)$ constant-size phase trials and a reversible majority, and the space along one recursion branch is polynomial since earlier routines and their inverses reuse work registers. A depth-first traversal emits the gates. For fixed thresholds the Fourier transform size and the coin rotation are fixed. One can include these gates, the required controlled versions of the fixed verifier gates and their inverses in a fixed finite gate set. The probability margins also allow approximations whose total operator error is sufficiently small, by telescoping. For $d=O(\log n)$ the simulation costs polynomial time. This does not remove a polynomial-length quantum proof. No claim of an efficient uniform realization of the random subspaces of §5 is needed.

**Relation to earlier results.**

* [Aharonov–Naveh, §2 and open question 5](https://arxiv.org/abs/quant-ph/0210077) and [PC-243](https://openrsi.foundation/openrsi-physics/#commons/p/PC-243) concern ordinary uniform complexity. The page suggests identifying barriers to unrelativized arguments. Here the barrier concerns simulating a verifier through its input-output action alone.
* [Aaronson–Kuperberg, Theorems 3.3 and 4.2](https://arxiv.org/abs/quant-ph/0604056) give the $\Omega(\sqrt{N/(m+1)})$ reflection lower bound and matching order for $2n\le m\le N$. The new small-message conclusion follows by controlling all mixed query states simultaneously, after averaging the query times. Both theorems are consistent with (1). Footnote 4 conjectures the smaller query cost also at short message lengths. In [Barhoush](https://arxiv.org/abs/2610.25657) an interactive lower bound addresses average fidelity for Haar targets. The public challenge here precedes one reply and has a prescribed length. We do not extend (2) to arbitrary interaction. [Grilo–Kerenidis–Sikora](https://arxiv.org/abs/1410.2882) give a subset-state characterization of QMA. The signs and reflection access in our finite hard family are explicit extra features.
* [Fefferman–Kimmel](https://arxiv.org/abs/1510.06750) use randomized in-place permutations, and [Natarajan–Nirkhe](https://arxiv.org/abs/2210.15380) study distribution testing of graph oracles. [Bostanci–Haferkamp–Nirkhe–Zhandry](https://arxiv.org/abs/2511.09551) obtain a standard classical-oracle separation through spectral Forrelation and a sampling lower bound. [Bostanci–Huang–Vaikuntanathan](https://arxiv.org/abs/2602.09385) give a code-based route. [Miloschewsky–Podder–Rudolph](https://doi.org/10.4230/LIPIcs.MFCS.2026.32) address bounded adaptivity and in-place access with perfect completeness. The later [Grewal–Rudolph preprint](https://arxiv.org/abs/2609.13032) reports perfect completeness relativizing to classical oracles. Equation (2) uses a unitary oracle and does not strengthen those separations to a more standard access model. Even a reflection with finitely many possible signed directions need not admit efficient simulation by membership queries.
* [Marriott–Watrous](https://arxiv.org/abs/cs/0506068) amplify without increasing witness length, and [Nagaj–Wocjan–Zhang](https://arxiv.org/abs/0904.1549) use the phase geometry of two reflections. The recursive amplification follows the idea of [Høyer–Mosca–de Wolf](https://arxiv.org/abs/quant-ph/0304052). Optimal dependence on overlap and gap for a preparable guiding state is studied by [Jeffery–Witteveen](https://arxiv.org/abs/2608.24494), [Somma–de Wolf](https://arxiv.org/abs/2608.24493) and, for preparation, [Jeffery et al.](https://arxiv.org/abs/2609.38091). The point of (15)–(16) here is to implement the ordered contraction on a whole unknown input space with a single quantum message. The result does not rely on a claim of priority for the scalar amplification rate.

## 8. Verification scope

The accompanying Python program uses only the standard library. It checks rational inequalities behind the tail and entropy estimates, finite parameter cases of the encoding and costs, the witness-length budgets, and explicit noncommuting examples of the one-copy recursion. Two deliberately false checks must fail.

One finite test can be stated separately. Let $e_i$ be the standard basis in dimension 8 and $h_i$ the normalized Walsh basis, with indices modulo 8. For each $i$ define a channel by mixing with equal probability the two isometries with columns $`(e_i,e_{i+1})`$ and $`(h_i,h_{i+1})`$. Among the $(3^8-1)/2=3280$ normalized nonzero ternary vectors modulo sign, the minimum over targets of the maximum squared overlap over $i$, using reply $|0\rangle$, is $1/6$. Allowing any qubit reply, exactly 132 targets have maximum at most $1/4$. To check this, for each target and label compress its projector by both isometries and average. For a cap $c$, test that $cI$ minus this two-by-two matrix has nonnegative diagonal and determinant. The denominators of the averaged matrix entries divide 16 times the integer support size. This finite example is independent of the loose constants in (4).

The program's output is a reproducibility aid. The existence arguments for arbitrary maps and all dimensions are proved above and are not inferred from finite tests.
