# Ordered local tests and the quantum boundary of a many-setting Hardy experiment

**Partial result for [Physics Commons PC-345](https://openrsi.foundation/openrsi-physics/commons/p/PC-000345/).** All boxes below have finitely many inputs and outputs. Write $`Q_q,Q_s,Q_{qa},Q_{qc}`$ for finite tensor, spatial tensor, closure of finite tensor, and commuting correlations. The universal reconstruction remains open.

Three results address different parts of the question.

* **Which set could effective tests select?** For any one uniformly effective, closed collection of tests sound on $Q_q$, a two-player game has tensor value at most $1/2$ but a perfect commuting strategy passing those tests. This remains true if the tests are applied to all finite local wirings of copies with arbitrary independent $Q_{qa}$ ancillas. There is even a relatively open region of full-support tables passing the tests at score above $3/4$, including rational ones. This is a consequence of the known undecidability theorem, with the composition and robustness quantifiers made explicit below.
* **A sharp statistical test.** A local measurement extension rule combined with classical consistency of macroscopic count fluctuations selects exactly the quantum simplex $`\sum_i t_i\le 1/12`$ on an $n$-parameter Bell slice. All four quantum models agree there. Every nonzero point of that simplex is nonlocal. We also give the sharp projected bound for an arbitrary distribution at the distinguished pair of settings.
* **How much of the table must be tested?** For every $n\ge2$ there is a rational almost-quantum table with $n+1$ settings and binary outcomes per side which fails the test, although **every deletion of one input on either side** gives a finite-dimensional quantum table. This persists with explicit positive noise. We give exact tests for the almost-quantum and macroscopic-locality boundaries along the symmetric line.

## 1. An obstruction with compositions and a game gap

A test system specifies an acceptance set $K_S$ in each Bell scenario $S$. Assume $`Q_q(S)\subseteq K_S`$. Assume also that rejection is **effectively open, uniformly in the scenario**. Given $S$, a program enumerates open rational boxes whose union, restricted to the no-signalling tables, is the complement of $K_S$. There is no time or complexity bound. For instance one can enumerate violations of computable continuous inequalities by certified strict margins. This includes countably many compact auxiliary extension tests whenever the joint constraints are uniformly effectively closed in a computable product of compact cubes.

Here and below the compactness fact being used is elementary. In a finite cube, coverage by enumerated rational open boxes is semidecidable by looking for a finite subcover. Finite coverage is decidable by subdivisions at the endpoints. In a countable product, each open cylinder mentions finitely many coordinates, so the same argument works, by compactness. To project out auxiliary variables, enumerate each open rational box in the retained coordinates whose **closure** times the auxiliary cube is covered by the rejection cylinders. These boxes cover the projected set's complement. Linear probability constraints can be included by enumerating their strict violations.

**Theorem 1.** Fix such a system. There is a finite two-player nonlocal game $G$, with payoff in $[0,1]$, such that

```math
\max_{Q_{qa}}G\le 1/2,\qquad \max_{Q_{qc}\cap K^{\mathrm{comp}}} G=1 .
```

Here $p\in K^{\mathrm{comp}}$ means that every output table from finite local wirings of independent copies of $p$ and arbitrary independent bipartite $Q_{qa}$ tables belongs to its corresponding $K$. Include the identity wiring, local randomness, shared randomness, and classical local processing. Wirings use each resource once per copy, without communication or causal loops. In the no-signalling affine space there is a nonempty relatively open set contained in $Q_{qc}\cap K^{\mathrm{comp}}$ of strictly positive tables with $`G>3/4`$. The game can be obtained effectively from the test program given a fixed effective halting-to-game reduction. The open set and a particular winning strategy need not be located by that construction.

**Proof.** Finite-dimensional quantum tables admit a uniformly enumerable dense subset. For example, normalize nonzero rational-complex state vectors and use local projective measurements obtained by orthonormalizing rational-complex bases, grouping outcomes as desired. Finite local dilations cover POVMs. For a fixed deterministic finite protocol the entries of the output are polynomials in the resource probabilities. Enumerate protocols with these dense ancillas and rational randomness. Continuity and closedness give the same acceptance requirement for arbitrary $Q_{qa}$ ancillas and randomness. Thus $K^{\mathrm{comp}}$ is uniformly effectively closed. It contains $Q_q$ by approximation of the ancillas and closure of finite-dimensional strategies under such wirings, hence contains $Q_{qa}$.

Also $Q_{qc}$ is uniformly effectively closed, as in the [NPA convergence theorem](https://arxiv.org/abs/0803.4290). To recall why, introduce bounded complex moments for all finite words in measurement projections, normalized at the empty word. Require projector, orthogonality, completeness, adjoint and cross-party commutation relations inside all words, the observed moments, and positive semidefiniteness of every finite matrix of moments of $`u^*v`$. These are countably many closed polynomial tests with rational coefficients. Conversely the moments give an inner product after quotienting null vectors. Left multiplication by each projection letter is contractive because its complementary projection has nonnegative squared norm. The resulting projections extend to the completion, satisfy the relations, and reproduce the table on the empty word. Compact projection gives the claim. Finite-outcome commuting POVMs can be made projective by separate local ancillas, as also explained in Section 2.

Let $H=Q_{qc}\cap K^{\mathrm{comp}}$. The test

```math
H\cap\{p:G(p)=1\}=\varnothing
```

is semidecidable by the cover argument. Use the [MIP* = RE halting-game reduction](https://arxiv.org/abs/2001.04383), which computably assigns to a machine $e$ a game $G_e$ with finite-dimensional supremum one if it halts and at most $1/2$ otherwise. Choose a machine $e$ which halts precisely if the displayed emptiness test succeeds for $G_e$. Explicitly, if $s(z,x)$ compiles program $z$ with input $x$ into a blank-input machine, take a program $z$ which on input $x$ runs that test for $G_{s(x,x)}$ and halts only on success. Set $e=s(z,z)$.

Halting would give a perfect point of $Q_{qa}\subseteq H$ by compactness, a contradiction. Thus the machine runs forever, the tensor bound holds, and compactness gives a perfect $p\in H$. For every local table $l$, the mixture $(7p+l)/8$ also belongs to $H$. For the composition condition substitute a fresh shared coin and a shared local strategy at every use. For the commuting condition use a direct sum. Its score is at least $7/8$. Vary $l$ in the relative interior of the local polytope. This gives the asserted open set because the deterministic local tables affinely span the no-signalling space. Indeed in coordinates consisting of the marginals and joint entries for nonreference outcomes, switching one response from the all-reference strategy spans each single coordinate. The mixed difference of switching one response on each side spans each joint coordinate. The uniform table is the average of all deterministic strategies, hence interior, and rational points are dense in this rational affine space. $\square$

**Consequences and limitations.** The tests can include, simultaneously, every finite ordinary information-causality protocol with independent fair database bits, finite boxes and classical messages, testing the sum of the requested-bit mutual informations against the message length. For fixed finite alphabets and deterministic decision trees the relevant probabilities are polynomial and Shannon entropy is computably continuous including at zero. Randomness is handled by density. Soundness here uses [the quantum information-causality theorem](https://arxiv.org/abs/0905.2292). One may include the extension tests below, finite-copy local orthogonality and macroscopic locality as well. This argument does not assert that every commuting box satisfies every such principle.

Thus no *single uniform system* in this class selects $Q_{qa}$ in all scenarios. Closedness already obstructs $`Q_q,Q_s`$ by [Slofstra](https://arxiv.org/abs/1703.08618) and [Coladangelo–Stark](https://arxiv.org/abs/1804.05116). Among the four targets only $Q_{qc}$ survives this obstruction. The result does not force an arbitrary test system to equal it. Uniformity, effectiveness and closedness matter, as does the order of quantifiers. The game depends on the test system. This is an application of the familiar computable outer-approximation obstruction, compare [Wright–Farkas](https://doi.org/10.1103/PhysRevLett.131.220202) for contextuality. The logical step here is to impose the entire chosen system and all the stated compositions **inside** the compact perfect-strategy test.

## 2. Two statistical requirements

Use no-signalling throughout. A flag is a specified event of a local setting. $b$ denotes any event of any single remote setting. Products such as $p(f_i,b)$ denote ordinary joint probabilities, with the settings understood. These requirements concern possible extensions of a table. They do not assume repeatable measurements or a state space.

1. **Ordered testing.** Given a finite ordered list of flags $`f_1,\ldots,f_m`$ on one side, allow a new local setting reporting the first success $h=i$ or no success. Keep all old data. For every remote $b$ require, with $h\le k$ meaning success among the first $k$,

```math
   \left|\sqrt{p(h=i,b)}-\sqrt{p(f_i,b)}\right|
       \le \sqrt{\sum_{j<i}p(f_j,b)},\qquad
   p(h\le k,b)\le 4\sum_{j\le k}p(f_j,b).                       \tag{1}
```

   Allow this on either side and again on extended tables. The same new setting must work for every remote event. The physical content is that checks rarely positive on a remote subensemble need only mildly change a later check on it. For the exact-zero results one needs only the first inequality when the right side is zero. In that case earlier impossible flags leave the later statistics unchanged.
2. **Consistent count fluctuations.** Allow simultaneous real random variables $C_e$ for elementary joint events and their joint and local coarse grainings with $\mathbb E C_e=p(e)$ and $\mathbb E C_e^2=p(e)$. Require additivity under outcome coarse graining, a constant one for the certain event, and $`\mathbb E C_e C_f=0`$ for exclusive events (a shared setting with disjoint outcomes on at least one side). A local event has one variable independent of the other setting. The centered variables then have multinomial count covariances on each test. They may take negative values. This is the second-moment formulation associated with [macroscopic noncontextuality](https://doi.org/10.1103/PhysRevA.91.042114), stronger in its event coverage than ordinary macroscopic locality. Impose it on the extensions too.

For precision one may demand extensions for each finite sequence of such requests, including coarse grainings, with consistent data along that sequence. This is a uniform collection of compact tests. There are finitely many event variables per table and their first and second moments form a bounded positive semidefinite matrix with constant entry one. Such moments suffice for real variables by factoring the centered covariance and using independent random signs. Linear identities with zero mean square hold almost surely.

**Quantum soundness.** Represent the state by a unit vector, purifying if necessary, and make the flag effects into projections. For a binary effect $E$ use the projection with block rows $(E,\sqrt{E(1-E)})$ and $(\sqrt{E(1-E)},1-E)$ on a fresh local two-dimensional ancilla initially in its first basis state. For a whole POVM $(E_a)$ the column $`V=(\sqrt{E_a})_a`$ is an isometry. On the sum of the original space and the output-labelled space the unitary with block rows $`(0,V^*)`$ and $`(V,I-VV^*)`$ takes the first summand to the isometry's image. Pull back the coordinate projections, allocating the extra summand to one outcome. Fresh ancillas and entries drawn from the respective local operator algebras preserve cross-party commutation. This works also for subsequent new POVMs.

For (1) write $P_i$ for the local projections, $R_0=I$, $`R_i=(I-P_i)R_{i-1}`$. The operators $`P_i R_{i-1}`$ and $R_m$ give measurement effects by taking adjoint times operator, summing to $I$ by telescoping. For the vector $v$ obtained by applying the remote effect's square root to the state, put $`d_i=(I-R_i)v`$. Then

```math
d_i=P_iv+(I-P_i)d_{i-1},\qquad
\|d_i\|^2\le\sum_{j\le i}\|P_jv\|^2 .
```

The reverse triangle inequality gives the first bound. For $`w=\|v\|^2-\|R_k v\|^2=\sum_{i\le k}\|P_iR_{i-1}v\|^2`$, use

```math
w\le 2\,\mathrm{Re}\langle v,d_k\rangle
\le 2\sqrt{\sum_{i\le k}\|P_i v\|^2}\sqrt w
```

by telescoping $d_k$ and Cauchy–Schwarz. This is the factor-four [quantum union bound](https://arxiv.org/abs/1410.5688), also see [O'Donnell–Venkateswaran](https://arxiv.org/abs/2103.07827). For count consistency take the real Gram matrix of the state and its event projections. Exclusive events give orthogonal vectors. This yields the required random variables by the covariance construction above. The conclusions extend to limits by compactness.

## 3. A bound that can be tested with errors

Use binary settings $0,1,\ldots,n$ on both sides and flag outcome zero. Let $q_{ij}=p(00\mid i,j)$ and write the setting- $(0,0)$ table in the order $00,01,10,11$ as $(s,u,v,d)$. Call this pair the anchor. Define

```math
T=\sum_{i=1}^n q_{ii},\quad
D=\sum_{1\le i<j\le n}q_{ij},\quad
L_0=\sum_{i=1}^n q_{i0},\quad R_0'=\sum_{j=1}^n q_{0j}.
```

Only one triangular half enters $D$. Write $x_+=\max(x,0)$.

**Theorem 2.** The two statistical requirements imply

```math
\boxed{
(\sqrt T-3\sqrt D)_+^2
\le \frac{u+v}{8}+2(L_0+R_0')+
\sqrt{L_0v}+\sqrt{R_0'u}+\sqrt d .}                           \tag{2}
```

**Proof.** Add an Alice setting testing $1,\ldots,n$ in order with result $h$, then a Bob setting testing $n,\ldots,1$ with result $k$ labelled by the original index. Let $U,V$ denote success on the two new settings. Put $`p_*=p(U,V)`$, $\ell=p(U,B_0)$, $r=p(A_0,V)$, with $`A_i,B_j`$ the original flags. By (1), $\ell\le4L_0$, $r\le4R_0'$. In Euclidean norm, the vector of square roots of $p(h=i,B_i)$ differs from that for $q_{ii}$ by at most $\sqrt D$ by squaring (1) for each $B_i$ and summing. For the second extension, the squared change to the vector for $p(h=i,k=i)$ is at most

```math
\sum_{i<j}p(h=i,B_j)=\sum_j p(h<j,B_j)\le4D .
```

Disjointness of the matched reported pairs now gives $`\sqrt{p_*}\ge(\sqrt T-3\sqrt D)_+`$. With zero leakage the matched entries are preserved exactly.

Use the event letters also for their count variables, with inner product $\mathbb E[XY]$. Let $X,Y,Z,W$ be the four anchor cells in order. They are orthogonal and sum to one. In particular $`\|U\|^2=p(U)`$ and $`\|V\|^2=p(V)`$. Additivity and exclusivity give

```math
\langle U,V\rangle=p_*,\quad
\langle U,X+Z\rangle=\ell,\quad \langle V,X+Y\rangle=r .
```

For instance $`\langle U,Z\rangle=\langle C_{U,B_0},Z\rangle\le\sqrt{\ell v}`$, by splitting $U$ according to Bob's anchor outcome. Similarly $\langle V,Y\rangle\le\sqrt{ru}$. Consequently

```math
\begin{aligned}
0&\le \|U-V-(Y-Z)/2\|^2\\
 &= -2p_*+(u+v)/4+\ell+r+
 \langle U,Z\rangle+\langle V,Y\rangle+\langle U+V,W\rangle .
\end{aligned}
```

The last term is at most $2\sqrt d$. Substitution proves (2). $\square$

**The simplex.** For $t_i\ge0$, prescribe

```math
(s,u,v,d)=(1/3,1/3,1/3,0),\quad q_{ij}=0\ (i\ne j),\quad
q_{ii}=t_i,\qquad p(A_i)=p(B_i)=2t_i\quad(i>0).                \tag{3}
```

Binary no-signalling fixes everything else, since a cell with marginals $a,b$ has entries $(q,a-q,b-q,1-a-b+q)$. Positivity is exactly $t_i\le 1/6$. A local deterministic success on a matched positive label would force both anchor outcomes to be one by the cross zeros, an impossibility. Thus only the origin is local.

On (3), (2) gives $T\le1/12$. Conversely share

```math
|\psi\rangle=(|00\rangle+|01\rangle+|10\rangle)/\sqrt3
```

and use the computational basis at the anchor. Choose a shared label $i$ with probability $12t_i$, with remaining probability choosing none. At a positive setting matching the chosen label use the flag projection onto $(|0\rangle-|1\rangle)/\sqrt2$, and otherwise always answer one. On an active label the marginal flag probability is $1/6$, the joint one $1/12$, and both cross coincidences with the anchor vanish. Hence, on this whole slice,

```math
\boxed{\quad\text{both requirements}\ \Longleftrightarrow
 Q_{qc}\ \Longleftrightarrow\ Q_{qa}\ \Longleftrightarrow
 Q_s\ \Longleftrightarrow\ Q_q\ \Longleftrightarrow
 \sum_i t_i\le1/12 .\quad}                                     \tag{4}
```

In particular only two ordered extensions were needed for exclusion.

## 4. Almost-quantum certificates and the cost of deleting one setting

Recall the bipartite almost-quantum (AQ) criterion of [Navascués et al.](https://arxiv.org/abs/1403.4621). Flag projections on a common space need commute across parties only **on the state**, with the joint probabilities given by their products on that state. This gives count consistency by taking real Gram matrices of event vectors. For exclusive events, commute the common setting's projection to the left on the state. The vectors are then in orthogonal ranges. The same reasoning proves local orthogonality on every finite number of independent copies, since tensor product event vectors are orthogonal when one component has that property. For a pairwise exclusive set the sum of squared norms is at most one by Bessel's inequality, using that the inner product with the unit state is each squared norm.

### A Gram test

On the line $`t_i=t>0`$ in (3) set $T=nt$. Use mutually orthogonal vectors $X,Y,Z$ of squared norm $1/3$, state $\psi=X+Y+Z$, and anchor flag vectors $X+Y,X+Z$. For each positive label introduce three vectors $`U_i,V_i,W_i`$ for the Alice flag, Bob flag and joint flag. Their inner products with columns $X,Y,Z$ are the rows of $tJ$, and the diagonal and off-diagonal label blocks are $tM$ and $tN$ where

```math
J=\begin{pmatrix}0&2&0\\0&0&2\\-1&1&1\end{pmatrix},\qquad
M=\begin{pmatrix}2&1&1\\1&2&1\\1&1&1\end{pmatrix},\qquad
N=\mathrm{diag}(r,r,c).                                       \tag{5}
```

Real $r,c$ are free. For $n\ge2$, positive semidefiniteness is exactly

```math
M-N\succeq0,\qquad M+(n-1)N-3TJJ^{\mathsf T}\succeq0 .           \tag{6}
```

Indeed take the Schur complement of the anchor block and split the label space into constants and their orthogonal complement. For $n=1$ only the second test is used.

**Sufficiency.** Project at the anchor onto the spans of $(X,Y)$ and $(X,Z)$, and elsewhere onto $`(U_i,W_i)`$ and $`(V_i,W_i)`$ respectively. The state projects to the stated flag vectors since the residual is orthogonal to both generators. The Alice projection sends $V_i$ to $W_i$ and every $V_j$ with $j\ne i$ to zero. It annihilates $X+Z$. The opposite relations and both anchor relations hold by (5). Thus the products agree on $\psi$ for every pair, including complements. This constructs the AQ model.

**Necessity.** In any AQ model the three nonzero anchor outcome vectors give $X,Y,Z$. For example $U_i$ lies in the kernel of Bob's anchor flag by the cross zero, so it is orthogonal to $X,Z$. It pairs to $2t$ with $Y$. The vector $W_i$ is orthogonal to both opposite anchor flag vectors, as it lies in both positive-label ranges and the anchor flag vectors are killed by the respective opposite projections. Its pairing with the state is $t$, which determines its row in $J$. For distinct labels $U_i$ is killed by Bob's projection $j$, hence orthogonal to $`V_j,W_j`$, and likewise with the parties exchanged. Within a label the product identities give $M$. Taking real parts and averaging over simultaneous permutations and party exchange therefore gives exactly (5). This proves the criterion including singular cases.

### A separation for every size

**Theorem 3.** For $n\ge2$ take

```math
t=\frac{1}{12n-6},\qquad
r=\frac{1}{(2n-1)(n-1)},\qquad c=\frac{1}{4(n-1)} .              \tag{7}
```

The tables (3) with these parameters are AQ and lie outside $Q_{qc}$. Every proper input restriction is in $Q_q$.

For example, take three settings per party. The marginals and coincidence matrix are

```math
p(A_i)=p(B_i)=(2/3,1/9,1/9)_i,\qquad
(q_{ij})=\mathrm{diag}(1/3,1/18,1/18).
```

Here $T=1/9$ exceeds the quantum maximum by $1/36$. The certificate has $r=1/3,c=1/4$.

To see (6), split the first two coordinates into their difference and normalized sum. For $M-N$ the difference eigenvalue is $1-r$ and the remaining block has diagonals $3-r,1-c$ and off-diagonal $\sqrt2$. Since $r\le1/3$, $c\le1/4$, the determinant is nonnegative. For the other matrix the difference eigenvalue is $1+(n-1)r-12T=0$. The remaining diagonals are $2,5/4-9T$ and the off-diagonal is $\sqrt2(1-6T)$. Since $`1/12<T\le1/9`$, the second diagonal is at least $1/4$ and $(1-6T)^2\le1/4$. This proves feasibility. Exclusion follows from (4).

For deletion of Alice's positive input $i$, spend probability $12t$ per remaining matched label on the active qubit strategies of Section 3, answering one on all inactive positive settings. This leaves $6t$. In that branch use the same anchor distribution classically, answer one at all other positive inputs except Bob's unmatched $i$, and let Bob flag there exactly for anchor cell $10$. This supplies its entire marginal $2t$ with no forbidden coincidence. Exchange the parties for the other deletion.

For deletion of Alice's anchor a local strategy suffices. Reserve mass $1/3$ for Bob answering one at his anchor. Within this mass use $t$ for each of $n$ single matched labels (only those two flags fire) and $t$ for all Alice positive flags alone. This fits since $(n+1)t\le1/3$. In the remaining $2/3$ Bob flags at the anchor, with mass $t$ also firing all Bob positive flags alone. Unspecified positive flags are off. This gives every required entry. Exchange parties for deletion of Bob's anchor. Further restrictions preserve the models. $\square$

**Robustness.** Every table within entrywise distance $\epsilon=1/(40000n^4)$ of (7) fails (2). Indeed $T\ge nt-n\epsilon$, $\sqrt T\le1/2$, $D\le n^2\epsilon$, and $`L_0,R_0'\le n\epsilon`$. The left side is at least $nt-n\epsilon-3n\sqrt\epsilon$ using $(x-y)_+^2\ge x^2-2xy$. The right side is at most $1/12+(4n+1/4)\epsilon+(2\sqrt n+1)\sqrt\epsilon$. The total error is below $`6n\sqrt\epsilon<1/(24n)`$ whereas $`nt-1/12=1/[12(2n-1)]`$. Mixing in uniform white noise with weight $\epsilon$ gives full support and preserves AQ and all the quantum restrictions by convexity. For $n=2$ one can use weight $1/10000$ directly. Then $\sqrt T\ge1/3$, $\sqrt D=1/200$, $`L_0=R_0'=1/20000`$, $d=1/40000$, $u=v\le1/3$. The lower bound $(1/3-3/200)^2$ exceeds the upper bound $1/12+1/5000+2/240+1/200$.

### Exact boundaries on the line

For clarity, (6) reduces to just one scalar evaluation. Let $n\ge2$, $b=n-1$, $A=3n-12T$, $E=n-9T$. For a valid table with $`t>0`$, AQ requires $`E>0`$ and $`A>2`$. When these hold set

```math
h_*=\min\left\{\sqrt{2A/E},(A-2)/b\right\}.
```

Then AQ holds exactly when

```math
(A-bh_*)(E-2b/h_*)\ge2(1-6T)^2 .                               \tag{8}
```

In fact set $h=3-r$. The first test in (6) requires $h\ge2$ and $c\le1-2/h$, so choose the largest $c$. The second requires $A-bh\ge2$ and the determinant inequality (8) with $h$ in place of $`h_*`$. This forces $`E>0`$. The product is maximized on $`0<h\le(A-2)/b`$ at $`h_*`$ by differentiation. If this interval ends below 2 the first test would fail. To see the formula cannot spuriously accept then, $`A-2<2b`$ would mean $`12T>n`$, while $`E-2b/h\le1-9T<0`$ for $n\ge2$ and $h\le2$. Also $`\sqrt{2A/E}>2`$ since $`A>2E`$. For $n=1$ the difference eigenvalue in the second test of (6) gives $t\le1/12$, already attained.

The largest **per-label** $t$ feasible for all $n$ in AQ is

```math
t_\infty=(21-5\sqrt{17})/24 .
```

Divide the second matrix in (6) by $n$ and take a subsequential limit using bounded $r,c$ (Cauchy–Schwarz). The limiting tests are $M-N\succeq0$, $N-3tJJ^{\mathsf T}\succeq0$. Conversely their sum with the latter multiplied by $n$ gives the finite constant-mode matrix. As above take $h=3-r$, $c=1-2/h$. The determinant condition is

```math
(3-12t-h)(1-9t-2/h)\ge72t^2,\qquad 3-12t-h\ge0 .
```

The second factor must be positive for $`t>0`$. Maximizing as above gives $\sqrt{(3-12t)(1-9t)}\ge\sqrt2(1+6t)$, or $1-63t+36t^2\ge0$. The smaller root is $t_\infty$, and there $h=\sqrt{2(3-12t)/(1-9t)}$ is feasible, since $`h>2`$ and $`(3-12t)(1-9t)>2`$. The origin and convex mixing cover all smaller rates. In contrast (4) gives a per-label quantum threshold $1/(12n)$.

For **macroscopic locality** use the [Navascués–Wunderlich](https://arxiv.org/abs/0907.0372) first-level criterion, which retains the state and the two parties' local flag vectors, with known norms, means and cross inner products. The exact bound is

```math
t\le \frac{1}{3(2+x_n)^2},\qquad
x_n=\frac{-2}{n+1+\sqrt{n(n+3)}} .                             \tag{9}
```

Indeed the two anchor flag vectors $`A_0,B_0`$ and state generate orthogonal $`X=A_0+B_0-\psi`$, $Y=\psi-B_0$, $Z=\psi-A_0$ of squared norm $1/3$. Symmetrize as before. Now the rows giving the anchor pairings divided by $t$ are $(x,2,-x)$ and $(x,-x,2)$ by the means and cross zeros. Within a positive label the block divided by $t$ has diagonals 2 and off-diagonal 1. Between distinct positive labels it is $rI$. The difference-of-labels condition is $r\le1$ so take $r=1$, also harmless for $n=1$. The constant-label Schur complement on the sum and difference of the two parties yields

```math
3T(3x^2-4x+4)\le n+2,\qquad 3T(2+x)^2\le n .
```

At $`x_n\in[-1/2,0)`$ both upper bounds agree by $`(n-1)x_n^2-4(n+1)x_n-4=0`$. A smaller $x$ worsens the first bound and a larger $x$ worsens the second. This proves (9), with limit $1/12$. All expressions are for the line (3), with no optimization over other marginals.

## 5. Exact projection with arbitrary anchor probabilities

We now drop the specified marginals of all positive settings. Keep the full anchor $(s,u,v,d)$, the individual diagonal entries $`t_i=q_{ii}`$ for $`i>0`$, and the zeros $`D=L_0=R_0'=0`$. All other entries are free. Theorem 4 describes the projection onto these data. Its necessity uses the quantum model beyond the two statistical requirements.

For $0\le c\le1$ and positive $s,u,v$, put

```math
z_c=\min(s,\sqrt{uv/c}),\qquad
g_c(s,u,v)=\frac{z_cuv}{uv+z_c(u+v)+c z_c^2} ,                 \tag{10}
```

where $z_0=s$. Set $g_c=0$ if $suv=0$. Define

```math
B(s,u,v,d)=\inf_{0\le c<1}
      \left\{\frac{d}{1-c}+g_c(s,u,v)\right\}.                \tag{11}
```

**Theorem 4.** For a probability vector $(s,u,v,d)$ and nonnegative $t_i$, the specified data admit a commuting realization if and only if $T\le B$. When they do, a finite tensor realization exists even with **all** off-diagonal coincidences zero. In particular for $d=0$ the upper bound is exactly $g_1$. For $s=u=v=1/3$ this gives $1/12$.

**Reduction to two settings.** The ordered tests in Section 3 turn any quantum realization into a two-setting one with the same anchor, zero cross coincidences, and positive-setting coincidence at least $T$. Conversely any two-setting realization with coincidence $`p\ge T>0`$ can be used at a shared randomly chosen label $i$ with probability $t_i/p$, answering one at all inactive positive settings. The anchor is never changed. If $T=0$, a classical anchor with all positive flags off suffices. Thus it suffices to maximize a single coincidence $p$.

**Why two qubits suffice as mixture components, including for commuting models.** Here are details to avoid a finite-dimension assumption in this reduction. Use the compact convex space of all normalized moment assignments of Section 1 for the four flag projections, imposing the two cross zeros. For any linear functional on the observed data, maximize it, then maximize each real and imaginary word coordinate in turn over the preceding maximizers. Nested compactness leaves a single assignment, extreme because these are successive faces. Its cyclic moment realization has only scalar central effects in the algebra generated by the four projections. Indeed a central positive contraction $H$ of mean $a\in(0,1)$ splits the assignment into the two normalized moment assignments weighted by $H$ and $I-H$. Both preserve the zeros by positivity. Extremality forces equality, so $\langle w\psi,(H-a)\psi\rangle=0$ for every word $w$, hence $H=aI$ by cyclicity and centrality. Means zero and one give the same conclusion directly.

For a local pair $P,C$, the positive contraction $(P+C-I)^2$ commutes with both and with the other party, so equals $\alpha I$. Relative to the range and kernel of $P$, the diagonal blocks of $C$ are $\alpha I,(1-\alpha)I$. Its off-diagonal block times its adjoint in either order is $\alpha(1-\alpha)I$ by idempotence. For $`0<\alpha<1`$ this identifies the two subspaces by a unitary, giving ordinary two-dimensional matrices tensored with an identity. Every opposite operator then acts only on the multiplicity space, since it commutes with $P,C$. At either endpoint $C=P$ or $I-P$, and $P$ is itself central and scalar. Repeat for the opposite party. Tracing out multiplicity and resolving the finite density matrix into pure states gives a mixture of qubit or deterministic strategies, all preserving the zeros. A deterministic local pair can be embedded on an occupied basis vector with rank-one projections giving the prescribed answers. The convex hull of the pure two-qubit data with the zeros is compact (finite-dimensional convex hull of a compact set). Since every linear maximum is attained therein, separation proves the claim for all the observed data.

**A single component.** Use anchor bases so the state has coefficient matrix

```math
\begin{pmatrix}\sqrt s&\sqrt u\\\sqrt v&e^{i\theta}\sqrt d\end{pmatrix}
```

after local phase choices. For $`suv>0`$, the positive-setting flag vectors must be perpendicular respectively to the first column and first row by the two zeros. The maximal squared amplitude, at $\theta=\pi$, is

```math
f(s,u,v,d)=\frac{(s\sqrt d+\sqrt{suv})^2}{(s+u)(s+v)}.          \tag{12}
```

When $suv=0$ the joint success projection kills the state contributions from the first row and first column separately, and therefore their union as well. Indeed if $s=0$ these contributions are disjoint, and if $u$ or $v$ vanishes one of the contributions is just the common cell. Hence $p\le d$.

Fix $`c<1`$, $\lambda=1/(1-c)$. Maximizing $f-\lambda d$ over $d\ge0$ for fixed unnormalized $s,u,v$ is completing a square in $\sqrt d$. The maximum and maximizing $d$ are

```math
h_c=\frac{suv}{uv+s(u+v)+c s^2},\qquad
d_c(s)=\frac{(1-c)^2s h_c^2}{uv}.                             \tag{13}
```

As a function of $s$, $h_c$ increases until $s=\sqrt{uv/c}$ and then decreases (it increases throughout for $c=0$), so $g_c$ is its maximum over a first argument at most $s$.

**Concavity needed for mixtures.** We give the details because simply evaluating the pure-state formula at averaged data need not give a valid bound. For $s=1$ let $x=u,y=v$, $p_0=xy$, $m=x+y$, $A=c(m+c)$ and $F=xy+x+y+c$. In the region $p_0\ge c$, $g_c(1,x,y)=xy/F$. The Hessian times $F^3$ has diagonal entries $-2y(y+c)(y+1)$ and $-2x(x+c)(x+1)$ and off-diagonal $(2-c)p_0+A$. Its determinant is

```math
4p_0(p_0+A)(p_0+m)+4cp_0^2-(A-cp_0)^2 .
```

If $A\ge cp_0$, then $`A-cp_0\le cm\le p_0m`$ and also $A-cp_0\le A$. Otherwise its square is at most $c^2p_0^2$. This proves negative semidefiniteness. For $`xy<c`$ the clamped formula is

```math
g_c(1,x,y)=\frac{xy}{x+y+2\sqrt{cxy}}.
```

This is concave by homogeneity and the nonpositive second derivative of $x/(x+1+2\sqrt{cx})$. Indeed the first derivative is $(1+\sqrt{cx})/(x+1+2\sqrt{cx})^2$ and the numerator of the second derivative after multiplication by the cubed denominator is $-2-c-\tfrac32\sqrt{cx}-\tfrac32\sqrt{c/x}$. The gradients of the two pieces agree at the join since the maximizing first argument there is stationary. Along each line segment the two pieces therefore give concavity across the join. Taking the perspective $s g_c(1,u/s,v/s)$ gives joint concavity. The extension by zero is continuous since $g_c\le\min(s,u,v)$. Thus (13) gives $p\le\lambda d+g_c$ after mixing. This proves necessity in (11).

**Attainment.** If $suv=0$, use the classical anchor table with both positive flags firing only on cell $11$, for success $d$. Otherwise use (13) on the mass $`(z_c,u,v,d_c(z_c))`$, with $h_c$ evaluated at $z_c$. The continuous function $`c\mapsto d_c(z_c)`$ extends from $`d_0(s)>0`$ to zero at $c=1$. If $`0<d<d_0(s)`$ choose $c$ by the intermediate value theorem so it equals $d$. The optimal qubit component (12) on that mass plus a classical inactive $00$ component of mass $s-z_c$ attains the bound for this $c$. Here a component on a subnormalized mass is normalized and chosen with probability its total mass. For $d=0$ use $c=1$ by continuity, where (12) equals $h_1$. For $d\ge d_0(s)$ use $c=0$ and put the excess $d-d_0(s)$ into a classical $11$ component with both flags firing. Each construction reaches the corresponding upper bound, hence the infimum. Reduction and random label choice finish the proof. $\square$

**Full-table corollary.** Take $d=0$, $`suv>0`$, $z=\min(s,\sqrt{uv})$, all off-diagonal coincidences zero, and prescribe the additional marginals

```math
p(A_i)=(1+u/z)t_i,\qquad p(B_i)=(1+v/z)t_i\qquad (i>0).
```

Then $T\le g_1(s,u,v)$ is still necessary and sufficient. Indeed the optimal qubit component on masses $(z,u,v,0)$ gives unnormalized marginals $uv/(z+v)$ and $uv/(z+u)$ by projecting its second column and second row, respectively. Dividing by the success $`zuv/[(z+u)(z+v)]`$ gives the two prescribed ratios. The unused $00$ mass is inactive. For $s\ge u=v$ the boundary is $T=u/4$, so (2) already gives this whole subfamily from the two statistical requirements.

As an example with $`d>0`$, use masses $(3,1,1,1/8)$ before normalization. At $c=1/4$, $z_c=2$, $h_c(2,1,1)=1/3$ and $d_c(2)=1/8$. The attaining success is $1/2$ before normalization, giving the exact projected bound $4/41$.

## 6. A complementary full-table criterion

There is a simple additional region on the equality face where the test needs no anchor of Hardy type. Index **all** settings by $i$ and assume $q_{ij}=0$ whenever $i\ne j$. Let $`s_i=q_{ii}`$, $`a_i=p(A_i)-s_i`$, $`b_i=p(B_i)-s_i`$, and $`S=\sum_i s_i`$. For any distinct $i,j$, (1) alone implies

```math
S+a_i+b_j\le1 .                                               \tag{14}
```

Test all Alice flags except $j$, with $i$ first. The first hit has probability $p(A_i)$, and each other tested $k$ has hit probability at least $s_k$ by conditioning on $B_k$. No hit can occur with $B_j$. Adding these disjoint masses proves (14).

If $`\max a_i,\max b_j`$ can be attained at distinct indices, **quantum membership equals locality** and is exactly $`S+\max a_i+\max b_j\le1`$. For sufficiency spend $s_i$ per single matched label. Spend $\max a_i$ on Alice-only flags with conditional probabilities $`a_i/\max a_i`$ and $\max b_i$ on Bob-only flags analogously, skipping zero masses. Leave the rest inactive. Necessity is (14). The exceptional case of a common unique maximizer is material, as (3) demonstrates. For the symmetric Gazi table $s_i=1/17$, $`a_i=b_i=2/17`$, this argument reproduces the known 13/14 threshold.

## 7. Scope, sources and checks

* The [live problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-345) labels the question disputed. [Popescu–Rohrlich](https://doi.org/10.1007/BF02058098) motivate the gap beyond no-signalling. [Bub](https://arxiv.org/abs/1208.3744) discusses information causality and the Tsirelson bound. [Sainz et al.](https://doi.org/10.1103/PhysRevLett.120.200402) address unrestricted measurements in a probabilistic theory, and [Gonda et al.](https://arxiv.org/abs/1712.01225) address Specker's principle. [Cabello's plenitude proposal](https://arxiv.org/abs/2611.21448) invokes a theory of ideal observables and claims the commuting set. Here (1) is an explicit extension assumption on probabilities, stronger than ordinary classical wiring. No derivation of it from space-like separation, or of the universal sufficiency of the two requirements, is claimed.
* [Local orthogonality](https://arxiv.org/abs/1210.3018), [macroscopic locality](https://arxiv.org/abs/0907.0372), and their compatibility with [AQ](https://arxiv.org/abs/1403.4621) predate this work. The original numerical evidence for IC on AQ is superseded by [Das Bhowmik–Banik](https://arxiv.org/abs/2610.41444). [Chaturvedi–Pawłowski](https://arxiv.org/abs/2611.21371) obtain violations at every fixed NPA level, including positive tables with all restrictions of any preassigned bounded size local as the scenario grows. Section 4 instead tests deletion of even a single input, allowing the subtable to be quantum and nonlocal. It makes no claim about IC on those particular examples.
* Sequential triangular zero arguments go back at least to [Klauck–de Wolf](https://arxiv.org/abs/1204.4619). [Gazi et al.](https://arxiv.org/abs/2610.41448) solve the unrestricted binary equality-rate optimization in AQ and give the commuting sum bound and a local threshold. See also Eq. (S44) of [Chaturvedi–Pawłowski](https://arxiv.org/abs/2611.21371). The symmetric 13/14 quantum threshold is already in [Sparks's public research note, consolidated 19 December 2026](https://github.com/zpsparks2026/falsifai-quantum-correlations/blob/18d5ac8cd5a56f6e712b7160f1b04cc8b7e1ef5f/harmonic-mean-bounds/fixed-box-threshold/CONSOLIDATED.md), a non-journal source. Its harmonic-mean inequality and noise certificates concern different statistics. Section 6 is included for the asymmetric criterion and the short operational proof.
* The two-setting reduction connects to [device-independent Hardy bounds](https://arxiv.org/abs/1205.3280), [Cabello's two-zero test](https://arxiv.org/abs/2103.09919) and [quantum correlations on no-signalling boundaries](https://arxiv.org/abs/2207.13850). [Rai et al.](https://arxiv.org/abs/1812.06057) already report an AQ advantage in the ordinary Hardy optimization. Here the anchor probabilities are fixed, and (10)–(13) account for mixtures. The many-setting projection, full simplex, ordered extension test, and deletion construction are the specific results offered for comparison. No priority claim is needed for the standard ingredients.

The accompanying Python verifier uses exact fractions and integer square-root enclosures. It reconstructs the full Gram matrices and checks the action of both parties' projections, event orthogonality, the qubit and deletion strategies, noise bounds, and selected algebraic identities. It includes deliberate failures. It checks finite instances and algebra, leaving the all-size proofs, compactness arguments and cited external theorems to the text.
