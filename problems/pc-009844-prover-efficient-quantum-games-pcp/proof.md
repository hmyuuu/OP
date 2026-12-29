# How many bits does a distributed quantum witness test need?

**Partial Result for PC-9844 (PC-009844)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Consider replacing the long answers in a two-basis witness test by short simultaneous messages from holders of shares of a quantum code. We prove lower bounds uniform over **all joint binary stabilizer encodings** correcting the loss of any one player, for every fixed number of players. The encoding can depend on the test. Even with any number of copies, arbitrary local measurements across all copies, unlimited independent entanglement and unrestricted classical questions, a cubic parity requires linearly many answer bits. A conjunction of disjoint four-bit clauses requires at least a square-root number of bits, even if the only defect tested is a single violation. In both cases a test of the **combined score** can be required to work just at scores 1 and 1/2. The barriers persist in explicit families of constant-gap QMA-complete witness problems, with a qualification about padding given below.

We also give a sound one-round game for all of QMA with logarithmic questions and only two long-answer question types per player. In this game the lower bounds rule out preserving even the two acceptance thresholds on all encoded proofs, including defective ones on a yes instance. The original conjecture permits choosing a single suitable proof.

The proof finds three coalitions with enough logical Pauli translations, even when the code does not split into blocks. A signed counting argument for three-party unique disjointness handles unrestricted prior entanglement. Conversely, three players can evaluate entire systems of quadratic equations in either basis to constant error using constant answers and logarithmic questions. This last statement concerns honest measurement of an encoded input. Enforcing that measurement against cheating players is a separate problem.

## 1. Statement and scope

Write $Z$ for the computational basis, $X$ for the Hadamard basis and $|x\rangle_W$ for a basis vector. A two-basis test chooses $W$ uniformly, measures in that basis and checks a Boolean condition on the outcome. Write $P_W$ for its branch acceptance projection and $E=(P_Z+P_X)/2$. Its score on $\rho$ is $\operatorname{Tr}(E\rho)$.

### The distributed task

* A fixed Clifford encoding isometry $V$ takes all the logical qubits together to any number of physical qubits divided among $k$ players. Equivalently it appends pure stabilizer ancillas and applies a Clifford circuit. Any one player's entire register is correctable as an erasure. The grouping, circuit and ancilla size are unrestricted. The logical frame is part of the specification. Arbitrary non-Clifford changes of the logical frame are outside the theorem.
* For an unknown logical input the players receive $r\ge1$ copies of its encoding under **the same** $V$. They may also share any independent finite-dimensional state. They can apply arbitrary local channels and joint measurements within their own laboratories. They send simultaneous classical answers to an input-independent randomized referee, who can ask arbitrary correlated questions and evaluate any randomized predicate. The instance is public. The state is hidden from the referee. After the encoding there is no joint preprocessing of the shares. All probabilities include the referee's randomness.
* Let $B$ be the largest base-two logarithm of the joint answer alphabet size over referee tapes. Fixed-length replies of total length $b$ give $B\le b$. For separately delimited variable-length replies of maximum lengths $b_i$, we have $B\le\sum_i(b_i+1)$.
* Fix a gap $0<\delta\le1$. A separator accepts every specified perfect input with probability at least $a$ and every specified defective input with probability at most $a-\delta$, for some common $a$. No monotonicity elsewhere is assumed. A score estimator with output in $[0,1]$ and additive error $\epsilon<1/4$ in expectation gives such a separator for scores 1 and 1/2, with $\delta=1/2-2\epsilon$, by accepting with the output probability.

This is a restriction on the standard strategy of first encoding a witness and then evaluating an energy test. The card asks for existential honest strategies on yes instances and soundness on **no instances**. It permits a different witness, different preprocessing and a different verification predicate. The same-instance guarantees here are strictly additional requirements on a proposed conversion.

### The two hard tests

Use $N=3n$ data qubits grouped in triples, and write
$$
 g_j(x)=x_{3j-2}x_{3j-1}x_{3j},\qquad G(x)=\bigoplus_{j=1}^n g_j(x).
$$
Each test has two control registers, one per basis. In branch $W$, measure data and the $W$-control in basis $W$, ignoring the other control.

| Test | Bits in each control | Accept when |
|---|---:|---|
| P | 1 | $f_W G(x)=0$ |
| D | $n$ | $f_{W,j}g_j(x)=0$ for every $j$ |

Thus D is an AND of disjoint width-four NAND clauses in each branch. The controls are logical qubits of the input, never revealed separately. Call a pure input perfect if both branches accept surely. A specified defect means one branch accepts surely and the other rejects surely, in D with exactly one violated clause. These are eigenstates of $E$ of eigenvalues 1 and 1/2.

**Theorem 1.** For every fixed $k$ and $\delta>0$, every separator in this model has
$$
 B=\Omega_{k,\delta}(N)\quad\text{for P},\qquad
 B=\Omega_{k,\delta}(\sqrt N)\quad\text{for D}.
$$
It suffices to impose the promise on product inputs consisting of a data basis vector in one of the two bases, a computational basis vector in the $Z$-control and a Hadamard basis vector in the $X$-control. The theorem still holds if the encoding jointly includes $b\le N\cdot128^{-k}$ further logical qubits in any fixed pure state, even one entangled internally.

**Theorem 2 (degree boundary).**

1. Remove the controls from P and just check $G=0$ in a requested basis. For every encoding, in at least one of the two bases, the absolute correlation of the acceptance probability with $(-1)^G$ on **uniform** basis labels is at most $2^{B-N\cdot128^{2-k}/160}$. Even estimating the average of the two unlabelled branches on all inputs to constant error below $1/4$ requires $\Omega_k(N)$ bits.
2. When the shares partition into three correctable coalitions, the raw conjunction $g_j=0$ for all $j$ needs $\Omega_\delta(\sqrt N)$ bits in either requested basis, even with a promise of at most one violation. This includes all three-player encodings in the model.
3. There is a three-player erasure-correcting Clifford encoding on which **any** polynomial-size list of Boolean quadratic equations in the measured bits can be checked with one-sided error at most $1/3$ using $O(\log N)$ question bits and three answer bits per player. The list and basis are publicly specified by the branch and instance. This works on arbitrary quantum inputs, with polynomial-time honest players. Thus the maximum degree for which all single polynomial equations in both bases admit constant answers in this model is exactly two.

**Theorem 3.** There are two families of QMA-complete two-basis witness tests with yes score 1 and no score at most $9/16$. For every fixed $k$ and every sufficiently large yes instance, separating perfect from specified half-score proofs for the very same test needs respectively linear and square-root total answer length in the logical proof size, under the hypotheses of Theorem 1. The construction appends a satisfiable factor. The hardness of deciding the instance and the communication cost of testing all the witnesses come from different factors.

Section 8 gives the long-answer game. Corollary 5 in §9 applies these bounds directly to compressing its reference strategy.

The proposed contributions are the three-coalition rank argument, its application to a fixed cubic on disjoint triples, and the selection of a linear number of independent disjointness coordinates in a joint encoding. The proof of the disjointness estimate uses the directional-derivative approximation theorem from [Communication Lower Bounds Using Directional Derivatives, Theorem 3.13](https://web.cs.ucla.edu/~sherstov/pdf/directional.pdf). We give the entangled correlation bound explicitly. No assumption about a general comparison between classical and quantum multiparty discrepancy is needed.

## 2. From a quantum code to three missing rows

All linear spaces in the code argument are binary. Ignore scalar phases of Pauli operators. The logical Pauli space is a symplectic space with vectors $(u,v)$ acting as $X^u Z^v$. The label translation in the $Z$ basis is $u$, and in the $X$ basis it is $v$. Phases cancel in density matrices.

First pin the two controls to label zero in their own bases. This gives a stabilizer encoding of the data and any $b$ extra qubits. Erasure correction is inherited by a subcode. Changing the pinned labels later just conjugates by a physical Pauli, because the original encoding is Clifford. This leaves all available translations on the subcode unchanged up to phase. In particular we can choose the control labels **after** finding the coalitions.

For a set of players $T$ let $L_T$ denote the logical Pauli subspace admitting representatives on $T$ in this subcode. Then
$$
 L_{T^c}=L_T^\perp . \tag{1}
$$
Indeed, let $K$ be the stabilizer subspace in physical Pauli space, $F_T$ the coordinate space on $T$. Logical space is $K^\perp/K$, and $L_T$ is the image of $K^\perp\cap F_T$. A logical representative orthogonal to this intersection belongs to $K+F_{T^c}$ by the double-complement identity. Removing its stabilizer summand leaves a representative in $K^\perp\cap F_{T^c}$. The reverse inclusion follows from disjoint support. Each singleton has $L_T=0$, since every operator on a correctable erasure compresses to a scalar on the code. For the latter fact, the erased system has the same marginal for all encoded pure states, as follows by applying a recovery isometry to the remaining system and using linearity on superpositions. Polarization now gives the scalar assertion. Equation (1) is the stabilizer cleaning identity, related to [Framework for classifying logical operators in stabilizer codes, Theorem 1](https://arxiv.org/pdf/1002.0085).

Set $R_T=L_T\cap\{\text{identity on the extra qubits}\}$, identified with a subspace of the $2N$-dimensional data space. By (1),
$$
 \operatorname{codim} R_{T^c}\le\dim L_T\le\dim R_T+2b .
$$
Choose an inclusion-minimal set $S$ satisfying
$$
 \dim R_S\ge D,\qquad D=N\cdot128^{|S|-k}.
$$
The right-hand side varies with the candidate set. From now on $D$ in formulas denotes this dimension threshold, while test D refers to the clause test. The full set qualifies. Since singletons and the empty set fail, split $S=A\sqcup B_0$ into nonempty proper subsets. Put $C=S^c$, allowing a dummy third party if necessary. In one basis $W$, the projection of $R_S$ onto label shifts has dimension at least $D/2$, since the two coordinate projections together are injective. Write $U_1,U_2,U_3$ for the shifts in this basis available off $A,B_0,C$, respectively, with identity on the extra qubits. Then
$$
 \operatorname{codim} U_1,\operatorname{codim} U_2
 <D/128+2b\le D/64,\qquad \dim U_3\ge D/2,\qquad
 D\ge N\cdot128^{2-k}. \tag{2}
$$
Projection cannot increase codimension. The extra qubits may now be set to any fixed state.

**Simulation principle.** Suppose the desired data label is
$$
 x=x_*+u_1(s_1)+u_2(s_2)+u_3(s_3),\qquad u_i(s_i)\in U_i. \tag{3}
$$
Here $x_*$ and the control labels are fixed or given by public randomness independent of the rows $s_i$. Give coalition $i$ all rows except $s_i$, the number-on-the-forehead model. Before receiving the rows the three coalitions can share the encoded starting state on $x_*$, the controls and the extra state, in as many copies as required, together with the ancillary entanglement. For each $i$ the other two coalitions can locally apply their factors of a representative off $i$ for $u_i(s_i)$. A predetermined order suffices. The product realizes (3) up to phase. The representatives work on the pinned subcode and preserve it. This argument works even though the subcode representatives need only act correctly there.

Now fix a referee tape and an answer tuple. Its probability is of the form
$$
 p(s_1,s_2,s_3)=\langle\psi|M_1(s_2,s_3)M_2(s_1,s_3)M_3(s_1,s_2)|\psi\rangle . \tag{4}
$$
The initial state may be purified. Each $M_i$ is a contraction on a separate tensor factor, obtained by pulling back the local measurement through the row-dependent operations. Fixing the questions is legitimate because the tape is independent of the hidden label. An acceptance probability is an average over tapes of sums of at most $2^B$ such terms with weights in $[0,1]$. Thus an absolute signed-correlation bound for (4) loses at most $2^B$ for the protocol.

We repeatedly use the following operator Cauchy–Schwarz step. To remove party $i$, condition on all rows except its missing row. Pull its contraction to the bra and bound by the norm of the conditional mean of the remaining signed product applied to $\psi$. Jensen bounds the square of the original absolute expectation by the mean squared norm. Expand the square by drawing two conditionally independent copies of the missing row. The sign becomes their product. Regroup the remaining operators by party, with the first copy adjointed and multiplied by the second. Their norms stay at most one and each still misses its own row. This uses commutation only between distinct parties. The argument also works for correlated rows and for products of independent blocks.

## 3. Cubic parity without a change of coordinates

Take the active control equal to 1 and the opposite control zero for P. For the uncontrolled test omit both. In (3) let $x_*$ be public uniform and let the three rows independently be uniform shifts from $U_i$. The resulting $x$ is uniform. For fixed $x_*$, apply the operator step three times with sign $(-1)^{G(x)}$. After the third squaring there are no operators left. The exponent is the sum over the eight corners with each shift taking one of two independent values. All monomials of degree below three disappear. For a single triple, precisely the six assignments of the three differences to the three factors survive. Thus the eighth power of the absolute correlation is bounded by
$$
 \mathbb{E}_{a\in U_1,b'\in U_2,c\in U_3}
 (-1)^{\sum_j\det(a_j,b'_j,c_j)}. \tag{5}
$$
The subscript $j$ denotes a three-bit block. Differences of independent uniform elements are uniform. The determinant has all positive signs in characteristic two.

Fix $c$ and let $w(c)$ count its nonzero blocks. The bilinear form in $a,b'$ has rank $2w(c)$ on the full spaces. A nonzero block has radical the line spanned by its third vector. Restriction to $U_1,U_2$ costs at most the sum of their codimensions by row and column deletion in adapted bases. The average of the bilinear character is $2^{-\mathrm{rank}}$, by first averaging over the second variable to test membership in the left radical.

Among $\dim U_3$ independent coordinate functionals choose one from each represented block. There are at least $D/6$ such blocks, and the chosen bits are independent fair coins on uniform $c$. Consequently (5) is at most
$$
 2^{D/32}\mathbb{E}\,4^{-w(c)}
 \le 2^{D/32}(5/8)^{D/6}\le 2^{-D/20}.
$$
Here $(5/8)^2<1/2$ and $1/12-1/32>1/20$. The bound is independent of the starting label. Averaging over that label and summing transcripts gives
$$
 \left|\mathbb{E}_x (-1)^{G(x)}p_{\mathrm{acc}}(x)\right|
 \le 2^{B-D/160}. \tag{6}
$$
For a separator, the left side is at least $\delta/2$, since the sign has expectation $(3/4)^n\ge0$ and the plus class has mass at least $1/2$. This proves the explicit bound $B\ge D/160-\log_2(2/\delta)$. For the raw average score, a $W$-label input has uniform outcomes in the opposite basis, independent of the label. The scores of the two sign classes differ by $1/2$. This proves Theorem 2(1) as well.

## 4. A three-party bound for a single intersection

For three binary rows of length $t$ consider the promise that there are zero or one columns $111$. If the mean acceptance for every zero case exceeds that for every one case by at least $\delta>0$, a protocol of the form (4) summed over answers needs
$$
 B=\Omega_\delta(\sqrt t). \tag{7}
$$
We prove this with unrestricted shared entanglement. The classical directional-derivative method and the permutation gadget are from [Communication Lower Bounds Using Directional Derivatives, §§3–5](https://web.cs.ucla.edu/~sherstov/pdf/directional.pdf). The issue here is bounding signed products of **operator** responses. We give a two-step resampling and counting proof specific to three parties. It does not require a multiparty Grothendieck inequality.

### 4.1 A signed permutation experiment

Use an integer $m$ and $L=7m+4$ columns. For $h=0,1$, form a table with counts
$$
 n_{abc}(h)=m\, [abc\ne111]+[a\oplus b\oplus c=h]. \tag{8}
$$
In the first bracket $abc$ denotes the word. Permute the columns uniformly, obtaining rows $x,y,z$. Write $\pi_h$ for this law. There are exactly $h$ intersections. In the balanced mixture, write $\sigma=(-1)^h$. The two-coordinate counts are independent of $h$. The number of columns at a fixed pair $ab$ is $d_{ab}=2m+1$ except $d_{11}=m+1$.

Draw $x,y$ from this marginal. Draw $z_0,z_1$ independently conditional on $x,y$ from the mixture. Call the resulting law $Q$ on $(x,y,z_0,z_1)$. Then keep $x,z_0,z_1$ and draw $y_0,y_1$ independently from the conditional $Q$-law. Call the final law $R$. Each of the two four-row projections has law $Q$. Define
$$
 h_{ij}=\#111(x,y_i,z_j),\quad
 s=(-1)^{h_{00}+h_{01}+h_{10}+h_{11}},\quad
 v=(y_0,y_1,z_0,z_1),\quad
 \eta_m=\sum_v\left|\sum_x R(x,v)s(x,v)\right|.
$$
The operator step first eliminates the party missing $z$, then the one missing $y$. The last contraction depends only on $v$. For $q$ independent tables the conditional resamplings factor, as does the signed measure remaining after summing $x$. Hence for any single contraction response (4), even across all $q$ tables,
$$
 \left|\mathbb{E}\,p\prod_{\nu=1}^q \sigma_\nu\right|\le \eta_m^{q/4}. \tag{9}
$$
In particular the measurements need not factor over tables.

### 4.2 Cancellation in a five-row histogram

We show $\eta_m\to0$ and give a deliberately loose explicit bound. Index a cell of the five-row histogram by $(a,b,e,c,d)$ in order $x,y_0,y_1,z_0,z_1$, with count $H_{abecd}$. Let $J_{abcd}$ count the four-row projection dropping $y_1$. Define nominal counts
$$
 j_{abcd}=\begin{cases}
 m/2 & (a,b)\ne(1,1),\\
 m[c=d=0] & (a,b)=(1,1),
 \end{cases}
 \qquad
 \ell_{abecd}=\frac{j_{abcd}\,j_{aecd}}{\sum_{b'}j_{ab'cd}} . \tag{10}
$$
Each denominator is at least $m/2$. Put $u=m^{3/4}$. For $m\ge2^{40}$, except for probability at most $512m^{-1/2}$, we have
$$
 |H_{abecd}-\ell_{abecd}|\le 10u\ \text{for all cells},
 \qquad H_{11010}=h_{00}. \tag{11}
$$

Here are the details. Conditional on $x,y$ and the two bits $h$ for the two $z$'s, positions of their ones in each pair class are independent uniform subsets of the prescribed sizes. Each four-row count is hypergeometric, with mean $n_{abc}(h_0)n_{abd}(h_1)/d_{ab}$ and variance at most $3m$. The mean is within 2 of (10), including class 11 where each row has at most one exceptional one. A union bound and Chebyshev give deviations at most $2u$ for both four-row tables except with probability at most $96m/u^2$. For fixed $x,z_0,z_1$, conditional on their respective four-row counts, the two $y$'s independently assign their ones uniformly in each $(a,c,d)$ class. This follows from invariance under permutations within each class. Thus each five-row count is again hypergeometric, with variance at most $8m$, and mean $AB/C'$ for the corresponding two counts and their common class total. If their nominal values are $A_0,B_0,C_0$, then
$$
 |AB/C'-A_0B_0/C_0|
 \le |A-A_0|+|B-B_0|+|C'-C_0|\le 8u.
$$
This follows by first changing $A$, then using $A_0/C_0,B/C'\le1$. All the class totals are positive on the stated event. A second union bound costs at most $256m/u^2$. The sole possible $111$ of $x,y_0,z_0$ also has $z_1=1$ with probability at most $1/(m+1)$, by the first conditional draw. Otherwise it has $y_1=1$ with probability at most $4/m$ on the good four-row counts, since the $(a,c,d)=(1,1,0)$ class has size at least $m/4$ and at most one $y_1$-one. These estimates prove (11).

For fixed visible rows $v$, group hidden $x$'s by their histogram. Pair the following two histograms. Starting with $h_{00}=0$, work only where $e=d=0$. In the four classes of $(b,c)$, change one $x$-bit from 0 to 1 for $00,11$ and from 1 to 0 for $01,10$. This increases counts of odd parity in $(x,y_0,z_0)$ by one and decreases even counts by one. Every other triple table is unchanged, as are the counts of $(x,z_0,z_1)$, $(x,y_0)$ and $(x,y_1)$. Thus $h_{00}$ changes to 1, all other $h_{ij}$ stay fixed, and the sign reverses. The inverse moves are unique at histogram level. Every histogram satisfying (11) can perform its required move, as the table below shows. A partner need not itself satisfy (11).

For clarity, the source and destination counts in the **forward** histogram have the following nominal values. The exceptional zero in the last row becomes exactly one after the move.

| $bc$ | old $x$ | source | destination before move |
|---|---:|---:|---:|
| 00 | 0 | $m/4$ | $m/6$ |
| 01 | 1 | $m/2$ | $m/4$ |
| 10 | 1 | $m/3$ | $m/4$ |
| 11 | 0 | $m/4$ | 0 |

For each particular full array, its mass is
$$
 R(x,v)=
 \frac{Q(x,y_0,z_0,z_1)Q(x,y_1,z_0,z_1)}
      {Q_{x,z_0,z_1}(x,z_0,z_1)},\qquad
 Q(x,y,z_0,z_1)=
 \frac{P(x,y,z_0)P(x,y,z_1)}{P_{x,y}(x,y)},
$$
where $P=(\pi_0+\pi_1)/2$. Each marginal in these formulas depends only on the joint column histogram of its displayed rows by permutation invariance. In the move the only changed factor in the mass is the triple with $h_{00}$. Its probability per array is $\prod_{abc} n_{abc}(h)!/(2L!)$. Hence the forward ratio of per-array masses is $1/(m+1)$. The new triple tables have precisely the required counts, so the new arrays are in the support.

For fixed $v$, the number of arrays with a given histogram is a product of binomial coefficients choosing the ones of $x$ in each visible class. The forward ratio of **total** masses is therefore
$$
 \frac{1}{m+1}\prod_{bc}\frac{\mathrm{source}_{bc}}
                                      {\mathrm{destination}_{bc}+1}. \tag{12}
$$
The exceptional denominator is exactly one. Substituting nominal values in the other seven factors (omitting the $+1$'s) gives $m/(m+1)$. In every pair with at least one good endpoint the seven counts used in the ratio differ from nominal by at most $10u+2$. Thus with $\theta=72m^{-1/4}$ the ratio lies between
$$
 \frac m{m+1}\frac{(1-\theta)^4}{(1+\theta)^3}
 \quad\text{and}\quad
 \frac m{m+1}\frac{(1+\theta)^4}{(1-\theta)^3}.
$$
After pairing, the sum of absolute signed residuals is at most the maximum deviation of these bounds from 1 plus the bad probability. Indeed each paired residual is bounded by that deviation times its forward starting mass, and every unpaired histogram is bad. In particular, at $m=2^{512}$ we have $\eta_m\le 2^{-80}$. Only a fixed sufficiently large $m$ is needed. The large number makes the explicit inequalities easy to verify, and says little about practical sizes.

### 4.3 Turning the signed estimate into unique disjointness

Use $s_0=\lfloor t/L\rfloor$ independent tables, padding the unused columns by zero. For $w\in\{0,1\}^{s_0}$, let $F(w)$ be protocol acceptance on tables distributed independently according to $\pi_{w_i}$. Then $0\le F\le1$ everywhere and $F(0)-F(e_i)\ge\delta$ for every unit vector. We have used no promise beyond zero versus one.

For disjoint nonempty sets $S_1,\ldots,S_q\subseteq[s_0]$, take the absolute value of
$$
 \mathbb{E}_{z\in\{0,1\}^q}(-1)^{|z|}
 F\left(w\oplus\bigoplus_{i=1}^q z_i1_{S_i}\right).
$$
Write $\Delta(F,q)$ for the maximum over $w,S_i$. We claim
$$
 \Delta(F,q)\le 2^B (2\eta_m^{1/4})^q . \tag{13}
$$
For a single transcript, first fix the independent tables outside the sets. In group $i$, some tables have status $z_i$ and the rest $1-z_i$. Write $A_h$ for the product law of the first collection at status $h$, and $B_h$ for that of the second. The signed measure of the group is
$$
 \tfrac12(A_0\otimes B_1-A_1\otimes B_0)
 = \tfrac12(A_0-A_1)\otimes B_0
   - A_0\otimes\tfrac12(B_0-B_1).
$$
After expansion we have at most $2^q$ terms. Fix the unsigned factors by averaging. In each remaining signed group all copies have a common status. A single uniform permutation of (8) can supply any number of such copies by independent further public column permutations. Conditional on the first table, each new one is uniform on its orbit, independently of the others. Permutations act row by row, so fixing the public coins preserves the missing-row condition. Empty signed groups give zero. We can therefore apply (9) to just $q$ tables, proving (13) after summing transcripts.

We use the following scalar result in its normalized convention. By [Theorem 3.13, (37), with (13) and Definition 3.2](https://web.cs.ucla.edu/~sherstov/pdf/directional.pdf), the best uniform error of a real polynomial of degree at most $d-1$ approximating $F$ is bounded by
$$
 \sum_{i\ge0:\ 2^id\le s_0} (2^{14})^{2^id}\Delta(F,2^id)
 \qquad (1\le d\le s_0).
$$
This is the only non-elementary approximation theorem used here. With the chosen $m$ the bound is at most $2^B\sum_{j\ge d}2^{-5j}$. Take
$d=\lceil B+\log_2(8/\delta)\rceil$. If $d>s_0$ we already have the asymptotic bound. Otherwise there is a multilinear polynomial $p$ of degree $<d$ within $\delta/4$ on the cube. Let $q_0(u)$ be its expectation on independent Bernoulli-$u$ bits. Then $\deg q_0<d$, $\|q_0\|_{\infty,[0,1]}\le5/4$ and
$$
 -q_0'(0)=\sum_i(p(0)-p(e_i))\ge s_0\delta/2 .
$$
The endpoint Markov inequality gives $|q_0'(0)|\le(5/2)(d-1)^2$. To see the inequality, interpolate a degree-$l$ polynomial on $[-1,1]$ at $\cos(j\pi/l)$. At 1 the cardinal polynomial derivatives have signs $(-1)^j$ by the product formula, including the positive derivative for $j=0$. Their absolute sum is the derivative at 1 of the Chebyshev polynomial $T_l$, namely $l^2$. Rescale to $[0,1]$, with constants trivial for $l=0$. It follows that $d-1\ge\sqrt{s_0\delta/5}$, proving (7).

## 5. Selecting disjoint clauses in an arbitrary joint code

Continue with the same three coalitions and the basis from (2). We need to vary the three bits of each active triple independently while respecting the three missing rows. Mere rank on individual bits would not ensure this.

**Block selection lemma.** If a subspace $U\subseteq(\mathbb{F}_2^3)^n$ has dimension $h$, there is a set of at least $h/6$ blocks on which its projection contains a direct product of nonzero lines, one supported in each selected block.

Start with $U$. For $q=3,2,1$ in that order, as long as a block has projection rank $q$ on the current subspace, choose it and intersect the subspace with the kernel of this block projection. At the start of each stage the maximum rank is at most $q$. On every block chosen in this stage, the projection at the start of the stage already had rank exactly $q$. On all the blocks of this stage together, the joint rank of the stage's starting space is the sum of these ranks by successive kernel dimension drops. Hence its joint image is the full product of those individual images. If $t_q$ blocks were selected at stage $q$, then $3t_3+2t_2+t_1=h$, since zero final block projections imply zero remaining space. Choose a largest stage and one nonzero direction per block in it. This proves the lemma.

Apply the lemma to $U_3$. There are at least $D/12$ candidate blocks. On their union $U_1$ has coordinate projection of codimension at most $D/64$. Choose a maximal independent subset of its coordinate functionals, discarding each block containing an omitted coordinate. At most $D/64$ blocks are lost, and the projection on the survivors is surjective. Do the same for $U_2$. We retain
$$
 t\ge D/12-2D/64\ge D/20
$$
blocks. On these $U_3$ can realize any multiples of chosen nonzero directions $v_{3j}$ independently. Complete each $v_{3j}$ to a basis $v_{1j},v_{2j},v_{3j}$ of $\mathbb{F}_2^3$. Set the active control bits to one on these blocks only, and the entire opposite control to zero in its own basis.

For three rows $s_1,s_2,s_3$ of length $t$, use (3) to put
$$
 x_j=111+\sum_{i=1}^3 (1+s_{ij})v_{ij}
$$
on each selected block. This is possible by choosing the preimages separately for the three rows. Arbitrary spill into the other blocks is harmless because their controls are zero. A selected triple equals $111$ exactly when the three row bits there are all one. The opposite branch always accepts. Thus zero and one intersections yield exactly the required perfect and defective inputs. Equation (7) proves the D part of Theorem 1. If the shares partition into three correctable groups, all three shifts are unrestricted by (1), so we use every triple with the standard three directions and dispense with all controls for the requested branch. This proves Theorem 2(2).

## 6. Short answers for quadratics

Use the seven nonzero vectors $a\in\mathbb{F}_2^3$ as positions. Let $D_0$ be the evaluations of the eight linear forms $a\mapsto v\cdot a$ and let $\mathbf{1}$ be the all-ones word. Nonzero forms have weight four, and distinct nonzero forms meet in two ones. Hence $D_0$ is self-orthogonal and $D_0^\perp=D_0\oplus\langle\mathbf{1}\rangle$. Encode each bit $s$ by the seven-qubit CSS isometry
$$
 |s\rangle\longmapsto 8^{-1/2}\sum_{d\in D_0}|s\mathbf{1}+d\rangle . \tag{14}
$$
This is Clifford by reversible binary linear operations with three ancillas in the plus state and three in the zero state. The Fourier sum on a word $w$ after transversal Hadamards vanishes off $D_0^\perp$. For $w\in t\mathbf{1}+D_0$ its amplitude is $(-1)^{st}/4$, giving exactly the encoding of $H|s\rangle$.

Give one player the three unit-vector positions and split the other four positions into two pairs, consistently across all logical qubits. The stabilizers of (14) are generated by $X^d,Z^d$ for $d\in D_0$. A nontrivial logical Pauli must have either its $X$ or its $Z$ component in $\mathbf{1}+D_0$. Such a component has weight seven or is a triple of nonzero vectors in a two-dimensional plane. Neither pair nor the three unit vectors can contain one. Thus no single player supports a nontrivial logical Pauli, also across blocks by tensor factorization. Expanding operators in Paulis gives scalar compression for all erased-register operators (anticommuting components compress to zero). This is precisely erasure correction, or follows by diagonalizing the common erased marginal and recovering from the orthogonal Schmidt vectors on the complement.

For either choice of basis on each logical qubit, all players measure their corresponding positions in that basis. For any input this samples the logical measurement labels followed by uniform words in their respective cosets. This follows from the transversal identity and disjoint coset supports. For any two words $u=s\mathbf{1}+d,\ v=t\mathbf{1}+d'$ obtained this way,
$$
 \sum_i u_i=s,\qquad \sum_i u_iv_i=st
 \quad\text{in }\mathbb{F}_2 .
$$
Every quadratic equation's residual is therefore an XOR of local bits, assigning its constant to one player. Write $e\in\mathbb{F}_2^M$ for the list of residuals. The referee can test a random linear combination without ever receiving the list.

For $M\ge1$ take a binary extension field of size $Q$ with $4M\le Q<8M$. Sample independent uniform $a,b$ in that field and use coefficient $j$ equal to $\lambda(ba^j)$, $0\le j<M$, for a fixed nonzero binary linear functional $\lambda$. For any $e\ne0$, $\sum e_ja^j$ vanishes with probability at most $(M-1)/Q$. When the field sum is nonzero, the resulting bit is fair. Thus the missed-error probability is at most $5/8$. Use three independent seeds on the same measurement outcomes, with each player returning the three local parities. Accept if all three total parities vanish. The false acceptance probability conditional on any bad outcome is at most $125/512<1/3$, and all good outcomes pass. Empty lists are automatic. Field construction can use exhaustive polynomial search and trial division in time polynomial in $M$. The questions take $O(\log(M+1))$ bits plus the public branch choice.

This proves Theorem 2(3). The cubic in (6) uses just one equation. For that equation an $O(N)$-bit upper bound follows by simply returning the raw words of (14). This matches the linear order of the lower bound for fixed $k$ where the three players can be used, adding idle players if desired. The short-answer procedure by itself offers no protection against players who always report zero local parities.

## 7. A QMA-complete family and the role of padding

We use two external results with exactly matching gates. [QMA has perfect completeness, Theorem 1.1](https://arxiv.org/pdf/2609.13032) gives perfect completeness for QMA with $X,\mathrm{CNOT},\mathrm{Toffoli},H\otimes H$. [Two bases suffice for QMA1-completeness, Theorem 1.1](https://arxiv.org/pdf/2509.24390) gives the corresponding XZ-Quantum-6-Sat reduction. Thus we start with a sum of $M$ local projections, each diagonal in one of the two bases. Yes means a common zero, and no means minimum energy at least an inverse polynomial $\beta$, for which we use a known polynomially computable lower bound. We may pad with zero terms so $0<\beta\le M/4$. The first cited result is a preprint. The proofs for a given two-basis test, including the game analysis, are independent of that preprint.

Let $P,Q$ be the projections for satisfying **all** constraints in the respective bases. These are efficiently checked on full classical outcomes. Each basis consists of commuting projections, and each local violation projection is bounded above by the projection onto some violation in that basis. For a no instance the original sum is bounded above by $M(2I-P-Q)$, so $\|P+Q\|\le2-\beta/M$. If both projections are nonzero, $\|P+Q\|=1+\|PQ\|$. Indeed the addition map on $\operatorname{ran}P\oplus\operatorname{ran}Q$ times its adjoint is $P+Q$, and its Gram operator has identity diagonal blocks with off-diagonal norm $\|PQ\|$. Zero projections only improve the resulting upper bounds. Take $l=\lceil3M/\beta\rceil$. Then
$$
 \left\|(P^{\otimes l}+Q^{\otimes l})/2\right\|
 \le (1+(1-\beta/M)^l)/2\le (1+e^{-3})/2<9/16.
$$
A common passing state tensors to a common passing state. This amplification uses just two basis choices, with the same basis on every copy. It requires no claim about a bounded Pauli expansion.

Let the resulting base have $b$ qubits, increasing with the instance size by harmless padding if necessary. Append either P or D of Section 1 on $N=3b^2$ data qubits plus its controls. In each basis require both the base and the appended predicate to pass. The new effect is at most the old one tensored with identity. It retains perfect completeness by zero controls in their respective bases. The promise problem is in QMA by measuring the test on constantly many registers and requiring all successes. Its no-case norm then powers even on entangled proofs, by the tensor product of the acceptance effects.

For every yes instance fix any perfect base state. Tensor it with each hard input of Theorem 1. The combined scores are exactly those of the appended test. The size condition on $b$ holds eventually for every fixed $k$, and total logical size is $\Theta(N)$. This proves Theorem 3. For D the entire branch is an AND of constant-width constraints. One can also reach no score below $1/3$ by independently testing a second copy of the **base** in a separately chosen basis, as $(9/16)^2<1/3$. The same argument uses $2b$ fixed qubits. This optional variant uses two independent basis choices. We retain the single-choice version for the game below.

The padding is essential to interpreting this conclusion. A compiler free to choose one witness can hardwire inactive controls or omit the appended factor entirely. The theorem obstructs a uniform procedure for evaluating the given verifier on its promise subspaces. It gives no communication lower bound for deciding its input language by a different game.

## 8. A logarithmic-question game with two long-answer questions per player

We include a positive result to locate the obstruction in a sound game. This section combines established CSS encoding and Pauli testing methods with the two-projection reduction. See [Robust self-testing of many-qubit states](https://arxiv.org/pdf/1610.03574), the [CSS framework in §5 of the low-degree testing paper](https://arxiv.org/pdf/1801.03821) and [Protocols 4–6 of the question-succinct construction](https://arxiv.org/pdf/2404.19754). We prove the bounds here without using an energy amplification claim from the low-degree testing paper or any cryptographic assumption.

**Theorem 4.** Every QMA promise problem has a one-round classical game with a constant number of players, logarithmic questions, perfect completeness with polynomial-time honest players given a suitable polynomial-qubit witness, and soundness at most $1/3$ against arbitrary finite-dimensional entanglement. Each player has only two questions requiring more than three answer bits. Those two answers have polynomial length. The constants below are chosen for a short proof.

### The game before repetition

Use any $m_0$-qubit two-basis test of Section 7 whose acceptance effect on no instances has norm at most $9/16$. The local labels, masks and parity conventions below are computed from the public instance and the private questions. Seven players hold the seven positions of (14) blockwise. A full question $W$ always means measuring the whole local register in that basis and returning its $m_0$-bit string. For each player $i$ fix a weight-four word of $D_0$ containing $i$, and write $J_i$ for its other three positions. The mirror of a full answer at $i$ is the bitwise XOR of the full answers of $J_i$ in the same basis. Honest full answers obey these identities by the stabilizers of (14).

Choose one of three tests with equal probabilities.

1. **Energy.** Send the same uniform $W$ to all seven. Apply the specified branch predicate to the bitwise XOR of their answers.
2. **Consistency.** Choose $i,W$ independently uniformly. Send $W$ to $i$ and $J_i$. Check equality with the mirror.
3. **Pauli relations.** Choose uniform $i$ and independently sample $a,b\in\mathbb{F}_2^{m_0}$ from a common distribution of bias at most $1/2$. This means every nonconstant parity has absolute mean sign at most $1/2$. Use the field construction of Section 6 with $M=m_0$, taking the whole vector of coefficients. The expectation over the field multiplier is zero unless a nonzero polynomial vanishes, proving the bias bound. Only the logarithmic seeds need be sent.

   If $a\cdot b=0$, ask $i$ for two signs representing simultaneous measurements of $Z(a),X(b)$. Check one uniformly chosen sign against the $a$-parity of the full $Z$ mirror or the $b$-parity of the full $X$ mirror, respectively. Player $i$ is not told which check was chosen.

   If $a\cdot b=1$, choose uniformly one of six lines (three rows and three columns), then uniformly one of its three cells. Send the line and seeds to $i$, who returns its three signs. Require product $+1$ except on the last column, where it must be $-1$. One may enforce the product by correcting a designated sign locally in the verifier before checking the selected cell, and we use that version. Check the selected sign against a mirror measurement of the cell. Here is the honest array, with $p=Z_0,\ s=X_0$ on an auxiliary qubit, $q=Z(a),\ r=X(b)$ on the share.
$$
 \begin{pmatrix}
 p&q&pq\\
 r&s&rs\\
 pr&qs&(pr)(qs)
 \end{pmatrix}.
$$
Entries on each line commute. The two anticommuting pairs $(p,s),(q,r)$ give the indicated products. For cells $q,r$ the mirror is always the corresponding parity of the ordinary full question, with no seeds or context sent to the mirror players. For other cells each player in $J_i$ receives $i$, the cell and the seeds, and returns one sign. The referee multiplies these signs with the prescribed sign of the Pauli tensor.

Here $Z(a)=\bigotimes_j Z^{a_j}$, with the same convention for $X(b)$. For each $i$, supply an auxiliary Bell pair between $i$ and a designated member of $J_i$. To form an honest cell mirror replace each generator $p,q,r,s$ by its partner (auxiliary partner or the corresponding Pauli on each of the three shares) and reverse the word. Indeed each generator and partner have identical action on the honest state. Moving factors to the other side successively reverses order. The mirror generators have the same commutation signs, since three is odd. Every resulting cell is a Hermitian Pauli tensor and can be measured as a product of local Pauli signs with a known overall sign, including when local $Y$'s occur. This supplies a separated implementation of the mirror checks. Unused players receive a dummy question. Private line information is never sent to the mirror. The local question alphabets distinguish the special line, pair, cell, dummy and ordinary full questions.

The honest players prepare (14) from a perfect witness, plus the auxiliary pairs. Their energy answers decode exactly by Section 6, and all checks pass. Only the full questions have long replies. Each Pauli line can be measured by sequentially measuring its commuting Pauli operators with ancillas and controlled Paulis. Computing the field masks and signs, preparing the code and checking the answers all take polynomial time. The logical proof of §7 itself can be supplied as the witness, since its two-basis test has a constant gap.

### Soundness of the relations

Purify the state and dilate all local measurements to projective measurements, with fresh local ancillas if necessary. Such a simultaneous choice is obtained by adjoining initialized registers for each setting and conjugating its output projections by the measurement unitary. Only one setting is used per player in a run.

Let $\varepsilon$ denote total rejection. Fix $i$ and group its complement for analysis. Write $Z_i(a),X_i(b)$ for the sign observables from the two full measurements, and $\bar Z(a),\bar X(b)$ for mirror parities. Within each basis these form exact representations of the additive binary group by Fourier expansion of a single projective measurement. For every mask,
$$
 \|(Z_i(a)-\bar Z(a))\psi\|,\qquad
 \|(X_i(b)-\bar X(b))\psi\|\le 2\sqrt{42\varepsilon}\le13\sqrt\varepsilon . \tag{15}
$$
Indeed each full consistency question has weight $1/42$, and the squared norm for two signs on opposite sides equals four times disagreement probability.

Fix both mask seeds, including any information beyond their values $a,b$. Let $e$ be the sum of the conditional mismatch probabilities over the two checks or eighteen line-cell choices. Then $\mathbb{E}_{\mathrm{seeds}}e\le 378\varepsilon$, since the test and player have joint weight $1/21$ and there are at most eighteen equiprobable checks. Every individual line sign has state-vector error at most $2\sqrt e$ from the corresponding mirror cell. Use letters $p,q,r,s,c,f,g,h,j$ for the mirror cells arranged as
$\left(\begin{smallmatrix}p&q&c\\ r&s&f\\ g&h&j\end{smallmatrix}\right)$.
They are reflections, with $q=\bar Z(a),r=\bar X(b)$. There is no assumption that cells on this side commute.

For any two mirror cells of a line their product on $\psi$ differs from the signed third by at most $6\sqrt e$. Move the two factors to the special player in reverse order, use the exact line product there, and move the third back. Either order works. A substitution in a word with a suffix of length $l$ costs at most $(6+4l)\sqrt e$, by moving the suffix to the other side and back using any consistent counterparts. In the odd case the chain
$$
 prqs \ \longrightarrow\ gqs \ \longrightarrow\ gh
 \ \longrightarrow\ j\ \longrightarrow\ -cf
 \ \longrightarrow\ -crs\ \longrightarrow\ -pqrs
$$
costs at most $52\sqrt e$. Cancel the left $p$ and move the right $s$ to its counterpart in both words to get anticommutation error at most $56\sqrt e$. In the even case, moving each of the orders $qr,rq$ to the two jointly measured signs costs at most $8\sqrt e$ in total. Transferring both orders to $i$ via (15) reverses the orders and adds at most $52\sqrt\varepsilon$. By the triangle inequality in root mean square, the defect
$$
 d(a,b)=\|(Z_i(a)X_i(b)-(-1)^{a\cdot b} X_i(b)Z_i(a))\psi\|
$$
has root mean square at most $(56\sqrt{378}+52)\sqrt\varepsilon\le1200\sqrt\varepsilon$ on the short seeds.

### Extending the masks and extracting the full outcomes

For fixed $a$, set $v=Z_i(a)\psi$ and let $T_b=(-1)^{a\cdot b}X_i(b)\bar X(b)$. This is an exact representation by commuting reflections. By (15), $\|(I-T_b)v\|$ differs from $d(a,b)$ by at most $13\sqrt\varepsilon$. To see this, replace $\bar X(b)\psi$ by $X_i(b)\psi$ after commuting the mirror past the local operators, then multiply by $X_i(b)$. On any character subspace the uniform mean squared defect of $I-T_b$ is zero or two, whereas the seed mean is zero on the trivial character and at least one on any other. Therefore changing $b$ to uniform sends a root mean square bound $K\sqrt\varepsilon$ to at most $(\sqrt2(K+13)+13)\sqrt\varepsilon$. Interchanging $X,Z$ then changes $a$ to uniform. The successive constants can be taken to be 1800 and 3000.

Write $P_z$ for the full $Z$ projections of player $i$. The local isometry
$$
 V_i\phi=\sum_z |z\rangle X_i(z)P_z\phi
$$
copies the $Z$ outcome exactly, and for uniform $b$ satisfies
$$
 \mathbb{E}_b\|(V_iX_i(b)-X_{\mathrm{ideal}}(b)V_i)\psi\|^2
 =\mathbb{E}_{a,b}d(a,b)^2\le 3000^2\varepsilon .
$$
Indeed the squared norm at fixed $b$ is
$\sum_z\|(P_z X_i(b)-X_i(b)P_{z+b})\psi\|^2$, by the representation law. Fourier Parseval gives the equality. A second Parseval identity, expanding the full $X$ projections as Fourier coefficients, bounds the squared vector error for the coherent full $X$ measurement by the same number. More explicitly, compare the two maps that record an outcome $y$ in an additional orthogonal register, with components $V_iP^X_y$ and $P^{X,\mathrm{ideal}}_y V_i$. This controls the entire answer string without a factor for its length.

Telescope the seven local coherent measurement maps on the shared state. In each difference all other maps are isometries on other sites, so the single-site state bounds apply unchanged. The $X$-outcome distribution is within $21000\sqrt\varepsilon$ in total variation of the ideal one on the extracted state, and the $Z$ distribution agrees exactly. This uses that measurement distance is bounded by the Euclidean distance of the normalized purifications.

On arbitrary extracted qubits the parity decoder in each block measures the same logical qubit in the two bases. Indeed $Z^{\otimes7}$ and $X^{\otimes7}$ anticommute. Pair an orthonormal basis of the plus eigenspace of the former with its images under the latter to identify them with $Z$ and $X$ tensored with identity. Do this blockwise and discard the unused systems. No code-space assumption on a cheating strategy is needed.

Consequently for a no instance,
$$
 1-3\varepsilon\le p_{\mathrm{energy}}
 \le 9/16+21000\sqrt\varepsilon .
$$
This implies $\varepsilon>10^{-12}$ for the ideal finite distribution. To implement it in worst-case polynomial time with fair coins, draw ten bits as a number from 0 to 1023. On the first 756 outcomes sample the test, player, binary choice and line-cell index by the bijection with $3\cdot7\cdot2\cdot18$ choices, using only the entries needed and sampling the field seeds separately. Otherwise send dummy questions and accept. Thus the implemented rejection bound exceeds $\alpha 10^{-12}$, where $\alpha=756/1024$.

Run $2\cdot10^{12}$ independent copies with **disjoint groups of players** in the same round, accepting only if all pass. Even if all groups share entanglement, conditioning on the previous groups' successes only prepares a state on the remaining groups independent of their questions. Equivalently the success effects for the different groups act on disjoint tensor factors and their question averages factor. Hence soundness is at most $(1-\alpha 10^{-12})^{2\cdot10^{12}}\le e^{-2\alpha}<1/3$. The large constant is immaterial for the fixed-player requirement. Perfect completeness persists with a constant number of witness copies. This finishes Theorem 4.

## 9. Consequence for answer reduction in the game itself

**Corollary 5 (preserving the acceptance thresholds on encoded inputs).** Consider the amplified games of Theorem 4 for the two families in Theorem 3. On each sufficiently large yes instance, run the prescribed strategy on copies of an unknown logical proof $\phi$, allowing defective proofs as inputs to that strategy. Let $w(\phi)$ denote the resulting win probability. Suppose a replacement protocol has access as in Section 1 to $\phi$, with any fixed number of players and any allowed new encoding. The replacement procedure receives the instance and the encoded state. It has no other proof-dependent advice. Require only
$$
 w(\phi)=1\implies p_{\mathrm{new}}(\phi)\ge 2/3,\qquad
 w(\phi)\le 1/3\implies p_{\mathrm{new}}(\phi)\le 1/3 .
$$
Then the replacement requires $\Omega_k(N)$ total answer bits for the P family and $\Omega_k(\sqrt N)$ for the D family. The referee may change every question and every acceptance rule.

Indeed the code and Pauli checks are perfect on **every** encoded proof by the stabilizer identities. With independent honest group resources and $r_0=2\cdot10^{12}$,
$$
 w(\phi)=\left(1-\frac{\alpha}{3}(1-\langle\phi|E|\phi\rangle)\right)^{r_0}.
$$
The two classes of Theorem 3 have win probabilities $1$ and $(1-\alpha/6)^{r_0}<1/3$, respectively. Apply that theorem with $\delta=1/3$. The original honest strategy can be realized in the input model using (14) per copy plus independent Bell pairs. Each group uses only its assigned copy. Even the three-way correctable partition needed for the uncontrolled version exists for one seven-player group by Section 6.

This implication needs no approximation on intermediate probabilities. In particular, any proof of the card via compressing these games must avoid at least one premise of the corollary. Retaining only one winning proof on each yes instance is a genuine freedom. Joint witness-dependent preprocessing before the players separate is another. The conjecture allows both.

## 10. Dependencies and verification boundary

* Sections 2–3 and 5–6 use finite-dimensional linear algebra and elementary probability. For context on operator Cauchy–Schwarz bounds see [Bounding quantum-classical separations for classes of nonlocal games](https://arxiv.org/abs/1811.11068) and the [multiparty communication preprint, Lemma 3](https://hexagonmath.org/pdf/2612.05869v1#page=6). The rank argument here handles *different restricted spaces of translations* for the three players.
* Section 4 imports the scalar theorem in §4.3. The two conditional resamplings and cancellation prove the needed estimate with prior entanglement. They do not assume that classical cylinder bounds automatically apply to quantum strategies. For comparison, [Multiplayer XOR games and quantum communication complexity with clique-wise entanglement](https://arxiv.org/abs/0911.4007) concerns particular classes of entangled states.
* The classification as QMA-complete and the application to every QMA problem use the two results identified in §7. For any given two-basis test with the stated gap, §8 works without either complexity-theoretic input.
* [Issue #4078](https://github.com/OpenRSI-Foundation/physics-commons/issues/4078) and [issue #14043](https://github.com/OpenRSI-Foundation/physics-commons/issues/14043) report related obstructions for masked shares and teleportation. Theorems 1–2 address a different access pattern. The same fixed cubic works against every eligible joint stabilizer encoding, and the hard basis may depend on that encoding. Theorem 4 uses the established testing approach as a concrete setting for Corollary 5. No priority claim for the ingredients of the long-answer game is intended.
* The accompanying program checks finite examples, counting identities and explicit numerical implications. In particular it generates the resampling probabilities from hypergeometric intersections, independently of the switching ratio (12). It also tests that selected incorrect identities are rejected. It cannot certify the asymptotic theorems or the external results. Their justification is the argument above and the cited sources.
