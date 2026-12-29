# How far a quantum SAT algorithm reaches relative to a Boolean oracle

**PC-12200 (PC-012200) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

For each fixed positive integer $k$ we construct a recursive Boolean oracle relative to which quantum polynomial time contains the first $k$ levels of the polynomial hierarchy. At **every** level $j\ge k$, there is a language at level $j+1$ that no quantum polynomial-time machine with access to a level-$j$ language can decide. In particular the hierarchy is infinite. This gives the separation asked for in Conjecture 5 of *The Acrobatics of BQP* and strengthens the relativization barrier on PC-12200. The proof uses a sensitivity bound for many overlapping row replacements with a different test for each replacement. We first analyze exchangeable pairs of candidate rows. A single randomized constant-depth test then transfers simultaneous stability of all relevant answers to the actual encoding. The implication for ordinary decision classes remains open.

## 1. Statement and relation to the problem

Write $S_j(O)=\Sigma_j^{\mathrm P,O}$, with $S_0(O)=\mathrm P^O$. Write $Q_j(O)$ for the union over $B\in S_j(O)$ of $\mathrm{BQP}^{O\oplus B}$. All oracles are classical Boolean functions. Quantum queries are the usual coherent bit queries. The languages in the statement are total. Bounded error means error at most $1/3$ on each input. We use the fixed algebraic gate basis in Section 2 for exact algorithms.

**Theorem 1.** For every integer $k\ge1$ there exists a recursive $O$ such that

$$
 S_k(O)\subseteq \mathrm{BQP}^O,\qquad
 S_{j+1}(O)\not\subseteq Q_j(O)\quad\text{for every }j\ge k,
 \qquad \mathrm{BQP}^O\not\subseteq\mathrm{PH}^O.
$$

Using the exact Forrelation theorem [E] in place of the usual bounded-error Forrelation theorem, one may replace the two explicit occurrences of $\mathrm{BQP}^O$ by $\mathrm{EQP}^O$, with three phase queries sufficient in the inclusion and for a unary witness to the last separation. The lower bounds against $Q_j$ still apply to bounded error. The bounded-error result has an independent derivation using [A, Theorem 27].

**Consequences.** Since $S_j(O)\subseteq Q_j(O)$, all inclusions from level $k$ on are strict. A collapse at any earlier level would imply equality at all subsequent levels by the usual quantifier induction. Thus $\mathrm{PH}^O$ is infinite. With $k=1$ we have $\mathrm{NP}^O\subseteq\mathrm{BQP}^O$ and already $S_2(O)\not\subseteq\mathrm{BQP}^O$. More precisely, even a quantum machine querying a fixed $\mathrm{NP}^O$ language cannot cover that second level.

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012200/) asks whether $\mathrm{NP}\subseteq\mathrm{BQP}$ implies collapse in the ordinary model. Its proposed oracle entry point is covered by [A, Theorems 9 and 29], where quantum polynomial time contains the entire relativized hierarchy. Theorem 1 settles the separate oracle conjecture [A, Conjecture 5] in a regime where such containment fails. In particular, an argument that first deduces quantum algorithms for the second level from quantum algorithms for NP cannot relativize. It supplies no counterexample without an oracle. The relativized analogue of SAT here allows oracle gates in the verifying computation.

### Proof plan

A free part of the oracle supplies a depth hierarchy challenge. A second part stores quantum-readable rows encoding answers to $S_k$ computations on shorter strings. Each challenge has a central input and exponentially many alternatives with the opposite answer. We need **one** central oracle from which, for **each** possible query, only a small fraction of alternatives change the answer. The exceptional alternatives may depend on the query. This is the order of quantifiers needed for a quantum hybrid argument.

The difficulty described in [A, §6.2] is recursive dependence. The one-row sensitivity estimate in [R, Lemma 3] allows an arbitrary common row law. Here we need to account for overlapping changes and for the fact that a test can see some of the modified data directly. One change can resample many rows, which change later computations, and so on. A bound on the average effect for each fixed query would be inadequate for exponentially many queries. Section 3 proves a tail bound by randomly selecting a subfamily of changes and using one extra OR gate. Section 4 iterates it. Section 5 transfers a joint event through the encoding, without requiring a tiny indistinguishability error for each query separately.

## 2. Ingredients

All logarithms used for size bounds are base two. Circuits use unbounded AND and OR and free negations. Throughout a single diagonalization requirement, all depths and polynomial exponents are fixed independently of its growing parameter $m$.

**Projection input [H, Definition 6.1 and proof of Theorem 10.1], [A, Theorem 24].** For fixed $d\ge3$ and large $m$, use the depth-$d$ regular alternating read-once formula $F$ with bottom AND gates of fan-in $2m$, the higher fan-ins of [H], and $N=2^{\Theta_d(m)}$ leaves. A random projection $\rho$ substitutes constants or individual live variables for the leaves. We use two properties.

1. With probability $1-o(1)$ the projected formula is a single AND or OR on $M=(\ln 2)2^m(1+o(1))$ distinct live variables. The polarity can be dualized. For the bottom-AND convention the root is AND for odd $d$ and OR for even $d$.
2. For each fixed depth-at-most-$(d-1)$ circuit of size $2^{\mathrm{poly}(m)}$ on these leaves, the projected circuit has deterministic decision-tree depth at most $r_0=2^{\lceil m/2\rceil}$ except with probability $2^{-\Omega(2^{m/2})}$. The bound is uniform over circuits with any fixed such size envelope. Indeed [A, Theorem 24(b)] gives a size factor times $2^{-2^{m/2-4}}$ before weakening constants. In [H] one can append bottom fan-in-one gates to reach depth $d$.

In the good case, fix extraneous live variables. Set the $M$ variables to the neutral value for the remaining gate to obtain $A^0$, an assignment of the original leaves. Flip just the $i$th live variable to obtain $A^i$, $1\le i\le M$. Every alternative reverses $F$. If the projection fails to have this form, declare the experiment unsuccessful without using its alternatives. For any circuit simplified as above, at most $r_0$ alternatives change its output, by following the central decision-tree path. The projection need only exist. No uniform sampling algorithm for it is used.

**Sensitivity input [A, Lemma 43].** If $G$ has depth at most $D$, size at most $s\ge2$ and $n\ge1$ input bits, and $Z$ is uniform, then for a constant $c_D>0$,

$$
 \Pr[s_Z(G)\ge u]\le 2n\,2^{-c_D u/(\log(2s))^{D-1}},
 \quad s_z(G)=|\{i:G(z)\ne G(z\oplus e_i)\}|.
 \tag{1}
$$

Padding and pushing negations to inputs only affect constants here. The sensitivity in (1) is ordinary single-coordinate sensitivity. To see the tail mechanism, leave each coordinate live independently with probability $p=c/(\log(2s))^{D-1}$ and fix the rest according to $Z$. By the random restriction bound in [A, Theorem 42], for sufficiently small fixed $c>0$ the probability of restricted decision-tree depth at least $h$ is at most $2^{-h}$. Conditional on any $Z$ with sensitivity at least $u$, the number of its sensitive coordinates left live stochastically dominates $\mathrm{Bin}(\lceil u\rceil,p)$. Every such coordinate must be queried along the surviving path. For $pu\ge8$ the probability that at least $pu/2$ survive is at least $1/2$ by a binomial tail bound. Comparing these probabilities gives (1), with the constant reduced to cover smaller $pu$.

**Circuit simulation [A, Lemma 26].** On a fixed input, a clocked $S_a$ predicate, $a\ge1$, with time and all quantified lengths bounded by $T$ has an oracle-bit circuit of depth at most $a+1$ and size $2^{\mathrm{poly}(T)}$ for fixed $a$. Expand the quantifiers. For each terminal deterministic oracle decision tree take the DNF of its accepting paths or the CNF excluding its rejecting paths, merging the appropriate top gate with the innermost quantifier. This works for adaptive queries. Fixing any subset of the oracle bits preserves the bound.

**Rows.** For integer $t\ge1$ set $h=4t^2$ and $W_t=2^{h+1}$. We use two disjoint, decidable sets of admissible $W_t$-bit rows, for labels 0 and 1. Both are nonempty. A uniform quantum decoder takes time polynomial in $t$ and returns the label with the stated error guarantee on every admissible row. There are distributions $\mu_{t,0},\mu_{t,1}$ on the respective sets such that every fixed-depth circuit of log size polynomial in $t$ has distinguishing advantage at most

$$
 \epsilon_t=2^{-\Omega(t^2)}. \tag{2}
$$

The constants and starting point may depend on the depth and polynomial envelope. This is a nonuniform test bound, allowing arbitrary fixed side information.

*Bounded-error realization.* Use [A, Theorem 27] with $W_t$ bits, label 0 uniform and label 1 Forrelated. The sum of the decoder's mean errors on these distributions is at most $W_t^{-2}$. Take the usual uniform circuit implementation, compiling if necessary to algebraic gates with acceptance error at most $W_t^{-2}$, at polynomial cost in $\log W_t$. Condition each law on decoder error at most $1/3$. By Markov's inequality the total change in the two probabilities of any event is at most $9W_t^{-2}$. This preserves (2) since the original bound is $\mathrm{polylog}(W_t)/\sqrt{W_t}$. Admissibility is the corresponding acceptance-probability inequality, decidable by finite algebraic simulation. If either set is empty, use the first bit as label at that index. This condition is decidable by exhaustive search. Only finitely many indices are exceptional, so those indices can be hardwired into a uniform polynomial-time decoder.

*Exact realization.* Use the two distributions of [E, Theorem 2.3(ii), Lemma 8.2] with address length $h\in4\mathbb N_{>0}$. For sign tables $f,g$ of length $D=2^h$, the normalized Walsh matrix $H_{xy}=(-1)^{x\cdot y}/\sqrt D$ gives the decidable promise

$$
 D^{-1} f^T H g=(2b-1)/2
$$

for label $b$. The bound in [E] is $O(q(h)^2 h^{1/4}2^{-h/12})$ for a suitable polynomial $q$, sufficient for (2). Both signs exist by [E, §3.2]. The one-query test has probability $p=(1+D^{-1} f^T H g)/2$ on branch zero. After one amplitude amplification step this is $p(4p-3)^2$, hence accepting branch one gives exactly $b$. The fixed $H_2,T,\mathrm{CNOT}$ implementation and three tagged phase queries are given in [E, Proposition 3.2]. A bit query implements a phase query with a target in $|{-}\rangle$. Only this strengthening uses [E].

## 3. Overlapping replacements with different tests

The next lemma is the main combinatorial step. Its formulation lets previously changed oracle data enter as different hardwired constants in each test.

**Lemma 2.** Fix $a\ge1$. Let $B$ be a sufficiently large integer. There are $M\le2^B$ alternatives and at most $2^B$ rows with at most $2^B$ bits altogether in one table. Each row $v$ has a random pair $(X_v,Y_v)$ invariant in law under interchange. Pairs are independent across rows. Let $X$ denote the first table. For $1\le i\le M$ fix a set $P_i$ of rows and form $X^i$ by using $Y_v$ on $P_i$ and $X_v$ elsewhere. Suppose

$$
 |\{i:v\in P_i\}|\le r\quad\text{for all }v,\qquad r\ge1.
$$

For any fixed circuits $f_0,f_1,\ldots,f_M$ of depth at most $a$ and size at most $2^B$ each, put

$$
 U=|\{i:f_i(X)\ne f_0(X)\}|,\qquad
 V=|\{i:f_i(X^i)\ne f_0(X)\}|.
$$

With $D_*=a+3$ and $C=2D_*+10$,

$$
 \Pr[U\le r,\ V>r B^C]\le 2^{-B^2}. \tag{3}
$$

No bound on the size of a single $P_i$ is imposed. The masks and functions must be fixed independently of the pairs currently under consideration. In the application $f_i$ already includes the changes in layers preceding the current one. Thus $U$ is the old number of disagreements and $V$ is the new number.

**Proof.** Draw $J\subseteq[M]$ by including indices independently with probability $1/(8r)$. Say $J$ is light if each row is in at most $B^2$ selected masks. The mean load of a row is at most $1/8$, so the probability of a nonlight draw is at most $2^B(e/(8B^2))^{B^2}<1/8$ for large $B$.

Fix tables in the event on the left of (3), and set $b=f_0(X)$. With probability at least $7/8$, $J$ misses every index counted in $U$. The number selected from the $V$ indices has mean greater than $B^C/8$. By a binomial lower-tail bound the probability of fewer than $B^C/16$ is at most $\exp(-B^C/64)<1/8$. By a union bound, with probability at least $1/2$ we have lightness and both desired properties. For such a draw,

$$
 G_{J,b}(T)=\bigvee_{i\in J}[f_i(T)\ne b]
$$

is zero at $X$, and is one at $X^i$ for at least $B^C/16$ indices $i\in J$. In particular, a different test witnessing each change is sufficient.

Now fix any light $J$ and either **constant** $b$. For fixed pairs, form a table $T(z)$ on $z\in\{0,1\}^J$ by taking row $Y_v$ if

$$
 \pi_v(z)=\bigoplus_{i\in J:\ v\in P_i} z_i=1,
$$

and $X_v$ otherwise. The circuit $g(z)=G_{J,b}(T(z))$ has depth at most $D_*$ and log size $O(B^2)$. Each table bit is constant, a parity or its complement on at most $B^2$ bits, so it has a depth-two presentation of size at most $2^{B^2}+2$. There is one additional OR layer. Flipping $z_i$ interchanges the two row choices exactly on $P_i$, including when masks overlap.

For any fixed $z$, swapping the ordered pairs in rows with $\pi_v(z)=1$ preserves their joint law. Hence the vector consisting of $T(z)$ followed by all $T(z\oplus e_i)$, $i\in J$, has the same law over pairs as $X$ followed by the corresponding $X^i$. Average also over an independent uniform $Z$. Conditional on the pairs, (1) bounds the probability of $s_Z(g)\ge B^C/16$ by

$$
 2^{B+1} 2^{-\Omega_a(B^{C-2(D_*-1)})}\le 2^{-2B^2}.
$$

The empty $J$ case is vacuous. By the vector identity, the same bound holds for having that many changes of $G_{J,b}$ from $X$ to the selected $X^i$, over random pairs. Sum over both constants $b$, average over light draws with their original probabilities, and use the preceding success probability $1/2$ on the event in (3). This gives at most $4\cdot2^{-2B^2}\le2^{-B^2}$. $\square$

The thinning is important. Without it the parity gates might have exponentially many inputs. Also, taking an OR of disagreements **with a constant** avoids having to keep a moving reference value stable at all the modified tables.

## 4. Stability through a bounded number of layers

Here is a finite setup. In addition to the challenge leaves and fixed side bits there are $L=O(1)$ layers of rows. Every row $v$ has two candidate words $R_{v,0},R_{v,1}$ of equal length. Its label is a Boolean circuit of the leaves and the **visible** words of strictly earlier layers. The visible word is the candidate indexed by that label. Let $\mathcal F$ be a list of tests on the leaves and visible words, including every row label as a test. Suppose that as circuits on these direct inputs the tests have depth at most $a=d-1$. Take $B=\mathrm{poly}(m)$, $B\ge m$, large enough that $2^B$ bounds the list length, each circuit size, the total bit count, and the number of alternatives. The list and the directly specified circuits are fixed before the projection and candidate draws. Here and below $B$ is an integer.

Under the **reference law**, candidates for each row are independent draws from the same law, possibly different from row to row. All candidate pairs are independent of one another and of the projection. For the central leaves and each alternative use the same raw candidates, evaluating the labels afresh in layer order.

**Lemma 3.** Let $r_\ell=r_0 B^{C\ell}$, with $C$ from Lemma 2. With probability $1-o(1)$ over projection and reference candidates, the projected challenge has the form in Section 2 and every test in $\mathcal F$ changes on at most $r_L$ alternatives.

**Proof.** Equivalently, sample independent pairs $(X_v,Y_v)$ as above and put the central visible word $X_v$ in the slot of its central label, with $Y_v$ in the other slot. Indeed, conditional on the projection and all earlier pairs the central labels of a layer are fixed. Permuting the two iid candidates accordingly preserves the product distribution. In these coordinates the entire central table $X$ is independent of the projection.

For each alternative $i$, define its intermediate input at step $\ell$ to consist of $A^i$, the first $\ell$ layers evaluated for that alternative, and **the central words** in all later layers. The central input stays $(A^0,X)$ throughout. Let $E_\ell$ say that every test changes on at most $r_\ell$ indices at this step relative to the central input. Restrict attention to projections with the stated challenge form.

At step zero, fix $X$. All tests are now depth-at-most-$(d-1)$ circuits on the leaves. Section 2 and a union bound show that the probability of a bad projection or a failure of $E_0$ is $o(1)$, since $2^B 2^{-\Omega(2^{m/2})}=o(1)$.

At step $\ell\ge1$, fix the projection and all pairs **outside** layer $\ell$ in the central coordinates. The masks $P_i$ of layer-$\ell$ rows whose labels differ from their central labels are now fixed. Their loads are at most $r_{\ell-1}$ whenever $E_{\ell-1}$ holds, because the label circuits belong to the list and read only previous layers and leaves. If some load is larger, the joint event $E_{\ell-1}\cap\neg E_\ell$ is impossible under this conditioning.

Otherwise, take any test. By substituting the fixed bits in the central and intermediate inputs, it gives circuits $f_0$ and $f_i$ on just this layer. In Lemma 2, $U$ counts the changes for this test at step $\ell-1$, and $V$ counts them at step $\ell$. The current pairs are still independent and exchangeable. In particular we have **not conditioned on** $E_{\ell-1}$, which could bias them. Applying (3) with $r=r_{\ell-1}$ and summing over the tests bounds the probability of the transition $E_{\ell-1}\cap\neg E_\ell$ by $2^{B-B^2}$. Sum over the $L$ steps. At step $L$ all the alternatives are fully evaluated. $\square$

## 5. Transfer to the actual candidate words

Suppose there are at most $2^t$ rows of index parameter $t$ for each $m\le t\le\mathrm{poly}(m)$. The reference distribution for each of their two slots is $\mu_{t,0}$. In the actual experiment the slots are independent draws from $\mu_{t,0}$ and $\mu_{t,1}$ respectively, all independent across rows. Thus **every** resulting visible row is valid for its own label, in every world. Exchangeability is used only in the reference experiment.

**Lemma 4.** There exist a good projection and actual admissible candidates for which all tests change on at most $B^2 r_L$ alternatives each.

**Proof.** By Lemma 3, for each sufficiently large $m$ we can fix a good projection for which the reference success probability is $1-o(1)$, averaging over the raw candidate words. Write $R=r_L$. Since $L$ is constant and $B$ is polynomial,

$$
 R=2^{m/2+O(\log m)},\qquad M=\Theta(2^m).
$$

For every test form the $M$ indicators of a difference from the central answer. They are constant-depth circuits on the **raw slots**, of size $2^{\mathrm{poly}(m)}$. Indeed, in each of the $M+1$ worlds we can unroll the $L$ layers using the label circuits and two-way Boolean selectors, then evaluate every test. For example, a bit of a visible word with label circuit $c$ is $(\neg c\wedge R_{v,0}[x])\vee(c\wedge R_{v,1}[x])$. A world can therefore be evaluated in depth at most $L(a+2)+a$ before comparing answers. The central ordering trick in Lemma 3 plays no part in these circuits.

Use a randomized detector. For each test take $B$ independent batches, each with $q=\lfloor M/(4R)\rfloor$ independent uniform indices sampled with replacement. Flag that test if every batch hits a difference. Output the OR of the flags. For each fixed choice of samples this is still a constant-depth circuit of log size polynomial in $m$.

* If all counts are at most $R$, the detector fires with probability at most $2^B(1/4)^B=2^{-B}$ by a union bound.
* If any count exceeds $B^2 R$, a particular such test is flagged with probability at least $1-B\exp(-B^2/8)$, since $q\ge M/(8R)$ for large $m$.

Thus its reference acceptance probability is $o(1)$. For fixed samples replace slot 1 in each row one at a time. Conditional on all other raw slots, the detector is a test of the remaining slot of depth $O(1)$ and log size polynomial in $t$, since $m\le t$. All downstream labels are computed **inside** it. By (2) the total change in acceptance probability is bounded by

$$
 \sum_{t\ge m}2^t\epsilon_t=o(1). \tag{4}
$$

The bound is uniform in the samples, so it holds after averaging. The second detector guarantee now implies probability $o(1)$ of any count exceeding $B^2R$ under the actual law. This proves existence. $\square$

In (4) we pay once per candidate row. Paying once per possible query as well could exhaust the indistinguishability bound, because the degree of the machine's polynomial clock is unrestricted.

## 6. The oracle

Fix $k\ge1$. We construct a total oracle in finite initial segments by string length, starting with the empty string assigned zero. Use these disjoint regions, with unused addresses set to zero. Concatenation is implicit. All integer fields inside a tuple can, for example, use a unary length followed by the binary digits.

* **Leaves.** For a well-formed challenge description $u$ with $N$ leaves, the bits at $00\,1^{|u|}0\,u\,y$ are free, where $y$ is a leaf index starting at zero in $\lceil\log N\rceil$ bits.
* **Auxiliary rows.** For $t\ge1$ the addresses $01\,1^t0\,z$, $|z|=4t^2+1$, store one admissible row with a freely chosen label.
* **Encoding rows.** For $t\ge1$ and every $w\in\{0,1\}^t$, the addresses $1\,1^t0\,w\,z$, $|z|=4t^2+1$, store an admissible row with a prescribed label. Their length is
  $H(t)=4t^2+2t+3$.

The prescribed label is a universal clocked $S_k$ predicate. Parse $w$ as a self-delimiting description of a deterministic oracle machine, input and quantified string length $s\le t$, with zero padding. Take $k$ alternating blocks of $s$ bits starting existentially, with the specified machine as verifier, clocked for $t$ steps and allowed queries of length at most $t$. Reject malformed codes and reject a path on timeout or a forbidden query. Every $S_k(O)$ computation has such a code constructible from its input in polynomial time, by taking a sufficiently large polynomial padding and ignoring any superfluous quantified bits. We can take $t$ to depend only on the input length and prepare the code reversibly with no oracle calls. For a fixed code the label has the circuit representation of Section 2. Since $t<H(t)$, its value is determined before filling the row. The decoder of Section 2 therefore gives $S_k(O)\subseteq\mathrm{BQP}^O$, or the exact version, for **every** oracle respecting the format. Likewise the unary language $U^O$ giving the auxiliary label on $1^t$, $t\ge1$, rejecting other inputs, has the same type of quantum algorithm.

For $j\ge k$ let $d=j+2$. The language $L_j^O$ has inputs $u$ consisting of $1^m0$ followed by a self-delimiting tuple of $d$ positive fan-ins, bottom first, with first fan-in $2m$, $m\ge1$. Reject malformed strings. Use the regular alternating formula with those fan-ins, bottom AND and the indicated leaves in lexicographic path order, so $N$ is the product of the fan-ins. If the root is OR, output the formula, and if the root is AND, output its complement. The complemented formula can be evaluated with all gates dualized and leaves negated. The top $d-1=j+1$ levels thus use alternating quantifiers starting with an existential one. A quantified binary index can be reduced modulo its fan-in to cover every child. The bottom gate is evaluated using $2m$ ordinary queries. All index arithmetic uses polynomially many bits. Thus $L_j^O\in S_{j+1}(O)$. For diagonalization choose the fan-ins from Section 2. Then $|u|=O_d(m)$ and the leaf addresses are of length at least $m$ and at most $O_d(m)$. Providing the shape in the input avoids any uniformity assumption on computing the special fan-ins quickly.

### 6.1. The length schedule

Start from any finite valid prefix through length $p$. Fix one requirement, and choose a fresh $m>p$ with $m\ge2$. We will fill through length $T=m^b$, where $b$ is a sufficiently large fixed integer for this requirement. In particular $T$ covers all oracle lengths reached along any path, including subqueries, and all bits of the target instance. Extend through length $m-1$ by any valid choices. All new encoding rows with $t<m$ are now independent of the fresh challenge and can be filled the same way in every alternative. Fill nontarget free bits and auxiliary rows identically, using arbitrary valid defaults.

For the remaining encoding rows $m\le t$, $H(t)\le T$, put row parameter $t$ in layer $\ell$ when

$$
 m^{2^{\ell-1}}\le t<m^{2^\ell}.
$$

If this row's label queries another encoding row of parameter $t'$, then $4(t')^2\le H(t')\le t<m^{2^\ell}$, hence $t'<m^{2^{\ell-1}}$. Thus all such dependencies go to earlier layers or fixed rows. There are at most $1+\lceil\log_2 b\rceil$ layers, a constant for this requirement. The total bit count through $T$ is less than $2^{T+1}$. There are at most $2^t$ active rows of parameter $t$. In particular, the size restrictions of Sections 4 and 5 apply for an appropriate polynomial $B$.

### 6.2. Defeating a quantum machine with a level-$j$ oracle

Fix $j\ge k$, a clocked quantum machine $Q$ and a clocked $S_j$ predicate $P$ for its second oracle. On the special input $u$ for $L_j$ take the leaves as the challenge. Include in $\mathcal F$ all the following circuits, as functions of the leaves and the visible words.

1. All active encoding labels, of depth at most $k+1$.
2. Every answer $P^O(y)$ at every string length the quantum machine may query, of depth at most $j+1$.
3. Every address bit value $O(y)$ that it may directly query, each a constant or a literal on the visible data.

Each clock and quantified length, including those in the subroutine, is polynomial in $m$. The number of tests and their sizes are at most $2^{\mathrm{poly}(m)}$. All have depth at most $j+1=d-1$. They are specified before the projection and candidate draws. Lemma 4 supplies $M+1$ valid extensions through $T$, with the answer to $L_j$ reversed on every alternative. For every accessible address of the joint query oracle $O\oplus P^O$, the fraction of alternatives changing its value is at most

$$
 \delta=\frac{B^2 r_L}{M}=2^{-m/2+O(\log m)}. \tag{5}
$$

Here we justify why this per-address statement suffices even for coherent access. Purify the computation and let $q$ be a polynomial bound on its query count, padding by inactive queries. Let $w_{h,y}$ be the probability weight on active address $y$ just before query $h$ in the **central** computation. For alternative $i$, write $D_i$ for its changed addresses. The norm of the difference of the two query operators applied to that central state is at most $2\sqrt{\sum_{y\in D_i}w_{h,y}}$. This follows from orthogonality of the address subspaces and operator norm at most two on changed subspaces. Telescoping the computation with central prefixes and alternative suffixes, and then averaging using concavity, gives

$$
 \frac1M\sum_i \|\psi_i-\psi_0\|_2
 \le 2\sum_{h=1}^q \sqrt{\sum_y w_{h,y}\,\Pr_i[y\in D_i]}
 \le 2q\sqrt\delta. \tag{6}
$$

Here $\psi_i$ and $\psi_0$ are the final pure states, and $i$ is uniform among the $M$ alternatives. In fact, squaring the telescoping bound before averaging and applying Cauchy–Schwarz to the sum over query times gives $\mathbb E_i\|\psi_i-\psi_0\|_2^2\le4q^2\delta$. The difference in acceptance probabilities is at most twice the final vector distance by expanding the quadratic forms. Thus the mean absolute difference is at most $4q\sqrt\delta=o(1)$. Success on all the extensions would force **each** difference to be at least $1/3$. For large $m$ some valid extension defeats the machine. Its behavior and the target value are permanent after freezing through $T$.

### 6.3. Keeping a quantum language outside the hierarchy

Fix any clocked predicate at a finite PH level. On input $1^m$ leave the auxiliary row of parameter $m$ as the only free challenge. Follow Section 6.1, choosing for each active encoding row two fixed admissible candidate words, one for each label. For every setting of the auxiliary row, select among the fixed words according to the recursively computed labels. The tested predicate is a constant-depth circuit of log size polynomial in $m$ on that row. Indeed, the predicate itself has the circuit expansion of Section 2 (a deterministic predicate can be padded to one block), and unrolling the bounded number of layers adds only constant depth. The circuit is defined even on auxiliary words outside the promise. By (2) its acceptance probabilities on $\mu_{m,1}$ and $\mu_{m,0}$ differ by $o(1)$. Correctness on every admissible row would give difference one. Some valid extension therefore defeats the predicate on $U^O$.

### 6.4. Effectivity and simultaneous diagonalization

Interleave the requirements of Sections 6.2 and 6.3 in a computable list. For the former enumerate all $j\ge k$, polynomially clocked uniform quantum circuit generators with a fixed universal algebraic gate basis, and clocked $S_j$ predicates. Bound generated lengths and sizes by explicit polynomial clocks, interpreting invalid descriptions by a fixed rejecting computation. Use oracle-independent circuit generators, since polynomial-time classical oracle preprocessing can be executed by the circuit using coherent queries and reversible classical gates. This is the usual uniform bounded-error model. Gate compilation to a fixed universal basis preserves it by amplification followed by inverse-polynomial precision approximation. For the latter requirements enumerate all clocked finite-alternation predicates.

At each stage search through increasing $m>p$ for a finite valid extension witnessing failure. One concrete search uses the exact fan-in recurrence in [H, Definition 6.1]. Start with $c_0=1/2$, take $f_i$ minimal with $(1-c_{i-1})^{f_i}\le2^{-2m}$ and set $c_i=(1-c_{i-1})^{f_i}$ for $1\le i<d$, then take $f_d$ minimal with $(1-c_{d-1})^{f_d}\le1/2$. These are finite rational comparisons. For each $m$ use a cutoff covering the actual polynomial clocks and all target addresses, increasing it to at least $m$. It is bounded by $m^b$ for some fixed $b$ at all sufficiently large $m$. Equivalently, truncate the extensions proved to exist through $m^b$ at that cutoff.

Exhaust all extensions through the cutoff, checking format, admissibility and labels by finite computation. Simulate the tested predicate or quantum circuit exactly. In the quantum case failure means acceptance strictly below $2/3$ on a yes input or strictly above $1/3$ on a no input. These comparisons are decidable for algebraic gates. Take the first violating extension and freeze it. Existence for every sufficiently large $m$ proves termination, without computing the projection, sampling any hard distribution, or knowing the constants in an asymptotic estimate.

Prefix lengths tend to infinity. To compute one oracle bit, run the construction until its length is frozen. This proves recursiveness. Every $Q_j$ machine fails on $L_j^O$ for its own $j$, and every PH predicate fails on $U^O$. Together with the row decoder this proves Theorem 1. $\square$

## 7. What the finite checks cover

The accompanying program checks finite instances of the combinatorial and arithmetic steps, including the joint distribution of a center and its neighbors, conditioning in the layer argument, the detector, and coherent query distances. These checks can expose errors in those steps. The asymptotic argument is the proof above. In particular the software does not certify the imported projection, sensitivity or Forrelation theorems, nor does it enumerate the infinite oracle.

## References

* [A] [*The Acrobatics of BQP*, full version](https://arxiv.org/pdf/2111.10409). Conjecture 5, Theorems 8, 9, 24, 27, 29, Lemmas 26 and 43, and §6.2. The [conference version](https://doi.org/10.4230/LIPIcs.CCC.2022.20) gives the context for the conjecture.
* [H] [*An average-case depth hierarchy theorem for Boolean circuits*](https://people.kth.se/~johanh/hrstaveragejacm.pdf). Definition 6.1 and the projection argument on pp. 25–26 in the proof of Theorem 10.1.
* [E] [*EQP ⊆ IP Does Not Relativize*, preprint, version 1](https://arxiv.org/html/2611.12746v1). Theorem 2.3(ii), Proposition 3.2, §3.2 and Lemma 8.2, used for the exact variant only.
* [R] [*Quantum-Computable One-Way Functions without One-Way Functions*](https://arxiv.org/pdf/2411.02554). Lemma 3 and the discussion immediately before §2, for context on the single-row case.
