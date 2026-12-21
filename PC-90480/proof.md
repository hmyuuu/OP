# Secret counts in amplitude-damping key distillation

## Result and scope

This is a **partial solution of PC-90480**. Write $p$ for loss probability, $\eta=1-p$, $h$ for binary entropy and use base-two logarithms. Let

```math
B(p)=\log(1+\eta p^{p/\eta}),\qquad
\rho_x=|v_x\rangle\langle v_x|+px|10\rangle\langle10|,\qquad
v_x=\sqrt{1-x}|00\rangle+\sqrt{\eta x}|11\rangle.
```

For all $`0<p<1`$ I obtain

```math
\boxed{\quad 0.9514 B(p)<\max_{0\le x\le1} K_D(\rho_x)
       = K_2(\mathcal A_p)\le B(p).\quad}                         \tag{1}
```

At $p=1/2$ the particular probe $x=76/192=19/48$ gives

```math
\boxed{\quad 0.30767 < K_D(\rho_{19/48})\le K_2(\mathcal A_{1/2})
                        \le \log(5/4)=0.32192809488\ldots .\quad}   \tag{2}
```

A simple additional result, with no numerical search, holds at **every** fixed population,

```math
K_D(\rho_x)\ \ge\ h(x)-h(px)+p\eta x^2.                           \tag{3}
```

The lower envelope in this note strictly improves the proposal's combined benchmark at every interior $p$ (§5). The new mechanism is to keep the exact subblock occupations as shared private data. Publicly locating the losses can leave those occupations partly secret. All the lower bounds here can use computational-basis measurements and classical public discussion. No equivalence between key and entanglement distillation is assumed.

[Singh and Wilde, Theorem 6.2 and Eq. (C.15)](https://arxiv.org/abs/2612.25102v1) give the capacity equality in (1). [Pirandola, Eqs. (2), (22), Theorems 6 and 8](https://arxiv.org/abs/2611.29650v2) gives the upper bound and the regularized relative entropy result. The starting fixed-weight protocol, its complemented swap, and the old numerical benchmarks are due to [Zhang and Cui, accepted solution #3269](https://github.com/OpenRSI-Foundation/physics-commons/issues/3269) ([pinned proof and actions](https://github.com/DelicateNorman/pc-90327/tree/74797320bf36d8e339a2a60f4683a76db141e62b/submission)). See [Qian's proposal #3646](https://github.com/OpenRSI-Foundation/physics-commons/issues/3646) for the precise comparison target. Section 7 gives a direct finite-block converse for parallel inputs, including a second-order bound. The first-order gap in (1) remains open.

## 1. Classical data and public communication

After measuring the reference and output of the diagonal probe, Alice knows the occupied set $S$, Bob the surviving set $T\subseteq S$, and Eve the loss set $E=S\setminus T$. This description is exact for security. In the loss isometry the three terms $00,11,10$ of the parties have environment labels $0,0,1$, respectively. Conditional on their two measured strings the environment is the indicated basis vector. A change of purification only applies an isometry on Eve. Alice can also generate these data at the channel by drawing $S$ privately and sending a basis string.

Use a block of $n$ sites. Let $M=|S|$, $K=|T|$ and $L=|E|=M-K$. We allow any prior on $M$, taking $S$ uniform conditional on $M$. Given $M=m$, $L$ is binomial with parameters $m,p$. Conditional on $M=m,L=l$, the pair $(S,E)$ is uniform over $E\subseteq S$ of those sizes. Call this a sector. Exchanging the parties and using $(T^c,S^c)$ preserves $E$ and replaces $m$ by $n-m+l$. In particular, this works given a **private** common value of $m$ and a public $l$.

Here are details of the coding argument used throughout. Run a fixed finite tree on many independent blocks. First analyze an ideal run in which each reconciliation succeeds. Some messages are ordinary public data $Z$, such as cuts and loss counts. Others convey a variable $A$ to a receiver who knows $B$. In the latter case send a bin index on the whole array at rate $H(A\mid B)+o(1)$ per original block. This works even when $B$ includes private previously shared labels. For fixed positive slack the conditional typical list given $B^N$ has at most $2^{N(H(A\mid B)+\delta)}$ entries except for a vanishing atypical probability, by the law of large numbers for conditional self-information. Independent uniform bins with an extra $N\delta$ bits make the collision probability vanish. Use dummy symbols at inactive nodes. Both sides know the activity from the data specified by the protocol. Thus no list of privately selected indices or variable lengths has to be published. Each stage codes the full array. A first-error union bound over finitely many stages couples the actual run to the ideal one. An error can use arbitrary fillers.

For a common final string of raw variables $C$, an achievable rate is

```math
H(C\mid E,Z)-\sum_{\rm bins} H(A\mid B).                         \tag{4}
```

Indeed, in the ideal run the block data are iid. Truncating the rare conditional self-information exceptions bounds the largest conditional mass by $2^{-N(H(C\mid E,Z)-\delta)}$ before the bin messages. Revealing at most $b$ bits multiplies the sum over side-information values of the largest joint mass by at most $2^b$, even if the bits depend on additional variables. For a public independent pairwise independent hash to $D$ values, the expected variation from uniform and independent is at most $`\tfrac12\sqrt{D\sum_z\max_c P(c,z)}`$ for the truncated law with all side information denoted by $z$. This follows by expanding the squared deviations for each $z$, bounding by $\sum_c P(c,z)^2$, then applying Cauchy–Schwarz. Restoring the discarded mass and possible decoding errors costs a vanishing amount. This proves (4) by taking rate slack to zero. Independent public seeds may be fixed by averaging. All measured side information here is classical in an orthogonal basis, so this variation bound is a trace-distance bound.

### Realizing a block prior on a single repeated probe

Any protocol above with mean occupation $nx$ is also achievable on copies of $\rho_x$ at the same per-site rate. Here is an explicit reduction. For $`0<x<1`$ take $N$ probe sites and $b=\lfloor (N-N^{2/3})/n\rfloor$ target blocks. Alice independently draws their desired input strings with the specified iid block law. Let $W$ be her actual total number of ones and $V$ the target total. Except with probability tending to zero, the unused $N-bn$ sites can hold exactly $W-V$ ones. This follows from concentration around means with slack of order $N^{2/3}$ for both symbols. Fill them uniformly at that weight. Announce a uniformly random permutation taking the actual input to this filled string. Bob relabels accordingly.

Conditional on $W$ and the target and filler, the announced permutation is uniform, since the original input was uniform at weight $W$. The losses are independent thinnings after relabeling. Given $W,V$, the unused data reveal nothing further about the target, and Eve may undo the relabeling. Formally, start with the iid target experiment, append independent $W$, reveal $V$ at a cost of at most $\log(N+1)$ bits, and simulate the unused data and permutation from these totals. The exceptional event changes distance by $o(1)$. This proves the claim using (4), with trivial endpoints. Thus the particular population in (2) needs no inference from an optimized channel rate.

## 2. Keeping the total private

Bob reconciles $K$ to Alice with $M$ as side information. Alice then announces $L$, so both know $M$. Eve already has $L$. The contribution from retaining $M$ before further discussion is

```math
H(M\mid L)-H(K\mid M)=H(M)-H(L).
```

Here the loss positions given $L$ are uniform independently of $M$. More generally, for a subtree of public loss count $l$, write $G_l(m)$ for a simultaneous lower bound on the additional contribution at hidden $m$, including possible leakage about $m$. Section 3 gives the precise accounting. A block rate in bits per site is

```math
\frac{H(M)-H(L)+\mathbb E G_L(M)}n .                            \tag{5}
```

At a leaf, for $k=m-l$ we can use

```math
G_l(m)=\max\left\{0,\log\frac{\binom nm}{\binom nl},
                        \log\frac{\binom nk}{\binom nl}\right\}.  \tag{6}
```

In fact if Bob sends a bin for $T$ to Alice, the gain at fixed counts is $H(T\mid E)-H(T\mid S)=H(S)-H(E)$ by the bijections between any two of the three sets and the triple. Sending in the other direction gives $H(T)-H(E)$. When the choice is private use two fixed bin stages with dummy entries, as in §1. The raw data include the common count. Equation (6) therefore applies simultaneously, including clipping negative gains to zero.

For $M\sim\mathrm{Bin}(n,x)$, keeping just the first logarithmic ratio without clipping in (6) gives $`n[h(x)-h(px)]`$ per block in (5), by entropy decomposition of the two iid strings. For $n=2$, clipping gains one bit on $M=2,L=1$, of probability $2x^2p\eta$. This proves (3).

## 3. Recursive splits with private occupations

At a node the current length $n$, the total loss $l$ and the orientation are public. The occupied count $x$ in that orientation is common but may be private. Fix a public cut size $`0<d<n`$. The holder of the occupied set chooses $I=i$ with any law $\pi_x$ supported on $0\le i\le d$, $0\le x-i\le n-d$. Choose $D$ uniformly among size- $d$ sets meeting the occupied set in $i$ places, and disclose $D$. For the other party put $J=|T\cap D|$ in this orientation. Let $A=I-J$ be the loss count in the cut. Its law is

```math
w_i(a)=\frac{\binom ia\binom{x-i}{l-a}}{\binom xl}.                \tag{7}
```

Reconcile $I$ to the other party using $(x,J)$ and the public node data. That party announces $A$. Both now know the child occupations privately. For each $(x,i)$ the cut is marginally uniform. Conditional on $(x,i,D,a)$, the restrictions to the two parts are independent uniform sectors of parameters $(d,i,a)$ and $(n-d,x-i,l-a)$. This follows by counting the choices of occupied and loss sets in each part. The same assertion holds inside a tree conditional on the previous counts and cuts.

Choose a public probability law $q$ on possible $a$, positive on outcomes used. For child vectors $`G^{(1)}_a,G^{(2)}_{l-a}`$ we obtain the simultaneous score

```math
G_l(x)= H_{\pi_x}(J)+
\sum_i\pi_x(i)\sum_a w_i(a)
  \big[\log q(a)+G^{(1)}_a(i)+G^{(2)}_{l-a}(x-i)\big].            \tag{8}
```

In this formula $J=i-a$. A row that needs an unavailable child or an outcome of zero reference probability is excluded. Scores can be negative, since a transcript can reveal previously shared data. Reversing orientation reverses the entries indexed $l,\ldots,n$.

**Proof of simultaneous accounting.** For fixed public root losses, keep all the chosen occupation counts as common raw variables. Conditional on them and on the entire ordinary transcript, the loss sets in the final leaves are independently uniform at their announced sizes, by the factorization above. Thus Eve's positions add no information about the private counts beyond that transcript. Conditional on the counts, transcript and Eve's positions, leaf raw entropies add as in (6).

For the count contribution expand the joint entropy of the private counts and ordinary transcript in generation order, then subtract the entropy of the ordinary transcript. Conditional on the root count and losses, each split adds $\log\binom nd+H(I,A\mid x)$ to the joint expansion at the current $x$. For the subtracted entropy use the cross entropy with the tree law taking uniform cuts and drawing $a$ from the prescribed $q$ at each public node. This law depends only on public history. Hence the cut terms cancel and the charge for a loss count is $-\mathbb E\log q(A)$. The additional bin charge in (4) is $H(I\mid J,x)$. Since $(I,A)$ and $(I,J)$ determine each other, the net local contribution is exactly the first term and the log term of (8), averaged over $x$. For random root $M$ include $H(M,L)$, subtract $H(L)$ and the initial bin cost, giving (5). This proves the recursion. In particular one must use a common public continuation across the possible hidden occupations of a node.

At a publicly known $x$ one can always take $I=i$ deterministically, $q=w_i$, and then both children have public counts. The entropy terms cancel. This recovers the hard splitting recurrence of Zhang and Cui. Such steps can precede any of the private-count subtrees, since their outputs include all the child parameters.

### Where a split loses rate

Use the sector ceiling $`U(n,x,k)=\log[\binom nk/\binom xk]`$ with $k=x-l$. Write $\Delta$ for the ceiling minus the score and $D_{\rm KL}$ for relative entropy in bits. Let $P_J$ be the actual law of $J$, and put $Q(j)=\binom dj\binom{n-d}{k-j}/\binom nk$. Then (8) gives the exact identity

```math
\Delta_{\rm parent} =
 D_{\rm KL}(P_J\Vert Q)+
 \sum_i\pi_x(i)D_{\rm KL}(w_i\Vert q)
 +\mathbb E[\Delta_{\rm left}+\Delta_{\rm right}].
```

Indeed at $j=i-a$ the sum of child ceilings is $U(n,x,k)+\log Q(j)-\log w_i(a)$ by binomial symmetry. Substitution proves the identity. The leaf deficits are nonnegative because the two hashing scores are at most $I(S;T)=U(n,x,k)$, by dropping Eve's information. Complemented swaps preserve this mutual information. Thus one can check the ceiling separately at every split, as the verifier does. Varying $i$ can bring the survivor law closer to $Q$, with a cost measured by the second divergence. For the example below the two-level procedure replaces a deficit $\log(14/12)$ by $\log(14/13)$.

### A small exact example

Take $(n,m,l)=(8,4,1)$. On a four-site cut use probabilities $(1,24,1)/26$ for $I=0,2,4$. Bob sees $J$ equal to $I$ or $I-1$ and hence knows $I$ by parity. He announces the half with the loss. Within that half, on $I=2$ Alice chooses a pair with exactly one occupied site. On the extreme counts she chooses a uniform pair. In either case Bob can announce which pair contains the loss.

Condition on the first cut, the loss position and the second cut. For the middle count there are $(\binom42)^2=36$ possible original sets before locating the loss and four compatible second cuts per set. For each extreme there is one set and six second cuts. The relative weights per compatible set are equal since $24/(36\cdot4)=1/6$. The middle count now gives six choices on the loss-free half and two on the loss-free pair. One extreme remains possible and gives one further symbol. Both parties know this symbol among **13 equiprobable possibilities**. The verifier enumerates all 48 transcript and Eve classes for a fixed first cut. The ordinary balanced split gives $\log 12$, and exhaustive upward evaluation of the old recurrence gives less than $\log 12+10^{-10}$. This is a comparison with that recurrence only.

## 4. Explicit four-use and large-block bounds

For a useful small instance of (5), choose any prior $P$ on $M=0,\ldots,4$. Use

```math
G_0(m)=\log\binom4m,\qquad
(G_1(1),G_1(2),G_1(3),G_1(4))=(0,h(1/3),1,-1),\qquad
G_l(m)=0\quad(l\ge2).                                          \tag{9}
```

For one loss use the complemented swap, $x=5-m$, $d=2$ and uniform $q$ on the two sides. At $x=4,3,2,1$ choose respectively $I=2$, a fair choice between $1,2$, $I=1$, and $I=0$. Use (6) on both children. For $x=3$, $J$ has probabilities $(1,4,1)/6$ and the expected child score is $2/3$. For $x=4,2,1$ the pairs of $J$ entropy and expected child score are $(1,0),(1,1),(0,0)$ respectively. Subtracting one for $q$ gives (9).

For larger blocks start with $n=192$, deterministic $m$, and announce the total loss. The ten values of $m$ are $74,76,78,79,80,81,82,84,86,88$. The rate polynomial for a fixed plan is

```math
P_m(p)=\frac1{192}\sum_{l=0}^m\binom ml p^l\eta^{m-l}V(192,m,l). \tag{10}
```

Here $V$ is in bits per block. Deterministic $M$ in (5) alone would charge $H(L)$, which is unnecessary. Bob can announce $L$ directly, since both the initial population and Eve's loss count are public. We use this direct protocol in (10).

The finite policies are part of the standalone verifier. Running it with the option `--dump` prints the two tables, each with columns $n,m,l,f,d,i$. The stored data are compressed byte columns, with no executable code in the data. Canonicalize by the complemented swap when $`2m>n+l`$. Missing entries mean (6). No loss gives the full logarithmic rank. In the public table $f=0,1$ specify a hard split in the canonical or opposite orientation with the listed $d,i$. Take the weighted sum of the two child values using (7). The option $f=3$ groups $m$ occupied sites one per cell in an ordered partition of the $n$ sites with sizes as equal as possible. For one survivor, Bob announces its cell and they keep the uniform position in it. The partition is drawn uniformly conditional on compatibility, so each cell is hit with probability $1/m$ and its survivor position is independent of the other cells' losses. This is the one-survivor method of Zhang and Cui. The option $f=2$ enters the private-count table at this publicly known root. Public nodes may always switch to (6) if that scores higher.

In the private table $m$ is a **public reference index**, distinct from the actual secret count. The reference is canonicalized, reversing the entire score vector if needed. For a listed action use $f=0,1$ as before on the whole vector. In the resulting reference orientation $x_0$, take $q$ from (7) at $x_0,i$. For each public outcome $a$, the two child reference indices are $i,x_0-i$, with respective losses $a,l-a$. This defines the full public tree independently of the hidden data. For each actual $x$, choose a trial distribution in (8) or the best point mass by certified score. The verifier's function `propose` uses exponentiated updates to suggest masses. They are rounded to integers and normalized by their sum. The function `lower` evaluates (8) afresh on those integers. No convergence or optimality of this search is required.

## 5. Pointwise comparison with the proposal

Take the maximum of the bounds above, the triple rail $\eta\log(3)/3$, and the following doubled versions of the finitely many benchmark plans. Triple rail follows by sending a uniform single occupied site out of three and keeping the site only on survival.

For **any** fixed-weight plan of length $n$ and weight $`0<m<n`$ with rate $Y_{n,m}(p)$ and full no-loss yield, use length $2n$ and weight $2m$. When there is any loss use a hard split of size $n$, occupancy $m$, then run the two plans. If this were done also on no loss, averaging over the initial count would give precisely the original rate. Indeed the joint law of the two loss counts is that of two independent binomials, by multiplying (7) by the initial binomial mass. On no loss skip the split and use the full string. This gives

```math
Y_{n,m}(p)+\frac{\eta^{2m}}{2n}\log
           \frac{\binom{2n}{2m}}{(\binom nm)^2}>Y_{n,m}(p).        \tag{11}
```

Strictness follows by Vandermonde's identity with additional positive terms. This argument applies separately to every pinned root of Zhang and Cui and to the six-site weight-two formula. Their hashing stops work on the measured data by (6). If desired the supremum over all finite hard trees can replace these finitely many doubled terms.

The reverse coherent information in the proposal is $`R=\max_x[h(x)-h(px)]`$ ([Pirandola, Proposition 1](https://arxiv.org/abs/2609.31609)). Its maximizing $x$ is positive because a small positive population gives positive rate. Applying (3) at that $x$ strictly improves $R$. Thus the finite benchmark envelope is strictly beaten everywhere in the open interval, even where (11) alone gives a very small gain. This comparison is structural and does not need rounded copies of the pinned coefficients. It makes no claim of pointwise strict improvement over the supremum of all conceivable hard trees.

The proposal reports the combined guarantee $0.93B$ and the $(132,51)$ midpoint $0.304903168212\ldots$. The certificate below uses independent policies and raises these to (1) and (2). No claim about a better entanglement-generation rate is needed. At the excluded endpoints $p=0,1$, the respective capacities are 1 and 0 by perfect transmission and constant output.

## 6. Numerical certificate

Run `python3 verify_all.py` with a standard Python 3.9 or newer. The negative controls require rejection of an overfilled cut, a signed trial distribution and a sub-threshold midpoint. The captured output reports, in particular, $0.3076707160517$ as a rounded-down midpoint rate for $(192,76)$. The certified claims use the looser strict thresholds in (1) and (2).

**Rounding.** Integers in rate calculations are scaled by $10^{13}$. To bound $\log a$, write $a=2^e b$ with $`1\le b<2`$. For $t=(b-1)/(b+1)$ sum $2\sum_{j=0}^{30} t^{2j+1}/(2j+1)$ on a $10^{-31}$ grid with downward rounding. Apply the same sum to $b=2$. The analytic tail is at most $2/(63\cdot3^{63}(1-1/9))$. In grid units rounding $t$ loses less than one, the computed $t^2$ loses less than three, and each multiplication to produce the next odd power adds at most four to the previous absolute error since all factors are at most one. Thus the 31 terms, divisions, factor two and tail cost less than 10000 grid units in all. The verifier divides outwards by the enclosure of $\ln 2$ and checks that two rate units cover the resulting log interval. Ratios and entropy use signed outward bounds. In (8) all conditional probabilities have denominator $\binom xl$ before mixing. The histogram of $J$ is computed with integer masses, as are all weighted sums. Only downward floors are taken in the lower bound. The special eight-site comparison uses upward bounds for the old recurrence.

**Continuum test.** Put $f_p(x)=h(\eta x)-xh(p)$. Direct maximization gives

```math
B(p)=\max_x f_p(x),\qquad
x_* = \frac{p^{p/\eta}}{1+\eta p^{p/\eta}}.
```

The verifier chooses a trial rational $x$ and uses the tangent upper bound

```math
-\log(1-\eta x)+\max\{0,\eta\log[(1-\eta x)/(\eta x)]-h(p)\}.
```

This uses concavity in $x$ and holds for **any** interior trial. For fixed $x$ the second derivative in $p$ is $`x[1/p-1/(1-\eta x)]/(\eta\ln 2)\ge0`$, so $B$ is convex and upper endpoint chords apply.

Use a mesh of $1/1000$. On the first 50 cells use $1-h(p/2)$ at the right endpoint, by monotonicity. For the next cells use (9) and/or (10). The five four-site priors are the integer rows in the function `intervals`, normalized by row sum. On each cell take the loss distribution $q$ at the midpoint of that cell for the chosen prior. The inequality $-H(L)\ge\mathbb E\log q(L)$ in (5) gives a polynomial on that cell. Elevating the terms of degrees $m$ to four amounts to multiplying by $(p+\eta)^{4-m}$. This accounts for the factor $\binom ml\binom{4-m}{j-l}/\binom4j$ in the verifier.

For a degree- $m$ Bernstein polynomial with lower coefficients $c_j$, its absolute second derivative is bounded by

```math
D=m(m-1)\max_j |c_{j+2}-2c_{j+1}+c_j|.
```

Indeed the second derivative uses these second differences as Bernstein coefficients times $m(m-1)$. Subtract $D/(8\cdot10^6)$ from the endpoint chord to lower bound the polynomial throughout the cell by the linear interpolation remainder. One candidate must pass at **both** ends of a given cell. The verified minimum excess over $0.9514B$ on the first 900 cells exceeds $0.0000284$. For $p\ge0.9$ use triple rail. It strictly beats the target at $0.9$, and both vanish at 1, so convexity suffices up to but excluding 1.

## 7. A finite-block upper bound

Here is an independent upper-bound argument specialized to parallel uses. It also isolates the effect of fluctuations in the number of survivors. It uses the sector comparison of [Pirandola, Appendix C](https://arxiv.org/abs/2611.29650v2) and the [Wilde–Tomamichel–Berta privacy test](https://arxiv.org/abs/1602.08898). Details are given to make explicit how a test on the laboratories bounds a classical key.

Let $D$ be the key alphabet size and $\epsilon$ the trace distance (half trace norm) to a uniform identical key independent of Eve and the transcript. Define

```math
U(n,m,k)=\log\frac{\binom nk}{\binom mk}.
```

For any pure probe of $n$ parallel channel uses, even entangled across uses, followed by LOCC, for every real $t$,

```math
1-\epsilon \le
\sqrt{\Pr\{U(n,M,K)>t\}}+(n+1)\sqrt{2^t/D}.                     \tag{12}
```

Here $M$ has the input's total occupation distribution and $K\mid M=m\sim\mathrm{Bin}(m,\eta)$. In particular one can replace the probability by its maximum over fixed $m$. This is a finite-block assertion for parallel transmission. The single-letter capacity reduction is used only for the asymptotic adaptive conclusion.

**Test.** Keep all private local purifying registers, defer the final key measurements, and put copies of public messages in Eve's registers as well as in the laboratories. Tracing out Eve implements an LOCC map including the local shields. The resulting purification has the form $`\sum_{ij}|ij\rangle|\omega_{ij}\rangle`$ with subnormalized vectors on the joint shield and Eve. Purify the ideal Eve marginal as $|\tau\rangle$ on the shield and Eve, enlarging local shields as necessary. By the purification formula for fidelity applied separately to each matching classical block, there are shield unitaries $W_i$ such that the overlap with

```math
D^{-1/2}\sum_i |ii\rangle W_i|\tau\rangle
```

is the root fidelity of the measured classical-key states including Eve, at least $1-\epsilon$ by the trace distance–fidelity inequality. The projection onto the range of $`|z\rangle\mapsto D^{-1/2}\sum_i |ii\rangle W_i|z\rangle`$ on the laboratories thus passes with probability at least $(1-\epsilon)^2$. On a normalized product vector with local key components $`a_i,b_i`$, its projected norm is at most $`D^{-1/2}\sum_i\|a_i\|\|b_i\|\le D^{-1/2}`$. Convexity covers separable states. Pulling back through LOCC gives an effect $0\le T\le 1$ on the initial shared output with $\mathrm{Tr}T\sigma\le1/D$ for every separable $\sigma$.

**Symmetrization.** Average the input density operator over all tensor products of sign flips and all site permutations. This gives a mixture of uniform weights with the original weight law. The output from a purification of this average suffices to obtain the original shared output by LOCC. Indeed one purification is the coherent sum of the transformed original probes with orthogonal flags held by Alice. She measures the flag and Bob undoes the corresponding unitary by channel covariance. All purifications of the average differ only by local isometry on Alice's side, allowing local extensions. Thus we can pull back the test once more to the canonical purification with identical set labels on reference and input. Denote its shared output by $\rho$.

**Sector comparison and truncation.** Pinch on both local weights $m,k$. The resulting sector has probability $\Pr(M=m,K=k)$ and normalized state $\tau_{mk}$ obtained from the uniform coherent sum of triples $(S,T',S\setminus T')$ for $T'\subseteq S$, $|S|=m$, $|T'|=k$, by tracing the third register. This follows directly by expanding the loss isometry.

For each sector take the product of the uniform local superpositions of $m$-sets and $k$-sets with phases $`\exp(i\sum_{s\in S}\theta_s)`$ and $`\exp(-i\sum_{j\in T'}\theta_j)`$, respectively, and average the projector over independent uniform phases. Call the separable result $\sigma_{mk}$. Terms with different signed incidence differences are orthogonal blocks after averaging. The blocks with nonnegative difference correspond precisely to $T'\subseteq S$, and sum to $2^{-U(n,m,k)}\tau_{mk}$. Therefore $`\tau_{mk}\le 2^{U(n,m,k)}\sigma_{mk}`$ in the positive semidefinite order.

Let $P$ project onto the weight pairs with $U\le t$. For a positive matrix $A$ the pinching inequality $`A\le r\sum_b P_b A P_b`$ for $r$ orthogonal exhaustive projections follows from Cauchy–Schwarz applied to $`\sum_b A^{1/2}P_b|z\rangle`$. Apply it to $P\rho P$ with at most $(n+1)^2$ projections. The comparison above gives

```math
P\rho P\le (n+1)^2 2^t \sum_{m,k}\Pr(M=m,K=k)\sigma_{mk}.
```

In the Hilbert–Schmidt norm split $T^{1/2}\rho^{1/2}$ by inserting $P+(1-P)$. The first summand has norm at most $(n+1)\sqrt{2^t/D}$, the second at most $\sqrt{\mathrm{Tr}(1-P)\rho}$. This proves (12).

**Consequences.** Uniformly in $m,k$,

```math
U(n,m,k)=nF(m/n,k/n)+O(\log(n+1)),\qquad
F(a,b)=h(b)-a h(b/a),
```

with the continuous value at $a=0$. The estimate follows by bounding $\binom rs$ between $2^{rh(s/r)}/(r+1)$ and $2^{rh(s/r)}$ using the binomial mode. Since $F(a,\eta a)=f_p(a)$, continuity and binomial concentration show that rates above $B$ force $\epsilon\to1$ exponentially for parallel probes. For copies of $\rho_x$ the corresponding threshold is $f_p(x)$, since $M/n$ also concentrates at $x$. Taking the optimized asymptotic value gives the upper bound in (1).

More precisely, for fixed $`0<p<1`$, fixed $`0<\epsilon<1`$ and any sequence of parallel protocols of error at most $\epsilon$,

```math
\limsup_{n\to\infty}\frac{\log D_n-nB(p)}{\sqrt n}
\le |\log p|\sqrt{\frac{x_*p}{\eta}}\,
       \Phi^{-1}(2\epsilon-\epsilon^2),                           \tag{13}
```

where $\Phi$ is the standard normal distribution function. To see this, fix $s$ above the right side and set $t=nB+s\sqrt n$. Consider any sequence $m_n$ maximizing the conditional tail in (12) and pass to a subsequence on which $m_n/n\to a$. If $`a\ne x_*`$, strict concavity gives a linear gap and the tail vanishes. Otherwise, centering $U$ at $`nf_p(m_n/n)`$ and dividing by $\sqrt n$ gives a centered Gaussian limit. Indeed Taylor expand in the second variable around $\eta m_n/n$. The remainder after scaling is $o_{\Pr}(1)$ since the second derivative is bounded in a neighborhood, and the binomial central limit theorem gives variance

```math
x_*\eta p\,[\partial_bF(x_*,\eta x_*)]^2
   =x_*p(\log p)^2/\eta,
```

using $`\partial_bF(x_*,\eta x_*)=\log[(1-\eta x_*)/(px_*)]=-\log(p)/\eta`$. Since $`nf_p(m_n/n)\le nB`$, the limiting upper tail is strictly less than $(1-\epsilon)^2$. If the left side of (13) exceeded $s$, on a subsequence the second term of (12) would vanish, a contradiction. Let $s$ decrease to the stated threshold. This is a one-sided estimate around the sector upper bound. It does not assert that the bound is attained or that (13) governs finite adaptive protocols.
