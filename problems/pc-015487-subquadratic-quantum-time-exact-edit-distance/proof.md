# Exact edit distance near its maximum

**PC-15487 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Let $n$ be the longer length, $k$ the unit edit distance and $d=n-k$ the deficit from maximum distance. For binary strings we compute $k$ in bounded-error quantum time
$\widetilde O(\sqrt{n(1+d)}+d^2)$, including unequal lengths. The algorithm needs no bound on $d$ and no working QRAM. For equal lengths we can replace $d$ in the bound by $d+b$, where $b$ counts occurrences outside a chosen two-letter alphabet in the two inputs together.

A third letter changes the complexity at the endpoint. For two length-$n$ strings with $b\le B$, even the promise $k\in\{n-1,n\}$ has quantum query complexity $\widetilde\Theta(\sqrt{n(1+B)})$. For time complexity we give a linear-length, locally computable reduction from arbitrary exact binary edit distance to testing whether ternary distance equals its maximum. The construction leaves a band of linear width around the main diagonal entirely free of matches. It works for any source alphabet by adding one symbol. Thus for the family of all fixed finite alphabets the maximum-distance test is equivalent, up to the exponent, to the general question. We also give a randomized classical reduction to the narrower two-value promise.

The results leave open the worst-case quantum time exponent. In particular, the two-value promise and the unrestricted maximum-distance test have different reductions here.

## 1. Scope and conventions

We use the character oracle and gate plus classical RAM cost model of [SODA 2024, Theorem 1.1 and model discussion](https://arxiv.org/pdf/2311.01793). The two input lengths are known. One may query a letter in superposition by XOR into a constant-size register. We charge for reversible arithmetic, all oracle calls and classical word operations, using logarithmic-size words. All alphabets are fixed. A tilde suppresses polylogarithmic factors in $2+n$. Error is at most $1/3$ on each required input, with a worst-case time cap. The empty pair takes constant time and we use $n\ge1$ below. All string intervals are zero-based and half-open.

The known small-distance bound is $\widetilde O(\sqrt{n(1+k)}+k^2)$. For a binary input promised to have $\min(k,n-k)\le D$, we can run both algorithms with the corresponding budget at $D$, amplifying each to error at most $1/6$ and taking the first completion. At least one has enough budget, and a wrong completion by either is covered by the error bound. This gives time $\widetilde O(\sqrt{n(1+D)}+D^2)$. For example, when $n-k\le n^{2/3}$ Theorem 2 alone gives time $\widetilde O(n^{4/3})$ even though $k$ can be linear. No exponent saving follows at $k=\lfloor n/2\rfloor$.

We write $u_+=\max(u,0)$. An alignment consists of diagonal steps, costing zero on equal letters and one on unequal letters, and single-coordinate steps, each costing one. Common prefixes and suffixes may be cancelled from edit distance. For a common first letter the diagonal first step costs zero and leaves the distance between the remainders. Either gap first step costs at least that distance by the triangle inequality. Reverse both strings for a suffix.

### Lemma 1. Scores of match chains

For two length-$n$ strings, take any sequence of equal-letter pairs $(i,j)$ in strictly increasing order in both coordinates. Its offsets are $z=j-i$. Let $P$ be the sum of positive increments of the offset sequence with a zero prepended and appended. Then

$$
d=\max_{\text{chains }C} (|C|-P(C)).
\tag{1}
$$

In particular $P$ dominates the range of offsets including zero. Deleting terms of the offset sequence never increases $P$.

**Proof.** An alignment with $a$ gaps of each kind and $c$ matching diagonals has cost $2a+(n-a-c)=n+a-c$. Its matches have $P\le a$, since only a gap can increase the offset. Conversely, between required matches, including the initial and final segments, use as many diagonals as possible and then gaps of just one kind. The number of offset-increasing gaps is exactly $P$, and additional matches can only help. This proves (1), with score zero available from the empty chain. Total positive and negative variation coincide on a closed walk. The range bound follows, and monotonicity under deletion follows from $(a+b)_+\le a_++b_+$. $\square$

## 2. The binary upper bound and exceptions

### Theorem 2. Time near maximum distance

For lengths $n\ge m$ the exact binary distance can be computed with

$$
\widetilde O(\sqrt{n(1+d)})\ \text{queries},\qquad
\widetilde O(\sqrt{n(1+d)}+d^2)\ \text{time}.
\tag{2}
$$

For equal lengths over a larger alphabet, (2) holds with $d+b$ in place of $d$, where $b$ counts all letters outside $\{0,1\}$ in both strings. The chosen two letters may be any distinct pair. The equal-length algorithm does not require knowing that pair.

**Run bounds.** For equal lengths let $M_t$ count matches on diagonal $j-i=t$. By (1), $M_t\le d+|t|$. Every transition $x_i\ne x_{i+1}$ for which $x_i,x_{i+1},y_i$ are all binary has either $x_i=y_i$ or $x_{i+1}=y_i$. Each exceptional occurrence spoils at most two such tests. Thus

$$
\#\text{transitions in }x\le M_0+M_{-1}+2b\le 2d+1+2b.
\tag{3}
$$

Interchange the strings for the same bound on $y$.

For unequal binary lengths with $m>0$, write $x=uv$ with $|v|=m$. Deleting $u$ first gives $m-\operatorname{ed}(v,y)\le d$. Thus $v,y$ each have at most $2d+2$ runs. Any binary string with at least $2s$ runs contains every binary word of length $s$ as a subsequence, by taking one letter from each consecutive pair of runs. If $d<m$, the prefix $u$ has fewer than $2(d+1)$ runs. Otherwise match the first $d+1$ letters of $y$ in $u$, then align its remaining letters to a subsequence of $v$ with substitutions as necessary. This costs at most $n-d-1$. Consequently $x$ has at most $4d+3$ runs when $d<m$. If $d=m$, $x$ may have arbitrarily many runs relative to $d$. Finding $2m$ runs in $x$ already certifies $\operatorname{ed}(x,y)=n-m$ by the subsequence observation and the length lower bound.

**Oracle implementation.** Return $n$ if $m=0$. For equal lengths obtain both run encodings. For unequal binary lengths enumerate the longer string first, stopping and returning $n-m$ on reaching $2m$ runs. Otherwise obtain the shorter encoding too. If no early return occurs, apply the classical [MFCS 2019 run-length algorithm](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.MFCS.2019.66), taking $O(rs\log(2rs))$ time on encodings with $r,s$ runs. All these records are classical. This external theorem is the compressed-distance subroutine used in (2).

Here are details ensuring the enumeration does not require coherent access to a growing list of positions. A transition is a marked index testable by two letter reads and their inverses. On a window of length $L$ one can find a verified marked index or report none in $\widetilde O(\sqrt L)$ time with one-sided inverse-polynomial error. For completeness, pad with unmarked indices to a power of two $Q<2L$ (or $Q=L$ for powers of two). Use a uniform sample half the time. Otherwise apply a uniform random number of Grover iterations from $0$ to $J-1$, where $J$ is the next power of two at least $2\sqrt Q$. In the two-dimensional space of uniform marked and unmarked states the two reflections rotate the starting angle $\theta$ to $(2j+1)\theta$ after $j$ iterations, where $\sin^2\theta$ is the marked fraction. For a positive fraction at most $1/2$, the mean success probability of this branch is

$$
\frac12-\frac{\sin(4J\theta)}{4J\sin(2\theta)}
\ \ge\ \frac12-\frac{1}{4J\sqrt{2/Q}}.
$$

For a larger fraction the sample branch suffices. Verify before accepting and repeat $O(\log(2+n))$ times. Reflections, index shifts and comparisons cost polylogarithmically many gates per iteration with $O(\log(2+n))$ qubits.

Starting after the last reported boundary, search successive windows of lengths $1,2,4,\ldots$, truncating at the end. In a successful window keep a verified witness and bisect to find the first mark. If the witness lies in the left half, recurse there. Otherwise search the left half, retaining the right witness if no new witness is found. The cost through a reported boundary or exhausted suffix of length $\ell$ measured from this restart is $\widetilde O(\sqrt{\ell})$, since before the last window the lengths sum to its untruncated size minus one. For $a$ reported boundaries the costs sum to $\widetilde O(\sqrt{n(a+1)})$ by Cauchy–Schwarz.

Read the first letter of each reported run. Before calling the classical subroutine merge consecutive records with equal letters, which could occur if a boundary was missed. All reported boundaries are genuine even on error branches. The run bounds and the cap therefore bound the work on every branch. With no search errors the encodings are exact. A union bound over the polynomially many searches gives the stated success probability. This proves (2). $\square$

For a test of $d=0$ under $b\le B$ at equal lengths, one can stop and reject on discovering more than $1+2B$ transitions in either string. Thus the resource bound with $d=0,b=B$ applies to both answers, with no promise on $d$.

### Further binary structure

At equal positive length, $d=0$ holds exactly for complementary words with at most one transition. Necessity follows from $M_0=0$ and (3). For sufficiency all matches must cross the transition, in just one direction per chain because crossing in both directions violates order. At most $\max |z|$ matches fit across a cut in one direction, so (1) gives zero. At unequal lengths $n>m>0$, deficit zero forces no match in any alignment pairing $y$ to a contiguous length-$m$ window of $x$. For each $j$, $x[j:j+n-m+1]$ must be constant opposite $y_j$. Overlap makes the two words opposite constants, which also suffices.

There is a stability statement even for nonzero $d$. At equal lengths define $h_t$ to count $x_i\ne x_{i+t}$ for $0\le i<n-t$. Except where $x_i=y_i$, a binary inequality forces $x_{i+t}=y_i$. Hence $h_t\le 2d+t$. We show that $x$ differs in at most $36d$ places from a word with at most one transition. Suppose $d>0$ and take $t=6d$, the case $n<t$ being immediate. Partition the full length-$t$ blocks and replace each by its letter at a common uniformly random within-block position. The expected number of transitions of the resulting full blocks is at most $h_t/t\le4/3$. With probability at least $1/3$ it is at most one. The mean replacement cost is at most

$$
\frac{2}{t}\sum_{s=1}^{t-1}h_s\le t+4d=10d
$$

by counting unlike pairs inside blocks. Some choice with at most one transition costs at most $30d$. Extend the last block over the leftover suffix. This proves the claim, and $y$ is within $37d$ of the complementary word because $M_0\le d$.


## 3. Sharp query bounds up to logarithms

We use the following adjacent-weight bound. Distinguishing bit strings of length $t$ and weights $r-1,r$ requires $\Omega(\sqrt{r(t-r+1)})$ bounded-error quantum queries for $1\le r\le t$. Here is the argument. Join the two layers $U,V$ by edges at Hamming distance one. Sum the real parts of the inner products of the algorithm's states across all edges, purifying measurements and padding branches to a common query count. The sum starts at $|E|$. At the end each term is at most $2\sqrt{2}/3$, by projecting onto the two decision outcomes, applying Cauchy–Schwarz and using error at most $1/3$. Between queries the sum is unchanged. On edge $(u,v)$ differing at $i$ a query changes its term by at most $2\|\psi_{u,i}\|\|\psi_{v,i}\|$, where these are the pre-query components on address $i$. At each vertex the incident edges have distinct addresses. Hence the total change per query is at most $2\sqrt{|U||V|}$. Now $|E|=|U|(t-r+1)=|V|r$, proving the bound.

For binary inputs and $1\le D\le m$, computing the value under $d\le D$ takes $\Omega(\sqrt{nD})$ queries. Indeed, against $y=1^m$, $d=\min(m,|x|_1)$, by choosing an optimal length-$m$ subsequence of $x$ and using the bound on the number of matches. Take $r=\lceil D/2\rceil$ in the adjacent-weight bound. This matches (2) up to logarithms. Under a promise $d=0$ alone the answer is of course known.

### Theorem 3. The last unit of distance

For $0\le B\le 2n$, deciding $d=0$ against $d=1$ at equal lengths under $b\le B$ costs $\Omega(\sqrt{n(1+B)})$ quantum queries already over three letters. The upper bound from Theorem 2 matches up to logarithms and even allows all $d>0$ on the second side.

**Proof.** For bounded $B$ use the binary argument with $D=1$. Otherwise set $t=\lfloor n/6\rfloor$, $r=\min(\lfloor B/4\rfloor,\lfloor t/2\rfloor)$ and $s=n-6t$. We can assume $n\ge12$, $B\ge4$, so $r=\Theta(B)$ and $1\le r\le t/2$. Given $t$ bits $z$ of weight $w$, let $Z$ replace its ones by the third letter $2$. Build

$$
\begin{aligned}
x&=2^r\,0^{3t-r}\, Z\,2^r\,1^{2t-r+s},\\
y&=1^{2t}\,2^r\,1^{2t-r}\,0^{2t+s}.
\end{aligned}
$$

We claim $d=(r-w)_+$. Offset $2t$ matches the initial $r$ twos and the $2t-w$ zeros of $x[2t:4t]$. This gives the lower bound by (1).

Let $p$ be the largest nonnegative offset and $-q$ the smallest nonpositive offset in a chain including its zero endpoints. Then $P\ge p+q$. Zero matches go from before cut $4t$ to after it and one matches do the reverse, so the two kinds cannot coexist. There are at most $r$ matches of twos. If a one match occurs, all matched ones of $y$ lie in $[4t+r-q,4t)$, giving at most $q-r$ of them. The score is nonpositive. Otherwise there are at most $p$ zero matches. Without any two matches the score is nonpositive, and the same holds if a two is used from $x$ outside its initial block. Such an index is at least $3t$ and its partner is below $2t+r$, forcing $q\ge r$. In the remaining case a two from the initial block forces $p\ge 2t-r+1\ge t$. All matched zeros of $x$ lie in $[4t-p,4t)$, which contains the entire $Z$ and loses at least $w$ positions. The score is at most $p-w+r-P\le r-w$.

For weights $r-1,r$ there are $3r+w\le B$ exceptional letters. Each character query costs at most two bit queries by computing and uncomputing the addressed bit. The adjacent-weight bound proves the result. $\square$

Taking $B$ linear gives a linear lower bound even for the last unit. Reading both strings gives a matching linear query upper bound in this regime. A superlinear *time* lower bound would need more than this argument.

Combining the two lower bounds gives the query complexity of exact distance under the simultaneous promises $d\le D$, $b\le B$ at equal lengths over an alphabet of size at least three. For $1\le D\le n$ and $0\le B\le 2n$ this is $\widetilde\Theta(\sqrt{n(D+B)})$. Each lower-bound family is admissible and the larger of the two bounds is within a constant factor of their sum. For $D+B\le n^{1/3}$, Theorem 2 also matches this bound in time up to logarithms.

## 4. Two padding identities

These will allow an arbitrary threshold to be put at the maximum possible distance.

### Lemma 4. Equalizing the lengths

Let $|a|=u\ge v=|b|$, $u>0$, $\Delta=u-v$, $G=4u$, $H=0^G1^G0^G$. Then

$$
\operatorname{ed}(aH,bH0^\Delta)=\operatorname{ed}(a,b)+\Delta.
\tag{4}
$$

Both lengths are $13u$. The alphabet only needs two designated distinct letters.

**Proof.** The direct alignment proves the upper bound, at most $2u$. In an optimal path, the two consumed lengths differ by at most $2u$, hence progress measured relative to the two starts of $H$ differs by at most $3u<G$.

Stop when either side first reaches progress $G$. If the other side is behind by $h$, it has $h$ zeros left in the first run. Until it reaches $G$, each such zero costs at least one to consume. Indeed, the leading side is in its ones, since it cannot reach $2G$ while the other is below $G$. The cost up to the first stop plus $h$ upper-bounds $\operatorname{ed}(a0^G,b0^G)=\operatorname{ed}(a,b)$ by finishing the lagging side with gaps. Thus by the time both have reached progress at least $G$ the path has paid at least $\operatorname{ed}(a,b)$.

Read the path backwards, now comparing $0^{G+\Delta}$ on one side with $0^G$ on the other, followed by ones. Measure backward progress relative to the ends of the two copies of $H$, so the extra $\Delta$ starts at negative progress. The same argument at backward progress $G$ charges at least $\operatorname{ed}(0^G,0^{G+\Delta})=\Delta$. The two charges are disjoint. When the first forward charge finishes both forward progresses are below $2G$, whereas the backward charge stays where at least one forward progress is at least $2G$ until the last crossing step. Equivalently, the forward interval ends at the first vertex with both progresses at least $G$, and the backward interval starts in forward order at the last vertex with both progresses at most $2G$. The former vertex satisfies the latter condition. This proves (4). $\square$

### Lemma 5. Protecting an equal-length comparison

For $|a|=|b|=m\ge1$, put $g=2m$, $U(a)=0^g1^g a0^g1^g$ and $h=4g+m=9m$. For every integer $p\ge0$,

$$
\operatorname{ed}(0^p U(a)0^p,\ 1^p U(b)1^p)
=2p+\operatorname{ed}(a,b).
\tag{5}
$$

**Proof.** Write $e=\operatorname{ed}(a,b)$. The direct alignment attains score $h-e\ge4g$. At most $4g+2m$ matches are possible. Every match uses a one from the first string's guards, a zero from the second string's guards, or a position in one of the two length-$m$ inputs. Thus any chain improving the direct score has $P<2m=g$. At such offsets no match can cross either boundary of the central $1^g a0^g$ block and its counterpart. The $g$ positions on opposite sides of each cut carry opposite letters. The two exterior portions contribute at most $g$ matches each. Deleting them from the offset sequence cannot increase $P$. The central score is at most $2g+m-e$ by (1) and common-end cancellation. This rules out improvement. $\square$

One consequence of (5) is a transfer in the reverse direction to (2). For any fixed rational $0<\alpha<1$, choose $p$ so that $n=2p+h=\Theta(m^{1/\alpha})$. The resulting binary instance has $d=h-e\in[8m,9m]$. A truly subquadratic dependence on $m$ on these inputs would therefore give a truly subquadratic general binary algorithm. In particular a bound $\widetilde O(\sqrt{n(1+d)}+d^{2-\eta})$ with $\eta>0$ on this regime would suffice when $\alpha>1/3$. The construction is local as detailed in Section 6.


## 5. A threshold at maximum distance

### Theorem 6. Shifted comparison with one new letter

Let $a,b$ have length $m\ge1$ over an alphabet $\Sigma$ containing $0,1$, and let $0\le K\le m$ be an integer. For **any** $N\ge841m$ there are length-$N$ strings $X,Y$ over $\Sigma\cup\{\#\}$, with $\#$ fresh, satisfying

$$
\boxed{N-\operatorname{ed}(X,Y)=
       (m-\operatorname{ed}(a,b)-K)_+.}
\tag{6}
$$

They have no match at $|j-i|\le10m$. When $\Sigma=\{0,1\}$, the total number of occurrences of the third letter is exactly $218m$. Each letter is determined by a constant number of interval tests and at most one source letter.

**Construction.** Retain $g,U,h$ from Lemma 5. Let

$$
L=40m,\quad R=10m,\quad W=h+2R=29m,\quad
S=2L+4g+K\in[88m,89m].
$$

Initialize $X$ to zeros and $Y$ to ones. Write each indicated string starting at the displayed coordinate. We call the two length-$L$ pairs anchors and the two length-$W$ blocks shields.

| Part | In $X$ | In $Y$ |
|---|---|---|
| Left anchor | $\#^L$ at $0$ | $\#^L$ at $S$ |
| Comparison | $U(a)$ at $4S$ | $U(b)$ at $5S$ |
| Shield | $\#^W$ at $5S-R$ | $\#^W$ at $4S-R$ |
| Right anchor | $\#^L$ at $8S$ | $\#^L$ at $9S$ |

The intervals in each string are disjoint and $9S+L\le841m$. The shields cover the other string's comparison interval with $R$ extra positions at both ends. A nonmarker match must use at least one comparison interval since the defaults differ. Its offset therefore has absolute value greater than $R$. The same is true for marker matches by the stated separations. There are $2(2L+W)=218m$ markers in total.

**Attainable score.** Use both complete anchor pairs at offset $S$ and between them the matches of an optimal comparison of $U(a),U(b)$ translated by $S$. Its internal offsets, measured relative to $S$, start and end at zero in the variation calculation. The full score is at least

$$
2L-S+h-\operatorname{ed}(a,b)=m-\operatorname{ed}(a,b)-K.
$$

The empty chain also gives zero. We next bound every positive-score chain.

**Which blocks can participate?** Put $H_0=4g+2m=10m$. At most $H_0$ nonmarker matches are possible by the same accounting as in Lemma 5. At most $2L+W$ marker matches are possible. Thus a chain of positive score has

$$
P<2L+W+H_0=119m<2S.
$$

In particular every offset is strictly between $-2S$ and $2S$. The only possible marker matches are within corresponding anchors or between the two shields. Indeed every other pair of marker intervals has starting points at least $4S-R$ apart and lengths at most $L$. Every nonmarker match lies between the left and right anchors in both coordinates. For example, if the first coordinate lies in $[4S,4S+h)$ then the second lies between $2S$ and $6S+h$. If the second lies in $[5S,5S+h)$ then the first lies between $3S$ and $7S+h$.

Write $A$ for the number of anchor matches and $p,q$ for the nonnegative and negative offset magnitudes as in Theorem 3. If one anchor pair contains $c>0$ matches then

$$
p\ge S-L+c .
\tag{7}
$$

The first such match has first coordinate at most $L-c$ relative to its block start, and second coordinate at least zero relative to its own start. A shield match forces $q\ge S-W$.

If a shield match occurs without anchor matches, the score is at most $2W+H_0-S<0$. With anchors, one pair has at least $A/2$ matches, so the score is at most

$$
A+W+H_0-(S-L+A/2)-(S-W)
\le 2L+2W+H_0-2S<0 .
$$

No shield match can occur. With no markers, a nonempty chain pays more than $R=H_0$ because the diagonal band is empty. With just one anchor pair used, (7) bounds the score by $H_0+L-S<0$. So both anchor pairs are used. A chain using both but no nonmarker matches has score at most $A/2+L-S\le2L-S<0$.

**Cost of entering and leaving the comparison.** Let the remaining middle chain consist of the nonmarker matches. Write its offsets as $S+t_1,\ldots,S+t_f$, $f>0$. Let $S+v$ be the last left anchor offset and $S+w$ the first right anchor offset. Let $\ell,r$ count the left and right matches respectively. By the endpoints inside their length-$L$ blocks,

$$
L-\ell\ge(-v)_+,\qquad L-r\ge(-w)_+ .
$$

For $v<0$ the last left match can use at most the first $L+v$ positions on the second side. For $w<0$ the first right match skips at least $-w$ positions on the first side. The positive variation up through the last left match is at least $S+v$. Consequently

$$
\begin{aligned}
v+(L-\ell)+(t_1-v)_+&\ge(t_1)_+,\\
(w-t_f)_+ +(L-r)&\ge(-t_f)_+,\\[2pt]
P+(L-\ell)+(L-r)&\ge S+P(t_1,\ldots,t_f).
\end{aligned}
\tag{8}
$$

Here the last line adds the variation between successive middle matches and discards nonnegative variation after the first right match. This charges for partial use of an anchor, even when the chain changes offset inside it.

Translate the second coordinate of each middle match by $-S$. Erase all marker blocks to the default letters and extend both strings with their respective defaults as far as needed. The translated chain is a match chain of the pair in Lemma 5, for instance with $p=2N$ after recentering both comparison starts at $p$. Indeed none of its matched letters was a marker and the two starts now coincide. Its offsets are exactly the $t_i$. By (1) and (5),

$$
f-P(t_1,\ldots,t_f)\le h-\operatorname{ed}(a,b).
$$

Adding the anchors using (8) gives
$\ell+r+f-P\le2L-S+h-\operatorname{ed}(a,b)$.
This proves (6). $\square$

**Example.** For $a=0101$ and $b=1010$ the input distance is two. At $K=1$ the constructed distance is $N-1$, and at $K=2$ it is $N$. In both cases there are no matches within forty positions of the main diagonal.

## 6. Consequences for the quantum time question

Write $\mathrm{Max}_q$ for the decision problem on two equal-length strings over $q$ letters asking whether their distance equals their length, without any promise on negative instances.

### Corollary 7. Exponent transfer

An $O(N^{2-\delta})$ bounded-error quantum time algorithm for $\mathrm{Max}_{q+1}$, $q\ge2$, gives a truly subquadratic bounded-error quantum algorithm for exact edit distance on arbitrary lengths over $q$ letters. It suffices that the test work on pairs with no matches at $|j-i|\le N/100$. It even suffices to have the time bound **only on the maximum-distance inputs**, provided the test is correct on both sides.

**Proof.** First apply (4) if necessary, recording the length difference. Use $N=841m$ in (6). Since $N/100<10m$, the band promise holds. An affirmative test says precisely $m-\operatorname{ed}(a,b)\le K$. Binary search on $[0,m]$ determines this integer in $O(\log(2+m))$ tests. Undo the known offset in (4). If a known time cap holds just on affirmative instances, cut off at it and return negative on timeout. This preserves affirmative behavior and can only help on negative instances. Independent repetitions and majority reduce the error of each adaptive test below $1/(4\lceil\log_2(2+m)\rceil)$ with $O(\log\log(4+m))$ repetitions. A union bound suffices.

The strings are virtual. Compare the queried address to the constant number of interval endpoints, subtract a public start where appropriate, compute a valid source address even on dummy branches and query into scratch. XOR the selected answer into the output and reverse the computation. If needed query both input oracles at safe addresses and select, with empty inputs handled as constants. This uses $O(1)$ source queries and $\operatorname{polylog}(2+N)$ elementary gates and classical control operations. The same applies to (4) and (5). No quantum access to a classical table is assumed. The total overhead is polylogarithmic, preserving a polynomial saving. $\square$

For every fixed alphabet, exact computation implies the maximum test for that alphabet. In the other direction Corollary 7 spends one letter. In particular a positive result for the ternary test would settle the binary time question. Quantifying over all fixed alphabets gives equivalence, including if a common saving is required across alphabets. There is no claim that a ternary test suffices for every larger alphabet.

**Changing the scale of the parameter.** Fix rational $0<\alpha\le1$. The ternary test on $b\le N^\alpha$ in time $O(N^{2\alpha-\varepsilon})$ for any constant $\varepsilon>0$ would suffice for a truly subquadratic binary algorithm. Use $N=\max(841m,\lceil(218m)^{1/\alpha}\rceil)$ in (6), so $N=\Theta(m^{1/\alpha})$. All addresses still have $O(\log(2+m))$ bits. The test here must work on the larger padded instances, whose guaranteed empty band has radius $10m$, possibly sublinear in $N$.

An additive time term $\widetilde O(\sqrt{N(1+b)})$ still allows this conclusion for $\alpha>1/3$, since $(1+\alpha)/(2\alpha)<2$. In particular, a ternary maximum test correct on both sides with time $\widetilde O(\sqrt{N(1+b)}+b^{2-\eta})$ on maximum-distance inputs alone, for fixed $0<\eta<2$, would suffice. The cutoff uses a known bound on the affirmative cases. It cannot turn a solver correct only for $d\in\{0,1\}$ into an unrestricted test.


## 7. A classical hardness result for the two-value promise

### Theorem 8. Isolating one active column

Suppose a randomized classical algorithm distinguishes $N$ from $N-1$ for ternary length-$N$ inputs in time $O(N^{2-\delta})$ with bounded error under that promise, for a constant $\delta>0$. Then balanced Orthogonal Vectors on two lists of $s$ Boolean vectors each, of dimension $p=O(\log s)$, has a bounded-error randomized classical algorithm in $s^{2-\delta'}$ time up to constant factors for some $\delta'>0$. This holds even if the string algorithm requires the empty band of Corollary 7. Thus the randomized Orthogonal Vectors hypothesis for logarithmic dimension rules out such a classical promise algorithm. The hypothesis used here says that for every constant exponent saving there exists a constant dimension multiplier for which no such randomized algorithm exists.

**Imported alignment theorem.** We use the binary unit-cost specialization of [Quadratic Conditional Lower Bounds for String Problems and Dynamic Time Warping, Definition 3.1, Claims 3.4–3.6 and Lemmas 5.2 and 5.4](https://arxiv.org/pdf/1502.01063). Here are the precise properties needed. For two lists of size $s$, the construction in Section 3.1 of that paper duplicates the first list in order, and uses a single copy of the second. For dimension $p'$ it produces binary words of lengths $O(sp')$ and computable integer constants $C,l,h$, with $h>l$, in $O(sp')$ time. Pair $(i,j)$ in the resulting $2s$ by $s$ array costs $l$ for orthogonal vectors and $h$ otherwise. The distance minus $C$ is bounded below by the minimum partial alignment cost and above by the minimum structured alignment cost. A partial alignment is a strictly increasing matching of rows to columns, charged its paired costs plus the maximum pair cost per unused column. A structured alignment assigns column $j$ to row $j+\Delta$ for a single $0\le\Delta\le s$. Specifically, the normalized vector costs are those of Claim 3.5 and the outer comparison is the last invocation of Definition 3.1. The coordinate costs in the unit case are two and four, so $h-l=2$, although only integrality and positivity of the gap are needed.

Call a column active if it has any orthogonal partner. For $s\ge2$ consider the following cases.

* With no active column, both minima equal $sh$.
* With exactly one active column, every partial alignment costs at least $(s-1)h+l$. An unused column costs $h$ because an inactive column exists. The duplication permits the cheap entry of the active column to be hit by a structured alignment, choosing the offset congruent to row minus column modulo $s$ in $[0,s)$. All its other columns cost $h$.

Thus the binary distances are exactly $E=C+sh$ and $E-(h-l)$ in these two cases. No control of either minimum is needed when several columns are active.

**Mapping the two values.** Apply Lemma 4 to the binary words, adding their length difference to $E$ to obtain $E'$. Prefix the same $h-l$ zeros to both equalized words, calling their new common length $m$. Set $K=m-E'+(h-l)-1$. If $K$ is outside $[0,m]$, return negative for this trial. This cannot happen in the two cases above. In the zero case $E'$ lies between zero and $m-(h-l)$, and in the one case $E'-(h-l)$ lies in that same interval. Formula (6) now gives deficit zero in the zero case and one in the one case. Use $N=841m$. All lengths are $O(s(p'+1))$.

**Isolation without knowing the active columns.** Append a coordinate equal to one on every first-list vector and zero on every second-list vector. Independently keep second-list columns with probability $2^{-j}$, disabling the others by changing their appended coordinate to one. Try $j=0,\ldots,\lceil\log_2 s\rceil$. With no orthogonal pair, every trial is in the zero case. If there are $a>0$ active columns originally, at $j=\lceil\log_2 a\rceil$ the chance of exactly one surviving is at least $1/8$. For $a=1$ it is one. For $a\ge2$, writing $D=2^j$, it is

$$
(a/D)(1-1/D)^{a-1}
\ \ge\ \tfrac12 (1-1/a)^{a-1}
\ \ge\ 1/(2\mathrm e).
$$

The last inequality follows from $(1+1/(a-1))^{a-1}\le\mathrm e$.

Repeat each scale 32 times independently. Truncate each promise computation at its promised worst-case bound, assigning any output on timeout, and amplify on promised inputs so the total probability of any error on such trials is at most $1/12$. Take the OR of all answers indicating deficit one. A negative instance never produces an unpromised trial. For a positive instance arbitrary answers on unpromised trials cannot undo even one correct positive trial. Failure is at most $(7/8)^{32}+1/12<1/3$. For $s=1$ check directly. The cost including construction and amplification is $\widetilde O(sp+(s(p+1))^{2-\delta})$ for $p\ge1$, giving the asserted saving. $\square$

This is a classical conditional statement. It supplies no quadratic quantum lower bound. For a quantum algorithm the adjacent-weight argument of Section 3 is unconditional, and Corollary 7 is an algorithmic implication without a hardness assumption.

## 8. What remains open

The new upper bound covers a large-distance region where the usual $k^2$ bound is quadratic. The exact formula (6) shows a limitation of trying to solve the whole problem by parameters measuring just the distance from its maximum. Even knowing that a linear-width band contains no matching diagonals does not remove that reduction. It remains possible that both the unrestricted maximum test and general exact distance admit truly subquadratic quantum algorithms. The classical promise result does not settle whether the quantum *two-value promise* suffices for general exact computation.

The accompanying checks evaluate finite instances of the identities, inequalities and reductions, including the two-amplitude recurrence for the search subroutine. The proofs of the asymptotic and quantum statements are mathematical. These checks do not certify the external theorems.

