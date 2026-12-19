# Joining critical three-dimensional arms with a polynomial loss

**PC-90130 · Partial result.** I obtain a bound uniform in the outer radius and a near-equality theorem for growing thin annuli. I do not prove a positive constant uniform in both radii or exhibit a sequence on which the joining ratio tends to zero.

## 1. Results

Use independent nearest-neighbour bond percolation on $\mathbb Z^3$ at $`p_c=\inf\{p:\mathbb P_p(0\leftrightarrow\infty)>0\}`$. Write $\Lambda_r=[-r,r]^3\cap\mathbb Z^3$, $`S_r=\partial\Lambda_r=\{\|x\|_\infty=r\}`$. Let $\pi(r)=\mathbb P(0\leftrightarrow S_r)$, $\pi(0)=1$, and $`a(m,n)=\mathbb P(S_m\leftrightarrow S_n)`$. Stopping at first arrival and, for the annulus, starting at the last inner visit gives exactly the restricted events of the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1678). Define

```math
 R(m,n)=\frac{\pi(n)}{\pi(m)a(m,n)},\qquad
 H(r)=\sum_{j=0}^r\pi(j),\qquad f(r)=r\pi(r).
```

All constants below are absolute for this model. Symbols $c,C$ may change between displays.

**Theorem.** For all integers $1\le m\le n$,

```math
 \quad 1\ \ge\ R(m,n)\ \ge\ c\,m^{-9/7}.\quad \tag{1}
```

More precisely, if $\pi(r)\le C r^{-\alpha}$ with $0\le\alpha\le 1/2$, then the exponent $9/7$ can be replaced by

```math
 \beta=2-\frac{5}{7-4\alpha}.
```

A positive such $\alpha$ is supplied by [Feng, Theorem 1](https://arxiv.org/pdf/2612.24674v1). The version (1) uses no power-law upper bound.

For $1\le h\le m$ there are the stronger estimates

```math
 R(m,m+h)\ge\frac{\pi(m+h)}{\pi(m)}\ge c\,h^{-1/2},
 \qquad
 \boxed{\quad 1-\frac{\pi(m+h)}{\pi(m)}
       \le C\left(\frac{H(h)}{H(m)}\right)^{\eta} \quad} \tag{2}
```

for some $`\eta>0`$. In fact $c/\sqrt{H(h)}$ works for $2h\le m$. In particular **the ratio tends to one** whenever $H(h)=o(H(m))$, including
$h=o((\log m)^{1/(1-\alpha)})$ as $m\to\infty$. For $h=0$ the ratio is one. The exponent $\eta$ proved below is small. There is also a useful consequence for a sequence of radii satisfying $H(m)\le C_0 f(m)$. For every fixed $`A>1`$, the joining ratio on that sequence is bounded below uniformly for $m\le n\le A m$, with a constant depending on $A,C_0$.

A further conclusion is a sufficient condition in terms of a spatial average of the usual unrestricted two-point function. Set

```math
 B(m)=\sum_{4m\le\|z\|_\infty\le5m}\mathbb P(0\leftrightarrow z).
```

Then

```math
 \inf_{n\ge m} R(m,n)\ \ge\
 c\,\frac{B(m)}{m^2\pi(m)H(m)}. \tag{3}
```

In particular a lower bound $B(m)\ge c m^3\pi(m)^2$ together with $H(m)\le C m\pi(m)$ would suffice. Neither estimate is assumed in (1) or (2).

The first and last visits to $S_m$ allocate the initial arm to edges with an endpoint in $\Lambda_{m-1}$ and the final arm to edges with both endpoints outside $\Lambda_{m-1}$. This proves $R\le1$. For lower bounds we will use large finite boxes and **unrestricted** connections there. All events used to upper bound a connection by a one-arm probability only require a first hit. We never condition on shell contacts and then reuse their tested bonds as fresh ones.

## 2. Tools and a path estimate

We use the finite-graph path comparison of [Feng, §2, proof of Theorem 2, especially pp. 4–6](https://arxiv.org/pdf/2612.24674v1). An appendix below gives a self-contained derivation using a parity count for the choice of path. We state the path-indexed form needed for averaging. For independent bond states on a finite graph, conditional on $o\leftrightarrow A$ of positive probability, $o\notin A$, there is a distribution $\mu$ on simple paths from $o$ stopped at $A$, **common to all targets** $T$, with

```math
 \mathbb P(o\not\leftrightarrow T\mid o\leftrightarrow A)
 \le \int \mathbb P(\gamma\not\leftrightarrow T)^{1/3}\,d\mu(\gamma).
 \tag{4}
```

Consequently the conditional success probability is at least
$`\tfrac13\int\mathbb P(\gamma\leftrightarrow T)\,d\mu(\gamma)`$. All integrands use unconditioned bonds. A source set can be used by attaching a new root to its members with probability-one edges. Tests from a path in that graph dominate tests from any portion in the original graph.

The maximum in the statement of Feng's theorem alone would not permit moving a sum inside the bound. The relevant step is his inequality on p. 6 *before* averaging the sampled path. When $o=0,A=S_r$ in a centred cube we can average $\mu$ over signed coordinate permutations, since (4) holds for every transformed target. A specified face then receives at least $1/6$ of the endpoint mass, allowing ties.

We also use Harris association and the BK inequality for increasing events. Here are short proofs of the versions used. Association follows by conditioning on the last bit, applying induction to conditional covariances and using that both conditional means increase in that bit. In particular increasing and decreasing functions have nonpositive covariance. For BK, let $E\circ F$ mean that disjoint open edge sets witness $E,F$. For an edge of probability $p\le1/2$, let $`E_i,F_i`$ be the sections and $`D_{ij}=E_i\circ F_j`$. The zero section of $E\circ F$ is $D_{00}$, and its one section is contained in $`D_{10}\cup D_{01}`$, whose intersection contains $D_{00}$. Induction bounds the probability by
$`(1-2p)e_0 f_0+p(e_1 f_0+e_0 f_1)`$ with $`e_i=\mathbb P(E_i), f_i=\mathbb P(F_i)`$ here. This is at most $\mathbb P(E)\mathbb P(F)$, by the nonnegative difference $`p^2(e_1-e_0)(f_1-f_0)`$. Larger probabilities below one reduce to this case by replacing a bit by an OR of sufficiently many independent bits. Disjoint witnesses lift, and continuity handles probability one.

**Counting hits.** Take vertices $z_i$ indexed by a consecutive integer interval of span at most $L$, with $`\|z_i-z_j\|_\infty\ge |i-j|`$. For a common target $T$ suppose

```math
 \max\{\mathrm{dist}_\infty(z_i,T),\mathrm{dist}_\infty(z_j,T)\}
       \ge \lceil |i-j|/2\rceil .
```

In any subgraph of the lattice write $`q_i=\mathbb P(z_i\leftrightarrow T)`$, $`N=\sum_i 1_{\{z_i\leftrightarrow T\}}`$. Then

```math
 \mathbb E N^2\le 9H(L)\sum_i q_i,\qquad
 \mathbb P(N>0)\ge\frac{\sum_i q_i}{9H(L)}. \tag{5}
```

Indeed, when both hit, wire $T$ to a terminal and use a tree joining the two starts to that terminal. If the two branches meet before $T$, one branch travels at least $\lceil |i-j|/2\rceil$ from its start, disjointly from the other start's full connection. If they meet only at the terminal the distance hypothesis suffices. Thus BK bounds the joint probability by $`(q_i+q_j)\pi(\lceil |i-j|/2\rceil)`$. For a fixed index each positive rounded distance occurs at most four times. Sum the ordered pairs and use Cauchy–Schwarz. Finite exhaustion also gives (5) for unrestricted connections.

One application, valid for $1\le t\le m,\ h\ge1$, is

```math
 \frac{\pi(m+h)}{\pi(m)}
 \ \ge\ \frac{(t+1)\pi(t+h)}{162H(t)}. \tag{6}
```

In (4) condition on the arm to $S_m$. Orient a path endpoint to have first coordinate $m$. On this path choose one vertex at each first coordinate $m-i,\ 0\le i\le t$. For $`T=\{x_1=m+h\}`$ in a sufficiently large cube, $q_i\ge\pi(i+h)/6$ by the positive first face of the radius $i+h$ cube around that vertex. Every such hit gives a test hit of $S_{m+h}$. Apply (5) then (4). Using only the endpoint instead gives $\pi(m+h)/\pi(m)\ge\pi(h)/18$.

For the consequence concerning $H(m)\le C_0 f(m)$, let $t=\lfloor m/2\rfloor$ for $m\ge2$ and take steps of size $1\le h\le t$ starting at any radius $r\ge m$. Equation (6), used with base $r$ and the **same** $t$, gives
$\pi(r+h)/\pi(r)\ge m\pi(m)/(324H(m))$. At most $\lceil 3(A-1)\rceil$ such steps suffice. The case $m=1$ follows from the endpoint bound.

## 3. Averaging towards a face

We record the elementary critical lower bound. The expected number of open exits of $\Lambda_r$ accessible from zero inside it is

```math
 \phi_p(r)=p\sum_{x\in S_r}\#\{y\sim x:y\notin\Lambda_r\}
           \mathbb P_p(0\leftrightarrow x\text{ inside }\Lambda_r).
```

If this is less than one, cutting a simple long arm at its first exiting edge and applying BK bounds its probability at radius $`N>r+1`$ by $`\phi_p(r)\mathbb P_p(0\leftrightarrow S_{N-r-1})`$. Indeed the remaining path must reach distance $N-r-1$ from its new starting point and has a witness disjoint from the initial segment and exit edge. Iteration rules out percolation. Continuity in $p$ therefore gives $`\phi_{p_c}(r)\ge1`$ (also immediate if $p_c=1$). Hence each shell contributes at least $1/3$ to the unrestricted two-point sum. In particular $B(m)\ge m/3$. On $S_{2r+1}$, disjoint radius $r$ cubes give $\mathbb P(0\leftrightarrow x)\le\pi(r)^2$, so $\pi(r)\ge c/r$. This is the argument of [Feng, §5](https://arxiv.org/pdf/2612.24674v1).

Suppose $n\ge 2m$ and set $`F=\{z\in S_n:z_1=n\}`$. By symmetry
$\mathbb P(F\leftrightarrow S_m)\ge a(m,n)/6$. Apply (4) from a new root attached to $F$ to condition on this event. For **every** finite set $`X\subset\{x_1\le0\}`$, in a sufficiently large box,

```math
 |X|\pi(n)\ \ge\ \frac{a(m,n)}{18}
   \int\sum_{x\in X}\mathbb P(x\leftrightarrow\Gamma)\,d\mu(\Gamma). \tag{7}
```

Here $\Gamma$ is the lattice portion of a path from the root to $S_m$, and the tests on the right discard the new root. Indeed any connection from $x$ to the root reaches $F$, hence travels at least $n$ from $x$. Multiplying the conditional lower bound by the conditioning probability and summing gives (7). This choice of half-space avoids any comparison of $\pi(n)$ and $\pi(n-O(m))$.

On $\Gamma$ choose $`y_j\in S_j`$, $m\le j\le2m$, and take $`X=\Lambda_{7m}\cap\{x_1\le0\}`$. For each $x$ use (5) with target $x$ and starts $y_j$ (the distance condition follows by the triangle inequality). For each $y_j$, displacements $z$ on the negative first faces of shells of radii $4m,\ldots,5m$ have $y_j+z\in X$. They contribute at least $B(m)/6$ by symmetry in infinite volume. For finite boxes the same bound holds with $B(m)$ restricted to connections inside a centred cube of radius $D\ge5m$, if all its translates by $y_j$ fit. Thus (7), followed by $D\to\infty$, gives (3) for $n\ge2m$. For $`n<2m`$, use disjoint cubes of radii $2m,m$ at the two ends to get $B(m)\le C m^3\pi(2m)\pi(m)$. Since $H(m)\ge m\pi(m)$ and $R(m,n)\ge\pi(2m)/\pi(m)$, (3) follows here too. In particular,

```math
 R(m,n)\ge \frac{c}{f(m)H(m)}. \tag{8}
```

## 4. A second lower bound from transverse connections

Equation (8) is weakest when both $f(m)$ and $H(m)$ are large. The idea now is to use the many opportunities for a path to grow a transverse branch at some intermediate scale. A single such branch can simultaneously witness many translated connections.

We first give a geometric observation. Let $D,P$ be finite nearest-neighbour walks and project onto any two signed coordinate axes. If their projected end-to-end displacements are $v,w$, then

```math
 \#\{p-d:p\in P,\ d\in D\}\ \ge\ |\det(v,w)|. \tag{9}
```

Here is a discrete proof which counts only vertex differences. Write the projected points of the two walks as $`d_b,p_a`$ and suppose $v,w$ are independent. Work modulo the planar integer lattice spanned by $v,w$. There are $|\det(v,w)|$ residue classes. For example, the Euclidean algorithm using integer row operations of determinant $\pm1$ puts the columns in triangular form, after which reduction along the two columns gives the product of the absolute diagonal entries.

Map the rectangular grid of indices $(a,b)$ to $`p_a-d_b`$. Every parameter square maps to a positively or negatively oriented unit square, or collapses to a walk whose oriented edge counts cancel. Count the noncollapsed squares with sign, grouping them by the residue of their lower left corner. The total signed count is

```math
 \sum_{a,b}\det(p_{a+1}-p_a,-(d_{b+1}-d_b))=\det(w,-v)\ne0 .
```

On the other hand their total oriented boundary is zero modulo the lattice. Interior edges cancel in pairs, and opposite boundary walks agree up to the periods $w,-v$ with reversed orientation. Here edges are counted by the residue of the initial point in the positive orientation and by axis, even if endpoints become identified. Thus the signed counts for adjacent square residues agree, by reading the coefficient of their common edge. The two coordinate steps generate the quotient, so all counts are the same and nonzero. Every residue occurs as a corner $`p_a-d_b`$, proving (9).

We claim for $n\ge2m,\ 1\le t\le m/10$ that

```math
 R(m,n)\ge c\,\frac{t}{m^2}
                  \left(\frac{t\pi(10t)}{H(t)}\right)^2. \tag{10}
```

In (7) take

```math
 X=\{-15t,\ldots,0\}\times[-4m,4m]^2\cap\mathbb Z^3.
```

Fix the path $\Gamma$ in that formula, and let $y\in S_m$ be its inner endpoint. In reverse order take its initial piece up to first displacement $t$ from $y$, denoted $G$. This exists since $n\ge2m$. In particular $G\subset y+\Lambda_t$.

For $x\in X$, lower bound the test $\mathbb P(x\leftrightarrow G)$ by first requiring the arm from $x$ to $x+S_{m+9t}$ and applying (4) there. More explicitly we lower bound by the joint probability of the two events. Use identically translated centred boxes and the same symmetric path distribution translated by $x$, with the larger box of (7) containing all of them. We obtain

```math
 \sum_{x\in X}\mathbb P(x\leftrightarrow\Gamma)
 \ \ge\ \frac{\pi(m+9t)}3\int
         \sum_{x\in X}\mathbb P((x+\delta)\leftrightarrow G)\,d\nu(\delta).
 \tag{11}
```

The paths $\delta$ go from zero to $S_{m+9t}$. Tests on the right may be restricted to $y+\Lambda_{6t}$, meaning we use just those vertices of $x+\delta$ in this cube. For instance take the centred boxes to have radius $20m$, so this restriction fits for every $x$. Thus the tests can all be evaluated on **one** fresh configuration in $y+\Lambda_{6t}$.

Put $b=y_1+8t$. Retain paths ending on the first-coordinate face with the sign of $b$ (choose positive at zero), of mass at least $1/6$. Such a path reaches first coordinate $b$, and from there still travels at least $t$ in that coordinate. Take a piece $D$ from that level until first displacement $t$ in sup norm. Then

```math
 y_1+7t\le d_1\le y_1+9t\quad(d\in D).
```

In particular every difference $p-d$ with $p\in y+\Lambda_{6t}$, $d\in D$, belongs to the *same* $X$ used in (7). The level $b$ is allowed to depend on $y$, whereas $X$ was fixed in advance.

Choose signed coordinate axes $i,j$ so the displacement of $D$ projects to $v=(t,v_j)$ with $0\le v_j\le t$. These signed coordinates are used only for constructing a transverse walk and for (9). On $G$ choose $z_k$ at displacement $k$ from $y$ for $0\le k\le t$. Let $T$ be the union, over $k$, of the parts of the faces of $`z_k+\Lambda_{5t}`$ on which displacement in signed $j$ is $5t$ and displacement in signed $i$ is nonpositive. All of $T$ is at distance at least $3t$ from every $z_k$. Each $z_k$ hits $T$ within $y+\Lambda_{6t}$ with probability at least $\pi(5t)/12$, since the six faces can each be split into two halves along a transverse coordinate, making twelve congruent sets covering the shell. By (5), with probability at least
$c t\pi(5t)/H(t)$ some $z_k$ hits $T$ there.

On this event take any witnessing open path $P$. Its displacement satisfies $w_j\ge3t$ and $w_i\le2t$, even if it hits another vertex's half-face. Thus $\det(v,w)\ge t^2$. By (9) at least $t^2$ different translates $x+D$, $x\in X$, meet $P$. Each gives a successful test in (11), because $P$ starts on $G$. This uses no assumption about the path shapes or the openness of $D$. Taking expectations and inserting (11) in (7), with $|X|\le Ctm^2$, gives

```math
 R(m,n)\ge c\,\frac{t}{m^2}\,
 \frac{\pi(m+9t)}{\pi(m)}\frac{t\pi(5t)}{H(t)} .
```

Now (6) with $h=9t$ gives (10).

### Optimization

Set $u(r)=f(r)/H(r)$ and $M=\max_{1\le r\le m} r u(r)^2$. Thus $c\le M\le m$ by $r=1$ and monotonicity of $\pi$. Equations (8) and (10) give, for $n\ge2m$,

```math
 R(m,n)\ \ge\ c\max\left\{\frac{1}{f(m)H(m)},\frac{M}{m^2}\right\}. \tag{12}
```

Indeed take $t=\lfloor r/10\rfloor\ge r/20$ for $r\ge10$, so $t\pi(10t)/H(t)\ge u(r)/20$. For smaller $r$ the first term alone suffices.

To see why the maximum over all scales helps, put $l=\lceil M\rceil$. For $`k>l`$,

```math
 \log\frac{H(k)}{H(k-1)}
 \le 2\frac{\pi(k)}{H(k)}
 \le 2\sqrt M\, k^{-3/2}.
```

Their sum is at most $4\sqrt{M/l}\le4$. Hence $H(m)\le e^4 H(l)\le C M^{1-\alpha}$ under the upper bound in §1, including $\alpha=0$. Also $f(m)\le H(m)\sqrt{M/m}$. Thus the first term in (12) is at least
$`c\sqrt m\, M^{-5/2+2\alpha}`$. If $M\ge m^{5/(7-4\alpha)}$ use the second term, otherwise the first. This proves the claimed exponent. For $`n<2m`$, simply use $\pi(n)\ge c/m$ and $\beta\ge1$. This proves (1).


## 5. Failure to extend across a thin annulus

The following argument controls many extension attempts near the end of a fixed path. Their test boxes overlap. The key is to truncate later tests just before the region of earlier tests and to account for the lost probability at each truncation separately.

Let $1\le h\le m$. In (4) condition on reaching $S_m$, orient any fixed path endpoint to have first coordinate $m$, and choose path vertices $z_i$ of first coordinate $m-i$ for $0\le i\le m$. We want a connection to the plane $x_1=m+h$. All tests below fit inside $\Lambda_{5m}$, and success implies a hit of $S_{m+h}$.

Let $K=1024$, $L_0=h$, and let $L_k$ be the first integer with $`H(L_k)\ge K H(L_{k-1})`$. These scales exist by the harmonic lower bound in §3, and

```math
 K\le H(L_k)/H(L_{k-1})\le K+1 .
```

Use the blocks up to $L_k\le m$. For block $k\ge1$, write $U=L_{k-1}$, $V=L_k$. Test indices $8U\le i\le V$. For $0\le d\le V+h$, let $E_i(d)$ be the event of a path from $z_i$ to the plane of first coordinate $`(z_i)_1+d`$, with first-coordinate displacement in $`[-(V+h),d]`$ and both transverse displacements bounded in absolute value by $V+h$. Its probability $q(d)$ is independent of $i$, nonincreasing in $d$, and

```math
 \pi(d)/6\le q(d)\le \pi(d)
```

by first-face symmetry and distance. The full test is $E_i(i+h)$. Let $N_k$ count successes, $D_k$ be the event of no success through block $k$, $`p_k=\mathbb P(D_k)`$, with $D_0$ certain.

We have

```math
 \mathbb E N_k\ge [H(V)-9H(U)]/6\ge H(V)/8,\qquad
 \mathbb E N_k^2\le9H(V)^2. \tag{13}
```

For the first inequality sum $\pi(i+h)$, using $H(9U)\le9H(U)$. For the second enlarge the tests to unrestricted connections to the common plane, whose individual probabilities are bounded by $\pi(i+h)$. The farther start has distance at least $|i-j|$ to that plane, so (5) applies. Since $N_k^2$ is increasing, Harris gives
$`\mathbb E[N_k^2;D_{k-1}]\le9H(V)^2p_{k-1}`$.

**The truncation estimate.** We claim

```math
 \mathbb E[N_k;D_{k-1}]
 \ge \frac{H(V)}8 p_{k-1}-
       5\sum_{s=1}^{k-1}H(L_s)p_{s-1}. \tag{14}
```

For a fixed $i$ put $d_0=i+h$, $`d_s=i-4L_s`$, $`1\le s<k`$. These are positive decreasing distances. The events $`E_i(d_s)`$ increase with $s$. For $s\ge1$ the truncated event uses only vertices with first coordinate at most $m-4L_s$. All tests through block $s$ use only vertices with first coordinate at least $m-3L_s$, since $i\le L_s$ there and $h\le L_s$. Therefore $`E_i(d_{k-1})`$ is independent of $D_{k-1}$, with the $k=1$ case trivial. The difference $`E_i(d_s)\setminus E_i(d_{s-1})`$ is independent of $D_{s-1}$, including the vacuous $s=1$ case. Subtract the differences from the last truncated event and use $`D_{k-1}\subset D_{s-1}`$ in each subtraction. The loss summed over $i$ for index $s$ is at most

```math
 p_{s-1}\sum_{i=8U}^V [q(i-4L_s)-q(i+h)]
 \le 5p_{s-1}L_s\pi(L_s)
 \le 5p_{s-1}H(L_s).
```

The shifted sums cancel except for at most $4L_s+h$ positive terms, all at arguments at least $4L_s$. This proves (14). In particular no independence is asserted for the full overlapping tests.

With $`p=p_{k-1}>0`$, write $`b_k=5\sum_{s=1}^{k-1}K^{s-k}p_{s-1}`$. By Cauchy–Schwarz, (13)–(14) give

```math
 p-p_k\ge\frac{(p/8-b_k)_+^2}{9p}
             \ge \frac{p}{576}-\frac{b_k}{36}.
```

For $p=0$ the resulting upper recurrence for $p_k$ also holds. Set $\lambda=1-1/1152$. Inductively $p_k\le\lambda^k$, since after dividing the upper recurrence by $\lambda^{k-1}$ its right hand side is at most

```math
 1-\frac1{576}+\frac{5}{36\lambda(K\lambda-1)}
 \ \le\ \lambda.
```

This uses $\sum_{r\ge1}(K\lambda)^{-r}=1/(K\lambda-1)$.

Take $k$ maximal with $L_k\le m$, possibly zero. Then $`H(m)/H(h)<(K+1)^{k+1}`$. For every test path the chance of missing $S_{m+h}$ is at most $p_k$. Returning to (4) and using nesting of origin arms proves the second bound in (2) with

```math
 C=\lambda^{-1/3},\qquad
 \eta=-\frac{\log\lambda}{3\log(K+1)}.
```

The stated logarithmic range follows from $H(m)\ge c\log(m+2)$ and $H(h)\le C h^{1-\alpha}$.

To see the first bound in (2), for $2h\le m$ either $H(m)/H(h)$ is sufficiently large to give a lower bound $1/2$ by the result just proved, or $H(m)\le C H(h)$. In the latter case (6) with $t=\lfloor m/2\rfloor$ gives $c f(m)/H(h)$, while $\pi(m+h)\ge c/m$ gives $c/f(m)$ for the ratio. Take their geometric mean. For $`m/2<h\le m`$ use the endpoint bound $\pi(h)/18\ge\pi(m)/18$ together with $c/f(m)$, giving $c/\sqrt m\ge c'/\sqrt h$.

## 6. Scope and comparison

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1678) gives the uniform elementary lower bound $`\max(p_c^{n-m},p_c^{3m})`$. Equations (1) and (2) give polynomial instead of exponential losses in the two diverging parameters, and (2) rules out a vanishing ratio whenever $H(m)/H(n-m)$ is sufficiently large. In particular along any counterexample sequence one would need $n-m\ge c(\log m)^{1/(1-\alpha)}$ eventually. The constants do not identify a numerically useful threshold.

[Feng, §6](https://arxiv.org/pdf/2612.24674v1) asks the constant-cost question. The arguments above use his finite-graph comparison and the classical lower bound from his §5. His polynomial upper bound is used only for the indicated refinements. [Basu and Sapozhnikov, (A2) and Lemma 3.2](https://arxiv.org/pdf/1603.06884v2) treat more general sets in restricted domains on fixed-width slabs. No uniformity in slab width is used here. [Demin's abstract](https://doi.org/10.5281/zenodo.25143778) also reports path comparison and one-arm decay. No result of that work is required.

The polynomial loss in (12) can still tend to zero. In particular the averaged two-point lower bound needed to turn (3) into a constant is unproved here. The argument does not decide the question for general widely separated radii.


## Appendix. Derivation of the common path law in (4)

This appendix supplies the finite-graph input so the polynomial estimate and the $H$-based bounds can be read independently of the preprint. The comparison, the use of two colours and the cubic interpolation are due to [Feng, §2](https://arxiv.org/pdf/2612.24674v1). We use a parity representation for the sampling step and give the resampling argument behind the conditional correlation inequality of [van den Berg, Häggström and Kahn, Theorem 2.1](https://arxiv.org/abs/math/0408176).

### A. Sampling by parity

Split vertices into deterministic trees with separate ports for incident edges, making all degrees at most three. For example use a chain with one port per vertex and one additional vertex for attachment of a terminal leaf. Represent $o$ and each member of $A$ by such leaves, and represent $T$ by the union of its vertex gadgets excluding terminal leaves. All original connections are preserved. At the end project the path, stop at the first original member of $A$, and erase loops. Every vertex of this last path has a gadget visited by the sampled path, so the projection can only increase the miss probability on the right of (4).

In the split graph, given an open connection, choose uniformly a subset of open edges with odd degree at $o$, unrestricted parity on $A$, and even degree elsewhere. A simple open route shows feasibility. The component of $o$ in this subset is a path to $A$, since its internal degrees are two. This sampling is independent of which target we want to test.

For an open graph with $E'$ edges on vertex set $V$, the number of allowed subsets is

```math
 2^{\,|E'|-|V|+|A|+k_0},
```

where $k_0$ counts components missing $A$. Indeed the parity equations are over the two-element field, and a sum of their rows vanishes precisely when the selected vertices are a union of whole components missing $A$. This gives the rank and the count. For a specific open route of length $l$, require all its edges in the subset. This prescribes the whole route by the degree bound. On deleting those edges the remaining parity constraints are homogeneous off $A$. Write $S$ for the route vertices except its last one. Here the deletion leaves the vertex set in place. The number $k_0$ increases by precisely the number $b$ of remaining components meeting $S$ and missing $A$, since restoring the route attaches all these to $A$. Thus the route has conditional sampling probability $2^{b-l}$. Given that route, the other edges consequently have their independent law reweighted by $2^b$. The last leaf is isolated off the route. A hit from the route to the target only needs edges off the route, by taking the first hit from the target side. It therefore suffices to prove the following inequality for the reweighted law $Q$ and product law $P$,

```math
 Q(T\not\leftrightarrow S)^3\le P(T\not\leftrightarrow S).
 \tag{15}
```

It will hold for arbitrary finite graphs and sets, with $b$ defined as above. Averaging its cube root over the sampled route proves (4).

### B. A correlation fact for the reweighting

For $t\in A$, set $`I=\{t\leftrightarrow S\}`$, $`J=\{y\leftrightarrow S,\ y\not\leftrightarrow A\}`$ for an arbitrary $y$. We need $Q(I\cap J)\le Q(I)Q(J)$.

First consider independent edges conditioned to separate two disjoint groups of vertices, red sources and blue sources. Record each source group's reachable vertices and the open edges in those components. Given the blue record, the red record can be generated with fresh product bits on the induced complement of the blue vertices. This holds because specifying the blue record fixes its internal edges and closes every exit, leaving all exterior edges free. The same holds with the colours exchanged. Alternate these two updates, starting with all edges closed and taking all probabilities strictly between zero and one. The conditional law of the two records is stationary. From any pair, two updates with all bits closed return to the starting pair with uniformly positive probability, so the chain converges to that law by coupling. Order the red record by inclusion and the blue record by reverse inclusion. Red updates are increasing in this order and in their open bits, and blue updates are increasing in this order and in their *closed* bits. Hence the records are increasing functions of independent ordered bits and are associated by Harris, also in the limit. In particular an increasing red event and an increasing blue event in ordinary inclusion have nonpositive covariance.

Apply this to red sources $`A\cup\{r\}`$ and blue source $`b_*`$, with $`r,b_*`$ new. Independently join each vertex of $S\setminus A$ to each new source with probability $z$. Under separation, each such vertex has at most one new edge open. As $z\uparrow1$, only assignments with exactly one per vertex contribute in the limit. Indeed those have the smallest possible number of closed new edges, and all red is feasible. For fixed old edges there are $2^b$ assignments, since components touching $A$ must be red and the other components touching $S$ choose freely. The marginal on old edges thus tends to $Q$. Event $I$, tested using old edges only, is increasing in the red record. Blue reachability of $y$ is increasing in the blue record and has limiting conditional probability $1_J/2$ given old edges. The covariance inequality now gives the claimed fact. Continuity in the original edge probabilities removes the strictness restriction.

### C. Interpolation

In (15) assume first $`T=\{t\}`$ with $t\in A$. Vary the probability $x$ of one edge from $t$ to $y$. In its absence write $m_0=Q(I^c)$, $u=Q(I^c,\ y\leftrightarrow S)$ and $b_0=Q(J)/2$. The correlation fact gives $`u\ge2m_0 b_0`$. Opening the edge halves the weight precisely on $J$, while a miss survives opening only if $y$ also misses. The reweighted miss probability is therefore

```math
 M(x)=\frac{m_0-xu}{1-x b_0}.
```

The cube is convex, since

```math
 (M^3)''=\frac{6M(u-m_0 b_0)(u-2m_0 b_0+x b_0 u)}
 {(1-x b_0)^4}\ge0 .
```

At probabilities zero and one we can delete and contract the edge, respectively, mapping the sets along the contraction. The ordinary miss probability is affine in $x$, so induction on the edge count proves (15), with an isolated $t$ immediate and loops discarded.

Finally, for nonempty $T$ disjoint from $S$, identify all of $T$ into a single vertex and mark it as a member of $A$. This leaves the ordinary miss event unchanged. The weight $2^b$ can only decrease, and is unchanged on a miss. Hence the reweighted miss probability can only increase, reducing to the single-vertex case. Empty targets and targets intersecting $S$ are immediate. This completes the derivation.

## Verification scope

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 verify_all.py` in the deliverable directory. The program checks the parity sampling law and exact finite instances of (4), shell-edge allocation on a three-dimensional subgraph, the extraction of disjoint witnesses, residue coverage in (9), the extremal box and determinant inequalities, the shifted sums and recurrence in §5, and the balancing algebra. It includes four deliberately false controls. These tests are supplementary. The universal arguments are in the proof, and the computation uses no estimate of $p_c$.

