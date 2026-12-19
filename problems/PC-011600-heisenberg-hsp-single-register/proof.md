# Single-register measurements for the prime Heisenberg group

**Partial solution to [PC-11600](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11600).** All logarithms below are natural unless a base is shown. Put $n=\log p$.

## Results and comparison

* **Algorithm for all subgroups.** Each measurement uses $\mathrm{poly}(n)$ gates. With $O(n)$ copies, the classical records can be decoded in $`O(p\,\mathrm{poly}(n))`$ classical time or $`O(\sqrt p\,\mathrm{poly}(n))`$ time with a fresh quantum computer. The search has just $p$ candidates. Only classical data survive between copies.
* **Arbitrary single-register POVMs.** For $r$ adaptive batches of sizes $t_j$, let $`D=\prod_{j=1}^r(1+t_j)`$, $`T=\sum_jt_j`$. On a uniform family of $p^2$ subgroups the success probability is at most

```math
       T/p+(2-1/p)^{1-1/D}p^{-2/D}.
       \tag{1}
```

  This gives an $\Omega(\log\log p)$ lower bound even with full classical adaptivity, and an order-tight $\Theta(\log p)$ bound without adaptivity. With at most $K\ge2$ outcomes per copy the nonadaptive order is $\Theta(n\max(1,p/K))$. For a binary output per copy, adaptivity changes the optimal order from $p\log p$ to $p$.
* **Sharp threshold for a restricted measurement class.** Allow an adaptive POVM with effects on at most two coordinates at a time in the reduced Fourier block, followed by one completely unrestricted final copy. The pairs, phases and weights may change with the entire past. For any fixed desired success $`0<\eta<1`$, the minimum worst-case sample budget is

```math
  \boxed{\quad
     \frac{n}{C}+\sqrt{\frac{Vn}{C^3}}\,\Phi^{-1}(\eta)
       +O_\eta(\log n),\qquad C=1-\log 2,\quad V=\pi^2/3-3 ,
  \quad} \tag{2}
```

  where $\Phi$ is the standard normal CDF. This holds already on the $p^2$ family and the upper bound covers the full problem. In fact the same expansion holds with paired effects on **every** copy if one can choose new axes once, before the last copy. The last measurement in this case uses only singleton effects after the block labels.
* **Cost of fixed axes.** With paired effects throughout, fixing the axes at the start adds $n/\log 2$ to (2), up to its $O_\eta(\log n)$ remainder. A matching of quadratic residues implements one reliable binary decision per extra copy.
* **Classical storage.** For the paired class, even $p^{1/200}$ samples require $\Omega(n^2)$ bits of persistent classical memory for bounded error. The algorithm matches this space order with $O(n)$ samples. The storage lower bound also applies to a larger class with uniformly bounded outcome likelihood ratios.

The open part is the time to decode in the original model. The time bounds above are exponential in the input bit length. Neither the sample lower bound nor the storage bound excludes polynomial time.

The starting point is Childs and van Dam, [*Quantum algorithms for algebraic problems*, §VII.G, especially (176)–(181) and Algorithm 11](https://doi.org/10.1103/RevModPhys.82.1) ([arXiv text](https://arxiv.org/abs/0812.0380)). The supplied Childs lecture notes, Ch. 14, (14.11)–(14.14), use the same reduction. Their efficient step acts on two copies jointly. [Radhakrishnan, Rötteler and Sen, Theorem 2](https://arxiv.org/abs/quant-ph/0503114) give a random-basis $O(\log p)$-sample method with stated implementation bounds $\widetilde O(p^2)$ for the random basis and $\widetilde O(p^4)$ for classical processing. Compared with those specific bounds, the paired construction gives polynomial in $\log p$ measurement cost and $\widetilde O(p)$ classical processing. Efficient measurements for state discrimination via approximate designs also appear in [Ambainis and Emerson](https://arxiv.org/abs/quant-ph/0701126). The sample order of the upper bound is therefore already known. The points here are the explicit one-parameter decoding and cost, the converse bounds, and the matching expansion in the specified class. I use the supplied problem statement as the proposal baseline. I found no separate proposal text to compare and make no priority claim.

Two choices of pairs explain the difference between the sharp bounds. Fixing the **spacing** leaves one unknown as a common phase offset. This lets us learn the slope and rotate it to the vertical direction. Fixing the **midpoint** cancels the quadratic contribution. Once the linear coefficient is decoded, many pairs with the same desired frequency become available for the quadratic coefficient. This works even with fixed axes.

## 1. Model and exact reduction

The input copies are independent mixtures of the normalized left-coset vectors $|gH\rangle=|H|^{-1/2}\sum_{h\in H}|gh\rangle$, with $g$ uniform. A single-register step is any measurement on one copy, possibly with fresh ancillas, whose classical outcome alone can be passed on. Write its positive operator-valued measure (POVM) as positive effects summing to the identity, so an effect $E$ has probability $\mathrm{tr}(E\sigma)$ on density matrix $\sigma$. Success means that the returned generators generate exactly $H$. Complexity statements are asymptotic as the prime grows. All sample budgets are worst-case caps.

Write the upper entries $12,23,13$ as $x,y,z$, and use triples $(z,y,x)$. Multiplication adds the coordinates with an additional $xy'$ in the first. For odd $p$ put $w=z-xy/2$. In coordinates $(v,w)$, $v=(x,y)$, the extra term is $\det(v,v')/2$. The center $Z$ has $v=0$. If $H$ contains $Z$ it is the entire inverse image of a linear subspace $W$ of the plane. Otherwise its projection is injective and has dimension at most one, since the commutator is the determinant. Thus it is trivial or a line with a linear $w$ coordinate. A uniform invertible linear map $M$ on the plane, together with $w\mapsto\det(M)w$, is an automorphism. On a given noncentral line it leaves the first projected coordinate identically zero with probability $1/(p+1)$. We can tolerate that error and undo the map on output. The upper bounds use one map, chosen independently at the outset. A uniform invertible matrix is sampled by drawing its entries uniformly and rejecting singular matrices, with constant acceptance probability. In the logarithmic-sample algorithms, samplers for independent uniform field elements or matrices can be capped at $O(n)$ trials with exponentially small total error.

For the lower bounds use just the lines

```math
 H_{a,b}=\{(au+bu^2/2,bu,u):u\in\mathbb F_p\},\qquad
 \theta=(a,b)\in\mathbb F_p^2 .
```

The generator has $13$ entry $a+b/2$. Left cosets have representatives $(\ell,m,0)$ with uniform independent $\ell,m$. Fourier transforming $z,y$ with positive sign yields a mixture block diagonal in the two uniform labels $s,t$, since averaging the phase $\omega^{s\ell+tm}$ removes all inter-block coherences, $\omega=e^{2\pi i/p}$. The residual phase in coordinate $x$ is $sax+sbx^2/2+tbx$. When $s\ne0$, relabel $u=x+t/s$. Up to a global phase we have

```math
   |\psi_\theta^s\rangle=p^{-1/2}\sum_u
       \omega^{s(au+bu^2/2)}|u\rangle . \tag{3}
```

Any original POVM has exactly the same statistics as reading the labels and using its diagonal blocks as POVMs. One can discard the labels afterward. In lower bounds we may work with all copies conditioned on $s\ne0$, paying at most $T/p$ in success probability. The labels remain independent across copies, even if the measurements are chosen adaptively. The trivial subgroup instead supplies a maximally mixed residual state.

For $H\supseteq Z$, the central Fourier label is always zero. On the zero central branch, Fourier measurement of the plane samples $W^\perp$ uniformly. Three such samples span it except with probability $O(1/p)$, by a union bound over the proper hyperplanes. Lift a basis of $W$ and include a generator of $Z$. On the other inputs a zero central label on any of $O(n)$ trials can be counted as error. These tests can share the first copy with the line routine. Any fixed finite set of small primes, including 2, can be handled separately on the full problem. Test each group element by controlled right multiplication and a Hadamard test. The real expectation is the membership indicator since a right translate of a coset is either identical or disjoint from it. Repetition and a union bound suffice.

## 2. Universal bounds

Fix $s\ne0$. For effect $E\ne0$ let $q=\mathrm{tr}(E)/p$, $\rho=E/\mathrm{tr}(E)$ and $`L_\theta=p\langle\psi_\theta^s|\rho|\psi_\theta^s\rangle`$. Thus $q$ is the reference probability on a maximally mixed input and $qL_\theta$ is the true probability. Include label and random-coin probabilities in $q$ whenever appropriate. Use $U$ for the uniform prior on $\theta$. In the expansion of $L-1$ the ordered off-diagonal pairs have distinct nonzero frequencies

```math
 d_s(u,v)=s(u-v,(u^2-v^2)/2).
 \tag{4}
```

Indeed the first coordinate gives the difference and the ratio gives half the sum. Hence

```math
 \mathbb E_U L=1,\qquad \mathbb E_U L^2=1+\sum_{u\ne v}|\rho_{uv}|^2
       \le 2-1/p=:A . \tag{5}
```

Here purity is at most one and the diagonal squares sum to at least $1/p$. Merging outcomes preserves the inequality by convexity.

A second consequence, for every complex function $f$ on labels $\theta$, is

```math
 \mathbb E_{y\sim q}\left|\mathbb E_U f(\theta)(L_y(\theta)-1)\right|^2
 \le \|f-\mathbb E_U f\|_2^2/p . \tag{6}
```

All function norms use $U$. To see this, form the matrix $`B=\mathbb E_U f(\theta)(p|\psi_\theta^s\rangle\langle\psi_\theta^s|-I)`$. Its diagonal vanishes and its other entries are distinct nonconstant Fourier coefficients. Parseval bounds $`\mathrm{tr}(B^*B)`$ by the numerator. Apply $`|\mathrm{tr}(\rho B)|^2\le\mathrm{tr}(\rho B^*B)`$ and $`\sum_y q_y\rho_y=I/p`$. Average over blocks and use Jensen for coarsenings. Sums for general POVMs can equally be integrals using the trace measure and the positive matrix density with respect to it.

### 2.1. Adaptive batches

Within a batch each POVM is fixed given the past and independent randomness. The outcomes are independent conditional on $\theta$ and those choices. Take $Q$ to run the same decision tree on reference inputs. With the uniform prior on both sides, the joint true law has density $R$ relative to $U\times Q$ equal to the product of the observed $L$'s.

We claim $\mathbb E_{U,Q} R^{1+\alpha}\le A$ after nonempty batches with $\alpha=1/(D-1)$. Write $m$ for the next batch size, $\beta$ for the old exponent and $\alpha$ for the new one. They obey $(1+\alpha)/(1-m\alpha)=1+\beta$. At fixed past and parameter, each next factor satisfies $`\mathbb E_q L^{1+\alpha}\le(\mathbb E_q L^2)^\alpha`$ by interpolation with its first moment. Thus we need to bound

```math
 \mathbb E_{U,Q_{\rm old}} R_{\rm old}^{1+\alpha}\prod_{i=1}^m c_i^\alpha,\qquad c_i=\mathbb E_{q_i}L_i^2 .
```

Hölder with weights $1-m\alpha,\alpha,\ldots,\alpha$ and (5) bounds this by $A^{1-m\alpha}A^{m\alpha}$. The first batch has $\alpha=1/m$ and omits the old factor. Under the reference law a guess is correct with probability at most $p^{-2}$. A last Hölder inequality gives (1).

In particular, $D=2^T$ for fully adaptive measurements, so constant success requires $T\ge\log_2 n-O(1)$. For $r$ fixed, $D\le(1+T/r)^r$ gives $T=\Omega_r(n^{1/r})$. A nonadaptive $O(n)$ construction follows from §4 by running the first phase twice with pairs centered at 0 and 1. These determine $a$ and $a+b$ independently of any earlier answers. The subgroup type tests can also be scheduled in advance.

### 2.2. Limits on the number of reported outcomes

Suppose at most $K\ge2$ symbols per copy reach the classical controller, counting every retained label. Independent public coins are free. By (6), the map $`f\mapsto (\mathbb E_U f(L_y-1))_y`$ between the weighted $L^2$ spaces has squared norm at most $1/p$ and rank at most $K-1$ (the output has mean zero). Its squared Hilbert–Schmidt norm is

```math
   \mathbb E_{U,q}(L-1)^2\le(K-1)/p .
```

In the reference experiment stop $R$ when it first leaves $[1/2,2]$, or at time $T$. It is a martingale with the parameter included in the filtration. Summing squared increments gives $\mathbb E(R_{\rm stop}-1)^2\le4T(K-1)/p$, since the unstopped multiplier is at most 2 and under $U\times Q$ the past is independent of the parameter before imposing the stop. Thus the stopped laws have total variation at most $\sqrt{T(K-1)/p}$, and exit has reference probability at most $16T(K-1)/p$. Bound success by exit or success without exit. Adding $T/p$ gives $\Omega(p/(K-1))$ samples for constant success. Nonadaptively the relative entropy of the true joint law from the reference is at most $T(K-1)/p$, by additivity conditional on the parameter and $\log L\le L-1$. Binary data processing on success bounds it below by $2\Pr(\text{success}) n-\log 2$ in the conditioned experiment. This gives $\Omega(p n/(K-1))$ for $K\ge2$ when conditioning is harmless. To remove that proviso, for a zero central label the same rank argument with squared norm at most 1 (conditional expectation contracts $L^2$, using the actual uniform-prior output law) costs at most $(K-1)/p$ more after weighting. Use the mixture of the two reference laws and convexity, without reporting the branch.

For clarity, the binary bounds are attainable. On the line family test a proposed slope $b_0$ by undoing its quadratic phase in (3), applying the inverse Fourier transform and dividing the answer by $s$. This produces $a$ for the correct slope and a uniform value for any other one. For the latter claim, square the exponential sum and group by the difference of indices. Each nonzero difference has a vanishing linear character sum. If $s=0$, output a fixed bit internally designated as a fallback by using, for example, the value 0 before hashing. To avoid damaging the true slope test, one can instead count any such occurrence **during tests of the true slope** as failure, of probability $O(n/p)$.

Adaptively, for each slope compare pairs of fresh reports of the same balanced binary hash of the value, discarding the slope at the first disagreement. For a wrong slope the probability of agreement is bounded away from one even including the fallback. Use $O(n)$ comparisons per surviving slope with a large enough constant. A union bound handles false survivors and the expected total is $O(p)$. Cap it at a large multiple of $p$ by Markov's inequality, then read the bits of the correct value with fresh copies. A trivial subgroup behaves like a wrong slope throughout. For center-containing inputs, first report the zero-central-label flag on a separate copy. To read a uniform plane Fourier sample with binary reports one must take care that successive samples differ. Instead test each possible line of the dual plane by reporting **membership** in that line. First test for the zero subspace with a zero-vector report. For a true dual line, membership is certain there and has probability $1/p$ for each other line. For the full plane every line has probability $1/p$. Three reports per line suffice by a union bound.

Nonadaptively, on each copy publicly choose a uniform slope and a random binary hash with pairwise independent fair values on distinct inputs (a uniform affine bit on binary encodings suffices). Report the hashed result. Each slope receives $\Omega(n)$ trials with high probability using $O(pn)$ copies by binomial concentration. For the true slope the expected agreement with the correct candidate is at least $1-1/p$, and for each false pair it is at most $1/2+O(1/p)$. Concentration and a union bound separate them, also detecting the trivial case. The plane tests above can be run in advance. All binary claims concern sample counts.

For general $K\ge3$ the nonadaptive order follows by thinning the construction of §4.2. For each copy publicly choose a uniform subset of $\min(p-1,\lfloor(K-1)/2\rfloor)$ nonzero frequencies. At centers 0 and 1 in separate runs, report the frequency and the sign only when the frequency lies in this subset. The equatorial angle is public and uniform from $0,1/4$ turns. Report a common erasure otherwise, including for zero central label or singleton. The retention probability on chart lines and the trivial input is $\Omega(\min(1,K/p))$. Averaging over the public subsets, retained $k$'s are uniform nonzero. Score candidate $u$ by the reported sign times $\cos(2\pi(z_0+ku/p))$, with public angle $z_0$. Averaging over the two angles gives expected score $1/2$ for the correct value, $-1/(2(p-1))$ for a false one by character orthogonality, and 0 on the trivial input. Binomial concentration and Hoeffding with a union bound suffice at $O(n\max(1,p/K))$ total copies. For a center-containing subgroup use a separate zero-vector test as above and publicly subsample $\min(K-1,p+1)$ dual lines per trial, reporting a nonzero vector's line when selected and erasure otherwise. Given a nonzero dual space, retained lines are constant for dimension 1 and uniform among $p+1$ for dimension 2. Two or more retained observations distinguish these with error $O(1/p)$, and the same budget suffices. This matches the two nonadaptive lower bounds.

## 3. A sharp converse for paired measurements

A **paired** measurement reads $s,t$ and, when $s\ne0$, uses a POVM in (3) whose individual effects are supported on one or two standard coordinates. Overlapping pairs and arbitrary coarsening are allowed. One may first choose a plane automorphism as in §1, even depending on classical history except in the fixed-axes variant. Zero central blocks are unrestricted. For (2) the last copy may be measured by any POVM. This restriction concerns the ideal measurements, with implementations to arbitrarily small error discussed below. It excludes general dense effects on earlier copies.

Start with the $p^2$ uniform prior. First work in fixed coordinates. Include the fine outcomes in the transcript. For an effect on a pair, the likelihood is

```math
    1+r\cos(2\pi d\cdot\theta/p+\phi),\quad
       0\le r\le1,\quad d=d_s(u,v).
```

This follows by expanding (3) and using positivity. To refine the record mathematically to full contrast, split its reference weight in the proportions $(1+r)/2,(1-r)/2$ and use phases $\phi,\phi+\pi$ with contrast one. A singleton can similarly be assigned contrast zero on the pair $(u,u+1)$ before splitting. These are classical likelihoods summing to a probability law for each parameter. No implementation of the refinement is needed. For fixed $s,t$, total reference weight for each ordered pair is at most $4/p$, by the two diagonal entries of POVM completeness and the singleton assignment. By (4) this is also a frequency bound, preserved on mixing the blocks. In the refined tree let

```math
       l(z)=1+\cos(2\pi z),\qquad
       Z_y=d_y\cdot\theta/p+\phi_y/(2\pi)\pmod 1 .
```

The increment in joint log likelihood is $\log l(Z_y)$. An outcome with zero likelihood never occurs under the true law.

### 3.1. Distribution of increments up to a stopping time

For any interval $I$ on the unit circle, at any fixed history, set

```math
    F_I(\theta)=\sum_y q_y\,l(Z_y)\mathbf1_{Z_y\in I}.
```

Uniformly in that history,

```math
   \big\| F_I-\textstyle\int_I l(z)\,dz\big\|_2
       =O((1+\log p)/\sqrt p). \tag{7}
```

Indeed $l\mathbf1_I$ has bounded variation with an absolute bound. Its average on any shifted $p$-grid differs from the integral by $O(1/p)$ by summing cell oscillations. Its normalized discrete Fourier coefficient at $`0<|k|\le(p-1)/2`$ is $O(1/|k|)$, by differencing once around the grid and dividing by $|1-\omega^k|$. For fixed $k$, frequencies $kd_y$ coincide only for the same $d_y$. The squared $L^2(U)$ norm of their sum is at most

```math
   O(k^{-2})\sum_d\Big(\sum_{y:d_y=d}q_y\Big)^2=O(1/(pk^2)).
```

Sum the norms over $k$. The argument works for continuous mixtures too.

If the axes change, an automorphism permutes the full set of $p(p+1)$ noncentral lines. At most $p$ of the original parameters become vertical. On the other parameters it injects into the standard chart, so the same squared-error sum is bounded by the full-chart sum in (7). For the exceptional parameters we simply count the step as a coupling failure. Use the reference from a maximally mixed coset register conditioned on a nonzero central frequency. In any axes this gives uniform block labels and a maximally mixed residual state, since the center is preserved. For a vertical parameter use the actual block probabilities and split any refined outcome in its reference proportions. The true law is still dominated by the reference. The exceptional set has uniform mass at most $1/p$ at each fixed history.

Write $`S_i=\log R_i`$ under the true joint law for the refined paired prefix of length $m=O(n)$. Stop at the first

```math
        S_i\ge h=n-20\log n.
```

Before crossing, the joint density of still-active histories and parameters relative to $U\times Q$ is bounded by $e^h$ and has integral at most one. Its $L^2$ norm is thus at most $e^{h/2}$. Partition the circle into $\lceil n^4\rceil$ equal bins. Apply (7) and Cauchy–Schwarz with this density. The expected sum of absolute errors in next-bin probabilities on active histories is at most

```math
   O(n^4(1+n)e^{h/2}/\sqrt p)+O(e^h/p)=O(n^{-5}).
```

The last term covers vertical parameters. Equivalently, at each step conditional on the parameter and past, couple the bin to that of an independent draw from density $`l(z)\,dz`$ by matching common masses, then draw within the bins. The ideal marginal is fixed given the entire preceding coupled history. Continue the independent draws after stopping. Summing over steps gives failure probability $O(n^{-4})$. A bin meeting $l\le n^{-2}$ lies entirely in $l\le 2n^{-2}$ for large $n$, so the probability of any such ideal draw is $O(1/n)$. Elsewhere the oscillation of $\log l$ per bin is $O(n^{-2})$ by its derivative. Consequently all partial sums up to and including crossing differ from the corresponding i.i.d. sums by $O(1/n)$ except with probability $O(1/n)$.

Let $X=\log l(Z)$ for $Z$ of density $l$, and $`W_j=\sum_{i=1}^j X_i`$ for the independent draws. Its mean and variance are $C,V$ from (2). For example, integrate $(2\cos^2(\pi z))^u$ on the unit interval to get

```math
  J(u)=2^u\Gamma(u+1/2)/(\sqrt\pi\,\Gamma(u+1)).
```

Specifically, $J(1)=1$. For the logarithmic derivative $\psi=\Gamma'/\Gamma$, duplication gives $\psi(1/2)-\psi(1)=-2\log2$ and $\psi'(1/2)=3\psi'(1)$, with $\psi'(1)=\sum_{j\ge1}j^{-2}=\pi^2/6$. Recurrence gives $(\log J)'(1)=\log 2-2\log 2+2-1=C$ and $(\log J)''(1)=2\psi'(1)-4+1=V$. The absolute third moment is finite by the quadratic zero of $l$. Also $\mathbb E e^{-X}=1$. At the first crossing by $W_j$ of $h-O(1/n)$, the remaining independent sum is below $-2\log n$ with probability at most $n^{-2}$ by Markov. Thus crossing by the real prefix has probability at most

```math
        \Pr\{W_m\ge n-22\log n-O(1/n)\}+O(1/n). \tag{8}
```

### 3.2. The final readout

For any full final measurement on a fresh state, the conditional likelihood relative to the mixed reference is at most $p$, by the block dimension in the original chart. On histories with no crossing, joint density including that last outcome is at most $p e^h$. Their contribution to success is at most $p e^h/p^2=n^{-20}$. Earlier termination can be padded by ignoring copies. Adding back zero central blocks costs $O(n/p)$. This proves the upper bound (8) on success with a change only to its error term.

For $m\asymp n$, the Berry–Esseen inequality for i.i.d. variables with finite third absolute moment gives

```math
   \Pr\{W_m\ge u\}=\Phi((mC-u)/\sqrt{mV})+O(n^{-1/2}) . \tag{9}
```

In particular, for $`m=n/C+\sqrt{Vn/C^3}\,\Phi^{-1}(\eta)-K_\eta\log n`$ rounded down, (8) is below $\eta$ for large enough fixed $K_\eta$, since the normal density is positive at the quantile. Smaller budgets are covered by padding. This gives the lower side of (2).

### 3.3. If every copy must use pairs in fixed axes

Fix the coordinate system before seeing any copies, allowing a randomized initial automorphism. For a lower bound average over the uniform prior on all $p(p+1)$ noncentral lines. It is invariant under the initial map. Charge the vertical lines as an extra $1/(p+1)$ error term, and use the uniform chart on the rest. For the chart alone with no initial map one may use the original prior directly.

Now reserve $J=\lceil n/\log 2\rceil$ final copies. In fixed axes every paired outcome in a nonzero central block has likelihood at most 2, irrespective of history. Thus the whole suffix has likelihood at most $2^J\le2p$. Apply (8) to the preceding $m$ copies. Without crossing, success contributes at most $2pe^h/p^2$. This proves the lower side of (2) with $J$ added. It is important to fix the axes here. Once the prefix has ended, a data-dependent rotation into a vertical line need no longer have small probability.

## 4. Attaining the threshold

### 4.1. Fixed spacing and one change of axes

This gives the shortest upper bound for (2). For $s\ne0$ put $\Delta=1/s$. For each $u\in\mathbb F_p$ take the oriented pair $(u+\Delta,u)$ and the two orthogonal equatorial projectors on it, weighted by $1/2$ each. The vectors for the projectors are

```math
       (|u+\Delta\rangle\ \pm e^{2\pi i z_0}|u\rangle)/\sqrt2
```

with $z_0$ uniform in turns. Each coordinate lies in two pairs so the effects sum to identity. For an implementation attach a uniform superposition of two directions to coordinate $x$, and reversibly replace $x$ by $x-\Delta$ in the first direction only. Measure the resulting coordinate $u$ and then interfere the two directions. Each pair label has probability $1/p$. The phase difference in field units is

```math
     s\big(a\Delta+b(u\Delta+\Delta^2/2)\big)=a+\lambda b,
     \qquad \lambda=u+\Delta/2 .
```

Report $z=z_0$ for plus, $z=z_0+1/2\bmod 1$ for minus. The two sign contributions add. Against uniform independent $\lambda\in\mathbb F_p$ and $`z\in[0,1)`$, the resulting density is

```math
       l\big(z+a/p+\lambda b/p\big).
```

The trivial subgroup has the reference law. As before any zero central block on these inputs can be charged as failure.

Let $G=\lceil n^4\rceil$. On $m$ copies score each slope $b'$ by maximizing

```math
        \prod_{i=1}^m l(z_i+\gamma+\lambda_i b'/p)
```

over the $G$ grid points $\gamma=j/G$. The correct slope needs only a coarse fit of the offset. At the true continuous offset the log product has law $W_m$. Each factor there is less than $n^{-2}$ with probability at most $n^{-2}$, by integrating its own density over this set. Off that event for all $m=O(n)$ factors, moving to the nearest grid point changes the log score by $O(m n^2/G)=O(1/n)$ by the bounded derivative of $l$ and the resulting positive lower bound along the move.

At every false slope and any fixed $\gamma$, the single-factor expectation under the true law is exactly 1. Integration in $z$ gives one plus half a cosine, whose average in $\lambda$ vanishes. On a trivial input all the expectations are 1. Use threshold $pG n^3$. Independence, Markov and a union bound over at most $pG$ scores give false-positive probability $O(n^{-3})$, including a factor of two for rounding slack. Mark a slope once if **any** offset qualifies. No marked slope signals the trivial subgroup. On a line, the correct slope alone is marked with probability at least

```math
   \Pr\{W_m\ge n+\log G+3\log n+2\}-O(1/n+n/p).
```

Thus (9) gives the upper side of (2) with a sufficiently large $O_\eta(\log n)$ additive allowance.

On one fresh copy, using the recovered slope, change axes by

```math
        (x,y,w)\longmapsto (y-bx,x,-w).
```

This is the automorphism of §1 with determinant $-1$. The new subgroup in $(z,y,x)$ coordinates is $`\{(-au,u,0)\}`$. A left coset has constant $x=x_0$ and its other coordinates vary by $((x_0-a)u,u)$. The Fourier labels therefore obey $s(x_0-a)+t=0$. Measure the remaining coordinate as a singleton and return $a=x_0+t/s$, except for $s=0$ of probability $1/p$. When using the shifted register, undo its known shift to obtain $x_0$. This final measurement is paired in the new axes and is an allowed arbitrary final measurement in the old axes. This proves (2) for both variants. No dependence on past outcomes in the choice of axes was needed until this last copy.

### 4.2. Recover $a$ with a one-dimensional search

In (3) measure the unordered pair $`\{u,-u\}`$, retaining the two amplitudes coherently. Treat $u=0$ as failure, at cost $1/p$ per trial. Choose e.g. the smaller positive representative for $u$. The quadratic terms coincide, and $k=2su$ is uniform nonzero across independent trials, since the label $s$ is uniform nonzero and the pair is uniform independently of it. For a uniform random phase $z_0$ in turns, use the equatorial basis

```math
     (|u\rangle\ \pm e^{2\pi i z_0}|-u\rangle)/\sqrt2 .
```

The sign probabilities are $(1\pm\cos(2\pi(z_0+ka/p)))/2$. Report $z=z_0$ for plus and $z=z_0+1/2\bmod 1$ for minus. The two contributions sum to the density

```math
       L_a(k,z)=l(z+ka/p)
```

against uniform $z$ and uniform nonzero $k$. This uses just a two-dimensional basis change. More generally pairs $`\{c+u,c-u\}`$ give $a+bc$ in place of $a$. On the trivial subgroup the reference law holds.

Over $m$ independent trials the log score at the true candidate has law $W_m$. For $a'\ne a$ the expected single-trial score **before** taking logs is

```math
  \mathbb E_a L_{a'}=1+\tfrac12\mathbb E_{k\ne0}\cos(2\pi k(a-a')/p)
         =1-\frac1{2(p-1)} .
```

Thus with threshold $p n^3$ for the product, the chance any wrong candidate reaches threshold is at most $n^{-3}$ by Markov and a union bound. The same bound covers any candidate on the trivial subgroup. Return the unique qualifying candidate or declare trivial when none qualifies. Multiple matches can be treated as failure. Allowing a factor of two of numerical slack in each direction costs $O(n^{-3})$ on false positives and increases the required log score by only $\log 2$. The success probability for the first coordinate is at least

```math
       \Pr\{ W_m\ge n+3\log n+\log 2\}-O(n^{-3}+n/p). \tag{10}
```

This already yields a simple version of the time upper bound that needs neither residue matching nor a final dense measurement. Run two independent batches of $\lceil5n\rceil$ trials with centers 0 and 1. Apply the same $p$-candidate decoder to each and subtract the first answer from the second to get $b$. Since $`5C>1`$, (9)–(10) give vanishing error. Use the type tests of §1 and treat inconsistent answers as failure. The remaining constructions use this center-zero decoder for the sharp fixed-axes result and for an alternative final measurement.

### 4.3. Estimate $b/p$ coarsely using paired measurements

For the sharper budget, use just the center-zero batch and assume the correct $a$ was obtained. Undo the linear phase in (3) and set $r(u)=su^2/2$. The amplitude phase is now $\omega^{br(u)}$. We give details because simply combining the two square roots and Fourier measuring would give success $((1+(p-1)/\sqrt{2})/p)^2$, tending to $1/2$.

For any prescribed nonzero integer frequency $`q<p`$, the following paired experiment yields an equatorial phase sample for $qb/p$ with constant probability. Ignore the singleton 0, marking it as an erasure. On nonzero coordinates the possible $r$'s form a set $A_s$ of size $(p-1)/2$, the nonzero squares or nonsquares. Use the edges from each value $r$ to $r+q$ when both lie in $A_s$. Pair the two roots on each side in sorted order, with no superposition of the two roots of the same value. On each edge use the two equatorial projectors weighted by $1/2$, filling missing incident weights with singleton effects. Each vertex has degree at most two, so this is a POVM. Equivalently attach a fair coherent direction bit, compute the left endpoint of the proposed edge and the root index, reversibly clear the original coordinate from those labels and the direction, measure the labels and interfere the two directions only for a complete edge. Given $s$, each complete root edge has probability $1/p$.

Writing $\chi$ for the quadratic character, $\chi(0)=0$, the number of complete value edges is at least $(p-5)/4$. Expand $(1+\epsilon\chi(r))(1+\epsilon\chi(r+q))/4$, with $\epsilon=\chi(s/2)$, away from $0,-q$. The product sum is $-1$ since $r/(r+q)$ ranges over all values except 1 and the missing denominator contributes zero. The two linear sums after exclusions have magnitude one each. Thus the probability of keeping a record is at least $(p-5)/(2p)$ given $s\ne0$, independent of $b$. Conditional on keeping, the result has density $l(z+qb/p)$.

Take $L=\lceil n^2\rceil$, $N=\lceil n^4\rceil$, so $`N<p`$ asymptotically. Choose $q$ uniformly from $1,\ldots,N$, retrying **the same** $q$ until a complete edge is obtained. For each retained record and grid point $x=j/(100N)$, score $\cos(2\pi(z+qx))$. At $\beta=b/p$ the expected score function is

```math
        \frac1{2N}\sum_{q=1}^N\cos(2\pi q(x-\beta)).
```

It exceeds $0.49$ at the nearest grid point. For circular distance at least $4/N$, a geometric sum and $`|\sin\pi t|\ge 2\|t\|_{\mathbb R/\mathbb Z}`$ give absolute value at most $1/16$. With a sufficiently large constant times $\log n$ retained records, Hoeffding's inequality and a union bound make all empirical means accurate to $0.1$ except with probability $O(n^{-2})$. Capping attempted copies at a larger constant times $\log n$ costs $O(n^{-2})$ more by binomial domination. Thus an empirical maximizer $\widehat\beta$ has circular error at most $4/N$ with the required probability.

### 4.4. Alternative unrestricted final copy when the linear coefficient is known

Undo the linear phase again. Reversibly compute the value and root index and combine the two equal root amplitudes into one. The normalized vector has coordinates $`\sqrt{w_j/p}\,e^{2\pi i\beta j}`$, $`0\le j<p`$, where

```math
     w_j=1+\epsilon\chi(j).
```

The zero coordinate has weight one. Divide the indices into consecutive blocks of length $L$, allowing a shorter last block. If $B$ is a block, let $`m_B=\sum_{j\in B}w_j`$. After removing phase $e^{2\pi i\widehat\beta j}$, apply a block unitary mapping the normalized vector of square roots of the weights to the uniform block vector when $`m_B>0`$. Empty blocks can use identity. Restore the removed phase and apply the inverse Fourier transform.

Here one should ensure that block masses are close to uniform. Use a **random cyclic starting index** for the partition. To avoid a nonintegral phase discontinuity at the wrap, use the consecutive unwrapped integer representatives from that start for removing and restoring phase. The true phase is unchanged. For a block of length $d\le L$, averaging over the start gives

```math
   \mathbb E(m_B-d)^2=d-d^2/p
```

by the same character correlation as above. In particular,

```math
   \mathbb E\frac1p\sum_B(\sqrt{m_B}-\sqrt{|B|})^2
       \le \lceil p/L\rceil/p . \tag{11}
```

Indeed divide each squared mass difference by the block length. Replace the residual phase within each block by its value at the first position. This changes either the input or the desired uniform-amplitude vector by Euclidean norm at most $8\pi L/N$, using the circular error and integer indices. For the blockwise constant phases the squared distance after mapping is exactly the expression inside the expectation in (11), even for empty blocks. By the triangle inequality and $(x+y)^2\le2x^2+2y^2$, expected squared distance to the ideal Fourier vector is at most $2\lceil p/L\rceil/p+2(16\pi L/N)^2$. This bounds the failure probability of reading $b$. It is $O(n^{-2})$.

Combining (9)–(11), increasing $m$ above the two leading terms in (2) by a sufficiently large constant times $\log n$ attains success $\eta$. The remaining sample costs are $O(\log n)$. This yields (2) by a second construction, using a dense final measurement.

### 4.5. Fixed axes and only pairs, including on the last copy

Here is the upper bound matching §3.3. Use the same first phase to find $a$, and undo its linear phase on every later copy. Write $\alpha_i=2^i b/p\bmod 1$ for $0\le i\le J$. First apply §4.3 with $N=\lceil n^7\rceil$, replacing each requested frequency $q$ by $2^J q\bmod p$. It is nonzero for large $p$. The phase sample now concerns $q\alpha_J$, so $O(\log n)$ copies give a circular estimate of $\alpha_J$ within $4/N$ except with probability $O(n^{-2})$.

Suppose the estimate of $\alpha_{i+1}$ has circular error at most $e\le4/N$. Its two halves modulo 1 are antipodal points $t,t+1/2$, and exactly one is within $e/2$ of $\alpha_i$. We will choose that point using one copy. Relabel the values $r(u)$ by

```math
        k=(2^i)^{-1}r(u)\pmod p .
```

There are $w_k=1+\epsilon'\chi(k)$ coordinates at $k$ for a known sign $\epsilon'$, and each has phase $\exp(2\pi i k\alpha_i)$. As in §4.4 use a uniform cyclic start and consecutive unwrapped representatives. Within each block of length $R=\lceil n^4\rceil$ or its shorter remainder, match coordinates at even local positions to those at odd local positions in sorted order, counting both roots separately, breaking ties by root index. Leave unmatched coordinates as singletons. This defines disjoint pairs in the original basis. Measure which pair or singleton, counting any singleton as a failure.

For a block of length $d$ with random start $c$, the number of unmatched coordinates is the absolute value of

```math
        D_c=\sum_{j=0}^{d-1}(-1)^j w_{c+j}.
```

Writing $`v=\sum_{j<d}(-1)^j`$, the character correlation gives
$`\mathbb E_c D_c^2=d+(1-1/p)v^2\le d+1`$. Since every original coordinate has probability $1/p$, the total singleton probability averaged over the start is at most
$\lceil p/R\rceil\sqrt{R+1}/p=O(n^{-2})$. Independence between blocks is unnecessary.

The signed difference $\Delta$ of the two unwrapped positions in a matched pair is odd with $`|\Delta|<R`$. The predicted equatorial states for $t$ and $t+1/2$ have relative phases differing by $\pi$ modulo $2\pi$, so they form an orthonormal measurement basis. The error probability for the closer candidate is at most $(\pi R e/2)^2$, by the squared sine of half the phase discrepancy. This uses only two-coordinate effects. For efficient implementation, the pair index and side are computed reversibly from the block, position and root index. Enumerating the at most $2R$ local coordinates suffices to compute the inverse map as well, so all which-coordinate information except the side can be erased before interference.

Iterate from $i=J-1$ down to 0. With probability $1-O(1/n)$ every choice succeeds, by a union bound on conditional errors along the correct path, including erased coordinates. The last circular error is at most $`4/(N2^J)<1/(2p)`$, so nearest-grid rounding recovers $b$. This uses $J$ additional copies after the coarse estimate and establishes the claimed expansion for pairs throughout.

### 4.6. Implementation and total time

The reduced measurement uses only Fourier measurements on $\mathbb F_p$, reversible arithmetic and small rotations. For example a Fourier measurement is phase estimation on cyclic translation, with sign chosen for the desired convention. A power-of-two grid of size $M$ and rounding to the nearest eigenvalue gives error $O(p/M)$. On an eigenstate the geometric-sum probability at grid distance $j\ge1$ from the phase is at most $1/(4j^2)$ using distance in grid units. Sum the tail beyond $M/(2p)$. On a superposition this is a mixture of the eigenstate laws when the measured system is discarded. On entangled inputs where the measured coordinate is discarded, the same mixture holds with the unnormalized conditional states on the remaining coordinates. Controlled powers are modular additions and the binary Fourier circuit uses $O(\log^2 M)$ rotations. See also [Mosca and Zalka](https://arxiv.org/abs/quant-ph/0301093) for arbitrary-order transforms.

The root calculations in §4 can use one precomputed quadratic nonresidue found by random trials with failure exponentially small in the trial cap. For completeness, write $p-1=2^e d$ with $d$ odd. A nonresidue raised to $d$ gives $g$ of order $2^e$, by Euler's criterion. For a nonzero square $v$, start with $x=v^{(d+1)/2}$ and $t=x^2/v=v^d$ of order dividing $2^{e-1}$. If $t\ne1$ has order $2^i$, multiply $x$ by $g^{2^{e-i-1}}$ and recompute $t$. The order drops since the two order- $2^i$ factors of the new $t$ both power to $-1$ at exponent $2^{i-1}$. All orders here are found by repeated squaring. This gives a bounded polynomial circuit, also reversibly by computing, copying and uncomputing. The computational basis maps bijectively to the valid value and root-index pairs. In the last measurement a controlled Hadamard erases the uniform root index for nonzero values. For the block operation even explicit enumeration of each **local** list of at most $L$ or $R$ weights, controlled on the block index in superposition, is polynomial in $n$. A sequence of two-coordinate rotations accumulating the norm at the first coordinate, then the inverse sequence for the uniform vector, implements the indicated map. Work registers computed from the block label can be uncomputed, since that label has not changed.

Uniform phases in the proof can be rounded to a binary grid. Couple by rounding a continuous random phase and use the same sign whenever possible. The sign distributions have total variation $O(\text{mesh})$ by the bounded derivative. With the same signs, each likelihood differs by $O(\text{mesh})$ uniformly in the candidate. For $m=O(n)$, changing factors in $[0,2]$ by $\delta$ changes the product by at most $m2^{m-1}\delta$ if estimates are clipped to that interval. Using $O(m+\log n)$ fractional bits with sufficiently large constant gives absolute error below 1, including rounding, by multiplying exact fixed-point approximations. These products use $O(n^2)$ bits. The grid scores for coarse estimation need only constant accuracy well within the stated gap. Standard binary arithmetic and Taylor series on bounded arguments suffice. Rotation errors and Fourier measurement errors can be made $o(n^{-3})$ in total by polynomial-bit synthesis and the triangle inequality. The complexity is in the usual uniform circuit model with efficiently specified one-qubit rotations, equivalently with polynomial-overhead gate approximation. The sharp sample statements refer to the ideal POVMs. Small implementation errors affect success by at most their summed trace-distance errors.

Classically scan $p$ scores for the parameter decoded first. In §4.1 each slope score involves a polynomial-size offset grid. Its maximum uses only a running accumulator, and its threshold test is a polynomial-size reversible computation. Alternatively, after those copies are discarded, use reversible threshold evaluation from the classical records in [Grover search](https://arxiv.org/abs/quant-ph/9605043). There is no need for quantum random access to a large table. Prepare a uniform superposition on the next power of two, marking extra indices false. With a unique marked index, the two reflections rotate the marked amplitude from $\sin\alpha$ to $\sin((2j+1)\alpha)$ after $j$ steps, where $\sin\alpha$ is the inverse square root of that power of two. Round $j$ to the nearest integer to $\pi/(4\alpha)-1/2$ and check the answer. Failure is $O(1/p)$. If no index is marked the check always rejects. Multiple qualifying indices on line inputs with the true score above threshold, or any qualifying index on trivial inputs, were already charged to false positives. Only the decoded classical answer goes to subsequent copies. This proves the time bounds. For fixed bounded error one can simply take $m=\lceil 5n\rceil$ for large $p$, avoiding any need to compute a normal quantile. In a fixed-size implementation the threshold can be rounded to an integer within the stated slack. The prefix stores $O(n)$ records each of $O(n)$ bits. Coarse estimation can store its $O(\log n)$ records and scan the grid. This gives $O(n^2)$ persistent bits excluding temporary computation within a step.

## 5. Classical memory between measurements

Here is a further obstruction to fast decoding. It concerns the full classical state retained from one copy to the next, including any saved transcript. It does not limit workspace inside a single measurement. We give the argument since a bounded-memory result for learning from independent labeled examples would not automatically cover adaptively chosen POVMs. The use of high moments of posterior overlaps is inspired by [Garg, Raz and Tal](https://arxiv.org/abs/1708.02639).

Use the prior of §1, condition away $s=0$, and first suppose the likelihood at each nonfinal step is bounded by a fixed $B\ge2$ relative to the mixed reference for every parameter. For paired measurements $B=2$ in the standard chart. Below we handle changed axes as well. With $T\le p^{1/200}$ and at most $\exp(c_B n^2)$ states in each layer for a sufficiently small positive constant $c_B$, we prove that success is $o(1)$. We can condition on all independent public coins, and aggregate fine outcomes leading to the same next state. The bounds (6) and $L\le B$ persist. A final unrestricted measurement includes any final computation or randomized guessing.

Set $d=1/50$, $\delta=p^{-d}$. Use a subprobability process, discarding some trajectories for analysis only. At each reached vertex $v$ just before a copy let $f_v$ be the conditional density of the parameter relative to $U$ on the mass reaching it. At the start it is 1. Stop and record a vertex as significant if $`\|f_v\|_2>p^d`$. At each other vertex before a nonfinal measurement replace $f_v$ by

```math
  g=f_v\mathbf1_{\{f_v\le p^{3d}\}}
```

without renormalizing. This loses mass at most $p^{-d}$ relative to that vertex by the second moment. If changing axes, also delete parameters mapped to vertical lines, costing at most $p^d/\sqrt p$ by Cauchy–Schwarz. On the retained set $L\le B$ and (6) applies to all functions supported there by injection into the chart, using the weaker right side $`\|f\|_2^2/p`$. In this application one can fix the chosen automorphism given the vertex, by exposing independent randomness. The reference law is still the mixed law.

Let $`A_y=\mathbb E_U g L_y`$. Discard transitions with $`|A_y-\mathbb E_Ug|>\delta`$. By (6) their reference mass is at most $p^{4d-1}$, hence their true mass is at most $B p^{4d-1}$. For all retained transitions $A_y\ge1-3\delta$, and the edge posterior $`gL_y/A_y`$ is bounded by $2B p^{3d}$ for large $p$. The next vertex posterior is a convex combination over incoming edges and inherits that pointwise bound. The total losses other than significant vertices are $o(1)$ over the stated budget.

Fix any reached significant vertex $w$ in a specified layer. Write $h=f_w$. It has mean 1 and $`\|h\|_\infty\le 2B p^{3d}`$. Study $`Z_v=\mathbb E_U f_v h`$ for earlier vertices. At a normal vertex, (6) applied to $gh$ gives

```math
 \Pr_q\{|\mathbb E_U gh(L_y-1)|>\delta\}
    \le 4B^2 p^{10d-1},
```

since $`\|gh\|_2\le 2B p^{4d}`$. Thus on ordinary retained edges the new overlap is at most $(Z_v+\delta)/(1-3\delta)$. Even on exceptional retained edges it is at most $2B Z_v$. Their total true mass relative to the vertex is at most $4B^3p^{10d-1}$.

Take $k=\lfloor n/(10\log(2B))\rfloor$, and the convex potential $F(z)=(1+z)^k$. The mass-weighted potential over a layer grows by a factor at most

```math
   (1+8\delta)^k+4B^3p^{10d-1}(2B)^k
       =1+O_B(n p^{-d}+p^{-7/10}).
```

Indeed apply the edge bounds, then Jensen at every merge. Earlier stopped paths make no contribution. The product of all growth factors is $1+o(1)$. At the root the potential is $2^k$, whereas $`Z_w=\|h\|_2^2>p^{2d}`$. The probability mass of $w$ is therefore bounded by

```math
    (1+o(1))2^k p^{-2dk}=\exp(-\Omega_B(n^2)).
```

The process defining the posteriors did not depend on the particular target $w$. A union bound over the layers and vertices gives $o(1)$ total significant mass for small enough $c_B$.

At a nonsignificant last vertex the best success on one arbitrary final copy is at most $p^d/\sqrt p$. Indeed write $u_\theta$ for the probability of guessing $\theta$ on its own input at that vertex. Then $0\le u_\theta\le1$, $`\mathbb E_U u_\theta\le1/p`$ by the dimension bound of §3.2 and $`\mathbb E_U f_v u_\theta\le p^d\|u\|_2`$. This proves the claimed space bound after adding back $T/p$. It does not extend by this argument to arbitrary unbounded likelihoods.

## 6. Scope of verification

Run `python3 -I -B verify_all.py` without optimization. The companion verifier checks finite instances of the group reduction, the Fourier and likelihood identities, the final axis change, an adaptive measurement tree, the exponents in the stopping and memory arguments, and both quadratic-residue readouts. It separately labels the two numerical checks (local unitary simulation and phase cumulants). The tiny $p=3$ decoder test uses a discrete grid directly sampling the likelihood law, with maximum-likelihood tie breaking, as a finite check of the score identities. It does not simulate the continuous threshold asymptotics. Five deliberately corrupted instances must fail. These checks supplement the asymptotic proofs. They do not certify efficient decoding in $\mathrm{poly}(\log p)$ time. That question remains open here.

