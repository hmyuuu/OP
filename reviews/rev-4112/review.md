# Referee report · Physics Commons PC-8524 · Issue 4112

**Recommendation — accept as a partial result after minor edits.** The proof establishes the conditional high-probability lower bound on the specified triangular-lattice rhombus. Together with Corollary 1.2 of Đanković, Markering, Miller and Yuan it gives $`\alpha=\beta^{\rm geo}\ge 1+\gamma>1.00136`$. It leaves the exact value open. I found no gap in the argument needed for Theorem 1.

The critical numerical tests have room to spare even after outward rounding. I get

```math
  0.99869532878882429517 < \rho < 0.99869532878882429518,\qquad
  1.00136007154213580221 < 1+\gamma < 1.00136007154213580223 .
```

The issue compares two **equal** decimals, $`1.0013600>1.00136`$. The strict comparison is true for the unrounded expression. This matters because the proof loses a subpower factor in iterating the scales. An exact integer comparison below resolves it independently of floating-point arithmetic.

## Scope and reproducibility

I read the supplied `TARGET.md` first. It pointed to [issue 4112](https://github.com/OpenRSI-Foundation/physics-commons/issues/4112) and [commit 4c20faa8ccd268b8f067d29fd2dd4c68ba0541bf](https://github.com/xiaohuang-6/pc-8524-shortest-crossing-lower-bound/tree/4c20faa8ccd268b8f067d29fd2dd4c68ba0541bf). I retrieved the public tree and files at that revision, checked the eight top-level Git blob IDs and read the trace as data. The trace has 150 rows, 11 with truncation notes, and a final successful run. Historical commands were not executed. I inspected the entry point and Python code before executing them. All generated certificates, dependency installs and altered copies stayed in a disposable replay tree, which I deleted and checked for absence. No online posts or submission edits.

- `sh verify.sh` with Python 3.14.7, python-flint 0.9.0, mpmath 1.3.0 and assertions enabled exited 0. Both stdout and the regenerated certificate matched the originals byte for byte. The script rewrites `certificate.json` and prints the summary to stdout. It does not itself create `check_output.txt`.
- [verify_review.py](verify_review.py) runs offline with `python3 -IBS verify_review.py`. With `--pinned-dir PATH` it also reads the five core files, checks their Git IDs and compares the nine profile samples. Both modes passed. No third-party source or certificate is embedded. [verification_output.txt](verification_output.txt) contains the replay, the instrumented pass, the three failing submitted-code runs and the independent checks including five negative controls.
- I use $`R_*`$ for the fixed, unknown Smirnov scale, $R_0$ for the inner ring, $a_j$ for partition indices and $b_j$ for direction labels. The manuscript overloads two of these names. References below are to the [pinned proof](https://github.com/xiaohuang-6/pc-8524-shortest-crossing-lower-bound/blob/4c20faa8ccd268b8f067d29fd2dd4c68ba0541bf/proof.md) and [pinned verifier](https://github.com/xiaohuang-6/pc-8524-shortest-crossing-lower-bound/blob/4c20faa8ccd268b8f067d29fd2dd4c68ba0541bf/verify.py).

## Proof audit in line order

### Lines 5–75 · Model and deterministic gain

**5–18.** The finite Hex dichotomy gives exactly one of an open left–right chain and a closed top–bottom chain. Indeed the outer interface of the open cells reachable from the left separates them from the right if they do not reach it, tracing a closed chain between the other sides. The two chains cannot cross on the planar triangulation. Swapping the lattice coordinates and interchanging colours preserves the product law and exchanges the events. This includes corner sites and gives probability $1/2$ (also directly for $n=1$). Exhaustive checks through $n=4$ agree. The geodesic distance in the cited preprint counts edges. The present count is larger by one, leaving every logarithmic exponent unchanged.

**20–42.** Projection perpendicular to the slanted sides gives $d_n=\sqrt3(n-1)/2$. Loop removal proves simplicity of a minimizer. Unit steps and the triangle inequality give $`d_n\le\mathcal R_r(\pi)\le\ell`$ for every crossing and $r\ge1$. Restrict the last inequality $`\ell<S_n`$ to **shortest** crossings. For example, on an all-open board with $n\ge3$, take $(0,0),(1,0),(1,1),(2,1),\ldots,(n-1,1)$ in lattice coordinates. It has $\ell=n=S_n$ and $\mathcal R_1=n$ since no two consecutive steps can be grouped. The proof uses the strict inequality only at line 215 for a shortest crossing. Define the minimization for $r\ge1$ or assign $+\infty$ to an empty feasible set.

**44–56.** Here take $r'\ge1$, automatic in the application. The finite set of admissible partitions has a minimizer. The last fine chord before an exit has length at most $r'$, and its initial point lies strictly within distance $r$. This proves $`r\le d_j<r+r'`$ for each completed coarse chord $d_j$, with at least two fine chords. Each intermediate vertex is within $r'$ of its fine start, including in the remaining tail. If $s_q=\ell$, omit the duplicated terminal index in line 53. The tail chord then costs zero. Thus $`d_n\le\mathcal R_{r+r'}<(q+1)(r+r')`$, giving even $q\ge\lfloor d_n/(r+r')\rfloor$. The weaker bound used is safe.

**58–71.** Define $k_j$ as the maximum of $`\{0\}`$ and the failing *positive* indices. This avoids using the ellipse at zero before it is defined. A vertex outside the closed $r'$-neighborhood implies its preceding fine anchor is outside the ellipse, because their distance is at most $r'$. Splitting the fine chord sum there gives strict excess $`\eta_{k_j}d_j`$ for $`k_j>0`$. For $k_j=0$ use the triangle inequality. For all $`i>k_j`$ every segment vertex is inside the corresponding neighborhood, including both endpoints. The condition is vacuous when $k_j=T$.

**72–75.** Let $B=\mathcal R_{r+r'}$. The sum of completed chords is at least $B-(r+r')$. When the average excess exceeds $\mu$, the fine cost exceeds $B+\mu r q$, and $`rq\ge\Lambda\sum_j d_j/(\Lambda+1)`$. Since $B\ge d_n$, this gives (1) with the indicated sign. No compatibility between minimizing fine partitions at successive scales is needed.

### Lines 79–149 · Cover, geometry and discrete witnesses

**81–97.** The radii in millionths are $995799,1006701$ for the annulus and $998034,1004466$ for the rings. The gap between adjacent staggered angles is $\pi/889$. On each radial cell $[a,b]$, a lower bound on one half-width is

```math
  2\arcsin\sqrt{\frac{\max(0,\delta^2-\max\{|a-R|,|b-R|\}^2)}{4bR}}.
```

This follows from the chord formula and gives minimum certified summed excess $`>0.000002358862637835`$ over 2,000 cells. Line 91's membership equivalence needs $|r-R|\le\delta$. For $`|r-R|>\delta`$ the arc is empty, even at angle zero. Assigning zero width still works in the sufficient test, since then the other arc alone spans the sector. Rotation and reflection fill the annulus.

**99–105.** The triangular covering radius is $1/\sqrt3$. Include the final left-boundary vertex if the spacing $\lfloor2\delta r\rfloor$ leaves a remainder. Nearest-anchor error is then at most $\delta r$ with at most $\lceil(n-1)/(\delta r)\rceil+1$ choices. Fix snapping ties deterministically. The previous error enlarges the next displacement to exactly the allowed annulus by the triangle inequality. Re-encoding the actual endpoint relative to the previous anchor resets the error to at most $\delta r+1/\sqrt3$ each time. Omitting the first site costs at most one more length unit, absorbed by $\tilde\delta=\delta+2\epsilon_r$ for $r\ge10^6$.

**111–125.** In normalized longitudinal distance $u=|s|/D_a$, the common profile is non-increasing and positive. $`u_{\max}D_{\min}=0.494813`$. At jumps the smaller of the adjacent heights is used, so the strict subgraph is open. Removing consecutive equal heights leaves a positive-width connected strip with a simple polygonal boundary. There are 400 strips per half. Only the portion of the thickened ellipse **between the two cuts** is enclosed vertically. The foci themselves can lie beyond the cuts, as required for the crossing. Qualify the broader enclosure claims in the abstract, issue and README.

**127–136.** With $\tau=X/d$, the two affine weights sum in absolute value to $\max(1,2|\tau|)\le1+\eta$. The transverse term in the longitudinal coordinate costs at most $2b_{\max}\tilde\delta$ since $d\ge1$. The other errors cost $(1+\eta)\tilde\delta+1/\Lambda+\epsilon_r$. Division by $`D_a\ge D_{\min}`$ therefore gives $`|\tau|\ge(u-\mathrm{shift}_u)_+`$. Substitution into the minor-axis bound gives at least $\epsilon_r$ vertical slack. The argument works for both lengths. Change the last interval in line 136 to half-open with the special final endpoint of line 118. At an interior right endpoint use the next strip's value. The inequality $h(u)\le H(u)$ holds there as well.

**138–143.** Projecting any rectifiable crossing onto the longitudinal axis covers the interval at least once. With density $1/H$, integration gives length at least $L_\rho$ and area $2L_\rho$. Hence extremal length is at least $L_\rho/2$, with the two mirrored halves exactly cancelling the full-height factor. Replacing $D_a$ in this numerator by $D_{\min}$ is conservative. This convention gives width divided by height for a rectangle.

**145–149.** Use occupied hexagons with their shared edges, and allow the two ends of the curve on the marked arcs. The broken line between successive centres stays in those cells. Every cell of $W_j$ is in the required enlarged tube because $r'=r/\Lambda$ and $`1/\sqrt3<\epsilon_r r`$. The first retained and last centres are strictly past opposite cuts by at least $2\epsilon_r r$. Stop at the first right hit and start at the last preceding left hit. The strict vertical bound keeps this subcurve off all other boundary segments, including vertical steps. Its existence is forced by the states of $W_j$ alone. Using half-open index blocks and simplicity gives disjoint site sets even when the geometric tubes overlap.

### Lines 153–183 · Cardy's formula and its application

**155–163.** Send the marked points to $0,m,1,\infty$ in order, with $[0,m]$ and $[1,\infty]$ the crossed sides. The Schwarz–Christoffel density for the rectangle is proportional to $|z(z-m)(z-1)|^{-1/2}$. Integrating over $(0,m)$ and $(m,1)$ by $z=m\sin^2 t$ and $z=1-(1-m)\sin^2t$, respectively, gives $2K(\sqrt m)$ and $2K(\sqrt{1-m})$. Thus the stated $M$ has the correct orientation. For the equilateral triangle the corresponding power is $-2/3$, so Smirnov's boundary length ratio is $B_m(1/3,1/3)/B(1/3,1/3)$. Expanding the integral gives precisely line 156. This also proves $C(1)=1/2$ by symmetry and strict decrease in $M$, since $M$ strictly decreases with $m$. The theta quotient raised to the fourth power gives $16q$ and the eighth power of the product ratio, with $q=e^{-\pi M}$. Dropping factors after the first increases the product.

**165–168.** The coefficient at order $j$ is $`(2/3)_j/[j!(3j+1)]`$. Its successive ratios are below one. Orders one and two are $1/6$ and $5/63$. The geometric tail majorant is increasing in $m$, so substituting $16qf$ is allowed. The factor $1280/63$ is $256(5/63)$.

**169–178.** From $\log f\le-8q+12q^2$ and $e^{-t}\le1-t+t^2/2$ at $`t=8q-12q^2>0`$, get $f\le1-8q+44q^2$. Also $`f\ge(1-q)^8\ge1-8q>0`$. For $x=8qf/3$, the logarithm of the bracket is bounded by $x-x^2/2+x^3/3+A$, by differentiation and $\log(1+v)\le v$. The negative quadratic uses the **lower** bound on $f$. The $q$ terms cancel. The constants after division by $q^2$ sum to $-52/3-32/9+1280/63=-4/7$. The residual bound is

```math
 -4/7+\frac{1280}{63}\frac{16q_0}{1-16q_0}
 +\left(\frac{352}{3}+\frac{512}{9}+\frac{512}{81}\right)q_0
 < -0.3743555284 .
```

This bounds $\log U(q)/q^2$ throughout the interval. It is a majorant, not an equality for the logarithm. The issue's notes should label the high-precision number accordingly.

**180–183.** There is a minor boundary convention to make explicit. [Smirnov, Corollary 1, p. 241](https://www.unige.ch/~smirnov/papers/percras-j.pdf#page=3) gives the limit in Carleson's form. See also [Smirnov's longer account, pp. 3, 5](https://arxiv.org/pdf/0909.4499#page=3) and [Camia–Newman, §5, equation (6) and Theorem 1](https://arxiv.org/pdf/math/0604487#page=10) for a lattice-path formulation. The latter allows endpoint hexagons meeting the arcs with intervening cells contained in the domain. A continuous crossing made of portions of occupied cells is slightly different at a fixed mesh. Here is a direct justification.

1. In scaled coordinates let the half-length be $A$. For fixed small $`h>0`$ shorten the quad to $`|s|<A-h`$, raise every half-height by $h$, and move each interior step on either half outward by $h$. Merge equal heights first and take $h$ smaller than a quarter of each strip width. A cell crossing of the original quad gives a lattice crossing of this easier quad when the cell diameter is much smaller than $h$. Follow occupied cells along the curve, discard loops and trim at the two new cuts. The first and last cells intersect the new arcs. Intervening cells avoid the cuts and lie strictly inside the enlarged vertical profile. Cells of the hexagonal tiling that meet at a vertex are pairwise adjacent. Only finitely many cells intersect the curve.
2. For the reverse inequality extend to $A+h$, lower heights by $h$ and move the interior steps inward by $h$. A lattice crossing of this harder quad gives an occupied curve across the original by joining centres and cutting at its original sides. The margins absorb endpoint and cell errors. This reverse inequality is optional for (3).
3. For each fixed $h$ apply the crossing theorem to these fixed piecewise smooth Jordan quads. Their moduli approach the original as $h\downarrow0$. In fact, map the finitely many longitudinal breakpoints and distinct height levels to their perturbed counterparts by separate piecewise linear coordinate maps, fixing zero and reflecting. Both maps and inverses have slopes tending uniformly to one, so extremal length changes by a factor tending to one. This squeeze also handles open versus closed arc endpoints.

The family has $1778\cdot245=435610$ labelled quads. For each the mesh is $1/r$ and the limiting crossing probability is at most the stated exponential when $M_{\rm low}\ge5/2$. Take the maximum of the finitely many thresholds for additive tolerance $10^{-15}$ and $10^6$. Lattice translations preserve probability. The directions remain fixed during this limit and the snapped vectors are only used to move the next anchor. No convergence rate or rotational invariance of the finite lattice is needed. This proves (3) with a finite but unspecified $`R_*`$. The result has no effective onset size in $n$.

### Lines 187–218 · Probability, iteration and conclusion

**189–199.** For a bad configuration fix any witnessing disjoint sets and indices. For $k=0$ the coefficient sum telescopes to one, and for $k=T$ just $c_0$ remains. Intermediate $k$ give $e^{-\lambda\eta_k}$ exactly for the required suffix, with extra nonnegative terms allowed. The exponential penalty has the correct sign because the cost sum is at most $\mu q$. Upon expansion replace each product of witness indicators by the corresponding disjoint occurrence indicator. The right side now depends only on the fixed events and configuration. There is no counting factor for possible choices of witnesses or $k$. For increasing events the union of the first several disjoint witnesses witnesses their disjoint occurrence, which is itself increasing. Iterating the two-event BK theorem thus suffices. The empty collection contributes one, and the expectation factors into (4) after bounding each term. No independence of nearby quads or nesting in $i$ is required.

**201–209.** Failure of $G_k$ for a simple crossing implies $`\sum_j\eta_{k_j}\le\mu q`$ by (1) and $`r_{k+1}\le r_K`$. Fix $q$, the initial anchor and the word of direction labels *before* applying BK. They determine all anchors and events. The $D^q$ words give precisely the factor absorbed into $\rho^q$.

The finite-box claim at line 208 needs a qualification for words wandering arbitrarily far. Keep only words realizable by a geometric simple crossing of the board, irrespective of site colours. This deterministic subset has at most $D^q$ elements. Every such anchor is within $0.004201r$ of the board. Relative to the anchor the polygon's longitudinal coordinate is between $0$ and $D_a r$, and the transverse coordinate is at most $`(b_{\max}+y_{\rm pad})r<0.258r`$. Even adding the anchor error and a cell radius gives less than $2r\le2r_K$. The crossing event depends only on cells meeting the closed quad, since a witnessing continuous crossing itself selects a connected chain there. Thus the specified box works for all relevant words. Equivalently take a separate finite union of cell supports for each fixed word, with no common-box requirement. Summation over anchors costs at most $(n-1)/(\delta\Lambda r_k)+2$. Extending the geometric sum over $q$ to infinity is valid.

**210–212.** With $m=K-1-k$, $`401^m M_0\le n/r_{k+1}<401^{m+1}M_0`$. For $n\ge100$, $`\sqrt3(1-1/n)/2>0.85`$. The floor and subtraction cost at most two, and the anchor prefactor has coefficient $401^2/(400\delta)$ as printed. To justify the infinite sum, put $`a=-0.85\log\rho>0`$, $`x=M_0\,401^m`$. Up to constants the summand is $(x+1)e^{-ax}\le C_a e^{-ax/2}$. As $401^m\ge1+400m$, the resulting sum is at most $`C_a e^{-aM_0/2}/(1-e^{-200aM_0})\to0`$.

**214–218.** Conditioning costs a factor two. Simultaneity over simple paths permits choosing a shortest path afterward. The product of gains gives $`S_n>f_n^K d_n`$ on the good event. Now $`r_K/d_n=O(1/\log n)`$ and $K/\log n\to1/\log401$. The logarithm of the deterministic lower bound divided by $\log n$ tends to $1+\gamma$. Strict excess over $1.00136$ gives the asserted high-probability claim. In fact every fixed conditional quantile is eventually at least $`f_n^K d_n`$, which gives $\alpha\ge1+\gamma$ by Corollary 1.2. A constant prefactor loss or the edge/site shift is immaterial.

## Numerical and code audit · proof lines 222–248

The submitted code uses 256-bit Arb balls for the main inequalities. My check uses integer intervals in units of $10^{-70}$, integer square roots, a bracketed cube root, Machin's identity for $\pi$, Taylor expansion after dividing exponential arguments by 1,024, and the positive atanh series for logarithms after reduction to $[1,2]$. All retained tails have explicit geometric or alternating-series bounds. The final exponent also passes the exact rational test

```math
       (1+400\mu/401)^{12500}>401^{17},\qquad 17/12500=0.00136 .
```

This test compares integer powers after clearing the denominator. It avoids the rounded strict comparison altogether.

| Quantity | Independent check | Submitted rounding |
|---|---|---|
| Cover, 2,000 intervals | minimum lower estimate $0.000002358862637835\ldots$ | floor $0.0000023588$ |
| $q_0$ | $0.000388203203926766\ldots$ | ceiling $0.000388203204$ |
| $C_0$ | $1.426348255625319710\ldots$ | ceiling $1.426348255625320$ |
| Majorant of $\log U/q^2$ | $-0.374355528443859429\ldots$ | ceiling $-0.3743555284$ |
| Active $M_{\rm low}$ | $M_{240}=2.516853364697\ldots$, $M_1=40.260696652534\ldots$ | $[2.516853,40.260697]$ |
| First inactive | $M_{241}=2.474622982372\ldots$ | 240 active, 5 trivial |
| $`\sum c_i p_i`$ | $0.0000100746323802540880621\ldots$ | ceiling $0.00001007463239$ |
| $\rho$ | $0.99869532878882429517\ldots$ | ceiling $0.99869533$ |
| $\gamma$ | $0.00136007154213580221\ldots$ | floor $0.0013600$ |
| $1+\gamma$ | $1.00136007154213580221\ldots$ | floor $1.0013600$ |

**Verifier lines 1–67, 69–142.** The signed integer divisions after extracting exact dyadic endpoints are correctly directed, including the negative ceiling. The 80-digit decimal context suffices for these short scaled integers. Selecting the farther endpoint by comparing upper endpoints is conservative for the lower angle. My version uses exact integer cell endpoints and $2\arcsin$ with positive series terms instead of arccos. The sum of arc bounds passes in every cell.

**145–239.** The docstring at 152 has $128$ instead of $352/3$. The implementation at 173 matches the proof. As a separate prefactor calculation, write $`F(z)=\sum_{j\ge0}(2/3)_j z^j/[j!(3j+1)]`$. Reflection of the beta integral gives $`C_0=\sqrt[3]{4}/F(1/2)`$, evaluated without a Gamma library. The square check at 188 is a tolerance check. The exact value follows by reflection, while the certificate's $0.499999999999999$ is the floored ball endpoint. For each of the six indicated aspect ratios my check bounds the omitted nome-product factors after 12 terms between $1-8q^{25}/(1-q^2)$ and one, and bounds the beta-series tail. The cubed ratio is the product correction times $F(m)^3$. All six strict gaps are positive, even at 15 where the gap is about $6.69\cdot10^{-42}$. Ratios displayed as `1.0` are rounded. These spots support the calculation, while the analytic argument covers the continuum.

**242–317, 518–603.** The integer recurrence in millionths starts at 100, takes 245 updates $t\gets\lfloor103t/100\rfloor$, and prepends threshold zero. No fallback or cutoff fires. The endpoints are 103 and 117153. I used physical strip width $0.494813/400$, subtracting the physical shift before dividing by $D_{\min}(1+\eta)/2$, and evaluated the radical as $(1-u)(1+u)$ with $u$ the clipped normalized argument. This reproduced all nine sample rows and the entire active set. All 98,000 differences have determinate sign, the smallest absolute physical difference exceeds $4.63\cdot10^{-7}$, and every radicand exceeds $0.0485$. A separate line trace checked the actual Arb branches. At 302–303, setting the radical to zero for an interval **straddling** zero could underestimate height and overstate modulus for other inputs. Replace that branch with a failure or an enclosing square root of the nonnegative part. It never fires here. Midpoint order at 309 alone is not a monotonicity proof. The formula proves it directly. In line 238 of the proof, label the range $M_{\rm low}$ since there is no certified upper bound on the true polygon modulus there.

**604–639, 650–718.** With $\lambda=490,\ \mu=4103/500000$, my independent summation by parts uses $P_0=0$, $`P_i=p_i`$ for $1\le i\le T$ and $P_{T+1}=1$. Then the sum is $`\sum_{k=0}^T e^{-490\eta_k}(P_{k+1}-P_k)`$, including the constant term automatically. All coefficient differences are strictly positive. The program uses the full ball for the sum to compute $\rho$, correctly avoiding multiplication of rounded table entries. Line 634 tests the unrounded strict inequality. Line 638 checks the minimum geometric scale only. The asymptotic tail and existence of $`R_*`$ require the mathematical proof. Run with assertions enabled. Line 8's strict inequality for the floor needs the same fix as the issue.

**320–398, 401–515, 640–648.** Exact witness enumeration gives $`p_1=46/64,\ p_2=63/64`$. The toy bad event is exactly at least three open sites. Three singletons suffice and two sites cannot meet the budget disjointly. Thus the probability is $42/64$. The right side is $12.140369347121\ldots$, a vacuous bound, with $12.1403693471$ a nearest rounding. It tests implementation only. The separate floating-point grids reproduce 1,071 cover positions with worst distance $0.004197991901$ and 1,390, 1,346, 1,256, 1,120 ellipse samples respectively. Minimum slacks rounded to 12 places are $0.000570236982,0.000580717839,0.000624695483,0.000816321873$. The total of 5,112 includes $D=1$ as well as both rings. The diagnostic grids use ordinary floating point. Narrow the blanket certification wording at lines 26 and 224 to the decisive bounds.

### Mutation controls

| Single change | Independent result | Submitted verifier in a separate copy |
|---|---|---|
| $N=888$ | Last-cell margin $`<-1.62069\cdot10^{-6}`$. At the outer rim the inner ring is out of reach and the outer half-width is too small. | Exit 1 at line 125 |
| $\mu=0.008209$ | $`\rho>1.00016449`$ | Exit 1 at line 619 |
| $\mu=0.008205$ | Fails the exact integer power comparison | Exit 1 at line 634 |
| Permit reuse of open sites | Toy count rises from 42 to 63 | Independent control only |
| Compare the rounded decimals strictly | Equality detected | Independent control only |

The independent checker treats an unexpected pass or a failure for a different reason as an error.

## Primary-source audit · lines 252–264 and issue references

I opened the linked papers and reference entries directly. The [PC-8524 page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8524) loads its contents with JavaScript. I checked the full [official data record, key PC-008524](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/data/commons/p/426.json) as well. It specifies site counts on the rhombus and asks for an exact evaluable value. The submission addresses a proper part of that question.

| Proof reference | Finding |
|---|---|
| 1 · [Aizenman–Burchard](https://arxiv.org/pdf/math/9801027#page=9) | Theorem 1.3, the discussion of (1.21) and Appendix A, especially Theorem A.1, give roughness and a strict lower exponent under the crossing hypotheses for the planar models. No explicit numerical improvement for this model is stated there. |
| 2 · [Ambrosio–Miller–Yuan](https://arxiv.org/pdf/2507.15589#page=14) | The paper concerns tightness of metric approximations and discusses the shortest-crossing problem, the qualitative bounds and numerical scale. Background only. |
| 3 · [van den Berg–Kesten](https://sites.math.northwestern.edu/~auffing/papers/vBK.pdf#page=8) | Section 3, Theorem (3.3), inequality (3.4), gives BK for increasing events on independent binary coordinates. The induction above matches the open-witness use here. |
| 4 · [Cardy](https://arxiv.org/pdf/hep-th/9111026#page=7) | Equation (8) gives the cross-ratio formula. The subsequent rectangle parametrization uses a different elliptic variable. The length integral above checks conversion. Rigorous applicability uses Smirnov. |
| 5 · [Damron–Hanson–Sosoe](https://arxiv.org/pdf/1708.03643#page=2) | Theorem 1 is formulated for square-lattice bonds. The abstract and discussion immediately following (1.4) give the triangular-site consequence with exponent strictly below $4/3$. This historical upper bound is unused in the lower-bound proof. |
| 6 · [Đanković–Markering–Miller–Yuan](https://arxiv.org/pdf/2604.14122#page=5) | Section 1.3, pp. 5–6, specifies triangular coordinates, the half-open parallelogram and graph distance. [Corollary 1.2, p. 7](https://arxiv.org/pdf/2604.14122#page=7) gives the conditional expectation and fixed quantiles comparable to a common $n^{\beta+o(1)}$ normalization. Choose the geodesic branch. This external theorem is needed only for the identification of the exponent. |
| 7 · [Grassberger](https://arxiv.org/pdf/cond-mat/9906309#page=6) | Reports a two-dimensional simulation estimate $1.1306\pm0.0003$. Appropriate as numerical context only. |
| 8 · [DLMF 20.5](https://dlmf.nist.gov/20.5#E2) and [20.9](https://dlmf.nist.gov/20.9#E1) | Equations 20.5.2–3 evaluated at zero and 20.9.1–2 give the quotient and period ratio. [22.2.1](https://dlmf.nist.gov/22.2#E1) directly confirms the nome convention. |
| 9 · [Schramm](https://arxiv.org/pdf/math/0602151#page=20) | Problem 3.3 asks for the conditional shortest-crossing expectation exponent in a square. PC-8524 chooses the rhombus. No shape-universality assertion is needed here. |
| 10 · [Smirnov](https://www.unige.ch/~smirnov/papers/percras-j.pdf#page=3) | Theorem 1 and Corollary 1 cover the critical triangular model. The fixed polygons have accessible marked points. The comparison above justifies the cell convention. |
| 11 · [Zhou–Yang–Deng–Ziff](https://arxiv.org/pdf/1112.3428) | The abstract gives $1.13077(2)$ in two dimensions, a numerical estimate only. |

### Prior art and duplicates

I searched the public [Physics Commons issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-8524%22) across states using both problem IDs, the two recent arXiv IDs, `chemical distance` with percolation, `shortest crossing` and `1.00136`. I also examined the broader percolation solution results and the [public contributions data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/data/commons_contributions.json). I found only #4112 matching this claim and no earlier matching entry among the 2,102 solution records returned. The bare substring 8524 also occurs in an unrelated commit identifier for PC-2732.

Web and full-text literature searches covered chemical distance, shortest-path dimension, quantitative tortuosity bounds, planar percolation crossings and geodesic CLE exponents. In addition to the references above, [Damron–Hanson–Sosoe, p. 2](https://arxiv.org/pdf/1506.03461#page=2) explicitly discuss the lack of a numerical lower improvement at that time. [Miller–Yuan, p. 8](https://arxiv.org/pdf/2508.10470#page=8) and [Đanković et al., §1.2.2](https://arxiv.org/pdf/2604.14122#page=4) still summarize qualitative bounds. I found no earlier explicit numerical lower bound for this exponent in the sources checked. Replace the universal priority assertion with “the first such bound we found.” Public searches cannot certify priority.

There is useful prior art on **Lemma 3**. [Kleban–Zagier, *Crossing Probabilities and Modular Forms*, equations (13), (16), (19)–(20)](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.1023/A%3A1026012600583/fulltext.pdf#page=7) give

```math
 C(M)=\frac{2^{7/3}\pi^2}{\sqrt3\,\Gamma(1/3)^3}
 \int_M^\infty e^{-\pi t/3}\prod_{j\ge1}(1-e^{-2\pi jt})^4\,dt .
```

Dropping the product and using $\Gamma(1/3)\Gamma(2/3)=2\pi/\sqrt3$ gives exactly $C_0e^{-\pi M/3}$ for **all** $`M>0`$. This earlier identity independently confirms the decay estimate. It does not supply the multiscale argument or the numerical shortest-crossing result.

## Decision

The necessary corrections are local. In particular, retain the unrounded strict comparison, qualify the shortest-path and cut-strip statements, clarify the discrete boundary convention and specify realizable words when invoking the common finite box. These changes leave all parameters and the conclusion intact. The certificate validates the numerical inputs. The geometric, probabilistic and limiting arguments are established analytically.

VERDICT: Minor issues only
