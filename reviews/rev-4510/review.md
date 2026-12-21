# PC-90518 · Independent review of solution #4510

**Recommendation — Minor issues only.** Theorem 1 is correct. The proof gives a fixed positive constant and uniform convergence on the entire requested interval. I found no gap in the mathematics. The posted evidence for one ancillary claim about rebuilding the PDF contains a self-comparison. I would correct the reproducibility wording and trace before relying on that claim.

Reviewed 21 December 2026. The target is [Bo Chen's submission #4510](https://github.com/OpenRSI-Foundation/physics-commons/issues/4510) at [commit `99e1253ff3815fef9b1d4d16142e82b6167eb107`](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/tree/99e1253ff3815fef9b1d4d16142e82b6167eb107). The [original problem #3868](https://github.com/OpenRSI-Foundation/physics-commons/issues/3868) was [accepted as PC-90518](https://github.com/OpenRSI-Foundation/physics-commons/issues/3868#issuecomment-7903946911). The required conclusion is near-certain eventual occupation at $q=cp^2/\log(1/p)$ for some absolute $`c>0`$. The finite-volume certificate in the problem is optional. The submitted infinite-volume proof suffices.

**Decisive point.** In a description of an interface, the event being charged asks only for closures at distinct marks and absence of initial occupation on specified cells. For a piece with two concave turns, a binary choice of end supplies the needed interval even when the middle run has unknown position. Many paths can witness the same event. Charging that event once and using the total turn budget makes the bound uniform over all rectangles. A construction with overlapping boxes then carries eventual occupation from a rare finite seed to the origin.

## Primary sources and scope

I read [the pinned TeX](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/PC90518.tex), checked the text streams of all six pages of the [pinned PDF](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/PC90518.pdf) against the argument, and inspected the [author-supplied audit](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/independent/INTERFACE-REVIEW.md), [code](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/independent/interface_audit.py), [README](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/README.md), [manifest](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/SHA256SUMS), [overview](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/AI_TRAJECTORY.md) and [event log](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/trace/ai_trajectory.jsonl). The audit and trace are supporting materials from the submission. The reasoning and checks below are independent of their conclusions.

The bibliography at lines 297–305 has a single entry. I opened the [exact GHLS v1 PDF](https://arxiv.org/pdf/2503.15746v1), the [arXiv record](https://arxiv.org/abs/2503.15746) and [Gravner's later author copy](https://www.math.ucdavis.edu/~gravner/papers/Polluted_Modified_BP.pdf). The [Crossref record](https://api.crossref.org/works/10.1214/25-ECP713) and [author's bibliography](https://math.ucdavis.edu/~gravner/papers/) confirm Janko Gravner, Alexander E. Holroyd, Sangchul Lee and David Sivakoff, *Polluted Modified Bootstrap Percolation*, *Electronic Communications in Probability* **30** (2025), 1–10, [DOI 10.1214/25-ECP713](https://doi.org/10.1214/25-ECP713). The [publisher page](https://projecteuclid.org/journals/electronic-communications-in-probability/volume-30/issue-none/Polluted-Modified-Bootstrap-Percolation/10.1214/25-ECP713.full) returned an access interstitial and a direct PDF request timed out. I used v1 for the mathematical references, as the manuscript specifies. It has 11 pages.

| Submission | Direct source check | Finding |
|---|---|---|
| Lines 38, 43, 45–52 | [GHLS `1, pp. 1–2](https://arxiv.org/pdf/2503.15746v1#page=1) | Same independent three-state law, persistent states and synchronous horizontal-plus-vertical rule. The paragraph following Figure 1 explicitly raises the iterated-log question. |
| Line 52, obstruction | [GHLS Theorem 1.1, (1.2), p. 2](https://arxiv.org/pdf/2503.15746v1#page=2) | $q\ge C_{\rm G}p^2/L$ gives $\theta\to0$ as $q\downarrow0$. This establishes the other side of the order claim. |
| Line 52, previous sufficient regime | [GHLS Theorem 1.2, (1.3), p. 3](https://arxiv.org/pdf/2503.15746v1#page=3) | $`q\le p^2/[L(\log L)^4]`$ gives $\theta\to1$ as $p\downarrow0$. The displayed theorem supplies the fourth power omitted from the shorter abstract. |
| Line 56, historical attribution | [GHLS `3, Lemma 3.2, p. 6](https://arxiv.org/pdf/2503.15746v1#page=6) | An occupied outside boundary interval drives growth under G1–G6. The new propagation lemmas have their own proof and allow residual dry cells. |

The GHLS theorems enter the comparison with earlier work. The lower bound in #4510 is self-contained apart from elementary geometry, probability and standard facts whose needed arguments are detailed below. I checked the cited statements in their original source. I did not undertake a new proof of GHLS's separate obstruction theorem.

## Proof audit by manuscript line

Line numbers refer to the pinned TeX. Each manuscript page corresponds to one section. The section and line references below cover every step used in Theorem 1. Lines 1–36 and the page breaks, spacing and closing commands are presentation only.

### Page 1 · Model, quantifiers and scales

- **38–52.** Wet means occupation at some finite time, including time zero. At fixed $p$, one uniform random variable per site assigns occupied on $`[0,p)`$ and closed on $`[p,p+q)`$. Increasing $q$ can only remove possible infections, by induction on time. Thus the infimum occurs at the endpoint and the endpoint belongs to $[0,1-p]$ for small $p$. The ratio to the earlier sufficient endpoint is $c(\log L)^4\to\infty$. The two one-sided results locate the order up to absolute factors. Neither an optimal constant nor a discontinuity at a specific multiple is asserted. The density wording in the abstract follows from translation ergodicity of the terminal field, a translation-equivariant function of the independent initial states.
- **54–56.** The introductory cost $qL/p^2$ applies directly to two turns. The cost for large $j$ can be greater. Lines 173–213 make the aggregate estimate precise.
- **58–68.** Write $\ell=\log L$. For $L\ge3$, $10L/p\le W\le11L/p$, $1000\ell W\le H\le11011 L\ell/p$ and $|B|=(12H+1)^2\le169H^2$. There are at most $2|B|$ intervals to test. A fixed one is empty with probability $(1-p)^W\le e^{-pW}\le p^{10}$. The union bound gives $O(L^2\ell^2p^8)$. Markov's inequality applied to the number closed gives $10|B|q/H\le1690Hq=O(cp\ell)$. Both errors vanish uniformly, including at $q=0$.

### Page 2 · From a division to distinct marks

- **73–78.** Any two eventually occupied neighbors stay occupied after the later of their two finite occupation times. An open site with such a perpendicular pair would be infected at the next step at latest. Restriction to a rectangle drops some neighbor tests. This proves admissibility even if the source of activity lies outside. In the broader family of admissible divisions the wet sites have no additional initial-state requirement.
- **80–82.** The cyclic coloring around a vertex changes 0, 2 or 4 times. A boundary vertex has at most one separator, perpendicular to that side and away from rectangle corners. At degree four, routing around the two dry quadrants gives two disjoint passages after cuts of size less than half an edge. All internal continuations have degree two after splitting. Each finite component is a simple arc or simple polygon. The oriented edges fit with dry on the left. A left turn has the same dry cell on both edges with two perpendicular wet neighbors, so identifies a closed site. This includes both turns of a split junction.
- **84–88, (1).** The two small bends of a cut total the original signed quarter-turn. A dry-inward loop has positive orientation and $v-k=4$. Joining an arc's endpoints along the boundary adds two endpoint turns and at most four rectangle corners. The closure is simple since no intervening point of the arc lies on that boundary. Thus $|v-k|\le4+6=10$. For a wet-inward loop the sign reverses and there is no need for a small-probability estimate.
- **90–116.** The diagrams have the indicated local pairings. In the last drawing the oriented sequence down, right, down, left, down gives a left turn, two right turns and a left turn. Its dots are on the dry side at the first and last turns.
- **118–124, (2).** Count adjacent pairs among the wet neighbors in cyclic order, treating absent neighbors as missing. Four wet neighbors isolate a single cell on its own loop. Three give two turns linked by the shared unit edge, also across a cyclic seam. Two or fewer give at most one. Hence all occurrences of a marked cell merge into one group and $n\le v\le2n$ off singleton loops. A straight dry-side run gives distinct successive unoccupied sites, so (i) actually gives length at most $W-1$. The paper's $W$ is safe. Each edge belongs to one passage and is selected at most once. The four sides of a cell give the multiplicity cap.

### Page 3 · Encoding, overlap and summation

**130–138, (3).** Read the marks in traversal order. On a loop begin with the first turn of a group and omit the entire return piece. Between groups the last convex corner of one and the first of the next delimit $j+1$ runs with only right turns in between. Corner-to-center offsets have absolute coordinate $1/2$, so a displacement between centers has sup norm at most $(j+1)W+1$. For given ordered cells and $j$, at most $M=4\cdot4\cdot4\cdot2=128$ codes specify the two corners, first direction and, when needed, which end to use. There is no choice of turn sense along the piece. Corner and direction determine the last direction by $j$ right rotations.

**140–154.** The following checks include the endpoint slack.

| Concave turns | Determination from the code |
|---|---|
| $j=0$ | For fixed corner offsets and direction, an integer length in $[1,W]$ determines the next center. No dry interval is charged. |
| $j=1$ | The two directed perpendicular lines intersect uniquely. Restrict first to feasible codes with positive lengths. The sum of lengths is the corner displacement in the 1-norm, at least $`\lvert u\rvert+\lvert w\rvert-2`$. The two runs give that many edge incidences or more. |
| $j=2$ | With horizontal outer lengths $a,b$, the horizontal corner displacement has magnitude $`\lvert a-b\rvert\ge\lvert u\rvert-1`$. Thus $`a+b\ge\lvert u\rvert-1`$. Take $`s=\max(0,\lfloor(\lvert u\rvert-1)/2\rfloor)`$ edges from the marked end of a long enough outer arm. This uses one bit. A suffix is read backwards with the original dry side, which lies on the right during the backward reading. The middle position does not affect this selection. Integer rounding gives $`s\ge(\lvert u\rvert-2)/2`$. Interchange coordinates for vertical arms. |
| $j\ge3$ | Only (3) is used. No intermediate vertices or run lengths enter the necessary event. |

**156–162, (4).** Fix one description with $n$ distinct marks $D$, $m$ selected incidences and support $U$. Discard codes using a cell more than four times. Every genuine interface survives, including one with marks in $U$. Then $|U\setminus D|\ge m/4-n$. The probability of the necessary event under the original product law is

```math
q^n(1-p)^{|U\setminus D|}
\ \le\ q^n e^{-p|U\setminus D|}
\ \le\ (qe^p)^n e^{-pm/4}.
```

This holds even for $`m/4<n`$. The argument bounds a joint event including (i) by a necessary event. Conditioning the product law on (i) would need a different justification. Every possible rectangle and admissible division giving the code implies this same event, so their number does not enter. Only after this estimate is it legitimate to drop restrictions on coincidences and sum the nonnegative weights. The resulting product is a numerical upper bound obtained by summing one next step at a time. It uses no independence among pieces.

**164–177, (5)–(6).** Here is an explicit choice of constants to check all the big-O estimates. These generous constants are mine. Take $L\ge3$ and write
$`S_a=\sum_{t\in\mathbb Z}e^{-p|t|/a}=1+2/(e^{p/a}-1)\le(1+2a)/p`$.
The first mark costs at most
$KcL\ell^2$ with $K=3\cdot169\cdot11011^2=61{,}469{,}755{,}347$.
For each subsequent mark the $qe^p$ factor is included below.

| $j$ | Bound before inserting $q,W$ | Result using $q\le cp^2/L$ |
|---|---|---|
| $0$ | $3MqW$ | $4224cp\le4224cL^{-2}$ |
| $1$ | $Mq e^{3p/2} S_4^2\le5Mq(9/p)^2$ | $51840c/L$ |
| $2$ | $Mq e^{5p/4}(6W+3)S_8\le4Mq(9W)(17/p)$ | $861696c$ |
| $j\ge3$, $t=j+1$ | $3Mq(2tW+3)^2\le75Mqt^2W^2$ | $1161600ct^2L$ |

For $j=0$, $L^2e^{-L}\le1$ in this range. For $j=2$, the free coordinate has at most $6W+3$ integer values by (3), and the selected length gives the exponential $e^{-p|u|/8}$ up to $e^{p/4}$. The direction code includes both orientations. For $t\ge4$, $t^2\le4^t$ and $1161600\cdot4^4\le(10^4)^4$. Also $L\le L^{j-2}$. Consequently $A=10^4$ works simultaneously for the proposed $A^{j+1}cL^{j-2}$ bound, uniformly in $j$.

### Page 4 · Lemma 2, a good box

- **183–194.** Every property in the definition is determined by finitely many sites of $B$. Admissibility quantifies over finite divisions, with no reference to the random evolution outside. Let $`J=\sum_{i<n}j_i`$. Arc end pieces and an omitted loop piece have nonnegative concave counts. Thus $J\le2n+10$ on arcs and $J\le2n-4$ on nonsingleton dry-inward loops. The latter have $v\ge4$, hence $n\ge2$.
- **195–203.** For $n-1$ entries with sum at most $T$, adding a slack variable gives $\binom{T+n-1}{n-1}\le2^{3n+9}$ for the larger budget, within the stated $2^{3n+10}$. This includes the empty list for $n=1$. There is no extra seam choice because the first mark and the ordered codes already range freely. The exponent of $A$ is $J+n-1\le3n+9$. The power of $L$ from transitions is $J-2(n-1)$, bounded by $12$ for arcs and $-2$ for loops.
- **204–210, (7)–(8).** Including the first mark raises each exponent by one to $13$ and $-1$. The coefficient is at most $2^{10}KA^9(8A^3c)^n$. Both $2^{10}KA^9$ and $8A^3$ are below $C=10^{50}$. Thus $C(Cc)^n$ is valid for all $n$ in the indicated ranges. Here $C$ is local to this proof, independent of the GHLS obstruction constant.
- **213–218.** For instance $c=10^{-51}$ gives $`r=Cc=1/10<e^{-1}`$. The loop sum is at most $`C\ell^2 r^2/[L(1-r)]=o(1)`$. An arc has at most $v+k+1\le4n+11$ runs, also for zero marks. Reaching length $H$ requires $n\ge(\lceil1000\ell\rceil-11)/4\ge100\ell$ for $L\ge3$. So the arc sum is at most $C\ell^2L^{13}r^{\lceil100\ell\rceil}/(1-r)\le C\ell^2L^{-87}/(1-r)$. Together with (i) and (ii), this proves $\delta=\Pr(B\text{ bad})=o(1)$ uniformly. Singletons and wet-inward loops remain permitted. The proof of Lemma 3 uses precisely these exceptions.

### Page 5 · Lemmas 3 and 4, growth

- **223–232.** A first dry site is entered across the midpoint of a separator. No arc endpoint can be on the launch side, since every pair along its row is wet. From the hit to an endpoint on a different side, the original polygonal length bounds the distance from below. The hypothesis gives at least $H$, which is forbidden. A loop lies strictly inside the rectangle. The segment from the starting boundary along centers passes only through wet cells and shared wet edges before the hit. The small corner cuts miss it. It therefore approaches this loop from the exterior and enters the dry side. The only permitted dry-inward loop is a singleton, whose cell is closed. A clean column rules that out. Interchanging or reversing axes preserves this argument.
- **234–245.** Activity requires two finite wet segments at offsets at most $H/4$. Launch upward and downward from the horizontal one in the stated subrectangles. For $|x|\le2H$ the side clearance is at least $3H+1/2-2H=H+1/2$. Even the last edge entering $|y|=5H$ is at distance $6H+1/2-(5H-1/2)=H+1$ from the far boundary. Hence the entire required part of every clean column is wet. The rotated argument gives the row statement.
- **247–270.** Neighbor centers shift one coordinate by $\pm H$. Every candidate coordinate is within $H+\lfloor H/4\rfloor\le2H$ of the old center along that axis. The number $`2\lfloor H/4\rfloor+1>H/10`$ beats the number of contaminated coordinates, separately for rows and columns. The two selected lines cover the neighbor's spans since $`4H<5H`$. Neighbor goodness is needed only to continue propagating. The strip picture is consistent with these intervals, with $12H$ the distance between extreme site centers.

### Page 6 · From local probability to the infinite lattice

**277–283, dependence.** For a fixed collection of $m$ distinct indices, choose a largest residue class modulo 13 in each coordinate before seeing the states. It contains at least $m/169$ indices. Two distinct members have box centers separated by at least $13H$ in some coordinate. The sum of the radii is $12H$. Since local goodness depends only on that box, the chosen events are independent. All $m$ bad has probability at most $\delta^{\lceil m/169\rceil}\le\delta^{m/169}$. This uses joint independence on disjoint site sets.

**279–283, the perimeter step.** A precise way to handle holes, repeated vertices and diagonal crossings in this short argument is as follows.

1. If the origin's good component is finite, orient the boundary of each of its unit cells counterclockwise and cancel shared sides. The remaining directed edges decompose into closed walks, since incoming and outgoing degrees match. The sum of their winding numbers about zero is one. Indeed, just the origin cell contains zero. Some walk therefore has nonzero winding.
2. The cell across each remaining edge is bad, since a good edge-neighbor would be in the component. Replace each edge by two segments via that exterior cell center, within a square avoiding zero. At each joint shortcut from one exterior center to the next, deleting repetitions. Both are corners of the unit square of centers around the joint. The shortcut triangle misses zero, because an integer point in that square can only be a corner and zero is neither exterior center. Winding is unchanged.
3. This gives a closed bad star walk of nonzero winding. Split at repeated vertices and use additivity of winding to retain a nonzero circuit with distinct vertices. Vertex simplicity suffices for the probability bound even if two diagonal edges cross geometrically. If desired, split such a crossing at the center of its unit square, shortcut each new passage along a side and retain a nonzero circuit. All four corners are bad and that square misses zero.

A nonzero winding walk has coordinate ranges bracketing zero, each of width at most its length $m$. Thus a starting vertex lies in $[-m,m]^2$. There are at most $(2m+1)^2 8^m$ candidate rooted walks. Apply the dependence bound to the $m$ distinct vertices of a circuit. Allowing extra counts for small $m$ only enlarges the sum. Writing $s=8\delta^{1/169}$ gives, for $`s<1`$,

```math
\Pr(0\text{ lies in no infinite good component})
\ \le\ \delta+\sum_{m\ge1}(2m+1)^2s^m
\ =\ \delta+\frac{s(9-2s+s^2)}{(1-s)^3}
\ =o(1).
```

**285–287, uniqueness.** Fix sufficiently small $p$ and any allowed $q$. From a specified root, a simple bad star path of $m$ edges has probability of existence at most $8^m\delta^{(m+1)/169}$, which tends to zero. Every infinite component of a locally finite graph has arbitrarily long simple paths from a vertex, so a countable union excludes infinite bad star components almost surely.

For an integer square $Q$ around zero, only finitely many bad star components can touch it or its star neighborhood. Adjoining them makes a finite star-connected $S$. Every external star neighbor of $S$ is good by construction. The radius- $3/4$ closed squares centered on $S$ overlap in their interiors at star neighbors. Their connected union has a simple outer polygon. Locally a pinch would require opposite sides on the same coordinate line, hence an integer center difference of $3/2$, impossible. Collinear overlaps of same-facing sides merely extend a boundary edge. With no pinches, boundary cycles are disjoint, and connected interior gives one outer cycle. Holes do not affect it.

Round the two coordinates of a point on that cycle to nearest integers, recording both choices at a half-integer. Each edge has one fixed coordinate equal to an integer plus or minus $3/4$. No double tie occurs. At a corner both coordinates avoid ties. The recorded indices therefore form a nearest-neighbor closed walk. None lies in $S$, since distance at most $1/2$ from such a center would put the boundary point strictly inside its square. A recorded index is within sup distance $`3/4+1/2=5/4<2`$ of some center in $S$, hence at integer distance one and good.

An infinite simple good path from $Q$ leaves the bounded outer polygon. At its crossing the nearest index is an endpoint of the crossing lattice edge. The walk thus meets every such path. If two infinite good components existed, choose a square containing one point of each and take infinite simple rays from the two points, available by finite branching. The common good walk would join them. This holds simultaneously for the countably many squares. It avoids any assumption of finite energy for the dependent block field.

**289–293, seed.** Let $E$ mean the origin index lies in an infinite good component and $F$ mean every site of $B_0$ is initially occupied. Forcing an initial site to be occupied preserves (i) and (ii). In any now-admissible division this site must be wet, and all requirements on the remaining dry sites were already satisfied before the change. Thus previously good boxes stay good, including any overlapping the forced region. Connectivity to infinity persists. The forced product sample has the original law conditioned on $F$, so
$`\Pr(E\cap F)=p^{|B|}\Pr(E\mid F)\ge p^{|B|}\Pr(E)>0`$.
Positivity for each fixed $p$ is sufficient, even though the seed probability can be extremely small.

The independent product measure is mixing under translations by $H\mathbb Z^2$ for fixed positive integer $H$, by disjointness for separated cylinder events and approximation for general events. The existence of such a seed somewhere in an infinite good component is invariant and has positive probability, hence probability one. By uniqueness every index in the infinite component connects to a seed by a finite path of good indices. Induction using Lemma 4 gives activity along that path. Each occupied segment is finite, so its eventual occupation is realized by a finite maximum of occupation times. This makes the argument valid for the synchronous dynamics even when the path length is random.

**295, conclusion.** The origin column in $B_0$ fails cleanliness with probability at most $(12H+1)q=O(cp\ell)=o(1)$. On cleanliness and membership in the infinite component the wet horizontal segment reaches the origin column, and Lemma 3 takes it to the origin, or it already lies there. No independence of these events is needed. Up to null events at each fixed pair $(p,q)$,

```math
1-\theta(p,q)\ \le\ \delta+\frac{s(9-2s+s^2)}{(1-s)^3}+(12H+1)q .
```

The bounds on $\delta$ and the column cost are uniform in the whole interval. The right side therefore tends uniformly to zero, proving precisely Theorem 1. There is no need for a common probability-one event for uncountably many parameter values.

## Reproduction and independent checks

The target directory contained `TARGET.md`. I fetched the eight files read-only from the specified GitHub revision. The manifest and all five covered SHA-256 digests matched. I inspected the Python before running it, used a disposable copy in `/tmp`, left assertions enabled and recorded stdout verbatim in [verification_output.txt](verification_output.txt). The replay exited 0 with empty stderr. [verify_review.py](verify_review.py) contains no submitted source, manuscript, trace or PDF. It runs offline with Python 3.9+ and the standard library.

```sh
python3 -ISB verify_review.py
python3 -ISB verify_review.py --pinned-dir PATH_TO_PINNED_CHECKOUT
```

The first command runs all independent checks. The second also checks the manifest and five files against fixed digests, inspects the trace when supplied, and executes the digest-checked verifier in a fresh temporary directory that is removed on exit. Both commands passed. Their independent output was identical.

### Submitted verifier and independent replication

| Submitted lines | Covered claim and check |
|---|---|
| 6–45 | The submitted code builds a directed map from dry cells. I scanned horizontal and vertical neighbor disagreements, linked undirected midpoints, then oriented whole components using dry normals. The 160,708 ambiguous continuations are two per alternating junction. |
| 46–86 | The submitted code classifies loops by turn sum. I used signed area to check the sum, computed forced cells independently and checked grouping and seam adjacency. Both counts give 219,412 arcs, 1,328 nonsingleton dry loops, 8,720 singleton loops, 628 wet loops and 70,992 double marks. |
| 87–122 | Submitted counts in order $j=0,1,2,\ge3$ were 11,488, 21,920, 6,352 and 2,808. I checked all choices of omitted piece and regenerated selected midpoints from the code. Counting all pieces before omission gives 12,816, 21,920, 6,352 and 2,816. The excess $43{,}904-42{,}568=1{,}336$ is one piece per loop with at least two marks. There were 2,960 loop seam tests. The independently counted descriptions include 21,648 selecting a mark and 512 repeating a cell. |
| 124–146 | $\sum_{w,h=1}^4 2^{wh}=74{,}954$ assignments. The 5,390 bottom-launch tests agree under the minimal forced closed set. Scanning all four sides gave 67,148 first hits, including 21,560 on clean lines. Adding closures can only remove clean candidates. |
| 149–157 | The small rectangles have no positive-length two-turn selection. The submitted stretched shape and transpose gave two. My separate notch family varied arm lengths, width, orientation and reflection. In 384 cases there were 288 positive selections covering 1,032 arm edges. |

I also compared terminal states with the largest admissible dry set on all 729 ternary $3\times2$ boards with no exterior inputs, and checked 2,916 single-site forcings. For uniqueness I rasterized radius- $3/4$ squares on a quarter-unit mesh for every nonempty star-connected subset of a $3\times3$ grid. All 388 sets, including 16 with holes, gave a connected external nearest-neighbor walk, with 4,592 checked lattice-edge crossings. The checks of the composition counts, powers, margins and spacing for $1\le n,H\le256$ supplement the general inequalities above. The logged base-10 values are illustrative bounds, using $c=1$ for the elementary estimates and $Cc=1/10$ for the tails. A positive logarithm means the estimate exceeds one at that sample. In particular the large prefactor makes the loop estimate vacuous at the sampled scales. The limit follows from $\ell^2/L\to0$.

### Negative controls

Each control reruns an unmodified passing case and then requires the specified mathematical invariant to fail. An unexpected exception, wrong failure or surviving mutation fails the verifier. All seven were rejected.

| Deliberate change | Witness and failure |
|---|---|
| Pair around wet quadrants | A $2\times2$ checkerboard loses the forced convex marks. |
| Request projected span plus two edges | A $17\times7$ notch lacks the requested length. |
| Drop the allowance for marked cells | An interior L triomino has a retained one-turn piece with selected cells already marked. There need be no additional unoccupied site to charge. |
| Allow two occupied neighbors on the same axis | A three-site row separates the resulting dynamics from the greatest admissible dry set. |
| Allow $J\le2n-3$ for loops | The worst exponent including the first mark rises to zero, losing summability in $L$ by this estimate. |
| Replace 13 by 12 | Same-class boxes can share a boundary line. |
| Replace $3/4$ by $1/2$ | Two diagonal squares touch at a pinched corner. |

Finite enumeration tests geometry, bookkeeping and implementation. The review above supplies the probability estimates and infinite-volume proof.

## Prior art and duplicate check

I searched GitHub issues and repositories by `PC-90518`, `pc90518`, `90518` within Physics Commons, and the model name. I also checked the discussions on the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3868) and [solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/4510), and searched the web and arXiv literature index using the model name, title, author names, log-log removal, obstacle density and critical scaling. The only matching solution I located was #4510. The other Physics Commons hit [#4501](https://github.com/OpenRSI-Foundation/physics-commons/issues/4501) asks about infection-time asymptotics in the unpolluted model. The proposal is a statement of the problem, and the matching repository is the submitted one.

- The closest result is [GHLS, pp. 2–3](https://arxiv.org/pdf/2503.15746v1#page=2). The fourth power of $\ell$ in the old sufficient condition cannot absorb a fixed positive prefactor at the new scale. The standard two-neighbor model on p. 2 has a different update rule.
- [Ghosh's 2022 dissertation, Chapters 2–3, Theorems 3.0.1–3.0.2](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu166109554423144&disposition=inline) studies general update families and power bounds for a half-probability threshold. Those statements do not give the limit in PC-90518.
- [Threshold two in dimensions at least three](https://arxiv.org/abs/1705.01652) and [polluted bootstrap percolation in three dimensions](https://arxiv.org/abs/1706.07338) address different lattice dimensions. [Cartesian grids](https://arxiv.org/abs/2506.18345) studies extremal initial sets on finite graphs. [Two-stage bootstrap percolation](https://arxiv.org/abs/2509.16541) allows successive state changes, unlike permanent obstacles here.

This is a search result as of the review date. Index delays, private work and other terminology limit any claim of priority.

## Exact editorial findings

1. **Rebuild evidence.** The issue and [README line 15](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/README.md#L15) claim byte-identical extracted text from a clean rebuild. In the [sanitized trace, lines 63–64](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/trace/ai_trajectory.jsonl#L63-L64), both inputs to `cmp` run `pdftotext -layout PC90518.pdf -` in the same directory. The trace also changes into a fresh compile directory without showing how the TeX got there. As published, the self-comparison cannot establish equality with the original. Sanitization may have collapsed distinct paths. The hashes on line 64 match the pinned PDF and TeX, and the PDF has the reported 201,543 bytes. I decoded page streams using the embedded character maps and checked the argument against the TeX, including the table and equations. A few large math glyphs, including sum signs and delimiters, were unresolved in that extraction. I used the TeX for those symbols. I found no substantive discrepancy. I did not run a TeX installation or compare two freshly extracted files under this review's strict filesystem boundary. Keep the supplied PDF separate, build the TeX twice in a fresh directory, extract both to distinct named text files with the same options, then compare those files and retain their hashes. Alternatively omit the byte-equality assertion.
2. **Trace scope.** The [overview, lines 5–6](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/AI_TRAJECTORY.md#L5-L6) correctly reports 64 chronological events in four sessions, from 09:32:57.775 to 10:06:15.464 UTC, with 5 assistant messages, 33 calls and 26 outputs. Seven calls lack a matching output in this extract. Unrelated material survives, for example [event 54](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/trace/ai_trajectory.jsonl#L54) describes a build for a different paper. Describe the log as a partial sanitized record and remove unrelated fragments. These counts cannot independently authenticate the model identity or establish independence of the submitted audit.
3. **Precision of summaries.** In the issue's method summary, qualify the per-piece $qL/p^2$ cost by specifying the two-turn case, with total turning controlling the other cases. In the [README line 17](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/99e1253ff3815fef9b1d4d16142e82b6167eb107/README.md#L17) and issue, call the 1,328 dry loops *nonsingletons* and describe the two long examples as a $36\times15$ shape and its transpose. The submitted code labels the counts consistently once this convention is clear.

These points affect presentation and supporting evidence. The proof itself establishes the requested endpoint. All online operations were read-only. The temporary copies were removed.

VERDICT: Minor issues only
