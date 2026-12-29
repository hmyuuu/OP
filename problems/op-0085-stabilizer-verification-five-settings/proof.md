# A restriction on five-setting stabilizer states

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

Write $r$ for the greatest dimension read by one Pauli setting, $s$ for the least number of settings whose read spaces span, and $d$ for the least weight of a nonidentity stabilizer. All dimensions are binary. For any stabilizer state on $n$ sites,

$$
\boxed{\quad s\ge 5\ \Longrightarrow\ n-r\ge 13.\quad} \tag{1}
$$

In particular, a single setting of rank at least $n-12$ guarantees the existence of a four-setting verification, with no bound on $n$.

The accompanying certificate also proves the following statements.

* Every state on at most 17 sites has $s\le4$.
* At 18 sites, $s\ge5$ implies **$s=5$, $r=5$ and $5\le d\le 8$**. In particular, every 18-site state with a nonidentity stabilizer of weight at most four admits four settings.
* In that remaining 18-site case, measuring the support of any stabilizer of weight five along its own letters leaves a state on the 1,194-row 13-site list in the certificate, up to local Clifford operations and permutations.

The first small-size bound was reported in the OP-0085 proposal. This proof checks it independently. The argument for (1) treats arbitrarily many removed sites using only **one-site extensions** of small states. The weight-four result uses a different construction that handles three arbitrary neighbourhoods simultaneously.

These are partial results. They do not determine whether $n_5\le28$.

## 1. Binary model and two lifting facts

We ignore signs, since the signed group maps bijectively to its binary image. Write a Pauli as $(x,z)$ with local labels $I=(0,0)$, $X=(1,0)$, $Z=(0,1)$ and $Y=(1,1)$. A pure stabilizer group gives a Lagrangian subspace $L$ of dimension $n$ for the form $x\cdot z'+z\cdot x'$. A setting specifies a line at each site. A subspace is readable if at each site its image has dimension at most one. The verification rule in OP-0085 is that the sum of the read spaces equals $L$. Both this rule and weight are invariant under site permutations and arbitrary invertible binary transformations at each site, which permute the three axes.

Here are elementary details of the graph conventions used below. A partial choice of axes with no nonzero stabilizer supported on the chosen sites and aligned there can be extended one site at a time. At most one axis can spoil the property at the new site, since two offending words using different axes there would anticommute. A completed choice can therefore be rotated to $Z$, giving an invertible projection to $x$. In these coordinates $L=\{(x,Ax)\}$, where commutation makes $A$ symmetric and local phase changes clear its diagonal. Thus $A$ is a simple graph. We use the same argument when some axes have already been fixed. A local complementation at $i$ toggles edges inside its neighbourhood. It preserves the state up to local axes, as seen by exchanging $Z,Y$ at $i$ and $X,Y$ at its neighbours in the generator matrix and reducing back to graph form.

On a graph, the equations at site $i$ for axes $Z,Y,X$ have rows $e_i,e_i+A_i,A_i$, respectively. A proper three-colouring gives three settings by using $X$ on each colour in turn and $Z$ elsewhere. For disjoint unions, $r$ adds and $s$ takes the maximum, by restriction and parallel use of the component settings.

**Contraction.** Impose a line at one site and discard that site, with signs suppressed. On an entangled site the constraint has codimension one and restriction to the remaining sites is injective on its kernel. Indeed, a vector supported only at that site would give a product factor. The image is a stabilizer state on one fewer site. A product site simply drops out. Graphically $Z$ deletes the site, $Y$ first locally complements it, and $X$ first pivots along any incident edge by three local complementations in neighbour, site, neighbour order. These formulas follow from the axis changes just described. An isolated site can be deleted directly. In particular $r$ cannot increase under contraction. When $t\in L$ violates the line constraint, the kernel has dimension $n-1$. If the contracted state has a three-setting cover, lifting the three settings using the specified line spans the kernel. This also holds for a product site, since in this case a violating $t$ forces the aligned local factor to be zero. Adding $t$ to the span then gives $L$.

**One-vertex extension.** Add a vertex with neighbourhood vector $w$ to a graph $B$ on $b$ sites. We use $B$ also for its adjacency matrix. Suppose a setting on $B$ reads exactly $U$ and $w\perp U$. Then this setting extends to read every label $(u,0)$ for $u\in U$ and at least one label $(p,1)$.

To see this, let $D$ be the product of the chosen local lines in the $2b$-dimensional Pauli space. It is Lagrangian, as is $L_B$. Orthogonality says $(0,w)$ annihilates $L_B\cap D$, so it belongs to $L_B+D$. Thus for some $p$ the word $(p,Bp+w)$ belongs to $D$. Choose the new axis to match the letter of $(p,1)$ at the added vertex. All the old words have zero there by orthogonality. The same construction works with several added vertices if just one is active and the others use $Z$. Edges among those vertices are immaterial.

A related fact used in the enumeration is that every extension of a graph is locally equivalent to an extension of any equivalent representative of its base, provided the same sites are kept. Apply the equivalence on the base only. The $x$-projection is invertible on the subspace with the added $x$ coordinates zero after those sites are discarded, and the added $x$ coordinates remain free. The full projection is therefore invertible. Clearing the diagonal gives the required graph. This works for any number of added sites.

## 2. Small-state data used in the proof

The following finite inclusions are certified in Sections 5–6. They allow surplus cases.

**A.** Through nine sites three settings suffice. Through twelve sites, a connected state without a three-setting cover is equivalent to one of the following graph6 representatives from the problem materials.

~~~text
Q10  I`GO\|}~w
Q11  JGCOOL^Nv~_
R1   K`?GOGBJy~F~
R2   K@?H?_JPo^u^
R3   K?D__SWGwNs{
R4   K@?GOGBJx~z|
~~~

**B.** Every connected state on eleven sites has $r\ge4$. On twelve, thirteen and fourteen sites all connected states with $r\le4$ occur up to equivalence on certified lists of lengths 12,323, 1,194 and 19. On fifteen sites the corresponding list is empty. The rows of the fourteen-site list are covered by the seven indices $0,2,5,6,8,14,18$, numbered from zero. The lists need not be irredundant.

## 3. Proof of the rank restriction (1)

Fix a maximum-rank setting $M$ and let $T$ be its read space, of dimension $r$. Since each local image is at most one-dimensional, there are $r$ sites $J$ whose single binary coordinates on the chosen axes give coordinates on $T$. Take the basis $t_i$ with a single nonidentity letter on $J$, at $i$, for each $i\in J$. Choose an axis different from $M_i$ on each site of $J$ and call it $Z$. The resulting simultaneous constraints $x_J=0$ are independent, by evaluation on the $t_i$.

The kernel projects injectively to the other $b=n-r$ sites. Indeed, a word in this kernel supported on $J$ has only $Z$ letters there and commutation with every $t_i$ makes all of them zero. The projected kernel is thus a stabilizer state $B$. Put it in graph form, using any desired equivalent representative. As in Section 1 the full state has graph form with this induced base, possibly with edges in $J$. The letters of $t_i$ at $i$ can be $X$ or $Y$. Its letters on the base, denoted $P_i$, are aligned with a common setting $N$, the transformed restriction of $M$.

Two observations will be useful.

1. **The setting $N$ has zero rank on $B$.** Any word of $B$ aligned with $N$ lifts to a kernel word with $Z$ or identity on $J$. Commutation with each $t_i$ forces identity on $J$. That would be a word of $T$ vanishing on its information set, so it is zero.
2. **A cover of $B$ can absorb the $t_i$.** Suppose each $P_i$ is aligned with at least one of the settings of a cover of $B$. Assign $i$ to one such setting. In extending a setting to the full graph, use $M_i$ at its assigned sites and $Z$ at the others. The kernel lifts of the words read on $B$ vanish at every assigned site by commutation with the corresponding $t_i$. Therefore these settings together read the entire kernel in span, as well as all $t_i$.

If $s\ge5$, three settings cannot cover $B$, since their $Z$ lifts together with $M$ would suffice. Suppose $b\le12$. By A, the base is a disjoint union of a listed component $C$ and a remainder $F$ on at most two sites. The ten possibilities are in the next table.

Fix one $i\in J$ and discard all other sites of $J$ by $Z$ contraction. The result $E$ is just $B$ extended by a single vertex with some neighbourhood $w$. The word $t_i$ survives on $E$ with $x_i=1$. In the full state the subspace $x_{J\setminus\{i\}}=0$ projects isomorphically onto $E$. Therefore **three settings on $E$ cannot span modulo $t_i$**. Otherwise their lifts, plus $M$, would cover the full state. In particular, $E$ cannot be three-covered, and every single-site axis constraint giving a three-covered contraction of $E$ must be satisfied by $t_i$, by Section 1.

The finite check uses these necessary conditions. It also uses observation 1 in the following inexpensive form. For the nonidentity letters of $P_i$, the associated equation rows on $B$ must be independent, since they are a subset of the rows of the invertible setting matrix of $N$.

| Case | $C$ | $F$ | Site $j$ in $C$ | Distinct surviving $P_i$ |
|---:|:---|:---|---:|---:|
|0|$Q_{10}$|empty|0|31|
|1|$Q_{11}$|empty|1|42|
|2|$Q_{10}$|one site|0|93|
|3|$R_1$|empty|6|115|
|4|$R_2$|empty|2|53|
|5|$R_3$|empty|3|56|
|6|$R_4$|empty|3|82|
|7|$Q_{11}$|one site|1|126|
|8|$Q_{10}$|two isolated sites|0|279|
|9|$Q_{10}$|one edge|0|403|

In every row the verifier checks both properties below. Site indices start at zero in the displayed graph6 labelling.

* Each of the three axis contractions of $C$ at $j$ has a three-setting cover.
* Among the surviving restrictions, every $P_i$ touching $j$ acts trivially on the rest of $C$.

For the second property the verifier ranges over **all** $2^b$ choices of $w$, including zero. It accepts a local-complementation path as a witness only after finding a proper three-colouring at its end. When only some successful contractions have been supplied, it retains all words consistent with them. It imposes $x_i=1$, projects each surviving word to $B$, and applies the row-independence test. Missing successful paths can only enlarge this set.

Now use the first property at axis $N_j$. Three settings on $C$ with this axis span the kernel of the one constraint. The constraint is nonzero since $C$ is connected with at least two sites. Change $N_j$ to a different axis and keep all other letters of $N$ on $C$. A suitable such choice reads a word outside the kernel. Indeed the $|C|$ original rows on $C$ are independent by observation 1, so dropping row $j$ leaves a unique nonzero solution, which violates the dropped row. Choose its actual letter at $j$.

These four settings cover $C$. Use $N$ on $F$ in the fourth setting and also in one of the first three. The other two settings suffice to cover $F$, by two-colouring. Every $P_i$ missing $j$ now aligns with the fourth setting, and every $P_i$ touching $j$ aligns with the chosen one of the first three by the second property. Observation 2 gives the contradiction. This proves (1).

## 4. The 18-site restriction

A disconnected graph on fourteen sites has rank at least five. If one component has at least eleven sites, it contains a connected induced subgraph on eleven sites, and B gives rank at least four there. The other components contribute at least one. Otherwise the components split into groups of sizes 4–7 and 7–10. To see this, take the complement of a component of size 7–10, or take a component of size 4–6, or accumulate components of size at most three until reaching four. The smaller group has rank at least two by A. The larger has rank at least three by A through size nine, and at size ten by (1) and the dimension bound $s r\ge n$.

Every disconnected graph of order at least fourteen has a disconnected induced subgraph of order fourteen. A connected graph of order at least fifteen contains a connected induced graph of order fifteen, by repeatedly removing a leaf of a spanning tree. Thus B gives $r\ge5$ for all states on at least fifteen sites. Combining with (1) proves the claim through seventeen sites. For clarity, (1) alone covers sizes through thirteen since $r\ge1$, and at fourteen an induced triple has rank at least two by a two-setting cover and $sr\ge n$. The cover exists because the only nonbipartite triple is a triangle, locally equivalent to a path.

At eighteen sites, a counterexample must therefore have $r=5$. The base in Section 3 has thirteen sites and hence a four-setting cover, so $s=5$. Also, any five-dimensional readable space gives a length-18 binary code by recording the nonidentity positions. If its minimum weight were at least nine, successively projecting off the support of a minimum word would require at least $9+5+3+2+1=20$ sites. In detail, projection off a minimum word of weight $h$ drops just one dimension, since the only nonzero word confined to that support is the word itself. Each nonzero projected word has weight at least $\lceil h/2\rceil$ by comparing a lift and its sum with the minimum word. This proves $d\le8$.

For any stabilizer $t$ of weight $h$, impose its letters on its support and discard those sites. The resulting state $H$ has
$$
r(G)\ \ge\ 1+r(H).
$$
Indeed a setting on $H$ lifts with the imposed letters, and the projection kernel contains $t$. More formally the projection of the constrained space is a stabilizer state, by successive one-site contractions. If $h\le3$ this implies $r(G)\ge6$. For $h=5,6$ the residual has rank at most four. For $h=5$ it is connected. Indeed, if a component has at least eleven sites, the argument for fourteen sites applies. Otherwise split the thirteen sites into groups of sizes 3–6 and 7–10 by the same grouping rule, using the rank-two bound on triples. This again gives rank at least five for a disconnected residual. Thus at weight five the residual belongs to the thirteen-site list. At weight six the twelve-site list applies if the residual is connected.

### Excluding weight four

Suppose $h=4$. Then $H$ has fourteen sites, is connected and has rank at most four. It is covered by the seven representatives in B. We explain how to verify the original state in four settings.

Call the sites in the support of $t$ sites $0,1,2,3$ for this argument. Rotate its letters to $X_0Z_1Z_2Z_3$. On the other fourteen sites put $H$ into its representative graph form. The only nonzero word supported entirely on the four sites with these aligned letters is $t$, since otherwise an aligned word of weight at most three exists. Therefore imposing just $Z_1,Z_2,Z_3$ gives three independent constraints. In fact, a dependence would give a nonzero Pauli on those three sites orthogonal to $L$ and hence in $L$. Commutation with $t$ gives $z_0=x_1+x_2+x_3$. Thus when $x_1=x_2=x_3=0$, the letter at site zero is aligned with $X$ and $x_0$ can be toggled freely using $t$.

Consequently the four $x$ coordinates are independent. Setting them all to zero gives a kernel projecting isomorphically to $H$, since this projection now excludes $t$. Thus the full state has graph form after clearing any diagonal entries on the four sites. Site zero is adjacent just to $1,2,3$, as $t$ is its graph generator. Write $w_1,w_2,w_3$ for the three completely unrestricted neighbourhoods in $H$ of sites $1,2,3$.

The certificate proves this property of each representative used here. For every ordered triple $w_1,w_2,w_3\in\mathbb F_2^{14}$ there are four readable four-dimensional spaces $U,V,W,D$ in $H$ such that

$$
w_1\perp U,\qquad w_2\perp V,\qquad w_3\perp W,\qquad
U+V+W+D=\mathbb F_2^{14}.
$$

Each space must be the full read space of a setting, since $r(H)\le4$. Lift the first three settings by the extension fact in Section 1, activating sites $1,2,3$ respectively. They span the corresponding base spaces and each contributes a label projecting to a different unit vector on the four extra sites. The fourth setting uses $X_0Z_1Z_2Z_3$ and the setting for $D$. It reads $t$ and all the base labels in $D$. Thus these four settings span all eighteen dimensions.

The finite check avoids a loop over $2^{42}$ triples. Each readable space is certified by four independent, locally compatible labels. Its perpendicular space is encoded as a bit set of all neighbourhoods. The first two supplied families each have perpendicular spaces covering every neighbourhood. For **each pair** from their Cartesian product the verifier calculates the union of $W^\perp$ over third spaces for which it actually finds a fourth space completing the span. It requires the entire universe each time. Trying only the first forty fourth-space candidates is safe since failure aborts the check. This proves the displayed property, completing the weight-four exclusion.

## 5. Independent certification of the small-state data

### Counting classes by their labelled mass

The archive supplies candidate connected representatives on two through eleven sites. We prove that every class is present without assuming any published class counts or trusting the discovery algorithm.

Let $F_n$ count Lagrangian subspaces with the sites labelled and the axes fixed. Counting pairs with one nonzero vector in the subspace gives
$$
F_0=1,\qquad (2^n-1)F_n=(2^{2n}-1)F_{n-1}.
$$
For a fixed nonzero vector $v$, the remaining choice is a Lagrangian of $v^\perp/\langle v\rangle$. Let $C_n$ count the connected ones. The component containing the first site gives
$$
C_n=F_n-\sum_{k=1}^{n-1}\binom{n-1}{k-1}C_kF_{n-k}.
$$
Indeed a graph state factors across a cut precisely when there are no edges across it. To see necessity, the subspace supported on one side of size $k$ has dimension $k$ minus the rank of the crossing matrix. This also shows that the decomposition into connected factors is intrinsic.

For each supplied graph the verifier checks symmetry, zero diagonal and connectivity. The group on the axes and sites has size $6^n n!$. It computes each stabilizer order $a_G$ under this action, excludes equivalences between distinct representatives and requires
$$
\sum_G \frac{6^n n!}{a_G}=C_n .
$$
Here signs have been suppressed throughout, including in the count $F_n$.

For details of the equivalence check, view the two local coordinate functions as columns of linear forms on the $n$-dimensional label space. At site $i$ the three forms in kernel-axis order $X,Z,Y$ are $A_i,e_i,A_i+e_i$. A site permutation and axis maps specify images of these triples with arbitrary within-triple permutations. They give an equivalence exactly when the images preserve all linear relations. In fact the image columns then span the target dual space, so the induced linear map is invertible. The verifier eliminates the source columns once, imposing the identical dependencies on the images during backtracking. Two columns per triple suffice because the third is their sum.

The only pruning data are invariant counts. These are counts by weight of a specified nonidentity letter, and, on some searches, counts by weight for which two specified forms both evaluate to one. Weights two through six suffice as filters. A full accepted assignment always satisfies all the linear relations. For large groups the routine switches from direct counting to the orbit-stabilizer formula, fixing the earlier ordered sites and both their forms pointwise and counting the possible images of the next ordered pair by existence tests. The early cutoff of 100 only selects this second method.

### Proving A by covering extensions

For up to seven sites the verifier finds three-colourings after local complementations, with a single site trivial. To pass from a connected base of size $b$ to a connected graph of size $b+1$, delete a leaf of a spanning tree and use the extension observation of Section 1. It suffices to test every nonzero $w$ on every connected base representative. We use this for $b=7,\ldots,11$.

A block partitions a basis into at most three locally compatible groups. For each group the checker requires that the space of stabilizers aligned with its active axes and **zero off its support** have exactly the group dimension. This is a rank test imposing two equations per inactive site and one per active site. It implies there is a setting reading precisely the group span. In fact, on allowing a new inactive site, at most one axis could enlarge this space. Two new words with different nonidentity letters there would anticommute. Proceed one site at a time. The empty group is also realizable by the same argument.

By Section 1 this block covers every extension whose $w$ is perpendicular to at least one of the groups. The checker takes the union using exact bit sets. It handles every remaining $w$ individually by a verified block on the extension, an explicit triple of settings, or a checked equivalence to a reserved graph. Two additional 12-site representatives are handled by explicit triples, included in the verifier. Only the six graphs in A can be left unresolved by this step. No assertion that all six actually need four settings is needed.

### Proving B by covering extensions

The verifier checks a readable group of dimension at least four on each connected eleven-site representative. In the extension process a base with a certified five-dimensional readable group needs no further work by monotonicity. Otherwise, to seek an extension with rank at most four we may assume the base also has rank at most four. Each certified compatible independent group of four then spans the entire read space of a setting, so by the extension fact every perpendicular neighbourhood gives rank at least five.

The verifier processes every remaining nonzero neighbourhood. At the first two steps it requires an explicit equivalence to an entry on the next list, checked by all column relations. At the third step it constructs the nineteen graphs directly. At the fourth step it requires zero survivors. These are sufficient inclusions even if the search did not find every possible rank witness. Here are the checked counts.

| Base size | Bases | Direct rank at least five | Extensions left | Next list |
|---:|---:|---:|---:|---:|
|11|40,457|37,273|532,605|12,323|
|12|12,323|0|46,162|1,194|
|13|1,194|0|19|19|
|14|19|0|0|0|

This completes the finite inputs and the proof.

## 6. Certificate guide

The verifier reads the archive in memory. All graph indices, site indices and bit positions start at zero. Graph rows, vectors and neighbourhoods are nonnegative binary masks with bit $i$ for site $i$. No hash comparison, random choice, external classification file or compiled search program enters the acceptance test.

| Archive member | Interpretation |
|---|---|
| `graphsN.txt` | One connected candidate representative per line, decimal adjacency rows in site order |
| `batchN.bin` | Little-endian unsigned 16-bit values, in graph-list order. Each basis block has $N$ labels with bit 15 ending each group. A zero ends the block list. Individual records then give $w$ and an $(N+1)$-label block or a zero indicating a case checked separately. A zero neighbourhood ends the record list |
| `boundsN.bin` | For each base, groups with one-byte dimension followed by that many little-endian 16-bit labels. Dimension zero ends the base |
| `smallN.txt` | Candidate representatives for the next rank step in adjacency-row format |
| `mapN.bin` | In base order and then increasing surviving $w$, a little-endian 16-bit destination index and $N$ bytes, each coding six times the target site plus the ordered-pair index in the verifier's permutation order |
| `cI.json` | Case $I$ in Section 3, indexed by neighbourhood. A string gives an LC path on the extension. A dictionary maps character code $65+3i+t$ to a path on the contraction at site $i$ along axis number $t$ in $Z,Y,X$ order. Path character code $97+j$ means local complementation at $j$ |
| `liftI.json` | First, second and shared third/fourth lists of four-vector groups for representative $I$ of Section 4 |

The last checks deliberately break examples of mass completeness, uniqueness, rank, local equivalence, colouring, covering, extension groups, lift coverage and contraction constraints. Any accepted negative control fails the run.

## Context and scope

The problem and the six reserved graph labels come from the supplied OP-0085 proposal and its supporting notes. The local verification criterion is also discussed by [Dangniam, Han and Zhu](https://arxiv.org/abs/2007.09713). The classification setting is described by [Danielsen and Parker](https://arxiv.org/abs/math/0504522), with the LC independence parameter also studied in their [interlace-polynomial paper](https://arxiv.org/abs/0804.2576). The small-state conclusions used here follow from the supplied certificates and the arguments above.

The previously supplied 29-site upper bound is background. The present verifier does not rerun that separate Paley-state proof. No 18–28-site example requiring five settings, or exclusion of that whole interval, is claimed.
