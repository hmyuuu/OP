# OP-0085: proofs, computations, literature audit and candidate format

Notation. $G$ is a graph on $n$ vertices with adjacency matrix $A$ over $\mathbb F_2$. Its graph state has generators $K_v=X_v\prod_{w\sim v}Z_w$ and stabilizers $K^x$, $x\in\mathbb F_2^n$. $s(G)$ is the smallest number of settings that verifies the graph state. $r(G)$ is the largest rank of a setting. $\chi_{LC}(G)$ is the smallest chromatic number in the local-complementation orbit of $G$. $f(n)$ and $\rho(n)$ are the maximum of $s$ and the minimum of $r$ over all graphs with $n$ vertices.

## 1. The reading rule and the spanning rule

At site $i$ the stabilizer $K^x$ has the Pauli with bits $(x_i,(Ax)_i)$: $I=(0,0)$, $X=(1,0)$, $Y=(1,1)$, $Z=(0,1)$. A setting reads $K^x$ iff every site shows $I$ or the chosen axis. This gives the three linear conditions in the proposal.

The best test for a setting accepts when all stabilizers it reads have the correct sign. An orthogonal state in the joint eigenbasis is labelled by a nonzero syndrome $w$. It passes the test iff $w\cdot x=0$ for all $x$ that the setting reads. So every orthogonal state is rejected with nonzero probability iff no nonzero $w$ is orthogonal to all read vectors, that is, iff they span $\mathbb F_2^n$. This is Lemma 15 of [1].

Consequences:

- **(1a)** $s(G)\ge n/r(G)$, because $k$ settings span at most $k\,r(G)$ dimensions.
- **(1b)** For a disconnected graph, $s$ is the maximum over the components and $r$ is the sum.
- **(1c)** $f$ does not decrease with $n$: add an isolated vertex.
- **(1d)** $s(G)\le\chi_{LC}(G)$ (Proposition 6 of [1]). For colour $c$, use $X$ on colour $c$ and $Z$ elsewhere. This reads $K_v$ for all $v$ of colour $c$.

## 2. Three lemmas

**Lemma 1 (deletion).** $r(G-v)\le r(G)$. So $\rho$ does not decrease with $n$.

*Proof.* Extend a setting of $G-v$ by $Z$ at $v$. It reads the same vectors, with $x_v=0$. ∎

**Lemma 2 (removing an independent set).** If $I$ is an independent set, then $s(G)\le s(G-I)+1$.

*Proof.* Extend each setting for $G-I$ by $Z$ on $I$. Together they read all $x$ with $x_I=0$. One more setting, $X$ on $I$ and $Z$ elsewhere, reads all $x$ supported on $I$, since $(Ax)_i=0$ for $i\in I$. ∎

**Lemma 3.** The orbit of $G$ contains a graph with an independent set of size $r(G)$.

*Proof.* Take a setting $M$ of rank $r$ and let $L$ be the group it reads. Choose $r$ sites $J$ on which the elements of $L$ are determined (an information set of the support code). We build a word $N$ such that no nonidentity stabilizer has only letters of $N$.

Start with $N=M$ off $J$. A stabilizer supported off $J$ with letters of $M$ lies in $L$ and vanishes on $J$, so it is the identity. Now add the sites of $J$ one by one. At a new site at most one axis can create a bad stabilizer. Two bad stabilizers with different axes at that site would commute at every other site and anticommute there, which is impossible. So one of the two axes different from $M_i$ is allowed.

Rotate $N$ to $Z$ on all sites and $M$ to $X$ on $J$. The state is now a graph state, up to phase gates off $J$. For $j\in J$ the element of $L$ with a single letter on $J$, at $j$, is the generator $K_j$. It has no $Z$ on $J$. So $J$ is independent. Local Clifford equivalence of graph states equals local complementation (Van den Nest, Dehaene and De Moor, cited as background in [1]). ∎

## 3. The states that need two, three and four settings

- **$n_2=2$.** A product state needs one setting. A Bell pair has rank 1 and $2\cdot1\ge2$.
- **$n_3=5$.** All states on at most four qubits are equivalent to graphs with two colours. For the 5-ring $r=2$, so $s\ge5/2$.
- **$n_4=10$.** Let $Q_{10}$ be two 5-rings with all 25 edges between them. An exhaustive check of $3^{10}$ settings gives $r(Q_{10})=3$, so $s\ge10/3$. The verifier finds four settings. For $n\le7$ three settings are enough [1]. For $n=8,9$ every class has $\chi_{LC}\le3$ (Section 5, step 1).

## 4. The upper bound 29

Let $P_{29}$ be the Paley graph: vertices $0,\dots,28$, with an edge when $i-j$ is a nonzero square mod 29. Let $P_{30}$ be $P_{29}$ plus a vertex $\infty$ joined to all. (This state corresponds to a quadratic-residue code.)

**Proposition 1.** $r(P_{30})=7$. So $s(P_{30})\ge30/7$, that is, at least five.

*Proof.*
1. All degrees are odd (15 and 29), so all generators have even weight. For commuting Pauli strings the weight is additive mod 2. So all stabilizers have even weight.
2. The stabilizers read by one setting form a binary code of length 30, with the same weights. Suppose its dimension is 8 and all nonzero weights are at least 14. The Griesmer bound needs length $\sum_{i=0}^{7}\lceil14/2^i\rceil=31>30$. So a setting of rank at least 8 reads a stabilizer of weight at most 12.
3. The verifier checks four symmetries of the state: $i\mapsto i+1$, $i\mapsto4i$, a rotation of the three axes at every site, and $i\mapsto-1/i$ with $X\leftrightarrow Z$ at $0$ and $\infty$.
4. For a stabilizer of weight $w$ count the sites that are not $Z$ or $I$, not $X$ or $I$, and not $Y$ or $I$. The three counts add to $2w\le24$. So one count is at most 8. By the rotation, assume it is the first one, $|x|\le8$. If $x=\{\infty\}$, the weight is 30. Otherwise the shift gives $0\in x$.
5. The verifier lists all $x\ni0$ with $|x|\le8$ and weight at most 12. Their images under the symmetries are 118,755 stabilizers, all of weight 12, in 10 orbits. (A separate count over all $2^{30}$ stabilizers gives the same number: 118,755 of weight 12 and none of lower weight.)
6. For one stabilizer from each orbit, fix the axes on its 12 sites. A search over the axes on the other 18 sites finds no setting of rank 8. A rank-7 setting exists. ∎

**Corollary.** $P_{29}=P_{30}-\infty$ has $r\le7$ by Lemma 1, and $4\cdot7<29$. So $n_5\le29$. Five settings for each state are listed in `verify_proposal.py`.

**This example stops there.** $P_{29}-0$ has 28 vertices. The verifier lists four settings that verify it. For each of the nine choices of axes on the two sites $0,\infty$, I found four settings that verify the state left after measuring them. The symmetries make this cover every pair of sites. This last statement is exploratory; the verifier checks one of the nine.

## 5. The lower bound 18

**Theorem (computer-assisted).** $f(17)\le4$.

The class lists for $n\le12$ are the published classification of Danielsen and Parker [3]. Its counts for connected graphs are 26, 101, 440, 3132, 40457 and 1274068 for $n=7,\dots,12$. Reference [3] reports a check against the mass formula. I used the archived files `vncorbits*.g6` from the authors' page:
`https://web.archive.org/web/2020/http://www.ii.uib.no/~larsed/vncorbits/`.

All searches are in `exhaustive_search.c`. "Has $\chi_{LC}>k$" is always decided by the full orbit.

**Step 1. Small classes.** `search color 3 0 1 < vncorbitsN.g6`

| $n$ | classes | with $\chi_{LC}\ge4$ | of these, with $s\ge4$ (`search cover3`) |
|---|---|---|---|
| 7, 8, 9 | 26, 101, 440 | 0 | 0 |
| 10 | 3,132 | 1 | 1: $Q_{10}$ |
| 11 | 40,457 | 1 | 1: $Q_{11}$ |
| 12 | 1,274,068 | 6 | 4: $R_1,R_2,R_3,R_4$ |

The graphs in graph6 format:

```
Q10  I`GO\|}~w
Q11  JGCOOL^Nv~_
R1   K`?GOGBJy~F~
R2   K@?H?_JPo^u^
R3   K?D__SWGwNs{
R4   K@?GOGBJx~z|
s=3  K????B?KGR_v      (four joined vertices with two leaves each, Section 6)
s=3  Kp@QHUK}Bvr~
```

As a cross-check I extended all 9-vertex classes and all 10-vertex classes by every neighbourhood of a new vertex. This gives 224,840 and 3,204,036 graphs. The graphs with $\chi_{LC}\ge4$ are 1 and 32, with the orbit sizes of $Q_{10}$ and $Q_{11}$.

**Step 2. Minimum ranks.** Over the class lists, $\rho(8)=\rho(9)=\rho(10)=3$ and $\rho(11)=\rho(12)=4$. By Lemma 1, $\rho(n)\ge4$ for $n\ge11$.

*Claim: $\rho(n)\ge5$ for $n\ge15$.* Let $G$ have 15 vertices and $r(G)\le4$. It is connected, because the ranks of components add and the values of $\rho$ then give at least 5. Delete three vertices and keep the rest connected. The 12-vertex graph left has rank at most 4. There are 12,323 such classes. Local complementations at vertices of the 12-vertex part turn it into the listed representative. They act on $G$ too and may change edges among the three extra vertices. So $G$ appears if we add three vertices with all neighbourhoods and all edges among themselves. `search rank4` does this. It uses Lemma 1 to discard partial extensions of rank 5 or more.

| vertices | extensions with all ranks at most 4 (not reduced by symmetry) |
|---|---|
| 13 | 46,162 |
| 14 | 317 |
| 15 | 0 |

**Step 3. Up to 13 vertices.** By Lemmas 2 and 3, $f(n)\le1+f(n-\rho(n))$. With $f(9)=3$, $\rho(12)=4$ and $\rho(13)\ge4$ this gives $f(13)\le4$.

**Step 4. 14 to 17 vertices.** Suppose $s(G)\ge5$. By induction $G$ is connected. By Lemma 3 some orbit member has an independent set $I$ with $|I|=m$, where $m=4$ for $n=14$ and $m=5$ for $n\ge15$. By Lemma 2 the base $B=G-I$ has $s(B)\ge4$. Some component of $B$ is then in the last column of Step 1. This gives the bases below.

As in Step 2, replace $B$ by its representative and add $m$ vertices with all neighbourhoods and all edges among them. For every $J\subset I$, Lemma 2 also gives $s(B\cup J)\ge4$, so $\chi_{LC}(B\cup J)\ge4$. The search discards a partial extension only after it finds a 3-colouring in the orbit. It accepts a complete graph only after it finds a 4-colouring in the orbit. By (1d) this proves $s\le4$. A failed random walk never counts as proof.

| $n$ | base | $m$ | neighbourhoods | pairs | complete graphs | without a 4-colouring |
|---|---|---|---|---|---|---|
| 14 | $Q_{10}$ | 4 | 31 | 587 | 166,014 | 0 |
| 15 | $Q_{10}$ | 5 | 31 | 587 | 3,696,774 | 0 |
| 16 | $Q_{11}$ | 5 | 35 | 750 | 7,066,605 | 0 |
| 16 | $Q_{10}+K_1$ | 5 | 62 | 1,891 | 42,039,484 | 0 |
| 17 | $R_1$ | 5 | 49 | 1,284 | 48,905,879 | 0 |
| 17 | $R_2$ | 5 | 39 | 939 | 12,542,239 | 0 |
| 17 | $R_3$ | 5 | 43 | 951 | 12,260,403 | 0 |
| 17 | $R_4$ | 5 | 43 | 1,167 | 35,901,003 | 0 |
| 17 | $Q_{11}+K_1$ | 5 | 72 | 2,551 | 101,258,958 | 0 |
| 17 | $Q_{10}+2K_1$ | 5 | 124 | 6,742 | 706,934,898 | 0 |
| 17 | $Q_{10}+K_2$ | 5 | 125 | 6,277 | 614,998,955 | 0 |

Command: `search extend BASE m PART NPARTS`. The numbers of pairs and complete graphs can change slightly with the random walk, because a walk may miss a 3-colouring. This keeps extra graphs and is safe.

For $n=15$ and $n=16$ I also ran the reduction with $m=4$ and the bases on 11 and 12 vertices. It found no exception either. ∎

**What is needed for 18 qubits.** The same step needs all 13-vertex classes with $s\ge4$ (or a proof that $\rho(18)\ge6$). I did not compute that list.

## 6. The colouring conjecture is false

Conjecture 1 of [1] says $s(G)=\chi_{LC}(G)$, with a further quantity between them. It was checked there up to seven vertices.

**Proposition 2.** Let $m\ge3$. Take the complete graph on $v_1,\dots,v_m$ and give each vertex at least one leaf. Three settings verify this graph state.

*Proof.* In each setting, a vertex with axis $Z$ has axis $X$ on its leaves, and a vertex with another axis has $Z$ on its leaves.
- Setting 1: $Y$ on $v_1,\dots,v_{m-1}$ and $Z$ on $v_m$. It reads $K_{v_i}K_{v_j}$ for $i,j<m$ and all leaf generators at $v_m$.
- Setting 2: $X$ on $v_m$ and $Z$ on the other $v_i$. It reads $K_{v_m}$ and the leaf generators at $v_1,\dots,v_{m-1}$.
- Setting 3: $X$ on $v_1$ and $Z$ on the other $v_i$. It reads $K_{v_1}$.

These generate all stabilizers. ∎

For $m=4$ with two leaves each (12 qubits) the orbit has 392 labelled graphs. None is 3-colourable. For $m=5$ with three leaves each (20 qubits) the orbit has 4,809 labelled graphs. None is 4-colourable. The verifier checks both. So $s=3$ while $\chi_{LC}=4$ and $5$.

Twelve is the smallest size. For $n\le11$, Step 1 leaves only $Q_{10}$ and $Q_{11}$ with $\chi_{LC}\ge4$, and both have $s=\chi_{LC}=4$. For the other graphs $\chi_{LC}\le3$, and $s=2$ holds iff $\chi_{LC}=2$ (Theorem 5 of [1]). Among the 12-vertex classes exactly two fail: the graph above and `Kp@QHUK}Bvr~`.

I expect $\chi_{LC}=m$ for every $m$ when each vertex has $m-2$ leaves. I have not proved this.

## 7. Candidate format

`python3 -I -B verify_proposal.py --candidate FILE` reads a plain text file:

```
n 28
edge 0 1
edge 0 5
setting XYZ...      (optional, one word of length n per line)
```

Vertices are numbered from 0. Text after `#` is ignored.

| Output | Meaning |
|---|---|
| `ANSWER` (exit 0) | no setting has rank $\lfloor(n-1)/4\rfloor+1$, so four settings do not suffice |
| `NOT AN ANSWER` | at most four listed settings verify the state, or $n\ge29$ |
| `UPPER BOUND ONLY` | five or more listed settings verify the state |
| `UNDECIDED` | the rank argument fails; a proof must treat lists of four settings directly |
| `TOO LARGE FOR PYTHON` | the output names the matching `exhaustive_search rank` run |

For the last case write the graph in graph6 format. Compile with `cc -O3 -march=native exhaustive_search.c -o search` and run `./search rank T 0 1 < graph.g6`. The program prints the graph iff no setting has rank $T$ or more. This is an exact search.

## 8. Searches for a smaller example (exploratory, not proofs)

Each graph below was discarded because a setting of rank at least $n/4$ was found. A rank-based example needs $n\ge21$, since $\rho(15)\ge5$ and $4\cdot5=20$.

- All circulant graphs on 21 to 28 vertices, and all circulant graphs on 20 to 27 vertices plus one vertex joined to all.
- All Cayley graphs of $\mathbb Z_5^2$ and $\mathbb Z_3^3$, with and without one more vertex joined to all.
- 5,723,379 random graphs with a cyclic symmetry of order 3, 5, 7, 9, 11, 13 or 14, on 21, 22 and 25 to 28 vertices.
- Positive control: among all 16,383 connection sets on 29 vertices, the circulant search keeps two, the squares and the non-squares. Both give the Paley graph.

A graph with larger rank can still need five settings. These searches say nothing about that case.

## 9. Literature audit

| Source | What was read | Use here |
|---|---|---|
| [1] Dangniam, Han, Zhu, *Phys. Rev. Research* **2**, 043323 (2020), [doi:10.1103/PhysRevResearch.2.043323](https://doi.org/10.1103/PhysRevResearch.2.043323) | arXiv v1, Sections VII–VIII; Crossref record | definition of the number of settings ("local cover number"), Lemma 15, Proposition 6, Theorem 5, Conjecture 1, and the question of the maximum |
| [2] Li, Wu, Li, Zhu, [arXiv:2612.17315v1](https://arxiv.org/abs/2612.17315v1) (10 Dec 2026) | main text, Supplement S4, S5.7, S8.1 | proves Conjectures 2 and 3 of [1]; typical value; upper bound $(1+o(1))n/\log_2n$ |
| [3] Danielsen, Parker, *J. Combin. Theory Ser. A* **113**, 1351 (2006), [doi:10.1016/j.jcta.2005.12.004](https://doi.org/10.1016/j.jcta.2005.12.004) | arXiv v4, classification section; Crossref record; archived data files | class lists for Section 5 |
| J. H. Griesmer, *IBM J. Res. Dev.* **4**, 532 (1960), [doi:10.1147/rd.45.0532](https://doi.org/10.1147/rd.45.0532) | Crossref record only | origin of the standard bound in Section 4 |

- **Quote.** Section VIII of [1] asks: "What are the generic and maximum values of" the three quantities "for graphs of $n$ vertices?" The words in quotation marks are exact. The symbols are described in words.
- **Is it still open?** Reference [2] is the newest paper I found on the number of settings. For the maximum at arbitrary gap it gives only asymptotic bounds. I searched its full text. It does not discuss Conjecture 1 or small values of $n_k$. I also scanned the titles of the 66 papers that cite [1] (OpenAlex, December 2026) and read the relevant parts of arXiv:2412.16690, arXiv:2610.28737 and arXiv:2612.09580. None treats the maximum.
- **Published journal source.** Reference [1] is peer reviewed and poses the question. Reference [2] is a preprint and is marked as such.

## 10. Limits

- The bound $n_5\le29$ is proved and checked by the verifier.
- The bound $n_5\ge18$ rests on `exhaustive_search.c` and on the published class list. The verifier does not repeat it.
- The searches in Section 8 are not proofs.
- Only settings with one Pauli axis per qubit are allowed. Other local bases, adaptive choices and entangled measurements are outside the question.
