# [Newly posed problem] How small can the target group be in the Roy–Scott construction of weighted 2-designs?

### Origin

Newly posed from my own research

### Field

Quantum information theory, quantum state tomography and combinatorial design theory

### Statement

Let $d\ge 2$ be an integer. For finite abelian groups $A$ and $B$ written additively, call a map $f\colon A\to B$ differentially 1-uniform (d1u) if for every $`a\in A\setminus\lbrace 0\rbrace`$ the following map is injective.

```math
D_a f\colon x\longmapsto f(x+a)-f(x).
```

Equivalently, the graph in $A\times B$ is a Sidon set. Every nonzero ordered difference of graph points has at most one representation. In the pair-sum formulation, unordered pairs may include a repeated point.

Define

```math
N(d)=\min\lbrace |B| \thinspace\colon\thinspace |A|=d,\quad
 A,B\ \mathrm{finite\ abelian},\quad
 \exists\, f\colon A\to B\ \mathrm{d1u}\rbrace .
```

**Determine $N(d)$ whenever neither $d$ nor $d+1$ is a prime power.** Both group structures may vary. A full answer should give the exact value as a function of $d$, with constructions attaining it and matching obstructions for every smaller target. A structural characterization yielding those values would also suffice. Plain enumeration of all functions already gives decidability. Single dimensions and improved bounds are useful partial results.

McConnell and Gross discuss making the target small for a general domain. Their formal minimum $C(d)$ fixes the domain to the cyclic group of order $d$. Here $N(d)\le C(d)$, with equality for squarefree $d$. The distinction first arises in the requested range at $d=20$, where a lower bound must cover both $\mathbb Z_{20}$ and $`\mathbb Z_2\times\mathbb Z_{10}`$.

### Best known result

On this range the bounds available to us are

```math
d+2\le N(d)\le C(d)\le
\begin{cases}
2p & d\ \mathrm{odd},\\
3p & d\ \mathrm{even},
\end{cases}
```

where $p$ is the least odd prime at least $d-1$. The upper bounds use the cyclic constructions of McConnell and Gross. Equality of the two group orders would give a planar function, forcing a prime power by Blokhuis, Jungnickel and Schmidt. At target order $d+1$, each nonzero-shift derivative omits the sum of all target elements. If this is zero, the map is injective and the circular Costas theorem forces $d+1$ to be a prime power. Zhang and Cui exclude the other case for $`d>5`$ in the proof linked from #3041, pp. 7–8.

| Dimension | Lower bound on $N(d)$ | Upper bound on $N(d)$ | Indexed bases in the witness |
|---:|---:|---:|---:|
| 14 | 20 | 20 | 21 |
| 20 | 23 | 31 | 32 |
| 21 | 25 | 31 | 32 |
| 33 | 35 | 61 | 62 |

Scott's exhaustive result settles dimension 14. All four witness maps are in the materials for #3243. Review #3301 gives the lower endpoints 23, 23 and 35 for dimensions 20, 21 and 33. The step from 23 to 25 in dimension 21 is a computer-assisted result in the accompanying materials. Its proof and code are available for independent review.

### What has been tried

For even $d$, a shift of order two forces $`D_a f(x+a)=-D_a f(x)`$. The image avoids every $b$ with $2b=0$, giving $|B|\ge d+1+t_2(B)$ where $t_2(B)$ counts elements of order exactly two. We checked the short exclusions in #3301 by integer autocorrelations and reproduced the order-14 minimum over all abelian group types.

For $d=21$ and $B=\mathbb Z_{23}$, each nonzero-shift derivative omits two opposite nonzero residues. Consequently for each output difference the input differences realizing it occur in opposite pairs. Their counts constrain the sizes of the fibers of $f$, and their sums give linear equations modulo 21 for the sums of inputs in those fibers. After affine symmetries, 230 multiplicity lists yield 173 viable assignments of fiber sums. Exhaustive placement finds no map.

For $d=21$ and $|B|=24$ we projected onto each possible abelian factor of order eight. Each projected derivative may take any value at most three times. Lifting through quotients of orders two and four leaves no order-eight map meeting this condition. The tests do not exclude order 25. At that order a zero sum no longer forces the four missing residues to occur in opposite pairs, as $`\lbrace 0,1,2,22\rbrace`$ in $\mathbb Z_{25}$ illustrates.

### Why it matters

In our work on [PC-11808](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11808), each d1u witness gives an exact weighted complex projective 2-design with $|B|+1$ indexed orthonormal bases for tomography. Knowing $N(d)$ would determine the lowest such setting count within this construction and give the unrestricted minimum the upper bound $m(d)\le N(d)+1$. Lower bounds on $N(d)$ apply only to this construction.

### How an answer can be checked

For an upper bound, give the cyclic factors of each group and the values of $f$ in lexicographic input order, or a uniform construction and proof. The standalone program `verify_all.py --check-map <json>` checks all $d(d-1)$ differences by integer arithmetic. For a lower bound, give a proof covering every abelian group type of each smaller order. Computational claims should include the reduction, completeness argument and reproducible search or independently checkable certificates. Sharpness requires both directions.

### Sources

- [Roy and Scott, J. Math. Phys. 48, 072110 (2007)](https://arxiv.org/pdf/quant-ph/0703025#page=8), Lemma 4.1, Theorem 4.2, equations (4.4)–(4.6) and Propositions 4.3–4.4.
- [McConnell and Gross, Quantum Inf. Comput. 8, 734–740 (2008)](https://arxiv.org/pdf/0710.1502#page=2), preprint §§II–IV, especially the paragraph after Theorem 3, Theorem 6 and table (7). The small-target objective predates this formulation.
- [Blokhuis, Jungnickel and Schmidt, *Proc. Amer. Math. Soc.* 130, 1473–1476 (2002)](https://doi.org/10.1090/S0002-9939-01-06388-2), Corollary 1.3. [Rubio and Torres](https://arxiv.org/pdf/2210.16661#page=12), Theorem 24. [Buratti and Stinson](https://arxiv.org/pdf/2004.04088#page=13), §4.1 on group Golomb rulers, here with the subgroup $`\lbrace 0\rbrace\times B`$ in the direct product.
- Physics Commons [#3041](https://github.com/OpenRSI-Foundation/physics-commons/issues/3041) and its [missing-difference proof](https://github.com/DelicateNorman/pc-11808/blob/14eb5c75bde7fb429ebc3d137cdcc02f5108d2c7/proof.pdf), [#3243](https://github.com/OpenRSI-Foundation/physics-commons/issues/3243) and [review #3301](https://github.com/OpenRSI-Foundation/physics-commons/issues/3301). The separate [PC-10476](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10476) concerns approximate designs.
