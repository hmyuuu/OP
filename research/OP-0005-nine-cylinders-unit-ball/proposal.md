# [New problem] Can nine cylinders touch a unit ball at the eight-cylinder ring radius?

### Field

Mathematical physics and discrete geometry — packing of hard cylinders

### Statement

Center a regular octagon of circumradius $1+r$ at the center of a unit ball. Through each vertex draw a line perpendicular to the octagon. Cylinders of radius $r$ about these eight parallel axes touch the ball. Neighboring cylinders just touch when

```math
r=\frac{\sin(\pi/8)}{1-\sin(\pi/8)}.
```

**Can nine cylinders of this same radius simultaneously touch the ball if all nine axes can be chosen freely?**

Work in $\mathbb R^3$. The ball is closed and centered at the origin. Each cylinder is the closed set of points at distance at most $r$ from an infinite straight line. Each cylinder must meet the ball and avoid its interior. Cylinder interiors must be pairwise disjoint. Boundary contact is allowed. Only the final configuration matters.

Equivalently, choose nine pairs of unit vectors $`p_i,v_i`$ with $`p_i\cdot v_i=0`$. Can their lines $`L_i=p_i+\mathbb R v_i`$ satisfy

```math
\mathrm{dist}(L_i,L_j)^2\ge 2-\sqrt 2
\qquad (1\le i<j\le9)?
```

Here distance is the infimum over points on the two lines. The physical axes are $(1+r)L_i$, so the normalized distance needed is $2r/(1+r)=2\sin(\pi/8)$. A **no** answer proves Conjecture 13.1 of Matić, Radoičić and Spomer [1]. One valid nine-line configuration refutes it.

### Best known result

For the analogous regular ring of $n$ cylinders, Matić, Radoičić and Spomer [1, 14 October 2026, Theorems 1.5–1.6] exclude insertion for $3\le n\le7$ and construct it for every $n\ge9$. They leave $n=8$ open.

Let $R_9$ be the largest common radius achievable with nine cylinders. Glazyrin [2, 30 October 2026, Theorem 1 and Table 1] gives $`R_9<0.726`$ and lists the parallel nine-cylinder construction at radius $\sin(\pi/9)/(1-\sin(\pi/9))\approx0.519803$. He explicitly identifies the eight-ring insertion question as open.

The integer quaternions in the supporting materials improve on that parallel construction. All 36 pairs have positive clearance at radius $0.611963$, so $`0.611963<R_9<0.726`$. The question is whether $R_9\ge r$, where $`0.619914<r<0.619915`$. I found no resolution through 19 December 2026.

### Why it matters

This is the only missing ring size in the insertion classification [1, 2]. With parallel axes the largest possible count at this radius is eight, since adjacent points on the normalized circle need an angular separation of at least $\pi/4$. The question tests whether tilting the axes can make room for one more hard cylinder.

### How an answer can be checked

For **yes**, supply exact coordinates or certified enclosures with a proof of feasibility. For each pair put $`w=p_j-p_i`$ and $`h=v_i\times v_j`$. After checking the unit lengths and orthogonality, verify all 36 inequalities [1, Lemma 2.3].

```math
\begin{cases}
(w\cdot h)^2\ge (2-\sqrt2)(h\cdot h), & h\ne 0,\\
w\cdot w\ge 2-\sqrt2, & h=0.
\end{cases}
```

The parallel case includes opposite orientations. The accompanying checker accepts quaternion coordinates in $\mathbb Z[\sqrt2]$ and uses exact signs. Other exact representations are welcome with a reproducible check.

For **no**, prove that every nine-line configuration violates at least one inequality. A computer-assisted exclusion must account for the whole configuration space, including parallel axes and exact contacts, with checkable bounds and coverage. An unsuccessful numerical search cannot decide the question.

### Sources

1. Ivan Matić, Radoš Radoičić and Andreas Spomer, [*Insertion and expansion of cylinders around the unit ball*](https://arxiv.org/pdf/2610.13972v2#page=21), arXiv:2610.13972v2. See [pp. 1–4](https://arxiv.org/pdf/2610.13972v2) for (1), Question 1.1, Definition 1.3, Theorems 1.5–1.6, Lemmas 2.1 and 2.3, Remark 2.2 and Corollary 2.8. Conjecture 13.1 is on p. 21.
2. Alexey Glazyrin, [*Upper bounds for packings of cylinders around the unit sphere*](https://arxiv.org/pdf/2611.00251v1#page=2), arXiv:2611.00251v1. See (1), the sentence after (2), Theorem 1 and Table 1, pp. 1–3.

### Materials

The local draft includes the coordinates, a standalone checker and its recorded output. No public materials link has been created.

### Tools used

OpenAI Codex for literature and duplicate searches, geometry, programming and drafting. NumPy and SciPy for numerical discovery. Python 3 standard library for all certificate checks.

### AI trajectory

AI-assisted draft. No public trajectory link has been created.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
