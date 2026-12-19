# Primary sources and verification

Checked on 19 December 2026. Each arXiv abstract and the corresponding primary PDF were opened directly. Dates below refer to arXiv submission histories. Page references use the PDFs.

## 1. The fixed-size problem

Fernando Mário de Oliveira Filho, Andreas Spomer and Frank Vallentin, [*Bounding the density of spherical polygon packings*](https://arxiv.org/abs/2604.21451), arXiv:2604.21451v1, 23 April 2026, 38 pages.

- [Page 2, introduction and Fig. 1](https://arxiv.org/pdf/2604.21451#page=2) asks for the maximum number of nonoverlapping regular tetrahedra sharing a vertex, gives the spherical reformulation and describes 20 triangles obtained by shrinking icosahedral faces. The authors explicitly leave maximality of the count open. Here *maximal* means the greatest number for a fixed shape and size.
- [Page 33, Table 2](https://arxiv.org/pdf/2604.21451#page=33) labels the relevant row “tetrahedron kissing”. The column $N=3$ counts polygon sides. The construction has 20 pieces. The volume ratio is printed as $22.79466514$. The reported $\vartheta'$ values at degrees 14 and 20 are $22.59030673$ and $22.51176943$. The caption says these entries are truncated. The adjacent rows for 21 and 22 on [page 34](https://arxiv.org/pdf/2604.21451#page=34) have smaller radii and do not establish feasibility at this size.
- [Pages 35–36, §9](https://arxiv.org/pdf/2604.21451#page=36) describe high-precision floating-point computations and discuss the small gain over the volume ratio. The draft identifies the degree-20 result as reported numerical evidence. No semidefinite computation was rerun or assumed for the rigorous ceiling.

## 2. Later explicit open status

Joel Hass and Roger Schlafly, [*Maximal Polygonal Packings on the Sphere*](https://arxiv.org/abs/2612.01131), arXiv:2612.01131v1, 1 December 2026, 53 pages. The manuscript itself is dated 30 November.

[Page 2, §1](https://arxiv.org/pdf/2612.01131#page=2) asks “How many regular tetrahedra can share a common vertex?” and retains the possibilities 20, 21 and 22. It specifies the side $60^\circ$ and interior angle $\arccos(1/3)$. Its [reference 15 on page 52](https://arxiv.org/pdf/2612.01131#page=52) points to the April paper above. The two accounts are linked, so the bounds are also derived below. The results about varying triangle size for a fixed number of pieces address a different objective.

## 3. Physical context

S. Torquato and Y. Jiao, [*Exact Constructions of a Family of Dense Periodic Packings of Tetrahedra*](https://arxiv.org/abs/1005.0011), arXiv:1005.0011v1, 30 April 2010, 25 pages. The arXiv record gives *Physical Review E* **81**, 041310 (2010).

[Page 19](https://arxiv.org/pdf/1005.0011#page=19) describes a local cluster with a common vertex. [Figure 5(b) on page 20](https://arxiv.org/pdf/1005.0011#page=20) shows the convex hull of the 20-particle cluster. This motivates the question in hard-particle geometry. Maximizing the count here does not determine a bulk packing fraction, and the cluster density estimates in this paper are unnecessary for the bounds.

## Independent checks

### Unit edges and spherical triangles

Write the nonzero vertices as $u,v,w$. They have unit length. The identity $\lVert u-v\rVert^2=2-2u\cdot v$ makes an edge of length one equivalent to $u\cdot v=1/2$, with identical checks for the other two pairs. Thus the three minor arcs have length $\pi/3$. The Gram matrix has eigenvalues $2,1/2,1/2$, from the all-ones direction and its orthogonal complement, so each cone is full-dimensional.

The open tetrahedron consists of positive linear combinations of $u,v,w$ whose coefficients sum to less than one. Removing the sum restriction gives the interior of its cone. Any common interior direction can be scaled down to satisfy both sum restrictions. Conversely a shared interior point gives a common direction. This argument also shows why the common edge length can be fixed at one.

At $u$, project $v,w$ into the tangent plane. Their unnormalized projections $v-u/2,w-u/2$ have dot product $1/4$ and squared lengths $3/4$, giving the angle $\alpha=\arccos(1/3)$.

### Area ceiling

Each pair of sides determines a lune of angle $\alpha$ containing the triangle. A lune has area $2\alpha$ by its fraction of the full longitude range. Count all three lunes and their antipodes. A point inside the triangle or its antipode is covered three times. Elsewhere, away from the great circles, two of the three inward half-space signs agree and the third differs, so the point is covered once. For triangle area $A$ this gives $12\alpha=4\pi+4A$. Consequently

```math
A=3\arccos(1/3)-\pi=\pi/2-3\arcsin(1/3),\qquad M A\le4\pi.
```

The verifier uses rational intervals. The tangent addition formula gives $\pi/4=\arctan(1/2)+\arctan(1/3)$ since the tangent is one and the sum lies in the first quadrant. The first 32 terms of the alternating series for each arctangent give a lower endpoint, and the next positive term supplies the upper one. For $\arcsin x$ use

```math
t_k=\frac{\binom{2k}{k}x^{2k+1}}{4^k(2k+1)},\qquad
\frac{t_{k+1}}{t_k}=x^2\frac{(2k+1)^2}{(2k+2)(2k+3)}<x^2 .
```

These expansions follow by integrating the geometric series for $1/(1+x^2)$ and the binomial series for $1/\sqrt{1-x^2}$ from zero. At $x=1/3$ the remainder after terms $0$ through $19$ lies between zero and $t_{20}/(1-x^2)$. Outward rounding gives

```math
22.794665142875\le 4\pi/A \le22.794665142876.
```

Thus 23 cannot fit. Area alone allows 22. The [recorded run](verification_output.txt) also verifies the eight-place truncation in Table 2.

### Integer certificate and separation

The [two seeds](README.md#exact-construction) were found for this package, independently of the authors' numerical data. Their coordinate signs and cyclic permutations yield 20 triples. Each triple passes the Gram test after normalizing its three vectors by the same positive factor. The verifier needs only integers because those factors leave all signs of dot products unchanged.

For two triples $U,V$, let $R$ contain the three vectors of $U$ and the negatives of the three vectors of $V$. A nonzero $h$ with $h\cdot r\ge0$ for all $r\in R$ separates the two cones. On either triple at least one product is nonzero since it spans three-space. Positive combinations therefore lie strictly on opposite sides. Zero products on generators allow boundary contact.

To see why the search suffices, disjoint open convex cone interiors admit a separating plane, necessarily through zero by scaling. By continuity the inequalities hold on the closed cones. The set of feasible normals is pointed since $R$ spans three-space. Every nonzero feasible normal can be scaled so that $\sum_{r\in R}h\cdot r=1$. This slice is bounded because three independent dot products in $[0,1]$ bound all coordinates. If nonempty it has a vertex, with at least two independent tight inequalities in addition to the normalization. Their cross product, up to sign, gives a candidate normal. The code tests both signs for the 15 unordered pairs of generators and skips zero cross products. Feasible normals can be added because all inequalities have the same direction. The code rechecks the sum on both original triples.

The 20-piece witness passes all $\binom{20}{2}=190$ tests strictly away from the origin. A separate pair with a shared face tests weak separation. The implementation checks a supplied construction. An upper bound sharper than 22 still requires a proof covering the entire orientation space.
