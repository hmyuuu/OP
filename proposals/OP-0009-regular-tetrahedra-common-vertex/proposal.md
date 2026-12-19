# [New problem] How many regular tetrahedra can share one vertex?

### Field

Mathematical physics and discrete geometry — packing of hard particles

### Statement

Fix the origin in $\mathbb R^3$. Place congruent regular tetrahedra of edge length one, each with one vertex at the origin. Each tetrahedron can be oriented independently. Their three-dimensional interiors must be pairwise disjoint. Faces, edges and vertices may touch.

**Determine the largest possible count $M$. Is it 20, 21 or 22?**

Equivalently, pack the unit sphere with as many congruent equilateral spherical triangles of side $\pi/3$ as possible, using minor great-circle arcs and allowing boundary contact. Each triangle consists of the directions from the origin into one tetrahedron. A direction interior to two triangles would give shared interior points arbitrarily close to the origin.

### Best known result

**$20\le M\le22$.** De Oliveira Filho, Spomer and Vallentin [1, 23 April 2026, Fig. 1 and Table 2] give a 20-piece construction by shrinking the spherical faces of an icosahedron. Hass and Schlafly [2, 1 December 2026, p. 2] explicitly list all three remaining possibilities.

Each triangle has angles $\arccos(1/3)$ and area $A=3\arccos(1/3)-\pi$. Thus $M\le\lfloor4\pi/A\rfloor=22$. The ratio is about $22.795$. The degree-20 numerical bound reported in [1, pp. 33, 36] is about $22.512$, which gives the same integer limit. The area argument alone proves the upper bound used here.

### Why it matters

The icosahedral arrangement of 20 tetrahedra is a local structure studied in hard-particle packing [3, Fig. 5(b)]. Its gaps together cover about 2.795 times the solid angle of one tetrahedron. The exact count would tell us whether reorienting the particles can make room for one more, or even two [1, 2].

### How an answer can be checked

For a construction, give three unit vectors per tetrahedron, pointing to its other vertices. Their pairwise dot products within each triple must be $1/2$. For each pair of triples, supply or derive a nonzero plane normal with nonnegative dot products on one triple and nonpositive dot products on the other. Those inequalities certify disjoint interiors, including in contact cases. Use exact coordinates or a rigorous existence certificate.

| Claimed maximum | Evidence needed beyond the two baseline bounds |
| --- | --- |
| 20 | Rule out every arrangement of 21. |
| 21 | Exhibit 21 and rule out every arrangement of 22. |
| 22 | Exhibit 22. |

An exclusion needs a global proof covering arbitrary orientations and boundary contacts. A computer-assisted proof should include replayable certificates and a justification that every case was covered. A failed numerical search leaves feasibility open.

### Sources

1. F. M. de Oliveira Filho, A. Spomer and F. Vallentin, [Bounding the density of spherical polygon packings](https://arxiv.org/abs/2604.21451) (2026). [Question and construction](https://arxiv.org/pdf/2604.21451#page=2) · [Table 2](https://arxiv.org/pdf/2604.21451#page=33) · [Numerical methods](https://arxiv.org/pdf/2604.21451#page=36).
2. J. Hass and R. Schlafly, [Maximal Polygonal Packings on the Sphere](https://arxiv.org/abs/2612.01131) (2026). [Explicit open question and remaining values](https://arxiv.org/pdf/2612.01131#page=2).
3. S. Torquato and Y. Jiao, [Exact Constructions of a Family of Dense Periodic Packings of Tetrahedra](https://arxiv.org/abs/1005.0011), *Physical Review E* **81**, 041310 (2010). [Local cluster in Fig. 5(b)](https://arxiv.org/pdf/1005.0011#page=20).

### Materials

Local package with an exact 20-piece certificate, a feasibility checker and a rational verification of the area bound. No public link has been created.

### Tools used

OpenAI Codex for literature search, duplicate screening, the integer construction, verification and drafting. Python 3 standard library for the calculations.

### AI trajectory

The local research log is a summary. No public session export is linked.

### Contributors

[Full name] | [Affiliation] | [Optional profile] | [Optional GitHub handle] | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
