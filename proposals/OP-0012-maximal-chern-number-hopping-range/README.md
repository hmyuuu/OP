# Maximum Chern number versus hopping range

[The issue draft](proposal.md) asks for one exact law for all distance shells in an isotropic two-orbital square-lattice model. The first 13 answers are known. At the thirteenth shell, two inequivalent displacements have the same length for the first time. The attainable Chern number reaches 51, one above twice the squared radius.

[Sources and checks](sources.md) map each claim to the authors’ [main paper](https://arxiv.org/pdf/2609.31437v1) and [supplement](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf). The [work log](log.md) records the literature and duplicate searches. No public submission was made. The proposer’s identity, licensing confirmation and credit consent remain for the human proposer. The log is a summary of the work, with no full session export.

## Reproduce the checks

Run from this directory with Python 3.9 or later. The [verifier](verify_all.py) uses only the standard library, one process and no network. No input files are needed for the numerical and geometric checks. The optional argument also tests the Markdown issue draft.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -IB verify_all.py --proposal proposal.md > verification_output.txt
```

[Recorded stdout](verification_output.txt) contains eight deliberate rejections of bad data or witnesses and three of edited drafts. An unexpected rejection, an accepted negative control or a wrong rejection reason terminates the program with an error. For the standalone run, use `python3 -IB verify_all.py`.

## What the program establishes

- It enumerates displacement orbits by squared length, calculates convex hull areas and checks the baseline against the main table and the arithmetic in supplemental Table S3. The issue check reads all 52 numeric cells, the 12 form headings, the title prefix and the three primary links.
- It certifies a nonzero gap throughout the Brillouin torus and evaluates the signed degree for **one explicit witness per shell**, using the rational amplitudes listed in the supplement. These are independent checks of attainment.
- Source inputs include the Table S3 counts of roots and mismatches and the dimensions of the evaluated probe spaces. Computing areas and checking the resulting identities does not establish the residue arguments. The sharp upper bounds through shell 13 come from the paper. A proof for all shells remains the challenge.

## How the exact degree test works

**1. Work on four squares.** For each momentum use $k=2\arctan(2s-1)+j\pi$, $0\le s\le1$, $`j\in\{0,1\}`$. The two intervals cover a circle once with compatible orientations. With $u=1-s$, $v=s$,

```math
e^{ik}=(-1)^j(-i)\frac{(u+iv)^2}{u^2+v^2}.
```

This follows by expanding the numerator or applying the tangent half-angle identity. Let $R$ be the largest axial frequency. For a harmonic of order $a$, raise the numerator to power $a$ and multiply by $(u^2+v^2)^{R-a}$. The common denominator in each coordinate is strictly positive. For degree $2R$, division of each monomial coefficient by its binomial factor gives a Bernstein coefficient. Multiplying by a common positive integer clears these divisions. Tensor products then give integer arrays for $X,Y,m$ on each square.

**2. Certify the gap on closed tiles.** Bernstein basis functions are nonnegative and sum to one. If all coefficients of a component are strictly positive or strictly negative, record the corresponding signed coordinate axis. Otherwise try the other components. Where none succeeds, split both coordinates at the midpoint by de Casteljau subdivision with exact powers of two clearing the averages. A finite cover by these signed tiles excludes simultaneous zeros everywhere, including all seams. Compactness gives a strictly positive minimum gap. Exceeding the depth limit means certification failed. The gap-closing test deliberately has $X=Y=m=0$ at $(0,0)$.

**3. Count the degree without sampling curvature.** Write $F=(X,Y,m)$. Reflecting the second coordinate reverses the orientation of the target sphere, so $`\deg(F/\|F\|)=-\deg(\hat d)=C`$ in the paper’s convention. Assign each tile center its certified signed axis on the unit octahedron. At every tiling vertex read the surrounding centers counterclockwise, repeating a center at a T-junction. Glue opposite outer edges periodically.

All labels at a vertex share that point, so no two can be opposite. They span a single face of the octahedron, possibly an edge or a point. To see why the resulting map computes the degree, subdivide tile edges at all neighboring corners. Give each shared edge midpoint the average of the two center labels and each tiling vertex the average of its incident labels. Extend linearly over center–midpoint–vertex triangles. Each triangle maps into one face. On a tile with signed axis $e$, the resulting map has nonnegative dot product with $e$ and $F$ has strictly positive dot product with $e$. Their straight interpolation avoids zero, including at the endpoint on the octahedron. Radial normalization gives a homotopy to the physical map.

The fan around each vertex can be replaced within that face by two triangles on the cyclic list of four center labels. Their boundary paths agree up to subdivision. A repeated label contributes zero. Three distinct labels contribute the sign of their determinant to that oriented facet. The eight facet totals must agree because the torus is closed. Their common value is the degree. The implementation tests this equality on every run and also checks a mass reversal and a constant band.

## Reuse

For a new integer witness at a tabulated shell, `certify(n, hopping, mass)` returns the signed degree and the number of tiles. Enter the hopping vector and the onsite-first mass vector in the supplement’s order and normalization described in [the source map](sources.md). Rational vectors can be scaled by positive common denominators separately in the two sectors. The checker is designed for these small examples. It cannot judge an arbitrary proof or accept an extrapolated formula on the strength of its finite prefix.
