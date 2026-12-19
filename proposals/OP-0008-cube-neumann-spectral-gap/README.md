# The Neumann gap of a convex polytope of cube type

**Private proposal for OP-0008, 19 December 2026.** Does the ordinary cube give the fastest decay of the slowest nonconstant heat mode at fixed volume among convex polytopes with the same face incidences? The [posing paper, Remark 1.4](https://arxiv.org/pdf/2610.30463v1#page=5) leaves the global question open in dimensions three and higher.

- [Proposal](proposal.md) follows the [Physics Commons issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml).
- [Source and duplicate audit](sources.md) records PDF locations, live catalogs, GitHub queries and near matches. [Work log](log.md) records the process.
- [Offline checker](verify_all.py) and [captured output](verification_output.txt) establish reproducible baselines. They cannot certify a global solution.

**No public action was taken.** The proposer identity is a placeholder. All confirmation and credit boxes remain unchecked. A work log is available, with no public trajectory or materials link. Any later submission requires the contributor's details and consent, and a fresh check for intervening results.

## Reproduce

Use Python 3.8 or newer, with no packages or network. Run in the directory containing the six deliverables.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -S -B verify_all.py
python3 -I -S -B verify_all.py | cmp - verification_output.txt
```

The first command after the export must exit 0. The comparison should be silent. The suite accepts seven fixtures, enumerates 108 more boxes and requires 20 malformed or false certificates to fail for specific reasons. With the adjacent draft present it also checks the title, all 12 headings, both source anchors and the displayed normalization, then rejects three altered drafts. With the script alone only the optional draft tests are skipped.

## Exact box benchmark

An insulated domain has $\partial_\nu u=0$. If $-\Delta\phi=\mu\phi$ with this boundary condition, substitution gives the heat solution $u(x,t)=e^{-\mu t}\phi(x)$ for unit diffusivity. Constants persist. Among the other modes the smallest positive $\mu$ gives the slowest exponential decay. Under dilation by $`s>0`$ the eigenvalue scales by $s^{-2}$ and volume by $s^d$, so $V^{2/d}\mu_1$ is scale invariant.

On $`B=\prod_i(0,L_i)`$ the cosine basis in each coordinate has vanishing normal derivative at both ends. Its products give eigenvalues

```math
\pi^2\sum_i \frac{m_i^2}{L_i^2},\qquad m_i\in\{0,1,\ldots\}.
```

The all-zero index gives the constant. The least positive sum is $1/L_{\max}^2$, attained exactly by unit indices on longest sides. With $`V=\prod_i L_i`$ the checker compares

```math
P=\left(\frac{V^{2/d}\mu_1}{\pi^2}\right)^d
=\left(\frac{V}{L_{\max}^d}\right)^2 \le 1.
```

Every factor $`L_i/L_{\max}`$ is at most one, so equality requires all sides equal. For the independent enumeration take all ordered lengths from $`\{1,2,3\}`$ in dimensions 3 and 4 and all indices from $`\{0,1,2\}`$ except zero. Any omitted mode costs at least $9/L_{\max}^2$ in units of $\pi^2$.

### Check one certificate

```sh
python3 -I -S -B verify_all.py --check <<'JSON'
{"kind":"box","sides":["1","1","2"],"multiplicity":1,"ratio_power":"1/16"}
JSON
```

Input is one JSON object up to 8,192 bytes. Use reduced rational strings of at most 65 characters, e.g. `"0"`, `"-1/2"` and `"2"`. Only `multiplicity` is a JSON integer. A box needs 3–32 positive sides. `ratio_power` is $P$. Limits are implementation choices for these tests. Duplicate and extra fields fail. Exit 0 means the stated example passed, 1 means rejected or inconclusive, and 2 means incorrect usage.

## Beyond rectangular boxes

The second format certifies **strict upper bounds for individual hexahedra**. Number the eight vertices from 0 to 7 so labels differing in one binary bit are neighbors. Consider this frustum with a square base of side 2, top of side 1 and height 3.

```sh
python3 -I -S -B verify_all.py --check <<'JSON'
{
  "kind": "hexahedron",
  "vertices": [
    ["-1","-1","0"], ["1","-1","0"], ["-1","1","0"], ["1","1","0"],
    ["-1/2","-1/2","3"], ["1/2","-1/2","3"], ["-1/2","1/2","3"], ["1/2","1/2","3"]
  ],
  "direction": ["0","0","1"],
  "volume": "7",
  "upper_cubed": "2951578112000/17964142659"
}
JSON
```

1. **Verify the shape.** Every hull facet contains three noncollinear vertices. Enumerate all such triples, retain supporting planes, and require exactly the six sets of points with one bit fixed. The three incident facets at each label have just that point in common, so it is a vertex. Intersections of pairs give the expected edges. Cone the two triangles on each facet to the interior vertex average to partition the hull into twelve tetrahedra.
2. **Integrate the test.** Put $f(x)=a\cdot x$ with $a$ the nonzero direction. On each tetrahedron let $b_i$ be its four vertex values. Uniform barycentric coordinates have means $1/4$, diagonal second moments $1/10$ and off-diagonal moments $1/20$. Indeed, a coordinate has density $3(1-t)^2$ on $[0,1]$ by slicing parallel to a face. The mixed moment follows by squaring the sum of coordinates, which equals one. Hence the tetrahedron averages are $`\sum_i b_i/4`$ and $`((\sum_i b_i)^2+\sum_i b_i^2)/20`$. Weight by the absolute edge determinant divided by six.
3. **Apply the bound.** Subtract the volume mean from $f$ to obtain an admissible test in the variational formula. Its quotient is $R=|a|^2/\mathrm{Var}(f)$ using uniform probability on the hull. The claimed `upper_cubed` must equal $V^2R^3$. The checker requires it to be below $9^3=729$, which implies $`V^{2/3}\mu_1\le V^{2/3}R<9<\pi^2`$. The cutoff is sufficient and deliberately conservative.

An independent check for this example uses horizontal area $(2-z/3)^2$ on $0\le z\le3$. Integration against $1,z,z^2$ gives $7,33/4,72/5$, respectively. Thus $\mathrm{Var}(z)=2619/3920$ and $V^2R^3=49(3920/2619)^3$, the rational above.

A large upper bound is inconclusive. On a unit cube, the coordinate test gives $R=12$ even though the actual gap is $\pi^2$. The suite rejects that test as inconclusive. A genuine strict counterexample needs a certified **lower** bound on the first positive eigenvalue.
