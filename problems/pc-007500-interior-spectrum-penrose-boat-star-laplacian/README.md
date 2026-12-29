# PC-7500 · Partial Result

## A low-energy counting law and gap bound for the Penrose boat–star Laplacian

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

For the infinite P1 tile graph with counting measure and unweighted $H=D-A$, write $\nu$ for the density of states per tile. The main result of [proof.md](proof.md) is

$$
 \nu([0,E])=c_*E+O(E^{3/2})\qquad (E\downarrow0),\quad c_*>0.
$$

The same bound holds with the right endpoint excluded. **Every gap $(a,b)$ sufficiently close to zero satisfies $b-a\le K a^{3/2}$.** Thus the width relative to its lower endpoint goes to zero at least as fast as $\sqrt a$. The estimate also bounds the mass of any low-energy atom by $O(E^{3/2})$.

This restricts the possible topology at the lower edge. Gaps thinner than the bound could still occur densely. Both questions on the [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007500/) remain unresolved. The constants are not numerically evaluated.

## Approach

The proof starts from the Penrose rhombus projection construction and local derivability. It bounds the graph changes under approximate translations by strips, controls the energy of solutions there, and derives a quantitative approximation by a plane resolvent. Comparing one frequency band at a time sharpens the error. A change of the mass term then gives an exact threshold identity for the original equal-weight graph despite the unequal tile areas. The argument concerns the infinite graph throughout.

Sections 2–4 give the geometric estimates and the first comparison. Sections 5–7 derive and sharpen the approximation. Section 8 proves the counting statement using trace per unit area. Sections 9–10 cover sources and verification.

## Verification

Run the standalone checker with Python 3 from the directory containing the files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses integer, rational, symbolic and rational interval arithmetic. It is single-threaded, uses only the Python standard library and needs no network or data files. [verification_output.txt](verification_output.txt) contains the expected standard output.

The checks cover 60 signed rhombus face descriptions, 720 side and basis tests, algebraic bounds on the number of strips, the two scale estimates, and the spectral threshold identities. The 60 rational matrix tests include six cases with eigenvalues exactly at the threshold. They test the algebra with unequal weights and do not simulate a finite Penrose approximant. All 13 deliberate corruptions must be rejected for the specified reasons. The program exits unsuccessfully if a positive check fails or a corruption goes undetected.

The checker verifies the finite calculations. The analytic proof, including the passage to the infinite-volume density of states, requires mathematical review.

## Public status check

On 2026-12-30 the live card displayed open status. Searches of [public issues and pull requests](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-7500`, `PC-007500`, `PC-0007500` and the boat–star title wording returned no matching submissions. This is a dated search result and cannot rule out unindexed or concurrent work.
