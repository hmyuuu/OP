# Ergodicity of finite-horizon dispersing billiards on the torus

**PC-15752 · PC-015752 · Proposed Full Solution**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Read the proof](proof.md) · [Inspect the verifier](verify_all.py) · [See the recorded run](verification_output.txt)

The proposed theorem covers all dimensions \(d\ge3\) in the [Physics Commons statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015752/). It assumes disjoint compact strictly convex scatterers, \(C^3\) boundaries of positive curvature and a uniform upper bound on free path lengths. The conclusion is ergodicity of the unit-speed flow for Liouville measure. The proof allows arbitrarily shallow collisions. It imposes no algebraicity, genericity or singularity complexity hypothesis.

This is a research claim for expert review. I know of no outstanding step within the stated theorem after the checks below. The proof has no independent validation yet. No result on subexponential complexity or correlation decay is claimed.

## How the proposed proof works

An invariant set gives a label on each local section, equal to zero or one. The proof asks where this label can change.

1. **Sections 3–5** vary the initial position while fixing the velocity after a finite sequence of reflections. The cost of failing to extend these graphs over a small disk is controlled by flux near a single grazing collision. Counting returns to the section bounds the total cost. A second bound in terms of distance rules out a contribution from collision indices tending to infinity.
2. **Section 6** compares labels through the intersections of two such graphs. An explicit Jacobian and a distortion estimate justify the comparison with respect to ordinary section volume. This avoids assuming regularity of a limiting foliation.
3. **Sections 7–8** show that the distributional gradient of the label can live only on simple grazing surfaces. Near a future grazing, displacements in a transverse direction along the past graph require arbitrarily little radius on the future graph. This rules out a jump. Reversal handles past grazings. The resulting local constants agree on the connected regular region of the flow.

The most consequential checks for a referee are the change of variables and limiting argument in (10)–(13), the uniform-in-length comparison on the countable sets (14) in (15)–(19), and the two different radii in (23). All three are needed. The proof derives the billiard estimates and lists the general mathematical inputs in §1.

## Reproduction

Run in this directory with Python 3.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The first command prints the recorded checks. The second exits with status zero and no output on a byte match. The verifier uses only the Python standard library, one thread, integer polynomials and rational arithmetic. It makes no network calls and reads no input files.

| Check | Coverage |
| --- | --- |
| Polynomial identities | Slope increments, propagation of scalar bounds through one more flight, order and geometric summation |
| Optical variations | Ambient derivative of reflection, oblique projection, full transverse derivative, curvature and determinant recursions |
| Graphs and pairs | 48 finite pencils in dimensions 3, 4 and 5 with lengths 1, 3, 6 and 9, including noncommuting matrices and oblique sections |
| Grazing and returns | Tangent variation, independent two-sided position maps, sphere offsets, all 512 binary patterns of nine intervals for each choice of certified side |
| Negative controls | Nine independently triggered mutations, each required to fail at its designated check |

The finite pencils specify local optical data. They need not occur together in one periodic table. The script checks algebra and finite instances of estimates and does not certify the analytic limiting arguments or the theorem as a whole.

## Public context

The [2014 review, §3.1, Open problem 3](https://arxiv.org/pdf/1402.7010#page=5) states the question. The [local ergodicity theorem, §4](https://www.renyi.hu/~bp/pub/sing.pdf) uses a geometric condition on iterated singularities. The [complexity approach, Assumption 1.3 and §2.4.2](https://doi.org/10.1007/s00023-008-0389-1) controls the number of incident components. A [December 2026 preprint](https://arxiv.org/abs/2612.34990) reports exponential mixing for three-dimensional finite-horizon tables with spherical scatterers. That result concerns a special class and is independent of the argument here.

On 2026-12-30 in Taipei the live card displayed open status. Searches of titles, bodies and comments in the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no matches for the exact identifiers [PC-15752](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=in%3Atitle%2Cbody%2Ccomments%20%22PC-15752%22), [PC-015752](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=in%3Atitle%2Cbody%2Ccomments%20%22PC-015752%22) and [PC-0015752](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=in%3Atitle%2Cbody%2Ccomments%20%22PC-0015752%22). Search results cannot establish priority. No material was posted.

