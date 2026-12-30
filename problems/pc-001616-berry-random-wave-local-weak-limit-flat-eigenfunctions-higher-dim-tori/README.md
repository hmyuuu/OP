# PC-001616 · Berry random waves on higher-dimensional tori

**Partial Result** · 2026-12-30 · Expert review requested

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001616/) · [Proof](proof.md) · [Standalone verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

## Main finding

In dimension three, **every local limit along shells of growing multiplicity has the Berry joint moments through order four**, even for derivatives at several sites. The distinction between moments computed on each shell and moments of a limiting field is important here. A large-value estimate prevents loss of the fourth moment. By contrast, the sixth powers fail uniform integrability on every density-one sequence. This leaves open the possibility of weak convergence to a Gaussian field.

Use the deterministic equal-coefficient eigenfunction of the card, with only its base point sampled uniformly. Write \(m\) for the energy, \(N\) for its shell size and \(F_m(y)=\varphi_m(x+y/(2\pi\sqrt m))\), with \(\varphi_m\) indexed here by energy. Radii in the proof are in these unit-frequency coordinates. Densities count **distinct representable energies**.

## Results proposed for review

| Dimension | Conclusion | Proof |
| --- | --- | --- |
| 3 | Uniform tail \(O_\epsilon(t^{-5+\epsilon})\) even with arbitrary multipliers of modulus at most one. Uniform \(L^p\) bounds for \(p<5\). Five- and six-term representation bounds \(N^{5/2+\epsilon}\) and \(N^{7/2+\epsilon}\) up to constants. | §§2–3 |
| 3 | Ordered unpaired four-term zero sums, added over \(m\le R^2\), have sharp order \(R^3(\log R)^3\). The pairing error with shell covariance on a density-one sequence is \(O_\epsilon(N^{-1+\epsilon})\). | §§4, 6 |
| 3 | The variance of ball-averaged local mass differs from the Berry variance by \(O_\epsilon(N^{-1+\epsilon})\) uniformly for radii \(T\ge1\) on a density-one set. It is asymptotic to \(9/(4T^2)\) for \(T\to\infty,\ T\le N^{1/2-\delta}\) with fixed \(\delta>0\). | §§5–6 |
| 4 | Bounded prefix average of normalized fourth moments and \(O(T^{-2})\) prefix average of mass variances. Every limit of the averaged laws has Berry covariance, also on almost every ergodic component. For individual laws the component result holds on sets of lower density at least \(1-\alpha\) for each fixed \(\alpha>0\). | §§8, 10 |
| 3 and 4 | In the respective individual-shell regimes above, along each weakly convergent field subsequence, any two fixed linear observations with nonsingular Berry covariance converge jointly in total variation to a law with a density. This includes values at any two distinct sites. | §9 |

The proof combines a local fourth-power estimate for Helmholtz solutions with the variance of the average squared field, counts orthogonal frames of integer vectors, and compares smoothed pair sums by summing over affine planes. For the two-observation assertion, a rank argument rules out singular limits using the covariance of each ergodic component.

## What remains open

A full answer needs identification of the entire limiting field law. Equivalently, it suffices to prove convergence to Berry of the unweighted averages of the field laws over the first \(J\) distinct shells, by stationarity and extremality (§10). The estimates do not identify these averages. Neither Gaussian convergence nor its failure is proved, even along a sparse infinite sequence in dimension three. The dimension-four lower-density sets may depend on \(\alpha\). The paper gives no distributional solution for \(d\ge5\).

## Dependencies and public checks

The external arithmetic inputs are the three-dimensional size, angular distribution and Riesz-energy results in [Spatial statistics for lattice points on the sphere I](https://arxiv.org/pdf/1606.05880), the unpaired quadruple and plane-section bounds in [Random waves on T³](https://arxiv.org/pdf/1708.07015), and the classical [four-square formula](https://web.maths.unsw.edu.au/~mikeh/webpapers/paper18.pdf). The proof also uses standard Fourier analysis, lattice geometry, probability and ergodic theory. See §§1 and 8 for the comparison with published estimates. The additional arguments are submitted as original partial progress. Priority and mathematical correctness remain subject to expert review.

The live card matched the supplied statement and showed open status on 2026-12-30. Read-only searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) covered PC-1616, PC-001616, PC-0001616 and title phrases. No competing issue for this card was found. Search coverage cannot establish priority. Nothing was posted.

## Reproduction

Run in this directory with Python 3.9 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

For a byte comparison without creating another file, run

~~~sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The verifier uses only the Python standard library, single-threaded integer and rational arithmetic, no external data and no network. It checks shell counts, direct quadruples, independent side enumerations, signed moment comparisons, modular kernels, primitive residues, dual planes, parity, Gaussian integral enclosures, exponent arithmetic, quadratic phase sums and the formal Wronskian identity. Each of ten deliberate mutations must trigger its designated failure. All ranges and totals appear in the recorded run or in the source.

The computation checks finite identities and examples. The asymptotic estimates, external theorems and limit arguments require review of [proof.md](proof.md).
