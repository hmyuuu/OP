# PC-5175 · Compact dipole matter and the quantitative partially massless limit

**Partial Result** for [Physics Commons PC-005175](https://openrsi.foundation/openrsi-physics/commons/p/PC-005175/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Read the proof](proof.md) · [Offline verifier](verify_all.py) · [Reference output](verification_output.txt)

## Result in brief

A conventional single-valued order parameter faces an obstruction **at the condensate itself**. For the classes in Theorem 1 the angular inverse propagator has a second forced zero, at mass squared zero. In the spin-two gauging the added mass term fails a pure-trace test. The paper gives a smooth classical model evading the obstruction that matches the source action on a whole neighborhood of the condensate. Its phase equation becomes fourth order elsewhere.

For the free particles we construct normalized isometries that retain the scalar as the partially massless (PM) point is approached. Theorem 2 controls all angular momenta at once. With $D=d+1$ and $\eta=\sqrt{m^2-m_{\rm PM}^2}/H$, a fixed de Sitter boost of nonzero rapidity mixes the two limiting sectors by order $\eta$ in operator norm. The two diagonal blocks change by at most order $\eta^2$. At every nonzero gap in the stated complementary window the mixing has singular values in $\ell^p$ **exactly for** $p>d$. The proof gives the weak endpoint bound as well.

| Question | Conclusion | Location in the proof |
| --- | --- | --- |
| Can regular linear phase matter reproduce the angular kinetic term? | Obstruction for polynomial dependence on differentiated jets, analytic Cartesian equations through zero, or smooth second-order variational equations on full jets | §§1–2 |
| How sharp are those assumptions? | A single-valued smooth compact-phase extension with an exact condensate and a computed fourth-order symbol | §3 |
| Which scalar survives, and how is it normalized? | Weight $1-s$, degrees $\ell\ge s$, explicit massive-space embedding (18) for every integer $s\ge2$, $D\ge4$ | §§4–5 |
| Does convergence hold for general states? | Sharp estimates for finite transformations and strong convergence on free bosonic Fock space. Full Fock operator-norm convergence fails | §§6–8 |
| Can the spin-two calculation be checked independently? | A scalar spherical harmonic calculation of the same mixing strength | §9 |
| What if the microscopic field itself is a physical operator? | A necessary odd term in symmetry-related short-distance two-point functions under explicit hypotheses | §10 |

**Scope.** No interacting ultraviolet completion is claimed. The smooth extension is classical. The positive Hilbert spaces are for the free representations. The obstruction does not exclude a nonlocal effective description, new transforming degrees of freedom, a restricted field domain or a symmetry emerging only in the infrared. The quantum test assumes a physical charged field and a specified short-distance behavior. It makes no assertion about a gauge-dependent field outside the physical algebra.

## Reproduce the algebra checks

Use Python 3.9 or newer. No packages, input files, networking, subprocesses, random seeds or parallel workers are used by the verifier. Run these commands from the directory containing the four files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The first command should exit zero. The second should print nothing. The reference file contains only the first command's standard output, including its final newline.

The program uses integers, rational numbers and sparse multivariate polynomials. It checks the action expansion, gauge and metric variations, examples of the jet arguments, Casimir differences, invariant weights, the moment calculation, and an independent spin-two projection identity with symbolic dimension and degree. It also enumerates 9,000 adjacent rotation-type pairs, checks finite dimension and tail examples, and tests the smoothing commutator and the short-distance phase law. Each of **13 negative controls** must fail at its designated check. A surviving mutation, unexpected failure or error gives a nonzero exit. The verification output records expected failures as `REJECT`.

The script checks algebra and finite instances. The universal variational argument, representation identifications, convergence, and nonmembership in the endpoint Schatten class require the proofs in the paper.

## Relation to earlier work

* [arXiv:2507.15932, §§2–3 and 5](https://arxiv.org/html/2507.15932) supplies the logarithmic matter action, the Higgs mechanism and the microscopic question. [arXiv:2111.03668, §2.4](https://arxiv.org/pdf/2111.03668) treats a Gaussian obstruction for spatial dipole symmetry. [arXiv:2205.01132, p. 3](https://arxiv.org/pdf/2205.01132) discusses the charged propagator in a spatially dipole-invariant phase. Theorem 1 instead tests the broken de Sitter background and its gauging, and Proposition 3 compares different states on a symmetry orbit.
* The free discrete negative-mass scalar and the need for a physical quotient have precedents in [arXiv:1003.1396](https://arxiv.org/abs/1003.1396) and [arXiv:1403.3319](https://arxiv.org/pdf/1403.3319). [arXiv:1812.08167](https://arxiv.org/pdf/1812.08167) identifies longitudinal shift modes. [arXiv:2212.09646, (6.21)–(6.22)](https://arxiv.org/pdf/2212.09646) gives the abstract split. [arXiv:2606.26221, pp. 50–53](https://arxiv.org/pdf/2606.26221) gives the spin-two intertwining maps and quotient structure.
* Theorem 2 builds on the [compact-picture spectrum generating method](https://doi.org/10.1006/jfan.1996.0008) and the [orthogonal-group branching and intertwining formulas](https://arxiv.org/pdf/2406.11349). The new claims concern quantitative comparison of normalized states, the exact crossing sum rule, sharp finite-transformation estimates and the topology of the free Fock limit. The abstract representation split alone is prior work.

The [public problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-005175/) showed open status at review. Searches of [public issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) using PC-5175, PC-05175, PC-005175 and the distinctive title phrase “relativistic fractons” found no competing submission for this card. The apparent match in [issue 8717](https://github.com/OpenRSI-Foundation/physics-commons/issues/8717) was a different problem citing an arXiv identifier ending in 05175. These checks are a snapshot, not a guarantee of priority.
