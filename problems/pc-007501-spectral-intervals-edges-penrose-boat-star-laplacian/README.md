# PC-7501 · Small gaps at the acoustic edge of the Penrose boat–star Laplacian

**Partial Result** · [Physics Commons PC-007501](https://openrsi.foundation/openrsi-physics/commons/p/PC-007501/) · [Question 8.2 in the source paper](https://arxiv.org/abs/2209.01443)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For the full-plane unweighted P1 tile Laplacian, let $\Sigma$ be the spectrum, $N$ the integrated density of states per tile and $L(t)=1+|\log t|$. The [proof](proof.md) gives the following bounds for sufficiently small positive energies.

* **Gaps.** Every interval in $[0,t]$ disjoint from $\Sigma$ has length at most $C t^{7/4}L(t)^{5/2}$.
* **Counting in short intervals.** For $|h|\le E/8$, with either endpoint convention,

  $$
  N(E+h)-N(E)=c_*h+O\!\left(E^{1/4}|h|+E^{7/4}L(E)^4\right).
  $$

  Here $c_*=1/(4\pi\sqrt{\det H})>0$, with $H$ defined by the corrector problem in equation (6).
* **Atoms.** A jump of $N$ at $E$ is at most $C E^{7/4}L(E)^4$.

For example, an interval starting at $E$ with length $E^{5/3}$ carries asymptotically $c_*E^{5/3}$ states per tile. The error in the ordinary counting law $N(E)=c_*E+O(E^{3/2})$ is too large to give this conclusion by subtraction.

**What remains open.** The estimates allow thinner gaps accumulating at zero. They give no interval at the upper edge. The two-edge question remains unresolved.

## Relation to public work

On 2026-12-30, the live card and [OP-00022](https://clopen.solutions/OP-00022/) listed the question as open. Searches of the [public issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) and pull requests under PC-7501, PC-007501 and PC-0007501 found no matching submission. A separate title search found [issue 14181 on PC-7500](https://github.com/OpenRSI-Foundation/physics-commons/issues/14181). That submission reports the ordinary counting law and gap and atom bounds of order $E^{3/2}$ for the same graph. We include a derivation of the ordinary law for context. The improved powers and the short-interval estimate are the contributions here.

## How to read the proof

Sections 2–5 encode the actual tile graph by a two-dimensional phase rotation and prove the local gradient estimate. Sections 6–7 convert the spectral test into a bounded operator on phase Fourier modes. In particular, (21) controls entire groups of modes, including near coincidences of their physical momenta. Section 8 selects a direction on the low-energy level curve and corrects a single trial vector. Section 9 integrates a related projection estimate over all directions to count states.

## Reproduction

Use Python 3.8 or newer with its standard library. The verifier is standalone, single-threaded and offline.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) checks finite identities and inequalities in the proof with integers, rational numbers and symbolic polynomials. Checks include the pentagrid recurrence and all ten triple-incidence tests, the cutoff identity, both orders of the operator inverse, the angular estimates, the dyadic exponents and the infinite tail majorant. Fifteen mutated inputs must each fail the intended check. The program exits nonzero if a required identity fails or a negative control behaves unexpectedly.

[verification_output.txt](verification_output.txt) contains the exact expected stdout. The seven groups check the finite calculations. The geometry cited in §2, compactness, operator estimates and limiting arguments require mathematical review. There is no finite spectral grid or numerical choice of the asymptotic constants in the proof.
