# PC-12907 · Partial Result

**Which part of the boundary deficit is determined by a spectral window?**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Proof and precise hypotheses](proof.md) · [Offline verifier](verify_all.py) · [Reference stdout](verification_output.txt)

## Result

For any fixed real orthonormal Dirichlet eigenbasis on a bounded connected smooth Euclidean domain, the proof separates the mean nodal volume into a computable part determined by the spectral projector and a discrepancy in the distribution of the mode value, gradient and Hessian. Each mode is rescaled at its own frequency.

* In the plane the computable fractional deficit is $(S/V)\log(k/w)/(32\pi k)$, up to $O(k^{-1})$, for smooth windows of width $w=(k\ell)^\alpha/\ell$, $1/2\le\alpha<1$. At the requested square-root width this is **half the proposed logarithmic deficit**. Theorem 1 gives the exact asymptotic required of the discrepancy to supply the rest.
* For $s\ge3$ this part supplies the full coefficient $I_s$. The outstanding estimate is $o(k^{-1})$ for the discrepancy.
* For actual planar modes, Theorems 2–3 prove that an explicit fourth cumulant of values and gradients cannot be negligible at two different bandwidth exponents. This test requires no nodal-set measurement. Section 8 separately proves the boundary law for a Gaussian superposition normalized by its root mean square frequency.

The argument applies regardless of the flow in the smooth class. It leaves open whether chaotic dynamics forces the required discrepancy at the prescribed width. Domains with corners are outside the theorem.

## Reproduce

Run the following command in the directory containing the files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The standard-library program is single-threaded, uses exact rational and polynomial arithmetic and needs no data files or network. Ten mutated calculations must fail at their specified checks. The program exits successfully only when the reference calculations pass and all mutations are rejected. To compare the complete stdout in a shell with pipe failure propagation enabled, run

~~~sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The verifier checks finite algebra, including a separate exact square-eigenmode example. The analytic proof and its primary sources are in [proof.md](proof.md).

## Public record

On 29 December 2026 UTC the [live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012907/) listed PC-12907 as provisionally open, with expert review and a last check dated 5 December 2026. Its question concerns the mean for actual Dirichlet eigenmodes.

Searches of titles, bodies and comments in the [Physics Commons repository](https://github.com/OpenRSI-Foundation/physics-commons) returned zero issues and zero pull requests for each of [PC-12907](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+%22PC-12907%22+in%3Atitle%2Cbody%2Ccomments), [PC-012907](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+%22PC-012907%22+in%3Atitle%2Cbody%2Ccomments) and [PC-0012907](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+%22PC-0012907%22+in%3Atitle%2Cbody%2Ccomments), with no state filter. A broader search for “nodal volume” found [issue #6954](https://github.com/OpenRSI-Foundation/physics-commons/issues/6954) on the distinct separable-billiard problem PC-12908. These checks cover indexed records at the time of the search and cannot establish priority.
