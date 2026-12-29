# PC-7505 · Partial Result

**Continuity modulus at the two spectrum edges of the Penrose boat–star Laplacian**  
[Live problem PC-007505](https://openrsi.foundation/openrsi-physics/commons/p/PC-007505/) · [Proof](proof.md) · [Offline checks](verify_all.py) · [Expected stdout](verification_output.txt)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

For the unweighted full-plane P1 **tile** Laplacian with the IDS normalized per tile, set $L(E)=1+|\log E|$. For sufficiently small $E>0$ and all $|h|\le E/8$, the proposed theorem gives

$$
 N(E+h)-N(E)=c_*h+
 O\!\left(E^{1/8}|h|+E^{57/32}L(E)^6\right),
 \qquad c_*=\frac{1}{4\pi\sqrt{\det H}}>0 .
$$

Either endpoint can include or exclude its atom. The matrix $H$ is defined by the stationary energy problem (5) in the proof.

* **Uniform resolution near zero.** The IDS satisfies a Lipschitz estimate for every pair in this range separated by at least $E^{57/32}L(E)^6$. At separation $E^{16/9}$ the difference quotient converges uniformly to $c_*$. Any jump at $E$, or gap beginning at $E$, has size at most $O(E^{57/32}L(E)^6)$.
* **Finer resolution for most starting energies.** Outside a set of relative length $O(L(E)^{-3})$ in $[15E/16,17E/16]$, the quotient from that starting point differs from $c_*$ by at most $1/L(E)$ simultaneously for $E^2L(E)^{11}\le |h|\le E/32$. See (27).
* **Counting from zero.** $N(E)=c_*E+O(E^{7/4}L(E)^3)$. Equation (24) identifies a sum of two-mode contributions before taking the remainder. There is no assertion that any leading coupling is nonzero.

## What remains open

| Edge | What the argument controls | All-pairs Hölder | All-pairs Lipschitz |
| --- | --- | --- | --- |
| $0$ | Right derivative and quantitative two-point estimates down to the scales above | Undecided | Undecided |
| $E_+$ | Mass at least of order $s$ in the last $s$ units of energy, and a general logarithmic concentration bound after allowing a largest atom | Undecided | Undecided |

At fixed positive $E$ the additive error does not go to zero with $h$. It therefore cannot exclude jumps accumulating at zero or bound every arbitrarily short interval. At the top, (25) is a lower mass bound and (26) leaves the largest atom uncontrolled. The upper-edge observations are auxiliary. The substantive advance claimed here concerns the lower edge.

## Comparison and dependencies

The [source paper, Question 8.6](https://arxiv.org/pdf/2209.01443) asks for neighborhood regularity. The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007505/) showed open status on 2026-12-30 (Asia/Taipei). Searches of the public Physics Commons tracker for [PC-7505](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-7505%22), [PC-007505](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-007505%22) and [PC-0007505](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0007505%22) found no competing submission for the card. The unpadded search included an unrelated reference to issue number 7505. These searches cannot establish priority.

Two related public submissions are important comparisons.

* [PC-7500, issue 14181](https://github.com/OpenRSI-Foundation/physics-commons/issues/14181) reports a linear law with $O(E^{3/2})$ error.
* [PC-7501, issue 14190](https://github.com/OpenRSI-Foundation/physics-commons/issues/14190) reports the short-interval error $O(E^{1/4}|h|+E^{7/4}L(E)^4)$. The present estimate improves the additive exponent by $1/32$, with a weaker power multiplying $|h|$. Its improvement is at small separations. The related [pinned proof](https://github.com/hmyuuu/OP/blob/17c7f0e134eac08856bf0f148bd1fa2fda248a61/problems/pc-007501-spectral-intervals-edges-penrose-boat-star-laplacian/proof.md) supplies the starting approach to coding, local gradient estimates and penalization.

The argument here includes proofs of the analytic estimates it uses from that approach. It adds a dual test for low-frequency correctors and fluxes (§4), a counting formula for nearly tangent pairs (§§7–8), a comparison by weighted quadratic forms and trace dimension (§9), and the uniform and typical two-point conclusions (§§10, 12). External geometric inputs are the [pentagrid theorem](https://www.math.brown.edu/reschwar/M272/pentagrid.pdf), [P1 local derivability](https://tilings.math.uni-bielefeld.de/glossary/mld-class-penrose/), and the common patch language and linear repetitivity discussed in the source. The proof also uses standard functional analysis, Sobolev compactness and constant-coefficient harmonic estimates. Constants and the threshold for small energies are existential.

## Reproduction

Run from this directory with Python 3.9 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The verifier is single-threaded and uses only standard-library integers and fractions. It reads no data files, makes no network calls, and writes only stdout. The recorded output is 973 bytes. A fresh replay matched byte for byte.

The finite checks cover pentagrid identities, congruence and penalty removal on a six-cycle with unequal cell sizes and unused slots, 2,187 pair tests including exact threshold hits, 256 weighted inertia tests, an enclosure of the universal profile at zero detuning, the power balances, a localization identity and a discriminant example. For the profile, splitting the positive half-line at 1 and substituting $x=u^2$ and $x=1/u^2$ converts (17) at $T=b=1,D_0=0$ into a bounded integral. Rationalized differences and directed integer fourth-root bounds give $3.4942\le\mathcal P_1(0,1)\le3.4980$.

All 11 deliberate mutations must fail at their specified checks. The examples test the algebra of the proof and the error accounting. They do not simulate the infinite tiling, estimate $H$, establish the external tiling facts or formally verify the analytic argument. The proof requires expert review.

