# PC-3598 · Partial Result

**Derivative placement, the Gaffnian and charge response in a planar hierarchy**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons card PC-003598](https://openrsi.foundation/openrsi-physics/commons/p/PC-003598/) · [Proof](proof.md) · [Exact verifier](verify_all.py) · [Captured stdout](verification_output.txt)

## Main result

At filling $2/5$, a real point splitting of the same electron and dressed inverse hole gives **the fermionic Gaffnian exactly for every even particle number**. The split prescription and the left derivative use the same two bosonic charges, equal occupations and derivative orders $(0,1)$. The two planar electronic polynomials are inequivalent up to scale from four electrons onward. The normalized measures have the same bulk filling.

This tests a potentially important exception to phase equivalence. Establishing a difference of phases would require additional physics. In particular, the paired polynomial identity alone does not imply a physical nonunitary braid representation or a gap obstruction.

## What to check in the proof

| Result | Location |
|---|---|
| The admissible split being tested and the allowed-factor caveat | §§2.1, 4, equations (1)–(2) |
| A single parameter classifies electronic rays at $2/(2k+1)$ for even $k\ge2$, with the stated small-size and vanishing exceptions | §§2.2–3, equations (3)–(6) |
| The paired identity follows from cancellation at a triple and a minimal-degree uniqueness argument | §4, equation (7) |
| A two-sided log-norm estimate survives antisymmetrization uniformly on the entire $\lfloor n/2\rfloor+1$ dimensional span for $n$ differentiated electrons | §§5–6, equations (8)–(19) |
| Bulk filling and charge deficit in growing observation windows | §7, equations (20)–(21) |
| Berry integrals for packets, a unit flux and separated arrays, plus one- and two-hole finite examples | §8, equations (22)–(26) |
| Relation to earlier results, dependencies and remaining problem | §9 |

In the minimal charge plane the left derivative gives $t=1/k$. At $2/5$, the exceptional value is $t=-3$. It can be realized by expanding the fixed pole-subtracted fusion about a point outside the segment between the split points, or by keeping a fixed orthogonal factorization chosen as in §2.1. A rule allowing only the two original triangular axes would exclude this example. The classification also covers that narrower choice.

For the probes specified in the proof, the physical density deficit per hole in electron units and the area-subtracted winding integral per cross pair in units of $2\pi$ converge to $1/5$ and $3/5$ at filling $2/5$ in the stated collective limits. In one such limit every probe is of unit strength and all separations diverge in magnetic lengths. The number of probes also grows. The winding result uses the real integral in a specified single-valued gauge. Its error can exceed $2\pi$ before division by the pair count.

**Open boundary.** For unequal parameters the general phase question remains open, even for the left and exceptional placements at $2/5$. The estimates do not determine the order-one holonomy of two isolated elementary holes, prove completeness of the physical sectors, or establish a bulk gap. The paper treats the positive two-level series and a uniform derivative choice within each group. It gives no classification for higher descendants.

## Reproduction

Run from this directory with Python 3.9 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

To compare directly without creating any additional file, run

~~~sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The single-threaded verifier uses integers and rational arithmetic from the standard library. It does not read any data files, use randomness or contact the network. It compares direct operator expansions with matchings, checks the exceptional directions by quadratic-field interpolation, tests ranks and cluster coefficients, expands finite Slater amplitudes, computes Berry integrals, and checks equilibrium constants. Nine deliberately corrupted calculations must be rejected. Only the intended assertion failure counts as a rejection. Unexpected failures terminate the run.

The computation checks finite consequences and normalizations. The all-size identities, analytic estimates and limiting arguments are proved in the text.

## Public record

On 2026-12-30 the live card matched the supplied problem and was marked open. I found no competing submission in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) using [PC-3598](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-3598%22), [PC-003598](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-003598%22), [PC-0003598](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0003598%22) or the phrase “derivative placements”. The short spelling also returned two unrelated records for PC-90372. This search is a priority check, with no guarantee of exhaustive novelty. The proof links the relevant literature at the points of use.
