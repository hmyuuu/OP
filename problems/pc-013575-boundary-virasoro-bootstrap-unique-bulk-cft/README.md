# PC-13575 · A quadratic boundary energy cutoff for bulk reconstruction

**Partial Result** for [Physics Commons PC-013575](https://openrsi.foundation/openrsi-physics/commons/p/PC-013575/) and [Conjecture 3.1, §3.8](https://arxiv.org/pdf/2611.06907).

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

How many boundary fields suffice to see every state of a given bulk energy? For a compact unitary open–closed realization with the analytic sewing properties in [§1 of the proof](proof.md), **boundary states through weight $C(1+E)^2$ separate the entire bulk space through energy $E$**. The constant depends on the realization. The theorem includes descendants and exact degeneracies. It does not require rationality.

The proof gives a lower and an upper bound on the squared singular values, $1/2$ and $5/4$, after an explicit change of bulk coordinates and radial weighting. To keep the constants independent of the number of states, it estimates a local insertion by taking a high even power of a cylinder operator. Two cuts turn the norm problem into a four-insertion calculation on a square torus of fixed size.

* **Theorem 1 and Lemma 2** establish the cutoff and a sufficient check for a proposed cutoff using scalar functions on ordinary and perforated tori.
* **Theorem 3** gives conditional uniqueness and reconstruction from annuli and three-holed spheres. The joint spectrum of weighted primary residues must lie in $\{0\}\cup[1/2,5/4]$. Individual residue positivity alone misses this test.
* **Theorem 4** gives a uniform Gaussian distribution estimate for the boundary energy of heavy states killed by $L_1+\bar L_1$. The quadratic scale is sharp for retaining the specified weighted norm. The minimum cutoff for bare injectivity could be smaller.

**What remains open.** Boundary four-point crossing alone has not been shown to produce a bulk. The proof requires a normalizable closed vacuum, finite thermal traces and convergent reflection-positive sewing. A discrete open spectrum alone does not provide these hypotheses. Noncompact bulk realizations are outside the theorem. The cutoff limits the external probes. Exact internal open sums and exact dependence on moduli are still used. The argument gives no finite-precision algorithm for resolving arbitrarily close levels.

## Public checks

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013575/) displayed **open**, with evidence E1 and curator check date 2026-12-18. Searches of the public [physics-commons repository](https://github.com/OpenRSI-Foundation/physics-commons) covered issue and pull request titles, bodies and comments across states. No matching submission was returned for [PC-13575](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-13575%22), [PC-013575](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-013575%22), [PC-0013575](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0013575%22) or the phrase “Boundary Virasoro bootstrap”. Searching [the source identifier](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%222611.06907%22) returned issues concerning neighboring cards. These searches provide a dated duplicate check, with no guarantee of exhaustive priority. Section 7 of the proof compares the results to the literature.

## Reproduction

[proof.md](proof.md) contains the argument. [verify_all.py](verify_all.py) is a standalone, single-threaded Python 3 verifier using only integers and rational arithmetic. It needs no data files, installed packages or network. Run from the directory containing the four files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verification_output.txt](verification_output.txt) contains the exact standard output. The following comparison should exit successfully with no output.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The verifier checks finite parts of the argument. The analytic sewing and infinite-dimensional estimates require reading the proof.

| Calculation | Independent check |
| --- | --- |
| Chart sizes and tails | Rational majorants for the elementary functions in §§2–4 |
| Two perpendicular cuts | Enumerated transverse words versus a doubled transfer matrix for $n=1,2,3,4$, plus a 16-term inclusion–exclusion identity in a finite tensor model |
| Disk coordinate change | Triangular global descendant matrices and 462 coefficients obtained both by composing maps and by a single disk automorphism |
| Weighted frame | Exact Schur pivots of both Gram inequalities on two four-dimensional descendant spaces in the chiral example of §7 |
| Heavy states | Exact negative binomial probabilities for $d=1,4,9,16,25$. The output field “low-window-ppm” is the floor of a million times the mass at $H\le8d^2$ |
| Annular and three-leg algebra | Rational fixtures for the joint residue test, recovering a missing row, and inverting a tensor with multiplicity two |

The finite tensor and residue fixtures test algebraic identities, without claiming to be CFTs. The chiral computations use exact model formulas, so their chosen times do not require a numerical estimate of the general theory-dependent constant. Nine deliberate changes must fail specific checks. An accepted change or an unexpected exception aborts the run.
