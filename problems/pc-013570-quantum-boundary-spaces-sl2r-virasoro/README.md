# PC-13570 · Partial Result

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

The [proof](proof.md) addresses the quantum associativity and reconstruction step of [Conjecture 8.30](https://arxiv.org/pdf/2611.06907#page=101). The shortest route to the spectral obstruction is §§2, 3 and 8.

* Under the product identities in §2 and the trilinear difference kernel (7.51) of the [posing paper](https://arxiv.org/abs/2611.06907v1), **every pair of nonvacuum copies couples to arbitrarily high principal-series labels**. For modular translates of one input, the squared product norm outside any finite set tends to the product of the squared input norms. Equation (28) gives a necessary divergence test on the normalized coefficients. This part needs no reconstructed algebra.
* For the concrete representation formula (6.7), normal slices give a sharp two-sided order of growth for norms of lifted momentum packets in symmetric regular realizations.
* Under the specified representation and test-space inputs, reconstruction is equivalent to the finite-matrix moment condition (4) and a single-triple identity (5), tested on one vector per nonvacuum copy. With the additional Hilbert intertwiner and kernel inputs in §§7 and 9, (5) follows and only the moment condition remains.

The argument leaves open automatic boundedness, the equivalence with Virasoro crossing and sewing at all genera. In particular the obstruction is proved on the quantum side. Several representation identities stated as claims in the posing paper enter as explicit hypotheses where needed.

## Reproduce

Run with Python 3 and its standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

Compare standard output byte for byte with [verification_output.txt](verification_output.txt).

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The [verifier](verify_all.py) uses only integer and rational arithmetic, runs in one thread and reads no input files. It checks finite identities in the proof, including a nontracial matrix model, a noncommutative grading, the moment inequality and the contour and mass estimates. Sixteen deliberately corrupted controls must fail their respective checks. The infinite-dimensional statements depend on the mathematical proof.

## Public record checked 2026-12-30

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013570/) displayed open status and cited [arXiv:2611.06907](https://arxiv.org/abs/2611.06907). Searches of titles, bodies and comments in the linked public repository, with no state filter, returned no matches for [PC-13570](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-13570%22+in%3Atitle%2Cbody%2Ccomments), [PC-013570](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-013570%22+in%3Atitle%2Cbody%2Ccomments) or [PC-0013570](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0013570%22+in%3Atitle%2Cbody%2Ccomments). These observations are time-specific and cannot establish priority.
