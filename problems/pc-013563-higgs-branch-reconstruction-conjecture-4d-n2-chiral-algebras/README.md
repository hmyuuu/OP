# PC-13563 · Higgs-branch reconstruction in genus two

**Partial Result** for [Physics Commons PC-013563](https://openrsi.foundation/openrsi-physics/commons/p/PC-013563/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

For the unpunctured genus-two class S theory of type \(A_1\), the proposed 17-field algebra has reduced \(C_2\) ring
\[
   \mathbb C[x,y,z]/(xy-z^4),\qquad
   \{z,x\}=2x,\qquad\{z,y\}=-2y,\qquad\{x,y\}=-8z^3 .
\]
The proof computes this ring on the vertex-algebra side and derives it separately from the Higgs moment equations.

## Main advances

* **Finite determination.** Two low-weight nulls restrict the lowest weight of any additional sector with finite-dimensional bottom space to \(0\) or \(-1\). This rules out a proper connected positive-energy conformal extension. Together with the specified singular products it proves uniqueness and removes the need to assume strong generation in every weight.
* **Nonreduced algebra.** The proof gives a presentation and a basis in every weight. The free-field chart loses exactly two independent classes at the singular point, one each in weights four and six.
* **Sharp exponents.** The stress tensor has nilpotency index four. The full nilradical has ideal nilpotency index five. Independent rank tests detect the two classes lost on the chart, including the cube of the stress tensor.

The theorem holds for the [explicit free-field construction](https://arxiv.org/pdf/2104.11668) and for any algebra satisfying the finite hypotheses in [proof.md](proof.md). Its application to the physical Schur algebra uses the [reported gauged-theory OPEs (4.21)–(4.36), nulls (B.4), (B.10) and Higgs assignments](https://arxiv.org/pdf/2009.11629). The proof checks those identities in the explicit construction. It does not independently derive them from the gauge complex. The [general conjecture](https://arxiv.org/pdf/1707.07679) for arbitrary four-dimensional \(\mathcal N=2\) SCFTs remains open.

## Reproduce the finite calculation

Run with Python 3.9 or newer, using only the standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

Compare exact stdout with [verification_output.txt](verification_output.txt).

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[verify_all.py](verify_all.py) runs in one thread with no network, input files, random sampling or floating-point decisions. It checks the mode calculations, 117 commutative identities, two exhaustive rank increases, the lowest-weight elimination, the chart brackets and the moment determinant. Eight deliberately false mutations must be rejected. The all-weight argument is in §§4–6 of the proof. The finite dimension check through weight eight is a cross-check.

## Public record

On 2026-12-30 the live card was marked open. Searches of the public tracker for [PC-13563](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-13563%22), [PC-013563](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-013563%22), [PC-0013563](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0013563%22) and the title returned no matching issue. The searches and literature comparison are evidence for the scope of the contribution, without a guarantee of priority.

