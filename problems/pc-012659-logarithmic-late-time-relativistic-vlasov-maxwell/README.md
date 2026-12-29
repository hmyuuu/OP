# PC-12659 · Full Solution

**Logarithmic late-time expansions for relativistic Vlasov–Maxwell without charge cancellation**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For both smooth small-data classes on the [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012659/), the answer is **yes**. No cancellation of limiting moments is assumed. At order $k$ the powers of $\log t$ run from zero through at most $k$. After truncation at order $K$, the uniform errors are

| Observables | Domain | Error |
| --- | --- | --- |
| $\rho,j$ | All space | $O(t^{-4-K}\log^{K+1}t)$ |
| $E,B$ | Each fixed interior cone | $O(t^{-3-K}\log^{K+1}t)$ |

The proof uses the neutral smallness assumptions of the cited Theorem 1.1 in case (a). In case (b), smallness through two derivatives of the particle data and compact transverse fields suffices for smooth data. Higher norms enter the error constants.

The first charge logarithm has coefficient $\rho_{1,1}=\nabla_z\cdot(W\mathcal E)$ in units $c=1$, where $\mathcal E$ is the leading electric profile and $W$ is the nonnegative weighted sum of limiting species densities in Section 7. This coefficient vanishes exactly when the leading charge cancels on every ray. Section 7 gives a globally neutral example with zero initial fields and a nonzero first logarithm.

## Reading the proof

[proof.md](proof.md) contains the theorem and proof. Sections 2–4 establish global estimates and recover a derivative lost in projecting the flow onto position. Sections 5–6 give the strong remainder estimate for this projection, the retarded field recursion and the trajectory recursion. Section 7 computes the first corrections and all highest charge logarithms. Section 8 gives the literature context, including [Remark 1.4 of the posing paper](https://arxiv.org/html/2609.29013v1).

## Reproduction

Run the following command with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) runs offline in a single thread using exact rational polynomials and rational interval bounds. It needs no input files. Compare standard output with [verification_output.txt](verification_output.txt).

The seven groups check cone transfer and field kernels, velocity geometry, derivative and scaling powers, a Gronwall integral enclosure and the retarded time cutoff, polynomial integration through order 12, the first charge and current coefficients, and the top logarithms against a separate inverse-map calculation through order 7. Eleven deliberately incorrect variants must fail their designated checks. An unexpected failure or an undetected mutation stops the run with a nonzero exit code.

These computations audit finite identities and estimates. The general existence, regularity and all-order remainder arguments are in the written proof and require mathematical review.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012659/) displayed **open**. Searches across the public Physics Commons issue tracker found no competing submission under [PC-12659](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-12659%22), [PC-012659](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-012659%22) or [PC-0012659](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0012659%22). The title phrase and the posing preprint identifier also returned no matches. This is a dated search result. The proposed solution has no implied external endorsement.
