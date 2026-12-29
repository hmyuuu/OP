# PC-14874 · Relative cell mass for wide two-dimensional real bands

**Partial Result** for [Physics Commons PC-014874](https://openrsi.foundation/openrsi-physics/commons/p/PC-014874/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For every fixed $\epsilon>0$, assume $L^{4/5+\epsilon}\le W=o(L)$. Keep the card's real symmetric matrix, periodic Manhattan support, row-normalized comparable variances and uniformly subgaussian standardized entries. For a deterministic rank bounded away from the spectral edges in relative rank, the requested ratio converges to one in probability.

More precisely, in any compact bulk energy interval the maximum relative mass error over **all** bandwidth-sized lattice squares and **all** unit eigenvectors is stochastically dominated by $L^{4/5}/W$. This permits any fixed positive power loss in $N=L^2$ with failure probability smaller than any prescribed inverse power of $N$. The rank conclusion follows by convergence of the empirical spectrum. The proof accommodates repeated eigenvalues, discrete laws, nonzero third moments and spatially varying variances.

The stronger estimate in [proof.md, Eq. (2)](proof.md) controls a centered diagonal test between two spectral windows of half-width $N^{-3/5}$, in unnormalized Hilbert–Schmidt norm. Its consequence in §8 is a bulk entrywise local law down to $N^{-1+\tau}$ for any fixed small $\tau>0$ and complete eigenvector delocalization. The proof uses the window estimate again to control variance-weighted columns of the resolvent.

**Open range.** The argument needs a fixed power separation above $L^{4/5}$. In particular it leaves the regime just above $\sqrt{\log L}$ unresolved. Equation (26) displays where the improvement ceases to be guaranteed.

## What to review

- Sections 2–3 give the deterministic spatial inverse estimates and the initial Schur complement bound. The only concentration theorem used beyond linear subgaussian tails is the [Hanson–Wright inequality](https://arxiv.org/abs/1306.2872).
- Sections 4–6 feed compression bounds for deterministic diagonal tests into a variance-weighted one-resolvent average. The parameter $J$ in (11) controls the cost of measuring each local spectral subspace against a variance row.
- Section 7 closes the two-resolvent moment equation. The real transpose term uses two weighted square sums. The third-moment term uses the two possible types of index pattern in (25).
- Section 8 proves the smaller-height consequence. Section 9 compares the assumptions and conclusions with earlier results. The cited band-matrix theorems are background only.

## Reproduce the finite checks

Run with standard-library Python 3 from the directory containing the files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) uses integer and rational arithmetic, including ordered pairs of rationals for complex numbers. It runs on one thread without network access, random sampling or input files. The exact stdout is in [verification_output.txt](verification_output.txt). An unexpected failure or an accepted negative control causes a nonzero exit.

The checks cover the following parts of the argument.

1. A rational, spatially varying variance profile on a $3\times3$ torus tests row normalization and overlap. A deterministic symmetric matrix with this support tests Ward's identity, the minor identity, signed positivity, the one- and two-resolvent cancellations and derivatives. The small matrix serves as an algebraic test case.
2. Enumeration of all second-cut orientations and the first three orders of trace differentiation checks the chain types used in (14) and (25). A skew two-point law tests the Taylor coefficients and remainder bounds on monomials through degree ten.
3. The powers of $r$ in the estimates are piecewise affine in $k=\log_r K$ and $x=\log_r\Lambda$. The verifier intersects the boundary and break lines exactly and tests every resulting vertex. The height check uses both endpoints of the interval for $\log_r(Ny)$. These finite comparisons certify the listed power inequalities on their full domains, up to constant and logarithmic factors.
4. Nine deliberately corrupted variants must be rejected for their specified reasons. The output marks each expected failure with `REJECT`.

The checks do not establish the probabilistic estimates or the limit theorem independently. Those steps require expert review of the written proof.

## Public status check

On 30 December 2026 (Taipei time) the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014874/) was marked open, with expert review and a last-checked date of 6 December 2026. Searches of public issues and pull requests in [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no match for [PC-14874](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14874%22), [PC-014874](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014874%22), [PC-0014874](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0014874%22) or the title phrase “bulk eigenvector mass”. This records a search of the public index at that time. It cannot establish priority.

