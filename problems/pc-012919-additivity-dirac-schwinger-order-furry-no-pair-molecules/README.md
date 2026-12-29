# PC-12919 · Additivity through Dirac–Schwinger order for optimized Furry no-pair molecules

**Proposed Full Solution · Yes · Expert review pending**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Write $Z=\sum_j Z_j$. For fixed $K$, fixed $0<Z/c<1$ and $Z_j/Z\to z_j>0$, the argument in [proof.md](proof.md) gives

$$
\inf_R E_R=\sum_{j=1}^K E_j(Z_j,c)+o(Z^{5/3}).
$$

Each energy uses the positive spectral projection of its own bare nuclear Dirac operator. The molecular energy includes nuclear repulsion. The same argument gives $d Z^{5/21}\to\infty$ for the minimum nuclear distance of any configuration sequence within $o(Z^{5/3})$ of the infimum.

## How the comparison works

The atomic reference is the minimum of the reduced Hartree–Fock functional minus the exchange evaluated at its minimizer. Sections 2–5 show that the many-electron errors relative to this comparison have the required precision. The key is that leading-order occupation of the same phase regions fixes exchange to within $o(Z^{5/3})$.

Section 6 derives the Sommerfeld profile of the quantum atomic fields on the intermediate scales needed for optimization. Section 7 uses the largest shifted atomic field at each point as a molecular test potential. Near a nucleus the corresponding atomic problem is retained exactly. In the exterior the sum of atomic pressures exceeds the pressure of the maximum wherever two tails overlap. At distance $s$ this gain scales as $s^{-7}$, explaining the threshold $s=Z^{-5/21}$.

The proof compares the two energies directly. It leaves the individual atomic third-order coefficient undetermined.

## Reproduce the finite checks

Run from the directory containing the files with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses a single thread, no network, and exact integer, rational and polynomial arithmetic. Its complete expected stdout is in [verification_output.txt](verification_output.txt). It exits unsuccessfully if a positive test fails, a mutation survives, or a mutation fails for the wrong reason.

| Checks | Location in proof |
| --- | --- |
| Endpoint powers, coarse and improved leakage, spectral signs | §§2, 4 |
| Coulomb field subtraction, trace multiplier and pressure allocation | §§3, 7 |
| Spin factor, pressure derivative and kinetic normalization | §§4–5 |
| Radial equation, enclosed charge, energy identity and growth exponents | §6 |
| Midpoint geometry, pressure gain and an explicit cutoff bound for every $K$ | §7 |

The twelve negative controls change exponents, coefficients, signs and geometric parameters. These tests certify finite parts of the derivation. The operator inequalities, compactness arguments and limiting comparisons in the paper require mathematical review.

## Public status check

On 2026-12-30 (Taipei), the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012919/) was open. Searches across public issue titles, bodies and comments in [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no matching submission under [PC-12919](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-12919%22+in%3Atitle%2Cbody%2Ccomments), [PC-012919](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-012919%22+in%3Atitle%2Cbody%2Ccomments) or [PC-0012919](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0012919%22+in%3Atitle%2Cbody%2Ccomments). A [Furry keyword check](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=Furry+in%3Atitle%2Cbody%2Ccomments) found related cards, with no competing result identified for this question. These searches are a snapshot of the public index.

