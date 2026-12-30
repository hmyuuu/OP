# PC-582 · Atomic energy convexity at high nuclear charge

**Partial Result**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000582/) · [Proof](proof.md) · [Exact verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

For the exact spin-½ point-nucleus Coulomb atom, let $M_n=n(n+1)(2n+1)/3$ be the number of electrons through principal shell $n$. Define $\delta_n=(1/n^2-1/(n+1)^2)/2$ and $D_J=E_Z(J-1)+E_Z(J+1)-2E_Z(J)$.

| Electron count $J$ | Range | Proved lower bound for $D_J$ |
|---|---|---|
| $M_n$ | $n\ge1,\ Z\ge400n^4$ | $Z^2\delta_n/2$ |
| $M_{n-1}+1$ or $M_n-1$ | $n\ge2,\ Z\ge10^6 n^5$ | $Z/(4n^2)$ |
| $M_{n-1}+2$ or $M_n-2$ | $n\ge2,\ Z\ge10^6 n^5$ | $Z/(50n^2)$ |

At a closure the proof gives more. There is an explicit open interval of chemical potentials, of width at least $Z^2\delta_n/2$, on which the filled count uniquely minimizes the energy minus chemical potential times particle number over **all** counts. The proof also bounds the gap above the simple exact ground level.

**Open boundary.** These are sufficient high-charge conditions. The argument gives no general sign throughout shell interiors or below these thresholds. It leaves neutral lithium and the universal conjecture open. No counterexample or Lean verdict is claimed.

## Why this changes the known range

The [related Problem 52 record](https://openrsi.foundation/openrsi-physics/tasks/frontier-atomic-convexity/) already gives eventual convexity at these positions. The proposed progress is uniform in the shell index. The sufficient charge grows as $n^4$ at closures, compared with $n^7$ in [#379](https://github.com/OpenRSI-Foundation/physics-commons/issues/379), and as $n^5$ at the four edge positions, compared with $n^{15}$ in the general bounds of [#390](https://github.com/OpenRSI-Foundation/physics-commons/issues/390) and [#789](https://github.com/OpenRSI-Foundation/physics-commons/issues/789). [#1041](https://github.com/OpenRSI-Foundation/physics-commons/issues/1041) treats all counts through 182 at large charge. The new estimates complement sharper results for particular small counts.

For example, at 5,740 electrons the new closure bound starts at charge 64,000,000. The earlier general closure formula starts at 1,014,343,025. Section 1 of the proof gives the four nearby shell-edge comparisons.

The argument takes a self-consistent filled determinant as the reference for an exact particle-hole expansion. It bounds the residual on the entire complementary space, including the continuum. Near an edge it separates a common second-order energy shift from a one-body correction shared by all four occupations. Only the former drops out directly. Keeping the latter inside the shell minimization is important for the power of $n$.

## Reproduction

Use Python 3.10 or later from the directory containing these files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The single-threaded program uses Python's standard library, integers and exact rational arithmetic. It has no network access or input files. The second command is silent on an exact match. The output records the following checks.

* Scalar constants, including the comparison at $n=20$ and the uniform reduction error in (17).
* Polynomial identities for arbitrary shell and angular momentum in the hydrogenic radial recurrence.
* Formal normal ordering with both contraction terms and all quartic signs, followed by independent occupation-basis tests of the polarized two-form identity and the energy-weighted decomposition on both sides of a shell.
* Twelve deliberately failing mutations. Each must fail for its expected reason, including a changed exchange sign, a doubled four-creation coefficient, a missing pair remainder, and overstrong charge or curvature claims.

**Verification limit.** The computer checks algebra and arithmetic. The analytic estimates, operator domains, compactness, and spectral arguments in [proof.md](proof.md) require mathematical review. The finite occupation tests are cross-checks of identities proved in the text.

## Public prior-work check

On 2026-12-30 the live card showed open status. Public issue searches in [the tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) used [PC-582](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-582%22), [PC-000582](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-000582%22), [PC-0000582](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0000582%22), and topic and Problem 52 searches. The relevant results found are compared above. The search supports a claim of progress relative to those explicit bounds. It cannot certify worldwide priority. No materials were posted.
