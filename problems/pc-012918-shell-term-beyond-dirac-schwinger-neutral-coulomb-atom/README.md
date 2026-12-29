# PC-12918 · The shell term beyond Dirac–Schwinger

**Proposed Full Solution** · prepared for local mathematical review

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons PC-12918](https://openrsi.foundation/openrsi-physics/commons/p/PC-012918/) asks whether the leading oscillatory correction to the neutral spinless Coulomb atom is fixed by radial actions in the Thomas–Fermi potential. The proposed answer is **yes**. In the convention with kinetic energy \(-\Delta\), the claim is

\[
 E(Z)=E_{\rm TF}(1) Z^{7/3}+\tfrac18 Z^2-C_{\rm DS}Z^{5/3}
 +\sum_{\ell\ge1,\ U_\ell>0\ {\rm somewhere}}
 \frac{2\ell+1}{b_\ell}
 \left(\operatorname{dist}(a_\ell,\mathbb Z)^2-\frac1{12}\right)
 +o(Z^{3/2}).
\]

Here \(C_{\rm DS}\) is the established spinless Dirac–Schwinger coefficient in these units. The radial integrals \(a_\ell,b_\ell\) use the literal centrifugal term \(\ell(\ell+1)\) in the question. The limit is over **all integer charges**. There is no averaging in \(Z\).

## What to review

[proof.md](proof.md) gives the argument. In units \(h=Z^{-1/3}\) and normalized total energy \(h^7 E\), each error must be \(o(h^{5/2})\).

| Sections | Role in the proof |
| --- | --- |
| 2–4 | Derive a uniform radial counting rule and test-function estimates for normalized radial states. Include the shrinking circular well and the limit of small angular momentum. |
| 5–6 | Compare the smooth, deeply bound trace with shifted hydrogen. Integrate the shallow counting staircase and retain its upper endpoint with the coefficient in the question. |
| 7 | Control the charge of the **actual** negative spectral projector by annulus-dependent smoothing and a weighted angular discrepancy estimate. Obtain a trial contraction whose trace is below the neutral particle number. |
| 8–9 | Evaluate exchange and bound the interacting energy from both sides at the same fixed screened field. |
| 10 | Specify external results, prior work and the parts requiring the closest independent review. |

The submission claims the full asymptotic subject to the standard and cited results in §10. It has no independent expert validation. Decisive review points are the uniform phase and mass errors in (10)–(12), the use of short-time calculus at a moving transition in (17), and the error summations leading to (20) and (22). In particular the previously known estimate on a modeled oscillatory density alone would not justify the trial state.

## Reproduction

Run from this directory with Python 3. No packages or data files are needed.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) is a deterministic, single-threaded program using only integers and rational arithmetic. [verification_output.txt](verification_output.txt) contains its exact stdout. For a byte comparison use

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The tests minimize affine exponents on the scale intervals, integrate the shifted staircase, compare angular formulas with exactly solvable spectra, check the Airy and quadratic coordinate equations on polynomial bases, and exercise the variance identities on exterior powers. Each of 14 deliberate mutations must fail at its designated check. The smallest displayed exponent margin is \(1/100\) in the weighted charge bounds. The program does **not** verify the infinite-dimensional estimates, rerun the external TF curvature calculation, or constitute a formal proof.

## Public status and context

On 2026-12-30 (Taipei), the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012918/) showed open status. Searches in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-12918, PC-012918, PC-0012918 and the title phrase “shell term beyond” returned no matching issue. These searches cannot establish priority. A related [draft for another problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/10261) shares a spectral band idea discussed in §10. No issues, comments, pull requests or other material were posted.

