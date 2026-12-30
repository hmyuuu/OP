# PC-4306 · Equilibrium geometries of neutral Hartree–Fock molecules

**Proposed Full Solution to both requests on the [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004306/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main claim

Every neutral diatomic molecule with equal positive integer nuclear charges has a finite equilibrium in the unrestricted spin-orbital model. **This includes four electrons and two helium nuclei.** Write $A_Z(n)$ for the atomic infimum and $B_Z(R)$ for the total dimer infimum at distance $R$. The [proof](proof.md) gives, for some $c,\kappa>0$ and all sufficiently large $R$,

$$
 B_Z(R)\le 2A_Z(Z)-c\,R^{4/\kappa-1}e^{-2\kappa R}\log R.
$$

For helium it also proves that the limit at infinity is exactly $2A_2(2)$. The gap of $89/256$ hartree in the verifier concerns the **other dissociation channels** relative to this threshold. It is not a well-depth estimate.

The key comparison uses one determinant formed from rotated minimizing fragments. The Coulomb energy of a long, thin overlap region gives a logarithmic enhancement of exchange. The isolated Fock equations cancel the leading orthogonalization cost. The remaining error is small enough to prove strict binding. This effect can be exponentially small. No numerical crossover, equilibrium distance, force sign, or experimentally observable binding energy is claimed for helium.

## Scope and review guide

| Question | Where to check in proof.md |
| --- | --- |
| Why do unrestricted atoms and fixed neutral configurations have minimizers? | §2 handles compactness and integer electron counts. |
| What ensures a nonzero tail without atomic symmetry or uniqueness? | §3 proves the weighted estimate (6), the bounds up to the true decay rate, and the contradiction if all coefficients vanish. |
| Why does making a determinant preserve the logarithmic gain? | §§4–6 give the Gram matrix cancellation, the signed electrostatic average and the Coulomb test function. |
| Can the mechanism be checked with explicit constants? | §6.1 gives a separate parallel-spin hydrogen inequality at $R\ge 2^{20}$ bohr. |
| Are ionization or nuclear escape loopholes left for the dimers? | §7 compares all dissociation channels and proves attainment. |
| What about other charge lists? | §8 restricts equality partitions. §9 gives a countably quantified charge-only criterion for attainment and finite certificates for strict binding. |
| Which prior results enter? | §§2, 7, 9 and 10 give the inputs and source links. |

The two stated targets are a binding class and the helium case. A **terminating classification of all charge lists remains open** in this work. In particular the argument does not give a universal sign for distinct atoms with disjoint decay rates and vanishing permanent multipoles. The general criterion (18) has an unbounded universal quantifier. It distinguishes attainment from strict binding even at equality with a threshold.

## Reproduction

From the directory containing these four files, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The second command is silent on a byte match. [verify_all.py](verify_all.py) uses only integers and rational arithmetic, Python's standard library, one thread, no network and no input files. [verification_output.txt](verification_output.txt) contains its stdout. Twelve deliberate mutations must fail at the designated checks. An unexpected exception, a surviving mutation or a failure at the wrong check stops the run.

The verifier checks algebraic identities, bounds and the explicit hydrogen comparison. It checks the truncation constants for §9 without running a general quantifier-elimination procedure. The infinite-dimensional estimates and the resulting theorem require expert review. No unrestricted atomic calculation is taken as numerical input.

## Public record check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004306/) was marked open for expert review. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-4306`, `PC-004306` and `PC-0004306` found no competing submission for this card. The three hits for the short spelling concerned other cards. This is a search snapshot, not a priority guarantee. Nothing was posted.
