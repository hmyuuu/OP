# PC-595 · Planck-subtracted thermodynamic free energy of matter coupled to photons

**Proposed Full Solution by counterexample to the public statement**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

The [live PC-595 statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-000595/) bounds the radial cutoff between zero and one and specifies its support. These conditions allow a Borel indicator that agrees almost everywhere with the sharp ball of radius 200, equals one everywhere on the unit ball, and gives **different limits of the interacting, Planck-subtracted log trace** along two sequences of photon boxes.

For one electron and one spinless nucleus, take $Z=M=\beta=1$, $\alpha=10^{-4}$ and $\rho_{\rm nuc}=400^3$. Write $R$ for the coupled trace divided by the free photon trace and $E_*=6\pi^2\,400^2$. Sections 5–6 of [proof.md](proof.md) give the following strict bounds.

| Photon side length | Limiting value of $\log R+E_*$ |
| --- | --- |
| $2^j$ | Greater than $1291171/43200$ |
| $3^j$ | Less than $217363/20000$ |

The gap exceeds **19**. This single example refutes the asserted inner limit. The same fixed cutoff gives an interval of distinct subsequential limits for every positive particle count, both nuclear statistics and every positive coupling in the stated regime at $\Lambda=200$. Thus the requested iterated limit is undefined for this example.

The distinction is point sampling. Equation (9) modifies the sharp cutoff only on countably many spheres. The photon sum evaluates the function at each lattice momentum. The reduced denominator of $(|k|/(2\pi))^2$ identifies prime-power box lengths up to exceptional spheres of vanishing total cell volume. The proof shows that these changes survive the subtraction of the full photon free energy.

## Reading guide

- **Shortest disproof.** Read the field normalization in §2.1, the sampling rule in §5 and the bounds in §6. Section 6.3 gives a direct scalar trace argument for separation without a continuum convergence theorem.
- **All particle counts.** Sections 7–8 vary an inner ball and an outer shell in momentum space. The shell response retains a nonzero nuclear contribution at fixed Coulomb strength. This removes any need to exclude special positive couplings.
- **Regular cutoffs.** Sections 2–4 prove the ordinary inner limit at fixed particle count for Riemann integrable cutoffs, with an $O_K(L^{-1/2})$ log-trace error for sharp balls at fixed parameters. The [linked survey problem](https://github.com/MColbrook/AIM/blob/main/problems/1037-the-thermodynamic-limit-for-neutral-matter-coupled-to-the-quantized-electromagnetic-field.md) fixes a sharp ball. **The outer matter limit for that sharper formulation remains open in this work.** The estimates here have no uniformity in particle count.

## Verification

Run in this directory with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) uses exact integers and fractions, the standard library, one thread, no network and no input files. [verification_output.txt](verification_output.txt) is its captured stdout. A successful comparison is silent. The checks cover the rational gap, prime-power sampling examples, the transverse and curl matrices, spin permutation traces through four electrons, displacement energy, ball scaling, frequency estimates and the nuclear coefficient. All 15 deliberately incorrect variants must fail at their designated test. The checks exercise finite calculations. The analytic limits, kernel representation and operator inequalities require review of the written proof.

## Public-source audit

Checked on 2026-12-30. The live card showed open status and matched the supplied cutoff wording. The [posing paper, §2](https://arxiv.org/pdf/math-ph/0408001) supplies the normalization and explicitly leaves existence of the limits unresolved. The proof states its use of the [scalar magnetic bridge kernel theorem](https://arxiv.org/pdf/math-ph/9808004) and the [oscillator loop construction](https://arxiv.org/pdf/math-ph/0609045).

Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments for `PC-595`, `PC-000595` and `PC-0000595` found no competing solution in the returned matches. [Issue 1453](https://github.com/OpenRSI-Foundation/physics-commons/issues/1453) mentions PC-595 in a challenge about formal test functions. This proof uses the actual physical traces. The [task file index](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000595/tests/verifier) was visible, but requests for the statement and Lean source returned HTTP 401. No Lean equivalence or checker acceptance is claimed. The search is bounded and does not establish priority. No submission was posted.
