# PC-586 · Local limits of free neutral Coulomb minimizers

**Partial Result · Expert review requested**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

For the [exact Hamiltonian in PC-000586](https://openrsi.foundation/openrsi-physics/commons/p/PC-000586/), the proposed result gives an **infinite, locally finite, simple, recurrent nuclear configuration as a local subsequential limit of exact minimizers**, for every fixed positive integer $Z$. The origin can be chosen at a nucleus. No external container or prescribed lattice is used.

Recurrence means that any bounded pattern around the origin returns arbitrarily far away to arbitrarily high accuracy, in the same orientation. The translations can depend on both the observation window and the error tolerance. **The existence of a limit with three independent exact periods remains open.** Even positive spatial density and a single exact nonzero period are unresolved by this work.

## Quantitative claims

Let $E_K$ be the optimized free neutral energy of $K$ nuclei, $e=\inf_K E_K/K$, and $M_i(R)$ the number of nuclei within distance $R$ of nucleus $i$, including itself.

* The finite-system excess obeys $0<E_K-Ke\le C_Z K^{2/3}$.
* For a uniform choice of $i$ in any exact minimizer, for $R_0(Z)\le R\le c_Z K^{1/3}$,
  $$
  \Pr(M_i(R)\le m)\le C_Z m\left(\frac{\log\log R}{\log R}\right)^{1/4}.
  $$
  The same bound applies if the configuration's energy per nucleus is at most $e+1/R$ and $R\ge R_0(Z)$.
* For any sequence with energy per nucleus tending to $e$, the laws obtained by centering at a uniform nucleus are tight. Every limiting law gives probability one to infinite recurrent configurations. Their counts eventually exceed $(\log R)^b$ for each $0<b<1/4$. Exceptional choices of centers are allowed.

The central estimate in [proof.md](proof.md), equation (11), controls both the energy excess of localized integer subsystems and their integrated squared net charge. Global neutrality alone would allow many small charged groups to be balanced by a few large ones. The second moment controls that possibility. A separate argument rounds a neutral mixture to exact integer counts. The constants in the spatial estimate are large and intended only for asymptotics.

## Guide for review

| Location in proof.md | What to check |
|---|---|
| §§2–3 | Stability, separating slope, ball mixture, positive Fourier remainder and charge diagonal. Equation (12a) gives a fixed-radius version with unit-scale smoothing. |
| §4 | Truncation by nuclear count and charge, opposite-sign matching, rounding and recursion. |
| §§5–7 | Energy gaps from adding electrons in shells, localization in bounded balls, correlated neutral trials, and loss estimates when the nuclear diameter is unbounded. |
| §§8–9 | Sign balance, probability of small counts, tightness, exclusion of coincident points, and recurrence by reversing ordered pairs. |

The shortest check of the qualitative local result uses §§2–3, the end of §8 and §9, invoking the classical [strict finite neutral binding result](https://doi.org/10.5802/crphys.249) in §2.2 of that survey. The longer quantitative proof gives its own binding argument. Both use the pointwise electrostatic inequality in [Theorem 1, equation (2)](https://arxiv.org/pdf/0806.1709) and standard analysis. The kinetic estimate is included. The proof identifies the external inputs and gives all conventions.

## Reproducibility

Run in this directory with Python 3.9 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[verify_all.py](verify_all.py) uses integer and rational arithmetic, Python's standard library and a single thread. It has no data inputs, network operations, subprocesses, or randomized tests. [verification_output.txt](verification_output.txt) is its complete stdout. The second command should produce no output and exit successfully.

Eight groups check overlap and mollifier identities, scalar Fourier bounds, thinning moments, integer rounding, shell and truncation estimates, dipole trial coefficients, gap recursions, and ordered-pair reversal. Finite enumerations include 4,544 weighted subsets, 6,558 neutral pieces and 4,608 ordered pairs. All 14 negative controls must fail at their designated predicate. For instance, dropping the diagonal correction, reversing the mixed derivative sign or using an insufficient localization constant is detected. The tests check exact arithmetic and selected implications given the analytic inequalities. They cannot certify the operator arguments, all configurations, limiting steps, or novelty. The mathematical proof requires expert assessment.

## Scope of the public check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-000586/) matched the supplied statement and showed open status. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-586, PC-000586, PC-0000586 and “movable nuclei” identified no competing solution for this problem. The two short-identifier hits, [#586](https://github.com/OpenRSI-Foundation/physics-commons/issues/586) and [#11970](https://github.com/OpenRSI-Foundation/physics-commons/issues/11970), concern PC-6671.

The [expanding-domain result, §2.3](https://arxiv.org/pdf/0806.1709), the [crystallization survey, §3.3](https://arxiv.org/pdf/1504.01153) and classical [neutral molecular attraction](https://collaborate.princeton.edu/en/publications/universal-nature-of-van-der-waals-forces-for-coulomb-systems/) give context. The proposed contributions concern the quantitative free fixed-composition energy bound and the spatial conclusions for actual optimizing configurations. I found no matching result in the public material checked. This search does not establish priority. No submission or comment was posted.
