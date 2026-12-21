# Fifth block · Certified bounds for the 3D Ising critical coupling

**Selected problem** — [Physics Commons 3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/), Track 2, “Narrower certified βc interval”. This row is open and unnumbered on the collection page. No competing live solution to the row appeared in the issue searches on 2026-12-21.

## Result for review

For unit nearest-neighbor coupling on the simple cubic lattice, with each edge counted once and zero external field, the proposed bounds are

$$
 0.2165536879706 < \beta_c < 0.2293910291335 .
$$

The exact statement uses $154204179/10^8 < e^{2\beta_c}\le3775/2386-12/10^{10}$. Relative to the rational endpoints of [Qiu, Theorem 1.1](https://arxiv.org/abs/2611.31872v1), the width in $\beta$ falls by more than 1%. The lower endpoint accounts for nearly all of the gain. This is a rigorous-bound argument with no numerical prediction or comparison to simulation. No Monte Carlo, bootstrap or fitted inputs are used.

**Scope of certification.** The argument takes several results from Qiu's preprint and [archived certificates](https://doi.org/10.5281/zenodo.24487984) as lemmas. The standalone verifier checks the new work with integers and rational numbers. Its dependencies include Qiu's 16-step walk estimate, spectral and shell rows, and original field caps. It does not independently reproduce the 12,994,574-state transfer certificate or all 3,670,016 original high-cap comparisons. These dependencies are listed in §1 of the proof. Independent review of those inputs and of this extension remains important. No official adjudication is claimed.

## What changed

* On the disordered side a 100-site graph with 202 edges refines the shortest-path cost. A four-column transfer, one-sided quadrature and a two-direction path counting bound give an explicit convergent majorant.
* On the ordered side nine nearby spins give improved odds for a corner-source flip. A 14-class inequality and conditional energy variance control the displacement from Qiu's fixed point.

## Files

| File | Contents |
| --- | --- |
| [proof.md](proof.md) | Model, assumptions, proof, error bounds, numerical comparison and references |
| [verify_all.py](verify_all.py) | Offline Python verifier and exact certificate data |
| [verification_output.txt](verification_output.txt) | Standard output from the verifier |
| [log.md](log.md) | Selection, exploration, checks and limitations |
| [README.md](README.md) | Results and reproduction instructions |

## Replay

Use Python 3.10 or later from this directory. The recorded run used Python 3.14.7. The verifier uses the standard library, reads no input files and requires no network. On this machine one replay took about a minute.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp - verification_output.txt
~~~

Expect exit 0 and five lines marked EXPECTED REJECTION on the first run. The second run should compare silently. Both commands below are refusal tests and must exit 1 before any enumeration.

~~~sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
~~~

The program verifies 123 symmetry classes covering all 1,024 occupation patterns. It separately recomputes the zero interpolation point, checks all 7,316 local charge inequalities, sums over 512 exterior words, checks the source classes, and bounds the conversion to decimal endpoints. The five negative controls deliberately violate the path budget, the local charge allocation, the convergence criterion, the class bound and the continuation allowance.

All work remained local to this workspace. The native session is retained. Nothing was posted.
