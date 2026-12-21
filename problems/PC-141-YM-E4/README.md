# Track E · PC-141 · YM-E4

**Partial result for expert review.** [YM-E4](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E4/) asks for the static force and a strictly positive limiting force at large separation in a four-dimensional SU(3) Wilson scaling state. This package gives an exact lattice comparison, a conditional extraction theorem, and a counterexample to a weaker criterion. It leaves the physical scaling inputs open.

## Main results

* On odd and even periodic Wilson tori the relevant rectangle expectations are strictly positive. For the elementary Creutz ratio divided by the mesh area, a calculation on 16 larger-scale rectangles has error at most $300Mh^2$, where $h$ is the larger step. Section 3 bounds $M$ with collinear loop values. This avoids an assumed convergence rate faster than $a^2$ for individual log loops.
* Convergence of normalized rectangles on dense sets implies convergence of the elementary mixed quotient. A time-doubling ratio then suffices to identify the static force with the derivative of the potential. Under these conditions a positive renormalized area rate along one unbounded sequence of squares gives a positive limiting force.
* An explicit symmetric function of rectangle sizes has positive spectra in both directions, strictly positive finite-time force, an area bound, and exactly linear static potential. Its mixed force at separation one tends along two time subsequences to **300** and **$300+1/81$**. This shows why a linear potential alone does not justify differentiating the time limit. The example is an abstract rectangle function. No realization by a gauge field is claimed.

The [proof](proof.md) states the three outstanding assumptions A–C at the beginning. None has been established here along a physical SU(3) trajectory. Section 5.3 gives a pointwise alternative under a weaker overlap condition. Section 6 is independent of the conditional theorem.

## Reproduce

Use Python 3.9 or newer from this directory. [verify_all.py](verify_all.py) is standalone and uses only standard-library integer and rational arithmetic. It needs no network access.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp - verification_output.txt
```

Both commands below must fail with exit code 1.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

The [recorded run](verification_output.txt) checks a finite transfer model, affine cancellation, interpolation constants, 320 tensor cubics, 125 moment identities, doubling and rescaling, and 12 negative controls. For the example, it encloses the force at eight finite times using rational bounds on the exponential and the full omitted dyadic tail. The script cannot verify the continuum hypotheses or the analytic proof. The [work log](log.md) records how the argument developed.

## Scope and sources

The 21 December 2026 public issue search found a [challenge mentioning E4](https://github.com/OpenRSI-Foundation/physics-commons/issues/4220) and no competing solution. See the [catalogue](https://doi.org/10.5281/zenodo.25305117), [roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json), [Creutz](https://doi.org/10.1103/PhysRevLett.45.313), [Bachas](https://doi.org/10.1103/PhysRevD.33.2723), [Borgs and Seiler](https://doi.org/10.1007/BF01208780) and section 7 for full attribution.

Codex (GPT-6) prepared this package in the continuing native session. No posting or independent review was performed here.

STATUS: PARTIAL
