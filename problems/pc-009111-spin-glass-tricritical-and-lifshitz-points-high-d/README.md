# PC-9111 · A field ceiling for the two proposed spin-glass multicritical points

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For the nearest-neighbor Edwards–Anderson lattice with iid symmetric bonds, the proof bounds where the Lifshitz-type and tricritical points could approach zero temperature. It uses two replicas, a bound on the probability of a connected disagreement cluster, and a count weighted by the internal degrees of its sites.

Write $D=2d$. For a fixed bond law scaled to variance $1/D$ with finite fourth moment, there is a law-dependent constant $C$ such that, for all sufficiently large integer dimensions,

$$
h^2\ge \log D+C,\qquad 0<T\le(\log D+C)^{-1/2}
$$

imply exponentially decaying disorder-averaged absolute connected correlations, finite spin-glass susceptibility and concentration of the equilibrium spin overlap at one continuous value. Thus any zero-temperature accumulation field of either proposed equilibrium ordering boundary obeys $h^2\le\log D+C$. The estimate is one-sided. The proof gives weaker bounds for finite variance alone and separate numerical exclusion regions for Gaussian and fair-sign bonds in dimensions 7, 8 and 9.

[proof.md](proof.md) states the boundary conditions, uses variance-one units for the numerical table, and details the limitations. Whether either point disappears at a finite dimension or persists above eight remains open.

## Verification

Run with Python 3.9 or newer in this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses only the standard library, exact integers and rational intervals. It checks all 102 finite-dimensional degree inequalities, 772 connected labeled graphs through five vertices, 4,096 plaquette configurations, other finite identities and scalar bounds. All ten negative controls must fail at their intended checks. The successful run exits with code zero and reproduces [verification_output.txt](verification_output.txt) byte for byte. The asymptotic estimates and thermodynamic limits require mathematical review.

## Public record

The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009111/) showed open status on 2026-12-30. Searches of the public issue tracker for [PC-9111](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-9111%22) and [PC-009111](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-009111%22) returned no matching issues at the time of checking.
