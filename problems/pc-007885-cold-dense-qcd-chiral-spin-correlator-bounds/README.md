# When agreement of baryon correlators hides chiral-spin breaking

**Partial Result · [PC-7885 (PC-007885)](https://openrsi.foundation/openrsi-physics/commons/p/PC-007885/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main finding

A parity doublet can pass a one-baryon symmetry test exactly and a full two-baryon test to better than one part per million, while two rotated **connected** pair responses have opposite signs. We prove this coexistence over a thermodynamic filling interval in a specified interacting lattice model. The common product of dressed one-baryon propagators masks the interaction in the full response.

The practical consequence is to report both the full and the connected splitting with their respective normalizations. Near agreement of the full signals alone can overstate the symmetry of the interaction.

## What is proved

In the [proof](proof.md), the internal quartet consists of two parities and two isospins, with spin-independent propagation coupled to a fluctuating pion and scalar four-vector. The model has a positive meson measure after integrating out the baryons.

* **Exact correlator test.** For any fixed inversion-symmetric relative momentum and frequency window, the largest SU(4) variation of the specified zero-total-momentum pair response is attained by one of two chiral-spin rotations of the same source. This reduces an optimization over all normalized quartet pair matrices and rotations to three correlator measurements. See Eqs. (2)–(5).
* **Necessary coupling bound.** A positive weighted sum of squared dressed pion and scalar vertices bounds one splitting from below. A fixed-length meson field also gives an exact sum rule for the bare coupling. See Eqs. (6)–(9).
* **Controlled interacting example.** In three spatial dimensions at temperature $1/512$ in lattice units, one-step fugacity $15/16$ to $17/16$ covers filling $0.49$ to $0.51$ per internal state in the infinite spatial volume limit. Take $0<|g|\le 1/4096$, rotor bond strength $0\le\kappa\le 1/8192$, and the low-energy window of Theorem 3. The following bounds hold across the interval.

| Observable | Bound |
|---|---:|
| Largest relative SU(4) splitting of full pair responses at the largest stated coupling | $6.4\times 10^{-8}<\Delta_P<6.6\times 10^{-7}$ |
| Same variation divided by the connected reference response | $1.71<\Delta_P^c\le 2$ |
| Fraction of the unnormalized splitting accounted for by the dressed three-point bound | $>99.97\%$ |
| Mean dressed exchange strength divided by $g^2$ | Between 0.90 and 1.10 |

The full discrepancy scales as $2g^2\rho_z(0)\log(1/T)$ in a joint cold and weak-coupling limit, while the connected discrepancy tends to two. Both connected responses become small in absolute units. The estimate requires $|g|/T\to0$ and $\kappa\to0$ in that limit.

## Scope and status

This addresses the model calculation suggested by the [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007885/) and the decoupling question in [the original proposal, Sec. 6](https://arxiv.org/pdf/2204.05083) and [the review, Sec. 12](https://arxiv.org/pdf/2209.10235). The example assumes a disordered chiral regime, a common nonderivative coupling, a particular band and fixed-length mesons. The small coupling is chosen for analytic control. Neither its magnitude nor the filling is matched to QCD. The physical chiral transition, the fixed-coupling zero-temperature phase and the existence of the proposed QCD density band remain unresolved.

The [comparison to related work](proof.md#position-relative-to-prior-work) distinguishes these claims from established positivity and pairing inequalities. On 2026-12-30 the live card showed open status. Searches of [public Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) in titles, bodies and comments for PC-7885, PC-07885 and PC-007885 returned no matches. This search cannot establish priority. No result was posted.

## Reproduction

Run from the directory containing these four files with Python 3.9 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) is standalone, offline and single-threaded. It uses integers and rational arithmetic, including outward decimal rounding. It checks the Clifford and rotation algebra, integrates a two-slice interacting system by exact polynomial quadrature, tests both saturation and strictness of the dressed bound, and verifies the numerical inequalities in the thermodynamic example. It rejects ten deliberate mutations, including the wrong temporal boundary condition, contraction and vertex normalization. A surviving mutation or a failure for an unintended reason fails the run.

[verification_output.txt](verification_output.txt) is the exact standard output. To compare without writing another file, use a shell with pipeline failure detection.

~~~sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The verifier checks finite statements. The geometric estimates, existence of the thermodynamic limits, physical interpretation and novelty require expert review. The [proof](proof.md) gives the analytic arguments and lists external mathematical inputs.

