# Generic global Arnold diffusion with a nonintegral phase shift

**Full Solution claim · Physics Commons PC-011938 (PC-11938) · Expert review requested**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

The proposed answer is **yes**. For each prescribed analytic background perturbation, an open dense set of analytic configuration and time potentials gives an orbit crossing the entire specified action interval for every sufficiently small positive perturbation size. The proof allows either sign of twist and both rational and irrational phase shifts.

[Read the proof](proof.md) or [view the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011938/).

## Main argument

A fixed phase shift moves an incoming point to a different angle of the same invariant graph. Its change in graph height can dominate the small scattering kick. The proof tracks this height difference along the inner flow. Failure of a local crossing forces a sign constraint that survives in the limit.

| Limiting frequency | Consequence of the sign constraint | Contradiction |
| --- | --- | --- |
| Irrational | A continuous primitive is constant on a transverse arc | Four visits require seven independent conditions on six variables |
| Rational, shift within each closed orbit | Telescoping determines the graph correction locally | A nondegenerate extremum forces both signs |
| Rational, shift between closed orbits | The graph stays on the same side of the resonant action at two translated labels near an equal-energy pair | The projected energy difference changes sign |

Sections 2–4 derive the local scattering formula and prove a crossing criterion for true trajectories. Sections 5–10 give the genericity argument and all limiting cases. Section 11 gives a separate, explicit trigonometric example with a quarter-turn shift and drift across the interval from −1/2 to 1/2.

The domain argument uses the closure of the product homoclinic manifold, including the limit in which only one pendulum makes an excursion, and the analytic extension specified on the card. The proof gives no effective time bound. It builds on the [uncoupled diffusion theorem](https://doi.org/10.1007/s00220-025-05342-1) and the [invariant-annulus graph theorem](https://arxiv.org/abs/2210.11110).

## Reproduction

Run in the directory containing the four files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[The standalone verifier](verify_all.py) uses only Python standard-library integer and rational arithmetic. It reads no inputs and starts no network connections, threads or subprocesses. Its expected stdout is [verification_output.txt](verification_output.txt). To check exact agreement, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A successful comparison is silent. Eight groups check the canonical transformation, a polynomial pulse with distinct endpoints, the graph transport equation, the Fourier reconstruction of the primitive, transversality ranks, orbit averaging, energy signs and the quarter-turn bounds. Eleven negative controls must fail their designated checks. An undetected mutation or an unexpected failure terminates the verifier with an error. The reduced-rate control tests loss of the certified lower bound only.

The general theorem rests on the mathematical proof. The executable verifies finite identities and examples. It cannot certify persistence, recurrence, transversality on all configurations, or compactness arguments.

## Public status and overlap check

Checked on 2026-12-30. The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011938/) showed open and the [public status index](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/status/problem_status.json) listed the problem as free and open. Public issue searches covered [PC-11938](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-11938%22), [PC-011938](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-011938%22), [PC-0011938](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0011938%22) and [Arnold diffusion](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22Arnold+diffusion%22). No competing submission for this card was found. [Issue 11938](https://github.com/OpenRSI-Foundation/physics-commons/issues/11938) concerns PC-4597.
