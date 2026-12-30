# PC-4741 · Two clocks for a pair of Born–Infeld charges

**Partial Result** for [Physics Commons PC-004741](https://openrsi.foundation/openrsi-physics/commons/p/PC-004741/). Proposed mathematical result, pending expert review.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

[The proof](proof.md) constructs two local evolutions of the synchronized Hamilton–Jacobi and nonlinear Maxwell–Born–Infeld equations from **the same complete data on the same plane**. On horizontal planes both charges stay at rest. A smooth change of the clock near the second charge makes the first charge move, even though the slices remain horizontal at both charges and the clock at the first charge is unchanged. The physical Faraday tensors differ as well.

The example works in 3+1 dimensions with true point currents, a phase on an open chart of separated configurations, and auxiliary fields on all of physical space. It uses Lorenz gauge. The nonstandard evolution pulls back the physical field equations along every configuration characteristic and uses the future mass shell at each particle. Section 1 specifies this extension of the standard equations. There is no independent particle momentum-balance postulate.

The initial scalar potentials have opposite contributions to the two particle Hamiltonians. These contributions vanish at the actual initial label but have nonzero derivatives with respect to neighboring configurations. At equal clock rates they cancel. The proof calculates a second clock for which the resulting canonical momentum produces an exact accelerating Born–Infeld solution. The clocks can agree to any preassigned finite order on the initial surface.

## What is proved and what remains open

| Location in proof.md | Claim |
| --- | --- |
| §§1–2 | A gauge-invariant necessary condition for equal physical outputs. Its violation is open dense when the topology controls the indicated trace derivatives and allows localized scalar-potential perturbations. |
| §§3–4 | Convergent moving-pole flux series for an analytic rectilinear history starting at rest, matching to a static exterior, with Lipschitz Lorenz potentials and analytic diagonal traces. |
| §§5–7 | Full constrained data and the two foliation-dependent evolutions. The fields have finite energy. Taking high-order launch gives arbitrarily high finite regularity at the outgoing front away from the pole. |
| §8 | Uniqueness of these solution germs among competitors analytic in time and moving radius inside the cone, with the stated angular, label and exterior regularity. Competitors can move in any direction. |
| §9 | Fixed-slicing obstructions for continuous leading polar traces under phase variations and for smooth front matching under a scalar-potential perturbation at fixed initial velocities. |

**Open boundary.** This does not settle whether there exists an open class of complete data with local existence, uniqueness and continuous dependence for one fixed foliation. The example is local in configuration space and in time. It does not handle arbitrary incoming fields at the pole, a uniform lifespan over arbitrarily near-collision configurations, or uniqueness among all finite-energy weak solutions. The role of additional restrictions that remove the mixed potential derivatives remains open.

## Reproduce the finite checks

Run in this directory with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses integers and rational arithmetic from the standard library, one process and one thread. It reads no input files and uses no network. Its exact stdout is [verification_output.txt](verification_output.txt). To compare without creating an extra file, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The verifier computes finite series by a recursion in physical radius different from the mapped-coordinate proof. It checks field residuals and flux, matching on the moving cone, the first vector potential coefficient, the inverse used for convergence, and the phase and clock algebra. Eight mutations must fail, including sign changes, dropped terms, a shifted cone, a reversed clock correction and an incorrect configuration label. A successful run reports the eight rejections and exits zero. The verifier does not certify infinite-series convergence, PDE regularity or uniqueness. The analytic arguments and external dependencies are in [proof.md](proof.md).

## Public record and scope of novelty

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004741/) displayed open status at the 2026-12-30 check. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) in titles, bodies and comments under `PC-4741`, `PC-004741` and `PC-0004741` found no competing solution to this card. The hits numbered [4741](https://github.com/OpenRSI-Foundation/physics-commons/issues/4741) and [4505](https://github.com/OpenRSI-Foundation/physics-commons/issues/4505) concern PC-1362. This search is a snapshot, not a guarantee of priority.

Related submissions concern [separated radiation and momentum balance](https://github.com/OpenRSI-Foundation/physics-commons/issues/2766), [linearized dynamics with momentum balance](https://github.com/OpenRSI-Foundation/physics-commons/issues/12903) and [analytic prescribed trajectories](https://github.com/OpenRSI-Foundation/physics-commons/issues/14369). The last overlaps the prescribed-source part of the analysis. The proposed new result here is the coupled slicing counterexample and the associated uniqueness and compatibility arguments. No tracker submission is assumed correct. The underlying [classical formulation](https://arxiv.org/pdf/math-ph/0306076) and [statement of the open questions](https://arxiv.org/pdf/1907.11239) are identified in §1.

The proof, code and checks were prepared with AI assistance. These files are a local research draft. Nothing was posted.
