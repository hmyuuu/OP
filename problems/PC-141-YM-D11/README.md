# Roadmap Target

| Roadmap field | Details |
|---|---|
| **Collection** | [Yang–Mills (PC-141)](https://openrsi.foundation/openrsi-physics/#yang-mills) |
| **Track** | Track D · Continuum limit and identification |
| **Block** | [YM-D11 · 4D positive-flow-time Wilson observables](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D11/) |
| **Theory and regime** | Four-dimensional $SU(2)$ on a fixed periodic four-torus, with the defining Wilson action. Along the YM-D6 weak-coupling trajectory, the half-trace coupling $\beta$ grows logarithmically in $1/a$ as the mesh $a$ tends to zero. Physical flow time $\tau>0$ stays fixed. |

**[Exact roadmap prompt](https://openrsi.foundation/openrsi-physics/data/yangmills.json)**

> On a selected physical four-torus of the $SU(2)$ family of YM-D6, run the defining-action Wilson gradient flow to physical flow time $\tau>0$, that is lattice time $\tau/a^2$. For a smooth contractible circle and closed nearest-neighbor approximations converging uniformly in parametrization with uniformly bounded physical length, prove that normalized defining Wilson-loop expectations of the flowed field converge, independently of the approximations.

**Roadmap contribution criterion**  
Prove positive-flow-time regularity and tightness for the Wilson measures.

**Partial result for expert review.** For the Wilson measures, the estimates give approximation independence and path tightness on a spatial scale of $\beta^{1/4}$ lattice steps and time windows of order $\beta^{1/2}$ lattice time units. The corresponding physical length $a\beta^{1/4}$ tends to zero.

**What remains open.** For a circle of fixed physical size, the argument still needs control of the flowed energy near the circle and convergence of one reference approximation’s expectation along the full YM-D6 mesh sequence.

---

The [proof](proof.md) works directly with the finite defining-action Wilson flow. It controls curvature, link speed and the dependence on the approximating path.

## What the results give

| Input | Conclusion | Proof |
|---|---|---|
| Local plaquette energy at most $2^{-44}$ throughout a cylinder of radius $R$ and duration $R^2$ in lattice units | Interior plaquette chords at most $2^{14}/R^2$ and link speeds at most $2^{56}/R^3$ | Sections 2–4 |
| Translation invariance and tight total energy at one earlier positive time, or the local probability condition (23) | Simultaneous approximation independence and tightness of the loop paths on a compact positive-time interval | Sections 5–6 |
| Actual periodic Wilson law, bare half-trace coupling $\beta$ | Joint exponential estimate for initial plaquette deficits and $\mathbb E E(s)\le9N^4/\beta$ at every lattice flow time | Section 7.2–7.3 |
| $\beta\to\infty$ and $B=\beta^{1/4}=o(N)$, including logarithmic growth | Unconditional approximation independence on the scale $B$ lattice steps and path tightness on time windows of order $B^2$ lattice units. Deterministic loops of $o(B)$ steps have mean trace tending to one | Section 7.4 |

The spatial scale in the last row is $B/N$ on a unit torus. The fixed physical circle would require control at order $N$ steps. For that circle, **the positive-time energy input and convergence of one reference expectation are unproved**. In particular the result does not establish a full-sequence physical limit.

Section 8 constructs stationary Wilson flows with quantized flux. In one example two approximations of the same circle have limiting expectations 1 and $2/3$. Another has bounded energy and two different subsequential limits for one reference. These initial laws are translation and gauge invariant but are not the Wilson Gibbs laws. They test which implications follow from the dynamics alone.

## Reproduction

Run from this directory with Python 3.9 or later. [verify_all.py](verify_all.py) is standalone and uses integer and rational arithmetic without external dependencies or network access.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp - verification_output.txt
```

Both of the following must terminate with exit status 1.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

The [recorded output](verification_output.txt) checks quaternion products, first variations, weighted dissipation, walk coefficients, stopping constants, character integrals, scaling powers and exact flux exponents across torus seams. All 14 negative controls must be rejected at their intended checks. These are finite audits. Analytic estimates, tightness and limit arguments require review. See the [work log](log.md) for the sequence of attempts and corrections.

## Sources and selection

The [catalogue](https://doi.org/10.5281/zenodo.25305117) and [live roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json) identify the problem. The 21 December 2026 open and closed issue searches found no competing YM-D11 solution. The approach uses [Lüscher's Wilson flow convention](https://arxiv.org/pdf/1006.4518) and a discrete regularity argument. Compare [Lüscher and Weisz](https://arxiv.org/pdf/1101.0963) on perturbative finiteness and [Cao and Chatterjee](https://arxiv.org/pdf/2111.12813) on the 3D state space. Section 9 gives the sources and scope.

Codex (GPT-6) prepared the argument and checks in the continuing native session. No online posting or independent review was performed here.

STATUS: PARTIAL
