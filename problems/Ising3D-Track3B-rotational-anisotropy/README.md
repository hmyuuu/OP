# Roadmap Target

**Collection** · [3D Ising](https://openrsi.foundation/openrsi-physics/ising-3d/)  
**Track and block** · Track 3B — Rotational invariance  
**Problem ID** · PC-10886 (event label for this unnumbered row)  
**Subproblem** · Quantify the directional error at finite scales for two-point functions, including the centered local energy.

## Roadmap checklist

- [x] **Framework and every input.** Use the zero-field, unit-bond nearest-neighbor Ising model on $\mathbb Z^3$, spins $\pm1$, free infinite-volume state, $0\le\beta\le\beta_c$, and a fixed cubic-invariant nonnegative linear combination of spin monomials. Inputs are lattice symmetries, correlation inequalities and reflection positivity derived in the proof, [subcritical exponential decay](https://doi.org/10.1007/s00220-015-2480-z) and standard analysis. The complex-angle method builds on [Qiu](https://arxiv.org/abs/2611.35889).
- [x] **A priori controllable error estimate.** Before comparison, for every $0<\delta<1/6$ the directional error at radius $R$ is at most $C_\delta R^{-\delta}$ in units of the box susceptibility divided by $R^3$. Constants may depend on the fixed observable and rounding tolerance. The rate comes from bounding the angular and radial truncations. It is a guaranteed exponent range, with no calibrated numerical prefactor.
- [x] **Non-MC and non-bootstrap compliance.** No Monte Carlo or bootstrap data, numerical critical coupling, critical exponent, fit or assumed continuum limit enters.
- [x] **Benchmark comparison and remaining open gap.** The comparison is with qualitative rotational invariance of two-point limits. The finite-scale bound covers the covariance sector. The argument does not establish rotation invariance of all higher moments or identify the optimal anisotropy exponent.

---

# [PC-10886] Solution: Power-law bounds on rotational anisotropy of spin and energy correlations (3D Ising Track 3B)

Huai-Ming Yu

## Result

The manuscript gives a quantitative estimate for the rotational invariance row. It applies from the independent-spin model up to and including criticality. Write $G(x)$ for the spin correlation or the centered covariance of the local energy, and $X_R$ for the sum of that same covariance over the cube of radius $R$. At two lattice points $x,y$ between radii $R$ and $2R$ whose Euclidean distances from the origin differ by at most a fixed constant, the proposed bound is

$$
 |G(x)-G(y)|\le C_\delta R^{-\delta}\frac{X_R}{R^3},
 \qquad 0<\delta<1/6.
$$

The constant may depend on the observable and the fixed rounding tolerance. The normalization matters when correlations are much smaller than the cube average. A corresponding estimate holds for simultaneous rotations of two smooth test functions. No limit law or power-law form of $G$ is assumed.

[Qiu](https://arxiv.org/abs/2611.35889) proves qualitative rotation invariance for limiting two-point functions. The subproblem here is a rate at finite lattice scales. The manuscript handles the lattice cutoff by bounding the discrepancy between two overlapping complex-angle representations. It also accommodates the finite spatial support of a bond-energy observable. The rate concerns covariance only. Full invariance of a non-Gaussian field requires more information.

## Review guide

- [proof.md](proof.md) states the model and results. Sections 3 and 4 derive the interpolation estimates that permit finite support. Sections 5 and 6 control the angular and radial Fourier errors. Section 7 proves the spatial estimate and passes to the critical point. Section 8 gives an explicit choice for $\delta=1/8$ and an exact family approaching $1/6$ from below.
- [verify_all.py](verify_all.py) runs the algebra and finite-graph checks offline. [verification_output.txt](verification_output.txt) is its captured output. [log.md](log.md) records scope, prior work, decisions and replay checks.

## Reproduce

Use Python 3.9 or later from this directory. No package installation or network access is needed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp verification_output.txt -
```

Both commands below must return exit code 1 with an optimization refusal.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

The verifier uses integer and rational arithmetic. On a free 3 × 3 × 2 box it enumerates all 262,144 spin configurations with weight 2 for each aligned bond and 1 for each other bond. This rational test choice does not enter the analytic estimates. It computes centered spin and bond reflection matrices for two site mirrors and one bond mirror, then tests positive semidefiniteness by exact elimination.

The remaining checks concern transfer denominators, interpolation signs, spanning directions, exponent margins, support crossing and a cubic dispersion example. All nine deliberately false controls must be rejected. The verifier does not prove analytic continuation, uniformity of constants, or the passage to infinite volume. Those steps require expert review.

