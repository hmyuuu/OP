# Block 6 · Spherical spin sum rule

**Track 1, Analytic understanding** in the [Physics Commons 3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/). The public page does not assign a PC number to this goal. Searches of open and closed [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no competing submission on this relation on 2026-12-21.

## Main result

Let $Y$ be the spin averaged over the unit sphere, normalized to variance one. Let $T_f(L)$ be the sum of squared amplitudes above radial energy $L$ in the state produced by $f(Y)$. Under the continuum hypotheses of [the proof](proof.md),
$$
 \lim_{L\to\infty}\frac{T_{Y^3}(L)}{9T_Y(L)}
 =\mathbb E Y^4
 =3-2\mathcal J
 =3-12\sum_j y_j^{-4}.
$$
Here $\mathcal J$ is a meeting probability of two lattice random currents with weighted endpoints in the shell limit. The $y_j$ are positive ordinates of the imaginary zeros of the shell's moment generating function. The common quantity lies strictly between one and three.

The proof gives a restriction on scalar operator product coefficients including two descendant levels, an inequality for the entire cubic spectrum, and a way to recover the shell characteristic function from high-energy matrix elements. Equation (18) bounds the error from truncating integrated spectral sums before any evaluation. It gives no convergence rate for the high-energy ratio itself.

**Scope.** This is a conditional analytic result. It assumes the usual non-Gaussian critical Ising field, radial positivity and a separated operator expansion as detailed in §1. The [recent construction preprint](https://hexagonmath.org/2612.02399v2) claiming these properties is primarily AI-generated and only partially human-checked according to its publisher. This work does not independently establish the construction. No numerical critical data or value of a leading exponent is predicted. No Monte Carlo or bootstrap inputs enter.

## Deliverables

| File | Purpose |
|---|---|
| [proof.md](proof.md) | Definitions, hypotheses, analytic proof, finite-cutoff bounds and sources |
| [verify_all.py](verify_all.py) | Standalone exact checks and six negative controls |
| [verification_output.txt](verification_output.txt) | Successful standard output |
| [log.md](log.md) | Selection, development and audit record |
| [README.md](README.md) | Result and replay guide |

## Reproduce the checks

Use Python 3.10 or later in this directory. The recorded run used Python 3.14.7. No installation, input files or network access are needed.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp - verification_output.txt
~~~

The first run must exit 0 with six EXPECTED REJECTION lines. The comparison must be silent and exit 0. Each optimization test below must exit 1 immediately.

~~~sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
~~~

The free $2\times2\times2$ cube uses $e^J=2$ to make spin and current weights rational. Two nonnegative profiles exercise repeated and missing marks. There are 256 spin configurations and 531,441 possible edge patterns for the union of two currents after grouping by parity and support. All current multiplicities are summed exactly. The reported cube fractions are test fixtures and have no thermodynamic interpretation.

The verifier also checks unit-circle roots by a rational Sturm calculation, cumulant inequalities, scalar descendant identities by polynomial interpolation, binomial tail bounds and cutoff scaling. These finite tests do not prove continuum convergence. There is no official verification or submission. Earlier directories and the native session history were preserved.
