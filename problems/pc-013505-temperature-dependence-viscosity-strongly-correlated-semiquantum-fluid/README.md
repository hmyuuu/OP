# PC-13505 · A two-rate test of semiquantum shear viscosity

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

[Physics Commons PC-13505](https://openrsi.foundation/openrsi-physics/commons/p/PC-013505/) asks for the temperature law of a strongly correlated 2D Coulomb liquid in the window $E_F^*\ll T\ll\Omega_P$. The microscopic law remains open. This work predicts how a **difference of intrinsic shear viscosities** depends on temperature and gives a way to test the inverse-temperature conjecture.

At fixed small wave number $q$, the plasmon contribution to the shear response crosses over at a Laplace rate proportional to $q^{4/5}$. Transverse momentum relaxes on the smaller $q^2$ scale. Between them, the leading fluctuation result for two rates $s_2<s_1$ is

$$
\frac{\eta(q,s_2,T)-\eta(q,s_1,T)}{\log(s_1/s_2)}
\simeq\frac{\rho T}{32\pi\eta_b(T)} .
$$

Here $\rho$ is mass per area and $\eta_b$ is the viscosity at a common hydrodynamic matching scale. Thus a $1/T$ input predicts a quadratic slope in temperature, and a $1/T^2$ input predicts a cubic slope. The difference removes an unknown additive constant and the leading contribution of the plasmon linewidth. Equation (12) of [proof.md](proof.md) defines the measurement using transverse momentum relaxation.

The proof gives the crossover function, a nonlinear error estimate and a lower bound growing as $\log\log(1/s)$ for the uniform viscosity in specified fluctuating hydrodynamic models. At one certified finite parameter set, doubling temperature multiplies the viscosity difference by **4.11–4.37** for the inverse law and **8.23–9.06** for the inverse-square law. A second test permits zero direct charge damping and a larger fluctuation strength. Its ratios are respectively **below 4.5** and **above 7.2**.

These are conditional model predictions. The small viscosity differences may be difficult to resolve. No measurements were used. Deriving the closure and matching coefficient from the quantum Coulomb Hamiltonian, or measuring the response inside the window, remains necessary to select the exponent.

## Reproduction

Run from this directory with Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is single-threaded, offline and standard-library only. It uses integers and rational enclosures. It checks tensor and response identities, bounds the crossover integral on 8,192 cells, enumerates 3,142 ordered mode pairs and certifies both finite tests. All 11 deliberately altered controls must fail. The general bounds and limiting arguments are proved analytically in [proof.md](proof.md). The verifier does not simulate a microscopic electron gas.

[verification_output.txt](verification_output.txt) records the exact standard output. A fresh run exited with code 0 and matched it byte for byte.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013505/) was open. The short URL returned 404. Searches of titles, bodies and comments in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no matching issue under PC-13505, PC-013505 or PC-0013505. This search cannot establish priority.
