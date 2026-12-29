# PC-12655 · Weak-coupling mass of the full-plane sinh–Gordon measure

**Partial Result** for [Physics Commons PC-012655](https://openrsi.foundation/openrsi-physics/commons/p/PC-012655/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

For the zero-Dirichlet plane limit, the mass–coupling coefficient satisfies

$$
 F(b)=
 \left[2\pi(2e^{-\gamma_E}C_{\rm reg})^{2b^2}\right]^{1/(2+2b^2)}
 \left(1-\frac{\pi^2}{12}b^4+o(b^4)\right)
 \quad (b^2\downarrow0).
$$

Here $\gamma_E$ is Euler's constant and $C_{\rm reg}$ uses the variance convention on the card. The factor outside the parentheses is the mass from unit-mass Wick normalization. The first correction agrees with the proposed gamma formula. The exact function for fixed nonzero coupling remains open.

The [perturbative calculation, Eqs. (2.8) and (2.28)](https://arxiv.org/pdf/2007.00154) already gives this number. The contribution here is the proof of the asymptotic for the OS gap of the probabilistically constructed theory. It includes an expansion of the reciprocal two-point function in a complex momentum region reaching past the free mass. This allows the pole to be located with a controlled little-oh error after both cutoffs have been removed.

## Reading the proof

[proof.md](proof.md) gives the argument. It uses the [plane construction and OS properties](https://arxiv.org/pdf/2609.28091) and the [external-field covariance comparison](https://arxiv.org/pdf/2609.08980). The regulator statement concerns the standard approximations producing the same variance-normalized Gaussian multiplicative chaos.

| Sections | What to check |
| --- | --- |
| 1–3 | The field normalization, uniform log-Sobolev estimate, and cancellation of the mean curvature shift through order $b^4$ |
| 4 | Control of the complementary inverse by spatial averaging and entropy, uniformly for complex momenta |
| 5–6 | The smeared cubic limit and its conversion to a holomorphic correction by integration by parts |
| 7 | Boundary pinning, including the integral at arbitrarily large pinning strength, and the Dirichlet Wick factor |
| 8–9 | Equality of the pole location and full Hamiltonian gap, exact integral, and comparison with the gamma prediction |

## Reproduce the finite checks

Run in the directory containing [verify_all.py](verify_all.py) with Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The expected standard output is [verification_output.txt](verification_output.txt). To compare it directly, use

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The single-threaded verifier uses only standard-library integers and exact fractions. It has no network or input-file dependency. It checks the constants in the complex continuation estimate, Schur and score identities, Gaussian pairings, the on-shell denominator and the logarithmic gamma expansion. A separate interval calculation bounds the odd reciprocal-square series using rational telescoping inequalities valid on the whole tail and bounds $\pi$ with alternating arctangent sums. The resulting enclosure contains $1/64$.

Fourteen altered inputs must each fail their designated check. An accepted mutation or a failure at a different check gives a nonzero exit. The verifier checks finite calculations. The analytical estimates, limit passages and spectral argument require expert review.

## Public status and prior work

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012655/) displayed **open** with a last-check date of 2026-12-05. Searches across open and closed issues of the [public repository](https://github.com/OpenRSI-Foundation/physics-commons/issues) for [PC-12655](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-12655%22), [PC-012655](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-012655%22) and [PC-0012655](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0012655%22) returned no match. A subject search found related work on [invariant laws](https://github.com/OpenRSI-Foundation/physics-commons/issues/3057) and [log-Sobolev inequalities](https://github.com/OpenRSI-Foundation/physics-commons/issues/6989). No competing proof of this asymptotic was identified in the searches. This is a dated search result and cannot establish priority.

