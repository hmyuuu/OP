# PC-015244 · Stochastic Dirac limit at the critical quartic gap

**Proposed Full Solution** · [Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015244/) · Unsubmitted manuscript for expert review

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For every fixed $\beta>0$ and real $s$, the proposed limit of the total staggered field $X=(\varphi_s+B_s,A_s)$ is determined by two rules.

1. Its conditional law on an interior interval, given the exterior, is a planar Brownian bridge of component variance rate $2/\beta$ with density proportional to

$$
\exp\left[-\frac{\beta}{16}\int (|X(t)|^2-t-s)^2\,dt\right].
$$

2. Almost surely $tX(t)\to(-2,0)$ at zero and $|X(t)|/\sqrt{t}\to1$ at infinity.

[The proof](proof.md) derives these rules from the finite Jacobi density and proves uniqueness. It then obtains the normalized interior transfers, the limit-point property at both ends and vague convergence of the rescaled eigenvalue point measures with multiplicities. The spectrum is discrete and simple.

The recursion is paired in a fixed parity frame. With the raw field written $(Y,A)$, the forward transfer equation uses $(Y,-A)$ in the symmetric matrix of the problem. Reflection preserves the field law, giving the requested transfer and spectral law. Section 9 gives the precise zero-energy normalization. It also shows why changing the starting parity without aligning the bases can produce two different limiting transfer laws.

## Reading guide

| Sections of [proof.md](proof.md) | Main step |
| --- | --- |
| 1–2 | Identify the quartic weight by changing the off-diagonal coordinate before taking a bridge limit. |
| 3–4 | Prove coarse equilibrium and an unconditional scale bound. Remove the bridge restriction. |
| 5–6 | Propagate the first-site direction across dyadic intervals and control the slowly varying right tail. |
| 7 | Determine the angular law and compare radial kernels on the two tails to prove uniqueness. |
| 8–9 | Identify the self-adjoint Dirac operator, transfer frame and canonical system. |
| 10–11 | Exclude loss of eigenvector mass at either end and prove spectral completeness. |

The [workshop report, p. 1531](https://ems.press/content/serial-article-files/54363#page=67) describes a Gaussian reference and a fine-potential tilt. The argument here addresses the tilted law itself. The [Jacobi spectral-weight identity, Proposition 2](https://arxiv.org/pdf/1306.4832) is used for the first sites. The interior bridge proof and tail estimates do not require uniform convexity of the quartic external field.

## Reproduction

Run the standalone verifier with Python 3 using only its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses integer and rational arithmetic and a sparse polynomial ring. It runs in one thread without network access. [verification_output.txt](verification_output.txt) contains the expected stdout. To compare directly, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

Six groups check algebraic identities and bounds. The bond check expands both parities symbolically and verifies every residual monomial against the orders in (8). The other checks include moment identities, the left error exponents, a discrete Green function calculation and the two-step transfer. Twelve mutations must each fail the corresponding positive test for its specified reason. An unexpected failure or a surviving mutation stops the program with an error.

The verifier covers finite calculations. The convergence, conditioning, uniqueness and operator arguments require mathematical review of the manuscript.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015244/) displayed **open** with a last-check date of 2026-12-19. Searches in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) and pull requests across open and closed records for `PC-15244`, `PC-015244`, `PC-0015244` and the phrase “Stochastic Dirac limit” found no matching submission. This is a dated search result, with no claim of priority or external validation.

