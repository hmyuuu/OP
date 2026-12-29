# PC-9145 · Uniform high-frequency gap for kinetic Brownian motion

**Proposed Full Solution** · [Physics Commons PC-009145](https://openrsi.foundation/openrsi-physics/commons/p/PC-009145/) · Expert review requested

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

The proposed answer is **yes** for every closed smooth Riemannian manifold with Anosov geodesic flow. The claim in [proof.md](proof.md) is that along any sequence of spectral points $\lambda_j=s_j-i\beta_j$ with $s_j\to+\infty$ and bounded decay rates, even when the positive noise strengths vary arbitrarily,

$$
\liminf_{j\to\infty}\beta_j\ \ge\ \frac{\gamma_0}{2}.
$$

Here $\gamma_0$ is the lower asymptotic rate of the minimum logarithmic unstable volume expansion, as in the card. A sequence violating the requested uniform cutoff for any fixed $0<\delta<\gamma_0$ would have $\beta_j\le(\gamma_0-\delta)/2$ throughout. The argument covers that closed edge. It gives no numerical cutoff, no exclusion at $\delta=0$ and no quantitative resolvent estimate.

## What to review

The main difficulty is simultaneous large frequency and small noise. Compact spectral convergence alone allows spectral points to move to infinity. Three estimates address this.

| Location in the proof | Claim to check |
| --- | --- |
| §2, (2)–(10) | Velocity reversal bounds the noise. Frame commutators then bound $\epsilon s$ for bounded decay and give polynomial Sobolev estimates in inverse noise. |
| §§3–5, (11)–(27) | In the shifted variable $q=s^{-1/2}(\xi-s\alpha)$ an incoming Sobolev weight forces a nonzero limit. The two commutations in (15) and interpolation in (18) handle arbitrarily fast noise decrease. At bounded $q$ the surviving product is the Weyl product with commutation form $d\alpha$. |
| §§6–8, (28)–(40) | A positive functional on that product controls coherent tests in an incoming cone. Each of two transported vectors gives an inverse square root of unstable volume. Diffusion acts by independent Gaussian averages on the two vectors. Only the modulation variance has to be bounded uniformly in time. |

The proof takes the frequency limit first, then a splitting limit at fixed time, and only then the long-time limit. It uses continuous invariant bundles without assuming differentiability across the flow. The key points for independent scrutiny are the uniform local operator estimates in §4, the nonvanishing argument in §5 and the passage from continuous families of test vectors to (40).

## Sources and dependencies

* [Mathematical Study of Scattering Resonances](https://arxiv.org/abs/1609.03550) gives the problem background in Conjecture 8 and discusses the related elliptic perturbation.
* [Pollicott–Ruelle resonances via kinetic Brownian motion](https://arxiv.org/abs/1607.03841) treats small noise on compact spectral sets in negative curvature. Its §2 describes the fixed-noise hypoelliptic input and the frame bundle formulas used here. The bracket and compactness arguments used here are independent of the curvature sign.
* [Contact Anosov flows and the FBI transform](https://arxiv.org/abs/1010.0396) and [Micro-local analysis of contact Anosov flows and band structure of the Ruelle spectrum](https://arxiv.org/abs/2102.11196) give context for the unstable-volume exponent and the transverse linear model. The proof derives its noisy limiting transport and packet estimates directly.
* The analytic inputs include the fixed-noise sum-of-squares theorems, symplectic Darboux coordinates, elliptic Sobolev theory and ordinary pseudodifferential calculus, including composition, coordinate changes and Sobolev boundedness for symbols of type $(1,1/4)$. See [The Analysis of Linear Partial Differential Operators III, Chapter XVIII](https://link.springer.com/book/10.1007/978-3-540-49938-1). Section 4 gives the scaling, weight and frozen-product arguments that are specific to this problem.

On 2026-12-30 (Taipei), the live card displayed open status. Public [tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) searches for [PC-9145](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-9145%22), [PC-009145](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-009145%22) and [PC-0009145](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0009145%22) returned no matches. Related title and literature searches found no competing solution. These checks cannot establish priority. No submission or other public post was made.

## Reproduction and limits of verification

Run from this directory with Python 3.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The second command is silent on a byte match. [verify_all.py](verify_all.py) uses only the standard library, integers and exact fractions. It runs serially, without network, input files or random sampling. [verification_output.txt](verification_output.txt) contains its unmodified standard output.

The finite checks cover the frame rotation table and Casimir cancellation in frame dimensions 2 through 6, bootstrap exponents, formal noncommutative adjoint identities, the Weyl phase in two realizations, Gaussian moment coefficients through sixth order in time, a symbolic two-dimensional dual block, rational Gaussian overlap bounds and variance sums. Eleven deliberate mutations must each fail their specified identity. Unexpected failure, or any mutation passing, gives a nonzero exit.

**Verification boundary.** The script does not read the manuscript, certify the analytic estimates or prove the spectral theorem. The manuscript proposes a complete argument with the external inputs above. There is no identified remaining subcase of the card, and independent mathematical review is still needed.

