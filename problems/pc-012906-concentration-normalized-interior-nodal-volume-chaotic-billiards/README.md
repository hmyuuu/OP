# PC-12906 · Concentration of normalized interior nodal volume in chaotic billiards

**Partial Result**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Live problem PC-012906](https://openrsi.foundation/openrsi-physics/commons/p/PC-012906/) · [Proof](proof.md) · [Exact verifier](verify_all.py) · [Run log](verification_output.txt)

## Main result

A spatial sample at the wavelength scale can overlook regions that carry appreciable nodal volume. Theorem B in §5 gives a two-sided bound for exactly how much it can miss. It applies to real Dirichlet eigenfunctions on bounded connected quasiconvex Lipschitz domains in the sense of [Zhu and Zhuge](https://arxiv.org/pdf/2303.02046), including $C^1$ billiards such as the stadium.

Normalize each mode to spatial mean square one. Sample a mode in the window and a uniform interior point $x$. If the laws of $u_j(x+\cdot/k_j)$ approach a stationary law $\mu$, write $\alpha$ for its probability of the identically zero field. Write $I(\mu)$ for the expected nodal area per unit volume on nonzero fields, assigning zero contribution to that atom. Every subsequential limit $M$ of the window means of $\sigma_j$ satisfies
$$
c\alpha\ \le\ M-I(\mu)\ \le\ C\alpha .
$$
The upper bound includes the interior area arbitrarily close to the wall. The proof covers regions of small amplitude by balls reaching points with controlled amplitude and local energy.

**Consequently a pooled Gaussian random-wave limit suffices for concentration at $\rho_s$.** Translation ergodicity forces every positive-fraction subfamily to have the same limiting law. The mean transfer then rules out even a positive fraction deviating to one side. This requires only the pooled limit in the specified windows.

## Other conclusions

| Location | What is established |
|---|---|
| §3 | For ergodic billiards satisfying the stated boundary and propagation hypotheses, the normalized spatial nodal measures approach the set of measures with densities between two positive constants, in window probability for the weak topology. This includes the card's square-root windows. |
| §§6–7 | Two scalar histograms at one spatial point give a fourth-root bound on mean absolute error. A two-point sign test gives a bound of order $q^{2/5}(1+\lvert\log q\rvert)^{1/5}$ in the discrepancy defined in (15b). Both estimates are deterministic. |
| §7 | If the pooled probability of tiny amplitudes vanishes in the iterated limit (AC), the normalized sign-change probability recovers nodal volume in mean absolute error for every shrinking displacement in wavelength units. |
| §8 | Under (AC), the same transfer holds for the fraction of points with $\lvert u_j\rvert<h\lvert\nabla u_j\rvert/k_j$ divided by $2h$ when $h\to0$ and $h\min k_j\to\infty$. This part uses [Wang's preprint, Theorem 1.4](https://arxiv.org/pdf/2609.11444). |

**What remains open.** The argument does not derive the needed small-value and sign or ratio statistics, or the Gaussian local limit, from classical chaos. The unconditional result controls the geometry of possible limits without fixing their total mass. The domain and dynamics assumptions are explicit in §§1 and 3. The estimates concern the fixed basis itself, with no random change of basis.

## Reproduction

Use standard Python 3 with no external packages or input files.

~~~sh
python3 verify_all.py
python3 verify_all.py --mutate doubling
~~~

The first command must exit zero and reject all ten negative controls. The second must exit one. The run log also records individual process exits for every mutation. The checker uses integers, rational arithmetic and polynomial identities for the finite geometry, power balances, angular and band normalizations, and exact endpoint examples in §9. It does not machine-check the analytic proofs or external theorems. No numerical billiard data are used as evidence.

## Source and status checks

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012906/) was listed as open on inspection on 2026-12-30. The four cited works were checked in full-text form. [Gnutzmann and Lois](https://arxiv.org/pdf/1212.4666) give the model prediction and [Jain and Samajdar](https://arxiv.org/html/1709.03650) review the billiard context. [Romaniega and Sartori](https://arxiv.org/pdf/2011.03467) study special deterministic waves. [Stecconi and Todino](https://arxiv.org/pdf/2607.09946) study Gaussian spectral ensembles. The distinction from a fixed eigenbasis matters for the conclusion.

Searches of [physics-commons](https://github.com/OpenRSI-Foundation/physics-commons) for [PC-12906](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-12906%22) and [PC-012906](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-012906%22) covered issues, pull requests, indexed code and commits. No competing solution was found. Title and bare-number checks also found no relevant submission. This is a search snapshot, with no claim of exhaustive priority.
