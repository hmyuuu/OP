# PC-2402 · Velocity superlevel sets and continuation for inverse-power Boltzmann flow

**Partial Result · Open problem remains unresolved · Expert review required**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons PC-002402](https://openrsi.foundation/openrsi-physics/commons/p/PC-002402/) asks whether arbitrary smooth large data remain smooth or can develop a finite-time singularity. This work gives a conditional continuation theorem and necessary conditions for breakdown. It neither establishes unconditional global regularity nor produces singular data.

## Main claim

Put $a=3+\gamma=4(1-s)$. At a given time, look for a velocity ball of radius $r$ on which $f(t,x,\cdot)>\lambda$ occupies more than a fixed fraction $\delta$ of the volume. Let $K(t)$ be the supremum of $\lambda r^a$ over all such balls, thresholds and spatial points. The small positive fraction depends only on the kernel and the chosen polynomial weight.

[The proof](proof.md) gives an exponential bound for the weighted supremum of the solution in terms of $\int K(t)\,dt$. For the smooth class specified in Section 1 and standard two-sided folded angular comparability, a finite integral implies smooth continuation in the following regimes.

| Domain | Range of $s$ | Conclusion |
|---|---|---|
| $\mathbb T^3$ | $0<s<1$ | Smooth continuation with all polynomial velocity weights |
| $\mathbb R^3$ | $1/4<s<1$ | Smooth continuation with local-in-space weighted derivative estimates and conservation of finite mass and energy |
| $\mathbb R^3$ | $0<s\le1/4$ | Propagation of all polynomial sup bounds on the density itself. Smooth continuation here remains outside the claim. |

The estimate on the density allows angular comparability just near zero and an integrable folded remainder. We assume smooth solutions with all derivatives rapidly decreasing in velocity uniformly in space on compact time intervals before the putative singularity. No amplitude restriction or initial uniform lower bound enters the criterion.

A convenient sufficient test in the continuation regimes is
$$
 \int_0^T \sup_{\substack{x\\\lambda>0}}
 \frac{\lambda}{1+\log^+\lambda}
 \left|\{v:f(t,x,v)>\lambda\}\right|^{4(1-s)/3}\,dt<\infty .
$$
Here the supremum ranges over all spatial points and positive $\lambda$. This includes the time-integrable weak velocity norm of exponent $3/[4(1-s)]$. A failure of continuation requires a positive lower bound on the time integral of the ball statistic in every sufficiently large band of weighted density. The proof also excludes concentration confined to a thin moving velocity layer under the explicit growth bound in Section 8.3.

**Open boundary.** Controlling this concentration for arbitrary solutions is still necessary to use this route unconditionally. Conservation of total mass and energy does not supply the spatial supremum in the test. The result does not decide between the two alternatives on the card.

## Proof map and prior work

* Sections 2–4 derive the fixed-angle estimate. A distance-dependent angular split retains loss to absorb sparse velocity shells. The proof handles the contribution of distant velocities by exchanging the two outgoing factors.
* Section 5 passes to evolution, proves the level condition and gives a small weak-$L^1$ time criterion. Sections 6–7 address restart. The hard-potential branch includes a smooth local existence proof by cutoff approximation and weighted derivative estimates.
* Section 8 proves the logarithmic weakening, separates the observables on smooth profiles, treats a thin layer and proves sharpness of the velocity exponent for the linear contact inequality. Section 9 discusses prior results. Section 10 gives a rational certificate for one kernel normalization.

The proposed advance over [the weighted pointwise criterion](https://arxiv.org/pdf/2605.20426) is the replacement of the pointwise velocity tail by a local volume fraction, together with the restriction to a band of heights, for non-cutoff collisions. [Tracker issue 1838](https://github.com/OpenRSI-Foundation/physics-commons/issues/1838) describes related geometry for cutoff hard spheres. The paper explains the overlap. The external PDE inputs are [soft local existence and uniqueness](https://arxiv.org/pdf/2207.03497), [lower bounds and conditional regularity](https://arxiv.org/pdf/2005.13668) and [global conditional derivative estimates](https://arxiv.org/pdf/1909.12729). Their roles and hypotheses are stated in Sections 6–7. Novelty and the analytic proof require independent assessment.

On 2026-12-30 the live card displayed open status. Searches of the public tracker for [PC-2402](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-2402%22), [PC-002402](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-002402%22) and [PC-0002402](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0002402%22) found no competing submission for this card. The short identifier returned unrelated matches. A title-phrase check also returned no submission for this card. The search cannot establish priority. No material was posted.

## Reproduction

Run from this directory with Python 3 in isolated mode.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) is single-threaded and uses only Python integers, rational arithmetic and standard-library combinatorics. It reads no data files, uses no network and takes no parameters. [verification_output.txt](verification_output.txt) is the exact stdout of the first command. A successful comparison prints nothing.

The verifier checks polynomial identities, endpoint inequalities, incidence exponents and the scalar bounds in Section 10 at $s=1/2$ with angular measure $t^{-2}dt$, $t=\tan(\theta/2)$. It reruns the checks under 15 deliberate mutations and requires each to fail for its designated reason. The huge explicit constants serve only as a reproducibility example. The verifier does not establish the infinite-dimensional estimates, theorem hypotheses, compactness arguments or originality.
