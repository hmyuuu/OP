# PC-618 · Pointwise dynamical ionization bounds for a Hartree atom

**Partial Result** · [Physics Commons PC-000618](https://openrsi.foundation/openrsi-physics/commons/p/PC-000618/) · [Proof](proof.md)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For every charge $Z>0$, every $H^1(\mathbb R^3)$ initial state, and every fixed ball $B_b$ centered at the nucleus, the proposed proof gives

$$
\limsup_{t\to\infty}\int_{B_b}|u(t,x)|^2\,dx\le 2Z.
$$

This is a **pointwise late-time bound with no symmetry or moment condition**. More precisely, every weak late-time limit has total mass at most $2Z$. No claim that $M_Z=2Z$ is made.

| Quantity | Hypotheses | Bound | Proof |
|---|---|---|---|
| Local mass limsup | All data | $2Z$ | §§2–5 |
| Long-interval average of squared local mass | All data | $4Z^2$ | §3 |
| Long-interval average of local kinetic energy | All data | $K_Z=-\min E$, sharp uniformly over balls and data | §§2–3 |
| Local kinetic energy limsup | Radial data or finite initial variance | $\min(4K_Z,Z^2N)$, with $N=\|u_0\|_2^2$ | §§6–7 |
| Both limsups in the question | Either of the preceding kinetic hypotheses and $N\le16Z/135$ | $M_Z$ and $K_Z$ | §§2, 6–7 |
| Both limsups in the question | Radial data of any mass with vanishing fixed-time increments of each ball mass | $M_Z$ and $K_Z$ | §§6, 8 |

Both averages are uniform over nonnegative starting times as the interval length tends to infinity. The radial argument also proves relative compactness of the positive orbit in local $H^1$.

**Open boundary.** The actual stationary suprema remain unproved as pointwise bounds for arbitrary initial states, including arbitrary radial states. For nonradial data of infinite variance, the pointwise kinetic estimate in the fourth row is also open in this argument. Neither the extra stabilization hypothesis nor a general stationary description of weak limits is established.

## How the proof works

The mass proof uses the electrostatic field to keep the full enclosed-mass square in a localized cubic virial identity. On a trajectory obtained by taking a late-time limit, comparison of expanding and contracting cutoffs bounds the radial current at radius $R$ by $O(R^{-1/2})$. If the total mass exceeded $2Z$, a moving exterior cutoff would confine the rescaled mass to a fixed ball at the scale $t^{2/3}$. Keeping a radial kinetic square then gives a forced differential inequality for a bounded nonnegative function of logarithmic time, which is impossible. Section 5 takes differences of spatial weights throughout, so it does not require finite moments.

The kinetic average comes from a localized comparison with the global energy minimum. For radial data a one-dimensional propagation estimate controls incoming high frequencies and allows strong convergence of local gradients. The finite-variance alternative uses a separate identity for the quadratic phase.

## Prior results and checks of scope

The [published statement and Theorem 4](https://msp.org/apde/2013/6-5/apde-v6-n5-p07-p.pdf) give, respectively, the target in Conjecture 3 and earlier time-averaged bounds. Those averages have mass constants $4Z$ in general and $2Z$ under radial symmetry, and kinetic constants $Z^3$ and $Z^3/2$. The main advances proposed here are the pointwise mass bound, the sharp averaged kinetic constant and the kinetic results in §§6–7. The proof uses the established global energy-space flow and virial identity, as well as the standard functional analysis specified in §2.

On 2026-12-30 the live card was marked open and agreed with the supplied statement. The [AIM entry 1062](https://github.com/MColbrook/AIM/blob/main/problems/1062-late-time-local-mass-and-kinetic-energy-of-hartree-atoms.md) also distinguishes the full target from time averages. A bounded public tracker search for [PC-618](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-618%22), [PC-000618](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-000618%22) and [PC-0000618](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0000618%22) found no competing submission for this card. A topic search found [issue 14412 on PC-1129](https://github.com/OpenRSI-Foundation/physics-commons/issues/14412), which proposes conditional stationarity results for the same flow. The stationary-density implication in §8 is included for context. The proof does not rely on that issue. These searches cannot certify priority.

## Reproduction

Run from this directory with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) uses only the standard library, in a single process with no network calls, external data, randomness or floating-point estimates. The [recorded stdout](verification_output.txt) includes seven groups of exact checks and 15 deliberate negative controls. A control passes only if the modified computation fails at the specified check. The checks cover polynomial identities, rational constants, signs and scaling exponents. They do not verify the analytic PDE arguments, external results, convergence or novelty. There is no Lean certification.

AI assistance was used for derivation, public-source review, writing and the verification code. This package is for mathematical review.
