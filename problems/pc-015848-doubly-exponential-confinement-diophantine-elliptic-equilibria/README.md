# PC-15848 · Escape and confinement at elliptic equilibria

**Partial Result · Expert review requested**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

The [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015848/) asks whether the Euclidean radius can more than double by time $\exp(\exp(C\rho^{-a}))$ along a sequence $\rho\downarrow0$. The manuscript gives a positive answer for **every Gevrey order $s>1$ and every prescribed mixed-sign Diophantine frequency** in dimension $d\ge3$. It also gives examples escaping to a fixed positive radius. The twist is positive definite and the perturbation in each existence example is flat at zero.

## Quantitative results

Write $\tau$ for the card's Diophantine exponent $t$ and $\kappa=2/(\tau+1)$. Radii are measured in the coordinates in which the quadratic Hamiltonian is $\omega\cdot I$.

| Question | Result in [proof.md](proof.md) |
| --- | --- |
| Universal confinement | Theorem 1 gives exponent $\min\{\kappa,(1+\kappa)/s\}$. For $1\le s<1+1/\kappa$ there is an extra factor $\log(1/\rho)$ in the inner exponent. |
| Analytic matching | The proposed $a=1/(\tau+1)$ is excluded. In fact every fixed $a\le 2/(\tau+1)$ is excluded. |
| Gevrey escape | Theorem 2 gives $a=\max\{1/(s-1),(1+2/d)/s\}$ for any prescribed frequency, and $a=\max\{1/(s-1),2/s\}$ for reaching a fixed positive radius. |
| Sharpness | For every $\tau\ge d-1$ there are frequencies of exact type $\tau$ attaining the universal exponent when $s\ge 1+(\tau+1)/2$. For $d=3,\tau=2,s=5/2$ the common exponent is $2/3$. |
| Genericity | Theorem 3 gives simultaneous residual escape for every $a>2/s$ in a fixed-frequency Beurling space when $s\ge1+(\tau+1)/2$. For $\tau=d-1$ this improves to all $a>(1+2/d)/s$. The improved conclusion holds for almost every frequency if $s>1+d/2$. |
| Dependence on topology | For $\tau=d-1$ and $s\ge1+d/2$, Theorem 4 gives residual escape at $a=(1+2/d)/s$ in the closure of analytic functions for a single Gevrey norm. At that exact exponent escape is impossible in the Beurling space. |

The two genericity statements use Baire category on a fixed ball with the quadratic part fixed. The manuscript specifies both function spaces and permits additional fixed finite jets. The analytic existence question at larger exponents, sharpness for smaller Gevrey orders, and unrestricted genericity remain unresolved.

## Mechanism and comparison

Sections 2–4 prove confinement using two averaging steps that remain valid when some actions vanish. Section 3.1 controls the actions on a larger complex domain so that a Fourier truncation gains a logarithm. This sharpens the comparison with [Theorem A and Question 2 in the cited stability paper](https://webusers.imj-prg.fr/~bassam.fayad/BFN_Advances.pdf) under positive twist.

Sections 5–9 construct the escaping orbit. A perturbation proportional to the resonance divisor makes a resonant angle take exactly $N$ turns of the last oscillator to return. A localized Hamiltonian then changes the second return phase by one integer, including its curvature correction. The construction implements the synchronization idea of [KAM tori are no more than sticky](https://webusers.imj-prg.fr/~bassam.fayad/FaSa_FinalD.pdf) in an autonomous elliptic equilibrium. It is independent of the qualitative analytic instability construction in [arXiv:2609.03722](https://arxiv.org/abs/2609.03722).

## Reproduction

Run from the directory containing these four files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses only Python's standard library, in one process and one thread, with no network calls or data files. All arithmetic is integral, rational, polynomial, or rational interval arithmetic. [verification_output.txt](verification_output.txt) contains the expected stdout. A byte comparison can be run with

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The checker runs nine groups and requires 15 altered certificates to fail at their named conditions. Section 11 of the proof gives the inputs for the exact cubic-field example. The verifier certifies an entire segment of $2^{121}$ kicks by algebraic recurrence and monotonicity. Initial squared radius is below $0.001594$ and final squared radius exceeds $0.041955$. The checks also cover a nonlinear resonant sheet and parameter inequalities in the averaging arguments. The analysis and infinite-scale conclusions require expert review.

## Public status check

On 2026-12-30 the [live page](https://openrsi.foundation/openrsi-physics/commons/p/PC-015848/) displayed **open**, with the card's own last check dated 2026-12-19. Searches of public issues and pull requests, including closed items, returned no matches for [PC-15848](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-15848%22), [PC-015848](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-015848%22), [PC-0015848](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0015848%22) or [the distinctive title phrase](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22doubly+exponential+confinement%22). These are time-specific search results. They do not establish priority or independent validation.

