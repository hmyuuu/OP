# OP-0026 · Cutoff for the stochastic sandpile on an interval

[Conjecture 5.4](https://arxiv.org/pdf/2612.07571v1#page=23) asks whether a randomly driven pile loses memory of its initial state in a short window compared with the time needed to mix. The [known bounds](https://arxiv.org/pdf/2612.07571v1#page=4) fix the scale at a linear number of additions. They leave the width of that transition unresolved.

**Assessment on 21 December 2026** — Ready to propose. The literature and Physics Commons searches found no resolution or duplicate. This is a local draft. Nothing was posted. The proposer identity and four personal confirmations are deliberately unfilled. The log summarizes the research. No session export was published.

| File | Purpose |
|---|---|
| [Proposal](proposal.md) | Issue title and all twelve form headings |
| [Sources](sources.md) | Direct primary PDF links, notation, equations and scope |
| [Screening log](log.md) | Live catalogue, GitHub and literature checks |
| [Verifier](verify_all.py) | Exact finite chains, document checks and deliberate failures |
| [Recorded run](verification_output.txt) | Complete stdout of the command below |

## Reproduce

Run from this directory with Python 3.8 or later. The code uses only the standard library. It needs no network access, random seed, data files or external solvers.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B verify_all.py --proposal proposal.md
python3 -I -B verify_all.py --proposal proposal.md | diff -u verification_output.txt -
```

The first command must exit successfully. The comparison should print nothing. With no arguments the program also checks an adjacent proposal if present. With the explicit option, a missing or invalid proposal fails. The script can run on its own for the numerical checks. The Markdown audit checks specific fields and formulas in this draft. It cannot establish that a source is real, check a future proof or infer contributor consent.

## What the calculation establishes

For each $m=2,3,4,5$, the code enumerates all stable starts and reachable unstable configurations. It solves the first-step equations for the law after stabilization using rational arithmetic. A finite system suffices because at most $m$ particles are present after one addition. From any unstable state, routing every jump left decreases the sum of particle positions until stabilization. The uniform positive chance of such a finite run in the finite state space ensures absorption. The code checks every legal site's equation against the resulting law.

Each interior addition kernel and two identity kernels enter the transition matrix with weight $1/(m+1)$ each. The program solves for the stationary probabilities, checks invariance, then computes the TV maximum over all starting states through the first $1/4$ crossing. It tests the empty-start identity and particle-count bounds throughout that range. The $1/4$ and $3/4$ thresholds are illustrative.

| Right sink $m$ | Interior sites | First time at or below $1/4$ | First time at or below $3/4$ | Ratio |
|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 0 | Undefined |
| 3 | 2 | 2 | 1 | 2 |
| 4 | 3 | 4 | 1 | 4 |
| 5 | 4 | 5 | 2 | $5/2$ |

With one interior site the two sink choices leave the state alone and the interior choice flips it. The stationary law is uniform, so the distance starts at $1/2$ and drops to $1/6$ after one step. This explains the zero denominator. The choice to count time from zero does not affect the limit.

With two interior sites, start an avalanche from $(2,0)$. In one toppling the outcomes are $(0,0)$, $(0,1)$ and $(0,2)$ with probabilities $1/4,1/2,1/4$. From $(0,2)$ the reflected rule applies. Eliminating the return of probability $1/16$ gives absorption probabilities $(1/3,8/15,2/15,0)$ in state order $00,01,10,11$. This checks the independent jumps and repeated topplings separately from the general solver.

The small examples do not test convergence as $m$ grows. Only an asymptotic proof or disproof settles the question.
