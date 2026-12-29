# [New problem] How rarely can N photons miss a drift when they watch three or more phases at once?

### Field

Quantum metrology and quantum measurement — Heisenberg-limited monitoring of several optical phases with one shared photon budget.

### Statement

An interferometer has $d$ signal arms and one reference arm. We watch the $d$ phases with $N$ photons. An alarm must sound if any phase has drifted by at least $\delta$. It should stay silent if nothing has moved. How small can the chance of a missed alarm be?

In formulas, one photon passing through the network feels

```math
U_\theta=\mathrm{diag}\bigl(1,e^{i\theta_1},\dots,e^{i\theta_d}\bigr).
```

The experimenter may use:

- any entangled state of the $N$ photons and any number of ancillas;
- all photons at once, or one after another with any control operations in between;
- any final measurement with the two outcomes "silent" and "alarm".

The strategy must satisfy $P(\mathrm{silent}\mid\theta=0)\ge\tfrac12$. The value $\tfrac12$ is not important. Let $\varepsilon_d(N,\delta)$ be the smallest possible worst-case missed-alarm probability,

```math
\varepsilon_d(N,\delta)=\inf_{\mathrm{strategies}}\ \max_{\theta:\ \max_i|\theta_i|\ge\delta}P(\mathrm{silent}\mid\theta),\qquad \theta_i\in(-\pi,\pi].
```

Take many photons at a fixed product $X=N\delta$, and then make $X$ large. The miss probability falls as $e^{-\kappa_dX}$, with

```math
\kappa_d=\lim_{X\to\infty}\ \lim_{N\to\infty}\ -\frac1X\ln\varepsilon_d(N,X/N).
```

**Find $\kappa_d$ for every $d\ge3$, and prove that the limit exists.** In particular, prove or disprove

```math
\kappa_d=\frac{2}{L_d},\qquad L_d=\min_{0<u<\pi/(2d)}\bigl[\tan(du)+\cot u\bigr].
```

I can prove this formula for $d=1$ and $d=2$, and the inequality $\kappa_d\le2/L_d$ for every $d$. The first open case is $d=3$. Solving $d=3$ alone is a good partial result.

### Best known result

**One phase.** $\kappa_1=1$. This agrees with the tail exponent that Imai and Hayashi [1] derived for estimating one phase.

**Two phases.** The rate is set by the golden ratio $\varphi=(1+\sqrt5)/2$:

```math
\kappa_2=2\varphi^{-5/2}\approx0.6006 .
```

Two separate one-phase probes with $N/2$ photons each reach only $0.5$.

**Three or more phases.** There is a gap. The numbers are proved bounds, rounded outward.

| $d$ | Separate probes, $1/d$ | Proved lower bound on $\kappa_d$ | Proved upper bound, $2/L_d$ |
|---|---|---|---|
| 1 | 1 | 1 | 1 |
| 2 | 0.5 | $2\varphi^{-5/2}$ | $2\varphi^{-5/2}$ |
| 3 | 0.3333 | 0.4377 | 0.4502 |
| 4 | 0.2500 | 0.3470 | 0.3662 |
| 5 | 0.2000 | 0.2886 | 0.3112 |
| 10 | 0.1000 | 0.1594 | 0.1842 |

**Many phases.** Sharing the photons multiplies the rate of separate probes by $d\kappa_d$. For large $d$ this factor lies between $2$ and $\pi$. The conjecture says it tends to $\pi$.

If the limits are not known to exist, the lower bounds hold for the lower limit and the upper bounds for the upper limit.

These results are new to my knowledge. Proofs are in `sources.md`. They have not been peer reviewed.

**Numerical evidence for the conjecture.** I computed the smallest failure probability of a closely related task: estimate all $d$ phases, and fail if any error exceeds $\delta$. This is an eigenvalue problem. The extrapolated rates are:

| $d$ | Extrapolated rate | $2/L_d$ | Lower bound above |
|---|---|---|---|
| 2 | 0.6025 | 0.6006 (exact) | 0.6006 |
| 3 | 0.4512 | 0.4502 | 0.4377 |

For $d=2$ the extrapolation is 0.3 % too high. For $d=3$ it is 0.2 % above the conjectured value and 3 % above the lower bound. This is not a proof. The extrapolation has no certified error.

**What the literature says.**

- Imai and Hayashi [1] treat one phase. They show that the probe with the smallest variance does not have the smallest tail probability. They do not treat several phases.
- Górecki and Demkowicz-Dobrzański [2] use the same photon-sharing model. They find the total **variance** for many phases. Sharing helps by a constant factor, about $\pi^2/2\approx4.9$ for the strategy they give. They do not treat the chance of a large error.
- Humphreys et al. [3] introduced the photon-sharing problem for several phases. They use the quantum Fisher information, which also does not control rare large errors.

**Why the answer is not obvious.**

- The lower bound uses a function built from an ellipsoid. For $d=2$ an ellipse is enough. For $d=3$ the best ellipsoid of this symmetric type stops at 0.4377.
- The upper bound follows a special curve through the space of complex phases. The curve is the best one I found. I cannot prove that no better curve exists for $d\ge3$.
- I tried polynomial constructions that would match the curve for $d=3$. The simple ones fail. `sources.md`, Section 6, lists them.

### Why it matters

A monitor is judged by the drift that it misses, not by its variance. Clocks, gravitational-wave detectors and phase-imaging systems follow several phases with a limited photon number. The rate $\kappa_d$ says how many photons a given level of safety costs. It also separates two effects of entanglement: the known gain in variance and the gain in reliability.

### How an answer can be checked

- **Disproof by a better curve:** submit the curve as a JSON file with rational numbers. The program checks it exactly and prints the upper bound on $\kappa_d$ that it proves. A value below $2/L_d$ disproves the conjecture. The format is in `sources.md`, Section 7.
- **Better lower bound:** give a family of strategies, or the wave functions behind them, with a proof of the rate. Any rate above 0.4377 for $d=3$ is progress.
- **Proof of the conjecture:** strategies whose rate reaches $2/L_d$. The matching upper bound is already in `sources.md`. This part needs a written proof.

`python3 -I -B verify_proposal.py` needs only the Python standard library and takes about a second. It checks:

- the golden-ratio value for $d=2$, in exact arithmetic;
- every lower and upper bound in the first table, with exact rational certificates;
- the curve checker on rounded regular curves for $d=2,3,4$;
- the inequality behind the upper bound on three explicit functions;
- the estimation eigenvalue for small $N$;
- eight wrong claims, which must be rejected.

### Sources

1. H. Imai and M. Hayashi, [Fourier analytic approach to phase estimation in quantum systems](https://doi.org/10.1088/1367-2630/11/4/043034), *New Journal of Physics* **11**, 043034 (2009). Read as [arXiv:0810.5602v1](https://arxiv.org/abs/0810.5602v1), Section V.
2. W. Górecki and R. Demkowicz-Dobrzański, [Multiple-Phase Quantum Interferometry: Real and Apparent Gains of Measuring All the Phases Simultaneously](https://doi.org/10.1103/PhysRevLett.128.040504), *Physical Review Letters* **128**, 040504 (2022). Read as [arXiv:2107.10863v3](https://arxiv.org/abs/2107.10863v3), main text.
3. P. C. Humphreys, M. Barbieri, A. Datta and I. A. Walmsley, [Quantum Enhanced Multiple Phase Estimation](https://doi.org/10.1103/PhysRevLett.111.070403), *Physical Review Letters* **111**, 070403 (2013). Read as [arXiv:1307.7653v1](https://arxiv.org/abs/1307.7653v1), abstract and introduction.
4. F. Lárusson and R. Sigurdsson, [The Siciak–Zahariuta extremal function as the envelope of disc functionals](https://doi.org/10.4064/ap86-2-8), *Annales Polonici Mathematici* **86**, 177–192 (2005). Read as [arXiv:math/0504471v3](https://arxiv.org/abs/math/0504471v3), introduction and Theorem 1. It shows, for a related polynomial problem on open sets, that curves of this kind give the exact answer.

None of these sources states the question about $\kappa_d$. Source [2] sets the model and asks how much joint measurement gains. Source [1] sets the tail-probability criterion for one phase. The question that combines them is posed here. I found no source that gives $\kappa_d$ for $d\ge2$ (searched 29 December 2026).

### Materials

- `proposal.md` — this text
- `sources.md` — proofs, numerical method, literature audit and `--candidate` format
- `duplicate_check.md` — catalog and GitHub issue screen
- `verify_proposal.py` — standalone verifier
- `verification_output.txt` — its exact output

A pinned public link will be added when the files are published.

### Tools used

- **AI harness and model:** Claude Code (`claude-opus-5-6`) for the literature search, duplicate screen, derivations, numerical exploration and verifier.
- **Libraries and services:** Python 3 standard library (verifier); NumPy and SciPy/HiGHS (exploration only); Poppler; Crossref, arXiv, web search and the GitHub API.

### AI trajectory

To be linked when the files are published.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
