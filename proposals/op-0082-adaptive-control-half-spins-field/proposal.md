# [New problem] How much sooner can adaptive control find which half of n spins feels a field?

### Field

Quantum metrology, quantum control and quantum measurement — perfect identification of faulty qubits with fixed or adaptively controlled entangled probes.

### Statement

There are $n$ spins, with $n$ even. A known magnetic field acts on exactly half of them. We do not know which half. The other spins feel nothing. The task is to find the affected half **with certainty**, in the shortest exposure time.

In formulas, the hidden set $x\subset\{1,\dots,n\}$ has $|x|=n/2$, and the field is

```math
H_x=\tfrac12\sum_{a\in x}Z_a .
```

One unit of time turns an affected spin by one radian. The experimenter may use:

- any entangled probe state of the $n$ spins and any number of idle ancilla qubits;
- arbitrarily fast control operations at any time during the exposure, on spins and ancillas. The controls do not depend on $x$;
- any final measurement.

Let $T(n)$ be the smallest exposure time that allows perfect identification (the infimum over all such strategies).

**Find the limit**

```math
c=\lim_{n\to\infty}\sqrt n\,\bigl(\pi-T(n)\bigr),
```

**and prove that it exists.** Time $\pi$ is the natural reference: with that exposure, unentangled spins already give the answer.

A partial result is to decide whether adaptive control saves time of order $1/\sqrt n$ at all. That means proving $\pi-T(n)\ge \varepsilon/\sqrt n$ for some constant $\varepsilon>0$ and all large $n$, or proving that $\sqrt n\,(\pi-T(n))\to0$.

### Best known result

**Without control during the exposure, the answer is known exactly.** Prepare a probe, wait, measure. The shortest time is

```math
T_{\rm fixed}(n)=\pi\Bigl(1-\frac1n\Bigr).
```

So a fixed probe saves only $\pi/n$, and $\sqrt n$ times this saving goes to zero.

**With control, much more time can be saved, at least for small $n$.** All times are given as rotation angles in degrees.

| $n$ | Proved lower bound on $T(n)$ | Certified adaptive protocol | Numerical estimate of $T(n)$ | Best fixed probe | $\sqrt n\,(\pi-T)$ from the estimate |
|---|---|---|---|---|---|
| 2 | 90 | 90 | 90 | 90 | 2.221 |
| 4 | 116.11 | 119.71 | 118.75 | 135 | 2.138 |
| 6 | 120.00 | 131.70 | 130.38 | 150 | 2.121 |
| 8 | 129.48 | 138.31 | 137.15 | 157.5 | 2.115 |
| 10 | 131.81 | 143.05 | 141.76 | 162 | 2.111 |
| 12 | 136.98 | — | 145.14 | 165 | 2.108 |

**For large $n$** the proved range is

```math
\frac{\pi}{n}\ \le\ \pi-T(n)\ \le\ 2\arcsin\frac{1}{\sqrt{n/2+1}},
\qquad\text{so}\qquad 0\le c\le 2\sqrt2\approx2.83\ \text{ if the limit exists}.
```

The numbers suggest $c\approx2.1$. This is not a proof, and $n\le12$ is small.

These results are new to my knowledge. Proofs are in `sources.md`. They have not been peer reviewed. The certified protocols are checked in exact arithmetic. The numerical estimates come from a semidefinite program with 16 to 32 control steps. They are not certified.

**What the literature says.**
- Skotiniotis et al. [1] solved the case of **one** faulty device among $n$, probed once. Perfect identification becomes possible at a threshold angle. For even $n$ this angle is $2\arccos(1/\sqrt n)\approx\pi-2/\sqrt n$. They restrict to a single query, "as opposed to the more general multi-querying adaptive strategies". They name faulty devices that act in sequence on the same system as an interesting extension.
- Llorens et al. [2] treated $k$ anomalies in a row of known quantum **states**. There is no exposure time to optimize.
- Ali and Hillery [3] let several detectors of a sensor network fire, with single-shot probes. They do not treat control during the exposure or a threshold time.
- Llorens et al. [4] (preprint) treated $k$ devices with an **unknown** fault, each used once. Their numerics for small $n$ show no gain from adaptive strategies. For a known field that acts over time, the table above shows a clear gain.

**Why the answer is not obvious.**
- **Finding half can be faster than finding one.** For $n=4,6,8,10$ the certified time to find the affected half is shorter than the optimal time to find a *single* affected spin among $n$ (120°, 131.81°, 138.59°, 143.13°). There are up to 252 possible answers instead of 10.
- For one affected spin and even $n$, control does not help at all (`sources.md`, Section 3). For half of the spins it does. So the known one-fault argument does not carry over.
- The lower bound comes from giving away all affected spins except one. It ignores most of the difficulty.
- The certified protocols were found by computer for each $n$. I have no pattern that extends to all $n$.

### Why it matters

Finding which qubits of a device feel a stray field is a basic diagnostic task [1,3]. The answer says what fast control adds beyond the best entangled probe. If $c>0$, control improves the time saving from order $1/n$ to order $1/\sqrt n$. If $c=0$, the gain seen in small devices fades.

### How an answer can be checked

- **Better protocol for a given $n$:** submit it as a JSON list of integer vectors. The program checks it in exact arithmetic and prints the time. The format is in `sources.md`, Section 6. This tests single values of $n$. It does not settle the limit.
- **Lower bound on $c$:** a protocol for every large $n$, with a proof. Its small-$n$ members can be tested with the program.
- **Upper bound on $c$:** a written proof that no strategy is faster. The two bounds must agree for a full answer.

`python3 -I -B verify_proposal.py` needs only the Python standard library and takes about a second. It checks:
- the fixed-probe threshold for $n=2,\dots,12$, just above and just below $\pi(1-1/n)$;
- the four certified adaptive protocols, in exact integer arithmetic;
- the protocol for $n=4$ a second time, by a direct average over all relabellings of the spins;
- the inequality behind the lower bound, on random and on extremal examples;
- damaged protocols and false claims, which must be rejected.

### Sources

1. M. Skotiniotis, S. Llorens, R. Hotz, J. Calsamiglia and R. Muñoz-Tapia, [Identification of malfunctioning quantum devices](https://doi.org/10.1103/PhysRevResearch.6.033329), *Physical Review Research* **6**, 033329 (2024). Read as [arXiv:1808.02729v3](https://arxiv.org/abs/1808.02729v3). Section on unitary devices, and conclusions.
2. S. Llorens, G. Sentís and R. Muñoz-Tapia, [Quantum multi-anomaly detection](https://doi.org/10.22331/q-2024-08-28-1452), *Quantum* **8**, 1452 (2024). Read as [arXiv:2312.13020v2](https://arxiv.org/abs/2312.13020v2).
3. N. Ali and M. Hillery, [Discrete-outcome sensor networks. II. Multiple detection events and grouping detectors](https://doi.org/10.1103/PhysRevA.110.012619), *Physical Review A* **110**, 012619 (2024). Read as [arXiv:2407.20435](https://arxiv.org/abs/2407.20435).
4. S. Llorens, A. Diebra, M. Sedlák and R. Muñoz-Tapia, [Exact identification of unknown unitary processes](https://arxiv.org/abs/2605.04981), arXiv:2605.04981v1 (6 May 2026, preprint).

None of these sources states the limit $c$ as an open problem. Source [1] poses the task and names repeated use as an extension. The sharper question is posed here. I found no source that gives $T(n)$ or $c$ (searched 29 December 2026). The literature audit is in `sources.md`, Section 5.

### Materials

- `proposal.md` — this text
- `sources.md` — proofs, numerical method, literature audit and `--candidate` format
- `duplicate_check.md` — catalog and GitHub issue screen
- `verify_proposal.py` — standalone verifier with embedded protocols
- `verification_output.txt` — its exact output

A pinned public link will be added when the files are published.

### Tools used

- **AI harness and model:** Claude Code (`claude-opus-5-6`) for the literature search, duplicate screen, derivations, numerical exploration and verifier.
- **Libraries and services:** Python 3 standard library (verifier); NumPy, SciPy/HiGHS, CVXPY and Clarabel (exploration only); Poppler; Crossref, arXiv, OpenAlex, Semantic Scholar and the GitHub REST API.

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
