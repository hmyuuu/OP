# [New problem] How precisely can N uses teach an unknown three-outcome quantum measurement?

### Field

Quantum estimation and quantum measurement — learning (storage and retrieval) of an unknown projective measurement.

### Statement

A black box performs an unknown projective measurement on a $d$-level system. The measurement is $P_U=\{U|i\rangle\langle i|U^\dagger\}_{i=0}^{d-1}$, and $U$ is Haar random. The box takes in a quantum system and gives out only the classical outcome $i$.

You may use the box $N$ times. The uses may be adaptive. You may use entangled inputs, quantum memory, and any processing between uses. Then the box is taken away. A new state arrives, and you must measure it as the box would have done. Your replacement is a measurement $\{Q_i\}$. Its score is

```math
F=\frac1d\sum_{i=0}^{d-1}\operatorname{Tr}\!\left(U|i\rangle\langle i|U^\dagger\,Q_i\right),
```

averaged over $U$ and over all randomness in the procedure. Let $F_d(N)$ be the best possible average score.

**Determine the constant for three outcomes:**

```math
C_3=\lim_{N\to\infty}N^2\,\bigl(1-F_3(N)\bigr).
```

If the limit does not exist, determine the lower and upper limits.

A full answer gives the value, as a closed form or as the solution of an explicit eigenvalue problem, with a proof of both bounds. A proved improvement of either side of the bracket below is a partial result.

### Best known result

The scaling is known. For every fixed $d$, $1-F_d(N)=\Theta(1/N^2)$ [1]. The constant is not given there.

| Case | Value of $\lim N^2(1-F)$ | Source |
|---|---|---|
| $d=2$, all uses in parallel | $2\pi^2/3\approx 6.580$ | upper bound from [1]; matching lower bound new here |
| $d=2$, adaptive uses | $j_0^2\approx 5.783$ | new here |
| $d=3$, adaptive uses | **between $\tfrac43 j_0^2\approx 7.711$ and $\tfrac{14}{3}\pi^2\approx 46.06$** | new here, using [1] and [3] |

Here $j_0\approx2.405$ is the first zero of the Bessel function $J_0$. The new results have proofs in `sources.md`. They have not been peer reviewed.

**What the literature says.**
- Bisio et al. [2] posed the learning task. They solved $N=1$ and $N=2$, and they showed that the best $N=3$ scheme must be sequential. They name the scaling with $N$ as the obvious next question.
- Lewandowska et al. [1] settled the power of $N$. They write that "a general optimal scheme N → 1 of measurement learning still remains an open problem, even for low-dimensional quantum systems."
- Lewandowska and Kukulski [4] computed qubit values up to $N=5$ and allowed indefinite causal order. They again give only the $\Theta(1/N^2)$ law.

**Where the bracket for $d=3$ comes from.**
- *Lower end.* Any qutrit learner gives a qubit learner for each pair of outcomes. Adding the three pairs gives $1-F_3(N)\ge\frac43\,(1-F_2(N))$.
- *Upper end.* A port-based teleportation protocol gives a parallel learner [1]. Its error constant is a Laplace eigenvalue on a triangle [3]. For $d=3$ that triangle has angles 30°, 60° and 90°, and an explicit wave gives $56\pi^2/9$. The change of score multiplies this by $3/4$.

**Why the qubit solution does not carry over directly.** For a qubit, a rough first estimate of the axis lets the learner prepare states whose spin component along that axis is close to zero. This removes the gap between a measurement box and a unitary box, and one radial equation remains. For a qutrit, there are two weights instead of one. Most weights also occur more than once in a representation, so the learner must choose a vector inside each weight space. I do not know the best choice.

### Why it matters

Many experiments use a detector whose exact measurement basis is unknown. This problem asks for the ultimate precision with which a limited number of uses can fix that basis for later use. The constant decides which strategy is best, because all good strategies share the same $1/N^2$ law [1].

The qubit case shows that the constant carries real information. There, adaptive uses lower the error by a factor $3j_0^2/(2\pi^2)\approx0.879$ compared with the best parallel scheme. The qutrit is the first case where the outcomes do not reduce to one direction in space.

### How an answer can be checked

- **Upper bound on $C_3$:** an explicit family of learners and a proof of its error. For fixed small $N$, a program can compute the score of such a learner by linear algebra.
- **Lower bound on $C_3$:** a proof that holds for all adaptive learners. For fixed $N$, a dual-feasible point of the learning semidefinite program is a finite certificate. The step $N\to\infty$ needs a proof.
- **Value:** both proofs together. This needs expert review or a Lean proof. A numerical fit to small $N$ is not enough.

`python3 -I -B verify_proposal.py` needs only the Python standard library and takes a few seconds. It checks:
- the qubit formula against a brute-force Haar average for $N=1,2$;
- the parallel optimum for $N=1,\dots,5$ against the table published in [4];
- two-sided numerical bounds that approach both qubit constants;
- the arithmetic behind both ends of the $C_3$ bracket;
- wrong inputs and wrong claims, which must be rejected.

With `--candidate FILE` it screens a claimed bracket for consistency with the known one. The format is in `sources.md`, Section 8. The program does not determine $C_3$, and passing the screen is not a proof.

### Sources

1. P. Lewandowska, R. Kukulski, Ł. Pawela and Z. Puchała, [Storage and retrieval of von Neumann measurements](https://doi.org/10.1103/PhysRevA.106.052423), *Physical Review A* **106**, 052423 (2022). Read as [arXiv:2204.03029v2](https://arxiv.org/abs/2204.03029). Theorem 1 gives the scaling. Section I contains the quoted statement. Section IV B gives the qubit port-based fidelity.
2. A. Bisio, G. M. D'Ariano, P. Perinotti and M. Sedlák, [Quantum learning algorithms for quantum measurements](https://doi.org/10.1016/j.physleta.2011.08.002), *Physics Letters A* **375**, 3425–3434 (2011). Read as [arXiv:1103.0480v2](https://arxiv.org/abs/1103.0480). The scaling question is in Section VI.
3. M. Christandl, F. Leditzky, C. Majenz, G. Smith, F. Speelman and M. Walter, [Asymptotic performance of port-based teleportation](https://doi.org/10.1007/s00220-020-03884-0), *Communications in Mathematical Physics* **381**, 379–451 (2021). Read as [arXiv:1809.10751](https://arxiv.org/abs/1809.10751). Theorem 1.4 is used here. The conclusion lists the dependence of the related teleportation constant on $d$ as an open problem.
4. P. Lewandowska and R. Kukulski, [Storage and retrieval of von Neumann measurements via indefinite causal order structures](https://doi.org/10.1103/PhysRevA.110.042422), *Physical Review A* **110**, 042422 (2024). Read as [arXiv:2405.11202v1](https://arxiv.org/abs/2405.11202). Source of the table for $N\le5$.

I found no source that gives $C_3$ or either qubit constant for this task (searched 29 December 2026). The literature audit is in `sources.md`, Section 7.

### Materials

Supplied with this proposal, not yet published: `sources.md` (proofs, literature audit, candidate format), `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`.

### Tools used

Claude Code (`claude-opus-5-6`), web and arXiv searches, Crossref, Semantic Scholar, OpenAlex, GitHub API, Poppler, NumPy and SciPy for exploratory numerics, Python 3 standard library for the verifier.

### AI trajectory

Not yet exported. The literature search, duplicate screening, derivations, numerics and text were produced in one Claude Code session, which can be exported and redacted before submission.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
