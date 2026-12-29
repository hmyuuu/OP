# [New problem] How long must a spin correlation be before Bell-pair measurements stop being the best way to read it?

### Field

Quantum measurement, quantum estimation and tomography — optimal single-copy measurements for many-body spin correlations.

### Statement

Take a long chain of qubits. We want to estimate correlations of $k$ neighbouring spins, such as $\langle X_1Z_2Z_3Y_4\rangle$. We do not know in advance which one will be needed. So one randomized measurement scheme must work for every position on the chain and for all $3^k$ choices of $X$, $Y$, $Z$. Each copy of the state is measured on its own.

This task reduces to a question about one pure state $|\psi\rangle$ of the chain. A **window** $W$ is a set of $k$ neighbouring sites. Let

```math
A_W(\psi)=\sum_{P\in\{X,Y,Z\}^{\otimes k}}\langle\psi|P_W|\psi\rangle^2,
\qquad
E_k=\lim_{N\to\infty}\ \max_{|\psi\rangle}\ \frac1N\sum_{W}A_W(\psi),
```

where $N$ is the number of sites and the sum is over all windows. The best worst-case Fisher information per copy about an unknown correlation is exactly $E_k/3^k$ (proof in `sources.md`, Section 1). A larger $E_k$ means fewer copies.

For even $k$, a chain of neighbouring Bell pairs gives $B_k=\tfrac12\,3^{k/2}$. In the laboratory this means: measure neighbouring qubits in Bell bases, with random local rotations and a random choice between the two pairings.

**Find the smallest even $k$ for which $E_k>B_k$.** Call it $k_*$.

The results below show that $k_*$ is **10, 12, 14 or 16**. A full answer gives $k_*$ with proof. Deciding $k=10$, $12$ or $14$ alone, in either direction, is a partial result.

### Best known result

| $k$ | Bell pairs $B_k$ | What is known about $E_k$ | Bell pairs optimal? |
|---|---|---|---|
| 2, 4, 6, 8 | 1.5, 4.5, 13.5, 40.5 | $E_k=B_k$ | **yes** |
| 10 | 121.5 | $121.5\le E_{10}\le125$ | **open** |
| 12 | 364.5 | $E_{12}\ge364.5$ | **open** |
| 14 | 1093.5 | $E_{14}\ge1093.5$ | **open** |
| 16 | 3280.5 | $E_{16}\ge3469.5$ | **no** |

All entries are new here. They have exact proofs or certificates in `sources.md` and `verify_proposal.py`. They have not been peer reviewed.

**What the literature says.** Ippoliti [1] compared Bell and GHZ measurements for this kind of task. For strings that fit the chosen blocks, Bell pairs need about $3^{k/2}$ copies, and large GHZ blocks need about $(3/2)^k$. But larger blocks fit fewer strings. The paper lists this trade-off and suggests a search for better many-body entangled bases as a future direction. It does not give the optimum when every position must be covered. That sharper question is posed here.

**Why the answer is not obvious.**
- A GHZ block of $k$ qubits reads one window very well, but only one window in $k$ fits it. Bell pairs read every second window.
- At $k=16$ a mixture wins. Repeat the pattern Bell, Bell, GHZ$_{10}$, Bell. Its average is $3469.5$, which is 5.8% above Bell pairs. GHZ$_{16}$ blocks alone give only $2048.5$.
- For $k=10,12,14$, I checked all other patterns of GHZ blocks with period at most $k$. All are worse than Bell pairs. A random search over more general stabilizer states also found nothing better. This is not a proof.
- For $k\le8$, a bound from anticommuting operators [4] settles the question. At $k=10$ the same bound, with 10 windows on 19 sites, stops at about $124.92$ (numerical optimum). So a new idea or a stronger bound is needed there.

### Why it matters

Entangling measurements can greatly reduce the number of copies needed for many-body correlations. Bell-basis readout needs only one layer of two-qubit gates. GHZ readout needs deeper circuits or extra qubits [1]. The value of $k_*$ says how far the simple method is truly optimal, and when more entanglement in the detector starts to help.

By a theorem of Chen, Gong and Ye [3], this kind of max–min quantity also fixes the number of copies needed by any protocol without quantum memory, up to a logarithmic factor.

### How an answer can be checked

- **Bell pairs are not optimal at some $k$:** give a repeating stabilizer state as a list of Pauli generators. The program computes its exact average and compares it with $B_k$. A non-stabilizer state also counts, with a rigorous numerical bound.
- **Bell pairs are optimal at some $k$:** give a dual certificate in rational numbers, or a written proof. The program accepts certificates of the type used here for $k=6$ and $8$. Stronger types need their own checker.
- **Value of $k_*$:** a state at $k_*$, plus an optimality proof for every smaller open $k$.

`python3 -I -B verify_proposal.py` needs only the Python standard library and takes a few seconds. It checks:
- the definitions, against amplitudes and an explicit list of measurement settings;
- the Bell-pair values and the better state at $k=16$;
- the exact certificates for $k=2,4,6,8$ and the bound $E_{10}\le125$;
- wrong certificates, invalid states and false claims, which must be rejected.

With `--candidate FILE` it checks a claimed state or certificate. The format is in `sources.md`, Section 7.

### Sources

1. M. Ippoliti, [Classical shadows based on locally-entangled measurements](https://doi.org/10.22331/q-2024-03-21-1293), *Quantum* **8**, 1293 (2024). Read as [arXiv:2305.10723v3](https://arxiv.org/abs/2305.10723). Section 4 treats GHZ bases. Section 5.1 describes the trade-off, and Section 5.3 the future directions.
2. M. Ippoliti, Y. Li, T. Rakovszky and V. Khemani, [Operator relaxation and the optimal depth of classical shadows](https://doi.org/10.1103/PhysRevLett.130.230403), *Physical Review Letters* **130**, 230403 (2023). Read as [arXiv:2212.11963](https://arxiv.org/abs/2212.11963). Neighbouring-spin strings with random shallow circuits, at a cost of about $k\,2^k$.
3. S. Chen, W. Gong and Q. Ye, [Optimal tradeoffs for estimating Pauli observables](https://doi.org/10.1109/FOCS61266.2024.00072), *2024 IEEE 65th Annual Symposium on Foundations of Computer Science (FOCS)*, 1086–1105 (2024). Read as [arXiv:2404.19105v2](https://arxiv.org/abs/2404.19105). Theorem 3 is used here.
4. C. de Gois, K. Hansenne and O. Gühne, [Uncertainty relations from graph theory](https://doi.org/10.1103/PhysRevA.107.062211), *Physical Review A* **107**, 062211 (2023). Read as [arXiv:2207.02197](https://arxiv.org/abs/2207.02197). The Lovász-number bound on sums of squared expectation values.
5. F. Huber, C. Eltschka, J. Siewert and O. Gühne, [Bounds on absolutely maximally entangled states from shadow inequalities, and the quantum MacWilliams identity](https://doi.org/10.1088/1751-8121/aaade5), *Journal of Physics A* **51**, 175301 (2018). Read as [arXiv:1708.06298](https://arxiv.org/abs/1708.06298). The shadow inequalities used for $k=2$ and $4$.

I found no source that gives $E_k$ or $k_*$ (searched 29 December 2026). The literature audit is in `sources.md`, Section 6.

### Materials

- `proposal.md` — this text
- `sources.md` — proofs, literature audit and `--candidate` format
- `duplicate_check.md` — catalog and GitHub issue screen
- `verify_proposal.py` — standalone verifier with embedded certificates
- `verification_output.txt` — its exact output

A pinned public link will be added when the files are published.

### Tools used

- **AI harness and model:** Claude Code (`claude-opus-5-6`) for the literature search, duplicate screen, derivations, numerical exploration and verifier.
- **Libraries and services:** Python 3 standard library (verifier); NumPy, SciPy/HiGHS, CVXPY and Clarabel (exploration only); a small C program (random stabilizer search); Poppler; Crossref, arXiv, OpenAlex, Semantic Scholar and the GitHub REST API.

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
