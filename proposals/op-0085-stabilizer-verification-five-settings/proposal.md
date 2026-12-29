# [New problem] How few qubits can need five measurement settings to verify a stabilizer state?

### Field

Quantum information — quantum measurement (fewest local settings that verify an entangled state)

### Statement

A **stabilizer state** on $n$ qubits is fixed by $2^n$ commuting signed Pauli strings, its stabilizers. A **setting** chooses one Pauli axis, $X$, $Y$ or $Z$, for each qubit. All qubits are then measured along their axes. A setting **reads** a stabilizer if, on every qubit, the stabilizer has either the identity or the chosen axis.

A list of settings **verifies** the state if the stabilizers they read generate all $2^n$ stabilizers. This is exactly the condition for a test that always accepts the target state and rejects every orthogonal state with nonzero probability. Settings are fixed in advance.

Let $s(\psi)$ be the smallest number of settings that verifies $\psi$. Let $n_k$ be the smallest number of qubits on which some stabilizer state has $s(\psi)\ge k$.

**Is $n_5\le 28$?** In words: does some stabilizer state of at most 28 qubits need five settings? The full goal is the exact value of $n_5$.

**Equivalent form.** Every stabilizer state is a graph state up to single-qubit Clifford gates, which do not change $s$. Let $A$ be the adjacency matrix over $\mathbb F_2$. A setting reads the vectors $x\in\mathbb F_2^n$ with $x_i=0$ where the axis is $Z$, $(Ax)_i=0$ where it is $X$, and $(Ax)_i=x_i$ where it is $Y$. These vectors form a space. Its dimension is the **rank** of the setting. The question asks for a graph on at most 28 vertices where no four such spaces span $\mathbb F_2^n$.

### Best known result

| Settings needed | Fewest qubits | State |
|---|---|---|
| 2 | 2 | Bell pair |
| 3 | 5 | five-qubit ring |
| 4 | **10** (computed here) | two pentagons, every vertex of one joined to every vertex of the other |
| 5 | **18 to 29** (here) | the Paley graph on 29 vertices needs five |

- **Published status.** Dangniam, Han and Zhu [1] solve all states up to seven qubits. Three settings are enough there. They then ask: "What are the generic and maximum values" of this number for graphs of $n$ vertices? Li et al. [2] settle the generic value in a December 2026 preprint. It grows as $\sqrt{n/(2\log_2 3)}\approx0.56\sqrt n$. For the maximum they prove an upper bound of $(1+o(1))\,n/\log_2 n$. I found no published value of $n_4$ or $n_5$.
- **Upper bound 29 (proof here, checked exactly).** Join one more vertex to all 29 vertices of the Paley graph. In this 30-qubit state no setting has rank 8. Four settings therefore read at most $4\cdot7=28$ independent stabilizers. This rules out four settings on 30 qubits, and also on 29 after one vertex is deleted. Five explicit settings verify each state.
- **Lower bound 18 (exhaustive computation here).** Every state on at most 17 qubits can be verified with four settings. The search uses the published list of all 1,274,068 connected 12-qubit classes [3]. The reduction is proved in `sources.md`, Section 5.
- **The known example stops at 29.** Deleting a second vertex leaves a 28-qubit state that four settings verify.
- **Colouring does not answer the question.** Reference [1] conjectures that $s$ equals the smallest chromatic number among all locally equivalent graphs. This is false. Take four mutually joined vertices and give each two leaves. This 12-qubit state needs only three settings, but every equivalent graph needs four colours. The conjecture holds up to 11 qubits. A large chromatic number is therefore not evidence for five settings.

**Searches that found no example (not a proof).** A state must need five settings if every rank is below $n/4$. Every state on 15 or more qubits has a setting of rank at least 5, so this argument can work only from 21 qubits on. I tested it for 21 to 28 qubits on these graphs:

| Graphs on 21 to 28 vertices | Tested | With all ranks below $n/4$ |
|---|---|---|
| circulant graphs, with or without one vertex joined to all | all | 0 |
| Cayley graphs of $\mathbb Z_5^2$ and $\mathbb Z_3^3$, with or without such a vertex | all | 0 |
| random graphs with a cyclic symmetry of order 3 to 14 | 5.7 million | 0 |

The same circulant search on 29 vertices finds only the Paley graph. States with larger ranks were not excluded by these tests.

### Why it matters

Each new setting means that the measurement axes must be changed on the device. Reference [2] treats the number of settings as a key cost of verification, next to the number of copies. The value $n_5$ says up to which size four settings are enough for every stabilizer state, whatever its entanglement. It is also a first exact test of the worst case, where the known bounds $\sqrt n$ and $n/\log_2 n$ are far apart.

### How an answer can be checked

**Yes ($n_5\le28$).** Submit a graph on at most 28 vertices and a proof that no four settings verify it. The simplest proof is that every setting has rank below $n/4$. A finite search over settings decides this:

`python3 -I -B verify_proposal.py --candidate FILE`

For larger graphs this command names the matching run of `exhaustive_search.c`. If some rank is $n/4$ or more, a proof must exclude all lists of four settings. That is also a finite check.

**No ($n_5=29$).** Prove that four settings are enough for every stabilizer state on 28 qubits. Smaller states then follow by adding unentangled qubits. A computer proof can extend the reduction in `sources.md`, Section 5.

**Partial results.** Raise the lower bound above 18, or give an example with fewer than 29 qubits.

The default run uses only the Python standard library and takes about 20 seconds. It checks the small examples, the 29- and 30-qubit states, the counterexample to the colouring conjecture, and nine negative controls. It does not repeat the exhaustive lower bound, and it does not decide the question.

### Sources

1. N. Dangniam, Y.-G. Han and H. Zhu, [Optimal verification of stabilizer states](https://doi.org/10.1103/PhysRevResearch.2.043323), *Physical Review Research* **2**, 043323 (2020). Sections VII and VIII, read as [arXiv:2007.09713v1](https://arxiv.org/abs/2007.09713v1). Section VIII poses the question of the maximum.
2. C. Li, Y. Wu, Z. Li and H. Zhu, [Optimal Verification of Graph States with Minimal Measurement Settings](https://arxiv.org/abs/2612.17315v1), preprint (10 December 2026). Theorem 4 and Supplement S5.7 and S8.1.
3. L. E. Danielsen and M. G. Parker, [On the classification of all self-dual additive codes over GF(4) of length up to 12](https://doi.org/10.1016/j.jcta.2005.12.004), *Journal of Combinatorial Theory, Series A* **113**, 1351–1367 (2006). Read as [arXiv:math/0504522v4](https://arxiv.org/abs/math/0504522v4).

### Materials

- `sources.md` — proofs, the reduction behind the lower bound, literature audit, and the `--candidate` format
- `duplicate_check.md` — catalog and GitHub issue screen
- `verify_proposal.py` — standard-library verifier
- `exhaustive_search.c` — the exhaustive searches behind the lower bound
- `verification_output.txt` — exact output of the verifier

### Tools used

- **AI model and harness:** Claude Code (`claude-opus-5-6`) for the literature search, proofs, exhaustive searches, verifier and drafting.
- **Software:** Python 3 standard library (verifier); C (exhaustive searches); Crossref, OpenAlex, arXiv, the Internet Archive and the public GitHub API.

### AI trajectory

To be linked by the submitter.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
