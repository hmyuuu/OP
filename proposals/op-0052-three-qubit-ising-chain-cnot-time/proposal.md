# [New problem] What is the fastest CNOT between the end qubits of a three-qubit Ising chain?

### Field

Quantum control — time-optimal synthesis of quantum gates with a fixed coupling and fast local pulses.

### Statement

Three qubits form a chain. Only neighbours interact, through the fixed Hamiltonian

```math
H_c=\frac{\pi J}{2}\left(Z_1Z_2+Z_2Z_3\right),\qquad J>0 .
```

Any one-qubit Hamiltonian may be applied to each qubit. Its strength is unlimited and it may vary in time. Instantaneous one-qubit gates are included and cost no time. There are no extra qubits, measurements or resets. Let $T_{\min}$ be the infimum of the total time under $H_c$ needed to produce, exactly and up to a global phase, a CNOT with control qubit 1 and target qubit 3. The gate must act as the identity on qubit 2.

**Is the following true, or do pulses on the end qubits allow a faster gate?**

```math
J\thinspace T_{\min}=\sqrt{3/2}\approx 1.2247
```

A complete answer either proves this lower bound for all allowed controls or gives an exact protocol with a smaller time.

### Best known result

The bracket established by the sources read for this proposal and the elementary bound below is

```math
\frac12\le J\thinspace T_{\min}\le\sqrt{3/2}.
```

- **Origin.** Khaneja et al. [1] sought the fastest CNOT for this chain and these controls. They reduced the problem by pulsing only qubit 2 between initial and final local gates, and imposed a symmetric two-stage form. Their pulse takes $1.253/J$.
- **Upper bound.** Carlini et al. [2] found $\sqrt{3/2}/J$ with a finite field on qubit 2 alone. Carlini and Koike [3] state that the pulse in [1] is therefore not time-optimal. An equivalent form uses the constant Hamiltonian

```math
H=\frac{\pi J}{2}\left(Z_1Z_2+Z_2Z_3-Z_2+\sqrt{5/3}\thinspace X_2\right).
```

At $T=\sqrt{3/2}/J$ it gives exactly minus a controlled-Z gate on qubits 1 and 3. Two Hadamard gates on qubit 3 turn this into the CNOT.

- **Lower bound.** The gate maps $X_1$ to $`X_1X_3`$. The part of the evolving operator that acts on qubit 1 alone must fall from norm one to zero. The coupling can do this no faster than the angular rate $\pi J$, which gives $1/2$. This elementary bound is not claimed to be the strongest available.

If only qubit 2 is pulsed between the initial and final local gates, $\sqrt{3/2}/J$ is exactly optimal. A short proof is in `sources.md`. The open part is whether intermediate pulses on qubits 1 and 3 help. The papers [1–3] do not give a matching lower bound for that full control set. Limited floating-point searches for this proposal found no faster gate, but they prove nothing.

### Why it matters

Gates between qubits that do not interact directly are often built through a middle qubit. Decoherence during the coupling time limits such gates, so $T_{\min}$ is the benchmark for any pulse design. The adjacent-qubit case is solved, with minimum time $1/(2J)$ [1]. This is the smallest indirect case. A proof would also show whether controlling the end qubits during the gate has any value.

### How an answer can be checked

For a **faster gate**, give the pulse sequence and its total time. Verify the $8\times 8$ product with exact arithmetic, or enclose it rigorously and prove that an exact solution with time below $\sqrt{3/2}/J$ lies nearby. A small numerical gate error alone is not enough.

For **optimality**, prove $J\thinspace T\ge\sqrt{3/2}$ for all measurable local controls, including instantaneous pulses on all three qubits. One route is a function on the unitary group, invariant under local gates applied after the evolution, that increases no faster than time along $H_c$ rotated by any local gate. Its values at the identity and at the CNOT then bound the time. The inequality must be checked over all unitaries and local rotations. Local optimality, or optimality among pulses on qubit 2 only, does not settle the question.

A better certified lower or upper bound is a useful partial result. The accompanying verifier checks the $\sqrt{3/2}$ gate exactly and the ingredients of the lower bound. It does not decide the question.

### Sources

1. N. Khaneja, B. Heitmann, A. Spörl, H. Yuan, T. Schulte-Herbrüggen and S. J. Glaser, [Shortest paths for efficient control of indirectly coupled qubits](https://doi.org/10.1103/PhysRevA.75.012322), *Physical Review A* **75**, 012322 (2007). Author manuscript: [arXiv:quant-ph/0605071](https://arxiv.org/abs/quant-ph/0605071), Section 2.
2. A. Carlini, A. Hosoya, T. Koike and Y. Okudaira, [Time-optimal CNOT between indirectly coupled qubits in a linear Ising chain](https://doi.org/10.1088/1751-8113/44/14/145302), *Journal of Physics A: Mathematical and Theoretical* **44**, 145302 (2011). Author manuscript: [arXiv:1009.5968](https://arxiv.org/abs/1009.5968), Eq. (49).
3. A. Carlini and T. Koike, [Time-optimal unitary operations in Ising chains: unequal couplings and fixed fidelity](https://doi.org/10.1088/1751-8113/46/4/045307), *Journal of Physics A: Mathematical and Theoretical* **46**, 045307 (2013). Author manuscript: [arXiv:1209.0404](https://arxiv.org/abs/1209.0404), remark after Eq. (35).

### Materials

Local draft with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. No public upload.

### Tools used

Claude (Anthropic), web and arXiv searches, Crossref, Semantic Scholar, GitHub search, Poppler, Python 3 standard library for the verifier, NumPy and SciPy for the exploratory search.

### AI trajectory

The preparation record in `sources.md` and the search log in `duplicate_check.md` summarize the AI-assisted work. No public trajectory is linked.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
