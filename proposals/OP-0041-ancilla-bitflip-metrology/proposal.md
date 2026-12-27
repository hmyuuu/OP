# [New problem] How much phase information can one noiseless ancilla preserve under bit-flip noise?

### Field

Quantum Estimation and Quantum Metrology — sequential phase estimation under bit-flip noise

### Statement

A sensing qubit $S$ experiences an independent bit flip of probability $p=1/10$ before each unknown rotation. One call acts on $S$ by

```math
\mathcal E_\theta(\rho)=e^{-i\theta Z/2}
\left(\tfrac9{10}\rho+\tfrac1{10}X\rho X\right)e^{i\theta Z/2},
```

where $X,Z$ are Pauli matrices. A single noiseless qubit $A$ is available for the entire experiment. Prepare any parameter-independent state on $S\otimes A$. Make $N$ calls to $`\mathcal E_\theta\otimes\mathrm{id}_A`$, interleaving arbitrary two-qubit unitaries. The unitaries may depend on the call index, $N$ and the known operating point $\theta=0$. They must be independent of the unknown offset. Only a final joint measurement is allowed. There are no resets, auxiliary registers, intermediate readouts or accessible error flags.

For the output $\rho_\theta$, write $`\rho_0=\sum_j\lambda_j|j\rangle\langle j|`$ and $`\dot\rho=\partial_\theta\rho_\theta|_0`$. Use the pointwise symmetric logarithmic derivative (SLD) quantum Fisher information

```math
F_Q=\sum_{j,k:\,\lambda_j+\lambda_k>0}
\frac{2|\langle j|\dot\rho|k\rangle|^2}{\lambda_j+\lambda_k}.
```

**Determine the exact constant**

```math
c_1=\limsup_{N\to\infty}\frac{1}{N}
\sup_{\rho_{\mathrm{in}},\,\{U_j\}_{j=1}^{N-1}}F_Q(\rho_\theta)\big|_{\theta=0},
```

where the input ranges over density matrices and each $U_j$ ranges over $\mathrm{U}(4)$. The supremum is taken separately at each $N$. In particular, a known small control angle may tend to zero with $N$.

### Best known result

Zhou [1, Theorems 2–3 and Supplemental Theorem S3] establishes linear growth for fixed noiseless memory and unital controls in this model. The lower bound already uses single-qubit gates. Liu and Yang [2, Sec. 3.1, Fig. 3] report one-ancilla unitary strategies above the ancilla-free benchmark $(1-p)/p=9$ at finite query counts. Their simulations leave the sharp asymptotic coefficient undetermined.

The accompanying derivations give **$10.33307446\le c_1\le18$**. These are preliminary bounds from this proposal. The lower bound uses three blocks of weak gates and a final parity measurement. The upper bound averages a squared generator over independent error histories. The corresponding sharp coefficient without the ancilla is $9$ under the same unitary restriction.

### Why it matters

With one extra qubit, repeated error recovery can give quadratic growth in Fisher information [1, 2]. Requiring every control to be unitary leaves only linear growth [1]. The coefficient determines the largest information gain per channel use that this small memory can deliver.

### How an answer can be checked

Supply a uniform upper bound $`F_Q\le(c_1+o(1))N`$ for every admissible protocol and a family approaching the same coefficient along some unbounded sequence of query counts. An equivalent sharp characterization with provably converging upper and lower certificates would also work. The upper bound must allow complex, time-dependent controls and rank-deficient outputs. A finite search or an analysis restricted to one repeated gate leaves these cases open.

The supplied checker verifies a rational 100-call protocol and encloses the limiting parity information using a Taylor remainder bound. Expert review is needed for the limit argument and any optimality proof.

### Sources

1. Sisi Zhou, [Limits of Noisy Quantum Metrology with Restricted Quantum Controls](https://doi.org/10.1103/PhysRevLett.133.170801), *Physical Review Letters* **133**, 170801 (2024). The [Discussion and supplement](https://arxiv.org/pdf/2402.18765v2) raise the dependence on ancilla size and give the fixed-memory bound.
2. Qiushi Liu and Yuxiang Yang, [Efficient tensor networks for control-enhanced quantum metrology](https://doi.org/10.22331/q-2024-12-18-1571), *Quantum* **8**, 1571 (2024). [Equation (21) and Figure 3](https://quantum-journal.org/papers/q-2024-12-18-1571/pdf/#page=8) motivate this particular coefficient.

### Materials

The local package includes `sources.md` with proofs and gate parameters, `verify_proposal.py`, `verification_output.txt` and `duplicate_check.md`. Run `python3 verify_proposal.py` with the Python standard library.

### Tools used

Codex, web and literature search, Crossref, OpenAlex, GitHub search, JavaScript for numerical exploration, and Python 3 for exact verification.

### AI trajectory

See the redacted work log in [sources.md](sources.md#redacted-work-log) and the search record in [duplicate_check.md](duplicate_check.md).

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
