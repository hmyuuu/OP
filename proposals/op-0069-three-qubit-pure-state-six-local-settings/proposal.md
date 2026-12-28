# [New problem] Can six local measurement settings identify every pure state of three qubits?

### Field

Quantum tomography — fewest local measurement settings for an unknown pure state.

### Statement

A **local setting** on $n$ qubits is a list of $n$ measurement axes $(a_1,\dots,a_n)$, with nonzero $a_j\in\mathbb R^3$. Qubit $j$ is measured along $a_j$. The setting returns the exact probabilities of all $2^n$ joint outcomes. Equivalently, it returns

```math
\Bigl\langle\,\prod_{j\in J}\hat a_j\cdot\vec\sigma^{(j)}\Bigr\rangle\qquad\text{for every nonempty }J\subseteq\{1,\dots,n\},\qquad \hat a_j=a_j/|a_j| .
```

A set of settings **identifies every pure state** if two different pure states never give the same probabilities in all settings. States that differ only by a global phase are the same. No pure state may be excluded, not even a set of measure zero. The settings are fixed in advance.

Let $N(n)$ be the smallest number of settings that identifies every pure state of $n$ qubits.

**Is there a set of six local settings that identifies every pure state of three qubits?**

The known range is $5\le N(3)\le7$. If the answer is no, then $N(3)=7$.

**Equivalent form.** A set of settings fails if and only if there is a nonzero traceless Hermitian $8\times8$ matrix $Q$ of rank 2 with $`\mathrm{Tr}\bigl[Q\prod_{j\in J}\hat a_j\cdot\vec\sigma^{(j)}\bigr]=0`$ for every setting and every nonempty $J$.

### Best known result

| Number of qubits | Lower bound | Upper bound |
|---|---|---|
| 1 | 3 | 3 |
| 2 | 5, Carmeli et al. [1] | 5, certificate here |
| 3 | 5, from [1] | 19 published [2]; **7, certificate here** |

- **Lower bound.** Carmeli et al. [1, Section 7] prove that four local settings never suffice for two qubits. If a pair of two-qubit states is ambiguous, it stays ambiguous after a third qubit in $|0\rangle$ is added. So four settings also fail for three qubits.
- **Published upper bound.** Ma et al. [2, Corollary 1] give 19 settings along the Pauli axes, and 7 for two qubits. They write that better results may be possible.
- **Seven settings suffice (new here).** Take the three settings

```math
\begin{aligned}
&\bigl((3,-1,3),\,(1,0,-3),\,(-2,-1,-2)\bigr),\\
&\bigl((1,2,0),\,(-3,-2,3),\,(-1,-2,-3)\bigr),\\
&\bigl((-2,1,2),\,(2,-2,1),\,(1,2,-2)\bigr).
\end{aligned}
```

  Add their images under this symmetry: shift the three qubits cyclically and turn the axes $x\to y\to z\to x$. The first two settings each give three settings, themselves included, and the last is unchanged. This gives seven settings. An exact sum-of-squares certificate proves that they identify every pure state.
- **Pauli axes cannot do this.** A recent criterion [4] decides every set of Pauli settings for three qubits. With it, a complete search gives a minimum of 13. So six settings would need other axes.
- **The usual seven settings fail.** The settings ZZZ, XZZ, YZZ, ZXZ, ZYZ, ZZX, ZZY identify *almost* all pure states [5]. They do not separate $|000\rangle+|111\rangle$ from $|000\rangle-|111\rangle$.

**Evidence for "no" (numerical, not a proof).** I minimized the data difference over pairs of states for many sets of six settings. Every set had an ambiguous pair, with a residual at rounding level.

| Sets of six settings | Number of sets | Without an ambiguous pair |
|---|---|---|
| random axes | 1,390 | 0 |
| directed search, no symmetry | 5,823 | 0 |
| directed search, with a symmetry | 35,013 | 0 |

The directed search changes the axes to make ambiguous pairs harder to find. In every set from the directed search, at least 55% of the starts still reached one. For seven settings, the same kind of search did find sets without ambiguous pairs. Random sets of seven settings always had ambiguous pairs (more than 1,100 sets). So good sets can be rare, and the evidence for six is not conclusive.

**Why this is not settled by counting.** Consider the pairs $`|u_1u_2u_3\rangle\pm e^{i\varphi}|u_1^\perp u_2^\perp u_3^\perp\rangle`$. They have $2n+1=7$ real parameters. Each setting gives one real equation. Six equations should leave a curve of ambiguous pairs, but real equations can have no solution. For two qubits, [1] closes this gap with a theorem on embeddings of the rotation group. I know no such proof for three qubits.

### Why it matters

The number of settings is the number of times the measurement apparatus must be changed. Local settings need no entangling gates. About $2n+1$ settings are known to work for almost all states [5], but such schemes can fail for GHZ states. The question asks for the exact price of covering every pure state. The values 3, 5 and at most 7 suggest $N(n)=2n+1$. A set of six settings would break this pattern. A proof that six fail would confirm it for three qubits.

### How an answer can be checked

**Yes.** Submit six settings with a proof that no matrix $Q$ exists. For integer axes, a sum-of-squares certificate can be checked with

`python3 -I verify_proposal.py --certificate FILE`

The format is described in `sources.md`, Section 4. Other exact certificates are also valid. A failed numerical search for $Q$ is not a proof.

**No.** Prove that every set of six settings has an ambiguous pair. The proof must cover all real axes. For one given set, a rational matrix $Q$ can be checked with

`python3 -I verify_proposal.py --ambiguous FILE`

**Partial results.** Prove that five settings always fail. Or decide the question for sets with a symmetry, for example the one used above.

The default run needs only the Python standard library and takes about 5 seconds. It checks the certificates for five and seven settings exactly, the Pauli minimum, and the failure of the usual seven settings. Its negative controls are rejected. It does not decide the question.

### Sources

1. C. Carmeli, T. Heinosaari, J. Schultz and A. Toigo, [How many orthonormal bases are needed to distinguish all pure quantum states?](https://doi.org/10.1140/epjd/e2015-60230-5), *The European Physical Journal D* **69**, 179 (2015). Section 7 read as [arXiv:1504.01590](https://arxiv.org/abs/1504.01590).
2. X. Ma et al., [Pure-state tomography with the expectation value of Pauli operators](https://doi.org/10.1103/PhysRevA.93.032140), *Physical Review A* **93**, 032140 (2016). Theorem 2 and Corollary 1 read as [arXiv:1601.05379](https://arxiv.org/abs/1601.05379).
3. Y. Wang and Y. Shang, [Two-qubit pure state tomography by five product orthonormal bases](https://doi.org/10.1088/1674-1056/27/10/100306), *Chinese Physics B* **27**, 100306 (2018). Abstract only. Its bases are not five local settings, see `sources.md`.
4. H. Li, B. Sun and B. Zeng, [Quartic certificates for pure-state tomography with Pauli measurements](https://arxiv.org/abs/2610.12320), arXiv:2610.12320 (2026), Theorem 2. Preprint.
5. V. González Avella et al., [Efficient state estimation on quantum processors](https://arxiv.org/abs/2510.16117), arXiv:2510.16117 (2025), Section IV and Observation 1. Preprint.

I found no answer in the literature (searched 29 December 2026). The question, the certificates, the Pauli minimum of 13 and the numerical searches are mine.

### Materials

`proposal.md`, `sources.md` (proofs, certificate format, search code), `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`. Pinned public links are to be added when the issue is posted.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. NumPy, SciPy, SCS and CVXPY for the search and the certificates. The verifier needs only the Python 3 standard library.

### AI trajectory

Link to the redacted session trace is to be added when the issue is posted.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
