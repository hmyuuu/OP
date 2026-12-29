# [New problem] Can one global laser pulse make a Rydberg CCZ gate faster than 10.8/Ω?

### Field

Quantum control — time-optimal multi-qubit gates for neutral atoms under Rydberg blockade.

### Statement

Three atoms each have qubit states $|0\rangle,|1\rangle$ and a Rydberg state $|r\rangle$. One laser drives $|1\rangle\leftrightarrow|r\rangle$ equally on all atoms. Its complex Rabi frequency $\Omega(t)$ satisfies $|\Omega(t)|\le\Omega_{\max}$. Perfect blockade allows at most one Rydberg excitation.

Set $u=\Omega/\Omega_{\max}$ and measure time in units of $1/\Omega_{\max}$. An input with $k=1,2,3$ atoms in $|1\rangle$ is then a two-level system with amplitudes $(g_k,r_k)$:

```math
i\dot g_k=\tfrac{\sqrt k}{2}\,u\,r_k,\qquad i\dot r_k=\tfrac{\sqrt k}{2}\,\bar u\,g_k,\qquad (g_k,r_k)(0)=(1,0).
```

All three systems see the same $u$. Any measurable $u:[0,S]\to\mathbb C$ with $|u|\le1$ is allowed. The pulse makes an exact CCZ gate, in the form used in experiments, if for some $z$ with $|z|=1$

```math
g_1(S)=z,\qquad g_2(S)=-z^2,\qquad g_3(S)=z^3,\qquad r_1(S)=r_2(S)=r_3(S)=0 .
```

This is CCZ up to equal $Z$ rotations, a flip $X$ of every qubit before and after the pulse, and a global phase. Let $S_{\min}$ be the smallest $S=T\,\Omega_{\max}$ for which such a pulse exists.

**Is $S_{\min}<10.8$?**

The threshold sits just below the best pulse I know, which has $S=10.8143$.

A complete answer is an exact pulse with $S<10.8$, or a proof that every exact pulse has $S\ge10.8$.

### Best known result

```math
7.61131<S_{\min}\le 10.81435 .
```

- **First pulses.** Jandura and Pupillo [1] found $S=16.43$ for the CCZ gate without the qubit flips. Evered et al. [2] applied the sign to $|000\rangle$ instead, which is the target above, and reported $\Omega T/2\pi=1.72$, so $S\approx10.81$ after rounding. They also ran a parameterized version in an experiment.
- **Different searches, different optima.** Fromonteil et al. [3] searched the extremals of the Hamilton–Jacobi–Bellman equation and found $S=10.96$ for this target. They say that ensuring global optimality is harder here than for two atoms, and call their CCZ trajectory "at least locally" optimal. Locher et al. [4] list a pulse with $S=10.8326$. They warn that their optimizer is likely to converge to suboptimal solutions.
- **Upper bound.** For this proposal I found a pulse with 240 constant-phase segments and $S=10.814345$. The verifier certifies that an exact gate exists at this duration. This agrees with the rounded value in [2], so it sharpens that value rather than replacing it. Finer segments should reach about $10.8134$; that number is an extrapolation.
- **Lower bound.** Systems 1 and 2 alone must satisfy the two-atom CZ condition $g_2=-g_1^2$. So $S_{\min}$ is at least the minimum CZ time. That time is above $7.6$ by a Lean-checked proof [5] and above $7.61131$ by a sum-of-squares certificate [6]. Neither is journal-published. I found no published lower bound for the three-atom gate itself.

In a 50-segment search with 1,475 random starts, 382 runs converged to a short gate. All 382 reached the same duration, $10.835$. This is evidence for "no", but it proves nothing.

### Why it matters

Duration is a basic cost of a gate, and this CCZ gate already runs on neutral-atom processors [2]. (The shortest pulse is not always the one with the least Rydberg decay [4].) Published optimizers have stopped at different durations for the same gate, so agreement between runs is not enough. The two-atom time is now bracketed to four decimals [6]. For three atoms the gap is still more than 3 units.

### How an answer can be checked

**Yes:** submit the pulse, for example as a list of phases, with $S<10.8$. A program evolves three $2\times2$ systems and applies a contraction test that proves an exact solution nearby. The supplied verifier already does this for the $10.814345$ pulse. A small numerical error is not enough: at $S=10.75$ the best squared error I found is already near $10^{-9}$, although no exact gate is known there.

**No:** submit a function $V(x,s)$ on the three-system state space, polynomial or piecewise polynomial, that satisfies the Hamilton–Jacobi–Bellman inequality for all $|u|\le1$ and separates the start from every target with $S<10.8$. Exact sum-of-squares identities make this checkable in rational arithmetic. This method settled the two-atom lower bound [6].

Useful partial results are any proved lower bound above $7.61131$, or an exact pulse with $S<10.8134$.

### Sources

1. S. Jandura and G. Pupillo, [Time-optimal two- and three-qubit gates for Rydberg atoms](https://doi.org/10.22331/q-2022-05-13-712), *Quantum* **6**, 712 (2022). [arXiv:2202.00903](https://arxiv.org/abs/2202.00903), Section 3.3 and Table 1.
2. S. J. Evered et al., [High-fidelity parallel entangling gates on a neutral-atom quantum computer](https://doi.org/10.1038/s41586-023-06481-y), *Nature* **622**, 268–272 (2023). [arXiv:2304.05420](https://arxiv.org/abs/2304.05420), Methods, "CCZ gate design", and Extended Data Fig. 10.
3. C. Fromonteil, R. Tricarico, F. Cesa and H. Pichler, [Hamilton-Jacobi-Bellman equations for Rydberg-blockade processes](https://doi.org/10.1103/PhysRevResearch.6.033333), *Physical Review Research* **6**, 033333 (2024). Section on three two-level systems. **This is the main source for the open status.**
4. D. F. Locher et al., [Multiqubit Rydberg gates for quantum error correction](https://doi.org/10.1103/j8fm-24cf), *PRX Quantum* **7**, 020354 (2026). [arXiv:2512.00843](https://arxiv.org/abs/2512.00843), Fig. 4 and Table II.
5. [Physics Commons issue #1029](https://github.com/OpenRSI-Foundation/physics-commons/issues/1029), Lean proof that the global CZ gate needs $S>38/5$ (2026).
6. [Physics Commons issue #291](https://github.com/OpenRSI-Foundation/physics-commons/issues/291), bracket $7.61131<S\le7.61139$ for the global CZ gate (2026).

### Materials

`verify_proposal.py` (Python standard library, under one second), `verification_output.txt`, `sources.md` and `duplicate_check.md`. The verifier checks the gate identity, the pulses of [4], the $10.81435$ bound and seven negative controls. It does not re-prove [5] or [6], and it does not decide the question.

### Tools used

Claude (Anthropic); web, arXiv, Crossref, OpenAlex and GitHub searches; Poppler; NumPy and SciPy for the pulse search; Python 3 standard library for the verifier.

### AI trajectory

Not attached yet. The session log is available for redaction before submission.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
