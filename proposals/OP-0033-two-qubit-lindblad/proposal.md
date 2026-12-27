# [New problem] Do permutations suffice for two-qubit spectral control with one decaying qubit?

### Field

Quantum control — open systems, Lindblad dynamics and optimal cooling

### Statement

Two qubits have a single unit-rate decay channel on the first qubit, with jump $V=|0\rangle\langle1|\otimes I_2$. Allow arbitrarily fast joint unitary control. At a fixed spectrum, can time sharing among permutations of the four basis states reproduce every eigenvalue velocity available with joint control?

Let $`\Delta_3=\{\lambda\in\mathbb R^4:\lambda_i\ge0,\ \sum_i\lambda_i=1\}`$. For $U\in\mathrm{U}(4)$ set

```math
A=U^\dagger VU,\qquad J_{ij}(U)=|A_{ij}|^2,\qquad
v_i(U,\lambda)=\sum_{j=1}^4\big(J_{ij}(U)\lambda_j-J_{ji}(U)\lambda_i\big).
```

These are the diagonal entries of the Lindblad dissipator in the chosen eigenbasis. Use this formula for the reduced velocities even at degeneracies, with the coordinates labelled and no sorting of the velocity.

Prove or disprove Malvetti’s Conjecture 6.3 [1]. The proposed equality for **every** $\lambda\in\Delta_3$ is

```math
\mathrm{conv}\{v(U,\lambda):U\in\mathrm{U}(4)\}
=
\mathrm{conv}\{v(P,\lambda):P\in S_4\},
```

where $S_4$ denotes the permutation matrices. The mixing weights may depend on both $U$ and $\lambda$. Each permutation pairs the four labels into two directed transfers. A transfer $j\to i$ contributes $`\lambda_j(e_i-e_j)`$, where $e_i$ is a coordinate vector.

### Best known result

Malvetti [1] (IEEE CDC, December 2024, Lemmas 6.4 and 6.6 in the author PDF) gives the permutation hull and a larger outer bound. For positive, distinct eigenvalues the hull has 12 vertices. Four hexagonal faces impose $`v_i\ge-\lambda_i`$, which follows directly from $`\sum_j J_{ji}\le1`$. The other four are triangular. Choose any one eigenvalue $a$ and label the others $`b>c>d`$. The outstanding inequality for each such choice, with velocities labelled accordingly, is

```math
(b+d)v_a+(b-c)v_b\le b(c+d).
```

The permutation hull is contained in the unitary hull by construction. A common phase makes any unitary special unitary without changing $A$. The dissertation [3] also leaves the triangular inequalities open. A literature search on 28 December 2026 (Taipei) found no resolution.

### Why it matters

A positive answer would replace a continuous family of joint controls with just 12 directed pairings in the relaxed spectral dynamics [1,2]. A counterexample would identify an instantaneous control advantage missed by permutation protocols. The spin-pair cooling argument in [1, §VIII.B] explicitly assumes the conjecture.

### How an answer can be checked

For a proof, establish the triangular bound for arbitrary complex $U$ and every choice of $a$ on the positive, distinct spectra. Continuity extends inclusion to all spectra because the maximum of any linear functional over the 24 permutation velocities is continuous in $\lambda$.

For a disproof, give $\lambda,U$ and a real vector $h$ with $`h\cdot v(U,\lambda)>\max_{P\in S_4}h\cdot v(P,\lambda)`$. Verify normalization, unitarity and the strict gap exactly or with rigorous certificates. A rate matrix obeying only the outer bounds is insufficient. The accompanying Python test demonstrates this failure and checks finite cases. A universal proof requires mathematical review.

### Sources

1. E. Malvetti, [Provably Time-Optimal Cooling of Markovian Quantum Systems](https://doi.org/10.1109/CDC56724.2024.10885805), IEEE CDC 2024, pp. 761–768. [Author PDF, pp. 6–9](https://arxiv.org/pdf/2403.05285#page=6).
2. E. Malvetti, F. vom Ende, G. Dirr and T. Schulte-Herbrüggen, [Reachability, Coolability, and Stabilizability of Open Markovian Quantum Systems with Fast Unitary Control](https://doi.org/10.1137/23M1594467), SIAM J. Control Optim. 63 (2025), S53–S81. [Author PDF, Eq. (2.3) and Theorem 2.4](https://arxiv.org/pdf/2308.00561#page=5).
3. E. Malvetti, [Reduced Control Systems & Quantum Control Theory](https://mediatum.ub.tum.de/doc/1748004/document.pdf#page=192), TUM dissertation, accepted 2024, pp. 164–165, Conjecture 6.4.3.

### Materials

Local files only — `verify_proposal.py`, `verification_output.txt`, `sources.md` and `duplicate_check.md`.

### Tools used

OpenAI Codex, web and GitHub search, Crossref, OpenAlex and Python 3 standard library.

### AI trajectory

`sources.md`, section “Preparation record” (redacted summary).

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
