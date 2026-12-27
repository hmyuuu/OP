# [New problem] Does a perfect quantum protractor exist for spin 4?

### Field

Quantum estimation and quantum metrology — single-shot rotation sensing

### Statement

Prepare one pure spin-4 probe in $\mathbb C^9$ without an ancilla. A device rotates it once about one of three fixed orthogonal axes $`a\in\lbrace x,y,z\rbrace`$ through an angle $2\pi\ell/9$, where $\ell=0,\ldots,8$. After the rotation, the device tells you the axis. You may choose the measurement according to that axis. **Can a single initial state identify the angle with certainty for all three axes?**

In units $\hbar=1$, let $|m\rangle$ for $m=-4,\ldots,4$ be an orthonormal basis. Define

```math
J_z|m\rangle=m|m\rangle,\qquad
J_+|m\rangle=\sqrt{(4-m)(5+m)}\,|m+1\rangle\quad(m<4),
\qquad J_+|4\rangle=0,
```

with $`J_-=J_+^\dagger`$, $`J_x=(J_++J_-)/2`$ and $`J_y=(J_+-J_-)/(2i)`$. Find a unit vector $|\psi\rangle$ or prove none exists such that, for **each** $a$, the nine states

```math
e^{-2\pi i\ell J_a/9}|\psi\rangle,\qquad \ell=0,\ldots,8,
```

form an orthonormal basis. There is no orthogonality requirement between different axes.

Equivalently, for normalized $J_a$ eigenvectors $|m\rangle_a$, require $|{}_a\langle m|\psi\rangle|^2=1/9$ for all 27 pairs $(a,m)$. Indeed, the overlaps with the eight nonidentity rotations are the nonconstant discrete Fourier coefficients of the nine probabilities. Their vanishing is equivalent to uniformity [1, Proposition 1].

### Best known result

Piotrak et al. [1, 3 September 2024, §§3 and 7] show that any two axes admit a common optimal probe. For three axes they prove existence at $j=1,3/2,3$ and nonexistence at $j=1/2,2,5/2$. They report numerical evidence at $7/2$ and an inconclusive search at higher spins. They explicitly leave $j\geq4$ open. This question isolates the first spin in that range.

The accompanying calculation gives one spin-4 probe with certified success greater than $0.99388$ for **every** axis and angle using an axis-dependent Fourier measurement. It also checks an exact two-axis probe that misses four outcomes on the third axis. Neither benchmark decides perfect discrimination.

### Why it matters

Nine is the maximum number of perfectly distinguishable outputs in this Hilbert space. The question asks whether learning the axis only at readout costs anything at that limit [1, §5.2]. A negative answer would force a strictly positive worst-case error even after optimizing the probe and all three measurements, by compactness.

### How an answer can be checked

Here is an equivalent system with integer coefficients. Set $B_k=\binom{8}{k}$ and $`K_r(k)=[t^r](1-t)^k(1+t)^{8-k}`$, where $[t^r]$ extracts a coefficient. Write $`|\psi\rangle=\sum_{k=0}^8 w_k|4-k\rangle/(3\sqrt{B_k})`$ and fix the global phase by $w_0=1$. Check

```math
|w_k|^2=B_k\quad(0\le k\le8),\qquad
\left|\sum_{k=0}^8 K_r(k) q^k w_k\right|^2=256 B_r
\quad(0\le r\le8,\ q\in\{1,-i\}).
```

The last two transforms give the $x$ and $y$ probabilities after division by $9\cdot256 B_r$. Their derivation is in the materials. Splitting the eight free complex numbers into real and imaginary parts leaves only quadratic equations in 16 real variables.

For existence, exact algebraic coordinates or a certified existence proof suffice. For nonexistence, one possible certificate for the real equations $f_s=0$ is a polynomial identity $`-1=\sum_j h_j^2+\sum_s g_s f_s`$ with real algebraic coefficients. A checker can substitute coordinates or expand the identity exactly. An analytic proof covering the entire phase domain is equally valid. A numerical search alone cannot exclude an exact solution.

### Sources

[1] Michał Piotrak, Marek Kopciuch, Arash Dezhang Fard, Magdalena Smolis, Szymon Pustelny and Kamil Korzekwa, [Perfect quantum protractors](https://doi.org/10.22331/q-2024-09-03-1459), *Quantum* **8**, 1459 (2024). [Journal PDF](https://quantum-journal.org/papers/q-2024-09-03-1459/pdf/) · [arXiv:2310.13045v2](https://arxiv.org/abs/2310.13045v2). See Definition 1, Proposition 1, Corollary 1, §3.3.6, §5.2 and the open question in §7 on p. 13.

### Materials

Local draft files include `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. Run `python3 -IS -W error verify_proposal.py` for the offline benchmark checks.

### Tools used

OpenAI Codex, web and literature search, Crossref, GitHub search and single-threaded Python standard-library calculations.

### AI trajectory

AI-assisted draft. A redacted session export has not been attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
