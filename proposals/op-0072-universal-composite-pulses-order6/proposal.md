# [New problem] Can fewer than 25 identical pulses cancel every pulse error through sixth order?

### Field

Quantum control — universal composite pulses for inverting a two-level system.

### Statement

One imperfect pulse with control phase $\phi$ acts on a qubit as

```math
U(\phi)=\begin{pmatrix} q\,e^{i\alpha} & p\,e^{i(\beta+\phi)}\\ -p\,e^{-i(\beta+\phi)} & q\,e^{-i\alpha}\end{pmatrix},\qquad p=\sqrt{1-q^2}.
```

The numbers $q$, $\alpha$ and $\beta$ are unknown. They are the same for every pulse. A perfect pulse has $q=0$ and swaps the two levels. Only the phases can be chosen.

Apply $N$ pulses with fixed phases $`\phi_1,\dots,\phi_N`$. The remaining error is the amplitude for staying in the first level:

```math
U_{11}=\bigl[U(\phi_N)\cdots U(\phi_1)\bigr]_{11}.
```

The sequence **cancels errors through order $r$** if, for every $\alpha$ and $\beta$,

```math
U_{11}=O(q^{\,r+1})\qquad (q\to0).
```

This covers errors of amplitude, duration, detuning and pulse shape at once, because $\alpha$ is arbitrary.

**Is there a sequence with $N\le23$ pulses that cancels errors through order 6?**

$N$ must be odd. With an even number of perfect pulses the qubit returns to its first level. Phases need not be symmetric.

**Finite form.** Put $`a=qe^{i\alpha}`$. Then $`U_{11}`$ is a polynomial in $a$ and $`a^{\ast}`$. For odd $N$ only odd degrees occur. Order 6 means that 12 complex coefficients vanish: 2 of degree 1, 4 of degree 3 and 6 of degree 5. They depend only on the phases.

### Best known result

**Published.** Genov, Schraft, Halfmann and Vitanov [1] (2014) introduced these sequences. Their Table I reaches order 2 with 5 pulses, order 4 with 13 pulses, and order 8 with 25 pulses. The later table in [2] (2020) has the same three steps. Neither table has an entry that stops at order 6. The best known length for order 6 is therefore the 25 pulses already used for order 8.

**Derived for this proposal** (proofs in `sources.md`). Let $n(r)$ be the smallest length that cancels errors through order $r$.

| Order $r$ | 2 | 4 | 6 | 8 |
|---|---|---|---|---|
| Lower bound on $n(r)$ | 5 | 11 | 11 | 11 |
| Upper bound on $n(r)$ | 5 | 13 | **25** | 25 |

The lower bound 11 says that 9 or fewer pulses cannot even reach order 4. For 9 pulses the proof is a small computer search with error bounds.

**Numerical evidence (not a proof).** I minimised the sum $S$ of the squared moduli of the 12 coefficients, from thousands of random starts. A solution has $S=0$.

| $N$ | 13 | 15 | 17 | 19 | 21 | 23 | 25 |
|---|---|---|---|---|---|---|---|
| Smallest $S$ found | 0.083 | 0.098 | 0.0085 | 0.00015 | 0.0000049 | $`7.2\times10^{-12}`$ | 0 |

**Why the question is not already settled by this table.**

- The 23-pulse value is tiny but not zero. The search returned to the same value from many starts. It looks like a near miss.
- Counting equations suggests "no". There are 24 real equations and only 21 useful free phases at $N=23$.
- Counting is not reliable here. The 25-pulse sequence solves 40 real equations with 23 useful free phases. It exists because it is a 5-pulse sequence nested inside another.

So a special 23-pulse solution could exist, and random search could miss it. With all phases free, my search also missed the known order-8 solution at 25 pulses.

### Why it matters

Universal sequences need no model of the pulse error. They were tested in [1] by rephasing stored light in a doped crystal. More pulses cost time and coherence. In the related problem of dynamical decoupling, the length grows only linearly with the order [3]. For inversion, I know no proof of the shortest length beyond order 2. A "no" answer would mean that order 6 costs exactly as much as order 8.

### How an answer can be checked

**Answer "yes".** Submit exact phases for one odd $N\le23$. The program `verify_proposal.py --candidate FILE` checks all 12 coefficients in exact arithmetic. It accepts two formats:

- integers $`k_j`$ and $M$, meaning $`\phi_j=2\pi k_j/M`$;
- pairs $`(\cos\phi_j,\sin\phi_j)`$ in a real number field, given by a polynomial and an interval that contains the chosen root.

Decimal phases are not enough. The near miss shows why.

**Answer "no".** Submit a proof that covers every odd $N$ from 11 to 23, without assuming symmetric phases. Each length must be excluded. I know no argument that turns a shorter solution into a longer one. An algebraic certificate or an interval computation can be checked by a program. Other proofs need expert review.

**Partial results.** These help, but do not settle the question:

- excluding symmetric sequences with $N=23$, which leaves 12 real equations in 11 free phases;
- excluding any single length from 11 to 23;
- proving $n(4)=13$, by excluding 11 pulses at order 4.

**What the default run checks.** It verifies the published 5-, 13- and 25-pulse sequences exactly. It proves the lower bounds in the table and reproduces the 23-pulse near miss. It rejects ten negative controls. It uses only the Python standard library and takes about ten seconds. It does not decide the question.

### Sources

1. G. T. Genov, D. Schraft, T. Halfmann and N. V. Vitanov, [Correction of Arbitrary Field Errors in Population Inversion of Quantum Systems by Universal Composite Pulses](https://doi.org/10.1103/PhysRevLett.113.043001), *Physical Review Letters* **113**, 043001 (2014). Read as [arXiv:1403.1201v2](https://arxiv.org/abs/1403.1201), Eqs. (1)–(5) and Table I.
2. G. T. Genov, M. Hain, N. V. Vitanov and T. Halfmann, [Universal composite pulses for efficient population inversion with an arbitrary excitation profile](https://doi.org/10.1103/PhysRevA.101.013827), *Physical Review A* **101**, 013827 (2020). Read in part as [arXiv:2002.08321](https://arxiv.org/abs/2002.08321), Section II and Table I.
3. G. T. Genov, D. Schraft, N. V. Vitanov and T. Halfmann, [Arbitrarily Accurate Pulse Sequences for Robust Dynamical Decoupling](https://doi.org/10.1103/PhysRevLett.118.133202), *Physical Review Letters* **118**, 133202 (2017). Read in part as [arXiv:1609.09416v2](https://arxiv.org/abs/1609.09416).
4. H. G. Tonchev, P. Chernev, A. A. Rangelov and N. V. Vitanov, [Universal π/2 composite pulses](https://arxiv.org/abs/2612.18435), arXiv:2612.18435 (December 2026). Read in part. It treats equal superpositions, not inversion.

Source [1] says that errors can be cancelled "to an arbitrary high order" with "longer composite sequences", and it lists the lengths above. It does not ask for the shortest length. No source I read states this question in this form. I found no answer in the literature (searched 29 December 2026).

### Materials

- `proposal.md` (this text)
- `sources.md` (proofs, literature notes, candidate format)
- `duplicate_check.md`
- `verify_proposal.py` and `verification_output.txt`
- `search_universal.c` (numerical search behind the second table)

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. The search is a single-threaded C program. The verifier uses only the Python 3 standard library.

### AI trajectory

To be added: redacted trace of the preparation session.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
