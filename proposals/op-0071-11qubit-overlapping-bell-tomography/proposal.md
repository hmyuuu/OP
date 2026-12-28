# [New problem] Can 13 settings read every two-qubit correlation of eleven qubits?

### Field

Quantum tomography — fewest measurement settings for all two-qubit marginals when Bell measurements are allowed.

### Statement

We have many copies of an unknown state of $n$ qubits. We want every two-qubit reduced state. This needs the expectation value of every Pauli string on one or two qubits, for example $X_1$ or $X_1Z_4$.

A **setting** is one projective measurement on all $n$ qubits. Any entangling circuit before readout is allowed, but no extra qubits. A setting **reads** a Pauli string if the string is diagonal in the measured basis. Its expectation value then follows from that setting alone.

Let $N(n)$ be the smallest number of settings that together read all Pauli strings on one and two qubits.

**Is $N(11)=13$ or $14$? That is, can 13 settings read every two-qubit correlation of eleven qubits?**

**Equivalent finite form.** A setting can always be put in this form (proof in `sources.md`, Section 2):

- some qubits are grouped into disjoint pairs, and each pair is measured in a Bell basis. This reads three strings, such as $XX,YY,ZZ$ or $XY,YZ,ZX$. Any permutation of the letters is allowed;
- every other qubit is measured along $X$, $Y$ or $Z$. Two such qubits give one string.

So the question is a finite one: fill 13 rows of this kind so that each of the 55 pairs of qubits shows all nine letter combinations.

### Best known result

Let $\phi(n)$ be the minimum without Bell pairs. It is a covering-array number and is known up to $n=20$ [1, 3].

| Qubits $n$ | $\phi(n)$, local Pauli settings [1, 3] | $N(n)$, any setting |
|---|---|---|
| 3, 4 | 9 | **9** |
| 5 | 11 | **11** |
| 6, 7 | 12 | **11** |
| 8 | 13 | **11** |
| 9 | 13 | **13** |
| 10 | 14 | **13** |
| **11** | 15 | **13 or 14** |
| 12, 13, 14 | 15 | 13 or 14 |

The left column is published. The right column is new.

- **Upper bounds.** Take a local design for $k$ qubits and give each column to two qubits. Then add two settings made only of Bell pairs. This gives $N(2k)\le\phi(k)+2$. For example, 9 local settings and 2 Bell settings serve eight qubits.
- **Lower bounds.** For nine qubits and 12 settings there are 12,583 possible layouts of Bell pairs, up to symmetry. A computer search excludes all of them. It uses the published value $\phi(8)=13$. Eleven qubits cannot need fewer settings than nine.

**Thirteen settings for eleven qubits (numerical, not a proof).** Simulated annealing always left at least 6 of the 495 two-qubit strings unread. The same program finds a design with 14 settings in seconds. It also finds the designs for 8 and 10 qubits in seconds. But it missed the known design for 14 qubits, so its failure is only weak evidence.

**Few settings with Bell pairs (computer search).** If 13 settings work for eleven qubits, then at least three of them contain Bell pairs. The search excluded all 213 layouts with one or two such settings. No set without Bell pairs works, because $\phi(11)=15$.

**Why counting does not settle it.** A setting without Bell pairs reads 55 two-qubit strings, and 495 are needed. So counting only gives 9. Each Bell pair gains two strings for its own pair of qubits but loses all strings that link the pair to the others.

### Why it matters

Two-qubit marginals give energies, correlation maps and noise models. Each new setting costs calibration and switching time. Published work finds the minimum for local settings [1]. Reference [2] notes that entangling measurements need fewer settings, but does not study them because they are harder to build. The table shows how much they save: two settings for eight qubits, none for nine. Bell measurements on disjoint pairs need only one layer of two-qubit gates.

This is not the same as the result in [1] that nine product settings are enough for any $n$. Those settings use tilted axes. There, a correlation is not read by one setting. It is computed from all nine, and the authors report about 40% more samples for six qubits.

### How an answer can be checked

**Yes.** Submit 13 settings as a JSON file. This command checks it exactly:

`python3 -I verify_proposal.py --design FILE`

**No.** Give a proof, or a complete search with code and a certificate, that no 13 settings work. The reduction to layouts in `sources.md`, Section 4, may be used. A failed heuristic search is not a proof.

**Partial results.** Decide $N(n)$ for $n=12$, $13$ or $14$. Exclude a larger class of layouts for eleven qubits. Find any $n\ge15$ with $N(n)<\phi(n)$.

The default run needs only the Python standard library and takes about one second. It checks the lemma by brute force for up to four qubits, all designs in the table, and the lower bounds for five qubits and for nine qubits with 11 settings. The option `--nine` adds the exclusion of 12 settings for nine qubits. That takes about 35 seconds on eight cores. The program does not decide the question.

### Sources

1. K. Hansenne, R. Qu, L. T. Weinbrenner, C. de Gois, H. Wang, Y. Ming, Z. Yang, P. Horodecki, W. Gao and O. Gühne, [Optimal overlapping tomography](https://doi.org/10.1103/t6qb-kdcp), *Physical Review Letters* **135**, 060801 (2025). Read as [arXiv:2408.05730](https://arxiv.org/abs/2408.05730).
2. B. G. M. Araújo, M. M. Taddei, D. Cavalcanti and A. Acín, [Local quantum overlapping tomography](https://doi.org/10.1103/PhysRevA.106.062441), *Physical Review A* **106**, 062441 (2022). Read as [arXiv:2112.03924](https://arxiv.org/abs/2112.03924).
3. J. I. Kokkala, K. Meagher, R. Naserasr, K. J. Nurmela, P. R. J. Östergård and B. Stevens, [On the structure of small strength-2 covering arrays](https://doi.org/10.1002/jcd.21671), *Journal of Combinatorial Designs* **28**, 5 (2020). Table 2 and its notes read as [arXiv:1901.03594](https://arxiv.org/abs/1901.03594).

I found no paper that gives $N(n)$ (searched 29 December 2026). The question, the lemma, the right column of the table and the searches are mine.

### Materials

`proposal.md`, `sources.md` (proofs, search record, file format), `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`. Pinned public links are to be added when the issue is posted.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, searches and verifier. The searches used C programs, `pynauty` and annealing. The verifier needs only the Python 3 standard library.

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
