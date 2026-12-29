# [New problem] Does a simple count give the smallest strongly nonlocal set of unentangled states?

### Field

Quantum measurement — orthogonality-preserving measurements, local state discrimination, quantum nonlocality without entanglement.

### Statement

Three labs A, B, C each hold a quantum system with $d\ge3$ levels. A source sends one state from a known set of mutually orthogonal **product** states

```math
|\psi_i\rangle=|a_i\rangle\otimes|b_i\rangle\otimes|c_i\rangle\in\mathbb C^d\otimes\mathbb C^d\otimes\mathbb C^d,\qquad i=1,\dots,n .
```

Two labs may join and measure their two systems together. A POVM $`\{E_m\}`$ on the two joined systems **preserves orthogonality** if $`\langle\psi_i|E_m\otimes 1|\psi_j\rangle=0`$ for all $m$ and all $i\neq j$. Here $1$ acts on the third system. The POVM is **trivial** if every $E_m$ is proportional to the identity. A trivial POVM gives no information.

The set is **strongest nonlocal** if, for each of the pairs AB, AC and BC, every orthogonality-preserving POVM is trivial. Let $N(d)$ be the smallest size $n$ of such a set.

Counting gives a lower bound (proved below). Let $L(d)$ be the least integer $n$ with

```math
n(n-1)\;\ge\;3\left\lceil\frac{d^4-1}{2}\right\rceil ,\qquad\text{so } L(d)=\sqrt{3/2}\;d^2+O(1).
```

**Is $N(d)=L(d)$ for every $d\ge3$?**

The answer is "no" if $N(d)>L(d)$ for at least one $d$.

I show below that $N(3)=L(3)=12$ and $N(4)=L(4)=21$. **The first open case is $d=5$: are 32 states enough?**

### Best known result

**Published.**

- Yuan, Tian and Sun [1] (2020) pose the problem: "can we find a smallest strongly nonlocal set in $C^3\otimes C^3\otimes C^3$, more generally in any tripartite systems". They give product sets with $6(d-1)^2$ states.
- Zhou, Gao and Yan [2] (2022) repeat the question. They call their own results "partial answers". Under extra symmetry conditions, the minimum is 24 for $d=3$ and 48 for $d=4$. For $d\ge4$ they give $6d^2-18d+24$ states. This is the best general product set that I found.
- Shi et al. [4] (2022) give 19 states for $d=3$. A 2026 preprint [6] gives 14.
- Li and Wang [3] (2023) prove $n\ge d^2+1$. This also holds for entangled states.
- Zhen, Li and Zuo [5] (2024) reach $d^2+1$ **with** entangled states. So the entangled case is solved. The product case is not.

**Derived for this proposal** (proofs in `sources.md`, exact sets in the verifier; not peer reviewed).

| $d$ | $d^2+1$, exact with entanglement [5] | New lower bound $L(d)$ | Smallest product set: published | Smallest product set: now |
|---|---|---|---|---|
| 3 | 10 | 12 | 14 [6] | **12** (exact) |
| 4 | 17 | 21 | 48 [2] | **21** (exact) |
| 5 | 26 | 32 | 84 [2] | 69 |
| large | $d^2+1$ | $\approx1.2247\,d^2$ | $\approx6\,d^2$ [2] | open |

*Why $L(d)$ is a lower bound.* Joined labs BC act on a space of dimension $d^2$. Their POVM is forced to be trivial exactly when the operators $`|b_ic_i\rangle\langle b_jc_j|`$ span all $d^4-1$ traceless operators. A pair $`\{i,j\}`$ adds two such operators, but only if $a_i$ and $a_j$ are not orthogonal. So BC needs at least $`\lceil(d^4-1)/2\rceil`$ such pairs. The same holds for AC and AB. Two orthogonal product states are orthogonal in at least one lab. So each pair helps at most two of the three joined pairs. This gives the bound.

**The count can fail when the dimensions differ.** The same count for $3\otimes4\otimes4$ gives 17. A parity argument excludes 17, and an explicit set has 18 states. So the question for equal dimensions is a real one. I also found the exact minimum 15 for $3\otimes3\otimes4$ and 17 for $3\otimes3\otimes5$. In the last system, sets with real amplitudes need at least 18 states. So complex amplitudes help.

**Why $d=3,4$ do not settle the question.**

- For $d=3$ the set has 72 free complex parameters and 66 orthogonality conditions. For $d=5$ it has 384 parameters and 496 conditions. For $d=10$ it has 3321 and 7503. Large sets need special structure.
- The bound leaves little room. For $d=10$, at most 6 of the 7503 pairs may be orthogonal in two labs. So $d=10$ is a natural place to look for a "no".
- My local search found the minimum for $d=3$ and $d=4$ within minutes. For $d=5$ it stopped at 69. This is not evidence that 32 is impossible.

**Two conflicting claims.** The abstract of [7] says that a set can shrink from $O(d^2)$ to $O(d)$ states with the same strength of nonlocality. For the strongest form, the published bound $d^2+1$ [3] excludes this. The preprint [8] states that 12 is the minimum for $d=3$, without a proof. Its printed set has 13 states and fails the exact test (rank 73, not 80). Details are in `sources.md`.

### Why it matters

These sets show a gap between global and local measurements that does not come from entanglement. Local indistinguishability of this kind is linked to quantum data hiding and secret sharing [9]. The size of the smallest set tells how few signals are needed so that even two cooperating labs cannot start any useful measurement without risk to the orthogonality of the signals. With entangled signals the answer is exactly $d^2+1$. If $N(d)=L(d)$, the price for avoiding entanglement is only a factor $\sqrt{3/2}\approx1.22$. The published product sets need a factor of about 6.

### How an answer can be checked

**Answer "yes".** Submit a proof, for example an explicit family with $L(d)$ states for every $d$. The program below tests any member of the family.

**Answer "no".** Submit one value of $d$ and a proof that $L(d)$ states are not enough. The parity proof for $3\otimes4\otimes4$ in `sources.md` is a model. A failed numerical search is not a proof.

**One case.** A set for one $d$ is a small JSON file with integer or Gaussian-integer entries:

`python3 -I -B verify_proposal.py --check FILE`

The program checks orthogonality exactly. It then checks three matrix ranks modulo a prime. A rank modulo a prime is never larger than the true rank. So an accepted file is a proof of $N(d)\le n$.

**Partial results.** These help, but do not settle the question:

- a set with 32 states for $d=5$, or any set with fewer than 69;
- a proof that $N(5)>32$ (this settles the question with "no");
- a proof or disproof of the weaker statement $N(d)/d^2\to\sqrt{3/2}$;
- an explicit family with fewer than $6d^2-18d+24$ states for all large $d$.

**What the default run checks.** It runs 34 checks. It verifies the bounds and the parity step. It proves all new sets: 12, 15, 17, 18, 21 and 69 states. It accepts the published sets with 19, 48 and 14 states. It rejects wrong inputs: smaller subsets, changed amplitudes, a repeated state, the computational basis, the printed set of [8], a padded set and malformed files. It uses only the Python standard library and one thread. It takes about 6 seconds. It does not decide the question for all $d$.

### Sources

1. P. Yuan, G. Tian and X. Sun, [Strong quantum nonlocality without entanglement in multipartite quantum systems](https://doi.org/10.1103/PhysRevA.102.042228), *Physical Review A* **102**, 042228 (2020). Read in part as [arXiv:2003.07085v1](https://arxiv.org/abs/2003.07085). The question is in the Summary section.
2. H. Zhou, T. Gao and F. Yan, [Orthogonal product sets with strong quantum nonlocality on a plane structure](https://doi.org/10.1103/PhysRevA.106.052209), *Physical Review A* **106**, 052209 (2022). Read in part as [arXiv:2205.10813v2](https://arxiv.org/abs/2205.10813).
3. M.-S. Li and Y.-L. Wang, [Bounds on the smallest sets of quantum states with special quantum nonlocality](https://doi.org/10.22331/q-2023-09-07-1101), *Quantum* **7**, 1101 (2023). Read in part as [arXiv:2202.09034v4](https://arxiv.org/abs/2202.09034). Theorem 3 is the span test. Theorem 4 is the bound $d^2+1$.
4. F. Shi, M.-S. Li, M. Hu, L. Chen, M.-H. Yung, Y.-L. Wang and X. Zhang, [Strongly nonlocal unextendible product bases do exist](https://doi.org/10.22331/q-2022-01-05-619), *Quantum* **6**, 619 (2022). Read in part as [arXiv:2101.00735v3](https://arxiv.org/abs/2101.00735). It defines the strongest form.
5. X.-F. Zhen, M.-S. Li and H.-J. Zuo, [Strongest nonlocal sets with minimum cardinality in tripartite systems](https://doi.org/10.1103/PhysRevA.109.052422), *Physical Review A* **109**, 052422 (2024). Read in part as [arXiv:2405.15298v1](https://arxiv.org/abs/2405.15298).
6. F. Shi, G. Bai, X. Zhang, Q. Zhao and L. Li, [A minimum-cardinality genuinely unextendible product basis in three qutrits](https://arxiv.org/abs/2608.12785), arXiv:2608.12785v1 (August 2026), preprint. Its minimality claim is about genuinely unextendible bases, not about nonlocality.
7. B. Che et al., [The construction of sets with strong nonlocality using fewer states](https://doi.org/10.1016/j.physa.2023.128673), *Physica A* **619**, 128673 (2023). Only the abstract was read.
8. B. Che, Z. Dou, M. Lei and Y. Yang, [Strong nonlocal sets of UPB](https://arxiv.org/abs/2106.08699), arXiv:2106.08699v2 (2021), preprint. Read in part.
9. S. Halder, M. Banik, S. Agrawal and S. Bandyopadhyay, [Strong quantum nonlocality without entanglement](https://doi.org/10.1103/PhysRevLett.122.040403), *Physical Review Letters* **122**, 040403 (2019). Read in part as [arXiv:1808.00318](https://arxiv.org/abs/1808.00318). It introduces strong nonlocality and names the two applications.

Source [1] asks for the smallest set. Source [1] uses a slightly weaker form of nonlocality; `sources.md` explains the difference. No source that I read states the bound $L(d)$ or asks if it is reached. That exact question is my sharpening. I found no answer in the literature (searched 29 December 2026).

### Materials

Files with this proposal: `proposal.md`, `sources.md` (proofs, literature audit, file format), `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`. A public link will be added at submission.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, search and verifier. The searches use single-threaded C++ programs. The verifier uses only the Python 3 standard library.

### AI trajectory

To be added at submission.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
