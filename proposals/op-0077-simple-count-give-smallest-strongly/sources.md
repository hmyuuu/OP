# Sources, proofs and candidate format

Notation. The three parties are A, B, C with local dimensions $d_A,d_B,d_C$. A set has $n$ mutually orthogonal product states $|\psi_i\rangle=|a_i\rangle|b_i\rangle|c_i\rangle$. For a party $X$, the other two parties act jointly on a space of dimension $D_X=d_Ad_Bd_C/d_X$. Write $|w_i^X\rangle$ for the joint vector of these two parties. For example $|w_i^A\rangle=|b_i\rangle|c_i\rangle$ and $D_A=d_Bd_C$.

Call a pair $\{i,j\}$ **X-orthogonal** if the two local vectors of party $X$ are orthogonal. Call the pair **useful for X** if it is not X-orthogonal.

## 1. Proofs

### Lemma 1 (span test)

This is known: it is Theorem 3(b) of Li and Wang [3]. A short proof is given here.

Let $\mathcal L_X=\mathrm{span}\{|w_i\rangle\langle w_j| : i\ne j,\ \{i,j\}\text{ useful for }X\}$. *Every orthogonality-preserving measurement of the two parties other than $X$ is trivial if and only if $\dim\mathcal L_X=D_X^2-1$.*

*Proof.*

1. An effect $E$ preserves orthogonality if and only if $\langle x_i|x_j\rangle\langle w_i|E|w_j\rangle=0$ for all $i\neq j$. So $E$ must satisfy $\langle w_i|E|w_j\rangle=0$ for every useful pair. This says that $E$ is Hilbert–Schmidt orthogonal to $\mathcal L_X$.
2. The full states are orthogonal. So a useful pair has $\langle w_i|w_j\rangle=0$. So every operator in $\mathcal L_X$ is traceless, and $\dim\mathcal L_X\le D_X^2-1$.
3. If equality holds, the orthogonal complement of $\mathcal L_X$ is $\mathbb C\cdot 1$. So $E\propto1$.
4. If $\dim\mathcal L_X<D_X^2-1$, the complement contains a traceless operator. The space $\mathcal L_X$ is closed under the adjoint, so the complement contains a Hermitian traceless $H\ne0$. The two effects $\tfrac12 1\pm\epsilon H$ with small $\epsilon$ form a nontrivial orthogonality-preserving measurement. ∎

A measurement of one party alone is a special case of a joint measurement. So the three joint conditions also cover single parties.

### Proposition 2 (counting bound)

*If all three joint conditions hold, then*

$$n(n-1)\ \ge\ \sum_{X}\Bigl\lceil\tfrac{D_X^2-1}{2}\Bigr\rceil .$$

*Proof.* A useful pair adds two operators to $\mathcal L_X$: $|w_i\rangle\langle w_j|$ and its adjoint. So $X$ needs at least $\lceil(D_X^2-1)/2\rceil$ useful pairs. Each pair of states is orthogonal for at least one party. So a pair is useful for at most two parties. There are $n(n-1)/2$ pairs, so at most $n(n-1)$ uses. ∎

For $d_A=d_B=d_C=d$ this gives $N(d)\ge L(d)$, where $L(d)$ is the least $n$ with $n(n-1)\ge3\lceil(d^4-1)/2\rceil$. So $L(d)=\sqrt{3/2}\,d^2+O(1)$.

This improves the general bound of [3]. That bound is $n\ge D_X+1$, so $n\ge d^2+1$. It uses one party at a time and it holds for entangled states too. The step "at most two parties" needs product states.

### Proposition 3 (real amplitudes)

*If all local vectors are real in some local bases (up to phases), then $n(n-1)\ge\sum_X\bigl[\tfrac{D_X(D_X+1)}2-1\bigr]$.*

*Proof.* A useful pair adds one symmetric operator, $|w_i\rangle\langle w_j|+|w_j\rangle\langle w_i|$, and one antisymmetric operator. The traceless symmetric operators have dimension $D_X(D_X+1)/2-1$. So this many useful pairs are needed. Count as before. ∎

For $3\otimes3\otimes5$ the sum is $119+119+44=282>17\cdot16$. So real sets need at least 18 states. The explicit set in the verifier has 17 states. So complex amplitudes reduce the minimum there.

### Proposition 4 ($3\otimes4\otimes4$ needs 18 states)

*Proof.* Here $D_A=16$ and $D_B=D_C=12$. The needed numbers of useful pairs are 128, 72 and 72. The sum is 272.

1. For $n=17$ there are exactly $17\cdot16=272$ uses. So every count is exact. In particular exactly $136-128=8$ pairs are A-orthogonal.
2. Eight pairs touch at most 16 of the 17 states. So some state $v$ has no A-orthogonal partner.
3. All 16 other vectors $w_j$ are then orthogonal to $w_v$. They lie in a space of dimension 15. So they have a linear relation $\sum_jc_jw_j=0$.
4. This gives a relation among the operators $|w_v\rangle\langle w_j|$. The adjoint operators $|w_j\rangle\langle w_v|$ have a second, separate relation.
5. So $\dim\mathcal L_A\le256-2=254<255$. This contradicts Lemma 1. ∎

This is the only system found so far in which the counting bound is not reached.

### Theorem 5 (five exact minima)

*For product states with the strongest form of nonlocality, the minimum size is*

| System | $3\otimes3\otimes3$ | $3\otimes3\otimes4$ | $3\otimes3\otimes5$ | $3\otimes4\otimes4$ | $4\otimes4\otimes4$ |
|---|---|---|---|---|---|
| Minimum | 12 | 15 | 17 | 18 | 21 |

*Proof.* The lower bounds are Propositions 2 and 4. The upper bounds are the explicit sets `W333`, `W334`, `W335`, `W344`, `W444` in `verify_proposal.py`. The program checks orthogonality in integer arithmetic. It checks the ranks modulo a prime. Rank modulo a prime is never larger than the true rank, so the check is a proof. ∎

For $d=5$ the set `W555` proves $N(5)\le69$, so $32\le N(5)\le69$.

These results are new to this proposal, as far as my search shows. They have not been peer reviewed.

### Room left by the counting bound

Let the slack be $L(L-1)-3\lceil(d^4-1)/2\rceil$. It is the number of uses that may be wasted. A pair that is orthogonal for two parties wastes one use. A useful pair whose operators add nothing new also wastes one use.

| $d$ | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|
| $L(d)$ | 12 | 21 | 32 | 45 | 61 | 79 | 100 | 123 |
| Slack | 12 | 36 | 56 | 36 | 60 | 18 | 60 | 6 |
| Pairs to make orthogonal | 66 | 210 | 496 | 990 | 1830 | 3081 | 4950 | 7503 |
| Complex parameters $3(d-1)L$ | 72 | 189 | 384 | 675 | 1098 | 1659 | 2400 | 3321 |

I computed the slack for $3\le d\le10^6$. It is never zero. The smallest value is 6, at $d=10$. The case $d=10$ allows almost no waste, so it is a natural place to look for a counterexample.

## 2. What the small cases do and do not show

- For $d=3$ there are more parameters than orthogonality conditions. For $d\ge4$ there are fewer. The ratio of conditions to parameters grows like $0.2\,d$. So the success at $d=3,4$ is not a reason to expect success at large $d$. Sets for large $d$ need special structure.
- **Unproved idea for large $d$.** Colour the pairs of 16 types with three colours so that each colour is a Clebsch graph (Greenwood–Gleason colouring, cubic residue classes of the field with 16 elements). Colour A means "orthogonal for A", and so on. Give each type a local subspace for each party, and make subspaces orthogonal when the colour says so. Each colour class has independence number 5 (checked by computer). So the local subspaces can have relative dimension $5/16$, and $(5/16)^2\cdot16=1.5625>\sqrt{3/2}$. Repeat the colouring inside each type. Then each party gets one third of the pairs, with no overlap. This removes one obvious dimension obstruction to $N(d)/d^2\to\sqrt{3/2}$. I did **not** prove that the operators span. Even a full proof would settle only the leading order, not $N(d)=L(d)$.

## 3. Literature audit

"Read" means that I opened the text and checked the statement used here. "Metadata" means that I checked title, authors, journal and DOI at Crossref.

| # | Source | What it supports | Access |
|---|---|---|---|
| 1 | P. Yuan, G. Tian, X. Sun, PRA **102**, 042228 (2020), [doi:10.1103/PhysRevA.102.042228](https://doi.org/10.1103/PhysRevA.102.042228) | Poses the problem. Summary section: "can we find a smallest strongly nonlocal set in $C^3\otimes C^3\otimes C^3$, more generally in any tripartite systems". Gives sets with $6(d-1)^2$ states | Metadata; read in part as arXiv:2003.07085v1 |
| 2 | H. Zhou, T. Gao, F. Yan, PRA **106**, 052209 (2022), [doi:10.1103/PhysRevA.106.052209](https://doi.org/10.1103/PhysRevA.106.052209) | Repeats the question of [1] and gives "partial answers" under symmetry limits: 24 for $d=3$, 48 for $d=4$. Best general product set found: $6[(d-1)^2-d+3]$ states for $d\ge4$ | Metadata; read in part as arXiv:2205.10813v2 |
| 3 | M.-S. Li, Y.-L. Wang, Quantum **7**, 1101 (2023), [doi:10.22331/q-2023-09-07-1101](https://doi.org/10.22331/q-2023-09-07-1101) | Theorem 3: the span test. Theorem 4: the bound $\max_X D_X+1$ | Metadata; read in part as arXiv:2202.09034v4 |
| 4 | F. Shi et al., Quantum **6**, 619 (2022), [doi:10.22331/q-2022-01-05-619](https://doi.org/10.22331/q-2022-01-05-619) | Definition of the strongest form. The 19-state set for $d=3$. States that all then-known strongly nonlocal tripartite sets have the strongest form | Metadata; read in part as arXiv:2101.00735v3 |
| 5 | X.-F. Zhen, M.-S. Li, H.-J. Zuo, PRA **109**, 052422 (2024), [doi:10.1103/PhysRevA.109.052422](https://doi.org/10.1103/PhysRevA.109.052422) | With entangled states the minimum is exactly $d^2+1$. Its Table I lists the known product-set sizes | Metadata; read in part as arXiv:2405.15298v1 |
| 6 | F. Shi et al., arXiv:2608.12785v1 (August 2026), preprint | A 14-state three-qutrit product set. It claims that 14 is minimal for *genuinely unextendible product bases*. It does not claim that 14 is minimal for nonlocality | Read |
| 7 | B. Che et al., Physica A **619**, 128673 (2023), [doi:10.1016/j.physa.2023.128673](https://doi.org/10.1016/j.physa.2023.128673) | Conflicting claim, see below | Metadata and abstract only |
| 8 | B. Che et al., arXiv:2106.08699v2 (2021), preprint | Conflicting claim, see below | Read in part |
| 9 | S. Halder et al., PRL **122**, 040403 (2019), [doi:10.1103/PhysRevLett.122.040403](https://doi.org/10.1103/PhysRevLett.122.040403) | Introduces strong nonlocality. Links local indistinguishability to data hiding and secret sharing | Metadata; read in part as arXiv:1808.00318 |

### Two claims that conflict with the bound

- **Source 7.** The abstract says that the size "decreases from $O(d^2)$ to $O(d)$ while the strength of nonlocality is not affected". For the strongest form this is impossible, because $n\ge d^2+1$ is already a theorem of [3]. I could not read the full article, so I do not know which notion of nonlocality it uses. An early version (arXiv:2011.00924v1) was withdrawn by the authors as "not rigorous in some places". Its printed 72-state set for $d=5$ is not mutually orthogonal when read literally (48 non-orthogonal pairs). I do not use any number from these two texts.
- **Source 8.** The text says that 12 states are enough for $d=3$ and that 12 is minimal. It gives no proof of minimality. Its Eq. (3) lists 13 states, not 12. The exact rank is 73 for each joint party, not 80. So by Lemma 1 a nontrivial orthogonality-preserving measurement exists. The set does not have the strongest form. The number 12 is right, but the 12-state set and the proof in this proposal are different.

### Scope

- The problem uses the **strongest** form: only trivial joint measurements. "Strongly nonlocal" in [1] uses local irreducibility, which is weaker: a measurement may be nontrivial if it never eliminates a state. Every set accepted here is also strongly nonlocal in the weaker sense. The lower bounds here are proved only for the strongest form.
- I found no source that states the bound $L(d)$ or asks if it is reached. The exact question is my sharpening of the question in [1].
- Search date: 29 December 2026. I searched arXiv abstracts for "strongest nonlocal", "strong quantum nonlocality", "strongly nonlocal", "locally stable", "locally irreducible" and "nonlocality without entanglement", and I ran several web searches.

## 4. Candidate format

A candidate set is a JSON file:

```json
{"dims": [5, 5, 5],
 "states": [[[1,0,0,0,0], [0,1,0,0,0], [1,[0,1],0,0,0]], "..."]}
```

- Each state has three local vectors, in the order A, B, C.
- Each entry is an integer, or a pair `[re, im]` of integers.
- Vectors need no normalisation. Rational entries can be scaled to integers.

Command: `python3 -I -B verify_proposal.py --check FILE`. The exit code is 0 for "accepted", 1 for "rejected", 2 for bad input.

"Accepted" is a proof that the set has the strongest form. "Rejected: no certificate" means that a rank modulo one prime was too small. This is almost always a real failure, but it is not a proof of failure. Numbers outside $\mathbb Q(i)$ need another field; the same rank test applies.

## 5. How the explicit sets were found

A local search over Gaussian-integer vectors removed one to three states, added new orthogonal product states, and kept changes that raised the three ranks. It started from the 14-state set of [6]. Each search process used one thread; up to about five such processes ran at the same time. The search code is not needed to check the results.

For $d=5$ the search went from 80 states down to 69. Short runs (about 80 seconds each) at 58, 66 and 68 states ended one to three short of full rank. This is a weak search, so 69 is only an upper bound.

The search code uses fast approximate modular arithmetic. Its output was never trusted: every stated set was checked again by the exact verifier. That check rejected one group of early $d=5$ results, which came from a memory error in the search code. Those results are not used.
