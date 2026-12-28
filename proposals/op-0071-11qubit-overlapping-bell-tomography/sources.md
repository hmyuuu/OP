# Sources, proofs and search record

## 1. Sources opened

| # | Source | What I read | What I use |
|---|---|---|---|
| 1 | K. Hansenne et al., *Phys. Rev. Lett.* **135**, 060801 (2025), [doi:10.1103/t6qb-kdcp](https://doi.org/10.1103/t6qb-kdcp), read as [arXiv:2408.05730v2](https://arxiv.org/abs/2408.05730) | Main text and the appendices on Pauli sets and on general projective settings | The local problem equals the covering-array problem. Nine non-Pauli product settings are enough for any number of qubits. |
| 2 | B. G. M. Araújo, M. M. Taddei, D. Cavalcanti, A. Acín, *Phys. Rev. A* **106**, 062441 (2022), [doi:10.1103/PhysRevA.106.062441](https://doi.org/10.1103/PhysRevA.106.062441), read as [arXiv:2112.03924v3](https://arxiv.org/abs/2112.03924) | Introduction and the section on settings and repetitions | It says that entangling measurements reduce the number of settings, and leaves them out because they are hard to build. |
| 3 | J. I. Kokkala et al., *J. Combin. Des.* **28**, 5 (2020), [doi:10.1002/jcd.21671](https://doi.org/10.1002/jcd.21671), read as [arXiv:1901.03594v2](https://arxiv.org/abs/1901.03594) | Section 1, Table 2 and its notes | Exact values of $\phi(n)$ up to $n=20$. |
| 4 | X. Bonet-Monroig, R. Babbush, T. E. O'Brien, *Phys. Rev. X* **10**, 031064 (2020), [doi:10.1103/PhysRevX.10.031064](https://doi.org/10.1103/PhysRevX.10.031064), read as [arXiv:1908.05628](https://arxiv.org/abs/1908.05628) | Text search for Clifford and commuting measurements | Background: a Clifford circuit followed by readout measures a set of commuting Pauli strings. |

DOIs, volumes and article numbers were checked against Crossref. I read the arXiv versions, not the journal PDFs.

## 2. The structure lemma

**Lemma.** Let $S$ be a set of commuting Pauli strings, each acting on one or two of the $n$ qubits. Then there are disjoint pairs of qubits and one letter for every other qubit such that

- on each pair $\{i,j\}$, $S$ contains only strings $`X_i\,\pi(X)_j,\ Y_i\,\pi(Y)_j,\ Z_i\,\pi(Z)_j`$ for one permutation $\pi$ of the letters;
- every other string in $S$ uses only the chosen letters of unpaired qubits.

*Proof.* Two Pauli strings commute if and only if they have different letters on an even number of shared qubits. Suppose two strings of $S$ have different letters on qubit $i$. They must differ on a second shared qubit $j$, so both act exactly on $\{i,j\}$, and they differ on both. Let $T$ be a third string that acts on $i$. Its letter on $i$ differs from that of at least one of the two. So $T$ also acts exactly on $\{i,j\}$. The same holds for a string that acts on $j$. Hence the pair is separate from the rest. The strings on it differ pairwise on both qubits, so there are at most three, and they follow a permutation. All remaining qubits have one letter each. ∎

A two-qubit basis that reads $`X\pi(X),Y\pi(Y),Z\pi(Z)`$ exists for each $\pi$: rotate one qubit by a local Clifford gate (for odd $\pi$ up to signs of the letters) and measure in the Bell basis. So the lemma describes exactly what a projective measurement on $n$ qubits can read, with any entangling circuit. The verifier repeats the lemma by brute force for $n=2,3,4$.

## 3. Upper bounds: doubling

Let $\phi(k)$ be the minimum for letters only.

**Construction.** $N(2k)\le\phi(k)+2$.

Take a set of $\phi(k)$ local settings for $k$ qubits. Give each column to two qubits. Two qubits with different columns see all nine letter pairs. Two qubits with the same column see $XX,YY,ZZ$. Add two settings in which each such pair is measured in a Bell basis, with the permutations $YZX$ and $ZXY$. They supply the other six.

With $\phi(4)=9$, $\phi(5)=11$ and $\phi(7)=12$ this gives $N(8)\le11$, $N(10)\le13$ and $N(14)\le14$.

## 4. Lower bounds

Suppose $n$ qubits are served by $M$ settings. Let $B_i$ be the set of settings in which qubit $i$ belongs to a Bell pair. Let $q_{ij}$ be the number of settings in which $i$ and $j$ are paired with each other.

**(a)** A setting in which $i$ and $j$ are paired together reads three of the nine letter pairs. A setting in which both are unpaired reads one. Any other setting reads none. So

$$M-|B_i\cup B_j|\ \ge\ 9-3q_{ij}.$$

**(b)** If $q_{ij}=0$ for some $j$, then $|B_i|\le M-9$. This holds in every case used here. Otherwise $i$ is paired with all $n-1$ others, so $|B_i|\ge n-1$.

- For $(n,M)=(8,11),(9,11),(9,12),(11,13)$, (a) then gives $9-3q_{ij}\le M-(n-1)\le4$, so $q_{ij}\ge2$ for every $j$. This needs $|B_i|\ge2(n-1)>M$, which is impossible.
- For $(5,10)$, suppose $|B_i|\ge2$. Then no $q_{ij}$ is zero, so $|B_i|\ge4$.
  - If $|B_i|\ge5$, then (a) gives $q_{ij}\ge2$ for every $j$, so $|B_i|\ge8$. Then (a) gives $q_{ij}\ge3$, so $|B_i|\ge12>10$. This is impossible.
  - If $|B_i|=4$, then $q_{ij}=1$ for every $j$, and (a) gives $B_j\subseteq B_i$. So exactly four settings contain Bell pairs. A setting of five qubits reads at most 6 two-qubit strings if it has a Bell pair and at most 10 if it has none. The total is at most $4\cdot6+6\cdot10=84$, but 90 are needed. This is impossible.

**(c)** Qubits that are never paired with each other need $\phi$ settings. Fill the paired places with any letters. So a set of $k$ such qubits needs $\phi(k)\le M$.

**Exhaustive search.** Stage 1 lists every layout, that is, every choice of Bell pairs and settings, up to renaming of qubits and settings, that satisfies (a) to (c). Stage 2 takes one layout and searches for the letters, one qubit at a time. A layout is excluded when no choice of letters reads all correlations. The permutations of the Bell pairs are free: two paired qubits are compatible if the unread letter pairs can be covered by $q_{ij}$ permutations. This holds if and only if each letter of either qubit occurs in at most $q_{ij}$ unread pairs (König's edge-colouring theorem).

| Qubits | Settings | Layouts | Solvable | Conclusion |
|---|---|---|---|---|
| 5 | 10 | 3 | 0 | $N(5)\ge11$ |
| 8 | 11 | 58 | 1 | positive control: finds the design of Section 3 |
| 9 | 11 | 54 | 0 | |
| 9 | 12 | 12,583 | 0 | $N(9)\ge13$ |

I ran the first and the last three rows with two programs: a C search with layouts from the `pynauty` package, and the Python verifier with its own canonical form. The layout counts and the results agree. The run for nine qubits uses the published value $\phi(8)=13$ in step (c), and the runs with 11 settings use $\phi(6)=12$.

**Values.** Deleting a qubit from a design gives a design, so $N(n)$ does not decrease. Therefore

$$N(3)=N(4)=9,\quad N(5)=\dots=N(8)=11,\quad N(9)=N(10)=13,\quad 13\le N(n)\le14\ \text{ for }11\le n\le14.$$

For $n=3$ a setting reads at most 3 of the 27 two-qubit strings. For $n=4$ it reads at most 6 of the 54.

**Large $n$.** By (b), each qubit is paired with at most $M-9$ others once $n$ is large. So at least $n/(M-8)$ qubits are never paired with each other, and $M\ge\phi(\lceil n/(M-8)\rceil)$. Since $\phi$ grows like $\log n$, Bell pairs do not change the leading growth.

## 5. Eleven qubits with thirteen settings

**Annealing.** The program changes letters, pairs and permutations at random and minimises the number of unread two-qubit strings, out of 495.

| Qubits | Settings | Best number unread | Remark |
|---|---|---|---|
| 8 | 11 | **0** | found in seconds |
| 10 | 13 | **0** | found in seconds, two of two runs |
| 9 | 12 | 7 | impossible (Section 4) |
| 11 | 13 | 6 | more than 50 anneals; with 14 settings the same program succeeds in seconds |
| 14 | 14 | 7 | a design exists, but annealing did not find it |

The last row shows that failure of this program is weak evidence.

**Few settings with Bell pairs.** I listed all layouts for eleven qubits and 13 settings in which at most two settings contain Bell pairs. Steps (a) to (c) leave 213 of them, with the published value $\phi(10)=14$ in step (c). The C search excluded every one. So a design with 13 settings has at least three settings with Bell pairs. By (b), no qubit is in more than four of them. Unlike the runs in Section 4, this search was not repeated with the Python program.

## 6. File format

`python3 -I verify_proposal.py --design FILE` reads

```json
{"n": 11, "settings": [{"local": "XZ..YXYZZXY", "bell": [[2, 3, "YZX"]]}]}
```

- Qubits are numbered from 0. `local` has one character for each qubit. A dot marks a qubit in a Bell pair.
- `[2, 3, "YZX"]` means that the setting reads $X_2Y_3$, $Y_2Z_3$ and $Z_2X_3$.

The program expands each setting into Pauli strings. It checks that they commute and that all one- and two-qubit strings occur.

## 7. Limits

- The count is of different settings, not of repetitions. The designs here are not claimed to reduce the total number of samples.
- The exhaustive searches are computer proofs. They have not been checked in a proof assistant.
- The annealing program and the C search are not part of the deliverables. Their results for eleven qubits are reported as search records only.
