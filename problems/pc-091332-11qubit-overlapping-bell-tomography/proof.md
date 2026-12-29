# Fourteen settings are needed to read every two-qubit correlation of eleven qubits

**Status: Full Solution** (computer-assisted proof). The answer to the question is $N(11)=14$. No set of 13 settings works.

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

There are $n$ qubits. A **setting** is one projective measurement on all $n$ qubits. Any entangling circuit before readout is allowed. No extra qubits are allowed. A setting **reads** a Pauli string if the string is diagonal in the measured basis. $N(n)$ is the least number of settings that together read all Pauli strings of weight one and two.

**Theorem 1.** No 13 settings read all Pauli strings of weight one and two on eleven qubits.

**Theorem 2.** $N(11)=N(12)=N(13)=N(14)=14$.

**Corollary 3.** $N(n)\in\{14,15\}$ for $15\le n\le 20$.

What is proved by hand: the normal form (Section 2), the bounds (Section 3), the correctness of the search (Section 4), and the upper bounds (Section 5). What is proved by computer: the search itself, which ends without a design (Section 6). `verify_all.py` repeats the whole search from nothing. It uses no published table as input.

## 2. Normal form of a setting

**Lemma 1.** For every setting there are disjoint pairs of qubits, and one letter $X$, $Y$ or $Z$ for every other qubit, such that every string of weight one or two that the setting reads is of one of these kinds:

- on a pair $\{i,j\}$: one of $X_i\pi(X)_j,\ Y_i\pi(Y)_j,\ Z_i\pi(Z)_j$, for one permutation $\pi$ of the letters;
- a string that uses only the chosen letters of unpaired qubits.

Conversely, for all such choices one setting reads all these strings.

*Proof.* Strings that are diagonal in one basis commute. Two Pauli strings commute if and only if they have different letters on an even number of shared qubits.

Let $S$ be the set of strings that are read. Suppose two strings of $S$ have different letters on qubit $i$. Then they also have different letters on a second shared qubit $j$. Both have weight at most two, so both act exactly on $\{i,j\}$. Let $T\in S$ act on $i$. Its letter on $i$ differs from the letter of at least one of the two strings. By the same argument with that string, $T$ acts exactly on $\{i,j\}$. The same holds for a string that acts on $j$. So $\{i,j\}$ is separate from the rest. Two different commuting strings that act exactly on $\{i,j\}$ differ on both qubits. So the strings on $\{i,j\}$ define an injective partial map of letters. It extends to a permutation $\pi$. If no such two strings exist for a qubit, all strings of $S$ that act on it use one letter there.

Conversely, the listed strings commute, so they have a common eigenbasis. ∎

We may replace every setting by a full setting of this form. It reads at least as much. The pairs are called **Bell pairs**. If qubit $i$ is in a Bell pair in setting $r$, we say that $i$ has a **Bell slot** at $r$.

A **design** is a list of $M$ such settings that reads all strings of weight one and two.

## 3. Bounds

Let a design with $M=13$ settings on $n=11$ qubits be given. Let $B_i$ be the set of Bell slots of qubit $i$. Let $q_{ij}$ be the number of settings in which $i$ and $j$ are a Bell pair. If $q_{ij}\ge1$, call $i$ and $j$ **partners**. Otherwise call them **unpaired with each other**.

**Lemma 2.** For $i\ne j$: $|B_i\cup B_j|\le 4+3q_{ij}$.

*Proof.* There are nine letter pairs to read on $\{i,j\}$. A setting reads one of them if both qubits are outside Bell pairs. It reads three if $i,j$ are a Bell pair. It reads none in all other cases. So $9\le(13-|B_i\cup B_j|)+3q_{ij}$. ∎

**Lemma 3.** $|B_i|\le4$ for every qubit $i$.

*Proof.* Suppose $|B_i|\ge5$. By Lemma 2, $q_{ij}\ge1$ for all ten other qubits $j$. In each slot $i$ has one partner, so $|B_i|=\sum_jq_{ij}\ge10$. Then $10\le4+3q_{ij}$ gives $q_{ij}\ge2$ for all $j$. So $|B_i|\ge20>13$, a contradiction. ∎

**Lemma 4.** In the settings where qubit $i$ is outside Bell pairs, each of its letters occurs at least three times.

*Proof.* Qubit $i$ has at most four partners. So there is a qubit $j$ that is unpaired with $i$. All nine letter pairs on $\{i,j\}$ are then read in settings where both are outside Bell pairs. Each letter of $i$ occurs in three of these letter pairs. ∎

**Lemma 5.** Let $q=q_{ij}\le2$. Take the letter pairs on $\{i,j\}$ that are not read by the settings where both qubits are outside Bell pairs. Each letter of $i$ occurs in at most $q$ of them, and so does each letter of $j$.

*Proof.* These letter pairs must be read by $q$ Bell settings. Each Bell setting reads a permutation. A permutation contains each letter of $i$ once and each letter of $j$ once. ∎

**Lemma 6.** Some set of three qubits is mutually unpaired.

*Proof.* Choose a qubit and delete it and its at most four partners. At least six qubits remain. Do the same again. At least one qubit remains. Choose it. ∎

## 4. The search

A set of mutually unpaired qubits is called **independent**. Let $k$ be the largest size of an independent set in the design. By Lemma 6, $k\ge3$. Among the independent sets of size $k$, let $I$ be one with the most Bell slots in total. Call this total $B_0$.

**Fact 1.** For $k<11$, each of the $11-k$ other qubits has a partner in $I$. Otherwise it could be added to $I$. All partners of members of $I$ are outside $I$. So $B_0\ge T:=11-k$.

The search has two stages. Stage 1 lists all candidates for $I$. Stage 2 adds the other qubits.

A qubit is stored as a **column** of 13 entries. An entry is a letter or a blank. A blank marks a Bell slot. Two columns are **compatible** if they show all nine letter pairs in the settings where both have letters. The members of $I$ are pairwise compatible.

The search treats two arrays as the same if one arises from the other by renaming settings, qubits, or the letters of single qubits. These operations map designs to designs.

### 4.1 Stage 1: independent sets

We need all arrays of $k$ pairwise compatible columns, with at most four blanks per column, at least three uses of each letter in each column, and at least $T$ blanks in total. Two methods are used.

*Direct method* ($k=3,4,5$). Order the columns of $I$ by number of blanks, largest first. Then the first $m$ columns contain at least $mT/k$ blanks, because they contain at least the average. So the program starts with all single columns that have at least $T/k$ blanks. It then adds one column at a time in all possible ways. It keeps an array of $m$ columns only if it has at least $mT/k$ blanks. The new column never has more blanks than an earlier one.

*Filling method* ($k\ge6$). Put arbitrary letters in the blanks of $I$. The columns stay pairwise compatible. The result is a covering array $\mathrm{CA}(13;k,3)$: 13 rows, $k$ columns, three letters, and every two columns show all nine letter pairs. So the program lists all covering arrays with 13 rows, one column at a time. Every subset of columns of a covering array is a covering array, so this list is complete. Then it replaces entries by blanks in all ways that keep the columns compatible and give at least $T$ blanks. There is no $\mathrm{CA}(13;10,3)$, so $k\le9$. This also excludes a design without Bell pairs, which has $k=11$.

*Repeated arrays.* After each step the program replaces each array by a normal form and stores each normal form once. The normal form is always a renaming of the array itself. So two arrays with the same normal form are equivalent, and no class is lost. If the program fails to recognise two equivalent arrays, it only does extra work.

### 4.2 Stage 2: the other qubits

Let $m$ qubits be placed, with $I$ among them. A Bell slot of a placed qubit is **open** if its partner is not yet placed. At the start all slots of $I$ are open.

While $m<11$, the set $I$ has an open slot, by Fact 1. The program chooses one open slot $(i,r)$ of $I$. The partner of $i$ in setting $r$ is one of the missing qubits. The program places this qubit next, in all possible ways:

- a set of at most four Bell slots that contains $r$ (Lemma 3);
- for each of these slots, either a partner among the placed qubits with an open slot in that setting, or no partner yet. The slot at $r$ gets the partner $i$;
- letters in the other settings, up to renaming, each at least three times (Lemma 4). The unread letter pairs with each placed qubit $j$ must satisfy Lemma 5 with the chosen value of $q_{ij}$. For $q_{ij}\ge3$ there is no condition.

All partners among the placed qubits are fixed at this moment. So $q_{ij}$ is final for all placed pairs. The program evaluates all open slots of $I$ and takes one with the fewest ways. If a slot has no way, the branch ends.

A branch also ends if one of these necessary conditions fails:

- **(P1)** Lemma 2 holds for all placed pairs.
- **(P2)** In each setting the number of open slots is at most the number of missing qubits. A missing qubit closes at most one open slot in each setting.
- **(P3)** No independent set of placed qubits has more than $k$ members.
- **(P4)** Every independent set of $k$ placed qubits has at least as many open slots as there are missing qubits. This is Fact 1 for that set, which also has the largest size.
- **(P5)** No independent set of $k$ placed qubits has more than $B_0$ Bell slots. This is the choice of $I$.

If a design existed, its set $I$ would appear in Stage 1 for its value of $k$. In Stage 2 the branch that follows the design would never end early. It would place all 11 qubits with no open slot. So if no branch does this for any $k$ from 3 to 9, there is no design.

## 5. Upper bounds

This construction is from the problem statement. Take the 12 local settings of `verify_all.py` that serve seven qubits (list `CA12_7`). Give each column to two qubits. Two qubits with different columns show all nine letter pairs. Two qubits with the same column show $XX,YY,ZZ$. Add two settings in which each such pair is a Bell pair, with $\pi=(X\to Y,Y\to Z,Z\to X)$ and with its inverse. They read the other six letter pairs. This gives 14 settings for 14 qubits. The verifier checks all $42+819$ strings.

If one deletes a qubit from a design, a design remains. Its Bell partners are measured along $X$. So $N(n)$ does not decrease with $n$, and $N(n)\le14$ for $n\le14$.

## 6. Result of the search

Program: C++ source inside `verify_all.py`. "Sets" is the number of arrays from Stage 1. "Nodes" is the number of placed configurations in Stage 2 with $k,k+1,\dots$ qubits.

| $k$ | $T=11-k$ | Sets | Nodes with $k,k+1,\dots,11$ qubits | Designs |
|---|---|---|---|---|
| 3 | 8 | 72 | 72, 79 691, 5 122 691, 1 232 405, 11 771, 27, 0, 0, 0 | 0 |
| 4 | 7 | 49 274 | 49 274, 1 040 076, 2 078 117, 2 630 736, 250 020, 0, 0, 0 | 0 |
| 5 | 6 | 41 103 | 41 103, 3 144, 205, 13, 19, 0, 0 | 0 |
| 6 | 5 | 3 397 | 3 397, 30, 0, 0, 0, 0 | 0 |
| 7 | 4 | 326 | 326, 0, 0, 0, 0 | 0 |
| 8 | 3 | 0 | – | 0 |
| 9 | 2 | 0 | – | 0 |

The run took 18 minutes on one thread of an Apple M4.

No branch places all 11 qubits. No branch places more than nine. This proves Theorem 1. ∎

**Proof of Theorem 2.** Theorem 1 gives $N(11)\ge14$. Section 5 gives $N(14)\le14$. $N$ does not decrease. ∎

**Proof of Corollary 3.** $N(n)\ge N(11)=14$. A covering array $\mathrm{CA}(15;20,3)$ exists [1, Section 4], so 15 local settings serve 20 qubits. ∎

## 7. Why the search can be trusted

- **Published counts.** The program lists all covering arrays with 13 rows. It finds 16, 937, 53 523, 739 845, 752 165, 24 934, 5, 4 and 0 classes for $k=2,\dots,10$. These are the numbers in Table 1 of [1]. The numbers for 11 and 12 rows also agree.
- **Positive controls.** The same program finds a design for 8 qubits with 11 settings and one for 10 qubits with 13 settings. The verifier turns both into explicit settings and checks every string.
- **Known negative cases.** The same program finds no design for 9 qubits with 11 or 12 settings. This agrees with the problem statement, which used another method.
- **A second language.** A Python search with separate code treats 8 and 9 qubits with 11 settings. It gives the same answers and the same numbers of independent sets.
- **Negative controls.** The design checker rejects damaged designs. The search misses the 8-qubit design when the slot cap of Lemma 3 is set too low on purpose.
- **An earlier program.** I first solved the problem with a separate C++ program. It uses the `nauty` library for repeated arrays and has its own code for both stages. It finds the same numbers of sets for $k=3,\dots,9$ and no design for any $k$. Most of its runs do not use (P4) and (P5). Its sources and logs are in `scratch/first_program/`. They are not part of the proof.

## 8. Scope

- The theorem counts different settings. It says nothing about the number of repetitions of each setting.
- Settings are projective measurements on the $n$ qubits. Extra qubits and general POVMs are not covered.
- "Read" means diagonal in the measured basis, as in the problem. The theorem does not cover schemes that compute a correlation from several settings. Reference [2] shows that nine settings are enough in that case, for every $n$.
- The exclusion is a computer proof. It has not been checked in a proof assistant.
- Whether $N(15)$ is 14 or 15 is not decided here.

## Sources

1. J. I. Kokkala, K. Meagher, R. Naserasr, K. J. Nurmela, P. R. J. Östergård, B. Stevens, *On the structure of small strength-2 covering arrays*, Journal of Combinatorial Designs **28**, 5–24 (2020), [doi:10.1002/jcd.21671](https://doi.org/10.1002/jcd.21671). Read as [arXiv:1901.03594](https://arxiv.org/abs/1901.03594): Table 1 (numbers of covering arrays) and Section 4 (a $\mathrm{CA}(15;20,3)$ exists). The proof of Theorems 1 and 2 does not use it.
2. K. Hansenne et al., *Optimal overlapping tomography*, Physical Review Letters **135**, 060801 (2025), [doi:10.1103/t6qb-kdcp](https://doi.org/10.1103/t6qb-kdcp). Abstract read at [arXiv:2408.05730](https://arxiv.org/abs/2408.05730). Used only in Section 8.
3. Problem statement: [physics-commons issue 12329](https://github.com/OpenRSI-Foundation/physics-commons/issues/12329), read as the local copy `PROBLEM.md` with `sources.md`. The structure lemma, the bound of Lemma 2 and the doubling construction are from there.
