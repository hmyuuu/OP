# Proofs, literature audit and file format

## 1. Conventions

Qubit 0 is the control $c$. Qubits 1 and 2 are the targets $`t_1,t_2`$. A CNOT equals a CZ between two Hadamard gates, and one-qubit gates are free. So CNOTs and CZs can be exchanged without changing the count.

Let $A$, $B$, $D$ be the numbers of CZs on the pairs $`(c,t_1)`$, $`(c,t_2)`$, $`(t_1,t_2)`$. The **degree** of a qubit is the number of CZs that act on it. The degrees of $`c,t_1,t_2`$ are $`A+B`$, $`A+D`$ and $`B+D`$.

## 2. Lemma 1: each target has degree at least 3

Take the target $`t_1`$. The other target follows, because $F$ is unchanged when $`t_1`$ and $`t_2`$ are exchanged.

**An invariant.** Write a three-qubit unitary as $`U=\sum_{ab}|a\rangle\langle b|_{t_1}\otimes U_{ab}`$, with 4×4 blocks $`U_{ab}`$ on the other two qubits. Define the 4×4 Gram matrix $`G_{(ab),(a'b')}=\mathrm{Tr}(U_{ab}U_{a'b'}^\dagger)`$. A one-qubit gate on $`t_1`$ before or after $U$ changes $G$ by a unitary conjugation. A unitary on the other two qubits before or after $U$ does not change $G$. So the spectrum of $G$ is invariant under both.

**Two CZs.** Suppose exactly two CZs act on $`t_1`$. All other gates act on $`t_1`$ alone or on the other two qubits. Up to the invariances above,

$$U=C_2\,(x\otimes V)\,C_1,\qquad C_k=|0\rangle\langle0|\otimes 1+|1\rangle\langle1|\otimes R_k .$$

Here $x$ is a one-qubit gate and $V$ is a unitary on the other two qubits. $`R_k`$ is a Pauli $Z$ on the partner of the $k$-th CZ. So $`R_k`$ is Hermitian, $`R_k^2=1`$ and $`\mathrm{Tr}R_k=0`$. The blocks are $`U_{ab}=x_{ab}R_2^aVR_1^b`$. Therefore

$$G_{(ab),(a'b')}=x_{ab}\bar x_{a'b'}\,\mathrm{Tr}\bigl(R_2^{a+a'}\,V R_1^{b+b'}V^\dagger\bigr).$$

- If exactly one of $`a+a'`$, $`b+b'`$ is odd, the trace is zero.
- If both are even, the trace is 4.
- If both are odd, the trace is $4w$ with $`w=\tfrac14\mathrm{Tr}(R_2VR_1V^\dagger)`$. This number is real, and $`|w|\le1`$.

So $G$ splits into two 2×2 blocks. Let $`\cos^2=|x_{00}|^2=|x_{11}|^2`$ and $`\sin^2=|x_{01}|^2=|x_{10}|^2`$. The spectrum is

$$4\cos^2(1+w),\quad4\cos^2(1-w),\quad4\sin^2(1+w),\quad4\sin^2(1-w).$$

These four numbers satisfy $`v_1v_4=v_2v_3`$. The products pair the first with the fourth, and the second with the third.

**Fredkin.** The blocks of $F$ on $`t_1`$ give the spectrum $(5,1,1,1)$ (checks 9 and 10). Each way to form two pairs gives the products 5 and 1. They are not equal (check 11). So degree 2 is impossible.

**Fewer CZs.** With one CZ or none, $G$ has rank at most 2. The rank for $F$ is 4. ∎

## 3. Lemma 2: the control has degree at least 3

$F$ commutes with $Z$ on $c$. Its blocks are $`F_0=1`$ and $`F_1=\mathrm{SWAP}`$. The spectrum of $`F_1^\dagger F_0`$ is $\{1,1,1,-1\}$. This is the "mux-spectrum" of Shende and Markov [1]. Their Theorem 18 says that degree at most 2 is possible only if some scalar multiple of this multiset splits into complex-conjugate pairs $`\{z,\bar z\}`$.

Suppose $`\lambda\{1,1,1,-1\}`$ splits like this. Then it is closed under conjugation. Its triple eigenvalue $`\lambda`$ is fixed by conjugation, so $`\lambda=\pm1`$. A real eigenvalue must then have even multiplicity. But the multiplicities are 3 and 1. This is a contradiction (check 14). ∎

The spectrum is the same as for the CCZ gate (check 13). By Theorem 17 of [1], $F$ and CCZ need the same degree on this qubit. That degree is 3.

## 4. Consequences

**At least five CNOTs.** The three degrees add up to twice the CNOT count. They are at least 3 each. So the count is at least 9/2, and therefore at least 5. This agrees with the theorem of Yu and Ying [3].

**Lemma 3. If the control has degree exactly 3, then $D\ge3$.** Lemma 2 shows that degree 3 is minimal for $c$. Theorem 22 of [1] then applies to $c$. It says that every one-qubit gate on $c$ is diagonal or anti-diagonal. Start the control in the state $|1\rangle$. It then stays in a computational basis state, up to a phase. So each CZ on $c$ acts on its target as a one-qubit gate, $1$ or $Z$. The remaining circuit on $`t_1,t_2`$ has $D$ CZs and implements SWAP up to a phase. SWAP needs three CNOTs [4]. So $D\ge3$. ∎

**Shape of a five-CNOT circuit.** The degree rule leaves $(A,B,D)=(2,2,1)$, $(2,1,2)$ and $(1,2,2)$. The control has degree 3 in the last two, with $D=2$. Lemma 3 excludes them. Only $(2,2,1)$ remains (check 16). I do not have a proof that excludes it.

**Six CNOTs.** If the control has degree 3, then $D=3$ exactly. Otherwise the control has degree 4, 5 or 6. The degree rule limits $D$ and leaves a finite list.

**If the answer is "no", the gap is positive.** The set of unitaries with at most six CNOTs is a finite union of continuous images of compact sets. It is compact. So the best process fidelity is attained, and it is less than 1 if the answer is "no".

## 5. Layouts and numerical search

A layout is a word in the letters A, B, D. Letter order is time order. I removed these cases:

- words in which some qubit has degree below 3 (Lemmas 1 and 2);
- words with four equal letters in a row. Such a block is a two-qubit gate, so three CNOTs are enough for it [4]. The circuit then has a shorter layout;
- words that agree after the exchange $`t_1\leftrightarrow t_2`$ or after time reversal. Both are symmetries, because $F$ is its own inverse.

This leaves 25 classes for five CNOTs, 134 for six and 467 for seven. Check 17 counts the first two. Lemma 3 was not used to shorten the search.

**Method.** A diagonal gate commutes with a CZ. So each CZ needs only two new angles on each of its qubits. A layout with $n$ CZs has $9+4n$ angles and one global phase. I minimized $`\|e^{i\varphi}U-F\|^2`$ with a batched Levenberg–Marquardt method. All runs were single-threaded.

| CNOTs | Seeds | Starts per class | Smallest squared distance | Process fidelity |
|---|---|---|---|---|
| 5 | 77 | 256 | 2.343145750508 | 0.728553390593 |
| 6 | 1, 101, 202 | 64 for each seed | 1.217927479819 | 0.853553390593 |
| 7 | 1 | 16 | below 1e-28 | 1 |

- Six CNOTs: ten classes reach the best value. It is the same for the three seeds to 12 digits.
- Seven CNOTs: 18 classes reach zero with 16 starts per class. More starts may find more classes.
- Calibration: the same code reaches the Toffoli gate with six CNOTs in 15 of the 134 classes (16 starts each).

This search is evidence. It is not a proof. A narrow global minimum can be missed.

**Exact near misses.** I rounded the best numerical angles to multiples of $`\pi/8`$ one at a time, and solved again for the others. This gave exact circuits:

| Circuit in the verifier | Layout | Exact property | Check |
|---|---|---|---|
| `C7` | DABBDAD | equals $F$ up to a scalar | 5 |
| `C6` | DAADAD | equals $`F\,e^{\pm i(\pi/8)ZZZ}`$ up to a scalar; process fidelity $`(2+\sqrt2)/4`$ | 6, 7 |
| `C5` | ADBAD | process fidelity $`((2+\sqrt2)/4)^2`$ | 8 |

`C6` and `C5` prove that these fidelities can be reached. They do not prove that the values are maximal.

## 6. Literature audit (29 December 2026)

I resolved every DOI below with Crossref. I read the arXiv version where one is given.

| Source | What I read | What it says about the question |
|---|---|---|
| Shende and Markov, QIC 9, 461 (2009), doi:10.26421/QIC8.5-6-8, arXiv:0803.2316v1 | Main theorems, Sections 4.1 and 7 | Poses it: "the CNOT-cost of the controlled-swap (Fredkin gate) remains unresolved." |
| Cruz and Murta, APL Quantum 1, 016105 (2024), doi:10.1063/5.0187026, arXiv:2305.18128 | Sections II and V, Table I | Seven CNOTs. Optimal "to the best of our knowledge". No lower-bound proof. |
| Yu and Ying, PRA 91, 032302 (2015), doi:10.1103/PhysRevA.91.032302, arXiv:1301.3727 | Abstract, introduction and theorem statements | Five arbitrary two-qubit gates are necessary and sufficient. |
| Vatan and Williams, PRA 69, 032315 (2004), doi:10.1103/PhysRevA.69.032315, arXiv:quant-ph/0308006 | Theorem 5 and Section VI | Three CNOTs suffice for two qubits. SWAP needs three. |
| Song, Chen and Hu, Quantum Inf. Process. 20, 96 (2021), doi:10.1007/s11128-021-03031-1, arXiv:2007.02490 | The Fredkin passage and its Fig. 4 caption | Says that five CNOTs with local gates suffice, and cites arXiv:2004.03134. See the note below. |
| Liu and Wei, NJP 22, 063026 (2020), doi:10.1088/1367-2630/ab8e13, arXiv:2004.03134 | Abstract, introduction, Fig. 1 caption | Five CNOTs with one-qutrit gates. Gives eight for qubit circuits. |
| Liu, Wei and Kwek, PR Applied 14, 054057 (2020), doi:10.1103/PhysRevApplied.14.054057, arXiv:2011.14713 | Introduction | Also gives eight as the CNOT cost, before the seven-CNOT circuit. |
| Nagarajan, Lockwood and Coffrin, QCS 2021, 55–63, doi:10.1109/QCS54837.2021.00010, arXiv:2111.11674 | Fredkin passage | Proves optimality of a circuit of Smolin and DiVincenzo inside one finite gate set. Does not treat CNOTs with arbitrary one-qubit gates. |
| Huang and Palsberg, ACM TQC 7(2) (2026), doi:10.1145/3787463 | Abstract only | Toffoli and diagonal gates with neighbor gates. The abstract does not mention Fredkin. |
| Zhang, Quantum Reports 8, 55 (2026), doi:10.3390/quantum8020055 | Abstract only | Exact CNOT cost of wire permutations. The controlled swap is not a wire permutation. |

**Note on arXiv:2007.02490.** Its sentence would contradict the numerical evidence here if it meant qubit circuits. Its cited source uses a third level. So the five-CNOT count does not apply to the statement of this problem.

**Search for later answers.** I ran web searches for a six- or seven-CNOT Fredkin proof. I listed the arXiv papers with "Fredkin" and "CNOT" in the abstract. I filtered the titles of works since 2015 that cite Shende and Markov, from OpenAlex (266 rows). I found no answer. This cannot exclude an unindexed result.

## 7. Candidate file format

A candidate is a JSON object. The list `circuit` is in time order.

```json
{"circuit": [["rx", 1, 4], ["cx", 1, 2], ["g", 0, [[["3/5",0,0,0,0,0,0,0],[0,0,0,0,"4/5",0,0,0]],
                                                  [[0,0,0,0,"4/5",0,0,0],["3/5",0,0,0,0,0,0,0]]]]]}
```

| Entry | Meaning |
|---|---|
| `["cx", a, b]` | CNOT with control `a` and target `b`; costs 1 |
| `["cz", a, b]` | CZ on `a`, `b`; costs 1 |
| `["rz", q, k]`, `["rx", q, k]` | $`e^{-ik(\pi/8)Z}`$, $`e^{-ik(\pi/8)X}`$ on qubit `q`, integer `k` |
| `["g", q, M]` | 2×2 matrix `M` on qubit `q` |

Each entry of `M` is a list of eight rationals $`r_0,\dots,r_7`$. It means $`\sum_j r_j e^{i\pi j/8}`$. `M` must be proportional to a unitary matrix. The factor is free.

With `"mode": "numeric"`, the file may use `cx`, `cz`, `rx`, `rz` with real angles $`\theta`$, for $`e^{-i\theta Z}`$ and $`e^{-i\theta X}`$. The tolerance is $`10^{-9}`$ in Frobenius distance.

Exit code 0 means that the circuit matches $F$ and has at most six CNOTs. In exact mode this answers the question "yes". In numeric mode it is evidence only.
