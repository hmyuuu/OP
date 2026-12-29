# Evidence and exact checks for one-way discrimination in dimension 13

**Result of the audit, 29 December 2026.** The specific question is whether some six members of the cyclic Weyl Bell basis in local dimension 13 are perfectly distinguishable globally but impossible to distinguish by one-way LOCC. The published results located here give a lower bound of six and an upper bound of eight on the least such size. The construction below lowers the upper bound to seven. It leaves an adjacent-integer gap. I found no source settling the six-state case. This is a dated search finding, with no claim of priority for the construction.

## What the papers establish

The numbers match the proposal. Each journal entry was opened directly, and the linked manuscripts were inspected for the relevant statements. The publication dates below are journal dates.

1. **Heng Fan**, “Distinguishability and Indistinguishability by Local Operations and Classical Communication,” [Phys. Rev. Lett. 92, 177905](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.92.177905), 30 April 2004, DOI `10.1103/PhysRevLett.92.177905`. The [manuscript](https://arxiv.org/pdf/quant-ph/0311026), opening theorem and proof, assumes prime dimension and uses the pair count $\binom{\ell}{2}\le d$. The protocol below makes the communication direction explicit.
2. **Jiang-Tao Yuan, Cai-Hong Wang, Ying-Hui Yang and Shi-Jiao Geng**, “Constructions of one-way LOCC indistinguishable sets of generalized Bell states,” [Quantum Information Processing 18, 145](https://link.springer.com/article/10.1007/s11128-019-2257-y), 29 March 2019, DOI `10.1007/s11128-019-2257-y`. The journal page and Crossref confirm the article and its focus on the minimum. For the theorem numbering and open question I used the freely accessible [author manuscript](https://arxiv.org/pdf/1805.09211), whose title differs slightly. Lemma 1 gives the probe test. Theorem 1 gives the odd-dimensional family, Table 1 has the $d=13$ entry eight, and the conclusion on p. 9 explicitly asks for the exact minimum for $d=6$ and $d\ge8$. The $d=6$ part was subsequently resolved.
3. **Cai-Hong Wang, Jiang-Tao Yuan, Mao-Sheng Li, Ying-Hui Yang and Shao-Ming Fei**, “Local unitary classification of sets of generalized Bell states in $\mathbb C^d\otimes\mathbb C^d$,” [EPJ Quantum Technology 12, 87](https://link.springer.com/article/10.1140/epjqt/s40507-025-00393-8), 28 July 2025, DOI `10.1140/epjqt/s40507-025-00393-8`. **This open-access peer-reviewed article explicitly frames the unresolved problem.** In §1 the authors distinguish the unrestricted maximally entangled case from the basis-restricted $f_{\rm GBS}(d)$, give the previously determined dimensions 2, 3, 4, 5 and 7 and identify the rest as unknown. Their §4 treats dimension six. The basis conventions in §2 match the proposal. Also checked the [manuscript](https://arxiv.org/pdf/2503.23073).
4. **T. Hashimoto, M. Horibe and A. Hayashi**, “Simple criterion for local distinguishability of generalized Bell states in prime dimension,” [Phys. Rev. A 103, 052429](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.103.052429), 25 May 2021, DOI `10.1103/PhysRevA.103.052429`. In the [full text](https://arxiv.org/pdf/2102.07400), Theorem 2 requires exactly $d$ states. Section V explains the use of completeness in Eqs. (28)–(29). Six orthonormal vectors in dimension 13 need not resolve the identity.

### Search for a later solution or a hidden implication

- Searched the public web and arXiv for combinations of “generalized Bell states”, “one-way LOCC”, “minimum cardinality”, “indistinguishable GBS”, “fGBS(13)”, “six”, “d=13”, “prime dimension”, “detectors”, “F equivalence”, “Gabor” and “orthogonal time frequency shifts”. Also searched for work after July 2025. Reviewed arXiv full-text search results for the cardinality and prime-dimensional necessity questions.
- Crossref title query `generalized Bell states`, from 2024-01-01, first 100 ranked records. OpenAlex title and title/abstract searches for the same phrase from that date returned 4 and 20 records respectively. Forward searches in OpenAlex on the pairs of work IDs `W2933625364|W3129932018` and `W4412689297|W4409163553` returned 15 and 8 records, with overlap. These are discovery tools. The references used for claims were checked at their sources.
- Yuan, Yang and Wang, [Quantum 6, 763 (2022)](https://quantum-journal.org/papers/q-2022-07-14-763/), [p. 8](https://arxiv.org/pdf/2109.07390), discuss the all-directions conjecture and a counterexample in another prime dimension. Their Theorem 3 is about dimension five. Thus direction coverage alone cannot simply be promoted to an indistinguishability theorem here.
- Wang et al., [Phys. Rev. A 111, 042408 (2025)](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.111.042408), [full text](https://arxiv.org/pdf/2504.11747), Theorem 2, classify four-state instances in dimension six. Their distinction between a detector and an arbitrary feasible probe matters here.
- The [2026 paper on generalized symplectic representations](https://journals.aps.org/pra/abstract/10.1103/xwyr-sr6l) concerns transformations of subsets of Weyl operators. Its abstract gives equivalence tools, with no claimed resolution of this threshold. Li et al., [arXiv:2608.22393](https://arxiv.org/pdf/2608.22393), study inclusion-minimal local indistinguishability and construct product-state families. Minimality under deletions is weaker than minimum cardinality.
- This audit separates the fixed cyclic Bell basis, unrestricted maximally entangled sets, optical Bell analyzers, assisted protocols and two-way discrimination. Search engines can miss unpublished work and newly indexed papers. The seven-state construction and the 60-case enumeration below are derived here.

## Exact operational reduction

All subscripts are modulo $p=13$. Write $W_{a,b}=X^aZ^b$ and $\Delta=(S-S)\setminus\{0\}$. The Weyl matrices have trace zero except for the identity, by the cyclic shift or a geometric sum. Since $W_s^\dagger W_t$ is a phase times $W_{t-s}$, the Bell states are mutually orthogonal and can be read by a joint measurement.

For a positive effect $A$ of Alice's measurement the unnormalized conditional state on Bob's side is $W_s A^T W_s^\dagger/p$. Its trace is $\operatorname{tr}(A)/p$ for every label. This remains true for a general local instrument after discarding Alice's output. If Bob can discriminate with certainty, these positive matrices have pairwise orthogonal ranges. Indeed his effect for one label must act as the identity on that range and annihilate all the others. Pick one nonzero effect and any unit $u$ in the range of $A^T$. Then the $W_su$ are orthonormal. For continuous outcomes one may use the POVM density with respect to its trace measure. Perfect success for a finite list of labels gives the same conditions almost everywhere.

Conversely, if such a $u$ exists, set $u_t=W_tu$ for all $p^2$ labels. Weyl conjugation changes each $W_v$ only by a phase, so $W_su_t$ are again orthonormal at fixed $t$. Summing over modulations kills all off-diagonal entries of $|u\rangle\langle u|$, then summing the shifts gives $\sum_t|u_t\rangle\langle u_t|=pI$. Alice uses the POVM with effects $|\overline{u_t}\rangle\langle\overline{u_t}|/p$. Given $t$, Bob measures in a completion of the orthonormal set. This proves the probe equivalence even with arbitrary local measurements. The test is

$$
H_{a,b}(u)=\langle u,W_{a,b}u\rangle
=\sum_{j=0}^{12}\overline{u_{j+a}}u_j\omega^{bj}=0,
\qquad(a,b)\in\Delta,\qquad \|u\|^2=1.
$$

The equations for opposite displacements are complex conjugates up to nonzero phases. Reversing the communicating parties transposes the matrices, which maps $(a,b)$ to $(-a,b)$ up to phase. The symmetry argument below also covers that reflection.

## Proof of the lower bound

The 168 nonzero labels partition into 14 lines through zero, each with 12 nonzero members. An unordered pair forbids at most one line, because its two directed differences are negatives. Five labels forbid at most ten. A clean line gives an exact solution.

- For the vertical line use $u=|0\rangle$. Every required shift is nonzero.
- For the line $b=ma$ use $u_j=\omega^{7mj^2}/\sqrt{13}$, where $2\cdot7=1\pmod {13}$. In $H_{a,b}$ the exponent becomes $(b-ma)j-7ma^2$, giving zero off this line.

Thus $f_{\rm GBS}(13)\ge6$. The program checks the zero pattern for all $14\cdot168$ pairs of a probe and a nonidentity displacement. At $\omega$, an integer coefficient list indexed by exponents $0,\ldots,12$ sums to zero exactly when the coefficients are all equal. This follows from $\Phi_{13}(z)=1+z+\cdots+z^{12}$, irreducible by Eisenstein after translating by one.

## Two upper bounds from the same Fourier test

Define $D_a=\{b:(a,b)\in\Delta\}$. Suppose for some $r\ne0$ that

$$
D_0\supseteq\mathbb F_{13}\setminus\{0,r,-r\},\quad
D_1\supseteq\mathbb F_{13}\setminus\{0\},\quad 0\in D_2.
$$

Let $p_j=|u_j|^2$ and $v_j=\overline{u_{j+1}}u_j$. Inverting the Fourier transform at shift one gives $v_j=\lambda$ for all $j$. If $\lambda\ne0$, then all entries are nonzero and

$$
v_jv_{j+1}=p_{j+1}\overline{u_{j+2}}u_j,\qquad
H_{2,0}=\lambda^2\sum_j\frac{1}{p_{j+1}}\ne0.
$$

The sum of the reciprocals is strictly positive. This contradicts $0\in D_2$. For $\lambda=0$ no two adjacent entries are simultaneously nonzero. Each occupied position needs a distinct unoccupied successor, giving support at most six.

But at shift zero, Fourier inversion leaves $p_j=A+B\omega^{rj}+C\omega^{-rj}$ with $A=1/13$. Multiplying by $z=\omega^{rj}$ gives a nonzero polynomial $Bz^2+Az+C$ at thirteen distinct points. At most two entries can vanish, forcing support at least eleven. This contradiction proves infeasibility. The verifier expands all 286 three-row determinants over the cyclotomic field, enumerates every support mask, and checks the product identity as formal monomials. The nonzero-constant branch also uses the elementary positivity argument just given.

| Family | Labels | Missing from $D_0$ | Missing from $D_1$ | $D_2$ |
|---|---|---|---|---|
| [2], Theorem 1 at $d=13$ | $(0,0),(2,0)$ and $(1,b)$ for $b=1,3,5,7,9,11$ | $0,1,12$ | $0$ | $0$ |
| This proposal | $(0,0),(0,1),(0,3),(1,12),(1,4),(1,8),(2,1)$ | $0,6,7$ | $0$ | $0,1,11$ |

For the seven-state set the second-coordinate lists at shifts $0,1,2$ are $A_0=\{0,1,3\}$, $A_1=\{12,4,8\}$, $A_2=\{1\}$. Within-list differences give $D_0$ after dropping zero. The nine differences $A_1-A_0$ and three differences $A_2-A_1$ partition the twelve nonzero residues. Finally $A_2-A_0$ contains zero. This reuses the Fourier obstruction of [2] with a different arrangement of labels. The verifier checks all seven deletions by finding an actual clean-line probe for each. That deletion check alone cannot rule out a different obstructed six-set.

## Why 60 cases suffice

Translations preserve differences. The following maps on labels preserve probe feasibility in both directions.

1. Fourier conjugation with matrix $\omega^{jk}/\sqrt{13}$ maps $(a,b)$ to $(-b,a)$.
2. The diagonal unitary with entries $\omega^{7mj^2}$ gives $(a,b)\mapsto(a,b+ma)$ up to a Weyl phase.
3. Basis permutation $|j\rangle\mapsto|hj\rangle$, $h\ne0$, gives $(ha,b/h)$.
4. Complex conjugation sends $(a,b)$ to $(a,-b)$ and conjugates the probe.

The first three generate determinant-one matrices. Row exchange with a sign gives a nonzero pivot, the two shear directions eliminate off-diagonal entries, and the remaining diagonal is of the displayed form. Including the last map gives precisely determinant $\pm1$. These transformations transport probes by conjugation or complex conjugation. No assertion about the full group of local equivalences is needed.

A six-set covering all lines has 15 unordered pairs in 14 directions. Only one direction can repeat, exactly twice. A collinear triple would already use one direction three times. Thus every ordered triple $i,j,k$ is a frame. Put $U=j-i$, $V=k-i$, $d=\det(U,V)$ and take $r=\min(d,13-d)$ using the representative $1\le d\le12$. The unique affine map taking this triple to $(0,0),(1,0),(0,r)$ is

$$
t\longmapsto\left(\frac{\det(t-i,V)}d,\frac{r\det(U,t-i)}d\right).
$$

Its determinant is $r/d=\pm1$. Under an allowed change of coordinates the signed area changes by at most a sign, so corresponding triples yield exactly the same normalized tuple, including the lexicographically sorted remaining three points. Conversely a shared tuple gives an equivalence by composing the two maps. This proves that the minimum of the normalized tuples is a complete key for this chosen group action.

The checker takes the six possible $r$ and all $\binom{166}{3}$ tails. Of 4,491,960 tuples, 5,040 cover every direction. Removing the frame images of one surviving tuple at a time yields 60 disjoint classes. The first representative is $((0,0),(1,0),(0,1),(1,2),(2,8),(8,11))$. It blocks all 14 line probes but has no assigned feasibility verdict.

A fixed image tuple occurs once for each stabilizing transformation of the source set, since each affine map is determined by the frame. The 120 ordered frames per set give 24 classes with stabilizer size one and 36 with size two. They account for $24\cdot120+36\cdot60=5040$ tuples. The group has $13^2$ translations, $13^2-1$ choices for a nonzero first column and $2\cdot13$ second columns with allowed determinant. Orbit–stabilizer gives $2\cdot13^3(13^2-1)(24+36/2)=31{,}004{,}064$ surviving sets among $\binom{169}{6}=29{,}581{,}203{,}652$. All others admit clean-line probes. The six-state task is to test arbitrary complex probes in these 60 cases. As an independent cross-check, fixing an unrestricted affine frame at $(0,0),(1,0),(0,1)$ and counting slopes directly yielded 840 surviving tails. Allowing all six area classes up to sign recovered the same 60 representatives. The unrestricted normalization in this cross-check is for counting only. It does not assume that arbitrary determinants preserve probe feasibility.

## Reproduction and candidate format

Run from the package directory with Python 3.8 or later. The default run has no file, network or package dependencies.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 verify_proposal.py
python3 verify_proposal.py --list
python3 verify_proposal.py --check answer.json
```

The first command after the export checks the bracket, the enumeration and controls. The second prints a JSON array indexed from 0 to 59. The third checks a solver-supplied file and returns zero only on acceptance. Use exact integers or quoted rational strings such as `"-2/7"` for coefficients. Indices are JSON integers. The polynomial format is intended for bounded, trusted files. Very large certificates can require separate resource review. These are sufficient formats for independently replayable answers. A rigorous human proof remains admissible.

### Equations common to both answers

For each representative the checker builds rational polynomials in real variables. Their variable IDs are

| IDs | Meaning |
|---|---|
| 0, 1 | $c,s$ giving $z=c+is$ |
| 2 through 14 | $\operatorname{Re}u_0,\ldots,\operatorname{Re}u_{12}$ |
| 15 through 27 | $\operatorname{Im}u_0,\ldots,\operatorname{Im}u_{12}$ |
| 28, 29 | auxiliary real $v,w$ for refutations only |

In order, the equations have left sides $c^2+s^2-1$, $1+2\sum_{h=1}^6\operatorname{Re}z^h$, and $\|u\|^2-1$. Then append the real and imaginary parts of each $H_{a,b}$ in that order, for the lexicographically sorted displacements satisfying $(a,b)<(-a,-b)\bmod13$ with both pairs represented in $0,\ldots,12$. The program verifies that each representative has 30 different directed differences, yielding 15 complex constraints. In $H$, replace $\omega$ by $z$, reduce each exponent to $[-6,6]$, and use powers of $\bar z$ for negative exponents. All of this is implemented by `equations`.

On the unit circle the second equation is $z^{-6}\Phi_{13}(z)=0$, so the only possibilities are nontrivial thirteenth roots. The constraints $c\ge4/5$, $s\ge0$ select exactly $e^{2\pi i/13}$. The first positive angle is less than $\pi/6$, while the second exceeds $\pi/4$. Both inequalities on $c,s$ hold strictly at the required root.

### Yes, the minimum is six

Submit one JSON object with keys `f` equal to 6, `index` equal to the representative number, `multipliers` and `squares`. Append $c-4/5-v^2$ and $s-w^2$ to the equation list. Use one multiplier per equation, in order, for 35 multipliers. A sparse polynomial is an array of terms `[coefficient, [variable IDs]]`. Repetition encodes powers. For example `[[3, []], ["-1/2", [2, 2, 9]]]` means $3-x_2^2x_9/2$ with $x_i$ denoting variable ID $i$. An empty array is zero. Each entry of `squares` is `[positive weight, sparse polynomial]`. For equation polynomials $g_j$, multipliers $h_j$ and weighted squares $(a_k,b_k)$ the checker demands the coefficient identity

$$
1+\sum_j h_jg_j+\sum_k a_k b_k^2=0.
$$

At a real solution the left side would be at least one. A verified identity therefore rules out this representative. No search tolerance enters the decision.

### No, the minimum is seven

Submit an object with `f` equal to 7 and `probes` an array of 60 records in the exact order of `--list`. Each record has three keys.

- `q` is a univariate rational polynomial in ascending coefficient order. For example `[-2,0,1]` encodes $T^2-2$.
- `interval` is a pair of rational endpoints in increasing order where $q$ has strictly opposite signs.
- `values` consists of 28 univariate polynomials in the same format, one per variable 0 through 27.

The sign change guarantees a real root in the interval. The checker uses rational interval Horner evaluation to require $c>4/5$ and $s>0$ throughout the interval. Refine the endpoints if that test is inconclusive. Substitution in all 33 equations must give zero remainders modulo $q$. A common real root thus produces a normalized probe, even if $q$ has several roots. A successful record for each class proves universal distinguishability at size six, and the seven-state example then fixes the minimum.

### Controls and scope

The program tests a positive probe certificate on six labels $(j,0)$ for $0\le j<6$ with probe $|0\rangle$. Its parameter is $T=\sin(2\pi/13)$. The polynomial comes from expanding $\sin(13\theta)/\sin\theta$ in $T=\sin\theta$ and replacing $\cos^2\theta$ by $1-T^2$. The cosine coordinate comes from $\cos(12\theta)=\cos\theta$ at the chosen root. Exact endpoint signs and substitutions are checked. A toy identity refutes $1+x^2=0$ with multiplier $-1$ and square $x^2$.

Negative controls reject this same probe for the first all-directions representative, a bad root interval, a missing square, a negative weight, an empty refutation and an incomplete covering list. The bracket tests also reject duplicate labels, an incorrect omitted frequency and treating the six-state representative as a seven-state-style Fourier obstruction. Failure of a sufficient test alone has no physical verdict. The checker verifies the finite computations and identities used by the proofs. The operational equivalence, positivity argument and symmetry reasoning are given above for review.

## Redacted work record

On 29 December 2026 Codex read the proposal brief, checked the public submission form, and screened the public catalogs and both issue states. It located the minimum-cardinality question in the journal literature and checked later papers. A preliminary dimension was discarded after a Fourier obstruction appeared applicable. For dimension 13, enumeration of three shift rows gave a seven-state arrangement. A shear of the phase labels put the lone missing frequency in row one at zero. Codex checked the construction, its deletions, the frame reduction and both certificate routines in single-threaded Python. No submission or public upload was made. The contributor's consent fields are reserved for personal review.
