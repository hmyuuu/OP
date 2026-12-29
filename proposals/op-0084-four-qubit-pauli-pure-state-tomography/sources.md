# Sources, proofs and formats for OP-0084

Notation: $n$ qubits, $d=2^n$. $S$ is the measured set and contains the identity. $S'=S\setminus\{I\}$. $T$ is the set of omitted strings. $m(n)$ is the smallest $|S|$ that identifies every pure state.

## 1. Equivalent form

*Claim.* $S$ identifies every pure state if and only if the real span of $T$ contains no matrix of rank two.

- Let two different pure states have equal data. Their difference $H=\rho-\sigma$ is Hermitian, traceless and has rank two. $\mathrm{Tr}(HP)=0$ for $P\in S$, and Pauli strings are orthogonal. So $H$ lies in the span of $T$.
- Conversely, let $H$ in the span of $T$ have rank two. $H$ is traceless because $I\notin T$. Its nonzero eigenvalues are $\pm\lambda$. So $H/\lambda$ is a difference of two orthogonal pure states with equal data. ∎

## 2. Necessary condition

A *maximal commuting group* $L$ is a set of $2^n$ pairwise commuting strings, closed under products up to sign. Up to sign, strings are vectors in $\mathbb F_2^{2n}$, and $L$ is a Lagrangian subspace of dimension $n$.

*Lemma 1.* If $S$ identifies every pure state, then $S\cap L$ generates $L$ for every $L$.

*Proof.* Suppose $S\cap L$ generates a proper subgroup. Then some nonzero linear map $f:L\to\mathbb F_2$ vanishes on $S\cap L$. Take one joint eigenstate of $L$, with signs $\varepsilon(P)$ for $P\in L$. The signs $\varepsilon(P)(-1)^{f(P)}$ belong to another joint eigenstate. Every string outside $L$ has average zero in both states, since it anticommutes with some element of $L$. Every string in $S\cap L$ has the same average in both. So the data agree. ∎

*Covering form.* Each $L$ has $2^n-1$ nonzero maps $f$. The strings with $f(P)=1$ form a block of $2^{n-1}$ strings. Lemma 1 says that $S'$ meets every block. For $n=4$ there are $2295\cdot15=34{,}425$ blocks of eight strings among 255 strings. Write $\tau(n)$ for the smallest $|S'|$ that meets every block. Then $m(n)\ge\tau(n)+1$.

- $\tau(2)=10$. The verifier tries all $2^{15}$ subsets.
- $\tau(3)=30$. For $n=3$ the blocks are the 945 failing sets of Ma et al. [1]. Their Theorem 2 gives 31 strings with the identity. By Theorem 2 of [3], a three-qubit set identifies every pure state exactly when it meets every block. I rechecked $\tau(3)=30$ with an integer program. HiGHS reported optimality at 30 in 75 s, in floating-point arithmetic. The verifier does not recheck this value.
- $\tau(4)\le87$, by the 88-string set.

## 3. Lower bounds

*Proposition 1.* $m(n)\ge n(2^n+1)+1$.

*Proof.* The non-identity strings split into $2^n+1$ maximal commuting groups without the identity. This is the usual partition behind mutually unbiased bases. By Lemma 1, each group contains at least $n$ strings of $S'$. ∎

This gives 11, 28 and 69 for $n=2,3,4$. The value is exact for two qubits but not for three.

*Proposition 2.* $m(4)\ge71$, using $m(3)=31$ from [1] and [3].

*Proof.* Let $s=|S'|$. For a non-identity string $a$, let $N(a)$ count the strings of $S'$ that commute with $a$, apart from $a$.

1. *Case $a\in S'$: $N(a)\ge30$.* By a Clifford unitary, take $a=Z$ on the last qubit. Use only the states $|\varphi\rangle|0\rangle$. A string that anticommutes with $a$ has average zero. A string $P\otimes I$ or $P\otimes Z$ has average $\langle\varphi|P|\varphi\rangle$. So the three-qubit parts of the commuting strings must identify every three-qubit pure state. At least 30 different non-identity parts are needed.
2. *Case $a\notin S'$: $N(a)\ge36$.* There are 135 maximal commuting groups that contain $a$. Each has at least four strings of $S'$ by Lemma 1, and none of them is $a$. A string $p\neq a$ that commutes with $a$ lies in 15 of these groups. So $N(a)\ge135\cdot4/15=36$.
3. *Sum over $a$.* Each $p\in S'$ commutes with 126 other non-identity strings. So $126s=\sum_aN(a)\ge30s+36(255-s)$. This gives $132s\ge9180$, so $s\ge70$. ∎

The verifier checks the counts 2295, 135, 15 and 126, and the partition into 17 groups.

## 4. Sum-of-squares certificate

Let $H=\sum_{p\in T}a_pP_p$ with real $a_p$. Let $|a|^2=\sum a_p^2$ and $c_p=\mathrm{Tr}(H^3P_p)/d$. For weights $w_p$ define

$$N_w(a)=\tfrac d2|a|^2\sum_pw_pa_p^2-\sum_pw_pa_pc_p .$$

*Proposition 3.* If $N_w(a)>0$ for every $a\neq0$, then $S$ identifies every pure state.

*Proof.* Let $H\ne0$ have rank two. It is traceless, so its nonzero eigenvalues are $\pm\lambda$. Then $H^3=\lambda^2H$ and $d|a|^2=\mathrm{Tr}H^2=2\lambda^2$. So $c_p=\lambda^2a_p=\tfrac d2|a|^2a_p$ and $N_w(a)=0$. This contradicts the assumption. Section 1 finishes the proof. ∎

*Expansion.* For commuting strings write $P_pP_q=s_{pq}P_{p+q}$ with $s_{pq}=\pm1$. Set $s_{pq}=0$ if they anticommute. Then

$$\mathrm{Tr}H^4/d=|a|^4+\sum_{g\ne0}\Bigl(\sum_{\{p,q\}:\,p+q=g}2s_{pq}a_pa_q\Bigr)^2,\qquad a_pc_p=\tfrac14a_p\,\partial_{a_p}\bigl(\mathrm{Tr}H^4/d\bigr).$$

For $d=16$ the coefficients of $N_w$ are:

| Monomial | Coefficient |
|---|---|
| $a_p^4$ | $7w_p$ |
| $a_p^2a_q^2$, commuting | $5(w_p+w_q)$ |
| $a_p^2a_q^2$, anticommuting | $7(w_p+w_q)$ |
| $a_pa_qa_ra_t$ with $p+q+r+t=0$ | $-2(s_{pq}s_{rt}+s_{pr}s_{qt}+s_{pt}s_{qr})(w_p+w_q+w_r+w_t)$ |

*Gram form.* $N_w=z_0^TB_0z_0+\sum_{g\ne0}z_g^TB_gz_g$. Here $z_0$ lists the squares $a_p^2$, and $z_g$ lists the products $a_pa_q$ with $p+q=g$. If all blocks are positive definite, then $N_w(a)>0$ for $a\ne0$.

*Result.* For the 99-string set there are 157 omitted strings. The certificate has 256 blocks. The largest has size 157, and the others have size at most 56. All entries are integers. The verifier proves that each block is positive definite: it finds an approximate Cholesky factor and bounds the exact integer residual. It also compares the Gram form with a direct matrix evaluation at random integer points. So $m(4)\le99$.

*Comparison with [3].* Theorem 1 of [3] certifies a set if no four distinct commuting omitted strings multiply to $\pm I$. For four qubits, my local search found at most 63 strings that can be omitted this way. That gives sets of 193 strings. The 99-string set does not satisfy that criterion. The certificate above is a weighted version of the quartic idea in [3], and it uses only the rank-two identity.

*Limits of the method.* The certificate search failed for every 88-string set that I tried. It also failed for the sets with 90 to 98 strings that I tried, with at most 105 s per set. These failures prove nothing about the sets.

## 5. File formats

**Candidate file.** Four-letter strings over `I X Y Z`, separated by white space. The identity is added if it is missing. Example start: `IIII IIXZ IIYY IIZI ...`

`python3 -I -B verify_proposal.py --candidate FILE [--certificate CERT]`

| Exit code | Meaning |
|---|---|
| 0 | proved by the certificate |
| 1 | rejected; if the necessary condition fails, the program prints the commuting group and the strings whose signs differ, after an exact check of the two states |
| 2 | the necessary condition holds, but no certificate was given |

**Certificate file.** Base85 text (Python `base64.b85encode`) of a zlib stream. The stream is a list of integers. Integer $v$ is stored as $u=2v$ for $v\ge0$ and $u=-2v-1$ for $v<0$. $u$ is written in base 128, low digits first, with the high bit set on every byte except the last. A string is numbered $16x+z$. Here $x$ and $z$ are four-bit numbers with qubit 1 as the high bit; $X$ sets the bit in $x$, $Z$ sets the bit in $z$, and $Y$ sets both. Let $T$ be sorted by this number. The integers are, in order:

1. the weights $w_p$ for $p\in T$;
2. for each pair $p<q$ in $T$ (lexicographic order), the entry $B_0[p,q]$; the program derives $B_g[pq,pq]$ from the table above;
3. for each $a<b<c<e$ in $T$ with $a+b+c+e=0$ (lexicographic order), the entries $B[ab,ce]$ and $B[ac,be]$; the program derives $B[ae,bc]$.

A common positive factor in all integers is allowed. The smallest eigenvalue of each block must be above 2 in these units.

## 6. Numerical evidence (not proofs)

- **88-string set, search for ambiguous pairs.** A least-squares search over pairs of orthogonal pure states ran from 2,128 starting points. The smallest sum of squared data differences was 1.2308. It was never near zero. As a power test, I removed one string from three other 88-string sets. Then more than 90% of the starts reached an ambiguous pair at rounding level.
- **88-string set, quartic ratio.** A rank-two $H$ has $\mathrm{Tr}H^4/(\mathrm{Tr}H^2)^2=1/2$. The largest ratio found over the span of $T$ was 0.49513, from 7,200 starting points.
- **Local search for 87 strings.** Eight runs of 45 s and three runs of 100 s made about $6.4\cdot10^7$ moves. Every run reached $\tau\le87$ (88 with the identity), and none went lower. More than 30 short runs also reached 88.
- **Imposed symmetry.** I required invariance under a random Clifford symmetry of order 3 to 17 and solved the covering problem for orbits with HiGHS, 25 s each. For one class of order 5 (15 fixed strings), all ten instances gave 88 strings with the identity. They stopped at the time limit, with lower bounds 63 to 68 on $|S'|$. All other classes gave 89 or more. Some of those also stopped at the time limit.

## 7. Literature audit

| Source | Peer reviewed | What I read | Use |
|---|---|---|---|
| Ma et al., PRA **93**, 032140 (2016), doi:10.1103/PhysRevA.93.032140 | yes | arXiv:1601.05379, Theorems 1–2, Eq. (6), Section VI; Crossref record | values 11 and 31; "It remains open whether one can find a general algorithm to decide the smallest sets of Pauli operators to UDA any pure state for a system of n qubits." |
| Zhang, Zhu, Zeng, PRA **109**, 022425 (2024), doi:10.1103/PhysRevA.109.022425 | yes | arXiv:2305.10811v2, Section IV, Table I; Crossref record | poses the question ("what is the minimum number of Pauli operators required to realize pure-state tomography in qubit systems?"); "the general case remains undetermined"; 106 for four qubits |
| Li, Sun, Zeng, arXiv:2610.12320v1 (2026) | preprint | Theorems 1–2, Sections IV.C and VI | quotes 106; quartic criterion; three-qubit equivalence |

UDP means identified among pure states. UDA means identified among all states, mixed ones included. This proposal uses UDP. The published 106 sets passed numerical tests for both. A UDA set is also UDP, so the lower bounds here also hold for UDA.

I read the arXiv versions, not the typeset journal pages. Crossref confirmed the titles, authors, volumes, article numbers and years.

*Later work.* On 2026-12-29 I listed the OpenAlex citations of both journal papers and searched arXiv and the web for smaller four-qubit sets. I found no value below 106 and no lower bound for four qubits. I read the titles of the citing papers, not all full texts. Two items looked close:

- arXiv:2601.04444 (Grewal et al.) is about the number of copies and the running time, according to its abstract.
- arXiv:2501.00327 (Wu et al.) is about whether a given state is identified. A text search found no four-qubit minimum.

## 8. What is new here

New, as far as I know: Lemma 1 for all $n$ as a covering problem, the bounds 69 and 71, the 88-string and 99-string sets, and the weighted certificate. Lemma 1 for two and three qubits is in [1]. These results have not been peer reviewed.
