# Proofs, literature audit and candidate format

## 0. Notation

$`H=A\otimes1+1\otimes B`$ with Hermitian $A$, $B$. The state is $`\rho=\sum_i\lambda_i|i\rangle\langle i|`$ and

```math
F_Q[\rho,H]=2\sum_{i,j}\frac{(\lambda_i-\lambda_j)^2}{\lambda_i+\lambda_j}|H_{ij}|^2 .
```

Let $`N=\langle A^2\rangle+\langle B^2\rangle`$ and $`h(x,y)=xy/(x+y)`$, with $`h(0,0)=0`$. From $`(x-y)^2/(x+y)=(x+y)-4h(x,y)`$ and $`\langle H^2\rangle=N+2\langle A\otimes B\rangle`$:

```math
N-\tfrac14F_Q=2\Bigl[\sum_{i,j}h(\lambda_i,\lambda_j)|H_{ij}|^2-\langle A\otimes B\rangle\Bigr].\tag{1}
```

$`F_Q`$ is convex in the state. The best separable value for $H$ is $`(a_{\max}-a_{\min})^2+(b_{\max}-b_{\min})^2`$ [1].

## 1. Usefulness with ancillas is an eigenvalue problem

**Lemma 1.** The gain of $\rho$ exceeds 1 for some separable ancilla state on $A'B'$ if and only if some Hermitian $A$, $B$ on the original system have $`F_Q[\rho,A\otimes1+1\otimes B]>4N`$.

*Proof, "if".* Scale so that $`\|A\|,\|B\|\le1`$. Give each side an ancilla qubit in $|0\rangle$. Let $`K_A=A\otimes\sigma_z+\sqrt{1-A^2}\otimes\sigma_x`$. The two terms anticommute, so $`K_A^2=1`$. Define $`K_B`$ in the same way. The block with both ancillas in $|0\rangle$ gives $`F_Q[\rho,A+B]`$. Transitions to the orthogonal ancilla states go to eigenvalue 0. They give $`4\langle1-A^2\rangle+4\langle1-B^2\rangle`$. So the total is $`8+(F_Q-4N)>8`$. The separable value is at most 8.

*"Only if".* By convexity of $`F_Q`$, one pure product ancilla state $`|a\rangle|b\rangle`$ is at least as good. Shift the spectra so that $`\|K_A\|=c_1`$, $`\|K_B\|=c_2`$ and the separable value is $`4(c_1^2+c_2^2)`$. Let $`A=\langle a|K_A|a\rangle`$ and $`B=\langle b|K_B|b\rangle`$. The same split gives $`F_Q[\text{total}]\le F_Q[\rho,A+B]+4(c_1^2-\langle A^2\rangle)+4(c_2^2-\langle B^2\rangle)`$. If the total exceeds $`4(c_1^2+c_2^2)`$, then $`F_Q[\rho,A+B]>4N`$. ∎

Consequence: for a fixed state and fixed $n$, usefulness with ancillas is the test "is the quadratic form (1) in $(A,B)$ not positive semidefinite". More copies keep usefulness, because $A$ and $B$ can act on fewer copies.

## 2. Pauli strings are optimal for Bell-diagonal states

**Theorem 2.** Let $\rho$ be diagonal in the Bell basis $`|\Phi_s\rangle=(\sigma_s\otimes1)|\Phi^+\rangle^{\otimes n}`$ of $n$ pairs, with weights $\mu(s)$. Then $`F_Q\le4N\max_{k,\pm}g_k^{\pm}`$ for all $A$, $B$. Hence $`g(\rho)=\max_{k,\pm}g^\pm_k`$. Ancillas do not turn a useless Bell-diagonal state into a useful one.

*Proof.* Write $`A=\sum_ka_k\sigma_k`$ and $`B^T=\sum_kb_k\sigma_k`$ with real coefficients. Then $`\langle\Phi_t|H|\Phi_s\rangle=2^{-n}\mathrm{Tr}[\sigma_t(A\sigma_s+\sigma_sB^T)]`$. Only $k=st$ contributes. The modulus is $`|a_k+\chi b_k|`$, where $\chi=\pm1$ if $`\sigma_s`$ and $`\sigma_k`$ commute or anticommute. So there are no cross terms between different $k$:

```math
F_Q=2\sum_k\bigl[(a_k+b_k)^2g_k^++(a_k-b_k)^2g_k^-\bigr].
```

The marginals are maximally mixed, so $`N=\sum_k(a_k^2+b_k^2)`$. The parallelogram law gives the bound. The string $k=I\dots I$ gives 0. For $`A=\sigma_k`$, $`B=\pm\sigma_k^T`$ we get $`F_Q=8g_k^\pm`$ and separable value 8. For the upper bound on the gain, shift the spectra as in Lemma 1. Then $`N\le c_1^2+c_2^2`$. The ancilla claim follows from Lemma 1. ∎

For product weights $`\mu(s)=\prod q_{s_i}`$, a site with $`k_i=I`$ has equal factors in $\mu(s)$ and $\mu(sk)$ and always commutes. It can be removed. So $`g_k^\pm`$ depends only on the numbers of $X$, $Y$, $Z$.

Permutations of the four Bell weights are local unitary operations. A shift by a Pauli operator can exchange $`g^+`$ and $`g^-`$. The maximum does not change.

**Maximally mixed marginals.** Reference [3] shows that these two-qubit states have a diagonal correlation matrix after local unitaries. They then form a tetrahedron with the four Bell states as vertices.

## 3. Werner states

Let $`a=(1+3p)/4`$ and $`b=(1-p)/4`$. All strings of length $m$ without $I$ have the same gains $`g_m^\pm`$. The commuting weights add up to $`\sum(\mu(s)+\mu(sk))=1+p^m`$ over ordered $s$, and the others to $`1-p^m`$. So $`g_m^-<1`$ always, for $p>0$. With

```math
s_m=\sum_{s\text{ commuting}}2h(\mu(s),\mu(sk)),\qquad g_m^+=1+p^m-2s_m .
```

For $m=3$ the sum is

```math
g_3^+(p)=\frac{p^2(3+6p+7p^2)^2}{4(1+p)(1+2p+13p^2)}+\frac{3p^2(1-p)(5-p)}{4(1+p)} .
```

**Theorem 3.** Copies activate the Werner state if and only if $`p>p_3`$, where $`g_3^+(p_3)=1`$ and $`0.61021<p_3<0.61022`$. Three copies are then enough.

*Monotonicity.* Let $p'<p$. Then $`\rho_{p'}^{\otimes m}`$ is a mixture of products of $`\rho_p`$ on a set $T$ of pairs and $1/4$ on the other pairs. Fix a string of length $m$. If $T$ is not everything, the pairs in state $1/4$ make the parity uniform and do not change the ratio $\mu(s)/\mu(sk)$. The value is then $`\tfrac12(g_T^++g_T^-)\le1`$. By convexity, $`g_m(p)\le1`$ implies $`g_m(p')\le1`$.

*Supermultiplicativity.* For positive numbers, the harmonic–arithmetic inequality gives

```math
h(ux,vy)+h(vx,uy)\ge\frac{4uv}{u+v}\,h(x,y).
```

Sum over commuting strings on the two parts. This gives $`s_{m+k}\ge s_ms_k`$.

*Long strings.* At $p=0.61022$ the verifier certifies $`s_m\ge p^m`$ for $m=10,\dots,19$. Every $m\ge10$ is a sum of such numbers. So $`s_m\ge p^m>\tfrac12p^m`$ and $`g_m^+<1`$ for all $m\ge10$. The verifier certifies $`g_m^+<1`$ at the same $p$ for $m=4,\dots,9$. It also certifies that lengths 1 and 2 are useless at this $p$, because their thresholds are larger. By monotonicity, only $m=3$ can be useful for $p\le0.61022$. This proves the theorem. ∎

The one-copy value $`(1+\sqrt{17})/8`$ and the two-copy value agree with the noise limits 0.3596 and 0.3675 in [1].

## 4. General two-qubit states need arbitrarily many copies

Let $`\varepsilon>0`$, $`w=1-2\varepsilon`$, $`|\psi\rangle=C|00\rangle+S|11\rangle`$ and

```math
\rho=w|\psi\rangle\langle\psi|+\varepsilon(|01\rangle\langle01|+|10\rangle\langle10|),\quad t=\tfrac{x\varepsilon}2,\ C=\tfrac{1-t^2}{1+t^2},\ S=\tfrac{2t}{1+t^2}.
```

The coherence is $c=wCS=x\varepsilon(1+O(\varepsilon))$. The weight of $|11\rangle$ is $`P_{11}=wS^2=O(\varepsilon^2)`$.

**Theorem 4.** (i) If $`x^{2N}>16`$, the state is useful with $N$ copies and local ancilla qubits for all small $\varepsilon$. (ii) If $`x^{2n}<4`$, no $A$, $B$ is useful with $n$ copies for all small $\varepsilon$, even with ancillas. So for each $n$ there is a two-qubit state that is useless with $n$ copies and useful with more copies. In this section "useful" means $`F_Q>4N`$ for some $A$, $B$, which is usefulness with ancillas by Lemma 1.

*Proof of (i).* Take $`A=B=|0^N\rangle\langle1^N|+\mathrm{h.c.}`$ Then $`\langle A\otimes B\rangle=2c^N`$. Let $L$ be the sum over $i,j$ in (1). Use $`|u+v|^2\le2|u|^2+2|v|^2`$ to split $H$ into $A$ and $B$. In the $A$ part use $h(x,y)\le x$, where $x$ is the eigenvalue on the side with Alice in $`|1^N\rangle`$. Its total weight is $`(P_{10}+P_{11})^N`$. The Hermitian conjugate gives the same again. So $`L\le4(P_{10}+P_{11})^N+4(P_{01}+P_{11})^N`$. By (1), it is enough that $`c^N>4(\varepsilon+P_{11})^N`$ here. This is $`x^{2N}>16`$ up to $O(\varepsilon)$. ∎

(For unequal $`P_{01},P_{10}`$, scale $A$ against $B$. The condition is $`c^2>16^{1/N}(P_{01}+P_{11})(P_{10}+P_{11})`$.)

*Proof of (ii).* By Lemma 1 we must show $`L>\langle A\otimes B\rangle`$ for all $(A,B)\ne0$. Let $`|v\rangle=|\psi\rangle`$. The eigenvectors of one pair are $v$, $|01\rangle$, $|10\rangle$ and one vector with eigenvalue 0. Each has a definite parity $`a=z_A\oplus z_B`$.

*Step 1, flip sets.* Split $`A=\sum_MA_M`$ and $`B=\sum_MB_M`$ by the set $M$ of flipped bits. The terms $`A_M,B_M`$ change the parity vector by exactly $M$. So different $M$ do not mix in $L$. They also do not mix in $`\langle A\otimes B\rangle`$, because $\rho$ has no coherence between $|01\rangle$ and $|10\rangle$. Fix $M$, with $m=|M|$ and $r=n-m$. Write $`A_M=\sum f(u,\omega)|\bar u,\omega\rangle\langle u,\omega|`$ and $`B_M=\sum h(u,\omega)|\bar u,\omega\rangle\langle u,\omega|`$, with $u$ on $M$ and $\omega$ on the rest. Use the norms $`\|f_u\|^2=\sum_\omega\varepsilon^{|\omega|}|f(u,\omega)|^2`$, and the same for $h$.

*Step 2, upper bound for $m\ge1$.* On $M$ only the coherence $c$ contributes, with equal $u$ for both sides. On each other pair the weights form the matrix $`P_{\omega\omega'}`$. After scaling by $`\varepsilon^{-|\omega|/2}\varepsilon^{-|\omega'|/2}`$ this matrix is $`\begin{pmatrix}1&\sqrt\varepsilon\\\sqrt\varepsilon&O(\varepsilon)\end{pmatrix}`$ up to $O(\varepsilon)$. Its norm is $`1+O(\sqrt\varepsilon)`$. So

```math
|\langle A_M\otimes B_M\rangle|\le(x\varepsilon)^m(1+O(\sqrt\varepsilon))\sum_u\tfrac12\bigl(\|f_u\|^2+\|h_u\|^2\bigr).
```

*Step 3, lower bound for $m\ge1$.* Keep only these transitions for Alice. The initial state has $|10\rangle$ on the pairs in $M$ with $u=1$ and on the other pairs with $\omega=1$. It has $v$ elsewhere. The final state exchanges $v$ and $|10\rangle$ on $M$. The eigenvalues are $`\varepsilon^{|u|+|\omega|}`$ and $`\varepsilon^{m-|u|+|\omega|}`$ up to $1+O(\varepsilon)$. So $h$ is at least $`\varepsilon^{|\omega|+m}(1-O(\varepsilon))`$ if $u$ is constant, and at least $`\tfrac12\varepsilon^{|\omega|+m-1}(1-O(\varepsilon))`$ otherwise. The matrix element is $`C^{m+2(r-|\omega|)}f(u,\omega)`$ plus small terms. The terms $`f(u,\tilde\omega)`$ with $\tilde\omega\supset\omega$ carry $`S^{2|\tilde\omega\setminus\omega|}`$. The terms from $h$ carry at least $`S^m`$. Relative to the norms above, their squares are $O(\varepsilon^2)$. Bob has the same transitions with $|01\rangle$. The two families are disjoint, because each contains $|10\rangle$ or $|01\rangle$ on every pair in $M$. So

```math
L_M\ge(1-o(1))\sum_u\kappa_u\bigl(\|f_u\|^2+\|h_u\|^2\bigr),\quad\kappa_u=\varepsilon^m\ (u\text{ constant}),\ \kappa_u=\tfrac12\varepsilon^{m-1}\ (\text{else}).
```

*Step 4, comparison.* For constant $u$ we need $`\tfrac12x^m<1`$. This holds for $x>1$, $m\le n$ and $`x^{2n}<4`$. It also holds for $x\le1$. For other $u$ we need $`\tfrac12x^m\varepsilon^m<\tfrac12\varepsilon^{m-1}`$, which holds for small $\varepsilon$.

*Step 5, $m=0$.* Keep only the terms $i=j$ with eigenstates of type $`(\omega,\omega')`$ with disjoint supports: $|10\rangle$ on $\omega$, $|01\rangle$ on $\omega'$ and $v$ elsewhere. Here $h=\lambda/2$ and the matrix element is $`f(\omega)+h(\omega')`$ plus small terms. In $`\langle A\otimes B\rangle`$ the pairs with overlapping supports carry $`P_{11}`$ and are $O(\varepsilon)$ relative to the norms. Since $`\tfrac12|f+h|^2-\mathrm{Re}(\bar fh)=\tfrac12(|f|^2+|h|^2)`$, the difference is at least $`\tfrac12(1-o(1))(\|f\|^2+\|h\|^2)>0`$.

There are finitely many sets $M$. So one $\varepsilon$ is small enough for all. ∎

Given $n$, choose $x>1$ with $`x^{2n}<4`$. By (ii) the state is useless with $n$ copies for small $\varepsilon$. By (i) it is useful with $N$ copies if $`x^{2N}>16`$. This proves the last claim.

**Exact examples at $\varepsilon=1/100$.** $t=31/5000$ needs exactly 4 copies. $t=3/500$ needs exactly 5 copies. These two claims do not use the limit. The verifier proves them as follows.

- All numbers $C$, $S$, $\lambda$ are rational.
- For each flip set only its size $m$ matters. The form (1) is invariant under $`S_m\times S_{n-m}`$. By Schur's lemma it is enough to test, for each $`(j_1,j_2)`$, the functions "$`j`$ singlet pairs times a symmetric function" on each part. These functions are the GL(2) orbit span of one highest-weight vector, so they form one full multiplicity block.
- The form is real. So real and imaginary parts of $f$, $h$ separate, and real vectors are enough. Dropping the Hermitian constraint on $A$, $B$ only makes the test stronger.
- All weights in $`F_Q`$ are rounded up. This gives a lower bound on (1). Its leading principal minors are tested exactly with integers.
- For the useful side, the weights are rounded down and $`A=B=|0^n\rangle\langle1^n|+\mathrm{h.c.}`$ is inserted.

Such states are not Bell-diagonal. Theorem 4 therefore says nothing about the posed question.

## 5. Numerical search for Bell-diagonal states

By symmetry take $`q_1\ge q_2\ge q_3\ge q_4`$. The state is entangled if and only if $`q_1>1/2`$ [3]. The C program evaluates all strings of each length and both signs.

| Set | States | Largest length | Needs 2 | Needs 3 | Needs 4 or more |
|---|---|---|---|---|---|
| grid 0.0025 | 223,872 | 5 | 4 | 175 | 0 |
| grid 0.004 | 54,894 | 6 | 1 | 44 | 0 |
| grid 0.01 | 3,572 | 7 | 0 | 4 | 0 |
| grid 0.02 | 458 | 10 | 0 | 1 | 0 |
| random | 5,874,201 | 5 | 16 | 515 | 0 |
| random | 1,919,578 | 6 | 4 | 169 | 0 |
| random | 692,680 | 7 | 1 | 57 | 0 |
| random | 272,060 | 8 | 0 | 24 | 0 |

The random sets use three laws. Two of them concentrate on small weights and on $`q_1\to1/2`$. The tolerance is $10^{-12}$ on the grids and $10^{-13}$ on the random sets. On the 0.0025 grid with $`q_1\ge0.55`$, states that fail with three copies have a four-copy gain of at most 0.9915.

I also tested the corner $`q=(\tfrac12+\delta,\tfrac12-\delta-\eta(r_1+r_2),\eta r_1,\eta r_2)`$ for small $\eta$, with 50 digits. This is the place where the mechanism of Theorem 4 could return. In all six cases the one-copy threshold was the lowest one for lengths 1 to 6.

An early random search over general two-qubit states found needs of up to 7 copies, with very small margins. It missed the family in Theorem 4. So a failed search is weak evidence near a boundary. This is why the corner test above was added.

## 6. Literature audit (29 December 2026)

| Source | How it was opened | What was used |
|---|---|---|
| [1] Tóth, Vértesi, P. Horodecki, R. Horodecki, PRL **125**, 020402 (2020), doi:10.1103/PhysRevLett.125.020402 | arXiv:1911.02592 LaTeX source, main text and supplement sections on isotropic states, Werner states and two-qubit singlets. DOI checked with Crossref | definition of gain, separable limit, limits 0.3596 and 0.3675, "requires further study" |
| [2] Trényi et al., NJP **26**, 023034 (2024), doi:10.1088/1367-2630/ad1e93 | arXiv:2203.05538 LaTeX source, results, isotropic-state section and conclusion. DOI checked with Crossref | $`\sigma_z^{\otimes M}`$ on the isotropic state, "optimal number of copies" |
| [3] R. Horodecki, M. Horodecki, PRA **54**, 1838 (1996), doi:10.1103/PhysRevA.54.1838 | arXiv:quant-ph/9607007 source, section on maximally disordered subsystems. DOI checked with Crossref | tetrahedron of Bell-diagonal states, separable octahedron |

The published versions were not opened. The text was read in the arXiv versions.

Searches: web searches for multi-copy activation of metrological usefulness, for Werner and isotropic states, and for metrological gain with ancillas. An arXiv listing of 100 papers with "metrologically useful", "metrological gain" or "metrological usefulness" in the abstract, sorted by date up to 23 December 2026, was read by title. A Crossref query from 2024 on was also read. No paper found gives a bound on the number of copies, or the results in sections 2 to 4.

The published sources do not state the three-copy question. It is a new question in the setting of [1] and [2].

## 7. Candidate format

`python3 -I -B verify_proposal.py --candidate FILE`

```json
{"q": ["7/10", "1/10", "1/10", "1/10"], "string": [0, 0, 4]}
```

- `q`: weights of $`\Phi_I,\Phi_X,\Phi_Y,\Phi_Z`$ as rational strings. The sum must be 1.
- `string`: numbers of $X$, $Y$, $Z$. The total must be 4 to 16.

The program accepts (exit 0) if upper bounds prove that all strings of length 1, 2, 3 have gain at most 1, and a lower bound proves that the submitted string has gain above 1. The bounds use integers with 60 extra digits and directed rounding. The example above is rejected, because its string is not useful.
