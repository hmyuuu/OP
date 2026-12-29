# OP-0081: $k_*=16$. Bell-pair measurements are optimal up to correlation length 14

**Status: FULL SOLUTION (computer-assisted proof with exact rational certificates; not peer reviewed).**

**Answer: $k_*=16$.** Bell pairs are optimal for $k=2,4,6,8,10,12,14$. They are not optimal for $k=16$.

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Notation is as in the problem. $B_k=\frac12 3^{k/2}$. A window is $k$ neighbouring sites. $A_W(\rho)=\sum_P\operatorname{Tr}(P\rho)^2$, with $P$ over the $3^k$ strings that act with $X$, $Y$ or $Z$ on every site of $W$. `verify_all.py` is the exact checker. Labels T1 to T5 are its sections. It uses the Python 3 standard library and integer or rational arithmetic only.

## 1. Results

**Theorem 1.** Let $k\in\{2,4,6,8,10,12,14\}$. Let $\rho$ be any state (pure or mixed) of a ring of $N\ge4k+8$ qubits. Then
$$\sum_{W}A_W(\rho)\le N\,B_k ,$$
where the sum is over all $N$ windows of the ring. For even $N$ a ring of Bell pairs gives equality.

**Corollary 2.** $E_k=B_k$ for $k=2,4,6,8,10,12,14$. The new cases are $k=10,12,14$: $E_{10}=121.5$, $E_{12}=364.5$, $E_{14}=1093.5$. Before, only $121.5\le E_{10}\le125$, $E_{12}\ge364.5$ and $E_{14}\ge1093.5$ were known. The cases $k\le8$ were known from the proposal. They are proved again here with the new method.

*Proof.* Take a pure state of an open chain of $N\ge4k+8$ sites. Close the chain to a ring. This only adds windows with $A_W\ge0$. So $F_N\le N B_k$ and $E_k\le B_k$. Bell pairs give $E_k\ge B_k$ (T1). ∎

**Theorem 3.** $E_{16}\ge 6939/2=3469.5>3280.5=B_{16}$ (known from the proposal, checked again in T1). The state repeats the blocks Bell, Bell, GHZ$_{10}$, Bell.

**Theorem 4 (answer).** The smallest even $k$ with $E_k>B_k$ is $k_*=16$.

*Proof.* Corollary 2 excludes $k=2,\dots,14$. Theorem 3 gives $E_{16}>B_{16}$. ∎

**What is new in the method.** The proposal used the anticommutation bound on $2k-1$ sites. It stops at $124.92$ for $k=10$. Two changes remove the gap.
1. Use the whole ring and a translation-invariant dual matrix. This alone reaches $B_{10}$ for $k=10$. For $k=12$ it gives only about $404$ in floating point.
2. Add a few short Pauli strings as extra rows. Use that $\langle P\rangle\langle Q\rangle\langle PQ\rangle$ is the same number for the pairs $(P,Q)$, $(P,PQ)$ and $(Q,PQ)$.

## 2. The certificate

Fix $k$ and a ring of $N\ge4k+8$ sites. Fix a list of supports $U_0,U_1,\dots,U_r$. $U_0=\{0,\dots,k-1\}$ is the window. The others are short sets of even size, given in the table of Section 4. Every $U_i$ starts at site 0, has even size, and spans at most $k+2$ sites. The list is closed under mirror reflection: the mirror image $U_i'$ of $U_i$ is also in the list.

**Rows.** The rows are the identity $I$ and all strings whose support is a translate of some $U_i$. A string has a letter $X$, $Y$ or $Z$ on each site of its support.

**The matrix $G$.** Let $v_P=\operatorname{Tr}P\rho$, so $v_I=1$. Put
$$G_{PQ}=v_Pv_Q\operatorname{Re}\operatorname{Tr}(\rho PQ).$$

**Lemma 5.** (a) $G\ge0$. (b) $G_{PP}=G_{IP}=v_P^2$. (c) If $PQ=-QP$ then $G_{PQ}=0$. (d) If $PQ=QP$ and $PQ=sR$ with a string $R$ and $s=\pm1$, then $G_{PQ}=s\,v_Pv_Qv_R$. This value is the same for the pairs $(P,Q)$, $(P,R)$ and $(Q,R)$.

*Proof.* (a) For real $x$, let $A=\sum_Px_Pv_PP$. It is Hermitian, and $x^TGx=\operatorname{Tr}\rho A^2\ge0$. (b) $P^2=I$. (c) $PQ$ is anti-Hermitian, so the real part is 0. (d) $PQ=sR$ gives $PR=sQ$ and $QR=sP$. ∎ (The algebra in (c) and (d) is tested in T2.)

**The matrix $Z$.** $Z$ is a real symmetric matrix on the rows.
- $Z_{II}=N B_k$ and $Z_{IP}=-u_i$ if $P$ has support type $U_i$.
- For other rows, $Z_{PQ}$ depends only on the *type* of the pair. The type is the list of four site sets: only $Q$ acts, only $P$ acts, equal letters, different letters. Types are taken up to translation, reflection and exchange of $P$ and $Q$.
- $Z_{PQ}=0$ if the type is not in the certificate.

**Condition 1 (linear identities).**
- $Z_{PP}-2u_i=-1$ for windows ($i=0$) and $Z_{PP}-2u_i=0$ for the other rows.
- For all commuting $P\ne Q$ with $PQ=\pm R$: $Z_{PQ}+Z_{PR}+Z_{QR}=0$. An entry counts as 0 if one of its strings is not a row.

There is no condition for anticommuting pairs.

**Condition 2.** $Z\ge0$.

**Lemma 6.** Conditions 1 and 2 imply $\sum_WA_W(\rho)\le N B_k$.

*Proof.* Expand $\langle Z,G\rangle=\sum_{P,Q}Z_{PQ}G_{PQ}$ with Lemma 5. Anticommuting pairs give 0. Group the commuting pairs of different non-identity strings by the triple $\{P,Q,R\}$. Each triple has coefficient $2(Z_{PQ}+Z_{PR}+Z_{QR})=0$. The diagonal and the identity row give $(Z_{PP}-2u_i)v_P^2$, which is $-v_P^2$ for windows and 0 for the other rows. So
$$\langle Z,G\rangle=N B_k-\sum_WA_W(\rho).$$
Both matrices are positive semidefinite, so the left side is $\ge0$. ∎

T2 checks this identity string by string, in exact arithmetic, on random entangled states of small rings.

## 3. Reduction of $Z\ge0$ to small matrices

**Local symmetry.** $Z$ does not change if the three letters are permuted, independently on each site. At each site split $\mathbb R^3=\operatorname{span}(1,1,1)\oplus(1,1,1)^\perp$. On these two parts the matrix "equal letters" is $1$ and $1$. The matrix "different letters" is $2$ and $-1$. A site in only one of the two supports maps onto $(1,1,1)$ with factor $\sqrt3$, and gives 0 on the complement. So $Z$ splits into sectors. A sector is labelled by the set $S$ of sites that carry the part $(1,1,1)^\perp$. In sector $S$ the matrix is $K_S$ tensored with an identity matrix. The rows of $K_S$ are the translated supports that contain $S$, and
$$K_S[U,V]=3^{|U\triangle V|/2}\sum_{D\subseteq U\cap V}z(U,V,D)\,(-1)^{|D\cap S|}\,2^{|D\setminus S|}.$$
Here $z(U,V,D)$ is the value of $Z$ for strings on $U$ and $V$ that differ exactly on $D$. All supports are even, so $|U\triangle V|$ is even and the factor is an integer. T2 compares this formula with direct sums over letters for $k=2$ and $4$.

**Sectors with $S\neq\emptyset$.** All supports that contain a given site lie in an arc of at most $2k+3$ sites. The ring is longer, so $K_S$ is the same as on an infinite line. It is a finite matrix. It is enough to test one $S$ from each class under translation and reflection. The program does this in exact integer arithmetic. It uses elimination, or a faster sufficient test: it takes an integer matrix $L$ from Cholesky steps and checks that $M-LL^T$ is diagonally dominant, with room for the rounding of $M$. The quality of $L$ is not trusted.

**Sector $S=\emptyset$.** The ring translation turns $K_\emptyset$ into blocks labelled by momenta $\omega=2\pi j/N$. Let $c_i$ be the centre of $U_i$. With phases taken from the centres, the block is
$$\hat Z_{ij}(\omega)=\sum_sK_\emptyset[U_i,U_j+s]\,e^{i\omega(s+c_j-c_i)}.$$
This matrix is Hermitian. Let $R$ be the permutation that exchanges $U_i$ and $U_i'$. Reflection symmetry of $Z$ gives $R\hat Z(\omega)R=\overline{\hat Z(\omega)}$. So $\hat Z$ is a real symmetric matrix in the basis with $U_i$ for a symmetric set, and $U_i+U_i'$ and $i(U_i-U_i')$ for a mirror pair. The program checks that the imaginary part vanishes. Also $\hat Z(-\omega)=\overline{\hat Z(\omega)}$. The number $s+c_j-c_i$ is an integer or a half-integer, so $\hat Z(\omega+2\pi)=\Delta\hat Z(\omega)\Delta$ with a diagonal sign matrix $\Delta$. So $0\le\omega\le\pi$ is enough. The program proves $\hat Z(\omega)\ge0$ for **all** $\omega\in[0,\pi]$, so $N$ does not matter.

- *Zero momentum.* The identity row couples only to $\omega=0$. Put $\hat u_i=3^{|U_i|/2}u_i$. After division of the identity row and column by $\sqrt N$ the block is
$$\begin{pmatrix}B_k&-\hat u^T\\-\hat u&\hat Z(0)\end{pmatrix}.$$
  $N$ drops out. The program tests this matrix exactly.
- *All momenta.* Put $t=\tan(\omega/4)\in[0,1]$. Then $e^{i\omega/2}=(1+it)^2/(1+t^2)$. After multiplication by a power of $1+t^2$, $\hat Z$ is a matrix polynomial in $t$ with rational coefficients. Bell pairs reach the bound, so $\hat Z$ must have a zero vector $w$ at $\omega=\pi$, that is $x=0$ with $x=1-t$. The program changes to a basis that starts with $w$. It checks that the first row and column are divisible by $x$ and the corner by $x^2$, and divides. This is a congruence for $x>0$, and $x=0$ follows by continuity. The quotient is written in Bernstein form on $[0,1]$. If all control matrices are $\ge0$, the polynomial is $\ge0$, because it is a combination of them with nonnegative weights. If not, the interval is halved and the test is repeated. The process ends for every certificate. T2 compares the polynomials with direct sums at rational values of $t$, also for an example with a mirror pair.

**Lemma 7.** If the program accepts a certificate for $k$, then Theorem 1 holds for that $k$.

*Proof.* The program checks Condition 1 for every type in the certificate. It checks that all sectors are positive semidefinite, as described above. So Condition 2 holds for every $N\ge4k+8$. Use Lemma 6. ∎

## 4. The certificates (T3)

| $k$ | extra supports | parameters | $S$-blocks | proved |
|---|---|---|---|---|
| 2 | none | 3 | 2 | $E_{2}=3/2$ |
| 4 | {0,1} | 23 | 7 | $E_{4}=9/2$ |
| 6 | {0,1} | 51 | 23 | $E_{6}=27/2$ |
| 8 | {0,1}; {0,2} | 176 | 79 | $E_{8}=81/2$ |
| 10 | {0,1}; {0,2}; {0,3} | 604 | 287 | $E_{10}=243/2$ |
| 12 | {0,1}; {0,2}; {0,3} | 2168 | 1087 | $E_{12}=729/2$ |
| 14 | 37 sets, listed below | 16299 | 4224 | $E_{14}=2187/2$ |

The 37 extra supports for $k=14$ are:
- all pairs $\{0,d\}$ with $1\le d\le14$;
- all 20 sets $\{0,a,b,c\}$ with $0<a<b<c\le6$;
- three sets of six sites: {0,1,2,3,4,5} {0,1,2,3,4,6} {0,2,3,4,5,6}.

Here "parameters" counts the stored values of $z$, up to reflection. This completes the proof of Theorem 1. ∎

**How they were found.** A numerical interior-point solver gave $z$. Bell pairs reach the bound, so $Z$ must vanish on known vectors. These are linear equations. The free parameters were rounded to multiples of a power of 2 and the equations were solved again in rational numbers. The proof does not use this step. It uses only the final rational numbers inside `verify_all.py`.

**Negative controls (T4).** The program rejects each certificate if the bound is lowered by $10^{-9}$, if one same-window parameter is lowered by one unit, or if one coupled entry is changed. It also rejects a $k=12$ certificate with a missing row or with all free parameters zero, and a certificate that contains only one half of a mirror pair.

## 5. A separate consistency check (T5)

Tile the chain with contiguous GHZ blocks of any sizes, in any order and with any period. T5 proves by a potential function on $2^k$ cut patterns that no such tiling has average above $B_k$ for $k=10,12,14$. This agrees with Theorem 1. It is not needed for the proof.

## 6. What is proved and what is not

- Proved: $k_*=16$, and $E_k=B_k$ for all even $k\le14$. The bound also holds for mixed states and on every ring with $N\ge4k+8$.
- Not proved: the exact value of $E_{16}$. Only $E_{16}\ge3469.5$ is shown. The best state at $k=16$ is not known. Odd $k$ is not treated.
- The certificate for $k=14$ has a small margin. This does not matter for the proof, because the test is exact.
- The program is the only computer-assisted part. It has not been peer reviewed.
- The option `--candidate` of `verify_proposal.py` accepts only certificates on $2k-1$ sites without extra rows. The certificates here are of a different type, so they need `verify_all.py`. The $k=16$ state was also tested with `verify_proposal.py --candidate` and was accepted.

## 7. How to run

`python3 -I -B verify_all.py` needs about 20 seconds and exits with code 0. Its output is in `verification_output.txt`.
