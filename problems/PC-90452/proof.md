# Eleven qubits at distance four — restrictions on ranks 5, 6 and 7

## Results and scope

For the unrestricted problem I obtain only $4\le K_{\max}^{(2)}(11,4)\le7$. The following restrictions narrow the search.

* **A quantitative restriction on rank 7.** For every rank-7 code projector $P$ and every 16-dimensional stabilizer projector $Q$ on eleven qubits,

```math
  \mathrm{Tr}((I-Q)P)>1/12.
```

  This holds also for every local-unitary conjugate of $Q$. In particular a rank-7 code cannot have seven independent Pauli checks, even in rotated local bases. The subspace inside the stabilizer space can be completely arbitrary. Section 2.4 excludes rank 6 in every such space, giving **an upper bound of 5 under containment**.
* **Eleven strict improvements over the ordinary shadow linear program on individual enumerator coordinates.** These hold for all codes of the indicated rank, including impure codes. In particular the proposal's rank-7 integer enumerator is impossible. In the proposal's normalization $`A_6<49(23.13508)=1133.61892`$, whereas the proposed value is 1134.
* **Rigidity and a limit of the method.** If $`A_1=\cdots=A_5=0`$, the entire weight enumerator is forced at each of ranks 5 and 7. At rank 7 this gives $A_6=1050$. I give an exact rational moment vector realizing the forced rank-7 enumerator in the relaxation below, including the complementary positive semidefinite constraint. It is a feasible point of a necessary test. Existence of a code with these moments is unresolved.

For comparison see [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3585), [Rigby, Olivier and Jarvis, §III.C](https://doi.org/10.1103/PhysRevA.100.062303), [Anglès Munné, Nemec and Huber, Theorem 22](https://arxiv.org/abs/2408.10323v2), and [Anglès Munné and Huber, §4.2 and Table 1](https://arxiv.org/abs/2603.19901v1). The latter table gives 4–7. The CWS search restricts codes spanned by selected words of one graph basis. Containment in a stabilizer space allows arbitrary superpositions in that space. The proof uses no graph classification. The numerical comparisons below are to exhibited feasible shadow-LP values. I make no claim that every previous SDP would accept those points.

## 1. Normalization and baseline bounds

Take $n=11$, $D=2^{11}$, $`P=VV^*`$ with $`V^*V=I_K`$, $\rho=P/K$, and $\mu_E=\mathrm{Tr}(\rho E)$ for Hermitian Pauli strings with phases omitted. The detection hypothesis is $`V^*EV=\mu_E I`$ at weights 0 through 3, as in [Knill and Laflamme](https://doi.org/10.1103/PhysRevA.55.900). Define

```math
a_j=\sum_{|E|=j}\mu_E^2,\qquad
b_j=K\sum_{|E|=j}\mathrm{Tr}(\rho E\rho E),\qquad
s_j=K\sum_{|E|=j}\mathrm{Tr}(\widetilde\rho E\rho E),
\qquad \widetilde\rho=Y^{\otimes n}\rho^T Y^{\otimes n}.
```

Thus $a=A/K^2$, $b=B/K$, $s=S/K$ for the proposal. The matrices for the [MacWilliams](https://doi.org/10.1103/PhysRevLett.78.1600) and [shadow](https://doi.org/10.1109/18.796376) transforms are

```math
T_{ji}=[x^j](1+3x)^{11-i}(1-x)^i,\qquad U_{ji}=(-1)^i T_{ji}.
```

In fact $`\rho=D^{-1}\sum_E\mu_E E`$. Conjugating each term by a Pauli gives its commutation sign, whose weight-generating sum is the polynomial above. Spin flip adds $(-1)^i$ at weight $i$. Thus

```math
b=(K/D)Ta,\quad s=(K/D)Ua,\quad a_0=1,\quad a,s\ge 0,\quad b\ge a,\quad b_{0:3}=a_{0:3}
```

where the last equality includes weight 3. The inequalities follow from positivity and the trace Cauchy inequality on $`V^*EV`$. Also $\sum a_j=D/K$.

For completeness the combination $`19T_0+9T_1+3T_2+T_3-14U_0-4U_1-2U_2`$ of rows is $(5120,5120,2048,2048,512,512,0,\ldots,0)$. Consequently

```math
(5K/2-9)a_1+(K-3)a_2+(K-1)a_3+(K/4)(a_4+a_5)
 +14s_0+4s_1+2s_2=19-5K/2. \tag{1}
```

This excludes $K\ge8$. For $K=7$ it gives $`a_1+a_2+a_3\le3/8`$.

For the lower bound, prepare the graph state by applying controlled signs on the edges of the circulant with offsets $\pm1,\pm2$ to $|+\rangle^{\otimes 11}$. The $Z$-translates by all binary words are orthonormal because controlled signs commute with $Z$. Use the span of the four translates indexed by the binary span of 00010111101 and 01001010111. With adjacency matrix $G$, a Pauli $X^x Z^z$ shifts word indices by $Gx+z$ up to phases, by conjugating through the controlled signs. The verifier checks all 4,983 nonidentity errors of weights at most 3 and finds that no shift lies in the four-word span. This reproduces the proposal's dimension 4.

## 2. A rank-7 code stays away from every 16-dimensional stabilizer space

This argument only uses (1), elementary Pauli algebra and matrix inequalities.

### 2.1. An odd relation on at most nine errors

Fix the joint eigenspace $Q$ of seven independent commuting Pauli checks, absorbing their signs into the checks. Their labels form a 7-dimensional isotropic subspace $H$ of the 22-dimensional binary Pauli label space. Here a label $(x,z)$ specifies $X^x Z^z$ up to phase and the commutation form is $x\cdot z'+z\cdot x'$. A Pauli outside $H^\perp$ takes $Q$ to an orthogonal space. Those in $H^\perp$ act on $Q$ as Paulis with labels in

```math
L=H^\perp/H,\qquad \dim L=8 .
```

Indeed the induced alternating form is nondegenerate, so each nonzero label anticommutes with another, and its restriction has trace zero. The 256 Hermitian representatives $D_g$ on $Q$, with $D_0=I$, are therefore orthonormal for normalized trace. Multiplication adds labels up to a phase.

Let $T_Q$ be the set of nonzero labels in $L$ represented by a physical error of weight at most 3. There is an **odd subset of $T_Q$ summing to zero**. Otherwise mapping each label in $T_Q$ to 1 defines a consistent binary linear functional on their span. Extend it to $L$ and represent it by commutation with $g\ne0$ using nondegeneracy (if the set is empty take any $g\ne0$). A single eigenspace of $D_g$ in $Q$ has dimension 8. It detects all the physical errors, since their restrictions are zero, scalar, or anticommute with $D_g$. This contradicts (1).

Choose a shortest odd relation of length $l$. Every proper subset is independent, since deleting an even relation would shorten the odd one. Thus $3\le l\le9$. Write $`E_1,\ldots,E_l`$ for physical Hermitian representatives of weight at most 3, and $e_i$ for their logical labels.

### 2.2. Controlling the scalars and projecting

Suppose $K=7$ and $`\delta=\mathrm{Tr}(V^*(I-Q)V)\le d=1/12`$. Set $`c_i=\mu_{E_i}`$. If two distinct $`E_i,E_j`$ commute, then

```math
|c_i|+|c_j|\le 2\delta/3. \tag{2}
```

To see this, put $`M=V^*E_i E_j V`$. For signs $r,s$ the matrix

```math
(1+r c_i+s c_j)I+rs M=V^*(I+rE_i)(I+sE_j)V
```

is positive. The contribution inside $Q$ has rank at most 4, since the two commuting independent logical Paulis have four joint eigenspaces of dimension 4 by the trace calculation above. The outside contribution has trace at most $4\delta$, with no cross terms since $Q$ commutes with both. On the kernel of the inside term, of dimension at least 3, some unit vector has expectation at most $4\delta/3$. The least eigenvalue thus lies in $[0,4\delta/3]$. Comparing $(r,s)$ and $(-r,-s)$ gives $`2|rc_i+sc_j|\le4\delta/3`$, proving (2).

Let $J$ consist of the indices anticommuting with every other member of the relation. Put

```math
G=\sum_{i\in J} c_i E_i,\quad t^2=\sum_{i\in J}c_i^2\le3/8,\quad
B=(I+G)^{-1/2},\quad W=BV.
```

Here $G^2=t^2 I$, $`V^*GV=t^2 I`$ and $B^2=(I-G)/(1-t^2)$, so $W$ is an isometry. For $i\in J$, write $`E_i=(c_i/t^2)G+F_i`$ when $`t>0`$. Then $F_i$ anticommutes with $G$, $`V^*F_i V=0`$, $`BF_iB=F_i/\sqrt{1-t^2}`$, and $`V^*BGBV=0`$. Hence $`W^*E_iW=0`$. The case $t=0$ is immediate. All remaining $E_i$ anticommute with the summands of $G$, so their new compressions are $c_i I/\sqrt{1-t^2}$. By (2) these have norm at most $8d/9$.

Since $B$ commutes with $Q$, the new leakage $`\eta=\mathrm{Tr}(W^*(I-Q)W)`$ is at most $d/(1-t)\le 20/93$, using $t\le49/80$. Put

```math
A=(I-Q)W,\qquad R=(I-A^*A)^{-1/2},\qquad Z=QWR .
```

Then $Z$ is an isometry into $Q$, and $`\|R\|_{\rm op}^2\le 1/(1-\eta)`$. Write $`W^*E_i W=h_i I`$, so $|h_i|\le c:=8d/9$. As $Q$ commutes with $E_i$,

```math
Z^* E_i Z=h_i I+ R A^*(h_i I-E_i) A R.
```

The Frobenius norm of the second term is at most $(1+c)\eta/(1-\eta)$ by $`\|A\|_F^2=\eta`$. Consequently

```math
\frac{\|Z^* E_i Z\|_F}{\sqrt7}
\le c+\frac{(1+c)\eta}{(1-\eta)\sqrt7}
\le \epsilon:=c+(1+c)\frac{20}{73}\frac{19}{50}. \tag{3}
```

### 2.3. The Fourier mass cannot have the required support

On the 16-dimensional space write $`P'=ZZ^*`$ and

```math
X=\frac{16}{7}P'-I=\sum_{g\ne0}x_gD_g,\quad
q_g=x_g^2,\qquad \sum_{g\ne0}q_g=9/7.
```

Use the normalized Hilbert–Schmidt norm $`\|A\|_2^2=\mathrm{Tr}(A^*A)/16`$ here. Taking the trace against the conjugate projector $`E_iP'E_i`$ gives

```math
\sum_{g\ne0:\,[g,e_i]=0}q_g
=\frac87\left(1+\|Z^*E_i Z\|_F^2/7\right)-1
\le (1+8\epsilon^2)/7. \tag{4}
```

The number $m(g)$ of members commuting with $g$ is odd because the sum of the $e_i$ vanishes and $l$ is odd. It is at least one. Summing (4) gives $9\le l(1+8\epsilon^2)$, which forces $l=9$.

There are at most nine nonzero labels with $m(g)=1$. Indeed $`e_1,\ldots,e_9`$ span $L$, so the nine commutation bits determine $g$. For each such label choose its commuting $e_i$. Within $Q$ let

```math
 R_i=I-P'-E_iP'E_i.
```

The trace norm satisfies $`\|R_i\|_1\le2+14\epsilon`$. To see this, concatenate the columns of $Z$ and $E_i Z$ into a $16\times14$ matrix $U$. The eigenvalues of $`U^*U`$ are $1\pm\sigma_j$ for the seven singular values of $`Z^*E_i Z`$, by the singular value decomposition of its off-diagonal block. Hence $`I-UU^*`$ has two eigenvalues 1 and the pairs $\pm\sigma_j$, counting multiplicities. Use $`\sum_j\sigma_j\le\sqrt7\|Z^*E_i Z\|_F`$ and (3). Since $D_g$ commutes with $E_i$ and is traceless,

```math
14|x_g|=|\mathrm{Tr}(R_iD_g)|\le 2+14\epsilon .
```

All other mass has $m(g)\ge3$, so by (4)

```math
 9/7-9(1/7+\epsilon)^2
 \le \sum_{m(g)\ge3}q_g
 \le\tfrac12\sum_g(m(g)-1)q_g\le36\epsilon^2/7 .
```

This inequality is false with the rational $\epsilon$ in (3). This proves the leakage bound. A product of one-qubit unitaries preserves the span of errors supported on each subset, so conjugating the code proves the local-unitary version.

### 2.4. Rank 6 is impossible inside the same spaces

Suppose $P\le Q$ and $K=5$ or 6. This time take one representative for **every** label of $T_Q$ and define $J,G,t$ using this entire set. The proof of (2) with zero leakage gives zero scalars on all commuting pairs because $`K>4`$. The identities $`V^*GV=t^2 I`$ and $`\|G\|_{\rm op}=t`$ give $t\le1$. If $t=1$, $G$ restricted to $Q$ is a traceless involution. Its positive eigenspace has dimension 8. For $i\in J$, $`\{G,E_i\}=2c_i I`$, and for the other indices the anticommutator vanishes. Thus every represented error compresses to a scalar on that eigenspace. Errors representing the same label differ there only by a scalar phase, and the other physical errors have zero or scalar restriction to $Q$. This contradicts (1).

For $`t<1`$ the transformation $V\mapsto BV$ of Section 2.2 stays inside $Q$ and gives a rank- $K$ projector $P'$ with $P'E_iP'=0$ on the entire set. Work inside $Q$ from here on. For a shortest odd relation of length $l$ put $X=16P'/K-I$ and use $`x_g,q_g,m(g)`$ as above. As in (4),

```math
 \sum q_g=(16-K)/K,\qquad
 \sum_{[g,e_i]=0}q_g=(8-K)/K ,
```

with all sums excluding $g=0$. Therefore $l\ge (16-K)/(8-K)$. For rank 5 this already excludes $l=3$. Here and below the pattern of $g$ is $`([g,e_i])_{i=1}^l`$, with a one for anticommutation.

Now set $K=6$. The total mass is $5/3$, and the mass commuting with each $e_i$ is $1/3$. Equality at $l=5$ would place all mass on patterns with four ones. As multiplication adds commutation patterns modulo two, all terms in $X^2$ would have zero or two ones, contradicting

```math
 X^2=(2/3)X+(5/3)I . \tag{8}
```

For $l=7,9$ consider the rank-4 orthogonal projector

```math
 R_i=I-P'-E_iP'E_i=\tfrac14 I-\tfrac34\sum_{[g,e_i]=0} x_g D_g .
```

It is a projector since $P'E_iP'=0$. In particular $|x_g|\le1/3$ whenever $[g,e_i]=0$, by $`|\mathrm{Tr}(R_iD_g)|\le4`$. Also, the average of $R_i$ and $`E_j R_i E_j`$ has trace 4 and rank at most 8, so the trace of its square is at least $4^2/8=2$. Expanding in Paulis gives

```math
 1+9\sum_{[g,e_i]=[g,e_j]=0} q_g\ge2 .
```

Writing $`p_m=\sum_{m(g)=m} q_g`$, we have

```math
 \sum p_m=5/3,\qquad \sum m p_m=l/3,\qquad
 \sum \binom m2 p_m\ge\binom l2/9. \tag{9}
```

**Length 9.** The nine labels span the full space $L$, so each binary pattern is realized by at most one $g$. Hence $p_1\le9(1/3)^2=1$. Since $m$ is odd and positive, $`\sum m p_m\ge 3(5/3)-2p_1\ge3`$. Equality is forced, so $p_1=1$ and all remaining mass $2/3$ is at $m=3$. This gives only 2 on the left of the last inequality in (9), which requires 4.

**Length 7.** The last sum in (9) is at most

```math
 (7/2)\sum(m-1)p_m=(7/2)(7/3-5/3)=7/3 .
```

The lower bound equals $7/3$, so only $m=1,7$ occur and $p_7=1/9$. Write $X=Y+F$ for the parts with $m=1,7$, respectively. The span of the seven labels has dimension 6. Its orthogonal complement has just three nonzero labels, so $F$ is a linear combination of at most three Paulis and

```math
 \|F\|_{\rm op}\le\sqrt{3p_7}=1/\sqrt3<2/3 .
```

Patterns in $Y$ have six ones, those in $F$ have zero. Thus $Y^2$ and $F^2$ have no component with six ones, while all of $FY+YF$ lies there. Projecting (8) gives $FY+YF=(2/3)Y$. Choose a unit eigenvector $v$ of $F$ with eigenvalue $\lambda\le0$, which exists since $F$ is traceless. Then $F(Yv)=(2/3-\lambda)Yv$, forcing $Yv=0$ by the norm bound. Consequently $Xv=\lambda v$ with $`-1<\lambda\le0`$, impossible since the eigenvalues of $X$ are $-1,5/3$.

This exhausts the possible lengths. Therefore **any distance-four code contained in a 16-dimensional stabilizer space or its local-unitary image has dimension at most 5**, by passing to a rank-6 subcode if necessary. In particular an unrestricted rank-6 or rank-7 solution would have at most six independent Pauli checks in any local basis.

## 3. Three copies and the forced enumerators

The following construction uses the Pauli moment idea of [Anglès Munné, Nemec and Huber](https://arxiv.org/abs/2408.10323v2) and the five local tensors used in [Xiang, §5](https://doi.org/10.5281/zenodo.25102014). I use a real skew-symmetric fifth tensor, and impose both permutation identities below for **every** site pattern with third weight at most 3. The proof develops all the needed identities directly.

Use three copies of each qubit. With $S_{ij}$ swapping local copies, put

```math
L_0=I,\quad L_1=2S_{12}-I,\quad L_2=2S_{13}-I,\quad
L_3=2S_{23}-I,\quad L_4=2(S_{23}S_{12}-S_{12}S_{23}).
```

The first pair tensor is $\sum_{p=X,Y,Z}p\otimes p\otimes I$ and the next two are its permutations. Multiplying the pair tensors shows

```math
L_4=\sum_{p\ne q\in\{X,Y,Z\}}p\otimes q\otimes pq.
```

In particular $L_4$ includes the phase of $pq$.

For a count vector $`u=(u_0,\ldots,u_4)`$ summing to 11, let $y_u$ be the expectation of a product with these multiplicities on $\rho^{\otimes3}$, averaged over site permutations and over the two choices $\rho,\rho^T$ (the same choice on all copies). The transpose code has the same detection property and enumerators. The last tensor is skew and the others symmetric, so $y_u=0$ when $u_4$ is odd. Permuting copies makes $y_u$ symmetric in $`u_1,u_2,u_3`$ for even $u_4$. There are 192 retained coordinates. Write $\mathcal L(z^u)=y_u$ and extend linearly on homogeneous polynomials of degree 11. In this notation

```math
a_j=\binom{11}{j}\mathcal L(z_0^{11-j}z_1^j),\qquad y_{(11,0,0,0,0)}=1.
```

The three weights of a monomial are

```math
w_1=u_1+u_2+u_4,\qquad w_2=u_1+u_3+u_4,\qquad w_3=u_2+u_3+u_4.
```

### 3.1. Two identities per pattern

For a permutation $\pi$ of the three copies, let $R_\pi$ satisfy $`L_i\pi=\sum_j(R_\pi)_{ij} L_j`$. These are single-site products. The script reconstructs the matrices exactly by dot products of their 64 entries and verifies every expansion. The squared Frobenius norms of the orthogonal basis are $8,24,24,24,48$. Define

```math
f_\pi(u)=\mathcal L\left(\prod_{i=0}^4\Big(\sum_j(R_\pi)_{ij}z_j\Big)^{u_i}\right).
```

The same permutation at all sites permutes the three global copies. For **every** $u$ with $w_3\le3$,

```math
 K f_{S_{13}}(u)=f_I(u),\qquad
 K f_{S_{12}S_{23}}(u)=f_{S_{12}}(u). \tag{5}
```

Indeed for a term $A\otimes B\otimes C$, possibly with a Pauli phase, $\rho C\rho=\mathrm{Tr}(\rho C)\rho/K$. The swap $S_{13}$ gives $\mathrm{Tr}(\rho A\rho C)\mathrm{Tr}(\rho B)$ and the cycle gives $\mathrm{Tr}(\rho A\rho C\rho B)$. Applying the compression proves both equations before averaging. Even for odd $u_4$ the equations after multiplying by a permutation may be nontrivial. There are 195 patterns, giving 390 rows. The verifier multiplies each equation by $D^2$.

For $`a_1=\cdots=a_5=0`$ all individual Pauli means in those five shells vanish. Hence only coordinates with each $w_i$ either zero or at least six survive. The following is the exact elimination for (5) on the remaining 69 columns. The last column gives the dimension of the linear image in $a$ **before** fixing $a_0$.

| $K$ | Row rank | Dimension of enumerator image |
|---|---:|---:|
| 5 | 57 | 1 |
| 6 | 56 | 2 |
| 7 | 57 | 1 |

Specifically, at ranks 5 and 7 the rows for $`K a_j-v_j a_0`$, $6\le j\le 11$, are in the row span of (5), with

```math
(v_6,\ldots,v_{11})=
\begin{cases}
(210,476,451,456,358,92)&K=5,\\
(150,516,561,376,306,132)&K=7 .
\end{cases}
```

The function `rigidity` establishes this by eliminating each pivot with integer cross multiplication and dividing out row gcds. It also reduces $s_0$ to zero for all three ranks, and $s_1$ to zero at ranks 5 and 7. Consequently the proposal's rank-7 example, which has $s_1=3/8$, fails already at (5) with the zero-shell conditions. The special assumption on the first five shells is unnecessary for the strict bounds in Section 4.

### 3.2. Positive matrices

Index a matrix by Pauli strings $A,B$. The matrix

```math
\Gamma_{A,B}=\mu_A\mu_B\mathrm{Tr}(\rho AB)
```

is positive semidefinite by the Gram representation $A\mapsto \mu_A A\sqrt\rho$. Average as above, also permuting the three nonidentity Pauli letters on each site independently. The latter averaging is simultaneous relabeling of rows and columns. Locally the five cases for $(A,B)$ are

```math
(I,I),\quad(p,p),\quad(p,I),\quad(I,p),\quad(p,q)\ \ (p\ne q).
```

Summing over labels in each case gives exactly the corresponding $L_i$. The averaged matrix entry at pattern $u$ is $y_u/c(u)$ where $`c(u)=3^{u_1+u_2+u_3}6^{u_4}`$. The phases in $AB$ are essential for the last case.

Here is a compact way to construct the 42 block tests. In a local matrix of formal entries put $z_0$ at $(I,I)$, $z_1/3$ on the other diagonal entries, $z_2/3$ at $(p,I)$, $z_3/3$ at $(I,p)$, and $z_4/6$ at distinct nonidentity pairs. Apply $\mathcal L$ entrywise to its tensor power. This produces the averaged matrix. In the local index space split off the two-dimensional space of differences of the last three basis vectors. On it the formal matrix is scalar $`(2z_1-z_4)/6`$. On the remaining space, in the basis of the identity vector and the sum of the other three vectors, its matrix of bilinear forms is

```math
M(z)=\begin{pmatrix}z_0&z_3\\ z_2&z_1+z_4\end{pmatrix}.
```

Fix $r$ sites in a unit difference vector, and take $b$ disjoint pairs among the remaining sites in the alternating vector of their two-dimensional bases. Each pair contributes $2\det M$. On the remaining $m=11-r-2b$ sites use the sums of all basis tensors of each binary weight. Removing a positive common factor gives the required positive semidefinite matrix

```math
G_{r,b}[p,q]=
\mathcal L\left(
(2z_1-z_4)^r (z_0(z_1+z_4)-z_2 z_3)^b
[X^pY^q](z_0+Xz_2+Yz_3+XY(z_1+z_4))^m
\right). \tag{6}
```

Here $0\le p,q\le m$ and $r,b\ge0$, $r+2b\le11$. The script expands the powers by integer polynomial multiplication and multinomials.

For clarity these compressions suffice to test positivity of the whole averaged matrix. After the difference-space split one needs tensor powers on a two-dimensional space. In an orthonormal basis, $M^{\otimes h}$ on that space decomposes, with multiplicities, into $(\det M)^b\mathrm{Sym}^{h-2b} M$. One direct proof is to split $\mathrm{Sym}^j(\mathbb C^2)\otimes\mathbb C^2$ into the fully symmetric part and the image of $\mathrm{Sym}^{j-1}(\mathbb C^2)\otimes\wedge^2\mathbb C^2$ by symmetrizing the first $j$ factors. This image is orthogonal to the first part. In the polynomial model the map on the alternating generator sends $f$ to $(xf)\otimes y-(yf)\otimes x$, so it is injective, and the dimensions sum to $2j+2$. The split intertwines every matrix. The intertwiner can be normalized isometrically since its squared norm form commutes with all unitary actions on the symmetric power. Such a commuting matrix is scalar by diagonal phases and a rotation mixing the two variables. Induction proves the decomposition. Using a sum in place of a unit vector in (6) just gives diagonal congruences and positive factors. For the upper bounds only necessity of (6) is used.

### 3.3. An exact remaining feasible point

The integers in `WITNESS` divided by their first entry $4074840000000000$ give the 69 coordinates from Section 3.1. Insert zeros elsewhere, using the order from Section 4. The script checks (5), (6), the ordinary LP, the moment estimates below, and

```math
 \sum_{u:\,w_3=j}\binom{11}{u_0,u_1,u_2,u_3,u_4}y_u
 = (D/7)a_j
```

where the sum uses all ordered counts. Its first shadow values are $(0,0,3/4)$.

It also checks all 42 blocks of the complementary matrix with entries

```math
 \frac{a_{|AB|}}{\binom{11}{|AB|}3^{|AB|}}-\frac{y_u}{c(u)}.
```

To see necessity directly, put $v_A=A\sqrt\rho$ and form the Gram matrix of $`v_A\otimes\overline{v_A}`$. Its entries are $|\mathrm{Tr}(\rho AB)|^2$. Projecting the second factor onto the unit vector $\overline{\sqrt\rho}$ gives Gram matrix $\Gamma$. Subtracting leaves a positive semidefinite matrix, and averaging gives the displayed entries. The product-weight sum above follows as well by summing $\Gamma_{A,B}$ at fixed phase-free product $C$. Indeed, if $AC=\alpha B$, then $AB=\bar\alpha C$ and $\mu_B=\alpha\mathrm{Tr}(\rho CA)$. Hence the sum at $C$ is $`D\mu_C\mathrm{Tr}(\rho C\rho)=(D/K)\mu_C^2`$ by Pauli expansion.

The complementary matrix is the second matrix of the symmetry-reduced test in [Theorem 22, Eq. (141)](https://arxiv.org/abs/2408.10323v2). In (6) the replacement for $y_u$ is $`3^{u_1}2^{u_4}y_{(11-w_3,w_3,0,0,0)}-y_u`$, including for odd $u_4$. Exact Schur complements check semidefiniteness, with a zero pivot accepted only when its entire remaining row vanishes. Thus imposing these tests and the five vanishing shells still leaves a feasible rank-7 moment vector. This is an explicit obstruction to resolving the dimension by this relaxation alone.

## 4. Unrestricted bounds and how to check the certificates

Every decimal in this table is an exact rational upper bound with a strict inequality. Each comparison column is a value attained by some feasible point of the ordinary shadow LP. Different rows may use different points.

| $K$ | Quantity | LP feasible | Proved less than |
|---:|:---|---:|---:|
| 5 | $a_1$ | $11/9$ | 1.05152 |
| 5 | $a_2$ | $13/4$ | 2.91836 |
| 5 | $a_6$ | $54$ | 53.84962 |
| 5 | $s_0$ | $13/28$ | 0.40836 |
| 5 | $s_1$ | $13/8$ | 1.57728 |
| 6 | $a_1$ | $2/3$ | 0.66314 |
| 6 | $s_0$ | $2/7$ | 0.25246 |
| 7 | $a_1$ | $3/17$ | 0.17383 |
| 7 | $a_6$ | $162/7$ | 23.13508 |
| 7 | $s_0$ | $3/28$ | 0.09612 |
| 7 | $s_1$ | $3/8$ | 0.37427 |

Here are the certificate details. Write $N_j=\binom{11}j 3^j$ and let $h,h'$ be the largest two of $`N_{w_1},N_{w_2},N_{w_3}`$. Then

```math
 |y_u|\le C_u=c(u)\min\left(1,\frac{D}{K\lfloor\sqrt{hh'}\rfloor}\right). \tag{7}
```

Indeed the $c(u)$ summands, with sites averaged, are phase times products of three Pauli means. Each marginal label is uniform in its weight shell by site and letter symmetry. The average of its squared magnitude is $`a_j/N_j\le D/(K N_j)`$. Bound the remaining factor by one, then apply Cauchy–Schwarz to the other two. This proves (7) with the indicated conservative integer rounding.

Let $E$ denote the rows in (5), left minus right scaled by $D^2$, and let $L$ denote the nonnegative rows $`D(a_1,\ldots,a_{11},s_0,\ldots,s_{11},b_4-a_4,\ldots,b_{11}-a_{11})`$. Regard $G_{r,b}$ as matrices of linear forms from (6). For each target $f$ in the table the embedded certificate supplies signed integers $v$, nonnegative integers $w$ and symmetric integer matrices $Z_{r,b}$. Set $B=10^{19}$. Compute the coefficient row

```math
 R=B f+v^T E+w^T L+\sum_{r,b}\mathrm{Tr}(Z_{r,b}G_{r,b}).
```

All $Z$ are checked positive definite by their leading principal minors using fraction-free elimination. Hence for every code

```math
 f(y)\le R y/B\le
 \left(R_0+\sum_{u\ne(11,0,0,0,0)} |R_u|C_u\right)/B.
```

The verifier checks that the right side lies strictly below the displayed rational in every row. Thus the residual of the dual calculation is explicitly charged to the bound. No numerical tolerance or solver status enters this proof.

For reproducibility, count tuples are in descending lexicographic order, retaining only the first occurrence after sorting the middle three counts increasingly and omitting odd $u_4$. Equation patterns are unsorted in the same descending order with $w_3\le3$, alternating the two rows of (5). Each certificate lists the zero-based indices of the nonzero or selected equality rows, their multipliers, the full nonnegative list, and the lower triangles of the matrices in increasing $(r,b)$ order, row by row. Off-diagonal entries are counted twice. Numerical optimization was used to find the certificates. The verifier reconstructs all maps and uses only integer and rational arithmetic.

Run `python3 -B verify_all.py` with Python 3.9 or newer. The verifier builds feasible LP comparators by solving for $`a_6,\ldots,a_{11}`$ from $`b_{0:3}=a_{0:3}`$ and two prescribed shadows, then checks all LP constraints. As a negative control it changes the first diagonal entry of one rank-7 certificate to $-1$ and requires rejection. The accompanying output is the captured standard output. The proof supplies no construction above dimension 4 and excludes none of ranks 5, 6 and 7 in the unrestricted problem.
