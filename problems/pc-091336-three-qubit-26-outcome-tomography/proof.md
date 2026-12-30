# Rank-one tomography of pure three-qubit states

[PC-91336](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91336) · OP-0053 · [Proposal #11386](https://github.com/OpenRSI-Foundation/physics-commons/issues/11386)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

A rank-one measurement on $\mathbb C^d$ consists of nonzero vectors $\phi_1,\ldots,\phi_n$ with $\sum_j\phi_j\phi_j^{\ast}=I$. It identifies every pure state if unit vectors with the same probabilities $|\phi_j^{\ast}x|^2$ for every $j$ differ only by a global phase. Write $n_1(d)$ for the minimum number of outcomes.

**The new result for three qubits is $n_1(8)\ge25$.** It narrows the previous range $24\le n_1(8)\le26$ to $25\le n_1(8)\le26$. Whether 25 outcomes suffice remains open.

**Prior upper bound.** In September 2026, Jihun Kim gave a positive answer to the 26-outcome question in *An Explicit 26-Measurement Phase-Retrieving Frame in C8*. His [first proof candidate](https://doi.org/10.5281/zenodo.22847200) gives an explicit phase-retrieving frame. In [version 2](https://doi.org/10.5281/zenodo.22860179), Theorem 1 treats a family of polynomial sampling frames. Equations (1)–(2) and Corollary 3 give a concrete Gaussian-integer example using the nodes $1,\ldots,26$. Such a frame spans, since otherwise a nonzero vector orthogonal to it would have the same intensities as zero. If $S=\sum_j q_jq_j^{\ast}$ is its frame operator, equality of the probabilities for the normalized vectors $S^{-1/2}q_j$ implies equality of the original intensities for $S^{-1/2}x$ and $S^{-1/2}y$. Invertibility of $S^{-1/2}$ then gives equality of $x$ and $y$ up to phase.

> **Theorem 1 (independent construction of the public upper bound).** There is a rank-one measurement with 26 outcomes that identifies every pure state in $\mathbb C^8$. Section 2 gives a different frame and an exact integer certificate using the second compound matrix.

> **Theorem A (lower bound).** For every even $d\ge4$,
> $n_1(d)\ge 4d-3-2\alpha(d-2)$, where $\alpha(k)$ counts the ones in the binary expansion of $k$. The bound holds even if only one effect of the POVM is required to have rank one.

> **Corollary.** $25\le n_1(8)\le26$, since $\alpha(6)=2$.

The two proofs are independent of each other. Section 3 extends Minwook Kim’s Section 7 argument and identifies the change that excludes 24 outcomes. Section 5 describes the scope of the computational checks.

## 2. Theorem 1

### 2.1 Reduction to rank-two matrices

For nonzero vectors $a_1,\ldots,a_n\in\mathbb C^d$, consider the condition

$$
\tag{P}
Q=Q^{\ast},\quad \operatorname{rank}Q\le2,\quad a_j^{\ast}Qa_j=0\ \text{for every }j
\quad\Longrightarrow\quad Q=0.
$$

**Lemma 0.** Under (P), $S=\sum_j a_ja_j^{\ast}$ is invertible and the vectors $\phi_j=S^{-1/2}a_j$ form a rank-one measurement that identifies every pure state.

*Proof.* If $Sx=0$ with $x\ne0$, then $a_j^{\ast}x=0$ for every $j$, and $Q=xx^{\ast}$ violates (P). Hence $S>0$. Each $\phi_j$ is nonzero and $\sum_j\phi_j\phi_j^{\ast}=I$. Suppose unit vectors $x,y$ satisfy $|\phi_j^{\ast}x|^2=|\phi_j^{\ast}y|^2$ for every $j$. Put $Q'=xx^{\ast}-yy^{\ast}$ and $Q=S^{-1/2}Q'S^{-1/2}$. Then $a_j^{\ast}Qa_j=\phi_j^{\ast}Q'\phi_j=0$ and $\operatorname{rank}Q\le2$. By (P), $Q=0$, so $xx^{\ast}=yy^{\ast}$. ∎

### 2.2 The certificate

Put $D=d(d-1)/2$. The second compound matrix $C_2(Q)$ of a $d\times d$ matrix $Q$ has size $D\times D$. Its entries for $k<l$ and $m<n$ are

$$
C_2(Q)_{(k,l),(m,n)}=Q_{km}Q_{ln}-Q_{kn}Q_{lm}.
$$

This is the matrix of $\bigwedge^2 Q$. Thus $C_2(AB)=C_2(A)C_2(B)$, including for rectangular factors, by Cauchy–Binet.

**Lemma 1.** Suppose the $a_j$ span $\mathbb C^d$. Let $X$ be a positive semidefinite $D\times D$ matrix and $\kappa>0$. If the real quadratic form

$$
F(Q)=\kappa\sum_j(a_j^{\ast}Qa_j)^2+2\operatorname{tr}(X C_2(Q))
$$

is positive definite on the $d^2$-dimensional real space of Hermitian matrices, then (P) holds.

*Proof.* Suppose a nonzero Hermitian $Q$ of rank at most two satisfies $a_j^{\ast}Qa_j=0$ for all $j$. Then $F(Q)=2\operatorname{tr}(X C_2(Q))>0$.

If $Q$ has a positive and a negative eigenvalue, write $Q=uu^{\ast}-vv^{\ast}=[u\ v]\operatorname{diag}(1,-1)[u\ v]^{\ast}$. Then $C_2(Q)=-ww^{\ast}$ with $w=C_2([u\ v])\in\mathbb C^D$. This gives $F(Q)=-2w^{\ast}Xw\le0$, a contradiction.

If $Q$ or $-Q$ is positive semidefinite, $a_j^{\ast}Qa_j=0$ implies $Qa_j=0$ for every $j$. Spanning forces $Q=0$, again a contradiction. ∎

### 2.3 The frame and the end of the proof

The entry `d8_n26` in [certificates.json](certificates.json) contains 26 vectors $a_j\in\mathbb Z[i]^8$, a $28\times27$ matrix $Y$ over $\mathbb Z[i]$ and $\kappa=256$. Set $X=YY^{\ast}$, positive semidefinite by construction.

The vectors form 13 pairs. For $1\le j\le13$,

$$
a_{j+13}=J\overline{a_j},\qquad J=\begin{pmatrix}0&-I_4\\I_4&0\end{pmatrix},\qquad J^2=-I_8.
$$

The appendix lists the first 13. In the Hermitian basis consisting of $E_{kk}$ and, for $k<l$, $E_{kl}+E_{lk}$ and $i(E_{kl}-E_{lk})$, the form $F$ has a symmetric integer matrix $M$ of size $64\times64$. The verifier checks the following facts exactly.

1. The vectors have the stated pairing, are nonzero and pairwise nonproportional, and span $\mathbb C^8$. For spanning, their real and imaginary coordinates have rank 16 modulo $2^{61}-1$, hence also over $\mathbb R$.
2. The verifier evaluates $F$ directly at every $e_a$ and $e_a+e_b$ for $a<b$ and compares with $M$. These $64+\binom{64}{2}=2{,}080$ values determine a quadratic form.
3. All 64 leading principal minors of $M$ are positive by fraction-free elimination. Independently, the verifier computes $M=LDL^T$ over $\mathbb Q$ with positive diagonal $D$ and multiplies the factors back out.

By Lemma 1 the vectors satisfy (P). Lemma 0 gives the required 26-outcome rank-one measurement $\phi_j=S^{-1/2}a_j$. Its entries are algebraic. This proves Theorem 1. ∎

**Remarks.** Positive definiteness and spanning persist under small perturbations. Some vectors are close together, and we make no claim of noise robustness.

The same method gives certificates at the known minima with 11 outcomes for $d=4$ and 19 for $d=6$ (`d4_n11` and `d6_n19`). With Theorem A these give $n_1(4)=11$ and $n_1(6)=19$, in agreement with Huang and Jihun Kim and with Minwook Kim, respectively.

The numerical search imposed the symmetry $a\mapsto J\bar a$. It started with 26 general Hermitian matrices admitting a positive certificate and made them rank one, one pair at a time, using semidefinite programming for $X$ and the frame. The proof uses only the final exact data.

## 3. Theorem A

**Attribution.** The argument in Sections 3.2–3.6 follows [Section 7 of Minwook Kim, *Complex phase retrieval with 4d−5 measurements: a complete classification of dimensions*](https://github.com/rkka02/phase-retrieval-4d-5/blob/main/paper/main.tex#L1346-L1714). We use his intensity embedding, the hyperplane where a rank-one effect vanishes, the vanishing of the normal Euler class and the resulting half-spinor integrality obstruction. Kim fixes $n=4d-6$ for rank-one frames. His Proposition 7.2 characterizes integrality of the resulting class $\Theta_d$ for every even $d\ge4$. His Theorem 7.3 excludes this count when $d-2$ is a power of two. At $d=8$ the count is 26 and $\Theta_8$ is integral.

**What changes here.** We allow $n=2d+2r$ with $1\le r\le d-3$ and only require one rank-one effect. The residual normal bundle has rank $2r$. Even when the normal rank of $G(H)$ in $\Pi$ is smaller than the dimension of $H$, multiplication by $h$ remains injective in the required degree because $h^{r+1}\ne0$. The forced half-spinor class becomes $2^{r-(d-3)}\Theta_d$. Expanding it in $\omega=\mu^2/(1+\mu)$ isolates a central binomial coefficient and gives the necessary inequality $r\ge d-1-\alpha(d-2)$. When $d-2$ is a power of two we recover Kim’s numerical lower bound. For $d=8$ we test $r=4$ instead of $5$, which requires $\Theta_8/2$ to be integral and excludes 24 outcomes.

> **Theorem A.** Let $d\ge4$ be even. Suppose $A_1,\ldots,A_n$ are positive semidefinite $d\times d$ matrices summing to $I$, at least one has rank one, and the probabilities $x^{\ast}A_jx$ identify every pure state. Then
>
> $n\ge4d-3-2\alpha(d-2)=4d-1-2\alpha(d-1)$.

The two expressions agree because $\alpha(d-1)=\alpha(d-2)+1$ for even $d$. Heinosaari, Mazzarella and Wolf (Proposition 3 and Theorem 6) give the general lower bound $4d-2-2\alpha(d-1)$ outcomes for even $d$, since $n-1$ probabilities determine the full list. Wang and Xu (Theorem 5.2) give the same lower bound for even $d>4$. At $d=8$ this gives 24. Theorem A raises that bound by one under the stated rank-one hypothesis.

### 3.1 Reduction to one value of n

Put $r=d-2-\alpha(d-2)$ and $n_0=2d+2r=4d-4-2\alpha(d-2)$. Any shorter list could be padded with zero matrices to length $n_0$ while preserving the hypotheses. Hence it suffices to exclude $n=n_0$.

For even $m=d-2\ge2$, every set bit contributes at least two to $m$, so $1\le\alpha(m)\le m/2$. Thus $r\ge1$ and $r+1\le d-2$. These are the only restrictions on $r$ used through Section 3.6.

### 3.2 The intensity map is an embedding

For a unit representative $x$, put $G([x])=(x^{\ast}A_1x,\ldots,x^{\ast}A_nx)$. This smooth map on $\mathbb{CP}^{d-1}$ takes values in the affine hyperplane $\sum_j u_j=1$ and is injective by hypothesis.

Represent a nonzero tangent vector at $[x]$ by $z\perp x$. Then $dG(z)_j=\operatorname{tr}(A_jX)$ with $X=xz^{\ast}+zx^{\ast}$. On the span of $x,z$, the eigenvalues of $X$ are $\pm\|z\|$. Thus $X=\|z\|(uu^{\ast}-vv^{\ast})$ for orthonormal $u,v$. If $dG(z)=0$, these distinct states have identical probabilities, contradicting injectivity. Hence $G$ is an immersion. Compactness of $\mathbb{CP}^{d-1}$ makes it an embedding.

### 3.3 A constant normal section over a hyperplane

Relabel so that $A_1=aa^{\ast}$ with $a\ne0$. Let $H=\{[x]\mid a^{\ast}x=0\}\cong\mathbb{CP}^{d-2}$ and $h=c_1(\mathcal O_H(1))$. Then $H^{\ast}(H;\mathbb Z)=\mathbb Z[h]/(h^{d-1})$. The coordinate $G_1([x])=|a^{\ast}x|^2$ vanishes to second order along $H$, so its differential there vanishes on the whole ambient tangent space.

Write $E_0=\{v\in\mathbb R^n\mid\sum_jv_j=0\}$ and $\gamma=e_1-\frac1n\mathbf 1$, with $\mathbf 1$ the all-ones vector. For $v\in E_0$ we have $\langle\gamma,v\rangle=v_1$. Thus $\gamma$ is a nonzero constant normal section along $H$. Over $H$ we have an orthogonal splitting

$$
\tag{1}
H\times E_0=dG(T\mathbb{CP}^{d-1}|_H)\oplus\mathbb R\gamma\oplus\eta.
$$

Here $\eta$ has real rank $(n-1)-(2d-2)-1=n-2d=2r$ and is orientable since $H$ is simply connected. This step uses just one rank-one effect.

### 3.4 The Euler class of the residual bundle vanishes

The image $G(H)$ lies in the affine space $\Pi$ given by $\sum_j u_j=1$ and $u_1=0$. Its direction space is $E_0\cap\gamma^\perp$. By (1) and the normal line of $H$ in $\mathbb{CP}^{d-1}$, the normal bundle of $G(H)$ in $\Pi$ is

$$
\xi\cong\mathcal O_H(1)_{\mathbb R}\oplus\eta,\qquad \operatorname{rank}_{\mathbb R}\xi=2r+2.
$$

For the embedding $i:H\to\Pi$, the Euler class $e(\xi)$ is the pullback by $i$ of the image of the Thom class in ordinary $H^{2r+2}(\Pi;\mathbb Z)$. This group vanishes because $\Pi$ is contractible and the degree is positive. This argument applies for every rank here, including $2r+2<\dim_{\mathbb R}H$.

Choose compatible orientations. Then $0=e(\xi)=h\,e(\eta)$. Writing $e(\eta)=kh^r$ gives $kh^{r+1}=0$. Since $r+1\le d-2$, the class $h^{r+1}$ has infinite order. Thus $e(\eta)=0$.

### 3.5 Spinor bundles

Let $L=\mathcal O_H(1)$ and $E=T\mathbb{CP}^{d-1}|_H$ as a real bundle. The Euler sequence gives $E\oplus\mathbb R^2\cong(L_{\mathbb R})^{\oplus d}$. Thus $w_2(E)=dh\bmod2=0$ since $d$ is even, and (1) gives $w_2(\eta)=0$. These oriented bundles admit spin structures, unique up to isomorphism since $H^1(H;\mathbb Z/2)=0$.

Let $S^+,S^-$ be the complex half-spinor bundles of $\eta$, each of rank $2^{r-1}$, and put $\Sigma(\eta)=S^+\oplus S^-$. For formal roots $\pm x_i$ of the complexification, the spin character formula gives

$$
\operatorname{ch}S^+-\operatorname{ch}S^-=
\pm\prod_i(e^{x_i/2}-e^{-x_i/2})
=\pm e(\eta)\,\widehat A(\eta)^{-1}=0.
$$

Write $\mu=[L]-1$. The ring $K^0(H)=\mathbb Z[\mu]/(\mu^{d-1})$ is torsion-free, so the Chern character, a rational isomorphism, is injective here. Consequently

$$
\tag{2}
[S^+]=[S^-],\qquad [\Sigma(\eta)]=2[S^+]\quad\text{in }K^0(H).
$$

### 3.6 Computation of the half-spinor class

Adding a trivial real line to (1) gives $(L_{\mathbb R})^{\oplus d}\oplus\eta\cong\mathbb R^{2d+2r}$. Use the total spinor identities in Minwook Kim, §7.3, (K3)–(K4). The class is multiplicative under sums of even-rank spin bundles. For a complex bundle $V$ with a square root of its determinant the class for its underlying real bundle is $(\det V)^{-1/2}\sum_i[\bigwedge^i V]$. Here $L^{d/2}$ supplies the square root. Writing $L$ also for its class, we obtain

$$
2^{d+r}=L^{-d/2}(1+L)^d[\Sigma(\eta)].
$$

Substitute $L=1+\mu$, use (2) and divide in $K^0(H)\otimes\mathbb Q$, where $1+L$ is invertible. This yields

$$
\tag{3}
[S^+]=2^{r-1}(1+\mu)^{d/2}(1+\mu/2)^{-d}.
$$

At $r=d-3$ this is precisely Kim’s $\Theta_d$. To test smaller $r$, set $\omega=\mu^2/(1+\mu)$. Since $(1+\mu/2)^2=(1+\mu)(1+\omega/4)$, we get

$$
\tag{4}
[S^+]=2^{r-1}(1+\omega/4)^{-d/2}
=2^{r-1}\sum_{i=0}^{d/2-1}(-1)^i\binom{d/2+i-1}{i}4^{-i}\omega^i.
$$

Higher powers vanish because $\omega^i$ is divisible by $\mu^{2i}$ and $\mu^{d-1}=0$.

### 3.7 The contradiction

The bundle class $[S^+]$ has integral coefficients in the $\mu$ basis. Each $\omega^i$ has integral coefficients and starts with $\mu^{2i}$ with coefficient one. In increasing order of $i$, subtract the earlier terms of (4) and read the coefficient of $\mu^{2i}$. Induction shows that every coefficient of $\omega^i$ in (4) must be integral.

For $q=d/2-1$, the coefficient of $\omega^q$ is
$(-1)^q2^{r-1}\binom{2q}{q}/4^q$. By Kummer’s theorem the exponent of 2 in $\binom{2q}{q}$ is $\alpha(q)=\alpha(2q)=\alpha(d-2)$. Thus integrality requires

$$
r-1+\alpha(d-2)-(d-2)\ge0,\qquad
r\ge d-1-\alpha(d-2).
$$

This contradicts $r=d-2-\alpha(d-2)$ in Section 3.1. Hence $n\ge n_0+1$, proving Theorem A. ∎

**Three qubits.** For $d=8$, $n_0=24$ and $r=4$, equation (3) gives

$$
2[S^+]=\Theta_8=16-16\mu^2+16\mu^3-6\mu^4-4\mu^5+9\mu^6
\quad\bmod\mu^7.
$$

The coefficient of $\mu^6$ in $[S^+]$ would be $9/2$. This excludes 24 outcomes even when just one effect has rank one.

## 4. Scope

The bound in Theorem A concerns even dimensions. It leaves open whether 25 rank-one outcomes suffice at $d=8$. Theorem 1 supplies an independent certificate for 26 outcomes and makes no claim of minimality.

## 5. Verification

Run the following command beside [certificates.json](certificates.json) using Python 3.8 or later.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The [verifier](verify_all.py) uses exact integers and rational arithmetic for the mathematical checks. The [reference output](verification_output.txt) includes the exit status. A successful run returns 0. The script checks Section 2 and evaluates (3)–(4) for even dimensions 4 through 64. The general lower bound rests on the proof in Section 3.

Negative controls include all 26 single-vector deletions, all 13 pair deletions, a duplicate vector, a sign error, $X=0$, rounding to eight bits, a real frame with an invisible rank-two matrix, a random frame, all single deletions in dimension six and a tampered matrix. Rejecting a particular certificate alone does not disprove phase retrieval. In particular the single-vector deletions do not settle the 25-outcome question.

SHA-256 of `certificates.json` is `d86dc8f3e23ad5e5645896fc0eddb278bd03784d05687d32f5c6b4e474636ae3`.

## 6. Sources used

- Jihun Kim, *An Explicit 26-Measurement Phase-Retrieving Frame in C8: A Five-Parameter Family and Its Exact Boundary (Proof Candidate, Version 2)*, 20 September 2026, [Zenodo 10.5281/zenodo.22860179](https://doi.org/10.5281/zenodo.22860179), equations (1)–(2), Theorem 1 and Corollary 3. Earlier version, *An Explicit 26-Measurement Phase-Retrieving Frame in C8: Proof Candidate*, 19 September 2026, [Zenodo 10.5281/zenodo.22847200](https://doi.org/10.5281/zenodo.22847200). Both are public proof candidates.
- Minwook Kim, [*Complex phase retrieval with 4d−5 measurements: a complete classification of dimensions*](https://github.com/rkka02/phase-retrieval-4d-5/blob/main/paper/main.pdf), August 2026, [§7.1–7.3](https://github.com/rkka02/phase-retrieval-4d-5/blob/main/paper/main.tex#L1346-L1714), especially Lemma 7.1, Proposition 7.2 and Theorem 7.3. Source of the spinor argument in Section 3 and of the known minimum in dimension six.
- T. Heinosaari, L. Mazzarella and M. M. Wolf, [*Quantum tomography under prior information*](https://arxiv.org/abs/1109.5478), *Commun. Math. Phys.* **318** (2013), Proposition 3 and Theorem 6. Observable and outcome counts.
- Y. Wang and Z. Xu, [*Generalized phase retrieval: measurement number, matrix recovery and beyond*](https://arxiv.org/abs/1605.08034), *Appl. Comput. Harmon. Anal.* **47** (2019), Theorem 5.2. Lower bound of 24 at $d=8$.
- M. Huang and Jihun Kim, [*Phase retrieval in $\mathbb C^4$ requires exactly eleven measurements*](https://arxiv.org/abs/2607.27719), arXiv:2607.27719v3 (2026). The dimension-four comparison in Section 2.3.

## Appendix. The first 13 vectors

Each row gives eight Gaussian-integer coordinates. The other 13 follow from $a_{j+13}=J\overline{a_j}$ in Section 2.3. The verifier uses the integers as printed. A common rescaling by $2^{-34}$ before normalization would give the same POVM.

```text
a_1 = (2471604966+1900479470i, -722600568-2295993150i, -5518041035+3392336730i, -4038030885-3101768224i, 5494084667+5446943223i, 1745802840-6108022619i, -1307130270+1026211033i, 10429693549+0i)

a_2 = (2465245923+1913401212i, -718799141-2292617968i, -5519230156+3408183329i, -4045395753-3103857067i, 5464161812+5447394657i, 1743802469-6111222184i, -1305610188+1022029973i, 10435113983+0i)

a_3 = (2497972896+1874586288i, -732037848-2305910447i, -5497170112+3338504135i, -4023808472-3095379950i, 5553421709+5480625236i, 1767628359-6099060160i, -1317653585+1032087148i, 10411616317+0i)

a_4 = (-5390009309+303222067i, 1345572293-6663837996i, -284872147-5555193106i, -2122998576+3943561795i, -5652906665-2382581712i, 3495853686-348568256i, 10287829155+0i, 3255139670+1541567126i)

a_5 = (-5647400832+2385365222i, 3488293891+352161990i, 10282671537+0i, 3260050060-1537487937i, 5389832942+310886724i, -1348431673-6663052028i, 285807565-5571550868i, 2125852685+3942444074i)

a_6 = (-5393064309+312348236i, 1351925449-6662039740i, -279682745-5577507726i, -2126437468+3940465655i, -5643023958-2386790854i, 3486580223-355429266i, 10280232453+0i, 3262808695+1538422249i)

a_7 = (4601221451-1409138402i, -915185098+5735573332i, -417954410-924315442i, 10751047032+0i, -748215273+2043724649i, 489829183-1396074442i, 7114631657+6177972188i, 3963823962-3196835230i)

a_8 = (3038396836-1963647788i, -936627455+5844242112i, -521051714-689893391i, 10788044609+0i, -574892234+2678340018i, 106568575-1105921083i, 6895627131+6709093474i, 4365099931-3089371340i)

a_9 = (3635592001-3538429807i, -2272203309+67627759i, -604466808+1486580896i, -3533202916+2309361029i, 12024787193+0i, -2768167558-4565005804i, -897842226+2211500992i, 3477470846-7277584596i)

a_10 = (11863082035+0i, -3781828611+3661378701i, -886032890-2113742723i, 1398036671+7859398087i, -3747572580-3964975247i, 1970662717+737592012i, -776658598+1002087365i, 3028739177+3571573830i)

a_11 = (3714514894-4999651174i, -854023583+897753251i, 1459661638-1086436975i, -1201340093+3862486469i, 13346872780+0i, -3592701777-1121084705i, -1326223842+2100650206i, -293184165-6048518016i)

a_12 = (2006537398-274453870i, 851216793+5700057885i, -85246915-26049719i, 6414234479-7545621074i, 2583201875+778305199i, 354887266+648591134i, 11264428720+0i, 705923703-4953122453i)

a_13 = (5008164658+2538687679i, -2077179607+5913554758i, 1176300198+465043126i, 5184681501-5947426105i, 2068930693-1590004080i, 3144521631+1376501917i, 10898711945+0i, 497468925-4781521369i)
```
