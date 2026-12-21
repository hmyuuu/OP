# PC-90520 · Independent review of solution #4506

**Verdict — Confirmed correct.** The proof establishes the weighted classification, the extra full-line exclusion and the sharp diagonal bound under its stated hypotheses. I find no mathematical gap. The affirmative answer about the outer code and length was already given by Qian and Yu in [#4492](https://github.com/OpenRSI-Foundation/physics-commons/issues/4492). Credit [Denis Titov’s #4506](https://github.com/OpenRSI-Foundation/physics-commons/issues/4506) for the further classification. The priority comparison below is limited to the sources examined.

Reviewed 21 December 2026 UTC. The target is [commit 98ed7f7f337ad17d7d3b81b13d191b47ea1c75d2](https://github.com/DTitovAI/physics-commons-research/tree/98ed7f7f337ad17d7d3b81b13d191b47ea1c75d2/pc-90520-logical-tensor). All line numbers below refer to this commit, including blank lines. The issue body agrees with the local target on the statement, pin and scope.

## Result and scope

Take $q$ a prime power, $t\ge3$, nonzero physical weights, $K=K_\tau\ge1$, $r=d_Z-1\ge2$ and $N=(t-1)K+tr-(t-2)$. Use the original $W_0$ in measuring $d_Z$. The relevant diagonalization uses one common $\mathbb F_q$ basis in all slots.

| Question at equality | Conclusion | Reason |
|---|---|---|
| Which outer codes occur? | Projective generalized Reed–Solomon (GRS), $k=K+r$ | Rigidity in #4492 |
| Which inner codes and weights occur? | Precisely equation (1), with $W_0=R$ | Duality and homogeneous interpolation |
| When does a triple exist? | $N\le q+1$ except $K=1,\ N=q+1$ | An admissible homogeneous $g$ of degree $K$ must avoid the physical points |
| When is a fixed triple diagonalizable? | $g$ has $K$ distinct rational projective zeros | Its centroid is a split product of $K$ copies of the base field exactly then |
| When does some diagonal triple exist? | $N+K\le q+1$ | Choose disjoint physical and logical points |
| Which indecomposable dimensions occur for that triple? | One dimension $e\deg h$ per primary factor $h^e$ | Primitive centroid idempotents |

The bound on $N+K$ is existential. It does not force every admissible $g$ at those parameters to split. All these conclusions concern the multilinear condition. They do not assume one particular physical realization, equality of the diagonal coefficients, or a classification of tensor orbits.

## Line-by-line proof checks

I checked the [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/98ed7f7f337ad17d7d3b81b13d191b47ea1c75d2/pc-90520-logical-tensor/proof.md) as follows. Write $m=t-1$, $`Y=H^{*m}`$ and $`S_j=\mathbb F_q[X,Z]_j`$, with $Z$ denoting the proof’s $Y_0$. All products on code coordinates are componentwise.

### Lines 1–32 · Statement and quantifiers

- **7–14.** By multilinearity and symmetry, $(G_t)$ means $`W_0\subseteq R=\{x\in H:w x\in Y^\perp\}`$. Thus $H/R$ carries a form of zero radical. The paper uses $K$ for $\dim H-\dim W_0$ and $K_\tau$ for $\dim H-\dim R$. The submission explicitly uses the latter as $K$. Line 41 proves their equality here. The length in line 13 is exactly the equality rearrangement of Prakash’s Theorem 3.4.
- **16–24.** With $k=K+r$, $k\ge3$ and $m\ge2$, one has $N=m(k-1)+1+r$, $`N-k=(m-1)(k-1)+r>0`$, and $K+r-1=k-1$. Each inner polynomial therefore has the outer degree, and all denominators are nonzero. A relation generator is specified only up to a nonzero scalar. The statement allows redundant parametrizations.
- **26–32.** The two existence claims and the fixed-triple claim have different quantifiers. For $t=3$, $N=2K+3r-1$, so $N+K=3K+3r-1$ at equality. If $`N+K>q+1`$ and the tensor is diagonal, equality is impossible. Integrality in $2K+3r\le N+1$ then gives $2K+3r\le N$. This argument uses $K_\tau\ge1$ throughout. The scope caveat about phase gates is appropriate.

### Lines 34–43 · Outer rigidity and preservation of the distance

**36–41, equality in the block argument.** A zero coordinate of $H$ can be deleted preserving $K$ and $(G_t)$. A distinguishing dual word of the shorter pair extends by zero, so the distance cannot drop. Equality precludes the shorter length by the same bound. Then $Y$ has full support, using powers of individual words. In the multiplier partition of $Y$, write $n_i$ for block size, $H_i$ for the restricted outer code, $R_i$ for the radical of its restricted form, $`\rho_i=\dim R_i`$, and $`b_i=\dim H_i-\rho_i`$. Because $Y$ is a direct sum on the blocks, membership in $R$ is equivalent to membership of every restriction in its $R_i$. This gives an injection of $H/R$ into $`\bigoplus_i H_i/R_i`$ even if $H$ itself does not split.

On an active block ($`b_i>0`$), a dual witness separating $R_i$ from $H_i$ extends by zero to distinguish $W_0$ from $H$, so $\rho_i\ge r$. Growth in that block and $`w_i R_i\subseteq Y_i^\perp`$ give $`n_i\ge m b_i+t\rho_i-(t-2)`$, with $w_i$ here denoting the restricted weight vector. If there are $a$ active blocks, the length surplus over equality is at least

```math
\sum_{\rm inactive}n_i
 +m\left(\sum_{\rm active} b_i-K\right)
 +t\sum_{\rm active}(\rho_i-r)
 +(a-1)\big[tr-(t-2)\big].
```

Each term is nonnegative, $a\ge1$, and the bracket is $`t(r-1)+2>0`$. Hence there is a single block covering all coordinates. Now $\rho=\dim R$ satisfies

```math
r\le \rho\le N-\dim Y\le N-m(K+\rho-1)-1=r-m(\rho-r).
```

This forces $\rho=r$, $\dim H=k$, $\dim Y=N-r$, and $wR=Y^\perp$ by equality of dimensions.

**41, original stabilizer.** For $C\subsetneq H$, project a chosen word outside $C$ to the pivot positions of a generator of $C$. Its unique extension in $C$ disagrees somewhere else. Subtract the pivot formula for that coordinate to obtain a dual witness supported on at most $\dim C+1$ positions. Taking $C=W_0$ gives $r\le\dim W_0\le\dim R=r$. No change of stabilizer, or assumption about invariance of the original relative distance, is required.

**43, restriction and support.** For $B$ with $`\dim R|_B=b<r`$, each nonpivot column gives one fundamental dependency of weight at most $b+1\le r$. Its zero extension belongs to $R^\perp\subseteq W_0^\perp$ and must lie in $H^\perp$ by $d_Z=r+1$. These dependencies generate all relations on $B$, giving $`H|_B=R|_B`$. For $h\in H$ supported on $B$, replace a different tensor argument by a radical word agreeing there. This leaves the value unchanged and makes it zero. Hence $h\in R$. A nonzero such $h$ lowers the rank of $R$ on the complement, so the restrictions there also agree. Subtracting a radical extension on the complement then puts every word of $H$ in $R$, contradicting $`K>0`$. Thus restriction of $H$ to the complement is injective.

**43, minimum support.** For $0\ne u\in R$ of minimum weight let $S=\mathrm{supp}u$. Its complement has rank below $r$ in $R$, so $\dim H|_S=k$. The subcode of $R$ supported on $S$ has dimension one. A second independent word would allow cancellation at a position of $S$ without canceling the entire word. Since $Y^\perp=wR$, extension by zero proves $`(Y|_S)^\perp=\langle(wu)|_S\rangle`$. Any multiplier preserving $Y|_S$ preserves this dual line by self-adjointness of coordinate multiplication. Full support of $wu$ on $S$ makes the multiplier scalar. Apply Prakash’s Lemma 3.3 to $H|_S$ to obtain

```math
|S|-1=\dim (H|_S)^{*m}\ge m(k-1)+1.
```

Thus $d(R)\ge m(k-1)+2=N-r+1$, precisely Singleton’s upper bound. Scaling and duality give $Y$ MDS with distance $r+1$.

**43, product classification.** Any multiplier of $`H^{*j}`$ for $`1\le j<m`$ preserves $Y$ by multiplying the remaining factors. Each increase to the next power is at least $k-1$ by the product dimension inequality. The sum of the increases is $(m-1)(k-1)$, so each is exact. For $`D=H^{*(m-1)}`$ we have $\dim D=(m-1)(k-1)+1\ge k\ge3$. In particular

```math
N-k-\dim D+2=r+1=d(H*D)>2.
```

This is precisely a Product-MDS **pair**. Mirandola–Zémor Proposition 5.4 applies directly and gives distinct points in $\mathbb P^1(\mathbb F_q)$ and nonzero multipliers. For $m=2$ the second code is $H$ itself. This route does not assume the MDS property of $H$ or invoke any conjectural MDS length bound.

### Lines 45–54 · Inner code, weights and converse

- **47–51, interpolation.** On any $j+1$ of the points, to isolate one point take the product of $j$ linear forms vanishing at the others and rescale. This also works at infinity. In degree $N-2$, every $N-1$ columns are independent. The relation space has dimension one and no nonzero relation has a zero component. Every exponent between $0$ and $m(k-1)$ is a sum of $m$ exponents between $0$ and $k-1$, so monomial products span the entire required homogeneous degree in every characteristic. This uses the span of products with separate inputs.
- **47–51, duality.** Let $D=m(k-1)=N-r-1$. The product space $`Y=v^m\,\mathrm{ev}(S_D)`$ has dimension $D+1=N-r$. Since $D+r-1=N-2$, the vectors $(\ell/v^m)\mathrm{ev}(S_{r-1})$ annihilate it and have dimension $r$. Dividing this dual space by $w$ gives (1)’s precursor for $R$. Dividing once more by $v$ to test inclusion in the outer evaluation space gives the exponent $m+1=t$ in $\eta$.
- **52, necessity.** By inclusion, the values of $\eta X^{r-1-j}Z^j$ lift to $f_j$ of degree $k-1$. For $`0\le j<r-1`$, $`Z f_j-X f_{j+1}`$ has degree $`k<N`$ and vanishes at all $N$ points, hence is zero. Thus $`X^j f_j=Z^j f_0`$. Taking $j=r-1$ and using coprimality gives $X^{r-1}\mid f_0$. Its quotient $g$ has degree $k-r=K$, and cancellation gives all $f_j=X^{r-1-j}Z^j g$. At $X=0$ use $j=r-1$, and elsewhere use $j=0$. Hence $`g(P_i)=\eta_i`$ at every point, so $g$ avoids all physical points and $`w_i=\ell_i/(v_i^t g(P_i))`$.
- **54, sufficiency.** Multiplying the displayed $W_0$ by $w$ yields $(\ell/v^m)\mathrm{ev}(S_{r-1})=Y^\perp$. Since $W_0\subseteq H$ and multiplication by $w$ is invertible, $R=W_0$ and $(G_t)$ holds. The two codes are scaled evaluations of dimensions $k$ and $r$, hence MDS. Their dual distances are $k+1$ and $r+1$. A minimum word of $W_0^\perp$ has weight strictly less than $d(H^\perp)$, so the distinguishing distance is exactly $r+1$. Thus $K_\tau=k-r=K$ and the asserted equality follows.
- **28 and 54, existence.** Rigidity requires $N\le q+1$. For $N\le q$, a power of a linear form vanishing at an unused point works. A nonzero linear form has exactly one rational projective zero, making $K=1$ impossible at $N=q+1$. For $K\ge2$ a generator of $\mathbb F_{q^K}^{\times}$ cannot belong to any proper intermediate field by its order. Its monic minimal polynomial has degree $K$ and no base-field root. Homogenization has value $1$ at $(0,1)$, so it works on the full line.

### Lines 56–72 · Logical algebra and block criterion

**58–62, coordinates and quotient.** A linear change carrying a physical representative to the line through $(0,1)$ and inverse substitution on forms preserve evaluations. If representatives are additionally rescaled by $c_i\ne0$, replace $v_i$ by $`c_i^{-(k-1)}v_i`$ and $\ell_i$ by $`c_i^{-(N-2)}\ell_i`$. Equation (1) still gives the original $w_i$ because $t(k-1)-K=N-2$. In the new coordinates $g(0,1)\ne0$, so $G(z)=g(1,z)$ has degree $K$. Each $h\in H$ has a unique lift $f$ after removing $v$, since $`k-1<N`$. Send $h$ to $f(1,z)\bmod G$. Polynomials of degree $`<K`$ give surjectivity and the kernel consists exactly of the multiples by $G$ of degree at most $k-1$, with quotient degree at most $r-1$. The quotient vector space thereby gains the algebra model $A=\mathbb F_q[z]/G$.

**64–66, factorization.** On homogeneous forms of degree $d=t(k-1)$ consider $`\Phi(F)=\sum_i w_i v_i^t F(P_i)`$. For $F=gB$, $\deg B=d-K=N-2$ and $`\Phi(F)=\sum_i\ell_i B(P_i)=0`$. Because $G$ has full degree, every kernel element of the degree- $d$ reduction map has just this form after homogenization. Surjectivity gives $\Phi=L\circ\mathrm{red}$, hence $`\bar T(a_1,\ldots,a_t)=L(\prod_j a_j)`$. No injectivity of evaluations in degree $d$ is needed. If $L(ab)=0$ for all $b$, choosing $b$ to be any product of $t-1$ arguments puts $a$ in the zero radical of $\bar T$. This proves nondegeneracy of the pairing even for a nonreduced algebra.

**68, centroid.** Multiplication by any element of $A$ moves freely across slots. Conversely move a centroid map $M$ between the first two inputs of $(a,1,b,1,\ldots,1)$. For all $b$ one gets $L(((Ma)-a(M1))b)=0$, giving $Ma=a(M1)$. The regular representation is faithful by evaluation at $1$ and respects composition. This identifies the centroid as an algebra. The third slot is essential.

**70, diagonal basis.** In such a basis with diagonal entries $\lambda_i\ne0$, on $`(e_i,e_j,e_j,\ldots)`$ with $i\ne j$, moving $M$ gives $`\lambda_j M_{ji}=0`$ because slots one and three on the other side are different. All diagonal operators work, giving the algebra $\mathbb F_q^K$. Conversely its coordinate idempotents are a basis with vanishing mixed products. A zero pure coefficient would give a radical vector. This needs no division by $t!$, polarization or extraction of $t$-th roots.

**70, primary factors and uniqueness of dimensions.** The Chinese remainder theorem gives $`\prod_h\mathbb F_q[z]/(h^{e_h})`$ for the distinct monic irreducibles. In each local factor, an idempotent or its complement is a unit, forcing that idempotent to be $1$ or $0$. A repeated factor yields a nonzero nilpotent in that component. A higher-degree residue field cannot be a residue field of $\mathbb F_q^K$. Thus complete splitting is equivalent to distinct linear factors. Primitive idempotents select entire primary factors of dimensions $e_h\deg h$. Different components have zero mixed products. Conversely a projection onto any summand of an orthogonal direct sum moves between slots by expanding into pure and mixed terms. These projections are centroid idempotents, so every such decomposition groups the primary factors. This proves indecomposability and the claimed multiset of sizes.

**72, sharpness.** Any diagonal triple therefore uses $N$ physical positions and $K$ disjoint rational zeros. If enough rational points exist, multiplying the $K$ corresponding linear forms supplies $g$, and line 54 applies. This proves both directions, including $N+K=q+1$.

### Lines 74–76 · Numbers and boundary cases

- At $t=3,r=2,K=2$, $N=4+6-1=9$. Over $\mathbb F_{11}$ there are **three** unused points with the indicated nodes. Two suffice for the split choice. Over $\mathbb F_8$ there are none, yet an irreducible quadratic works. In the latter case $`N+K=11>9`$.
- At $t=3,r=2,K=1$ the length is $7$. Existence requires $q\ge7$ after the linear exception, and $7$ is a prime power. At $r=3,K=1$ the length is $10$, exactly the excluded $q+1$ for $q=9$.
- The $r\ge2$ threshold enters at product distance $`r+1>2`$. The independent binary distance-two control gives $2\cdot3+3\cdot1=9=8+1$ but $`d(H)=4<5`$, as required for a counterexample outside scope.

## Sources opened and prior art

### Sources cited by the submission

| Direct source | What I checked |
|---|---|
| [Problem link](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90520), [resolved static PC-90520 page](https://openrsi.foundation/openrsi-physics/commons/p/PC-090520/), [proposal #3902](https://github.com/OpenRSI-Foundation/physics-commons/issues/3902) and [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/3902#issuecomment-7906748651) | The original hash link uses a JavaScript router. I followed its six-digit mapping and read the problem itself. It specifies the $W_0$ dual difference, nonzero weights, $K_\tau\ge1$ and $d_Z\ge3$. Both original questions are about the outer code and the resulting length bound. The site lists expert review. The trace statement agrees with the proposal’s statement up to punctuation. |
| [#4492](https://github.com/OpenRSI-Foundation/physics-commons/issues/4492) and [Qian–Yu, original pinned proof at ae21cba](https://github.com/QingyunQian/OpenProblemHunter/blob/ae21cbaf082a3521ca39ffed05a69d0b83327b71/problems/PC-090520-transversal-rigidity/README.md) | I read the restriction lemma, cubic isotropic argument and higher-degree minimum-support proof. The latter is the argument used in line 43. The original includes the positive-rank assumption, retains $W_0$ for distance and covers every $t\ge3$. The credit in [the submission’s scope note, lines 3–5](https://github.com/DTitovAI/physics-commons-research/blob/98ed7f7f337ad17d7d3b81b13d191b47ea1c75d2/pc-90520-logical-tensor/review.md#L3-L5) is accurate. |
| [Shiroman Prakash, arXiv:2612.00424v1](https://arxiv.org/abs/2612.00424v1), [full paper](https://arxiv.org/pdf/2612.00424) | Definition 2.1 and §2, pp. 5–7, give the weighted condition, ranks and distinctions between physical gates. Lemmas 3.1–3.3 and Theorem 3.4, pp. 8–9, give the pivot bound, multiplier growth, block sum and exact equality implications. Theorem 3.4 needs $`K_\tau\ge1,d_Z\ge2`$, both satisfied. Propositions 4.1–4.2, pp. 10–11, give affine and punctured examples. Theorem 5.1, pp. 13–14, supplies a more general two-divisor construction. Section 6, pp. 16–17, asks the outer MDS question. |
| [Diego Mirandola and Gilles Zémor, arXiv:1501.06419v2](https://arxiv.org/abs/1501.06419), [full paper](https://arxiv.org/pdf/1501.06419) | Theorem 1.1 and p. 2 define the product bound and PMDS. Page 4 explicitly allows infinity, evaluated by the top coefficient. Lemmas 2.7 and 2.10 and Theorem 3.3 give the multiplier decomposition and product growth. Theorem 4.2 alone assumes MDS factors. Proposition 5.4, p. 15, supplies MDS and common GRS evaluation points under precisely the pair conditions checked above. |

### Overlap and search limits

- **Issue chronology.** #4492 was created on 21 December at 09:20:48 UTC, #4506 at 09:59:14 UTC, a difference of 38 minutes 26 seconds. The initial outer answer and its higher-degree extension are prior. The [later supplement to #4492](https://github.com/QingyunQian/OpenProblemHunter/blob/0d1868b5bba0d13dd178e621a26ecef3fbcda97f/problems/PC-090520-transversal-rigidity/defect.md) credits #4506 and studies positive defect. I used the original pin for priority.
- **Issue search.** I searched the Physics Commons repository for `PC-90520`, `PC-090520`, `"transversal Singleton"`, `"logical tensor" "Reed"` and `"transversal" "Reed-Solomon"`, also checking the three relevant issue threads. The matching problem has the proposal and two solution issues above. Broader hits [#3135](https://github.com/OpenRSI-Foundation/physics-commons/issues/3135) and [#3548](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548) concern distillation yield and addressable gates in LDPC codes.
- **Construction overlap.** Prakash’s Proposition 4.1 at equality corresponds to placing all $K$ zeros at infinity. Its general comment about a nondiagonal form needs the obvious one-dimensional qualification. Proposition 4.2 uses $K$ distinct deleted affine points with $N+K=q$ and unit weights. His Theorem 5.1 already explains much of the construction direction on the projective line, via a divisor difference of degree $K$. The necessity of that form for *every* equality triple and the converse obstruction to diagonalization are the substantive additions. [He, Vaikuntanathan, Wills and Zhang, §3](https://arxiv.org/pdf/2502.01864#page=16) likewise start with separated physical and logical Reed–Solomon points for an addressable construction.
- **Algebra overlap.** The relationship between centers, idempotents and summands is established. See [Huang, Lu, Ye and Zhang, Theorem 1.2 and §2](https://arxiv.org/pdf/2110.07915#page=2), which imposes characteristic zero or greater than the order, and [their diagonalization paper, Theorem 4.3](https://arxiv.org/pdf/2003.08041#page=7) in the complex setting. Here the explicit product-pairing proof works also in characteristics two and three. Identifying this particular quotient algebra and applying splitting to count disjoint points is the relevant step.
- **Literature search.** Web and arXiv searches combined the problem ID, the transversal Singleton bound, equality, MDS/GRS rigidity, punctured Reed–Solomon constructions, diagonal logical forms, and multilinear centers. I also screened [Camps-Moreno et al.](https://arxiv.org/pdf/2601.21514) on fixing a CSS code and computing its diagonal gates, [Gong et al.](https://arxiv.org/pdf/2608.09727#page=47) on binary extension field constructions, and [Ehara and Haruna](https://arxiv.org/pdf/2612.16341) on logical actions and angle bounds. I found no prior statement of the full weighted equivalence or of this sharp necessary and sufficient diagonal test in the material examined. The search cannot establish absolute priority.

## Computational audit

### Provenance and replay

I fetched the eight files at the exact commit read-only. The SHA-256 of [SHA256SUMS](https://github.com/DTitovAI/physics-commons-research/blob/98ed7f7f337ad17d7d3b81b13d191b47ea1c75d2/pc-90520-logical-tensor/SHA256SUMS) was `956b821dd1af90229814f27b7a1a53c36dd06932a5b26edbdbc2b69936ec83f5`. All seven listed digests matched. I also compared each of the eight payloads to its Git blob ID. The [trace](https://github.com/DTitovAI/physics-commons-research/blob/98ed7f7f337ad17d7d3b81b13d191b47ea1c75d2/pc-90520-logical-tensor/trace.jsonl) contains 16 records. The five snapshots and two recorded replays agree with the pinned files. The [development log](https://github.com/DTitovAI/physics-commons-research/blob/98ed7f7f337ad17d7d3b81b13d191b47ea1c75d2/pc-90520-logical-tensor/log.md) describes a selected history. These checks establish consistency, without authenticating omitted work or discovery times.

| Trace cross-check | Bytes | Observed SHA-256 |
|---|---:|---|
| Mirandola–Zémor PDF | 235,555 | `217fc7cb38604fc372ce96acf59101008c2eb7c8558e5e43a246e026fd437566` |
| Prakash PDF | 587,323 | `93c88c7b9e122c36152ac32a61e9b31113aea0d27075ebb45e2809dcd99c8f71` |
| Qian–Yu original README | 6,175 | `98a489f1c23dc8f3e6e7f80f4b9b315aea46346893dfbf14be44f25c7ffd0ea9` |

All three matched the trace. The #3902 body digest also matched. The current #4492 body has changed since the trace. Its live SHA-256 begins `ee5d96c5` versus the recorded `9d7f8e9a`. The live issue includes the later supplement and explicitly refers to #4506. This difference has no effect on the original pinned proof.

I ran the [README](https://github.com/DTitovAI/physics-commons-research/blob/98ed7f7f337ad17d7d3b81b13d191b47ea1c75d2/pc-90520-logical-tensor/README.md) command `python3 -B check.py` in a disposable copy. The recorded repeat uses `-I -B -S` for isolation with assertions enabled. It exited 0, stderr empty, stdout identical to all 265 bytes of [checks.txt](https://github.com/DTitovAI/physics-commons-research/blob/98ed7f7f337ad17d7d3b81b13d191b47ea1c75d2/pc-90520-logical-tensor/checks.txt). See [verification_output.txt](verification_output.txt) for the full run and expected assertion failures.

### Submitted [check.py](https://github.com/DTitovAI/physics-commons-research/blob/98ed7f7f337ad17d7d3b81b13d191b47ea1c75d2/pc-90520-logical-tensor/check.py)

| Lines | Validation |
|---|---|
| 1–27 | The two invoked fields use prime arithmetic and the polynomial basis modulo $z^3+z+1$, a cubic without a binary root. Inversion is only used for nonzero entries. |
| 28–41 | Pivot normalization and elimination below each pivot give row rank. All calls have nonempty row lists. |
| 42–48 | The eight finite Lagrange leading-coefficient weights sum against degree-seven evaluations to the top coefficient. The infinity weight $-1$ cancels it, including in characteristic two. The last entry of a degree- $d$ monomial is $[j=d]$. |
| 49–57 | The two split roots are 8 and 9, the repeated root is 8. The polynomial $z^2+1$ has no root over $\mathbb F_{11}$ since $-1$ is a nonsquare. A root of $z^2+z+1$ over $\mathbb F_8$ would have multiplicative order 3, impossible in a group of order 7. All four have leading coefficient 1, hence avoid physical infinity. |
| 58–61 | $H,W_0,Y$ have ranks $4,2,7$. The contractions vanish on $W_0$ and give a rank-two map on $H$, so $R=W_0$ and $K_\tau=2$. |
| 62–68 | Restriction rank is larger for $H$ than for $W_0$ exactly when some distinguishing dual vector is supported in the subset. The test covers $9+36+84=129$ nonempty subsets through size three, all $\binom94=126$ four-column outer minors, and a complementary quotient basis. |
| 69–85 | The determinant test ranges over every ordered basis. Symmetry leaves precisely the two mixed types $uuv,uvv$, checked individually. Every pure entry of a successful basis is tested. Assertions must remain enabled as specified. |

The ordered basis count is $(q^2-1)(q^2-q)$, giving $120\cdot110=13{,}200$ and $63\cdot56=3{,}528$. In the split case the two primitive lines can be permuted and independently rescaled in $2(11-1)^2=200$ ways. In order, the four success counts are $200,0,0,0$. The test scripts corroborate examples. The universal claims rest on the proof above.

### Independent verifier and failing controls

[verify_review.py](verify_review.py) is a standalone standard-library program. Run `python3 -I -B -S verify_review.py` for the independent checks. Append `--pinned-dir DIR` to authenticate the eight files in an existing copy of the pinned material and replay the checker and its four mutations in automatically removed scratch space. No download, external package or third-party file is required for the default run. The named input directory is only read.

1. It builds small-field tables by base- $p$ polynomial convolution, using $u^2+1$ for $\mathbb F_9$. It obtains the degree- $(N-2)$ relation by a nullspace calculation. Fixing a projective evaluation space $E=\mathrm{ev}(S_{k-1})$, it solves $`\langle\eta,b*u\rangle=0`$ for every generator $b$ of $E^\perp$ and $u$ of $\mathrm{ev}(S_{r-1})$. This finds the *whole* inclusion space without imposing polynomial parameters. The script compares that space with $\mathrm{ev}(S_K)$.
2. It solves $(G_t)$ independently for $w$, checks the one-dimensional solution up to scale against (1), computes the actual radical by contraction and tests the original distance on every subset through size $r+1$. It checks outer MDS by all $k$-column minors. Product moments obey the recurrence given by $g$ and the product pairing has rank $K$.
3. It chooses a quotient complement from the computed radical, constructs the physical tensor there and solves $M^\mathsf{T}S=SM$ for every symmetric two-slot slice $S$. It enumerates the resulting centroid, extracts primitive idempotents and measures their ranks. For cubic $K=2$ it also checks every ordered pair of distinct projective lines directly and restores the $(q-1)^2$ rescalings. This calculation uses no factorization to decide diagonalizability.

| Fixed outer example, $t=3$ | Projective multipliers tested | Admissible | Counts by distinct rational roots $0,1,2$ |
|---|---:|---:|---|
| $q=11,N=9,K=2,r=2$ | 133 | 61 | 55, 3, 3 |
| $q=8,N=9,K=2,r=2$ | 73 | 28 | 28, 0, 0 |
| $q=9,N=9,K=2,r=2$ | 91 | 37 | 36, 1, 0 |
| $q=7,N=7,K=1,r=2$ | 8 | 1 | 0, 1, 0 |
| $q=9,N=10,K=1,r=3$ | 10 | 0 | 0, 0, 0 |

These are exhaustive **for each indicated fixed point set and outer representation**, up to common scalar. For a quadratic with $u=q+1-N$ unused points, the independent expected counts are $q(q-1)/2$ irreducibles (conjugate pairs outside the base field), $u$ double roots and $\binom u2$ split pairs. They sum to the observed admissible counts. Characteristic three is included. The run checks 315 projective classes in these five sweeps, of which 127 are admissible.

Additional cases include infinity as a logical root on an affine physical set, nonconstant coordinate representatives and multipliers, sharp $N+K=q+1$ examples for $(t,K)=(4,2),(3,3)$ over $\mathbb F_{13}$, a degree-five tensor with a double root over $\mathbb F_{17}$, and an irreducible cubic on the full $\mathbb F_{13}$ line. In the last case $z^3-2$ has no root since $2^4\ne1\bmod13$. The quartic tests use $z^2-2$ and $z^2-5$, both irreducible over $\mathbb F_{13}$. Squaring the former gives block sizes $[4]$, multiplying the two gives $[2,2]$. These cases supplement the original four examples.

**All 11 mutations were rejected at the intended checks.** In scratch, the submitted checker failed on the reversed infinity sign (line 47), an inserted zero weight (line 61 after insertion), a duplicated split root (54), and a count off by one (80). Independent controls changed a nonzero infinity weight, paired the wrong inner code with fixed weights, dropped a stabilizer, put a zero on a physical point, demanded splitting for a double root and for an irreducible factor, and decreased the exponent of $v$ in the weight denominator. The harness requires each specific failure. The tracebacks in the output are the expected failures of the altered copies.

## Editorial notes and disposition

No proof repair is needed. Three optional clarifications would make the submission easier to read.

- **Line 7.** Cite Prakash Definition 2.1 for $(G_t)$ and Theorem 3.4 for the inequality.
- **Line 43.** Say “each fundamental dependency from one nonpivot column.” Arbitrary linear combinations can have larger support. The proof uses only the generators. Adding $`\dim H^{*(m-1)}=(m-1)(k-1)+1`$ would make the product-bound substitution immediate.
- **Issue summary and lines 30, 70.** The factors select primary summands and determine their dimensions. The functional $L$ still supplies the values on each block. Line 30 states the precise claim. No uniqueness of a weighted presentation or full classification of gate equivalences follows.

The earlier outer theorem is properly attributed. The new necessity, sufficiency, exceptional parameter and diagonal statements all follow. No public comments or submissions were made.

VERDICT: Confirmed correct
