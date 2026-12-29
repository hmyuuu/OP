# Six generalized Bell states in dimension 13 defeat one-way LOCC

**Full Solution to Proposal #13754**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Theorem

In the conventions of the proposal, the six labels

$$
S=\{(0,0),(1,0),(0,1),(1,3),(4,11),(8,2)\}
$$

give a one-way indistinguishable set. Every set of at most five labels is distinguishable. Consequently

$$
\boxed{f_{\mathrm{GBS}}(13)=6}.
$$

This concerns perfect discrimination of one copy in the prescribed cyclic Weyl basis, with arbitrary local instruments and local ancillas, one-way classical communication and no additional shared entanglement.

The upper bound is a computer-assisted proof. Its certificate consists of nine tables of signed integers embedded as `DATA` in `verify_all.py`. The main idea is to multiply the zero overlaps by cubic monomials in the amplitudes and cubic monomials in their conjugates. After summing over translations, the resulting equations give a quadratic form in fourth-degree monomials. We exhibit a combination for which this form is **positive definite**. The certificate verifies by integer and rational arithmetic alone.

## 1. The operational criterion and the lower bound

Let $F=\mathbb F_{13}$, $\omega=\exp(2\pi i/13)$, $X|j\rangle=|j+1\rangle$, $Z|j\rangle=\omega^j|j\rangle$, and $W_{a,b}=X^a Z^b$. All index arithmetic, including fractions in indices or exponents of $\omega$, is in $F$. Write $\Delta(T)=(T-T)\setminus\{0\}$.

For a known label set $T$, one-way discrimination from Alice to Bob is equivalent to the existence of a unit vector $u$ with

$$
H_{a,b}(u)=\sum_{j\in F} u_j\overline{u_{j+a}}\,\omega^{bj}=0
\qquad ((a,b)\in\Delta(T)). \tag{1}
$$

Here is the argument for completeness. The Bell state with label $s$ is $(I\otimes W_s)13^{-1/2}\sum_j |j,j\rangle$. For any effect $A$ of Alice's measurement, Bob receives the unnormalized state $W_s A^T W_s^\dagger/13$, independently of the implementation of the instrument. Its trace is the same for every $s$. If Bob can answer perfectly, his effect for each label must fix its conditional range and annihilate all the other ranges. Thus the ranges are mutually orthogonal. For continuous outcomes use the effect density with respect to the trace measure of the POVM. The conditional errors are nonnegative with zero integral for each of finitely many labels, so the same argument applies almost everywhere. Choosing a unit vector $u$ in the range of a nonzero $A^T$ gives orthonormal $W_s u$. This yields (1) since $W_s^\dagger W_t$ equals $W_{t-s}$ up to phase.

Conversely, let $u_r=W_r u$ for $r\in F^2$. Conjugation by $W_r$ preserves each Weyl operator up to phase, so for each $r$ the vectors $W_s u_r$ are orthonormal. Summing first over modulations and then over shifts gives $\sum_r |u_r\rangle\langle u_r|=13I$. Alice can use the effects $|\overline{u_r}\rangle\langle\overline{u_r}|/13$. Bob measures in a basis extending the orthonormal set for the reported $r$. The same feasibility test holds in the other direction since transposition takes the labels to $(-a,b)$ up to phases, complex conjugation of the probe transports $(a,b)$ to $(a,-b)$, and the difference set is closed under negation.

Each unordered pair of distinct labels accounts for one direction in $F^2$. At most five labels give at most ten directions, fewer than the fourteen available. For a missing vertical direction take $u=|0\rangle$. For a missing direction $b=ma$, take $u_j=13^{-1/2}\omega^{mj^2/2}$. The exponent in (1) becomes $(b-ma)j-ma^2/2$, and the geometric sum vanishes. This proves the lower bound.

## 2. Six labels with paired frequencies

The shear $(a,b)\mapsto(a,b-a)$ takes $S$ to

$$
T=\{(0,0),(1,12),(0,1),(1,2),(4,7),(8,7)\}.
$$

If $u$ is a probe for $S$, then $v_j=\omega^{-j^2/2}u_j$ is a probe for $T$, since $H_{a,b-a}(v)=\omega^{a^2/2}H_{a,b}(u)$. We prove that (1) for $T$ forces $u=0$, now using $u$ for an arbitrary solution of the homogeneous equations.

Direct subtraction gives all of $\Delta(T)$ by allowing independent signs on the two coordinates in the ordered list $\mathcal L$ below.

$$
(0,1),\ (0,3),\ (1,1),\ (1,2),\ (3,5),\ (4,0),\ (4,6),\ (5,6),\ (6,5).
$$

Write $C(k)=(\omega^k+\omega^{-k})/2$ and let $\ell_b=2$ for $b\ne0$, $\ell_0=0$. For every $(a,b)\in\mathcal L$ and $h\in F$ we have

$$
\sum_{t\in F} C(bt+\ell_b)\,
  u_{h+t-a/2}\overline{u_{h+t+a/2}}=0. \tag{2}
$$

In fact, put $j=h+t-a/2$. The left side is half the sum of $\omega^{b(a/2-h)+\ell_b} H_{a,b}$ and $\omega^{-b(a/2-h)-\ell_b} H_{a,-b}$. Both vanish. This use of both frequencies is important because the products of amplitudes can be complex.

## 3. A common matrix for all translations

Let $\mathcal I_d$ consist of sorted $d$-tuples from $0,\ldots,12$ with repetition allowed and sum zero modulo 13, in lexicographic order. For a tuple $A$, use $A+c$ for termwise translation, $-A$ for termwise negation and $\sqcup$ for multiset union, sorting results as necessary. Write $u_A=\prod_{j\in A}u_j$ with multiplicities. We have $|\mathcal I_3|=35$ and $|\mathcal I_4|=140$. Indeed, exactly one of the thirteen translations of a multiset has sum zero, since $3,4$ are invertible in $F$.

For $g\in F$ define a complex column indexed by $\mathcal I_4$ by

$$
z_g[P]=u_{P+g}.
$$

Fix $A,B\in\mathcal I_3$ and $(a,b)\in\mathcal L$. Multiply (2) by
$u_{A+h+a/6}\overline{u_{-B+h-a/6}}$ and sum over $h$. Define

$$
\begin{aligned}
P_t(A)&=\big((A+a/6)\sqcup\{t-a/2\}\big)-t/4,\\
Q_t(B)&=\big((-B-a/6)\sqcup\{t+a/2\}\big)-t/4 .
\end{aligned}
$$

Before the final subtraction, the index sum on each side equals $t$. Hence both resulting tuples belong to $\mathcal I_4$. At fixed $t$ change the summation variable to $g=h+t/4$. We obtain

$$
\sum_{g,t\in F} C(bt+\ell_b)\,
       z_g[P_t(A)]\,\overline{z_g[Q_t(B)]}=0. \tag{3}
$$

Let $w_{a,b}(A,B)$ be the integers of the certificate. Read the nine $35\times35$ tables in the order of $\mathcal L$, with rows $A$ and columns $B$ in the order of $\mathcal I_3$. Start a real $140\times140$ matrix $M$ at zero. For every $(a,b),A,B,t$ perform the addition

$$
 M_{Q_t(B),P_t(A)}\ \mathrel{+}=\ w_{a,b}(A,B)\,C(bt+\ell_b). \tag{4}
$$

Then $\sum_g z_g^\dagger M z_g=0$ by (3). Complex conjugating gives the equation for $M^T$. Let $J$ be the permutation $(Jz)[P]=z[-P]$. Replacing $u_j$ by $u_{-j}$ preserves (1), since it takes $H_{a,b}$ to $H_{-a,-b}$. It replaces $z_g$ by $Jz_{-g}$. Adding the four equations proves

$$
 \sum_g z_g^\dagger G z_g=0,\qquad
 G=M+M^T+JMJ+JM^TJ. \tag{5}
$$

If $G$ is positive definite, (5) implies $z_g=0$ for every $g$. The coordinate $(0,0,0,0)$ then gives $u_g^4=0$ for every $g$. This is the required contradiction to normalization.

## 4. The exact positivity certificate

### 4.1. Enclosing the seven cosines

Take $D=10^8$ and use the following integers in order for $k=0,\ldots,6$.

$$
(q_0,\ldots,q_6)=(100000000,88545603,56806475,12053668,
-35460489,-74851075,-97094182).
$$

Extend by $q_{-k}=q_k$. We verify $|DC(k)-q_k|\le1$.

Let $R_0(X)=2$, $R_1(X)=X$, $R_{k+1}(X)=XR_k(X)-R_{k-1}(X)$. At $X=z+z^{-1}$ these polynomials equal $z^k+z^{-k}$. Hence the six distinct numbers $2\cos(2\pi j/13)$ for $1\le j\le6$ are all the roots of

$$
1+\sum_{k=1}^6 R_k(X)
=X^6+X^5-5X^4-4X^3+6X^2+3X-1.
$$

Only the $j=1$ root exceeds $\sqrt2$, since $2\pi/13<\pi/4<4\pi/13$. The verifier checks opposite endpoint signs on
$[177091205130641,177091205130642]/10^{14}$ and checks that this interval lies above $\sqrt2$. Rational interval evaluation of the recurrence encloses $DR_k/2$ inside $[q_k-1,q_k+1]$ for each $k$.

### 4.2. An integer matrix with a safety margin

Construct $\widehat G$ by (4)–(5) with $q_k$ in place of $C(k)$. Each table entry is used for thirteen values of $t$ and has four contributions after symmetrization, counting coincidences. Each contribution to the error has absolute value at most the absolute weight. Thus, for every complex column $x$,

$$
\left|x^\dagger(\widehat G-DG)x\right|
\le E\|x\|_2^2,\qquad
E=4\cdot13\sum_{(a,b),A,B}|w_{a,b}(A,B)|=22\,208\,940.
$$

Indeed each scalar product term uses $|\overline{x_i}x_j|\le\|x\|_2^2$. It suffices to prove positive definiteness of the **integer** matrix $B_*=\widehat G-EI$.

### 4.3. Exact computation

The standalone verifier builds $B_*$ and checks all 140 leading principal minors are positive. It uses symmetric fraction-free elimination. Starting with previous pivot $p=1$, at index $k$ let $d$ be the current diagonal entry. Require $d>0$, replace each trailing upper-triangular entry by

$$
 A_{ij}\ \leftarrow\ (d A_{ij}-A_{ki}A_{kj})/p
 \qquad (k<i\le j),
$$

and set $p=d$. Every division is checked for zero remainder. To see why this works, before each step the stored trailing matrix is $p$ times the ordinary Schur complement of the eliminated leading block. The update preserves that statement, and the determinant formula for a block matrix gives $d$ as the next leading determinant. Equivalently, the ordinary elimination pivots are $d/p>0$, so successive completion of squares proves positive definiteness. As a reproducibility check, the final determinant has bit length 4640 and residue $64187180$ modulo $1000000007$.

It follows that $D x^\dagger G x\ge x^\dagger B_*x>0$ for every $x\ne0$. This completes (5) and the proof of the theorem.

## 5. Reproduction and independent checks

Run `python3 verify_all.py` with Python 3.8 or later. The certificate is part of the source, with one row per line and blank lines between tables. The verification uses the standard library, with no optimization solver or external data. The weights were found numerically by projecting onto the real span of symmetrized equation matrices and adjusting the eigenvalues toward positivity, then converting the multipliers to integers. Only the displayed integer certificate enters the proof.

The verifier additionally reconstructs the coefficients of (5) directly from (1). It selects the terms whose two fourth-degree monomials have index sum zero. In the original $j$ coordinate of (1) this fixes $j=-3(h+a/6)$, and the cosine index is $bj+\ell_b+b(a/2-h)$. This independently gives the $g=0$ block, common to every translation. The two constructions agree for each formal cosine coefficient. To compare them simultaneously the routine substitutes $(10^8)^k$ for the seven symbols. Each coefficient has absolute value at most $E$, so equality of packed integers forces equality of all coefficients by reducing successively modulo $10^8>2E$.

The witness is at zero-based index 6 of the proposal's 60 representatives. The index check is ancillary. For six labels covering all fourteen directions, the fifteen unordered pairs allow no collinear triple. Fixing an ordered triple at $(0,0),(1,0),(0,1)$ by an unrestricted affine map leaves 840 all-direction tails by enumeration. Scaling the second coordinate by each of $1,\ldots,6$ restores all possible absolute signed areas. For an ordered triple $p,q,r$ with $d=\det(q-p,r-p)$, put $h=\min(d,13-d)$ using the positive residue of $d$. The affine map sending that triple to $(0,0),(1,0),(0,h)$ has determinant $h/d=\pm1$. Its normalized outputs are unchanged by affine transformations of determinant $\pm1$, and equal outputs imply equivalence by composing the maps. Grouping by these outputs and sorting the least tuples reproduces the list. No assumption about feasibility under general affine maps is used.

Five controls require rejections for a changed label, a false cosine enclosure, negated weights, an omitted table and a singular test matrix. The first two check the hypotheses. The last three execute the positivity test. The supplied proposal checker's `--check` mode for $f=6$ takes a rational polynomial identity in a prescribed set of real variables. This proof uses a positive-definite matrix at the specified cyclotomic embedding, with a certified integer lower bound. The corresponding checker is `verify_all.py`.

## References

- Proposal #13754, “Can six generalized Bell states in dimension 13 defeat every one-way LOCC protocol?”, and its supplied supporting materials. These specify the question, conventions and representative ordering.
- H. Fan, [Distinguishability and Indistinguishability by Local Operations and Classical Communication](https://doi.org/10.1103/PhysRevLett.92.177905), Phys. Rev. Lett. **92**, 177905 (2004), [manuscript](https://arxiv.org/abs/quant-ph/0311026). Prime-dimensional counting bound.
- J.-T. Yuan, C.-H. Wang, Y.-H. Yang and S.-J. Geng, [Constructions of one-way LOCC indistinguishable sets of generalized Bell states](https://doi.org/10.1007/s11128-019-2257-y), Quantum Inf. Process. **18**, 145 (2019), [manuscript, Lemma 1](https://arxiv.org/pdf/1805.09211). Probe criterion.
