# Two dominant eigenvalues and the entropy of integral sign matrices

**PC-14433 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statements

Let $\mathcal S_n$ be the set of labelled symmetric sign matrices of order $n$, including both choices on every diagonal entry. Put $N=n(n+1)/2$, $L=\log_2 n$ and let $\mathcal I_n$ denote the integral-spectrum subset. The card asks whether $\log_2|\mathcal I_n|=o(n^2)$, since $I_n=2^{-N}|\mathcal I_n|$. Write $m_a(A)$ for the multiplicity of $a$ and put

$$
d_2(A)=n-\max_{a,b\in\mathbb Z,\ a\ne b}\big(m_a(A)+m_b(A)\big).
$$

This defect counts eigenvalues with multiplicity. It allows arbitrary exceptional eigenvalues, even nonintegral ones.

**Theorem 1 (upper bound).** For $n\ge 2$ and $0\le r\le n$,

$$
\log_2\big|\{A\in\mathcal S_n:d_2(A)\le r\}\big|
\le 2nr+O(n^2/L). \tag{1}
$$

In particular, the conjectured rate $1/2$ holds for the event of an integral spectrum with $d_2\le r(n)$ for every nonnegative $r(n)=o(n)$. This event contains the all-ones matrix.

**Theorem 2 (matching order).** Fix any $C>0$. For every sufficiently large $n$ there is **one** integral spectrum, without zero, satisfying

$$
m_{2}=(10/21+o(1))n,\qquad m_{-2}=(11/21+o(1))n,\qquad
n-m_2-m_{-2}\le Cn/L,
$$

and realized by at least $2^{c_C n^2/L}$ members of $\mathcal S_n$ for some $c_C>0$. Thus the logarithm of the count in (1) at $r=\lfloor Cn/L\rfloor$ is $\Theta_C(n^2/L)$, even on restricting to nonsingular integral examples with both indicated multiplicities at least $n/3$. The same order holds modulo simultaneous signed permutations of rows and columns, since each orbit has size at most $2^n n!$.

**Proposition 3 (unrestricted probability).** For the original ensemble,

$$
\left(\frac{8}{3\pi^2}-o(1)\right)n^{3/2}
\ \le\ -\log_2 I_n\ \le\ N-\Omega(n^2/L). \tag{2}
$$

The right inequality rules out any upper bound $2^{o(n^2/L)}$ on the total number of integral sign matrices. The left inequality refines the constant in the interlacing approach. Its power of $n$ remains $3/2$. The case where no two eigenvalues cover all but $o(n)$ positions remains open.

### Prior results used

The question is [Conjecture 9.4 of *Recent progress in combinatorial random matrix theory*](https://arxiv.org/pdf/2005.02797#page=15). The interlacing method is from [*On the number of integral graphs*, §§2–4](https://math.ucr.edu/~costello/research/CostelloWilliamsIntegralGraphs.pdf), denoted by [C].

We use two precise inputs from the research preprint [*An upper bound of exp(O(n²/log n)) on the number of Hadamard matrices*, version 1](https://hexagonmath.org/pdf/2612.00850v1), denoted by [H]. They are Proposition 2.3 on lattice points and Theorem 4.4(2) on partial Hadamard matrices. Both statements are specified where used. These are external mathematical inputs. The finite verifier does not certify them.

The determinant potential and successive scales in §2 adapt [H, proof of Theorem 3.1]. That theorem treats a prescribed Gram matrix. Here the Gram matrix may contain an unknown rank-$r$ error and a term depending on the matrix being counted. Listing rank-$r$ integer errors entrywise on a basis of rows would cost order $nr\log n$ bits. We eliminate the error using selected rows, then pay for the undetermined part of each remaining row by its dimension inside the sign cube. This removes the logarithmic factor. Section 3 supplies a separate construction that preserves integrality across all large orders.

## 2. Counting with a low-rank error

We prove a slightly more general estimate. Fix a symmetric rational $n\times n$ matrix $G$ and $\beta\in\mathbb Q$. Uniformly in these parameters,

$$
\#\{A\in\mathcal S_n:\operatorname{rank} E\le r,\quad E=A^2-\beta A-G\}
\le 2^{2nr+O(n^2/L)}. \tag{3}
$$

Here and below the rank is over the reals. For (1) take $\beta=a+b$, $G=-abI$. By the spectral theorem the rank is $n-m_a-m_b$. Every eigenvalue has absolute value at most $n$ by the row sum bound on the operator norm. Missing integer roots may be chosen within $[-n,n]$, so summing over pairs costs $O(\log n)$ bits.

### 2.1. Eliminating the unknown error

Write $x_i$ for row $i$ of $A$, viewed as a vector. Let $p=\operatorname{rank}E\le r$. Choose $B$ of size $p$ with $E_{BB}$ nonsingular. Such a principal block exists because the coefficient of degree $n-p$ in the characteristic polynomial of the symmetric matrix $E$ is, up to sign, both the product of its nonzero eigenvalues and the sum of its principal $p$-minors. Allow an empty block when $p=0$.

Record $B$ and its rows of $A$ in at most $n+np$ bits. For $i\notin B$ define

$$
c_i=E_{iB}E_{BB}^{-1},\qquad v_i=x_i-\sum_{b\in B}c_{ib}x_b.
$$

The rows $E_{B,:}$ form a basis, so $E_{i,:}=c_i E_{B,:}$. Consequently for every $j$,

$$
\langle v_i,x_j\rangle
=\beta A_{ij}+G_{ij}-\sum_{b\in B}c_{ib}(\beta A_{bj}+G_{bj}). \tag{4}
$$

Once row $i$ is recorded, $E_{iB}$ is known from dot products and $A_{iB}$. Thus $v_i$ and **all** right sides in (4) are known at that point. No coefficients of an unrecorded row need be supplied. All $v_i$ are rational.

Let $S$ denote a set of recorded indices outside $B$. Write
$W=W(S)=\bigcap_{i\in S} v_i^\perp$ and $\pi_V$ for orthogonal projection onto a space $V$. Equation (4) fixes $\pi_{W^\perp}x_j$ for every remaining $j$. We next bound the possibilities in $W$.

### 2.2. The lattice potential

All subspaces used in minimizing potentials are rational. Put $\Lambda(V)=V\cap\mathbb Z^n$ and let $D(V)$ be its Euclidean covolume in $V$, with $D(0)=1$. Squared covolumes are positive integers by the Gram determinant identity. For $R\ge 2$ define

$$
f_R(V)=\ln D(V)-(\dim V)\ln R,\qquad
\Phi_R(S)=\min_{V\subseteq W(S)} f_R(V).
$$

Here $\ln$ denotes the natural logarithm. The minimum exists by discreteness at each dimension. It lies in $[-n\ln R,0]$. For rational spaces $V_1,V_2$,

$$
D(V_1\cap V_2)D(V_1+V_2)\le D(V_1)D(V_2).
$$

Indeed, extend a lattice basis of the intersection to bases of the two lattices, possible since the intersection is saturated in both. Joining the bases with the intersection counted once gives a sublattice of the sum. Projecting the extra vectors of the second basis off the first space decreases their volume at least as much as projecting off the intersection alone. Passing to the full lattice of the sum can only decrease covolume. This proves the inequality and hence submodularity of $f_R$.

The sum of two minimizers is again a minimizer. There is a unique largest one $U=U_R(S)$ by taking a maximizer of dimension among them. If $S\subseteq S'$, submodularity applied to the two largest minimizers, with sum feasible for $S$ and intersection feasible for $S'$, shows $U_R(S')\subseteq U_R(S)$. Define

$$
k_i=\dim U-\dim U_R(S\cup\{i\}),\qquad
h_i=\Phi_R(S\cup\{i\})-\Phi_R(S).
$$

Both are nonnegative. Along any growing chain of sets at fixed scale their successive drops and rises sum to at most $n$ and $n\ln R$, respectively.

For a lattice in its real span, a star denotes the dual there. Call a lattice $D$-stable here if each rank-$j$ sublattice has covolume at least $D^j$. We use [H, Proposition 2.3] in the following form. In any translate of a $1$-stable lattice of rank at most $n$, a ball of radius $s$ contains at most

$$
2\binom{n+d}{d},\qquad d=\lceil 4\pi e s^2\rceil \tag{5}
$$

points. Scaling divides the radius by $D$ for a $D$-stable lattice.

Two consequences of minimization are needed.

* The projection $Q=\pi_{W\cap U^\perp}\Lambda(W)$ is $R$-stable. For a sublattice in $Q$, lift a basis to $\Lambda(W)$ and adjoin a basis of $\Lambda(U)$. If the resulting space is $V$, the volume of the joined basis is $D(U)$ times the sublattice covolume and is at least $D(V)$. Minimality gives $D(V)/D(U)\ge R^{\dim V-\dim U}$. The projected group is a lattice because $U$ is rational and the saturated basis extends.
* $P=R\Lambda(U)^*$ is $1$-stable. For any rational $U'\subseteq U$, putting $k=\dim U-\dim U'$ gives
  $$
  \det(P\cap(U')^\perp)=R^k D(U')/D(U)=\exp(f_R(U')-f_R(U))\ge1. \tag{6}
  $$
  Indeed, project a basis extending one of $\Lambda(U')$ onto $U\cap(U')^\perp$, keeping the complementary vectors. The resulting lattice has determinant $D(U)/D(U')$, and its dual is precisely $\Lambda(U)^*\cap(U')^\perp$. Every saturated sublattice of $P$ is covered by (6), by taking $U'$ to be the orthogonal complement of its span in $U$. Passing to a sublattice of finite index only raises the determinant.

### 2.3. Counting a remaining row

Suppose $k_i<n^{1/10}$ and $h_i<(\ln n)/10$. For a fixed $B,S$, their recorded rows and a fixed index $i$ satisfying these tests, we claim that the number of possibilities for $x_i$ is bounded in base-two logarithm by

$$
p+O\left(n^{1/2}\log n+n\frac{\ln(3R)}{R^2}\right)
\quad (2\le R\le 2\ln n). \tag{7}
$$

We work for sufficiently large $n$. Constants are absolute.

First, the component in $W^\perp$ is fixed. Two integral candidates for $x_i$ differ by a member of $\Lambda(W)$. Their projections onto $W\cap U^\perp$ therefore range over a translate of $Q$, in a ball of radius $\sqrt n$. By (5) at $s=\sqrt n/R$, the log count is $O(n\ln(3R)/R^2)$ using $\binom{n+d}{d}\le(e(n+d)/d)^d$.

Next put $U'=U_R(S\cup\{i\})$. The lattice $\Gamma=P\cap(U')^\perp$ has rank $k_i$ and determinant $\Delta=\exp(h_i)<n^{1/10}$ by (6). Although $U'$ is unknown, the number of possible spaces $F=\operatorname{span}\Gamma$ is small.

To see this, a rank-$k$ sublattice $\Gamma$ of a $1$-stable lattice, with covolume $\Delta$ and $k\ge1$, has a basis of norms at most $k\Delta$. Build a primitive flag by choosing a shortest nonzero vector in the orthogonal projection of $\Gamma$ off the already chosen space. It is primitive in this quotient. Its lift extends the primitive flag, since the quotient by a primitive vector is free. The projected determinant is $\Delta$ divided by the covolume of the preceding flag lattice, hence at most $\Delta$. In dimension $j$ the shortest length is at most $\sqrt j\,\Delta^{1/j}\le\sqrt k\,\Delta$ by the volume bound for a cube (a cube of volume greater than the determinant has two points congruent modulo the lattice). On lifting, subtract integer multiples of earlier basis vectors in reverse order to leave coefficients of absolute value at most $1/2$ along the previous Gram–Schmidt vectors. All these orthogonal vectors have length at most $\sqrt{k}\,\Delta$. The lifted length is at most $\sqrt{1+(k-1)/4}\sqrt{k}\,\Delta\le k\Delta$.

Thus $F$ is spanned by fewer than $n^{1/10}$ points of the **known** lattice $P$ of norms at most $n^{1/5}$. Include the zero space. By (5) the list of possible spanning vectors has log size $O(n^{2/5}\log n)$, so the list of possible spaces has log size $O(n^{1/2}\log n)$.

Finally, $U'\subset v_i^\perp$, so $\pi_U v_i\in F$. In particular

$$
\pi_U x_i\in F+\operatorname{span}\{\pi_U x_b:b\in B\}. \tag{8}
$$

We have used no height bound on the unknown coefficients $c_i$. With the other two components and $F$ fixed, the possible rows lie in an affine subspace of dimension at most $p+k_i$. A $d$-dimensional affine space contains at most $2^d$ sign vectors because some $d$ coordinate projections together are injective on it. This proves (7). It is the dimension argument in (8) that absorbs the rank error even though $v_i$ need not be integral.

### 2.4. Successive scales and total cost

Start with $S=\varnothing$. Use $R_j=2^j$ for $1\le j\le J$, stopping at the first $J$ with $R_J\ge\ln n$. At each stage append indices outside $B\cup S$ to $S$ while either $k_i\ge n^{1/10}$ or $h_i\ge(\ln n)/10$ at that scale, selecting the least eligible index. Retain all recorded rows at the next stage. By the chain bounds of §2.2 the number of appends at stage $j$ is at most

$$
n^{9/10}+10n\ln R_j/\ln n=O(nj/\ln n).
$$

Store the ordered list of appended indices with stage boundaries in $O(n\log n)$ bits. Stage 1 costs $O(n^2/\ln n)$ bits for the rows in full. Each subsequent stage uses (7) **at the end of the preceding stage**, where its new indices all passed the smallness tests. At the end of stage $J$ use (7) for every unrecorded row. For clarity, these counts may be applied as branching bounds on prefixes with the given index list. Each extension uses the same previous rows. No decoding algorithm for finding the minimizers is required.

The $p$ term in (7) is paid at most $n$ times, and the $O(n^{1/2}\log n)$ term totals $O(n^{3/2}\log n)$. The scale-dependent terms for stages $2$ through $J$ cost at most

$$
O\left(\frac{n^2}{\ln n}\sum_{j\ge2}\frac{j^2}{4^{j-1}}\right)=O(n^2/\ln n).
$$

The remaining rows cost $O(n^2\ln(3R_J)/R_J^2)=O(n^2/\ln n)$ for this term. Rounding index lengths costs $O(n)$ more bits. Including the initial $B$ rows gives at most $2np+O(n^2/L)$ bits. Enlarging the absolute constant for small orders proves (3) and Theorem 1.

## 3. A cospectral family in every large order

We construct a matrix on two groups of pairs and one residual group. On the differences of the pairs it encodes a rectangular sign array with orthogonal rows. On the sums it has a fixed spectrum. A permutation of the pairs used as a matrix correction produces two large, nonzero eigenvalue multiplicities.

### 3.1. Parameters and the counting input

Write $H(t,m)$ for the number of labelled $t\times m$ sign arrays $T$ with $TT^{\mathsf T}=mI_t$. By [H, Theorem 4.4(2)] there are absolute $c_*,C_*>0$ such that when $4\mid m$ and $1\le t\le c_*m/\ln m$,

$$
\log_2 H(t,m)\ge tm-\frac{t(t-1)}4\log_2(\pi m/8)
-C_*(t+t^3/m). \tag{9}
$$

Set $\alpha=10/21$ and choose
$0<\gamma<\min(C/2,\alpha,c_*\alpha/\ln 2)$. Take

$$
\ell=\left\lceil\frac{n+n^{1/3}}{21}\right\rceil,\quad
u=21\ell-n,\quad b=n-20\ell=\ell-u,\quad
z=\lfloor\gamma n/L\rfloor,\quad
m=4\left\lfloor\sqrt{(10\ell-z)/4}\right\rfloor^2,\quad t=10\ell-m.
$$

Then $n=2t+2m+b$, $u=n^{1/3}+O(1)$, and $b\sim n/21$ is positive for large $n$. Both $m,t$ are even, $m$ is an even square, $m\sim\alpha n$ and $t=z+O(\sqrt n)\sim\gamma n/L$. In particular $t\ln m/m\to\gamma\ln 2/\alpha<c_*$. Formula (9) gives

$$
\log_2 H(t,m)\ge (\gamma\alpha-\gamma^2/4-o(1))\,n^2/L. \tag{10}
$$

This coefficient is positive. We give an injection of the arrays into one spectral class.

### 3.2. Two regular blocks

Use $J$ for an all-ones matrix of the indicated size or of the size dictated by its block, and $K=\left(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\right)$. For $q=t,m$ put $p=q/2$. Eventually $p\ge u^2$ for both. Write $p=a u+e(u+1)$ with $0\le e<u$ by taking $e=p\bmod u$, so $a=\lfloor p/u\rfloor-e\ge0$. Let $X$ be block diagonal with $a$ copies of $J_u$ and $e$ copies of $J_{u+1}-I_{u+1}$. This symmetric zero-one matrix has row sum $u$, integral eigenvalues and rank
$a+e(u+1)=O(n/u+u^2)=O(n^{2/3})$.

Form the sign matrices

$$
D_q=
\begin{pmatrix}J_p&-J_p+2X\\-J_p+2X&J_p\end{pmatrix},
\qquad B_q=D_q\otimes J_2 .
$$

The two restrictions of $D_q$ to equal and opposite halves are $2X$ and $2J_p-2X$. The matrices $X,J_p$ commute by regularity and are simultaneously orthogonally diagonalizable. Hence $B_q$ has eigenvalues divisible by four, row sum $s=4u$ and rank $O(n^{2/3})$. Each diagonal pair block of $B_q$ is $J_2$.

### 3.3. Assembly and diagonalization

For each $T$ counted in (9), put

$$
M=\begin{pmatrix}
 B_t & T\otimes K & J_{2t,b}\\
 T^{\mathsf T}\otimes K & B_m & J_{2m,b}\\
 J_{b,2t} & J_{b,2m}& J_b
\end{pmatrix},
\qquad A=M-2P_0,
$$

where $P_0$ swaps the two coordinates in each of the first $t+m$ pairs and is the identity on the residual $b$ coordinates. Every position of a $1$ in $P_0$ carries a $+1$ in $M$, so $A$ is a symmetric sign matrix. The upper off-diagonal block recovers $T$.

On the space of pair differences, $P_0=-I$ and $M$ acts as
$2\left(\begin{smallmatrix}0&T\\T^{\mathsf T}&0\end{smallmatrix}\right)$.
The singular values of $T$ are all $\sqrt m$, so the eigenvalues of $A$ there are $2+2\sqrt m$ and $2-2\sqrt m$, each $t$ times, and $2$ with multiplicity $m-t$. None vanish.

On the orthogonal complement, $P_0=I$ and the cross term $T\otimes K$ vanishes. Within either paired group the pair-constant vectors orthogonal to the group constant give eigenvalues of $M$ divisible by four, as do the zero-sum residual vectors, where $M$ is zero. The three group constants give the quotient

$$
\begin{pmatrix}s&0&b\\0&s&b\\2t&2m&b\end{pmatrix}.
$$

It has an eigenvalue $s$ on the direction with last component zero and weighted sum of the first two zero. On vectors with first two components equal, the quotient is $\left(\begin{smallmatrix}s&b\\20\ell&b\end{smallmatrix}\right)$. Since $s=4(\ell-b)$, its eigenvalues are $b+4\ell$ and $-4b$ by trace and determinant. All are integral and none of these eigenvalues of $M$ equals two for large $n$. Thus the shift by $-2$ on the entire complement gives no zero eigenvalues.

The spectrum is independent of $T$. The restriction of $M$ to the complement has rank $O(n^{2/3})$ by the block rank bounds and the constant blocks. Consequently

$$
m_2(A)=m-t+O(n^{2/3}),\quad m_{-2}(A)=n-t-m+O(n^{2/3}),\qquad
n-m_2(A)-m_{-2}(A)\le 2t+O(n^{2/3}).
$$

Here $\sqrt m>2$ for large $n$. Since $2\gamma<C$, (10) proves Theorem 2. It also proves the right side of (2) by counting just this one spectrum.

## 4. An unrestricted interlacing estimate

Here we give the left side of (2). We retain the full multiplicity profile in [C], use the parity constraint of the sign model, and impose the semicircle law with an exceptional probability exponentially small in $n^2$.

### 4.1. Recording the increases

For each integral spectrum, record for every integer $a$ with multiplicity $m_a>0$ the last minor sizes $k<n$ at which the leading $k$-by-$k$ matrix has multiplicity $j$ at $a$, for $1\le j<m_a$. Interlacing implies these sizes exist and that the next step must raise $j$ to $j+1$. There are $2^{O(n\log n)}$ records including spectra, since the $n$ roots lie in $[-n,n]$ and there are at most $n$ marked sizes with repetitions.

At an increase, some extended eigenvector has nonzero last coordinate, since the subspace with last coordinate zero injects into the old eigenspace. Taking inner products of its first $k$ equations with old eigenvectors shows that the added sign column above the diagonal is orthogonal to the entire old eigenspace. For different marked roots these eigenspaces are orthogonal. Given the exposed minor, if any marked multiplicity is wrong the record is impossible. Otherwise the conditional probability of the required increases is at most $2^{-\sum j}$ over the marks at this step, by the sign-cube dimension bound. Multiplying along the exposure, the probability for a fixed record is at most

$$
2^{-\sum_a\binom{m_a}{2}}. \tag{11}
$$

Modulo two, $A$ is all ones, with characteristic polynomial $x^{n-1}(x-n)$. An integral spectrum therefore has at most one odd root counted with multiplicity.

### 4.2. Concentration at a fixed smooth test

Let $\rho(x)=(2\pi)^{-1}\sqrt{(4-x^2)_+}$ and let $\nu_n$ give mass $1/n$ to each eigenvalue of $A/\sqrt n$, with multiplicity. For any fixed compactly supported smooth real $f$ and fixed $\epsilon>0$,

$$
\Pr\left(\left|\int f\,d\nu_n-\int f(x)\rho(x)\,dx\right|>\epsilon\right)
\le 2\exp(-c_{f,\epsilon}n^2) \tag{12}
$$

for large $n$. We give details to specify the scale of this estimate.

First, the expected measure converges weakly to $\rho(x)\,dx$. In its $k$th moment expansion a closed walk of length $k$ contributes zero unless every unordered edge, loops included, occurs an even number of times. Odd moments vanish. For $k=2j$, at most $j+1$ vertices occur, and after normalization by $n^{j+1}$ only walks with $j+1$ vertices survive for fixed $j$. Their edges form a tree traversed twice, once in each direction. Recording a new vertex as an up-step and the return to its parent as a down-step gives a bijection of patterns in order of first appearance with Dyck paths of length $2j$. Each pattern has $n(n-1)\cdots(n-j)$ labellings. The limiting moments are therefore $\binom{2j}{j}/(j+1)$, the moments of $\rho$ by direct integration. Bounded second moments give tightness, higher even moments give uniform integrability of each power, and the compactly supported limiting law is moment determinate.

To obtain the exponential tail, regard $F=\int f\,d\nu_n$ as a function of the $N$ independent real inputs before restricting them to signs. With $H=A/\sqrt n$, the differential in a direction $dH$ is $n^{-1}\operatorname{tr}(f'(H)dH)$ by the spectral trace derivative (also by polynomial approximation of $f'$ and integration). The input-to-$H$ linear map has Euclidean-to-Frobenius norm at most $\sqrt{2/n}$. Hence

$$
\|\nabla F\|_2\le \sqrt2\,\|f'\|_\infty/n,\qquad
\operatorname{Lip}(\nabla F)\le 2\|f''\|_\infty/n^2.
$$

For the second inequality, in the left and right eigenbases of symmetric matrices $H_1,H_2$, each entry of $f'(H_1)-f'(H_2)$ is $(f'(a)-f'(b))$ times the corresponding overlap. The entries of $H_1-H_2$ have the same representation with $a-b$, giving the claimed Frobenius bound. Flipping input $i$ at a cube point $x$ gives $x^{(i)}$ and
$|F(x)-F(x^{(i)})|\le 2|\partial_i F(x)|+4\|f''\|_\infty/n^2$ by Taylor's formula. Thus the sum of squared flip differences is bounded pointwise by $K_f/n^2$ for a constant $K_f>0$.

For completeness write $\operatorname{Ent}(Z)=\mathbb E(Z\ln Z)-\mathbb EZ\ln\mathbb EZ$. On the product cube, $\operatorname{Ent}(Z)\le\sum_i\mathbb E\operatorname{Ent}_i(Z)$ for positive $Z$, where the subscript averages just one coordinate. This follows by iterating the identity splitting entropy into expected conditional entropy and entropy of the conditional mean, using convexity of the two-point entropy in its two values (the log-sum inequality). For values $e^a,e^b$ its entropy is at most $(e^a-e^b)(a-b)/4$ by concavity of log, hence at most $(e^a+e^b)(a-b)^2/4$. Applying this with $Z=e^{sF}$ gives
$\operatorname{Ent}(Z)\le s^2 K_f\mathbb EZ/(2n^2)$.
For $\psi(s)=\ln\mathbb E e^{sF}$, this bounds $(\psi(s)/s)'$ by $K_f/(2n^2)$ for $s>0$. Integration from zero and exponential Markov give a tail $\exp(-n^2 y^2/(2K_f))$ at distance $y>0$ above the mean. Apply the same to $-F$ and use convergence of the mean to obtain (12).

### 4.3. A test against the even grid

For each even integer $a$, expand the nonnegative square
$(m_a-2\sqrt n f(a/\sqrt n))^2$. Summing and using the at most one odd root gives

$$
\frac{1}{2n^{3/2}}\sum_a m_a^2
\ge 2\int f\,d\nu_n-\frac{2}{\sqrt n}
\sum_{a\in 2\mathbb Z} f(a/\sqrt n)^2-\frac{2\|f\|_\infty}{n}.
$$

The grid term tends to $\int f^2$. Outside the exceptional event in (12), this gives a lower bound of
$\int\rho^2-\int(f-\rho)^2-2\epsilon-o(1)$.
The first integral is $8/(3\pi^2)$. For any fixed desired loss, first choose a smooth compactly supported approximation in $L^2$, then fix a sufficiently small $\epsilon$. Only records meeting this deterministic multiplicity bound can contribute outside (12). Sum (11) over those records, use $\sum_a m_a=n$, and add the exceptional probability. The costs $O(n\log n)$ and $O(n)$ are $o(n^{3/2})$. Letting the fixed loss tend to zero proves (2).

## 5. Scope of verification

The arguments above are asymptotic proofs with the two cited inputs from [H]. The accompanying verifier checks finite consequences with integer and rational arithmetic. It tests the low-rank elimination identities, the cube dimension bound on small cases, the lattice flag estimates on examples, the exact spectrum and multiplicities for explicit odd and even orders, and the exposure and parity arguments on the entire sign ensemble through order five. The test instances of §3 use feasible integer block parameters directly. They do not assume any numerical value for the existential constants in (9). No finite tests or extrapolations are used to infer the asymptotic claims.

For example, $(\ell,u,t,m,b)=(17,3,26,144,14)$ gives $n=354$. Two choices of $T$ yield the following common spectrum, as verified by exact nullities.

| Eigenvalue | $-58$ | $-22$ | $-14$ | $-6$ | $-2$ | $2$ | $10$ | $26$ | $38$ | $80$ | $274$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Multiplicity | 1 | 26 | 26 | 3 | 121 | 121 | 27 | 26 | 1 | 1 | 1 |

The verifier distinguishes the two matrices by the histogram of $|(A^2)_{ij}|$ for $i<j$. Indeed, conjugation by a signed permutation commutes with squaring and preserves this histogram. The same check distinguishes each of the four smaller pairs.
