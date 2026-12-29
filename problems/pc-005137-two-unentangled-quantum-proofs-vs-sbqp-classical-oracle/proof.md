# A classical Boolean oracle separating QMA(2) from SBQP

**Full Solution · [Physics Commons PC-5137](https://openrsi.foundation/openrsi-physics/commons/p/PC-005137/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and proof strategy

**Theorem.** There exist a fixed Boolean function $A$ on finite binary strings and a language $L$ such that
$$
L\in\mathsf{QMA}(2)^A\setminus\mathsf{SBQP}^A.
$$
All queries use $|z,b\rangle\mapsto |z,b\oplus A(z)\rangle$. The verifier has perfect access only to this bit operation. The conclusion holds even if the witness-free machine may choose an arbitrary common acceptance threshold at each length, subject to an inverse-exponential lower bound and the factor-two gap.

The question is posed in [A classical oracle separation between QMA and QMA(2), Introduction](https://arxiv.org/pdf/2610.06760v2#page=3). That paper points out that its separating problem admits an SBQP algorithm. We use the negative-dimension idea of [A quantum oracle separation between QMA(2) and QMA, Sections 2.4 and 4](https://arxiv.org/pdf/2609.02865v1), with a six-register variant to leave room for synthesis error.

The step from quantum to classical access needs a separate argument. A table for synthesizing a unitary can expose properties of the target through individual bits. We use **three separate tables** for a random factorization $g=uvw$. The verifier can compose the factors. In the other direction, every Walsh character of all table bits factors into three bounded functions. Its mean at fixed $g$ is a triple convolution on a special unitary group. High-dimensional representations contribute uniformly little to this convolution, while the remaining representations have low polynomial degree in $g,\bar g$. This gives additive error well below the SBQP threshold even after summing all the characters used by a query algorithm.

Sections 2–3 give the transfer bound, Sections 4–5 supply the targets and verifier, and Sections 6–7 prove the lower bound and fix one oracle. All group integrals use Haar probability measure.

## 2. A polynomial approximation for three factors

Let $G=SU(N)$, $N\ge 2$. For bounded Borel functions $f_i:G\to\mathbb C$ of modulus at most one define
$$
F(g)=\int_{G^2}f_1(u)f_2(v)f_3(v^{-1}u^{-1}g)\,du\,dv.
$$

**Lemma 1.** For every integer $1\le b\le N$, there is a polynomial in the entries of $g$ and their conjugates of total degree less than $b$ whose uniform error on $G$ is at most $2^{-b/4}$.

*Proof.* We recall the representation facts used below. For the Peter–Weyl decomposition, the tensor level of $SU(N)$ representations and the Weyl formula, see [Product Mixing in Compact Lie Groups, Sections 6.1 and 6.8, Lemma 6.16 and the appendix proof of Lemma 6.20](https://arxiv.org/pdf/2401.15456v7). We give the needed dimension estimate explicitly.

An irreducible unitary representation $\rho$ has a highest weight represented by integers $\lambda_1\ge\cdots\ge\lambda_N=0$. Set
$$
a_i=\lambda_i-\lambda_{i+1},\qquad
\ell=\sum_{i=1}^{N-1} a_i\min(i,N-i).
$$
Every matrix coefficient is a polynomial of degree at most $\ell$ in the entries and conjugates. Indeed the representation occurs in the tensor product of $a_i$ copies of $\bigwedge^i\mathbb C^N$ for each $i$, by taking the tensor of highest weight vectors. For $i>N/2$, use the determinant pairing to identify this exterior power with the dual of $\bigwedge^{N-i}\mathbb C^N$ on $SU(N)$. The latter dual uses conjugate entries. This is why the choice of special unitary group is useful.

Write $d_\rho=\dim\rho$. We claim
$$
\ell\ge b\quad\Longrightarrow\quad d_\rho\ge 2^{b/2}. \tag{1}
$$
The Weyl dimension formula gives
$$
d_\rho=\prod_{i<j}\left(1+\frac{\lambda_i-\lambda_j}{j-i}\right).
$$
When $\ell\ge b$, put $c=1$ if $\lambda_1\le N$ and $c=N/\lambda_1$ otherwise. Then $c\ell\ge b$, since $\ell\ge\lambda_1$ and $N\ge b$. The number $x=c(\lambda_i-\lambda_j)/N$ lies in $[0,1]$, and each factor is at least $1+x\ge 2^x$ by convexity of the exponential. Thus
$$
\log_2 d_\rho\ \ge\ \frac cN\sum_{i<j}(\lambda_i-\lambda_j)
=\frac cN\sum_{i=1}^{N-1}a_i i(N-i)
\ \ge\ \frac{c\ell}{2}.
$$
This proves (1).

Use the Fourier transform $\widehat f(\rho)=\int f(u)\rho(u)^*\,du$ and the unnormalized Hilbert–Schmidt norm. For $i=1,2,3$ put $s_{i,\rho}=\sqrt{d_\rho}\|\widehat f_i(\rho)\|_{\rm HS}$. By Plancherel, $\sum_\rho s_{i,\rho}^2=\|f_i\|_2^2\le 1$. In the integral for $\widehat F(\rho)$ change variables from $g$ to $w$ by $g=uvw$. The adjoint $\rho(w)^*\rho(v)^*\rho(u)^*$ gives the reversed Fourier product. Inverting yields
$$
F(g)=\sum_\rho d_\rho\operatorname{Tr}\!\left(
\widehat f_3(\rho)\widehat f_2(\rho)\widehat f_1(\rho)\rho(g)\right). \tag{2}
$$
For matrices $A,B,C$ and unitary $V$, $|\operatorname{Tr}(ABCV)|\le\|A\|_{\rm HS}\|BCV\|_{\rm HS}\le\|A\|_{\rm HS}\|B\|_{\rm HS}\|C\|_{\rm HS}$. Hence each summand has modulus at most
$$
d_\rho^{-1/2}s_{1,\rho}s_{2,\rho}s_{3,\rho}
$$
where the dimension factor comes from $d_\rho(d_\rho^{-1/2})^3$. The sum of the threefold products of the $s$'s is at most one, by Cauchy–Schwarz on the first two sequences and $s_{3,\rho}\le 1$. This proves absolute uniform convergence. Formula (2) holds everywhere because Fourier inversion gives equality in $L^2$, both sides are continuous, and Haar measure has full support. Continuity on the left follows, for example, from continuity of translations in $L^2$ applied to the last factor and Cauchy–Schwarz. Pointwise equality matters here because the targets in Section 4 may lie in a Haar-null set.

Keep the finitely many terms with $\ell<b$ (all $a_i$ are then bounded). They have the required degree. The total discarded contribution is at most $2^{-b/4}$ by (1). This proves Lemma 1. $\square$

## 3. Transfer to unrestricted Boolean queries

For each $u\in G$ let $C(u)$ be a table of $2^m$ bits, Borel as a function of $u$. For fixed $g$ draw $u,v$ independently from Haar measure and set $w=v^{-1}u^{-1}g$. The variable oracle block consists of
$$
C(u),\quad C(v),\quad C(w).
$$
Any other bits of the oracle may be fixed arbitrarily. In particular there is no syntactic restriction that forces a machine to use a table through its intended decoder.

**Lemma 2.** Let $p(g)$ be the expected acceptance probability, over this factorization, of any witness-free algorithm using at most $T$ Boolean queries. For $1\le b\le N$ it has a real-valued polynomial approximation in $g,\bar g$ of degree less than $b$ and uniform error at most
$$
2^{(m+2)T-b/4}. \tag{3}
$$
The same statement holds on averaging over independent choices of the other oracle bits.

*Proof.* First treat the $M=3\cdot 2^m$ bits as free variables in $\{0,1\}^M$. The acceptance probability $P$ lies in $[0,1]$ on this entire cube. It is multilinear of degree at most $2T$ after reduction on the cube. A query matrix has entries affine in the bits, so amplitudes have degree at most $T$ before squaring and summing. Equivalently each query raises the degree of density matrix entries by at most two, which also covers measurements and classical branching. Queries in superposition across different blocks still have affine entries.

In the Walsh expansion $P(z)=\sum_S\alpha_S(-1)^{\sum_{j\in S}z_j}$, only $|S|\le 2T$ occur. Parseval on the uniform cube gives $\sum_S|\alpha_S|^2\le 1$. There are at most $(M+1)^{2T}$ possible sets, by listing their indices with padding. Consequently
$$
\sum_S|\alpha_S|\le (M+1)^T\le 2^{(m+2)T}.
$$
Upon substitution, each character is a product of three signs, each evaluated on a single factor. Its mean has the form in Lemma 1. Sum the approximations using this coefficient bound and take the real part. Independent averaging over other bits preserves the conclusion, or one can average $P$ on the free cube before applying the argument. $\square$

In particular polynomially many queries with polynomial address length and a scale $2^{-r}$ for polynomial $r$ need only polynomial degree for error $2^{-r-5}$. The table map may be discontinuous. No approximation of the individual table bits by polynomials was used.

## 4. Targets with a common univariate polynomial

For input length $n\ge 1$, put $H=2^n$, $D_A=H^2$, $D_B=H^4$, and $N=4H^6$. The two witness spaces have dimensions $D_A,D_B$. For $1\le d\le H$, identify $(\mathbb C^d)^{\otimes 2}$ and $(\mathbb C^d)^{\otimes 4}$ with coordinate subspaces of these two spaces by restricting each $H$-dimensional slot to its first $d$ coordinates.

For $\pi\in S_6$, let $R_\pi$ permute tensor slots, with $R_\pi R_\tau=R_{\pi\tau}$. Let
$$
P_d^-=\frac1{6!}\sum_{\pi\in S_6}\operatorname{sgn}(\pi) R_\pi,\qquad
P_d^+=\frac1{6!}\sum_{\pi\in S_6} R_\pi
$$
on the six $d$-dimensional slots, extended by zero off their joint subspace. These are the orthogonal projections onto the alternating and symmetric tensors. The two families of projectors $P$ are

* **YES** — $P_1^+$, a rank-one product projector, conjugated by $U_A\otimes U_B$.
* **NO at $d$** — $P_d^-$ for $6\le d\le H$, conjugated by $U_A\otimes U_B$.

The local unitaries may be arbitrary on the full witness spaces. When averaging, draw them independently from Haar measure on $U(D_A)$ and $U(D_B)$.

**Lemma 3 (product overlap).** For every NO projector and every product of unit vectors $\alpha,\beta$,
$$
\langle\alpha\otimes\beta,P(\alpha\otimes\beta)\rangle\le\frac15.
$$

*Proof.* Undo the local changes of basis. The alternating range is contained in $\bigwedge^2\mathbb C^d\otimes\bigwedge^4\mathbb C^d$, so project both factors locally onto these spaces, with norms now at most one. Use normalized increasing wedge basis vectors $|S\rangle$. Let $a_i$ remove coordinate $i$ with sign $(-1)^{p-1}$ if it is present in position $p$ of $S$ and return zero otherwise. For a unit six-vector $\psi$ in the alternating space, viewed under the $2|4$ split, one has
$$
(\langle\alpha|\otimes I)\psi
=\frac{1}{\sqrt{\binom{6}{2}}}\sum_{i<j}\overline{\alpha_{ij}}\,a_j a_i\psi .
$$
Indeed each pair of a six-set occurs first in $2!4!$ of its $6!$ orderings, with the shuffle sign given by the removals.

Extend $\alpha_{ij}$ skew-symmetrically, with zero diagonal. The sum on the right without its prefactor is $\frac12\sum_i(\sum_j\overline{\alpha_{ij}}a_j)a_i\psi$ by anticommutation. A linear combination $\sum_j z_j a_j$ has norm at most $\|z\|_2$, since its anticommutator with its adjoint equals $\|z\|_2^2 I$ on the exterior algebra, directly from the removal rule. Also $\sum_i\|a_i\psi\|^2=6$ by counting occupied positions. Hence the squared norm of the sum without its prefactor is at most
$$
\frac14\left(\sum_{i,j}|\alpha_{ij}|^2\right)\left(\sum_i\|a_i\psi\|^2\right)
\le\frac14\cdot 2\cdot 6=3.
$$
Dividing by $15$ bounds the squared norm of the contraction. Its inner product with $\beta$ thus has squared modulus at most $1/5$. Taking the supremum over unit $\psi$ in the range gives $\|P(\alpha\otimes\beta)\|^2\le 1/5$. The same bound holds for mixed product witnesses by convexity. $\square$

Encode $P$ by a target acting on the witnesses, a flag qubit and a spare qubit,
$$
g(P)=\big[(I-P)\otimes I_2+P\otimes X\big]\otimes I_2,
\qquad X=\begin{pmatrix}0&1\\1&0\end{pmatrix}. \tag{4}
$$
This is a unitary in $SU(N)$, since the negative eigenspace has dimension $2\operatorname{rank}P$. It is affine in $P$. From flag zero, the probability of observing flag one equals the projector expectation.

**Lemma 4 (continuation to $-1$).** For any real-valued polynomial $Q(g,\bar g)$ of degree at most $k$, there is a real polynomial $h$ of degree at most $6k$ such that
$$
\begin{aligned}
h(d)&=\mathbb E_{\rm local}\, Q(g(P),\overline{g(P)}) &&\text{on NO at }d,\\
h(-1)&=\mathbb E_{\rm local}\, Q(g(P),\overline{g(P)}) &&\text{on YES}.
\end{aligned}
$$

*Proof.* Substitute (4) and use $\overline{P_{ij}}=P_{ji}$. Each degree-$t$ term in $P$ is a linear functional $\operatorname{Tr}(B P^{\otimes t})$, $t\le k$. Average by conjugating $B$ with the local unitaries on its $t$ copies. The resulting operator commutes with their tensor powers. By Schur–Weyl duality on each side it is a linear combination of $R_\sigma^A\otimes R_\tau^B$, $\sigma,\tau\in S_t$. Equivalently the two independent averages project onto their respective commutants. The coefficients depend on the ambient dimensions and $B$, and are common to all the targets. No linear independence of permutation operators is needed.

For each such trace the block permutations preserve the embedded subspace. Restricting to it gives a permutation $\eta$ of $6t$ elementary slots, of sign $\operatorname{sgn}(\sigma)^2\operatorname{sgn}(\tau)^4=1$. Expand the alternating projectors and write $\pi=\pi_1\oplus\cdots\oplus\pi_t$ for the disjoint slot permutations. If $c(\xi)$ counts cycles including fixed points, the trace is
$$
\frac1{(6!)^t}\sum_{\pi_1,\ldots,\pi_t\in S_6}
\left(\prod_s\operatorname{sgn}(\pi_s)\right)d^{c(\eta\pi)}. \tag{5}
$$
This follows by counting basis strings constant on every cycle. The sign in parentheses equals $\operatorname{sgn}(\eta\pi)=(-1)^{6t-c(\eta\pi)}=(-1)^{c(\eta\pi)}$. Evaluation at $d=-1$ therefore gives exactly the trace for the symmetric projectors at dimension one. The degree is at most $6t$. Constants pass through unchanged. Combine the polynomials and take real parts of the coefficients. $\square$

## 5. Compiling targets into one classical oracle

We use the following external theorem only for the upper bound. [Linear-query unitary synthesis with a classically computable Boolean oracle, Theorem A.1, item 1](https://arxiv.org/pdf/2612.20543v1#page=22) gives a uniformly generated polynomial-size circuit for any fixed constant accuracy on $s$ qubits. The circuit is independent of the particular target. A suitable Boolean truth table on polynomially many address bits makes its channel, after discarding workspace, approximate the target unitary channel in diamond norm. The finite-precision hypothesis of that theorem poses no constraint here, as every unitary admits a sufficiently accurate dyadic description and there is no efficiency requirement on choosing the oracle.

Apply the theorem with $s=6n+2$ and accuracy $1/128$. Pad any table addresses to a common uniform length $m=m(n)=\operatorname{poly}(n)$. For each $u\in SU(N)$, take $C(u)$ to be the lexicographically first table yielding **unnormalized** diamond-norm error at most $1/64$ (also allowing a factor of two in the distance convention). This choice is Borel. For a fixed table its channel is fixed, the target channel depends continuously on $u$, and there are finitely many tables. The selection is purely existential.

For each string $x$ of length $n\ge1$, choose a projector of either family and any factorization $uvw=g(P)$ in $SU(N)$. Its block consists of the three tables in Section 3. Use addresses
$$
1^n\,0\,x\,j\,z,\qquad j\in\{00,01,10\},\quad |z|=m(n)
$$
in the listed table order. All malformed addresses return zero. These disjoint blocks, one per input, define an ordinary Boolean oracle. Call such a block legal. The language accepts $x$ exactly for a YES block, and rejects the empty string.

The uniform verifier receives $2n$ and $4n$ witness qubits, initializes both extra qubits to zero, and applies the synthesis circuits in table order **$w,v,u$** with fresh workspace each time. It accepts on flag one. The prefix and table selector are supplied by reversible wiring at each query. By the channel triangle inequality and contractivity under composition, the acceptance probability differs from the ideal by at most $3/64$. This holds for every factorization, on every state. Completeness is at least $61/64$ and soundness is at most $1/5+3/64=79/320$. These bounds also show that a legal bit block cannot carry conflicting labels. Thus every assignment of legal blocks gives a well-defined language with the same uniform $\mathsf{QMA}(2)$ verifier.

Only the verifier pays the constant synthesis error. Lemma 2 analyzes the actual Boolean queries of the witness-free machine, with its own independently chosen error bound.

## 6. Lower bound at one length

Fix the bits outside length-$n$ input blocks arbitrarily. Write
$$
J=\left\lfloor\frac{H+1}{7}\right\rfloor,\qquad d_j=7j-1\quad(1\le j\le J).
$$
Let $\mu_0$ be the distribution of a YES block averaged over its local bases and then the random factorization in Section 3. Let $\mu_j$ use NO at $d_j$ with the same averaging. These are distributions on finite sets of legal tables. In particular, $j=0$ denotes the YES law, never a negative-dimensional physical system.

Fix integers $r\ge1$ and $T\ge0$, and put
$$
b=4\big((m+2)T+r+5\big),\quad D=6b,\quad \epsilon=2^{-r-5}.
$$
Assume
$$
b\le N,\qquad J\ge16D^2,\qquad H\ge 2r+1. \tag{6}
$$

**Lemma 5 (changing one block).** Fix an input $x$ of length $n$ and a witness-free $T$-query algorithm. Draw all other blocks according to any fixed joint law independent of the block of $x$. Let $p_j$ be its mean acceptance on $x$ when the latter block has law $\mu_j$. If $p_0\ge 2^{-r}$, then
$$
\max_{1\le j\le J} p_j\ \ge\ \tfrac34 p_0.
$$

*Proof.* Apply Lemma 2 with the stated $b$ and then Lemma 4. The polynomial $q(y)=h(7y-1)$ has degree at most $D$ and satisfies $|q(j)-p_j|\le\epsilon$ for $0\le j\le J$. The approximation error is first bounded uniformly on actual unitaries, including YES. Only the polynomial part is continued to $-1$.

Let $S=\max_{[0,J]}|q|$. Markov's polynomial inequality after affine rescaling gives $\|q'\|_\infty\le 2D^2 S/J$. A maximizer of $|q|$ lies within distance one of a node in $\{1,\ldots,J\}$, even if the maximizer is zero. Therefore
$$
\begin{aligned}
\max_{1\le j\le J}p_j
&\ge (1-2D^2/J) S-\epsilon\\
&\ge \tfrac78(p_0-\epsilon)-\epsilon
\ \ge\ \tfrac{209}{256}p_0
\ >\ \tfrac34 p_0,
\end{aligned}
$$
using $\epsilon\le p_0/32$. $\square$

Already this precludes uniform success on a single variable block at any prescribed threshold at least $2^{-r}$. The following argument handles the quantifier order even if the threshold is selected after seeing the oracle.

**Lemma 6 (one bad assignment).** Under (6), for any family of witness-free algorithms using at most $T$ queries on each input at length $n$, there is a legal assignment of the $H$ length-$n$ blocks for which no common threshold $\theta\ge2^{-r}$ works on all inputs. Here working means every YES probability is at least $\theta$ and every NO probability is at most $\theta/2$.

*Proof.* Suppose every assignment admits such a threshold. For any assignment $a$ with at least one YES, let $Y(a)$ be the minimum of the YES acceptance probabilities, with the algorithm on each input using the entire oracle $a$ and the fixed outside bits. Pointwise,
$$
Y(a)\ge 2^{-r},\qquad Y(a)\ge 2p_x(a)\quad\text{for every NO input }x,
$$
where $p_x(a)$ denotes the actual acceptance probability on $x$.

Start with all blocks independently drawn from $\mu_0$. At stage $k$ there are $k$ designated NO blocks with fixed distribution indices $j\ge1$ and all other blocks use $\mu_0$, independently. Write $y_k=\mathbb E Y(a)$ for this product law. While $k<2r$, choose a designated YES input $x$. Its current mean acceptance is at least $y_k\ge2^{-r}$. Lemma 5 supplies a fixed new index $j\ge1$ for its block such that in the new product law its mean acceptance is at least $3y_k/4$. All other marginal laws remain unchanged. There is still at least one YES by (6). Since $x$ is now NO, the pointwise inequality in the **new** law gives
$$
y_{k+1}\ge 2\mathbb E_{\rm new}p_x(a)\ge \tfrac32 y_k.
$$
We never assume that changing a table preserves any other input's acceptance. After $2r$ changes,
$$
1\ge y_{2r}\ge (3/2)^{2r}2^{-r}=(9/8)^r>1.
$$
This contradiction proves the lemma. $\square$

In particular, when $r$ and $T$ are polynomial in $n$, (6) holds for every sufficiently large $n$, since $m$ is polynomial while $H=2^n$ and $N=4H^6$. For polynomial $r$ this also gives a worst-case query lower bound of order $\Omega(2^{n/2}/(m+2))$ for success on all legal assignments at that length, by taking $T$ up to a sufficiently small constant times this quantity.

## 7. Fixing a single oracle

Enumerate pairs consisting of a uniform witness-free quantum oracle machine with a polynomial clock and a positive integer polynomial bound $r(n)$, for example from the list $(n+2)^k$ for positive integers $k$. Clocks can likewise be taken from this list. Use the usual finite descriptions of polynomial-time quantum algorithms. Every SBQP algorithm is covered with a clock large enough and a bound dominating its threshold exponent at every length (increase $k$ to absorb any finite exceptions). Enumerating bounds avoids having to enumerate threshold values.

At a stage, pick $n$ larger than every input-block index (input length) fixed previously, sufficiently large for (6) with the current clock as $T$ and the current $r(n)$. There is a finite upper bound $B\ge n$ on all block indices the clocked machine could query on any input of length $n$. Indeed the query address length is bounded by the computation's space and the encoding contains $1^n0$ for a block of index $n$. Fix every still unassigned index up to $B$ except $n$ to legal YES blocks, for example in the original basis with two identity factors. Treat indices above $B$ as temporarily filled in the same way. Lemma 6 gives a choice of legal blocks at index $n$ on which this machine fails every allowed common threshold. Fix those blocks permanently. Later stages cannot affect any computation just used.

The increasing cutoffs exhaust the indices. The result is one Boolean oracle $A$ and the total language $L$ specified in Section 5. If a machine witnessed $L\in\mathsf{SBQP}^A$, a clocked copy with a sufficiently large exponent bound would have been defeated at its own stage. This contradicts the supposed SBQP guarantees. Together with the uniform verifier this proves the theorem. $\square$

## Scope of verification

The argument uses the specified unitary synthesis theorem, standard compact-group representation theory, Schur–Weyl duality and Markov's inequality. It requires no computational assumption. The accompanying `verify_all.py` checks finite instances and exact constants independently of the existence proof. In particular the oracle in Section 7 is chosen by diagonalization. The program does not construct its infinite truth table, verify external theorems, or replace the all-dimension arguments above.
