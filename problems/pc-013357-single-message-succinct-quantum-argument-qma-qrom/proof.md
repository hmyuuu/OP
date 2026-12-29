# One-message QROM arguments from a robust Fourier-weight test

**PC-13357 (PC-013357) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

The central difficulty in shortening a classical certificate that uses a random oracle is that checking a claimed answer to an arbitrary oracle call is itself an oracle operation. A circuit proof for the rest of the computation does not certify that answer. We give a code with **short addresses and tolerance of false answers on both sets of oracle calls**, then use a proof of proximity and a Merkle tree. The quantum part of the application is a one-copy energy test with a soundness exponent extensive in the number of sites.

Let $n$ be the bit length of a classical input, $\lambda\ge1$ an independent security parameter, and $m\le n$ the number of qubits in an explicitly presented Hamiltonian
$$
 H=\sum_j c_j P_j,\qquad P_j\in\{I,X,Z\}^{\otimes m},\quad
 \sum_j |c_j|\le m,\qquad
 d_i=\sum_{j:i\in S_j}|c_j|,\quad S_j=\operatorname{supp}P_j.
$$
Use rational coefficients and thresholds, and $k=\max(1,\max_j|S_j|)$. Zero terms can be dropped. The promise is $\lambda_{\min}(H)\le a$ or $\lambda_{\min}(H)\ge b$, with $-m\le a<b\le m$. Measure the scale by an integer $s$ equal to the ceiling of
$$
 \max\{1024,\ \lceil\log_2(n+\lambda+2)\rceil,\ 2^k,\ m/(b-a),\ m^{-1}\sum_i d_i^2\}.
$$
Assume $m\ge1$. Restrict to families where the last three entries are bounded by a fixed polynomial in $\log(2+n)$. This includes constant locality, bounded weighted degree, and inverse-polylogarithmic relative gap. The second moment condition permits some much larger individual degrees. A sum with total absolute coefficient weight $W>0$ can be put in this normalization by scaling it and the thresholds by $m/W$.

**Theorem 1.** For this promise problem there is a uniform one-message quantum argument with $\operatorname{poly}(s)$ qubits of communication and polynomial time in $n+\lambda$ for both honest parties. It uses a single public quantum random oracle. One copy supported on the spectral subspace $H\le a$ suffices. Completeness error and soundness error are negligible in $n+\lambda$. Soundness holds on each fixed NO input for quantum provers with arbitrary computation, oracle-independent initial state and polynomially many queries. When $m\ge s^{100}$ the message and verification are classical. The exponents are chosen for proof simplicity.

One can also take as the witness convention a QMA energy verifier that estimates to precision $m/(32s)$ with negligible failure and accepts estimates at most $a+m/(16s)$. A state accepted with probability at least $2/3$ has mass at least $2/3-o(1)$ on $H\le a+m/(8s)$. Our completeness proof works on this larger subspace. For a general such state, purify and split into the two spectral components. In a dilation including the oracle randomness the norm of the rejected component is at most $\sqrt{1/3+o(1)}$ plus a negligible term by the triangle inequality. This gives the constant gap formulation without asking for additional copies. An expectation bound alone need not imply high spectral mass.

For $m<s^{100}$ send the witness and perform the energy verification just described, using threshold $a+m/(4s)$ for this branch. Standard phase estimation of $\exp(iH/(2m))$ on eigenphases in $[-1/2,1/2]$, with median amplification on the same register, suffices. Conditional on an eigenvalue, ideal repeats are independent. For a superposition the outcome law is the corresponding mixture. Use polynomial-time Hamiltonian simulation to negligible error, for example the [truncated Taylor algorithm](https://arxiv.org/abs/1412.4687) for a polynomial-size sum of unitaries. This branch satisfies the communication bound. In the rest of the proof $m\ge s^{100}$.

### What is new and what is used

The starting point is [Classical Verification of Quantum Computation without Structure, v2](https://arxiv.org/pdf/2612.25138v2), hereafter [M]. We use its §4.2 trine block, §5.3 Fourier cutoff argument, and §6 linearized Reed–Solomon sampler with sparse perturbations. We rederive the needed estimates below since the parameters, redundancy map, accepted outputs and error model change. In particular, [M, eq. (24)] uses $\Theta(m^6)$ auxiliary segments and a single active answer can change the entire redundancy vector. Checking a few uniformly sampled answers would not justify using its exact-word list theorem.

Our changes are a local leakage and exponential-moment estimate, a near-linear number of folded segments with **scalar** random answers dispersed along prescribed Vandermonde columns, a list bound for approximate redundancy, and a compression argument for the resulting two families of short oracle calls. The last is in the spirit of [Merkle commit-and-open extraction, §§4–5](https://arxiv.org/pdf/2202.13730), with the inner relation itself oracle-dependent. We prove the transfer explicitly. We use the classical assignment tester of [The PCP Theorem by Gap Amplification, Definition 2.2 and Corollary 9.3](https://www.cs.umd.edu/~gasarch/TOPICS/pcp/dinur.pdf) [D], with the [assignment-tester amplification correction](https://www.wisdom.weizmann.ac.il/~/oded/p_orm3.html).

The following intermediate statement isolates the construction from Hamiltonian complexity.

**Theorem 2 (test compiler).** Set $\rho=s^{-9}$, $K=\lceil(3/2+4\rho)m\rceil$. In each block of four bits take vectors
$$
 e_1=e_2=(1,0),\quad e_3=(0,1),\quad e_4=(1,1).
$$
For a mask $u$ let $w(u)$ be the sum over blocks of the binary ranks of the vectors at its 1s. Write $F$ for the observable with eigenvalue $w(u)$ on the Hadamard basis vector $|u\rangle_X$, and $P_{\le r}$ for its low spectral projector. Suppose a uniform polynomial-time classical predicate on $4m$ bits has computational-basis acceptance projector $Q$. Suppose further that

* on YES a polynomial-time operation on the supplied witness makes an oracle-independent state $\psi$ with negligible rejection by $Q$ and negligible weight above $K-2\rho m$ in $F$,
* on NO, $\|P_{\le K+2\rho m}Q\|\le\exp(-m/s^{18})$.

For any publicly and efficiently computed $s,m$ with $s\ge\max(1024,\lceil\log_2(n+\lambda+2)\rceil)$, $s=\operatorname{poly}(\log(n+\lambda+2))$ and $s^{100}\le m\le n$, this yields a one-message classical argument with the resources and errors of Theorem 1. The witness operation is run once. The theorem applies to any such predicate, without locality conditions on its classical computation.

Throughout, operator norms are spectral norms. All oracle domains below are disjoint by injective tags including the public parameters. They are restrictions of one ideal random function. Independent strings can equivalently be read in indexed chunks, including with coherent queries. Shorter outputs use designated bits. A query in superposition over domains can be simulated by controlled queries, with polynomial overhead. In bounds for one domain we may freely implement the other independent domains. We use computational-basis XOR access or its Fourier-conjugate phase form. All logarithms in bit counts are base two.

## 2. An extensive one-copy test

### 2.1 Local encoding

Use the ordered outcomes $R=(0000,1010,0101)$. In this basis put
$$
 U=\begin{pmatrix}2/\sqrt6&0\\1/\sqrt6&1/\sqrt2\\1/\sqrt6&-1/\sqrt2\end{pmatrix},
 \quad v=(1,-1,-1)^t/\sqrt3,\qquad g=3/16.
$$
The diagonal estimators for $I,X,Z$ are $(1,1,1),(0,\sqrt3,-\sqrt3),(2,-1,-1)$. Direct multiplication gives $U^\dagger D_P U=P$ and $UU^\dagger=I-vv^\dagger$. If $f$ is the one-block weight, its compression to $R$ is
$$
 f_R=\tfrac1{16}\begin{pmatrix}25&-1&-1\\-1&25&1\\-1&1&25\end{pmatrix}
     =\tfrac32 I+g vv^\dagger.
$$
Indeed its entries are $2^{-4}\sum_u w(u)(-1)^{u\cdot(z+z')}$. These are the identities of [M, §4.2].

Write $V=U^{\otimes m}$, $\Pi$ for the projector onto $R^m$, and work on this subspace for
$$
 D=\sum_j c_j D_j,\qquad D_j=\bigotimes_i D_{P_{j,i}},
 \qquad L=g\sum_i (vv^\dagger)_i,\qquad \kappa=3m/2.
$$
Then $\|D_j\|\le 2^k\le s$, $V^\dagger D V=H$ and $\Pi(F-\kappa)\Pi=L$ on the subspace. Accept precisely $R^m$ strings with $D(z)\le a+m/(4s)$. The comparison in $\mathbb Q(\sqrt3)$ is polynomial time by rational arithmetic and sign-aware squaring.

### 2.2 Completeness with one witness

For the weight, $U^\dagger e^{t(f-3/2)}U\preceq e^{2t^2}I$ for $|t|\le1/4$ by the scalar Taylor remainder on $[-3/2,1/2]$ and the zero compressed first moment. Tensoring and taking $t=\rho/2$ bounds the high tail above $K-2\rho m$ by $e^{-m\rho^2/2}$ even for entangled input.

Here is a separate concentration argument for $D$. It avoids an assumption of independence of the local outcomes. On rectangular operators define $\mathcal T(B)=DB-BH$ and $\mathcal T_j(B)=D_j B-BP_j$. In the expansion of $\|\mathcal T^r(V)\|^2$ by the product with its adjoint, a term with a support disjoint from all the other $2r-1$ occurrences vanishes. Indeed on those sites the product contains the contraction of $D_j V-VP_j$ against $V$, or its adjoint, which is zero. Identity terms vanish separately. Every remaining ordered tuple has an intersection graph with no isolated vertex. Each summand without coefficients has norm at most $(2s)^{2r}$.

Put $d_{\max}=\max_i d_i\le\sqrt{ms}$ and $B_0=k\sqrt{ms}\le s^{3/2}\sqrt m\le m$. Sum by a rooted spanning forest on the $2r$ labeled occurrences. There are at most $(2r+1)^{2r}$ parent maps, counting a root as having a special parent, and at most $r$ roots. Each root costs at most $m$ in absolute coefficient sum and each child costs at most $B_0$ given its parent. Thus
$$
 \|\mathcal T^r(V)\| \le [2s(2r+1)]^r (mB_0)^{r/2}.
$$
Let $P$ project onto the rejecting part of $D$ inside $\Pi$, and $E$ onto $H\le a+m/(8s)$. In this corner the inverse of $B\mapsto DB-BH$ has norm at most $8s/m$, by integrating $e^{-tD} B e^{tH}$ from zero to infinity on the two restricted spaces. Applying this $r$ times gives
$$
 \|PVE\|\le [16s^2(2r+1)\sqrt{B_0/m}]^r .
$$
With $r=s$ this is negligible, since $m\ge s^{100}$. Preparing the constant-size isometry at each site to negligible total error costs polynomial time. This proves the YES hypotheses.

### 2.3 Soundness on a single extensive system

On $R$ define a local channel to a logical qubit by decoding $UU^\dagger$ with $U^\dagger$ and replacing the orthogonal outcome by $|0\rangle$. Let $p_i$ be the local probability of the latter outcome in any state on $R^m$. For a term on $S_j$, the lifted logical observable under the product channel and $D_j$ have identical compressions to the all-encoded subspace on $S_j$. Their difference has norm at most $2s$. The trace-norm change upon two-sided projection onto that subspace is at most $2\sqrt{\sum_{i\in S_j}p_i}$ by the gentle measurement bound (or purify and subtract the two outer products). On NO the decoded energy is at least $b$, so
$$
 \langle D\rangle\ge b-4s\sum_i d_i\sqrt{p_i}
              \ge b-4s\sqrt{ms\sum_i p_i}.
$$
Take $\eta=s^{-6}$ and $A_0=\eta(D-a-m/(4s))$. Completing the square in $\sqrt{\sum p_i}$ shows
$$
 L+A_0\succeq (3\eta/(4s)-4s^3\eta^2/g)m I
              \succeq m/(2s^7) I.                                      \tag{1}
$$

We need an overlap bound, since these operators do not commute. For $t=s^{-10}$, the same Taylor estimate as above gives
$$
 \Pi e^{-2t(F-\kappa)}\Pi \preceq e^{12mt^2} e^{-2tL}
 \quad\text{on }R^m.
$$
In fact at a single site the remainder after $I-2tg vv^\dagger$ is bounded above by $10t^2I$, and $I+C\preceq e^C$. Tensor the inequalities. For $0\le u\le t$,
$$
 \|e^{-uL} A_0 e^{uL}-A_0\|\le 2gk u e^{ugk}\eta m s\le um .
$$
Only $L$ on the support of each term contributes, as seen by differentiating the conjugation. For $Y(u)=e^{-uL}e^{-u A_0}$ the derivative is $-(L+e^{-uL}A_0e^{uL})Y(u)$. For any vector $\zeta$, the real part of the quadratic form of the generator inside the minus sign is at least $(m/(2s^7)-um)\|\zeta\|^2$ by (1) and the conjugation bound. Differentiating $\|Y(u)\zeta\|^2$ and integrating therefore yields
$$
 \|Y(t)\|\le\exp(-tm/(2s^7)+mt^2/2).
$$
On the range of $Q$, $e^{t A_0}$ is contractive. Inserting the two exponentials and writing $w_0=K+2\rho m\le\kappa+7\rho m$ gives
$$
 \|P_{\le w_0}Q\|
 \le e^{t(w_0-\kappa)}\|e^{-t(F-\kappa)}\Pi e^{-t A_0}\|
 \le \exp[m(7t\rho+7t^2-t/(2s^7))]\le e^{-m/s^{18}}.                 \tag{2}
$$
For the second inequality, square the norm and sandwich the preceding compressed exponential bound between $e^{-tA_0}$ on both sides. The resulting norm is bounded by $e^{12mt^2}\|Y(t)\|^2$.

This proves the NO hypothesis of Theorem 2. In particular no global small-norm expansion in $t\|D\|$ is used.

## 3. A code admitting short, fallible oracle records

We now prove Theorem 2. All lengths below are polynomial, including the prover's workspace. The distinction between length $m\operatorname{poly}(s)$ and length $\operatorname{poly}(s)$ will matter at the compression step.

Use the parameters
$$
\begin{array}{lll}
 h=s^{17}, & d=s^{11}, & \ell=s^3,\\
 k_0=Kh, & k_*=\lfloor\rho m h/2\rfloor,& R_*=k_*d,\\
 A=\text{least power of two at least }4\ell k_0d,&
 p=m\ell/A,& T=4m\ell^2,\\
 E_0=\lfloor m/s^{24}\rfloor,& J=2^{s^2}.&
\end{array}                                                        \tag{3}
$$
Here $J$ is an analysis bound, never a running time. Let $q_0$ be the smallest odd-exponent power of two at least $m^{12}$, $q=q_0^3$, $\mathbb F=\mathbb F_q$, $\sigma(z)=z^{q_0}$, and $\beta\in\mathbb F\setminus\mathbb F_{q_0}$. A symbol is an $h\times d$ matrix over $\mathbb F$. A symbol, a tuple of $\ell$ field elements and every protocol index each take $\operatorname{poly}(s)$ bits. Brute-force construction of the fields and a primitive element $\gamma$ of $\mathbb F_{q_0}$ takes polynomial time in $m$. We have $A\le16ms^{31}$, $A\ell+mh<q_0-1$, $T\le\rho m h/16$, and $R_*\ge m\ell$. These follow from $m\ge s^{100}$ and $s\ge1024$.

### 3.1 Linear portion and rank fact

Take $A$ disjoint consecutive length-$\ell$ segments of powers of $\gamma$, starting at exponent zero, with points $x_{\tau,j}$ for $1\le\tau\le A,0\le j<\ell$. Call their union $\mathcal X$. Choose $mh$ more distinct nonzero base-field points $a_{i,r}$ disjoint from $\mathcal X$, one for each block $i$ and row $r$.

Use columns $g_c(a,z)=(a^t\sigma^t(z))_{0\le t<c}$ and $u_c(x)=g_c(x,1)$. For each $a_{i,r}$ take the two columns with locators $1,\beta$ and height $k_0+k_*$. Let $G$ be the first $k_0$ rows and $G_*$ the last $k_*$ rows of this matrix. For matrices $M\in\mathbb F^{k_0\times d}$ and $Y\in\mathbb F^{k_*\times d}$ set
$$
 y(M,Y)=G^t M+G_*^t Y.
$$
Read the rows at each block as a pair of symbols. For coordinate $\alpha=(i,j)$, $1\le j\le4$, its address $b_\alpha$ is the linear combination of that pair specified by $e_j$. Write $z(M,Y)_\alpha=H_\alpha(b_\alpha)$ for independent one-bit oracle domains $H_\alpha$. The repeated vector uses two independent domains.

**Rank fact** ([M, Lemma 6.1], specialized). At distinct points just chosen, take any number of locators independent over $\mathbb F_{q_0}$ at each point. The resulting height-$c$ columns have rank the smaller of $c$ and their number. This includes replacing the pair by any independent binary combinations and adjoining $u_c(x)$ at auxiliary points.

Here is a proof. A nonzero row of coefficients of degree $D$ acts on locators by $\sum_{t=0}^D f_t D_a^t$ where $D_a(z)=a\sigma(z)$. The sum of the base-field kernel dimensions over the points is at most $D$. For the induction, if there is a nonzero kernel element $z$ at $a$, set $c'=a\sigma(z)/z$. Factor on the right by $D_b-c'I$ simultaneously at all points $b$. Indeed matching coefficients downwards works because $D_b^j c'=\sigma^j(c')D_b^j$ as operators with scalar multiplication, and the constant remainder vanishes on $z$. The first-order factor has kernel dimension one at $a$ and zero elsewhere. A nonzero solution at $b$ forces $(c')^{1+q_0+q_0^2}=b^3$, and cubing is injective on the base field since the exponent of two is odd. Any two nonzero solutions at one point have base-field ratio. The induction follows from the kernel inequality for compositions, starting with a nonzero constant. Apply it to the top square submatrix of the requisite size, selecting independent locators. This proves the fact.

### 3.2 Sparse scalar answers and redundancy

Identify a redundancy matrix with a vector of length $R_*$ in fixed order. For each $\tau$ choose a different base-field point $\xi_\tau$ and the column $B_\tau=(1,\xi_\tau,\ldots,\xi_\tau^{R_*-1})^t$. Up to $R_*$ of these columns are independent. Put
$$
 v(x)=(1,x^{k_0},\ldots,x^{(d-1)k_0})^t,\qquad
 f_M(x)=u_{k_0}(x)^t M v(x),\qquad
 p_\tau(M)=(f_M(x_{\tau,j}))_{0\le j<\ell}.
$$
The coefficients of $f_M$ enumerate $M$. At each $(\tau,\zeta)$ use independent oracle bits for a flag of probability $p$ (compare a uniform integer below $A$ to $m\ell$) and an independent uniform field element. Let $r_\tau(\zeta)$ equal this element if active and zero otherwise. Define
$$
 Y(M)=\sum_\tau B_\tau r_\tau(p_\tau(M)).
$$
An honest word uses $Y=Y(M)$. Allow a pair $(M,Y)$ whenever $Y-Y(M)$ is a sum of at most $E_0$ columns $B_\tau$ with arbitrary scalar multipliers. The set of such differences has size at most
$$
 C=(1+Aq)^{E_0},\qquad \log_2 C\le 50 s E_0.                         \tag{4}
$$
Every collection of at most $E_0$ false auxiliary answers is covered. The low dimension contributed by each answer is essential to this count.

### 3.3 Robust list bound

**Lemma 3.** Except with probability at most $\exp(-m)$ over the auxiliary domains, simultaneously for all lists of at most $J$ addresses per coordinate, the number of allowed pairs whose matched coordinates have rank weight at least $K+\rho m$ is at most
$$
 L_* = C\,(\ell q_0^{\ell})^3 .
$$

Fix the lists. For each high-agreement pair record its address or a miss at each coordinate. The record determines the pair by the rank fact, since the hits determine $h w$ independent column evaluations up to the row rank $k_0+k_*$, and $hw\ge k_0+k_*$. Thus there are at most $(J+1)^{4m}$ candidate pairs before testing redundancy, independently of the auxiliary oracles.

We need a folded evaluation estimate, with a different segment budget from [M, Claim 6.2]. Let $N=m^4 J$. For any lists of at most $N$ tuples at each segment, at most $(\ell q_0^\ell)^3$ messages agree at $A/2$ or more segments. Project field elements onto the three coordinates over the base field in the basis $1,\beta,\beta^2$. It suffices to bound each projected polynomial separately. There is a nonzero polynomial $P$ over the base field in $\ell$ variables of total degree at most $\ell$ vanishing on all the projected lists, since even the $2^\ell$ squarefree monomials outnumber $AN$ ($\log_2(AN)\le s^2+6s$). For a qualifying projected polynomial $f$,
$$
 P(f(X),f(\gamma X),\ldots,f(\gamma^{\ell-1}X))=0
$$
identically, by at least $A/2$ distinct roots and degree less than $\ell k_0 d$. At a root $\alpha$ of $X^{q_0-1}=\gamma$ the Frobenius orbit has length $q_0-1$ because $\alpha^{q_0}=\gamma\alpha$. Hence $f(\alpha)$ determines $f$. It solves $P(Z,Z^{q_0},\ldots,Z^{q_0^{\ell-1}})=0$, a nonzero polynomial by uniqueness of base-$q_0$ digits, of degree at most $\ell q_0^{\ell-1}$. This proves the stated estimate. The extension containing $\alpha$ is used only for counting.

If the lemma's bound fails, at most $C$ allowed pairs share a message by (4), so there are more than $(\ell q_0^\ell)^3$ distinct messages. Greedily select $N$ allowed high-agreement pairs such that each new message has more than $A/2$ segments with tuples fresh relative to earlier messages. The estimate just proved applied to the previous tuples guarantees this at each step.

For the union bound enumerate all sequences of candidate pairs with this freshness property, before sampling the auxiliary oracle. For each fixed sequence reveal its auxiliary entries in order, testing whether all its pairs are allowed. At a step the number of fresh active entries has mean at least $m\ell/2$ and is below $\lfloor m\ell/4\rfloor$ with probability at most $e^{-m\ell/16}$ by Chernoff. Otherwise condition on the flags and all scalar outputs except $\lfloor m\ell/4\rfloor$ fresh active ones. Their columns are independent, so the conditional probability of the prescribed redundancy up to allowed changes is at most $Cq^{-\lfloor m\ell/4\rfloor}$. The total per-step bound is at most $e^{-m\ell/20}$. This bound holds given all earlier revelations, including their successes.

Finally the number of address-list collections is at most $(1+q^{hd})^{4mJ}$. The failure probability is at most
$$
 (1+q^{hd})^{4mJ}\left[(J+1)^{4m}e^{-m\ell/20}\right]^N\le e^{-m}.
$$
For the last inequality, $4\log(J+1)\le\ell/100$ in natural logs, and $4J\log(1+q^{hd})\le N\ell/100$ by (3). This proves Lemma 3.

## 4. Honest quantum sampling

The following details justify keeping coherent decoding when using scalar redundancy and the shorter folded code. The algorithm is [M, Algorithm 1] with the map in §3.2. All Fourier transforms on field matrices use the trace-to-$\mathbb F_2$ character of the entrywise dot product, denoted $\chi_E(y)$. They use binary Hadamards and an invertible basis change.

### 4.1 Decoding with perturbations

For a mask $u$, let $\mathcal L_u$ be the space of $2mh\times d$ error matrices whose pair of entries at each row and column of block $i$ belongs to the $\mathbb F$-span of its selected binary vectors. The same span is used on all $h$ rows of a block. Put
$$
 \mathcal D=\left\{\sum_{x\in S} c_x u_{k_0}(x)v(x)^t:
                          S\subseteq\mathcal X,\ |S|\le T\right\}.
$$
There is a deterministic polynomial-time decoder such that for $w(u)\le K-2\rho m$, a uniform $E\in\mathcal L_u$ satisfies
$$
 \operatorname{Dec}(GE+\Delta)=E\quad\text{for every }\Delta\in\mathcal D          \tag{5}
$$
except with probability at most $mh q^{2-d}+q^{-mh}$. We give the adaptation of [M, Lemma 6.4], requiring full row rank at every active representative, which suffices here.

For $Z=GE+\Delta$ form the horizontal concatenation of $w'=\lfloor \rho mh/3\rfloor$ submatrices of $Z$ of height $k'=k_0-3(w'-1)$ starting at rows $3t$ for $0\le t<w'$ (zero based). At representative $a$ choose the canonical binary basis of its selected span, with locators $z=e_1'+\beta e_2'$ for basis vectors $e'$. Write the corresponding error coefficients as the rows of $U_a$, independently uniform, with at most two rows each. Omit empty groups. Take $S$ with zero coefficients removed. The concatenation factors into

* a matrix of columns $g_{k'}(a,z)$ for the chosen bases and $u_{k'}(x)$ for $x\in S$,
* a matrix of row groups $v'(a)^t\otimes U_a$ and $c_x v'(x)^t\otimes v(x)^t$, respectively, with $v'(b)=(b^{3t})_{0\le t<w'}$.

This follows by shifting exponents by three and using $\sigma^3=1$. The first matrix has full column rank, retained on adding any candidate independent locator or new auxiliary point, since $h w(u)+T+1\le k'$.

The second matrix has full row rank with the stated probability, uniformly in $\Delta$. First all $U_a$ have full row rank except with probability at most $mh q^{2-d}$ by a union bound on nonzero left null vectors. In any row relation with nonzero coefficient groups $\theta_a$ at $r$ representatives, if $r+|S|\le w'$, Vandermonde independence forces $\theta_a^t U_a=0$ and all auxiliary coefficients zero, using $v(x)_0=1$. Otherwise quotient the $w'$-dimensional space by the span of $v'(x)$ for $x\in S$. The images of the $r$ active vectors span the quotient, again by distinct cubes. For fixed $\theta$ and $S$, each of the $d$ independent columns gives a uniform sum in that quotient. Here we use the unconditional law of the $U_a$ and union bound the two failure events, without conditioning on full rank. The probability all vanish is $q^{-d(w'-|S|)}$. This condition is independent of the auxiliary multipliers. Union bound over at most $q^{2mh}$ choices of $\theta$ and $(1+A\ell)^T\le q^T$ supports, using $d(w'-T)\ge4mh$. This proves the claim.

Consequently one can test membership of each of the three possible nonzero binary locators at each row and each auxiliary column in the concatenation's column span. This recovers the selected spans and $S$. Solve the full-height linear system for the coefficients of $E$ and the auxiliary rows by the rank fact. On malformed inputs or nonunique solutions return zero. This proves (5).

### 4.2 Fourier mass of the redundancy phase

For any fixed dual vector $Z_*$, the normalized phase state on messages with phases $\chi_{Z_*}(Y(M))$ has expected squared Fourier mass outside $\mathcal D$ at most $e^{-m\ell/2}$. Indeed segments on which $Z_*\cdot B_\tau=0$ contribute nothing to the phase. On each remaining segment the expected product of phases at $M$ and $M+V'$ is
$$
 (1-p)^2+(2p-p^2){\bf1}_{p_\tau(V')=0}.
$$
Thus the averaged autocorrelation is a mixture of indicators of intersections of kernels, obtained by independently including the relevant segments with probability $2p-p^2$. By character orthogonality the expected squared Fourier coefficients are the corresponding mixture of uniform laws on the annihilators. Each selected segment supplies at most $\ell$ generators $u_{k_0}(x)v(x)^t$. Their total is at most $T$ unless more than $4m\ell$ segments are selected, of mean at most $2m\ell$. The Chernoff bound at twice this upper mean gives the stated error. This is the step where replacing the full random matrix by one scalar per segment must be accounted for.

### 4.3 Sampler and norm comparison

Write the input, with a purification if necessary, as $\sum_u |u\rangle_X|\phi_u\rangle$. Let $\mathcal A$ be the space of all symbol pairs over the $m$ blocks. For $y\in\mathcal A$ use the same address rule as §3.1 and denote the bit string by $z(y)$. The phase states are
$$
 |g_u\rangle=|\mathcal A|^{-1/2}\sum_y(-1)^{u\cdot z(y)}|y\rangle.
$$
Convert the Hadamard label to an ordinary label and prepare $g_u$ by controlled phase queries on uniform $y$. The label can be erased to negligible root-mean-square error as follows. Work one block at a time. For every one of its 16 labels $v'$ in sequence, apply the XOR of $v'$ to the label register controlled by the projector onto the corresponding phase state of the symbol pair. This control is efficient by inverting the known preparation, testing for zero, then preparing again. On a fixed input label, its own step erases the label exactly in the ideal sequence that skips the other steps. The error of each skipped step on this ideal path is at most twice the absolute overlap with that other phase state. The expected squared overlap for different labels is at most $q^{-hd}$, since averaging a differing independent oracle bit requires two uniform symbol pairs to agree on a nonzero linear form. Triangle inequality in root mean square, summing over 16 input labels by Cauchy–Schwarz, costs only a constant per block. For the telescoping over blocks one may replace blocks in order by ideal maps, leaving actual unitaries afterwards. Previously ideal blocks preserve norm in mean square by independent domains and zero mean off-diagonal overlaps. This gives error $O(mq^{-hd/2})$ also with a reference.

Fourier transform $y$ to $E$ and denote the resulting reference amplitudes in the ideal preparation by $a_E=\sum_u\widehat g_u(E)\phi_u$. Then
$$
 \mathbb E_H[|a_E\rangle\langle a_{E'}|]
 ={\bf1}_{E=E'}\sum_u
   \frac{{\bf1}_{E\in\mathcal L_u}}{|\mathcal L_u|}
   |\phi_u\rangle\langle\phi_u|.                                     \tag{6}
$$
Indeed different labels have a lone random sign. For equal labels the two symbol arrays must agree on all selected addresses. Their difference belongs to the common kernel of those linear forms, whose annihilator is $\mathcal L_u$. Summing over the first array gives the equality indicator, and summing over the difference gives the uniform factor.

Run the following reversible operations.

1. Write $GE,G_*E$ in fresh registers and subtract $\operatorname{Dec}(GE)$ from the error register.
2. Fourier transform $GE$ to the message basis and apply phase $\chi_{G_*E}(Y(M))$ using the second register.
3. Fourier transform back to a syndrome $Z$, subtract $G_*\operatorname{Dec}(Z)$ from the second register, Fourier transform $Z$ again and measure the message.

For a fixed $E$, the target output before measurement, with other registers zero, is
$$
 |\mathcal M|^{-1/2}\sum_{M\in\mathcal M}
      \chi_E(y(M,Y(M))) |M\rangle,\qquad \mathcal M=\mathbb F^{k_0\times d}.
$$
For $E$ satisfying (5), the first erasure is exact. In the second erasure the syndrome is $GE+\Delta$ with amplitudes given by the Fourier transform of the redundancy phase. The squared error is at most four times its mass outside $\mathcal D$. In all other cases squared error is at most four. The fixed-$E$ outputs and targets depend only on the auxiliary domains. Thus (6) kills all cross terms in the mean squared error, leaving an upper bound of four times the sum of the high weight tail, the failure probability in (5), and the spectral tail in §4.2, plus the separate preparation error in root mean square.

By Fourier inversion, the combined target amplitude at $M$ is
$$
 \sqrt{2^{4m}/|\mathcal M|}\,(\langle z(M,Y(M))|\otimes I)\psi.
$$
For fixed auxiliary domains and $M$, this string is uniform over the coordinate oracles. Therefore the mean squared norm of the target is one, and its mean squared mass on failing outputs is exactly the original rejection probability of $Q$. Applying the triangle inequality after projecting onto failure proves that the honest sampler obtains an accepting pair with overwhelming probability. No oracle programming is part of the protocol.

## 5. Soundness for approximate transcripts

Call a pair **good** if it is allowed by §3.2 and $z(M,Y)$ is within $E_0$ bit flips of a string accepted by $Q$. This is a property of the pair and the real oracle. Any algorithm outputting a good pair on NO with at most $J$ coordinate queries has negligible success.

First let $Q^+$ project onto that Hamming neighborhood. Since bit flips commute with $F$, and $Q^+$ is bounded above by the sum of the translated projectors,
$$
 \|P_{\le K+2\rho m} Q^+\|^2
 \le (1+4m)^{E_0}\exp(-2m/s^{18})=:\epsilon^2.                       \tag{7}
$$
For the rest of this section fix auxiliary domains satisfying Lemma 3. Even giving them in full to the algorithm is harmless. Purify the coordinate oracle tables in a uniform superposition and express them in their binary Fourier basis. A phase query toggles at most one entry of the Fourier support. At every step the support of each basis configuration has size at most $J$.

Index allowed pairs by $c$. For each $c$, let $P_c$ project in that Fourier basis onto weight at most $r_0=\lceil K+\rho m\rceil$ at its specified entries. Let $P_c^+$ raise this cutoff by one, still at most $K+2\rho m$. Let $Q_c$ be the computational-basis test $Q^+$ on these entries. The entries are distinct, so $\|Q_c P_c^+\|\le\epsilon$. Let $D_c$ project on output $c$ in the algorithm registers. The key point is that $Q_c$ commutes with all future queries and algorithm operations, including $D_c$.

For the final state $\Psi$ expand $D_c\Psi$ into $D_c P_c\Psi$ and one term per query, obtained by commuting $P_c$ from its initial value one to the end. At query $O_j$ the term is $D_c U_{>j}[O_j,P_c]\Psi_{j-}$, with $U_{>j}$ the remaining evolution, up to the commutator sign convention. Each nonzero commutator output lies inside $P_c^+$. At the **input** of a crossing the weight is at least $r_0$. For any basis configuration use as lists its Fourier support at each coordinate domain. Lemma 3 gives at most $L_*$ crossing pairs. Since a phase query is a permutation in the joint query-label and Fourier-table basis,
$$
 \sum_c\|[O_j,P_c]\Psi_{j-}\|^2\le L_*.
$$
Commute $Q_c$ back in each term and use the overlap bound. For the final low part use $[D_c,P_c]=0$ and output orthogonality. Triangle inequality in the direct sum over $c$ bounds success, now averaging also over the auxiliary domains, by
$$
 \epsilon_{\rm pair}=e^{-m}+(1+J\sqrt{L_*})^2\epsilon^2.             \tag{8}
$$
This argument is the cutoff technique of [M, Lemma 5.5] applied to the enlarged pair set. Its losses fit because $\log_2 L_*\le 50s E_0+O(s^4)$, $\log_2(1+4m)\le 2s$, $J=2^{s^2}$, and $m\ge s^{100}$. In particular (8) is $\exp(-\Omega(m/s^{18}))$. The bound allows exhaustive **oracle-free** postprocessing.

## 6. Compressing the two transcripts

### 6.1 A local test

Make a binary string $W$ consisting of

* $M,Y$ in fixed-length field representations,
* for each $\tau$, the claimed input tuple and scalar answer,
* for each $\alpha$, the claimed address and bit answer.

The indices are implicit. Its length $B$ satisfies $m\le B\le m\operatorname{poly}(s)$ by (3). Define an ordinary polynomial-size Boolean circuit $\Phi$ that checks the tuple computations from $M$, the Vandermonde sum giving $Y$ from the claimed scalars, the address computations from $(M,Y)$, and $Q$ on the claimed bits. It contains **no oracle gates**. Let $N_r=A+4m$ be the number of oracle records.

Apply [D, Corollary 9.3] to $\Phi$. The resulting tester on $W$ and an auxiliary proof has perfect completeness, polynomial length, $O(\log(n+\lambda))$ random bits, and a constant number of constant-size symbols read. Its rejection probability is at least $c_0$ times relative bit distance of $W$ to $\mathrm{SAT}(\Phi)$, taking distance one for the empty set, for a fixed rational lower bound $0<c_0\le1$. Recall why the efficient honest version suffices here. In the construction in [D, §§7,9], start with the gate-value assignment, copy labels through degree reduction, give the actual local views in powering, encode labels, and fill the constant-size composition gadgets by exhaustive search. The comparison tests use the same source bits. The constant growth per iteration over logarithmically many iterations is polynomial. One can implement inputs as bit leaves and proof symbols as fixed bit blocks, reading their full encodings and rejecting invalid symbols when read. Replacing invalid symbols by legal ones can only increase acceptance relative to rejecting on an invalid read. To sample a constraint or a record by fair bits use reduction modulo its count from the next power of two, losing at most a factor two in the rejection constant. Absorb this into $c_0$ for the tester.

In one trial run the tester and independently sample one record, read its entire contents, and compare its answer to the public oracle at its claimed address. Require both checks. The set of bits read is determined by the coins. Let
$$
 \delta_0=\min\{c_0 E_0/(4B),\ E_0/(8N_r)\}.
$$
If a fixed full word (including proof) fails this trial with probability less than $\delta_0$, there is a satisfying $W'$ differing in fewer than $E_0/4$ bits, and fewer than $E_0/4$ oracle records in $W$ are false. Each differing bit spoils at most one additional record, so $W'$ has at most $E_0$ incorrect answers in total. Its pair is good. It can be recovered by brute-force nearest satisfying assignment of the ordinary circuit, **without** looking for a witness to an oracle circuit. Efficiency of this recovery is unnecessary in (8).

Repeat independently $R_0=\lceil s^2/\delta_0\rceil$ times with one common word. Call the full coins a challenge. If a word passes with probability greater than $\theta=e^{-s^2}$ it gives a good pair by the preceding argument. The same holds for a partial word with missing bits causing rejection when queried, by filling missing bits with zero. The number of coin bits and the number of opened bits are $\operatorname{poly}(s)$, since $E_0\ge m/(2s^{24})$.

### 6.2 One message

Pad the word of bits (including the tester proof) to a public power of two, with a polynomial number of leaves. Hash each leaf with its index and bit, and each internal node with its position and ordered child hashes. Use a fresh random function $G'$ with $b'$ output bits, where $b'$ is $s^2$ plus the challenge length. Use fixed, distinct input types for leaf, internal and challenge hashes. The challenge is the required prefix of $G'(\mathrm{challenge},x,\lambda,\mathrm{root})$. For the fixed input one can restrict this domain to the current statement. Send the root, all required bits and their authentication paths. The verifier reconstructs the challenge, checks lengths, paths and consistency of repeated openings, then runs the prescribed checks. A quantum message is measured immediately in the computational basis. A path has polynomial-in-$s$ length since the tree height is $O(\log(n+\lambda))$. There is no separate transmission of $M$ or of the auxiliary transcript. Honest completeness follows from §4 and perfect completeness on an exact satisfying transcript.

For an explicit communication bound put $f=\log_2 q\le37s$. Then
$$
 B=(k_0+k_*)df+A(\ell+1)f+4m(hdf+1)\le ms^{37}.
$$
It follows that $R_0=O(s^{63})$. Each trial uses $O(s)$ coins and opens $O(s^{29})$ bits. Hence $b'=O(s^{64})$, and even separate paths at height $O(s)$ give $O(s^{157})$ bits in total. All steps use polynomial time, including the honest construction of the full assignment-tester proof. The large exponent makes this an asymptotic result.

### 6.3 Quantum soundness of compression

We include the database argument to avoid inferring knowledge of a long string from collision resistance alone. Write $D'$ for a partial table of $G'$, $N'=2^{b'}$, and $q'$ for a polynomial bound on all outer queries including verification. The auxiliary and coordinate tables, called the inner oracle, are independent of $G'$. For analysis fix their values when defining events but average over them in probability bounds.

A database is **successful** if it contains a challenge entry for a root, plus consistent tree paths to all requested leaves that pass the checks with the actual inner oracle. This is an existence predicate on stored entries, monotone under adding entries. Count any output collision at distinct inputs of $G'$ as success too. In a collision-free database and for a given root, invert the stored labels downwards, stopping at missing or wrongly typed preimages. This defines one partial word, so success with that root requires acceptance on its partial word.

Here are details of the recording representation. For each input adjoin a symbol $\bot$ to the $N'$ output basis states and let $S$ swap $|\bot\rangle$ and $|+\rangle=N'^{-1/2}\sum_y|y\rangle$, fixing their orthogonal complement. Initialize all cells to $\bot$. To query one cell apply $S$, XOR its value into the response (identity at $\bot$), and apply $S$ again. Conjugation by all the swaps is precisely the uniform coherent random table, so this representation gives the original response law. After $j$ queries only databases of at most $j$ stored cells have support. This assertion holds for superposed query inputs since each basis input changes one cell.

Two facts give the bound.

1. **From verification to table success.** Have the verifier record classically every outer query and answer, including the challenge and computed hashes on the paths. Conditional on a particular accepting record, in the uncompressed representation every distinct read cell has its recorded value. This follows by the ordinary XOR lookup with clean target and measured response. For each such value $y$, $\langle y|S|y\rangle=1-1/N'$. Consequently measuring the compressed database reveals all those entries except with probability at most $2q'/N'$ by a union bound. The recorded accepting paths imply success when revealed. Thus acceptance probability is bounded by final success probability plus $2q'/N'$.

2. **Transition from a nonsuccessful database.** Work blockwise with the query input $x'$ and all cells other than $x'$ fixed, calling the punctured database $D_0$. Monotonicity ensures that $D_0$ itself is nonsuccessful on a transition from nonsuccess. Let $B'$ be the set of values at $x'$ that create success from $D_0$. If $|B'|/N'\le p'$ the transition norm from nonsuccess to success is at most $2\sqrt{2p'}$. Indeed, for the projector $P_{B'}$ onto those values, $\|P_{B'}(S-I)\|=\sqrt{2|B'|/N'}$. The ordinary XOR is diagonal in the cell label and cannot cause a transition. Expand the difference between the compressed query and ordinary XOR using one $S-I$ at a time, moving $P_{B'}$ past the XOR in the second term. This works with an arbitrary response register and by orthogonal blocks for queries in superposition.

For tree queries, creating a collision costs at most $q'$ choices. A newly successful path must use the new entry. Its prescribed output label is either a root from a stored challenge or a child label in a stored parent, because parent and child use different position tags. This costs at most $3q'$ more choices. For a challenge query there is only one specified root. Apart from collisions, the fraction of successful values is bounded by the challenge acceptance probability for its partial word from $D_0$. For other unused domains only collisions matter. Hence we can use
$$
 p'=4q'/N'+\theta
$$
except in blocks where the punctured tree at the queried challenge input has acceptance probability greater than $\theta$ and $D_0$ is nonsuccessful.

The total squared norm of those exceptional blocks, on the **actual pre-query state** averaged over the inner oracle, is at most $\epsilon_{\rm pair}$. To see this, simulate up to the query with an independent compressed $G'$ register, measure the query input and database, puncture its addressed cell and invert the indicated root. Complete the partial word by zeros. Return the pair of a nearest satisfying $W'$ as in §6.1, with arbitrary fallback. This procedure need not test exceptionality or compute the acceptance probability. On each exceptional block it returns a good pair. Its inner query count is polynomial and hence eventually at most $J$, including any previous verifier work. Between inner queries, the simulation can use arbitrary operations specified independently of the inner table. This proves the bound by (8). The same bound controls the exceptional part after restricting to nonsuccess because both restrictions are diagonal in the input and database.

Inter-query operations preserve the success subspaces for fixed inner oracle. Starting from the empty database, triangle inequality at each query in root mean square over the inner oracle now gives
$$
 \Pr[\mathrm{accept}]\ \le\
 2q'/N'+(q')^2\big(2\sqrt{2p'}+\sqrt{\epsilon_{\rm pair}}\big)^2.
$$
Every term is negligible in $n+\lambda$. This proves Theorem 2, and together with §2 and the small branch proves Theorem 1.

## 7. Boundary of the result

The construction proves an unconditional special case. It would apply more broadly given an efficient witness-preserving reduction to the tests in Theorem 2. No such reduction from arbitrary QMA is proved here. The normalization and the one-copy overlap exponent are substantive. For instance, take $H=X_1$ on $m\ge2$ sites, $a=-3/2$, $b=-1$. This is NO. With a trine threshold $a+(b-a)/4$, the outcome $0101$ at site 1 passes because $-\sqrt3<-11/8$. Every string in $R^m$ lies within one block replacement (at most four flips) of acceptance. For an encoded product state the low-weight projection at any cutoff $(3/2+\varepsilon)m$ has norm tending to one for fixed $\varepsilon>0$ by §2.2. Thus the Hamming-enlarged projector has almost unit overlap there. The example has relative gap $1/(2m)$, outside the theorem. Merely repeating random record checks at polylogarithmic cost would require a new robustness argument in that regime.

The proof uses fixed-statement QROM soundness with no oracle-dependent advice. It provides neither zero knowledge nor an efficient witness extractor. The latter is unnecessary for the argument property. The auxiliary and outer hash domains are ideal random functions throughout. No instantiation by a concrete hash function is inferred.
