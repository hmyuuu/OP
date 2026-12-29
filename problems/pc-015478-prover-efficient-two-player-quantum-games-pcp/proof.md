# Short teleportation answers constrain the Pauli spectrum of the entire test

**PC-15478 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

Consider the Hamiltonian test in [Protocol 8, §4.2](https://arxiv.org/pdf/2404.19754#page=26). One player holds the classical Bell measurement outcomes. The other holds the state with the corresponding Pauli corrections still pending. Can the referee get short answers by changing **both** local measurements and the scoring rule while keeping this distribution of the proof?

We prove three restrictions on this approach.

* For any fixed simultaneous strategy on this input, the centered score operator has Pauli coefficient sum at most the square root of the **smaller** answer alphabet size. This bound is sharp even with classical postprocessing. It holds with arbitrary auxiliary entanglement and without any question length bound.
* For a fixed nonzero quantum projector $P$, testing membership in $P^{\otimes m}$ against even one defective factor has a dichotomy. Stabilizer subspaces admit constant answers with logarithmic questions. Every other subspace requires $\Omega_P(\sqrt m)$ bits **from each side**, even given arbitrarily many identically prepared copies with independent teleportations. The corresponding logarithmic Pauli norm cost of a constant-error operator approximation is $\Theta_P(\sqrt m)$ in the latter case.
* There are constant-gap QMA-hard two-basis Hamiltonians with a unique valid state on an added register. On these instances the score on this valid register differs by at most $10(2b+6)^2/m$ from its average after inserting one common defect across all copies, for $b$ bits on the shorter side. Both global layer tests then fail with certainty, whatever the original witness. This gives an unconditional obstruction to preserving low versus high energy scores and a separate complexity consequence for decision protocols. A related construction applies to arbitrary joint spectral functions of constant-local Hamiltonians.

Section 7 gives a complementary linear bound for reproducing the *average* of two repeated complementary-basis tests, without extra registers. Throughout, all the communication statements concern evaluation under a designated strategy. Certifying the strategy against cheating is an additional problem. The [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015478/) allows other encodings and only asks for a decision gap across instances. It remains open.

### Relation to earlier work

The issue with directly sampling Pauli coefficients after tensor amplification is described in [§§4.2–4.3 of the games PCP status paper](https://arxiv.org/pdf/2403.13084). We bound the coefficients of the *induced score* even if the players never sample a Pauli. We use the two-layer setting of [§5 of the CCC 2026 paper on interactive checking](https://drops.dagstuhl.de/storage/00lipics/lipics-vol383-ccc2026/html/LIPIcs.CCC.2026.4/LIPIcs.CCC.2026.4.html). Its interactive protocol lies outside the model here.

A close predecessor is [Physics Commons #4078, PC-11168](https://github.com/OpenRSI-Foundation/physics-commons/issues/4078), especially [Theorems 2 and 5](https://github.com/H-Freax/physics-commons-submissions/blob/8a07cfe97f86cf05cf5193a1c012765a21db3bb5/PC-11168/submission/solution.md). The latter already embeds INDEX in independently masked repeated disjunctive clauses. We use that idea in §7 and make no priority claim for that embedding. Its per-string hypothesis would require a whole set of good classical labels. Sections 2–6 instead handle quantum subspaces, including a **single** prescribed coherent good vector, and do not use INDEX. The earlier scalar-filter example concerns a commuting sum of spins. Here the filters may depend on the instance, act on many registers, and in the two-layer application need not commute with the Hamiltonian.

## 2. A sharp bound for a teleportation test

Use the Hermitian Pauli basis $\mathcal P_N=\{I,X,Y,Z\}^{\otimes N}$, $D=2^N$, and
$$
  [F]_P=D^{-1}\operatorname{Tr}(PF),\qquad
  L(F)=\sum_{P\in\mathcal P_N}|[F]_P|.
$$
Multiplication of Pauli words permutes words up to phases, so $L(FG)\le L(F)L(G)$. Tensor products give equality of the product of the norms. Clifford conjugation preserves $L$. Appending a fixed state and pulling an observable back through that operation cannot increase $L$, by $|\operatorname{Tr}(P\rho)|\le1$. These facts also allow a fixed Clifford encoding with independent ancillas before teleportation, including across copies.

### Model

The input is an arbitrary density matrix $\rho$ on $N$ qubits, potentially many registers together. Alice gets a uniform $k\in\mathbb F_2^{2N}$ and Bob gets $U_k\rho U_k^\dagger$, with $U_k=X^{k_x}Z^{k_z}$. This is exactly the output distribution of ordinary teleportation before correction, with the classical outcomes recorded. In addition they share any input- and key-independent bipartite state. The referee uses arbitrary classical coins independent of the input state and key to generate questions and score the answers in $[0,1]$. All operations may depend on the public instance. There is one answer per side and no communication between the players. Allow arbitrary joint POVMs locally. In particular Bob need never measure in the announced basis. No further copy or description of $\rho$ is passed to a player. Every copy used as input goes through this interface.

Write $E$ for the acceptance effect on the input, so $0\le E\le I$, and $G=2E-I$. Use $K_A,K_B$ for upper bounds on the answer alphabet sizes for any fixed coins, and $b=\lceil\log_2\min(K_A,K_B)\rceil$. Fixed lengths can be enforced by padding, allowing one extra bit for variable lengths.

**Theorem 1.** In this model
$$
  L(G)\le \sqrt{\min(K_A,K_B)},\qquad L(E)\le (1+2^{b/2})/2\le 2^{b/2}.
  \tag{1}
$$

**Proof.** Fix the referee's coins, purify the auxiliary state to $|\xi\rangle$ by assigning any unused purifying system locally, and write $A_a(k)$ and $B_c$ for the POVMs. Bob's input qubits precede his auxiliary space in $B_c$. Set $g_{ac}=2\,\mathrm{score}(a,c)-1$. Conjugation by $U_k$ multiplies $P$ by the character $\chi_P(k)$. These are all the orthonormal real characters for uniform $k$, by nondegeneracy of the binary symplectic form. Define
$$
 \widehat A_a(P)=\mathbb E_k\chi_P(k)A_a(k),\qquad
 B_c[P]=D^{-1}\operatorname{Tr}_{\rm in}((P\otimes I)B_c).
$$
Expanding the trace of the score on input $P/D$ gives
$$
 [G]_P=\sum_{a,c}g_{ac}\langle\xi|\widehat A_a(P)\otimes B_c[P]|\xi\rangle .
 \tag{2}
$$
All displayed coefficients of Hermitian operators are Hermitian. Orthogonality gives the operator identities
$$
 \sum_P\widehat A(P)^2=\mathbb E_k A(k)^2,\qquad
 \sum_P B[P]^2=D^{-1}\operatorname{Tr}_{\rm in} B^2.
$$
The second follows by expanding both copies of $B$ before tracing. It requires no commutation among the coefficients.

Group the sum in (2) by $a$, with $B'_a=\sum_c g_{ac}B_c$. Each $B'_a$ is between $-I$ and $I$. Cauchy–Schwarz on vectors indexed by $(P,a)$, after the triangle inequality, yields
$$
 L(G)\le
 \left(\sum_{P,a}\|(\widehat A_a(P)\otimes I)\xi\|^2\right)^{1/2}
 \left(\sum_{P,a}\|(I\otimes B'_a[P])\xi\|^2\right)^{1/2}
 \le\sqrt{K_A}.
$$
Indeed $\sum_a A_a(k)^2\le I$ and $(B'_a)^2\le I$. Grouping instead by $c$ uses $(\sum_a g_{ac}A_a(k))^2\le I$ and $\sum_c B_c^2\le I$, giving $\sqrt{K_B}$. Convexity handles the coins. This proof is uniform in the auxiliary dimension and survives limits of the induced effects. $\square$

**Sharpness.** For $N=2h$ Alice reports the $X$ correction and Bob reports the $Z$-basis result, each using $2h$ bits. Score their XOR $z$ with centered sign $(-1)^{\sum_{i=1}^h z_{2i-1}z_{2i}}$. On one pair the four Walsh coefficients have magnitude $1/2$. On $h$ pairs the diagonal score has $L(G)=2^h$. This also illustrates why replacing $\sqrt{K}$ by a polynomial in the bit length would fail.

## 3. One defective factor in a coherent quantum input

The following estimate is about arbitrary effects. It allows spectator data in any fixed state, even entangled across the copies. Group the qubits as $m$ equal blocks plus these spectators. On one block take states $\sigma,\tau$, with Pauli expectations $s_P,t_P$. Suppose that for every $P$ either $s_P=t_P$ or $|s_P|\le q$, for some $0\le q<1$. Let $a_0$ be the expectation of $E$ on all $\sigma$ blocks, and $a_1$ its average on replacing **one** uniformly random block by $\tau$, retaining the same independent spectator state. Put $\Delta=|a_0-a_1|$.

**Lemma 2.** Put $r=(1+q)/2$. For every integer $d\ge1$ with $r(d+2)\le d+1$,
$$
 m\Delta\le 4d^2(1+L(E)r^{d+1})+2(d+1)r^d L(E).
 \tag{3}
$$
In particular if $r^d L(E)\le1$ and $d\ge2$, then $m\Delta\le10d^2$.

**Proof.** Take the expectation $f(p)$ on the product of $m$ copies of $(1-p)\sigma+p\tau$ with the fixed spectators. Then $0\le f\le1$ on $[0,1]$ and $f'(0)=m(a_1-a_0)$. Each Pauli term contributes its coefficient times a product of affine factors. On $[0,1/2]$ every changing factor has magnitude at most $r$ and derivative at most 2 in magnitude. Constant factors, including the spectator expectation, have magnitude at most one.

Delete terms with more than $d$ changing factors to obtain a polynomial $h$ of degree at most $d$. The discarded tail has uniform magnitude at most $L(E)r^{d+1}$ and derivative at zero of magnitude at most $2(d+1)r^d L(E)$, since $k r^{k-1}$ decreases for $k\ge d+1$. The endpoint polynomial inequality $|h'(0)|\le4d^2\max_{[0,1/2]}|h|$ now gives (3).

For completeness, on $[-1,1]$ interpolate at $x_j=\cos(j\pi/d)$ for $0\le j\le d$. The derivatives at 1 of the Lagrange cardinal polynomials have signs $(-1)^j$, by differentiating their factored forms (the first is positive). Their absolute sum equals the derivative at 1 of the interpolant of $(-1)^j$, namely $T_d'(1)=d^2$ for the Chebyshev polynomial $T_d(\cos\theta)=\cos(d\theta)$. Map $p$ to $1-4p$ for the stated factor. $\square$

**Copies.** If the condition holds on one copy then it holds with the same $q$ on $\sigma^{\otimes R},\tau^{\otimes R}$ for every $R$. Whenever a product of expectations changes there is a changed factor, and all other factors have magnitude at most one. Thus the bound applies when the same single defect is repeated in all copies. The estimate is independent of $R$. Permuting wires to group copies of one position together is harmless.

For $q\le2/3$, (1) allows $d=2b+6$, since $(5/6)^4<1/2$ implies $r^d 2^{b/2}\le1$ and $d\ge6$ gives the decreasing-tail condition. Thus
$$
 \Delta\le 10(2b+6)^2/m .
 \tag{4}
$$
For any fixed $0\le q<1$ use $d=\max\{2,\lceil 1/(1-r)\rceil,\lceil\log_{1/r}\max(1,L(E))\rceil\}$ in (3). Constant $\Delta>0$ forces $\log(1+L(E))=\Omega_q(\sqrt m)$.

## 4. Classification for tensor powers of a fixed projector

**Theorem 3.** Fix a nonzero projector $P$ on a constant number of qubits. Call it a stabilizer projector when its range is the common $+1$ space of commuting signed Pauli words, allowing the empty list. Consider testing $P^{\otimes m}$ with constant separation between all good states and states having a factor supported in $\ker P$, with any number $R\ge1$ of identical copies.

1. A stabilizer projector has an efficient ideal evaluation with $O(\log(m+2))$ question bits and one answer bit each. The rejection probability is zero on good inputs and at least $1/4$ on the orthogonal complement.
2. Otherwise each answer needs $\Omega_P(\sqrt m)$ bits. This holds already for one fixed pure good state to the $m$th power versus the average over single replacements by a fixed pure bad state, with the defect position shared by the $R$ copies.
3. For any fixed $0<\epsilon<1/2$ in the second case,
$$
 \min_{\substack{0\le F\le I\\ \|F-P^{\otimes m}\|\le\epsilon}}
       \log(1+L(F))=\Theta_{P,\epsilon}(\sqrt m).
 \tag{5}
$$
Here and below unmarked operator norms are spectral norms. For a stabilizer projector the exact tensor power has Pauli norm one. Indeed, the average over its signed stabilizer group is the projector, and distinct elements have distinct unsigned words since the group excludes $-I$.

**Proof of 1.** List $l$ commuting signed generators on all blocks. If $l=0$ accept. Choose a field of size $2^k\ge 2l$ with the smallest such $k\ge1$, and two independent uniform field elements $u,v$. In a binary basis take $c_j$ to be the binary inner product of $v$ with the coordinate vector of $u^j$, $0\le j<l$. Transmit the seeds to both players. On any nonzero binary syndrome $s$, the polynomial $\sum_j s_j u^j$ vanishes with probability at most $(l-1)/2^k$. Otherwise $c\cdot s$ is fair. The players evaluate the product of the selected signed generators. Bob measures the resulting Pauli and Alice gives the correction sign from the key. The referee tests the corrected sign including the known phase. This is a mixture of measurements diagonal in the joint syndrome decomposition, proving the bound on all states. A field representation can be found by enumerating monic binary polynomials of degree $k$ and trial dividing up to degree $\lfloor k/2\rfloor$, in polynomial time here. The same method works given polynomially many explicit commuting generators. Independent constant repetitions on one state are compatible since these observables commute.

**Proof of 2.** Collect all signed Paulis fixing $\operatorname{ran}P$ pointwise. They commute, since anticommuting words cannot fix a common nonzero vector. Their joint fixed space $C$ strictly contains $\operatorname{ran}P$ in the second case. Choose a unit vector $u$ in $\operatorname{ran}P$ lying in no Pauli eigenspace that fails to contain this whole range. The excluded proper subspaces are finite in number and cannot cover a complex vector space. Choose any unit $v\in C\cap\ker P$. If a Pauli has expectation of magnitude one on $u$, its signed version fixes $u$ and hence fixes $v$. The finitely many remaining expectations on $u$ have maximum magnitude strictly below one (use zero for an empty set). Lemma 2, its copies observation and (1) prove the claim.

**Proof of 3.** The preceding states give $\Delta\ge1-2\epsilon$ for any such $F$. For the upper bound take $m\ge2$, $J=\sum_j(I-P)_j$ and $Y=I+2(I-J)/(m-1)$. On the zero eigenspace of $J$, $Y$ equals $y_0=1+2/(m-1)$. Its remaining spectrum is in $[-1,1]$. Use
$$
 F=\left(T_d(Y)/T_d(y_0)\right)^2.
$$
For $z\ge0$, $T_d(1+z)\ge 1+d^2 z$ by the power series of $\cosh(d t)$ with $\cosh t=1+z$. Thus $d=\lceil\sqrt{(m-1)(\epsilon^{-1/2}-1)/2}\rceil$ suffices. The bound $L(Y)\le3+4(1+L(P))$ and the recurrence $T_{j+1}=2YT_j-T_{j-1}$ give $L(T_d(Y))\le(2L(Y)+1)^d$ by induction. This proves (5). The upper bound concerns operator approximation alone. It makes no assertion that the corresponding effects have an efficient short-answer implementation. $\square$

## 5. A unique coherent test state in a QMA-hard family

Here a small energy forces the added register close to a particular pure state. This avoids specifying an exponentially large family of classical inputs on which a compressor has to work.

### 5.1 The five-qubit calculation

Let $S$ project onto computational strings of weight at most one on five qubits. Let $T$ project onto Hadamard-basis strings of weight **different from three**. Put
$$
 u=\frac{1}{\sqrt6}\left(|00000\rangle+\sum_{j=1}^5|e_j\rangle\right),
 \quad v=\frac{|01\rangle-|10\rangle}{\sqrt2}
          \otimes\frac{|01\rangle-|10\rangle}{\sqrt2}\otimes|-\rangle .
$$
The simultaneous pass space is exactly $\mathbb C u$. Both tests annihilate $v$. On $u^\perp$ the product $ST$ has norm $\sqrt{5/8}$.

Indeed the six unnormalized Fourier amplitudes summed at label $y$ give $6-2|y|$. On the ordered basis $0,e_1,\ldots,e_5$ of $\operatorname{ran}S$, the matrix of $S(I-T)S$ is $(12I_6-2\mathbf 1\mathbf 1^\top)/32$. Its diagonal counts ten weight-three strings. Each off-diagonal is the sum of the character of a singleton or pair over those strings, equal to $-2$. Thus $STS$ has eigenvalue one once, and $5/8$ five times there. A singlet has weight one in either basis, giving the claims for $v$.

Every nonidentity Pauli on $u$ has expectation of magnitude at most $2/3$. For a pure phase $Z^z$ this follows from $(6-2|z|)/6$ with $|z|\ge1$. A nontrivial bit shift translates the six-point support to one meeting it in at most two points, even before phases. Hence (4) applies to this particular pair $u,v$.

### 5.2 Source and reduction

For the hardness input we use [Theorem 5.4 of the CCC 2026 paper](https://arxiv.org/pdf/2606.09588#page=24), only in the form that a uniform average $H_0$ of $M$ constant-local projection penalties, each diagonal in $Z$ or in $X$, is QMA-hard to distinguish at minimum energies $\le a$ and $\ge\beta$ with exponentially small $a$ and inverse-polynomial $\beta$. No particular locality integer is needed. The algebraic statements below hold independently of this external complexity theorem.

Let $P_Z,P_X$ be the projectors passing **all** checks in each respective basis, using identity for an empty layer. Let $t=\lceil1/\beta\rceil$, increasing it polynomially if desired. Set $Q_W=P_W^{\otimes t}$ for $W=Z,X$. With $m$ new five-qubit blocks define
$$
 B_Z=Q_Z\otimes S^{\otimes m},\qquad B_X=Q_X\otimes T^{\otimes m},
 \qquad A=(B_Z+B_X)/2,\qquad H=I-A .
 \tag{6}
$$
Thus one fair bit selects a global product-basis measurement with a polynomial-time classical predicate. The two terms of $H$ can have large support. Each pass predicate is a conjunction of constant-local checks. For $n_0$ original qubits take $m=t(n_0+M)$, so that $5m\le N=tn_0+5m\le6m$ total qubits and there are at most $2m$ checks in either conjunction. The explicit description and the number of qubits are polynomially related, using the ordinary explicit lists of checks.

**Lemma 4.** On YES instances $\lambda_{\min}(H)\le tMa/2$. On NO instances $\lambda_{\min}(H)\ge1/4$. For either type, with $U=I_{\rm data}\otimes(|u\rangle\langle u|)^{\otimes m}$,
$$
 H\ \succeq\ \tfrac1{10}(I-U).
 \tag{7}
$$

**Proof.** On YES take $t$ copies of a low-energy state and append $u^{\otimes m}$. In each basis the union bound over commuting checks bounds the sum of the two failure probabilities by $tMa$. On NO, $H_0\preceq (I-P_Z)+(I-P_X)$, since every local penalty is bounded by its layer failure projector. Consequently $\|P_Z+P_X\|\le2-\beta$. For projections $P,Q$ with at least one nonzero, $\|P+Q\|=1+\|PQ\|$. To see this, take the map $(x,y)\mapsto x+y$ from the direct sum of their ranges. Its two Gram operators are $P+Q$ and a block matrix with identity diagonal and adjoint off-diagonals of norm $\|PQ\|$. The block matrix has norm $1+\|PQ\|$ by a maximizing singular vector pair, or directly if the off-diagonals vanish. The both-zero case gives the same needed upper bounds separately. Therefore $\|B_Z B_X\|\le(1-\beta)^t\le e^{-1}<1/2$, giving the NO bound including entanglement between registers.

Both projections reduce the orthogonal splitting into $u$ and $u^\perp$ on each added block. In every sector with at least one $u^\perp$ factor, their product has norm at most $\sqrt{5/8}<4/5$. The projection bound there gives (7). $\square$

This is a constant-gap QMA-hard family and belongs to QMA by direct basis measurement, after the usual adjustment of fixed thresholds by repetition. The only additional preparation on the good branch is a tensor power of a fixed vector. It can be prepared to inverse-polynomial total error in polynomial time, for example by preparing a uniform superposition on six labels by heralded rejection from eight, then reversibly mapping into the six words. Failure after a polynomial cutoff can be made negligible.

### 5.3 What an answer compressor must lose

Let $R$ copies of the input register be available and let $\omega$ be **any** joint data state across these registers. Write $\rho_0(\omega)$ for $\omega$ with all new blocks in $u$. Write $\rho_j(\omega)$ for the same input with block $j$ in $v$ in every register. Here unit vectors used as states denote their rank-one projectors. Define
$$
 f_0(\omega)=\operatorname{Tr} E\rho_0(\omega),\qquad
 f_*(\omega)=m^{-1}\sum_{j=1}^m\operatorname{Tr} E\rho_j(\omega).
$$
Every register in every $\rho_j$, $j>0$, is supported in the energy-one space. Define $D_b=10(2b+6)^2/m$.

**Theorem 5.** For every teleportation strategy as in §2,
$$
 \sup_\omega |f_0(\omega)-f_*(\omega)|\le D_b .
 \tag{8}
$$
Equivalently the two effects induced on the entire joint data register differ in operator norm by at most $D_b$. The assertion also holds for an overall score mixing such tests with input-independent branches.

**Proof.** Apply (4) to $m$ groups of $R$ blocks with states $u^{\otimes R},v^{\otimes R}$ and spectators $\omega$. Constants are effects proportional to identity and may be included by convexity. The operator assertion follows by maximizing the absolute expectation of a Hermitian difference. $\square$

Here are three distinct uses of this result.

**Energy scoring, unconditional.** Even on a single YES instance, accepting one clean good state with probability $c$ and accepting its mean single-defect replacement with probability at most $s<c$ forces
$$
 b\ge \tfrac12\left(\sqrt{m(c-s)/10}-6\right).
 \tag{9}
$$
The same bound applies if one demands completeness on some sufficiently low-energy state and soundness on every energy-one input, up to the following error. For a joint state $\rho$ with sum of marginal energies at most $\epsilon$, the projection onto $U^{\otimes R}$ fails with probability at most $10\epsilon$ by (7) and the union bound. If $10\epsilon<1$, conditioning on success gives some $\rho_0(\omega)$ at trace distance at most $\sqrt{10\epsilon}$, by projecting a purification and tracing out its environment. Subtract this amount from $c$ in (9) when the remaining gap is positive. For polynomial $R$ the exponentially small YES energy suffices. In particular the proof allows one good quantum witness and arbitrary joint measurements on its copies.

**Decision with only a NO-instance soundness promise, conditional consequence.** Suppose a uniform polynomial-time construction solves the above promise family by games with known completeness and soundness thresholds $c,s$ and constant gap $c-s>0$. Assume the following properties of a designated implementation.

1. It can be run uniformly in quantum polynomial time given the instance and an arbitrary input for the §2 interface. All witness dependence enters through that input. It defines a legal strategy also on NO instances. It attains completeness on clean inputs, or with sum of energies $\epsilon=o(1)$ as above.
2. On YES instances the variation $\sup_{\omega,\omega'}|f_*(\omega)-f_*(\omega')|$ is at most $\eta$. For example, this holds with $\eta=0$ if the effect belongs to the unital algebra generated by the $2R$ copies of $B_Z,B_X$. Every generator vanishes on each defective input support, and every nonempty word therefore vanishes there. An operator norm error $\zeta$ from this algebra gives $\eta\le2\zeta$. This includes functions of the energies and ordered products of the global layer tests.

Then a quantum polynomial-time algorithm with no witness attains acceptance at least $c-\sqrt{10\epsilon}-D_b-\eta$ on YES, and at most $s$ on NO. It samples $j$ uniformly and runs both designated players and the referee on $\rho_j(\omega_{\rm easy})$ with all data qubits zero. The first inequality follows by (8) and assumption 2. The second follows from soundness against every strategy, applied to this legal one. All fixed-state preparations, coin sampling and circuit simulations may have negligible error. Thus for $b=o(\sqrt m)$ and $c-s-\eta$ bounded away from zero on the positive side, these hypotheses imply $\mathrm{QMA}=\mathrm{BQP}$. This argument needs no information about the value of the score on a failed layer. It even allows that value to depend arbitrarily on the instance.

**A necessary dependence on the data.** Equivalently, barring that collapse, a short-answer construction satisfying the other hypotheses must retain substantial dependence on the data on some YES instances even when both global checks certainly fail. Standard composition which drops the new blocks, or which directly accesses individual constraints, can violate assumption 2. The extra constraints are publicly recognizable. This is a limitation of transferring a scoring procedure, and supplies no hardness for recognizing the extra constraints.

## 6. A constant-local example for spectral amplification

There is a version acting directly on a local Hamiltonian before layer amplification. Let $0\le K\le I$ be a constant-local QMA-hard source as in §5.2. Take $m$ polynomially related to the source size, for example the source size plus two. On disjoint five-qubit blocks set $J=\sum_{i=1}^m (I-|u\rangle\langle u|)_i$ and
$$
 K'=\frac{K\otimes I+(I-K)\otimes J}{m},\qquad m\ge2 .
 \tag{10}
$$
This is still a polynomial list of constant-local terms. For $K$ an average of projections, expand $I-K$ as the average of their complements. The added projectors have rational entries. We do not require all terms in (10) to be diagonal in one of the two bases. In the sector $J=w$ an old eigenvalue $\lambda$ becomes
$$
 (\lambda+w(1-\lambda))/m .
$$
This is in $[0,1]$, the minimum is $\lambda_{\min}(K)/m$, and the entire $w=1$ sector has eigenvalue $1/m$. The promise gap remains inverse polynomial. All ground states have the new blocks clean whenever $\lambda_{\min}(K)<1$.

**Corollary 6.** Let $F$ be any effect obtained by joint scalar functional calculus of the $R$ separate copies of $K'$, with the scalar function allowed to depend on the full instance. Let $\alpha$ be its value on $(1/m,\ldots,1/m)$. Then
$$
 \|U^{\otimes R}(F-\alpha I)U^{\otimes R}\|\le 10d^2/m
$$
for every $d\ge 4$ with $(5/6)^d L(F)\le1$. In particular a fixed score difference between any clean input and this tuple costs $L(F)=\exp(\Omega(\sqrt m))$ or larger. An effect $E$ implementing such a score to operator error $\zeta$ obeys the same conclusion with $L(E)$ in the condition and $2\zeta$ added on the right. For a teleportation implementation one can use $d=2b+6$.

Indeed use (3) on the clean and defective inputs. The latter are entirely in the specified joint eigenspace. The same proof applies to arbitrary words and functional calculus in the individually padded operators obtained by replacing $K$ in (10) with any list of positive contractions on the data, since each acts as $I/m$ on a defective sector. In particular the decision simulation of §5.3 applies to a uniform spectral implementation with clean completeness even when no pointwise difference was promised. The corollary places no constraint on a procedure free to decode the padding and replace the proof before amplification.

**Explicit Pauli output.** Suppose a deterministic classical polynomial-time transformation of (10) outputs a polynomial list of Pauli coefficients for such an effect, high on some clean state in YES and bounded above by $s$ on every state in NO, with known thresholds separated by a constant. Its $L$ is polynomial since each coefficient of an effect has magnitude at most one. Take $d=O(\log m)$ in Corollary 6 with all input sizes polynomially related. The score on a product of zero data, clean blocks and a fixed common defect is then high on YES. It is low on NO. Each Pauli expectation factors into constant-size, exactly computable rational block expectations, giving a deterministic polynomial-time decision for polynomial-bit rational output. Hence this more restrictive transformation implies $\mathrm{QMA}=\mathrm P$ for promise problems under the source reductions. The argument allows small fixed approximation error as in the corollary with the corresponding loss of gap. A succinct formula of exponentially many coefficients without an evaluation algorithm is outside this deduction.

## 7. An unpadded bound for two repeated layers

For a Boolean acceptance set $F_W\subseteq\mathbb F_2^n$, write $P_W$ for its diagonal projector in basis $W$. Let
$$
 A_t=(P_Z^{\otimes t}+P_X^{\otimes t})/2 .
$$
An affine set here includes the empty set by convention. No promise of locality or efficient recognition of $F_W$ is needed for the lower bound.

**Theorem 7.** If either acceptance set is nonaffine, an ideal teleportation implementation reproducing $\operatorname{Tr}(A_t\rho)$ within additive $\epsilon<1/4$ on every input needs
$$
 \log_2\min(K_A,K_B)\ \ge\
 t\left[1-h_2(3/4-\epsilon)\right].
 \tag{11}
$$
Here $h_2$ is binary entropy in bits. Even the pure basis inputs in the proof suffice, and the implementation may take $R$ identical copies. If both sets are given by affine equations, logarithmic questions and constant answers suffice for any fixed positive accuracy in the ideal model. For exact evaluation the nonaffine case also satisfies
$$
 \sqrt{\min(K_A,K_B)}\ \ge\ (3/2)^t-(3/4)^t .
 \tag{12}
$$

**Proof.** Suppose $F_Z$ is nonaffine. There are $a,b,c\in F_Z$ with $a+b+c\notin F_Z$, because otherwise translation by any member would give a linear subspace. Consequently $z(h,k)=a+h(b+a)+k(c+a)$ is an affine plane on which precisely the label $11$ fails. On tensor products of these basis states the target score is
$$
 \frac12\prod_{i=1}^t(1-h_i k_i)+\frac12\left(|F_X|/2^n\right)^t .
 \tag{13}
$$
The constant term uses mutual unbiasedness. Accuracy is required only on the *averaged* test, with no guarantee about the two conditional scores.

Take a uniform $t$-bit string $x$ on one side and index $j$ on the other. Set $h=x,k=e_j$. The logical input label is a sum $l(x)+r(j)$ of two binary strings, duplicated across copies if needed. Use public random strings $s,z'$ on the full register. The key holder takes bit mask $s+l(x)$ and phase mask $z'$, while the state holder prepares the computational basis string $s+r(j)$. These are distributed exactly as in §2, since phases on the basis input are irrelevant. The roles of $l,r$ can be interchanged so either player can hold $x$. For the $X$ case exchange bases and the two types of correction bits. The simulation is valid with arbitrary local measurements. It uses precisely the random-mask INDEX idea of [PC-11168, Theorem 5](https://github.com/H-Freax/physics-commons-submissions/blob/8a07cfe97f86cf05cf5193a1c012765a21db3bb5/PC-11168/submission/solution.md).

Let the side with $x$ transmit its answer $M$ to the index side, which simulates the referee and both questions using public coins. Guess zero on acceptance. By (13), for each index the success probability averaged over the string is at least $3/4-\epsilon$. To detail the [information causality bound](https://arxiv.org/abs/0905.2292), let $B$ include the receiver's share before decoding with $j$, and $C$ all public coins. The receiver may postpone its local operations. No signalling gives $I(x:BC)=0$. Thus
$$
 \log_2 |{\cal M}|\ge H(M)\ge I(x:M\mid BC)
 = I(x:MBC)\ge\sum_i I(x_i:MBC)
 \ge t(1-h_2(3/4-\epsilon)).
$$
The second inequality uses nonnegative conditional entropy of a classical message given quantum information. The penultimate follows from independence and strong subadditivity, and the last from decoding with each fixed index and the binary error bound. This proves (11) in both directions.

For (12), restricting a Pauli expectation to basis vectors with affine labels gives zero or a signed character, including duplicated labels. The Walsh coefficient sum of a restricted function is therefore at most the original Pauli coefficient sum by the triangle inequality. The nonconstant part of the centered score in (13) has coefficient mass $(3/2)^t-(3/4)^t$, because the one-block indicator has magnitudes $3/4,1/4,1/4,1/4$. Apply (1).

For the upper bound sample $W$ fairly and test membership in $F_W^t$ by the syndrome method in §4. Reject identically for the empty set. Repeating a constant number $k$ of independent fingerprints on the same commuting measurements makes the error at most $(3/4)^k$ on every failing syndrome. This is also an operator bound after averaging the bases. In this upper bound the referee may reveal the basis and parity seeds to both players. It does not enforce honest reporting of these parities. $\square$

Theorem 7 extends the earlier classical clause example to the full sum of the two effects and classifies this ideal evaluation task for fixed accuracy below $1/4$ given explicit equations on the affine side. It does not imply that the QMA decision problem requires evaluating (13). The witness in §5 is chosen specifically to give a different obstruction which works with one pure good input.

### 7.1 Two different costs on the same QMA-hard family

**Corollary 8.** On the YES instances of (6) of sufficiently large size, fix $0<\epsilon<1/4$. The optimal cost in *each* answer for uniform additive $\epsilon$ evaluation is $\Theta(N)$, whereas
$$
  \min_{\substack{0\le F\le I\\ \|F-A\|\le\epsilon}}
  \log(1+L(F))=\Theta(\sqrt N).
  \tag{14}
$$
The first statement allows any number of copies. The second is about ordinary single-register operator approximation. Thus (1) can certify a growing answer cost here, but applying (1) to the smallest approximate Pauli norm alone misses a quadratic factor in bits.

**Proof.** There exists a computational basis string passing the $Z$ data layer, since otherwise the maximum score is at most $1/2$. Fix one such string, and take the first two computational bits of each added block freely with the other three zero. The $Z$ conjunction accepts exactly when no pair is $11$. The $X$ diagonal contribution on these input states is constant. The proof of (11) now applies with $m$ in place of $t$. Full reporting of the correction and measurement strings attains $O(N)$ bits on each side with one basis question.

For (14), Lemma 4 supplies a clean state with score at least $1-tMa/2$ and the mean defective state has score zero. Lemma 2 applied to $F$ gives the lower bound with $\Delta\ge1-tMa/2-2\epsilon$. For the upper bound separately replace each conjunction by the squared Chebyshev filter of §4, now with $J$ the sum of its $l$ commuting local penalties. Each $J$ has integer spectrum in $[0,l]$ and its kernel is precisely the conjunction. If $l\le1$ use the exact effect. Otherwise each penalty has bounded Pauli norm since its locality is constant, so $L(J)=O(l)$, $L(Y)=O(1)$ and degree $O(\sqrt l)$ suffices at fixed error. Average the two resulting effects. Convexity bounds the operator error by $\epsilon$ and the Pauli norm by $\exp(O(\sqrt m))$ since $l\le2m$. $\square$

## 8. Limits and verification

The hypotheses separate three questions. Reproducing a particular quantum measurement on arbitrary inputs is covered by §§4 and 7. Keeping a constant low versus high energy score on a particular family, including on YES instances, is covered by §5.3. An existential game reduction only promising soundness on NO instances is covered there **only** under the stated implementation and defective-input variation assumptions. In particular neither an arbitrary witness-dependent auxiliary state nor a general quantum preprocessing channel is subject to (1) on the original witness. For example an unrestricted joint preparation could evaluate the known extra tests before splitting the registers. The assumptions cannot be inferred from message length alone.

The companion verifier performs exact finite checks of the Pauli expansion and its sharp case, the block Gram matrix, both pass and fail vectors, the derivative estimate on explicit polynomials, the spectral sectors, the affine-plane reduction and the syndrome construction. It also rejects intentionally false variants. The universal estimates, entropy inequalities and complexity reductions are mathematical arguments above, with the source hardness theorem specified in §5.2. The finite computations do not decide the open conjecture.
