# Classical certificates and a gate-count threshold for nearly sparse quantum computation

**Physics Commons [PC-6568](https://openrsi.foundation/openrsi-physics/commons/p/PC-006568/) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

We give an oracle-free restriction of the BQP versus NP question with a dichotomy in the exponent of the gate count. With $T$ elementary gates, require at every step squared distance $O(T^{-\beta})$ from a product vector supported on the same four computational strings throughout. For $\beta\ge 1$ the resulting class is P. For every fixed $0\le\beta<1$ it is BQP, even with one final measurement and a fixed finite gate set. The upper bound actually allows a **sum** of $O(\log n)$ of the true probabilities outside the best polynomial-size supports, with no product restriction or knowledge of the supports. We also give NP certificates when this sum is small only at specified checkpoints and the intervening evolutions satisfy a columnwise approximate stabilizer rank condition on members. A family of examples shows why norm approximation by frequent coordinate truncation can fail just beyond logarithmic total weight.

These are statements about total languages. In particular, extending the NP conclusion to even one of the four-string regimes with exponent strictly below one would settle the full containment question. The paper proves neither that extension nor a separation.

## 1. Model and statements

A deterministic polynomial-time generator on input $x$, of length $n$, prints a unitary circuit starting in $|0^q\rangle$, with $q$ qubits, $T\ge1$ gates, and a designated output bit. Both $q$ and $T$ are polynomially bounded in $n+2$. A final measurement accepts on 1 with probability $p$, with $p\ge 2/3$ on members and $p\le 1/3$ on nonmembers. There is no promise on strings. Input specialization is the usual equivalent uniform convention. A length-uniform circuit can have its classical input hardwired, and polynomial-time generation from the input can conversely be performed by a uniform computer before running the circuit. The structural restrictions below concern the printed gates.

Use a fixed bounded-arity alphabet over $F=\mathbb Q(i,\sqrt 2)$, containing Hadamard, the $\pi/8$ gate and its inverse, CNOT, reversible Boolean gates including Toffoli, $S=\mathrm{diag}(1,i)$ and basic Pauli gates, CZ, and single-control versions of the standard source gates $H,\mathrm{CNOT},T_{\pi/8}^{\pm1},X,Z$. This is a finite choice. All gates implementing controls and auxiliary computations are counted. In the compilation theorem the source uses the indicated standard source gates. They suffice for BQP by the usual finite universal gate convention, with prior amplification and compilation if needed.

Write $\psi_t$ for the exact unit vector just after gate $t$. For an integer $r\ge1$, define

$$
 b_r(u)=\min_{|J|\le r}\sum_{z\notin J}|u_z|^2,
 \qquad B_r=\sum_{t=1}^{T-1} b_r(\psi_t).
$$

The support may change at every step. When specifying a fixed four-string space we mean that all but two designated qubits are zero, with idle qubits added if necessary. Define $\mathcal C_\beta$ by requiring at every $0\le t\le T$ a normalized product vector $f_t$ in this space with $\|\psi_t-f_t\|^2\le C T^{-\beta}$ for one family constant $C$. Its factors and overall phase may depend on $x,t$ and need not be supplied.

**Theorem 1 (simulation).** Given a bound $B\ge B_r$, deterministic decision takes $\mathrm{poly}(q,T,r)\,2^{O(B+1)}$ time, using an integer ceiling of the bound capped at $T$. In particular $B_r=O(\log(n+2))$ for polynomial $r$ suffices for P. The bound is on the true computation, even if there are rare times when it is almost completely delocalized.

**Theorem 2 (verification).** One can charge the sum only at specified checkpoints, allowing arbitrarily long intervals. A sufficient additional hypothesis for NP is polynomial approximate stabilizer rank, to a specified inverse-polynomial accuracy, along short groups of intervals started on basis strings, on members only. Section 3 states the exact quantifiers and gives the verifier. With the rank condition on both sides the language is in $\mathrm{NP}\cap\mathrm{coNP}$.

**Theorem 3 (coherent compilation).** From a circuit of size and width bounded by $L$ and an integer $k\ge1024$, one can construct a circuit of $O(k^2(L+\mathrm{polylog}\, k))$ gates, with a single final readout and the same bounded-error decision, such that $\|\psi_t-f_t\|\le16/k$ at **every elementary gate**. In particular,

$$
\boxed{\quad
\mathcal C_\beta=
\begin{cases}
 \mathrm{BQP} & 0\le\beta<1,\\
 \mathrm P & \beta\ge1 .
\end{cases}\quad}
$$

This dichotomy also holds if the condition defining $\mathcal C_\beta$ is relaxed to $b_{r(n)}(\psi_t)=O(T^{-\beta})$ for some polynomial $r$. It describes two class equalities without presuming that P and BQP differ.

**Proposition 4 (limitation).** At a superlogarithmic budget one can lose a constant in final-state norm under *any* strategy of polynomial-support coordinate deletions with at most logarithmic gaps, even on a simple family admitting the certificates of Theorem 2. This is a lower bound for a simulation method.

## 2. A squared-error estimate and shifted checkpoints

Fix a polynomially known $r$ (or a parameter for Theorem 1). Set

$$
 H_*=2^{\lceil\log_2(2^{16} r(T+1))\rceil},\quad
 \eta=1/H_*,\quad K=4H_*^2,\quad
 \delta=1/(2^{16}(T+1)).
$$

Let $P_\eta y$ keep exactly the coordinates of modulus **strictly greater** than $\eta$ with their amplitudes unchanged. It is essential here to leave the vector unnormalized. For a unit target $u$,

$$
 \|P_\eta y-u\|^2\le \|y-u\|^2+b_r(u)+2\sqrt r\,\eta. \tag{1}
$$

Indeed let $D$ be the deleted coordinates and $J$ a best $r$-set for $u$. The change on $D\setminus J$ is at most $\|u_{J^c}\|^2$ because the old squared error there was nonnegative. On $D\cap J$ the change is $2\operatorname{Re}\langle y_{D\cap J},u_{D\cap J}\rangle-\|y_{D\cap J}\|^2\le2\sqrt r\,\eta$. In particular a deletion need not have small norm relative to the previous state. Equation (1) charges **probability**, avoiding the sum of square roots of tail probabilities.

Consider a run starting at $|0^q\rangle$, applying each gate to the current vector up to a local vector error at most $\delta$, and truncating at selected internal endpoints. No vector norm exceeds $1+T\delta<2$, by unitarity and contractivity in norm of deletion. Each truncated support has size at most $K$. A gate defect adds at most $5\delta$ to the squared error by the triangle inequality, since the pre-defect error is at most $2+T\delta$. Thus for a set $I$ of selected times and final vector $v$,

$$
 \|v-\psi_T\|^2\le \sum_{t\in I} b_r(\psi_t)
            + 2T\sqrt r\,\eta + 5T\delta. \tag{2}
$$

If the selected sum is at most $2^{-12}$, the right side is less than $2^{-10}$. For the acceptance projector $E$, the unnormalized score $\|Ev\|^2$ differs from $p$ by at most $(\|v\|+1)\|v-\psi_T\|<3/32<1/6$. A threshold of $1/2$ therefore gives the correct answer.

Let the checkpoint list be $0=t_0<t_1<\cdots<t_m=T$. Take $\ell\ge1$ with

$$
 \sum_{j=1}^{m-1} b_r(\psi_{t_j})\le \ell/2^{14}. \tag{3}
$$

Run once for each residue modulo $\ell$, truncating exactly at internal checkpoints with that index residue. Every internal checkpoint is charged once. At most a quarter of the residues can have a sum exceeding $2^{-12}$. Hence the strict majority gives the correct answer for **every** choice of allowed gate defects in all the runs. Empty residues simply make a run without truncations. Successive endpoints in a run span at most $\ell$ checkpoint intervals, including the first and last spans.

For Theorem 1 use every gate as a checkpoint, choose $\ell=\max(1,2^{14}\lceil\min(B,T)\rceil)$, and apply gates exactly. A gate of arity at most $a$ multiplies support size by at most $2^a$. At most $K2^{a\min(\ell,T)}$ entries are needed in any run. Sorted lists suffice. All comparisons can use squared moduli in $\mathbb Q(\sqrt2)$ with signs determined by rational comparisons and squaring when needed. A fixed common denominator per gate and the bounded expansion factor give $O(T+1)$ bits per field coordinate, up to fixed constants, since deletion merely sets entries to zero. This proves the time bound. For a language with a logarithmic budget one can hardwire a polynomial upper bound for $r$ and a constant in the logarithmic bound. No test of (3) is required.

## 3. Classical witnesses across long intervals

Here is the precise version of Theorem 2. Assume $r$, a checkpoint list and $\ell$ are polynomial-time specified, with $r$ polynomially bounded and $\ell=O(\log(n+2))$. Require (3) for **all inputs**. Use the following normalized-state approximation measure. An atom is the unnormalized vector with entries

$$
 1_{z\in V}\ i^{c+\sum_j a_j z_j + 2\sum_{j<h} d_{jh} z_j z_h},
$$

where $V$ is specified by affine binary equations, linear coefficients and the constant are modulo four, and $d_{jh}$ are binary. These are affine-quadratic stabilizer descriptions, with zero vectors dispensable. Rank at accuracy $\rho$ means that the distance to the span of that many atoms is at most $\rho$ in Euclidean norm.

For **each member**, every checkpoint start $t_j$ with $j<m$, every computational basis state $|z\rangle$, and every gate prefix from that start through any time $s$ satisfying $t_j<s\le t_{\min(m,j+\ell)}$, suppose that

$$
 G_s\cdots G_{t_j+1}|z\rangle
 \quad\text{has rank at most }R\text{ at accuracy }\quad
 \rho=\frac{\delta}{4H_*(T+1)}. \tag{4}
$$

Here $R$ is a common polynomial bound. No algorithm to find the atoms is assumed. The prefixes in (4) start afresh from columns. An assumption only about the trajectory from the original input would not justify restarting at a truncated vector.

**Verifier.** For each run in Section 2, the witness lists at most $KR$ atoms at each gate. Use at most $q$ independent equations per nonempty affine support, which suffices by binary row reduction. Given the current vector $v$, the verifier computes the orthogonal projection $y$ of $G_s v$ onto the specified span. It rejects the entire witness if $\|y-G_s v\|^2>\delta^2$. It uses $y$ as the next vector, except at a selected internal endpoint where it uses $P_\eta y$. At the end of each run it scores the output projector, and accepts exactly for a strict majority of positive runs. It enforces the size bounds and rejects invalid encodings.

**Soundness.** Any witness passing the local checks gives the defects allowed in (2). By (3) a nonmember has a strict majority of negative runs, regardless of ranks and even for adversarially chosen spans.

**Completeness.** At the beginning of a span between two successive truncations (including the outer boundaries), the actual verifier vector $v_0$ has at most $K$ entries and norm below two. Its coefficient $\ell_1$ norm is at most $2\sqrt K=4H_*$. At each prefix of this span choose the union of the atom lists in (4) for those entries. The exact evolution from $v_0$ then has distance at most $4H_*\rho=\delta/(T+1)$ from that span of atoms. At the $h$-th gate after the restart, projection contractivity and the triangle inequality bound the verifier's distance from this exact evolution by $h\delta/(T+1)$, inductively starting at zero. The distance of the pre-projection vector to the listed span is at most the preceding error plus $\delta/(T+1)$, so the local check passes. The argument restarts after each deletion. These lists exist successively without circularity because the restart vector has already been fixed. Now (2) and (3) give acceptance. If (4) holds for both outcomes, reverse the majority test to certify nonmembership as well, still rejecting malformed and locally invalid witnesses.

**Polynomial implementation.** We give details because exponentially many tiny amplitudes and ill-conditioned atom lists could otherwise be obstacles.

1. Inner products of atoms, including restriction to any output prefix, reduce by binary elimination to sums of $i^{Q}$ over free bits, with $Q$ still of the displayed type. XOR of bits lifted modulo four retains linear terms and twice pair terms, and in the quadratic terms it suffices to substitute modulo two. Inconsistent constraints give zero. For an elimination variable $u$, write the exponent as $Q_0+a u+2uL$ with $L$ a binary linear form. For even $a$, summation gives twice the indicator of $L=a/2\pmod2$, an affine restriction. For odd $a$ it gives $(1+i^a)i^{-aL}$. This removes a variable each time with polynomial arithmetic. Local gate matrix elements between atoms are computed by summing over constantly many local input and output assignments with spectator bits identified. Basis strings are singleton atoms.
2. Remove dependent columns by exact Gram elimination. For the remaining column matrix $M$ use coefficients $(M^*M)^{-1}M^*G_s v$ and the Pythagorean identity to check the lost squared norm. Empty spans yield zero. The algorithm uses $F$ throughout. Each fixed transition between two lists has polynomial-bit entries by the determinant bound on minors of polynomial-size matrices with entries of $O(q+1)$ bits, after clearing the fixed gate denominators. One may use a common denominator per transition, by taking the product of its polynomially many denominators. Across $T$ transitions the bit sizes add, plus the logarithms of the summation widths and fixed field multiplication constants. For deletion the transition to retained coordinates is just evaluation of the atom list there. Thus all exact computations have polynomial bit complexity even in the absence of a conditioning bound.
3. To find $P_\eta y$, compute the squared mass under a prefix by restricted inner products. Descend to its children only if the mass exceeds $\eta^2$. At each depth there are at most $K$ such disjoint prefixes because $\|y\|<2$. At full depth evaluate the retained amplitudes exactly. This takes polynomial time without enumerating the full support. The final score is also a restricted inner product.

This proves Theorem 2. It covers, for example, long blocks whose columns spread over exponentially many strings before recombining. The verifier requires neither a promised stabilizer decomposition algorithm nor an oracle for its correctness.

## 4. A coherent compilation with one final measurement

The main issue is to convert the probability of a computation into a **relative phase** while only a small amplitude enters the work register. Repeating a rare-event experiment and externally estimating its probability would change the model. We instead protect the initial work vector with a reflection and use two opposite phases on an auxiliary qubit. The proof controls powers of the resulting unitary by exhibiting one approximate eigenvector for each sign.

### 4.1 One cycle

Let $C$ denote the source unitary, $g=|0\cdots0\rangle$ its input, $Z_o$ Pauli $Z$ on its output, and put

$$
 A=C^*Z_o C,\quad \mu=\langle g,Ag\rangle=1-2p,\quad
 P=gg^*,\quad Q=I-P,\quad D=2P-I.
$$

Thus $A=A^*$ and $A^2=I$. Use a readout qubit initially in $|+\rangle$ and a probe initially in $|0\rangle$. Put $s=1/k$, $c=\sqrt{1-s^2}$ and $R=\left(\begin{smallmatrix}c&-s\\s&c\end{smallmatrix}\right)$. Each cycle does the following.

1. Apply $R$ to the probe.
2. Apply $D$ to work when the probe is zero, and $A$ to work when it is one.
3. Apply $S$ to the probe and CZ between probe and readout.

On the readout basis state with $Z$-eigenvalue $\sigma=\pm1$ the cycle on the two probe sectors is

$$
 U_\sigma=\begin{pmatrix}D&0\\0&B\end{pmatrix}
          \begin{pmatrix}cI&-sI\\sI&cI\end{pmatrix},
 \qquad B=i\sigma A. \tag{5}
$$

Here $B^2=-I$ and $B$ denotes an operator, independently of the budget of Section 2. Repeat for $M=2k^2$ cycles.

### 4.2 An explicit residual estimate

Write $e=(g,0)$ and

$$
 \gamma=i\sigma\mu/2,\quad w=(B-I)g/2,\quad h=Qw/2,\quad
 v=(g+s^2h,sw),\quad \lambda=\exp(-\gamma s^2).
$$

We have $B(g+w)=w$, $Pw=(\gamma-1/2)g$, $Dw=(\gamma-1/2)g-2h$, $Dh=-h$, $\|w\|\le1$, $\|h\|\le1/2$. These give the two components of $U_\sigma v-\lambda v$ exactly as

$$
 \begin{aligned}
 &(c-s^2(\gamma-1/2)-\lambda)g + s^2(2-c-\lambda)h,\\
 &s\big[s^2Bh+(c-1)Bw+(1-\lambda)w\big].
 \end{aligned} \tag{6}
$$

For $0<s\le1/2$, $1-c\le s^2$, $|c-1+s^2/2|=(1-c)^2/2\le s^4/2$. The integral remainder for a pure imaginary exponential gives $|1-\lambda|\le s^2/2$ and $|\lambda-1+\gamma s^2|\le s^4/8$. The scalar on $g$ in (6) is $(c-1+s^2/2)-(\lambda-1+\gamma s^2)$, so its order-$s^2$ term vanishes. Hence the top norm is at most $(1/2+1/8+3/4)s^4\le2s^4$ and the bottom at most $2s^3$. The total defect is at most $3s^3$. Since $\|v-e\|\le5s/4$, unitarity and telescoping give, for every $0\le j\le M$,

$$
 \|U_\sigma^j e-\lambda^j e\|
 \le 2\|v-e\|+3js^3\le 9s. \tag{7}
$$

The error estimate holds for the superposition of the two signs by orthogonality. At the end the ideal readout is

$$
 u_M=\frac{e^{-i\mu}|0\rangle+e^{i\mu}|1\rangle}{\sqrt2},
$$

tensored with $e$. At earlier cycle boundaries use $u_j$ with $\mu$ replaced by $j\mu/(2k^2)$.

### 4.3 Finite gates and intermediate states

Use the constructive single-qubit Solovay–Kitaev theorem [1] to synthesize $R$ to operator error at most $s^4$ up to a global phase, with $\mathrm{polylog}\,k$ single-qubit gates. The target entries are efficiently computable to the needed precision. The rotation is **unconditional**, so the common phase can be absorbed into the product comparator. Up to any cycle boundary the additional error is at most $Ms^4=2s^2\le s$. Thus the boundary error is at most $10s$.

During a synthesis prefix apply that same prefix to the probe of the boundary comparator. It stays a product, supported in the same four strings, even when a partial rotation is large. At the end of synthesis, returning the comparator's probe to zero costs at most $\|R|0\rangle-|0\rangle\|+s^4\le 2s+s^4$ with phases aligned. All remaining elementary gates of that cycle can be chosen to fix the readout tensored with zero probe, work and scratch pointwise.

* Implement $A$ by the controlled source gates, controlled $Z_o$ and controlled inverse gates, in chronological order $C,Z_o,C^*$.
* For $D$ compute the OR of the work bits reversibly into fresh scratch using $a\lor b=a\oplus b\oplus ab$ with CNOT and Toffoli, accumulating prefix ORs. Every such gate fixes zero data with zero scratch. Apply $Z$ to the flag and CZ from probe to flag to phase just the nonzero work in the zero-probe sector. Uncompute the flags. A single work bit can serve directly as flag. This uses $O(L)$ gates and returns the scratch exactly to zero.
* Probe $S$ and CZ also fix that comparator.

Consequently at every gate there is a normalized product comparator on the same four strings within $16s$, including readout preparation and the final single-qubit measurement basis change. This proof uses the extra $2s+s^4$ only within a cycle, restarting (7) at the next boundary. The gates after $R$ cost $O(L)$ per cycle. The generator runs in polynomial time for polynomial $k$.

### 4.4 Gap and exponents

Accept on the $-1$ outcome of Pauli $Y$ on the readout (apply $S^*$ then Hadamard and accept on 1). The ideal amplitude on 1 is $(e^{-i\mu}+i e^{i\mu})/2$, giving probability $(1-\sin(2\mu))/2$. For $2/3\le x\le2$ we have $\sin x\ge x-x^3/6\ge1/2$, by the alternating series and concavity of the cubic on this interval. Thus the ideal acceptance is at least $3/4$ on members and at most $1/4$ on nonmembers. The change is at most $32/k\le1/32$ by the two-vector norm bound. This proves the compilation assertion directly for a source with the stated gap.

For fixed $0\le\beta<1$ take a polynomial bound $L\ge n+2$ for source size and width and choose $k=1024 L^d$ for a positive integer $d$ with $2d(1-\beta)\ge\beta$. Then $T=O(k^2 L)$, so $256T^\beta/k^2=O(1)$. This proves the BQP inclusion in $\mathcal C_\beta$. Conversely all these circuits are ordinary BQP computations. For $\beta\ge1$, $B_4\le CT^{1-\beta}=O(1)$, and Theorem 1 applies. Every P language admits such circuits, for example by generating its answer and printing a basis-state computation. The same implications use only the relaxed best-support condition on the simulation side. This proves Theorem 3.

For a concrete reformulation of PC-6568, even the statement $\mathcal C_{99/100}\subseteq\mathrm{NP}$ is equivalent to $\mathrm{BQP}\subseteq\mathrm{NP}$. Conversely, if a total BQP language lies outside NP, then for **every** uniform deciding family and every polynomial $r$, $B_r/\log(n+2)$ is unbounded over the inputs. Yet such a language would also have the near-product circuits just constructed. There is no assertion about a sharp class boundary for budgets between logarithmic and polynomial growth.

## 5. A limitation of coordinate deletion

Take any polynomial-time specified integer $d=d(n)=\omega(\log(n+2))$ bounded by a polynomial, and $k=n+1024$. Use $d$ work bits, one probe, and a readout starting in $|0\rangle$. Use the same synthesized rotation, $s$, and $M$ as in Section 4. In each cycle rotate the probe, then, controlled on probe 1, do the following in order.

* Apply Hadamards to the $d$ work bits, one at a time.
* Apply $J=XZ=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$ to the readout, using controlled $Z$ then controlled $X$.
* Undo the work Hadamards.

At cycle boundaries work is exactly zero. In the two orthogonal eigenspaces of $J$ this is (5) with one-dimensional work, $D=A=1$ and signs $\pm1$. Estimate (7) with synthesis gives boundary error at most $10s$ from the trajectory with readout $\exp(-js^2J/2)|0\rangle$ and zero probe and work. In particular final readout-1 norm is at least $\sin(1)-10s\ge5/6-10s$, enough for acceptance probability greater than $2/3$. The example can decide the all-strings language.

Write $a_j$ for the active probe probability just after rotation in cycle $j$. It is at most $(10s+s+s^4)^2\le144s^2$. During synthesis the true state has support at most four. At all other gates the weight outside the four strings is at most $a_j$. Thus $B_4=O(d)$. In fact it is $\Theta(d)$.

To see the lower bound, compare to the circuit with $-J$ in place of $J$. This is conjugation of the full cycles by readout $Z$, so both active probabilities coincide. At the middle operation the absolute change in the complex inner product between the runs is at most $2a_j$ by Cauchy–Schwarz, since $J^*(-J)=-I$ on the active sector and the inactive sector is unchanged. All common unitaries preserve the inner product. The final vectors have distance at least $2\sin(1)-20s>1$, and therefore $4\sum_j a_j\ge\|\psi_{\rm final}^{+}-\psi_{\rm final}^{-}\|^2>1$. After $h\ge3$ of the forward Hadamards each active coordinate has weight at most $a_j2^{-h}$, so even the best four strings leave at least $a_j/2$ outside. Summing proves the lower bound.

Now consider any simulation that applies the actual gates to its vector and intersperses arbitrary coordinate projections onto at most $K'=\mathrm{poly}(n+2)$ strings, leaving the surviving coefficients unchanged. Suppose gaps between projections, counting also the initial and final endpoints, are at most $b=O(\log(n+2))$ gates. The simulation starts at the correct basis vector. The supports may be adaptive and need not follow any threshold rule.

Freeze the realized masks and compare to a reference run with those same masks and one extra deletion of the whole active sector in each cycle, just after a mask following at least $d-b$ forward Hadamards and before $J$. Such a mask exists for large $n$ by the gap bound. The reference begins each cycle with zero work and readout bit zero, meaning its support lies there. During the forward Hadamards each active coordinate has modulus at most $2^{-h/2}$ after $h$ gates. There is only one path to each work prefix since each new bit starts zero, and masks simply remove paths. Therefore the extra deletion costs at most $\sqrt{K'}2^{-(d-b)/2}$ in norm. The reference never transfers amplitude to readout 1, because the active sector has been deleted before every controlled $J$. Gate unitarity and mask contractivity bound the difference between the two simulated final vectors by

$$
 M\sqrt{K'}\,2^{-(d-b)/2}=o(1).
$$

The simulated readout-1 norm is thus $o(1)$, in contrast with the true constant lower bound. This proves Proposition 4 for arbitrary such coordinate projections. Renormalizing a tiny surviving vector or using a different representation is outside this norm-approximation claim.

With one checkpoint per cycle we have zero checkpoint tail. For $\ell=1$, starting from *any* basis column, a prefix of a cycle is a sum of at most two atoms up to scalar coefficients. The rotation creates two probe terms and the subsequent controlled gates give basis strings or products with Hadamard-transformed bits in each term. Hence Theorem 2 applies with $r=4$ and $R=2$. This exhibits a single family where the stated frequent deletion method fails and the longer interval certificate succeeds.

## 6. Relation to prior work and scope

* The rare active branch in [2, Sec. III, Observation 1] gives universality with little entanglement by estimating a probability scaled down by the branch weight over repeated experiments. Here a phase accumulates coherently in one circuit with a constant final decision gap. We bound the tail in terms of the **total elementary gate count** and obtain a converse simulation at the critical power.
* Sparse-output algorithms in [3] concern particular circuit families and output distributions. Truncated sparse-state simulation itself is established, for example [4]. Our simulation argument uses the exact path's cumulative best-support error, deletion without rescaling, and a majority over shifted schedules. It does not assume that a peaked output ensures small intermediate tails.
* The affine-quadratic description and low-rank stabilizer methods draw on [5,6]. The use here is to certify adaptively restarted intervals with a check against every fraudulent list of spans. The residual estimate in Section 4 also has a conceptual relation to charging the squared amplitude that uses an operation in quantum query complexity [7]. The source circuit here is given explicitly, and all its controlled gates are counted.
* The computation between sparse cuts in [9] uses a shallower quantum device. Its approximate computational-basis rank at tolerance $\epsilon$ corresponds to asking how small $r$ can be with $b_r\le\epsilon$ when tolerance denotes infidelity. Theorem 2 uses a deterministic classical verifier. In [10, Theorem 25] a different restriction on intermediate state trees leads to a third-level polynomial-hierarchy simulation using approximate counting. Our certificate uses the exact inner products available in a more specialized representation. We claim no inclusion between these structural restrictions.
* Oracle separations such as [8] do not give an unrelativized counterexample. None of the arguments use such a separation. The rank and cumulative-tail hypotheses remain genuine restrictions. There is no proof they hold for an arbitrary BQP language in an appropriate representation.

### References

1. [The Solovay–Kitaev algorithm](https://arxiv.org/abs/quant-ph/0505030).
2. [Universal quantum computation with little entanglement](https://arxiv.org/pdf/1204.3107), Sec. III.
3. [Simulating Quantum Circuits with Sparse Output Distributions](https://arxiv.org/abs/1310.6749).
4. [A Sparse and Truncated State Vector Simulator for Peaked Circuits](https://arxiv.org/abs/2607.07816), Sec. IV.
5. [The Clifford group, stabilizer states, and linear and quadratic operations over GF(2)](https://arxiv.org/abs/quant-ph/0304125).
6. [Simulation of quantum circuits by low-rank stabilizer decompositions](https://arxiv.org/abs/1808.00128).
7. [One-Way Ticket to Las Vegas and the Quantum Adversary](https://arxiv.org/abs/2301.02003).
8. [Oracle Separation of BQP and PH](https://doi.org/10.1145/3530258).
9. [Reduce&chop — Shallow circuits for deeper problems](https://arxiv.org/abs/2212.11862).
10. [Multilinear Formulas and Skepticism of Quantum Computing](https://arxiv.org/pdf/quant-ph/0311039), Theorem 25.
