# Adaptive output and the time–space cost of Boolean matrix multiplication

**PC-6280 (PC-006280) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A quantum algorithm that explicitly reports every bit of the Boolean product of two binary $n\times n$ matrices needs $\Omega(n^{5/2}/S^{1/4})$ time with $S$ bits and qubits of workspace, even if it decides online which coordinate to report next. We give one distribution per space scale that tests *all* choices of output positions simultaneously. More generally, let $W$ count all witness triples, including repetitions of a product position. For $W\le w\le n^2$ the quantum and randomized classical time bounds, up to logarithmic factors, are respectively

$$
 n^2+n w^{3/4} S^{-1/4},\qquad
 n^2+n^2 w^{1/2} S^{-1/2}.
$$

We prove the lower bounds even when intermediate computation is free, apart from space. We give matching algorithms with computation and full output charged. The proof also gives lower bounds for the sum of the workspace widths over time. These results impose a memory requirement on any improvement of the unrestricted $9/4$ exponent and give a separation under a common memory budget. The unrestricted running-time question remains open.

## 1. Problem, model and statements

Write $[n]=\{1,\ldots,n\}$, and put

$$
 m_{ij}=\sum_{a=1}^n A_{ia}B_{aj},\quad C_{ij}=[m_{ij}>0],
 \quad W=\sum_{ij}m_{ij},\quad \ell=\sum_{ij} C_{ij}.
$$

Here $W$ is the number of length-two paths in the tripartite graph, also called the join size before projection. It lies between $\ell$ and $n\ell$. In particular, $W\le n^2$ still allows a dense answer. All parameters $n,w,S,b$ used as sizes are positive integers, $n\ge2$, $1\le w\le n^2$. Bounds are uniform in these parameters. A tilde suppresses powers of $\log(2n)$.

**Input and memory.** An input probe is a coherent indexed XOR read of one bit of either matrix. A classical probe reads a bit. Inputs are read-only. Every bit of input-dependent state carried forward counts towards space, including classical control, stored measurement results, addresses, tables, and readable output buffers. A combined classical and quantum state of width $s$ has dimension at most $2^s$ (classical alternatives can be orthogonal blocks). Fresh randomness and discarded registers are allowed. Independent public randomness can be fixed and averaged. The lower bounds allow nonuniform input-independent operations.

**Output.** A success produces every coordinate with its correct value on a write-only output stream. The algorithm can choose both time and address adaptively. Coordinates can be labels, or determined by the clock or by charged state. No part of the output can be read back for free. Repetitions of correct assertions do not help. On a successful run every assertion is true. The upper bounds write each coordinate exactly once. An ordinary fixed ordering with an implicit position counter can be labelled using $O(\log n)$ bits if needed. A readable random-access result array counts as working memory until its entries are released. An initially zero, uncharged array supporting arbitrary overwrites, or a sparse list with implicit zeros, has different semantics. Section 8 explains why that distinction matters.

**Resources.** $Q$ counts serial probe rounds. Between rounds an arbitrary input-independent instrument can change the workspace and emit labelled bits. Only its retained state passes to the next round. Initial and terminal operations are included in adjacent rounds. Variable-length algorithms can be padded with dummy rounds, with any live control information charged. The circuit or the round index supplies no input-dependent side channel. $T$ counts serial time including probes, elementary computation and $n^2$ bit writes. The upper bounds use classical word operations on $O(\log n)$-bit words, elementary quantum gates and the given input reads. All word manipulation costs at most polylogarithmic time. No coherent access to a constructed data structure is needed. Lower bounds apply also to time layers with at most one probe each. Success means probability at least $2/3$ for the *entire* answer on every promised input. Resource bounds are worst case.

**Theorem 1 (adaptive lower bounds).** On $W\le w$, peak workspace at most $S$ implies

$$
 \begin{array}{ll}
 Q_{\rm q}=\Omega\big(n\sqrt w+n w^{3/4} S^{-1/4}\big),
 &T_{\rm q}=\Omega\big(n^2+n w^{3/4} S^{-1/4}\big),\\
 Q_{\rm c}=\Omega\big(n^2+n^2\sqrt{w/S}\big),
 &T_{\rm c}=\Omega\big(n^2+n^2\sqrt{w/S}\big).
 \end{array} \tag{1}
$$

The classical bounds include randomized algorithms. For a prescribed width profile with $s_t$ bits and qubits available at the cut after step $t$, write $\mathcal M=\sum_{t=0}^{T-1}\max(1,s_t)$. Then

$$
 \mathcal M_{\rm q}=\Omega(n^4 w^3/T^3),\qquad
 \mathcal M_{\rm c}=\Omega(n^4 w/T). \tag{2}
$$

This is a sum of available widths at fixed times. It makes no assertion about the expectation of a branch-dependent allocation. The same inequalities hold with $Q$ and a profile of query-round widths in place of $T$ and its profile.

**Theorem 2 (algorithms with computation and output charged).** For every $1\le b\le w$ there are algorithms under that promise with the following costs.

| Algorithm | Probes | Total time | Workspace in bits and qubits |
|---|---|---|---|
| Quantum | $\widetilde O(n w^{3/4}/b^{1/4})$ | $\widetilde O(n^2+n w^{3/4}/b^{1/4})$ | $O(b\log(2n)+\log^2(2n))$ |
| Deterministic classical | $O(n^2\sqrt{w/b})$ up to logs | $\widetilde O(n^2\sqrt{w/b})$ | $O(b\log(2n)+\log^2(2n))$ |

Thus the dependence in (1) is tight up to logarithms, for space at least a sufficiently large multiple of $\log^2(2n)$, by taking $b$ of order $\min(w,S/\log(2n))$. For smaller space the lower bounds still hold. The upper bounds take $w$ as a supplied bound.

**Corollaries for the card.** Setting $w=n^2$ in the *lower* bounds is valid for algorithms on unrestricted inputs since they must solve this subclass too. If $T=O(n^{9/4-\delta})$ for fixed $\delta>0$, then

$$
 S=\Omega(n^{1+4\delta}),\qquad \mathcal M=\Omega(n^{13/4+3\delta}).
 \tag{3}
$$

At $S=\Theta(n^{4/3})$, on the class $W\le n^2$, the quantum time is $\widetilde O(n^{13/6})$ and every bounded-error classical algorithm at that space needs $\Omega(n^{7/3})$. These exponents lie on opposite sides of $9/4$. The separation uses the same space restriction on both sides. With quadratic memory, a classical algorithm lists the two supports at each middle index, marks their Cartesian products and writes the answer in $O(n^2+W)$ word operations.

There is also a separation for **unrestricted inputs with limited space**. For fixed $0<\varepsilon<1$ and $S=\Theta(n^{1-\varepsilon})$, the classical lower bound is $\Omega(n^{5/2+\varepsilon/2})$. Testing each output independently by the search of Section 5 takes $\widetilde O(n^{5/2})$ quantum time and $O(\log^2(2n))$ space for any two matrices. This last quantum algorithm is standard. The point here is that the classical comparison covers adaptive output schedules. Its quantum running time still exceeds the unrestricted benchmark.

## 2. Why the distribution must work for every output set

The output-oblivious tradeoffs in [1, §5.1] embed independent ORs after fixing the output positions of a short computation. Here output-oblivious means that the coordinates emitted at each step are fixed independently of the input. With an adaptive stream those positions can depend on what the computation has learned. Optimizing a different distribution for each final transcript would invalidate the averaging step. This obstacle is described explicitly in [2, §1], also discussed in [3, §1].

We use only *zero* declarations. A zero rules out every possible witness for its position. The construction makes these exclusions involve many independent input bits even when the selected coordinates share a row or a column. A single orientation can fail on a star. Two transposed orientations, placed in disjoint parts of the middle dimension, enforce simultaneous expansion. A weighted norm then bounds success for the whole measurement, with no factor counting the possible sets of coordinates. The proof below derives the norm estimate from the one-bit query matrix.

### 2.1 A family of masks

Suppose $m=\lfloor n/2\rfloor$, $D\ge1$, $r=\lfloor m/D\rfloor\ge 4$. There are $n$ subsets $U_1,\ldots,U_n$ of $[m]$, each of size $r$, such that

$$
 \left|\bigcup_{i\in I} U_i\right|\ \ge\ \frac r8\min(|I|,D)
 \quad(I\subseteq[n]). \tag{4}
$$

Choose independent uniform $r$-subsets. For $1\le t\le D$, let $u=\lfloor rt/8\rfloor$. A failing $t$-tuple of distinct indices has its union inside some $u$-set. If $u<r$ this is impossible. Otherwise the union bound gives

$$
 {n\choose t}{m\choose u}(u/m)^{rt}
 \le \left[9rz(24z)^{r/8}/(8z)^r\right]^t
 \le (9r/4^r)^t,\qquad z=m/(rt)\ge1.
$$

Indeed, the probability that one mask fits is at most $(u/m)^r$ by sampling without replacement. Use ${a\choose j}\le(ea/j)^j$, monotonicity of $(em/x)^x$ up to $m$, $n\le3m$, $e<3$, and $24^{1/8}<2$. The base $9r/4^r$ decreases from $36/256<1/4$ for $r\ge4$, so the sum is less than one. Larger sets contain a $D$-subset. The masks may be public constants.

### 2.2 Two orientations

Put $\rho=w/n^2$. Fix any integer scale $1\le h\le 2^{-60}w$. In ranges where there is no such integer we will use elementary baseline bounds. Set

$$
 k=\lceil h/\rho\rceil,\qquad D=\lceil\sqrt k\rceil,\qquad
 r=\lfloor m/D\rfloor,\qquad p=\rho/(32r).
$$

We have $k\le 2h/\rho,\ D\le3\sqrt{h/\rho}$ and $m/D\ge\sqrt{w/h}/9$, so $r\ge\sqrt{w/h}/18\ge4$. Use (4). For $a\in[m]$ set

$$
 \begin{array}{ll}
 A_{ia}=X_{ia}, & B_{aj}=[a\in U_j],\\
 A_{i,m+a}=[a\in U_i], & B_{m+a,j}=Y_{aj}.
 \end{array} \tag{5}
$$

Any unused middle index is zero. All $2nm$ variables $X,Y$ are independent Bernoulli-$p$ bits. One probe of the matrices uses at most one controlled probe of these bits. A cell is zero precisely if $X_{ia}=0$ for $a\in U_j$ and $Y_{aj}=0$ for $a\in U_i$. In particular

$$
 \mathbb E W=2n^2rp=w/16,\qquad
 \Pr[W\le w/2]\ge7/8. \tag{6}
$$

The distribution itself is unconditioned throughout the query analysis. On the event in (6) at least $n^2/2$ outputs are zero. An algorithm with resource guarantees only on the promise can be stopped at its resource caps elsewhere. This leaves a computation defined everywhere and changes no promised run.

For a set $E$ of $l\ge k$ distinct positions, let $F(E)$ be the variables forced to zero by those declarations. If $d_i,e_j$ are the row and column degrees, (4) and the disjoint variable blocks give

$$
 |F(E)|\ge\frac r8\left(\sum_i\min(d_i,D)+\sum_j\min(e_j,D)\right)
 \ge \frac r{32}\sqrt{kl}. \tag{7}
$$

For the last inequality, at most $l/4$ edges can have both endpoint degrees above $2\sqrt l$, since each side has at most $\sqrt l/2$ such vertices. Split each vertex's truncated degree equally among its incident edges. Each of the remaining edges receives at least $\sqrt k/(2\sqrt l)$ from a low-degree endpoint. This proves even $3r\sqrt{kl}/64$. Consequently

$$
 p|F(E)|\ge (h/1024)\sqrt{l/k}. \tag{8}
$$

The same masks work for every $E$, for every $l\ge k$, and for every segment at this scale.

## 3. A bound for adaptively declaring zeros

Consider a segment with $q$ probes and initially input-independent state. Its transcript may include any other data. For each transcript accepted by a fixed rule, let $F$ be a set of at least $f$ variable indices specified by the transcript. The event of interest requires acceptance and all these bits zero. With independent Bernoulli-$p$ variables its probability is at most

$$
 \begin{cases}
 \exp(4q\sqrt p-3pf/4)&\text{quantum},\\
 \exp(pq-pf)&\text{classical}.
 \end{cases} \tag{9}
$$

**Quantum proof.** Purify the variable distribution in an inaccessible register with one state
$|u\rangle=\sqrt{1-p}|0\rangle+\sqrt p|1\rangle$
per variable. The queries are controlled by this register in the computational basis, so measuring it at the end gives exactly the ordinary input distribution and the correct conditional transcript. Purify the segment's other operations, keeping private copies of classical outcomes. They act trivially on the variable register. Let
$$
 |v\rangle=\sqrt p|0\rangle-\sqrt{1-p}|1\rangle,\qquad
 L=|u\rangle\langle u|+2|v\rangle\langle v|,\qquad
 \Lambda=L^{\otimes 2nm}.
$$
The initial state has weighted norm $\|\Lambda\psi_0\|=1$. In the Hadamard basis of the answer qubit an XOR read acts in each address and answer block either as identity or as $Z=\operatorname{diag}(1,-1)$ on one input bit. In the $(u,v)$ basis the off-diagonal entries of $Z$ are both $a=2\sqrt{p(1-p)}$. Hence
$$
 LZL^{-1}-Z=\begin{pmatrix}0&-a/2\\a&0\end{pmatrix},
 \qquad \|LZL^{-1}\|\le1+2\sqrt p .
$$
The direct sum over query indices has the same bound. It follows by induction that $\|\Lambda\psi_q\|^2\le e^{4q\sqrt p}$.

For any one accepted transcript the projector $P_F$ imposes zero on each bit of $F$. Its weighted inverse satisfies
$$
 \|P_F\Lambda^{-1}\|^2
 =\big(\langle0|L^{-2}|0\rangle\big)^{|F|}
 =(1-3p/4)^{|F|}.
$$
The other bits have inverse norm one. The full success projector is block diagonal in the transcript register, with zero blocks for rejected transcripts. Its product with $\Lambda^{-1}$ therefore has squared norm at most $(1-3p/4)^f$, regardless of how many different sets are chosen. Applying this to $\Lambda\psi_q$ proves (9).

**Classical proof.** Fix the coins. At any decision-tree leaf at most $q$ variables have been inspected. The remaining variables retain their independent law. The probability of the required zeros is at most $(1-p)^{\max(f-q,0)}$, which implies (9) after averaging.

**A check on the quantifiers.** Consider (5) just as a gadget with $n=2$, both masks equal to $\{1\}$, and arbitrary bias $0<p<1$. Label the four variables in order by the two row bits and the two column bits. Each fixed cell is zero with probability $(1-p)^2$. Make one search iteration on the four bits, starting uniform, and measure an address. For addresses $1,2,3,4$ respectively declare zero at $(2,1),(1,2),(1,2),(2,1)$. Each reported cell avoids the measured variable. Conditional on the two bits of that cell being zero, the other two are independent. For each address the probability of measuring it under its corresponding condition is
$$
 (1-p)^2/4+p(1-p)+p^2/4.
$$
Indeed, with one marked bit the iteration finds it exactly, and with zero or two marks the measured address is uniform. Summing the four joint probabilities gives $(1-p)^2(1+2p(1-p))$, strictly above the success of a fixed declaration. This illustrates why one cannot simply apply an unconditioned fixed-cell probability to the final choice. The verifier checks the joint amplitudes and the weighted projection for this example.

**Input-dependent starting memory.** At a fixed cut retain $s$ bits and qubits. For each fixed input $x$, the reduced state $\sigma_x$ obeys $\sigma_x\preceq I=2^s(I/2^s)$, padding the space if needed. The probability of any local event for that input is a positive linear functional of the starting state. Replacing it by the maximally mixed state costs a factor at most $2^s$ in the upper bound. Previous outputs are inaccessible. We impose no condition on prior success or on the previous transcript. This is essential for the replacement to apply directly.

Let $Z_{\rm seg}$ be the number of distinct positions declared zero in a segment if all its zero declarations are correct, and zero if any such declaration is incorrect. Disregard any other output. Use (9) with the union of the exclusions for the declared positions, together with (8). Define
$$
 \tau_{\rm q}=h/\sqrt p,\qquad \tau_{\rm c}=h/p.
$$
For the relevant $\tau$ and any $l\ge k$,
$$
 \Pr[Z_{\rm seg}\ge l]\le
 \min\left(1,\exp\left(s+4hq/\tau-\frac h{2048}\sqrt{l/k}\right)\right).
 \tag{10}
$$
All probabilities here include the unconditioned distribution (5).

A useful consequence, with $C_0=2^{29}$, is
$$
 \mathbb E Z_{\rm seg}\le C_0 k(1+s/h+q/\tau)^2. \tag{11}
$$
Indeed set $x=1+s/h+q/\tau$. Once $\sqrt{l/k}\ge 16384x$, the exponential in (10) is at most $\exp(-\sqrt{l/k}/4096)$, since $h\ge1$. Bound the earlier terms in the tail sum by $2^{28}kx^2$. The remaining sum is at most the integral from zero to infinity of this decreasing function, equal to $2\cdot4096^2 k$. This proves (11) without a logarithmic space threshold or a union bound over cuts.

## 4. From a segment to peak and cumulative space

We give a single argument for $R=T$ time steps or $R=Q$ probe rounds. Write $M_R=\sum_{t=0}^{R-1}\max(1,s_t)$. A fixed initial state can be prepared from scratch, so in applying (11) we use $s_0=0$. The cuts below depend only on the prescribed width profile. For each segment length $u$ its probe count is at most $u$. Define $H=\lceil\tau\rceil$, so $\tau\le H\le2\tau$.

Partition backwards from an end cut $e$, initially $R$. Take the shortest integer $u$ in $[H,e]$ for which $s_{e-u}\le h u/H$. If $e<H$ use $u=e$. When $e\ge H$ the start cut zero is always eligible. Repeat with end $e-u$ until reaching zero.

* If $u\le2H$, then (11) gives at most $49 C_0 k$ expected correct zero declarations as counted there. At most $1+R/H$ segments have this type.
* If $u>2H$, then every $H\le j<u$ has $s_{e-j}>hj/H$. In particular, summing over $\lceil u/2\rceil\le j<u$, the segment's width sum $M_{\rm seg}$ is at least $h u^2/(8H)$. By (11) its expected count is at most $16 C_0 k(u/H)^2\le128 C_0 k M_{\rm seg}/(hH)$.

On the event in (6) and whole-matrix success, the sum of these counts is at least $n^2/2$, irrespective of scheduling. This joint event has probability at least $(7/8)(2/3)$. Thus
$$
 n^2/4\le128 C_0 k\left(1+R/H+M_R/(hH)\right).
$$
Since $k\le2h n^2/w$ and $h\le 2^{-60}w$, the parenthesis is at least $2^{-39}w/h$, and the term 1 can be absorbed at a factor of two. With $a_0=2^{-40}$ we get
$$
 R+M_R/h\ \ge\ a_0 \tau w/h\ \ge\ a_0 F h^{-\gamma},
 \qquad
 (F,\gamma)=
 \begin{cases}
 (n w^{3/4},1/4)&\text{quantum},\\
 (n^2\sqrt w,1/2)&\text{classical}.
 \end{cases} \tag{12}
$$
The last inequality uses $32r\ge\sqrt{w/h}$. For peak $S\le2^{-60}w$, choose $h=S$, so $M_R/h\le R$.

### 4.1 Baselines, including unrestricted space

Fix $B=I$. Reporting $C$ recovers $A$ with $W=|A|_1$. Classically the all-zero input and any singleton must have output distributions at total variation distance at least $1/3$. Couple their coins. They coincide until the changed bit is probed. Summing the resulting $1/3$ probe probabilities on the all-zero input proves $Q_{\rm c}\ge n^2/3$.

For the quantum baseline, partition $w\lfloor n^2/w\rfloor$ cells into $w$ blocks of size $d=\lfloor n^2/w\rfloor$. Each block is empty or a singleton. All remaining cells are zero. Here is a direct adversary proof. On the $d+1$ possibilities use the star adjacency matrix $G$ connecting empty to each singleton. Its norm is $\sqrt d$, with nonnegative unit eigenvector $(1/\sqrt2,1/\sqrt{2d},\ldots,1/\sqrt{2d})$ at that eigenvalue. Let $\Gamma$ be the sum of the $w$ copies acting on their respective tensor factors with identity elsewhere, and $\alpha$ the tensor product eigenvector. The initial progress
$$
 \sum_{x,y}\alpha_x\alpha_y\Gamma_{xy}
   \langle\psi_x|\psi_y\rangle
$$
is $w\sqrt d$. Purification here may keep all outputs. At the end every adjacent pair has overlap at most $2\sqrt2/3$ in absolute value. Indeed, grouping outcomes by whether they equal the answer for $x$, the two probabilities of that event are at least $2/3$ and at most $1/3$ respectively. Cauchy–Schwarz on the two parts gives the bound $\sqrt{ab}+\sqrt{(1-a)(1-b)}$ for probabilities $a\ge 2/3$ and $b\le 1/3$. It is maximized at the two endpoints, as seen by writing the square roots as cosines and sines.

One probe changes progress by at most 2. In the Hadamard answer basis, condition on each address with negative phase response. The change is twice a quadratic form with matrix $\Gamma$ restricted entrywise to pairs differing at that address, tensored with identity on the remaining work. This matrix is either zero or a single star edge tensored with identities, of norm one. The squared norms of the address components of $\sum_x\alpha_x|x\rangle|\psi_x\rangle$ sum to at most one. This proves the claim. Hence $Q_{\rm q}\ge (1-2\sqrt2/3)w\sqrt d/2\ge n\sqrt w/100$, using $d\ge n^2/(2w)$. This argument permits arbitrary memory.

In either model $R\ge Fw^{-\gamma}/100$, and $T\ge n^2$. These bounds cover $S>2^{-60}w$ in (1). To obtain (2), set $y=(a_0 F/(2R))^{1/\gamma}$. The baseline gives $y\le (50a_0)^{1/\gamma}w\le2^{-60}w$. If $y\ge1$, apply (12) with $h=\lfloor y\rfloor\ge y/2$, obtaining $M_R\ge Rh$. Otherwise $M_R\ge R$ suffices. In both cases $M_R=\Omega(F^{1/\gamma}R^{1-1/\gamma})$. This completes Theorem 1.

### 4.2 A dense subclass

For $w=n^2$ the lower bound also holds for a subclass with $\Theta(n^2)$ ones in **each** input and in the output. To see this, for sufficiently large $n$ embed an arbitrary problem of dimension $v=\lfloor n/4\rfloor$ with $W'\le v^2$ into separate row, middle and column index sets of size $v$. Use a second block with $v$ rows, one middle index and $v$ columns, all incident edges present, giving $v^2$ more witnesses and ones. Use two further disjoint middle sets of size $v$ each. In one, set the entire corresponding columns of $A$ to one and rows of $B$ to zero. In the other do the transpose. All unspecified entries are zero. This uses $3v+1\le n$ middle indices. The total $W\le2v^2$ and the first output block is unchanged. Probes of the embedded input can be simulated with constant overhead, or the hard distribution (5) can be used directly in that block, counting only its zero reports. In the latter proof all extra probes to constants are free. This shows the separation can hold on dense instances even though total witness multiplicity is bounded.

## 5. A small-space quantum enumeration routine

For clarity we derive the search bounds and their error guarantees. Use a binary tree over an interval of $N$ candidates padded to the next power of two with unmarked positions. At a node test whether any leaf below it is marked. On a negative reply stop there. On a positive reply at a singleton report it, otherwise descend into both children, depth first. With $t$ marked positions and correct tests, at depth $j\ge1$ at most $\min(2^j,2t)$ nodes are tested. The root is always tested. With cost $\widetilde O(c\sqrt u)$ per tested interval of length $u$, this costs

$$
 \widetilde O(c\sqrt{N(1+t)}). \tag{13}
$$

Indeed, the sum of $\min(2^j,2t)2^{-j/2}$ is $O(\sqrt t)$ when $t>0$, by splitting where $2^j$ first exceeds $2t$. Stopping enumeration early costs no more on the same correct path. The stack needs $O(\log^2(2n))$ bits for the intervals used below. No list of previously discovered marks is consulted coherently.

**Interval test.** For power-of-two size $u$ with $z$ marks, prepare the uniform superposition. One iteration flips the marked phases and reflects about the uniform state. In the normalized uniform marked and unmarked directions the initial amplitudes are $(\sin\theta,\cos\theta)$ where $\sin^2\theta=z/u$. Multiplying the two reflections advances that angle by $2\theta$. Choose an iteration count uniformly from $0,\ldots,J-1$, with $J$ the smallest power of two at least $\sqrt u$, and check the final candidate. For $0<z<u$, averaging the squared amplitudes using a finite geometric sum gives
$$
 \frac1J\sum_{j=0}^{J-1}\sin^2((2j+1)\theta)
 =\frac12-\frac{\sin(4J\theta)}{4J\sin(2\theta)}\ \ge\ \frac14 ,
$$
since $2\sqrt{z(u-z)}/u\ge1/\sqrt u$. The extreme cases $z=0,u$ are exact. Independent repetition and OR give failure at most $(3/4)^R$ with $R$ trials. The count can instead be in uniform superposition, controlling the iterations and retaining the count and trial registers. This gives a unitary detector with the same failure probability upon reading its answer. Reflections, indexing, arithmetic and padding use polylogarithmic elementary gates per iteration, with $O(\log^2(2n))$ ancillas for logarithmically many trials.

**Nesting.** We use two levels only. At the inner level the mark predicate reads an input bit. At the outer level it is the AND of two inner nonemptiness tests, on intervals of length at most $d_0\le n$. Use separate trial registers for these two tests. If each fails with probability at most $\eta$, the computed predicate is wrong with probability at most $2\eta$ on each index. Compute, copy or phase-kick, and uncompute. On a clean ancillary input the resulting oracle differs from the ideal clean oracle in vector norm by at most $2\sqrt{2\eta}$. To see this, before uncomputation the two actions agree on the correct component, and the difference of two unitaries has norm at most two on the wrong component. Orthogonality of unchanged index labels gives the same bound on superpositions with arbitrary references. In a telescoping comparison use the ideal prefix, so each compared call starts with clean scratch space. This justifies charging $c=\widetilde O(\sqrt{d_0})$ in (13).

One concrete precision choice is $R=1024\lceil\log_2(2n)\rceil$, giving $\eta\le(2n)^{-256}$ since $(3/4)^4<1/2$. The full rectangle tree below has at most $2n^2$ nodes, since every internal node has at least two children and disjoint leaves have positive area. For each rectangle, an interval tree on middle indices has fewer than $4n$ nodes, and there are at most $2n$ further endpoint trees of fewer than $4n$ nodes each. Tests, including any singleton special case, number at most $2n^2(4n+8n^2+1)$. Each outer test makes at most $R(2\sqrt{2n}+2)$ calls to the nested predicate. Both counts, and their product, are below $(2n)^{40}$ for $n\ge2$. The union bound for ideal detector failures plus the telescoping error for all nested calls is at most
$(2n)^{40}(\eta+2\sqrt{2\eta})<1/3$.
This also follows by conditioning each measured test on a correct history, resetting its scratch and adding the individual probability errors. The enumeration trees have the stated maximum sizes even with wrong test results.

## 6. The algorithm and its costs

Let
$$
 d_0=\lceil n\sqrt{b/w}\rceil,\qquad 1\le b\le w.
$$
Partition the rows and columns into consecutive groups of size $d_0$, except for a possibly shorter last group on each side. Visit every resulting rectangle $I\times J'$ by the procedure below. For a middle index $a$, write $P_a=\{i\in I:A_{ia}=1\}$ and $R_a=\{j\in J': B_{aj}=1\}$. Its contribution is exactly the rectangle $P_a\times R_a$. It is productive when both sets are nonempty. Let
$$
 W_U=\sum_a |P_a||R_a|,\qquad U=I\times J'.
$$

```text
Visit(U)
    If U is one cell, test directly for any witness, write its bit and return.
    Start an empty buffer of pairs.
    Enumerate productive middle indices a, one at a time.
        Enumerate P_a and R_a into two temporary lists.
        If either list would exceed b, go to Split.
        If buffer length + |P_a| |R_a| exceeds b, go to Split.
        Append all pairs of P_a × R_a, retaining duplicates.
        Release both lists.
    Sort the buffer, remove duplicates, merge with the coordinates of U
    in order and write every bit of U, using zero at each missing coordinate.
    Return.
Split
    Discard all local lists and enumeration state without emitting any bits.
    Bisect each nonsingleton side as evenly as possible.
    Visit each nonempty child, depth first.
```

On correct tests the length checks cause a split only if $W_U>b$, since each productive endpoint has at least one partner. A singleton uses a search over the $n$ witness bits $A_{ia}B_{aj}$, or their direct scan. The singleton rule handles large multiplicities at one position. If a rectangle finishes without splitting it has exactly the union of the contributing products. Split children partition their parent, so by induction each position is emitted once and correctly. In particular the algorithm never needs to inspect its output. The lists occupy $O(b)$ words. On splitting, only geometry and traversal counters survive on the rectangle stack, costing $O(\log^2(2n))$ bits. The enumeration and quantum work of Section 5 add only that order of auxiliary space. Sorting can use an ordinary comparison sort with linear buffer space.

**Quantum cost per visit.** With $t_U$ productive middle indices, use (13) with the nested predicate to enumerate them in $\widetilde O(\sqrt{n d_0(1+t_U)})$ probes and time. Use direct input-bit enumeration for the separate endpoint lists. Their total cost is bounded, up to logarithms, by
$$
 \sqrt{d_0}\sum_{a\ {\rm productive}}
 \left(\sqrt{1+|P_a|}+\sqrt{1+|R_a|}\right)
 \le \sqrt{8d_0 n W_U}.
$$
Indeed $1+|P_a|$ and $1+|R_a|$ are each at most $2|P_a||R_a|$ on productive indices, and Cauchy–Schwarz applies to at most $n$ summands. We have $t_U\le W_U$. Thus, including early stops and the singleton case, the probe cost and the computation for searches are
$$
 \widetilde O\big(\sqrt{n d_0(1+W_U)}\big). \tag{14}
$$
Pair generation, list handling and sorting add $\widetilde O(1+W_U)$ time per visit, apart from the final traversal of emitted cells. Buffers are initialized by length, without clearing $b$ unused entries.

**Classical cost per visit.** Scan both intervals for each $a$ to test productivity, then rescan only productive intervals to collect the lists with the same capacity checks. This costs $O(n d_0)$ probes with $\widetilde O(n d_0+W_U)$ non-output time.

**Sum over visits.** There are $\lceil n/d_0\rceil^2\le 4w/b$ root rectangles. At any given depth rectangles are disjoint and $\sum W_U\le w$. At most $w/b$ of them can split, each generating at most four children. Thus the number $N_j$ visited at any depth is at most $4w/b$, even if the witnesses are concentrated. The depth is $O(\log(2n))$. By (14), Cauchy–Schwarz and $d_0\le2n\sqrt{b/w}$, one depth costs, up to logs,
$$
 \sqrt{n d_0 N_j(N_j+w)}=O(n w^{3/4}/b^{1/4})
$$
quantum probes and search time. Classically $n d_0 N_j=O(n^2\sqrt{w/b})$. The additional $\widetilde O(w)$ work fits either bound since $w\le n^2$. All final coordinate traversals together cost $\widetilde O(n^2)$ time, with no input probes.

**Worst-case caps.** The accounting above holds along every path of correct tests. In the quantum algorithm enforce counters for the bounds, aborting on exhaustion. Equivalently, enforce the per-depth visit bound and a per-depth budget for the known costs of the scheduled tests from (13)–(14). To make the cap explicit without knowing $W_U$, assign each direct interval test weight $J$, each outer interval test weight $J\lceil\sqrt{d_0}\rceil$, and each direct singleton product test weight $J$, with $J$ from Section 5 for the tested interval. These weights bound the costs up to a fixed polylogarithmic factor. For (13) the sum of $J$'s is at most $64\sqrt{N(1+t)}$ by the geometric sum and padding. In detail, for $t\ge1$, split the depth sum at $j_0=\lfloor\log_2(2t)\rfloor$. The first part including the root is at most $\sqrt{2t}/(1-2^{-1/2})$ and the remaining part is at most the same. The conversion to weights multiplies by at most $2\sqrt{2N}$. For $t=0$ only the root is visited. Hence (14) in weights holds with coefficient $64(2+\sqrt8)<320$. Allow $4096\lceil n w^{3/4}/b^{1/4}\rceil$ test weight at each depth, using the bound $N_j+w\le5w$ above. Allow $16w$ total appended pairs and collected endpoints per depth, since on correct paths each of the two endpoint totals and the pair total is at most $w$, even when a long list is interrupted. Check capacities before allocation. The visit, list and weight caps, plus the geometric partition, bound all paths. The integer thresholds can be obtained by integer comparisons of powers. No correct path is lost. The probability estimate of Section 5 now proves Theorem 2.

## 7. Context and novelty claim

The proposed contribution is the simultaneous zero-exclusion distribution, the adaptive tradeoffs (1)–(2) as a function of witness count, and the matching algorithms with computation and output charged. At $w=n^2$ the peak-space **exponents** already occur for output-oblivious algorithms. The change in quantifiers is what permits the lower bound here to cover data-dependent emission. In particular a segment may learn an entire star and report its easy ones. It still must account for the mass of zeros across the full computation.

1. [Quantum Time-Space Tradeoffs for Matrix Problems, v3](https://arxiv.org/pdf/2401.05321v3), §5.1, especially Theorems 5.5 and 5.15 and Corollary 5.13. The [journal version](https://doi.org/10.1137/24M1710164) uses §6 for the Boolean tradeoffs. The fixed-output restriction and earlier classical tradeoffs are discussed there.
2. [Strong Selective and List-Decoding Direct Product Theorems for Quantum Query Complexity, v3](https://arxiv.org/pdf/2609.26678v3), §1, discussion of time–space lower bounds, and §4.5. The selective direct product application there concerns matrix mapping. The introduction identifies the position-dependent embedding difficulty for Boolean matrix multiplication.
3. [A Noise Operator Approach to Quantum Query Complexity and Time-Space Tradeoff Lower Bounds, v3](https://arxiv.org/pdf/2609.40334v3), §1 and Theorem 3.5. Related work on output adaptivity and norm-based estimates. Equation (9) above is proved directly for the biased product measure.
4. [Improving the Quantum Query Complexity of Boolean Matrix Multiplication Using Graph Collision](https://arxiv.org/abs/1112.5855) and [A Time-Efficient Output-Sensitive Quantum Algorithm for Boolean Matrix Multiplication](https://arxiv.org/abs/1201.6174), especially Theorem 1 of the latter. Those output-sensitive bounds use $\ell$ and distinguish query complexity from time. Our upper bound requires control of $W$. It cannot be substituted for their bounds at the same $\ell$.
5. [Physics Commons problem PC-6280](https://openrsi.foundation/openrsi-physics/commons/p/PC-006280/) specifies the $9/4$ target. For arithmetic context see [Matrix Multiplication from Polynomial Packings](https://arxiv.org/abs/2610.28627). No arithmetic circuit lower bound is used here.

The arguments are self-contained given elementary finite-dimensional quantum mechanics, standard inequalities and the stated machine model. In particular the proofs do not assume an unproved graph-collision bound, a complexity conjecture, or a transfer of arithmetic rank lower bounds to Boolean algorithms. The literature comparison is a priority assessment subject to review.

## 8. Limits

* $W$ can be $n^3$. Even one all-ones instance has $\ell=n^2$ and $W=n^3$. The upper bound for $w=n^2$ does not cover that witness range. Bounding only the number of distinct output ones would require an additional idea.
* The time lower bound for arbitrary inputs falls to order $n^2$ at quadratic space. A faster unrestricted algorithm could use the additional space. Equation (3) does not preclude it.
* Zero reports are central to (7). If a free pre-zeroed array supports repeated idempotent writes of ones, a classical algorithm can stream the witness triples into it without ever declaring a zero. The proof does not give the same bound for that convention. Charging such a mutable array to space or explicitly finalizing each bit recovers the corresponding model of Section 1.
* The executable checks finite constructions, arithmetic identities, cost accounting and counterexamples to incorrect variants. The asymptotic statements and the quantum operator argument rest on the proof above.
