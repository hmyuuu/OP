# Single-input verification from the number of Boolean queries

## Result and scope

This is a partial answer to [PC-90436](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90436). Use the standard gate set $`\{H,T,\mathrm{CNOT}\}`$ and count verifier turns, including the first turn after a dummy prover message. A guaranteed gap $g$ means that acceptance with probability $`p>1-g`$ forces conditional trace-distance error at most $\delta$. The actual rejection probability is $\Delta=1-p$. All claims use one input copy and perfect completeness.

**Theorem.** For polynomial-time specifiable dyadic $`0<\delta\le 1/8`$ with polynomially bounded reciprocal, the following inclusions hold for absolute constants $`a,b>0`$.

```math
\begin{aligned}
\mathsf{unitaryPSPACE}_{\delta^2/2^{16}}
 &\subseteq \mathsf{unitaryQIP}_{0,\,1-a\delta^3/(n+1)^2,\,\delta}[3],\\
\mathsf{unitaryPSPACE}_{\delta^2/2^{16}}
 &\subseteq \mathsf{unitaryQIP}_{0,\,1-b\delta^2/(n+1)^2,\,\delta}[4].
\end{aligned}
```

More generally the denominator can be $(q+1)^2$ for a given time-uniform circuit with $q$ PSPACE Boolean queries approximating the desired channel within $\delta/4$ on pure inputs. Explicit gaps are given below. In four turns the honest output is exactly that circuit's output. Both gap orders in the query parameter are sharp for the respective tests here, even for identity circuits with dummy queries. The four-turn obstruction also holds with arbitrary clock weights for the pair tests specified below.

**Necessary condition for any solution.** Section 6 proves that at threshold $1/2$ the honest prover's entire view before each move must have trace-distance diameter at most $(1+\sqrt{5})\sqrt{\delta_h}+2\delta$ over inputs, where $\delta_h$ is the honest output error. Thus any construction that gives the honest prover a distinguishable input with constant probability in a readable branch fails at sufficiently small error. The more general gap-dependent estimate is sharp in its powers even for two-turn protocols.

[He, Ou and Zhao (HOZ), Lemma 5.1 and Theorem 1.4](https://arxiv.org/abs/2611.02819v1) give a three-turn single-copy gap of order $\delta^3/k^2$ in the round count $k$ of their underlying synthesis protocol, and reach threshold $1/2$ with multiple copies. Here a single history edge can check a PSPACE oracle on an arbitrarily long polynomial-size address. The bound eliminates the dependence on the number of adaptive injections, resource verifications and their precision in $k$. In particular it gives a quadratic denominator in input length, independent of the space polynomial and of the desired accuracy. A fourth turn saves another factor $1/\delta$ in the gap. This comparison is to the stated bounds and constructions, with no claim that every possible underlying protocol needs superlinear $k$. The proof also accounts for all final postselection in a matching attack, beyond the phase-drift calibration in the proposal.

Neither inclusion gives the requested constant threshold. The attacks concern these verifiers only. They do not separate the classes. All uses of exact gates below also work over sets with exact implementations of this gate set. Approximation of a verifier by a different gate set would require separate care for perfect completeness.

## 1. Two tests for a history of oracle calls

Use the following standard decision result as a black box. A PSPACE language has polynomial-time uniform three-message proofs (prover, verifier, prover) with perfect completeness and soundness at most $1/2$. See [Rosenthal, Definition 5.7 and Theorem 5.8](https://arxiv.org/abs/2306.01723v4) and [Kitaev and Watrous](https://doi.org/10.1145/335305.335387). We only use it for classical claims. We run its verifier coherently with all measurement records and old work kept, controlled on the classical input bits in the computational basis. For a fixed classical claim, soundness includes arbitrary entanglement of the first message with the prover's private memory. The erasure challenge below addresses the fact that such a proof may leave input-dependent phases or work.

Write the purified target circuit as

```math
 C=G_q D_q G_{q-1} \cdots G_1 D_1 G_0,\qquad
 D_j |x\rangle=(-1)^{f(j,x)}|x\rangle .
```

Here $B$ is the entire circuit register, $x$ indexes its standard basis, $G_i$ are known efficient unitaries, and $f$ is in PSPACE with $1^n$ implicit. Bit queries are conjugated by Hadamards on the answer bit and then use the phase function equal to the AND of that bit and the answer. Parallel calls on disjoint wires can count as one layer by taking the XOR of the phase functions. Pad to $q\ge1$. Let $J$ append zeros to the input, and let $\sigma_\psi$ be the reduced state of the output subsystem of $CJ|\psi\rangle$. Assume its trace distance to the requested pure target is at most $\delta/4$.

There are $m=2q+2$ basic clock positions, indexed from $0$ to $F=2q+1$. The list of intended data kets starts at $J|\psi\rangle$. At positions $2j-1,2j$ it contains the kets just before and after $D_j$, and ends at $CJ|\psi\rangle$ at $F$. Thus pairs $(2i,2i+1)$ are connected by $G_i$ for $0\le i\le q$. Extend the list to a power of two $N\ge 2m$ by repeating the final position at $F+1,\ldots,N-1$. Put $h=(N-m)/N$.

**Turn 1.** Ignore the initial message, retaining it privately. Prepare a uniform private clock. At zero keep the data and send a blank register. Everywhere else send $J|\psi\rangle$ in the data register, by a controlled swap. Send the position as a tag, with every final position tagged $F$. Request the indicated history ket and the tag back. At the two positions of query $j$, also request the value $y=f(j,x)$ and the first proof message for the claim $(1^n,j,x,y)$ that this value is correct, coherently controlled by $x$. The honest prover computes the relevant prefix and attaches exactly the same proof preparation at both ends for each fixed $(j,x)$. It can retain a purification. At zero and the finals no proof is needed.

**Turn 2.** At zero swap the held data into the returned data wire. At every position XOR away the expected returned tag. Keep all junk, including a possibly incorrect tag and the displaced register. Arrange the common data register $B$, auxiliary message registers $L$ (including $y$, proof and junk), and remaining environment $E$ so the joint state is

```math
 \frac{1}{\sqrt N}\sum_{t=0}^{N-1}|t\rangle |v_t\rangle,\quad
 \|v_t\|=1,\quad v_0=J|\psi\rangle\otimes e_0,\quad v_t=v_F\ (t\ge F).
```

For instance, always take the returned data wire as $B$ after the swap, and put the private swap partner in $L$. Unused private registers can be included in the environment. The identities follow from the messages available to the prover, even if it never follows the tag instructions. In particular the first anchor has no data-dependent garbage.

Choose one fair coin for the whole history, after the reply. Keep the clock private.

* In the **proof test**, at either end of query $j$, run the verifier for the claimed value using the supplied first message. Send the same type of challenge for both ends with $j,x,y$ available to the prover. Retain $B,y$ unchanged as controls. At zero and the finals send fixed dummy messages and leave $B$ untouched.
* In the **erasure test**, at either end of query $j$, send $L$ and a fresh copy of $(j,x)$, retaining $B$. At the anchors send $L$ with a fixed dummy tag independent of the data. Request reversal of all proof preparations, including the computation of $y$, and return of the copied address. No endpoint bit is sent in this step. Any information the prover itself kept or inserted in $L$ is allowed.

**Turn 3.** In the proof test require decision acceptance on the query positions. Multiply the later member of each query pair by $(-1)^y$, then project its clock pair onto the plus vector $(|2j-1\rangle+|2j\rangle)/\sqrt 2$. In the erasure test XOR off the expected address (or dummy) and retain every returned wire, even if the result is nonzero. Apply $G_i^\dagger$ to $B$ on position $2i+1$ and project each pair $(2i,2i+1)$ onto its plus vector. In either test leave unpaired positions untouched. The projections are direct sums over disjoint clock pairs and the identity on unpaired positions. Keep the original clock representation on success and reject on any failed check. Implement a plus projection by rotating to the plus/minus basis, copying the failure bit and undoing the rotation. Keep a private copy of each failure bit and of the fair coin. All success records other than the coin are then constant on the passing branch. The prover learns which test to perform in the second challenge.

At turn 3 of the three-turn protocol, output the indicated subsystem of $B$ at the extra final positions $`t>F`$, and output $|0^n\rangle$ everywhere else, discarding the clock. For the four-turn protocol use the continuation below instead.

**Honest checks.** An honest prover uses the same controlled decision strategy on both endpoints. Once the claimed phase is removed, the two vectors agree exactly, including all proof records. On the erasure challenge the prover has a copy of the control and all proof work, so it can invert its preparation coherently and return the address. Then each known gate check is exact. Both tests accept with probability one. The honest protocol depends on the circuit and never on a description of the input.

### Soundness of the two tests

Let $p$ be overall acceptance, possibly including a later test, and $\Delta=1-p$. Purify the prover. In the erasure experiment just before the known gate operations, denote the unit clock components by $w_t$. These are defined counterfactually also when analyzing the other challenge, since the $v_t$ precede the random coin. For the two endpoints of query $j$ there is a **common isometry** $K_j$ from the prechallenge space to the returned space with

```math
 w_{2j-1}=K_j v_{2j-1},\qquad w_{2j}=K_j v_{2j},\qquad
 K_j D_j = D_j K_j.
```

Indeed the copy, prover action and XOR are block diagonal in the retained $x$ and identical for both endpoints. This holds even for an adversarial quantum record of the endpoint. At both types of anchor the isometry acts trivially on $B$, so $w_0=J|\psi\rangle\otimes e$ for a unit $e$, and $w_F$ has the same reduced data as $v_F$.

For the proof test fix $j,x,y$ and let $u,v$ denote the two vectors in this sector before the challenge, omitting the common clock normalization. Write $A$ for the common accepting contraction of the decision interaction, including the prover response. The checker's private records and all prover work are included. The success weight of this sector after the plus check is

```math
 \frac12\|A(u+(-1)^y v)\|^2 .
```

Sectors are orthogonal because the controls are retained. For correct $y$ the loss from $`\|u\|^2+\|v\|^2`$ is at least $`\|u-(-1)^{f(j,x)}v\|^2/2`$. For false $y$, decision soundness gives $`\|A\|^2\le 1/2`$ on arbitrary first messages and memories with fresh verifier work. Hence the loss is at least $`(\|u\|^2+\|v\|^2)/2`$, in particular at least $`\|u-(-1)^{f(j,x)}v\|^2/4`$. This argument uses linearity even on a superposition of the two putative first messages.

Summing and including the fair coin and $1/N$, the query differences cost at least $1/(8N)$ times their sum of squares. Each known gate difference costs $1/(4N)$ times its square, by the minus projection. With $S_t$ the ideal step from position $t$ to $t+1$, this gives

```math
 \sum_{t=0}^{F-1}\|w_{t+1}-S_t w_t\|^2\le 8N\Delta,\qquad
 \|w_F-CJ|\psi\rangle\otimes e\|\le \eta:=\sqrt{8FN\Delta}.
 \tag{1}
```

The second inequality telescopes through unitaries and uses Cauchy–Schwarz. The reduced data at $v_F$ are therefore within trace distance $\eta$ of the ideal circuit data, since pure-state distance is at most vector distance and discarding systems cannot increase it.

The extra finals have total weight $h$ in either challenge. They pass both tests unconditionally, and their data have the same reduced state in both experiments, since only their environment is acted upon. Thus the three-turn conditional error is at most

```math
 \delta/4+\eta+(1-h)/p.
```

Choose $N_3$ the least power of two at least $4m/\delta$, and use

```math
 g_3=\delta^2/(128 F N_3).
 \tag{2}
```

If $`p>1-g_3`$ then $`p>1/2`$, $`\eta<\delta/4`$, and $(1-h)/p\le\delta/2$. This proves the three-turn query bound.

## 2. Recovering the output on tested positions

**Fourth exchange.** At the end of turn 3, after the plus projections, on the success branch, keep the clock. At each extra final position $`t>F`$ hold $B$ privately and send a blank in its place. Elsewhere send $B$. Give the prover all other work needed to reverse the checks, including the verifier's coherent decision work, with the challenge type and a fresh tag $\min(t,F+1)$. Retain the success indicator. The prover must return the completed data where it was sent. In turn 4 restore the held data by the inverse swap at the extra finals, XOR off the expected tag and keep all garbage. Finally project the clock back onto its uniform vector, rejecting on failure. Return the output subsystem of $B$.

For honest replies the plus projection is the identity on the joint state. For a fixed clock position the successful check has acted as a known isometry on the input, including both parties' memories. The honest prover can undo it and the prefix, then apply $CJ$ (undoing $J$ first as needed), returning blank garbage. More explicitly, for each fixed position the map from the input to the joint work after the check preserves inner products, so mapping this image to $CJ|\psi\rangle$ with fixed remaining work extends to a unitary. The extra finals already have these data and the prover can reset their input-independent work without seeing $B$. Tags are returned for XOR removal. The final projection is exact. In particular no approximate operation on the target is ever required to pass a perfect test.

For an arbitrary prover and a fixed coin $c$, write the state immediately before the last projection on the previously successful branch as $`N^{-1/2}\sum_t |t\rangle b_{c,t}`$. Its squared norm is at most one. The extra finals share one unit vector $b_c$, since they were indistinguishable and untouched by the projections. Its reduced data are still those of $v_F$. Put $`z_c=N^{-1}\sum_t b_{c,t}`$ and $`p_c=\|z_c\|^2`$. Then

```math
 h\|z_c-b_c\|^2\le N^{-1}\sum_t\|b_{c,t}-z_c\|^2\le 1-p_c .
```

For a unit $b$, the distance of the pure state of $`z/\|z\|`$ to that of $b$ is the distance of $b$ to the line spanned by $z$, at most $`\|b-z\|`$. Ignoring zero-weight cases and averaging with conditional weights $p_c/(2p)$, the added distance is at most $\sqrt{\Delta/(hp)}$ by Cauchy–Schwarz. Choose $N_4$ the least power of two at least $2m$ and

```math
 g_4=\delta^2/(128 F N_4).
 \tag{3}
```

For $`p>1-g_4`$, the total error is bounded by $\delta/4+\eta+2\sqrt\Delta\le\delta$. This proves the four-turn query bound. In particular, $`F<m=2(q+1)`$ and the least-power-of-two rule give $`g_3\ge\delta^3/[4096(q+1)^2]`$ and $`g_4\ge\delta^2/[2048(q+1)^2]`$.

All test circuits are uniform. Clock controls are reversible computations on polynomially many bits, with a Hadamard on the pair bit for a plus check. A controlled $H$ can be obtained by conjugating controlled $Z$ with a $\pi/4$ rotation about $Y$ on the target, available up to a cancelling phase by Clifford conjugation of $T$. Controlled $T$ uses an AND ancilla and uncomputation. Toffoli is exact, for example by conjugating CCZ by Hadamards and expanding $4abc$ as the sum of single bits minus pairwise XORs plus the triple XOR modulo eight. The prover may use a private turn counter. Thus all message and purification conventions fit [HOZ, Definitions 2.6 and 2.10](https://arxiv.org/abs/2611.02819v1).

## 3. A linear number of PSPACE queries suffices

Here are details of the synthesis ingredient, since a polynomial bound on the number of queries with an unspecified exponent would not give the theorem. We use the feedback recursion in [HOZ, Appendices B–C](https://arxiv.org/abs/2611.02819v1) and the weighted erasure and two-lookup preparation ideas of [Berry, Rawat, Simon and Low, Sections 3–5](https://arxiv.org/abs/2612.20543). The latter give linear queries with a classical evaluator. A running time polynomial in the matrix dimension can still allow exponential space in the number of qubits. We replace the dense adaptive row selection with a search over polynomial-length circuits. We give the construction to justify simultaneously the space, accuracy and query bounds. No efficient algorithm in the matrix dimension is claimed for this replacement.

**Synthesis lemma.** If $W$ is a family of exact $n$-qubit unitaries with PSPACE-computable entries (absolute accuracy $2^{-b}$ in space polynomial in $n+b$), then for $`0<\epsilon<1/2`$ of polynomially specifiable inverse-polynomial size there is a uniform circuit with $O(n+1)$ Boolean PSPACE queries, polynomial size and clean-isometry error at most $\epsilon$ in operator norm. The implicit query constant is independent of accuracy.

A lookup of a polynomial-length word $g(c)$ is one Boolean query. Conjugate the phase $(-1)^{u\cdot g(c)}$ by Hadamards on $u$ to XOR the word. In particular one may load, execute and unload a polynomial-size gate description controlled by unchanged labels at cost two queries.

### 3.1. Selecting a short preconditioner

For any $d$-dimensional unitary $V$, set $M=2^{\lfloor\log_2 d\rfloor}$, $r=\log_2 M$. For $M\ge 2^{16}$ set $s=M/2^{14}$ and $k=d-s$. We will multiply the last $M$ rows by a unitary $P$ given by a polynomial-length circuit on $r$ qubits so that the bottom right $s\times s$ corner $D$ has $`\|D\|\le 1/2`$. Norms of matrices without subscripts below are operator norms. Let $A_0$ be the last $M$ rows of the last $s$ columns, a contraction, and $\Pi$ the projection to the last $s$ coordinates in this block. Consider

```math
 T(P)=\mathrm{tr}\big[(\Pi P A_0 A_0^\dagger P^\dagger \Pi)^r\big].
```

This dominates $`\|D\|^{2r}`$.

For Haar $P$, fixed unit vectors $u,v$ of dimension $s$ obey
$`\Pr(|u^\dagger Dv|>1/8)\le (1-1/64)^{M-1}`$.
Indeed the random vector before restriction has norm at most one and uniform direction when nonzero. The squared first coordinate of a uniform complex unit vector is an exponential divided by the sum of $M$ independent unit exponentials, giving this tail by integration. A $1/4$-net of the complex unit sphere has at most $9^{2s}$ points by disjoint balls around a maximal separated set. Approximating the two maximizing vectors costs at most $`\|D\|/2`$. Hence

```math
 \Pr(\|D\|>1/4)\le 9^{4s}e^{-(M-1)/64}\le e^{-M/128},
 \qquad \mathbb E_{\rm Haar} T\le M(16^{-r}+e^{-M/128})\le 2M^{-3}.
```

The last estimate uses $M/128\ge4\ln M$ on the stated range.

We use [Brandão, Harrow and Horodecki, Definition 2 and Corollary 6](https://arxiv.org/abs/1208.0692). On $r$ qubits a distribution on circuits of $\mathrm{poly}(r,t,\log(1/\xi))$ two-qubit gates has $t$-copy twirl between $1-\xi$ and $1+\xi$ times the Haar twirl in completely positive order. Take $t=r$ and $\xi=M^{-2r-12}$. For $`X=(A_0 A_0^\dagger)^{\otimes r}`$ the difference of the twirls on $X$ has trace norm at most $\xi\mathrm{tr}X\le \xi M^r$. Indeed if $-Y\le H\le Y$ for Hermitian $H$, tracing on its positive and negative eigenspaces gives $`\|H\|_1\le\mathrm{tr}Y`$. The moment $T$ is obtained by pairing the twirled input with $\Pi^{\otimes r}$ times a cyclic shift, of norm at most one, using $`\mathrm{tr} B^r=\mathrm{tr}(\mathrm{cycle}\,B^{\otimes r})`$. Some polynomial-size circuit therefore has $T\le 3M^{-3}$.

Approximate its two-qubit gates by finite gate words up to a scalar, with total norm error at most $M^{-6}$ by [Solovay–Kitaev](https://arxiv.org/abs/quant-ph/0505030). A scalar on the $M$-block does not affect $T$. Telescoping the $r$ powers bounds the change by $2rM\cdot M^{-6}$. Thus a word of polynomial length has $T\le4M^{-3}$. Fix a sufficiently large polynomial bound on word length. Enumerate such words and take the first for which a deterministic estimate of $T$ to absolute error $1/(8M^2)$ is at most $1/(2M^2)$. One exists, and the selected word satisfies $`T<M^{-2}=4^{-r}`$, as required. This comparison uses rounded numbers, avoiding any exact equality oracle. The selected word defines the **exact** preconditioner used henceforth. Multiplying on the last $M$ coordinates or undoing that multiplication is efficient with the word loaded, by a reversible range check and an index shift. The word may depend on the entire prefix of earlier phase labels.

### 3.2. The reduction and its truncation

Write the preconditioned unitary as

```math
 V'=(I_{d-M}\oplus P)V=\begin{pmatrix} A&B\\ C&D\end{pmatrix}
```

in dimensions $k,s$. For a diagonal unitary $Z$ on $s$ coordinates define

```math
 F(Z)=A+BZ(I-DZ)^{-1} C.
```

For $v=(I-DZ)^{-1}Cu$, one has $V'(u,Zv)=(F(Z)u,v)$. Taking norms proves $F(Z)$ unitary. Only one recursive call, to the family $F(Z)$ controlled by $Z$, will be used.

Choose a visit cutoff $L\ge1$. For the least power of two $`Q>L\max(1,s^L)`$, use uniform $z$ in the group $\mathcal Z=(\mathbb Z/Q)^{L+1}$ and

```math
 Z_{ii}=\exp(2\pi i\, z\cdot a_i/Q),\qquad a_i=(1,i,i^2,\ldots,i^L),\quad 1\le i\le s .
```

Define $R_L$ on $(x,y)$ of dimensions $k,s$ by the uniform superposition over $z$ of

```math
 |z\rangle\left(x+\sum_{\ell=1}^{L} B Z(DZ)^{\ell-1}y\right),
```

with common normalization $|\mathcal Z|^{-1/2}$. Define $E_L$ by replacing $(B,D,Z)$ with $(C^\dagger,D^\dagger,Z^\dagger)$. Different lengths have orthogonal first-coordinate frequencies, including length zero. Since $B^\dagger B+D^\dagger D=I$, the squared norms of successive terms telescope. In particular for either map $S$,

```math
 0\le I-S^\dagger S\le 4^{-L}I .
 \tag{4}
```

For $E_L$ use $CC^\dagger+DD^\dagger=I$. The infinite series maps differ from their truncations by norm at most $2^{1-L}$ each, even without frequency orthogonality in the tails.

Let $\widetilde F$ be the direct sum over $z$. The adjoints of $`E_\infty,R_\infty`$ on $|z\rangle u,|z\rangle F(Z)u$ respectively give $(u,Zv),(F(Z)u,v)$ with the common normalization. The second assertion follows from $v=Z^\dagger B^\dagger F(Z)u+Z^\dagger D^\dagger v$, by applying $V'^\dagger$. Consequently $`V'E_\infty^\dagger=R_\infty^\dagger\widetilde F`$ and

```math
 \|\widetilde F E_L-R_L V'\|\le 2^{2-L}.
 \tag{5}
```

We next implement the two encoders with clean work to small error, run the child between the input encoder and inverse output encoder, then undo the preconditioner. This uses the child once. The active dimension shrinks by at least a $2^{-15}$ fraction, so there are at most $`J_*=2^{16}(n+1)`$ nonterminal levels. The terminal dimension is bounded by the fixed constant $2^{16}$.

### 3.3. Constant query cost of each encoder

The following details establish uniformity even for the controlled families. For each eliminated input label $i$ and each $z$, let $u_{\ell,i}=BZ(DZ)^{\ell-1}|i\rangle$. Prepare, retaining the saved input label, the good part

```math
 \frac12\sum_{\ell=1}^L\sqrt\ell\,|\ell\rangle u_{\ell,i}
```

with an orthogonal failure flag completing the norm to one. This is possible since $`\sum_{\ell\ge1}\ell\,4^{1-\ell}=16/9`$. For a kept label use length zero and half the corresponding basis vector. Prepare this coherently over uniform $z$.

Transform $z$ to frequency coordinates with the Fourier sign that reads out positive frequencies. Each length- $\ell$ monomial in the good eliminated part has frequency $`w=\sum_{a=1}^\ell a_{i_a}`$ for a multiset of visited labels that contains the saved label $i$. There is no wraparound, and the first coordinate gives $\ell$. The power sums through degree $\ell$ determine the multiset over the integers, since the recurrence $`j e_j=\sum_{a=1}^j(-1)^{a-1} e_{j-a}p_a`$ with $e_0=1$ recovers all elementary symmetric coefficients from power sums $p_a$, and thus the monic polynomial of the roots. A PSPACE lookup can simply enumerate sorted lists and test the sums. For $E_L$ reverse the sign of the frequencies.

At each valid nonzero frequency, take the distinct labels of that multiset and pad with fresh distinct dummy labels to exactly $\ell$ elements. Undo a preparation of their uniform superposition on the saved label register. The amplitude on its zero state from every possible original label is $1/\sqrt\ell$, cancelling the factor $\sqrt\ell$. At frequency zero erase the kept label using the retained output index. XOR off the visit length using the frequency and invert the Fourier transform. Invalid frequencies may use any fixed reversible convention, since the ideal good part has no support there. On selecting success flag, zero saved label and clean work, the resulting block is **exactly** $S/2$, for $S=R_L$ or $E_L$. The saved label can use an enlarged register for the dummy symbols. Input and selected output subspaces are ordinary efficiently testable coordinate subspaces.

For clarity, controlled preparation of a normalized vector with polynomial-space entries and at most $K=2^{\mathrm{poly}(n)}$ coordinates uses two word lookups to any precision $\tau=2^{-\mathrm{poly}(n)}$ needed here. Round coordinates to a dyadic grid with vector error $\le\tau/16$, obtaining a nonzero vector $a$. Use exact rational weights $`|a_x|^2/\|a\|^2`$. With $Q'$ a power of two at least $256K/\tau^2$, take floors of $Q'$ times cumulative weights, giving consecutive intervals with starts $l_x$ and widths $d_x$. The sum of absolute probability errors is at most $2K/Q'$, so the Euclidean error in square roots is at most $\sqrt{2K/Q'}$. On uniform $`t<Q'`$ look up its interval index $x$ and a word depending only on $x$ and the external controls, containing $`l_x,d_x`$ and the rotation data below. Subtract $l_x$. The offset is now uniform on $`[0,d_x)`$ conditional on $x$. Undo an efficient preparation of this uniform state, apply the phase of $a_x$, then erase the word by looking it up from $x$. Empty intervals need no phase. To prepare the offset, one can sequentially rotate the prefix bits using the counts of valid completions. At any depth at most one prefix has two unequal nonempty child counts, all others need only deterministic gates or Hadamards. Thus polynomially many precomputed rotations suffice. Normalizing the rounded vector costs at most another $\tau/16$ in norm. Compile the rotations to total error $\le\tau/2$, which gives error below $\tau$ including leftover work. Orthogonal saved controls make this an operator bound on the initialized input subspace. For inverse erasure only the adjoint row of this preparation is selected, so the same bound applies. Equivalently each approximate prepared unit vector can be aligned to the ideal by a unitary within $2\tau$ of identity on its controlled block, by a two-dimensional rotation including phase. This gives nearby full extensions for the block argument.

All rotations here can be specified by polynomial-length words found in polynomial space. Use determinant-one single-qubit words from [HOZ, Lemma B.22](https://arxiv.org/abs/2611.02819v1), putting a desired scalar phase and its inverse on the two levels of a fresh qubit when necessary. Search with a finite-precision slack test. Binary Fourier transforms use Hadamards, swaps and controlled phase rotations, also polynomially many. Their approximation descriptions can be loaded and erased together. All exact control logic uses the gate implementations above. In particular the selected block can be made within $\tau_0$ of $S/2$ for any desired inverse-exponential tolerance with polynomial logarithm by choosing the individual errors sufficiently small. This takes only a constant number of Boolean queries per block.

If $`A_*`$ is the block of the actual unitary $`U_*`$ between input and output coordinate projections $`P_0,P_1`$, then
$`-U_*(I-2P_0)U_*^\dagger(I-2P_1)U_*`$
has corresponding block $`3A_*-4A_*A_*^\dagger A_*`$ by multiplication. For $`\|A_*-S/2\|\le\tau_0`$, the amplified block differs from $S$ by at most $15\tau_0+4^{-L}/2$ by telescoping and (4). Taking $\tau_0\le4^{-L}/32$ gives error $\le4^{-L}$. Unitarity and (4) now bound the norm outside the selected output by $`\sqrt{3}\,2^{-L}`$. Hence each full encoder on clean inputs is within $3\cdot2^{-L}$ of the indicated embedding of $S$. The inverse encoder is used by comparing to its **forward** action on $V'$ applied to the input, so no hypothesis on its behavior on dirty work is needed. Equation (5) and the triangle inequality give additive error at most $10\cdot 2^{-L}$ per level in addition to the child error. In applying the child error guarantee one compares first to the ideal encoded input, of norm at most one by (4), so no multiplicative error factor occurs. Choosing $`L=\lceil\log_2(32(J_*+1)/\epsilon)\rceil`$ and terminal error $\le\epsilon/2$ suffices. At the bounded terminal dimension load and undo the description of a gate word approximating the required controlled block. Such words follow from fixed-dimensional unitary synthesis, for example two-level elimination with phases on an extra qubit as above, and can again be found by finite-precision exhaustive search. The number of lookups per level is absolute.

### 3.4. Why the lookup language is in PSPACE

Dimensions, cutoff, gate counts, register lengths and the unrolled circuit layout are fixed from the size and accuracy. All phase labels along a path have polynomial total length. First fix the preconditioner words along the requested path **top down**. The test at a level uses only earlier words and the current candidate. Store only the chosen words and recompute matrix entries as needed. Pack all word requests into a single language with tags for the task, the unary input size, the level, the phase history, the local indices and the parity mask. Pad descriptions to fixed polynomial lengths and answer malformed requests with zero. In particular later calls at higher precision never change a chosen word.

For detail on precision, with ancestors fixed, to evaluate a child entry to error $2^{-b}$ one may truncate $(I-DZ)^{-1}$ after $b+5$ terms (increase $b$ to at least one). Evaluate this polynomial in the four blocks on dyadic approximations. If all blocks and $Z$ change by at most $\alpha\le1/32$ in norm, then $`\|D' Z'\|\le 3/4`$ and the polynomial changes by at most $256\alpha$, independently of the cutoff. Indeed telescope powers using $\sum_{\ell\ge1}\ell(3/4)^{\ell-1}=16$, the undifferenced sum at most four, and the outside factors of norm at most $1+\alpha$. The omitted ideal tail is at most $2^{1-(b+5)}$. Thus entry precision $b+O(n+1)$ at the parent suffices, since a matrix of size at most $2^n$ has norm at most $2^n$ times its maximum entry magnitude. Forming the preconditioned parent by a stored circuit times the original matrix also costs only $O(n+1)$ extra bits using unitary norm bounds. Entries of a stored polynomial-length circuit are computable to this precision by enumerating paths, and roots of unity by ordinary series arithmetic. Dyadic products and sums of the truncated series can be accumulated exactly by enumerating paths of polynomial length with polynomial-bit factors. The common denominator and the logarithm of the number of terms are polynomially bounded. Rounding back to the requested precision before returning keeps the precision requests additive along the depth.

The moment test uses $O(r)$ matrix factors and the same path enumeration with polynomial precision, since the change in the trace of a product of contractions is bounded by dimension times the telescoped norm error. Likewise the encoder coefficients use length at most $L$, and the failure amplitudes can be computed by square roots to the needed precision (doubling requested precision before a square root suffices near zero). Cumulative squared dyadic weights are summed with a polynomial-bit counter and accumulator. All rounded zero tests are on finite strings. No recursive estimate of a parent matrix invokes an unresolved selection at the same or a deeper level. A depth-first evaluation therefore uses polynomial space, including the stack. This proves the synthesis lemma.

Finally [HOZ, Proposition 4.5 and the bound used in Corollary 4.8](https://arxiv.org/abs/2611.02819v1) give for $\gamma=\delta^2/2^{16}$ an exact unitary family $W$ with PSPACE-computable entries within operator norm $16\sqrt\gamma=\delta/16$ of the target up to a scalar phase for all sufficiently large sizes. Apply the lemma with $\epsilon=\delta/8$. The resulting output error is at most $`3\delta/16<\delta/4`$ by tracing out work. Equations (2) and (3) prove the theorem. For an arbitrary accuracy polynomial one can round the requested tolerance down to a comparable dyadic using a polynomial majorant.

## 4. Sharpness for these verifiers

Let the circuit and target both be the identity, with $q$ zero phase queries and all $G_i=I$. Use input $|0^n\rangle$. It suffices to rotate one bit, writing $`u(\beta)=\cos\beta\,|0\rangle+\sin\beta\,|1\rangle`$ with the other bits fixed. Take

```math
 \theta=4\delta,\quad \alpha=\theta/(q+1),\quad c=\cos(\alpha/2),\quad a_0=m/N=1-h .
```

At zero the actual input is kept. For query $j$ the prover supplies the honest annotated pair on $u(j\alpha)$, and at the final tag it supplies $u(\theta)$. This is legal on the specified input by tag-controlled rotations. All decision proofs and erasures are honest. The proof test loses nothing. Every known-gate pair in the erasure test has an angle difference $\alpha$, so the plus component on each of its positions is $c$ times the unit midpoint ket. Therefore

```math
 1-p_3=\tfrac12 a_0(1-c^2).
```

The conditional output has distance $`(h/p_3)\sin\theta>\delta`$ from the input, because all other outputs equal the input and $h\ge1-\delta/4$ for $N_3$. Meanwhile $1-p_3\le\delta^3/(2(q+1)^2)$ using $\sin x\le x$ and $a_0\le\delta/4$.

In turn four the cheating prover maps each **normalized** successful non-extra position to $u(\theta)$ with identical blank work, separately for each tag and challenge. It can do this unitarily for the chosen fixed input, because it has the entire corresponding ket and returns the tag. At extra finals the data already equal $u(\theta)$. In the proof experiment the last projection now passes exactly. In the erasure experiment the first $m$ amplitudes have a factor $c$, and all others have factor one. Thus

```math
 1-p_4=\tfrac12[1-(h+a_0 c)^2]\le a_0(1-c)\le \theta^2/[8(q+1)^2].
```

The conditional output is pure at distance $`\sin\theta>\delta`$. This accounts for the loss at **both** projections, including loss of norm before the last one. Together with (2)–(3) these violations give matching orders for the largest certifiable gap of the specified tests on the padded identity instances. They do not imply a lower bound for optimally chosen circuits for the identity.

Even changing the four-turn clock to amplitudes $\sqrt{\pi_t}$ for any probability distribution and projecting each pair onto the direction of its original two amplitudes does not remove the obstruction. A pair of total mass $`\mu>0`$ with relative weights $\lambda,1-\lambda$ leaves the data vector $\lambda u(i\alpha)+(1-\lambda)u((i+1)\alpha)$ multiplying the original amplitudes. Its squared norm is $1-2\lambda(1-\lambda)(1-\cos\alpha)\ge c^2$. Zero-mass pairs can be skipped. After the same normalization-dependent cheating response and projection back onto the original clock, the erasure success amplitude is at least $\sum_{\rm pairs}\mu c+h\ge c$, where now $h$ is the mass on extra finals. Thus even for this enlarged class of clocks the rejection probability is $O(\delta^2/(q+1)^2)$. The argument uses the displayed adjacent pair tests and availability of all tested data to the finishing prover.

## 5. A direct four-turn variant for an existing protocol

There is also an independent way to obtain the fourth-turn improvement in the original round parameter, without any oracle representation. Suppose the original $k\ge1$ turn protocol has perfect completeness, threshold $1/2$, and error at most $\delta/4$. Purify it as verifier unitaries $V_j$ on private $Z$ and message $M$, with prover acting on $M$ and its own memory. Use $N$ the least power of two at least $2(k+1)$, with positions $0,\ldots,k$ after successive full steps, plus extra finals. Request the states as in turn 1, including both $Z,M$ in the data, keeping the actual initialized $Z$ and a zero $M$ at zero. The returned label is XORed off into auxiliary prover work. This gives normalized $v_t$ with $v_0=J|\psi\rangle\otimes e$ (here $J$ initializes $Z$) and identical finals. Include all auxiliary work, including the displaced swap partner, on the prover side for the next operation. At zero the message may be chosen freely by the reconstructed first prover.

Choose a fair parity and pair positions $j-1,j$ of that parity of $j$. Undo $V_j$ at the later endpoint. Send only the message and auxiliary prover work, with the endpoint and challenge tag, holding $Z$. Let the prover act, return the tag and work, XOR off the tag, and perform the plus projections on these pairs. At all unpaired finals check the original flag. Extra finals always use the same dummy tag. The honest prover acts by the inverse original prover operation on the later endpoints and identically elsewhere. Now perform the fourth turn as in Section 2, keeping $Z$ at extra finals and receiving the finished $Z$ elsewhere. In the original honest interaction $Z$ may be entangled with the prover. On each tested tag the honest finishing operation maps the whole joint image isometrically to the honest final joint image, including the entangled work. On extra finals it does nothing except clean tags. This gives perfect completeness.

For each edge let $`A_j,B_j`$ be the isometries on the prover side enacted on its two endpoints, including creation and XOR of the tags. Append common fresh ancillas to the domain so they extend to unitaries in the same space. Then $`Q_j=B_j^\dagger A_j`$ is a legal prover operation on the message and enlarged memory. The plus losses give

```math
 \sum_{j=1}^k\|V_j Q_j v_{j-1}-v_j\|^2\le4N\Delta,
```

with zero ancillas implicit. Telescoping shows the final joint state of the reconstructed original interaction is within $`d_*=2\sqrt{kN\Delta}`$ of $v_k$ in vector norm. Its initial auxiliary state can be prepared by that prover on the first turn. The unpaired extra finals have mass $h\ge1/2$, and checking the flag there gives rejection probability $\le\Delta/h$ on $v_k$. Therefore the reconstructed prover accepts with probability at least $`1-\Delta/h-d_*`$. Take $`\Delta<\delta^2/(1024 k N)`$. This probability exceeds $1/2$, and $`d_*<\delta/16`$. Its unconditional output is within $`\delta/4+\Delta/h+d_*`$ of the target, so the reduced output of $v_k$ is within $`\delta/4+\Delta/h+2d_*`$. The extra final vectors before the uniform projection have now themselves been flag-projected. Normalizing them changes their reduced output by at most $\sqrt{\Delta/h}$ from that of $v_k$, by the pure-state projection formula. The variance estimate of Section 2 applies to their unnormalized vectors too, bounding distance to their normalized directions by $\sqrt{\Delta/(hp)}$ on average. Summing gives error below $\delta$. This directly replaces the $\delta^3/k^2$ gap by order $\delta^2/k^2$ with one extra turn.

## 6. A restriction on every perfectly complete verifier

The following argument does not assume a history construction or a round bound. Fix a perfectly accepting honest prover whose maximum output error is $\delta_h\le\delta$. Immediately before any of its moves let $\rho_\psi$ be the joint state of **all** registers it can act on, including the message, on input $|\psi\rangle$. Put $g=1-s$ and $g'=\min(g,1/2)$. Then

```math
 \boxed{\sup_{\psi,\phi}\mathrm{TD}(\rho_\psi,\rho_\phi)
 \le (1+\sqrt5)\sqrt{\delta_h}+\frac{\delta}{\sqrt{g'(1-g')}}.}
 \tag{6}
```

This is an ordinary state diameter. No bound with an arbitrary entangled reference is asserted.

**Proof.** Purify all work. Write $A$ for the honest prefix isometry up to the specified move, $B$ for the entire honest continuation, $T=BA$, and $S=BHA$ for an inserted Hermitian unitary $H$ on the prover's accessible registers. Identities on other wires are implicit. The verifier's final acceptance projection $\Pi$ satisfies $\Pi T=T$. For any $`0<u<g'`$ let $c=\sqrt{1-u}, t=\sqrt u$. The prover can insert $cI\pm itH$, giving the two isometries $cT\pm itS$. Their rejection probabilities on every input are at most $u$, so both satisfy the output soundness conclusion.

Take orthogonal unit vectors $x,y$ and write $X=Ux,Y=Uy$ for the target outputs. Set $O=|X\rangle\langle Y|\otimes I$ times $\Pi$. The absolute off-diagonal element of an accepted output between $X,Y$ on input $x$ is at most $\delta$, even before normalization. Indeed its absolute value is witnessed by a norm-one Hermitian exchange observable with a suitable phase, whose expectation difference is twice that absolute value. Subtract the two unnormalized expectations of $O$ and divide by $2ct$ to obtain

```math
 |\langle Tx|O|Sx\rangle-\langle Sx|O|Tx\rangle|\le\delta/(ct).
```

The second term has modulus at most $\sqrt{\delta_h}$, since the probability outside $X$ in $Tx$ is at most $\delta_h$. Define $a_x=(\langle X|\otimes I)Tx$ and $a_y$ analogously. The two vectors obtained by projecting $T((x\pm y)/\sqrt2)$ onto $(X\mp Y)/\sqrt2$ each have norm at most $\sqrt{\delta_h}$ and sum to $`a_x-a_y`$. Hence $`\|a_x-a_y\|\le2\sqrt{\delta_h}`$. By orthogonality,

```math
 \|Ty-O^\dagger Tx\|^2=\|Ty-Y\otimes a_y\|^2+\|a_y-a_x\|^2\le5\delta_h.
```

We conclude $|\langle y|A^\dagger H A|x\rangle|=|\langle Ty|Sx\rangle|\le(1+\sqrt5)\sqrt{\delta_h}+\delta/(ct)$. Taking $x,y$ to be the normalized sum and difference of extremal eigenvectors bounds half the spectral spread of $A^\dagger H A$. This bounds half the expectation difference on *any* input pair. Maximizing over $H$ gives trace distance by choosing the sign of the state difference, and $u\uparrow g'$ proves (6).

In particular, if a prover can read a branch of input-independent probability $\beta$ on which it can distinguish a fixed input pair perfectly, then $\beta$ is a lower bound on the left side. At turn 2 of Section 1, $\beta=(N-1)/N$ by the tag and data wires. This explains why merely strengthening subsequent checks while keeping that first request and small honest output error cannot give a constant threshold. For $`\beta>(1+\sqrt5)\sqrt{\delta_h}`$, (6) forces

```math
 g'\le 2\delta^2/(\beta-(1+\sqrt5)\sqrt{\delta_h})^2.
```

This distinguishes a property of the interactive implementation from the acceptance-effect rigidity of [HOZ, Lemma 3.2](https://arxiv.org/abs/2611.02819v1). Even an exactly constant acceptance effect for the honest prover supplies no direct bound on an intermediate message.

### Two examples showing the powers in (6)

For identity synthesis use a dummy first message and send a probe in state $\omega_i$ controlled on the first input bit $i$. Let $\omega_0$ be uniform on $2^d$ strings and let $\omega_1$ have the sign flipped on one string. Their real inner product is $\lambda=1-2^{1-d}$, and their distance is $a=\sqrt{1-\lambda^2}$. These preparations are exact with the stated gates. Take $d\ge3$ growing logarithmically in $n$.

First, discard the reply and always accept. All strategies give dephasing with off-diagonal multiplier $\lambda$, whose maximum distance from the input is $(1-\lambda)/2$. In fact the two first-bit components are orthogonal and the product of their norms is at most $1/2$, attained at equal weights. The view diameter is $a$, of order $\sqrt{\delta_h}$ even at threshold $1/2$.

Second, ask for the probe back, invert the controlled preparation and accept only on zero. The honest error is zero. For any reply isometry $R$ with private work absorbed into its output, write

```math
 R\omega_i=\omega_i\otimes e_i+b_i,\qquad
 (\langle\omega_i|\otimes I)b_i=0,\qquad r_i=\|b_i\|^2=1-\|e_i\|^2 .
```

For input weights $`p_0,p_1`$, the loss is $`l=p_0r_0+p_1r_1`$. Isometry of $R$ gives

```math
 \lambda |1-\langle e_0,e_1\rangle|
 \le a(\sqrt{r_0}+\sqrt{r_1})+\sqrt{r_0r_1}
```

by expanding the inner product and projecting the cross terms perpendicular to the corresponding probe. In the normalized basis of the two input components the diagonal contribution to trace distance after acceptance is at most $l/(1-l)$, since each diagonal change is $`p_i(l-r_i)/(1-l)`$. The off-diagonal contribution is at most

```math
 \frac{\sqrt{p_0p_1}}{1-l}\big(l+|1-\langle e_0,e_1\rangle|\big).
```

Zero-weight cases follow directly. Using $\lambda\ge1/2$, $`\sqrt{p_0p_1}(\sqrt{r_0}+\sqrt{r_1})\le\sqrt l`$ and $`\sqrt{p_0p_1r_0r_1}\le l/2`$, the error for $`l<g`$ is at most $(4g+2a\sqrt g)/(1-g)$. For instance take $g=a^4$ for sufficiently large $d$. The allowed error can be chosen of order $a\sqrt g$, while the view diameter is $a$. This matches the second term of (6) in order when the honest output is exact.

## 7. Verification scope

The accompanying Python program uses exact integers and rational arithmetic. It checks finite examples of the decision-sector inequalities, common erasure action, history constants and attacks, weighted projections, preconditioner estimates, feedback identities, frequency decoding, index erasure, amplification, interval rounding and the probe examples. The drift tests replace the angle by $4(q+1)\arctan(\delta/(q+1))$ so the rotations have rational entries. Run `python3 -B verify_all.py` from the deliverable directory. Its negative controls deliberately violate key hypotheses. These checks exercise the algebra and parameter choices. The all-size conclusions rely on the proof and the cited standard results.
