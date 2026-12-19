# When can the same two DIQKD boxes be used again?

## Result and scope

Consider classical trusted users, reliable authenticated public discussion and two isolated quantum measurement boxes. Assume no bound on the boxes' finite memory and no reset between sessions. The following results distinguish two specifications of the returned resource.

* **Unrestricted reuse with a recognizable handover.** If the class permits the local classical measurement record on even one side to be available through the returned resource, then, with no prior shared secret and perfect correctness, the distance from an independent $\ell$-bit key resource is at least $p(1-2^{-\ell})$, where $p$ is the real success probability. Section 1 gives the sharp version with an initial shared secret and a correctness error. It applies even to private randomized classical postprocessing.
* **Bounded interaction with genuine returned boxes.** Sections 2–7 give a protocol and a single simulator. Successful keys can be used immediately. Subsequent interactions may depend on all the keys and on quantum side information. The devices can be used for $N$ successive key blocks, stopping publicly at the first failure, with additional black-box access between blocks and after termination. A sufficient budget is in terms of the number of leaves of the permitted interaction tree. This counts traffic in **both** directions. Trusted protocol messages have separate, much smaller costs than counting the entire public transcript as external traffic.
* For example, with 16 blocks of 65,536 magic square rounds each, a public stopping time and **128 additional bits of arbitrary interactive traffic in total**, the construction gives 27,152 application bits on full success with distinguishing advantage below $2^{-68}$. A variant with polynomial-time decoding gives 25,264 bits under the same bound. All blocks give positive key. Perfect honest measurements succeed except for a stated reconciliation error. The result uses no preshared pads. Authentication is a resource assumption.
* **A test for a specified continuation.** Section 9 gives an exact recursive criterion for the error of replacing an already shared key by an independent one in a finite classical interface with quantum side information. Even if the simulator is optimized, the replacement error is within a factor of two of the best distance under the stated closure assumption.

This is a finite-use security theorem and a converse for a specified unrestricted model. It does not characterize every intermediate interface or claim general impossibility for an interface that hides the phase boundary and cannot disclose a record. No independence of inaccessible physical memory is claimed.

## 1. The cost of a disclosable record

Let the parties start with independent private tapes and a common classical seed with at most $D$ values, independent of the devices and tapes. Any additional correlation comes via the boxes. Fix the public protocol, with a common public success flag and a fixed key alphabet of size $M$ on success. Write $p$ for real success probability and $e$ for the **unconditional** probability of success with different keys. Suppose the accessible data in a key-independent continuation include the public transcript and Alice's complete classical device dialogue, jointly denoted by $Z$. Include the schedule, lengths and any public coins. It suffices that these data be recoverable with error at most $\eta$ on the real system. The ideal system can have an arbitrary simulated transcript and acceptance probability. Its accepted key is uniform and independent of the data for this continuation.

For $D\le M$ the distinguishing distance satisfies

```math
                 d\ \ge\ p(1-D/M)-e-\eta.                 \tag{1}
```

**Proof.** First use the actual record. Conditional on $Z=z$ and seed $b$, the two users' remaining private randomness is independent. Indeed, for fixed tapes $a,c$ the probability weight of the transcript and Alice dialogue factors as

```math
  P_A(a)\,{\bf1}\{\text{Alice consistent with }a,b,z\}
  \ \cdot\ P_B(c)\sum_w {\bf1}\{\text{Bob consistent with }c,b,z,w\}\,Q(z,w).
```

Here $w$ is Bob's device dialogue. $Q$ is the weight supplied by the joint device process for the specified inputs and outputs, obtained by composing its instruments along that history. It need not factor across the devices. All dependence of the process on the private tapes passes through the specified interfaces. Public consistency includes termination. This gives the factorization also for interactive adaptive protocols. Consequently the conditional key law is a product $`a_k b_l`$ (using $`a_k,b_l`$ now for probabilities).

For each $z$, collect one most probable Bob key per possible seed into a set of size at most $D$. For a given seed, outside this set $b_k\le 1/2$, so $`a_k b_k\le a_k(1-b_k)`$. The real accepted diagonal mass outside the sets is thus at most $e$. If ideal success has probability $q$, the overlap of the two accepted laws is at most $Dq/M+e$, and abort overlap is at most $1-\max(p,q)$. Total variation is one minus overlap, so the distance is at least $\max(p,q)-Dq/M-e\ge p(1-D/M)-e$. Imperfect availability changes the real distribution by at most $\eta$ by coupling. This proves (1). For $e=\eta=0$ equality is possible at the level of these resources by outputting the uniform seed in a fixed $D$-element subset, with independent common success of probability $p$.

**Interface qualification.** A phase-labelled, unrestricted DI specification quantifies over all box behaviors. Classical copies of the local inputs and outputs are compatible with any honest first-phase behavior. If a box recognizes the start of unrestricted service, its subsequent classical output behavior may include that record. A fixed known local call count on success suffices for recognition on the accepted branch even without a phase label. For bounded records an unrestricted sequence of ordinary binary replies has enough alphabet for this case. No physical memory inspection is needed in this specification. Thus high honest success and a net expansion of secret key cannot coexist with the universal independence guarantee in this model. The predicate here is availability in the allowed resource class. Mere internal persistence, a single restricted query, or a compulsory continuation that is indistinguishable to the box from the original run does not by itself imply that predicate.

## 2. Real and ideal systems for the constructive result

Use the following precise restriction of the interfaces.

1. The initial joint state of the boxes and exterior system $E$ is arbitrary. Include in $E$ every exterior reference and private workspace. The boxes may start with all the entanglement they will need. There is no trusted initialization of their internal state. Work in arbitrary finite dimensions. Each round uses fresh independent uniform local inputs. Outputs are fixed before further inputs. There is no communication between the two sites during a round. For the proof, between rounds even arbitrary internal joint evolution independent of the exterior is harmless.
2. The trusted controllers have independent private coins, synchronous authenticated public messages with guaranteed delivery, and exclusive access to their local records. They run the code below autonomously. Boxes see their prescribed local inputs. Public settings, seeds, discussion, application outputs and external timing are **not** broadcast into the boxes. No external quantum source feeds them during the run outside the specified interface. All externally observable timing and message formats are fixed given the protocol and public flags. Malformed responses are locally mapped to fixed allowed answers on deadline.
3. Between blocks and after termination there can be other interactions with the boxes through a fixed finite classical tree. An input node lets the exterior choose a symbol. A reply node lets the device side return a symbol. Include both sites and any further communication across this boundary. The tree may branch on previous such symbols and public success flags. Its shape and slot positions are fixed independently of the hash coins, raw data and keys. Actions in the tree can depend arbitrarily on available information. There are no extra slots before the first block, whose preparation is already arbitrary. Every reached block runs to a flag. Stop the key protocol on first failure or after block $N$ and allow the remaining service specified on that branch, then permanently close these ports. An optional action, silence or early close is a symbol if observable. One may pad unused slots.
4. Count the number $L$ of leaves **with at least one success** in the protocol tree, including the flag history. Count every allowed path, even one that has probability zero with a particular device or tester. Do not branch the count on trusted settings, hash descriptions, syndromes, ciphertexts or issued keys. These will be treated separately. If the extra ports allow $B$ scheduled binary symbols in total, then $L\le N2^B$. Without extra ports $L=N$ because after first success there are $N$ possible numbers of successes. Arbitrary key applications and communication that do not cross back into the protected system are free.

The distinguisher controls the exterior, including the users' application interfaces. It can retain a quantum reference, see both copies of keys and select later actions using them. Distance is the supremum of the absolute difference in the probability of a final bit. A bound therefore persists under any further wiring that respects the interfaces, by absorbing it into the distinguisher. This is an interactive resource comparison, without conditioning on successful completion.

In the **ideal system** a simulator runs the device process with the same initial interface, passes the allowed service through, and simulates both internal controllers. It uses the true internal raw strings to decide the flags by a Hamming test below. It shows the true first syndrome, fresh uniform strings for subsequent encrypted syndromes, and independent public protocol coins. Each success triggers a separate ideal key resource that gives both users the same fresh uniform string. The simulator does not receive it. In particular it does not need the distinguisher's strategy. Correlations caused by an exterior user feeding information back through allowed ports occur in both systems. Independence means the simulator and residual device process have no direct access to the ideal key. It does not require statistical independence from inputs chosen using that key.

## 3. Protocol and bound

Fix $N\ge1$. For block $i$ fix a round count $n_i$, a Hamming radius $`0\le d_i\le n_i`$, a syndrome length $m_i$ and an application length $\ell_i$. Set $m_{N+1}=0$. All lengths are in bits. Arithmetic on strings is over $\mathbb F_2$.

* For each round Alice supplies a uniform row $`x\in\{1,2,3\}`$ and gets a row of three signs with product $+1$. Bob independently supplies a uniform column $y$ and gets three signs of product $-1$. After the block they publicly exchange settings. The signs in the intersection, converted to bits, form Alice's $X_i$ and Bob's $W_i$. Winning a round means matching at the intersection.
* After these outputs Alice publishes a fresh independent uniform binary matrix $H_i$ of size $`m_i\times n_i`$. Put $`T_i=H_iX_i`$. Alice sends $`C_1=T_1`$ or, for $`i>1`$, $`C_i=T_i\oplus P_i`$, using the pad reserved at the previous success. Bob removes his corresponding pad. He looks for a unique string within distance $d_i$ of $W_i$ having the received syndrome. He publicly announces success exactly if there is one, retaining that string as his estimate. Failure ends key generation.
* At success Alice publishes the independent seed of a uniform affine binary map $F_i$ from the **entire concatenated prefix** of length $`\sum_{a\le i}n_a`$ to $`r_i=\ell_i+m_{i+1}`$ bits. Each user applies it to their local version of this prefix. Split the result into the released key $K_i$ and the private next pad $P_{i+1}$. Release $K_i$ immediately. The pad is never exported. Keep the prefix private for the later hashes.

Here a uniform affine map has independent fair matrix and translation bits. Efficiency of decoding and public randomness consumption are not optimized.

For any $`0<z_i\le1`$ put

```math
\begin{split}
 V_i&=\sum_{a=0}^{d_i}\binom{n_i}{a},\qquad
 c_i=z_i^{-2d_i}\left(\frac{36+z_i}{37}\right)^{n_i},\\
 R_j&=\sum_{i=1}^j r_i,\qquad b_j=m_1+R_j,\qquad
 Q_j=\prod_{i=1}^j c_i .
\end{split}
```

For $d_i=0$ one may take $z_i=0$ with the prefactor one.

**Theorem.** The distance from Section 2's ideal system is at most

```math
 \boxed{\displaystyle
 \sum_{i=1}^N V_i\,2^{-m_i}
 +\frac12\sqrt{L\sum_{j=1}^N(1-2^{-r_j})\,2^{b_j}Q_j}.}       \tag{2}
```

In particular each syndrome contributes just once to $b_N$. Each earlier prefix must already finance the next pad. The previous keys stay in the joint comparison even on a later abort.

**Reconciliation.** Compare with a reference execution that succeeds exactly when $`d_H(X_i,W_i)\le d_i`$, and on success gives Bob the right estimate. At the first possible difference all previous pads agree. For each other candidate in the ball the chance of syndrome equality with $X_i$ is $2^{-m_i}$, as $H_i$ is fresh after the strings are fixed. The union bound covers also the case that $X_i$ is outside the ball. Until the first difference the executions can share their complete classical history and conditional quantum state. The total cost is at most the first term of (2).

**Honest implementation.** Let $Z=\mathrm{diag}(1,-1)$, let $X$ be the bit flip, and put $J=ZX$ by ordinary one-qubit matrix multiplication. Use the array

```math
 \begin{pmatrix}
 -Z\otimes I &-I\otimes Z &Z\otimes Z\\
 I\otimes X &X\otimes I &X\otimes X\\
 Z\otimes X &X\otimes Z &-J\otimes J
 \end{pmatrix}.
```

Each entry is a real symmetric reflection. Entries commute within rows and within columns, and the products are $+I$ along rows and $-I$ along columns by $XZ=-ZX$. Measure a row and the transposed column on the two halves of $\frac12\sum_{t=0}^3|t,t\rangle$ per round. For each entry $O$, $(O\otimes O^{\mathsf T})$ fixes this state. Thus perfect isolated honest rounds always win. With honest service that preserves unused pairs, all blocks succeed except with probability at most the reconciliation term. More generally add the probability that some honest raw distance exceeds its radius.

## 4. A one-round inequality with an exact certificate

Consider a third party given both settings, attempting to output the common intersection sign. For any tripartite quantum strategy let $\delta$ be the probability that the three signs are not all equal. We show

```math
                              \delta\ge 1/37.                \tag{3}
```

Purify the state to a vector $\psi$ and dilate each party's measurements to projective ones. This is possible simultaneously for the finite input list by using fresh local ancillas initialized to a fixed vector, implementing the isometry $`v\mapsto\sum_o\sqrt{M_o}v\otimes |o\rangle`$ for the chosen POVM, extending to a unitary and pulling the outcome projectors back by that unitary. Assign all outcomes valid parities. Let $`A_{xy},B_{xy},D_{xy}`$ be the resulting sign reflections. Alice's row and Bob's column have the same commuting product relations as the required output signs. Different parties commute.

In the following word $AB_{ij}$ denotes $`A_{ij}B_{ij}`$ and likewise for the other pairs. In order, take the ten factors

```math
 BD_{23},\ AB_{11},\ AB_{21},\ AB_{31},\ AB_{33},
 \ AB_{32},\ AB_{22},\ AD_{23},\ AB_{12},\ AB_{13}.
```

Their product is $-I$. In Alice's subsequence cancel $31,33,32$, then $21,22,23$, then $11,12,13$. In Bob's cancel $11,21,31$, then $32,22,12$, then $23,33,13$. The two third-party letters cancel. This identity holds also under any permutations of the row and column names.

Let $v_t$ be the product of the first $t$ factors applied to $\psi$, with $v_0=\psi$ and $`v_{10}=-v_0`$. The squared length of step $t$ is four times the corresponding pair disagreement probability, since the preceding product is unitary. For any such path,

```math
 \sum_{t=1}^{10}\|v_t-v_{t-1}\|^2
 \ \ge\ (18/185)\sum_{t=0}^9\|v_t\|^2 .
```

Indeed the shift with negative wraparound is unitary and has eigenvalues $\exp((2k+1)\pi i/10)$ for $`0\le k<10`$, by its geometric progression eigenvectors. The minimum squared distance to 1 is $`2-2\cos(\pi/10)>18/185`$ since $`\cos(\pi/10)=\sqrt{(5+\sqrt5)/8}<176/185`$. Equivalently the verifier checks the shifted quadratic form by rational elimination.

Average over row and column permutations. Write $`e_{AB},e_{AD},e_{BD}`$ for uniform-setting pair disagreements. Their sum is $2\delta$ because a nonconstant sign triple has precisely two disagreeing pairs. Hence

```math
  10(18/185)\le 4(8e_{AB}+e_{AD}+e_{BD})
   =4(7e_{AB}+2\delta)\le36\delta .
```

This proves (3) without a numerical optimization.

## 5. Collision weight for a raw prefix

Freeze exterior operations for now. Take $\sigma$ to be the initial state on $E$ and all inverse powers on its support. For a Hermitian operator $B$ on $E$ write

```math
       \widehat B=\sigma^{-1/4}B\sigma^{-1/4},\qquad
       f(B)=\mathrm{tr}(\widehat B^2).
```

Crucially $f(B+C)\ge f(B)+f(C)$ for positive $B,C$, by nonnegative trace of a product of positive operators. Thus splitting a positive state into classical branches can only decrease the sum of these weights. Also $f(\sigma)=1$.

Take a subnormalized pre-round state of everything on the inside and $E$, with marginal $B$ on $E$. Given the current settings $x,y$, let $B^{xy}_{ab}$ be the substates for intersection bits $a,b$, summing to $B$. They include their outcome weights but not the probability of the settings. Then

```math
        \mathbb E_{x,y}\sum_a f(B^{xy}_{aa})
                   \le (36/37) f(B).                       \tag{4}
```

To see this, put $P=\widehat B$. If $P\ne0$, apply the linear filter $P^{1/2}\sigma^{-1/4}$ on $E$ and normalize by trace $f(B)$. This defines a valid pre-input state, since the filter is independent of current settings. On this state the third party can use the effects $`P^{-1/2}\widehat B^{xy}_{aa}P^{-1/2}`$, completed arbitrarily to a POVM. They sum to at most the identity. The contribution for intersection $a,a$ with that matching effect is exactly $`f(B^{xy}_{aa})/f(B)`$ by cyclicity of trace and support inclusion. Apply (3). The zero case is immediate.

For $0\le z\le1$ retain Alice's bit and weight each mismatch by $z$ on the **state**. Convexity of the squared norm and superadditivity on positive summands give

```math
\begin{split}
 \mathbb E_{x,y}\sum_a f(B^{xy}_{aa}+z B^{xy}_{a,1-a})
 &\le (1-z)(36/37)f(B)+z f(B)\\
 &=((36+z)/37)f(B).                                        \tag{5}
\end{split}
```

This holds on mixtures of prior histories, with arbitrary private memory retained. In particular the histories with the same Alice prefix need not have the same Bob prefix.

For the following prefix estimate use an auxiliary controller for the external ports. It chooses each input according to an arbitrary fixed distribution depending only on the tree node. It ignores the public discussion other than flags, all hash seeds, and the keys. It performs no operation on $E$. Device replies may affect the node. In this experiment one may draw all settings and public coins in advance, keeping them private until their prescribed times. In the reference execution the flags depend only on distances. With this controller the distribution of the raw process, the tree and the exterior substates is independent of every $F_i$ and $H_i$. For later use, fix the settings lists $g$ and denote by $B_{j,a}(g)$ the substate on $E$ for the event of at least $j$ successes with concatenated Alice string $`a=X_1\cdots X_j`$. Sum over all branch data other than this prefix, including later outcomes. Then

```math
                \mathbb E_g\sum_a f(B_{j,a}(g))\le Q_j.     \tag{6}
```

Indeed, for fixed past settings iterate (5), splitting on Alice's bit, retaining the full inside state, and averaging over each next independent setting pair. A branch with $t$ mismatches in block $i$ is assigned multiplier $z_i^t$. The true accepted state at that block end is dominated in positive order by $`z_i^{-d_i}`$ times the weighted state, for every Alice prefix. This follows term by term on the classical histories. For $`z_i=d_i=0`$ just retain matching branches. Applying $f$ gives the factor $c_i$. From the true accepted state go on to the next block. All intervening internal operations including the auxiliary controller, with outcomes summed, preserve the $E$ marginal for each retained prefix because they are trace preserving on its complement. Node information needed later can be kept on the inside. Future settings are fresh. Induction starting from $f(\sigma)=1$ proves (6). No conditional normalization on a rare success event was made.

## 6. How the later ciphertext is included

Label a leaf by $\tau$ and its number of successes by $s=s(\tau)$. Ignore $s=0$ for the distance calculation since the systems then coincide on that branch. On a path fix the exterior commands to their indicated symbols, recording the indicated responses and flags. **Do not** weight by probabilities of choosing the commands yet. This gives positive subnormalized operators on $E$ for the raw internal histories $h$, written $B_{\tau,h}$ with settings fixed. Keep all raw measurement outcomes in $h$ and omit all hash computations and their results. These operators are obtained by applying the instrument along the path with the exterior frozen. Their support is in that of $\sigma$ because the branch is part of a trace-preserving experiment on the complement. They depend on no affine seeds. The reference flags are computable from $h$.

The exposed strings besides settings, public seeds and flags can be grouped, irrespective of their delivery times, as

```math
     Y=(C_1,Y_1,\ldots,Y_s),\qquad
     Y_i=(K_i,C_{i+1})=F_i(X_1\cdots X_i)\oplus (0^{\ell_i},T_{i+1}).
                                                               \tag{7}
```

At $i=N$ the second component is empty. If $`s<N`$, $C_{s+1}$ really is transmitted in the failed block. The offset $T_{i+1}$ can be arbitrarily correlated with the earlier prefix. For a fixed path it is independent of $F_i$ because the visible traffic is kept out of the devices except for the fixed commands. In the actual interaction $K_i$ is supplied before $C_{i+1}$. Grouping does not grant the tester advance information.

For fixed settings, matrices and affine seeds define $D_{\tau,y}$ to be the difference of the reference and ideal substates of $E$ for the exposed string $Y=y$ along this path. For $j\le s$ put

```math
       B_{\tau,j,a}=\sum_{h:X_1\cdots X_j=a}B_{\tau,h}.
```

We claim

```math
 \mathbb E_F\sum_y f(D_{\tau,y})
 \le\sum_{j=1}^s 2^{-(R_s-R_j)}(1-2^{-r_j})
                         \sum_a f(B_{\tau,j,a}).              \tag{8}
```

In hybrid $j$ keep $C_1$ and the first $j$ groups real and make the remaining groups independent uniform, with the same underlying histories. This interpolates the two laws. The difference from hybrid $j-1$ to $j$ depends only on seeds through $j$ and has zero conditional mean in $F_j$ at each $y$, by the uniform affine translation. The increments are orthogonal in expected squared Hilbert–Schmidt norm after the hat transform. The uniform suffix gives the factor $`2^{-(R_s-R_j)}`$ in its sum of squares.

To compute the remaining squared norm, group histories by their real exposed prefix through $j-1$, including $C_1$. For two histories in a group the coefficient of $`\mathrm{tr}(\widehat B_{\tau,h}\widehat B_{\tau,h'})`$ is the probability of equal $Y_j$ minus $2^{-r_j}$, averaged over $F_j$. For distinct Alice prefixes this is zero because a uniform binary matrix sends a fixed nonzero difference to a uniform string, even with fixed offsets. For equal prefixes it is at most $1-2^{-r_j}$. All trace products are nonnegative. We may thus sum that upper bound over all pairs with equal Alice prefixes, dropping the restriction to the same exposed prefix. This proves (8). In particular there is no need to posit that a pad already looks uniform **given** the message it will protect.

For any positive input probabilities $\pi$ of the auxiliary controller, let $w_\tau$ be the product of its command probabilities along the path. Sample a **deterministic policy** by preselecting one command independently at each input node according to $\pi$. For each fixed policy the sum of $B_{\tau,j,a}$ over compatible leaves with $s\ge j$ is precisely $B_{j,a}(g)$ for that policy. Superadditivity of $f$ and (6) bound the setting-averaged sum of their squared weights, summed also over $a$, by $Q_j$. Now average over policies. Each path is compatible with probability $w_\tau$, so

```math
     \mathbb E_g\sum_{\tau:s\ge j} w_\tau\sum_a f(B_{\tau,j,a})\le Q_j .
```

The weight here is first power because the policy was fixed before squaring. Multiply (8) by $`w_\tau 2^{b_s}`$ and sum over leaves. With expectation over all public coins including settings, we obtain

```math
 \mathbb E\sum_{\tau,y} w_\tau 2^{b_s} f(D_{\tau,y})
       \le \sum_{j=1}^N (1-2^{-r_j})2^{b_j}Q_j .             \tag{9}
```

## 7. Passing from fixed paths to adaptive quantum testers

Here the exterior can choose commands using **all** information already received. For each fixed public coin list and $\tau,y$ feed the exterior the indicated symbols and messages at the prescribed times. Its quantum instrument gives effects $`M^0_{\tau,y},M^1_{\tau,y}`$ on its initial space for the indicated commands together with each possible final bit. Write $T=M^0+M^1$ and $J=M^1-M^0$, with path indices suppressed. We have $0\le T\le I$, $-T\le J\le T$ and $J^2\le T$. For the last claim write $J=T^{1/2} U T^{1/2}$ with $U$ a Hermitian contraction on the support, so $UTU\le I$.

Path weights pair by trace with the inside substates, since with the classical path fixed the two sides' operations act on disjoint tensor factors and can be commuted. In particular even conditioning the initial device state by an exterior measurement is accounted for. The absolute probability difference for bit one is

```math
          \frac12\left|\mathbb E\sum_{\tau,y}
                           \mathrm{tr}(J_{\tau,y} D_{\tau,y})\right| .
```

This uses equal total probability one of the actual endpoint systems. In a basis diagonalizing $\sigma$, the arithmetic-geometric mean inequality on each pair of eigenvalues gives

```math
 \|\sigma^{1/4}J\sigma^{1/4}\|_2^2
          \le\mathrm{tr}(\sigma J^2)\le\mathrm{tr}(\sigma T),
```

where $`\|\cdot\|_2`$ is the Hilbert–Schmidt norm.

It remains to select the auxiliary probabilities. Start at first success, so all leaves now count. Let $l(v)$ be the number of descendant leaves of node $v$. At each command node choose child $c$ with auxiliary probability $l(c)/l(v)$. These probabilities are for the analysis only. For any fixed settings and public seeds, one has

```math
      \sum_{\tau,y}w_\tau^{-1}2^{-b_s}\mathrm{tr}(\sigma T_{\tau,y})
              \le L.                                        \tag{10}
```

Indeed, take a fixed full tape for $`C_1,Y_1,\ldots,Y_N`$, delivering fields only when due. On this tape, the exterior effect for having chosen a command prefix splits as a sum of child effects at each command node, by instrument normalization. At a reply or flag node each possible supplied answer preserves this prefix effect, since subsequent operations with their outcomes summed are trace preserving. Hence the sum of descendant terminal effects weighted by inverse **remaining** command probabilities is at most $l(v)$ times the prefix effect. This follows by induction from the leaves, using $l(c)/\pi(c)=l(v)$ at a command and $\sum_c l(c)=l(v)$ at a reply or flag. The initial effect is $I$. Average over a uniform full tape. The tape used at a leaf has length exactly $b_s$ and is a prefix in the grouping (7), giving (10). This argument allows commands between the two deliveries in a group.

Finally apply Cauchy–Schwarz to the trace pairing with the factors $`\sqrt{w_\tau 2^{b_s}}\,\widehat D_{\tau,y}`$ and $`(w_\tau 2^{b_s})^{-1/2}\sigma^{1/4}J_{\tau,y}\sigma^{1/4}`$, including the coin average. Equations (9) and (10) give the square-root term of (2). Adding reconciliation proves the theorem.

**Optional finite quantum ports.** A scheduled qubit crossing the boundary can be charged as two classical symbols. For the proof expand the identity channel using a fresh maximally entangled pair placed across the boundary initially, a Bell measurement at the sender, two classical bits, and a correction at the receiver. Explicitly, contracting $|\psi\rangle\otimes|\Phi\rangle$ with $\langle\Phi|(I\otimes X^a Z^b)^\dagger$ on the first two systems leaves $X^a Z^b|\psi\rangle/2$ on the third for real Pauli products, with $|\Phi\rangle=(|00\rangle+|11\rangle)/\sqrt2$. Linearity preserves references. Use the expansion on both sides of the comparison. The inside halves are sealed until their slots. This is an analysis of the channel, requiring no additional trusted quantum operation by the actual classical users. It does not grant unmetered quantum replenishment.

## 8. Parameters and interpretation

For $N=16$ take the common parameters

```math
   n=65536,\quad d=32,\quad z=1/28,\quad m=475 .
```

The integer comparisons in the verifier give

```math
 2^{394}<V\le 2^{395},\qquad
 c=28^{64}(1009/1036)^{65536}\le 2^{-2189}.
```

Use $\ell_1=967$, $`\ell_2=\cdots=\ell_{15}=1714`$, and $\ell_{16}=2189$. Then $b_j=2189j-272$ for every $j$, and the total issued length on full success is $16(2189-475)-272=27152$. For $L\le16\cdot 2^{128}$ the two terms of (2) are bounded by $2^{-76}$ and $2^{-69}$, respectively. Their sum is below $2^{-68}$. A second example has $N=1$, the same round and reconciliation parameters, 560 key bits and 1,024 bits of later interactive service. Its distance is at most $`2^{-80}+2^{-66}<2^{-65}`$.

In general, if $`Q_j\le 2^{-h_j}`$ and all $`b_j\le h_j-\Delta`$, the secrecy term is at most $`\frac12\sqrt{LN\,2^{-\Delta}}`$. In particular, with only the stopping time and $B$ extra scheduled bits one can use $`\Delta=B+2\log_2 N+2\log_2(1/(2\epsilon))`$ for secrecy error $\epsilon$, rounding up. This is a **single cumulative reserve** subject to all prefix constraints. It need not be paid anew from each block. For perfect rounds take $d=0$, $z=0$, and $m$ sufficient for the total reconciliation error. For fixed $N,B$ and target error one can then approach $\log_2(37/36)$ key bits per round as the common block length grows. This is a certified lower bound with deliberately elementary constants.

### Polynomial-time alternative for the 16-block example

An exhaustive ball search in the first example can be avoided at a cost of 118 extra bits per syndrome. We give details to separate a positive finite bound from the efficiency of its decoder. Only the reconciliation estimate changes. For any fixed-length syndrome construction with reference flags as above, Sections 4–7 use just formula (7) and independence of the unmasked syndrome computation from the affine seeds on a fixed path.

Index the 65,536 coordinates by the field $`\mathbb F_2[u]/(u^{16}+u^{12}+u^3+u+1)`$. The polynomial is irreducible by the following finite test. Divide the integer bit pattern $\mathtt{1100b}$ in hexadecimal, in binary polynomial arithmetic, by each integer pattern $2,\ldots,511$. None has zero remainder, and a reducible degree-16 polynomial would have a factor of degree 1 through 8. The verifier performs all 510 divisions.

For a bit string $x$ write $`S_a(x)=\sum_{\alpha:x_\alpha=1}\alpha^a`$, taking $\alpha^0=1$ also at zero. Send the parity $S_0$ and $`S_1,S_3,\ldots,S_{63}`$ as the first $1+32\cdot16=513$ bits of the syndrome. Append an independent random 80-bit linear fingerprint of $x$ chosen with fresh public coins. Apply the usual pad to the whole 593-bit message when $`i>1`$.

Bob subtracts his own power sums to get those of the mismatch set, and recovers the missing positive even moments by $`S_{2a}=S_a^2`$. There is at most one subset of size at most 32 with the observed moments $`S_0,\ldots,S_{63}`$. Otherwise the nonempty symmetric difference of size $k\le64$ would give a Vandermonde matrix on distinct points, using powers $0,\ldots,k-1$, with the all-ones vector in its kernel. The matrix is invertible since a polynomial of degree below $k$ with $k$ distinct roots is zero.

For each $t=1,\ldots,32$ solve

```math
     \sum_{l=0}^{t-1} S_{a+l}c_l=S_{a+t},\qquad 0\le a<t,
```

skipping singular systems. Test the roots in the field of $`v^t+\sum_{l<t}c_l v^l`$ for the required cardinality and all 64 moments. Test the empty set separately. For a true set of size $t$ the matrix is $VV^{\mathsf T}$ for the square Vandermonde matrix, hence invertible. The monic product over the true roots satisfies the system in characteristic two, so this search finds that set. All loops are polynomial in the block length and radius.

Correct according to the unique candidate if one exists and accept only if its fingerprint matches. Within the radius this is exact. Outside it the candidate, if any, differs from Alice's string and is chosen independently of the fingerprint matrix. Thus the reference comparison costs at most $2^{-80}$ per block. Use $\ell_1=731$, $`\ell_2=\cdots=\ell_{15}=1596`$, $\ell_{16}=2189$. Again $b_j=2189j-272$, giving the same privacy bound and 25,264 issued bits.

For either version the uniform matrices may be replaced independently by binary Toeplitz matrices with independent fair diagonals, keeping the affine translations for $F_i$. For a fixed nonzero difference $x$ and its first nonzero index $k$, row $i$ of the product contains the fair diagonal variable indexed by $i-k$ and only variables of smaller index besides it. Exposing these in order proves uniformity of the difference image, the only matrix property used. This reduces the matrix seed length for $r$ rows and $n$ columns to $n+r-1$ when both are positive.

### Operational consequences

* Earlier keys and later successful keys are compared **jointly**, including with every later public rejection. Merely keeping an encrypted transcript short would not justify ignoring a flag. Here it is included in the tree.
* New commands can carry information from the applications, public discussion or an outside source into the boxes. The proof accounts for these choices through (10). Counting just replies while admitting arbitrary feedback is outside the theorem.
* The extra ports give actual access to the surviving stateful devices. For instance, their subsequent row and column measurements can be requested and returned within the budget. They need not have any prescribed quality for adversarial initializations. The simulator neither resets them nor guarantees they remain useful. There is no promise of key secrecy after further unauthorized release of measurement records.
* A fixed schedule of independent fresh trusted settings is treated more favorably than general external commands. Arbitrarily many additional closed local operations with no visible output or effect on subsequent interfaces cost nothing by trace preservation. Conversely the leaf budget is a sufficient condition, not a necessary cost for every restricted channel.

## 9. A criterion for a given future access policy

There is a more precise characterization when the post-run process is specified. It can certify an interface even when its leaf count is huge. This section treats a **single handover** with an already equal classical key in $[M]$ on success. A fixed vector of keys can be treated as one key if first exposed together at this handover. Earlier applications of individual keys require an interactive comparison such as (2). To handle unequal copies first replace Bob's by Alice's at cost at most the unconditional mismatch probability, provided their internal records are left alone. As above, assume the exterior has no further access to the trusted key registers except through the specified key outputs.

Fix the initial preparation and all interactions up to handover and include exterior history and reference in $E$. Allow any finite tree of classical commands and replies after handover, including any further protocol messages observed through it. The public flag is given separately. For each successful root-to-leaf path $\tau$ and key $k$, let $A_{\tau,k}$ be the unnormalized state on $E$ using the indicated commands, retaining only the indicated replies, first success and key $k$. No exterior operations are applied in its definition. For each fixed command the sum over its possible replies returns the parent substate. The key is not an input to the continuation. Compare with the **replacement** resource that keeps this process and the flag, discards both exposed copies of the key and substitutes a fresh common uniform one at success. Define

```math
     D_{\tau,k}=A_{\tau,k}-\frac1M\sum_{a=1}^M A_{\tau,a}.
```

For $0\preceq T\preceq I$ define the following values separately for each $k$, working up the tree. For Hermitian $H$, $H_+$ keeps its positive eigenvalues and sets all others to zero.

* At leaf $\tau$ set $`f_{\tau,k}(T)=\mathrm{tr}[(\sqrt T D_{\tau,k}\sqrt T)_+]`$.
* At a reply node $v$ set $`f_{v,k}(T)=\sum_c f_{c,k}(T)`$, summing over children.
* At a command node $v$ set $`f_{v,k}(T)=\max_{\sum_c T_c=T,\ T_c\succeq0}\sum_c f_{c,k}(T_c)`$.

Then the exact distance to replacement is

```math
                      \chi=\sum_k f_{\rm root,k}(I).        \tag{11}
```

Thus $\chi\le\epsilon$ is necessary and sufficient for this replacement guarantee. Perfect independence holds precisely when every $D_{\tau,k}$ vanishes. For guarantees uniform in the first phase, use the supremum over allowed preparations and exterior prefixes, including their quantum workspaces. Abort has identical behavior in the two systems and costs nothing.

**Proof.** A prefix of the exterior instrument has an effect $T$ on its original space. As in Section 7, the children partition $T$ at a command and each inherit $T$ at a reply. A leaf's bit-one effect $B$ can range over $0\preceq B\preceq T$. Writing it as $\sqrt T C\sqrt T$ for an effect $C$ on the support, the maximum of $\mathrm{tr}(BD_{\tau,k})$ is the displayed positive-part trace by diagonalization. All such consistent trees of effects are attainable. Maintain the unnormalized state transformation with single operator $\sqrt T$ at the node, initially $I$. A partition is implemented by operators $`\sqrt{T_c}\,T^{-1/2}`$ on the support, whose adjoint products sum to the support projector. Complete arbitrarily on the unused complement. Their composition with $\sqrt T$ gives exactly $\sqrt{T_c}$ because $T_c$ is supported in $T$. A reply needs no operation. The final binary split is of the same form. This proves the recursion in both directions. The maxima exist by compactness of the finite effect tree. The exterior knows $k$, and complementation reverses the sign of the total probability difference, proving (11). If any leaf difference is nonzero, at that leaf some key has a positive eigenvalue since the differences sum to zero. Passing $I$ to its child on the path at each command gives $`\chi>0`$.

For an upper certificate no maximization is needed. Assign Hermitian matrices $G_{v,k}$ that dominate both zero and $D_{\tau,k}$ at leaves, dominate each child at commands and dominate the sum of the children at replies, in positive order. Induction gives $`f_{v,k}(T)\le\mathrm{tr}(TG_{v,k})`$. In particular a subtree without any dependence on residual data beyond already fixed history can be simulated as local processing of the exterior view at its entrance, at no additional cost.

Finally, suppose the ideal class allows the same untrusted residual process with independent replacement, and every ideal is unchanged by replacing its exposed key. Let $`d_*`$ be the infimum distance over that class. Then

```math
                         \chi/2\le d_*\le\chi .
```

Indeed replacement is a fixed converter, so it cannot increase distance by the wiring argument in Section 2. For any ideal $I'$ and real $R$, insert $I'$ between $R$ and its replacement and bound the second distance by $d(I',R)$. This argument also works for a uniform simulator when replacement itself is an admitted uniform simulation. Equation (11) is a process criterion. In the DI problem one cannot assume the matrices are known from observed scores, which is why (2) supplies a separate device-uniform sufficient bound.

## 10. Comparison and verification scope

The question is [OpenRSI PC-10671](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10671). [Portmann and Renner, Sections VI.D and IX.A, Fig. 34](https://arxiv.org/abs/2102.00021) distinguish a key-only resource from the stronger return of accessible independent devices. Equation (1) specifies a record-based obstruction. Equation (2) implements a restricted version of independent service in their resource sense. It does not implement their unrestricted figure.

[Barrett, Colbeck and Kent, discussion on p. 5 and Appendix C](https://arxiv.org/abs/1201.4407) suggest limiting the number of bilateral uses, stopping on abort and allowing a logarithmic loss for its date. They also consider combining several isolated pairs. The construction here proves a finite-use statement for one pair, including a mechanism for the other public messages, adaptive extra access and a joint simulator. It does not rely on separate pairs contributing independent entropy. [Ghoreishi et al., Section 3.15](https://arxiv.org/abs/2504.06350) survey the memory issue. Memorylessness and refresh are not hypotheses of (2).

[McKague and Sheridan, Sections 3.4–3.6](https://arxiv.org/abs/1209.4696) already propose insider-proof encryption for repeated use, discuss hiding aborts and derive a roughly double-message-length key cost in their construction. Here the application key and encrypted next syndrome are analyzed together by (7)–(9). The single charge per syndrome concerns this specific isolated, cumulative protocol. It is not a general-purpose encryption guarantee, nor a comparison of total practical key rates.

The magic square primitive and use of collision quantities have precedents in [Jain, Miller and Shi](https://doi.org/10.1109/TIT.2020.2986740). The tripartite game is studied in [Cervero-Martín and Tomamichel, Section 5.1](https://arxiv.org/abs/2312.04079), who report a substantially tighter numerical value. [Knill, Zhang and Fu](https://arxiv.org/abs/1806.04553) develop sequential quantum probability estimation. The point of Sections 4–5 here is a short self-contained analytic certificate adequate for the reuse result, without importing a numerical game bound, an entropy accumulation theorem or a single-use security assumption. No priority claim is made.

The comparison is to the supplied problem statement and the linked papers. The live index did not expose a separate proposal issue in its static page. The accompanying verifier checks finite identities and inequalities, the example budgets, a small exact instance of the interactive calculation and matching upper and lower certificates for a two-command example of (11). It includes negative controls. The universal quantum and composition statements are proved above by argument, not established by finite enumeration.

