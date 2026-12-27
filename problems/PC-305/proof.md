# PC-305 — Superactivation from the support of a channel

## Results and scope

All channels are finite dimensional, memoryless and unassisted. Write $E_{d,p}$ for erasure of a $d$-level input with probability $p$, $`E_d=E_{d,1/2}`$, and $N^c$ for a full complementary channel. Each product use allows joint encoding and decoding. Call a channel with $Q(N)=0$ **activatable by an antidegradable helper** if $`Q(N\otimes A)>0`$ for some finite antidegradable $A$.

The following results address [Physics Commons PC-305](https://openrsi.foundation/openrsi-physics/commons/p/PC-000305/).

1. **A fixed helper suffices.** A channel of zero quantum capacity is activatable by an antidegradable helper exactly when its complement fails to dominate it in the complete less-noisy order. Equivalently $`Q(N\otimes E_2)>0`$. In fact one copy of $N$ and finitely many independent qubit half-erasures suffice for positive coherent information. The order characterization builds on known symmetric-side-channel results. The fixed qubit reduction below gives a direct construction. There is no claim of a uniform bound on the reference dimension in the order test.
2. **A finite test for the support mechanism.** Two linear spans computed from one dilation decide exactly when a signal can enlarge the receiver's support while leaving the environment inside its background support, with arbitrary quantum reference. Even allowing arbitrary blocklengths and antidegradable helpers gives the same answer for this mechanism. A positive test implies activation for every fixed qubit erasure probability $`1/2\le p<1`$. This last assertion concerns regularized capacity.
3. **A sharp classification for two-qubit PPT Pauli channels.** All have $P=Q=0$. Among the 36,575 supports realizable by nonempty PPT Pauli distributions, 2,426 force entanglement breaking (EB), 14,592 force activation, and each of the remaining 19,557 admits both activatable and antidegradable (AD) choices of PPT weights. This is a trichotomy of supports. In particular, through Choi rank eight, every non-EB member activates, and rank nine is the first rank at which support can cease to decide. For **uniform** weights the classification is complete at all ranks. Exactly 2,592 of the 11,423 PPT channels activate with an AD helper. The others are AD. All affirmative cases in the uniform classification have

```math
   Q(N\otimes E_4\otimes E_7)\ \ge\ 1/38400
```

   by a single joint input (one use of each channel, with correlations across factors). They also activate with $E_{2,p}$ for every $`1/2\le p<1`$.

In the two completely classified families (rank at most eight, or uniform), this also settles the unrestricted-partner question **on the domain of part (1)**. Every PPT member that is neither EB nor AD has the indicated zero-capacity partner. The negative AD certificates concern AD helpers only. The general unrestricted-partner question remains open here. In particular no conclusion about arbitrary zero-capacity partners follows just from complete less-noisy domination. The proof does not assert positive coherent information for one use of the particular qubit-erasure pair in the Commons checker.

## 1. The order test and the fixed qubit helper

Use base-two entropies and rates. For a dilation $V:A\to B\otimes E$, denote by $\Delta_N(X;R)$ the difference

```math
 I(X;BR)-I(X;ER)
```

on any finite ensemble of states of $AR$, with $X$ the classical letter and $R$ retained in both comparisons. $R$ is a mathematical reference. The construction will send it through a noisy channel. Complete less-noisy domination by the complement means $\Delta_N\le0$ for every such test.

We use the usual quantum and private coding theorems ([Devetak](https://arxiv.org/abs/quant-ph/0304127)). Positive coherent information $I_c=S(B)-S(E)$ at a finite block gives positive $Q$, positive private information gives positive $P$, and zero optimized private information at all blocks gives $P=Q=0$. For a purified input with reference $Z$, $I_c=-S(Z|B)$, so receiver processing cannot increase it. An AD channel has a CPTP map from its environment to its output. It obeys complete domination by data processing. Erasure with $p\ge1/2$ is AD since the complementary erasure delivers the input with probability $p$, permitting further erasure to survival $1-p$.

**Necessity.** Complete domination tensorizes. Change one output at a time from receiver to environment, keeping all other outputs in the reference. Every change can only increase the information about $X$. This proves the claim also for arbitrary entangled block inputs to $N\otimes A'$ with AD helper $A'$, giving $P=Q=0$ if the order holds. For the relative-entropy convention for the order, the Holevo information is the average output relative entropy to the average state. Conversely for a pair $\rho,\sigma$ with nested supports the Holevo information of the binary ensemble of probabilities $t,1-t$, divided by $t$, tends to $`D(\rho\|\sigma)`$ as $t\downarrow0$. This follows by differentiating entropy on the support of $\sigma$, and applies after each channel. See also [Hirche, Rouzé and Stilck França](https://doi.org/10.22331/q-2022-11-28-862).

**Sufficiency.** If the order fails, fix a finite $R$ and put

```math
 f(\rho)=S((N\otimes\mathrm{id})(\rho))-S((N^c\otimes\mathrm{id})(\rho)).
```

The gap is $`f(\bar\rho)-\sum_x p_x f(\rho_x)`$. Continuous midpoint convexity implies convexity by dyadic approximation, so there are two equiprobable letters $`\rho_0,\rho_1`$ with gap $`g>0`$. For bit $x$ prepare

```math
 \omega_x=\tfrac12\sum_{k=0}^1 \rho_{x\oplus k}^{AR}\otimes |k\rangle\langle k|^K .
```

The $A$ marginal is independent of the bit. With $RK$ available the gap is $g$, since conditioning on $K$ only relabels the two letters. Send $RK$ through $E_{2\dim R}$. When the erasure helper delivers to Bob he gets the reference-assisted information and Eve's bare information is zero. The other flag reverses the roles. The private gap of this product is $g/2$.

For clarity, the [Smith–Yard conversion](https://arxiv.org/abs/0807.4935) for any product $C$ with an ensemble of gap $b$ goes as follows. Purify each letter separately on the input and a register $D$, using mutually orthogonal label subspaces of $D$, of total dimension the sum of the letter ranks. Use the mixture of those purifications and send $D$ through $E_{\dim D}$. For input purification obtained by adjoining the coherent label $X$, the erased branch has coherent information $-S(X|B_C)$ on the original classical ensemble because tracing out $D$ deletes cross terms. Purity gives $S(X|E_C)$ on the delivered branch by the same orthogonality. Their mean is $b/2$. The mixture has rank two for two positive-probability letters. Here two finite half-erasures and one use of $N$ therefore yield $I_c=g/4$.

### Replacing each finite half-erasure

Here is an explicit bound, included to control the change of helper. Encode $k$ logical qubits, padding the logical input space if necessary, into $n=2m+1\ge k$ physical qubits. There is an isometric code and a decoder on $n$ independent $E_2$'s that give **exact erasure** on the logical input, with erasure probability in

```math
 \left[\tfrac12,\ \tfrac12+\frac{C_k}{\sqrt{m+1}}\right],
 \qquad C_k=\sum_{j\ge0}\min(1,2^{k-2j}). \tag{1}
```

To see this, label the $n$-qubit Paulis modulo phase by the binary symplectic space of dimension $2n$, with commutation given by its form. Choose a uniformly random totally isotropic $(n-k)$-space $L$. The common $+1$ space of independent commuting Hermitian generators has dimension $2^k$ by expanding its projector and tracing. A fixed nonzero Pauli lies in $L^\perp$ with probability $(2^{n+k}-1)/(2^{2n}-1)\le 2^{k-n+1}$ by transitivity (extend a nonzero vector to a symplectic basis) and counting. For a fixed erased set of $e$ qubits, the probability that some nonidentity Pauli on it lies in $L^\perp$ is at most $2^{2e+k-n+1}$.

In the absence of such a Pauli the erased subsystem is exactly correctable. Every nonidentity Pauli on it anticommutes with some generator, so its compression to the code vanishes. Expanding in Paulis, the partial trace onto the erased set of the outer product of code basis vectors $i,j$ equals $\delta_{ij}I/2^e$. On expanding those vectors in a basis of the erased set, the survivor vectors indexed by $i$ and the erased basis index are thus mutually orthogonal of equal norm. An isometry on the survivors recovers $i$ coherently. This is the standard [stabilizer code](https://arxiv.org/abs/quant-ph/9705052) erasure argument.

Accept only these good patterns with $e\le m$, returning a common erasure flag otherwise. The probability of $e\le m$ is $1/2$. Each binomial atom is at most $1/\sqrt{m+1}$, since the central atom for $2m$ trials has this bound by induction using the ratio $(2m+1)/(2m+2)$, and one extra trial averages neighboring atoms. Set $e=m-j$ and average the union bound over patterns and codes to obtain (1) for at least one code. The flags are input independent, so the decoded channel identity holds also on entangled inputs.

For the two helpers above, replacing probabilities $1/2$ by those in (1) changes the branch distribution in total variation by at most $`(C_{k_1}+C_{k_2})/\sqrt{m+1}`$. The conditional entropies on each branch lie between $-1$ and $1$ by the rank-two purification. Thus the decoded coherent information loses at most twice that variation. Choose $m$ finite and large enough to preserve positivity. The undecoded coherent information is at least as large. Padding unused $N$ inputs with pure states gives a finite block of $N\otimes E_2$. This proves the fixed-helper assertion.

The order criterion itself also follows from the [symmetric side channel formula](https://arxiv.org/abs/quant-ph/0607039) and [Iyer, Ghosal, Ahmed, Meiburg and Smith, Section 3.1, especially Lemmas 3.1–3.2](https://arxiv.org/abs/2612.21041). Our direct argument uses a random relabeling, two erasures, and (1). [Xiong et al., Theorem 2](https://arxiv.org/abs/2611.09594) give a related qubit-to-larger-erasure construction for a particular convolution activation. The qubit statement here allows many independent uses of the same helper, consistent with the dimension issues for a single symmetric side channel.

## 2. Which channels admit a support asymmetry?

Fix bases and a dilation $`V=\sum_i K_i\otimes |i\rangle_E`$. Let $`L_b=(\langle b|_B\otimes I)V`$ be Kraus operators of $N^c$. Define

```math
 \begin{split}
 {\cal S}&=\mathrm{span}\{K_i\}\ \subseteq\mathrm{Hom}(A,B),\\
 {\cal W}&=\{D:E\to B\ \text{linear}\mid D L_b\in{\cal S}\ \text{for every }b\},\\
 {\cal T}&=\mathrm{span}\{D L_b\mid D\in{\cal W},\ b\}.
 \end{split} \tag{2}
```

These are ordinary complex linear equations and spans. No positivity constraint is imposed on $D$.

**Support theorem.** The strict inclusion ${\cal T}\subsetneq{\cal S}$ is equivalent to the existence of states $`\rho_0,\rho_1`$ of $AR$ such that, writing $`\beta_i=(N\otimes\mathrm{id}_R)\rho_i`$, $`\eta_i=(N^c\otimes\mathrm{id}_R)\rho_i`$,

```math
 \mathrm{supp}\,\eta_1\subseteq\mathrm{supp}\,\eta_0,\qquad
 \mathrm{supp}\,\beta_1\not\subseteq\mathrm{supp}\,\beta_0. \tag{3}
```

One may take $R\simeq B$, a pure signal, and a background of rank $\dim A\dim B-\dim{\cal S}$. If the inclusion in (2) is equality, (3) remains impossible even for any number of copies tensored with any AD helper, with arbitrary extra reference. This characterizes the support mechanism in the outlook of [Zhu and Wang, September](https://arxiv.org/abs/2609.10520), allowing arbitrary finite reference size.

**Proof.** If ${\cal T}={\cal S}$, take a basis $D_\ell$ of ${\cal W}$. The CP map $`\Phi(Z)=\sum_\ell D_\ell ZD_\ell^\dagger`$ makes $\Phi N^c$ have exactly the Kraus span of $N$. Equal Kraus spans imply equal output supports even with a reference, since the support on input $\rho$ is the span of the images of $`\mathrm{supp}\,\rho`$ under the ampliated Kraus operators. CP maps preserve support inclusion (in finite dimensions inclusion of supports is equivalent to domination up to a positive scalar). This rules out (3). Trace preservation of $\Phi$ is unnecessary. Tensor these maps together and with a physical antidegrading map for the helper to get the block assertion.

Conversely, identify $A\otimes R$, $R\simeq B$, with the dual of the matrix space in (2) by the nondegenerate bilinear pairing

```math
 [M,Y]=\langle\Omega|(M\otimes I)|Y\rangle
       =\sum_{r,a} M_{ra}Y_{ar},\qquad
 |\Omega\rangle=\sum_r|r\rangle_B|r\rangle_R .
```

Use the normalized projector on the annihilator of ${\cal S}$ as background. This space is nonzero because if ${\cal S}$ were the whole matrix space then ${\cal W}$ would contain every $D$, including $D=|r\rangle\langle i|$. The rows of the $K_i$ together span the full input dual by trace preservation, hence ${\cal T}={\cal S}$ in that case. Choose a unit vector $Y$ annihilating ${\cal T}$ but not ${\cal S}$. Bob's projector onto the normalized $\Omega$ has zero background probability and strictly positive signal probability. Every environment-reference bra $\langle w|$ defines $D_{ri}=\langle w|i,r\rangle$. Its pairing with $(L_b\otimes I)|Y'\rangle$ is $[DL_b,Y']$. Thus $\langle w|$ vanishes on the background environment support precisely for $D\in{\cal W}$, and then it also vanishes on the signal. This proves (3).

**Dependence only on the Choi range.** Vectorizing the Kraus operators identifies ${\cal S}$ with the Choi range, since the Choi operator is a positive sum of their outer products. Use a minimal Kraus list, hence a basis of ${\cal S}$. A change of basis $`K'_i=\sum_j U_{ij}K_j`$ with $U$ invertible has $`L'_b=U L_b`$, so replacing $D$ by $DU^{-1}$ leaves ${\cal T}$ unchanged. This compares even different channels with the same range. More generally $`K_i'=Y K_i X`$ with invertible $X,Y$ gives $`L'_b=\sum_c Y_{bc}L_c X`$. Substituting $D'=YD$ and using invertibility in both directions gives ${\cal S}'=Y{\cal S}X$ and ${\cal T}'=Y{\cal T}X$.

**From support to positive private information.** Embed $R$ into $l\ge1$ qubits and send them through independent $E_{2,p}$. Each environment erasure pattern retains a subsystem of $R$, so (3) implies support inclusion on the whole environment after the flagged mixture. Bob can use the all-survive pattern and a kernel projector to obtain an event of probability zero on the background and $`q>0`$ on the signal whenever $`p<1`$. This proves a support asymmetry even without an external reference on the product.

Use equiprobable letters $`\rho_0,(1-t)\rho_0+t\rho_1`$, $`0<t<1`$. A click identifies the letter, giving at least $tq/2$ bits. For Eve let $\sigma,\tau$ denote the background and signal outputs and take $\tau\le c\sigma$. Then

```math
 \chi_E\ \le\ \tfrac12 D((1-t)\sigma+t\tau\|\sigma)
 \ \le\ \frac{t^2(c-1)}{2\ln 2}. \tag{4}
```

The first inequality uses the average relative entropy to any fixed state, which exceeds the Holevo quantity by the relative entropy of the average to that state. For the second, $`D(\gamma\|\sigma)\le(\mathrm{Tr}\,\gamma^2\sigma^{-1}-1)/\ln2`$ on the support. In eigenbases of $\gamma,\sigma$ this follows by applying $\ln u\le u-1$ to the eigenvalue ratios weighted by the first eigenvalue and the squared basis overlap. Expand the square and use $`\mathrm{Tr}\,\tau\sigma^{-1}\tau\le c`$, obtained by squaring $0\le\sigma^{-1/2}\tau\sigma^{-1/2}\le cI$. Thus some $`t>0`$ gives positive private information.

### Why the same lossy qubit helper suffices for quantum capacity

We give the argument since the erasure probability can be arbitrarily close to one. It adapts the single-excitation construction and private-code conversion of [Zhu and Wang, July, v3, Supplement S6](https://arxiv.org/abs/2607.24693v3). For **any** channel $C$ with $`P(C)>0`$ and fixed $`p<1`$, set $s=1-p$. Map a $d$-level register into the one-excitation space of $d$ qubits. At the output of the $d$ erasure channels replace each erasure by the ground state. The resulting channel is

```math
 s\,[s\,\mathrm{id}+(1-s)\mathcal D]\ \oplus\ (1-s)\,\mathrm{Tr}(\cdot)|\mathrm{vac}\rangle\langle\mathrm{vac}|,
```

where $\mathcal D$ dephases the excitation index. Each population survives with probability $s$ and an off-diagonal matrix unit requires both positions to survive, giving $s^2$.

Take a positive-rate private code on $C^{\otimes n}$, with uniform message $X$ of size $M$, vanishing error and sublinear Holevo leakage, as given by the private coding theorem. Thus $a=S(X|E^n)=\log_2 M-o(n)$ and $b=S(X|B^n)=o(n)$ by Fano's inequality. Use the same orthogonal purifications as in Section 1 with $d$ equal to the sum of the codeword ranks, choosing the excitation basis to record the label and purification index. The vacuum branch has coherent information $-b$. In the other branch the identity part gives $a$ and the dephased part gives zero, because the reference becomes a classical label already recorded at Bob. Entropy concavity on Bob and the entropy-of-mixing upper bound on reference plus Bob give

```math
 I_c\ge s^2 a-s h_2(s)-(1-s)b>0
```

for sufficiently large finite $n$, where $h_2$ is binary entropy. Receiver processing can only lower $I_c$. Apply this with $C=N\otimes E_{2,p}^{\otimes l}$ from (4). Pad the unused factors to equal numbers of uses of the pair. This proves $`Q(N\otimes E_{2,p})>0`$. In particular this yields regularized positivity for the channel of [Zhu and Wang, Eq. (2.2) and Theorem 1](https://arxiv.org/abs/2609.10520) paired with the very same qubit erasure for every $`1/2\le p<1`$, since that paper proves positive private capacity for the pair. No one-use claim for that pair is needed.

## 3. Two-qubit Pauli channels

Index $I,X,Y,Z$ by $0,1,2,3$. Tensor products have labels $`i=4r+c\in G=\{0,\ldots,15\}`$. Addition in $G$ is bitwise XOR, written $+$. Write $P_i$ for the Hermitian Pauli and $H_{ij}=\pm1$ for its commutation sign with $P_j$. Then $`H_{i,j+k}=H_{ij}H_{ik}`$ and $H^2=16I$. Let

```math
 N_w(\rho)=\sum_{j\in S} w_j P_j\rho P_j,\qquad
 S=\{j:w_j>0\},\quad \sum_jw_j=1.
```

Its normalized Choi state is diagonal in the Bell basis, with eigenvalues $w_j$. In particular $|S|$ is the Choi rank.

### A short activation certificate

Find $y\in S$, $x,z\in G$ with $H_{xz}=-1$, and $`u,v\in\{1,-1\}`$ satisfying

```math
 \begin{gathered}
 y+x,\ y+z,\ y+x+z\notin S,\\
 H_{jy}=uH_{j,y+x}+vH_{j,y+z}-uvH_{j,y+x+z}
 \quad(j\in S).
 \end{gathered} \tag{5}
```

Equivalently, the four labels through $y$ have only $y$ occupied and no $j\in S$ has both $H_{jx}=-u$ and $H_{jz}=-v$. For example $`S=\{0,1,2,4,9,14\}`$ works with $(y,x,z,u,v)=(0,3,5,-1,1)$.

**Claim.** For any weights satisfying (5), $N_w$ has (3), and a single joint use gives

```math
 I_c(N_w\otimes E_4\otimes E_7,\rho)\ge w_y^2/384 \tag{6}
```

for an explicit rank-two input. The construction needs no PPT assumption to give the lower bound.

Let $`|F_i\rangle=(P_i\otimes I)|\Phi\rangle`$ on $AR$ with $\Phi$ normalized maximally entangled of dimension four. Use the equal mixture of $`F_{y+x},F_{y+z},F_{y+x+z}`$ as background and $F_y$ as signal, identifying kets with their projectors here. On $BR$, outcome $F_0$ has probabilities $0,w_y$. To compute the environment, dilate with Kraus labels $j$. With $R$ available, apply the unitary controlled by $j$ that acts by $\overline{P_j}$ on $R$. Since $`P_j\otimes\overline{P_j}`$ fixes $\Phi$, the joint pure vector for letter $i$ factors into $F_i$ and

```math
 |b_i\rangle=\sum_j\sqrt{w_j}\,H_{ji}|j\rangle .
```

Hence the transformed environment-reference marginal is $`|b_i\rangle\langle b_i|\otimes I/4`$. Equation (5) expresses $b_y$ as a signed sum of the three background vectors. Cauchy–Schwarz gives $`\eta_1\le9\eta_0`$, proving (3).

For the diluted equiprobable letters of (4), send $R$ through $E_4$. The bare input marginals are the same for every Bell state. Thus Eve gets information only in her probability- $1/2$ reference branch. Bob gets at least $tw_y/4$ bits and Eve gets at most $2t^2/\ln 2\le3t^2$, using $\ln 2\ge2/3$ by the midpoint integral bound. Take $t=w_y/24$, giving gap at least $w_y^2/192$. The letters have ranks three and four. The orthogonal purifications of Section 1, taken in these displayed Bell bases with disjoint purification labels, and the extra $E_7$ give (6). The helper $`E_4\otimes E_7`$ is itself AD.

**Quantitative fixed-helper consequence.** All activating uniform cases below have $|S|\le10$, giving $I_c\ge1/38400$. In (1) take $k=2,3$, $m=2^{40}$, so $`C_2=7/3,\ C_3=8/3`$. The loss is at most $10/2^{20}$. This gives $`I_c>1/100000`$ in $2(2^{41}+1)$ uses of $`N_w\otimes E_2`$, including padding. This large existence bound is derived from the code average. The verifier does not enumerate codes of this size.

### PPT weights and zero private capacity

Let $C_i$ be the cross of the cell $i$ in the $4\times4$ grid, consisting of the other cells in its row and the other cells in its column. PPT is equivalent to

```math
 2\sum_{j\in C_i}w_j\le1\qquad(i\in G). \tag{7}
```

Indeed, partial transpose of the single-qubit maximally entangled projector gives half the swap, whose sole negative Bell direction is the singlet. A Pauli label translates that direction. On two pairs the sign is negative when exactly one factor is in its translated singlet. Relabeling eigenvectors by the fixed singlet shift in both factors gives eigenvalues $`(1-2\sum_{j\in C_i} w_j)/4`$. For the lattice-state setting see [Benatti and Karbalaii](https://arxiv.org/abs/1301.3442).

The vertices of (7) on the probability simplex are 60 uniform quartets and 192 uniform sextets. This is [Müller-Hermes, Theorem 6.1](https://arxiv.org/abs/2006.14543), also [published here](https://doi.org/10.1063/5.0049533). Section 4 independently verifies this ingredient. Each quartet translates to a commuting subgroup of order four. Uniform conjugation by it dephases in its simultaneous basis, since the two independent generators have one-dimensional joint eigenspaces by the projector trace. A translation only adds an output unitary. Thus each quartet channel is EB.

For every vertex $U$, the verifier checks the integer identity

```math
 \sum_{i\in U:\,a+i\in U}H_{i,a+i}=\sum_{i\in U}H_{ai}\quad(a\in G). \tag{8}
```

This gives a **transpose** simulation. As in [Uthirakalyani G, Halder and Elkouss, Section 2](https://arxiv.org/abs/2609.20133), map the environment basis $|i\rangle$ isometrically to $(I\otimes P_i)|\Phi\rangle$, then discard the second system. This sends $|i\rangle\langle j|$ to $`(P_jP_i)^T/4`$. On input $P_a$ the complementary matrix entry is $`\mathrm{Tr}(P_jP_iP_a)/|U|`$. Only $j=a+i$ contributes, with $`P_jP_i=\alpha P_a`$ and $\alpha^2=H_{ij}$. Thus (8) gives exactly $`N_w(P_a)^T`$. The Pauli matrices span the entire input space.

For a convex mixture of these vertices, use a dilation with the vertex label in orthogonal environment summands and amplitudes equal to square roots of mixing probabilities. Measure that label, perform the corresponding simulation and forget the label. This simulates the transpose of the mixture. At every blocklength, tensoring the simulation gives the **global** transpose of the receiver state, preserving Holevo information for every ensemble. Data processing gives $P=Q=0$ for all weights in (7). We do not infer convexity of zero private capacity in general.

### An AD certificate beyond the quartet covers

Most negative cases below use EB decompositions. The following additional construction covers the remaining uniform cases and supplies AD choices of weights on other supports.

On $A'BB'$ let $`|p_i\rangle=(I\otimes P_i)|\Phi\rangle`$ on $A'B$, and form vectors

```math
 |\Psi_f(\xi)\rangle=\sum_i f_i |p_i\rangle_{A'B}\otimes P_i|\xi\rangle_{B'} .
```

Swapping $B,B'$ changes $f$ to $Hf/4$. Indeed the contraction with $\langle p_j|$ after swapping the $i$-term gives $`P_iP_j^\dagger P_i|\xi\rangle/4=H_{ij}P_j|\xi\rangle/4`$. For $Hf=\pm4f$, average the projectors over an orthonormal basis of $\xi$, dividing by $`\sum_i |f_i|^2`$ to normalize. This density matrix is swap invariant, and tracing $B'$ removes all cross terms by Pauli orthogonality. Both marginals with $A'$ are the Choi state with weights proportional to $|f_i|^2$. Such an extension proves AD. Purify the extension and use uniqueness of purification to obtain an isometry on the minimal environment of the original Choi purification. Its second output marginal gives an antidegrading map by the Choi correspondence. Convex mixtures of extensions work by linearity.

Use the following support and vector, with zero entries off the support,

```math
 \begin{split}
 J&=(0,1,2,3,4,5,6,8,9,10,15),\\
 f|_J&=(-1,1,1,2,-1,1,1,-1,1,1,-1).
 \end{split}
```

Directly $Hf=-4f$, and, writing $\mathbf1_U$ for an indicator vector,

```math
 8\mathbf1_J=2|f|^2+3\sum_{U\in{\cal L}}\mathbf1_U. \tag{9}
```

Here ${\cal L}$ consists of the five verified quartets

```math
 \{1,2,5,6\},\quad \{0,2,8,10\},\quad \{0,6,9,15\},\quad
 \{4,5,8,9\},\quad \{1,4,10,15\}.
```

Normalizing (9) gives a convex combination of AD channels, hence the uniform channel on $J$ is AD. Row and column permutations and exchange of factors give 96 supports from $J$. Each permutation of the four single-qubit labels is a translation followed by a permutation of the three axes, realized up to signs by Pauli multiplication and a Clifford basis change. Thus these operations preserve EB, AD and activation. Only the AD conclusion is required for (9).

## 4. Exact classification and finite verification

For any nonempty PPT-feasible support $S$, there are three mutually exclusive possibilities.

* **All activate.** Condition (5) holds. Every choice of weights positive exactly on $S$ and satisfying (7) activates. Every such channel is neither AD nor EB, since EB implies AD and two AD channels have AD product.
* **EB only.** $S$ contains no vertex sextet. Every PPT choice on $S$ is EB by the vertex decomposition and nonnegativity. EB channels cannot increase the quantum capacity of any partner. Indeed, for a purified block input, condition on the measure-and-prepare outcome and give it to the receiver, which can only increase coherent information. The prepared systems can then be dropped. Refine the measurement to rank one so the conditional input on reference and partner input is pure. The resulting average coherent information is bounded by the partner's optimized block coherent information. Ignoring the EB channel gives the converse bound.
* **Both.** $S$ contains a vertex sextet and fails (5). The enumeration below proves it is a union of supports of quartets and copies of $J$ from (9), so a strictly positive mixture of these corresponding uniform channels has support $S$ and is AD. An activating choice on exactly the same support is given below.

**Robust positive witnesses.** Let $`N_*`$ denote any uniform vertex sextet, $M$ any channel with the same input and output spaces, and $`N_\delta=(1-\delta)N_*+\delta M`$. Use the binary private ensemble for $`N_*\otimes E_4`$ from (6). Its gap for $`N_\delta\otimes E_4`$ is at least

```math
 (1-\delta)/(192\cdot36)-\delta-2h_2(\delta). \tag{10}
```

In fact Bob's information with a classical branch flag is the weighted average of the two branch Holevo quantities. Dropping this letter-independent flag costs at most $h_2(\delta)$ by the chain rule and nonnegativity of the conditional entropy of a classical variable. Eve has a **coherent** branch label. Dephasing it gives the corresponding flagged ensemble. For each letter and the average state, this dephasing increases entropy by between zero and $h_2(\delta)$. The lower bound follows by random unitary pinching. For the upper bound, coherently copy the branch to a new register of entropy $h_2(\delta)$ and apply the Araki–Lieb inequality before discarding that register. Thus Eve's original Holevo information exceeds the flagged value by at most $h_2(\delta)$. The other branch gap is at worst $-1$, proving (10).

Take $\delta=2^{-20}$, so $h_2(\delta)\le22\delta$ by $-(1-\delta)\ln(1-\delta)\le\delta$ and $\ln2\ge2/3$. The gap exceeds $1/10000$, giving $`I_c>1/20000`$ with $`E_4\otimes E_7`$. In the third case use for $M$ the AD example just constructed. This also supplies a full-rank PPT example using completely depolarizing $M$. The identity (5) cannot itself hold at full rank. More generally (2) has ${\cal T}={\cal S}$ at full Choi rank, so even the complete support mechanism is strictly weaker than activation.

For a concrete rank-nine pair use the equal mixture of the three uniform quartets

```math
 \{0,1,4,5\},\quad \{0,2,4,6\},\quad \{0,3,8,11\}
```

as $M$, and the uniform sextet $`\{0,1,4,6,8,11\}`$ as $`N_*`$. The EB channel $M$ and the activating $N_\delta$ have identical support $`\{0,1,2,3,4,5,6,8,11\}`$. This proves sharpness of the rank cutoff. In fact the EB case rules out even unrestricted zero-capacity partners for this negative example.

### Reproducible enumeration

The finite statements below are computer-assisted. Run `python3 -IBS verify_all.py` in the directory containing this proof. The program uses standard-library integers and rational arithmetic, explicit checks, and two deliberately invalid certificates. No optimizer output, external data files, numerical eigenspectrum or entropy approximation is assumed. The retained standard output is in `verification_output.txt`. The analytic coding arguments above explain exactly what the finite calculations certify.

1. **Vertices.** Homogenize (7) by replacing 1 with $`\sum_j w_j`$. Start with the orthant rays. Add the 16 inequalities one at a time. For a new linear functional $l\ge0$, retain nonnegative rays, and for each adjacent pair $a,b$ with $`l(a)>0>l(b)`$ add $l(a)b-l(b)a$, reduced by its integer gcd. Track the bit set of tight inequalities. Adjacency means no third old ray satisfies all common tight inequalities. Indeed those inequalities define the smallest face containing the pair, since at their sum all other inequalities are strict. A pointed cone's two-dimensional face has exactly two extreme rays. The cone stays full dimensional by the strictly feasible all-ones vector, so at least 14 common tight inequalities are necessary. Completeness also follows by taking the compact section $\sum w_j=1$. A new vertex in the cutting hyperplane lies on an old edge or is an old vertex, since the relative interior of a higher-dimensional face retains at least a line segment through the point. This proves the update rule including degenerate cuts. The program checks the final binary primitive rays, their counts, (7), (8), and commutation of the translated quartets.
2. **All weights on each support.** The possible supports are precisely nonempty unions of vertex supports. A convex combination cannot cancel any occupied label. Conversely any union is realized by a positive mixture. The program generates these unions and separately the unions from quartets and the 96 AD supports in (9). It generates the masks satisfying (5) by iterating over all $x,z,u,v$, excluding the forbidden sign pair, and for each retained $y$ deleting $y+x,y+z,y+x+z$ and enumerating all subsets retaining $y$. The sign identity is checked again on every affirmative feasible mask. It verifies that the feasible masks are the disjoint union of the affirmative masks within them and the supports admitting the indicated AD covers. Every sextet is affirmative. This proves exhaustiveness of the three cases and the activation/AD alternative for each support with both choices. In particular (5) is necessary as well as sufficient for **all PPT weights** on a feasible support to activate with AD helpers.
3. **Uniform weights.** Directly test (7) on all $2^{16}-1$ nonempty masks. For the nonaffirmative uniform PPT masks outside the orbit in (9), reduce by row/column permutations and factor exchange. On each of the 46 representatives, find nonnegative rational coefficients $a_U$ on contained vertex quartets with $`\sum_U a_U\mathbf1_U=\mathbf1_S`$. A phase-I simplex calculation searches for the coefficients. The proof relies only on the subsequent exact checks of their signs and all 16 equalities. After normalization, these are EB decompositions for 8,735 masks. The 96 exceptional masks are AD by (9). No claim about their separability is needed.
4. **Bounds.** Exact inequalities check the quadratic rate, perturbation size, geometric sums and explicit block margin. The verifier checks the binomial induction polynomial and rejects a sign error in (5) and an incorrect amplitude in (9). The entropy inequalities and coding theorems are analytic ingredients.

Each count refers to labeled supports. The first three columns count possible supports allowing arbitrary PPT weights. The last two independently restrict to the uniform distributions on their supports.

| Choi rank | EB only | All activate | Both | Uniform PPT | Uniform activate |
|---:|---:|---:|---:|---:|---:|
| 4 | 60 | 0 | 0 | 60 | 0 |
| 5 | 0 | 0 | 0 | 0 | 0 |
| 6 | 120 | 192 | 0 | 312 | 192 |
| 7 | 960 | 1,920 | 0 | 0 | 0 |
| 8 | 1,110 | 7,200 | 0 | 2,550 | 1,440 |
| 9 | 160 | 4,320 | 5,760 | 160 | 0 |
| 10 | 16 | 960 | 6,912 | 4,768 | 960 |
| 11 | 0 | 0 | 4,368 | 1,056 | 0 |
| 12 | 0 | 0 | 1,820 | 1,820 | 0 |
| 13 | 0 | 0 | 560 | 560 | 0 |
| 14 | 0 | 0 | 120 | 120 | 0 |
| 15 | 0 | 0 | 16 | 16 | 0 |
| 16 | 0 | 0 | 1 | 1 | 0 |
| **Total** | **2,426** | **14,592** | **19,557** | **11,423** | **2,592** |

There are no feasible ranks below four. The “Both” classification is existential in each direction. Deciding a particular nonuniform distribution on such a support can require more than the support and rank.

### Consequence for channels beyond Pauli mixtures

For every one of the 36,575 supports $S$, consider **any** channel with Kraus span

```math
 Y\,\mathrm{span}\{P_j:j\in S\}\,X
```

for invertible $X,Y$. Then (3) holds exactly for the 14,592 supports in the “All activate” column. In one direction there is a Pauli representative with (5). In the other there is an AD representative, for which a CPTP antidegrading map rules out (3). Section 2 transfers either conclusion to the whole displayed class. In particular the activating rank-nine perturbation above lacks the support asymmetry even at arbitrary blocklength with AD assistance.

Every zero- $Q$ channel with one of the affirmative spans therefore activates with $E_{2,p}$ for every $`1/2\le p<1`$. To construct PPT examples start with $N_w$ in that column, choose any invertible $Y$ and take $`X=[N_w^\dagger(Y^\dagger Y)]^{-1/2}`$, where the dagger denotes the channel adjoint for the trace pairing. The argument of the inverse square root is positive definite by unitality of the adjoint. The transformed Kraus operators $`Y\sqrt{w_j}P_j X`$ are trace preserving in sum, and the Choi transformation is local congruence by $X^T\otimes Y$, preserving PPT. The usual PPT obstruction gives $Q=0$. Indeed all reference-output states remain PPT after block coding and local decoding, so their overlap with a maximally entangled state of dimension $d$ is at most $1/d$ by taking the partial transpose of that projector. No assertion of zero private capacity for general filtered channels is required.

For example take the uniform channel on $`\{0,1,2,4,9,14\}`$ and $Y=\mathrm{diag}(2,1,1,1)$. The six Pauli operators permute the computational basis by XOR with $0,1,1,2,3,1$ respectively, up to phases. Thus $X^{-2}=\mathrm{diag}(3,5,3,3)/2$. The first diagonal entry of the image of $I$ under the filtered channel is $32/15$, also verified exactly. It is nonunital, so it lies outside the Pauli mixtures.

## 5. Relation to the problem and earlier results

[Smith and Yard](https://arxiv.org/abs/0807.4935) proved the private-to-quantum conversion used here. The [QIQCOP account](https://qiqc-op.com/problem/op_c45752aeb9a106bc/) already spells out how to apply it after a private activation. The zero-private-capacity examples of [Zhu and Wang](https://arxiv.org/abs/2609.10520) and [Uthirakalyani G, Halder and Elkouss](https://arxiv.org/abs/2609.20133) and the [July qutrit result](https://arxiv.org/abs/2607.24693v3) are prior results. So are the dilution method and its application to Pauli and ladder families in [Hirche, Sections 4–5](https://arxiv.org/abs/2610.03706). The six-error Pauli example is already a vertex up to label changes. Neither that example nor the 252-ray geometry is claimed as new.

The advances proposed here are the fixed-qubit reduction with an explicit coding bound, the finite equivalence (2)–(3) for arbitrary channels and block-stable exclusion of that mechanism, and the signed Bell-state construction combined with exhaustive positive and negative certificates. In particular the 1,440 rank-eight and 960 rank-ten affirmative uniform cases have distinct Choi ranks from the prior six-error example. Their entire private capacities vanish before activation. The support trichotomy also covers arbitrary weights, including channels where a binary decision based only on the support is provably impossible.

The [Commons page](https://openrsi.foundation/openrsi-physics/commons/p/PC-000305/) suggests small joint-block numerical searches. The result here gives rigorous many-use statements and a separate one-use family with a larger helper. [Parentin et al.](https://arxiv.org/abs/2604.27042) study finite-block transmission fidelity for the original PPT/erasure setting. The block bound here concerns coherent information and eventual positive rate. It gives no small-block fidelity guarantee. The general question of an arbitrary zero-capacity partner for PPT, non-AD channels that pass complete less-noisy domination remains outside the result.
