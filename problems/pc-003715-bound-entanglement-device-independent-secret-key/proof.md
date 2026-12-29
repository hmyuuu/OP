# Device-independent key from PPT states with a linear cost for sparse disclosure

**PC-3715 · Quantitative improvement of the operational counterexample**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and priority

The answer to the card's universal zero-rate question is **no**. An operational counterexample already appears in [V], version 1 of 28 December 2026. This paper gives a stronger quantitative result. On the **same state and measurements** as [V, Theorem 1 and (16)] we raise the explicit sequential lower bound from $6\cdot10^{-85}$ to $10^{-49}$ bits per supplied pair. A second choice gives $10^{-46}$. The improvement concerns certified achievable rates. Neither number is an estimate of capacity.

We use the two-qutrit family, private choice of a click question, local random flags, noisy bit and deferred sampling of [V, §§3–4 and 7]. Its family comes from [M]. The two-exponent backward induction and the analytic strip used to compare auxiliary and physical histories are from [V, §8]. The changes here are as follows.

* A vector identity for the **joint** rare click controls a quadratic matrix functional of the external quantum register. It replaces discrimination at five thresholds.
* We keep the classical coins outside the auxiliary perturbations. The square root of the quadratic functional can then be estimated in the distance between matrix factors, before taking a trace norm. With slack on the loss coefficients, the remaining error is **quadratic** in this distance.
* A bounded supporting operator for the collision functional makes this estimate compatible with summing over unrevealed histories. The resulting cost per selected position is $\pi K\ln d$ in the asymptotic rate formula, linear in the sampling probability $\pi$ for fixed parameters. The sufficient penalty in [V, Lemma 6, (20)] contains a term proportional to $\sqrt\pi$. We also give a direct moment-to-key proof.

### Model

Local controllers have authenticated public communication, fresh independent private coins and isolated laboratories. The source and devices are untrusted. Initial systems, both device memories and the adversary's register $E$ can be in an arbitrary joint normal state in the spatial tensor-product model. Each side gives its device only its current question. Answers on both sides become final before either next question is drawn. Use fixed timing, a deadline and a fixed valid replacement (zero) for a missing or invalid answer. The two uses of the binary question are indistinguishable to the device, including timing and handling of failures. The devices can use their full local histories. There is no communication between laboratories or to the outside during acquisition. No record is disclosed until acquisition ends. Devices receive no public feedback and stay isolated afterwards. The public transcript includes all public randomness and decisions. These conditions can be imposed by the protocol without trusting any measurement. The honest implementation uses one independent copy per call.

Write $F$ for acceptance and $T$ for the transcript. We require honest acceptance tending to one and, uniformly over the allowed implementations,

$$
 \frac12\left\|\rho_{K_AK_BET\wedge F}
 -2^{-\ell}\sum_{u\in\{0,1\}^{\ell}} |u,u\rangle\langle u,u|\otimes
 \rho_{ET\wedge F}\right\|_1\ \longrightarrow\ 0. \tag{1}
$$

Both branches are subnormalized, with the actual accepted marginal. All test and discarded pairs count in $\ell/n$. Logs are natural unless marked as bits. Only the honest source is required to be PPT (positive under partial transposition).

**Theorem 1.** Let $\sigma_{k,v}$ be (2). With sequential devices as above the following rates in bits per original pair are achievable.

| Case | Honest state | Rate |
|---|---|---:|
| A | $\sigma_{79\,999\,999\,999,\,1/200000}$ | $10^{-49}$ |
| B | $\sigma_{2\,000\,000\,000,\,1/30000}$ | $10^{-46}$ |
| C | Every state at trace distance at most $10^{-23}$ from $(1-10^{-21})\sigma_{2\,000\,000\,000,\,1/30000}+10^{-21}I_9/9$ | $4\cdot10^{-47}$ |

One fixed protocol works throughout C. All these states are entangled with zero asymptotic singlet distillation rate. For fixed $c>0$ and $v\sim c/\sqrt k$ the family admits sequential rates $\Omega(k^{-15/4})$ as $k\to\infty$, improving the guaranteed exponent $81/14$ in [V, Corollary 9]. Block length tends to infinity for each fixed state.

The question in [A, Conjecture 11] is answered here in the operational sense used by the card. This proof does not settle the capacity for constant generation inputs in [A, Definition 3], or security when both devices can receive entire question words before returning any outputs. The protocol itself enforces causal timing. No claim of practical block lengths is made.

## 2. Source and measurements

For $P_w=|w\rangle\langle w|$ use the following unnormalized vectors in Alice–Bob order, absorbing the filter of [V, (4)] into them.

$$
\begin{aligned}
 u_1&=|12\rangle+|21\rangle,\\
 u_2&=\sqrt{2v}|00\rangle+|11\rangle-|22\rangle,\\
 u_3&=\sqrt2 |01\rangle+(k+1)\sqrt v |10\rangle+k(|11\rangle+|22\rangle),\\
 u_4&=\sqrt2 |02\rangle-(k+1)\sqrt v |20\rangle+k(|21\rangle-|12\rangle),\\
 f&=2v(k+1),\qquad N=8k^2+4+f(k+2),\\
 \sigma_{k,v}&=\frac{(2k^2-k-1)P_{u_1}+(k+1)P_{u_2}+P_{u_3}+P_{u_4}}{N}.
\end{aligned}\tag{2}
$$

Here $k\ge2$ is integral and $0<v\le1/2$. All weights are positive and summing the weighted squared norms gives $N$. Coordinates $00,01,02$ single out vectors $2,3,4$ and the first vector is nonzero, so the rank is four. Put $E_{ij}=|i\rangle\langle j|$ and $S_{ij}=E_{ij}+E_{ji}$. The upper off-diagonal Alice blocks of $N\sigma$, in order $01,02,12$, are

$$
 (k+1)\sqrt{2v} S_{01}+\sqrt2 k(E_{11}-E_{22}),\quad
 -(k+1)\sqrt{2v} S_{02}+\sqrt2 k S_{12},\quad
 k(k+1)\sqrt v S_{02}+(k^2-k-1)S_{12}.
$$

The diagonal blocks are real symmetric too. Thus $\sigma^{T_B}=\sigma$. In C the center and its partial transpose have eigenvalues at least $10^{-21}/9$. For a perturbation $U$ of trace norm at most $2\cdot10^{-23}$, both operator norms of $U,U^{T_B}$ are bounded by $\|U\|_2\le\|U\|_1$ since partial transpose preserves the Hilbert–Schmidt norm. Hence the entire ball is strictly PPT and full rank.

PPT is preserved by products, by local Kraus branches (conjugate Bob's Kraus matrix after transposition), by sums, and by limits. A normalized PPT output has overlap at most $1/D$ with a maximally entangled state of dimension $D$, since the partial transpose of that projector is the swap divided by $D$. This rules out singlet distillation even with two-way classical communication.

Write $e_0=(1,0,0)^t$ and $(a_i,b_i)=(\cos(2\pi i/3),\sin(2\pi i/3))$. Alice asks either a binary question with effect $P_{e_0}$ for $A=1$ or a trit question in the orthonormal basis $f_i=(1,\sqrt2 a_i,\sqrt2 b_i)^t/\sqrt3$. Bob chooses $j$ uniformly among $0,1,2$ and gets a click $C=1$ for the projector onto

$$
 r_j=(e_0-\sqrt v\,t_j)/\sqrt{1+v},\qquad t_j=(0,a_j,-b_j)^t.
$$

For arbitrary implementations define $x=\Pr(A=1,C=0)$, $y=\Pr(A=1,C=1)$, $q=\Pr(C=1)$ on the binary question with $j$ averaged, and $z=\sum_j\Pr(i=j,C=1\mid\text{trit},j)$. For (2),

$$
 x+y=(4+f)/N,\qquad y=\frac{f+2v}{(1+v)N},\qquad
 q=y+\frac{4vk^2+f(k+1)}{(1+v)N},\qquad z=0. \tag{3}
$$

Indeed the two binary unnormalized contractions on Bob, scaled by $N$, are $2Q+fP$ and $4k^2 Q+f(k+1)P$, with $P=P_{e_0}, Q=I-P$. For the trit, contracting the four vectors in (2) gives the weighted sum
$f(k+2)P_{e_0+t_i/\sqrt v}/3 + 2k(k-1)P_{(0,b_i,a_i)^t}$, using $a_i^2-b_i^2=a_i$ and $2a_ib_i=-b_i$. Both vectors are orthogonal to $r_i$. The white state has $(x,y,q,z)=(2/9,1/9,1/3,1/3)$. Trace distance $d_0$ from a nominal state changes these coordinates by at most $(d_0,d_0,d_0,3d_0)$, since the first three are effect probabilities and the last is their three-term analogue.

For a deterministic local assignment $y-2x-z=A\sum_j C_j-2A-C_i\le0$. Convexity gives this bound for separable states. Section 9 certifies a strict violation throughout A–C. This proves entanglement independently of key security.

## 3. The records, score and rate criterion

Independently each call, Alice chooses generation G, binary test B or trit test T with probabilities $1/2,1/4,1/4$. G and B both use the binary question. Bob's question has the same private uniform law in all modes. For the analysis keep a raw letter $l$ of the form $(\mathrm G,A,C)$, $(\mathrm B,A,C)$ or $(\mathrm T,i,j,C)$. In the first two cases $j$ is summed out, though the device may remember it.

After acquisition, Alice independently selects each position with probability $0<\pi\le1$ and announces the set $S$ and its modes. On selected tests disclose the raw letter. On selected generation positions Alice announces a pass flag $J$ which is one on $A=1$ and is otherwise Bernoulli with parameter $\beta$. Bob announces a pass flag $L$ which is one on $C=0$ and is otherwise Bernoulli with parameter $\alpha$. All controller randomization is independent given the records. The public label $u$ is the test letter or $(\mathrm G,J,L)$, with alphabet size $d=4+4+18=26$. At $u_*=(\mathrm G,1,1)$ Bob's private symbol is one on a click and a fresh fair bit otherwise. Everywhere else put zero. The resulting padded $n$-bit word is $Z_S$. This defines a fixed stochastic map from a selected raw letter to a label and bit. No generation question $j$ is announced.

Choose $0<\alpha\le1/16$, $0<\beta\le1$, $0<g\le1$, $e>0$. Set

$$
 t=\frac{3\alpha^2}{2\beta},\qquad H=2(1+1/g)t,\qquad
 K=(1+1/e)(4+12H).
$$

For simple universal constants require also $\alpha\le t/100$ and $\beta\le\min(1,t)/1000$. Use nonnegative estimates $(\hat x,\hat y,\hat q)=4(1_{A=1,C=0},1_{A=1,C=1},1_{C=1})$ on B and $\hat z=12\,1_{i=j,C=1}$ on T, zero elsewhere. Each has mean its unhatted value. Define

$$
 \mathcal L(x,y,q,z)=(1+e)\big[(1+g)t(2x+2\beta y+\beta^2 q)+Hz\big],
 \qquad s_u=(\ln2)1_{u=u_*}-\mathcal L(\hat x,\hat y,\hat q,\hat z). \tag{4}
$$

Scores may be rounded down. Denote the actual scores by $s_u$ too. The controller requires $\sum_{i\in S}s_{u_i}\ge n\pi s_*$, with fixed threshold $s_*$. For unrounded scores the honest mean per selected slot is $W\ln2/2-\mathcal L$, where

$$
 W=\beta+(1-\beta)x+\alpha(1-\beta)y-\beta(1-\alpha)q
$$

is the conditional double-pass probability given G.

For decoding, at a double pass Alice assigns probability $r$ to zero on $A=1$ and $1/2$ on $A=0$, where $0<r<1$. On all other positions her distribution is point mass at zero. Multiply these probabilities across positions. For an honest source the expected negative log likelihood per selected slot is

$$
 R_{\rm dec}=\tfrac12(W\ln2-G),\qquad
 G=\tfrac{x}{2}\ln(2r)+(\tfrac{x}{2}+\alpha y)\ln(2(1-r)). \tag{5}
$$

This follows by separating the two masses $x/2$ and $x/2+\alpha y$ for $A=1$ given G. The predictor need not equal the true posterior.

**Rate criterion.** Suppose the actual honest mean score exceeds $s_*$ and $b_{\rm dec}\ln2>R_{\rm dec}$. Then every positive rate $R$ satisfying

$$
 R < \pi\left[\frac{s_*-\pi K\ln d}{\ln2}-b_{\rm dec}\right] \tag{6}
$$

is achievable. In particular, taking arbitrarily small strict slacks gives the lower bound $\pi(G/2-\mathcal L-\pi K\ln d)/\ln2$ on the supremum. The rest of the argument proves (6) against devices with memory.

## 4. A quadratic estimate stable under changes of matrix factors

Work in finite dimension until the extension in §8. The goal is to control the deficit from a fair bit on the retained branch. The next functional measures the squared difference $D$ of the bit blocks relative to their sum $A$. Section 5.1 proves the precise implication for the private word. Use $\|\cdot\|_p$ for Schatten norms. Inverses are on supports. For $A,D\ge0$ with $\operatorname{supp}D\subseteq\operatorname{supp}A$ define

$$
 \mathcal J(A,D)=\operatorname{Tr}D A^{-1/2}D A^{-1/2},\qquad
 f_P(B)=\operatorname{Tr}P\sqrt B P\sqrt B\quad(P\ge0).
$$

Completing a Hilbert–Schmidt square gives
$$
 \mathcal J(A,D)=\max_{P\ge0}\{2\operatorname{Tr}PD-f_P(A)\},\qquad
 P_{\rm opt}=A^{-1/2}D A^{-1/2}. \tag{7}
$$
In fact $f_P(A)=\|A^{1/4}P A^{1/4}\|_2^2$. When $D\le A$, the optimizer is a contraction and $\mathcal J\le\operatorname{Tr}D$. We also use
$\mathcal J(A,D)\le\operatorname{Tr}D A^{-1}D$, by arithmetic–geometric mean on the two inverse eigenvalues in each squared matrix entry. The function $f_P$ is increasing in positive order, since $\sqrt B$ is and $f_P(B)=\|P^{1/2}\sqrt B P^{1/2}\|_2^2$. Thus $\mathcal J$ decreases in its first argument. For clarity, monotonicity of $B^\theta$ for $0<\theta<1$ follows by integrating $B(B+uI)^{-1}u^{\theta-1}$ over $u>0$ and dividing by the scalar integral at $B=1$, using order reversal of inversion.

### 4.1 Physical blocks

Use subnormalized matrices on $E$, including for a state obtained by a common filter on $E$ before the questions. Write $\rho$ for the total matrix, $X_1,Y_1,Q_c,Z$ for the matrices of events $x,y,q,z$ respectively, with traces denoted by those same lower-case letters. These events are conditional on question type, including the average or sum over $j$ from §2. In particular $Z$ is a sum, and the mode probability is not yet included. We claim

$$
 3 Q_c\le2\rho+Z,\qquad
 z=0\ \Longrightarrow\ \mathcal J(\rho,Y_1)\le 2x. \tag{8}
$$

Purify to a vector $\psi$ and use local projectors $A$ for the rare answer, $D_i$ for the trit and $C_i$ for clicks. This entails no restriction. For each local POVM $(M_i)$ the map $\xi\mapsto\sum_i\sqrt{M_i}\xi\otimes|i\rangle$ is an isometry, extendible on appending an initialized ancilla to a unitary. Different questions may use different unitaries on the same enlarged space. Only the external blocks matter. The first bound follows by summing $C_i\le I-D_i+C_iD_i$ on opposite parties.

For a vector $\xi$, let $[\xi]$ denote its matrix with row index $E$ and column index the other systems, so $[\xi][\eta]^\dagger$ is a reduced outer product. In the following identity the subtraction of one third centers the trit projectors.

$$
\begin{aligned}
 Y_1={}&\sum_i[(I-C_i)A\psi]\,[A(D_i-I/3)\psi]^\dagger\\
       &+\sum_i[D_i A\psi]\,[C_iD_i\psi]^\dagger .
\end{aligned}\tag{9}
$$

To check this, trace against any operator on $E$. On the unobserved systems the corresponding products are $(D_i-I/3)A(I-C_i)$ and $D_i C_i D_i A=D_i A C_i$. Their sum over $i$ is $\sum_i A C_i/3$. No commutation between Alice's questions is assumed.

If $z=0$ the second sum vanishes. Concatenate the first factors horizontally as $U$ and the second as $V$. Then $Y_1=UV^\dagger$, $\|U\|_2^2=3x$ and $VV^\dagger\le(2/3)\rho$, since $A\le I$ and $\sum_i(D_i-I/3)^2=2I/3$. Thus $\operatorname{Tr}Y_1\rho^{-1}Y_1=\|U V^\dagger\rho^{-1/2}\|_2^2\le2x$, using Hermiticity, proving (8).

On generation let $Y=\beta Q_c+(1-\beta)Y_1$. Including the factor $1/2$ for generation, the difference between retained bit-one and bit-zero blocks is $D=\alpha Y/2$. Their sum dominates $B=\beta(\rho-Q_c)/2$, the baseline from no-clicks. When $z=0$, $B\ge\beta\rho/6$. Expanding the quadratic and using (8) gives

$$
 \mathcal J(B,D)\le t\mathcal J(\rho,Y)
 \le t(2x+2\beta y+\beta^2 q). \tag{10}
$$

Indeed $\rho^{-1/2}Q_c\rho^{-1/2}\le I$ bounds the mixed trace by $y$ and $\mathcal J(\rho,Q_c)$ by $q$.

### 4.2 Perturbed raw records

Let $P_l$ be the physical raw blocks (now including mode weights) and $T_l$ arbitrary positive auxiliary raw blocks. Take any factorizations $P_l=F_lF_l^\dagger,\ T_l=G_lG_l^\dagger$ with common column sizes within each pair. Write $\Delta_M^2=\sum_{l\text{ in mode }M}\|F_l-G_l\|_2^2$ and $\Delta^2=\sum_M\Delta_M^2$. Apply the selected-letter map of §3 to $T$ to obtain $T_{u,b}$, $T_u=\sum_b T_{u,b}$. Put $\Lambda=T_{u_*}$ and $D'=T_{u_*,1}-T_{u_*,0}$. The fixed coins guarantee $0\le D'\le\Lambda$ even for these auxiliary data. Define

$$
 \mathcal H(T)=(\ln2)\operatorname{Tr}\Lambda-\mathcal J(\Lambda,D').
$$

**Lemma 2 (quadratic stability).** For every such pair,

$$
 \sum_u s_u\operatorname{Tr}T_u-\mathcal H(T)\le K\Delta^2. \tag{11}
$$

**Proof.** Remove the forbidden events in the physical purification by writing $\phi=\sum_i D_i C_i\psi$ and $\psi_0=\psi-\phi$. This is only a proof operation. The summands lie in orthogonal trit sectors, so $\|\phi\|^2=z$ and $C_iD_i\psi_0=0$. Use subscript 0 for the resulting subnormalized data. The triangle inequality on the three stacked question vectors gives

$$
 \sqrt{x_0}\le\sqrt x+\sqrt{2z/3},\quad
 \sqrt{y_0}\le\sqrt y+\sqrt z,\quad
 \sqrt{q_0}\le\sqrt q+\sqrt z.
$$

For the first inequality, the squared change is at most $\sum_i\|(I-C_i)\phi\|^2/3\le 2z/3$, as $\sum_i\|C_i\phi\|^2\ge\sum_i\|D_i C_i\phi\|^2=z$. The other two use contractions.

We detail the metric comparisons. Factorizations of the same positive matrix agree up to a right unitary after padding with zeros, by singular value decomposition. Thus one can align physical factors with the vector factors obtained by stacking the projective outcomes and hidden questions. The sum of squared changes of generation factors under $\psi\mapsto\psi_0$ is $z/2$, by completeness and the mode probability. Consequently the distance from the auxiliary generation factors to these new physical factors is at most $d_G=\Delta_{\mathrm G}+\sqrt{z/2}$. Factors of a nonnegative weighted sum are obtained by concatenating the factors with square-root weights.

For matrices $U,V$ of the same shape,

$$
 \|\sqrt{UU^\dagger}-\sqrt{VV^\dagger}\|_2\le\sqrt2\|U-V\|_2. \tag{12}
$$

In fact absolute value is contractive in Hilbert–Schmidt distance for Hermitian matrices. Expand the squared distance in the two eigenbases with weights equal to squared overlaps and use $||a|-|b||\le |a-b|$. Apply this to the Hermitian dilations with off-diagonal blocks $U,U^\dagger$ and $V,V^\dagger$ and keep the upper diagonal block of their absolute values.

Write $B'=\beta\sum_{l\text{ in G},\,C=0}T_l\le\Lambda$. The matrices $B',B_0$ have factors at distance at most $\sqrt\beta\,d_G$. The matrices $D',D_0$ have factors at distance at most $\sqrt\alpha\,d_G$, by the pass weights. Let $P$ be the optimizer (7) for $(\Lambda,D')$, and $w=\sqrt{\mathcal J(\Lambda,D')}$, $w_0=\sqrt{\mathcal J(B_0,D_0)}$. Then

$$
\begin{aligned}
 w&=\sqrt{\operatorname{Tr}PD'}\le\sqrt{\operatorname{Tr}PD_0}+\sqrt\alpha\,d_G,\\
 \sqrt{f_P(B_0)}&\le\sqrt{f_P(B')}+\sqrt{2\beta}\,d_G\le w+\sqrt{2\beta}\,d_G,\\
 \operatorname{Tr}PD_0&\le w_0\sqrt{f_P(B_0)} .
\end{aligned}
$$

The first line is the triangle inequality after left multiplication by $\sqrt P$. The second uses (12), $P\le I$, monotonicity and $f_P(\Lambda)=w^2$. The last follows by Hilbert–Schmidt Cauchy–Schwarz with $B_0^{\pm1/4}$ on both sides. Using $2\sqrt{ab}\le a+b$ and moving $w/2$ to the left yields
$w\le w_0+(\sqrt{2\beta}+2\sqrt\alpha)d_G$.

Apply (10) to $\psi_0$ and use the triangle inequality on the three square roots of the weighted probabilities. We obtain

$$
 w\le\sqrt{t(2x+2\beta y+\beta^2q)}
 +\left[\sqrt{t(4/3+2\beta+\beta^2)}+\sqrt\beta+\sqrt{2\alpha}\right]\sqrt z
 +2\Delta_{\mathrm G}.
$$

The bracket is at most $\sqrt{2t}$. Dividing by $\sqrt t$, the three terms are bounded by $1.16,0.032,0.142$ respectively by §3. Also $\sqrt{2\beta}+2\sqrt\alpha\le2$. By $(u+v)^2\le(1+g)u^2+(1+1/g)v^2$ the first two terms sum to at most $\sqrt{\mathcal L(x,y,q,z)/(1+e)}$.

This last square root is the norm of the physical **test** factors with weights equal to the square roots of $\mathcal L(\hat x,\hat y,\hat q,\hat z)/(1+e)$. The squared weights are bounded by $12H$ since B contributes at most $12(1+g)t$ and T at most $12H$. Replacing physical by auxiliary test factors costs at most $\sqrt{12H}\sqrt{\Delta_{\mathrm B}^2+\Delta_{\mathrm T}^2}$. Hence

$$
 w\le
 \sqrt{\sum_u\operatorname{Tr}T_u\,\mathcal L(\hat x_u,\hat y_u,\hat q_u,\hat z_u)/(1+e)}
 +\sqrt{4+12H}\,\Delta .
$$

Young's inequality with weights $1+e,1+1/e$ gives (11), including any downward rounding. $\square$

## 5. A supporting operator for summing histories

At a later step of the proof a single linear map must be able to act on a sum of many earlier blocks. This section constructs an operator which gives the desired trace estimate after a prescribed change of coordinates and remains valid after **all** further common maps and sums.

First $f_P$ is concave on positive matrices. To see this, take the operators $L_B,R_B$ of left and right multiplication by $B$ on Hilbert–Schmidt space. The block operator with diagonals $L_B,R_B$ and both off-diagonals $\sqrt{L_B R_B}$ is positive, by commutation. Any self-adjoint off-diagonal $X$ making the block positive satisfies $X\le\sqrt{L_B R_B}$. Indeed for $B>0$ the Schur complement gives
$(L_B^{-1/2} X L_B^{-1/2})^2\le L_B^{-1/2}R_B L_B^{-1/2}$, so the claim follows by square-root monotonicity. Add $\epsilon I$ to $B$ and pass to the limit in the singular case. Taking convex combinations of the blocks shows concavity of the maximal off-diagonal. Its quadratic form at $P$ is $f_P(B)$. Formula (7) now gives joint convexity and, by homogeneity, subadditivity of $\mathcal J$.

**Lemma 3.** Given $0\le D\le A$, an invertible $W$ on the ambient support and $\delta>0$, there exists a positive $P\le (1+1/\delta)A$ such that for every linear $L$,

$$
 \mathcal J(LAL^\dagger,LDL^\dagger)\le\operatorname{Tr}LPL^\dagger,\qquad
 \operatorname{Tr}WPW^\dagger\le\mathcal J(WAW^\dagger,WDW^\dagger)
                           +\delta\operatorname{Tr}WAW^\dagger. \tag{13}
$$

**Proof.** By working first in $W$ coordinates and pulling back, take $W=I$. Restrict to the support of $A$, the zero case being trivial. Let $Q=A^{-1/2}DA^{-1/2}\le I$. Polar decomposition of $LA^{1/2}$ gives
$\mathcal J(LAL^\dagger,LDL^\dagger)=f_Q(A^{1/2}L^\dagger LA^{1/2})$, also for singular $L$.

Put $R_0=1+1/\delta$ and maximize $f_Q(A+U)-R_0\operatorname{Tr}U$ over $U\ge0$. A maximizer exists since $f_Q(B)\le\operatorname{Tr}B$. At one maximizer put $B=A+U$ and let $M$ be the trace gradient of $f_Q$ there. The square root is differentiable at positive definite matrices, as is seen by inverting $X\mapsto\sqrt B X+X\sqrt B$ in an eigenbasis. Monotonicity and one-sided variations in positive directions give $0\le M\le R_0 I$. Scaling $U$ in both directions gives $\operatorname{Tr}MU=R_0\operatorname{Tr}U$. Concavity and homogeneity give $f_Q(Y)\le\operatorname{Tr}MY$ with equality at $B$. Moreover

$$
 \sqrt{f_Q(B)}\le\sqrt{f_Q(A)}+\sqrt{\operatorname{Tr}U},
$$

since $\|\sqrt B-\sqrt A\|_2^2\le\operatorname{Tr}U$ by $\sqrt B\ge\sqrt A$. Thus
$\operatorname{Tr}MA=f_Q(B)-R_0\operatorname{Tr}U\le f_Q(A)+\delta\operatorname{Tr}A$
by maximizing $2\sqrt{\operatorname{Tr}A}\,x-(R_0-1)x^2$ for $x\ge0$. Take $P=A^{1/2}MA^{1/2}$. $\square$

### 5.1 Removing one private bit

We record the interpolation used below, in the spirit of [I, Theorem 2] and [D, Theorem 8]. Norms on direct sums use the sum of traces, with probability weights when specified. If $F$ is bounded analytic on the strip $0<\Re z<1$ and continuous on its sides, with norms $\|F(iu)\|_1\le M_0$ and $\|F(1+iu)\|_2\le M_1$, then
$\|F(\theta)\|_p\le M_0^{1-\theta}M_1^\theta$ for $1/p=1-\theta/2$. Indeed take a dual maximizer $U|V|$ of norm one in $p'=2/\theta$ at $\theta$ and apply scalar three-lines to the trace pairing of $|V|^{p'z/2}U^\dagger$ with $F(z)$. The boundary dual norms are at most one. Zero powers on kernels here and below are extended by zero. Scalar three-lines follows by dividing by the geometric interpolation of the boundary bounds, multiplying by $\exp(\epsilon z^2)$, applying maximum modulus on growing rectangles and letting $\epsilon\downarrow0$. A zero bound follows by a limit. This argument uses ordinary Schatten duality and Hölder. For the trace pairing these follow directly by expanding two singular value decompositions, bounding the product of the two overlap moduli by the average of their squares, and applying scalar Hölder to those doubly stochastic weights. Equality in duality is obtained by the polar factor times the appropriate power of the singular values.

Let $0<s<1/2$, $a=1+s$, $\lambda=s/a$. At each raw tuple $T$ apply Lemma 3 to $(\Lambda,D')$ of §4.2 with a prescribed $W$. Set
$$
 J_{u_*}=(\ln2)\Lambda-P,\quad J_u=0\ (u\ne u_*),\quad
 \tau_u=(1+2s^2)T_u-\lambda J_u. \tag{14}
$$
Thus $\pm J_u\le (2+1/\delta)T_u$ and $\tau_u\ge0$ for sufficiently small $s$. For every collection of tuples indexed by $h$, any nonnegative weights $w_h$, fixed $u$ and common linear $L$, we have

$$
 \sum_{b=0}^1\operatorname{Tr}\left(L\sum_h w_h T_{h,u,b}L^\dagger\right)^a
 \le \operatorname{Tr}\left(L\sum_h w_h\tau_{h,u}L^\dagger\right)^a. \tag{15}
$$

For $u\ne u_*$ the bit is fixed. Otherwise denote the two matrices inside the left powers by $A_b$, their sum by $A$, and the corresponding weighted transformed sum of the $J_u$ by $J$. Let $m=\operatorname{Tr} A^a>0$ (zero is immediate), $R_b=A^{s/2} A_b A^{s/2}/m$, $R=R_0+R_1$. From (13) for the map $A^{s/2}L/\sqrt m$ and subadditivity,

$$
 \operatorname{Tr}A^s J/m\le\ln2-\mathcal J(R,R_1-R_0).
$$

Apply strip interpolation to $\bigoplus_b R^{-z/4} R_b R^{-z/4}$ at $\theta=2\lambda$. On the left boundary the trace norm is one. On the right the squared Hilbert–Schmidt norm is $(1+\mathcal J(R,R_1-R_0))/2$, by expanding the sum and difference. At $\theta$ the blocks are $A_b/m^{1/a}$. Therefore, with $j=\mathcal J(R,R_1-R_0)\in[0,1]$,

$$
 \sum_b\operatorname{Tr} A_b^a/m
 \le ((1+j)/2)^s\le 1-s(\ln2-j)+2s^2 .
$$

The last inequality uses $\ln(1+j)\le j$ and Taylor's bound on $[-s,s]$. The trace power on the right of (15) is at least $m+2as^2m-s\operatorname{Tr}A^s J$, as required. We use the trace tangent inequality for $x^a$, obtained by summing its scalar tangent inequality in two eigenbases with squared-overlap weights. This also proves convexity by taking the supremum over all such affine tangents.

## 6. Accumulation with a linear disclosure cost

A later public label can encode an earlier outcome. Hence adding one-round entropies conditional only on the past would leave a gap. We eliminate positions from the end, allowing auxiliary matrices to represent the effect of later disclosures. The difference $D$ of two moments below measures the decrease available when a position is omitted. Equation (17) bounds the expense of selecting it by that same difference times a fixed coefficient.

Let $\rho_{l^n}$ be the final external blocks for raw words, before application of the stochastic map. For a prefix $h$, sum over its continuations to get $\rho_h$. The tuple $(\rho_{hl})_l$ is physical in the sense of §4. Indeed the prefix leaves a subnormalized state, with hidden local histories retained as memory. Future operations summed over answers are trace preserving and cannot change the external marginal. The next inputs are fresh, and binary test and generation have the same response instruments as seen by the devices. A common linear filter $V$ on $E$ commutes with the current local instruments and can be applied first, with rescaling or by homogeneity. Thus $(V\rho_{hl}V^\dagger)_l$ is physical as well. This is where the timing assumption is used.

### 6.1 Comparing auxiliary and physical tuples

We give the strip argument of [V, §8.3] explicitly, retaining the squared factor distance. Fix $c_0>\pi K$, put $\chi=c_0\lambda$ and $b=1/(1-\chi)$. Take $s$ small enough that $0<\chi<1/2$. At a prefix suppress $h$ and write $\rho_l=\rho_{hl}$. Take auxiliary matrices $\sigma_l$ with the same supports, dropping zero blocks. Denote sums by omitting subscripts. Define

$$
 Q_b(U\mid V)=\operatorname{Tr}(V^{-\chi/2}U V^{-\chi/2})^b,\quad
 B=\rho^{-\chi/2}\sigma\rho^{-\chi/2},\quad B_l=\rho_l^{-\chi/2}\sigma_l\rho_l^{-\chi/2},
$$
$$
 M=\operatorname{Tr}B^b,\quad N=\sum_l\operatorname{Tr} B_l^b,\quad
 D=N-M,\qquad W=B^{(b-1)/2}\rho^{-\chi/2}.
$$

Here $D$ is a scalar, unrelated to the matrix difference in §4. For the zero tuple all subsequent bounds are trivial. Otherwise $W$ is invertible on the aggregate support. There is a common $V$ and there are factors of $W\sigma_l W^\dagger$ and $V\rho_l V^\dagger$ satisfying

$$
 D\ge0,\qquad \Delta^2\le(1-\chi)D/\chi . \tag{16}
$$

To see this form the analytic direct sum of matrices

$$
 F_l(z)= B^{bz/2}\rho^{-z/2}\rho_l^{z/2} B_l^{b(1-z)/2}.
$$

At $z=\chi$ they are factors of $W\sigma_lW^\dagger$ since $b(1-\chi)=1$, and the squared norm of the direct sum is $M$. At $iu$ the squared norm is $N$ by support inclusion. At $1+iu$ they are factors of $V(u)\rho_l V(u)^\dagger$ with $V(u)=B^{b(1+iu)/2}\rho^{-(1+iu)/2}$, by equality of the individual supports. Their total squared norm there is $M$.

Map the strip to the disk taking $\chi$ to zero (exponentiate by $i\pi z$ into the upper half-plane and then use a fractional linear map). The bounded vector function has boundary mean $F(\chi)$ by the circle mean formula and dominated convergence. The masses of the two sides are $1-\chi,\chi$ by the same argument for the bounded harmonic function $\Re z$. The boundary mean squared distance to $F(\chi)$ is then $(1-\chi)N+\chi M-M$. This is nonnegative and some point on the right side has squared distance at most $(1-\chi)D/\chi$, proving (16).

### 6.2 One step of the induction

Apply (14) to the selected-letter map on $\sigma_l$ using this $W$ for (13). Denote its label matrices by $\sigma_u$ and put $\tau'_u=\exp(\lambda s_u)\tau_u$. By (11), (13) and (16),

$$
 \operatorname{Tr} W\left(\sum_u s_u\sigma_u-J_{u_*}\right)W^\dagger
 \le \delta M+K(1-\chi)D/\chi . \tag{17}
$$

Here the perturbation acts on raw letters before the controller coins, and the map to the two bit blocks commutes with the common congruence. In particular $D/\chi$ enters without a square root.

For each fixed $\delta>0$ there is a finite constant $C_0$ depending only on $\delta$, the scores and $c_0$, uniform in dimension and history, with

$$
 Q_b\left(\sum_u\tau'_u\ \middle|\ \rho\right)
 \le M+b\lambda\left[(\delta+C_0\lambda)M+K(1-\chi)D/\chi\right]. \tag{18}
$$

Here is a verification of the uniform remainder. Write $\sum_u\tau'_u=\sigma+\lambda B'$. The order bounds in (14), $s\le2\lambda$ and the Taylor bounds $|e^x-1|\le3|x|$, $|e^x-1-x|\le2x^2$ for $|x|\le1$ give
$$
 \pm(B'-\sum_u s_u\sigma_u+J_{u_*})\le C_1\lambda\sigma,\qquad
 \pm B'\le k_0\sigma
$$
with, for example, $G_0=\max_u|s_u|$, $H_0=2+1/\delta$, $C_1=2G_0^2+3G_0 H_0+24$, $k_0=G_0+H_0+1$ once $C_1\lambda\le1$. Let $J'=\rho^{-\chi/2}B'\rho^{-\chi/2}$ and $T=\operatorname{Tr} B^{b-1}J'=\operatorname{Tr}WB'W^\dagger$. Then $\pm J'\le k_0 B$. Since $0\le B+J'/k_0\le2B$, monotonicity of the $(b-1)$ power followed by tracing against $B+J'/k_0$ gives
$$
 \operatorname{Tr}(B+J'/k_0)^b\le2^{b-1}(M+T/k_0).
$$
By convexity between $0$ and $1/k_0$, for $\lambda\le1/k_0$ the excess of $\operatorname{Tr}(B+\lambda J')^b$ above $M+b\lambda T$ is at most $k_0\lambda(b-1)M$, using $|T|\le k_0 M$ and $2^{b-1}\le b$ on $[1,2]$. Thus (17) implies (18), for instance with $C_0=C_1+2c_0 k_0$.

### 6.3 Backward induction

For a collection $\omega=(\omega_z)_z$ of positive blocks of an external system indexed by a private word, put

$$
 \mathcal N(\omega)=
 \inf_{\gamma>0,\ \operatorname{Tr}\gamma=1}
 \left[\sum_z\operatorname{Tr}(\gamma^{-\lambda/2}\omega_z
                               \gamma^{-\lambda/2})^a\right]^{1/a}.
$$

This is homogeneous, monotone in positive order by eigenvalue monotonicity, and for a single block equals its trace by Hölder and a trial density proportional to the block (using full-rank limits). For public branches we use the **sum** of their individual $\mathcal N$ values, with weights already included in the blocks.

For any auxiliary family $\sigma_{l^m}$ supported within the physical blocks at depth $m$, sample positions independently from the first $m$. For fixed $S$ apply the classical map of §3 on selected letters, summing out the rest. Write $\sigma^S_{u_S}$ for the resulting collection indexed by private word, before multiplying by the probability of $S$. Define
$$
 \Phi_m(\sigma)=\mathbb E_S\sum_{u_S}\exp\left(\lambda\sum_{i\in S}s_{u_i}\right)
                   \mathcal N(\sigma^S_{u_S}).
$$
For every $\eta>\pi K\ln d$ choose $c_0>\pi K$ and $\delta>0$ with $c_0\ln d+\delta<\eta$. For all sufficiently small fixed $s>0$ we prove

$$
 \Phi_m(\sigma)\le e^{m\pi\lambda\eta}
       \left[\sum_{l^m} Q_b(\sigma_{l^m}\mid\rho_{l^m})\right]^{1/b}. \tag{19}
$$

At zero depth, $\operatorname{Tr}\rho=1$ and $\operatorname{Tr}\sigma=\operatorname{Tr}B\rho^\chi\le M^{1/b}$ by Hölder. At depth $m$ first take equal supports. Construct the operators of §6.2 separately at each prefix $h$ of length $m-1$. Dropping the last letter gives blocks $\sigma_{<m,h}=\sum_l \sigma_{hl}$. Selecting it and conditioning on $u$ gives the families $\tau'_u=(\tau'_{h,u})_h$ for the upper bound. Indeed, for fixed earlier mask, public values and private word, the weights of prefixes producing these values are nonnegative classical channel probabilities. Apply (15) with these weights and with $L=\gamma^{-\lambda/2}$ for one trial density common to all private words and the last bit. Sum over earlier private words, take the $1/a$ power and infimize. The $\tau$ choices were made before these weights and this density were selected. Absorb the last score by homogeneity. Thus

$$
 \Phi_m(\sigma)\le(1-\pi)\Phi_{m-1}(\sigma_{<m})
                         +\pi\sum_u\Phi_{m-1}(\tau'_u).
$$

These inputs have support within the earlier physical blocks. Sum $M,N,D$ in §6.2 over all prefixes and use the same letters for the sums. Applying induction and scalar Hölder to the $d$ terms costs a factor $d^\chi$ on the selected term. For positive matrices $R_u$, $\sum_u\operatorname{Tr}R_u^b\le\operatorname{Tr}(\sum_uR_u)^b$ by monotonicity of the $(b-1)$ power traced against each $R_u$. Use this at each prefix for $R_u=\rho_h^{-\chi/2}\tau'_{h,u}\rho_h^{-\chi/2}$ and apply (18). After dividing by $e^{(m-1)\pi\lambda\eta}$ the result is at most
$$
 (1-\pi)M^{1/b}+\pi d^\chi
 \left[M+b\lambda\left((\delta+C_0\lambda)M+K(1-\chi)D/\chi\right)\right]^{1/b}.
$$

By concavity of the $1/b$ power this is at most $(A_s M+B_s D)^{1/b}$, where
$$
 A_s=1-\pi+\pi d^{b\chi}(1+b\lambda(\delta+C_0\lambda)),\qquad
 B_s=\pi d^{b\chi}K/c_0 .
$$
As $s\downarrow0$, $B_s\to\pi K/c_0<1$ and $\ln A_s/(b\pi\lambda)\to c_0\ln d+\delta<\eta$. Hence this expression is at most $e^{\pi\lambda\eta}N^{1/b}$. For support inclusion only, apply this step to $\sigma+\epsilon\rho$, use monotonicity on the left and continuity on the fixed supports on the right, and let $\epsilon\downarrow0$. This completes the induction.

At $\sigma=\rho$ the sum of moments is one. Let $c$ denote a public pair $(S,u_S)$, and let $\omega_c$ include its mask probability. Keeping only branches passing the score test gives

$$
 \sum_{c\ \mathrm{passing}}\mathcal N(\omega_c)
       \le \exp[-n\pi\lambda(s_*-\eta)]. \tag{20}
$$

There is no division by the probability of passing.

## 7. Reconciliation and extraction

We include details so that (20) suffices without an additional entropy accumulation or smoothing theorem.

**Public leakage.** For a fixed public branch, suppose an extra public variable with at most $m$ values splits each input block as $\omega_z=\sum_j\omega_{j,z}$. Then
$$
 \sum_j\mathcal N(\omega_j)\le m^\lambda\mathcal N(\omega).
$$
Use a common trial density, Hölder over $j$ and $\sum_j\operatorname{Tr}R_j^a\le\operatorname{Tr}(\sum_jR_j)^a$ as in §6.3. This accounts even for a decision depending on Alice's private data. Independent public seeds can first be fixed and then averaged without cost.

**Hash estimate.** Let $h$ be a uniformly chosen binary linear map from the padded word to $\ell$ bits, let $m=2^\ell$, and let $\omega_{h,u}=\sum_{z:h(z)=u}\omega_z$. We need the following form of direct privacy amplification, cf. [D].

$$
 \mathbb E_h\sum_{u=1}^{m}
 \left\|\omega_{h,u}-m^{-1}\sum_z\omega_z\right\|_1
 \le 2m^\lambda\mathcal N(\omega). \tag{21}
$$

Labels in the sum enumerate all binary outputs. For $X=(X_z)_z$ let $\mathcal T X$ group blocks by the hash and subtract their uniform average, retaining the seed with probability weights in the trace. Its trace norm operator bound is 2 by the triangle inequality. Its Hilbert–Schmidt bound is 1, since
$$
 \|\mathcal T X\|_2^2=
 \sum_{z,z'}(\Pr[h(z)=h(z')]-1/m)\operatorname{Tr}X_z^\dagger X_{z'}
 =(1-1/m)\|X\|_2^2 .
$$
For $\|X\|_a=1$ take its polar decomposition $X=U|X|$ and interpolate $\mathcal T(U|X|^{a(1-z/2)})$ at $2\lambda$ using §5.1. Hence $\|\mathcal T X\|_a\le 2\|X\|_a$. Now take $X_z=\gamma^{-\lambda/2}\omega_z\gamma^{-\lambda/2}$. Restoring the sandwiches in the output costs at most $m^\lambda$ from the $a$ norm to trace norm. Indeed by trace duality each testing contraction $V$ becomes $\gamma^{\lambda/2}V\gamma^{\lambda/2}$, of $1/\lambda$ norm at most one, and there are $m$ output blocks per seed. The norm assertion follows, for example, by singular value decomposition and Schatten product Hölder. For an elementary verification, pair this matrix with $Y$ of $a$ norm one. In a singular expansion $Y=\sum_i y_i|u_i\rangle\langle v_i|$ the pairing is bounded by
$\sum_i y_i\sqrt{\langle u_i|\gamma^\lambda|u_i\rangle\langle v_i|\gamma^\lambda|v_i\rangle}$.
Concavity of the scalar $\lambda$ power in each vector state and scalar Hölder bound this by $(\operatorname{Tr}\gamma)^\lambda=1$. Infimizing proves (21). Summing over public branches gives the trace norm with the actual public and external marginal.

**Protocol after the score test.** Put $m_n=\lfloor n\pi b_{\rm dec}\rfloor$, $v_n=\lceil\sqrt n\rceil$. Bob sends an independent uniformly seeded binary linear hash of his word with $m_n+v_n$ output bits. Alice enumerates the words having predictor mass at least $2^{-m_n}$, using §3. There are at most $2^{m_n}$ such words. If a unique word matches, she fixes it as her candidate. Otherwise she records failure and fixes a dummy candidate. Bob then supplies a fresh independent hash with $v_n$ output bits. Alice announces acceptance exactly when she had a unique candidate and this second hash matches. Both use a further independent hash of length $\ell=\lfloor nR\rfloor$ for extraction on acceptance. The linear hashes use independent fair matrix entries and all seeds are public. This defines a finite protocol without a computational efficiency requirement.

For honest independent pairs the selected score sum divided by $n$ converges in probability to $\pi$ times its honest mean. The negative log likelihood of the actual word divided by $n$ converges to $\pi R_{\rm dec}$ by the same bounded-variable law of large numbers. Both claims follow by bounding the variance of the average by a constant over $n$. Thus honest score and candidate inclusion succeed with probability tending to one. The probability of any other listed word colliding with the actual word is at most $2^{-v_n}$. This proves completeness, uniformly if the gaps are uniform. For every implementation the fresh second hash makes the probability of agreement failure with acceptance at most $2^{-v_n}$, as the candidate was fixed before the seed.

There are at most $2^{m_n+2v_n+1}$ message values after the score test given the independent seeds, including the decision. The external blocks before these messages can be refined by the private classical records, so the leakage bound applies. Keep just the accepting subbranches, and apply (20) and (21). The half trace distance for Bob's key from a uniform key with the actual accepted marginal is at most
$$
 \exp\!\left(\lambda[(\ell+m_n+2v_n+1)\ln2-n\pi(s_*-\eta)]\right).
$$
Eve may defer her processing since there is no communication back to the isolated devices or dependence of the controllers on her actions. Subsequent processing of her systems cannot increase this error. Copying Bob's classical key and replacing the copy by Alice's key adds at most the agreement failure probability, proving (1). By (6) one may take $\eta>\pi K\ln d$ sufficiently close to its endpoint, then fix $s>0$ as in §6. The exponent is eventually negative linear in $n$. This proves the criterion.

## 8. Dimension and security scope

For completeness the finite-dimensional estimate extends to arbitrary spatial normal strategies. For fixed $n$, first truncate the initial state to finite-rank local subspaces on the two laboratories and $E$, then normalize. Such product projections capture arbitrarily large mass by finite sums of elementary tensors approximating finitely many spectral vectors. The normalized states approximate in trace norm, as can also be seen by projecting a purification and using its overlap with the original. Subsequent operations, with all outcomes recorded, are trace-norm contractive on Hermitian differences by positivity and trace preservation applied to the positive and negative parts.

For that truncated input one can realize the finite question tree exactly on finite-dimensional memories as far as the final external blocks are concerned. At each local history restrict the next instrument to the finite-dimensional subspace occupied there. For each question and answer purify its completely positive map on that input to a single linear operator into an enlarged local output, retaining the environment locally. Explicitly, apply the map on one side of an unnormalized maximally entangled vector's projector on the finite input, purify the positive result, and read its columns on the reference basis. Their outer products traced over the added environment give the map on matrix units. Summing the adjoint products over answers gives the identity by total trace preservation. Later instruments act trivially on the added environment. The image for each question and answer has dimension at most the input dimension. Take the span over the finitely many possibilities and proceed inductively, with disjoint history registers if needed. Timeouts can be included in the finite recorded outcomes with the instrument retaining all finer information locally. This constructs a finite tree with exactly the required external marginal for each word. One can extend the maps arbitrarily outside the occupied subspaces to complete the instruments. This argument does not give a dimension restriction on the actual devices.

All bounds of §§6–7 are uniform in that dimension. At fixed $n$ the real accepted state and the ideal replacement using the actual marginal vary continuously in trace norm, so the bounds pass to the original normal state. The proof permits an arbitrary entangled external reference, an unbounded memory size, and correlations across all calls. It uses no assumption that the implemented state is PPT in proving security.

## 9. Finite certificates

The three rows of Theorem 1 use the following controller parameters. The symbols $g,e$ are the slacks of §3 and $r$ is the zero predictor.

| Case | $\alpha$ | $\beta$ | $g$ | $e$ | $r$ | $\pi$ |
|---|---:|---:|---:|---:|---:|---:|
| A | $10^{-5}$ | $10^{-8}$ | $1/10$ | $1/5$ | $1/4$ | $2.2\cdot10^{-26}$ |
| B | $1.5\cdot10^{-5}$ | $1.5\cdot10^{-7}$ | $1/40$ | $1/16$ | $2/5$ | $5\cdot10^{-25}$ |
| C | $1.5\cdot10^{-5}$ | $1.5\cdot10^{-7}$ | $1/40$ | $1/16$ | $2/5$ | $4\cdot10^{-25}$ |

In units of $10^{-32}$ nats use the integer $69314718055994530941723212145817$ instead of $\ln2$ in the pass score only. This is downward rounding. All other label scores are rational. The following are exact protocol constants.

| Case | $10^{32}s_*$ in nats | $10^{32}b_{\rm dec}$ in bits | $K$ |
|---|---:|---:|---:|
| A | 346572290650137761353846 | 499998125030481224006064 | $1194/25$ |
| B | 5198473896478631814994612 | 7499812510640401085554736 | $52819/500$ |
| C | 5198473896478631933830246 | 7499812510640413170160354 | $52819/500$ |

Here are strict lower bounds, rounded down for display. The last column evaluates the right side of (6), including reconciliation.

| Case | $y-2x-z$ | $G/2$ in nats | Right side of (6) in bits per pair |
|---|---:|---:|---:|
| A | $1.5624\cdot10^{-17}$ | $2.0439\cdot10^{-23}$ | $1.0782\cdot10^{-49}$ |
| B | $4.1659\cdot10^{-15}$ | $3.0042\cdot10^{-21}$ | $1.1370\cdot10^{-46}$ |
| C | $4.1659\cdot10^{-15}$ | $3.0010\cdot10^{-21}$ | $6.3172\cdot10^{-47}$ |

We describe the arithmetic certificate so these inequalities can be checked independently. Form the intervals of §2 around the relevant center, with radius zero for A and B. Evaluate (4)–(5) and $W$ as printed by rational interval operations. For any logarithm write the argument as $2^d w$, $1\le w\le2$. Use $d\ln2+\ln w$, bounding each reduced logarithm, including $\ln2$, by
$$
 2\sum_{j=0}^{63}\frac{u^{2j+1}}{2j+1}
 \ \le\ \ln w\ \le\
 2\sum_{j=0}^{63}\frac{u^{2j+1}}{2j+1}
 +\frac{2u^{129}}{129(1-u^2)},\qquad u=\frac{w-1}{w+1}.
$$
Integrate the geometric series for $2/(1-u^2)$ and dominate the tail by its first denominator. With $L=10^{32}$, the score threshold numerator is the floor of $L$ times the lower endpoint of $W\ln2/2-\mathcal L$, minus three. The pass-score rounding error is less than $2/L$. The decoding numerator is the ceiling of $L$ times the upper endpoint of $R_{\rm dec}/\ln2$, plus one. Thus both honest gaps are strict. Substitution in (6) with the same log intervals gives the displayed rate bounds. For C the honest score lower bound and decoding upper bound are computed separately over the full box. No choice depends on knowing the actual perturbation.

The accompanying verifier also reconstructs (2) and its projectors in the rational basis generated by $\sqrt2,\sqrt3,\sqrt5$, using $\sqrt v=\sqrt5/1000$ or $\sqrt3/300$ respectively. It checks the contractions independently of (3), all 48 deterministic assignments, the noncommuting identity (9), the parameter restrictions and the integer protocol constants. Ten intentionally invalid instances must be rejected at specified checks. These are tests of the finite certificates. The dimension-independent implications are proved above.

## 10. Along the family

Let $h=k^{-1/2}$, $v\sim ch$ with $c>0$ fixed. From (3),
$$
 y\sim P_0 h^3,\quad x\sim X_0 h^4,\quad q\sim Q_0 h,\quad
 P_0=c/4,\quad X_0=(2+c^2)/4,\quad Q_0=3c/4.
$$
In particular $y-2x>0$ eventually. Take $\alpha=A_0 h^{1/2}$, $\beta=h^{3/2}$, $g=e=1$, $r=1/4$, where $A_0>0$ is fixed. All size constraints eventually hold since $t=(3/2)A_0^2 h^{-1/2}$. At $z=0$,
$$
 G/2-\mathcal L
 = h^{7/2}\left[\frac{A_0P_0}{2}\ln(3/2)
                 -6A_0^2(2X_0+Q_0)+o(1)\right].
$$
Choose $A_0$ sufficiently small to make the coefficient positive. Write $m=G/2-\mathcal L$ and take $\pi=m/(2K\ln26)$. Then $K=\Theta(h^{-1/2})$, $\pi=\Theta(h^4)$, and the achievable supremum is at least $\pi m/(2\ln2)=\Theta(h^{15/2})$. A fixed smaller fraction absorbs all strict slacks. For each fixed $k$ rational approximations to probabilities and downward approximations to scores preserve the strict gaps by continuity. The exponent in Theorem 1 follows. This is a lower bound with no optimality claim. $\square$

## Primary sources and relation to the proof

* **[A]** [Upper bounds on device-independent quantum key distribution rates and a revised Peres conjecture](https://arxiv.org/pdf/2005.12325), Definition 3 and Conjecture 11, p. 12 for the conjecture. This is the source of the universal question.
* **[M]** [Steering bound entangled states: A counterexample to the stronger Peres conjecture](https://arxiv.org/pdf/1405.0262), equations (16)–(19) of the preprint. See also [V, §10] for the change of parameters and filtering.
* **[V]** [Device-independent quantum key distribution from bound entanglement](https://hexagonmath.org/pdf/2612.10648v1), Hexagon 2612.10648v1, [version record](https://hexagonmath.org/2612.10648v1). Theorem 1 and (16) give the prior witness. Sections 2–4, 7–8 supply the model, family, controller rules and sampling framework adapted here. In particular (16) of the present paper retains the factor estimate inside the proof of [V, (25)]. The comparison of exponents uses [V, §11.1].
* **[I]** [Sandwiched Rényi divergence satisfies data processing inequality](https://arxiv.org/pdf/1306.5920), Theorem 2, for matrix strip interpolation.
* **[D]** [Privacy amplification and decoupling without smoothing](https://arxiv.org/pdf/2105.05342), Theorem 8, for extraction by interpolation.

The public problem is [Physics Commons PC-3715](https://openrsi.foundation/openrsi-physics/commons/p/PC-003715/). The priority comparison is with explicit results in these records. The proof does not assume that the live status label is up to date.

