# Finite keys from two public, outcome-dependent discard lists

## Result and scope

**Yes, for prospective randomized runs.** I give a finite, fixed-length certificate with correctness error at most $2^{-64}$ and abort-weighted secrecy error at most $2^{-64}$, assuming ideal authenticated discussion. It works for sequential quantum devices with arbitrary memory, with no dimension bound or stationarity assumption. It keeps the two independent outcome-dependent coins and Alice's private noisy preprocessing. Section 7 gives numerical parameters. In particular, with independent setting choices,

* a target within $2\cdot10^{-11}$ entrywise of the 20 m frequency model in [Liu et al., Table VII](https://arxiv.org/pdf/2110.01480#page=16) gives $2\cdot10^{13}$ bits from $10^{19}$ trials with $p=.998,\ q=.25$,
* the analogous 80 m target gives $10^{17}$ bits from $10^{24}$ trials with $p=.99995,\ q=.39$,
* an independent-loss model with 87.5% efficiency per arm, a pair in 5% of slots and vacuum otherwise gives $8\cdot10^{10}$ bits from $10^{15}$ trials with the paper's 20 m choices $p=.96,\ q=.13$.

These are sufficient block lengths. In each case an explicit quantum target passes with probability at least $1-2e^{-32}-2^{-64}$ under independent repetitions. Independence of repetitions is used **only for completeness**. The test for secrecy is a linear inequality in actually observed counts, including both discard lists, with no fit or efficiency assumption. The sample sizes can be enormous and the decoder is information-theoretic.

[Liu et al., Phys. Rev. Lett. 129, 050502](https://doi.org/10.1103/PhysRevLett.129.050502) used an asymptotic collective analysis. The [authors' manuscript, Box 1, Tables II and VII and experimental discussion](https://arxiv.org/abs/2110.01480) describes predetermined experimental settings, $2.4\cdot10^8$ trials per setting pair and a least-squares adjustment of the data. I use their numbers as design targets. This proof does **not** extract a key from those records, certify their reported rates, or certify the 220 m target. Even the limiting bound below is negative at their three published parameter pairs. Efficiency by itself implies no DI rate.

The issue raised by [Sandfuchs and Wolf](https://arxiv.org/abs/2306.07364) concerns information about other rounds in public postselection. I accumulate a joint string containing the public announcements, using quantum probability estimation in the sense of [Knill, Zhang and Fu](https://arxiv.org/abs/1806.04553), and pay for their entire ordered sequence. Only fresh settings are external inputs to the accumulation. Sections 2–6 prove the needed inequalities directly. Thus no Markov condition on the public flags is needed. Section 8 compares to the suggested outcome-independent modification.

## 1. Experiment, public data and acceptance rule

Logs are base two except $\ln$. All decimal parameters are exact. Use a fixed number $n$ of rounds. The two labs have trusted random generators, setting interfaces, time slots, classical processing and storage. They have isolated devices supplied in an arbitrary joint state with Eve, who holds arbitrary quantum side information. A round may start with an arbitrary joint operation on the internal memories independent of the new settings. Each box then receives only its local setting. There is no communication between the boxes until both outputs have been fixed. Arbitrary joint memory evolution between rounds is allowed. No information leaves to Eve except the specified public communication. Keep devices isolated permanently or retire them securely. Past private coins and trusted records are not returned to untrusted boxes. One may include a source and all future quantum systems inside the internal memory. In particular this is a closed-device, single-execution guarantee. Eve may process her external register using the whole transcript, which can be deferred to the end.

The fresh pair $J=xy$ has distribution $\pi$ of full support in order $11,12,13,21,22,23$. It is independent of the preceding state. The main schedule I has independent local choices. Two optional schedules require trusted joint sampling and routing of settings, still with no test signal or remote input to either box. For instance after isolation a trusted controller may generate the pairs and communicate them over an authenticated channel inaccessible to the boxes. Public knowledge of the settings by Eve is allowed in this model. No shared secret sampler is needed. All other discussion can wait until all trials end.

Each output is a bit, with no click assigned 1. For $j\ne k=13$, record and publish both outputs, in alphabet order $11,10,01,00$. On $k$, each party always retains 0 and independently retains 1 with probability $p$. Publish **both** discard indicators, 1 denoting discard. Use the same alphabet order for the flags. Only on flag 00, Alice flips her bit privately with probability $q$, obtaining $Y$, and Bob keeps his bit. All coins are fresh and independent. Call the public pair $U$, and let $C$ consist of $U$ together with $Y$ if applicable. Given $J$, at most five values of $C$ are possible. The sequence $C^n$ is equivalent, given $J^n$, to $U^n$ and Alice's retained noisy string $X$. Empty positions can be padded with zeros since the public data locate them.

Fix before the run a reference behavior $t$ with strictly positive entries. It specifies public reference laws $r_j$ equal to the row of $t$ on tests. With $(i,b,c,d)=t_{13}$ in the stated order,

```math
 r_k=(i(1-p)^2,\ (ip+b)(1-p),\ (ip+c)(1-p),\ T),\qquad
 T=ip^2+(b+c)p+d .
```

The numbers $r_j$ specify the price for disclosing data. No assumption about true probabilities is required for soundness.

Define the following Bell numerator for an arbitrary behavior $P$, with $P_{xy}^{ab}=P(ab\mid xy)$,

```math
 W(P)=P_{11}^{00}-P_{12}^{01}-P_{21}^{10}
       -.00495 P_{21}^{01}-1.1111 P_{22}^{00}-10^{-6}.
 \tag{1}
```

Write $w_{ju}$ for the five displayed nonconstant coefficients, zero elsewhere, and $\lambda=.1845,\ \xi=10^{-6}$. Let $h$ denote binary entropy. Use $`h_p,h_q`$ equal to $h(p),h(q)$ or the nonnegative lower roundings in Section 7. Set

```math
 \kappa=p^2(1-h_q)\frac{2}{3\lambda},\qquad
 g_{ju}=
 \begin{cases}
 \kappa\,\pi_k w_{ju}/\pi_j & j\ne k,\\
 \frac{h_p}{1-p}(u_A+u_B)+h_q{\bf1}_{u=00}-\kappa\xi & j=k .
 \end{cases}
 \tag{2}
```

Take $`0<\beta\le .01`$ with $|\beta g_{ju}|\le .1$. Choose scores

```math
 s_{ju}\le g_{ju}-.8\beta g_{ju}^2-9\beta+\log r_j(u).
 \tag{3}
```

Exact downward rounding is specified below. For predetermined integers $m,\ell$ with $`\ell>0`$, pass parameter estimation exactly when the observed counts $N_{ju}$ satisfy

```math
 \boxed{\ \sum_{j,u}N_{ju}s_{ju}\ \ge\
 L=m+65+\ell+65/\beta.\ }
 \tag{4}
```

This uses unselected outcomes on all five test settings. The $13$ raw pairs are never publicly opened. The half-space (4), together with successful reconciliation verification, is the positive-key region. Empirical frequencies need not be nonsignalling. Reference tables and parameters cannot be chosen after seeing the run under this rule.

Alice sends $m$ bits for one-way reconciliation. Bob forms one guess for $X$ or declares failure. After this choice, Alice sends a fresh uniform binary linear hash seed and its 64-bit tag on $X$. Bob reports accept only on a matching tag and successful decoding. Otherwise both abort. Alice and Bob apply an independent public uniformly random binary linear map to $\ell$ bits on their respective strings on acceptance. Random matrices on $n$-bit padded strings suffice for all hashes. Independent public seeds may be drawn even on branches not needing them. There are no other data-dependent messages. Section 7 gives one reconciliation scheme. Collision probability for distinct strings is exactly $2^{-64}$ in verification, proving the correctness claim. All statements are for the authenticated-channel model, before charging for any implementation of authentication.

## 2. A Bell bound for the privately flipped bit

Write $`Y_*`$ for the privately flipped Alice setting-1 bit before any sifting, and $E$ for an arbitrary external quantum reference. I claim

```math
 H(Y_*\mid E)\ \ge\ h(q)+(1-h(q))\,\frac{2W(P)}{3\lambda}.
 \tag{5}
```

We use only $y=1,2$ in this bound. The marginal $`Y_* E`$ is the same on $13$ by locality. The proof uses an entropy expansion and a certified inequality on pairs of qubits. The use of two binary measurements and noisy preprocessing is related to [Woodhead, Acín and Pironio](https://doi.org/10.22331/q-2021-04-26-443). The particular weighted event bound is proved here.

Binary effects can be dilated simultaneously to projections for each party. For example the block matrix with diagonal $M,I-M$ and off-diagonals $\sqrt{M(I-M)}$ is a projection compressing to $M$ on the same embedded subspace for every effect. With two projections, decompose into common invariant spaces of dimension at most two. Indeed diagonalize the compression of the second projection to the range of the first. An eigenvector and its image under the second projection span an invariant space, mutually orthogonal for different orthogonal eigenvectors. The remaining kernel part can be diagonalized separately. One-dimensional blocks can be embedded in two dimensions using diagonal rank-one projections. Both parties' block labels may be given to the reference, and within each pair of blocks the state may be purified into the reference. Discarding those extensions only increases conditional entropy. The original output/reference marginal is reproduced because off-block terms vanish under the partial trace. The right hand side is affine. It therefore suffices to prove (5) on a pure extension of a two-qubit state $\rho$.

Use the basis denoting outcome 1 first, outcome 0 second for setting 1 on each side. Put $Z=\mathrm{diag}(1,1,-1,-1)$ for Alice's sign observable on the pair. Let $\sigma$ be Eve's reduced state and $D$ the difference of her subnormalized states for outcomes 1 and 0. Thus $-\sigma\le D\le\sigma$. With $\delta=1-2q$, the noisy blocks are $(\sigma\pm\delta D)/2$. On the support of $\sigma$ define

```math
 X_t=(\sigma+tI)^{-1/2}D(\sigma+tI)^{-1/2},\qquad
 I_j=\int_0^\infty\mathrm{Tr}(X_t^{2j})\,dt .
```

For $`0<q<1/2`$,

```math
 1-H(Y_*\mid E)=\frac1{\ln 2}\sum_{j\ge1}\frac{\delta^{2j}}{2j}I_j .
 \tag{6}
```

Indeed the left side in nats is the even average of $`\mathrm{Tr}[(\sigma\pm\delta D)\ln(\sigma\pm\delta D)]`$ minus $\mathrm{Tr}(\sigma\ln\sigma)$. Differentiate in $\delta$ using the log resolvent formula. Cyclicity gives the integral of $`\delta\,\mathrm{Tr}[X_t^2(I-\delta^2 X_t^2)^{-1}]`$. Expand and integrate back from zero. The series terms are nonnegative and $`\|X_t\|\le1`$.

Here is the higher-order estimate that keeps the full $1-h(q)$ factor. For $`0<s<1`$ put

```math
 f(s)=\mathrm{Tr}(D-s\sigma)_++\mathrm{Tr}(-D-s\sigma)_+ ,
```

where the trace is of the positive part. By congruence, the number of eigenvalues of $X_t$ above $s$ equals the number of eigenvalues of $D-s\sigma$ above $st$, and similarly for $-X_t$. Integrating the counting function first in $t$ gives

```math
 I_j=2j\int_0^1 s^{2j-2} f(s)\,ds.
```

The function $f$ is convex by the variational formula for positive part and vanishes at 1. Hence $f(s)/(1-s)$ is nonincreasing. Its average under density $2j(2j-1)s^{2j-2}(1-s)$ is at most its average for $j=1$, since the density ratio is increasing. Thus $`(2j-1)I_j\le I_1`$. Applying the scalar binary entropy series to (6) yields

```math
 H(Y_*\mid E)\ge h(q)+(1-h(q))(1-I_1).
 \tag{7}
```

In a Schmidt basis with eigenvalues $a_i$ of $\rho$, $`D_{ij}=\sqrt{a_i a_j}Z_{ji}`$ on the nonzero spectrum. The integral for $I_1$ gives coefficients $`a_i a_j(\ln a_i-\ln a_j)/(a_i-a_j)`$ on $|Z_{ij}|^2$, interpreted by limits. Since $Z^2=I$, subtract these coefficients from $`(a_i+a_j)/2`$ to get $1-I_1$, now including the kernel. For $`z=(a_i-a_j)/(a_i+a_j)`$, the fraction of that latter weight remaining is

```math
 1-(1-z^2)\frac{\mathrm{atanh} z}{z}
 = z^2\int_0^1\frac{1-t^2}{1-t^2z^2}\,dt
 \ \ge\ \frac23\,\frac{z^2}{1-u^2 z^2},\qquad u=.447 .
 \tag{8}
```

This follows by Jensen under density $3(1-t^2)/2$, for which the mean of $t^2$ is $1/5\ge u^2$. Use continuity at $z=0,\pm1$ and omit double zeros.

For any matrix $B$ define the Hermitian operator

```math
 F(B)=\mathrm{Re}[Z,B]-\tfrac{1+u}{2}BB^\dagger
                         -\tfrac{1-u}{2}B^\dagger B,\qquad
 \mathrm{Re}M=(M+M^\dagger)/2 .
```

Here $[Z,B]=ZB-BZ$. Completing squares entrywise in the eigenbasis gives

```math
 \sup_B\mathrm{Tr}\rho F(B)
 =\sum_{ij}\frac{(a_i-a_j)^2 |Z_{ij}|^2}
  {2((1+u)a_i+(1-u)a_j)}
 =\sum_{ij}\frac{a_i+a_j}{2}\frac{z^2}{1-u^2 z^2}|Z_{ij}|^2 .
```

The second equality pairs transposed indices. Consequently $1-I_1\ge(2/3)\mathrm{Tr}\rho F(B)$ for every $B$. The next section supplies $B$ with $\lambda F(B)\succeq\widehat W$, where $\widehat W$ is (1) evaluated on the event projectors and identity. This proves (5) and also $2W/(3\lambda)\le1$.

## 3. Exact certificate over the continuum of measurements

Let $A=B_1=\mathrm{diag}(0,1)$ be the outcome-0 projectors on the two sides in their first settings. Write $C,D'$ for the second-setting outcome-0 projectors. The operator to bound is

```math
 \widehat W=A\otimes B_1-A\otimes(I-D')-(I-C)\otimes B_1
 -.00495 C\otimes(I-B_1)-1.1111 C\otimes D'-\xi I.
```

A phase on each side makes the other projector real with nonnegative off-diagonal, without changing the first projector. Parameterize each by $vv^t/(1+x^2)$, with $v=(x,1)^t$ or $(1,x)^t,\ 0\le x\le1$. This gives four closed charts including commuting cases. Use coordinates $x,y$ and $D_0=(1+x^2)(1+y^2)$.

The following finite computation is part of the proof. On a dyadic box interpolate a real $4\times4$ matrix $B$ bilinearly from four corner values with denominator $10^9$. Check the 25 coefficient matrices of

```math
 D_0(\lambda F(B)-\widehat W)
 \tag{9}
```

in the tensor Bernstein basis of degree $(4,4)$ on the box. Each must be positive definite. Then (9) is positive throughout the closed box since the basis is nonnegative and sums to one. Separate boxes need not agree at shared boundaries.

For reproducibility here is the coefficient computation implemented in the included Python verifier. In local coordinates $s,t\in[0,1]$ omit the binomial factors in $s^i(1-s)^{d-i}t^j(1-t)^{d-j}$. This rescales coefficients by positive numbers and polynomial products become ordinary coefficient convolutions. The entries of $D_0\widehat W$ are biquadratic. For an interval with endpoints $a/d,b/d$ the degree-two polar value for the projector numerator, scaled by $2d^2$, is

```math
 \begin{pmatrix}2ab&(a+b)d\\(a+b)d&2d^2\end{pmatrix}.
```

Swap the diagonal for the other chart. Its trace gives the denominator. For each Bernstein index $k=0,1,2$ sum over ordered endpoint labels $`r,s\in\{0,1\}`$ with $r+s=k$, in each coordinate. This means using the left endpoint twice, the two distinct endpoints in both orders, or the right endpoint twice. Apply the same rule to $F$ on the corresponding corner matrices. Its symmetric polarization averages the two linear terms and replaces $BB^t$ by $`(B_1B_2^t+B_2B_1^t)/2`$, and similarly for $B^tB$. The code scales the latter polar polynomial by $4\cdot1000\cdot10^{18}$. Convolve the denominator with $F$ and the witness numerator with the degree-two representation of 1 in both coordinates, then subtract with the common positive scaling cleared. This is exactly (9).

The verifier starts with each full chart and quarters any failed box. It uses floating-point Newton steps maximizing a shifted log determinant **only to propose** corner integers. They have no authority to certify an inequality. The proof after rounding uses integer operations and the Schur test $`h>0,\ hM-vv^t\succ0`$ for a block matrix with leading entry $h$, off-diagonal $v$ and lower block $M$. The recorded run certified 277, 538, 1207 and 1171 boxes in charts 00, 01, 10 and 11, respectively, for 79,825 positive definite coefficient matrices. The smallest side was $1/512$. The depth guard raises an error if a box remains unproved. Each certificate covers every angle pair in its closed box.

## 4. Joint entropy with both discard lists

Consider a single round with arbitrary prior memory and external quantum reference. In a key round let $R$ be both independent private coins, generated even if the corresponding output is 0. Let $Y$ be the noisy bit or a fixed symbol on discard. For the true behavior write $T_P=\Pr(U=00\mid k)$. From strong subadditivity,

```math
\begin{aligned}
 H(U,Y\mid E,k)
 &\ge H(U\mid E,A_{\rm raw},B_{\rm raw},k)+H(Y\mid E,U,R,k)\\
 &\ge h(p)\big(\Pr(A_{\rm raw}=1\mid k)+\Pr(B_{\rm raw}=1\mid k)\big)\\
 &\quad +p^2 H(Y_*\mid E)+(T_P-p^2)h(q).
\end{aligned}
\tag{10}
```

The first term is exactly coin entropy given the raw outputs. On the coin branch of probability $p^2$ both parties keep regardless of outcome. Here $U=00$ is constant, so the full unconditioned entropy (5) applies. On all remaining kept branches, even revealing the raw bits leaves the independent flip entropy. The coins themselves are never published.

Insert (5) in (10). The first term is the conditional expectation of $`h(p)(u_A+u_B)/(1-p)`$. Decreasing the binary entropies to the roundings is valid since $T_P\ge p^2$ and $2W/(3\lambda)\le1$. The test output pairs have nonnegative conditional entropy. Using the fresh setting distribution to estimate (1) therefore gives

```math
                  H(C\mid JE)\ge {\mathbb E}g_{JU}.
 \tag{11}
```

This is an inequality for the **joint** output $C$. No assertion of independence between the flags and the past, even conditional on Eve, was used.

## 5. From (11) to a finite sequential bound

This section proves a quantum estimation factor and its product rule for the setting model above. For $\alpha=1+\beta$, $b=\beta/(2\alpha)$, set

```math
 Q_\alpha(S\mid \tau)=\mathrm{Tr}(\tau^{-b}S\tau^{-b})^\alpha
```

with inverses restricted to support. For a normalized trial let $S_{c|j}$ be the subnormalized reference blocks conditional on the input. Their sum over $c$ is $\tau$, the pre-trial reference state, for **each** $j$. Define

```math
 a_{ju}=2^{\beta(g_{ju}-.8\beta g_{ju}^2-9\beta)} .
```

We prove

```math
 \sum_{j,c}\pi_j a_{ju} Q_\alpha(S_{c|j}\mid\tau)\le1 .
 \tag{12}
```

First $Q_\alpha(S\mid\tau)\le\mathrm{Tr}S^\alpha\tau^{-\beta}$ by the [Araki–Lieb–Thirring trace inequality](https://arxiv.org/abs/math/0701129). For this case one can apply the three-lines theorem to $S^{\alpha z/2}\tau^{-\beta z/2}$, interpolating the operator norm at real part 0 and Hilbert–Schmidt norm at real part 1, at $z=1/\alpha$. Explicitly, test against the singular vectors at that point with dual singular weights $`d_i\ge0,\ \sum d_i^{2\alpha/(2\alpha-1)}=1`$. Use analytic weights $d_i^{(2\alpha/(2\alpha-1))(1-z/2)}$, which have unit trace norm and unit Hilbert–Schmidt norm on the respective boundaries. This gives the Schatten $2\alpha$-norm bound, and taking power $2\alpha$ gives the claim.

For each $j,c$ let $`s_i,t_l`$ be the eigenvalues of $S_{c|j},\tau$ in respective eigenbases. Sample indices with masses $`\pi_j s_i|\langle i|l\rangle|^2`$, omitting zero masses. Let $`V=\ln(s_i/t_l)`$ and $G=g_{ju}$. These masses sum to one. Then

```math
 {\mathbb E}V=-(\ln2)H(C\mid JE),\qquad
 {\mathbb E}e^V\le1,\qquad {\mathbb E}e^{-V}\le5.
```

Indeed $S\tau^{-1}S\le S$ for $0\le S\le\tau$, and for the last inequality each $c$ contributes at most $\mathrm{Tr}\tau$ at fixed $j$.

The left side of (12) is bounded by

```math
 e^{-9(\ln2)\beta^2}
 \left({\mathbb E}e^{2\beta(\ln2)(G-.8\beta G^2)}
             {\mathbb E}e^{2\beta V}\right)^{1/2}
 \tag{13}
```

by Cauchy–Schwarz. For $|x|\le .14$, the log series gives
$\ln(1+x)\ge x-x^2(1/2+.14/(3\cdot.86))$.
Taking $x=2\beta(\ln2)G$, using $`\ln2<.7`$, the first expectation in (13) is at most $1+2\beta(\ln2){\mathbb E}G$. Also

```math
 {\mathbb E}[V^2e^{2\beta\max(V,0)}]
 \le \frac{4}{.98^2 e^2}{\mathbb E}(e^V+e^{-V})<4,
```

by maximizing $t^2e^{-.98t}$ on $t\ge0$. Taylor's bound therefore gives the second expectation at most $1+2\beta{\mathbb E}V+8\beta^2$. Apply $1+x\le e^x$ to both and use (11) and $`9\ln2>4`$. This proves (12).

**Product rule.** Fix a history of inputs and full $C$'s. Let $\omega$ be its subnormalized state on internal memory and Eve, omitting input probabilities, with Eve marginal $S$. Keep $\tau$ equal to the initial normalized Eve marginal throughout. Put $M=\tau^{-b}S\tau^{-b}$, $v=\mathrm{Tr}M^\alpha$. Ignore zero branches. Filter Eve mathematically by $M^{\beta/2}\tau^{-b}$ and divide the resulting state by $v$. Its Eve marginal is $M^\alpha/v$. The next trial with this state is admissible since the setting is fresh, the filter acts only on the external reference, and the device acts locally within the round. For a child with original Eve block $S'$, the filtered conditional block is
$M^{\beta/2}\tau^{-b}S'\tau^{-b}M^{\beta/2}/v$.
Its power relative to $M^\alpha/v$ is $Q_\alpha(S'\mid\tau)/v$ by cancellation, since $0\le S'\le S$. Thus (12) says that the weighted sum of child powers is at most the parent power. Induction gives

```math
 \sum_{j^n,c^n}\pi^n(j^n)\prod_i a_{j_i u_i}\,
       Q_\alpha(S_{c^n|j^n}\mid\tau)\le1 .
 \tag{14}
```

All classical postprocessing coins may be drawn in the corresponding trial and stored without feedback. This virtual timing is equivalent to delayed processing. The argument permits arbitrary entanglement and dependence on histories.

## 6. Public leakage, extraction and composable error

Use a normalized reference state $\Sigma_0$ on the public inputs, the public pairs and Eve with blocks $`\pi^n(j^n)\prod_i r_{j_i}(u_i)\tau`$. For any passing sequence, (3)–(4) imply

```math
 \prod_i a_{j_i u_i}\ \ge\ 2^{\beta L}\prod_i r_{j_i}(u_i)^{-\beta}.
```

Since $`Q_\alpha(dS\mid e\tau)=d^\alpha e^{-\beta}Q_\alpha(S\mid\tau)`$, (14) bounds the power of the **subnormalized** passing state of $X$ against $\Sigma_0$ by $2^{-\beta L}$, summed over $X$. This uses the bijection between $C^n$ and $(U^n,X)$ given the inputs. The actual public transcript may have arbitrary correlations. The product reference is a mathematical choice of denominator, never an independence assumption on that transcript.

Extend the reference by the actual independent seed laws and uniform strings of lengths $m,64$ for Alice's two messages. Given $X$, settings, flags and seeds the messages are deterministic. Thus at fixed seeds the power increases by exactly $2^{\beta(m+64)}$. Restricting to successful decoding verification can only decrease it, since each new positive block is dominated by its old block and trace of a positive power is eigenvalue-monotone. The accept bit is fixed on this branch. Call the resulting reference $\Sigma$ and accepted blocks $R_x$, including all public information before extraction. We have

```math
 v_*=\sum_x Q_\alpha(R_x\mid\Sigma)\le2^{-\beta(L-m-64)} .
 \tag{15}
```

Any Eve processing of her register controlled by the transcript can be applied afterward by contractivity.

For clarity, the following is a direct interpolation proof of the hashing estimate used here, related to [Dupuis, Privacy amplification and decoupling without smoothing](https://arxiv.org/abs/2105.05342). For a random linear hash $h$ with $d=2^\ell$ outputs let

```math
 (\mathcal D_h A)_z=\sum_x({\bf1}_{h(x)=z}-1/d)A_x .
```

This has direct-sum trace norm at most $`2\sum_x\|A_x\|_1`$. Its expected squared direct-sum Hilbert–Schmidt norm is at most $`\sum_x\|A_x\|_2^2`$, by exact collision probability $1/d$ on distinct inputs, also for complex matrices.

Suppose $`v_*>0`$ and let $`B_x=\Sigma^{-b}R_x\Sigma^{-b}/v_*^{1/\alpha}`$. On $0\le\mathrm{Re}w\le1$ interpolate

```math
 A_x(w)=\Sigma^{w/4}B_x^{\alpha(1-w/2)}\Sigma^{w/4}
```

on supports. Pair each output block with a fixed norm-one test matrix depending on $h,z$, sum the traces and average over $h$. At real part zero the modulus is at most 2 since $`\sum_x\mathrm{Tr}B_x^\alpha=1`$. At real part one the outer factors can be transferred onto each test matrix, giving Hilbert–Schmidt norm at most one by Schatten Hölder and $\mathrm{Tr}\Sigma=1$. The inner blocks have total squared Hilbert–Schmidt norm one, so Cauchy–Schwarz and the hash identity give a bound $\sqrt d$. At $w=2\beta/\alpha$ the interpoland is $`R_x/v_*^{1/\alpha}`$. Choosing the trace norm tests at this point and using the three-lines theorem gives

```math
 \tfrac12{\mathbb E}_h\|\mathcal D_h R\|_1
 \le d^{\beta/\alpha}v_*^{1/\alpha}
 \le 2^{-\beta(L-m-64-\ell)/\alpha}\le 2^{-64}.
```

The zero case is immediate. The last step uses $(65+\beta)/(1+\beta)\ge64$ for our $\beta$. The left side is precisely the accepted-branch trace distance of Alice's key from uniform independent of Eve and the full transcript including the extraction seed, weighted by acceptance probability. Replacing Bob's key by Alice's costs at most $2^{-64}$ more by correctness. On abort use the same transcript and no keys in the ideal system. This proves a joint composable distance at most $2^{-63}$.

The proof above is for arbitrary finite dimensions. It extends to normal states and channels in the spatial tensor product model by approximation for fixed $n$. Truncate the initial systems with finite-rank local projections, replacing outside components by fixed states via channels. Such truncations converge in trace norm on a fixed trace-class state, by finite-rank approximation and the vanishing tail probability. Insert the same kind of compression after each internal step, including before the local measurements if the preceding internal map enlarges the systems. For finitely many classical histories choose projections approximating all the ideal intermediate states at each step, with arbitrarily small summed error. The compressed maps restricted to finite inputs and finite outputs are finite-dimensional channels or instruments. Local truncations preserve within-round locality. A telescoping trace-norm bound by contractivity, then continuity of the subnormalized security criterion, gives the extension. The proof requires no commuting-operator-model claim.

## 7. Positive finite regions and honest completeness

### Targets

For exact reconstruction, use the following compact form of the adjusted experimental design targets. All entries are in units of $10^{-13}$. The two Alice marginals $a_x=P(0\mid x)$ are taken from $y=1$, the three Bob marginals $b_y=P(0\mid y)$ from $x=1$, and the six $c_{xy}=P(00\mid xy)$ from the indicated rows of [Liu et al., Table VII](https://arxiv.org/pdf/2110.01480#page=16). Complete each row by

```math
 (1-a_x-b_y+c_{xy},\, b_y-c_{xy},\,a_x-c_{xy},\,c_{xy}).
```

| Distance | $`a_1,a_2`$ | $`b_1,b_2,b_3`$ |
|---|---|---|
| 20 m | 43379264000, 142784180666 | 51368291750, 83586125250, 44072291400 |
| 80 m | 36804666684, 120889236100 | 44276104150, 70921354125, 37386895850 |
| 220 m | 43421750000, 140855013900 | 51744250000, 83217270850, 43326312500 |

| Distance | $`c_{11},c_{12},c_{13}`$ | $`c_{21},c_{22},c_{23}`$ |
|---|---|---|
| 20 m | 34595861375, 34517152875, 36990757000 | 42638694458, 1526798958, 22619194333 |
| 80 m | 29437385417, 29099197904, 31300572942 | 36371586825, 1362149287, 19048274300 |
| 220 m | 34164979150, 33570343775, 36441343750 | 42037569450, 3214975725, 21537371550 |

This correction enforces normalization and nonsignalling, moving no entry by more than $2\cdot10^{-11}$. The 220 m row is only for comparison. The verifier checks the correction against the source decimals.

For a qubit example define $`Q(r,s_1,s_2,t_1,t_2,t_3)`$ by the state proportional to $|00\rangle+r|11\rangle$ and click projectors onto the normalized vectors proportional to $(s_x,1)$ and $(t_y,1)$ in this state basis. With independent detection efficiency $\eta$ and pair probability $\mu$, the probabilities to insert in the row rule are

```math
 a_x=\mu\eta\frac{s_x^2+r^2}{(1+r^2)(1+s_x^2)},\quad
 b_y=\mu\eta\frac{t_y^2+r^2}{(1+r^2)(1+t_y^2)},\quad
 c_{xy}=\mu\eta^2\frac{(s_xt_y+r)^2}{(1+r^2)(1+s_x^2)(1+t_y^2)} .
```

The remaining slots give 11. Both **pair** and **weak** use $(-.27,-.02,.66,-.13,.36,.01)$ and $\eta=7/8$, with $\mu=1$ and $1/20$, respectively. This is an ideal loss model with no dark counts or multipair emission. It is separate from the tabulated targets.

Here is also a constructive quantum check on the adjusted 20 m and 80 m behaviors themselves. Subtract .033 times $Q(-.25,0,.68,-.2,.37,0)$ with $\eta=\mu=1$. For each $y$ and fixed Bob value $b$ in the residual subdistribution, call the common mass $m_b$ and the masses for $A_1=0$ and $A_2=0$ respectively $`l_b,r_b`$. In a joint classical extension, the mass of both Alice zeros with this $b$ can be any number in

```math
 [\max(0,l_b+r_b-m_b),\ \min(l_b,r_b)] .
```

The verifier checks residual positivity and that the three intervals obtained by summing over $b$ for each $y$ have common interior. Pick one common total and split it for each $y$. The pair $`(A_1,A_2)`$ now has the same distribution for each $y$, because the Alice marginals and joint-zero mass fix it. Glue the three extensions by drawing the Bob values conditionally independently given that pair. This proves the residual local, so the targets are exact convex mixtures of quantum behaviors. No physical model of the original apparatus is inferred from this construction.

### Protocol parameters

Use the following laws with parameter $g_0$, in setting order from Section 1.

* I uses the product of $`(1-g_0,g_0)`$ and $`(g_0,g_0,1-2g_0)`$.
* J uses $g_0$ at each nonkey pair and $1-5g_0$ at the key pair.
* B uses $`(40g_0,20g_0,1-77g_0,12g_0,4g_0,g_0)`$.

J and B are optional joint-input variants with the same outcome-dependent sifting. Each row is a separate, precommitted protocol. The last two columns fix integer lengths by multiplication by $n$.

| Target | Law | $g_0$ | $p$ | $q$ | $n$ | $\beta$ | $m/n$ | $\ell/n$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 20 m | I | 3e-5 | .998 | .25 | 1e19 | 3e-12 | .80894008 | 2e-6 |
| 80 m | I | 1e-6 | .99995 | .39 | 1e24 | 2e-15 | .964850642 | 1e-7 |
| pair | I | .0017 | .96 | .13 | 1e13 | 3e-8 | .54028 | .001 |
| weak | I | .0006 | .96 | .13 | 1e15 | 4e-9 | .514285 | .00008 |
| 20 m | J | 1e-5 | .998 | .25 | 1e16 | 5e-9 | .8089726 | 5e-6 |
| 80 m | J | 4e-7 | .99995 | .39 | 1e19 | 2e-10 | .96485161 | 1e-7 |
| pair | B | .00006 | .99 | .1 | 1440000000 | 1e-5 | .4922 | .0025 |
| pair | J | .0005 | .96 | .13 | 1e11 | 1e-6 | .54175 | .002 |
| weak | J | .0003 | .96 | .13 | 1e13 | 4e-7 | .51445 | .00005 |

For the numerical prescription put $[x]=10^{-18}\lfloor 10^{18}x\rfloor$. For a probability $`x>0`$, multiply by $2^k$ until $`1\le 2^kx<2`$. At $v=2^kx$ or 2 use $z=(v-1)/(v+1)$ and enclose $\ln v$ between

```math
 B(v)=2\sum_{j=0}^{23}z^{2j+1}/(2j+1)
 \quad\text{and}\quad
 B^+(v)=B(v)+2z^{49}/(49(1-z^2)).
```

This is the geometric tail bound. Take $`b(x)=[B(2^kx)/B^+(2)-k]`$. The verifier checks $0\le\log x-b(x)\le 2\cdot10^{-18}$ for all uses by reversing the endpoint choices for an upper bound. Use

```math
 h_x=[-xb(x)-(1-x)b(1-x)-2\cdot10^{-18}]
```

for $x=p,q$. Take equality in (3) with $b$ in place of log, then apply $[\cdot]$. These are fixed rational scores. In particular, at the 20 m target under I, mean score $0.808947802836$ exceeds the cutoff per trial $0.808944246667$, and at 80 m under I the comparison is $`0.964850883323>0.964850774500`$ (rounded for display). A neighborhood in empirical joint frequencies is thus admitted. For example, writing $`P^*_{ju}=\pi_jr_j(u)`$ and $`\bar s=\sum P^*_{ju}s_{ju}`$, the entire simplex neighborhood

```math
 \sum_{ju}|N_{ju}/n-P^*_{ju}| < (\bar s-L/n)/\max_{ju}|s_{ju}|
```

passes (4). The half-space is generally much larger.

### Reconciliation and completeness calculation

Alice's reconciliation message is a random binary linear hash of $X$ to $m$ bits, with an independent public seed. For Bob's two possible retained outcomes $1,0$ the unnormalized joint weights of the original Alice outcomes $1,0$ are, respectively, $(ip^2,cp)$ and $(bp,d)$ from Section 1. For each such pair $(a,b')$, the noisy weights are $a(1-q)+b'q,\ b'(1-q)+aq$. For a candidate value with noisy weight $z$, assign cost $-b(z/(a+b'))$ using the rounded logarithm above. Other slots contribute zero. Bob searches the strings whose total cost is at most $m-64$, outputting the unique hash match or failing. There are at most $2^{m-64}$ candidates because each has reference conditional probability at least $2^{-(m-64)}$ under the product decoder law. If the true string is among them, the collision failure probability is at most $2^{-64}$. Neither the search nor the proof uses a claimed efficient capacity-achieving code.

For independent repetitions at a target, the score distribution has masses $`\pi_jr_j(u)`$ at $s_{ju}$. The decoder cost distribution places mass $\pi_k z$ at each displayed cost and the remainder at zero. For each law compute mean $M$, variance $V$ and largest absolute centered value $B$. For scores take $\Delta=M-L/n$ and for costs take $\Delta=(m-64)/n-M$. The verifier checks, in every case,

```math
 \Delta>0,\qquad \frac{n\Delta^2}{2(V+B\Delta/3)}\ge32.
```

The one-sided Bernstein bound is $e^{-32}$ or smaller for each failure. Indeed for a centered variable bounded in magnitude by $B$, its exponential moment for $`0\le t<3/B`$ is at most $`\exp(Vt^2/[2(1-tB/3)])`$ by the series and $j!\ge2\cdot3^{j-2}$ for $j\ge2$. Apply to either sign, multiply over trials and use $t=\Delta/(V+B\Delta/3)$. A union bound proves the stated completeness. In particular (4) does not rely on a vanishingly rare lucky sequence.

## 8. Comparison and reproduction

For comparison let $D_p$ be the unrounded expected decoding cost per key-setting trial, including zero on discard, and put $G=2W(t)/(3\lambda)$. Taking the test fraction to zero, the penalty parameter to zero sufficiently faster than the least test probability, and $n\beta$ to infinity, the unrounded expression from this proof approaches

```math
 R_{\rm sift}=T h(q)+p^2(1-h(q))G-D_p
       -\big[H(r_k)-(2i+b+c)h(p)\big].
```

The bracket is the mutual information between the **raw pair** and its two flags at the design target. The formula is a limit of certified bounds under independent honest repetitions, with vanishing slack and sufficiently large blocks. For example take the probabilities first fixed, then let $n$ grow and $\beta$ decrease, then reduce the test fraction. It does not give a converse. In a modified experiment retaining with an independent public coin of probability $T$, a direct version of (10) adds $h(T)$ for that coin, exactly canceled in the limit by its public cost. The same proof gives

```math
 R_{\rm ind}=T[h(q)+(1-h(q))G-D_1].
```

Here are the limiting bounds in bits per key-setting trial, rounded to 12 places.

| Target | $p,q$ | Outcome-dependent | Independent at equal $T$ | Independent minus outcome-dependent |
|---|---|---:|---:|---:|
| 20 m | .998, .25 | .000017696841 | .000044987631 | .000027290790 |
| 80 m | .99995, .39 | .000000519154 | .000001061453 | .000000542299 |
| weak | .96, .13 | .000303158107 | .000711755875 | .000408597768 |

The comparison is between two lower bounds. It establishes no optimality or necessity of sifting. At the published Table II choices the same outcome-dependent expression is about $-.0006512,-.0008334,-.0001259$ at 20, 80 and 220 m. This explains the different prospective parameters and limits the claim relative to the [proposal](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14960). The shortest example, 3,600,000 bits in 1,440,000,000 trials, uses **pair** with law B and different settings and statistics from the historical experiment.

Run the accompanying verifier with Python 3, for example `python3 -I -B -S verify_all.py`. It uses only the standard library, rejects optimized execution, and contains the source decimals. It regenerates the matrix witnesses, verifies the exact covering and quantum realizations, and checks the finite inequalities with rational arithmetic. It rejects a zero witness and an excessive key length as controls. Floating-point search can affect the subdivision count across platforms. Acceptance always requires the integer certificate. Displayed rounded rates and means use floating point only for formatting. The captured stdout accompanies the proof.
