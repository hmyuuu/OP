# PC-14816 · Continuity of two-way private capacity

**Partial Result** · Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Scope and results

Write $K=K_D$, $P=P_{\leftrightarrow}$, $E=E_D$ and $Q=Q_{\leftrightarrow}$.
Use bits, trace distance $T=\|\cdot\|_1/2$ and channel distance
$\epsilon=\|\mathcal M-\mathcal N\|_\diamond/2$.
The notation $D(\rho\Vert\sigma)$ means quantum relative entropy $\operatorname{Tr}\rho(\log_2\rho-\log_2\sigma)$ with value $+\infty$ outside support inclusion. In each case $d$ is the smaller local dimension (input and output dimensions for channels).
All dimensions are finite and fixed when taking a continuity limit.

1. **All zero points.** If $K(\sigma)=0$ then
   $$
   K(\rho)\le 2B_d(T(\rho,\sigma)),\qquad
   B_d(x)=\begin{cases}
   x\log d-(1-x)\log(1-x)&0\le x\le 1-1/d,\\
   \log(1+dx)&1-1/d\le x\le1.
   \end{cases}                                      \tag{1}
   $$
   The same bound holds for $P(\mathcal M)$ if $P(\mathcal N)=0$, with $x=\epsilon$.
   In particular the bound is at most $2x\log(ed)$. This is linear at the origin, with optimal order in distance and logarithmic dimension dependence. Full-rank references admit quadratic bounds. Section 2 also gives a finite adaptive converse.
2. **Positive key.** In each affine space the discontinuities in the full-rank region lie in countably many Lipschitz graphs of codimension one. On every ray from white noise, all but countably many interior points are continuous against *all* perturbations. The possible jumps obey a summable bound. Section 4 gives an explicit interval of PPT states and channels of positive key to which this applies, and bounds the possible jump even at the undiluted endpoint.
3. **Exact remaining question.** In Section 5 we prove that a positive answer in all dimensions is equivalent to
   $$
   \inf_{m\ge1}\frac{K(\rho^{\otimes m}\otimes\Phi_2)}{m}
          =K(\rho)                                    \tag{2}
   $$
   for every fixed $\rho$ with $E(\rho)=0<K(\rho)$.
   Here $\Phi_s$ denotes a maximally entangled state of Schmidt rank $s$. The infimum is a limit. Its excess over $K$ is precisely the upper jump at $\rho\otimes|00\rangle\langle00|$ with **one extra qubit per party**. Every term in the infimum is continuous with an explicit modulus. We also give a uniform version and a necessary failure of an exponential converse for any counterexample.

We do not prove (2) in general or exhibit a violation. The zero-key test ceiling also appears in a related submission [C]. We give a short independent derivation from [PH], then use a separable majorant to remove the small-distance logarithm. No novelty is claimed for the overlapping zero-key ceiling or for the qualitative zero-point implication alone.

## 1. Operational ingredients

We use the following prior theorems, with their hypotheses explicit. The proofs below do not assume additivity of key across different states, convexity of the zero-key set or a general strong converse.

* The private-state formulation of [SW, Section 6.1 and Appendix A.3] retains both local laboratories, including local purifications. In the authenticated public communication model with all environments and transcript available to Eve, the rates in the question are exactly the rates of producing states approaching private states in trace distance. The key registers have equal dimension $M$, and the two shields may have arbitrary finite dimensions varying with blocklength. The target is a controlled-unitary conjugate of $\Phi_M\otimes\eta$, with a joint unitary $U_i$ on the shields in key block $ii$. Its privacy projector is
  $$
  \Pi_M=\frac1M\sum_{i,j}|ii\rangle\langle jj|\otimes U_i U_j^\dagger.
  $$
  It accepts with probability one on the target and at least $1-\eta_0$ at trace distance $\eta_0$. No local implementation of the projector is required.
* By [SW, Theorems 3.1 and 6.2], for a channel $\mathcal N:A\to B$,
  $$
  P(\mathcal N)=\sup_{\psi_{RA}} K((\mathrm{id}\otimes\mathcal N)\psi),\qquad
  Q(\mathcal N)=\sup_{\psi_{RA}} E((\mathrm{id}\otimes\mathcal N)\psi), \tag{3}
  $$
  for pure inputs with $R\simeq A$. For any such input the two channel outputs have distance at most $\epsilon$. We use lower semicontinuity of $K,P$ [SW, Appendix A and Section 6.4] and continuity at positive $Q$ [SW, Corollary 6.3].
* The one-way coding theorem [DW] gives an achievable rate $H(X|E)-H(X|Y)$ after local measurements with classical outputs $X,Y$, including any public messages in Eve's information and available to both parties. We use standard finite-dimensional entropy facts, including data processing for relative entropy, strong subadditivity and the purification characterization of fidelity.
* The state conversion theorem [SS, Lemma 2.1 and (51), as stated in SW (6.25)–(6.26)] is used only in Section 5. For $x=T(\rho,\sigma)<1/16$ either state can be converted by LOCC to the other, with vanishing trace error on the whole block, from $n+o(n)$ copies into $n+o(n)$ copies with at most $nb_d(x)+o(n)$ ebits, where
  $$
    b_d(x)=4\sqrt{x}\log d+4h_2(\sqrt{x}).
  $$
  Here $h_2$ is binary entropy. This deterministic asymptotic rate statement allows ordinary rounding and padding.

Operationally, $K$ cannot increase under deterministic LOCC, and $K(\rho^{\otimes l})=lK(\rho)$ by grouping or dropping fewer than $l$ copies. Running two independent protocols in parallel gives superadditivity on products. One finite success branch with positive probability and a positive-key output suffices for positive input key. Repeat on independent blocks and keep a fixed number slightly below the expected successes, aborting on the vanishing lower tail. These arguments also apply to a fixed finite channel protocol repeated independently.

For completeness, a separable state passes any privacy projector with probability at most $1/M$. For local pure vectors $\sum_i |i\rangle a_i$ and $\sum_i |i\rangle b_i$, the probability is
$M^{-1}\|\sum_i U_i^\dagger(a_i\otimes b_i)\|^2\le M^{-1}$
by Cauchy–Schwarz. Use convexity for mixtures. For any state $\rho$ and separable $\tau$ this gives
$$
 K(\rho)\le D(\rho\Vert\tau).                            \tag{4}
$$
Indeed apply the same LOCC map and binary test to the two tensor powers. If the first acceptance is $q$, then $nD\ge q\log M-h_2(q)$. Let $q\to1$. This also proves $K(\Phi_s)=\log s$ using the classical diagonal comparison state. Teleportation of the smaller system gives $K,P\le\log d$, since one may locally prepare the state or simulate the channel and teleport the input or output.

## 2. A converse at every zero point

### 2.1 A two-label inequality

Let $\xi$ be an arbitrary zero-key state in key and shield coordinates and put
$p_{ij}=\operatorname{Tr}\xi_{ij,ij}$, $C_{ij}=\|\xi_{ii,jj}\|_1$, $p=\sum_i p_{ii}$.
We claim
$$
 C_{ij}^4\le p_{ii}p_{jj}p_{ij}p_{ji}\quad(i\ne j).       \tag{5}
$$
Project both key registers onto the two labels. In the order $ii,ij,ji,jj$ denote the unnormalized diagonal masses by $a,b,c,f$ and write $z=C_{ij}$. If $af=0$, positivity gives $z=0$ by Cauchy–Schwarz on a purification. Otherwise, diagonal local filtering with amplitudes $(u,1),(v,1)$ makes the good masses equal when $uv=\sqrt{f/a}$. Make the two bad masses equal by choosing $u/v=\sqrt{c/b}$ if $bc>0$. An overall rescaling makes both filters contractions. Call agreement good and disagreement bad. The ratio of bad to good total mass is then $r=\sqrt{bc/(af)}$, and the coherence divided by either good mass is $s=z/\sqrt{af}$. If a bad mass is zero, fix the good product and take a finite ratio making the bad-to-good ratio arbitrarily small.

Here is the recurrence argument underlying [PH, Propositions 1–2]. If $s^2>r$, we can distill. With equal good masses, purify the state and measure the labels. The two normalized conditional Eve states on agreement have root fidelity $s$ by Uhlmann's theorem and trace-norm duality on the joint shield. Symmetrize by a public simultaneous bit flip, retaining the coin. This gives uniform labels on agreement and disagreement. The two good Eve states still have root fidelity $s$, since each coin value just swaps the pair with equal weights.

On $l$ independent copies Alice masks her string by one fresh uniform bit repeated $l$ times and publishes the masked string. Bob accepts if it differs from his string by a constant bit and takes that bit as his estimate. The two accepted cases are all agreements and all disagreements. Their conditional error probability is $e_l=r^l/(1+r^l)$. On the good case and given the public string the two equiprobable Eve states have root fidelity $s^l$. Giving Eve purifications realizing this overlap can only reduce the conditional entropy. The binary pure-state mixture has eigenvalues $(1\pm s^l)/2$. Giving Eve also the case label and dropping the nonnegative bad-case entropy, [DW] therefore gives at least
$$
 (1-e_l)\left[1-h_2((1+s^l)/2)\right]-h_2(e_l)
 \ge \frac{(1-e_l)s^{2l}}{2\ln 2}-h_2(e_l)
$$
bits per accepted block. The inequality follows by twice differentiating in $s^l$. For $0<r<s^2\le1$, $h_2(e_l)=O(lr^l)$, so a finite $l$ gives positive rate. For $r=0<s^2$ this already holds at $l=1$. Acceptance and filtering both have positive probability. Consequently zero key forces $s^2\le r$, proving (5) including zero masses.

There is also an exact positivity criterion here. If (5) holds on every finite LOCC output from every power of a fixed source then that source has zero key, by the test bound below. Necessity follows by repetition. No restriction on shields enters this criterion.

### 2.2 From pairs to a privacy test

Using (5) and Cauchy–Schwarz on ordered pairs,
$$
 M q:= M\operatorname{Tr}\Pi_M\xi
 \le p+\sum_{i\ne j} C_{ij}
 \le p+\sqrt{(M-1)p(1-p)}.                            \tag{6}
$$
In fact the two sums inside the square root are bounded using
$\sum_{i\ne j}\sqrt{p_{ii}p_{jj}}\le(M-1)p$ and
$\sum_{i\ne j}\sqrt{p_{ij}p_{ji}}\le1-p$.
Apply (6) to $l$ copies with the product test, which is a privacy test of size $M^l$. Its acceptance and agreement probabilities are $q^l,p^l$. Thus
$(Mq)^l\le p^l+(Mp)^{l/2}\le2(Mp)^{l/2}$. Taking roots yields
$$
 q\le\sqrt{p/M}.                                      \tag{7}
$$
If $p=1$, (6) gives $q\le1/M$. The same bound (7) was announced by [C] using bucketing. Here (5) also retains the individual crossed probabilities.

The binary argument for (4) now gives
$$
 K(\rho)\le 2D(\rho\Vert\sigma)\qquad(K(\sigma)=0).     \tag{8}
$$
Every output under the reference is zero-key by repetition. We only tensor identical reference states. In particular we can apply (8) to blocks and infimize over zero-key block references.

For a finite protocol using $n$ copies of $\rho$, initial $\Phi_k$ and output test size $M$, if $\rho\le c\sigma$ and $K(\sigma)=0$, then
$$
 q\le k c^n/\sqrt M.                                  \tag{9}
$$
Indeed replace $\Phi_k$ by its dephased separable version times $k$, which dominates it. All maps preserve positive order. The same proof works for an adaptive channel protocol with $P(\mathcal N)=0$ when $c\mathcal N-\mathcal M$ is completely positive. The comparison output is zero-key, since otherwise the parties could repeat the whole finite channel circuit and distill. Positive order propagates through each memory-assisted use by complete positivity. These statements apply to deterministic completed protocols, with abort branches included. They persist under limits with fixed finite output by continuity of the test.

For normalized Choi states $J$, put $u=\|J_{\mathcal M}-J_{\mathcal N}\|_\infty\le\epsilon$, using tracelessness. In dimensions $a,b$ the depolarizing channel $\mathcal D$ has Choi state $I/(ab)$. The channel
$(\mathcal N+abu\mathcal D)/(1+abu)$ is simulable with one call to $\mathcal N$ by public randomization. Its Choi state times $c=1+abu$ dominates $J_{\mathcal M}$, giving (9) with this $c$. In particular rates strictly above $2\log c$ have exponentially small privacy acceptance for $\log k=o(n)$. This extends the exponential rate threshold of [DBH, Theorem S17(b)] to all zero points, with a weaker finite prefactor. For states, $c=1+dx$ works by the majorant below. In particular an initial $o(n)$ ebits cannot raise a zero rate.

### 2.3 A linear estimate with logarithmic dimension dependence

Let $x=T(\rho,\sigma)>0$, $G=(\rho-\sigma)_+/x$.
There is a separable density operator $S$ with $G\le d S$. For each pure component $|v\rangle=\sum_i\sqrt{p_i}|a_i b_i\rangle$ take its Schmidt diagonal. Cauchy–Schwarz gives domination with factor the Schmidt rank, and averaging gives the claim. For $0<z\le1$ set
$$
 \tau_z=\frac{\sigma+zdx S}{1+zdx},\qquad
 (1+zdx)\tau_z\ge(1-z)\sigma+z\rho.
$$
If $K(\sigma)=0$ then $K(\tau_z)=0$ by local preparation and forgetting a public coin. This also supplies the state version of (9) at $z=1$.

We include the skew-divergence estimate [A, Theorem 4] for clarity. With natural logs put $W_t=t\rho+(1-t)\sigma$ on the joint support. For $0<t<1$ the derivative of the log is the positive self-adjoint linear map
$L_W(H)=\int_0^\infty(W+uI)^{-1}H(W+uI)^{-1}du$, with $L_W(W)=I$, from the scalar integral formula for log. Hence
$$
 \frac{d}{dt}\operatorname{Tr}\rho\ln W_t
 =\operatorname{Tr}L_{W_t}(\rho)(\rho-\sigma)
 \le x/t,
$$
since $0\le L_{W_t}(\rho)\le I/t$. The limit of the trace at 1 is $\operatorname{Tr}\rho\ln\rho$, by nonnegativity of relative entropy and $W_t\ge t\rho$ with operator monotonicity of log (regularize at zero). Integrate from $z$ to 1. Applying log monotonicity once more gives
$$
 D(\rho\Vert\tau_z)\le x\log(1/z)+\log(1+zdx).          \tag{10}
$$
The derivative in $z$ of the right side has the sign of $d(1-x)z-1$. Taking $z=1/[d(1-x)]$ when feasible and $z=1$ otherwise gives (1) by (8). For $x=0$ use the hypothesis directly. The minimum is nondecreasing in $x$ since every candidate is. Even the fixed choice $z=1/d$ gives $x\log d+\log(1+x)\le x\log(ed)$. Equation (3) transfers these bounds to all zero-key channels, without changing $d$.

### 2.4 Quadratic estimates and lower examples

Write $H=\rho-\sigma$, and suppose $\rho$ is supported on $\operatorname{supp}\sigma$. Inverses below act on that support. Jensen's inequality for log with weights $r_i|\langle i|j\rangle|^2$ in eigenbases of $\rho,\sigma$ and arguments $r_i/s_j$ on nonzero weights gives
$$
 D(\rho\Vert\sigma)\le\log\operatorname{Tr}\rho^2\sigma^{-1}
 =\log(1+\operatorname{Tr}H\sigma^{-1}H).
$$
If $\lambda$ is the smallest positive eigenvalue of $\sigma$, then $\operatorname{Tr}H^2\le2x^2$ by splitting the two signs. Thus
$$
 K(\rho)\le 2\log(1+2x^2/\lambda)\qquad(K(\sigma)=0).   \tag{11}
$$
For channels let $J=J_{\mathcal N}$, $D_0=J_{\mathcal M}-J$ with $J_{\mathcal M}$ supported on $\operatorname{supp}J$. For any pure probe let $F$ be the operator on the reference turning the normalized maximally entangled vector into that probe. Tensor the identity on Bob implicitly. Then $\sigma=FJF^\dagger$, $H=FD_0 F^\dagger$. Set $W=FJ^{1/2}$, $L=J^{-1/2}D_0J^{-1/2}$. We have $H=WLW^\dagger$ and $W^\dagger(WW^\dagger)^{-1}W\le I$ by singular value decomposition. Therefore
$$
 \operatorname{Tr}H\sigma^{-1}H
 \le \operatorname{Tr}WL^2W^\dagger\le\|L\|_\infty^2.
$$
In particular for $P(\mathcal N)=0$ and $\lambda=\lambda_{\min}^+(J)$,
$$
 P(\mathcal M)\le2\log(1+\|L\|_\infty^2)
 \le 2\log(1+\epsilon^2/\lambda^2).                    \tag{12}
$$
In fact one may use
$$
 P(\mathcal M)\le 2\log\!\left(1+\min\left\{
 \|L\|_\infty^2,\ a\|\operatorname{Tr}_B(D_0J^{-1}D_0)\|_\infty
 \right\}\right)
 \le 2\log\!\left(1+\epsilon^2\min\{1/\lambda^2,2a/\lambda\}\right).  \tag{12a}
$$
Indeed the intermediate trace equals
$\operatorname{Tr}[(F_A^\dagger F_A\otimes I_B)D_0J^{-1}D_0]$, where $F=F_A\otimes I_B$ and $\operatorname{Tr} F_A^\dagger F_A=a$ by probe normalization. The partial trace is positive with trace at most $\operatorname{Tr}D_0^2/\lambda\le 2\epsilon^2/\lambda$.
This uniform estimate requires no lower bound on the eigenvalues of the probe. At full rank the support conditions of (11) and (12) are automatic. At any reference one can also take the infimum over supported comparisons when available.

The following examples check the orders.

* Take local dimensions $d$ and $2d$. Use $\Phi_d$ with probability $x$ and a product alternative $|00\rangle\langle00|$ otherwise, placing a distinct orthogonal classical flag on **Bob only** for each branch. At distance $x$ from the all-product branch, the key is exactly $x\log d$ by selection of successes and (4) with dephasing in the entangled branch. The channel analogue is the erasure channel of transmission $x$, at normalized diamond distance $x$ from complete erasure, with capacity $x\log d$ by (3) or simulation using the flagged resource and teleportation. Orthogonal flags give both distances. Thus the linear order cannot be replaced uniformly by little-oh of distance.
* For $0<t<1/2$, mix $\Phi_2^+$ and $\Phi_2^-$, the projectors on $(|00\rangle\pm|11\rangle)/\sqrt2$, with probabilities $1/2\pm t$. The distance to the separable mixture at zero is $t$. Its key equals $1-h_2(1/2+t)$ by (4) and measuring in the computational basis in [DW]. The conditional Eve states are pure and their average has entropy $h_2(1/2+t)$. The rate is at least $2t^2/\ln2$. This shows quadratic order on a fixed support. We do not claim a matching example among full-rank boundary points.

## 3. Geometry of the possible positive-key exceptions

Identify a channel with its normalized Choi state, in the affine slice of fixed input marginal $I/a$. In either setting let $C$ be the compact physical set, $o=I/D$ its white-noise point in total Hilbert dimension $D$, $V$ the translation vector space of its affine hull, and $f=K$ or $P$. Use Hilbert–Schmidt norm here. All norms induce the same topology in these finite dimensions, including the norm on Choi differences induced by the diamond norm.

There is an explicit radius $r=D^{-2}$ for which $o+H$ is separable for $H\in V,\ \|H\|_2\le r$. Indeed choose local Hermitian Hilbert–Schmidt orthonormal bases starting with normalized identities. For each nonidentity product-basis term $A\otimes B$, $I\pm A\otimes B$ is separable positive, being diagonal in a product basis with nonnegative eigenvalues. The sum of the absolute coefficients of $H$ is at most $D\|H\|_2\le1/D$. Expand $o+H$ as a convex mixture of $o$ and these normalized operators. In the channel slice a separable Choi matrix is implementable by measurement and preparation. Indeed for $J=\sum_i p_i \alpha_i\otimes\beta_i$, use the POVM $a p_i\alpha_i^T$ and prepare $\beta_i$ after a public message.

For any such free $z$ and $0\le t\le1$,
$$
 f(t x+(1-t)z)\le t f(x).                           \tag{13}
$$
Sample the mixture independently. With $n$ requested copies or calls, $\lceil nt+n^{2/3}\rceil$ resources suffice except with probability tending to zero by the variance bound. Use arbitrary output on overflow. Otherwise simulate the circuit including all memories, keeping any extra local coin records out of the designated output. The averaged density operator agrees up to the overflow error, so the private-state criterion applies. This works even when the original protocol is adaptive. Padding to every resource length and letting the slack tend to zero proves (13) for $t>0$, and $t=0$ is free. Publicizing the flags need not preserve any fixed purification, which is why we compare private-state outputs.

For a unit vector $u\in V$ let $R(u)$ be the last physical radius and $g(s)=f(o+su)$. Then $g$ and $g(s)/s$ for $s>0$ are nondecreasing, and $g$ is left continuous by lower semicontinuity. For $0<s<R(u)$, $0<h<\min(s,R(u)-s)$ and $y=o+su+w$ with
$\|w\|_2\le rh/(s+h)$, we have
$$
 \frac{s}{s-h}g(s-h)\le f(y)\le\frac{s}{s+h}g(s+h).     \tag{14}
$$
For the upper bound write $y$ as the mixture of $o+(s+h)u$ of weight $s/(s+h)$ and $o+(s+h)w/h$. For the lower bound mix $y$ of weight $(s-h)/s$ with $o-(s-h)w/h$ to obtain $o+(s-h)u$. Both residual points are in the free ball. Hence the upper limit over arbitrary approaches is exactly $g(s+)$, with the reverse inequality attained by moving outward. In particular
$$
 \sum_{0<s<R(u)} \frac{g(s+)-g(s)}s
 \le \frac{g(R(u))}{R(u)},                            \tag{15}
$$
where the sum is the supremum of all finite subsums. This telescopes for the monotone quotient. Thus the exceptional points on a ray are countable. Wherever $g$ has finite derivative, (14) even gives a pointwise Lipschitz estimate against all approaches by taking $h=2s\|w\|_2/r$ for sufficiently small $w$. This holds almost everywhere on the ray by the differentiability theorem for monotone real functions.

For the global graph assertion, fix a rational $c>0$. Cover the physical interior by balls centered at $o+v$ for nonzero vectors $v\in V$ from a countable dense set, of radius $r/4$, intersected with that interior. In each such patch consider the relative boundary of the open set $\{f>c\}$ in the physical interior. Two boundary points $x,y$ cannot satisfy
$$
 y-x=t(v+e),\qquad t>0,\quad \|e\|_2<r/2.
$$
Indeed $z=x-v-e$ lies strictly inside the free ball and $x=(y+tz)/(1+t)$. The same formula works with $y$ fixed for all sufficiently small changes of $x$, adjusting $z$ continuously. Since $f(y)\le c$, (13) places a neighborhood of $x$ in $\{f\le c\}$, impossible. The negative cone is excluded by interchanging the points. Thus projection onto $v^\perp$ is injective there, and height in direction $v/\|v\|_2$ is Lipschitz with constant $2\|v\|_2/r$ on its projected domain. This follows by taking $t$ equal to the positive height difference divided by $\|v\|_2$.

Every discontinuity in the interior belongs to one of these boundaries by choosing rational $c$ strictly between the value and the upper limit. This proves the countable graph assertion and hence Lebesgue-nullity in the affine hull. The rank-deficient boundary is itself null since the determinant polynomial is nonzero at $o$. No continuity at a particular rank-deficient point follows from this null-set statement.

## 4. Positive-key PPT channels and states

Here is a family for which both the state and channel versions of Section 3 have content in the open regime. It uses the Hadamard construction of [DBH, (S43)–(S44)] with larger shields. Take $D_s=4^j$, $j\ge1$, and abbreviate $m=D_s$, $k=\sqrt m$, $q=k/(k+1)$. Index shields by binary strings of length $2j$ and set $w_{ab}=(-1)^{a\cdot b}$. On the two shields put
$$
 V=\sum_{ab} w_{ab}|ab\rangle\langle ba|,\qquad
 H=k^{-1}\sum_{ab}w_{ab}|aa\rangle\langle bb|,\qquad
 L=\sum_a |aa\rangle\langle aa|.
$$
Use joint key order $00,01,10,11$, each party holding its key qubit and its shield. Define
$$
 \omega=\frac12\begin{pmatrix}
 qI/m^2&0&0&qV/m^2\\
 0&(1-q)L/m&(1-q)H/m&0\\
 0&(1-q)H/m&(1-q)L/m&0\\
 qV/m^2&0&0&qI/m^2
 \end{pmatrix},\qquad
 \omega_t=(1-t)\omega+t I/(4m^2).                     \tag{16}
$$
Orthogonality of the binary characters gives $V^2=I$, $H^2=L$, $HL=LH=H$. The two sectors are positive, with nonzero eigenvalues $q/m^2$ repeated $m^2$ times and $(1-q)/m$ repeated $m$ times. This follows by applying the two-by-two sum and difference basis in each sector. Both marginals are $I/(2m)$. Partial transposition of Bob's shield takes $V$ to $kH$ and $H$ to $V/k$, and transposing Bob's key exchanges the off-diagonal sectors. Since $q=k(1-q)$, $\omega^\Gamma=\omega$. Thus $\omega_t$ is PPT and is the normalized Choi state of a channel $\mathcal N_t$. All pure-probe outputs are local filters of this Choi state and remain PPT. PPT states have zero $E$, since LOCC preserves PPT and $\Phi_s^\Gamma$ is the swap divided by $s$, bounding the overlap by $1/s$. Thus $Q(\mathcal N_t)=0$ by (3).

For a purifying Eve and a projective key measurement by Alice, $H(X|E)=S(\Delta_A\omega_t)-S(\omega_t)$, where $\Delta_A$ dephases her key. Indeed conditioned on a result the remaining honest systems purify Eve, and the dephased state is a direct sum. At $t=0$ each nonzero eigenvalue splits into two equal parts, giving one bit. For $0\le t\le1$, concavity of entropy for the dephased mixture and the upper mixture bound for the original give $H(X|E)\ge1-t-h_2(t)$. When Bob also measures, the bit error probability is $e_t=(1-t)/(k+1)+t/2$. Therefore, writing $f(t)$ for either $K(\omega_t)$ or $P(\mathcal N_t)$,
$$
 1-t-h_2(t)-h_2(e_t)\le f(t)\le 1-t.                 \tag{17}
$$
For the lower channel bound use a maximally entangled probe in (3). For the upper bound, dephasing Bob's key at $t=0$ gives a diagonal separable Choi matrix. The dephased channel is entanglement breaking. On any probe output $\zeta$, (4) with comparison $\Delta_B\zeta$ gives at most $S(\Delta_B\zeta)-S(\zeta)\le1$, since this dephasing is a fair mixture of two unitaries. Now use (3) and (13). For $0\le t\le1/256$, $e_t\le171/512$ and the lower bound exceeds $1/25$, as certified in the verifier. In particular for each $j$, both quantities are continuous in all directions for all but countably many $t$ in $(0,1/256)$, with $E=Q=0$ and positive key throughout. Furthermore the sum of all upper jumps in $0<t<1$, **each divided by $1-t$**, is at most one, by (15).

For an explicit bound on possible jumps including $t=0$, let $E_R$ be the infimum of relative entropy over separable states. It lies between $K$ and $\log d$ by (4) and a Schmidt-diagonal majorant. It is convex by joint convexity of relative entropy and convexity of the separable set. For a binary mixture $\theta$ of $\alpha,\beta$ with weights $1-p,p$, it also satisfies
$E_R(\theta)\ge(1-p)E_R(\alpha)+pE_R(\beta)-h_2(p)$.
This follows by testing a common separable reference and using the entropy upper bound for a mixture. For $x=T(\alpha,\beta)>0$, write
$(\alpha+(\beta-\alpha)_+)/(1+x)=(\beta+(\alpha-\beta)_+)/(1+x)$
and apply the two mixture inequalities with $p=x/(1+x)$. Thus
$$
 |E_R(\alpha)-E_R(\beta)|\le x\log d+g_2(x),\qquad
 g_2(x)=(1+x)h_2(x/(1+x)).
$$
By convexity the reference in (16) and every corresponding probe output have $E_R\le1-t$. For a perturbed state or channel $Y$ at normalized distance $x$, it follows from (3), (4), (17) and monotonicity of the modulus that
$$
 f(Y)-f(t)\le h_2(t)+h_2(e_t)+x\log(2m)+g_2(x).      \tag{18}
$$
Here $f(Y)$ means the appropriate rate of the perturbation. In particular the possible upper jump at the endpoint is at most $h_2(1/(k+1))$, tending to zero along the family. This last limit changes dimension and does not settle continuity at any one endpoint.

## 5. Exact reduction to a single Bell pair per growing block

For a fixed bipartite state define
$$
 A_m(\rho)=\frac1m K(\rho^{\otimes m}\otimes\Phi_2),\qquad
 A(\rho)=\inf_{m\ge1} A_m(\rho),\qquad
 J(\rho)=A(\rho)-K(\rho).
$$
The regularization in $K$ is **inside** each term. In particular $A_m$ does not mean the performance of a single run supplied with only one ebit. We show that $J$ measures the maximal discontinuity accessible by adjoining free local pure systems.

### 5.1 Rates and continuity of the approximants

For positive integers $m\le l$, use a common block of $ml$ copies and compare $l$ versus $m$ supplied ebits. Discarding extra pairs or extracting their key separately gives
$$
 K(\rho)+1/m\le A_m(\rho)\le\log d+1/m,\qquad
 A_m(\rho)-1/m\ge A_l(\rho)-1/l.                     \tag{19}
$$
Consequently $A_m\downarrow A$. Appending a fixed product pure state leaves each term and its limit unchanged.

For $x=T(\rho,\sigma)<1/16$ we have
$$
 |A_m(\rho)-A_m(\sigma)|\le (m\log d+1)b_d(x),\qquad
 K(\sigma)\le A_m(\rho)\quad\text{if } b_d(x)<1/m.    \tag{20}
$$
For the first inequality, start with $L$ blocks of $m$ source copies plus one ebit each. Use [SS] to prepare $mL+o(L)$ target copies with $mL b_d(x)+o(L)$ additional ebits at most. Integer rounding is harmless. More explicitly take the conversion scale $n$, collect $\lceil a_n/m\rceil$ source blocks for the required $a_n=n+o(n)$ inputs, and reserve $\lfloor c_n/m\rfloor$ pairs for the $c_n=n+o(n)$ outputs. Extra blocks cover both the conversion budget and any positive deficit in the reserve. This costs at most $(n/m)(1+m b_d(x))+o(n)$ source blocks. Discard the other systems and distill the prepared target blocks. Trace distance contracts. As usual, for any fixed slack choose the scale as the floor of available blocks divided by the asymptotic cost per scale plus slack, then take slack to zero. Thus
$A_m(\sigma)\le(1+m b_d(x))A_m(\rho)$. Interchange and apply (19). For the second inequality in (20) no reserve is needed, so the supplied pairs alone pay for the conversion for all sufficiently large scales. This proves continuity of every $A_m$ and upper semicontinuity of $A$.

There is an equivalent operational interpretation. The optimum rate from $n$ source copies with a freely chosen $o(n)$ initial ebit budget is $A$. Indeed for each fixed $m$, $\lceil n/m\rceil$ blocks supply both resources for large $n$, giving the upper bound by $A_m$. Conversely, for any $R<A$ and each $m$ choose a threshold $N_m$ such that for every $n\ge N_m$, $\lfloor n/m\rfloor$ blocks attain at least $nR$ bits with error at most $1/m$. Such a threshold exists by choosing a rate strictly between $R$ and $A_m$. Take strictly increasing thresholds diverging to infinity, and on input length $n$ use the largest eligible $m$. This consumes $o(n)$ pairs. It does not show that *every* prescribed sublinear budget suffices.

If $K(\rho)=0$, (9) gives $A_m\le 2/m$. If $E(\rho)>0$, producing the required pair per block from additional copies at any rate $0<r<E(\rho)$ gives $A_m\le (1+1/(mr))K(\rho)$. Hence both cases have $J=0$. For a further general bound, dephase the supplied pair in (4) or (8) in the comparison, tensoring with a separable or zero-key block reference, respectively. In the latter case adding the dephased pair is free. Blocking to common multiples and taking limits gives
$$
 A(\rho)\le \inf_{l\ge1}\frac1l\min\left\{
 E_R(\rho^{\otimes l}),\
 2\inf_{K(\zeta)=0}D(\rho^{\otimes l}\Vert\zeta)
 \right\}.                                            \tag{21}
$$
At $m=kl$ the reference for the $m$ copies uses $k$ identical block references, and the extra divergence for the pair is one bit before the factor in (8). Thus any equality of $K$ with the right side also certifies continuity.

### 5.2 The jump formula

For upper limits use shrinking neighborhoods including the center. Set $\widehat\rho=\rho\otimes|00\rangle\langle00|$, adding one qubit locally to each party. Then
$$
 \limsup_{\sigma\to\rho}K(\sigma)\le A(\rho)
 =\limsup_{\xi\to\widehat\rho}K(\xi)
 =\lim_{p\downarrow0}K(\rho\otimes\psi_p),             \tag{22}
$$
where $\psi_p$ denotes the pure state of $\sqrt{1-p}|00\rangle+\sqrt p|11\rangle$. Upper bounds follow from (20) for every fixed $m$, also at the enlarged center. For the lower bound take any $0<p\le1/2$. A filter $\operatorname{diag}(\sqrt{p/(1-p)},1)$ on Alice's ancillary qubit yields an exact Bell pair with probability $2p$, preserving all the original copies. For any integer $m>1/(2p)$, with probability tending to one $n$ copies supply at least $\lfloor n/m\rfloor$ pairs. Sort and run the block protocol. This gives $K(\rho\otimes\psi_p)\ge A_m(\rho)\ge A(\rho)$. Since the distance to $\widehat\rho$ is $\sqrt p$, squeezing proves (22). In particular the same upper jump is attained along a fixed, commuting sequence of **mixed** helper states if the ancillary local dimension is increased to three. Use $(1-p)|22\rangle\langle22|+p\Phi_2$ on disjoint subspaces, locally read the flag and choose $m>1/p$. The distance to the product endpoint is then $p$.

It follows that global continuity is equivalent to (2) on the indicated remaining class. Sufficiency uses lower semicontinuity and the first inequality of (22). Necessity uses the larger but fixed dimensions. For the channel claim, (3) and compactness transfer uniform state continuity to channels. Conversely the channel of [SW, Section 6.5] appends a state $\rho_{AB}$, measures the input and $A$ in a generalized Bell basis, and sends the outcome and $B$ to Bob. This uses one copy by LOCC. A maximally entangled probe recovers one copy with certainty after Bob announces the outcome and Alice undoes the corresponding unitary, by the teleportation identity. The two simulations give equality of the two rates and isometry of normalized distances by contractivity in both directions. Thus any positive $J$ yields actual channel and state discontinuities, both on the pure-helper path in (22). The proof does not establish a jump in the original unextended space from a positive $J$ alone.

### 5.3 A uniform criterion and a necessary protocol phenomenon

In each fixed dimension let
$a_m=\sup_\rho(A_m(\rho)-K(\rho))$.
Compactness and upper semicontinuity give maxima. By (20), the modulus of $K$ at distance $x<1/16$ is at most
$$
 \inf_{m\ge1}\{a_m+(m\log d+1)b_d(x)\}.               \tag{23}
$$
Indeed compare the larger value to its continuous majorant, then compare the two majorants, paying the excess only at the smaller value. The stronger bound $a_m$ holds when $b_d(x)<1/m$ by (20). Both transfer to channels by (3). Moreover
$$
 \lim_m a_m=\max_\rho J(\rho).
$$
The decreasing upper semicontinuous differences have nested compact superlevel sets. Any level strictly below the limit belongs to some point's superlevel set for every $m$ simultaneously by compactness. The reverse inequality is immediate. Thus a failure of uniform convergence yields a **single fixed** violating source. Any such source would have
$K(\rho^{\otimes m}\otimes\Phi_2)-mK(\rho)-1\ge mJ(\rho)-1$
for every $m$, an unbounded superadditivity excess against just a qubit pair.

Finally let $q_n(R)$ be the supremum acceptance of all privacy tests on unassisted LOCC outputs of $n$ copies, with $\log M\ge nR$. For every $0<R<A(\rho)$, the preceding sublinear-budget construction and positive-order replacement of the initial entanglement by its dephasing imply
$$
 q_n(R)\ge (1-o(1))2^{-o(n)}.
$$
This use of order needs no zero-key premise. Thus a strictly positive exponential decay exponent at every $R>K(\rho)$ is sufficient for continuity there. A violation of (2) forces exponent zero throughout an open interval above the true unassisted rate. Nothing in this argument upgrades subexponentially small acceptance to reliable key generation.

## 6. Verification scope and references

The proof uses the cited coding and conversion theorems as mathematical inputs. The standalone verifier checks finite algebra and examples independently of the prose. There is no numerical estimate of an unknown regularized capacity in the proof. In particular the verifier cannot certify (2), the general LOCC coding theorems or the limit passages by enumerating finitely many instances.

* For (5)–(9) it checks rational filter identities, the ordered-pair inequality, an explicit successful recurrence, tensor-power scalar bounds, and exact dephasing comparisons on correlated supports.
* For (10)–(12a) it checks rank-one Schmidt majorants, a noncommuting Jordan decomposition, the scalar optimization and its two branches, fixed-support examples, and Choi comparisons with both singular and nonsingular probes.
* For (13)–(18) it checks the mixture and cone identities, a weighted jump sum, both physical marginals, positivity by orthogonal sector projectors, partial transpose in the physical ordering, the exact dephased spectrum and entropies for $m=4,16$. The interval bound uses only the worst-case rational endpoints, so one numerical certificate covers all $j\ge1$.
* For (19)–(23) it checks the finite block budgets, pure-pair filters and failure tails, orthogonally flagged alternative, and dephasing cost. Resource counts in these checks have no dependence on the actual values of $K$.
* Every logarithm in the computation uses exact rational intervals. After binary scaling to $1\le y\le2$, put $u=(y-1)/(y+1)$. The first 20 terms of $2\sum_{i\ge0}u^{2i+1}/(2i+1)$ underestimate $\ln y$ by at most $2u^{41}/[41(1-u^2)]$, by geometric summation. Division by the positive interval for $\ln 2$ and outward decimal rounding give the displayed enclosures. Seven intentionally false inputs must be rejected for the run to pass.

### Sources

* [DBH] S. Das, S. Bäuml and K. Horodecki, [The composition of any two PPT channels is key breaking](https://arxiv.org/pdf/2612.02372), especially Theorem 6, Supplement S7.1, S9, and Open Problem S7. The certified-point result and CP-order proof precede this note.
* [SW] V. Singh and M. M. Wilde, [Two-way assisted quantum and secret-key capacities from bipartite state distillation](https://arxiv.org/pdf/2612.25102), Theorems 3.1 and 6.2, Corollary 6.3, Sections 6.4–7, Appendix A. Equation (6.35) gives the isometric reverse reduction.
* [SS] L. Schmitt and D. Sutter, [Distillable entanglement is continuous](https://arxiv.org/pdf/2610.35722), Lemma 2.1 and Eq. (51). The precise form used here is also displayed in [SW, (6.25)–(6.26)].
* [DW] I. Devetak and A. Winter, [Distillation of secret key and entanglement from quantum states](https://arxiv.org/pdf/quant-ph/0306078), Theorem 1.
* [PH] Ł. Pankowski and M. Horodecki, [Low-dimensional quite noisy bound entanglement with cryptographic key](https://arxiv.org/pdf/1008.1226), Propositions 1 and 2, especially (29) and (68).
* [A] K. M. R. Audenaert, [Telescopic Relative Entropy](https://arxiv.org/pdf/1102.3040), Theorem 4.
* [B] V. Blakaj, K. Horodecki, S. Poszwa, T. Theurer and M. Winczewski, [NPT states with zero distillable secret key and the relative entropy of secrecy](https://arxiv.org/pdf/2611.37775v2), Sections 1–2 and discussion following (92). The factor-one certified converse there is stronger on its restricted comparison set. Our factor-two argument does not resolve the factor-one question for the full zero-key set.
* [C] T. Chen, [Physics Commons issue 12759, PC-2384](https://github.com/OpenRSI-Foundation/physics-commons/issues/12759), public issue body, Theorems 1–3. The issue announces (7), the factor-two relative-entropy bound and zero-point continuity via a different argument. The issue describes its review as preliminary. None of our proofs requires its linked materials.

### Repository check

On 2026-12-29 the repository searches in [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons) for 14816, 014816, “distillable key” and “private capacity” did not identify a submission directly solving PC-14816. This is a search observation only. Besides [C], [issue 3261](https://github.com/OpenRSI-Foundation/physics-commons/issues/3261) concerns key additivity on different states. Equation (2) asks only for the asymptotic per-copy excess of a particular helper. Neither a decision on full additivity nor a proof of general continuity is inferred from those searches.

