# Exactly prescribed first positive blocks for measured two-qubit sources

**PC-14806 / PC-014806 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

Use nats, and write $X,Y$ for the classical records of the trusted measurements. For a compatible set $\mathcal S$ put

$$
 D_n(\mathcal S)=\sup_{(U,T)\leftarrow X^n}
 \inf_{\rho\in\mathcal S}
 [I(U;Y^n\mid T)-I(U;E_\rho^n\mid T)].
$$

Here $E_\rho$ is the purifying system after measurement, the auxiliaries are finite and stochastic, and $T$ is public. Including $T$ in $U$ gives the usual Markov form. The constant encoder ensures $D_n\ge0$. Throughout, *first positive block* refers to this fully optimized certificate. It is distinct from the total sample size of a reliable key agreement protocol, which also uses outer coding.

The construction makes Bob's record weakly correlated with Alice's bit. The useful comparison at block length $n$ is between Bob's squared bias and a quantum entropy curvature proportional to $t\log(1/(nt))$. By tuning the bias between the values at $N-1$ and $N$ one can arrange a crossing. The difficulty is excluding every other direction in which a shorter encoder could change the input distribution. Sections 3–5 give the uniform bounds that make this argument exact.

**Theorem 1.** For every integer $N\ge2$ there are rational prepare-and-measure data in the card's source-replacement model with

$$
 D_1=\cdots=D_{N-1}=0,\qquad
 D_N\ \ge\ (64N)^{-24}/4,\qquad
 K_\to(\mathcal S)\ge D_N/N>0.
$$

Both systems are qubits. The **same two POVMs** work for every $N$, with two and three outcomes respectively. All outcome pairs have positive probability. Only the probability table and the specified Alice marginal vary. Together they have $O(\log N)$ bits in ordinary binary fraction notation. One version has a unique compatible state. A second version has a continuum of compatible states including a positive definite one. In the second version the first positive length persists in a relatively open neighborhood of the data.

Thus even a polynomial cutoff in the explicit input bit length fails. The theorem establishes the arbitrarily-long-preprocessing alternative named on the card. This rules out deciding by testing these expressions through a dimension-only cutoff. **It does not exclude a different finite test or a terminating input-dependent bound on rational or algebraic data.** Section 8 separates this question from decidability on real-number programs. No threshold for the six-state protocol is claimed.

**Theorem 2.** For either version let $M=64N$, $t=M^{-16}$, $L=\log(1/(Nt))$. Uniformly along integer sequences with $ntL^2\to0$ as $N\to\infty$,

$$
 \frac{D_n}{nt}=\Phi(n/N)+o(1),\qquad
 \Phi(c)=
 \begin{cases}0&c\le1,\\
 \log c-1+1/c&c>1.
 \end{cases}
$$

There is also a finer estimate right at onset. For each fixed integer $j\ge0$,

$$
 D_{N+j}=(1+o(1))\frac{t(j+1/2)^2}{2N}.
$$

In particular $D_N\sim t/(8N)$. On longer blocks $K_\to(\mathcal S)=(1+o(1))tL$. Thus a long block can recover asymptotically all of the classical mutual information per copy even when every block below $N$ gives zero.

**Prior work and distinction.** The card cites Moroder, Curty and Lütkenhaus [1], Devetak and Winter [2], and Kern and Renes [3]. A closely related December 2026 preprint record [4] reports exactly prescribed first lengths for *abstract* wiretap channels with full-rank conditional states, using entropy Hessians and biased repetition, as well as a transition profile. Only its abstract was accessible. It guided this approach, and no priority is claimed for those ideas or the abstract channel phenomenon. No assertion from [4] is used as a lemma. Here the quantum channel used in the comparison has **pure** conditional states. The main issue for this card is realizing the separation with trusted measurements, the observed table, Alice's marginal and a purification, including a uniform security proof when these constraints leave many states. The estimates and the rate profile are derived below.

### Operational fact used

For a finite cqq source, the direct one-way coding theorem [2, Theorems 1 and 6] gives the above difference per block as an achievable rate in the limit. For the compound formulation one can also apply [5, Theorem 8]. The sender marginal set is a singleton, hence regular, and the legitimate joint law is fixed, so the infimum on Bob's term is redundant. A fixed purification dimension $d_A d_B$ suffices by isometric invariance. In particular $K_\to=\sup_n D_n/n$ (superadditivity follows by independent encoders). We also give a direct reduction of the positive certificates to a single virtual source. Only standard coding theorems and basic entropy facts are used from outside this proof.

## 2. Rational data

Use the Pauli matrices $\sigma_x,\sigma_z$. Alice measures in the computational basis, labelled by $a=\pm1$. Bob's effects are

$$
 B_\pm=\tfrac14(I\pm\tfrac12\sigma_x+\tfrac12\sigma_z),\qquad
 B_0=\tfrac12(I-\tfrac12\sigma_z).
$$

They are strictly positive and sum to $I$. Define

$$
 x=\frac{2q}{1+q^2},\quad z=\frac{1-q^2}{1+q^2},
 \quad |b_a\rangle=\frac{|0\rangle+a q|1\rangle}{\sqrt{1+q^2}},
 \quad |e_a(u)\rangle=\sqrt{1-u}|0\rangle+a\sqrt u|1\rangle.
$$

Choose the rational $0<q\le M^{-6}$ as below. Set $\delta=0$ or $\delta=t^6$, $d=1-\delta$. The specified marginal and observed data are

$$
 \rho_A=\tfrac12(I+z(1-2t)\sigma_x),\qquad
 p_{a,y}=\tfrac12 P_a(y),\qquad
 P_a(\pm)=\frac{2+dz\pm a d x}{8},\quad P_a(0)=\frac{2-dz}{4}.
$$

The pure vector $2^{-1/2}\sum_a |a\rangle |b_a\rangle |e_a(t)\rangle$ gives the $\delta=0$ data after discarding the last qubit. Denote its $AB$ marginal by $R$. For either value the state

$$
 R_\delta=(1-\delta)R+\delta\,\rho_A\otimes I/2
$$

is compatible. These are legitimate source replacements, since any extension of a specified marginal is obtained by a channel on its purifying system (match Schmidt decompositions and discard the extra environment). For $\delta>0$ the displayed state is positive definite. Small multiples of $\sigma_x\otimes\sigma_z$ can then be added without changing any constraint.

Write $P_a(y)=Q(y)(1+a r(y))$, with $Q=(P_++P_-)/2$, $r(\pm)=\pm d x/(2+dz)$ and $r(0)=0$. Then

$$
 |r|\le M^{-6},\quad W_d=\mathbb E_Q r^2=\frac{d^2 x^2}{4(2+dz)},\quad
 (1-2\delta)W\le W_d\le W,\quad
 W=W_1=\frac{q^2}{(1+q^2)(3+q^2)}.
$$

Calibrate so that

$$
 L+\frac{3}{8N}\ \le\ \frac{W}{2t}\ \le\ L+\frac{5}{8N},
 \qquad W\le 2Mt. \tag{1}
$$

Here is one deterministic rule. For $J=1/(Nt)$ write $J=2^k v$ with $1\le v<2$. Approximate $\log J$ from below by $k$ times the series for $\log 2$ plus the series for $\log v$, each with $m=2\lceil\log_2 M\rceil+10$ terms. For $1\le b\le2$, $w=(b-1)/(b+1)$,

$$
 0\le\log b-2\sum_{j=0}^{m-1}\frac{w^{2j+1}}{2j+1}
 \le \frac{2w^{2m+1}}{(2m+1)(1-w^2)}.
$$

Call the lower value $\ell$. The error is below $1/M$ since $k+1\le17M$, $w\le1/3$, and $3^{-2m}\le M^{-4}$. Put
$q=t\lfloor \sqrt{6t(\ell+1/(2N))}/t\rfloor$.
All decisions here use integers and rationals. We have $1<L\le16\log M\le M-1$ for $M\ge128$ (check at 128 and differentiate). The unrounded root lies between $t$ and $M^{-6}$. Rounding changes its square divided by $6t$ by at most $M^{-6}/3$. Replacing $q^2/(6t)$ by $W/(2t)$ costs at most $2M q^2$. Together the errors are less than $1/(8N)$. This proves (1) and the bit bound by a fixed number of rational operations on $q,t,\delta$. The series intermediates need not be transmitted.

## 3. Uniform comparison over the compatibility set

For the short-block upper bound use just $R_\delta$. Its purification can retain the original last qubit during a dilation of the depolarization on Bob. Thus Eve's marginal channel can be processed to $a\mapsto e_a(t)$, where a vector denotes its pure state. In an Alice-only public discussion, reliability depends only on the Alice–Bob marginal and secrecy only on the Alice–Eve marginal.

For achievability take **any** compatible state and write its purification as $2^{-1/2}\sum_a |a\rangle|\psi_a\rangle_{BE}$. The conditional Bob qubit has measured Bloch coordinates $(a d x,d z)$ in the $x,z$ plane. Its expectation on $b_a$ is $1-\delta/2$ even if the remaining coordinate is unknown. Normalize the projection onto $b_a$ to get a vector $f_a$ on $E$ with

$$
 \|\psi_a-b_a\otimes f_a\|\le\sqrt\delta .
$$

The marginal fixes $\langle\psi_+|\psi_-\rangle=z(1-2t)$. As $z\ge1/2$, the real part of $\langle f_+|f_-\rangle$ is at least $1-2t-4\sqrt\delta$. Rotate $b_-$ to $b_+$ on the purifying Bob system of the second Eve state. The resulting two purifications of the Eve outputs have overlap of modulus at least $1-2t-6\sqrt\delta$. Adjust its phase and append unit vectors whose overlap reduces it to exactly $1-2s$, where

$$
 s=t+3\sqrt\delta .
$$

Their Gram matrix now equals that of $e_\pm(s)$. The induced isometry followed by partial trace maps this **one fixed pair** to the actual Eve states. For $\delta=0$ the product decompositions are exact, and their fixed overlaps determine every block of the joint $AB$ matrix uniquely.

Consequently it suffices throughout to upper-bound the payoff with parameter $t$ and to lower-bound it with parameter $s$. In the latter direction the same one-way code for the virtual source works for every state, by data processing on the Eve marginal of the entire transcript and key. No interchange of optimizations over unknown states is needed.

## 4. A converse for all stochastic preprocessing below $N$

For a law $p$ on sign strings of length $n$, take a signed direction $h$ of total mass zero. For $S\subseteq[n]$ write $m_S=\sum_a p(a)\prod_{i\in S}a_i$ and $h_S$ for its variation. For the two output entropies write $G_B,G_E$ for **negative** second directional derivatives. For Eve in the interior of the input simplex, with average density $\rho$ and variation $H$,

$$
 G_E=\int_0^\infty \operatorname{Tr} H(\rho+uI)^{-1}H(\rho+uI)^{-1}\,du. \tag{2}
$$

This follows by differentiating the integral for the matrix logarithm, $\log A=\int_0^\infty[(1+u)^{-1}I-(A+uI)^{-1}]\,du$. The two distinct one-qubit vectors are linearly independent, so the interior output is invertible. Bob's formula is the classical sum of squared variations divided by probabilities. If $G_E\ge G_B$ then $H(Y^n)-S(E^n)$ is convex in $p$, extending to the boundary by continuity. Its Jensen gap (value at the mean minus average value) is the payoff in each public branch. This handles arbitrary priors, correlated encoding and arbitrary conditioning on classical public information.

**Bob.** Against $Q^{\otimes n}$ the output density is $\sum_S m_S\prod_{i\in S}r(y_i)$, at least $(1-M^{-6})^n$. Orthogonality of the products gives, for $n\le N$,

$$
 G_B\le (1+M^{-4})\sum_{S\ne\varnothing} W^{|S|} h_S^2. \tag{3}
$$

The reverse lower bound with $(1-M^{-4})W_d^{|S|}$ holds as well, since the density is at most $(1+M^{-6})^n$. Both estimates follow from $n M^{-6}\le M^{-5}$ and Bernoulli's inequality.

**Eve, singleton moments.** In the basis of excitation sets $S$ let $w_j=t^j(1-t)^{n-j}$. Then

$$
 \rho_{ST}=\sqrt{w_{|S|}w_{|T|}}\,m_{S\triangle T},\qquad
 H_{ST}=\sqrt{w_{|S|}w_{|T|}}\,h_{S\triangle T}.
$$

Set $D^2=\sum_i h_{\{i\}}^2$. For $D>0$ compress to the vacuum and the normalized vector $(h_{\{i\}}/D)_i$ in the single-excitation space. In this plane let $A=\rho+uI$ have compression $\left(\begin{smallmatrix}p_0&c\\c&p_1\end{smallmatrix}\right)$, where $p_0=w_0+u$, $p_1\le n w_1+u$. The corresponding entries of $H$ are $H_{00}=0$, $H_{01}=b=\sqrt{w_0w_1}D$. For any Hermitian test $K$ the integrand of (2) is at least $2\operatorname{Tr}HK-\operatorname{Tr}AKAK$ by completing a square. Use the plane-supported test with entries $K_{00}=-2c l/p_0$, $K_{01}=K_{10}=l$, $K_{11}=0$. This yields $4bl-2(p_0p_1-c^2)l^2$. Maximizing and integrating gives

$$
 G_E\ge 2w_0 w_1 D^2\,\frac{\log(w_0/(n w_1))}{w_0-n w_1}
 \ge 2t(1-nt)\left(\log\frac1{nt}-2t\right) D^2. \tag{4}
$$

Here $n\le N$, $w_0>n w_1$, and $\log(1-t)\ge-2t$. For $D=0$ the bound is automatic. Allowing the vacuum diagonal of the test to vary avoids losing a constant inside the logarithm.

**Eve, higher moments.** Let $F$ be diagonal with $F_{SS}=(nt)^{|S|}$. Each output vector has squared norm in $F^{-1}$ equal to $(1-t+1/n)^n\le e<3$, hence $\rho\le3F$. In (2) both inverse factors may be replaced by $(3F+uI)^{-1}$ for a lower bound. Indeed for positive $P\ge Q$ the difference of $P^{\mathsf T}\otimes P$ and $Q^{\mathsf T}\otimes Q$ is positive. For each $S$ of size $j\ge2$ select a disjoint partition $A,B$ of $S$ of sizes $\lfloor j/2\rfloor,\lceil j/2\rceil$. These ordered matrix entries are distinct for different unions. Retaining just those squares, using $w_{|A|} w_{|B|}=t^j(1-t)^{2n-j}\ge t^j/2$ and integrating with both denominators replaced by the larger one gives

$$
 G_E\ge \sum_{j=2}^{n}\sum_{|S|=j}\frac{t^j}{6(nt)^{\lfloor j/2\rfloor}} h_S^2. \tag{5}
$$

**Combining the bounds.** Weight (4) by $1-M^{-3}$ and (5) by $M^{-3}$. For $n<N$, $\log(N/n)\ge1/N$. The singleton coefficient divided by $2t$ is at least
$(1-M^{-3})(1-Mt)(L+1/N-2t)>(1+M^{-4})(L+5/(8N))$.
Indeed the losses from $L+1/N$ on the left are at most $2t+(M^{-3}+Mt)(M+1)$, and the extra on the right is at most $M^{-3}$. Their sum is below $3/(8N)$. For $j\ge2$, $(nt)^{-\lfloor j/2\rfloor}\ge M^{5j}$, and $M^{-3}M^{5j}/6>2(2M)^j$ by checking $j=2$ and the growth factor. This strictly dominates (3) in every nonzero tangent direction, since the Walsh transform is invertible. Convexity proves the zero claims.

## 5. The first positive encoder

Announce $T=(X_1 X_i)_{i=2}^N$. Conditional on any branch, the input is an equiprobable string and its negative. Permuting Bob's signs and applying phase flips on the virtual Eve systems reduces every branch to a repeated fair sign $A=X_1$. Take $U$ to be a stochastic copy with $\Pr(U=u\mid A=a)=(1+ua\eta)/2$ where $\eta=M^{-4}$. Thus the two conditional input biases are $\pm\eta$.

Consider the entropy difference as a function of the sign bias $\theta\in[-\eta,\eta]$. In the direction of increasing bias all $N$ singleton moments have derivative one. By the lower counterpart of (3),

$$
 \frac{G_B(\theta)}{2Nt}\ge(1-M^{-4})(1-2\delta)(L+3/(8N))
 \ge L+5/(16N). \tag{6}
$$

For the virtual pure pair of product vectors put $c=(1-2s)^N$. At zero bias the normalized sum and difference diagonalize the mixture with eigenvalues $(1\pm c)/2$. Its derivative is purely off diagonal with entry $\sqrt{1-c^2}/2$. Formula (2) on their two-dimensional span gives

$$
 G_E(0)=\frac{1-c^2}{2c}\log\frac{1+c}{1-c},\qquad
 G_E(\theta)\le G_E(0)/(1-\eta).
$$

The inequality follows from $\rho_\theta\ge(1-\eta)\rho_0$, the same inverse comparison as in (5), and rescaling the integration variable. The elementary bounds $2Ns(1-Ns)\le 1-c\le2Ns$ follow from the first two inclusion-exclusion bounds. Hence

$$
 \frac{G_E(\theta)}{2Nt}
 \le \frac{s/t}{(1-\eta)(1-2Ns)}
       (L+2Ns)
 \le (1+M^{-3})(L+M^{-4})\le L+1/(16N). \tag{7}
$$

For the last estimates use $s/t\le1+3t^2$, $Ns\le 2Mt$, $L\le M$, $M\ge128$. In (6) the loss is at most $M(M^{-4}+2t^6)$. These scalar slacks are also checked algebraically in the verifier.

The second derivative of the difference of entropies is at most $-t/2$. The midpoint Jensen gap is therefore at least $t\eta^2/4=M^{-24}/4$. Averaging over $T$ retains this entire gain. This completes the quantitative part of Theorem 1.

### Stability of the first length

Fix one $N$ and the $\delta>0$ instance. The real linear observation map on Hermitian trace-one matrices (including $\rho_A$) admits an affine local lift through $R_\delta$ on its affine image, by a linear right inverse on the translation space. This lift stays positive definite in a neighborhood. Take continuous purifications of the lifted states by the matrix square root, with a fixed isometry at the center chosen to realize the dilation in Section 3. After the same fixed partial trace, the resulting conditional Eve states depend continuously on the data. Their center values are $e_\pm(t)$.

For each $n<N$ and unit zero-mass tangent, the integral (2) for this processed Eve is lower semicontinuous jointly in the data, the closed input simplex and the tangent. This follows by taking the supremum over integrals on $[1/j,j]$ with $j\ge1$. Infinite values are allowed. The center estimates (4)–(5) hold on that closed simplex as integral bounds because the tests use only $u>0$. Bob's classical Hessian is continuous since all conditional probabilities stay positive. Compactness and the strict coefficient margins imply the comparison persists, for the finitely many lengths simultaneously. Where an average quantum state is singular for an interior prior, restrict to the joint support of the conditional states. The variation also lies there, so the same integral gives the derivative. This proves the short-block claim locally. For $N$ the specified encoder has a strictly positive uniform margin. A sequence of violating states at data converging to the center would have a compatible subsequential limit, contradicting entropy continuity using canonical purifications. This proves the neighborhood claim.

## 6. The rate profile

We prove Theorem 2 to quantify what the delayed certificate costs. All remainders below are uniform in the input distribution and hence in the number and probabilities of auxiliary values. Let $m=\mathbb E X^n$ and $C=\operatorname{Cov}(X^n)$ for an arbitrary law on sign strings. In this section $n t L^2\to0$, so $nW_d=O(ntL)\to0$ and $\log(1/t)=O(L)$.

**Classical expansion.** For the resulting law $P$ of $Y^n$,

$$
 D(P\Vert Q^{\otimes n})=\tfrac12 W_d\|m\|^2+o(nt). \tag{8}
$$

Indeed the sum of the one-coordinate divergences has this expansion with error $O(n W_d^2)$ by symmetry, Taylor expansion of $(1+u)\log(1+u)$ and $\max r^2=O(W_d)$. The remaining divergence to the product of the actual marginals is bounded by the corresponding chi-square divergence, by $\log b\le b-1$. Against that product measure the density is the expectation over $X^n$ of

$$
 \prod_i\left(1+(X_i-m_i)\frac{r(y_i)}{1+m_i r(y_i)}\right).
$$

The fractions are centered with second moment at most $2W_d$. Orthogonality, absence of degree one terms and $|X_i-m_i|\le2$ give a bound $\sum_{j\ge2}\binom nj(8W_d)^j=O((nW_d)^2)=o(nt)$. This proves (8).

**Pure-output expansion.** For either $u=t$ or $s$, the average of the pure product outputs obeys

$$
 S(\rho)=t\,\operatorname{Tr} f_t(C)+o(nt),
 \qquad f_t(b)=b(1-\log(tb)),\quad f_t(0)=0. \tag{9}
$$

Here is a dimension-uniform justification. Pinch into the vacuum plus one-excitation space and its complement. The discarded weight $\tau$ is at most $(nu)^2/2$ by counting excited pairs. Pinching increases entropy by at most the binary entropy $h(\tau)$, by copying the sector to a flag and using the entropy triangle inequality. The unnormalized tail entropy is bounded by that of its diagonal (use $-\operatorname{Tr}A\log A$ also for subnormalized matrices). For the binomial count $J'$ of excitations, $\mathbb E[J'\mathbf1_{J'\ge2}]\le n(n-1)u^2$, so summing the diagonal surprisal gives $O((nu)^2(1+\log(1/u)))$. This and $h(\tau)$ are $o(nt)$.

With $w_j=u^j(1-u)^{n-j}$ the retained matrix is

$$
 vv^{\mathsf T}+\operatorname{diag}(0,w_1 C),\qquad
 v=\begin{pmatrix}\sqrt{w_0}\\\sqrt{w_1}m\end{pmatrix}.
$$

Write its ordered eigenvalues as $\lambda_0\ge\cdots\ge\lambda_n$. By rank-one interlacing $\lambda_i\le w_1\lambda_i(C)\le u\lambda_i(C)$ for $1\le i\le n$, indexing $C$ from one. Their total deficit from $u\lambda_i(C)$ is $O((nu)^2)$. Indeed it is $(u-w_1)\operatorname{Tr} C+\lambda_0-\|v\|^2$. For the latter excess the lower diagonal block $B=w_1(C+mm^{\mathsf T})$ has norm at most $nu$. For large $N$, $\lambda_0\ge w_0>nu$ and the Schur complement gives
$\lambda_0\le w_0+w_0 w_1\|m\|^2/(w_0-nu)=\|v\|^2+O((nu)^2)$.

For $g(b)=-b\log b$ the error in summing $g$ on these small eigenvalues is at most $D\log(n/D)$ for total deficit $D$, by monotonicity near zero, subadditivity of $g$ and Jensen's inequality. This is $O((nu)^2(1+\log(1/u)))$. Also $g(\lambda_0)=u\operatorname{Tr} C+O((nu)^2)$ by the trace. Thus (9) holds first with $u$ throughout. Changing $u$ to $t$ costs $O(nt^3(1+\log(1/t)))$ by $|u-t|\le3t^3$, $\operatorname{Tr} C\le n$ and concavity of $-b\log b$ on the eigenvalues. This proves (9).

**Optimization.** In a fixed public branch denote conditional means and covariances given $U$ by $m_U,C_U$. Put $A=\mathbb E C_U$, $F=\operatorname{Cov}(m_U)$ and $v=\operatorname{Tr} F/n\in[0,1]$. Thus $C=A+F$, $\operatorname{Tr} A\le n(1-v)$. Subtracting relative entropies in (8) gives $I(U;Y^n)=ntLv+o(nt)$ by (1). For Eve, (9) and concavity of the trace of $f_t$ give

$$
 I(U;E^n)\ge t\operatorname{Tr}[f_t(A+F)-f_t(A)]+o(nt).
$$

The trace concavity follows for example from concavity of entropy on subnormalized matrices, or by the logarithm derivative in (2). Along $A+yF$ the trace derivative is $-\operatorname{Tr} F\log(t(A+yF))$, at least $-nv\log(tn(1-v+yv))$ since the largest eigenvalue is bounded by the trace. One may add $\epsilon I$ and pass to the limit, or integrate on the joint support from $y>0$. Integration gives

$$
 I(U;E^n)\ge nt\,[v\log(1/(nt))+v+(1-v)\log(1-v)] +o(nt).
$$

Equality to this order holds for the relative-sign announcement of Section 5 at length $n$ with conditional biases $\pm\sqrt v$. Then $C_U$ is constant and $A,F$ have a common one-dimensional support when nonzero. This works also for the virtual parameter $s$. The two bounds in Section 3 therefore match to this order, uniformly even after averaging over public branches. Maximizing
$v\log(n/N)-v-(1-v)\log(1-v)$ gives $v=(1-N/n)_+$ and the stated $\Phi$.

**Resolving the first few blocks.** Keep $W_d/(2t)$ exact in the optimization. The error in (8) is $O((nt)^2 L^2)$, and in (9) it is $O((nt)^2 L+nt^3 L)$. They stay uniform under Jensen gaps and optimization. Thus with $b=\log(n/N)+W_d/(2t)-L$ we have

$$
 D_n/(nt)=\Phi(\exp b)+O(nt L^2).
$$

The calibration actually gives $W_d/(2t)-L=1/(2N)+O(M^{-3})$ since the series error is at most $17M^{-3}$, the root rounding error is $O(M^{-6})$ and the change from $d$ costs at most $2\delta M$. For $n=N+j$, fixed $j\ge0$, $b=(j+1/2)/N+O(N^{-2})>0$ eventually. Now $b-1+\exp(-b)=b^2/2+O(b^3)$ and $ntL^2=o(N^{-2})$, proving the finer estimate.

Finally take $n=\lfloor 1/(tL^3)\rfloor$. Then $\log(n/N)=L-3\log L+o(1)$, and $D_n/n=(1+o(1))tL$. The opposite bound follows from $I(U;Y^n\mid T)\le I(X^n;Y^n)=nI(X;Y)$ for the actual iid input and $I(X;Y)=W_d/2+O(W_d^2)$. This proves Theorem 2.

## 7. What the verifier checks

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py` using Python 3.10 or later. No packages, randomness, external files or network are needed. The script checks scalar envelopes for every $M\ge128$ by exact coefficient signs after translation, the rational calibration and matrices for selected instances, and separate small-block channel calculations. The large-length checks never form a tensor power of exponential dimension. Negative controls are required to fail. The analytic arguments (including the universal quantifiers over laws, the coding theorem application and the asymptotics) are proofs in this document, not claims of formal proof checking.

## 8. Two distinctions about finite tests

**Algebraic inputs.** Positivity is semidecidable. Enumerate block sizes, finite rational auxiliary kernels and approximation orders, dovetailing the enumeration. Compute the output matrices using a purification vector as a quantified variable with algebraic equality constraints for the observed data and the marginal. All relevant entropies are sums of functions of eigenvalues, including classical registers as matrix blocks. In nats replace $-x\log x$ on $[0,1]$ by $x\sum_{j=1}^k(1-x)^j/j$. The uniform error is at most $1/(k+1)$ by bounding the geometric tail, including $x=0$ by continuity. Thus the trace error is at most the matrix dimension divided by $k+1$. Use real closed field quantifier elimination to check that the approximated payoff exceeds the sum of all error allowances for every compatible purification. The matrices of the polynomial traces can be handled directly in real and imaginary parts. Any positive witness has a strict uniform margin, and compactness and continuity permit rational kernels and then finite precision. Conversely a successful test is sound. The coding fact in Section 1 supplies completeness on positive instances. This gives no stopping rule on zeros.

**Approximation programs.** If entries are supplied instead by programs returning rationals with guaranteed absolute error $2^{-j}$ on request $j$, no total decider exists, even with a promise that the values happen to be rational. In Theorem 1 take the limit $q=t=\delta=0$. The two Bob rows coincide, so $I(X;Y)=0$ and $K_\to=0$. If a machine halts for the first time at step $h\ge1$, use the $\delta=0$ instance $N=2^{h+1}$ instead. The table and marginal differ entrywise from the limit by at most $4M^{-6}$, by the displayed formulas and $1-z\le2q^2$. A precision-$j$ program simulates $j$ steps and returns the limit if no halt has yet been seen, otherwise the exact instance. The error promise holds in either case. Deciding positivity on those programs would decide halting. This is a representation obstruction only. It does not apply to fractions given by explicit numerators and denominators.

Conversely, positivity is still semidecidable for promised valid approximation programs in specified finite dimensions. In the polynomial test above also quantify over valid POVMs and data in the rational error boxes returned at precision $j$. Dovetail over $j$ as well. The actual instance is included. If a fixed encoder and polynomial approximation have a strict margin at the actual instance, they retain it for all sufficiently small boxes. Otherwise a sequence of violating data with purifications has a convergent subsequence by compactness, and the closed constraints and continuous polynomial payoff yield a violation at the actual instance. Thus this representation has a matching positive semidecision procedure and halting lower bound.

## Sources and public check

1. T. Moroder, M. Curty and N. Lütkenhaus, [One-way quantum key distribution: Simple upper bound on the secret key rate](https://arxiv.org/pdf/quant-ph/0603270), introduction and Observations 1–2. The prepare-and-measure marginal constraint is essential here.
2. I. Devetak and A. Winter, [Distillation of secret key and entanglement from quantum states](https://arxiv.org/pdf/quant-ph/0306078), Theorems 1 and 6.
3. O. Kern and J. M. Renes, [Improved one-way rates for BB84 and 6-state protocols](https://arxiv.org/pdf/0712.1494), abstract and repetition-code analysis. A gain over a specific preprocessing family alone would not prove Section 4.
4. [Private information can first appear at any prescribed blocklength](https://aixiv.online/abs/2612.09943), indexed December 24, 2026, [Hexagon 2612.06892](https://hexagonmath.org/2612.06892), contributor listed as Sayed Barez. The record labels the work AI-derived. Only its abstract was available for comparison.
5. H. Boche and G. Janßen, [Distillation of secret key from a class of compound memoryless quantum sources](https://arxiv.org/pdf/1604.05530), Theorem 8, equation (11) and the definition following it.

On December 29, 2026 the [live card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14806) was checked through its [statement data](https://openrsi.foundation/openrsi-physics/data/commons/p/740.json) and [catalogue](https://openrsi.foundation/openrsi-physics/data/commons/index.json). The catalogue listed zero solutions. Public GitHub issues and pull requests, including closed ones, were searched for [PC-14806](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14806%22) and [PC-014806](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014806%22), the bare number and the title. The only exact unpadded match was [a correction to a neighboring card](https://github.com/OpenRSI-Foundation/physics-commons/issues/11305). The padded ID and title had no hits. The [default-branch tree](https://github.com/OpenRSI-Foundation/physics-commons/tree/1216d71f2cef8c1e9ebf1ddbc48d846e19b23832) had no matching solution path. This is a dated public search, not a guarantee about unpublished work.
