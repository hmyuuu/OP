# An unassisted Fisher information test for private capacity

## Scope and results

This is a partial answer to [PC-90192](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90192). Neither general implication is settled here. Write $q$ for total Pauli error probability, so the problem's depolarizing parameter is $p=4q/3$.

* For a finite-dimensional channel, **$`P>0`$ if and only if some finite tensor power has a strict symmetric logarithmic derivative (SLD) Fisher information advantage over its complement**, with no auxiliary reference. The forward direction uses elementary random coding. The reverse direction gives a finite binary ensemble by a complex-analytic argument. Equivalently, $P=0$ is characterized by an observable-by-observable second-moment simulation on every tensor power.
* For Pauli channels I determine exactly when strictly positive private information is possible with inputs diagonal in a predetermined tensor product of one-qubit bases. The input letters can be correlated arbitrarily and the bases can differ across sites. The same condition characterizes a strict **one-use** SLD advantage even allowing arbitrary backgrounds and directions.
* In particular, **unrestricted** $P$ is strictly positive for the depolarizing channel throughout

```math
  0\le q<q_D=0.2436518470750154\ldots,\qquad
  32q_D^3-144q_D^2+144q_D-27=0,\qquad q_D\in(0,1/4).
```

  In the proposal's notation the cutoff is $p_D=0.3248691294333539\ldots$. For the channel with probabilities $(1-q,q/2,q/2,0)$ the analogous result is

```math
  0\le q<q_T=(7-\sqrt{41})/2=0.2984378812835756\ldots .
```

  Both cutoffs are sharp for the stated diagonal restriction. The intervals left undecided here for unrestricted $P$ below antidegradability are $`[q_D,1/4)`$ and $`[q_T,1/3)`$.
* For **all** qubit channels, including nonunital ones, zero private capacity implies antidegradability when the two largest Bloch singular values have squared sum at least one.
* For qubit channels admitting a pure output I also give a direct proof of **both** converses, including the rank-three case. The new private bounds alone imply no corresponding lower bounds on $Q$.

The sender chooses a fair sign and privately randomizes the magnitude of a small input perturbation. The distribution of the magnitude is explicit. If the resulting private information were small, the environment could guess the sign with a small weighted average error. First-order purifications turn the guessing test into an analytic function. A harmonic bound, matched to the randomization law, then contradicts the error estimate. Neither sender nor receiver needs a purification or any access to the environment.

## 1. A finite-block theorem

Use nats throughout. Write $B,E$ for any two finite-dimensional channels on a common input. The application takes $B=\mathcal N^{\otimes m}$ and $E=(\mathcal N^c)^{\otimes m}$. For a positive definite input state $\rho$ and a traceless Hermitian $X$, let $\sigma_T=T(\rho)$, $Y_T=T(X)$ and define

```math
 (\sigma_T L_T+L_T\sigma_T)/2=Y_T,\qquad
 F_T=\mathrm{Tr}\sigma_T L_T^2,\qquad T=B,E.
```

Always restrict output spaces to the support of $T(I)$, so that $`\sigma_T>0`$. In an eigenbasis of $\sigma_T$ the entries of the unique Hermitian $L_T$ are $`2(Y_T)_{ij}/(\sigma_i+\sigma_j)`$. In particular $`\mathrm{Tr}\sigma_T L_T=0`$ and $`\mathrm{Tr}Y_TL_T=F_T`$.

**Theorem 1.** If $`F_B>F_E`$, there is a finite $n$ and a binary ensemble of mixtures of states $(\rho+sX)^{\otimes n}$ with $`\chi_B-\chi_E>0`$ on $n$ copies of the pair. Here and below each Holevo quantity is evaluated on the corresponding output ensemble. For a complementary pair this proves $`P(\mathcal N)>0`$ by repeating the ensemble independently. Conversely, if any finite block has positive private information, some finite block has a strict SLD advantage.

We prove sufficiency first. Rescale $X$ by $1/\sqrt{F_B}$ so $F_B=1$. Put

```math
 f=F_E,\quad \delta=(1-f)/8,\quad d=1-3\delta,\quad
 k=\delta^{-2},\quad C=16k .
```

Choose an integer $L\ge \log_2(2C+3)$ and set

```math
 K=\left\lceil 64(4+L)/\delta\right\rceil,\quad
 R=2^K,\quad \epsilon=\exp(-R^2).
```

Fix $T=R^2$ and $s_0=1/16$. Use the density

```math
 P_0(t)=\frac{s_0}{\pi(s_0^2+t^2)}\quad(t\in\mathbb R),
 \qquad J=\int_0^T P_0(t)e^{dt/2}\,dt.
```

Here $P_0$ is a probability density on the whole line. For the sign $u=\pm1$ with equal priors use the two input states

```math
 \boxed{\quad \Omega_u=\frac{1}{J}\int_0^T P_0(t)e^{dt/2}
       \left(\rho+u\sqrt{t/n}\,X\right)^{\otimes n}dt .\quad}
```

The size $n$ will be chosen large enough below. These are two finite-dimensional density matrices. Each lies in the convex hull of a compact curve of states, so a finite mixture also suffices by Carathéodory's theorem. The very large block sizes here are for a rigorous lower bound.

### 1.1. A uniformly good prediction rule for Bob

Given $t$ put $x=\sqrt t\in[0,R]$ and consider the corresponding product component of $\Omega_u$. Take $n$ large enough that $\rho+uxX/\sqrt n\succeq \rho/2$ everywhere. Bob measures $L_B$ on each copy, sums the outcomes and divides by $\sqrt n$ to obtain $Z$. Put $W=uZ$, of mean $x$. We will use

```math
 \log\mathbb E e^{-a W}\le -ax+a^2/2+1/2,\qquad 0\le a\le R+1. \tag{1}
```

This holds uniformly for sufficiently large $n$. Indeed the one-copy expectation of $\exp(-au L_B/\sqrt n)$ in the indicated output is
$1+(-ax+a^2/2)/n+O_R(n^{-3/2})$ by the matrix exponential series, with a uniform remainder since $L_B$ is fixed. Take the logarithm and multiply by $n$. If the outcomes lie in $[-1,1]$, (1) holds even without $1/2$. The log moment generating function of one centered outcome has second derivative equal to a tilted variance at most one, and value and derivative zero at zero.

Predict sign $u$ with probability $(1+\exp(-kuZ|Z|))^{-1}$. The two predictions sum to one. On $W\ge\delta x$ the log loss is at most $\exp(-x^2)$. Otherwise it is at most $1+k(W_-)^2$, where $W_-=\max(0,-W)$. With $a=(1-\delta)x+1$, (1) and Markov's inequality give, for $v\ge0$,

```math
 \Pr(W\le\delta x-v)
 \le \exp\{1-(1-\delta)^2x^2/2-v\}.
```

Using $`\mathbb E(W_-)^2=\int_0^\infty 2v\Pr(W<-v)\,dv`$ and $(1-\delta)^2\ge d$, the expected loss is at most $C\exp(-d x^2/2)$.

Let $U$ be the sign. The Holevo bound and the classical cross-entropy inequality give

```math
 H(U|B^n)\le H(U|Z)\le\frac{C}{J}\int_0^T P_0(t)\,dt\le\frac{C}{2J}. \tag{2}
```

Here $H(U|B^n)=H(U)-\chi_B$. The exponential tilt of the density has canceled the exponential loss bound.

### 1.2. An environment test

Suppose the specified ensemble satisfies $`\chi_B-\chi_E\le\epsilon`$. Then $H(U|E^n)\le H(U|B^n)+\epsilon$. For a binary quantum ensemble the minimum probability of error is at most its conditional entropy in nats. To see this, let $`D_+,D_-`$ be the prior-weighted states, $`S=D_++D_-`$, and $`D=D_-+(D_+-D_-)_+`$, where subscript $+$ on an operator denotes positive part. Then $D\succeq D_\pm$ and $p=\mathrm{Tr}D$ is the optimal guessing probability by projecting onto the positive part of $`D_+-D_-`$. Operator monotonicity of the logarithm gives

```math
 H(U|E^n)=\mathrm{Tr}S\log S-\sum_u\mathrm{Tr}D_u\log D_u
 \ge\mathrm{Tr} S(\log S-\log D)
 =D_{\rm rel}(S\|D/p)-\log p\ge 1-p .
```

Here $D_{\rm rel}$ denotes quantum relative entropy. Singular terms follow by regularization or restriction to supports.

For this optimal binary test on $E^n$ let $A_u$ be the effect for guessing $-u$, so $`A_++A_-=I`$. Write

```math
 p_u(t)=\mathrm{Tr} A_u(\sigma_E+u\sqrt{t/n}\,Y_E)^{\otimes n}.
```

The average error equals the sum of the two weighted error integrals divided by $2J$. Thus for either $u$,

```math
 \int_0^T P_0(t)e^{dt/2}p_u(t)\,dt\le C+2J\epsilon\le C+1, \tag{3}
```

since $J\le e^{dT/2}/2$ and $\epsilon=e^{-T}$. The test sees only the mixed sign states, so its effects are independent of $t$.

### 1.3. First-order purifications

Abbreviate $`\sigma=\sigma_E,\ Y=Y_E,\ H=L_E`$ and let $`\mu>0`$ be the least eigenvalue of $\sigma$. Regard matrices as vectors with Hilbert–Schmidt inner product, purified on an auxiliary copy by vectorization, so $w$ has reduced operator $ww^\dagger$. Define

```math
 w_0=\sqrt{\sigma},\quad w_1=H\sqrt{\sigma}/2,\qquad
 \langle w_0,w_1\rangle=0,\quad \|w_1\|^2=f/4.
```

For real $s$ the normalized vector proportional to $`w_0+s w_1`$ has reduced state

```math
 \tau_s=\frac{\sigma+sY+s^2 H\sigma H/4}{1+fs^2/4}.
```

For $|s|\le R/\sqrt n$ its trace-norm difference from $\sigma+sY$ is at most $fs^2/2$, by positivity and the traces of the two second-order terms. We transfer the test bound multiplicatively so the block size need only grow polynomially in $R$. Take

```math
 n\ge R^4/(\mu^2\delta^2). \tag{4}
```

For $s=u\sqrt{t/n}$ put $S_s=\sigma+sY\succeq\mu I/2$ and $`D_s=S_s^{-1/2}\tau_s S_s^{-1/2}`$. The preceding trace-norm estimate implies $`\|D_s-I\|_\infty\le s^2/\mu`$ in operator norm. Diagonalize $`D_s=\sum_j l_j|j\rangle\langle j|`$. The probabilities $`a_j=\langle j|S_s|j\rangle`$ and $`a_j l_j`$ give, respectively, $S_s$ and $\tau_s$ by preparing the same unit vectors $`S_s^{1/2}|j\rangle/\sqrt{a_j}`$. Thus on the product labels, $\tau_s^{\otimes n}$ has likelihood ratio $`\mathcal L=\prod_{i=1}^n l_{j_i}`$ relative to $S_s^{\otimes n}$ before that preparation.

Under the first law, $l_j-1$ is centered in $[-s^2/\mu,s^2/\mu]$. Using $l\le e^{l-1}$, independence and the centered moment bound in §1.1 scaled to this interval gives

```math
 \mathbb E\mathcal L^{1/\delta}
 \le\exp\left(\frac{ns^4}{2\mu^2\delta^2}\right)\le e^{1/2}.
```

For each label word the test on the prepared vector has an error probability $g$ in $[0,1]$. Its expectation is $p_u(t)$, so the error on $\tau_s^{\otimes n}$ satisfies by Hölder

```math
 \widetilde p_u(t)=\mathbb E(\mathcal L g)\le e^{\delta/2} p_u(t)^{1-\delta}.
```

Set $d'=d(1-\delta)\ge1-4\delta$ and $`q_u(t)=e^{d't/2}\widetilde p_u(t)`$. Extending the integrands by zero off $[0,T]$ and using concavity of the power $1-\delta$ under $P_0$, (3) gives

```math
 \int_0^T P_0(t)q_u(t)\,dt\le e^{\delta/2}(C+1)^{1-\delta}\le2(C+1).
```

This comparison only bounds the error of the given test. It does not assume that Eve has access to the preparation labels.

### 1.4. A finite analytic contradiction

Choose $u$ with error probability at $x=0$ at least $1/2$, since both signs there use the same state. Let $A$ be its error effect extended by the identity on the purifying factors, with factors reordered. Define

```math
 h(z)=e^{f z^2/8}\left\langle w_0^{\otimes n},
 A(w_0+uz w_1/\sqrt n)^{\otimes n}\right\rangle .
```

The inner product is linear in the second argument, so $h$ is entire. We have

```math
 h(0)\ge 1/2,\qquad |h(z)|\le e^{f(\mathrm{Re}z)^2/4},\qquad
 |h(\sqrt t)|\le e^{-\delta t}\sqrt{q_u(t)}\quad(0\le t\le T). \tag{5}
```

The middle bound uses $(1+f|z|^2/(4n))^{n/2}\le e^{f|z|^2/8}$. For real $z=\sqrt t$ additionally apply Cauchy–Schwarz with $A^{1/2}$. The normalized second vector contributes a factor $\sqrt{\widetilde p_u(t)}$, so the bound is $e^{ft/4}\sqrt{\widetilde p_u(t)}$. Now $(f-d')/4\le-\delta$.

At $z_0=e^{i\pi/4}/4$ one has

```math
 |h(z_0)-h(0)|\le\sqrt{e^{1/64}-1}+1/128<1/4 ,
```

since the unscaled tensor vector has inner product one with $w_0^{\otimes n}$ and the exponential prefactor is a phase. In particular $`|h(z_0)|>1/4`$.

Here is the opposing bound. On the upper half disk $`|w|<T`$, use $`0<\arg w<\pi`$ and the corresponding square root. Define harmonic functions

```math
 b(w)=\mathrm{Re} w-\frac1\pi\mathrm{Im}\big(w\log(w/T)\big),\qquad
 v(w)=\frac2\pi\arg\frac{T+w}{T-w}.
```

On the diameter $b(t)=\max(t,0)$ and $v=0$. On the semicircle $b(w)=(1-\arg(w)/\pi)\mathrm{Re}w\le T$ and $v=1$. By (5) the subharmonic function

```math
 \log |h(\sqrt w)|+\delta b(w)-T v(w)
```

is at most zero on the arc, using $f/4+\delta\le1$. On the negative diameter it is also at most zero. On the positive diameter it is bounded above by $\tfrac12\log(1+q_u(t))$.

A harmonic majorant is therefore the Poisson integral

```math
 G(w)=\int_0^T
 \frac{\mathrm{Im} w}{\pi |w-t|^2}
 \,\frac12\log(1+q_u(t))\,dt .
```

Indeed the kernel is the imaginary part of $1/(\pi(t-w))$. It integrates to one over the full real line and concentrates at any limiting real point, so $G$ takes the specified boundary values at continuity points. On the arc $G\ge0$. To justify the maximum principle even at $`a\in\{-T,0,T\}`$, add to $G$ the sum of $\gamma\log(3T/|w-a|)$ over these points, apply the principle since the subharmonic function is bounded above, then let $\gamma\downarrow0$. Zeros of $h$ cause no problem with the value $-\infty$.

At $w=i s_0$ the kernel equals $P_0(t)$. Extending $q_u$ by zero outside $[0,T]$, Jensen's inequality and (3)–(4) give

```math
 G(i s_0)\le\tfrac12\log\left(1+\int_0^T P_0(t)q_u(t)\,dt\right)
 \le\tfrac12\log(2C+3).
```

At that point $`b=s_0\log(T/s_0)/\pi`$ and $`Tv=(4T/\pi)\arctan(s_0/T)<1`$. Hence

```math
 \log|h(z_0)|\le \tfrac12\log(2C+3)+1-\delta\log T/64
 \le L/2+1-(4+L)<-\log 4,
```

using $`\pi<4`$, $`2\log 2>1`$ and the choice of $K$. This contradicts $`|h(z_0)|>1/4`$ and proves that our binary ensemble has private information greater than $\epsilon$. Repeating the ensemble gives a rate lower bound of $\epsilon/(mn)$ nats per original use. In the centered Pauli application below, with tangent normalized by dividing by the nonzero Bloch multiplier magnitude $|\lambda|$, it suffices to take any integer

```math
 n\ge\max\{4R^2/\lambda^2,\ R^4/(\mu^2\delta^2)\}. \tag{6}
```

Indeed the first term guarantees input domination by half the center, and Bob's normalized SLD has outcomes $\pm1$. No limit of positive rates has been assumed positive.

## 2. Necessity and an equivalent observable criterion

### 2.1. Coding to a large Fisher advantage

For completeness we supply the coding step. Suppose some finite input ensemble has $`\chi_B>\chi_E`$ on a block. Treat that block as one use. Choose $r$ strictly between the two Holevo informations and $`\eta>0`$ such that the two margins exceed $3\eta$. Draw two independent bins, each with $M=\lceil e^{jr}\rceil$ independent length- $j$ words from the product letter law. Send a uniform word in the selected bin. We prove that some such code gives nearly perfect sign decoding by Bob and nearly equal sign states for Eve.

For either output write $\omega_a$ for the letter states, $\omega$ for their average, $s=S(\omega)$ and $`s_c=\sum_a p_a S(\omega_a)`$. Let $\Pi$ project onto eigenvalues in $`[e^{-j(s+\eta)},e^{-j(s-\eta)}]`$ of $\omega^{\otimes j}$ and $\Pi_w$ onto the analogous interval with $s_c$ for the word state $\omega_w$. Both have expected success $1-o(1)$ on $\omega_w$. For the first use the law of large numbers for minus log eigenvalue sampled according to $\omega$. For the second, independently sample a letter and then its eigenvalue at every position. Zero eigenvalues have sampling probability zero. The ranks are at most $e^{j(s+\eta)}$ and $e^{j(s_c+\eta)}$ respectively.

For Bob first project onto $\Pi$ and then test the $2M$ word projectors sequentially, stopping at first acceptance. On the transmitted word, the sum of expected single-test failure probabilities for the desired sequence of answers tends to zero. For the initial projection this follows by typicality. For the correct projector after the initial projection it follows from the same fact and the trace-norm disturbance bound given below. Each earlier independent word projector $\Pi_v$ after the initial projection satisfies

```math
 \mathbb E\mathrm{Tr}\Pi_v\Pi\omega_w\Pi
 \le e^{-j(s-\eta)}e^{j(s_c+\eta)}.
```

To apply a sequential bound, start with the subnormalized post- $\Pi$ purification $\xi$, and use desired projections $`P_i=I-\Pi_v`$ for earlier words and $`P_i=\Pi_w`$ for the correct one. If $`\xi_i=P_i\xi_{i-1}`$ and $\xi_0=\xi$, the norm-squared loss $`D=\sum_i\|\xi_{i-1}-\xi_i\|^2`$ obeys

```math
 D\le 2\mathrm{Re}\langle \xi,\xi-\xi_{\rm last}\rangle
 \le 2\sqrt{D\sum_i\|(I-P_i)\xi\|^2}.
```

The second inequality telescopes the differences, each in the kernel of $P_i$. This proves vanishing expected decoding error since $`r<\chi_B-2\eta`$.

For Eve put $`T_w=\Pi\Pi_w\omega_w\Pi_w\Pi`$. Then $`\mathbb E\|T_w-\omega_w\|_1=o(1)`$. Indeed projection of a state of failure probability $p$ changes it in trace norm by at most $2\sqrt p$ by purifying and expanding the difference of the two outer products. Apply this separately to the two projections on the original state and use trace-norm contraction under compression. Moreover $`\mathrm{Tr} T_w^2\le e^{-j(s_c-\eta)}`$ by its operator norm and trace. For a bin the expected trace norm of the difference between its truncated average and $\mathbb E T_w$ is bounded by

```math
 \sqrt{e^{j(s+\eta)}\, e^{-j(s_c-\eta)}/M}=o(1).
```

This is Cauchy–Schwarz on the range of $\Pi$ and the variance of an independent Hilbert–Schmidt average. Undoing both truncations in expectation proves closeness to $\omega^{\otimes j}$ because $`r>\chi_E+2\eta`$. Thus one can fix realizations with the sum of the two bins' trace errors and the average decoding error tending to zero.

Let the resulting input states of the bins be $\rho_\pm$. One can mix the same vanishing positive fraction of the maximally mixed state into both so that their midpoint is positive definite and the preceding errors still vanish. Use $`\rho=(\rho_++\rho_-)/2,\ X=(\rho_+-\rho_-)/2`$. For either output the SLD information equals the supremum over measurements of

```math
 \sum_i\frac{(p_i^+-p_i^-)^2}{2(p_i^++p_i^-)}
```

where $p_i^\pm$ are the two outcome laws and summands with zero denominator are omitted. Indeed, for an effect $M_i$, $`\mathrm{Tr} M_iY=\mathrm{Re}\mathrm{Tr} M_i L\sigma`$, whose square is at most $`(\mathrm{Tr} M_i\sigma)(\mathrm{Tr} M_iL\sigma L)`$ by Cauchy–Schwarz. Measuring $L$ attains equality. Bob's binary decoding makes this sum tend to one, while Eve's supremum is at most half the trace norm of the difference, $`\|E^{\otimes j}(\rho_+-\rho_-)\|_1/2=o(1)`$. This proves the converse of Theorem 1. Finite ensembles suffice throughout by finite-dimensional convexity, or approximation at a strict margin.

### 2.2. What exact simulation is required at zero private capacity?

**Corollary 2.** $P(\mathcal N)=0$ holds exactly when on every block $m$, for each Hermitian Bob observable $D$, there is a Hermitian Eve observable $J_D$ such that

```math
 E^*(J_D)=B^*(D),\qquad E^*(J_D^2)\preceq B^*(D^2). \tag{7}
```

The choice may depend on the entire observable and the block. There is no requirement of linearity in $D$ or stability under a noiseless reference.

For fixed $\rho$ use the real inner products $`\langle U,V\rangle_T=\mathrm{Tr}\sigma_T(UV+VU)/2`$. The inequality $`F_B\le F_E`$ for all traceless Hermitian $X$ holds also for arbitrary Hermitian $X$ since adding $c\rho$ to a traceless tangent adds $cI$ to both scores and $c^2$ to both squared norms. Thus the map sending $L_E(X)$ to $L_B(X)$ is a well-defined contraction on its span. Extend it by zero on the orthogonal complement. Its adjoint sends $D$ to an unbiased $J$ with $`\mathrm{Tr}\sigma_E J^2\le\mathrm{Tr}\sigma_B D^2`$, by pairing with each $X$.

To obtain a single $J$ for all backgrounds, the set

```math
 \{E^*(J^2)-B^*(D^2)+S:\ E^*(J)=B^*(D),\ J=J^\dagger,\ S\succeq0\}
```

is convex by operator convexity of the square, and closed since a bounded sequence of values bounds $`\|J\|_2`$ by tracing against the maximally mixed input. If it excluded zero, strict separation would give a density matrix $\rho_0$ with a strictly positive lower bound for the pairing, since the set is upward closed. This bound remains positive after adding sufficiently little maximally mixed noise to $\rho_0$, using the uniform lower bound $`-B^*(D^2)`$. That contradicts the fixed-background result. Conversely (7) gives the Fisher inequality immediately from

```math
 F_T=\max_{D=D^\dagger}(2\mathrm{Tr}Y_TD-\mathrm{Tr}\sigma_T D^2)
```

by completing the square. Theorem 1 proves the corollary.

## 3. Sharp Pauli bounds

Let the channel be $`\mathcal N(\rho)=\sum_{a=0}^3 p_a\sigma_a\rho\sigma_a`$, with $\sigma_0=I$ and the three Pauli matrices. For $`\{i,j,k\}=\{1,2,3\}`$ put

```math
 \lambda_i=p_0+p_i-p_j-p_k,\qquad
 m_i=\frac{4p_0p_i}{p_0+p_i}+\frac{4p_jp_k}{p_j+p_k},\qquad
 g_i=\lambda_i^2-m_i, \tag{8}
```

where $0/0$ contributes zero.

**Theorem 3.** The following three conditions are equivalent.

1. Some $`g_i>0`$.
2. The receiver has a strict one-use SLD advantage for some positive definite input and Hermitian traceless tangent.
3. Some finite block has positive private information using code states all diagonal in a common basis of the form $`\mathcal B_1\otimes\cdots\otimes\mathcal B_n`$, with each $\mathcal B_i$ an arbitrary orthonormal qubit basis.

In the positive case a repeated Pauli basis suffices. In the negative case even allowing a different predetermined local basis at each site cannot yield positive private information.

**Center computation.** Write the input as $(I+r\cdot\sigma)/2$ and tangent as $v\cdot\sigma/2$. Bob's Bloch vector is $\Lambda r$ for $\Lambda=\mathrm{diag}(\lambda_i)$. Eve's state in the Kraus basis is $`W+\sum_i r_i V_i`$, where $W=\mathrm{diag}(p_a)$ and

```math
 (V_i)_{ab}=\sqrt{p_a p_b}\mathrm{Tr}(\sigma_a\sigma_i\sigma_b)/2 .
```

Remove zero-probability indices. The $0,i$ entries are real of magnitude $`\sqrt{p_0p_i}`$ and the $j,k$ entries are purely imaginary of magnitude $`\sqrt{p_jp_k}`$. The three supports are disjoint. Thus Eve's scores at the center are $H_i$ with entries $`2(V_i)_{ab}/(p_a+p_b)`$ and Fisher matrix $M=\mathrm{diag}(m_i)$. Bob's is $D=\Lambda^2$. If $`g_i>0`$, take that direction at the center and apply Theorem 1. All input letters commute in that Pauli basis. This gives both 2 and 3, with (6) using $`\mu=\min_{p_a>0}p_a`$.

**Arbitrary backgrounds.** Suppose $M\succeq D$. The antiunitary consisting of entrywise conjugation followed by $\mathrm{diag}(1,-1,-1,-1)$ preserves $W$ and negates all $V_i$ and $H_i$. Thus the expectation of $(a\cdot H)^2$ in Eve's state at $r$ is $a^TMa$, independent of $r$, since the trace against each $V_i$ is real and changes sign. The mean is $a^TMr$. At $r$, testing with $a\cdot H$ minus its mean and optimizing over $a$ in the variational formula gives

```math
 F_E(r,v)\ \ge\ \sup_a \left[2v^TMa-a^TMa+(a^TMr)^2\right]
 =v^TMv+\frac{(v^TMr)^2}{1-r^TMr}.
```

Here $0\preceq M\preceq I$ by (8) and $`|r|<1`$. For instance the maximum is attained by $a=v+r(v^TMr)/(1-r^TMr)$. Bob's information is exactly the same expression with $D$ replacing $M$, by optimizing over the identity and three Pauli matrices. The expression for any such matrix $G$ equals $`\sup_c[(v+cr)^TG(v+cr)-c^2]`$, and is increasing in $G$. This proves the impossibility of 2.

**Product-basis converse.** At a site with basis direction $a$, $|a|=1$, parametrize the diagonal states by $r=ta$, $-1\le t\le1$. Bob's outputs commute and have classical probabilities $(1\pm t\ell)/2$ with $\ell^2=a^TDa$. Measure $`\sum_i a_i H_i`$ on Eve. Its eigenvalue $h$ has law $w_h(1+th)$, where $w_h$ is its center probability, by the SLD equation. Thus $|h|\le1$, $`w_{-h}=w_h`$ by the antiunitary above, and $`\sum_h w_h h^2=a^TMa=m`$. For $`|t|<1`$ the measured classical Fisher information is

```math
 \sum_h\frac{w_h h^2}{1-t^2h^2}
 \ge\frac{m}{1-t^2m}\ge \frac{\ell^2}{1-t^2\ell^2},
```

by convexity in $h^2$ and $m\ge\ell^2$. The right side is Bob's. Along an affine probability line the negative second derivative of Shannon entropy equals this Fisher information. Hence measured Eve entropy minus Bob entropy is concave, including endpoints by continuity. Jensen's inequality gives $I(U;E_{\rm meas})\ge I(U;B)$ for every classical auxiliary and randomized input bit.

For correlated input words replace one classical output at a time in the mutual information. By the chain rule the change is the one-site difference conditioned on all other chosen outputs. Given those outputs the same one-site channel from the input bit still applies, by independent channel noise. Each change toward measured Eve is nonnegative. Bob's simultaneous output eigenbasis loses no Holevo information, and Eve can only lose information by measuring. This rules out 3 and proves the theorem.

### 3.1. The antidegradability comparison

We recall the criterion of [Cubitt, Ruskai and Smith, Theorem 7](https://arxiv.org/abs/0802.1360) with a proof for clarity. A Pauli channel is antidegradable exactly when the four lengths $\sqrt{p_a}$ can close a polygon, allowing collinear sides. Equivalently, the largest length is at most the sum of the others.

To see this, use a reference qubit $R$ and the normalized Bell vector $\Phi=(|00\rangle+|11\rangle)/\sqrt2$. The Choi state on $RB$ is diagonal in $`\beta_a=(I\otimes\sigma_a)\Phi`$ with probabilities $p_a$. Antidegradability is equivalent to extending this state to $RBC$ with identical $RB,RC$ marginals. In one direction apply the antidegrading map to the dilation environment. In the other, a purification of the extension gives an isometry from the input to $BC$ and the purifying system, since its $R$ marginal is $I/2$. Specifically the two coefficients of the reference basis multiplied by $\sqrt2$ are orthonormal isometry columns. Either receiver has the original channel by the Choi identity. The Gram argument in §4 then yields antidegradability.

One may assume support in the symmetric subspace of $BC$. Average with the swap to remove the cross blocks. The antisymmetric block has the form $S_R\otimes|\psi^-\rangle\langle\psi^-|$, with $\psi^-=(|01\rangle-|10\rangle)/\sqrt2$. Replace the singlet there by the normalized symmetric projector, preserving both one-qubit marginals. Purify the resulting state and write its vector as $`\sum_a|\beta_a\rangle_{RB}|e_a\rangle_{CF}`$. The vectors $e_a$ are orthogonal of norms $\sqrt{p_a}$. Contraction with the $BC$ singlet gives

```math
 \sum_a (U_a\otimes I_F)e_a=0,\qquad
 U_a=2(I_R\otimes\langle\psi^-|_{BC})(|\beta_a\rangle_{RB}\otimes I_C).
```

In the computational basis $`U_a=\sigma_a^T\begin{pmatrix}0&1\\-1&0\end{pmatrix}`$, so the four maps are Hilbert–Schmidt orthogonal unitaries. The triangle inequality proves necessity. Conversely choose complex $z_a$ of moduli $\sqrt{p_a}$ with sum zero. Such phases exist by the polygon inequality, since the possible resultant lengths of two segments range from their absolute difference to their sum and the two intervals intersect. With $F$ a qubit take $`e_a=z_a(U_a^\dagger\otimes I_F)\Phi_{RF}`$. Orthogonality gives the required Choi marginal, and the contraction vanishes, so the vector is symmetric on $BC$. This proves sufficiency.

### 3.2. Numerical boundaries with exact formulas

For depolarization $(1-q,q/3,q/3,q/3)$ all three gaps equal

```math
 g_i=-\frac{32q^3-144q^2+144q-27}{9(3-2q)} .
```

The numerator polynomial before the minus sign increases strictly on $[0,1/4]$, with opposite endpoint signs. For the two-Pauli family $(1-q,q/2,q/2,0)$,

```math
 g_1=g_2=\frac{(1-q)(q^2-7q+2)}{2-q},\qquad g_3=(1-2q)^2-q .
```

The third gap equals $(1-q)(1-4q)$, so it is nonpositive from $1/4$ through $1$. These identities prove the two bounds in the introduction. Squaring the polygon criterion gives the antidegradability cutoffs. For $p_0$ the largest weight, antidegradability is equivalent to $`\sum_{i>0}p_i+\sum_{1\le i<j\le3}\sqrt{p_i p_j}\ge1/2`$. The left side is $2q$ and $3q/2$, respectively, up to the change of largest weight. Beyond that change a Pauli relabeling has largest weight at most $1/2$, sufficient on its own.

For independent bit and phase flips with probabilities $a,b\in[0,1/2]$, write $u=1-2a$, $v=1-2b$. The weights in order $I,X,Y,Z$ are $((1-a)(1-b),a(1-b),ab,(1-a)b)$. Both $g_X$ and $g_Z$ equal $u^2+v^2-1$. The Pauli criterion reduces to $1\le\sqrt{a/(1-a)}+\sqrt{b/(1-b)}+\sqrt{ab/((1-a)(1-b))}$, by comparing $\sqrt{p_0}$ to the sum of the other three square roots. Equivalently, writing $\alpha=\arctan\sqrt{a/(1-a)}$ and similarly $\beta$ for $b$, it is $\alpha+\beta\ge\pi/4$, or $u^2+v^2\le1$ since $u=\cos(2\alpha)$ and $v=\cos(2\beta)$. Thus the private converse holds for this entire family. In particular the equal-error cutoff is $(1-1/\sqrt2)/2$. The quantum positivity result reported by Yu, cited below, also covers the strict region of this family.

### 3.3. A necessary condition beyond unital channels

For any qubit channel diagonalize its Bloch linear part by input and output rotations (a signed singular-value decomposition), giving $r\mapsto \Lambda r+c$. Averaging over conjugation by the same Pauli on input and output cancels $c$. The resulting unital map is Pauli, since solving for its four probabilities gives its normalized Choi eigenvalues in the Bell basis. For this twirled channel, a representation of the environment can measure the random conjugation label and recover the corresponding branch environment. At the center with tangent along axis $i$, each branch has the same original Eve information, because input conjugation preserves the center and changes the tangent by at most a sign. By the measurement characterization of Fisher information, twirled Eve information $m_i$ is therefore **at least** the original Eve information. Bob's original information is at least $\lambda_i^2$ by measuring $\sigma_i$ (variance at most one, mean derivative $\lambda_i$). Thus any $`g_i>0`$ for the unital part also certifies positive $P$ for the original channel. When $\lambda_i\ne0$ the indicated measurement has nonzero variance since the background input has full rank. This reasoning uses no convexity assumption on private capacity.

A useful strengthening follows by optimizing Bob's measurement. If $|c|=1$, positivity of both $c+\Lambda r$ and $c-\Lambda r$ in the Bloch ball forces $\Lambda=0$. Otherwise a necessary condition for zero private capacity is

```math
 \lambda_i^2+\frac{\lambda_i^2 c_i^2}{1-|c|^2}\ \le\ m_i
 \quad(i=1,2,3). \tag{9}
```

Indeed the left side is Bob's exact center SLD information along axis $i$ from the qubit variational formula, now at output vector $c$ and output tangent $`\lambda_i e_i`$. We only compare the diagonal entries, since the branch signs need not preserve cross terms.

**Corollary 4.** Let $x\ge y\ge |z|$ be the diagonal multipliers in a signed singular-value decomposition, with $x,y\ge0$. On the entire region $x^2+y^2\ge1$, including its boundary and arbitrary translations, zero private capacity implies antidegradability. In particular any counterexample to the private implication must have $`x^2+y^2<1`$.

For $`x<1`$ use $`p_0+p_1=(1+x)/2`$, $`p_0-p_1=(y+z)/2`$ and the corresponding differences for $`p_2,p_3`$ in (8). They give

```math
 1-m_1=\frac{y^2+z^2-2xyz}{1-x^2},\qquad
 g_1=x^2+y^2-1+\frac{(z-xy)^2}{1-x^2}.
```

Interchanging $x,y$ gives $g_2$. Thus even below this surface a zero-private channel must satisfy

```math
 \frac{(z-xy)^2}{1-x^2}+\frac{x^2c_1^2}{1-|c|^2}
 \le 1-x^2-y^2
```

and its exchanged version, for $`|c|<1`$. On or above the surface, (9) forces $x^2+y^2=1$, $z=xy$ and $`c_1=c_2=0`$ since $`x,y>0`$. Positivity on the two poles gives $|c_3|\le1-xy$, and the Choi principal minor on $|01\rangle,|10\rangle$ sharpens it to

```math
 c_3^2\le (1-xy)^2-(x-y)^2=x^2y^2 .
```

For the endpoint $c_3=-xy$ use the symmetric isometry

```math
 |0\rangle\longmapsto (|01\rangle+|10\rangle)/\sqrt2,\qquad
 |1\rangle\longmapsto ((x-y)|00\rangle+(x+y)|11\rangle)/\sqrt2 .
```

Each marginal has the desired Bloch action, by taking partial traces. Conjugating the input and both outputs by Pauli $X$ gives the other endpoint. Mixing the two extensions realizes every intermediate value. Such an extension implies antidegradability by the Gram argument in §4. Finally $x=1$ forces $c=0$ by the two axis endpoints. Then $`p_2=p_3=0`$, $z=y$ and $g_1=y^2$ directly. Vanishing private capacity forces $y=z=0$, and the remaining dephasing channel has a symmetric extension by copying the measured axis eigenstate to both outputs.

## 4. Both converses for a pure output

**Proposition 5.** Suppose a qubit channel has a pure output. Some pure input gives that output, by extremality. In suitable bases its isometry has the form

```math
 V|0\rangle=|0\rangle e,\qquad
 V|1\rangle=|0\rangle a+|1\rangle b ,
 \quad \|e\|=1,\quad e\perp a .
```

Write $`A=\|a\|^2,\ B=\|b\|^2=1-A,\ c=\langle e,b\rangle,\ C=|c|^2`$. The channel is antidegradable exactly when $C\le A$. If $`C>A`$, its one-use coherent information is positive for sufficiently small nonzero excitation probability.

Indeed, input $\mathrm{diag}(1-t,t)$ gives Bob a state with small-eigenvalue mass $tB+O(t^2)$, and Eve one with small-eigenvalue mass $t(1-C)+O(t^2)$. The simple eigenvalue initially at one has first derivative given by the perturbation's expectation in its eigenvector, which here is $-B$ for Bob and $C-1$ for Eve. This also follows by eliminating the orthogonal block in the eigenvalue equation, whose off-diagonal correction is $O(t^2)$. A state in fixed dimension with total small mass $z$ has entropy $h_2(z)+O(z)$ by conditioning on the small spectrum, where $h_2$ is binary entropy in nats. Thus coherent information is $(C-A)t\log(1/t)+O(t)$. This is the entropy singularity method of [Singh and Datta](https://doi.org/10.1038/s41534-022-00550-2).

For $C\le A$ we construct a symmetric extension directly. Take a new ancillary space with unit vector $e'$ and seek images

```math
 |00\rangle e',\qquad |00\rangle h+(|01\rangle+|10\rangle)y+|11\rangle z .
```

Set $D=AB/(1-C)$, well defined since $C\le\min(A,B)$. We have $C\le D\le\min(A,B)$ by

```math
 D-C=\frac{(A-C)(B-C)}{1-C},\quad
 A-D=\frac{A(A-C)}{1-C},\quad B-D=\frac{B(B-C)}{1-C}.
```

Take $y$ of squared norm $D$ with $\langle e',y\rangle=c$, and $h\perp e'$ and $z$ of squared norms $A-D$ and $B-D$, respectively. We need

```math
 \langle y,h\rangle+\langle z,y\rangle=\langle b,a\rangle.
```

With enough spare dimensions the two terms separately fill complex disks of radii $\sqrt{(D-C)(A-D)}$ and $\sqrt{D(B-D)}$ by choosing the parallel components and completing the norms orthogonally. Their sum of radii is $\sqrt{A(B-C)}$ by the identities above, including zero cases. This covers the target because $a\perp e$. The images are orthonormal, and tracing to either qubit gives the prescribed map on all four input matrix units.

For clarity, any such extension gives antidegradability. Regard the second output and its ancillary system as a dilation environment for the first. In two dilations of the same channel the environmental coefficient vectors obtained by contracting input and output basis elements have identical Gram matrices, hence are related by an isometry on their spans. Apply that isometry to the original environment and trace out the extra ancillary system, extending on unused dimensions by a fixed preparation. This reproduces the receiver state. Antidegradability forces both capacities to vanish by data processing, while a positive coherent information gives positive private information by a pure-state decomposition of the input. This proves Proposition 5.

Thus any counterexample to either implication must send **every** pure input to a mixed state. A rank-three channel has a pure output precisely if its one-dimensional Choi kernel is spanned by a product vector, since
$\langle\bar u\otimes v|J|\bar u\otimes v\rangle$ for the unnormalized Choi operator equals $\langle v|\mathcal N(|u\rangle\langle u|)|v\rangle$. In particular the rank-three search can be restricted to entangled kernel vectors. For rank at most two the kernel contains a product vector since a homogeneous binary determinant of degree two has a complex projective zero (or vanishes identically) on any two-dimensional subspace of $2\times2$ matrices.

## 5. Comparison and limits

* The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1997) reports the older $q\simeq0.191$ positive-capacity benchmark. The distinction between private and quantum communication matters here. The new interval up to $q_D$ is for **private** communication. The earlier rank-two classification is in [Wolf and Pérez-García](https://doi.org/10.1103/PhysRevA.75.012303) and [Cubitt, Ruskai and Smith](https://doi.org/10.1063/1.2953685).
* [Zhu and Wang](https://arxiv.org/abs/2607.24693v3) give a sufficient zero-capacity criterion involving a single linear estimator with completely positive defect. [Hirche](https://arxiv.org/abs/2610.03706) shows that domination in measured $\chi^2$ at every block length suffices for zero private capacity (Figure 2 and §4). This is the direction reproved in §2.1. Indeed measured $\chi^2$ for the pair $\rho+sX,\rho$ is $s^2$ times the SLD information after a channel, by the measurement formula. Conversely any pair with positive definite second argument is of this form. For singular backgrounds one can mix the same vanishing fraction of the maximally mixed input into both arguments. For finite measured divergence the mixed divergence converges to the original by convexity of the classical perspective and lower semicontinuity of the supremum over measurements, and lower semicontinuity also covers infinity. The implication proved in §1 supplies the other direction of this regularized comparison. [Iyer, Ghosal, Ahmed, Meiburg and Smith](https://arxiv.org/abs/2612.21041) prove positivity of the symmetric-side-channel-assisted capacity for every non-antidegradable qubit channel using an auxiliary system. Complete shadowing would preclude their reference-assisted SLD advantage by the variational formula in §2.2 applied with the reference. Their assist cannot simply be discarded. Theorem 1 optimizes over ordinary tensor powers without a reference, and (7) requires separately chosen observables.
* The analytic argument was motivated by the Gaussian decay argument of [Yu](https://doi.org/10.5281/zenodo.25136214) as presented in [Goel, §3](https://hexagonmath.org/2612.01781v1) ([Zenodo record](https://doi.org/10.5281/zenodo.25162752)). Those works concern quantum capacity. Yu reports positivity for unital channels when the two largest Bloch singular values have squared sum above one. Goel reports a depolarizing quantum bound through $q=0.22139222$. Here the analytic function comes from an environment test and first-order purifications of a **classical mixture**. The argument uses a finite half disk and no bosonic channel limit. It does not rely on either preprint's capacity theorem.
* For comparison with classical preprocessing see [Kern and Renes](https://arxiv.org/abs/0712.1494). The more recent [Agentic Information Theory preprint by Mergen](https://www.gokhanmergen.com/agentic-information-theory/papers/qubit-private-quantum-gap.html) reports positive private bounds $0.22662194$ and $0.27599385$ for the two families. Its [accompanying project report](https://www.gokhanmergen.com/agentic-information-theory/problems/private-vs-quantum-capacity-gap.html) already gives the measured less-noisy obstruction and the SLD cutoffs used in the product-basis converse. **The improvement is achievability up to those cutoffs**, including the strict interval between the shared-bias bounds and the obstruction. The report and preprint are cited at the project's own publication pages. These comparisons are to reported results, without a claim of priority over inaccessible work.
* In the remaining Pauli intervals, a witness for positive private capacity would require more than one use for a Fisher gap, and the private-information ensemble could not be diagonal in any one predetermined tensor product of local bases. This does not rule out noncommuting separable ensembles or entangled ensembles. No zero-capacity example outside antidegradability is asserted.

The companion verifier checks the algebraic thresholds, finite-proof scalar inequalities, examples and negative controls with exact rational arithmetic. It does not formalize the analytic or coding arguments or instantiate the very large blocks in (6).
