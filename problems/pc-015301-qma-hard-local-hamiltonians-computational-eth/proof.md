# A fluctuation obstruction for the uniform low-energy ETH test

**PC-15301 · Partial result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A single draw of the Gaussian observables in the energy subspace test generally cannot reproduce a fixed acceptance probability function uniformly over the window. For an explicit small-angle regime we prove a lower bound at scale $t^2 f^2/\sqrt m$, where $t$ is the evolution angle, $f$ is the lower envelope and $m$ is the number of observables. It applies already at window dimension two, allows arbitrary leakage through the phase-estimation filter, and concerns the **exact probability** of the unamplified test. For large windows a second proof gives exponentially small exceptional probability and permits joint, adversarial choices of all matrix entries outside the window. We give a finite promise version in which the only possible YES windows have rank one and the problem is UniqueQMA-complete. These results concern the simultaneous, two-sided, negligible-error reading of [the card][card]. We separately analyze a signed inequality printed in the source.

## 1. Experiment and scope

The starting point is [ITCS 2026, article 10][itcs], Hypotheses 23–24, Algorithm 1 and Theorem 25. The [full version, v2][full] gives Properties 1–2 on p. 32, Hypothesis 5.3, the filter (27), and the exact probability above (28) on p. 36. The known UniqueQMA protocol is prior work. The acknowledgments on p. 10:2 of [ITCS][itcs] also mention a high-energy objection to a Gaussian prescription. Here we ask whether the replacement premise can hold at the stated negligible accuracy in a **low-energy** window. The distinction from the averaged calculation in Proposition 5.7 and Claim 5.8 matters even when the average has a spectral gap.

Use a fixed energy eigenbasis. Write $\|\cdot\|$ for the operator norm of a matrix or the Euclidean norm of a vector, and $\|\cdot\|_F$ for the Frobenius norm. Write $I=[e_0-\Delta/2,e_0+\Delta/2]$, with spectral space of dimension $D\ge1$. Take a core $K$ of $d$ of its basis states. We use $K$ also for their span and $P_K$ for its orthogonal projection. Let $Q$ be any diagonal filter with entries in $[0,1]$ and entries at least $q>0$ on $K$. Set
$$
 W=Q\otimes Q,\qquad Z=W^2,\qquad P=P_K\otimes P_K.
$$
For the conjugate copy we use the conjugate energy basis, so the real diagonal filter has the same entries. This is implemented by conjugating the Hamiltonian on that copy and using the same real spectral function. For real Hamiltonians one can use a real energy basis. We treat the conjugate convention indicated by the bars on the observables in the full version. The first proof also works with two identical copies.

For Hermitian contractions $B_i$ on the whole system and $t>0$ put
$$
 C(B)=\cos\big(t(B\otimes 1-1\otimes\overline B)\big),\quad
 M_B=\frac1m\sum_i C(B_i),\quad T_B=W M_B W,\quad F_B=T_B^2. \tag{1}
$$
Bars mean entrywise conjugation in the paired bases. With identical copies delete the bar. Projecting each auxiliary register back onto its initial uniform superposition after the energy selection gives the amplitude $Q$ on each system. Projecting the control back onto its initial uniform state averages the two opposite evolutions over signs and indices, giving $M_B$. Thus $T_B$ is the all-success amplitude and $\langle\psi,F_B\psi\rangle$ is the probability. The square in (1) includes propagation through **every** intermediate energy. In particular replacing just the quadratic approximation (28) would be a different calculation.

For actual local Pauli operators $A_i$ one has $A_i^2=1$. We impose no such condition on replacements unless stated. The off-diagonal prescription of (2)–(3) in [ITCS][itcs] is
$$
 (B_i)_{ab}= f_{i,ab}g_{i,ab}/\sqrt D,\quad a<b\ \text{in }I,\qquad
 0<f\le f_{i,ab}\le1. \tag{2}
$$
The $g$ are independent circular complex normals with $\mathbb E|g|^2=1$, with the opposite triangle filled by Hermiticity. Envelopes are fixed. We even allow dependence of the envelopes on the index $i$. The first two results require no condition on the diagonals other than feasibility. They therefore cover the smooth deterministic diagonals in the text of the hypotheses.

**Feasibility convention.** A literal unbounded Gaussian entry cannot be part of a contraction on every draw. We count a draw with no admissible completion as a failure of successful replacement. Equivalently, sample the Gaussian data first and allow arbitrary admissible completions wherever possible. In Theorem 1 each whole operator, including completion randomness or a failure flag, is sampled independently across $i$, as in the independent-operator prescription. On failure one may use a dummy contraction in the analysis, retaining the flag. Theorem 2 drops the independence of completions. Conditioning the entire experiment on a feasibility event of probability $1-o(1)$ increases a bound on success probability by at most a factor $1/(1-o(1))$. A change of law of total variation distance $\eta$ adds at most $\eta$ to a probability bound. We make no inference for arbitrary conditioning on rare events.

**Uniformity.** With a fixed effect $F_*$ (in particular $F_A$), absolute probability change at most $\delta$ for every input in the two-copy window implies
$$
 \|P(F_B-F_*)P\|\le\delta. \tag{3}
$$
Indeed the extrema of a Hermitian quadratic form on the unit sphere are its extreme eigenvalues. We use only the core in (3). The bad input is allowed to depend on the draw. We study the two-register input space of Algorithm 1 and do not assume access to any additional distinguishing experiment. A condition on each fixed input separately, or only after averaging over the draw, has different quantifiers. Equation (4) in [ITCS][itcs] and (25) in [the full version][full] display a signed difference without absolute values. Sections 2–4 and 6 concern the card's wording that the probability changes negligibly, interpreted in magnitude. Section 5 treats the distinction explicitly.

## 2. Anti-concentration for the exact probability

**Theorem 1.** Suppose $d\ge2$ and define
$$
 \rho=(d-1)/D,\qquad \beta=q^4 f^2\rho,\qquad
 0<t^2\le\beta/64,\qquad a=q^4\beta t^2/2 .
$$
For any fixed $F_*$ let $p$ be the probability of feasibility and (3). With independent operators,
$$
 p^2\le \frac{64}{m}+\frac{16}{\sqrt m}
             \left(1+\frac{64m\delta}{a}\right).
 \tag{4}
$$
Also $p^2\le15/16$ whenever $2m\delta<a$. Thus if $m\to\infty$ and $\delta=o(a/\sqrt m)$ the success probability tends to zero. The second bound also excludes high probability for bounded $m$ at negligible accuracy when $a$ is inverse polynomial.

### A sign estimate

Treat a complex matrix space with Frobenius norm $\|\cdot\|_F$ as a real Hilbert space. For vectors $v_i$ of which at least $k\ge1$ have norm at least $a$, independent uniform signs satisfy
$$
 \Pr\left\{\left\|\sum_i\sigma_i v_i\right\|\le R\right\}
 \le \frac4{\sqrt k}(1+32R/a). \tag{5}
$$
If $R<a$ the probability is at most $1/2$, by conditioning on all but one long vector.

To prove (5), project onto a standard real Gaussian vector in the span. Each of the $k$ long vectors has projected absolute value below $a/8$ with probability at most $1/8$ by the normal density bound $1/\sqrt{2\pi}<1/2$. By Markov's inequality, with probability at least $3/4$, at least $k/2$ survive. For any fixed sign sum of norm at most $R$, its projection lies in $[-2R,2R]$ with probability at least $3/4$ by the second moment (also true at $R=0$). Thus half the desired probability is at most the joint probability of a good projection and that interval.

Fix a good projection and the signs outside the surviving $\ell\ge k/2$ indices. Absorb scalar signs into the free signs. In any interval of length $a/8$, the subsets of positive signs giving a sum in the interval form an antichain, since a proper inclusion increases the sum by at least $a/4$. A random maximal chain from a uniform permutation meets the antichain at most once, and meets each size-$j$ subset with probability $1/\binom{\ell}{j}$. The fraction of subsets in the antichain is at most $\binom{\ell}{\lfloor\ell/2\rfloor}/2^\ell\le\sqrt{2/(\ell+1)}$. For $\ell=2r$ the fraction at the center is $\prod_{j=1}^r(1-1/(2j))\le (r+1)^{-1/2}$ by summing logarithms and comparing the harmonic sum with an integral. For odd $\ell$ the fraction is no larger than for the preceding even integer. Cover the projected interval with at most $1+32R/a$ intervals of length $a/8$ (one suffices at zero). This proves (5).

### Paired sampling

Draw two independent lists $B,B'$. For each $i$, independently exchange the two whole operators $B_i,B'_i$ with probability $1/2$. The new lists are still independent draws. Write
$$
 Y_i=C(B_i)-C(B'_i),\qquad M_0=(M_B+M_{B'})/2 .
$$
The difference of the swapped effects, compressed by $P$, is exactly
$$
 \frac1m\sum_i \sigma_i L_i,\qquad
 L_i=PW(M_0 Z Y_i+Y_i Z M_0)WP. \tag{6}
$$
Indeed the means after swapping are $M_0\pm\sum_i\sigma_iY_i/(2m)$, so the quadratic terms cancel. Conditioned on the pairs, all $L_i$ are fixed. If both lists succeed, the Frobenius norm of the difference is at most $2d\delta$, since the compressed dimension is $d^2$.

Let $\mathcal R$ erase all entries with either first-register indices equal or second-register indices equal, in the core. This is an orthogonal projection in Frobenius norm. Write $x_i,y_i$ for the off-diagonal parts of the core blocks of $B_i,B'_i$. We claim
$$
 \frac{\|L_i\|_F}{d}\ \ge\
 q^4\left(\frac{2q^4t^2}{d}
 \|x_i\otimes\overline{x_i}-y_i\otimes\overline{y_i}\|_F-11t^4\right). \tag{7}
$$
The two outer $W$ factors retain at least $q^4$ of the Frobenius norm on the core. Temporarily omit them. The spectrum of the generator without $t$ is in $[-2,2]$, so $0\le1-C(B)\le2t^2\,1$, $\|Y_i\|\le2t^2$, and $\|M_0-1\|\le2t^2$. Replacing $M_0$ by the identity costs at most $8t^4$ in operator norm. Each cosine differs from its second-order Taylor polynomial by at most $(2t)^4/24$. In $ZY_i+Y_iZ$ the total further cost is at most $8t^4/3$. After core compression each error has Frobenius norm at most $d$ times the operator bound, even after the erasure. In the quadratic term, the two single-register squares vanish under erasure. The remaining tensor difference has coefficient $t^2$, and each entry is multiplied by a sum of two diagonal entries of $Z$, at least $2q^4$. This proves (7). In the identical-copy case the same computation omits the bars.

### How many long vectors occur?

Use the raw Gaussian entries in each pair and put $u=(x_i+y_i)/\sqrt2$, $v=(x_i-y_i)/\sqrt2$. These are independent and distributed as $x_i$. Since the Frobenius inner product of Hermitian matrices is real,
$$
 \|u\otimes\bar v+v\otimes\bar u\|_F^2
 =2\|u\|_F^2\|v\|_F^2+2|\langle u,v\rangle_F|^2 .
$$
This is also true without bars. The left side is the squared norm of the tensor difference on the right of (7). For $N=d(d-1)/2$, each of $\|u\|_F^2,\|v\|_F^2$ dominates $(2f^2/D)\sum_{j=1}^N E_j$ with independent unit-mean exponentials $E_j$ (the squared moduli, by polar integration). For either vector the probability that the sum of exponentials is below $N/4$ is at most $(e^{3/4}/4)^N\le9/16$, by Markov applied to the negative exponential with parameter 3. The last inequality follows e.g. from the exponential series. Thus with probability at least $(7/16)^2>1/8$ both squared norms are at least $f^2d\rho/4$. Call this a good pair. On feasible lists, (7) then gives
$$
 \|L_i\|_F/d\ \ge\ q^4 t^2\beta(1/\sqrt2-11/64)>a .
$$
All good-pair events are independent. If either list contains a failure, simultaneous success is impossible after any swaps, so the use of raw data for counting is valid.

The count has mean at least $m/8$ and variance at most $m/4$, hence is below $m/16$ with probability at most $64/m$. Apply (5) to $L_i/d$ with $R=2m\delta$ on the complementary event. This proves (4), since simultaneous success has probability $p^2$. Using just the first pair and the $1/2$ bound yields $p^2\le1-(1/8)/2$ for $R<a$. $\square$

## 3. A stronger obstruction in large windows

**Theorem 2.** Keep the parameters of Theorem 1 and use conjugate copies and actual Pauli observables. If $h=d(d-1)\ge8m$, then except on raw Gaussian data of probability at most $\exp(-mh/24)$, **every** feasible completion satisfies
$$
 \|P(F_B-F_A)P\|\ \ge\ \frac{q^4\beta t^2}{12\sqrt m}. \tag{8}
$$
The conclusion holds even if a single rule chooses all completions jointly and knows the actual observables. It is uniform in the exterior filter.

**Proof.** Use the entry permutation $\mathcal J$ mapping a tensor $X\otimes\bar Y$ to $|X\rangle\langle Y|$, where $|X\rangle$ denotes its vector of entries (rows and columns paired on each side). This preserves Frobenius norm. In this representation erasing as in Section 2 restricts both row and column spaces to off-diagonal matrix coordinates. Write $[X]$ for the off-diagonal part of the core compression, viewed as a vector, and write $R=Q^2$. Strip off the two outer $W$ factors of the effect and use
$$
 C(B_i)=U_i\otimes\bar U_i+V_i\otimes\bar V_i,\qquad
 U_i=\cos(tB_i),\quad V_i=\sin(tB_i).
$$
The realignment of the erased core of $M_B Z M_B$ is the positive matrix
$$
 J_B=m^{-2}\sum_{i,j}\ \sum_{X_i\in\{U_i,V_i\},\,Y_j\in\{U_j,V_j\}}
 |[X_i R Y_j]\rangle\langle[X_i R Y_j]| . \tag{9}
$$
Here the inner sum counts all four choices with multiplicity. For the actual list the cosine is $\cos(t)1$ and the sine is $\sin(t)A_i$. The cosine-cosine terms vanish after erasure. Project away the fixed complex span of $[A_iR],[RA_i]$ for all $i$, writing $\Pi$ for the remaining projection. Only sine-sine terms survive, so
$$
 \operatorname{Tr}(\Pi J_A)\le t^4 d. \tag{10}
$$
Indeed the core compression of a contraction has squared Frobenius norm at most $d$.

Let $z_i=\Pi[B_i R]$. We first show that, except with the stated probability,
$$
 m^{-1}\sum_i\|z_i\|^2\ge \beta d/4. \tag{11}
$$
In a real orthonormal basis of Hermitian off-diagonal matrices (symmetric and imaginary antisymmetric pairs normalized by $\sqrt2$), the coordinates of the core data are independent standard real normals scaled by $f_{i,ab}/\sqrt D$. The map multiplying on the right by $R|_K$ has smallest singular value at least $q^2$. Before projecting by $\Pi$, the composite real-linear map on $\mathbb R^h$ has lower bound $q^2 f/\sqrt D$ on unit vectors. Requiring the image to be orthogonal to the discarded complex span imposes at most $4m$ real equations. Thus on a subspace of dimension at least $h-4m\ge h/2$ the lower bound persists. By diagonalizing the real Gram matrix, at least $h/2$ squared singular values are at least $q^4 f^2/D$ (otherwise that subspace would intersect the lower eigenspace). Orthogonal invariance of the real normal now bounds the sum in (11) before division by $m$ from below in distribution by $(q^4 f^2/D)\chi^2_{mh/2}$. For $\ell$ real normals the probability that the sum of squares is below $\ell/2$ is at most $(e^{1/4}/\sqrt2)^\ell\le e^{-\ell/12}$ by integrating $e^{-x^2/2}$ against their individual normal laws and using $\log 2\ge2/3$ (integrate the tangent to $1/x$ at $3/2$). This proves (11).

Project onto the span of the $z_i$ by $S$, of rank at most $m$, with $S\le\Pi$. For each $i,j$,
$$
 \|S[V_i R U_j]-t z_i\|\le (2/3)t^3\sqrt d ,
$$
by $\|\sin(tB_i)-tB_i\|\le t^3/6$ and $\|\cos(tB_j)-1\|\le t^2/2$. Retaining just these terms in (9), positivity and the triangle inequality in the direct sum over $i,j$ give
$$
 \sqrt{\operatorname{Tr}(S J_B)}
 \ge t\sqrt{\beta d}/2-(2/3)t^3\sqrt d
 \ge t\sqrt{\beta d}/3.
$$
Subtract (10) and use $1/9-1/64>1/12$. Frobenius Cauchy–Schwarz with $\|S\|_F\le\sqrt m$ gives $\|J_B-J_A\|_F\ge \beta d t^2/(12\sqrt m)$. Undoing erasure can only increase the Frobenius norm. Restoring the two outer filters retains at least $q^4$ of it. Divide by $d$ to bound the operator norm below and obtain (8). $\square$

## 4. Applying non-clustering to the actual filter

We use normalized energy phases, away from wraparound, and a grid of size $L$. This is the phase convention of the full version’s Assumption 1 and (26). A scalar energy shift changes neither the eigenvectors nor the count ratios if the windows are shifted with it. Let $I_\omega$ be the concentric inner interval, with both endpoints grid points, and take $K$ to be all eigenstates in it. The filter in [the full version][full], (26)–(27), has value
$$
 Q(E)=\sum_{j/L\in I_\omega}\left|\frac1L\sum_{k=0}^{L-1}
                   e^{2\pi i k(E-j/L)}\right|^2 .
$$
The Fourier transform is unitary, giving $0\le Q\le1$. Each inner energy has a selected grid point at distance at most $1/(2L)$. Summing the geometric series and using $\sin x\ge2x/\pi$ on $[0,\pi/2]$ and $\sin x\le x$ there gives a contribution at least $4/\pi^2>2/5$ (at distance zero it is one). For the strict numerical inequality one can integrate $x^4(1-x)^4/(1+x^2)$ from zero to one to get $22/7-\pi>0$.

Use Property 1 at this inner interval, $d/D\ge1-f^{25}$, with $0<f\le1/2$. If $D\ge2$ then $d\ge2$ and $\rho\ge1/3$. With $q=2/5$, the simple range
$$
 0<t\le f/100,\qquad a_0=(2/5)^8 f^2 t^2/6
 \tag{12}
$$
ensures $t^2\le\beta/64$ and $a\ge a_0$. This specializes the non-clustering assumption at the resolution used by the test. One may also apply the theorems for any other $f,q,d$ meeting their explicit inequalities.

**Consequence.** For polynomially many independent observables, inverse-polynomial or constant $f,t$ in (12), negligible error and success tending to one, no infinite subsequence of YES windows can have $D\ge2$. In fact for any finite $m\ge1$, success at least $99/100$ at error $\delta\le a_0/(4m)$ already forces $D=1$ by Theorem 1. If $h\ge8m$, Theorem 2 gives the stronger exceptional-set estimate for conjugate copies without any independence assumption on completions. These exclusions use no complexity separation, locality of the dynamics, or hypothesis that the Hamiltonian was obtained by a particular reduction. For example, broadening the low band of a circuit Hamiltonian into a non-clustered band with multiple states cannot meet this version of the promise. Errors in implementing the test that alter either probability by at most $\epsilon$ uniformly simply enlarge the comparison tolerance by $2\epsilon$.

## 5. The sign of the comparison

A signed requirement $F_A-F_B\le\delta\,1$ on the window only prevents a drop in acceptance. We first give a signed bound under an extra algebraic assumption, extend the absolute comparison to larger angles, and then exhibit a separation.

### 5.1 A signed obstruction with involutive completions

Suppose each completed observable squares to the identity and has the same diagonal on $I$ as its actual Pauli. This is an extra assumption for replacements. Let $\eta=\max_{E\notin I} Q(E)$ (zero for an empty exterior), $0<t\le\pi/4$, $s=\sin t$, and $P_I^{(2)}$ denote the two-copy window projection. Set
$$
 b_s=q^4 f^2\rho s^2/3,\qquad r_s=\sqrt{2s^2\sqrt{\delta+s^4\eta^2}}.
$$
For $d\ge2$ and independent operators the probability of feasibility and the signed inequality for every window input obeys (4) with $\delta,a$ on its right replaced by $r_s,b_s$, respectively. The $15/16$ bound for the squared probability holds if $2m r_s<b_s$. In particular, at constant $q,f,\rho>0$ bounded away from zero and inverse-polynomial $s$, negligible $\delta$ and $\eta=o(1/m)$ suffice for exclusion as $m$ grows.

**Proof.** Write $T_{B,I}$ for the compression of $T_B$ to the window, and similarly for $A$. The amplitude is positive because $M_B=\cos^2(t)1+s^2 m^{-1}\sum B_i\otimes\bar B_i$ and $\cos^2 t\ge s^2$. The compressed effect is its compressed amplitude squared plus a positive leakage term of norm at most $s^4\eta^2$, since only the tensor sum can move the input out and the exterior has filter at most $\eta$. Hence
$$
 T_{A,I}^2\le T_{B,I}^2+(\delta+s^4\eta^2)1,\qquad
 T_{A,I}-T_{B,I}\le\sqrt{\delta+s^4\eta^2}\,1.
$$
For the second step the positive square root preserves order. Indeed integrate $X(X+u1)^{-1}u^{-1/2}/\pi$ for $u>0$ to obtain $\sqrt X$ by scalar diagonalization. The integrand is increasing in $X$ because inversion reverses positive definite order, as seen by conjugating to compare with the identity. Finally use $\sqrt{x^2+c}\le x+\sqrt c$ for $x,c\ge0$.

Restrict the amplitude difference to the core. Its diagonal vanishes by diagonal matching, hence its trace is zero. Its eigenvalues lie in $[-2s^2,\sqrt{\delta+s^4\eta^2}]$. Averaging $(x+2s^2)(\sqrt{\delta+s^4\eta^2}-x)\ge0$ over these eigenvalues gives normalized Frobenius norm (divisor $d$) at most $r_s$. Apply paired sampling now directly to the amplitude difference of two draws. The individual vectors are the compressed
$$
 s^2 W(B_i\otimes\bar B_i-B'_i\otimes\overline{B'_i})W/d .
$$
On a good pair the erasure argument alone gives length at least $q^4s^2 f^2\rho/\sqrt8>b_s$. Equations (5) and the same count prove the assertion. $\square$

For example, in the normalized range $[1/4,3/4]$ with $\Delta-\omega=1/\sqrt L$ and the selected interval also in that range, the geometric series bounds the leakage by $O(L^{-1/2})$. Indeed each selected point at circular distance $x$ contributes at most $1/(4L^2x^2)$, all such distances are at least $1/(2\sqrt L)$ for an exterior energy, and each distance shell $[j/L,(j+1)/L)$ has at most two points. Summation of the inverse squares gives the claim, so one can take $L/m^2\to\infty$.

### 5.2 A larger angle range for the absolute comparison

There is a second use of the amplitude argument. **For the two-sided condition with matching deterministic diagonals**, no involution assumption or independence of completions is needed at high filter precision. For $0<t\le\pi/4$, $d\ge2$, let
$$
 r=\sqrt{\delta+4t^4\eta^2},\qquad r_* = r+6t\sqrt r/q^2 .
$$
For uniform absolute change at most $\delta$ throughout the window, use (4) with $\delta,a$ on its right replaced by $r_*,b_s$. Again $p^2\le15/16$ if $2m r_*<b_s$. This covers the entire stated angle range when $q,f,\rho$ are bounded below, $t$ is at least inverse polynomial, $\delta$ is negligible, and $\eta=o(1/m)$. Indeed $s\ge 2t/\pi$, and then $r_*/b_s=o(1/\sqrt m)$ for polynomial $m$.

**Proof.** Both amplitudes are positive by (1). The leakage term in either compressed effect is positive and bounded by $4t^4\eta^2\,1$ since $\|M_B-1\|\le2t^2$ and the identity does not leak. Applying the square-root argument in both directions gives $\|T_{B,I}-T_{A,I}\|\le r$.

Write $c_t=\cos t$ and $D_{i,a}=\langle a|(1-B_i^2)|a\rangle$. For $x,y\in[-1,1]$ the function $\cos(t(x-y))$ is concave in each coordinate separately. Its excess above linear interpolation at $x=\pm1$ is concave, vanishes at the ends and has midpoint value $(1-c_t)\cos(ty)\ge t^2/8$, since $1-c_t\ge2t^2/\pi^2$ and $c_t\ge1/\sqrt2$. Thus the excess is at least $(1-|x|)t^2/8\ge(1-x^2)t^2/16$. Interpolate also in $y$ to get
$$
 \cos(t(x-y))\ge c_t^2+s^2xy+
                (t^2/16)(2-x^2-y^2).
$$
Integrate against two independent copies of the spectral measure of $B_i$ in $|a\rangle$. This gives the diagonal of $C(B_i)$ at $|a,a\rangle$. The first two terms integrate to the corresponding actual Pauli diagonal by matching means. The filter contributes at least $q^4$ on the core. Therefore
$$
 \frac1{md}\sum_{i=1}^m\sum_{a\in K} D_{i,a}\le \frac{8r}{q^4t^2},
 \tag{13}
$$
where the sum runs over all $m$ indices and the $d$ core states.

Form $\widetilde T_B$ by using $c_t^2 1+s^2 B_i\otimes\overline{B_i}$ in place of $C(B_i)$ in (1). For each of $\cos(tx)-c_t$ and $\sin(tx)-sx$ the absolute value is at most $t^2(1-x^2)/2$ on $[-1,1]$. This follows by the endpoint interpolation error, or by adding and subtracting that parabola and using the second derivative bound. Hence each of the two one-copy errors, compressed to $K$, has Frobenius norm at most $(t^2/2)\sqrt{\sum_{a\in K} D_{i,a}}$ by functional calculus and $(1-x^2)^2\le1-x^2$. Expand the two tensor differences by telescoping. In the four resulting terms the other factor has Frobenius norm at most $\sqrt d$ on the core. Cauchy–Schwarz in $i$ and (13) imply
$$
 \|P(T_B-\widetilde T_B)P\|_F/d
 \le 2t^2\sqrt{8r/(q^4t^2)}\le 6t\sqrt r/q^2.
$$
Consequently $\|P(\widetilde T_B-T_A)P\|_F/d\le r_*$. The latter event depends only on the raw core blocks, which are independent, regardless of the completion rule. Apply the last paired amplitude argument of Section 5.1 to that event. $\square$

### 5.3 Norm-one completions need not satisfy the same obstruction for the signed test

Here is an explicit distinction even at exponentially large $D$. Use $k$ pinned qubits and $k$ free qubits with
$$
 H=\tfrac38\,1+\frac1{8K_0}\sum_{j=1}^k |1\rangle\langle1|_j ,
$$
where $K_0$ is the least power of two at least $k$. Center at $3/8$, take $L=(64K_0)^2$, $\omega=2/\sqrt L$, $\Delta=3/\sqrt L$. Every energy is a grid point and $Q$ is exactly the projector onto the pinned-zero sector. The inner and outer windows coincide spectrally, with $D=2^k$. Choose polynomially many distinct nonempty products of at most six pinned $X$ operators. All compress to zero. The actual window effect is $\cos^4(t)1$.

Take $f_{i,ab}=f=1/128$ and diagonal zero in the window. With probability tending to one, every prescribed block has norm $\le1/4$. To see this, for a unit vector $z$ and a block $G$, $z^\dagger Gz$ is centered real normal of variance $(2f^2/D)\sum_{a<b}|z_a|^2|z_b|^2\le f^2/D$. The moment generating function gives probability at most $2e^{-D/(128f^2)}$ for absolute value above $1/8$. A maximal $1/4$-separated subset of the unit sphere has at most $9^{2D}$ points by disjoint balls of radius $1/8$ inside the ball of radius $9/8$. It is a net by maximality. Approximating an extremal eigenvector by a net point costs at most $\|G\|/2$ in quadratic form. The union bound over the net and $m$ proves the estimate.

Complete each good block by the identity on the exterior, with no cross entries. These are norm-one Hermitian operators. In the window each two-copy generator has norm at most $1/2$. Thus $F_B\ge\cos^2(t/2)1>\cos^4(t)1$ for $0<t\le1$. The signed difference is strictly negative on every input, whereas the absolute error is bounded below even at fixed small angle. This family illustrates the quantifier issue only. It gives no hardness conclusion.

## 6. An exact complexity classification in the small-angle regime

Here is a finite version so the quantifiers in a complexity statement need no asymptotic interpretation. Use deterministic polynomial-time promise-preserving many-one reductions. As usual, UniqueQMA requires a polynomial quantum verifier whose acceptance operator on YES inputs has largest eigenvalue at least $2/3$ and all other eigenvalues at most $1/3$. On NO inputs all eigenvalues are at most $1/3$. This is equivalent to the accepting-vector and orthogonal-complement formulation by the variational principle. We use the standard circuit convention allowing uniformly specified constant-size gates computable to polynomial bit precision. Local terms are given to polynomial precision, have polynomial total norm bound, and have bounded locality. For definiteness the constructed terms may be rounded to rational entries as below.

**Promise problem.** Use the following specialization of low-energy Hamiltonian testing.

* The spectrum is normalized into $[1/4,3/4]$. Thresholds are $e_0$ and $b>e_0+\Delta/2$, with inverse-polynomial separation from that edge. The center and grid parameters are known, with $O(\log n)$ bits, $L$ a power of four bounded by a polynomial, $\omega=\Delta-1/\sqrt L>0$, and inner endpoints on the grid. The entire outer interval is in $[1/4,3/4]$.
* On YES the ground energy is at most $e_0$, $D\ge1$, $d/D\ge1-f^{25}$, and the independent replacement promise of Sections 1 and 4 holds for (1), with deterministic diagonal equal to the actual energy-basis diagonal and with the smoothness bound of Property 2 (range at most $f^7$). Use fixed $f=1/128$ and $t=f/128$, for example. Require success at least $99/100$ with uniform absolute error at most $a_0/(4m)$, or impose any smaller nonnegative tolerance. The event includes feasibility. The listed Pauli observables are distinct and constant local. One may require $n^4\le m<2n^4$ for sufficiently large instances.
* On NO the ground energy is at least $b$. No replacement condition is imposed then.

The YES condition permits a witnessing choice of energy basis, envelopes and independent completion laws satisfying the prescription. With deterministic diagonal and $D=1$ there are no off-diagonal draws and one may use the actual operators as the completions. The classification requires this convention at dimension one. It does not assume that a rank-one window displays physical thermalization.

**Theorem 3.** This problem is UniqueQMA-complete, also with zero comparison tolerance. Consequently it is QMA-hard under these reductions if and only if $\mathrm{QMA}=\mathrm{UniqueQMA}$. If one instead requires $D\ge2$ on YES, the specified small-angle promise has no YES instances.

**Membership.** By Section 4, on YES there is precisely one state up to phase in the window and it is in the inner interval. No other eigenvector has energy in the outer interval. On NO the outer interval is empty. Test whether the energy lies within the interval halfway between the two intervals, so each relevant eigenvalue has distance at least $g=1/(4\sqrt L)$ from the nearest decision boundary. In ideal phase estimation with a power-of-two grid of size $N_0\ge 12/g^2$ the probability of circular error at least $g$ is at most $1/(4N_0g^2)\le1/48$ by the same geometric-series bound, summed over at most $N_0$ grid points. The measurement is diagonal in the energy basis and separates the unique accepting direction.

For clarity, the controlled powers use times bounded by $2\pi N_0$. For $H=\sum_j H_j$ and $B=\sum_j\|H_j\|$, replacing a time-$u$ evolution by $r$ products of the term evolutions at time $u/r$ costs at most $u^2 B^2/r$ in norm. The two single-step functions agree to first order at zero and each second derivative has norm at most $B^2$ by the product rule and unitarity. Sum the single-step errors by telescoping. This also holds with controls. The inverse Fourier transform on $l$ qubits uses $O(l^2)$ elementary gates by factoring each Fourier column into the single-bit phases of its binary fraction (Hadamards and controlled phases followed by bit reversal). Polynomial $r$ and polynomial gate precision therefore achieve total unitary error below $1/48$. This changes any acceptance probability by at most $1/24$ by expanding the difference of quadratic forms. The UniqueQMA inequalities follow. This proof does not use any random-matrix upper bound.

**Hardness.** We give the details to control the location and width of the window. The background result that a unique local Hamiltonian problem is UniqueQMA-complete appears in [The Pursuit of Uniqueness][unique], Theorem 5 and Section 6.1. The following construction derives the bounds needed here directly.

Let $E$ be the original verifier effect on witnesses. Run the verifier, project onto rejection, undo the verifier, and project its ancillas back to zero. Reject only if both projections succeed. The joint rejecting amplitude on witnesses is $1-E$, so the new rejection effect is $(1-E)^2$. This can be implemented unitarily before the final readout by storing the first result and reversibly computing the second predicate and their conjunction in fresh bits. On YES some witness has rejection at most $1/9$, and on its orthogonal complement rejection is at least $4/9$ by choosing a top eigenvector of $E$. On NO rejection is at least $4/9$ everywhere.

Pad this circuit by identities to $T$ gates $U_j$, with $M=T+1\ge4$ a power of two. Use the $T$-qubit unary clock $|j\rangle=|1^j0^{T-j}\rangle$ for $0\le j\le T$. Define $H_0$ as the sum of the following positive terms.

1. Penalize each adjacent $01$ by one.
2. For gate $j$, on clock sites $j-1,j,j+1$ use strings $l=100$, $r=110$, with fixed end sentinels $1$ at site zero and $0$ at site $T+1$. Add
$$
 1\otimes(|l\rangle\langle l|+|r\rangle\langle r|)
 -U_j\otimes|r\rangle\langle l|-U_j^\dagger\otimes|l\rangle\langle r| .
$$
This is positive by the squared norm of a difference. At an endpoint omit the fixed sentinel in the local operator.
3. For each ancilla penalize its being one when clock bit 1 is zero.

The legal clock space is invariant under each term, since the transition only exchanges legal times $j-1,j$ on that space. Its orthogonal complement has energy at least one by the clock penalty. On the legal space conjugate by the block diagonal of the successive circuit prefixes to remove the propagation gates. The propagation form becomes $\sum_{j=1}^T\|x_j-x_{j-1}\|^2$. The initial term at time zero counts nonzero ancillas. In the sector of initially zero ancillas the kernel consists of constant sequences. For a zero-mean sequence,
$$
 \sum_j\|x_j\|^2=(2M)^{-1}\sum_{j,k}\|x_j-x_k\|^2
 \le M^2\sum_{j=1}^T\|x_j-x_{j-1}\|^2
$$
by telescoping and Cauchy–Schwarz. In every other initial sector bound each $\|x_j\|^2$ by $M$ times $\|x_0\|^2+\sum_{l=1}^T\|x_l-x_{l-1}\|^2$ by the same inequality. Thus the kernel is exactly the isometric image of the witnesses as uniform circuit histories and the complement has energy at least $\gamma=M^{-2}$.

Let $V$ penalize the new rejection bit at final time (last clock bit one). Set
$$
 \lambda=1/(64M^3),\quad u=\lambda/M,\qquad H_1=H_0+\lambda V .
$$
On histories the compressed $V$ is the new rejection effect divided by $M$. In YES a history gives energy at most $u/9$. On the orthogonal complement of this history, or everywhere in NO, split a vector as $x+y$ in the kernel and its complement. The quadratic form is bounded below by
$$
 (4u/9)\|x\|^2+\gamma\|y\|^2-2\lambda\|x\|\|y\|
 \ \ge\ (4u/9-2\lambda^2/\gamma)\|x\|^2+(\gamma/2)\|y\|^2 .
$$
Since $2\lambda^2/\gamma=u/32$, the latter is at least $(4/9-1/32)u\|x+y\|^2>3u\|x+y\|^2/8$ for nonzero vectors. By the variational principle this bounds the second eigenvalue in YES and the first in NO.

Add as many pinned-zero qubits as the current system size, with unit penalties for ones. The same bounds hold, since any pin excitation costs at least one. With $n$ the new qubit count, use the least power of two $m\ge n^4$ and any $m$ distinct weight-six products of pinned $X$'s. Enough exist for all sufficiently large $n$ since $\binom{n/2}6/n^4\to\infty$. Constant padding ensures this inequality. These Pauli diagonals vanish in the window. A single pin excitation suffices to leave the low space.

Scale the sum by an inverse power of two $\alpha$ so that its norm is at most $1/4$ using the sum of term bounds, choosing the largest such dyadic scale at most one. Put $v=\alpha u$, add $c\,1$ with $c=3/8$, and take
$$
 e_0=c+v/8,\quad b=c+3v/8,\quad
 \omega=v/4,\quad \Delta=3v/8,\quad L=(8/v)^2 .
$$
The inner interval is $[c,c+v/4]$, the outer one $[c-v/16,c+5v/16]$. Both inner endpoints are grid points and $\Delta-\omega=1/\sqrt L$. All parameters are efficiently specified with $O(\log n)$ bits. The ideal spectrum lies in $[3/8,5/8]$. If finite rational terms are desired, round the unscaled circuit part before scaling to total operator error at most $u/1024$, retaining Hermiticity and leaving pins exact. Entrywise precision inverse polynomial suffices by bounded local dimension and polynomial term count. Each eigenvalue moves by at most $v/1024$ by the variational principle. The strict margins $1/9+1/1024<1/8$ and $4/9-1/32-1/1024>3/8$ preserve all promises.

In YES the unique lowest state lies in the inner interval, all others above the outer one. Non-clustering holds with ratio one. Smoothness is automatic and the actual Pauli completions give equality of probabilities. In NO the ground energy is above $b$. This proves hardness. Composing reductions with membership gives the stated equivalence, using $\mathrm{UniqueQMA}\subseteq\mathrm{QMA}$. $\square$

## 7. Limits and references

The result excludes a nontrivial band for the specified verifier and scales. It does not separate complexity classes. It does not address an experiment chosen only after amplification, a promise allowing a sufficiently small **constant** comparison error as mentioned after Hypothesis 24, a draw averaged before the comparison, or a promise for different observables with correlated in-window data. The small-angle restriction and independent sampling in Theorem 1 are explicit. Theorem 2 trades independence of the completions for a dimension condition. Section 5.1 requires involutions for its signed result. Section 5.2 extends the two-sided exclusion to larger angles with diagonal matching and leakage control. Theorem 3 uses the deterministic-diagonal, singleton-allowed convention. These distinctions prevent inferring a general resolution of PC-15301.

* [Physics Commons PC-15301][card] gives the question and its prior-progress statement.
* [On the Complexity of Unique Quantum Witnesses and Quantum Approximate Counting, ITCS 2026][itcs], especially pp. 10:13–10:16, specifies the computational replacement and energy test.
* [Full preprint, arXiv:2410.23811v2][full], Section 5, pp. 31–38, supplies the two smoothness properties, experiment, filter and probability calculation.
* [The Pursuit of Uniqueness, arXiv:0810.4840][unique], Theorem 5 and Section 6.1, provides the context for the unique-Hamiltonian reduction.

[card]: https://openrsi.foundation/openrsi-physics/commons/p/PC-015301/
[itcs]: https://drops.dagstuhl.de/storage/00lipics/lipics-vol362-itcs2026/LIPIcs.ITCS.2026.10/LIPIcs.ITCS.2026.10.pdf
[full]: https://arxiv.org/pdf/2410.23811v2
[unique]: https://arxiv.org/pdf/0810.4840
