# A certified finite-time benchmark and limits on inferring spin memory

**PC-6536. Partial result.** I obtain bounds on the physical observable, a finite-size error estimate for both computing platforms, and a test with explicit competing hypotheses. Whether quantum simulation outperforms the best applicable classical method remains open, as does localization near the test point.

Write $`Z_j,X_j`$ for Pauli operators and set

```math
 U=K D,\qquad K=e^{-ig\sum_j X_j},\qquad
 D=e^{-i\sum_j (JZ_jZ_{j+1}+h_j Z_j)},\qquad
 g=J=1/W .
```

The ring fields are independent uniform on $[0,2\pi]$, fixed through the entire evolution. Use $(A,B)=2^{-L}\mathrm{Tr}(A^\dagger B)$. Translation invariance after averaging makes the question's site average equal to $`C_L(t)=\mathbb E(Z_0,U^{-t}Z_0U^t)`$. Define

```math
 C(t)=\lim_{L\to\infty}C_L(t),\qquad
 p=\lim_{T\to\infty}T^{-1}\sum_{t=0}^{T-1}C(t).
```

Both limits exist as shown below. The second measures stationary local memory and equals the ordinary long-time limit if the latter exists. Oscillatory memory at a nonzero frequency is a different observable.

## Results and comparison

I chose $g=J=\arctan(1/4)$, or $W=4.08198815\ldots$, because it gives rational rotation data near the finite-size crossing extrapolation $3.97\pm0.03$ in Fig. 7 of [Zakrzewski, §§9–10](https://arxiv.org/abs/2604.12464v2), from [Sierant et al.](https://doi.org/10.1103/PhysRevB.107.115132). This locates a regime of interest, without assuming a thermodynamic critical point. [Falcão et al., Eq. (6)](https://doi.org/10.1103/xfp5-hhs4) study magic in quenches of a static random-bond transverse-field Ising Hamiltonian. Their state-complexity observations give no lower bound for this scalar Floquet average.

* **Finite size.** For any realization, an odd open window of width $n$ gives the exact central return through $t=n$ on every ring $L\ge n$. At fixed nonzero error, a sufficient asymptotic width is only $(|\sin(2/W)|+o(1))t$. Here the coefficient is $8/17$. For example 137 sites suffice through 264 kicks with absolute boundary error below 0.000558. A state-vector method then has an upper bound with exponential part $2^{(8/17+o(1))t}$ at fixed precision in the large-ring regime.
* **Thermodynamic data.** I compute the entire functions $C(t\mid h_0)$ through $t=14$, integrating out all other disorder exactly. In particular $`0.71205287<C(14)<0.71205288`$. The sharp upper endpoint for $p$ from those conditional moments and spectral positivity alone lies in $(0.7275474,0.7275477)$. Thus **$`p<0.7275477`$** for the specified model. Using only the averaged moments gives 0.73012140 to eight decimal places. Two explicit positive spectral completions of these same conditional data have **exactly constant averaged correlations at all lags from 236 on**, one at **0** and one at **0.72739**. The latter is within 0.000158 of the sharp upper endpoint. These completions are not asserted to be kicked Ising models.
* **Discrimination.** A weighted average over lags 236–264 distinguishes $p\ge0.45$ from $|C(t)|\le0.05$ throughout that window with at least 99% confidence under the execution budget in §5. This needs no rate of approach under the persistent hypothesis. Both hypotheses are consistent with all 14 conditional lags at the level of positive spectra. These are resource estimates. The actual chain may satisfy neither hypothesis.
* **Classical comparator.** [Sonner, Lerose and Abanin, Eqs. (3)–(8), Fig. 2 and supplement](https://arxiv.org/abs/2012.00777v4) already compute this thermodynamic autocorrelation by a disorder-averaged influence matrix, discuss half-time iteration and temporal matrix product states (MPS), and relate the long-time average to a second moment. Their exact implementation reports $t=12$, with approximate calculations at longer times and sensitivity to bond dimension. I use their physical construction. The additions here include a reduced integer contraction retaining the central field, exact rank witnesses, a uniform finite-size bound, and optimal conditional spectral limits with a quantified alternative transient. The rank witnesses concern exact representations only. I also give a sufficient scalar error test for approximate contractions in (7).

## 1. A return bound uniform in the disorder

Let $C^{\rm op}_n(t)$ denote the expectation on $[-r,r]$, $n=2r+1$, at the center, with the two outside bonds removed. Bounds below also hold before averaging with the interior fields matched. Put $s=|\sin(2g)|=|\sin(2J)|$. For $`z>1,\lambda>1`$ satisfying

```math
 \lambda-\lambda^{-1}\ \ge\ s(z-z^{-1})
```

I obtain, for $L\ge n,\ t\ge1$,

```math
 \boxed{\quad |C_L(t)-C^{\rm op}_n(t)|
 \le {4\lambda^{2t-2}\over (1-\lambda^{-4})z^{2n}}.\quad} \tag{1}
```

The difference vanishes if $t\le n$. Thus all sufficiently large rings agree at each fixed time and (1) also bounds the error relative to $C(t)$. This is a bound for a return in the normalized trace inner product.

**Proof.** Work in the orthonormal basis of Pauli strings. Use the forward conjugations $`A=\mathrm{Ad}_K,\ B=\mathrm{Ad}_D`$, with $\mathrm{Ad}_V(P)=VPV^\dagger$. Cyclicity gives the same return amplitude as in the question. These are real orthogonal matrices. The first diagonal layer acts trivially on $v=Z_0$. The remaining chronological sequence is $A,B,A,\ldots,B,A$, with $t-1$ diagonal layers. Let $B_0$ be the cut version acting on the same space, leaving any exterior evolution disconnected. For $L=n$ remove the closing bond. A one-site self-bond has no effect.

On the interior call a letter active when it is $X$ or $Y$. For a string $P$ put

```math
 d_+(P)=\max\big(\{0\}\cup
 \{2j+{\bf1}_{P_j\ {\rm active}}:P_j\ne I\}\big),\qquad
 d_-(P)=d_+(P\text{ reflected}).
```

Use the two diagonal weights $`H_\pm(P)=z^{d_\pm(P)}`$. Each interior layer $G=A,B_0$ and each inverse has
$`\|H_\pm G H_\pm^{-1}\|_2\le\lambda`$, in the Euclidean operator norm on coefficients. Here and below the interior subspace has identity letters throughout the exterior.

For $A$ the support stays fixed. At the rightmost occupied site only the $Y,Z$ rotation can change the right exponent, by one. All other rotations within that support commute with the weight. For $B_0$ the active set stays fixed. With rightmost active site $j$, any inactive $Z$ strictly beyond $j+1$ is frozen. Otherwise the only possible change in the right exponent comes from the bond $(j,j+1)$, toggling $I,Z$ at $j+1$ and interchanging active letters at $j$ in a Pauli rotation. The remaining commuting gates preserve the exponent. With no active sites nothing changes. Clipping at zero can erase the difference. The left argument is identical. A tilted two-dimensional rotation has determinant one and squared Frobenius norm $2+s^2(z-z^{-1})^2$ when the exponent changes by one. Its singular values are $\rho,\rho^{-1}$ with $\rho-\rho^{-1}=s(z-z^{-1})$. This proves the bounds.

Let $Q$ project onto interior strings active at at least one endpoint. Just before successive diagonal layers, collect and remove the $Q$ component, propagating the rest by the cut circuit. Write $f_j$ for what is removed at the $j$-th encounter opportunity, after $2j-1$ layers. Start the analogous process from the other end using inverse layers and denote its outputs by $b_k$. Since the projections commute with both weights, the sum of the squared weighted norms, discounted by $\lambda^{-2}$ per layer, cannot increase, including the accumulated removed pieces. Initially that sum is two. On $Q$ at least one weight is $z^n$. Therefore

```math
 \sum_{j\ge1}\lambda^{-2(2j-1)}\|f_j\|^2\le2z^{-2n},
 \qquad
 \sum_{k\ge1}\lambda^{-2(2k-1)}\|b_k\|^2\le2z^{-2n}. \tag{2}
```

Also $`f_j=b_j=0`$ for $`j<r+1`$, since before that the endpoint cannot yet be active. Each half-layer raises either exponent by at most one.

For clarity, the exact difference is

```math
 \sum_{\substack{j,k\ge1,\ m\ge0\\j+k+m=t}}
 b_k^T\big[B(AB)^m-B_0(AB_0)^m\big]f_j . \tag{3}
```

Indeed, until first reaching $Q$ on the input to a diagonal layer, propagation stays interior and the two versions coincide. The same is true backwards at the outputs. More formally, the interior subspace with no endpoint active is invariant under both diagonal maps and their inverses, on which they agree. At a first removed piece $f_j$, projection onto that subspace immediately after its diagonal layer gives zero. Expand the suffix backwards until the last encounter, allowing it to be on that very layer. All intervening propagation is unrestricted. Terms with no encounter cancel. This gives (3), including excursions outside and returns. It proves exactness for $`t<2r+2`$.

To sum (3), set $a=\lambda^{-2}$, $|w|=1$. The middle generating function is

```math
 M(w)=\sum_{m\ge0}(aw)^m[B(AB)^m-B_0(AB_0)^m].
```

Its norm is at most $2/(1-a^2)$. Indeed, after left multiplication by $A$ each of the two series has the form $V(I-awV)^{-1}$ for a unitary $V$. For $|u|=1$, $u/(1-awu)$ lies on the circle with center $a\bar w/(1-a^2)$ and radius $1/(1-a^2)$, by direct subtraction. Diagonalize the two finite unitaries separately and cancel the common center. Multiply $M$ on the right by $`\sum_j w^j\lambda^{-(2j-1)}f_j`$ and on the left by the transpose of the corresponding $b$-series (truncate both at $t$). The coefficient of $w^t$ is (3) times $\lambda^{-(2t-2)}$. Fourier extraction, Cauchy–Schwarz and orthogonality of monomials give (1) by (2).

For $`0<s\le1`$, take $z=e^\eta$, $\log\lambda=\mathrm{arsinh}(s\sinh\eta)=s\eta+O(\eta^3)$. With $\eta=(\log t/t)^{1/3}$ a sufficient odd width for any fixed boundary tolerance is $st+O_s(t^{1/3}(\log t)^{2/3})$, capped by the exact width (round up to odd). For $s=0$ the spin simply remains or reverses on every kick. For rational checks of (1), a slightly oversized $\lambda$ is allowed by the proof. Selected rows follow.

| kicks | open width | $z$ | $\lambda$ | boundary error at most |
|---:|---:|---:|---:|---:|
| 24 | 17 | 3.453 | 1.9909341 | 0.000122618 |
| 64 | 39 | 2.360 | 1.5544860 | 0.000054506 |
| 264 | 137 | 1.700 | 1.2952407 | 0.000557255 |
| 1,024 | 503 | 1.405 | 1.1763357 | 0.000465015 |
| 10,000 | 4,753 | 1.177 | 1.0799937 | 0.000543795 |


## 2. Exact disorder integration and classical tensor networks

Here $`c=\cos(2g)=15/17,\ s=\sin(2g)=8/17,\ D_* =17`$. Write $K_1=(4I-iX)/\sqrt{17}$. A paired computational path at a site has letters $a=(a^+,a^-)$ in the order $++ , -- , +- , -+$, with signs valued in $`\{1,-1\}`$. Define

```math
 q(a)=(a^+-a^-)/2,\quad q(x)=\sum_iq(x_i),\quad
 T_{ab}=(K_1)_{a^+ b^+}\overline{(K_1)_{a^- b^-}},\quad
 V_{ab}=\exp[-iJ(a^+b^+-a^-b^-)] .
```

Write $`T[x]=\prod_{i=1}^{m-1}T_{x_{i+1},x_i}`$ for length $m$. Both local matrices are symmetric. The paths are obtained by inserting the $Z$ basis on the amplitude and its conjugate. The field phase is $e^{-2ihq(x)}$, so averaging imposes **one** condition $q(x)=0$ for the entire site. The first diagonal layer cancels and the $m=t-1$ remaining layers occur between kicks.

### Influence recursion

For a fixed neighboring path $x$ let $I_m(x)$ be the averaged factor from one semi-infinite side. An empty side gives the all-ones array. Adjoining a site applies the linear map

```math
 (\mathcal T_m H)(x)=\tfrac12\!
 \sum_{\substack{y:\ q(y)=0\\q(y_1)=q(y_m)=0}}
 T[y]H(y)\prod_{i=1}^m V_{x_i y_i}. \tag{4}
```

The endpoint equalities follow because the side starts maximally mixed and is traced out, so the first and last single-spin kicks cancel. Equivalently, the influence is the normalized trace of one conditional side evolution times the adjoint of the other. Identical first or last driving signs cancel by unitarity and trace cyclicity. Hence delete equal-branch letters from either end of $x$ until both ends are off-diagonal or the word is empty. The empty value is 1. Applying (4) reduces the required inner length by two for $m\ge2$, so $\lceil m/2\rceil$ bath sites suffice. These arguments can all be made on a finite side before stabilizing. Global flip of $x$ leaves $I$ unchanged by flipping the bath and its fields. The influence is real, since $T[y]$ between equal-branch endpoints is real (the total number of flips is even), and flipping $y$ conjugates the phases in (4). Induct from the empty side.

For the nonempty trimmed words take the first letter $+-$ by global flip and write $\sigma=\pm1$ for the charge of the last letter. The one-letter case gives $I_1=c$, and $I_2=c^2-\sigma s^2c$ follows by summing two diagonal bath letters. At $m=d+2,\ d\ge1$ the array over the middle $d$ letters is exactly

```math
 I_m(+- ,\,\cdot\,,\sigma)=\tfrac12 V^{\otimes d}
 \left[{\bf1}_{q(y)=0} T[y]\, I_d(y)\, L_+(y_1)L_\sigma(y_d)\right]_{|y|=d},\tag{5}
```

where the last argument denotes the corresponding off-diagonal letter, and

```math
 L_\sigma(a)=\sum_{u=\pm1}T_{a,(u,u)}e^{-2iJ\sigma u}
 =(c-i\sigma sc,\ c+i\sigma sc,\ \sigma s^2,\ -\sigma s^2)_a .
```

This is just (4) with the end sums performed. Thus only the balanced inner entries have to be retained for the next length.

### Central spin and integer implementation

Keep $h=h_0$ fixed. If all internal central letters are diagonal the two sides give 1 and the return is $c^t$ by the two-state transition matrix $|K_1|^2$ (entrywise). Otherwise, trim the diagonal prefix and suffix. For a remaining block of length $m$, fix its first charge to $+1$. The flipped block supplies the conjugate phase. Its contribution including the two boundary kicks and its flipped partner is summed as

```math
 B_m(h)=-s^2\!
 \sum_{\substack{|x|=m,\ q(x_1)=1\\|q(x_m)|=1}}
 q(x_m) T[x] I_m(x)^2\cos(2h q(x)).
```

Indeed contracting the initial signed diagonal distribution $(1,-1)/2$ into the first off-diagonal letter gives $is/2$, and contracting the last into the signed readout gives $is q(x_m)$. The two independent sides supply the square. Each extra leading or trailing diagonal transition acts on the signed vector by $c$, with $t-m$ ways to split the extra transitions. Consequently

```math
 C(t\mid h)=c^t+\sum_{m=1}^{t-1}(t-m)c^{t-m-1}B_m(h),\qquad C(0\mid h)=1 . \tag{6}
```

The averaged $C(t)$ is the constant cosine coefficient. In particular replacing quenched fields by fresh fields would leave only $c^t$, already incorrect at $t=3$.

In (5) scale by $17^{m(m+1)/2}$. The exponent follows by adding $d-1$ for transitions, 4 for endpoint factors and $d$ for the transform to $d(d+1)/2$. The code checks divisibility by 2 and zero imaginary part at every transformed output. In (6) the block denominator is $17^{(m+1)^2}$, giving the common denominator $17^{t^2}$. The program packs the first letter in the least significant two bits. In the exclusive-or of adjacent letters, digit 0 gives numerator 16, digit 1 gives 1, digit 2 gives $4i$ and digit 3 gives $-4i$. This explains the bit counts in the transition calculation. Applying $V$ one coordinate at a time costs $O(d4^d)$ operations, with two passes (one per last charge) and largest $d=11$ for 14 kicks. Intermediate integers have $O(t^2)$ bits, allowing also for sums of exponentially many paths and the finite transform. The uncompressed algorithm remains exponential in time.

As a separate check the verifier evolves every input vector on a five-site periodic ring through four kicks with $e^{2ih_0}=(3+4i)/5$ and the other $e^{2ih_j}$ independently ranging over fourth roots of unity. These integrate all noncentral frequencies through order 3. Removing overall phases allows an exact Gaussian-integer computation after clearing the norms. It agrees at all five lags with (6). The full thermodynamic results include the following values, rounded down.

| $t$ | 0 | 2 | 4 | 5 | 8 | 10 | 12 | 14 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $C(t)$ | 1 | .77854671 | .65011565 | .63004773 | .67190760 | .70882769 | .72169251 | .71205287 |

### Exact rank obstruction

Cut the temporal array $I_{2b+2}$ in half, pairing forward and backward at each time. Fix both outer letters to $+-$. Any open-boundary MPS of bond dimension $\chi$ gives a matrix of rank at most $\chi$, even after this restriction, by factoring across its central bond. In (5), $V$ is invertible since it is a permuted tensor product of $(e^{-iJuv})_{u,v}$ and its conjugate, with $\sin 2J\ne0$. The transform acts separately on the two halves. All $L$ and internal $T$ factors are nonzero row or column scalings except for one crossing transition.

Code a sign pair by two bits $\beta(a)$ indicating minus signs. Up to row and column scalings the crossing transition equals $(-16)^{\beta(a)\cdot\beta(a')}$. Indeed a single kick numerator at bits $u,v$ factors as $4(-i/4)^u(-i/4)^v(-16)^{uv}$, and conjugation preserves the last factor. Thus it suffices to compute the rank of the direct sum of blocks

```math
 \left[17^{b(2b+1)}I_{2b}(ij)
 (-16)^{\beta(i_b)\cdot\beta(j_1)}\right]_{q(i)=k,\ q(j)=-k},
 \qquad |i|=|j|=b .
```

Global flip makes opposite blocks equal in rank (before stripping the separable factors the crossing transition is flip invariant). Unit pivots modulo 1009 certify nonzero integer minors. The verifier uses at most 512 rows and columns per block. The reported rank lower bounds sum these witnesses for all charges.

| influence length | 6 | 8 | 10 | 12 | 14 |
|---|---:|---:|---:|---:|---:|
| exact bond dimension at least | 12 | 40 | 152 | 596 | **2,242** |

In fact the same finite list of bounds holds away from finitely many exceptional $W$'s in any compact subinterval of $`W>0`$ containing this point. Each witnessed nonzero minor of the original array at the test point is a trigonometric polynomial in $1/W$, hence has isolated zeros there and throughout the interval unless identically zero. The assertion gives no bound on conditioning. In particular $\chi=128,256$ cannot reproduce the full 12-slice array exactly here. An observable can be much easier, and length $m$ in (4) refers to the number of internal slices, not the number of kicks.

### A sufficient error test for compressed classical calculations

For the *averaged* observable at $t=m+1$ with $m\ge1$, take $r=\lceil m/2\rceil$, $H_0=1$, $`H_j=\mathcal T_m H_{j-1}`$. Suppose the same trial arrays $F_j$ are used on both sides, $F_0=1$, with residuals $`R_j=F_j-\mathcal T_m F_{j-1}`$. Interpret a residual as a matrix indexed by the forward and backward sign histories separately. Let $R_{j,a}$ be its square block with exactly $a$ plus signs in each history. Let $P_a$ be the probability of that count in $m$ observations of the stationary two-state Markov chain with flip probability $\sin^2 g$. Set

```math
 e_{j,a}=\|R_{j,a}\|_{\rm op},\qquad E_a=\sum_{j=1}^r e_{j,a},\qquad \bar E=\sum_a P_a E_a.
```

Then the error from inserting $F_r$ for both sides in the full central path sum is at most

```math
                   2\bar E+\bar E^2-\left(\sum_a P_a e_{r,a}\right)^2+\sum_a P_a e_{r,a}^2. \tag{7}
```

This uses the full length- $m$ contraction, without assuming trimming symmetries of trial arrays. Frobenius norms may replace the operator norms because the expression after expanding the square has only nonnegative coefficients. Their squares can be computed in polynomial work in $m$ and trial bond dimension for MPS input. Equation (4) adds local factors, a four-state adjacent-letter index and a running charge of size $O(m)$. Squaring and contracting along time with two running plus counts gives the block sums. Use unnormalized norms, including the scale of the actual residual, and certified arithmetic.

To prove (7), expand $`F_r-H_r=\sum_{j=1}^r \mathcal T_m^{r-j} R_j`$ and use bilinearity in the two bath arrays. Each resulting term with one or two residuals is a physical central segment with those matrices inserted at its exposed edge spins. When both edges are the center, the insertion is their entrywise product. Average the fields at the exposed sites to retain only matched counts. For a fixed realization in the remaining segment, insert computational projectors at the exposed sites at each internal slice and write $A_y$ for the resulting product of unitaries and projectors along a joint forward history $y$. The tester coefficients on a count block are $`(A_{y'},Z_0 A_y Z_0)`$, up to transposition. Their matrix has trace norm at most $`\sum_y\|A_y\|_{\rm HS}^2`$ on that block (normalized Hilbert–Schmidt norm). This follows by factoring into two matrices of vectorized columns and applying Cauchy–Schwarz in the trace-norm dual pairing. The sum is precisely the probability of the counts for actual successive projective measurements starting at infinite temperature. A measured spin has a uniform first sign, and the diagonal layer preserves its definite sign before the next local kick. Thus its marginal count law is $P_a$.

Pairing one insertion with this tester costs at most the count average of its block norm. Two insertions cost the count average of their norm product, by the tensor-product norm rule, also valid for a shared spin since the entrywise product is a compression to equal indices. For different residual depths the joint count laws are identical for distinct edges (the two measured signs have independent uniform initial values and independent kick transitions conditional on the previous signs), while a shared edge has identical counts. Hence the double sum uses products of means, except that the $(r,r)$ term uses the mean square of $e_{r,a}$. This gives (7). There is no assumption that the certificate will be small.

## 3. How much stationary memory can the data support?

Put $x=\cos(2h_0)$ and $`m_t(x)=C(t\mid h_0)`$. Equation (6) is a polynomial in $x$ of degree at most $t-1$ for positive $t$, using $\cos(k\theta)=T_k(\cos\theta)$ with $T_k$ here the Chebyshev polynomial. For each fixed $x$, there is an even probability measure $\mu_x$ on the circle with

```math
 m_t(x)=\int\cos(t\theta)\,d\mu_x(\theta).
```

Indeed, finite rings have such measures by diagonalizing $U$ and placing normalized squared $Z_0$ matrix elements on eigenphase differences, then averaging over the other fields. Pass to a weakly converging subsequence on the compact circle. All moments stabilize by §1. Uniqueness follows from uniform density of trigonometric polynomials, which also gives weak continuity in $x$. Let $\mu$ be the mixture under uniform $h_0$. Bounded convergence of the averages of $e^{it\theta}$ gives $`p=\mu(\{0\})\ge0`$.

For moments through $N$ write $`G_x=[m_{|i-j|}(x)]_{0\le i,j\le N}`$. These matrices are positive definite here. One direct proof uses the Heisenberg vectors $U^{-j}Z_0U^j$ on a ring much longer than $2N$. At step $j$ the component reaching the extreme right site $j$ for the first time has norm $s^{2j}$, with letter $Z$ there. Starting with $Z$, a kick produces the active part with norm factor $s$. Conjugating by the next diagonal layer extends only this part to a new $Z$, with factor $s$ from the outward bond. All other commuting diagonal gates preserve that extended norm, and slower terms cannot reach the front. This proves the assertion by induction. Smaller powers cannot cancel that component. The normalized Gram matrices are therefore positive definite, also after conditional averaging.

### The sharp spectral interval

For any such positive definite moment matrix $G$, the largest possible stationary mass is

```math
 b(G)=\min_{\mathbf1^T u=1}u^TGu=\frac1{\mathbf1^TG^{-1}\mathbf1}. \tag{8}
```

Indeed, integrate $|\sum u_j e^{ij\theta}|^2$ and retain the contribution at zero. Equality as a moment bound follows because $G-b(G)\mathbf1\mathbf1^T$ is positive semidefinite by Cauchy–Schwarz. Every positive semidefinite Toeplitz matrix has a representing positive measure. To prove it, take Gram vectors $`v_0,\ldots,v_N`$. The shift $`v_i\mapsto v_{i+1}`$, $`i<N`$, defines an isometry on their first span onto their last span by equality of the two Gram matrices. Extend it to a unitary on the whole span by matching orthonormal complements. Its spectral measure at $v_0$, symmetrized for real moments, has the required moments. Apply this to the residual matrix and restore the zero atom. This construction may be made measurable in $x$ by taking the positive square root for Gram vectors and Gram–Schmidt in fixed order, skipping zero vectors, for the extensions. The spectral measures are measurable by polynomial approximation of continuous tests.

With only averaged moments the sharp upper endpoint is $`b(\mathbb E_x G_x)`$. With the conditional data it is $`\mathbb E_x b(G_x)`$. The latter lets the minimizing filter use the known central field. For reference the uniform weights $u_j=1/(N+1)$ give a simpler upper bound. All three converge to $p$ as $N\to\infty$, since the uniform filter tends to zero off the atom and bounds the two optima from above. The finite results are as follows. The first two numerical columns are rounded down to nine places. The last is enclosed outwards.

| $N$ | uniform | averaged optimum | conditional optimum |
|---:|---:|---:|---:|
| 4 | .833102958 | .815272329 | [.790091030, .790091231] |
| 8 | .761611414 | .755119928 | [.747230722, .747230923] |
| 12 | .737056876 | .735396359 | [.732427988, .732428189] |
| 14 | .731602216 | .730121398 | [.727547449, .727547650] |

### Two exact constant tails

We can get within 0.000158 of the maximum even if we require that the moments become constant **pointwise in time** at a specific cutoff. Set $M=236$, $v_j=(j+1)(M-j)$ for $`0\le j<M`$, zero otherwise, and $`a_k=\sum_j v_jv_{j+k}`$. Use either $`h_*(x)=0`$ or the degree-63 Chebyshev polynomial

```math
 h_*(x)=10^{-10}\sum_{j=0}^{63} c_j T_j(x)
```

with the following integer coefficients in increasing order.
~~~
7273900000 -2656391669 -699361401 -35059331 -45434621
-143281046 -138301487 -75984619 -25561314 -3653317 1977438
403391 -5133140 -7603878 -5644270 -3145312 -1396858 -659519
-299212 141105 509539 539196 265870 71219 -4023 -119968
-227627 -225410 -207873 -126666 -68170 -20636 4149 27350
33549 24440 9636 1397 -8678 -13295 -14981 -14830 -11407
-7425 -3780 -1398 317 1284 1157 687 72 -528 -944 -1014
-1112 -872 -704 -397 -248 -72 -8 34 11 -1
~~~
A cosine fit to the largest feasible subtraction suggested the coefficients. The verifier proves for both choices, by integer polynomial tests,

```math
 h_*(x)\ge0,\qquad
 \left[\frac{m_{|i-j|}(x)-h_*(x)}{a_{|i-j|}}\right]_{0\le i,j\le14}\succ0
 \qquad(-1\le x\le1). \tag{9}
```

Represent this matrix by a measure as above, then convolve it on the circle with $`|\sum_j v_j e^{ij\theta}|^2\,d\theta/(2\pi)`$. Fourier coefficients multiply by $a_k$. Add $`h_*(x)\delta_0`$. The resulting measure is a probability measure with exactly the original conditional moments through 14 and **every** coefficient equal to $`h_*(x)`$ for $|k|\ge236$. The two averaged plateaus are 0 and $7273900000/10^{10}=0.72739$. Convex mixing realizes every intermediate constant plateau. Mixing the zero-tail construction with the maximizer from (8) realizes the entire stationary-mass interval. This sharpness is solely within the positive spectral moment problem. The constructions need not obey the chain's higher-order field dependence or spatial dynamics.

More generally there is no finite cutoff that proves $`p>0`$ using positivity and these finite-lag data alone. For each fixed $N$, $G_x$ has a uniform positive minimum eigenvalue by compactness. Taking $v_j=1$ on $`0\le j<M`$ gives $`a_k/a_0=1-k/M`$ for $`0\le k\le N<M`$. The rescaled deconvolution with zero subtraction converges uniformly to $G_x$, so the same zero-tail construction works for sufficiently large $M$.

In particular a transient can follow the **exact plateau 0.72739 for any prescribed finite number of kicks** from 236 on, with the same initial data. Take that long a prefix of the nonzero-plateau construction. Its convolution component has positive mass by (9) and a continuous density nonzero on an interval, so the new finite moment matrix is positive definite at every $x$. Its moments may be chosen continuous in $x$. Indeed the Gram vectors in (9) are independent, so the isometry extension can be made continuously by orthogonalizing the first span followed by the last vector, and the last span followed by the first vector. Compactness again gives a uniform positive minimum eigenvalue. Apply the all-ones zero-tail construction to this longer prefix. The eventual extinction time can depend on the prefix length.

### How the numerical inequalities are certified

The following details specify the integer checks, including their continuum scope.

1. Reversal of indices preserves $G$, so the minimizer in (8) is symmetric. In the basis $`(e_i+e_{N-i})/2`$, $0\le i\le\lfloor N/2\rfloor$, the Gram matrix is $R/2$ where $`R_{ij}=m_{|i-j|}+m_{N-i-j}`$. Put $`S_{ij}=R_{ij}-R_{i\ell}-R_{\ell j}+R_{\ell\ell}`$, $`i,j<\ell=\lfloor N/2\rfloor`$. Subtracting the last basis vector from each earlier one and minimizing the resulting quadratic by the Schur complement gives $b=\det R/(2\det S)$. Common scaling of the moments scales $b$ linearly.
2. For (9) split the matrix into even and odd reversal subspaces. The odd block is proportional to $`m_{|i-j|}-m_{N-i-j}`$ with $`i,j<N/2`$, replacing the moments throughout by the subtracted and divided values in (9). The even block uses the plus sign. The verifier checks all leading minors at zero, then strict positivity of both determinants on the whole interval. No eigenvalue can cross zero.
3. After clearing denominators each needed determinant is an integer polynomial of degree at most $(\lfloor N/2\rfloor+1)(N-1)$ for the original data, or $8\cdot63$ in the degree-63 subtraction test. The program uses integer evaluations from 0 through this bound, fraction-free elimination and exact Newton interpolation. To integrate the rational optimum $P/Q$, $`Q>0`$, it guesses an integer Chebyshev polynomial $F$ of degree at most 159 by floating point. The actual certificate proves both $`10^5 Q\pm(FQ-10^{12}P)>0`$ on $[-1,1]$ by integer arithmetic. Thus the constant Chebyshev coefficient divided by $10^{12}$ gives the integral to within $10^{-7}$, since all nonconstant cosine modes have zero mean. Floating point has no authority to accept the bounds.
4. For any polynomial $f$ of degree at most $d$, form $(1+u)^d f((u-1)/(u+1))$. Strict positivity of all coefficients suffices, including both endpoints. When needed, split $u\ge0$ using $u=v/(1+v)$ and $u=1+v$, clearing denominators and recurring. Failure of a certificate raises an exception.


## 4. A late-window test with an explicit alternative

A high reading at a single time can be an oscillation. Instead, let independent offsets $I,J'$ in $0,\ldots,14$ have probabilities

```math
 w=(116,39,49,59,67,71,74,74,74,71,67,59,49,39,116)/1024 .
```

I chose a nonnegative dyadic approximation of the averaged minimizer in (8) to keep the sampler simple. Write $`f(\theta)=\sum_j w_j e^{ij\theta}`$. For any integer $d\ge14$,

```math
 B_*=\mathbb E C(|I-J'|)=\int |f|^2\,d\mu\le0.7301218553,
 \quad
 S_d=\mathbb E C(d+I-J')=\int|f|^2\cos(d\theta)\,d\mu
 \ \ge\ 2p-B_* . \tag{10}
```

The bound uses $f(0)=1$ and $\cos\ge-1$ on the rest of the spectrum. Thus **any** late weighted window with a certified upper endpoint $u$ implies $`p\le(B_*+u)/2`$. The early constant comes from the exact moments, with no fitting to later readings.

At $d=250$ the persistent hypothesis $p\ge0.45$ forces $S_d\ge0.1698781447$. The competing hypothesis $|C(t)|\le0.05$ on 236–264 gives $S_d\le0.05$. With error at most 0.05 the threshold 0.11 separates these promises. If neither promise is made, report the interval and the resulting one-sided limit on $p$. A high value does not exclude a still longer transient. The choice of 236 aligns the first lag with the demonstrable extinction completion, without interpreting its cutoff as a physical prediction.

For scaling, one can sample $d$ uniformly over $`D_0,\ldots,2D_0-1`$ in (10). The resulting mean tends to $p$ by bounded convergence of the shifted geometric average. This version uses exclusively late lags. For $D_0=2^k\ge16$, take odd $n\ge2D_0-1+14$ and $L\ge n$ for exact thermodynamic values, or use (1) with tolerance tending to zero. Assign stage $k$ a failure budget $`0.01/[k(k+1)]`$ and errors tending to zero as in §5. With probability at least 0.99 all intervals cover their respective late means and the estimates converge to $p$. For any two separated promises on $p$, a threshold strictly between them eventually gives the right classification. There is no model-independent finite stopping time in this argument. It takes the large-size limit first and avoids interpreting the finite-ring diagonal ensemble as persistent thermodynamic memory.

## 5. Resource and error accounting

### Quantum sampling

For a single requested $t\ge1$, use any valid window from §1 or the original ring when it is smaller. Let $n$ now denote the simulated site count. Prepare a uniformly random computational basis string $y$, retain its central sign, run $t$ kicks (omit the initial diagonal phase), measure the central $Z$, and multiply by the retained sign. Expanding the trace gives exactly the desired single-site expectation averaged over $y$. For (10), first draw the two offsets and use the resulting lag. Independent runs each get a new field vector, reused within a run.

For maximum lag $T$, choose $Q_f$ a power of two at least $T$, and draw $`h_j=\pi b_j/Q_f`$ with $b_j$ uniform in $0,\ldots,Q_f-1$. As in §2, each site has harmonics in $2h_j$ of order at most $T-1$. Roots-of-unity orthogonality integrates these exactly. This removes field-discretization bias in the target mean. Physical angle errors must still be included.

For a sampling allowance $`\epsilon_s>0`$ and failure probability $\delta$, take

```math
 N_s=\left\lceil 2\log(2/\delta)/\epsilon_s^2\right\rceil .
```

For completeness, the centered version of a variable in $[-1,1]$ has log moment generating function at most $u^2/2$. Its value and derivative at zero vanish, and its second derivative is a variance in a tilted distribution on an interval of length two, at most one. Apply this conditionally to each shot minus its conditional mean, multiply bounds and optimize the exponential tail in both directions. The failure probability is at most $`2e^{-N_s\epsilon_s^2/2}`$. Thus even with history dependence a uniform conditional-mean bias bound $\epsilon_b$ suffices, provided fresh random inputs have the specified law conditionally on the past. Total error is at most $`\epsilon_s+\epsilon_b+\epsilon_{\rm size}`$, with the last term from (1) or zero. If any certificate is statistical, its own failure budget must be added.

One sufficient execution assumption is a sum of full diamond-norm distances at most $\epsilon_b$ per circuit, including preparation, readout and synthesized gates. Here distance means the maximum output trace norm of the channel difference, with arbitrary reference, without a half factor. Insert one imperfect channel at a time. Trace distance contracts under subsequent channels and the sign observable has norm one. This argument requires valid channel bounds for the actual context, including any relevant memory, routing, idle and control effects. A coherent angle missetting of at most $\alpha$ in $e^{-i\theta P}$ for a Pauli $P$ costs at most $2\alpha$ by integrating the derivative and using the triangle inequality on the two unitary factors. Mean gate fidelities by themselves do not supply this guarantee.

On an open native chain the per-shot logical counts are $n$ preparations, $nt$ X rotations, $n(t-1)$ field rotations, $(n-1)(t-1)$ ZZ rotations and one measurement. A ring has $n$ bonds for the stated convention. For the open chain use two disjoint bond layers per diagonal step. The depth including parallel preparation and readout is at most $t+3(t-1)+2$ in this model. Include $`n(1+\log_2 Q_f)`$ random bits, loading and storing fields for reuse, resets, and recording and summing the signs. With parallel native layers, a conservative serial-shot wall-time budget is

```math
 T_{\rm setup}+T_{\rm cert}+T_{\rm post}
 +N_s\big[T_{\rm random/load}+T_{\rm reset/prep}
 +T\,\tau_X+(T-1)(\tau_Z+2\tau_{ZZ})+T_{\rm read/record}\big].
```

Use worst-case durations for the required accuracies, and add compilation, decoding and error correction where needed. Serial gate work is $O(N_s nT)$ plus classical control. These are logical resource bounds. Wall-clock values require a particular device, including a way to establish the assumed bias bound.

For the specified window use $n=137,\ L\ge137,\ Q_f=512,\ T=264$. Allocate $0.001$ to size, $0.009$ to all execution bias, and $0.04$ to sampling. There are 1,390 random bits per shot including 20 for the two offsets. A sufficient illustrative bound is $8\cdot10^{-8}$ diamond distance at each of at most 108,105 logical locations, folding reset into preparation and all other imperfections into these budgets. The verifier checks that 6,625 shots suffice at 99% confidence, using a positive Taylor lower bound on $`e^{5.3}>200`$. This costs at most **716,195,625 logical locations**, 9,208,750 random bits and 6,989,375 native parallel layers across serial shots. These counts also suffice for any individual lag in the window at the same marginal precision, with the offset bits unnecessary. Simultaneous intervals for many individual times require separate failure accounting. No hardware certification or execution is claimed.

### Same-precision classical comparison

1. Use exactly the same random inputs and window, propagating the basis state and returning the signed final expectation in $[-1,1]$ instead of sampling the projective readout. It has the same mean and removes conditional readout variance. With per-run numerical error at most 0.009 and the same 6,625 trials the preceding certificate applies. A straightforward implementation takes $O(N_s nT 2^n)$ arithmetic operations and $O(2^n)$ complex storage, plus randomness, initialization, error checking and reductions. At 137 sites it would have $2^{137}$ amplitudes per vector. At fixed precision in the large-size regime this is the classical upper bound stated at the start. It is also polynomial in $L$ for $t=O(\log L)$.
2. A concrete numerical check works for state vectors and spatial MPS alike. With exact ideal elementary gates $V_i$ and stored approximants $\psi_i$, sum upper bounds on $`\|\psi_i-V_i\psi_{i-1}\|_2`$ and the initial discrepancy. Unitarity makes the sum $e$ bound the final vector error. A norm-one expectation evaluated on the stored vector has error at most $2e+e^2$ plus scalar contraction error. Each squared residual needs only norms and an overlap, computable by contracting the two MPS along the chain with a local gate. This covers truncation and rounding if the contractions themselves are enclosed rigorously. For example $e\le0.004$ and final error at most 0.0009 suffice. For a dense vector, rounding each component to absolute complex error at most $\eta 2^{-n/2}$ costs at most $\eta$ in vector norm per step. Hence $O(n+\log(nT/\epsilon_b))$ fractional bits suffice up to constants with local gate entries and intermediate operations rounded comparably, allocating a fixed number of rounding units per component per gate. Roots and rotations can be enclosed by rational series or repeated half angles. One can cap compression and fall back to full evolution, counting all attempts.
3. The deterministic temporal method in §2 avoids disorder and state sampling entirely. An approximate contraction passing (7), including numerical error, can use the whole remaining tolerance. For multiple lags, the weighted sum of certified absolute errors suffices. Neither the exponential cost of the dense implementation nor the finite exact ranks exclude an accurate low-cost contraction. Other methods could exploit relaxation of this particular averaged observable.

Therefore the quantum sampler has a certified **conditional** polynomial logical upper bound. Comparing this to a particular exponential classical upper bound cannot establish an advantage over the best applicable classical method. The benchmark specifies neither physical rates nor a classical lower bound, and the tensor certificates do not show failure at fixed scalar precision. Deciding that comparison, or which late-time hypothesis the actual chain selects, requires further results.

## Reproduction and scope

The final single-threaded run took **73.26 seconds** on this shared macOS host under Python 3.14.7, with a peak resident size of 895,303,680 bytes. The parent measured elapsed time around the full subprocess with a monotonic clock and read its child resource usage. This includes startup, the exact classical calculation through 14 kicks, both constant-tail certificates, and all other checks. It gives one reproducible workload, with timing subject to host load. It excludes any execution of the proposed late-window experiment.

Run the standalone Python 3.10+ verifier in ordinary mode with one thread.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B verify_all.py > verification_output.txt
~~~

It has no third-party dependencies, network calls or input data files. The accompanying output is its standard output. It checks arithmetic for (1), the finite contraction, rank witnesses, negative control, spectral inequalities for both constant tails, decision margin and shot budget. The general analytic arguments and the assumed device error model are not machine-verified. No quantum device time was measured. The actual chain's correlations after kick 14 were not computed.
