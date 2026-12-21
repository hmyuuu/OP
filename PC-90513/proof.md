# Constant bounded degree and large quantum query complexity on binary inputs

Both existence questions in [PC-90513](https://github.com/OpenRSI-Foundation/physics-commons/issues/3768) have affirmative answers. Write $N$ for the **number of bits**, including the entire encoding. The degree bounds below require range $[0,1]$ on the whole cube.

* **Theorem 1.** There are partial Boolean functions with $\deg_{\rm b}\le18$ and $Q=\Omega(N^{1/27})$. More generally, for every fixed $`0<\epsilon<1`$ there are such functions with $\deg_{\rm b}=O(\epsilon^{-7/2})$ and $Q=\Omega_\epsilon(N^{1-\epsilon})$.
* **Theorem 2.** There is a single family with $\widetilde{\deg}\le3$, $\deg_{\rm b}\le9$ and $Q=\Omega(N^{1/300})$.

Theorem 1 suffices on its own to resolve both questions. Theorem 2 is an independent refinement at the smallest possible approximate degree, in view of the [degree-two converse of Aaronson et al.](https://arxiv.org/abs/1511.08682v3). No finite function of bounded approximate degree alone can bound $Q$, since even the maximum of its values on the integers from 0 through 3 would be finite. The near-linear exponent in Theorem 1 allows the constant degree to depend on $\epsilon$. We do not determine the optimal exponent at any particular fixed degree.

## Relation to the sources and the short solution

[Aaronson, Problem 5](https://arxiv.org/abs/2109.06917v1) asks about the largest gap. [Ambainis and Belovs, Theorem 1, Corollary 2 and §5](https://arxiv.org/abs/2301.09218v2) ([journal version](https://doi.org/10.1007/s00037-025-00277-4)) obtain degree 9 on a large alphabet and logarithmic degree under ordinary binary encoding. Their matching construction, satisfaction count and cubic filter are the starting point of Theorem 1.

Here is an immediate solution using just their large-alphabet theorem. For an alphabet of size $q=2^d$ identify its letters with $\mathbb F_2^d$. Encode $a$ by the $q$ bits $u_t=a\cdot t\bmod 2$. On **every** binary block define

```math
 D_a(u)=\left(q^{-1}\sum_{t\in\mathbb F_2^d}
                     (-1)^{a\cdot t}(1-2u_t)\right)^2 .
 \tag{1}
```

Character orthogonality gives $`\sum_a D_a=q^{-1}\sum_t(1-2u_t)^2=1`$. All weights are nonnegative and on a codeword they give the point mass at its letter. Evaluate an alphabet polynomial in expectation after independently drawing one letter per block with these probabilities. In each indicator monomial, repeated tests at the same position reduce to one test if consistent and zero otherwise. Its expectation is a product of the corresponding $D_a$'s on distinct blocks. Thus degree at most doubles, and every bound on the full alphabet cube is preserved by averaging. A query to an encoded bit can be simulated coherently with at most two letter queries by computing the letter, taking the dot product and uncomputing.

Taking $m$ a power of two and $q=m^{12}$ in their Theorem 1 already gives degree 18 and $Q=\Omega(N^{1/39})$ on $N=3m^{13}$ bits. The price of the encoding is polynomial length. The rest of this proof derives the stronger bounds without invoking an external lower-bound theorem. In particular, it addresses algorithms of arbitrary query count, beyond the fixed two-query obstruction studied by [Briët and Escudero Gutiérrez](https://arxiv.org/abs/2204.12303v3).

## A comparison principle for quantum queries

We give details used in both proofs. For an input law $\nu$ put the pure state of an algorithm, as a function of the input, in $L^2(\nu)$ tensored with its workspace. The norm squared after projecting on an output is the averaged probability of that output. Randomness and intermediate measurements can be kept in extra registers, with later gates controlled on saved outcomes. A bit XOR query is diagonal in its answer register's sign basis, acting by either 1 or the queried sign. More generally we can allow a unitary depending on the addressed symbol. A comparison map $W$ acts on input functions only, so commutes with input-independent gates and output projections.

Compare a reference law with another law by a linear map $W$ from the reference space to the other space that takes 1 to 1. Suppose $`\|W\|\le1+o(1)`$ on the relevant reference subspace and, for a query $O$ and its counterpart $O'$,

```math
 \|(O'W-WO)v\|\le e\|v\|
 \tag{2}
```

for all reference states before each query. The true final state under the other law differs from $W$ applied to the reference final state by at most $Te$ after $T$ queries. This follows inductively by unitarity and the triangle inequality. If $Te=o(1)$, the probability of any output under the other law is at most its reference probability plus $o(1)$, by projecting and squaring. Applying this to the complement gives the reverse inequality. For a query in superposition it suffices to have (2) on every address and diagonal control separately, since the control spaces are orthogonal. All maps and estimates below extend by the identity on arbitrary work registers.

## Theorem 1. A family with exponents approaching one

Fix integers $\ell,h\ge1$, put $k=2\ell+1$, $R=2k-2$, and take $m=2^{hr}$ with $r$ tending to infinity. Use $k$ parts of $m$ letters each from $`G=\mathbb F_2^{\log_2 q}`$, $q=m^{2k+2}$. For each of the $m^k$ transversals $e$ (one position per part) specify an equation

```math
 \sum_{i\in e}x_i=b_e\quad\text{in }G.
```

Let $K$ count true equations. Independent uniform right sides give

```math
 \Pr[\exists x: K(x)\ge Rm]\le
 q^{km-Rm}\binom{m^k}{Rm}
 \le \left[(\mathrm e/R)^R m^{(k-1)R-(2k+2)(R-k)}\right]^m=o(1).
```

Here $\binom uv\le(\mathrm e u/v)^v$ follows by bounding the $v$-th term of $(1+v/u)^u\le\exp(v)$. The exponent of $m$ is $6-2k\le0$ and $R\ge4$. Fix a table with $`K<Rm`$ everywhere. The promise is $K=0$ versus $K=m$, with output 0 versus 1.

For $k=3$ use $P(z)=z(z-3)^2/4$. It takes 0 to 0 and 1 to 1 and satisfies $1-P(z)=(4-z)(z-1)^2/4$. For larger $k$ use $d=\lceil\pi\sqrt R/2\rceil$, $c=\sin^2(\pi/(2d))$ and

```math
 P(z)=\frac{1-C_d(1-2cz)}2 ,
```

where $C_j(\cos\theta)=\cos(j\theta)$ is a polynomial by the recurrence $`C_{j+1}(t)=2tC_j(t)-C_{j-1}(t)`$ with $`C_0=1,C_1=t`$. Since $cR\le1$, this also has range $[0,1]$ on $[0,R]$ and the desired endpoint values at 0 and 1. Write $d=3$ in the first case.

Split each letter into $h$ equal binary pieces and encode each by (1) with alphabet size $q^{1/h}$. The domain consists of codewords satisfying the promise. Each equation is a sum of products of $kh$ piece indicators by enumeration of satisfying tuples. Average $P(K/m)$ over the independent decodings as in (1). This gives an exact bounded polynomial of degree at most $2khd$ on

```math
 N=kh\,m^{1+(2k+2)/h}
```

bits, even when pieces are malformed. Another valid polynomial results if one first averages $K$ and then applies the filter, since the averaged count also lies in $[0,Rm]$.

### Lower bound

The reference law is uniform independent letters. With probability $1-o(1)$ no equation holds, by $m^k/q=o(1)$. For the second law choose a uniform perfect transversal matching $M$ by independently permuting each part after the first, and choose letters uniformly conditional on satisfying its $m$ equations. Keep $M$ as a hidden input-space index. Matched tuples are independent and any $k-1$ positions of one tuple are independent uniform. Every other transversal therefore has uniform independent letters, so with probability $1-o(1)$ the count is exactly $m$. This works for every fixed table of right sides.

Use the orthonormal characters $`\chi_\alpha(x)=(-1)^{\sum_i\alpha_i\cdot x_i}`$ of the reference space. Write $`S(\alpha)=\{i:\alpha_i\ne0\}`$. Call a character good for $M$ when its support meets each matched tuple in at most $\ell$ positions. In the $M$ component let $W$ restrict good characters to the conditioned inputs and send the rest to zero. Good characters remain orthonormal, as the product of two uses at most $2\ell=k-1$ positions per tuple. Thus $W1=1$ and $`\|W\|\le1`$ in the averaged norm.

A bit query in the sign basis multiplies by a character on one letter $i$ and permutes character indices by an involution $\alpha\mapsto\alpha'$. After $t$ queries only supports of size at most $t$ occur. Goodness can change only when at least $\ell$ positions of $`S(\alpha)\setminus\{i\}`$ share $i$'s matched tuple. Its partners in the other parts are independent uniform, even for $i$ outside the first part, by conditioning on the index in the first part. A union bound over $\ell$-subsets gives probability at most $(t/m)^\ell$ for each $\alpha$.

In (2) the terms with unchanged goodness cancel. For fixed $M$ the good-to-bad terms have orthogonal outputs because the input restrictions were orthonormal and the query is unitary. The bad-to-good terms have orthogonal outputs by goodness of their distinct images. Splitting the two sums, averaging their squared norms over $M$ and using the triangle inequality gives $e\le2(t/m)^{\ell/2}$. Consequently the distance after $T$ queries is at most $2T(T/m)^{\ell/2}$. If $T\le c_0 m^{\ell/(\ell+2)}$ for sufficiently small fixed $c_0$, this is less than $1/10$. Yet success on the promise requires acceptance probabilities at most $1/3+o(1)$ and at least $2/3-o(1)$ under the two laws. Their square roots differ by more than $1/10$, contradicting contraction and the distance bound.

This proves

```math
 Q=\Omega_{k,h}\!\left(N^{\frac{\ell}{\ell+2}\frac{h}{h+2k+2}}\right).
```

Taking $\ell=h=1$ gives the first bound. For the second take $\ell=\lceil4/\epsilon\rceil$, $h=\lceil 2(2k+2)/\epsilon\rceil$. Each exponent factor is at least $1-\epsilon/2$, so their product is at least $1-\epsilon$. The degree $2khd$ is $O(\epsilon^{-7/2})$ since $k=O(1/\epsilon)$, $h=O(1/\epsilon^2)$ and $d=O(\sqrt{k})$.

In this theorem and below the successive lengths have bounded ratio for fixed parameters. For every intervening length append ignored, freely varying bits to the smaller instance. Fixing the extra bits to zero recovers its lower bound (a dummy query is allowed), and the degree bound is unchanged.

---

## Theorem 2. Degree three approximation and degree nine exact representation

Here a letter chooses a row of a fixed sign table. A second input supplies a vector of signs. The score is a sum of inner products of the selected rows with that vector. A quadratic decoder and a single sign give degree three. To prove hardness we bias row selection slightly towards or against the vector. The key is to compare queries using an orthonormal basis for the vector that depends on the currently present row indices. The comparison must also allow a query to erase a previously present index.

### 1. Parameters and the two laws

Let $n$ tend to infinity through powers of two, $q=n^2$, $`[q]=\{1,\ldots,q\}`$, and use natural logarithms. Put

```math
 \beta=1.02\sqrt{\log n/n},\quad B=n^{0.86},\quad
 \eta=n^{-0.05},\quad T=\lfloor n^{0.01}\rfloor .
```

All terminating decimals in the proof denote exact rational constants. The table consists of $`r_{ia}\in\{-1,1\}^n`$ for $1\le i\le n$, $a\in[q]$. The input has letters $x_i$ and signs $`y\in\{-1,1\}^n`$. Write

```math
 H(x,y)=\sum_i r_{i x_i}\cdot y.
```

The reference law has independent uniform letters and signs. For $`b\in\{-1,1\}`$ write $`v_{ia}=b r_{ia}`$ and for a signed row $v$ set

```math
 f_v(y)=\frac{\exp(\beta v\cdot y)}{(\cosh\beta)^n},\quad
 g_v=\min(f_v,B),\quad w_v=g_v/f_v,\quad
 Z_i(y)=q^{-1}\sum_a g_{v_{ia}}(y).
```

In law $b$, draw uniform $y$ and, independently given $y$, draw $x_i$ with probabilities $`g_{v_{ia}}(y)/(qZ_i(y))`$. We need a table with these properties, simultaneously for both $b$.

1. For all $x,y$, $`|H(x,y)|\le2.02\, n^{3/2}\sqrt{\log n}`$.
2. Distinct indexed rows have absolute inner product $O(\sqrt{n\log n})$. For every $i$ and complex vector $u$,

```math
     q^{-1}\sum_a |v_{ia}\cdot u|^2
          \le O(\sqrt{\log n})\|u\|_2^2 .
     \tag{3}
```

3. $Z_i(y)\ge1-\eta$ for every $i,y$.
4. Under law $b$,

```math
    \mathbb E_b |bH-n^2\tanh\beta|=O(n^{3/2}\eta).
    \tag{4}
```

**Existence.** Choose all table entries as independent fair signs. We use the elementary bound that a centered sum of $p$ independent signs, even with biased probabilities, has either tail at distance $u$ bounded by $\exp(-u^2/(2p))$. Indeed the second derivative of the log moment generating function of one sign is its variance under a further exponential tilt, at most 1. Integrate twice after centering and optimize the exponential Markov bound.

For property 1 apply this to $n^2$ signs for each fixed $x,y$ and take a union bound over $q^n2^n$ choices, using $`2.02^2/2>2`$. The pairwise bound also follows by a union bound over polynomially many pairs. For (3), the empirical matrix $`q^{-1}\sum_a v_{ia}v_{ia}^{\mathsf T}`$ has diagonal 1 and, with high probability simultaneously, all off-diagonal entries $O(\sqrt{(\log n)/q})$ by the same tail bound. Its maximum absolute row sum gives (3).

Fix $y,i,b$ and take a fresh signed row $v$. Under the table law weighted by $f_v(y)$, the signs $`v_j y_j`$ are independent of mean $\tanh\beta$. The event $`f_v>B`$ requires

```math
 U=\frac{v\cdot y-n\tanh\beta}{\sqrt n}>
 \left(\frac{0.86-1.02^2/2}{1.02}+o(1)\right)\sqrt{\log n}
```

by the Taylor expansions at zero of $\log\cosh$ and $\tanh$. Half the square of the leading coefficient is greater than $0.055$. Hence $`\mathbb E(f_v-g_v)=o(\eta)`$ and $`\mathbb E[(f_v-g_v)|U|]=o(\eta)`$, integrating the same Gaussian tail for the second bound (at threshold $`t>0`$ use $(t+1/t)e^{-t^2/2}$). Expectations here are over the original random row.

For $Z_i$ the independent summands before averaging lie in $[0,B]$, have mean $1-o(\eta)$ and second moment at most $B$. Their lower deviation by $\eta/2$ has probability at most $\exp(-q\eta^2/(8B))$, by applying Markov to the negative exponential, using $e^{-s}\le1-s+s^2/2$ for $s\ge0$ and parameter $\eta/(2B)$. Since $q\eta^2/B=n^{1.04}$, we may take a union bound over all $2n2^n$ choices.

For (4) write $U_{ia}$ for $U$ of the indicated signed row. For fixed $y,i,b$,

```math
 \mathbb E_{\rm table}\left|q^{-1}\sum_a g_{v_{ia}} U_{ia}\right|
 \le o(\eta)+\sqrt{B/q}=o(\eta),
 \qquad
 \mathbb E_{\rm table}\,q^{-1}\sum_a g_{v_{ia}} U_{ia}^2\le1.
```

Indeed $\mathbb E f_v U=0$, $\mathbb E f_v U^2\le1$ and $`g_v^2\le B f_v`$. Average these two estimates over uniform $y$ and $i$. By Markov, with probability $1-o(1)$ the respective averages are at most $\eta$ and $n^{0.1}$ for both signs. On property 3, division by $Z_i$ costs at most $(1-\eta)^{-1}$. Conditional independence and Cauchy–Schwarz give

```math
 \mathbb E_b\left|n^{-1}\sum_i U_{i x_i}\right|
 \le\frac{\eta}{1-\eta}+
       \sqrt{\frac{n^{0.1}}{n(1-\eta)}}=O(\eta),
```

by first subtracting the conditional means. More explicitly, the conditional variance of the average is bounded by $`n^{-2}\sum_i\mathbb E_b[U_{i x_i}^2\mid y]`$, and its expectation over $y$ is at most $n^{0.1}/(n(1-\eta))$. This proves (4) and existence. Fix such a table.

### 2. Changing the basis for the signs

We show that all $T$-query output probabilities under each law $b$ differ by $o(1)$ from the reference probabilities. Fix $b$ throughout. An indexed row refers to a pair $(i,a)$, and a list $L$ may contain distinct labels of the same $i$. We use lists of at most $T+2$ distinct indexed rows. For uniform measure $\mu$ on $y$ let

```math
 A_L=\mathbb E_\mu\prod_{v\in L} f_v,\qquad
 d\mu_L=A_L^{-1}\prod_{v\in L} f_v\,d\mu .
```

We use $Lv$ for appending a fresh indexed row. The law $\mu_L$ is product with fields $`p_j=\beta\sum_{v\in L}v_j`$, means $`m_j=\tanh p_j`$, standard deviations $`\sigma_j=1/\cosh p_j`$. We also allow the last field increment to be $t\beta v_j$ for $0\le t\le1$, denoting its factor by $f_{t,v}=\exp(t\beta v\cdot y)/\cosh(t\beta)^n$.

Uniformly for all these lists,

```math
 A_L=1+O(n^{-0.4}).
 \tag{5}
```

In fact $`\log A_L=\sum_j\log\cosh p_j-\sum_{v\in L}n\log\cosh(\beta_v)`$ with $\beta_v=\beta$ or $t\beta$. The quadratic cross terms are $O((T+2)^2\beta^2\sqrt{n\log n})$ by property 2 and the fourth-order remainder is $O(n((T+2)\beta)^4)$. Both are $O(n^{-0.4})$.

For coefficients $`h=(h_U)_{U\subseteq[n]}`$, supported on $|U|\le T$, define

```math
 F_L h=\sum_U h_U\prod_{j\in U}\frac{y_j-m_j}{\sigma_j}.
```

This is an isometry from Euclidean coefficients to $L^2(\mu_L)$ by independence. $F_\varnothing$ is ordinary Walsh expansion. Below all $O$ constants are uniform over such coefficient vectors, lists and indices. We write $\mathbb E_a$ for the uniform label average, $\int$ with a subscript for expectation under the indicated measure, and abbreviate row $v_{ia}$ by $a$ inside list subscripts and factors when $i$ is fixed.

**Change estimate.** If $h$ is independent of the fresh label $a$, then

```math
 \mathbb E_a\int_{\mu_L} g_a\,|F_Lh-F_{La}h|^2
       \le O(\eta^2)\|h\|^2 .
 \tag{6}
```

Here and below when $L$ already contains a label of $i$, we omit repeated pairs from the sum, still dividing by $q$. For (6) the list before appending has size at most $T+1$.

To prove this, interpolate the added field from 0 to $\beta v_{ia}$ and write $F_t$ for the corresponding expansion. Pointwise

```math
 g_a\le B^{1-t} f_a^t\le B f_{t,v_{ia}}
```

by convexity of $\log\cosh$. Integrate the derivative and apply Cauchy–Schwarz in $t$. By (5), the left side of (6) is at most $`2B\int_0^1\mathbb E_a\|\partial_t F_t h\|^2_{L^2(\mu_{L+t a})}\,dt`$, where $\mu_{L+t a}$ denotes the interpolated product law.

The derivative of one standardized coordinate $`e_j=(y_j-m_j)/\sigma_j`$ is $`\beta v_{ia,j}(m_j e_j-\sigma_j)`$ at the current field. Thus the part keeping the same set of coordinates has norm at most $`\beta T\|h\|`$. In the part dropping a coordinate, the coefficient on $V$ is

```math
 -\beta\sum_{j\notin V} v_{ia,j}\sigma_j(t) h_{V\cup\{j\}} .
```

Replace $\sigma_j(t)$ by $\sigma_j(0)$, with pointwise change at most $\beta$ since the derivative of $\mathrm{sech}$ has magnitude at most 1. For the original sum without its leading $-\beta$, (3) bounds the averaged squared contribution of the replaced sum by $`O(\sqrt{\log n})\sum_{j\notin V}|h_{V\cup\{j\}}|^2`$. The change contributes at most $n\beta^2$ times that coefficient sum by Cauchy–Schwarz. Each $h_U$ occurs $|U|$ times. Using orthonormality at each current field proves the bound

```math
 O\!\left(B\beta^2(T^2+T\log n)\right)\|h\|^2
       =O(\eta^2)\|h\|^2 ,
```

as required. This argument uses the cap $B$ even though the basis is defined with the uncapped tilt.

### 3. Erasing a label

The essential second estimate, for $L$ containing no index with first coordinate $i$, $|L|\le T$, is

```math
 \left\|\mathbb E_a g_a F_{La}h_a\right\|_{L^2(\mu_L)}
       \le O(\eta^{1/4})(\mathbb E_a\|h_a\|^2)^{1/2}
       \qquad\text{if }\mathbb E_a h_a=0 .
 \tag{7}
```

The coefficients may depend arbitrarily on their own label. We detail the use of two labels because (6) alone does not control this dependence.

Normalize $`\mathbb E_a\|h_a\|^2=1`$ and expand the norm squared using independent labels $a,c$ of $i$. The diagonal $a=c$ contributes $O(B/q)$ since $`g_a^2\le B f_a`$ and (5) applies. In the off-diagonal sum, denoted by $\mathbb E_{a,c}^{\ne}$ with denominator $q^2$, use

```math
 g_a g_c\,d\mu_L=(A_{Lac}/A_L)w_aw_c\,d\mu_{Lac}.
```

In this weighted sum we can replace $`F_{La}h_a,F_{Lc}h_c`$ by $`F_{Lac}h_a,F_{Lac}h_c`$ at a total cost $O(\eta)$ in the inner product. Indeed for the first squared difference the measure $`g_a g_c\,d\mu_L`$ is bounded by $`(A_{La}/A_L)g_c\,d\mu_{La}`$. Apply (6) in $c$ for fixed $a$ and average. The other difference is symmetric. The replaced functions have bounded averaged squared norms by (5) and $`w_aw_c\le1`$, so Cauchy–Schwarz gives the claimed cost. Removing the ratio $`A_{Lac}/A_L`$ costs $O(n^{-0.4})$.

To discard the two weights, first fix $c$. We have

```math
 \mathbb E_{a\ne c}\int_{\mu_{Lac}}(1-w_a)|F_{Lac}h_c|^2
       \le O(\eta)\|h_c\|^2 ,
 \tag{8}
```

where the average still divides by $q$. To see this, the same average with weight 1 is $`(1-1/q)\|h_c\|^2`$. With weight $w_a$ it is, up to factors $1+O(n^{-0.4})$, the average of $`\int_{\mu_{Lc}}g_a |F_{Lac}h_c|^2`$. Replacing $`F_{Lac}h_c`$ by $`F_{Lc}h_c`$ here costs $`O(\eta)\|h_c\|^2`$ by (6) and Cauchy–Schwarz, since the first average is bounded. The new average is at least $`(1-\eta-B/q)\|h_c\|^2`$ by property 3. This proves (8).

Now $`1-w_aw_c\le(1-w_a)+(1-w_c)`$. For the first term use (8) on the factor carrying $h_c$ and the trivial norm bound on the one carrying $h_a$, and interchange roles for the second. Cauchy–Schwarz bounds the total error by $O(\sqrt\eta)$. The remaining unweighted inner products average to

```math
 \mathbb E_{a,c}^{\ne}\langle h_a,h_c\rangle
       =\|\mathbb E_a h_a\|^2-q^{-1}\mathbb E_a\|h_a\|^2=-1/q.
```

Thus the squared norm is $O(\sqrt\eta)$, proving (7).

### 4. Comparing full query algorithms

Decompose the reference input space by splitting each letter space into constants and its mean-zero subspace. A component $S\subseteq[n]$ has coefficients $h(x_S)$ of the $y$ Walsh expansion, mean zero in each $x_i$ for $i\in S$ with the other arguments fixed. The norm squared is $`\mathbb E_{x_S}\|h(x_S)\|^2`$ using uniform letters. After $t$ queries, only $|S|\le t$ and $y$ degrees at most $t$ occur, as a letter query affects a single letter factor and a sign query toggles just one Walsh coordinate.

On the space for law $b$ let $D_i$ denote conditional averaging over $x_i$ given $y$ and the other letters. These orthogonal projections commute by conditional independence. Write $`\Pi_S=\prod_{i\in S}(I-D_i)`$. For coefficients depending on $x_S$, even without a centering condition, put

```math
 (J_S h)(x_S,y)=F_L h(x_S)(y),\qquad
 L=(v_{i x_i}:i\in S).
```

On reference component $S$ put $`W h=\Pi_S J_S h`$. The resulting ranges for different $S$ are orthogonal, since they depend only on $y,x_S$ and are conditionally centered in each indicated letter. The density of $x_S,y$ relative to uniform is $`\prod_{i\in S}(g_{v_{i x_i}}/Z_i)`$. By property 3, $`g_v\le f_v`$ and (5),

```math
 \|J_S h\|_b^2\le
 (1-\eta)^{-|S|}\mathbb E_{x_S} A_L\|h(x_S)\|^2
 \le (1+o(1))\mathbb E_{x_S}\|h(x_S)\|^2
```

for $|S|\le T+1$, since $T\eta=o(1)$. Thus $W1=1$ and $`\|W\|\le1+o(1)`$ on the required subspace.

For a query to $y_j$, multiplication by $y_j$ in the current standardized basis on coordinate $j$ has matrix

```math
 \begin{pmatrix}m_j&\sigma_j\\\sigma_j&-m_j\end{pmatrix}
```

instead of the Walsh swap. Their difference has norm $O(T\beta)$ uniformly. The preceding density bound, commutation with $\Pi_S$ and orthogonality across $S$ give (2) with $e=O(T\beta)$.

For a letter query to $i$, group reference components in pairs $`S,S\cup\{i\}`$, $i\notin S$. Write $a=x_i$ and combine their coefficients into $`h_a=k+h_a^0`$ with $`k=\mathbb E_a h_a`$ and $`\mathbb E_a h_a^0=0`$, suppressing $x_S$. On the pair,

```math
 W h=\Pi_S\big[J_S k+(I-D_i)J_{S\cup\{i\}}h^0\big].
```

This differs from $`\Pi_S J_{S\cup\{i\}}h`$ in norm by at most $`O(\eta^{1/4})\|h\|`$. Indeed the change from $J_S k$ to $`J_{S\cup\{i\}}k`$ costs $`O(\eta)\|k\|`$ by (6). For fixed $x_S$, the remaining term before $\Pi_S$ is

```math
 D_i J_{S\cup\{i\}}h^0
       = Z_i^{-1}\mathbb E_a g_a F_{La}h_a^0 ,
```

so (7) applies. In both estimates the marginal measure on $y,x_S$ is bounded for each uniform $x_S$ by $`(1-\eta)^{-|S|}A_L\,d\mu_L`$, and the extra $Z_i^{-1}$ factors cost at most $(1-\eta)^{-1}$ each. This justifies the estimates in the actual norm.

The simpler map $`\Pi_S J_{S\cup\{i\}}`$ intertwines any query unitary controlled on $a$ exactly, since it acts on the $y$ coefficients at fixed labels and centers only letters other than $i$. Using the approximation before and after the query gives (2) with $e=O(\eta^{1/4})$. For distinct $S$ excluding $i$ the errors are orthogonal, as each depends only on $`x_{S\cup\{i\}},y`$ and is centered on $S$. This also proves the estimate on the full direct sum. Only sets of size at most $T$ are needed for a query starting at time $`t<T`$.

As $T(\eta^{1/4}+T\beta)=O(n^{-1/400}+n^{-0.48}\sqrt{\log n})=o(1)$, the comparison principle proves the claim for both signs $b$. It still holds with additional independent uniform input bits carried identically through all three laws, by tensoring $W$ with their identity. In particular it applies to direct bit queries to the code of $x_i$, since those are controlled on that letter.

### 5. An exact promise and its polynomials

Let $M$ be the nearest even integer to $n^2\tanh\beta$ (break ties down), and add $p=2\lfloor n^{3/2}/2\rfloor$ extra signs $z_j$. Encode each $x_i$ by (1), and $y,z$ by single bits per sign. On valid blocks put

```math
 s=\frac{H+\sum_{j=1}^p z_j}{M}.
```

The promise is $`s=b\in\{-1,1\}`$ and the required output is $(1+b)/2$. On arbitrary binary blocks extend $H$ to the polynomial

```math
 \widehat H=\sum_{i,a}D_a(u_i)\,(r_{ia}\cdot y).
```

Here $y,z$ are interpreted via $`1-2\,\mathrm{bit}`$ and the labels are identified bijectively with binary vectors. This is a degree at most three polynomial. Its value is an average of valid $H$'s at fixed $y$, so property 1 bounds its absolute value. Extend $s$ with this polynomial. Since $`2M/(n^{3/2}\sqrt{\log n})\to2.04>2.02`$ and $p=o(n^{3/2}\sqrt{\log n})$, we have $|s|\le2$ on the whole cube for sufficiently large $n$. Thus

```math
 P_{\rm app}=\tfrac12+\tfrac14 s,\qquad
 P_{\rm ex}=\tfrac12+\tfrac14(3s-s^3)
```

are globally in $[0,1]$ and have promise errors $1/4$ and zero, respectively. The range for the second follows from $2\mp(3s-s^3)=(2\pm s)(1\mp s)^2$.

It remains to ensure the extra signs cannot reveal the answer cheaply. Under law $b$, by (4) and Markov, with probability $1-o(1)$ the even integer $d=bM-H$ satisfies $|d|\le n^{3/2-0.04}$. Parity holds since $n$ is even and $H$ is a sum of $n^2$ signs. On this event start with independent uniform $z$ and change its sum to $d$ by flipping a uniform subset of the requisite sign, of size $`|\sum_j z_j-d|/2`$. Off the event leave it unchanged. The modified input satisfies the promise with the correct sign with probability $1-o(1)$.

Except with probability $o(1)$, $`|\sum_j z_j|\le n^{3/2-0.04}`$ by the second moment bound. For each fixed initial input satisfying this bound, every extra position has conditional probability $O(n^{-0.04})$ of being changed, since each sign occurs at least $p/3$ times. At a query on the unmodified state, the expected squared difference of the two oracle actions is at most four times the query probability on changed positions, averaged over flips, hence $O(n^{-0.04})$. Telescoping the product of query unitaries with unmodified prefixes and applying Cauchy–Schwarz bounds the expected final distance by $O(Tn^{-0.02})=o(1)$ on these initial inputs. On the exceptional set use the trivial bound 2 on final distance. Output probabilities therefore change by $o(1)$, since their difference is at most twice the state distance.

By §4 both modified laws now have acceptance probabilities within $o(1)$ of the same reference probability for any algorithm with at most $T$ queries. Success on the promise would separate them by at least $1/3-o(1)$. This contradiction proves $`Q>T`$ on $N=nq+n+p=\Theta(n^3)$ bits, as claimed. The same padding argument as in Theorem 1 applies.

## Scope of the finite verification

Run `python3 verify_all.py` to reproduce the recorded output. The accompanying standard-library verifier checks finite identities and examples used by the proofs, including malformed encodings, the orthogonality and query-transition argument, and the change of sign basis and conditional projections. It uses exact rational arithmetic or exact squared-norm comparisons. It includes deliberate failures to check that the tests can detect invalid substitutions. The existence of the large random tables and the asymptotic query bounds follow from the arguments above. They are not inferred from finite samples.
