# Absolute separability with a repeated largest eigenvalue

## Result and scope

The [Physics Commons question PC-270](https://openrsi.foundation/openrsi-physics/commons/p/PC-000270/) asks whether positivity under partial transposition on every global unitary orbit member (APPT) suffices for separability on the whole orbit (AS). I obtain an exact reduction in local dimension, a spectral inequality for witnesses, and a quantitative result for three equal deficits. The all-dimensional equivalence remains open in this work.

Write $`P_x=xx^*`$, and use unnormalized positive operators throughout. Divide by the trace for states. For a spectrum in dimension $mn$, let $`c>0`$ be its largest value and list the positive **deficits** $`x_i=1-\lambda_i/c`$ in decreasing order. Thus after rescaling the spectrum consists of $mn-k$ ones and the $k$ entries $1-x_i$. We can also use any $c$ at least the largest value, padding with further deficits as needed.

**Theorem 1 (exact dimension reduction).** For $k\ge1$ set

```math
 d_k=\max\{2,\lceil k^2/2\rceil\},\qquad
 m'=\min(m,d_k),\quad n'=\min(n,d_k).
```

The original spectrum is AS if and only if the spectrum with the same deficits and $m'n'-k$ ones is AS on $m'\otimes n'$. The same equivalence holds separately for APPT. These statements hold for every choice of the deficits, including endpoints. For $k=0$ both properties are automatic. Section 5 gives an explicit sequence of finite spectral inequalities with a uniform error estimate in the reduced dimension.

In particular, for three arbitrary lower eigenvalues the entire question in unbounded local dimensions reduces to dimensions at most $5\otimes5$. There is a counterexample in this class in some dimension if and only if there is one on $5\otimes5$, as shown below. No margin from either boundary is required. For $k\ge3$ the cutoff is sharp for the particular rank-one annihilation step of the proof. Its optimality for AS itself is unknown.

**Theorem 2 (pair products).** Let $W$ be Hermitian, block positive (nonnegative on product vectors), of trace one. Denote its decreasing eigenvalues by $w_i$. Form all products $`w_i w_j,\ i<j`$, of its eigenvalues, sorted as $`z_1\ge\cdots\ge z_M`$, where $M=\binom{mn}{2}$. Then

```math
 \boxed{\quad \sum_{i=1}^M(z_i+z_{M+1-i})^2
       \le 2(1-\mathrm{Tr}\, W^2)^2 .\quad}                       \tag{1}
```

In particular, writing $`w_1\ge w_2\ge\cdots`$, for $k\ge2$, $p=\binom{k}{2}$, and $k\le mn$,

```math
 \boxed{\quad
 \frac12\left(\sum_{i=1}^k w_i\right)^2+
 \left(\frac{3\sqrt p}{4}-\frac12\right)\sum_{i=1}^k w_i^2
 \le \sqrt p\quad}                                               \tag{2}
```

whenever $w_k\ge0$. Section 4 sharpens the three-term consequence.

**Theorem 3 (three equal deficits).** For every trace-one block-positive $W$ in all finite bipartite dimensions $m,n\ge2$,

```math
 w_1+w_2+w_3 < U=\frac{1502947}{1000000}.
```

Consequently for a rank-three orthogonal projection $Q$ and $0\le t\le1$,

```math
 \begin{array}{lll}
 0\le t\le 1000000/1502947 &\Longrightarrow& I-tQ\ \text{is AS},\\
 0\le t\le 2/3 &\Longleftrightarrow& I-tQ\ \text{is APPT}.
 \end{array}                                                     \tag{3}
```

The proved AS interval covers more than $99.8\%$ of the exact APPT interval in the parameter $t$. In particular the upper-to-lower eigenvalue ratio can reach $1502947/502947$, compared with the necessary upper bound 3. The estimate leaves $`1000000/1502947<t\le2/3`$ undecided in general. Section 4 gives a test for unequal deficits and proves a sharp endpoint result for witnesses whose lowest eigenvalue is at most $-0.48$.

## 1. Duality and a dimension reduction by local filters

A separable operator is a finite sum of positive product operators. This cone is closed, since the trace-one section is the convex hull of the compact set of unit product projectors in a finite-dimensional space. The dual cone consists exactly of the block-positive Hermitian operators. Thus by finite-dimensional separation we can test separability by trace pairings with all such operators. Every separable operator has positive partial transpose, since transposition preserves positivity on each product factor.

Here are two useful elementary bounds. For a block-positive $W$, put $A=\mathrm{Tr}_B W$, and write $`W_{uv}=(u^*\otimes I)W(v\otimes I)`$. Then

```math
 A\succeq0,\qquad \|W_{uv}\|_1\le\sqrt{(u^*Au)(v^*Av)},\qquad
 \|W\|_{\mathrm{F}}\le\mathrm{Tr}\,W.                               \tag{4}
```

Indeed $`|f^*W_{uv}f|^2\le(f^*W_{uu}f)(f^*W_{vv}f)`$ for each $f$. Sum absolute values over an orthonormal eigenbasis of a unitary and use Cauchy–Schwarz. Maximizing the absolute trace pairing over unitaries gives the trace norm by singular value decomposition. Squaring and summing the block bounds over an orthonormal basis gives the last inequality. Hence nonzero witnesses can be normalized to trace one, and their normalized set is compact.

For $`x_1\ge\cdots\ge x_k\ge0`$ define

```math
 H_{m,n}(x)=\max_{W}\sum_{i=1}^k x_i w_i ,
```

with $W$ block positive of trace one and $w_i$ in decreasing order. In this support-function calculation allow arbitrary nonnegative weights $x_i$ and a free scalar $c$, with normalized deficits corresponding to $c=1$. Then $`cI-V\mathrm{diag}(x)V^*`$ is separable for every isometry $V$ onto a $k$-plane if and only if $c\ge H_{m,n}(x)$. Indeed maximizing the trace pairing with the subtracted term places the largest weights on the largest eigenvalues. This rearrangement rule follows by writing the pairing using squared moduli of unitary entries. They are doubly stochastic, so each partial sum of the first $j$ output coordinates is bounded by the sum of the largest $j$ inputs. Summation by parts gives the claim. The reverse ordering gives the minimum. Also $`H_{m,n}(x)\ge x_1`$ by taking a pure product projector.

### An elementary dimension fact

Over the complex numbers, $s\le u+v-2$ homogeneous bilinear equations in two vectors of lengths $u,v$ admit a simultaneous solution with both vectors nonzero. Equivalently, a linear subspace of $u$-by- $v$ matrices of codimension at most $u+v-2$ contains a nonzero rank-one matrix.

For completeness, in the graded ring generated by $`X_iY_j`$ of degree one, the degree- $h$ dimension is
$\binom{h+u-1}{u-1}\binom{h+v-1}{v-1}$, by counting all monomials of bidegree $(h,h)$. If the common zeros of the linear forms in the rank-one matrix coordinates consisted only of zero, every generator would be nilpotent in the quotient by those forms. Indeed, if one were not nilpotent, invert it and take a maximal ideal of this nonzero finitely generated complex algebra. The residue field is $\mathbb C$, so the resulting complex point would have that coordinate nonzero and all two-by-two minors zero. To recall the field argument, choose a maximal algebraically independent subset of the finitely many algebra generators of a field over $\mathbb C$. After inverting one nonzero polynomial in that subset, all the remaining generators are integral over the resulting polynomial localization by clearing denominators of monic equations. A ring over which a field is integral is itself a field, as seen by applying integrality to inverses. A polynomial ring in at least one variable with one polynomial inverted cannot be a field, since some linear factor in the first variable does not divide the inverted polynomial. Thus the subset is empty and algebraic closedness gives the assertion.

Nilpotence of the finitely many generators makes the quotient finite dimensional. Lifting a homogeneous basis and inducting in degree would generate the entire ring as a module over the algebra generated by the $s$ forms. Through degree $h$ this allows $O((1+h)^s)$ dimensions, whereas the displayed count summed through $h$ grows as $h^{u+v-1}$. This contradiction proves the fact.

### One reduction step

Work on $\mathbb C^d\otimes\mathbb C^b$, where $`d>d_k`$, and put $`X=V\mathrm{diag}(x)V^*`$. Local letters acting on the first factor suppress the tensor factor $I_b$. The $k^2$ equations

```math
 V^*D V=0,\qquad D=vu^*
```

are bilinear in $v,\bar u$. Since $k^2\le2d-2$, the dimension fact supplies unit vectors $u,v$. If they are parallel, the range of $V$ misses the whole row $u\otimes\mathbb C^b$, so we can split off $`cP_u\otimes I_b`$. Assume henceforth that they are independent.

For either $`J=D+D^*`$ or $`J=i(D-D^*)`$, the restriction to their span has determinant $-h$ with $`h=1-|u^*v|^2>0`$, by expanding $v$ in an orthonormal basis starting with $u$. Write the two eigenvalues as $a,-b_0$ with $`a,b_0>0`$, so $ab_0=h$. Put

```math
 F_+=\frac{b_0 I+J}{a+b_0},\quad F_-=\frac{aI-J}{a+b_0},
 \qquad (\alpha_+,\alpha_-)=\frac{(b_0,a)}{a+b_0}.
```

They sum to the identity, are positive of rank $d-1$, and satisfy $`V^*F_\pm V=\alpha_\pm I_k`$. Factor $`F_\pm=C_\pm^*C_\pm`$ with $d-1$ rows. Then $`C_\pm V/\sqrt{\alpha_\pm}`$ are isometries into the smaller space.

Assume the desired property holds on the entire smaller orbit. Apply it to these two isometries, pull back by the local $C_\pm$, and add. Local congruences preserve separability and PPT, with the conjugated filter on a transposed factor. The result has the desired property in its current orientation and equals

```math
 \sum_\pm \big(c F_\pm-F_\pm X F_\pm/\alpha_\pm\big)
 = c I-X-JXJ/h .
```

Average the two choices of $J$. The correction to add back is

```math
 (DXD^*+D^*XD)/h
 = (P_v\otimes X_{uu}+P_u\otimes X_{vv})/h ,
```

a separable operator because $X\succeq0$. This proves the lifting implication. For the converse, embed an arbitrary smaller isometry into the bigger system and compress locally. Repeat on either factor. There is room for all $k$ columns since a reduction only occurs when the remaining local size is at least $d_k\ge k$. This proves Theorem 1 and the exact identity $`H_{m,n}(x)=H_{m',n'}(x)`$.

### Exact two-deficit case and the APPT formula for three deficits

For two deficits $a\ge b\ge0$, the support function in any dimensions is

```math
 H_{m,n}(a,b)=\frac{a+\sqrt{a^2+b^2}}2 .
```

Here is a self-contained derivation of this known result. Theorem 1 reduces both tests to two qubits. On two qubits a PSD matrix with PSD partial transpose is separable, as the following argument recalls. If the matrix has rank at most two, its kernel contains a product vector by the dimension fact. Move it to $|00\rangle$ by local unitaries. The $00$ diagonal entry of the partial transpose also vanishes, so positivity kills its entire row, in particular forcing the original $01,10$ entry to vanish. The remaining block in order $01,10,11$ has form

```math
 \begin{pmatrix}p&0&u\\0&q&v\\\bar u&\bar v&r\end{pmatrix},
 \qquad r\ge |u|^2/p+|v|^2/q .
```

Terms with zero denominator vanish and are omitted. The displayed Schur complement inequality lets us split the last diagonal between PSD blocks on $01,11$ and $10,11$, each supported on a fixed local factor. This proves separability. If the partial transpose has rank at most two, apply the same proof and transpose back.

If both ranks $r,s$ are at least three, Hermitian perturbations supported on the range and whose partial transposes are supported on the transposed matrix's range form a real space of dimension at least $r^2+s^2-16\ge2$. Choose a nonzero traceless perturbation in it. Along the resulting line, simultaneous positivity holds on a closed bounded interval about zero with nonempty interior, by positivity on the two supports and fixed trace. Each endpoint loses at least one rank without increasing the other. Induct on the sum of ranks and interpolate. This proves the two-qubit assertion.

For a pure projector with ordered Schmidt coefficients $r_i$ of squared sum one, the eigenvalues of its partial transpose are $r_i^2$ and $`\pm r_i r_j`$ for $`i<j`$, with extra zeros. This follows by diagonalizing the two-by-two exchange blocks. Thus the two largest slots are $`r_1^2,r_1r_2`$. Testing the partial transpose of the orbit against pure projectors and moving the transpose across the trace, the required scalar is the maximum of $`a r_1^2+b r_1r_2`$. The top eigenvalue of the corresponding two-by-two symmetric matrix gives the displayed formula.

For three deficits $a\ge b\ge c\ge0$ and both local dimensions at least three, the APPT threshold for $sI-X$ is

```math
 s\ \ge\ \max\left\{
 \frac{a+c+\sqrt{(a-c)^2+b^2}}2,\
 \frac{a+\sqrt{a^2+b^2+c^2}}2\right\}.                            \tag{5}
```

Indeed the three largest slots are $`r_1^2,r_1r_2,\max(r_2^2,r_1r_3)`$. By trace duality of partial transposition and rearrangement we maximize the weighted sum of these slots. The two quadratic forms have the displayed largest eigenvalues, with ordered nonnegative maximizing vectors (the second has tail proportional to $(b,c)$). In two rows keep only the first form. Thus the APPT test is unchanged upon padding from at least three rows to five. An entangled orbit member stays entangled when padded by an identity on additional local rows or columns, since it can be recovered by local compression. For two rows there is no counterexample by [Johnston, Theorem 1](https://doi.org/10.1103/PhysRevA.88.062330). This proves the counterexample reduction stated after Theorem 1. Substituting $a=b=c=1$ gives the APPT claim in (3). The rank-two Schmidt vector with equal nonzero coefficients attains $3/2$.

### Limitation of the filter step

The following explains the cutoff for this method alone. For $k\ge3$ and $d=\lceil k^2/2\rceil$, a generic $k$-plane in $d\otimes d$ has no such nonzero $D$ on either side. Before orthonormalizing, view its $k$ generators as a freely chosen tuple of $d$ row slices in $\mathbb C^{d\times k}$. For fixed independent projective $u,v$, the two contractions $L,R$ are free matrices and the condition is $`L^*R=0`$. If $L$ has rank $r$, its rank condition costs $(d-r)(k-r)$ complex dimensions and $R$ loses $rk$ further dimensions. The total is at least $k^2$, since the excess is $(k-r)(d-k-r)$ and $d\ge2k-1$ (at $r=k$ it is zero). Varying the directions restores only $`2d-2<k^2`$ complex dimensions. For parallel directions the zero contraction costs $`dk>d-1`$.

These counts can be read in real dimensions by doubling all counts. Use projective coordinate charts, a nonzero minor to solve for the dependent entries of $L$, and solve the linear conditions on $R$ by that minor. The other slices are free after an invertible change of row coordinates. Such smooth parametrizations from lower real dimension have measure-zero image, by covering bounded pieces on which they are Lipschitz by small cubes. The same reasoning applies on the other factor and orthonormalizing preserves the zero-compression condition. This argument does not prove a lower bound on the true minimal dimension for an AS test.

## 2. Exterior squares and the spectrum of a witness

The norm estimate in this section adapts the two-copy compression argument of [Peng, Sections 2–3](https://hexagonmath.org/2612.04720). We retain the operator on the alternating subspace and compare its ordered eigenvalues to their negatives.

On two copies let $`S_A,S_B`$ interchange the respective local factors, and $`S=S_AS_B`$. Write $U_0=W\otimes W$, $`P_\pm=(I-S)(I\pm S_A)/4`$, $`K_\pm=P_\pm U_0 P_\pm`$. Thus $P_+$ projects onto $\mathrm{Sym}^2 A\otimes\bigwedge^2 B$, with the roles reversed for $P_-$. Denote by $U$ the restriction of $U_0$ to the full exterior square. It exists because $U_0$ commutes with $S$. Write $R=S_A$ on this same space. Then

```math
 U+RUR=2(K_++K_-),\qquad
 \delta=1-\mathrm{Tr}\,W^2\ge0 .
```

We show

```math
 \|K_+\|_{\mathrm{F}}^2,\ \|K_-\|_{\mathrm{F}}^2\le\delta^2/4.        \tag{6}
```

For arbitrary local vectors $x,y$, let $C=W_{xy}$ and $`A_0=\mathrm{Tr}_B W`$. By (4) and the singular values $\sigma_i$ of $C$,

```math
 d(x,y)=(x^*A_0x)(y^*A_0y)-\|C\|_{\mathrm{F}}^2
 \ge2\sum_{i<j}\sigma_i\sigma_j
 \ge2\|\textstyle\bigwedge^2 C\|_{\mathrm{F}}.
```

The squared exterior norm is the sum of $`\sigma_i^2\sigma_j^2`$ over $`i<j`$, by singular value decomposition. The Hermitian matrix

```math
 D_{ij,kl}=(A_0)_{ik}(A_0)_{lj}-\mathrm{Tr}(W_{ij}W_{kl}^*)
```

has expectation $d(x,y)$ on $x\otimes\bar y$. Thus $D$ is block positive and has trace $\delta$. Its marginals are positive of trace $\delta$, and by (4) all three Frobenius norms are at most $\delta$.

For independent standard complex Gaussian $x,y$ use $\mathbb E(P_x^{\otimes2})=I+\mathrm{Swap}$, immediate by matching the two conjugated and two unconjugated indices, with $\mathbb E|x_i|^4=2$. Expanding the two swaps gives

```math
 \mathbb E d(x,y)^2
 =\delta^2+\|\mathrm{Tr}_1D\|_{\mathrm{F}}^2+
 \|\mathrm{Tr}_2D\|_{\mathrm{F}}^2+\|D\|_{\mathrm{F}}^2\le4\delta^2.
```

Contracting $K_+$ with $x^{\otimes2}$ on the left and $y^{\otimes2}$ on the right in the symmetric factor gives exactly $\bigwedge^2 C$ in the alternating factor. The same identity contributes a factor two on each symmetric side. Thus
$`16\|K_+\|_{\mathrm{F}}^2=4\mathbb E\|\bigwedge^2 C\|_{\mathrm{F}}^2\le4\delta^2`$.
Exchange the two factors for the other inequality.

The spectrum of $U$ consists of the $z_i$, by taking wedges of the eigenbasis. Rearrangement minimizes $\mathrm{Tr}(U R U R)$ over relative eigenbases at reverse order. Therefore

```math
 \sum_i(z_i+z_{M+1-i})^2
 \le\|U+RUR\|_{\mathrm{F}}^2
 =4(\|K_+\|_{\mathrm{F}}^2+\|K_-\|_{\mathrm{F}}^2)\le2\delta^2 ,
```

proving (1).

## 3. Consequences for sums of positive eigenvalues

Let $`u=(w_1,\ldots,w_k)\ge0`$, $s=\sum u_i$, $p=\binom k2$, and let $v$ list the magnitudes of the strictly negative eigenvalues in decreasing order, padded by zeros. For $2p\le M$, by (1) the sum of the $p$ largest products plus the sum of the $p$ smallest products is at most $`\sqrt p\,\delta`$. A slightly stronger bound is

```math
 \sum_{i=1}^p(z_i+z_{M+1-i})\le L_{M,p}\delta,\qquad
 L_{M,p}=\frac pM+
 \sqrt{p(1-2p/M)(1-1/(2M))}                                    \tag{7}
```

when $2p\le M$. Indeed the vector $`z_i+z_{M+1-i}`$ has sum $\delta$, since $\sum w_i=1$. Center it and pair with the indicator of the outer $2p$ positions divided by two, also centered. Cauchy–Schwarz gives (7).

For the general estimate (2) one may always work with $2p\le M$ by extending $W$ with zeros on extra local rows. This preserves trace, block positivity and the $k$ nonnegative leading values. Use the uncentered bound $`\sqrt p\,\delta`$ there. The $p$ largest products sum to at least $`(s^2-\|u\|^2)/2`$. The magnitude of the negative contribution from the bottom $p$ is at most $`\sqrt p\,\|W_+\|_{\mathrm{F}}\|v\|`$, by Cauchy–Schwarz over the selected opposite-sign pairs. Here $W_+$ denotes the positive part. Consequently, with $`B=\|W_+\|_{\mathrm{F}}`$,

```math
 (s^2-\|u\|^2)/2
 \le\sqrt p\,(1-B^2-\|v\|^2+B\|v\|)
 \le\sqrt p\,(1-3B^2/4).
```

Since $`B\ge\|u\|`$, this proves (2). For instance, even without dimension reduction it yields
$s\le\sqrt{\sqrt3/(1/3+\sqrt3/4)}$ for $k=3$.

## 4. A tighter bound for three deficits

It suffices to work on $5\otimes5$. To bound the support function for smaller or rectangular dimensions, first use Theorem 1, then extend witnesses by zero to $5\otimes5$, which cannot decrease the sum of the top three. There $M=300$, and (7) with $p=3$ allows the rational upper bound

```math
 L=172322/100000 > L_{300,3}.
```

Write $`a=w_1,b=w_2,c=w_3,\ u=(a,b,c)^\top,\ s=a+b+c`$. We need only treat $s\ge3/2$. Then $`c>0`$ by (4) and Cauchy–Schwarz, and there is at least one negative eigenvalue. Write $\mu=v_1$ for the largest negative magnitude. The three most negative products are the negatives of the three largest $`u_i v_j`$, since no later positive entry can improve on these three choices. Depending on how many different negative factors are used, the sum of those magnitudes is bounded by one of

```math
 s\mu,\qquad (a+b)v_1+a v_2,\qquad a(v_1+v_2+v_3).
```

For the middle case the column used twice can be taken to be the largest one by rearrangement. Ties can be broken either way.

For the last two cases, use $\ell=(a+b,a,0)$ or $(a,a,a)$ respectively. By (7), dropping unneeded squared eigenvalues and completing the square in $v$ gives

```math
 s^2/2+(L-1/2)\|u\|^2-\|\ell\|^2/(4L)\le L.                      \tag{8}
```

However the matrix of the left side minus $4Ls^2/9$ is positive definite in both cases. Explicitly the matrix is

```math
 (L-1/2)I+(1/2-4L/9)\mathbf{1}\mathbf{1}^\top-\frac{G}{4L},
 \qquad
 G=\begin{pmatrix}2&1&0\\1&1&0\\0&0&0\end{pmatrix}
 \quad\text{or}\quad G=\mathrm{diag}(3,0,0).
```

The leading minors of these two matrices exceed $0.66,0.37,0.19$ in the first case and $0.52,0.42,0.26$ in the second, by rational substitution. This contradicts (8) for $s\ge3/2$.

In the remaining case, with all three negative products using the same negative eigenvalue, block positivity constrains the tail. There are at most 16 strictly negative eigenvalues, since a negative subspace of dimension 17 in $5\otimes5$ would contain a product vector by the dimension fact of Section 1. Thus the remaining negative magnitudes after $\mu$ have squared sum at least $(s-1-\mu)_+^2/15$, where $r_+=\max(0,r)$. Using $`\|u\|^2\ge s^2/3`$, (7) yields

```math
 \frac{1+L}3s^2+L\mu^2-s\mu+\frac L{15}(s-1-\mu)_+^2\le L.
```

Here $`s-1-s/(2L)>0`$ at $s=3/2$ and increases thereafter. Completing the square, the minimum of
$(\mu-s/(2L))^2+(s-1-\mu)_+^2/15$
equals $(s-1-s/(2L))^2/16$. Therefore

```math
 f(s)=\left(\frac{1+L}3-\frac1{4L}\right)s^2+
 \frac L{16}\left(s-1-\frac{s}{2L}\right)^2-L\le0.
```

Both squared terms increase for $s\ge3/2$ and their coefficients are positive. But direct rational evaluation gives $`f(U)>1/10^6`$. This proves Theorem 3 by duality.

**Unequal deficits.** For $a\ge b\ge c\ge0$ now denoting deficits as in (5), put $x=(a,b,c)^\top$,
$G_0=\frac12\mathbf{1}\mathbf{1}^\top+(3\sqrt3/4-1/2)I$.
A sufficient test for $sI-X$ to be AS is

```math
 s\ \ge\ \min\left\{\frac{a-c+\sqrt{(a-c)^2+(b-c)^2}}2+Uc,\
      \max\left(\sqrt{a^2+b^2},\sqrt{\sqrt3\,x^\top G_0^{-1}x}\right)
              \right\} .                                         \tag{9}
```

The first bound splits $x=(a-c,b-c,0)+c(1,1,1)^\top$ and uses the exact two-deficit formula of Section 1 together with Theorem 3. It is exact for $c=0$. The second bound uses (2) and Cauchy–Schwarz in the quadratic form $G_0$ when $w_3\ge0$. For $`w_3<0`$, discard the third term and apply (4) to the first two.

### Necessary conditions on any remaining detector

There is also an exact restriction at the *PPT endpoint*, directly in the original dimensions. If $`s=w_1+w_2+w_3\ge3/2`$, both marginals have leading eigenvalues $`h_1,h_2`$ satisfying

```math
 h_1h_2\ge\mu^2\ge ((\sqrt3-1)/2)^2,\qquad h_1+h_2\ge\sqrt3-1 .       \tag{10}
```

After removing the top three eigenvalues and the most negative one, the vector of remaining eigenvalues of $W$ has Euclidean norm less than $0.067$. Each of the three largest is within $0.065$ of $s/3$.

Indeed repeat the preceding argument with the uncentered $L=\sqrt3$, extending by zero if necessary. For the two excluded cases use the looser bound $1.733\delta$ on the outer product sum. The two matrices following (8) remain positive definite with this rational constant. Now retain the discarded squares. With $E$ the sum of squares outside the four specified eigenvalues,

```math
 (L-1/2)\sum_{i=1}^3(w_i-s/3)^2+
 L\left[\left(\mu-\frac{s}{2L}\right)^2+E\right]
 \le L-\left(\frac{1+L}3-\frac1{4L}\right)s^2.                     \tag{11}
```

Replacing $s$ by $3/2$ on the right gives
$\sqrt{(\mu-s/(2L))^2+E}\le (2-\sqrt3)/4$.
This proves the assertion about $\mu$ and $E$. For a zero-sum triple each squared entry is at most two thirds of the squared norm. Substitution in (11) yields the stated $0.065$ bound.

For clarity, the marginal estimate $`\mu\le\sqrt{h_1h_2}`$ follows from the row normalization argument of [Zhang, two upper deviations, Section 1](https://doi.org/10.5281/zenodo.25537331). Work on the support of the first marginal $H$, as (4) kills zero rows. Rank one would imply $W\succeq0$. Normalize $Z=(H^{-1/2}\otimes I)W(H^{-1/2}\otimes I)$, whose first marginal is the identity. For an arbitrary vector $`z=\sum_j s_j e_j\otimes f_j`$ in descending Schmidt order and $r\ge1$, put $`r_1=r,\ r_j=1`$ otherwise. Average the projectors onto the products

```math
 \left(\sum_i s_i\zeta_i e_i/\sqrt{r_i}\right)
 \otimes\left(\sum_j\sqrt{r_j}\bar\zeta_j f_j\right)
```

over independent cube roots of unity. Matching powers gives $P_z$ plus product projectors $`P_{e_i\otimes f_j}`$ for $i\ne j$ with weights $`s_i^2 r_j/r_i`$. Each row of $Z$ has diagonal block of trace one. Thus
$`-z^*Zz\le s_1^2/r+r(\|z\|^2-s_1^2)`$.
Every row has squared norm bounded by the largest squared Schmidt coefficient. Since $1/r-r\le0$, the right side can only increase upon replacing $s_1^2$ by the squared norm in the leading row of $H$. Undoing the normalization gives
$`W\succeq-\mathrm{diag}(h_1/r,rh_2,\ldots)\otimes I`$.
Set $`r=\sqrt{h_1/h_2}`$ and exchange factors for the second marginal. This proves (10).

### A sharp endpoint result for witnesses with a large negative eigenvalue

**Theorem 4.** For a trace-one block-positive $W$ in any local dimensions at least two, if $\mu=-w_{mn}\ge0.48$ then
$`w_1+w_2+w_3\le 3/2`$.
Equality requires exactly the four nonzero eigenvalues
$(1/2,1/2,1/2,-1/2)$, and is attained by a partially transposed maximally entangled two-row pure projector. In particular every witness strictly detecting a member of the orbit at $t=2/3$ must satisfy

```math
 (\sqrt3-1)/2\le\mu<0.48,\qquad \mathrm{Tr}\,W^2<0.985.
```

**Proof.** Assume $s\ge3/2,\ \mu\ge0.48$. Use $U,R$ as operators from Section 2, and put $\Omega=U+RUR$. Let $E_4$ project onto the four eigenvectors specified in (11). Put $F=\bigwedge^2 E_4$, a rank-six projection commuting with $U$. By (10), (11), Theorem 3 and $`\mathrm{Tr}\,W^2\le1`$, the four eigenvalue magnitudes lie in $[0.435,0.567]$, the others are at most $0.067$, and
$`\delta\le 1-3/4-0.48^2<0.02`$. With $`u=(w_1,w_2,w_3)^\top`$ write

```math
 r=\mathrm{Tr}(FU)=s^2/2-\|u\|^2/2-s\mu .
```

We have

```math
 r-3\delta/2\ \ge\ 2s^2/3-3/2+
   \left(\|u\|^2-s^2/3\right)+3(\mu-s/3)^2/2\ \ge\ 0,             \tag{12}
```

where the difference in the first inequality is $3E/2$ from (11).

In an eigenbasis of $U$ adapted to $F$, write $I_0$ for the six selected indices, $\xi_i$ for the eigenvalues, and
$`l=\sum_{i\in I_0,j\notin I_0}|R_{ij}|^2`$. For these cross terms

```math
 |\xi_i+\xi_j|\ge0.435^2-0.567(0.067)>0.15,\qquad
 |\xi_i-\xi_j|\le0.567^2+0.567(0.067)<0.36 .
```

In particular $\mathrm{Tr}(F\Omega)\ge 2r-0.36l$, by summing over the selected indices with the doubly stochastic weights $|R_{ij}|^2$, which are symmetric. More explicitly, the difference from $2r$ is the sum of $`(\xi_j-\xi_i)|R_{ij}|^2`$ over the cross terms with $i\in I_0$.

Since $`(\Omega R)_{ij}=(\xi_i+\xi_j)R_{ij}`$, both cross blocks together contribute at least $2(0.15)^2l$ to its squared Frobenius norm. Within the six indices the sum of $`\xi_i+\xi_j`$ weighted by $|R_{ij}|^2$ is at least $2r-2(0.567)^2l\ge3\delta-0.65l$, with total weight at most six. By Cauchy–Schwarz,

```math
 2\delta^2\ge\|\Omega R\|_{\mathrm{F}}^2
 \ge (3\delta-0.65l)_+^2/6+2(0.15)^2l .
```

If $\delta=0$, then $l=0$, $\Omega=0$ and $r=0$. Equality in (12) gives the required spectrum. Otherwise set $y=l/\delta$. The increasing function
$(3-0.65y)_+^2/6+2(0.15)^2y/0.02$
exceeds 2 at $y=0.35$, so $`l<0.35\delta`$. In particular

```math
 \mathrm{Tr}(F\Omega)>2.87\delta.                                 \tag{13}
```

We next compare $F$ with a projection that commutes with $R$. Let $P$ be the product of the two leading two-dimensional marginal projections. For a local projection $T$ extended by identity on the other side, (4) summed over block columns gives
$\mathrm{Tr}(TW^2)\le\mathrm{Tr}(TW)$.
By (10) and the arithmetic–geometric mean inequality the discarded trace in each marginal is at most $1-2\mu\le0.04$. As $I-P$ is bounded above by the sum of the two discarded local projections,

```math
 0.435^2\,\mathrm{Tr}((I-P)E_4)
 \le\mathrm{Tr}((I-P)W^2)\le0.08 .
```

Put $A=\bigwedge^2P$. It commutes with $R$. For the four eigenvalues $\eta_i$ of $`E_4PE_4`$ on the space $E_4\mathcal H$, we have

```math
 C=\mathrm{Tr}(FA)=\sum_{i<j}\eta_i\eta_j
 \ge6-3\sum_i(1-\eta_i)\ge6-3(0.08)/0.435^2>4.7 .
```

Also

```math
 \mathrm{Tr}(A\Omega)=2\mathrm{Tr}(AU)
 =(\mathrm{Tr}\,PWP)^2-\mathrm{Tr}((PWP)^2)\le\delta .
```

Indeed this squared-trace deficit cannot increase under local compression. For one factor in an adapted basis it is a sum of the nonnegative quantities
$`(\mathrm{Tr}\,W_{ii})(\mathrm{Tr}\,W_{jj})-\|W_{ij}\|_{\mathrm{F}}^2`$
over retained indices. Apply this twice.

In the real Hilbert space of Hermitian matrices, project $F$ and $\Omega$ onto the line through $A$ and its orthogonal complement. Since $`\|F\|_{\mathrm{F}}^2=\|A\|_{\mathrm{F}}^2=6`$, $`\|\Omega\|_{\mathrm{F}}\le\sqrt2\,\delta`$, and $0\le z=\mathrm{Tr}(A\Omega)/\delta\le1$, we get, with $q=C/6$,

```math
 \mathrm{Tr}(F\Omega)/\delta
 \le q z+\sqrt{(1-q^2)(12-z^2)}
 \le q+\sqrt{11(1-q^2)}<2.87 .
```

The middle expression is increasing in $z\le1$ for $q\ge4.7/6$, since its unconstrained maximum occurs at $`\sqrt{12}q>1`$. The last bound decreases in this range of $q$. This contradicts (13).

Finally, a strict detector must have $`s>3/2`$, hence $`\mu<0.48`$. By (11), $`\|u\|^2-s^2/3<0.0064`$. Thus
$`r>s^2/3-0.48s-0.0032\ge0.0268`$.
The three most negative products come from $\mu$ as proved above, so $`r\le\sqrt3\,\delta`$. This implies $`\delta>0.015`$ and completes the proof.

## 5. A spectrum-only test with a dimension bound and explicit errors

This section gives one way of using the exact cutoff even when the necessary and sufficient estimates above differ. It is an exhaustive convergent test, with potentially very large finite stages. It does not give a stopping rule for membership at equality.

Use the reduced dimensions $a=m', b=n'$, $D=ab$, and the normalized deficits $x$ of Theorem 1. For every integer $j\ge 2D$, on each local space take all nonzero vectors with real and imaginary parts of each entry in $`\{-j,\ldots,j\}`$. Make a real polytope of Hermitian matrices $Y$ by requiring trace one, every real and imaginary coordinate in $[-1,1]$, and nonnegative expectation on the products from the two finite lists. Let $B_j(x)$ be the largest $`\sum_{i=1}^k x_i\lambda_i^\downarrow(Y)`$ over **vertices**. These coefficients are algebraic numbers obtained from rational linear systems and real-root isolation. Denote $H=H_{a,b}(x)$, $e_j=16D^2/j$. Then

```math
 \frac{B_j(x)+e_j\sum_i x_i}{1+D e_j}\ \le H\le B_j(x),
 \qquad
 \boxed{\quad\mathrm{AS}\ \Longleftrightarrow\
 B_j(x)+e_j\sum_i x_i\le1+D e_j\quad\text{for all }j\ge2D.\quad}    \tag{14}
```

Thus the number and size of coefficients at each stage can be bounded in terms of $k,j$ alone. In particular for fixed $k$ there is no size dependence on the multiplicity of the upper plateau.

To prove this, normalized witnesses satisfy the box bounds by (4). The function maximized is convex as a maximum of linear functionals over isometries, so testing vertices bounds it above on the full polytope. For either factor, round $j$ times a unit vector and normalize the rounded vector. The Euclidean error is at most $2\sqrt{2D}/j$ by the triangle inequality, and the rounded vector is nonzero. Product errors are at most $4\sqrt{2D}/j$. Each $Y$ in the polytope has operator norm at most $\sqrt2 D$, so the error in a unit product expectation is at most $16D^{3/2}/j\le e_j$. Thus $`(Y+e_j I)/(1+D e_j)`$ is a genuine normalized witness. Evaluating at a maximizing vertex proves the left inequality. Both bounds converge to $H$, since $B_j(x)$ is uniformly bounded. The criterion now follows from $H\le1$, including at equality.

## 6. Comparison and verification scope

* [Knill's Problem 15, pp. 48–49](https://arxiv.org/abs/quant-ph/0504166), the [IQOQI problem page](https://oqp.iqoqi.oeaw.ac.at/separability-from-spectrum/) and [Arunachalam, Johnston and Russo](https://arxiv.org/abs/1405.5853) concern the unrestricted unitary orbit. [Hildebrand](https://doi.org/10.1103/PhysRevA.76.052325) gives the finite APPT test. Formula (5) is an elementary specialization. [Johnston](https://doi.org/10.1103/PhysRevA.88.062330) handles two rows. The [symmetric-subspace criteria](https://doi.org/10.1103/PhysRevA.109.022430) and [symmetric counterexamples](https://doi.org/10.1103/PhysRevA.111.042418) concern symmetry-preserving unitaries. They give no counterexample here.
* The live proposal suggests probing the two-qutrit APPT boundary. [Peng](https://hexagonmath.org/2612.04720) reports a two-level result there, including the three-deficit endpoint, with a [separate exterior-cube proof](https://doi.org/10.5281/zenodo.25440494). [Li and Wang](https://doi.org/10.5281/zenodo.25472047) report a computer-assisted result for all two-qutrit spectra. Those claims are stronger in that dimension. The proofs here do not depend on those certificates or on the claimed solution in that dimension.
* The complementary filters come from [the two-qutrit rank-two subtraction argument](https://isitsolved.com/journal/2612.01697/a-sharp-separability-bound-for-rank-two-subtractions-on-two), also described in Peng's Section 2. [Ye](https://doi.org/10.5281/zenodo.25670884) describes rank-one zero compression and complementary filters with two arbitrary deficits in all dimensions. [Zhang](https://doi.org/10.5281/zenodo.25537331) also gives the two-deficit criterion. Theorem 1 treats arbitrary $k$, obtaining exact stabilization for both cones with a cutoff in the number of lower eigenvalues. [Zhang's witness compression](https://doi.org/10.5281/zenodo.25654692) instead depends on both inertia counts of a witness. Section 5 makes no priority claim for the existence of spectrum-only tests, which include a [finite polynomial approach](https://doi.org/10.5281/zenodo.25183734).
* [Tran, Theorem C](https://arxiv.org/abs/2611.01492) gives a linear sufficient condition. For three equal deficits on $5\otimes5$ it asks $4\le2+4(1-t)$, or $t\le1/2$. The [Gurvits–Barnum ball](https://arxiv.org/abs/quant-ph/0204159) already gives $t\le1/\sqrt3$ without rescaling. At $t=133/200$ in $5\otimes5$, even the optimally rescaled squared distance from identity is

```math
 25-\frac{(25-3t)^2}{25-6t+3t^2}>1.01,
```

so the uniform $1.01$ purity guarantee of [Zhang](https://doi.org/10.5281/zenodo.25537331) also misses this example. Theorem 3 covers the example for every local dimension pair. The [December 26 collection](https://doi.org/10.5281/zenodo.25655346), in particular the note on positive eigenvalue sums, gives an exclusion for a marginal norm at most $1/21$ and lists three lower entries among the remaining cases. Equation (10) strengthens that exclusion to a joint lower bound on both leading marginal pairs. Results on three **upper** deviations concern the opposite end of the spectrum.
* The contributions claimed here are the $k$-dependent reduction, the reverse-order product estimate and its quantitative consequences. This comparison records the accessible literature and recent preprint claims, without certifying third-party proofs or asserting exhaustive priority.

Run `python3 -ISB verify_all.py` to reproduce the supplied transcript. The accompanying standalone Python verifier uses exact integers and rational arithmetic. It checks the finite comparisons, the subtractions and filter identities on a nontrivial complex example, the exterior-square argument on a rational witness, and the sharp APPT obstruction. It deliberately rejects false bounds. The universal arguments, including dimension reduction, integration identities and spectral rearrangement, are analytic proofs above. The verifier checks arithmetic and selected identities. The proofs require no sampling and have not been formalized in a proof assistant.
