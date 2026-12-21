# A narrower middle interval for coherent encoding of good quantum LDPC codes

**PC-90445 · Partial result**

Write $`L_1(x)=\log_2 x`$ and $`L_{j+1}(x)=\log_2 L_j(x)`$, used only for sufficiently large $x$. In products below, $L_j$ means $L_j(n)$.

**Theorem.** For any fixed $`0<R<1`$ and fixed integer $\ell\ge 1$, there is a family of binary CSS LDPC codes along lengths $n\to\infty$, rate at least $R$ and distance $\Omega(n)$ with exact unitary Clifford encoders on the $n$ block qubits of depth $\Theta(\log n)$ and size

```math
 O_{R,\ell}\left(
 n\sqrt{L_1}\ \left(\prod_{j=2}^{\ell} L_j\right)
 L_{\ell+1}^{3/2} L_{\ell+2}
 \right).                                                     \tag{1}
```

For example, height two gives $`O(n\sqrt{L_1}\,L_2 L_3^{3/2}L_4)`$. The theorem concerns circuit existence. Classical preprocessing, including the choice of fixed constants and matrices, is unrestricted.

### Comparison and scope

[Zhu, Lin, Zheng and Wang, v1](https://arxiv.org/abs/2612.26879v1) (ZLZW below) give the group tower, code, line reduction and low/middle/high inversion strategy used here. Their Appendix D, equation (46), gives the explicit size bound
$`O_{R,\ell}(n\sqrt{L_1}\,(\prod_{j=2}^{\ell} L_j^{3/2}) L_{\ell+1}^2 L_{\ell+2})`$.
At equal height the ratio of the two **bound functions**, new over old, is
$`1/\sqrt{L_2\cdots L_{\ell+1}}`$. Already at height two the power of $L_2$ drops from $3/2$ to $1$, below that of every fixed height in (46). This is a comparison of upper bounds, with no claim of a lower bound on their circuits. Both estimates read $n(\log n)^{1/2+o(1)}$ at the precision of the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3533) and ZLZW Theorem 4.1. **Whether $O(n)$ is possible remains open here.** The linear-size circuits in [Wills, Lin, Zhang and Hsieh, v2](https://arxiv.org/abs/2603.04543v2) do not supply the sparse checks required in this question.

The change is in the polynomial evaluation step of ZLZW Lemmas 4.6–4.7. For an elementary abelian kernel of dimension $m$ I use a middle interval of width $\Theta(\sqrt{m\log m})$ in place of $\Theta(\sqrt m\log m)$. Three details matter together.

* Count branches losing too much degree gap by **table volume**. A worst-case estimate on the number of variables removed is too expensive here.
* Use subquadratic binary circuits for the fixed field multipliers inside the additive FFT. The cost of a full combine per bit will be $O((\log m)^{\log_3 5})$.
* Batch the independent trees before keeping intermediate levels at intervals of the square root of the maximum recursion length. This leaves enough depth for the smaller gap and still uses linear workspace.

Sections 1–3 prove the circuit bound, including a limitation of the degree cutoff. Sections 4–6 give the code and the application so that the reduction and the hypotheses on the groups can be checked here. The two substantive external existence theorems used for the code are stated with their sources in Section 4. Ordinary finite-field facts, binary linear algebra and elementary probability are used throughout.

## 1. Polynomial evaluation closer to the middle

A clean adder for $T$ acts by $(x,y,0)\mapsto(x,y+Tx,0)$ over $\mathbb F_2$. All the constructions are CNOT circuits. A layer is a matching, including at control wires. A fanout to $b$ clean destinations costs $O(b)$ gates and $O(\log(b+1))$ depth by doubling. An XOR tree gives the same estimates for a parity. Parallel copies and parity trees thus implement any polynomial-dimensional binary matrix on fresh wires in logarithmic depth and polynomial space and size. Reversing the computation after adding the result clears the temporary wires.

We can transpose an extracted map at constant overhead. If $T=P F J$ for a reversible circuit $F$ with input injection $J$ and output selection $P$, load $P^T y$ in a fresh zero bank, apply $F^T$ by reversing the gates and exchanging controls and targets, add the $J$ coordinates to the destination, and undo the bank operations. This works even when the transposed circuit taken alone would leave garbage.

**Evaluation lemma.** Let $q=2^m$, $L=\lceil\log_2(m+2)\rceil$, $`\alpha=\log_3 5<3/2`$. For a multilinear polynomial on $m$ bits of degree at most $\nu$, write $D=m/2-\nu$. If $0\le\nu\le m$ and $D\ge 128\sqrt{m L}$, evaluation of its coefficient vector on all $q$ points and the transpose have clean adders with

```math
 O(q(m/D)L^\alpha)\text{ gates},\qquad O(m)\text{ depth},\qquad O(q)\text{ workspace}.        \tag{2}
```

The workspace constant is absolute. We prove the estimates for sufficiently large $m$.

### 1.1. The splitting rule

Set

```math
 \delta=D/(16m),\quad w=10L,\quad w_0=3L,\quad
 J_*=\lceil 4L/\delta\rceil,\qquad b=\lceil\sqrt{J_*}\rceil.
```

First substitute all assignments to $w_0$ variables. Each resulting root has cap $\nu$, dimension $m-w_0$ and volume $2^{m-w_0}$, where volume counts truth table bits. Coefficients for these substitutions can be formed independently for each suffix monomial. The root volumes sum to $q$.

A task of dimension $d$ and cap $k$ splits off $w$ variables, leaving $u=d-w$. Group the peeled monomials by their weight $i$. This gives $v=\binom wi$ polynomial rows on $u$ variables, each with cap $r'=k-i$. If $`r'<0`$, the group is zero. Use direct evaluation on the $v$ rows if $`v<m^3`$ or $`u/2-r'<D/2`$. Stop all paths at level $`J_*`$ with direct evaluation. On every path $d,u\ge m/2$ when used, since $`w_0+(w+1)J_*=O(\sqrt m\,L^{3/2})=o(m)`$.

For all other groups assign the $v$ rows cyclically to the $u$ variables. Put

```math
 s=\lceil\log_2 u\rceil,\quad Q=2^s,\quad b_0=\lceil v/(us)\rceil,\quad t=r'sb_0 .
```

Take distinct points of $\mathbb F_Q$ for the variables and pad each variable's rows to $b_0$ field symbols of $s$ bits. The binary map $C$ from $t$ bits to $v$ bits evaluates $b_0$ polynomials of degree $`<r'`$ at those points and discards the padding. A degree-ordered basis is specified in Section 1.3. Use the zero map for $r'=0$.

For each suffix support $S$ with $|S|\le r'$, write $f_S$ for the $v$ coefficient bits. Choose $c_S$ linearly so that $Cc_S$ agrees with $f_S$ on the rows assigned to variables in $S$. Such a right inverse on the requested bits exists by interpolation at at most $r'$ points, with any missing bits set to zero. Then $`e_S=f_S+Cc_S`$ vanishes on those rows. Thus the residual polynomial of a row assigned to $j$ omits variable $j$ entirely. For the whole row vector we have

```math
 f(y)=C c(y)+e(y).
```

Coefficients beyond the cap are set to zero and need no computation. The children are $t$ tables on $u$ variables and $v$ tables on $u-1$ variables, all with cap $r'$. Recombine by the displayed formula, duplicating residuals on their omitted variable. Evaluate the peeled variables by the usual $w$-stage subset sum transform (at each bit, add the entry with bit zero to the corresponding one with bit one). This recovers the parent truth table.

Since $r'/u\le 1/2-D/(2u)$ and $r's/v\le L/m^2$,

```math
 \frac{t2^u+v2^{u-1}}{v2^u}
 \le \frac{r'}u+\frac{r's}v+\frac12\le 1-2\delta.            \tag{3}
```

The fraction of a parent allocated to group $i$ before compression is exactly $\binom wi/2^w$. Thus the total continuing volume at level $j$ is at most $q(1-2\delta)^j$, and the sum over split levels is at most $q/(2\delta)$.

### 1.2. Why early direct evaluations are small

For any prescribed sequence $`i_1,\ldots,i_j`$ of peeled weights, the volume reaching that history, counting the last group **before** its possible compression, is at most

```math
 q\prod_{a=1}^j 2^{-w}\binom w{i_a}.
```

This follows by (3) and summing over all choices of shared and residual children with the same history. For a last group at step $j$, the gap before deciding whether to stop is

```math
 D-w_0/2+\sum_{a=1}^j(i_a-w/2)-r_{\rm omit}/2,\qquad 0\le r_{\rm omit}\le j-1,
```

because each earlier residual child lost one additional variable. Now $`w_0+J_*\le D/2`$ for large $m$ by $D^2\ge128^2 mL$. Thus a gap below $D/2$ implies a downward deviation of at least $D/4$ in a fair binomial of $jw$ trials under the dominating volume weights. For a fair binomial of $p$ trials the lower tail at deviation $x$ is at most $\exp(-2x^2/p)$, by applying the exponential moment bound $\cosh(a/2)^p\le\exp(pa^2/8)$ and optimizing $a$. The same holds for the upper tail.

The fraction sent to direct evaluation by all stopping rules is therefore at most

```math
 J_* \frac{(w+1)m^3}{2^w}
 +J_*\exp\left(-\frac{D^2}{8J_* w}\right)
 +\exp(-2\delta J_*)=O(m^{-5}).                            \tag{4}
```

Indeed $`J_*=O(\sqrt{mL})`$, so the exponent in the second term has magnitude $\Omega(\sqrt{m/L})$. All direct tables together use $O(q)$ gates and bits and depth $O(m)$ by zero padding and doing the subset transforms in parallel.

There is a separate issue about the *inputs* to the recursion. Every task actually split has gap at least $D/2-1/2\ge D/3$ by the previous successful split or the initial substitution. Its coefficient list occupies at most an $\exp(-2D^2/(9m))$ fraction of its volume. For clarity, each group and suffix map has at most $O(2^w)$ inputs and outputs (use (3) for continuing groups). Each present parent coefficient belongs to just one such map. Direct groups simply retain their row coefficients. There is no allocation for absent coefficients. Initial substitutions have at most $2^{w_0}$ inputs and outputs per suffix. Even charging $O(m^{22})$ gates and temporary bits per present input for dense binary maps and keeping all coefficient outputs, the total is

```math
 O\left(q(1+\delta^{-1})m^{22}\exp(-2D^2/(9m))\right)=o(q).
```

The fanout and parity construction takes $O(L)$ depth per level, or $`O((1+J_*)L)=o(m)`$ altogether. These computations are performed top down before table recombination and undone at the end.

### 1.3. Binary cost of interpolation on full tables

The coefficient interpolations above can be dense. In the reverse direction we need fast applications of $C$ at every suffix **point**. Here are the details of the improvement in bit cost.

Multiplication by a fixed element in a polynomial basis of $\mathbb F_{2^s}$ admits a binary linear circuit with $O(s^\alpha)$ gates and scratch bits, of depth at most $O(s^\alpha)$. First multiply polynomials by a fixed polynomial. Pad to a power of three and split each into three consecutive blocks, viewed as coefficients of a quadratic in a block indeterminate. Work over $\mathbb F_4$. Evaluate both quadratics at the four field elements and at infinity (leading coefficient). The five products determine the quartic, since a quartic with zero leading coefficient and four distinct roots is zero. Evaluation, interpolation and assembling the shifted blocks use only $O(s)$ binary linear operations per node. One operand is fixed throughout, so the five recursive multiplications are linear and $T(s)\le5T(s/3)+O(s)$ on powers of three. Binary inputs give binary polynomial output. To reduce a product $P$ of degree $`<2s`$ by a fixed monic degree- $s$ modulus $M$, the reversed quotient of length $s$ is

```math
 [x^{2s-1}P(x^{-1})]\,[x^s M(x^{-1})]^{-1}\pmod{x^s}.
```

This follows by reversing $P=M Q'+R'$ with $`\deg R'<s`$. The reciprocal is a precomputed constant. Recover the remainder by adding $M Q'$ to $P$. This costs two more fixed polynomial products. Store intermediate XOR results on zero wires, add the product to the target and reverse. Even serial execution within a multiplier meets the stated depth.

Use the [Lin–Chung–Han basis](https://arxiv.org/abs/1404.3458). For a binary basis $`\beta_0,\ldots,\beta_{s-1}`$ write $`V_j=\langle\beta_0,\dots,\beta_{j-1}\rangle`$, $`p_j(X)=\prod_{a\in V_j}(X-a)`$ and $`B_j=p_j/p_j(\beta_j)`$. The $p_j$ are additive by induction from $p_0=X$ and $`p_{j+1}=p_j^2+p_j(\beta_j)p_j`$. The products of $B_j$ indexed by the set bits of $k$ have degree $k$ and hence form the required degree-ordered basis. On the two child cosets of $a+V_{j+1}$ the values of $B_j$ are $c=B_j(a)$ and $c+1$. For paired coefficients $(A,B)$ of the two halves, do

```math
 A\gets A+cB,\qquad B\gets B+A
```

using the updated $A$. This evaluates the split into the two child coefficient lists. There are $s$ stages of disjoint pairs. At any suffix point the padded arrays contain $Qsb_0=O(v)$ bits. Copy shared coefficients into them, run the transform, add the selected bits, and reverse. There are $O(v/s)$ multipliers per stage. Thus a parent of volume $V$ can be built from retained children with

```math
 O(V L^\alpha)\text{ gates},\qquad O(L^3)\text{ depth},\qquad
 O(V L^{\alpha-1}+V)\text{ temporary bits}.
```

These bounds include the residual copies and the $w$ peeled stages. All parents of a level are disjoint.

### 1.4. Workspace and circuit depth

Keep all direct leaves. Group initial roots into batches of total volume at most $q/b$. There are $O(b)$ batches since the roots have equal volume $q2^{-w_0}\le q/(2b)$. Each batch has volume at most $q/b$ at every level by (3). Reserve its table levels $0,b,2b,\ldots$ up to $`J_*`$, costing $`O((1+J_*/b)q/b)=O(q)`$ bits. Starting at the bottom, compute each interval of at most $b$ levels from the deeper reserved level and any direct leaves. Keep its internal results, copy its top into the reserved bank and undo the interval. Internal results cost at most $b(q/b)$ bits, and one active level's extra temporary bits cost $O((q/b)(1+L^{\alpha-1}))=O(q)$.

Add the roots to the target and reverse the reserved-level schedule before reusing the space for the next batch. Each combine is executed at most four times. Total batch depth is $`O(b J_* L^3)=O(m^{3/4}L^{15/4})=o(m)`$. With the global direct and coefficient steps, depth is $O(m)$. Summing gates by (3) gives (2), and the transpose follows from the clean-bank construction. This proves the evaluation lemma.


## 2. Exact inverse adders

Let $H$ be a finite 2-group of order $h=\Theta(m)$, $A=\mathbb F_2^m$ an $H$-module and $G=A\rtimes H$ of order $g=h2^m$. Take a fixed-size $r\times r$ matrix $U$ over $\mathbb F_2[G]$ involving a bounded number of group elements, with augmentation $I_r$ (replace each group element by 1). It acts by left multiplication. One application into a target costs $O(g)$ CNOTs at constant depth, by serializing the bounded number of translation matchings. Write $\bar U$ for its projection onto $H$.

For any finite 2-group the augmentation ideal is nilpotent. Indeed, a nontrivial such group has a central involution $c$ by the class equation. The quotient by $\langle c\rangle$ kills precisely the ideal $(1+c)$ on group algebras, as seen on pairs $`\{x,cx\}`$. This ideal squares to zero. Induction then gives nilpotence, with index at most the group order. The matrix $U-I_r$ has entries in the augmentation ideal, so a finite geometric series in it inverts $U$. The same holds for $\bar U$.

In the basis of group elements $(0,t)(a,1)$ the space is a free right module of rank $rh$ over $B=\mathbb F_2[A]$. All left products are $B$-linear, and reduction by the augmentation ideal $I$ of $B$ gives the quotient action. For a basis of $A$ set $`y_i=1+[e_i]`$. Then

```math
 B=\mathbb F_2[y_1,\ldots,y_m]/(y_1^2,\ldots,y_m^2),\qquad
 I^j=\langle y_S:|S|\ge j\rangle,\quad y_S=\prod_{i\in S}y_i .
```

Indeed the group basis is $`[T]=\prod_{i\in T}(1+y_i)`$, a triangular change with diagonal 1. Ideals on vectors are interpreted componentwise.

Let $z$ be the least power of two at least $512\sqrt{m L}$, and set $a=\lceil(m-z)/2\rceil$, $a'=a+z$. For large $m$, $`0<a<a'<m`$. Given $x$, carry out the following steps.

1. Read the coefficients of $x$ through degree $a-1$, apply the inverse modulo $I^a$, and lift by setting higher monomial coefficients to zero. Denote the answer in group coordinates by $u_0$. Then $w=x+Uu_0\in I^a$.
2. Let $P$ have $UP=1\bmod I$. Use $v=P(UP)^{z-1}w$. Since $z$ is dyadic, $e=w+Uv=(1+UP)^z w\in I^{a'}$.
3. Apply $U^{-1}$ on $I^{a'}$ to $e$ to get $u_1$. Then $`U(u_0+v+u_1)=x`$.

All the maps in the tail steps admit clean adders as explained next. In particular, both directions of the boundary conversions must be included.

**Basis changes.** Low readout is $`x\mapsto(\sum_{T\supseteq S}x_T)_{|S|<a}`$, the transpose of degree $a-1$ evaluation. To lift a low result, $`y_S=\sum_{T\subseteq S}[T]`$, so only addresses $`|T|<a`$ occur. A superset sum on this truncated list suffices. In the high step the input $e\in I^{a'}$ is promised. Read its monomial coefficients for $|S|\ge a'$ by superset sums from the equally small list $|T|\ge a'$. Conversely a high result must expand onto **all** group addresses. Complement indices in $`\sum_{S\supseteq T} u_S`$ and use degree $m-a'$ evaluation. All truncated sums use at most $m$ matching stages (at each bit add from supersets differing by that bit, whenever both indices are present). The two full transforms have gaps at least $z/2$ and thus (2) applies. Their combined gate count divided by $rg$ is

```math
 O\big((m/z)L^\alpha\big)=O\big(\sqrt m\,L^{\alpha-1/2}\big).                 \tag{5}
```

**Truncated multiplication.** Precompute the coefficient matrices $M_S$ of $U^{-1}$ over $B$. On a lower ideal of subsets, multiplication sends a list $v$ to $`\big(\sum_{T\subseteq S}M_{S\setminus T}v_T\big)_S`$. Here is the ranked convolution argument of [Björklund, Husfeldt, Kaski and Koivisto](https://arxiv.org/abs/cs/0611101) in this setting. At $W$ sum the $v_T$ with $T\subseteq W$ separately for each $|T|$, and do likewise for the fixed $M_T$. Regard these as coefficients of polynomials in a dummy variable and multiply matrix by vector through degree $m$. Take subset sums again and extract degree $|S|$ at $S$. In characteristic two a pair $T,T'$ contributes $2^{|S\setminus(T\cup T')|}$ times if both are subsets of $S$. Only pairs covering $S$ survive, and the rank constraint enforces disjointness. All intermediate indices lie in the same lower ideal. For the high interval, complementation gives the transpose of the low-ideal map with $M_S^T$ in place of $M_S$ on sets of size $\le m-a'$.

At each retained index the two subset transforms take $O(m)$ depth and $O(m^2 rh)$ gates, the pointwise fixed binary map takes $O(\log(mrh))$ depth and $O((m+1)^2(rh)^2)$ gates and bits by parallel XOR trees. Storing and reversing gives the same asymptotics. The two lists together have length at most $2q\exp(-z^2/(2m))$ by the binomial bound. This absorbs all these polynomial costs, including the truncated changes, into $o(rg)$ gates and work bits. The depth is $O(m)$. No full dense multiplication on $q$ coefficients is being charged to the tails.

**Middle step.** For $T$ with a clean adder, a round $`D_T:(a_0,b_0)\mapsto(b_0,a_0+Tb_0)`$ can use the two registers in alternating order. For any dyadic $j$ the second component of $D_T^j(w,0)$ is $T^{j-1}w$. Indeed $`D_T^2=1+\mathrm{diag}(T,T)D_T`$ and the two matrices commute, giving $`D_T^{2j}=1+\mathrm{diag}(T^j,T^j)D_T^j`$ by squaring. Induct starting at $j=1$. This avoids keeping all previous rounds.

* At the first extension suppose $\bar U^p=1$ with $p$ dyadic. Take $P=U^{p-1}$, so $v=U^{pz-1}w$ is obtained by $pz$ rounds for $T=U$.
* At subsequent extensions lift the binary inverse of $\bar U$ to the scalar matrix $P$ over $B$. It acts in parallel on $q$ disjoint $H$ registers in the right-module coordinates. Take $T=UP$ and $j=z$, then apply $P$ once more. A round computes $P$ into scratch, adds its $U$ image and undoes the scratch. If the quotient adder costs $O(h f(h))$ gates and depth $O(\log h)$ this costs $O(gz(1+f(h)))$ gates and $O(z\log h)$ depth in total.

Compute the three terms, add to the output, and undo the computation. Equation (5) will be absorbed by the round bounds in Section 6. The depth is $O(m)$ provided $pz=O(m)$ at the first extension. For fixed height $i$ the work fits in $c_i rg$ bits for large enough $m$, with $c_i$ independent of the fixed local parameters. Indeed the transforms in (2) cost a constant number of banks per component, polynomial tail storage is $o(rg)$ for each fixed $r$, and all remaining full registers are a fixed number of $rg$-bit banks. Quotient calls reuse their workspace and add at most $q c_{i-1}rh$ bits. Thus $`c_i=c_{i-1}+C`$ suffices with $c_0=0$ and an absolute $C$.

## 3. A limitation of this width argument

Suppose a degree interval leaves at most $O(2^m/m^c)$ subsets outside it for a fixed $`c>0`$. Then its width is $\Omega_c(\sqrt{m\log m})$. To see this, let $j=\lfloor m/2\rfloor$. A fair binomial has variance $m/4$, so at least $3/4$ of the mass is within $\sqrt m$ of its mean. Unimodality gives central probability $\Omega(m^{-1/2})$. For $0\le t\le m/8$,

```math
 \frac{\binom m{j-t}}{\binom mj}
 =\prod_{s=0}^{t-1}\frac{j-s}{m-j+s+1}
 \ \ge\ \exp(-C_0(t+1)^2/m)
```

for an absolute $C_0$, by taking logs and using $\log(1+x)\le x$ in natural units on the reciprocal factors. By symmetry this also controls the other side. An interval of width $z$ (number of degrees) misses at least one of the two reflected blocks at offsets $z+1$ through $z+\lfloor\sqrt m\rfloor$ from the middle. If $`z+\sqrt m>m/8`$ the conclusion already holds asymptotically. Otherwise those missed terms have total probability $\Omega(\exp(-C_0(z+\sqrt m+1)^2/m))$, which proves the assertion.

Thus the order of the new width is sharp for bounding the two tail volumes by an inverse polynomial fraction and treating the intervening degrees in one interval. This does **not** bound general inverse circuits, the cost of handling a degree, or the size of all encoders. It explains why just tuning the cutoff in this proof does not get to linear size.


## 4. The groups and the local codes

We recall the ingredients of ZLZW Section 3 and give the needed bounds. We use two existing theorems.

* [Ershov and Jaikin-Zapirain](https://arxiv.org/abs/0809.4095) prove that $\mathrm{EL}_d(R')$ has property (T) for $d\ge 3$ and a finitely generated associative unital ring $R'$. We use the uniform displacement formulation for representations without invariant vectors.
* [Kalachev and Panteleev, Theorem 1](https://arxiv.org/abs/2206.09973) imply that for independent uniform binary subspaces of length $\Delta$ with dimensions and codimensions at least $\epsilon\Delta$, there is a constant $`\rho>0`$ depending only on $\epsilon$ for which the following holds with probability tending to one. For the pair $(C,D')$, any sum of $C$-columns and $D'$-rows in a $\Delta\times\Delta$ grid has a decomposition of that form with $\rho\Delta$ times the number of nonzero lines at most the weight of the sum. We call this product expansion. Applying the result also to the pair of dual spaces and taking a union bound gives both conclusions simultaneously.

### 4.1. Seed and a dyadic period

Take $R'=\mathbb F_2\langle X,Y\rangle$, $\mathfrak m=(X,Y)$, and the subgroup $\Gamma$ of $\mathrm{EL}_3(R')$ reducing to the identity modulo $\mathfrak m$. Let $G_0$ be its image modulo $\mathfrak m^s$ for $s\to\infty$. The group generated by elementary matrices is finitely generated here, since elementary additions and commutators give ring addition and multiplication from $1,X,Y$. The finite-index kernel $\Gamma$ has a fixed finite symmetric generating list (use Schreier generators). It has uniform displacement on mean-zero functions on all $G_0$. Indeed, if it had almost invariant unit vectors along a sequence of these representations, induce each representation to the full group using the finitely many cosets. The vector with the same component on every coset, normalized, is almost invariant for every fixed finite list in the full group since only finitely many subgroup correction elements occur. An invariant vector in the induced representation would have a $\Gamma$-invariant identity component and its translates everywhere, hence must vanish. This contradicts property (T). For a symmetric list the Dirichlet form of its normalized walk is half the average squared displacement, giving a uniform gap below eigenvalue 1. Adding laziness and taking a fixed power reduces the norm on mean-zero functions to any desired positive constant.

All images are 2-groups, being subgroups of $1+\mathrm{Mat}_3(\mathfrak m/\mathfrak m^s)$ of power-of-two order. The elementary matrices with a single off-diagonal entry in this ideal give $`\log_2|G_0|\ge 2^s-2`$. We include a filtration proof of the period used by ZLZW. Write $K_i$ for elements congruent to the identity modulo $\mathfrak m^i$, $1\le i\le s$, and $K_i=1$ thereafter. Then $`K_1=G_0`$, $`[K_i,K_j]\subseteq K_{i+j}`$, $`K_i^2\subseteq K_{2i}`$ (squares), by matrix multiplication. Each successive quotient is elementary abelian. Choose ordered lifts $g_a$ of bases, in order of increasing level, with weights $d_a=i$ at level $i$. Every group element has a unique ordered binary product expression by successive reduction. For elements of $K_i$ only weights at least $i$ occur.

Let $`x_a=1+g_a`$ in the group algebra. The augmentation ideal is spanned by nonempty ordered square-free products of these symbols by expanding the group expressions. Any word in the $x_a$ can be expressed as a sum of ordered square-free products of at least its total weight. For adjacent repeated letters, replace $x_a^2$ by $1+g_a^2$ and expand using weights at least $2d_a$. For an inversion use

```math
 x_b x_a=x_a x_b+g_a g_b(1+c),\qquad c=(g_a g_b)^{-1}g_b g_a\in K_{d_a+d_b}.
```

After expanding $`g_a g_b=(1+x_a)(1+x_b)`$, every correction of equal weight uses just one letter in place of the pair. Higher-weight terms are handled by descending induction on weight, then ascending induction on length and inversion count at equal weight. The induction starts because weight above $(s-1)|G_0|$ forces length greater than $|G_0|$ and hence zero by augmentation nilpotence from Section 2. Thus the augmentation ideal has power $`1+\sum_a d_a`$ equal to zero. Since $`\sum_a d_a\le (s-1)\log_2|G_0|`$, every normalized matrix on the seed has $p$-th power 1 for the dyadic rounding up of $`1+(s-1)\log_2|G_0|`$. In particular

```math
 p=O(\log |G_0|\log\log |G_0|).
```

### 4.2. Extension step

Given the previous groups $H$ of order $h$ with a symmetric fixed-length list and a uniform gap, choose a fixed small $`\delta_0>0`$ with binary entropy $`H_2(\delta_0)<1/2`$. Use a lazy power of the list with norm on mean-zero functions at most $\delta_0/2$, of length $\Delta_0$ sufficiently large by repetition. Call its steps $s_a$. There is a binary linear code $C_0$ on these labels of rate $`r_c>1/2`$ and relative distance $\ge\delta_0$. Indeed take the kernel of $\lceil \xi\Delta_0\rceil$ independent uniform random checks for $`H_2(\delta_0)<\xi<1/2`$. At most $`2^{\Delta_0 H_2(\delta_0)}`$ words have weight less than $`\delta_0\Delta_0`$ by the binomial theorem with probabilities $`\delta_0,1-\delta_0`$. The expected number of nonzero such words in the kernel is below 1.

Form the bipartite graph with edges $(x,a)$ from $x$ to $xs_a$ in two copies of $H$, using slot $a$ at both ends. Require edge assignments to be in $C_0$ at each vertex, obtaining a binary space $C$ of dimension $`m\ge(2r_c-1)\Delta_0 h`$, hence $m=\Theta(h)$. For support fraction $`p'>0`$ at most $p'h/\delta_0$ vertices on either side are touched. Mixing gives

```math
 p'\le (p'/\delta_0)^2+(\delta_0/2)(p'/\delta_0),
```

so the relative distance is at least $`\delta_C=\delta_0^2/2`$. Here and below, mixing for a normalized walk $M$ of mean-zero norm $\lambda$ follows by subtracting the mean and applying Cauchy–Schwarz to obtain
$`|\langle u,Mv\rangle-(\sum u)(\sum v)/h|\le\lambda\|u\|_2\|v\|_2`$.

Left translation preserves $C$. On its linear dual $`A=C^*`$ the action sends coordinate evaluations $\phi_{x,a}$ to $\phi_{tx,a}$ under $t$. Form $G=A\rtimes H$ with multiplication $(a,t)(b,u)=(a+tb,tu)$ and use the list $`(0,s_a),(\phi_{1,a},1)`$ for all labels. Conjugation gives all evaluations, which span the dual. To prove the uniform gap, take a mean-zero unit vector in the regular representation and let $\eta$ be its maximum displacement under this list. Its orthogonal projection onto $H$-fixed vectors differs from it by at most $C_1\eta$ by the quotient gap (on each $H$-orbit), with $C_1$ fixed. The projection is moved by each conjugate evaluation by at most $(1+2C_1)\eta$. Simultaneously diagonalize the commuting involutions of $A$ on the representation space. The nontrivial characters are $\phi\mapsto (-1)^{\phi(c)}$ for $0\ne c\in C$ and are negative on at least a $\delta_C$ fraction of evaluations. The projection has zero $A$-invariant component since averaging over normal $A$ preserves $H$-invariance and the mean is zero. Averaging squared displacements now bounds its norm by $`(1+2C_1)\eta/(2\sqrt{\delta_C})`$. Hence $\eta$ is bounded below by a positive constant. As the list has bounded length this is a uniform spectral gap. Iterate a fixed $\ell$ times, writing $G_i$, $`g_i=|G_i|=2^{m_i}g_{i-1}`$, $`m_i=\Theta(g_{i-1})`$.

### 4.3. Local choices

On $G=G_\ell$ of order $g$ take a fixed lazy power, append the list of inverses, and repeat to sufficiently large even length $\Delta$. The pairing of labels is a fixed-point-free involution $\sigma$, with $`s_{\bar a}=s_a^{-1}`$, even for repeated elements. Left and right walks have the same norm on mean-zero functions by inversion. We can arrange this norm $\lambda$ to satisfy $(\rho+4)\lambda\le\rho^2/2$ as follows.

Put $\theta=(1-\sqrt{\max(R,1/4)})/2$, $r=\lfloor\theta\Delta\rfloor$. For independent uniform binary $r\times\Delta$ matrices $F,J$ require

```math
 \mathrm{rank}\binom F{F\sigma}=\mathrm{rank}\binom J{J\sigma}=2r .
```

For the first stack, dependence with equal nonzero coefficient rows on the two halves costs probability $2^{-\Delta/2}$ per choice, one constraint per pair. Unequal coefficient rows give two independent constraints per pair at cost $2^{-\Delta}$. The union bound $2^{r-\Delta/2}+2^{2r-\Delta}$ tends to zero since $r\le\Delta/4$. The same applies to $J$. Conditional on individual full ranks, $C_L=\mathrm{row} F$ and $C_R=\ker J$ are independent uniform spaces. The second theorem at the start of Section 4 gives product expansion for both $`(C_L,C_R)`$ and $`(C_L^\perp,C_R^\perp)`$ with a common fixed $`\rho>0`$ depending only on $R$. Thus $\rho$ can be chosen before powering the walk, then the ranks and expansion met by a single fixed choice for a sufficiently large repeated length. We also take $\Delta$ large enough for the workspace requirement of Section 6.

## 5. The CSS code and its distance

Use the four-grid version of [quantum Tanner codes](https://arxiv.org/abs/2202.13641) as in ZLZW. Qubits are triples $(a,b,x)$, $a,b\in[\Delta]$, $x\in G$, so $n=\Delta^2 g$. A face has four corners indexed by $`(i,j)\in\{0,1\}^2`$. Its address there is $`s_a^i x s_b^j`$ and its local row and column indices are $a,b$, barred respectively when $i=1,j=1$ (each bar depends only on its own bit). Each vertex, consisting of the class and the address, sees a full grid. The two directions of edges change $i$ or $j$ and carry a fixed step label, with inverse label at the other end. Parallel copies of edges are distinguished by labels. A fixed edge is shared by $\Delta$ faces. A line along varying $a$ is a column at both its endpoints, which differ in $j$, and varying $b$ gives a row with endpoints differing in $i$.

Use tensor basis checks for $`C_L\otimes C_R`$ of type $X$ at $00,11$, and for $`C_L^\perp\otimes C_R^\perp`$ of type $Z$ at $01,10$. The tensor factors refer to column words and row words, respectively. Checks of opposite types intersect along whole common lines on which the words are orthogonal, including all labelled repetitions. Thus $`H_X H_Z^T=0`$. Row weights are at most $\Delta^2$ and column weights at most $4r(\Delta-r)$ since each corner has $r(\Delta-r)$ checks. Counting gives $k/n\ge(1-2r/\Delta)^2\ge R$.

For completeness we give the mixing proof of distance following ZLZW Proposition 3.4. Let $e$ be an $X$ support commuting with all $Z$ checks, outside the $X$-check space. On each $Z$ grid it is a sum of $C_L$-columns and $C_R$-rows by taking orthogonal complements. Put these words on their respective edges, choosing decompositions by product expansion. Each edge has exactly one $Z$ endpoint. There are at most $2\mathrm{wt}(e)/(\rho\Delta)$ nonzero edges. The four edge bits of every face sum to zero because both $Z$ corners give the same bit.

At any vertex one may change the line decomposition while preserving its corner sum. The difference adds the same tensor word to both sets of lines, since the intersection of the two line spaces is the tensor product (extend bases in both factors). This preserves face parity, and at a $Z$ vertex leaves the represented support unchanged. At an $X$ vertex it adds an $X$ stabilizer to that support. Minimize the number $M_e$ of active (nonzero) edges under such changes. It is positive since the logical class is nonzero. If $t_v$ is the number of active edges at $v$, the corner sum there has weight at least $\rho\Delta t_v$ by minimality and product expansion. Each nonzero line has weight at least $\rho\Delta$ by applying product expansion to a single line.

For each active edge $f$ let $p_f$ count faces on it with the parallel opposite edge active. Let $o_v$ count incidences at faces of $v$ of active sides not touching $v$. A nonzero bit on $f$ needs another nonzero bit on that face, and a nonzero corner sum requires a nonzero opposite side. A perpendicular edge at an endpoint of $f$ meets it in a single labelled face. Hence

```math
 \rho\Delta\le p_f+\sum_{v\in f} t_v,\qquad
 \rho\Delta t_v\le o_v.
```

Multiply the first by $\rho\Delta$ and sum over $f$. Using the second on the resulting squares gives

```math
 \rho^2\Delta^2 M_e\le \rho\Delta\sum_f p_f+\sum_v t_v o_v.            \tag{6}
```

For a fixed parallel label the two occurrence sets on the two sides have some sizes $a',b'\le M_e$. Their paired incidences are counted by the walk in the other direction because left and right multiplication commute. Mixing bounds these by $\Delta(a'b'/g+\lambda\sqrt{a'b'})\le\Delta(M_e/g+\lambda)(a'+b')/2$. Count twice and sum over labels and both directions to get $`\sum_f p_f\le \Delta(M_e/g+\lambda)M_e`$.

For the other term let $`c_v,r_v`$ count active column and row lines through $v$. As vectors by vertex class, $`o_{ij}=\Delta(M_L c_{1-i,j}+M_R r_{i,1-j})`$ because we cross one step and count the lines perpendicular to that step. The two neighbor lists in each class count disjoint sets of edges with combined mass at most $M_e$. Thus the mean contribution to $`\sum_v t_v o_v`$ is at most $2\Delta M_e^2/g$, since $`\sum t_v=2M_e`$. The remaining contribution is at most

```math
 \lambda\Delta(2\sum_v t_v^2)^{1/2}
       (\sum_v(c_v^2+r_v^2))^{1/2}\le4\lambda\Delta^2 M_e
```

by Cauchy–Schwarz, $t_v\le 2\Delta$ and $`c_v,r_v\le\Delta`$. Substitution into (6) yields

```math
 \frac{\mathrm{wt}(e)}{n}\ge\frac{\rho M_e}{2\Delta g}
 \ge\frac{\rho}{2\Delta}\frac{\rho^2-(\rho+4)\lambda}{\rho+2/\Delta}>0 .
```

For a $Z$ logical, decompose on $X$ grids using the dual pair, and make the same changes with the two vertex colors exchanged. They preserve the represented class modulo $Z$ checks and obey (6) with the same constants. This proves linear distance, since a nontrivial CSS logical Pauli has at least one nontrivial component.


## 6. Unitary encoding and the final count

### 6.1. Line operations

For group address vectors put $`L_t e_x=e_{tx}`$, $`R_t e_x=e_{xt}`$. These two algebras commute with each other and each is closed under transpose. Define the column endpoint maps

```math
 A_0=F\otimes I_g,\qquad A_1=(F\sigma\otimes I_g)\mathrm{diag}(L_{s_a})
```

and the row maps $`B_0,B_1`$ by replacing $F,L$ by $J,R$. Use labels as block indices and address as the inner index. If $S,T$ have blocks from the respective algebras, $`(S\boxtimes T)_{ab,cd}=S_{ac}T_{bd}`$. Commutation gives factorwise multiplication and transpose.

For either direction $D=A,B$ we construct an invertible $Q_D$ so that $`D_iQ_D`$ is supported on a set $P_{D,i}$ of $r$ labels with invertible restriction, the two sets disjoint. Write the binary local matrix as $`(F_0\ F_1)`$ after placing an invertible minor first (use $J$ on rows). The fixed label operation

```math
 C(u,t)=(F_0^{-1}(u+F_1t),t)
```

puts the first endpoint in the form $(I\ 0)$. By the augmented stack rank choose $r$ more labels so that, in the new order,

```math
 \binom{D_0}{D_1}(C\otimes I_g)=
 \begin{pmatrix} I&0&0\\ W_0&M&W_f\end{pmatrix},
 \qquad M_*=\mathrm{aug}(M)\text{ invertible}.
```

The first two label sets are the pivots, with remaining set $I_D$. The shear

```math
 S(u,v,t)=(u,v+U^{-1}V(u,t),t),\qquad
 U=(M_*^{-1}\otimes I_g)M,\quad V=(M_*^{-1}\otimes I_g)(W_0\ W_f)
```

is well-defined by Section 2, and $`Q_D=(C\otimes I_g)S`$ gives the required separation with blocks $I,M$. The blocks stay in the appropriate group algebra. For right translations, relabeling addresses by inversion turns $R_s$ into $L_{s^{-1}}$. In both directions $U$ is sparse in group elements, with identity augmentation. Input and output label orders can be fixed in advance or implemented by permutations.

Let $`E=Q_A^{-T}\boxtimes Q_B`$. To see how it acts, the $X$ checks for class $(i,i)$ span

```math
 (A_i^T\boxtimes I_\Delta)\ker(I_r\boxtimes B_i).
```

Here block identities have scalar entries times $I_g$. Indeed the $r$ coefficient rows must be row words in $\ker J$ in the local view, then $F^T$ generates the columns. The bar permutations and the translations in the two maps convert the local view back to face indices. Likewise the $Z$ checks at $(1-i,i)$ span
$`(I_\Delta\boxtimes B_i^T)\ker(A_{1-i}\boxtimes I_r)`$ by using $\ker F$ and $J^T$. On applying $E^{-1}$ to the first expression or $E^T$ to the second, factorwise multiplication replaces the endpoints by $`A_j Q_A`$ and $`B_j Q_B`$. Indeed the inverse applied on a coefficient space carries each kernel to the kernel of the corresponding right-composed map. The pivot restrictions are invertible. Consequently, suppressing the common factor $G$ in the indices, these transformed spaces are full coordinate spaces on

```math
 \Omega_X=\bigcup_i P_{A,i}\times P_{B,i}^c,\qquad
 \Omega_Z=\bigcup_i P_{A,1-i}^c\times P_{B,i}.
```

The two sets are disjoint by testing equal and opposite indices $i$. The remaining set is $`I_A\times I_B`$, of size $(\Delta-2r)^2g$ including addresses.

Place arbitrary logical input there, apply Hadamards to the zeros on $\Omega_X$, and leave the other zeros on $\Omega_Z$. A permutation to the chosen wires costs $O(n)$ gates and constant depth, since every cycle is a product of two reflections and disjoint cycles can use the same two layers. The binary circuit $|x\rangle\mapsto |Ex\rangle$ sends $X$ supports by $E$ and $Z$ supports by $E^{-T}$ with no signs, by translation of basis vectors and evaluation of binary characters. The stabilizers therefore span precisely the positive check group. This maps the entire input subspace onto the code, including superpositions and inputs entangled with other systems.

### 6.2. Borrowing within the block

For a row shear take a clean adder $F'$ for $U^{-1}$ from Section 2. Let $J'$ inject into its source wires and $P'$ select its target, so $P'F'J'=U^{-1}$. Borrow a bank $w$ of $(2+c_\ell)rg$ wires outside the line (round constants up). Add $J'V(u,t)$ to this bank, run $F'$, add the selected coordinates to $v$, undo $F'$ and undo the injection. Then run $F'$ on the restored bank, add the selected coordinates again and undo $F'$. The two contributions of $P'F'w$ cancel. Linearity gives the shear on every basis vector and the identity on the bank, thus also on arbitrary entangled states. The additions of $V$ cost $O(g)$ gates in constant depth since it is a fixed sum of translation blocks. The column shear needs the transpose because $S^{-1}=S$. Transpose the **complete** circuit for $S\oplus I$, including the borrowing operations, to realize $S^T\oplus I$. All fixed binary label maps use constant-size circuits per address by ordinary elimination, including the inverse transpose on columns.

There is sufficient space since $(2+c_\ell)r\le(\Delta-1)\Delta$ for large fixed $\Delta$. Process the $\Delta$ rows and $\Delta$ columns sequentially. The number of passes depends only on the fixed choices. There are no added qubits, measurements, or classical controls during encoding.

### 6.3. Gate count

For a sufficiently large dimension $m$ set $Z(m)=\sqrt{m\log_2 m}$. At height one, $p$ from Section 4.1 is $`O(\log m_1\log\log m_1)`$, so the middle depth is $O(m_1)$. At later heights $`Z(m_i)\log g_{i-1}=o(m_i)`$. Thus the total depth for the last inverse is $O(m_\ell)$ by induction, hence $O(\log n)$ for the block. Conversely, any logical input $X$ must reach weight $d$ or more, while the support grows by at most a factor two in any layer, giving depth $\ge\lceil\log_2 d\rceil$.

For gates, let $f_i$ be an upper bound per address for a normalized inverse at level $i$, with the fixed sparsity and dimensions throughout the projections. By (5), the cost per address for the tails is $`O(\sqrt{m_i}(\log m_i)^{\alpha-1/2})`$. To absorb this term we use **upper-bound functions** in the recurrence. At level one take

```math
 f_1=O\big(Z(m_1)\log m_1\log\log m_1\big).
```

At each level $i\ge2$ take as bound a sufficiently large constant times $Z(m_i)$ times the preceding bound function. This covers the middle rounds, and also (5) because that preceding function contains at least a factor $`\sqrt{m_{i-1}}=\Theta(\sqrt{\log m_i})`$, and $`\alpha<3/2`$. All constants are fixed at fixed height. Altogether the gate count is

```math
 O\left(n\log m_1\log\log m_1\prod_{i=1}^{\ell} Z(m_i)\right).
```

Now $`m_\ell=\Theta(L_1)`$ and $`m_i=\Theta(L_{\ell-i+1})`$ for fixed $i$ since $`m_i=\Theta(g_{i-1})`$. Substitution yields (1).

## 7. What the finite checks establish

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -S -B -W error verify_all.py` from the directory containing the verifier. It uses Python integers and no third-party packages. Optimized execution is rejected.

* The volume test counts tasks by total peeled weight and omitted variables, using scaled thresholds to exercise early stops. It compares exact integer volumes against binomial counts. Separate integer checks test several parameter sizes without allocating the corresponding tables.
* The arithmetic tests compare the three-way polynomial product and reciprocal reduction with direct binary multiplication and division. They check the additive transform and reconstruct the evaluation matrix on every allowed input monomial for two toy dimensions, including nested splits.
* A nonabelian example uses $`G=\mathbb F_2^4\rtimes C_2`$ with the involution swapping the first two and last two bits. Both choices of middle iteration are compared with direct elimination on full input bases at two widths. The printed residual ranks use power rounds at widths 1 and 2, then quotient rounds at widths 1 and 2. A zero residual at one width means that the middle step happened to finish the solve.
* On the 2,048-wire toy code the verifier constructs native checks independently, propagates binary Pauli supports through the gates, and compares the pulled-back spans and all pairings. The finite gate list synthesizes a small inverse from its entries after checking the inverse algorithm. It uses a dirty bank inside the block and places logical inputs directly at their assigned indices. Its gate count and greedy schedule describe only this test. The code checks assert neither a particular distance nor asymptotic expansion for this example. Deliberate check corruption and deletion of a borrowing pass must both be detected.

These checks test algebraic identities. The workspace analysis, limiting inequalities and code-family existence are mathematical arguments above. The result concerns only noiseless coherent encoding.

