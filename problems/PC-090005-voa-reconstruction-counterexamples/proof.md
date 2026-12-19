# Strongly rational reconstruction fails even up to braided equivalence

**Answer to PC-90005.** No. Take the ribbon reverse of the Yang–Lee category. Its nonidentity simple object would have to have lowest conformal weight both at most $-4/5$ and at least $-1/5$. This contradiction is independent of the central charge. Sections 1–3 give the full disproof. Section 4 gives examples at every rank $n\ge2$ with no proper nontrivial fusion subcategory. Sections 5–6 give a sharp realization criterion for the same family tensored with any pointed modular category.

**Comparison with the proposal.** The question is [Möller–Rayhaun, Conjecture 3.11](https://arxiv.org/abs/2408.07117). The proposal's literature check ended on 7 December 2026. [Li–Liu, arXiv:2612.17002v2](https://arxiv.org/abs/2612.17002v2), first submitted on 10 December, already answer it negatively. Their Theorem 6.4 excludes noncanonical spherical structures on pseudo-unitary fusion categories, and Theorem 6.6 gives the signed semion. That example admits a strongly rational realization after changing the twist. The counterexamples in §§3–4 have **unique twist**, and their underlying fusion categories are not pseudo-unitary. No priority claim is intended.

Throughout, a realization means a simple self-contragredient rational $C_2$-cofinite VOA of CFT-type with the specified ribbon category of ordinary modules. All equivalences are complex linear. Write $\boxtimes$ for the Deligne product, use juxtaposition for fusion, write $0$ or $\mathbf1$ for the tensor unit, and set $e(x)=\exp(2\pi \mathrm i x)$. A prime on a module denotes the contragredient. The top of a simple module $M$ means its nonzero lowest space $`M_{h_M}`$. The weights are in $`h_M+\mathbb Z_{\ge0}`$ and $`\theta_M=e(h_M)`$. Only the vacuum module is required by the definition to have lowest weight zero and one-dimensional top.

Rank counts simple isomorphism classes. Write $N_{ij}^k$ for the multiplicity of $k$ in $ij$. The Frobenius–Perron (FP) dimensions form the positive solution of $`f_i f_j=\sum_k N_{ij}^k f_k`$, $f_0=1$. The FP dimension of a fusion category is $`\sum_i f_i^2`$. We distinguish these numbers from the traces $d_i$ of identity maps for the given ribbon structure, which may be negative.

## 1. Which simple must have minimum weight?

Use the unnormalized Hopf-link matrix $`s_{ij}=\mathrm{tr}(c_{j,i}c_{i,j})`$, so $`s_{0i}=d_i`$ is the categorical dimension. In any modular category there is a unique simple $P$ such that

```math
                   s_{Pi}=d_P f_i,\qquad f_i=\mathrm{FPdim}(i).
```

Indeed the rows divided by their unit entries are ring characters by the Verlinde formula, and invertibility makes them a basis. They exhaust the characters since they identify the complex fusion ring with a product of copies of $\mathbb C$. The positive dimension function $f$ is one such character. Also $`P=P^*`$ since $`s_{P^*,i}=s_{P,i^*}`$. See [Drinfeld–Gelaki–Nikshych–Ostrik (DGNO), §§2.4, 2.8, especially (23)–(24)](https://arxiv.org/abs/0906.0620). For Deligne products this label is the pair of the two labels, by multiplicativity of the traces.

**Minimum lemma.** In any realization, $`h_P=\min_i h_i\le0`$.

We use the following standard VOA structure theorems. The characters $`\chi_i(\tau)=\mathrm{Tr}_{M_i}e(\tau(L_0-c/24))`$ converge on the upper half-plane, $c,h_i$ are rational, and

```math
           \chi_i(\mathrm i/t)=\sum_j S_{ij}\chi_j(\mathrm i t),\qquad t>0.
```

The analytic matrix on indexed torus traces is proportional to $s$ with a possible dualization of the row label. These statements follow from [Huang, §2 and Theorems 4.5–4.6](https://arxiv.org/abs/math/0502533) and [Dong–Lin–Ng, §3, especially Theorems 3.3, 3.9–3.10](https://arxiv.org/abs/1201.6644). The hypotheses hold by strong rationality. No independence of the specialized characters is needed.

Thus $`S_{Pj}=\lambda f_j`$. Positivity of the character series on the imaginary axis at $t=1$ forces $`\lambda>0`$. For each $i$ the triangle inequality gives

```math
 \chi_i(\mathrm i/t)\ \le\ \left(\max_j \frac{|S_{ij}|}{S_{Pj}}\right)\chi_P(\mathrm i/t).
```

As $t\downarrow0$ the leading term on the left is
$`\dim(M_i)_{h_i}\exp(2\pi(c/24-h_i)/t)`$, and similarly for $P$. Thus $`h_i\ge h_P`$, proving the lemma. This version of the positive-row argument allows ties. Compare [Li–Liu, Lemma 6.3](https://arxiv.org/abs/2612.17002v2).

## 2. A four-point bound that allows loss of rank

**Lemma.** Suppose a self-dual simple $B$ in a realization has lowest weight $`b<0`$ and

```math
                   B^2=\mathbf1\oplus A,\qquad A\ne\mathbf1
```

with $A$ simple of lowest weight $a\ge b$. Then

```math
                    3a-8b\le1,\qquad b\ge-1/5.                 \tag{1}
```

If $3a-8b=1$, the top of $B$ has dimension one.

The argument uses the four-point inequalities of [Lewellen](https://doi.org/10.1016/0550-3213(89)90254-X) as motivation. It combines the two-block Wronskian method of [Mukhi–Muralidhara, §§2–3, especially (3.8)](https://arxiv.org/abs/1708.06772) with the one-channel method of [Dong–Sun–Wang, §5](https://arxiv.org/abs/2611.12417). We derive the inequality, including possible vanishing coefficients, directly.

**VOA input.** For fixed top vectors $u,v,w\in B_b$ and a functional $\ell$ on that top extended by zero in other weights, take the span of the scalar germs

```math
              \langle\ell,\mathcal I_{B T}^{B}(u,1)
                             \mathcal I_{BB}^{T}(v,z)w\rangle.       \tag{2}
```

Here $\mathcal I_{MN}^{T}$ denotes an intertwining operator with inputs $M,N$ and output $T$. The intermediate labels are $T=\mathbf1,A$, each with multiplicity one at both vertices by rigidity. The convergence, associativity and braiding theorems for intertwining operators give holomorphic continuation on the universal cover of $`\mathbb C\setminus\{0,1\}`$, with constant invertible changes of channels before scalar evaluation. See [Huang, Theorems 3.5 and 3.7, Remark 3.8](https://arxiv.org/abs/math/0206206) and [the fusing and braiding isomorphisms in §2](https://arxiv.org/abs/math/0502533). In particular the evaluated span is monodromy invariant and the channel lists at each puncture span it. Its dimension may drop on evaluation.

For $t=h_T$ the local forms are as follows. Each listed power is multiplied by a holomorphic series in the indicated coordinate, possibly zero. There are no logarithms since these are ordinary intertwining operators between ordinary modules.

| Point | Coordinate | Power | Reason |
|---|---|---|---|
| $0$ | $z$ | $z^{t-2b}$ | The inner intertwiner has output weights $t+n$. |
| $1$ | $1-z$ | $(1-z)^{t-2b}$ | Fuse the insertions at $1,z$ first. The remaining power of $z$ is regular near $1$. |
| $\infty$ | $1/z$ | $(1/z)^t$ | Commute the two insertions. The intermediate vector from $u,w$ of weight $t+n$ contributes $z^{b-b-t-n}$. |

Here $n\ge0$. The powers follow from the $L_0$ grading rule for an intertwiner.

The vacuum channel at zero can be made nonzero. Under $B\simeq B'$ and $V'\simeq V$, the contragredient of the opposite module action gives

```math
       \mathcal I_{BB}^{V}(v,z)w
          =z^{-2b}\big(\beta(v,w)\mathbf1+O(z)\big)
```

with $\beta$ a nondegenerate pairing on the top. Indeed, pairing with the vacuum gives the top duality pairing times a fixed nonzero phase, since $L_1v=0$ and the opposite action on $\mathbf1$ is $e^{zL_{-1}}v$. This is [Creutzig–Kanade–Linshaw, Proposition 4.1 and (4.2)](https://arxiv.org/abs/1511.08754). The CFT-type hypothesis makes the entire degree-zero coefficient a multiple of $\mathbf1$. Choose $\beta(v,w)\ell(u)\ne0$. The outer opposite action then gives that product as the leading scalar coefficient in (2), up to normalization.

**Divisor argument.** Write $\mathrm{ord}$ for the leading exponent in the local coordinate. In dimension one a spanning function has scalar monodromy. A common power kills the monodromy, since the loops at $0,1$ generate and the channel exponents are rational. That power is meromorphic on the sphere and holomorphic off the punctures. Thus the sum of the three orders of the function is at most zero. But the table gives a lower bound $`-2b-b+b=-2b>0`$, using the chosen vacuum germ at zero. So the dimension is two.

For a basis $F,G$ the one-form $`W=F\,dG-G\,dF`$ is nonzero, since otherwise the ratio is constant. It changes by the determinant of a basis change. A power $W^{\otimes N}$ is a single-valued meromorphic $N$-differential by the same local monodromy argument. Its total order is $-2N$, since $dz$ has just a double pole at infinity. There are no poles away from the three marked points. Thus their orders for $W$ sum to at most $-2$. In each local channel basis the order is at least the sum of the two exponents minus one. This gives

```math
            2(a-4b-1)+(a-1)\le-2.
```

This proves (1), using $3a-8b\ge-5b$. Cancellations and ordinary zeros only strengthen the bound.

At equality, if $`\dim B_b>1`$, choose nonzero $u$ with $\beta(u,w)=0$ while retaining $\beta(v,w)\ell(u)\ne0$. The infinity vacuum channel then loses its constant term. Either rank drops, already excluded, or its order increases by at least one, contradicting equality. This proves the lemma.

## 3. The counterexample

Let $\mathcal Y=\mathrm{Rep}M(2,5)$ for the Virasoro minimal model, and take $\mathcal C=\mathcal Y^{\rm rev}$, reversing braidings and inverting twists. Reversal preserves modularity. There are just two simples $\mathbf1,X$, with

```math
 X^2=\mathbf1\oplus X,\qquad
 d_X=d=(1-\sqrt5)/2,\qquad \theta_X=e(1/5),\qquad
 s=\begin{pmatrix}1&d\\d&-1\end{pmatrix}.
```

For existence and these data see [Davydov–Booker, Lemma 11, Proposition 15 and §5.2](https://arxiv.org/abs/1103.3537) and [Möller–Rayhaun II, Example 2.20](https://arxiv.org/abs/2410.18166). In the original Yang–Lee model $h_X=-1/5$. The dimension is unchanged by reversal, and in our convention the last entry of $s$ follows from balancing as $`\theta_X^{-2}+d\theta_X^{-1}=-1`$. In particular the second row divided by $d$ is strictly positive and $\det s=-1-d^2\ne0$.

In a realization the minimum lemma forces $h_X\le0$. The twist forces $h_X\in 1/5+\mathbb Z$, hence $h_X\le-4/5$. Taking $B=A=X$ in (1) gives $h_X\ge-1/5$. **This disproves the proposed universal existence statement.**

In fact the ratio of two twists for the same braiding is a tensor automorphism of the identity by balancing. Its scalar $z$ on $X$ satisfies $z^2=1$ and $z^2=z$ by the two summands of $X^2$. Thus $z=1$. Transporting the VOA twist along any braided equivalence would give exactly the prohibited twist. The fusion category cannot be pseudo-unitary either, since a positive spherical structure would give another twist and $`d<0`$.

This also decides all rank-two cases in [Grady–Lam–Tener–Yamauchi, Table 1 and Theorem 3.13](https://arxiv.org/abs/1811.02180). Rows 1, 2, 5, 6, 7 have the indicated affine or minimal-model examples. Rows 3 and 4 are excluded by [Li–Liu, Corollary 6.5](https://arxiv.org/abs/2612.17002v2), or directly by the one-channel argument below. Row 8 is excluded here without an extremality assumption. Row 7 attains the bound in (1). The extension discussed at the end of [Davydov–Booker, §5.2](https://arxiv.org/abs/1103.3537) for the reversed category has $`\dim U_0>1`$, violating the one-dimensional vacuum-space hypothesis used in §2.

## 4. Counterexamples at every rank

Take $p\ge3$, $`\delta\in\{-1,1\}`$ and $q=2p+\delta$. In $\mathrm{Rep}M(p,q)$ let

```math
 \mathcal B_{p,q}=\langle (1,s):1\le s<q,\ s\ \text{odd}\rangle,\qquad
 \mathcal A=\langle (r,1):1\le r<p\rangle .
```

Brackets denote full fusion subcategories. Put $J=(p-1,1)$, $X=(1,q-2)$, $Y=(1,3)$ and

```math
         t=\theta_J=e((p-2)(q-2)/4),\qquad
         b_*=(3p-2q)/(4q).
```

**Theorem.** $\mathcal B_{p,q}$ has a strongly rational realization if and only if $p\equiv2\pmod4$. For each $n\ge2$, take $q=2n+1$ and choose the odd member of $`\{n,n+1\}`$ for $p$. This gives a rank- $n$ counterexample even to braided realization. The negative direction is proved here. The converse follows from §6 with the extra category taken to be $\mathrm{Vec}$.

**Minimal-model input.** These VOAs are strongly rational since $p,q\ge2$ are coprime. The simples $(r,s)$ have $`1\le r<p`$, $`1\le s<q`$, with $(r,s)\sim(p-r,q-s)$, and weights

```math
                  H_{r,s}=\frac{(qr-ps)^2-(p-q)^2}{4pq}.
```

Fusion is multiplicity free, using in the two coordinates respectively

```math
 I_m(a,b)=\{|a-b|+1,|a-b|+3,\ldots,\min(a+b-1,2m-a-b-1)\}
 \quad(m=p,q)
```

and the label identification. See [Wang](https://doi.org/10.1155/S1073792893000212), [the general minimal-series formulas in §5.1](https://arxiv.org/abs/1301.0737) and [Möller–Rayhaun II, Example 2.20](https://arxiv.org/abs/2410.18166). We use these formulas for nonunitary models as well.

Every label has exactly one representative with $s$ odd. The two subcategories centralize one another, since $(r,1)(1,s)=(r,s)$ and

```math
             H_{r,s}-H_{r,1}-H_{1,s}=-(r-1)(s-1)/2
```

is integral for odd $s$. Consequently multiplication gives a ribbon equivalence $\mathcal A\boxtimes\mathcal B_{p,q}\simeq\mathrm{Rep}M(p,q)$. Indeed commuting the two factors past each other supplies the braided tensor functor, balancing preserves twists, and the simples correspond bijectively. Both factors are modular, since a transparent object in either would be transparent in the product. Compare the unitary instance in [Li–Liu, Theorem 5.1](https://arxiv.org/abs/2612.17002v2).

Every nonunit simple $Z$ of $\mathcal B_{p,q}$ has $Y$ in $Z^2$, and $Y$ generates all odd labels by steps of two. So there is no proper nontrivial fusion subcategory. Also $Y^2$ contains $Y$, so the ratio of any two twists is one on $Y$, hence everywhere. This proves uniqueness of twist. All simples here are self-dual and $X^2=\mathbf1\oplus Y$.

The unique lowest simple of the full minimal model is $(1,2)$, of weight $`b_*`$. Indeed $|q-2p|=1$, zero is impossible for $qr-ps$, and the two solutions of $qr-ps=\pm1$ in the label rectangle are identified by reflection. In the product decomposition this simple is $(J,X)$. By §1, $J$ and $X$ are therefore the labels of the positive dimension characters in their respective factors. In particular $X\ne\mathbf1$ precludes positive dimensions on $\mathcal B_{p,q}$, and uniqueness of twist precludes any change to a positive spherical structure.

We have

```math
        -1/5\le b_*<0,\qquad \theta_X=e(b_*)/t,\qquad
        H_{1,3}=2p/q-1=(8b_*+1)/3.                              \tag{2a}
```

Indeed $`b_*=-(p+2\delta)/(4q)`$ and $`4q-5(p+2\delta)=3p-6\delta>0`$. No translate of $`b_*`$ by a nonintegral multiple of $1/4$ lies in $[-1/5,0]$. Since $t^4=1$, $\theta_X\ne1$. In any realization $h_X$ would be negative and minimal. Applying (1) would put it in $[-1/5,0]$, forcing $t=1$. As $q-2$ is odd, this is equivalent to $p\equiv2\bmod4$. This proves the negative direction and the assertion at every rank. In particular $p=3,q=5$ recovers §3.

## 5. The exact obstruction with an extra pointed factor

Let $\mathcal D$ be modular with pseudo-unitary underlying fusion category, and keep its given ribbon structure. Write $`d_i=\epsilon_i f_i`$, with $`\epsilon_i\in\{1,-1\}`$. Indeed the underlying fusion category has a positive spherical structure, and the ratio of spherical structures is a tensor automorphism of the identity. Its scalars satisfy $`\epsilon_{i^*}=\epsilon_i^{-1}`$ by tensor compatibility and $`\epsilon_{i^*}=\epsilon_i`$ by sphericity. Thus $`\epsilon_i=(-1)^{u_i}`$ defines a $\mathbb Z/2$ grading. See [DGNO, §2.6 and §2.8](https://arxiv.org/abs/0906.0620) and [Li–Liu, proof of Theorem 6.4](https://arxiv.org/abs/2612.17002v2).

Let $g$ be the label from §1 for $\mathcal D$. It is invertible and $g^2=\mathbf1$. To see this, the modular identity $`s^2=(\sum_i d_i^2)C`$, with $C$ duality, gives

```math
           d_g^2\sum_i f_i^2=\sum_i d_i^2
```

since $g$ is self-dual. Thus $f_g=1$, which implies invertibility by considering $`gg^*`$. The monodromy (double braiding) of $g$ with $i$ is a scalar on the simple $gi$. Taking its trace gives that scalar as $`s_{gi}/(d_gd_i)=\epsilon_i`$. Hence $`\theta_g^{-2}=\epsilon_g`$ and $\theta_g^4=1$. For pointed $\mathcal D$, this says concretely that $g$ is the unique group element pairing to the dimension sign under the nondegenerate monodromy bicharacter.

Define $\mathcal D'$ by multiplying the braiding on $i,j$ by $`(-1)^{u_i u_j}`$ and keeping the same twist and associator. The hexagons hold by bilinearity of the exponent. Monodromy is unchanged, so balancing and nondegeneracy persist. In the ribbon trace of the identity the crossing with the dual changes by $\epsilon_i$, so all dimensions in $\mathcal D'$ are positive. This operation is involutive for the fixed grading. In particular $g$ continues to have the same twist and monodromy in $\mathcal D'$ even when its dimension changes sign.

**Product criterion.** For $p,q$ as in §4,

```math
 \boxed{\quad\mathcal B_{p,q}\boxtimes\mathcal D
   \text{ is realizable }\quad\Longleftrightarrow\quad \theta_g=t\quad}     \tag{3}
```

whenever $\mathcal D'$ admits a strongly rational realization. Necessity holds without that proviso. In particular (3) is unconditional for **all pointed** $\mathcal D$, with arbitrary ribbon structure. Indeed $\mathcal D'$ then comes from a positive-definite even lattice by [Dong–Ng–Ren, Proposition 8.2](https://arxiv.org/abs/2108.05225).

For necessity use $B=(X,g)$ and $A=(Y,\mathbf1)$. Again $B$ labels the positive dimension character, $B^2=\mathbf1\oplus A$ and $`\theta_B=e(b_*)\theta_g/t`$. The interval argument of §4 forces $\theta_g=t$ and $`b=h_B=b_*`$. In fact (1) and (2a) force $`h_A=H_{1,3}`$, since $`b_*\le h_A\le H_{1,3}`$, the upper endpoint is congruent to $h_A$ modulo one, and the interval has length $`(5b_*+1)/3<1`$. Equality in (1) shows $`\dim B_{b_*}=1`$.

## 6. Construction proving sufficiency

Only this section requires the additional results on affine categories and VOA extensions given below. We first construct a VOA with a pointed factor of rank four. An order-two extension then absorbs this factor and restores the prescribed braiding on $\mathcal D$.

### 6.1. The other minimal-model factor

Let $\mathcal W$ be the level $p-2$ affine $`\mathfrak{sl}_2`$ category for $\delta=1$, and its ribbon reverse for $\delta=-1$. Write $`W_j`$ for its label $j=0,\ldots,p-2$, with parity $j\bmod2$. The fusion rule is $`I_p`$ in the shifted labels $r=j+1$, the dimensions are positive, and the twists are $e(\delta j(j+2)/(4p))$. Let $`L=W_{p-2}`$. This is an order-two invertible with monodromy $(-1)^j$ on $`W_j`$ by balancing.

In $\mathcal A$ one has

```math
           H_{r,1}=\frac{r(r-1)}2+\frac{\delta(r^2-1)}{4p}.
```

Thus the twists match $\mathcal W$, including $\theta_L=t$. Monodromy with $J$ is $(-1)^{r-1}$, since $J$ sends $r$ to $p-r$. Using the positive dimension row at $J$ and taking traces, we get $`d_{(r,1)}=(-1)^{r-1} f_{(r,1)}`$. Consequently $\mathcal A$ is ribbon equivalent to $\mathcal W$ with braiding changed by $(-1)^{ij}$ on labels $i,j$ and twist unchanged. Here we use precisely the $\mathfrak{sl}_2$ case of [Creutzig–Gannon–Yang, Theorem 2.5.2](https://arxiv.org/abs/2611.41450), which requires the same labeled fusion rules, twists and fundamental dimension. The sign change supplies the required dimension. At level one this also follows directly from [DGNO, §§2.11.4–6](https://arxiv.org/abs/0906.0620). Equal modular data alone would not justify such an identification in general.

Choose a strongly rational VOA $R$ realizing $\mathcal W^{\rm rev}$ with strictly positive nonvacuum weights. For the ordinary affine orientation use the affine VOA, and for the opposite orientation use [Li–Liu, Lemmas 5.2 and 3.2](https://arxiv.org/abs/2612.17002v2). This uses their completely unitary reverse realization. The moderate reconstruction of [Creutzig–Gannon–Yang, Theorem 4.3.2](https://arxiv.org/abs/2611.41450) would not by itself suffice.

### 6.2. Extension facts used twice

Tensor products of strongly rational VOAs are strongly rational, with Deligne product categories and product twists by additivity of $L_0$ [McRae, Corollary 1.3](https://arxiv.org/abs/2304.14023), [Creutzig–Kanade–McRae, §5](https://arxiv.org/abs/1906.00119).

In such a module category take a connected étale algebra $E$ (commutative, separable, with the unit appearing once), of trivial twist and nonzero categorical dimension. Suppose all its nonunit simple summands have strictly positive lowest weight. Then it gives a strongly rational conformal extension with ribbon category the local $E$-modules. Here are the ingredients and the role of the hypotheses.

* [Huang–Kirillov–Lepowsky, Theorem 3.2 and Remark 3.3](https://arxiv.org/abs/1406.3420) give the extension. Trivial twist makes the weights integral. The stipulated weights and connectedness give CFT-type directly, even if unrelated modules have negative weights.
* The regular module is simple since the module category is semisimple by separability and $\mathrm{End}_E(E)=\mathrm{Hom}(\mathbf1,E)=\mathbb C$. Thus the extension is simple. Apply [McRae, Theorem 1.2(1)](https://arxiv.org/abs/2103.07657) using the nonzero dimension. The braided identification is [Creutzig–Kanade–McRae, Theorem 3.65](https://arxiv.org/abs/1705.05017), with the same twist because the conformal vector is unchanged.
* Locality of a module means invariance of its action under double braiding with $E$. Local modules form a nondegenerate braided fusion category with FP dimension $\mathrm{FPdim}(\mathcal C)/\mathrm{FPdim}(E)^2$ for ambient modular $\mathcal C$. On objects centralizing $E$, free induction $F_E(Z)=Z\otimes E$ is braided tensor and preserves twists by balancing. See [Davydov–Müger–Nikshych–Ostrik (DMNO), Lemma 3.15 and Corollaries 3.30, 3.32](https://arxiv.org/abs/1009.2117) and [Creutzig–Kanade–McRae, §§2.7–2.8](https://arxiv.org/abs/1705.05017). The FP dimension of a module is its underlying FP dimension divided by $\mathrm{FPdim}(E)$. Indeed the vector of underlying FP dimensions on simple modules is a positive common eigenvector for tensoring by free modules, as is the vector of module FP dimensions. They are proportional by Perron–Frobenius, since every simple occurs in a free module by adjunction and the sum of the free fusion matrices is strictly positive by rigidity. Evaluate on $E$ to fix the ratio.

### 6.3. Retaining the odd summand as a module

In $\mathcal W\boxtimes\mathcal W^{\rm rev}$ take the canonical diagonal algebra

```math
     \bigoplus_{j=0}^{p-2} W_j^*\boxtimes W_j=E\oplus O
```

split by even and odd $j$. It is associative, unital and commutative, and each summand pairs nontrivially with its dual under multiplication followed by projection to the unit, by [Creutzig–Kanade–McRae, Theorem 3.5](https://arxiv.org/abs/1906.00119). Transport it as an associative algebra to $\mathcal A\boxtimes\mathcal W^{\rm rev}$ using §6.1. The grading is multiplicative. Commutativity now acquires a minus sign exactly on $O\otimes O$. In particular $E$ is commutative, connected and twist-free. Its unit pairing is nondegenerate by the diagonal pairing above, and its categorical dimension is $`\sum_{j\ {\rm even}} f_j^2>0`$, with $`f_j=\mathrm{FPdim}W_j`$. It is étale by [DMNO, Example 3.3(ii)](https://arxiv.org/abs/1009.2117).

Apply this algebra, with unit on the $\mathcal B_{p,q}$ factor, to $M(p,q)\otimes R$. Every added summand has positive weight since $`H_{j+1,1}>0`$ for $`j>0`$ and $R$ is positive. Thus §6.2 gives a strongly rational VOA with category $\mathcal B_{p,q}\boxtimes\mathcal K$, where $\mathcal K$ consists of the local modules in the two factors supporting $E$. The untouched factor passes through since the action and locality equations involve only the other factors.

The even and odd sums of $f_j^2$ both equal $\mathrm{FPdim}(\mathcal W)/2$. For example, the vacuum and $L$ rows of the Hopf-link matrix have entries $f_j$ and $(-1)^j f_j$, and are orthogonal since $L\ne\mathbf1$. Hence $\mathrm{FPdim}(\mathcal K)=4$. Two objects suffice to describe it.

* The odd part $O$ is a local $E$-module by associativity and commutativity with $E$. Denote it by $a$ in $\mathcal K$. Its FP dimension is one by the equal sums, so it is invertible. Its twist is one. Odd multiplication descends to a nonzero map $a\otimes_E a\to E$ by associativity and the nonzero unit pairing. Hence $a^2=\mathbf1$, and the minus sign on multiplication gives $c_{a,a}=-1$. In particular $d_a=-1$.
* Put $k=F_E(\mathbf1\boxtimes L)$. The inducing object centralizes $E$ since all labels there are even. Thus $k^2=\mathbf1$, $d_k=1$, $\theta_k=t^{-1}$. Its monodromy with $a$ is $-1$. Indeed the underlying object of $k\otimes_E a$ is $(\mathbf1\boxtimes L)\otimes O$ by the free-module identity, and its twist is $-t^{-1}$ by balancing on each odd summand.

Thus $\mathbf1,a,k,ak$ are distinct and exhaust $\mathcal K$. The order-two subcategory on $a$ is braided equivalent to super vector spaces, with trivial twist here, by [DGNO, §§2.11.4–6](https://arxiv.org/abs/0906.0620). In particular one can use coherent products of its powers with the ordinary $\mathbb Z/2$ associator.

### 6.4. The final extension

Take the tensor product with a realization of $\mathcal D'$. In $\mathcal K\boxtimes\mathcal D'$ use

```math
                       H=k\boxtimes g.
```

This is nonidentity of order two and positive dimension one, with twist $t^{-1}\theta_g=1$. Its self-braiding is therefore one by the pointed ribbon formula $`c_{H,H}=d_H\theta_H`$. The category it generates is Tannakian of order two, so $\mathbf1\oplus H$ is its connected étale regular algebra. Its dimension is two.

For clarity, the needed strict positivity of $h_H$ follows by the one-channel argument of [Dong–Sun–Wang, Proposition 5.2 and Theorem 3](https://arxiv.org/abs/2611.12417). For any simple $T$, use top insertions at $(\infty,1,z,0)$ from $(T',H,H,T)$, pairing the two $H$ insertions through the vacuum at $1$ to get a nonzero function as in §2. Put $j=h_H$, $v=h_T$, $w=h_{HT}$. The single channels at $0,1,\infty$ give orders at least $w-j-v,-2j,w+j-v$. Their sum is nonpositive, hence $w-v\le j$. Replacing $T$ by $HT$ gives $|w-v|\le j$. Equality $j=0$ would make $H$ transparent by balancing on every $T$, impossible. This also justifies the one-channel exclusion in §3 since a negative-dimension semion is the minimum label there.

Apply §6.2 again. To identify the resulting local category in the last two factors, embed $\mathcal D$ by

```math
                   i\longmapsto a^{u_i}\boxtimes i
                   \quad\text{in }\mathcal K\boxtimes\mathcal D'.
```

Extend by sums. This is fully faithful and tensor by the grading. The super sign cancels the sign in the changed braiding, and the twists agree. Its image centralizes $H$ because the two monodromy scalars are $(-1)^{u_i}$ and $\epsilon_i$. Induction to local modules is still fully faithful. By adjunction the only extra Hom term would have target $H\otimes(a^{u_j}\boxtimes j)$, whose first label is outside $`\{\mathbf1,a\}`$. The local category has FP dimension $4\mathrm{FPdim}(\mathcal D)/2^2=\mathrm{FPdim}(\mathcal D)$, so this fully faithful ribbon functor is an equivalence. Restoring the untouched factor proves (3).

For $\mathcal D=\mathrm{Vec}$ we have $g=\mathbf1$, proving the promised converse in §4. For $p=3,q=5$, taking the signed semion with twist $-i$ makes the condition hold, in agreement with the factorization of $M(3,5)$ in [Davydov–Booker, §5.2](https://arxiv.org/abs/1103.3537). Neither factor there has a strongly rational ribbon realization alone. No assertion is made here that every positive or unitary modular category is realizable.

### 6.5. Checks on the two affine inputs

We include details so that the construction can also be checked without assuming the two recent preprints as black boxes.

**Why the labeled data suffice in §6.1.** Here is a direct verification in the needed $\mathfrak{sl}_2$ case of the classification quoted there. The method is the Temperley–Lieb presentation, compare [Edie-Michell–Morrison, §1](https://arxiv.org/abs/1710.07362). Write $Z$ for the fundamental simple, $Z_j$ for label $j$, and $m=p-2$. The $m=1$ case was covered by pointed classification. For $m\ge2$, $Z^2=\mathbf1\oplus Z_2$. The braiding on this square has eigenvalues $\lambda,\mu$ on the respective summands. Balancing and the ribbon trace identity [DGNO, Proposition 2.32 and Remark 2.33](https://arxiv.org/abs/0906.0620) give

```math
 \lambda^2=\theta_Z^{-2},\qquad
 \mu^2=\theta_{Z_2}\theta_Z^{-2},\qquad
 \lambda+d_{Z_2}\mu=\theta_Z d_Z .
```

Here $`d_{Z_2}=d_Z^2-1\ne0`$. The signs are uniquely determined, since changing just one changes the sum, and changing both negates a nonzero sum.

Identify $Z$ with its dual and use a cup $i:\mathbf1\to Z^2$ and cap $v:Z^2\to\mathbf1$ satisfying the two snake identities. The ribbon trace formula gives $`d_Z=\theta_Z\lambda\,vi`$, so the loop scalar $l=vi$ is fixed. We explain why the cup and cap give a presentation determined by $l$. Suppress associators by coherence. Realize $Z_j$ in $Z^j$ by projections $P_j$, starting with identities for $j=0,1$. Given $`P_j,P_{j-1}`$, include $Z_j$ in $Z_{j-1}Z$ by the chosen realization with $`P_j\le P_{j-1}\otimes1`$. In $Z_j Z$ the map to $Z_{j-1}$ obtained by capping the last two strands is nonzero by rigidity, being adjoint to that inclusion. The reverse map using a cup and projection is likewise nonzero by rigidity. Their composite on $Z_{j-1}$ is a nonzero scalar by multiplicity one. Normalizing gives a diagrammatic splitting of this summand. Subtract its projector from $P_j\otimes1$ to obtain $P_{j+1}$, or zero when $j=m$. These splittings, iterated along the fusion graph, decompose each tensor power by diagrams. The inclusions and projections of equal simple labels then span all maps between powers by composition.

Bend any diagram into a map from the unit by rigidity. Its vanishing is equivalent to zero pairing with all diagrams back to the unit, by the spanning just proved and semisimplicity. Each such closed planar pairing reduces by the snake identities to a product of loop scalars. Thus linear relations between diagrams depend only on $l$. Sending cup and cap to cup and cap therefore identifies the tensor categories on powers, then their sums and summands. It preserves labels by the recursive splitting, the generating braiding $`\mu\,\mathrm{id}+(\lambda-\mu)iv/l`$, hence all braidings by the hexagons, and the given twists. This proves the identification.

**Why a positive reverse affine realization exists.** We spell out the construction of [Li–Liu, Lemma 5.2](https://arxiv.org/abs/2612.17002v2). In the level-one $\mathfrak{sp}_{2m}$ category let $Z_j$ now denote the fundamental label $\omega_j$, with $\omega_0=0$. Use a positive lattice category for the hyperbolic group $(\mathbb Z/2)^2$ with elements $`1,f,s_1,s_2`$, twists $1,-1,1,1$ respectively. The subcategory on $Z_j\boxtimes f^{j\bmod2}$ is braided equivalent to the reverse level- $m$ $\mathfrak{sl}_2$ category. This is [Ostrik–Rowell–Sun, §2.5 and Theorem 4.1](https://arxiv.org/abs/2002.07744) at symplectic rank one, where transposition takes a row of length $j$ to a column of height $j$, and tensoring with the fermion implements the odd-odd braiding sign. The equivalence preserves the positive spherical structures and hence twists. The centralizer contains the four invertibles $`1\boxtimes1,1\boxtimes f,Z_m\boxtimes s_1,Z_m\boxtimes s_2`$, since the monodromy of $Z_m$ on $Z_j$ is $(-1)^j$. Its FP dimension is four by the modular product decomposition [DGNO, Theorem 3.13](https://arxiv.org/abs/0906.0620), so these exhaust it.

Tensor this ambient VOA with a positive lattice realization of the reverse of that pointed centralizer. Extend along the full diagonal of the centralizer and its reverse using §6.2. This algebra has dimension four, trivial twist and nondegenerate unit pairing as in §6.3. Its local category in those two factors has FP dimension $16/4^2=1$. The ambient affine and lattice theories have positive nonvacuum weights, so every added summand does too. The resulting extension realizes the required reverse category. Any simple module of the extension with nonpositive lowest weight would on restriction have to contain the vacuum of the tensor product, as every other summand has positive lowest weight. By free induction and adjunction only the extension vacuum can contain that vacuum. This verifies the required positivity.

## 7. The remaining rank-two products with pointed categories

For completeness, if $\mathcal D$ is pointed then **ordinary** Yang–Lee times $\mathcal D$ is realizable exactly when all dimensions of $\mathcal D$ are positive. This is the endpoint $p=2,q=5$, outside (3). Sufficiency follows from the minimal model and lattice tensor product.

For necessity let $X$ be the nonunit Yang–Lee simple and set $A=(X,\mathbf1)$, $B=(X,g)$, $J=(\mathbf1,g)$. Suppose $g\ne\mathbf1$. The minimum label is $B$ and $B^2=\mathbf1\oplus A$. Since $`\theta_B=e(-1/5)\theta_g`$ and $\theta_g^4=1$, the minimum is strictly negative. Applying (1) leaves only $\theta_g=1$ and $h_B=-1/5$. Then $h_A=-1/5$ by (1) and minimality. Write $h=-1/5$ and $`j=h_J>0`$, the latter by the one-channel argument in §6.4.

Use top insertions from $(A',A,B,B)$ at $(\infty,1,z,0)$ with nonzero vacuum coefficient at zero. The channels at zero are $\mathbf1,A$, and at the other two points they are $B,J$ since $AB=B\oplus J$. All external weights equal $h$, so the table of §2 applies with the respective channel labels. Rank one again gives an order sum at least $`-2h>0`$. In rank two the three lower bounds on the orders of the Wronskian sum to

```math
        (-3h-1)+(j-3h-1)+(h+j-1)=-2+2j>-2 .
```

Both are impossible, proving $g=\mathbf1$ and hence the assertion.

Together with (3) for reverse Yang–Lee, this decides products of **any rank-two modular category with any pointed modular category**. For the remaining six rows of the table in §3 the underlying product is pseudo-unitary. The necessary and sufficient condition is positivity of the dimensions on both factors. Indeed a nontrivial sign gives an order-two minimum label by §5, contradicting §6.4. With positive dimensions the realizations in §3 and a lattice suffice.

## 8. A necessary condition using only fusion, dimensions and twist

The bound on the minimum weight has a general version. For the label $P$ of §1 put

```math
 R=\dim\mathrm{End}(P^2)=\sum_T(N_{PP}^T)^2 .
```

In any realization, $\theta_P$ must have a lift $b=h_P$ satisfying

```math
           -\frac{R(R-1)}{2(R+3)}\ \le\ b\ \le\ 0.                  \tag{4}
```

The lower bound is attained for $R=2$ by ordinary Yang–Lee.

Indeed apply (2) with $B=P$ and all pairs of basis intertwiners. There are $R$ such products by rigidity. Choose the top vectors and functional so the vacuum coefficient is nonzero in each of the three channel lists. These three conditions ask for nonvanishing of $\beta(v,w)\ell(u)$, $\beta(u,v)\ell(w)$ and $\beta(u,w)\ell(v)$ up to nonzero factors. Each is a nonzero polynomial on the same vector space, so their product is a nonzero polynomial. For this one choice let the scalar span have dimension $1\le r\le R$ and put $K=r(r-1)/2$.

In a local coordinate $z$ take the determinant of derivatives of orders $0,\ldots,r-1$ of a basis of this span, times $(dz)^K$. It is a $K$-differential by the triangular chain rule. It is nonzero, since at an ordinary point one may choose independent germs with distinct vanishing orders by elimination, making the first determinant coefficient a nonzero Vandermonde times their leading coefficients. As in §2 a tensor power is single-valued, since local monodromy on the spanning channel lists is diagonal by rational powers and hence of finite order on the span. The total of the three local orders is at most $-2K$.

At each marked point keep the vacuum germ and complete it to a basis from that channel list. The sum of the intermediate weights in this basis is at least $(r-1)b$ by minimality. The table in §2 subtracts $2rb$ at each finite puncture, and differentiation costs at most $K$ at each of the three. Consequently

```math
            3(r-1)b-4rb-3K\le-2K .
```

This gives $b\ge-K/(r+3)$, implying (4) by monotonicity. The proof allows arbitrary multiplicities and dependencies after evaluation.

## 9. Verification scope

Run `python3 verify_all.py` from the workspace root. The standard-library program checks finite identities independently of VOA existence. In a gauge for the example of §3, put $\zeta=e(1/5)$, $u=-\zeta^2$, $P=1/d=d-1$. In the order $\mathbf1,X$ of intermediate labels, use

```math
    F^{XXX}_X=\begin{pmatrix}P&1\\P&-P\end{pmatrix},\qquad
    R^{XX}_{\mathbf1}=u^2,\quad R^{XX}_X=u .
```

Columns index the old channel, rows the new. All allowed scalar associators and unit braidings are one. Use projection to the unit for the cap and $d$ times inclusion for the cup. These are the Fibonacci data of [Davydov–Booker, §3](https://arxiv.org/abs/1103.3537) in this channel order and gauge. The program checks every simple-label pentagon and both hexagons over $\mathbb Z[\zeta]$, the triangles, twists, Hopf-link data and the weight obstruction.

It also checks the interval and congruence arithmetic, the mixed-channel order sum, the degree calculation of (4) up to evaluated dimension 64, the Kac labels for ranks 2 through 64, and the last extension for every quadratic twist with nondegenerate polarization and every dimension character on elementary abelian 2-groups of ranks 0 through 3. In that test the local labels are the orthogonal complement of $H$ modulo $\langle H\rangle$, and both twist and dimension sign must descend correctly. Three deliberately false inputs must fail. The sample ranges play no role in the proofs for unbounded rank. The program does not formalize VOA convergence, tensor-category structure theorems or extensions.
