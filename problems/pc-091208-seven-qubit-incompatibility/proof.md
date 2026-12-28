# OP-0035: the cube axes and body diagonals are the most incompatible seven binary qubit measurements

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Result: proved (computer-assisted).**

> **Theorem.** For all $`x_1,\dots,x_7\in\mathbb R^3`$, with $`L=\sum_i|x_i|`$ and
> $`M=\max_{s\in\{\pm1\}^7}|\sum_i s_ix_i|`$,
> $$3L\le(4+\sqrt3)\,M .$$
> Equality with $`M>0`$ holds only for the cube configuration, up to rotation, reflection, scaling, order and signs.
> Consequently
> $$\gamma(2,7)=\frac{3}{4+\sqrt3}=0.52337289\ldots$$

The proof has three parts.

1. An exact calculation at the cube gives $\gamma(2,7)\le 3/(4+\sqrt3)$ (section 2).
2. A local theorem covers an explicit neighbourhood of the cube. Its constants are checked in exact rational arithmetic (section 4).
3. A finite search covers all other directions. Each cell of the search has an explicit dual certificate (sections 3 and 5).

Parts 1 and 2 use exact arithmetic. Part 3 checks inequalities in IEEE-754 double precision, with a margin far above the rounding error. `verify_all.py` runs all three parts.

Notation: $\kappa=(4+\sqrt3)/3=1.91068360252\ldots$, $|\cdot|$ is the Euclidean norm.

## 1. Reduction to the vector inequality

This reduction is known: Bluhm et al. [2, Prop. 6.12] and Nechita and Laurent [3, Prop. 2.3]. It states

```math
\gamma(2,7)^{-1}=\max\{L(x): M(x)\le1\}.
```

So $\gamma(2,7)=1/\kappa$ is equivalent to $L\le\kappa M$ for all $x$, with equality attained. This proof uses the reduction as published.

## 2. The cube

Let $`Y_1,Y_2,Y_3`$ be the coordinate unit vectors. Let $`Y_4,\dots,Y_7`$ be $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$.
Put $`x_i^0=Y_i/\sqrt{27}`$, $`t_i=|x_i^0|`$ and $`u_i=x_i^0/t_i`$. So $t_i=1/\sqrt{27}$ for the axes and $t_i=1/3$ for the diagonals.

- The 128 signed sums give $M(x^0)=1$. The maximum is attained by exactly 16 antipodal pairs of sign vectors.
- $L(x^0)=(3+4\sqrt3)/\sqrt{27}=\kappa$.

Fix one $s$ from each active pair. Call this set $\mathcal A$ ($|\mathcal A|=16$). Let $`v_s=\sum_i s_ix_i^0`$, so $|v_s|=1$.
In 12 cases $v_s$ is a signed permutation of $(5,1,1)/\sqrt{27}$. In 4 cases it is $(\pm3,\pm3,\pm3)/\sqrt{27}$. Set

```math
p_s=\frac{2-\sqrt3}{4}\ \ \text{(type 5,1,1)},\qquad p_s=\frac{5\sqrt3-7}{6}\ \ \text{(type 3,3,3)}.
```

Then $`p_s>0`$, and exact arithmetic in $\mathbb Q(\sqrt3)$ gives

```math
\sum_{s\in\mathcal A}p_s=\kappa,\qquad \sum_{s\in\mathcal A}s_i\,p_sv_s=u_i\quad(i=1,\dots,7).\tag{1}
```

The operators $`G_{\pm s}=\frac{p_s}{2\kappa}(I\pm v_s\cdot\sigma)`$ are therefore a joint measurement of the seven cube measurements at $\eta=1/\kappa$.

## 3. The certificate for a cell of directions

Let $\Sigma$ be the 64 sign vectors with $s_1=+1$. A *cell* is a product $`K_1\times\dots\times K_7`$. Each $K_i$ is a closed convex cone in $\mathbb R^3$ with finitely many generators $a_{ik}$.

**Lemma 1.** Let $g_s\in\mathbb R^3$ $(s\in\Sigma)$ and $`D_i=\sum_s s_ig_s`$. Let $`m>0`$ satisfy $`\langle D_i,a_{ik}\rangle\ge m|a_{ik}|`$ for all $i,k$. If $`x_i\in K_i\cup(-K_i)`$ for all $i$, then

```math
L(x)\le \frac{\sum_s|g_s|}{m}\,M(x).
```

*Proof.* $L$ and $M$ do not change when a sign of $x_i$ changes. So let $`x_i=\sum_k\alpha_{ik}a_{ik}`$ with $\alpha_{ik}\ge0$. Then

```math
m|x_i|\le m\sum_k\alpha_{ik}|a_{ik}|\le\langle D_i,x_i\rangle .
```

Sum over $i$: $`mL\le\sum_i\langle D_i,x_i\rangle=\sum_s\langle g_s,\sum_is_ix_i\rangle\le M\sum_s|g_s|`$. $\square$

The vectors $g_s$ are arbitrary. Their origin does not matter. The loss of the bound is of second order in the cell size, and this makes the search finite in practice.

## 4. The local theorem at the cube

For unit vectors $`w=(w_1,\dots,w_7)`$ let

```math
E(w)=\sum_i t_i|w_i-u_i|^2=2\sum_i t_i(1-\langle w_i,u_i\rangle).
```

**Theorem 2.** Let $`x_i\in\mathbb R w_i`$ and $E(w)\le\varepsilon_0=1/2000$. Then $L(x)\le\kappa M(x)$. The inequality is strict for $x\neq0$, unless $w$ is a rotation of $u$.

*Proof.*

**Gauge.** $L$ and $M$ are invariant under rotations. Replace $w$ by $Rw$, where $R\in SO(3)$ maximizes $`\sum t_i\langle Rw_i,u_i\rangle`$. This does not increase $E$. The first-order condition is

```math
\sum_i t_i\,u_i\times w_i=0.\tag{2}
```

Let $`y_i=w_i-u_i`$ and $`|y|_T^2=\sum_it_i|y_i|^2=E`$. Since $`u_i\times u_i=0`$, $y$ lies in the 18-dimensional *gauge space* $`\mathcal G=\{y:\sum t_iu_i\times y_i=0\}`$.

**Split.** Write $`y_i=\eta_i-\nu_iu_i`$ with $`\eta_i\perp u_i`$ and $`\nu_i=1-\langle w_i,u_i\rangle\ge0`$. Both parts lie in $\mathcal G$. Also

```math
|\eta|_T^2\le E,\qquad \nu_i\le\frac{E}{2t_{\min}},\qquad \sum_i t_i\nu_i^2\le\max_i\nu_i\cdot\frac E2\le\frac{E^2}{4t_{\min}}\le1.3\,E^2 .
```

**Linear response.** The verifier constructs rational $3\times21$ matrices $A_s$ $(s\in\mathcal A)$ with

```math
\sum_{s\in\mathcal A}s_iA_sy=y_i\quad\text{for all }y\in\mathbb R^{21}.\tag{3}
```

Let $`h_s=A_sy`$ and $`g_s=p_sv_s+h_s`$. By (1) and (3), $`\sum_ss_ig_s=u_i+y_i=w_i`$. Since $`\langle w_i,w_i\rangle=1`$, Lemma 1 applies with $`a_i=w_i`$ and $m=1$. It gives $`L\le M\sum_s|g_s|`$.

**The parallel part.** By (3),

```math
\sum_s\langle v_s,h_s\rangle=\sum_i\langle x_i^0,\sum_ss_ih_s\rangle=\sum_it_i\langle u_i,y_i\rangle=-\frac E2 .\tag{4}
```

**Constants.** Let $`P_s=I-v_sv_s^T`$ and $`Q(y)=\sum_s|P_sA_sy|^2/p_s`$. The verifier proves the following by exact $LDL^T$ factorization of rational matrices. It uses rational lower bounds of $p_s$ and $t_i$. This is the safe direction.

- $`Q(y)\le0.52\,|y|_T^2`$ for tangent $y\in\mathcal G$ (dimension 11).
- $`Q(y)\le6.04\,|y|_T^2`$ for $y\in\mathcal G$ (dimension 18).
- $`|\langle v_s,A_sy\rangle|\le15\,p_s|y|_T`$ for $y\in\mathcal G$ and all $s\in\mathcal A$.

$\sqrt Q$ is a seminorm, so

```math
Q(y)\le\left(\sqrt{0.52\,E}+\sqrt{6.04\cdot1.3\,E^2}\right)^2=E\left(\sqrt{0.52}+\sqrt{6.04\cdot1.3\,E}\right)^2 .
```

**End.** Let $`r_s=p_s+\langle v_s,h_s\rangle`$. Then $`r_s\ge p_s(1-15\sqrt E)>0`$. From $\sqrt{r^2+q^2}\le r+q^2/(2r)$ and (4),
$$\sum_s|g_s|\le\sum_sr_s+\sum_s\frac{|P_sh_s|^2}{2r_s}\le\kappa-\frac E2+\frac{Q(y)}{2(1-15\sqrt E)}
\le\kappa-\frac E2\left[1-\frac{(\sqrt{0.52}+\sqrt{6.04\cdot1.3\,E})^2}{1-15\sqrt E}\right].$$
The bracket decreases in $E$. At $E=1/2000$ it is positive, because $`0.6143<0.6645`$ (checked with rational bounds). So $`\sum_s|g_s|\le\kappa`$, and the inequality is strict if $`E>0`$. If $E=0$, then $w=u$. $\square$

## 5. The search

### 5.1 Coordinates

A tuple of 7 lines through the origin represents the directions of $`x_1,\dots,x_7`$. For $x_i=0$, take any line.

**Frame.** Number the lines so that lines 1 and 2 have the smallest angle $\theta$ among all pairs. Rotate so that line 1 is $\mathbb Re_3$ and line 2 is spanned by $(\sin\theta,0,\cos\theta)$ with $0\le\theta\le\pi/2$.

**Range of $\theta$.** The 14 open spherical caps of radius $\theta/2$ around the points $\pm$ of the lines are disjoint. So $14(1-\cos\frac\theta2)/2\le1$. This gives $\cos\frac\theta2\ge\frac67$ and $`\cos\theta\ge\frac{23}{49}>\frac1{\sqrt5}`$. Two start cells for line 2 suffice: the cone of $(0,0,1),(1,0,1)$ and the cone of $(1,0,1),(1,0,\frac12)$.

**Lines 3 to 7.** The three faces $x=1$, $y=1$, $z=1$ of the cube $[-1,1]^3$ contain a representative of every line. Cut each face along both diagonals. This gives 12 triangles. The order of lines 3 to 7 is irrelevant, so a start cell is a multiset of five triangles.

**Mirror.** The reflection $y\mapsto-y$ fixes lines 1 and 2. It permutes the 12 triangles. Only one multiset from each mirror pair is kept. This leaves 4544 start cells.

**Bisection.** A right triangle $`(v_0;v_1,v_2)`$ is cut at the midpoint of its hypotenuse $`v_1v_2`$. An arc is cut at the midpoint of its chord. All vertices are dyadic rationals, and doubles store them exactly. If a triangle occurs $m$ times in a multiset, all $m$ copies are cut together. The children are the $m+1$ multisets with $e$ copies of one half and $m-e$ copies of the other. The children cover the parent.

### 5.2 Closed leaves

A cell is closed only for one of three reasons.

**(a) Angle.** For two cones let $c$ be the minimum of $|\cos|$ over pairs of generators, provided all these cosines have the same sign. Then $|\cos|\ge c$ holds for all pairs of nonzero vectors from the two cones. (Expand both vectors in generators and use the triangle inequality for the norms.) If $c$ exceeds the maximum of $\cos\theta$ in the cell for some pair other than (1,2), then lines 1 and 2 are not the closest pair. The cell contains no admissible tuple.

**(b) Certificate.** Lemma 1 holds with explicit doubles $g_s$ and $`\sum_s|g_s|/m<1.91068352252<\kappa`$.

**(c) Local.** For a rotation $R$ and an assignment of the seven lines to $`\pm u_1,\dots,\pm u_7`$, the maximum of $E$ over the cell is below $`0.00048<\varepsilon_0`$. The maximum is evaluated at the generators. This is valid: if $\langle a,u\rangle\ge c|a|$ for all generators $a$, with $`c>0`$, then it holds on the cone. Theorem 2 applies.

A heuristic interior-point solver proposes $g_s$. It is compiled separately and is not trusted. The splitting rule, and stored points that show that a cell cannot be closed, affect only the choice of splits. Splits are always valid.

### 5.3 Rounding

The checking code is compiled without fast-math and without contraction. The test (b) requires $`\sum|g_s|<100`$ and $`m>\frac12`$. Each computed quantity is a sum of at most 64 products of size at most 100. So all absolute errors are below $10^{-11}$, including those of the square roots. In accepted certificates the quantities are of order 1, and the errors are below $10^{-12}$. The margin in (b) is $8\cdot10^{-8}$. The margin in (a) is $10^{-12}$ on cosines, whose error is a few units of $2^{-53}$. The margin in (c) is $2\cdot10^{-5}$ on $E$. There $R$ is a product of three rotations and is orthogonal up to about $10^{-15}$.

### 5.4 Outcome

**Proposition 3.** The search terminates with every leaf closed.

| Quantity | Count |
|---|---|
| start cells | 4,544 |
| visited cells | 17,894,369 |
| split cells | 8,904,021 |
| leaves closed by (a) angle | 836,997 |
| leaves closed by (b) certificate | 8,152,054 |
| leaves closed by (c) local theorem | 1,297 |
| open leaves | 0 |

As a separate test of the covering, 5000 configurations were followed through the tree. They include random ones, ones with repeated lines, and ones near the cube. Each reached a closed leaf that contains it. None ended in a leaf of type (a), as the argument in (a) requires. In addition, 408 leaf certificates were checked again in exact rational arithmetic.

*Proof of the Theorem.* Let $x\in(\mathbb R^3)^7$. Its lines, in the frame of 5.1, lie in some leaf. This leaf is not of type (a). Type (b) gives $`L<\kappa M`$ for $x\ne0$. Type (c) gives $L\le\kappa M$ by Theorem 2. So $\max L/M\le\kappa$. Section 2 gives equality for the cube, and section 1 gives $\gamma(2,7)=1/\kappa$.

*Equality.* Let $L=\kappa M$ and $`M>0`$. Then the leaf has type (c), and Theorem 2 gives $w=u$ after a rotation (and possibly a reflection, from the mirror step). In Lemma 1 with $`g_s=p_sv_s`$ and $m=1$ all inequalities are equalities. So $`\sum_is_ix_i=Mv_s`$ for all 16 $s\in\mathcal A$. These sign vectors span $\mathbb R^7$ (exact rank check). So $x$ is unique for given $M$, and $x=Mx^0$. $\square$

### 5.5 Uniqueness of the measurements

**Corollary 4.** A seven-tuple of binary qubit measurements has threshold $3/(4+\sqrt3)$ only if it is the cube tuple, up to a unitary or antiunitary equivalence, the order of the settings and the names of the outcomes.

*Proof.* First let the measurements be sharp with Bloch axes $u'_i$. By [3, Lemma 2.7] there is $x$ with $M(x)\le1$ and $`\sum\langle u'_i,x_i\rangle=\kappa`$. Then $\kappa\le L(x)\le\kappa$. So $x$ is the cube configuration up to symmetry, and $x_i$ is parallel to $u'_i$ for all $i$.
Now let a measurement $k$ be unsharp. Let $B$ be the sharp tuple with the same Bloch directions (any direction for a zero Bloch vector). A six-tuple is a seven-tuple with one zero vector. The Theorem has no equality case with a zero vector, so $`\gamma(2,6)>\gamma(2,7)`$. If $B$ has threshold $\gamma(2,7)$, then [3, Lemma 2.5] gives a strictly larger threshold for the unsharp tuple. If $B$ has a larger threshold, the same lemma gives at least this larger threshold. $\square$

## 6. What is proved, and what is not

**Proved here.**

- $\gamma(2,7)=3/(4+\sqrt3)$. The conjecture in the problem statement is true.
- The extremal vector configuration, and the most incompatible seven-tuple of measurements, are unique up to symmetry.

**Dependence on computation.** Proposition 3 needs a computer. A human cannot check it by hand. The trusted parts are the C checking code (about 200 lines, included in `verify_all.py`), the C compiler and IEEE-754 arithmetic. The verifier re-checks a sample of the leaf certificates in exact rational arithmetic, but not all of them. The proof is not formalized in a proof assistant.

**Not addressed.**

- Measurements with three or more outcomes, or trace-weighted noise (PC-12419).
- Eight or more settings.

## 7. Comparison with the literature

- Bavaresco et al. [1] gave the numerical upper bound $0.5234$. The Theorem shows that this value is optimal to the digits given.
- Bluhm et al. [2] gave the signed-sum formulation used in section 1.
- Nechita and Laurent [3] solved four and six settings with cut-polytope certificates.
- Maley [4] proved $`\sqrt{2131/7875}=0.52019\ldots<\gamma(2,7)\le3/(4+\sqrt3)`$ and strict local optimality of the cube. Maley also reduced a possible better maximizer to 102 contact classes, and stated that the global threshold remained open. This statement about [4] relies on the problem text and on the abstract in the public record. The full text of [4] was not used.

The upper bound and local optimality are therefore not new. The new parts are the matching global lower bound $\gamma(2,7)\ge3/(4+\sqrt3)$, the explicit radius in Theorem 2, and global uniqueness. The present proof does not use the 102 classes.

## 8. How to check

```
python3 verify_all.py              # full check, single-threaded, a few minutes
python3 verify_all.py --part k/n   # every n-th start cell; the parts are independent
```

The verifier needs Python 3 (standard library) and a C compiler. Exit status 0 means that all checks passed. The counts of nodes can change slightly with the compiler or the CPU, because the untrusted solver changes. The result "SEARCH TREE CLOSED" must not change.

Negative controls in the verifier:

- a joint measurement with one weight changed by $10^{-6}$ is rejected;
- the local constants $0.50$ (instead of $0.52$) and $\varepsilon_0=1/1000$ are rejected;
- without Theorem 2 the cell of the cube never closes;
- the false bound $L\le1.9087M$ is not certified at the cube;
- certificates with one reversed vector $g_s$ are rejected in exact arithmetic.

## References

1. J. Bavaresco et al., *Most incompatible measurements for robust steering tests*, Phys. Rev. A **96**, 022110 (2017).
2. A. Bluhm et al., *Inclusion constants for free spectrahedra with applications to quantum incompatibility*, IMRN **2026** (23), rnag255; arXiv:2512.17706.
3. I. Nechita and M. Laurent, *Most incompatible dichotomic qubit measurements*, arXiv:2612.36545v1 (2026).
4. A. J. Maley, *Extremal Binary Qubit Measurements*, Zenodo, doi:10.5281/zenodo.25576216 (2026).
