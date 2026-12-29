# Quadratic repulsion for local two-eigenvector areas in Gaussian block bands

**Partial result for [Physics Commons PC-15658](https://openrsi.foundation/openrsi-physics/commons/p/PC-015658/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

Write $m=W^3$, $N=mL^3$, $L\ge3$, and $d_0=1/[m(1+6\gamma^2)]$. The Hermitian matrix has independent real diagonal entries of law $\mathcal N(0,d_0)$. Above the diagonal the independent circular Gaussians have variance $\mathbb E|H_{ab}|^2$ equal to $d_0$ inside a block, $\gamma^2d_0$ across a face, and zero elsewhere. The blocks form the periodic cubic lattice. Throughout, $W$ and $\gamma>0$ are **fixed**. Constants may depend on them. There is no growth condition on $W$.

Let $\mathcal E$ be the set of unordered off-diagonal pairs of positive variance, with $M_{\mathcal E}=N(7m-1)/2$. Use normalized eigenvectors $u_j$ and eigenvalues $\lambda_j$. For $e=\{a,b\}\in\mathcal E$ put
$$
 A_e(i,j)=|u_i(a)u_j(b)-u_i(b)u_j(a)|^2,\qquad
 Z_{ij}=\frac{\binom N2}{M_{\mathcal E}}\sum_{e\in\mathcal E}A_e(i,j).
$$
These are squared areas of two-coordinate projections. By Cauchy–Binet the sum of $A_e$ over **all** coordinate pairs is one. Thus $Z$ has mean one for a Haar orthonormal pair. Also $\sum_{i<j}Z_{ij}=\binom N2$ identically, by applying the same identity to two rows. The weight measures how much of the area sits on the pairs where the matrix actually has independent complex randomness.

**Theorem 1.** For every $e\in\mathcal E$ the ordered pair measure
$$
 \mathbb E\sum_{i\ne j} A_e(i,j)\,\delta_{(\lambda_i,\lambda_j)}
$$
has a density $R_e$. A version satisfies, for $x\ne y$,
$$
 0\le R_e(x,y)\le C\min\{1,N^2|x-y|^2\}.                                      \tag{1}
$$
For fixed finite volume and any real $x$, the coefficient
$$
 \lim_{\delta\downarrow0}\delta^{-2}R_e(x,x+\delta)
 = \pi\,\mathbb E\!\left[f_e(D(x))\det D'(x)\right]\in(0,CN^2]                   \tag{2}
$$
is strictly positive. Here $f_e$ is the density of the $2\times2$ principal matrix and $D$ is the real Schur complement parameter defined below. Moreover for every compact energy interval $K_0$ there are positive constants $c_0,c_1$ independent of volume such that
$$
 R_e(x,y)\ge c_1|x-y|^2\qquad (x,y\in K_0,\quad 0<|x-y|\le c_0/N).             \tag{2a}
$$
The coefficients in the lower and upper estimates differ by a factor of order $N^2$. In particular there is no claim of a positive uniform lower bound after dividing the coefficient in (2) by $N^2$.

**Consequence for the card.** Fix an energy as in the question, put $\rho=\rho_W(E)>0$ and $\xi_j=N\rho(\lambda_j-E)$. The density of $\mathbb E\sum_{i\ne j}Z_{ij}\delta_{(\xi_i,\xi_j)}$ is at most
$$
 C_\rho\min(1,|s-t|^2),                                                         \tag{3}
$$
by summing (1) and multiplying by $(N\rho)^{-2}$. For every interval $I$ of unfolded length $\ell\le1$ and $a>0$,
$$
 \mathbb E\!\sum_{\xi_i,\xi_j\in I,\ i\ne j} Z_{ij}
 \le C_\rho\ell^4/6,\qquad
 \mathbb P(\exists i\ne j:\ \xi_i,\xi_j\in I,\ Z_{ij}\ge a)
 \le C_\rho\ell^4/(12a).                                                       \tag{4}
$$
The first factor follows by integrating $(s-t)^2$, and the second uses both orderings. For any bounded interval $K$, $0<r\le1$, $0\le p<3$,
$$
 \mathbb E\!\sum_{\xi_i\in K,\ 0<|\xi_i-\xi_j|\le r}
 \frac{Z_{ij}}{|\xi_i-\xi_j|^p}\le \frac{2C_\rho |K|}{3-p}\,r^{3-p}.           \tag{5}
$$
At $p\ge3$ the left side is infinite already at each fixed volume for $|K|>0$, by (2) and Tonelli's theorem.

In particular a subsequential excess of close pairs must be carried by pairs of small area. For example, if the unweighted expected ordered count in $I$ is at least $c\ell^2$, then the pair-count-weighted mean of $Z$ there is at most $C_\rho\ell^2/(6c)$. Conversely a positive lower bound on that mean would transfer the fourth-power estimate to the unweighted count. The proof does not supply such a bound. Even unweighted quadratic repulsion would leave the full sine kernel undetermined.

### Relation to previous estimates

[Bulk universality for growing bandwidth, Theorems 2.1, 2.3 and 2.4](https://arxiv.org/pdf/2507.20274) uses a power of the volume as a lower bound on bandwidth. The errors involving negative powers of $W$ in the eigenvector estimates need not vanish here. See also the discussion of bandwidth in [the two-dimensional work, §1](https://arxiv.org/abs/2609.24426). [Block Gaussian counting estimates](https://arxiv.org/abs/1608.02922) control the probability of two or more levels by a constant times $(N|I_{\rm physical}|)^2$. [Determinant spectral averaging](https://arxiv.org/abs/math-ph/0604033) and [higher-order resolvent correlation estimates](https://arxiv.org/abs/math-ph/0703058) provide the natural starting point for a local determinant. Indeed, with $P$ the two-row coordinate projection onto $e$,
$$
 \det(P\mathbf1_B(H)P^*)=\sum_{i<j:\lambda_i,\lambda_j\in B}A_e(i,j).
$$
Ordinary determinant averaging gives $O(|B|^2)$ for its expectation. Equation (1) gives $O(N^2|B|^4)$ for small intervals, and controls separate energies as well. The main extra step is a deterministic two-energy estimate in Section 5. It deals with a pole between the two energies without any assumption on eigenvector spreading. The proof uses only the two-site Gaussian law and independent diagonal randomness for the upper bound, so the mechanism is independent of the spatial dimension.

## 2. Two-site spectral averaging at distinct real energies

Move the coordinates in $e$ to the front. Write
$$
 H(V)=\begin{pmatrix}V&B^*\\ B&C\end{pmatrix},\qquad
 D(t)=tI+B^*(C-t)^{-1}B,\qquad D'(t)=I+B^*(C-t)^{-2}B.                        \tag{6}
$$
In (6), $C$ denotes the complementary matrix. In estimates, a scalar $C$ on the right denotes a constant that may change from line to line. Use Lebesgue measure $dV=du\,dv\,d\Re z\,d\Im z$ for $V=\left(\begin{smallmatrix}u&z\\\bar z&v\end{smallmatrix}\right)$. Conditional on $B,C$, the density $f_e$ of $V$ is independent of them. If $d_e=\mathbb E|H_{ab}|^2$, it equals
$$
 (2\pi^2 d_0d_e)^{-1}\exp[-(u^2+v^2)/(2d_0)-|z|^2/d_e].
$$
In particular, with an unnormalized reference density,
$$
 f_e(V)\le C\,g(V),\qquad g(V)=\det(I+V^2)^{-2}.                              \tag{7}
$$
All fixed real energies avoid the spectrum of the complementary matrix almost surely, by its independent diagonals. Simplicity holds almost surely by the discriminant polynomial, as seen by setting the off-diagonals to zero and choosing distinct diagonals.

For $x<y$ let $X=D(x)$, $Y=D(y)$, $\Delta=Y-X$. Write $\nu$ for uniform probability on complex lines in $\mathbb C^2$, represented by unit columns $a$ up to phase. The conditional density of the ordered pair measure is
$$
 r(x,y)=\pi \int t_a^2 f_e(X+t_a aa^*)\,d\nu(a),
 \qquad t_a=(a^*\Delta^{-1}a)^{-1}.                                          \tag{8}
$$
The integrand at a zero denominator can be set to zero. In the random model $\Delta$ is invertible almost surely at each fixed pair, since clearing denominators gives a nonzero polynomial, as seen at $B=0$. For fixed $B,C$ outside the poles, exceptional energy pairs have zero Lebesgue measure by the rational dependence and strict increase on each pole-free interval. We use $R_e=\mathbb E r$ for $x<y$ and reflect for $x>y$.

**Derivation.** At an eigenvalue $x$ off the poles, parametrize $V=X+t aa^*$ with $w$ a unit vector orthogonal to $a$. Then $Pu_i=w/(w^*D'(x)w)^{1/2}$ up to phase, by solving the complementary equation. The volume element in these coordinates, counting each first eigenvalue once, is
$$
 \pi t^2(w^*D'(x)w)\,dx\,dt\,d\nu(a).
$$
In the basis $(a,w)$ the lower diagonal differential is $(w^*D'w)\,dx$, the upper diagonal has unit $dt$ coefficient, and the two off-diagonal differentials from line motion have Jacobian $t^2$. In the line chart $(1,z)$ the probability element is $d^2z/[\pi(1+|z|^2)^2]$ at general $z$, so the factor at the origin is $\pi$. This change of variables is applied with multiplicity on the simple sheets. The sets $t=0$ and multiple eigenvalues contribute zero. Conditional poles with nonzero projected mass contribute zero as well by one-coordinate spectral averaging at each fixed pole (proved in Section 4). Zero projected mass gives zero weight.

Holding $x,a$ fixed and varying $t$, the derivative of a second simple eigenvalue is $|a^*Pu_j|^2$ by differentiation. The area $A_e(i,j)$ is exactly this derivative divided by $w^*D'(x)w$. Thus the one-dimensional change of variables from $t$ to the second energy cancels the remaining factors. Flat branches have zero weight. For a prescribed $y$ there is at most one admissible $t$, since $\det(t aa^*-\Delta)=\det\Delta(1-t a^*\Delta^{-1}a)$. When the denominator in (8) is nonzero, the root gives a one-dimensional kernel spanned by $\Delta^{-1}a$, on which $a^*$ is nonzero. Hence it gives exactly one simple second eigenvalue with positive derivative. At a zero denominator there is no finite root. These changes of variables apply to nonnegative tests by the area formula. Equivalently, the ordered eigenvalue branches are Lipschitz in $t$ and monotone, and exceptional null sets of $t$ have null images. This proves (8).

## 3. A bounded angular integral and changes of coordinates

Put $A_X=(I+X^2)^{1/2}$ and
$$
 Q=A_X\Delta^{-1}A_X+X,\qquad
 J(X,Y)=\int\frac{d\nu(b)}{1+(b^*Qb)^2}.
$$
We claim
$$
 r(x,y)\le C J(X,Y),\qquad J(X,Y)\le1.                                       \tag{9}
$$
Indeed let $r_0=a^*\Delta^{-1}a$, $z=a^*(X+iI)^{-1}a$. The determinant lemma gives
$$
 t_a^2 g(X+t_a aa^*)=\frac{r_0^2}{\det(I+X^2)^2|r_0+z|^4}.
$$
Since $|\Re z|\le\|X\|\,|\Im z|$, we have $r_0^2\le(1+\|X\|^2)|r_0+z|^2$. Substitute $a=A_X b/\|A_Xb\|$. The measure changes by the factor $\det(A_X^2)/\|A_Xb\|^4$, as follows by diagonalizing $A_X$ and using that the squared first component is uniform on $[0,1]$ with independent uniform relative phase. Now $r_0+z=(b^*Qb-i)/\|A_Xb\|^2$. The leftover factor $(1+\|X\|^2)/\det(I+X^2)$ is at most one, proving (9).

We will also use
$$
 \mathcal T(t)=\frac{\det D'(t)}{\det(I+D(t)^2)}.                             \tag{10}
$$
For any Hermitian $V_0$ let $A_0=(I+V_0^2)^{1/2}$ and change coordinates to
$$
 F(t)=-V_0+A_0(V_0-D(t))^{-1}A_0
     =-V_0+A_0P(H(V_0)-t)^{-1}P^*A_0.                                        \tag{11}
$$
Both $J(D(x),D(y))=J(F(x),F(y))$ and $\mathcal T=\det F'/\det(I+F^2)$ hold wherever defined. To see the first identity set $S(X)=(X-iI)(X+iI)^{-1}$. Then
$$
 2i(S(X)^*S(Y)-I)^{-1}+iI=(X+iI)\Delta^{-1}(X-iI)+X,
$$
unitarily similar to $Q$. The relation
$$
 A_0(F\pm iI)A_0^{-1}=(V_0\mp iI)(D\pm iI)(V_0-D)^{-1}
$$
shows that $S(F)$ is $S(D)$ multiplied on the left and right by fixed unitaries. This preserves the spectrum in the preceding formula, hence $J$. For (10), differentiation and taking determinants give
$$
 \det F'=\frac{\det(A_0)^2\det D'}{\det(V_0-D)^2},\qquad
 \det(I+F^2)=\frac{\det(A_0)^2\det(I+D^2)}{\det(V_0-D)^2}.
$$
The same transformation preserves $g(V)dV$. Indeed the real Jacobian of $U\mapsto LUL^*$ on two-by-two Hermitian matrices is $|\det L|^4$ by singular values. Here the derivative uses $L=A_0(V_0-D)^{-1}$. Consequently
$$
 V'=V_0-A_0(T+V_0)^{-1}A_0\quad\Longrightarrow\quad g(V')dV'=g(T)dT,           \tag{12}
$$
using the inverse transformation. These changes are bijective away from null determinant sets.

For later use, if $\|X\|\le M$, then
$$
 J(X,Y)\le12(1+M)s_{\min}(\Delta),\qquad
 J(X,Y)\le24(1+M)^2\det\Delta\quad(\Delta>0).                                  \tag{13}
$$
Here $s_{\min}$ denotes the least singular value. Indeed $J$ is the uniform average of $(1+u^2)^{-1}$ between the two eigenvalues of $Q$, interpreted by continuity at equal endpoints. For $q=\|Q\|\ge2$, an interval of length at least $q/2$ gives at most $2\pi/q$, and a shorter one at most $4/q^2$. Hence $J\le12/(1+q)$ in all cases. Since $\|\Delta^{-1}\|\le q+M$, this proves the first bound. When $\Delta>0$ and $\|\Delta\|\ge1/[2(1+M)]$ it gives the second. Otherwise $Q\ge A_X\Delta^{-1}A_X/2>0$. The uniform average of $u^{-2}$ between its eigenvalues is $1/\det Q\le4\det\Delta$, proving (13).

## 4. Averaging estimates used in the proof

Let $n_U(V)$ count eigenvalues of $H(V)$ in an interval $U$. Put
$$
 p_U(B,C)=\int \mathbf1_{\{n_U(V)\ge2\}}\,g(V)\,dV .
$$
We need the two estimates
$$
 \mathbb E p_U\le C N^2 |U|^2,\qquad
 \mathbb E\mathcal T(t)\le C N^2.                                              \tag{14}
$$
The expectation in both is over $B,C$. We give details, including the use of the reference density.

For a Hermitian matrix with variable real diagonal $v$, the corresponding diagonal resolvent at a nonreal upper-half-plane parameter is $(v-z_0)^{-1}$ with $\Im z_0>0$ independent of $v$. Integrating its imaginary part over $v$ gives $\pi$. Integrating over energy and taking the boundary limit by positivity shows that a bounded diagonal density gives expected diagonal spectral mass at most its supremum times interval length. This also proves the fixed-point assertion in Section 2.

For two variable diagonals the corresponding two-row principal block of the inverse of a matrix with strictly negative imaginary part has the form $(\operatorname{diag}(u,v)-Z)^{-1}$ with $Y_0=\Im Z>0$ independent of $u,v$, by Schur complementation. Here $\Im Z=(Z-Z^*)/(2i)$. Then
$$
 \int_{\mathbb R^2}\det\Im(\operatorname{diag}(u,v)-Z)^{-1}\,du\,dv
 =\int_{\mathbb R^2}\frac{\det Y_0}{|\det(\operatorname{diag}(u,v)-Z)|^2}\,du\,dv
 \le\pi^2.                                                                    \tag{15}
$$
Indeed, integrating $u$ gives $\pi\det Y_0/(w^*Y_0w)$ with $w=(v-Z_{22},Z_{21})^{\mathsf T}$. This follows by multiplying $\operatorname{diag}(u,v)-Z$ into $w$. Completing the square gives
$$
 w^*Y_0w= (Y_0)_{11}|v-Z_{22}+(Y_0)_{12}Z_{21}/(Y_0)_{11}|^2+
              \det Y_0\,|Z_{21}|^2/(Y_0)_{11}.
$$
We will use this square in Section 6. For (15) minimize $w^*Y_0 w$ over its second component. This gives at least $(\det Y_0)/(Y_0)_{22}\,|v-Z_{22}|^2$, which integrates to the stated bound on the reciprocal times $\pi\det Y_0$.

The density $g$ has finite mass, and taking the supremum in either or both of $u,v$ leaves an integrable function of the remaining coordinates. In fact
$$
 \det(I+V^2)=
 (1+u^2)\left[(v-u|z|^2/(1+u^2))^2+
                   (1+|z|^2/(1+u^2))^2\right].
$$
Integrating $v$ or taking the supremum of $g$ over $v$ and then integrating $z$ gives a constant times $(1+u^2)^{-1}$. For both suprema use $\det(I+V^2)\ge1+2|z|^2$. Combined with the other independent Gaussian diagonals these facts allow (15) for every pair of sites with a uniform constant in the measure defining $\mathbb E p_U$.

For a positive matrix $G$ let $e_2(G)$ denote the sum of its two-row principal minors, also the second elementary symmetric function of its eigenvalues. Take $s$ the center of $U$, $\eta=|U|/2>0$. Spectral calculus gives $\mathbf1_U(H)\le2\eta\Im(H-s-i\eta)^{-1}$. Since $e_2$ is increasing on positive matrices by eigenvalue monotonicity, $\binom{n_U}2$ is bounded by $(2\eta)^2$ times the corresponding $e_2$ of the imaginary part. Summing (15) proves the first estimate of (14).

For the second, use the rank-two absorption $H(V)-t-iP^*P$. Schur complementation, or the imaginary part of the inverse identity, gives
$$
 e_2\big(\Im(H(V)-t-iP^*P)^{-1}\big)
       =\frac{\det D'(t)}{\det(I+(V-D(t))^2)}.                                \tag{16}
$$
Indeed the imaginary part is $LL^*$ where $L=(H(V)-t-iP^*P)^{-1}P^*$, and $L$ is the vertical stack of $I$ and $-(C-t)^{-1}B$ times $(V-D(t)-iI)^{-1}$. Thus $e_2=\det(L^*L)$. On $\|V\|\le1$ the denominator in (16) is at most $16\det(I+D(t)^2)$, by factoring out $-D(t)-iI$ and using its inverse norm at most one. Average over an independent $V$ of the original Gaussian law, which gives this ball fixed positive probability. Add $-i\epsilon I$ to the absorbed matrix, apply (15) and sum, then use Fatou as $\epsilon\downarrow0$. The required inverses at zero extra absorption exist almost surely by (6). This proves (14).

## 5. The deterministic two-energy estimate

Fix $x<y$, write $\delta=y-x$, $I=[x,y]$ and $U=[x-4\delta,y+4\delta]$. We prove, for almost every environment $B,C$,
$$
 J(X,Y)\le C\left[
 p_U(B,C)+\delta^2\sqrt{\mathcal T(x)\mathcal T(y)}
                  +\delta\int_I\mathcal T(t)\,dt\right].                      \tag{17}
$$
All constants here are numerical. The integral may ignore poles, a finite set. In particular the estimate avoids any inverse distance to the spectrum of $C$.

### 5.1 Choosing a reference matrix

Use the box where the four real coordinates of $V_0$ lie in $[-1,1]$, with normalized uniform probability. There $\|V_0\|\le3$ and $g(V_0)\ge10^{-4}$. At each of $x,(x+y)/2,y$, the probability that $V_0-D(t)$ has an eigenvalue in $[-1/16,1/16]$ is at most $1/8$ by one-coordinate averaging of the two diagonal masses. Thus at least $5/8$ of the box gives
$$
 \|F(t)\|\le 3+10\cdot16\le M,\qquad M=200,                                  \tag{18}
$$
at the three points. We discard null sets of nonsimple spectra and coincidences with the finitely many endpoints used below, permissible by Fubini and the diagonal laws. Either $p_U\ge10^{-3}$ and (17) follows from $J\le1$, or we can choose such a $V_0$ with $n_U(V_0)\le1$. Fix this choice.

By (11), $F$ is a constant plus a sum of positive semidefinite residues divided by $\lambda-t$. If it has no pole in $I$, then $\Delta_F=F(y)-F(x)>0$ by monotonicity and invertibility of the difference. Also
$$
 |\det\Delta_F|\le\delta^2\sqrt{\det F'(x)\det F'(y)}.                         \tag{19}
$$
In fact $\Delta_F/\delta=L_x^* L_y$ for $L_t=(H(V_0)-t)^{-1}P^*A_0$, and $L_t^*L_t=F'(t)$. Apply Cauchy–Schwarz to the two columns in the exterior square, or expand by Cauchy–Binet. Equations (13), (18), (19) and invariance from Section 3 give the middle term of (17).

### 5.2 A single pole

Suppose there is a pole $s\in(x,y)$. It is simple and all other poles lie outside $U$. Write
$$
 F(t)=R(t)+\frac{\kappa vv^*}{s-t},\qquad
 K=R(y)-R(x),\quad k=v^*Kv,\quad h=w^*Kw,                                    \tag{20}
$$
with $\kappa>0$, $v,w$ orthonormal. Here $K\ge0$. For $t\in I$,
$$
 \frac{K}{2\delta}\le R'(t)\le\frac{2K}{\delta},
$$
and for $t\in I_*=[x-2\delta,y+2\delta]$ we have $R'(t)\le16K/\delta$. These inequalities hold term by term by comparing the squared inverse distances to a pole outside $U$ with their average on $I$. The relevant distance ratios are bounded by $5/4$ on $I$ and $7/2$ on $I_*$.

One half of $I$ with endpoints among the three grid points avoids the pole. Its increment is positive, has norm at most $2M$, and dominates both $K/4$ and $\kappa vv^*/(2\delta)$ by (20). Therefore
$$
 \|K\|\le8M,\quad \kappa\le4M\delta,\quad
 \sup_I\|R\|\le17M,\quad
 \kappa/(s-x),\ \kappa/(y-s)\le18M.                                          \tag{21}
$$
For the third estimate start at the farther endpoint, where the pole term is bounded by $8M$, and use monotonicity of $R$.

We first bound the entire perpendicular increment by an integrated determinant,
$$
 h\le C\delta\int_I\mathcal T(t)\,dt.                                         \tag{22}
$$
Indeed, put $r_*=\kappa/(40M)$. The interval $[s+r_*,s+2r_*]$ lies in $I$ by (21), and $\|F\|\le57M$ there. Expanding the determinant in the $(v,w)$ basis gives
$$
 \det F'(t)\ge\frac{\kappa}{(s-t)^2}\frac{h}{2\delta}.
$$
The integral of $\kappa/(s-t)^2$ on this subinterval is $20M$. Use (10) in the $F$ coordinates to obtain (22).

Now $\Delta_F=K-bvv^*$ with $b=\kappa[(s-x)^{-1}+(y-s)^{-1}]$. If $h\ge k$, then $\|\Delta_F w\|\le\sqrt{kh+h^2}\le\sqrt2\,h$. If $b\ge2k$, the least eigenvalue is at most $-b/2$ and $|\det\Delta_F|\le bh$, so $s_{\min}(\Delta_F)\le2h$. In either case (13) and (22) suffice.

### 5.3 When the pole nearly cancels the parallel increment

It remains to handle $h<k$ and $b<2k$. The off-diagonal of $K$ can have size $\sqrt{kh}$, so the preceding perpendicular bound alone would lose a power. We show $p_U\ge c k$.

Since $b\ge4\kappa/\delta$, we have $\kappa\le k\delta/2$. Write $t_-=x-2\delta$, $t_+=y+2\delta$, $F_\pm=F(t_\pm)$. Monotonicity of $R$ yields
$$
 F_+-F_-\ \ge K-(k/2)vv^*,\qquad \|F_-\|\le 275 M.                           \tag{23}
$$
For the norm, start at $x$ in (21), use the derivative bound on $I_*$ over length $2\delta$ and add at most $\kappa/(2\delta)$. For any unit vector $a$ with $|v^*a|^2\ge63/64$,
$$
 a^*Ka\ge\left(|v^*a|\sqrt k-|w^*a|\sqrt h\right)^2
       \ge k(\sqrt{63}-1)^2/64>5k/8,
$$
by the triangle inequality for $K^{1/2}$. Thus $a^*(F_+-F_-)a>k/8$.

Consider $T=F_-+B_1$ with $B_1$ positive, its smaller eigenvalue in $[k/32,k/16]$, its corresponding line in that cone, and its larger eigenvalue in $[16M,24M]$. Then $T-F_->0$ and $T-F_+$ has a negative direction. This set has Lebesgue measure at least $c k$ by the two-by-two eigenvalue Jacobian $\pi(\lambda_2-\lambda_1)^2\,d\lambda_1d\lambda_2\,d\nu$ for ordered eigenvalues, as computed in Section 2 with $X=xI$. The line probability is $1/64$, $k\le8M$, and $\|T\|\le299M$, so its $g$-mass is at least $c' k$.

For $V'$ given by (12), compare the two Schur complements of
$$
 \begin{pmatrix}
 H(V_0)-t & P^*A_0\\ A_0P&T+V_0
 \end{pmatrix}.
$$
Eliminating the upper block gives $T-F(t)$ and eliminating the lower gives $H(V')-t$. Subtracting negative inertias at $t_-$ from those at $t_+$ gives, off null sets,
$$
 n_{I_*}(V')=n_{I_*}(V_0)+n_-(T-F_+)-n_-(T-F_-)\ge2.
$$
The reference matrix already has the pole in $I_*$. Equation (12) proves $p_U\ge c' k$. Finally $\|\Delta_F w\|\le\sqrt{kh+h^2}\le\sqrt2\,k$, so (13) proves (17) in the last case.

For an explicit constant in (17), write
$$
 c_*=\frac{3(16M-8M/16)^2(1/16-1/32)(8M)}
               {64(1+(299M)^2)^4}.
$$
The volume calculation gives $p_U\ge c_*k$ in Section 5.3. One may take the maximum of
$$
 10^3,\quad 24(1+M)^2(1+M^2)^2,\quad
 \frac{24(1+M)(1+(57M)^2)^2}{10M},\quad \frac{24(1+M)}{c_*}
$$
for the four cases of (17). This maximum is below $10^{46}$. No optimization is intended. Taking expectations in (17), using (14), Cauchy–Schwarz and Tonelli, gives $\mathbb E J\le C N^2\delta^2$. Together with (9) this proves (1).

## 6. Sharpness at fixed volume

We prove (2), retaining the order of limits. First,
$$
 \mathbb E p_{[x-4\delta,x+5\delta]}=o(\delta^2)\qquad
        (\delta\downarrow0,\ N\ \text{fixed}).                               \tag{24}
$$
Here connectivity and the continuous edge laws matter. In the proof of (14) use each pair of variable diagonal entries in turn, now with spectral parameter $x+\delta/2+i\,9\delta/2$. Conditional on the remaining variables the matrix $Z$ in (15) tends to a Hermitian matrix $Z^0$. Almost surely $Z^0_{21}\ne0$. Indeed the complementary inverse at $x$ exists by diagonal continuity. The off-diagonal Schur entry, after clearing the determinant, is a nonzero polynomial in the other variables. To check this, keep just a simple path between the two vertices, set its couplings to one, and choose all complementary diagonals equal to $x+4$. The path interior is invertible after the energy shift and its end-to-end inverse entry is nonzero by the cofactor formula. For a single edge the direct term suffices. The laws used for (24) are absolutely continuous on all allowed coordinates.

For clarity, the integral in (15) actually tends to zero. In the completed square there, write $a_0=(Y_0)_{11}$ and $d=\det Y_0$. Dropping the square of the imaginary part of the shifted variable and integrating the resulting real Lorentzian bounds (15) by
$$
 \frac{\pi^2\sqrt d}{|Z_{21}|}.
$$
Now $Y_0\to0$ and $Z_{21}\to Z^0_{21}\ne0$. Use the uniform $\pi^2$ bound and the integrable density suprema of Section 4 for dominated convergence. There are finitely many pairs, proving (24).

For fixed $N$, $\mathcal T(t)$ is continuous in $L^1$ at $x$. Almost sure continuity there follows from (6). To see continuity of expectations, translate $C=C_1+(t-x)I$ in the integral. The derivative in (6) then stays fixed at its $C_1,x$ value, while $D$ changes by $(t-x)I$. For $|t-x|\le1$ the determinant denominator changes by at most a factor $16$ in either direction, as in (16). Each translated Gaussian diagonal density is bounded by a constant times a Gaussian of twice its variance. Their product costs a finite volume-dependent constant. The resulting majorant is integrable by the same proof of (14) with the enlarged variances. This proves convergence of expectations and hence $L^1$ convergence by nonnegativity and almost sure continuity.

Divide (17) by $\delta^2$. The first term tends to zero in $L^1$ by (24). The second and third terms after division converge in $L^1$ to $\mathcal T(x)$, using the preceding continuity and $|\sqrt u-\sqrt v|^2\le|u-v|$. Thus (9) and (17) give uniform integrability of $r(x,x+\delta)/\delta^2$ along every sequence $\delta\downarrow0$. Pointwise in an environment avoiding $x$, $\Delta/\delta\to D'(x)>0$. In (8) this gives, uniformly in $a$,
$$
 t_a/\delta\longrightarrow (a^*D'(x)^{-1}a)^{-1}.
$$
The integral of the square of the right side is $\det D'(x)$ by the same uniform-component calculation as in (13). Passing to expectations proves (2). Strict positivity follows from the full positive Gaussian density and $D'(x)\ge I$. This is a fixed-volume coalescence statement. Neither (24) nor the last continuity argument gives the uniform lower estimate that would be needed to control the large-volume limit from below.

## 7. A lower estimate and consequences for subsequential limits

### 7.1 Uniform boundedness with positive probability

The following observation uses the fixed number of neighbors. It applies to (6) with either one or two coordinates removed. Let $S$ be the union of the allowed supports of the columns of $B$ inside the remaining coordinates. Then $|S|\le14m$. Let $d_\infty=(2\pi d_0)^{-1/2}$ be the diagonal density supremum. For any fixed $t$ we have
$$
 \mathbb P\big(\|[(C-t)^{-1}]_{SS}\|>1/\epsilon\big)
 \le 2\epsilon |S|d_\infty .
$$
Indeed this compression is the inverse of the Schur complement onto $S$. Conditional on all entries except the diagonals in $S$, that complement is a fixed Hermitian matrix plus the independent Gaussian diagonals. Apply one-coordinate averaging to its eigenvalue count in $[-\epsilon,\epsilon]$. An empty support contributes zero. Also $\mathbb E\|B\|_{\rm HS}^2\le2$ by the row variance sum.

Take $\epsilon=(224m d_\infty)^{-1}$, $c_0=1/(8d_\infty)$. For $x<y$ as in (2a) exclude the following events.

* $\|B\|_{\rm HS}^2>16$, of probability at most $1/8$.
* Either endpoint compression exceeds $1/\epsilon$, of total probability at most $1/4$.
* $C$ has a level in $[x,y]$, of probability at most $Nd_\infty(y-x)\le1/8$.

On the remaining event of probability at least $1/2$, both $D(x),D(y)$ have norm at most $M_0=\sup_{K_0}|t|+16/\epsilon$, and $\Delta\ge(y-x)I$ by integrating (6) across the pole-free interval. Therefore $y-x\le t_a\le 2M_0$ for every line. Equation (8) proves (2a) with $c_1$ equal to $\pi/2$ times the minimum of the two possible Gaussian densities on $\|V\|\le3M_0$. This minimum is positive.

The one-coordinate version gives a related **unweighted** fact. The mean empirical probability measure $N^{-1}\mathbb E\sum_j\delta_{\lambda_j}$ has a density bounded above by $d_\infty$ and below by a positive constant on $K_0$, uniformly in volume. For coordinate $a$, use the scalar $D$ of (6) after removing that coordinate. The conditional expected spectral mass density there is $\varphi_{d_0}(D(t))$, where $\varphi_{d_0}$ is the centered real Gaussian density of variance $d_0$. In fact a root of the diagonal equation $V=D(t)$ has squared coordinate $1/D'(t)$, canceling the Jacobian. The preceding support estimate for just one endpoint bounds $|D(t)|$ by $M_0$ with probability at least $1/2$. Average over the coordinates. This proves uniform positivity, without identifying the pointwise limit of these finite-volume densities.

### 7.2 A constraint on every microscopic limit

We give a formulation that does not assume convergence or uniform integrability of the marks $Z_{ij}$. At fixed $E,\rho$ as above, every volume sequence tending to infinity admits a subsequence for which

* the unfolded process converges in law locally to a simple stationary point process of finite positive intensity, with convergence of all factorial moment measures on continuous compactly supported tests,
* the measures $\mu_L=\mathbb E\sum_{i\ne j}\delta_{(\xi_i,\xi_j,Z_{ij})}$ converge vaguely on $\mathbb R^2\times[0,\infty)$ to a measure $\mu$ invariant under common translations of the two energies. Its projection is the second factorial moment measure $\alpha_2$ of the limiting process.

If $\overline Z(s,t)$ denotes the conditional mean of the mark under $\mu$ given the energy pair, then as measures
$$
 \overline Z(s,t)\,\alpha_2(ds\,dt)\ \le\ C_\rho\min(1,|s-t|^2)\,ds\,dt.       \tag{25}
$$
For example, for a Poisson subsequential limit of intensity $\theta>0$, the conditional mean at almost every pair would be bounded by $C_\rho|s-t|^2/\theta^2$. A uniform positive conditional mean instead forces quadratic suppression of the ordinary limiting pair measure wherever that lower bound holds.

**Proof.** For any physical interval $B_0$ and integer $j\ge1$, the count $n$ satisfies $\mathbb E(n)_j\le (Nd_\infty|B_0|)^j$, where $(n)_j=n(n-1)\cdots(n-j+1)$. To prove this, write $n$ as the sum of diagonal spectral masses. In each term with $n\ge1$, bound $(n-1)_{j-1}$ by the falling factorial of order $j-1$ of the corresponding principal minor count using interlacing. This count is independent of the removed diagonal. Integrate that diagonal by Section 4, then induct on $j$. This is the usual interlacing argument for [generalized counting estimates](https://arxiv.org/abs/0804.3202).

After unfolding these estimates give bounded moments of every order on bounded intervals. They give tightness in the vague topology by the local count criterion (apply Markov on each $[-j,j]$ with summable errors and use diagonal compactness). They also give uniform integrability of every factorial test on a compact set. Such tests are continuous on point measures allowing multiplicities, by inclusion-exclusion on coordinate coincidences in tensor powers. Hence all factorial moment measures converge along a weakly convergent subsequence. Cover a compact interval by $O(1/r)$ intervals of length $O(r)$ and use the second factorial estimate to bound the limiting expected number of repeated points there by $O(r)$, using continuous majorants. Thus the limit is simple. Section 7.1 gives finite positive intensity bounds on any fixed unfolded interval, by taking $K_0$ to contain a neighborhood of $E$.

For a fixed translation $b$ in unfolded coordinates, shift every diagonal by $b/(N\rho)$. The Gaussian likelihood ratio has mean one and second moment $\exp(b^2/(N\rho^2d_0))$, by the scalar Gaussian integral. It tends to one in $L^2$. This proves translation invariance of the limiting law and of the limiting marked expectations, since marks are unchanged and each bounded marked test is bounded in absolute value after summation by a constant times the squared local count. The latter has bounded second moment.

Extract a further vague subsequence for $\mu_L$ using the same local bounds. On compact energy sets the mass with $Z>R$ is $O(1/R)$ by (3), so projection commutes with the limit. For nonnegative compactly supported energy tests, truncate the mark in the integral of $Z$ by continuous cutoffs increasing to one. Pass to the limit using (3), then use monotone convergence and disintegrate the resulting measure over $\alpha_2$. This gives (25), with no assertion of equality of limiting first moments of the marks.

## 8. Interpretation and checks

The result is a short-distance constraint on the actual microscopic pair measure with an explicit eigenvector observable. It gives no comparison of eigenvectors to Haar vectors. Small weights are possible both for spatially separated vectors and for restrictions that are nearly parallel. Removing this weight and determining the unweighted correlation functions of all orders at fixed bandwidth remain open here.

The accompanying exact verifier checks finite algebraic steps, including noncommuting coordinate changes, the two-energy Jacobian cancellation, the rank-two determinant formula, the inertia argument with a pole, inequalities in the case split and the normalization of the observable. The arguments for real-variable integration, null sets and the limits are analytic and are given above. Formal verification of those steps lies outside the computation.

