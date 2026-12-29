# The uniform high-frequency gap for vertical diffusion on an Anosov geodesic flow

**PC-9145 · Proposed Full Solution**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and strategy

Let $M=S^*\Sigma$, identified metrically with the unit tangent bundle, with its contact volume. Write $\dim\Sigma=n+1$, $\dim M=2n+1$. All Riemannian data are smooth. Put $D=-\Delta_{\rm vert}\ge0$ and $A=X+\epsilon D=iQ_\epsilon$. For the geodesic flow $\varphi_t$ put
$$
       J_t^u(x)=|\det(d\varphi_t|_{E_u(x)})|,\qquad
       \gamma_0=\liminf_{t\to\infty}\frac1t\inf_{x\in M}\log J_t^u(x).
$$
Any two continuous metrics used to form these Jacobians give uniformly comparable answers.

**Theorem.** For any sequence of eigenvalues $\beta_j+i s_j$ of $A_{\epsilon_j}$, $\epsilon_j>0$, with $s_j\to+\infty$ and bounded $\beta_j$,
$$
                  \liminf_j\beta_j\ \ge\ \gamma_0/2.
\tag{1}
$$
This includes sequences with arbitrarily fast decrease of $\epsilon_j$. To see why the factor of two appears, consider a wave packet observed through its rank-one kernel. Transport scales each vector by an inverse square root of unstable volume, so the kernel gains the full inverse volume. Its eigenvalue decay rate is $2\beta_j$. In particular the answer to the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009145/) is yes.

For each fixed $\epsilon>0$, the $L^2$ realization on the maximal distributional domain has compact resolvent and smooth eigenvectors. We use here the standard sum-of-squares hypoellipticity and subellipticity theorems, as applied in [Pollicott–Ruelle resonances via kinetic Brownian motion, §2](https://arxiv.org/pdf/1607.03841). The vertical fields, $X$, and their first brackets span, independently of curvature. One can see the resolvent assertion by closing the operator on smooth functions. Accretivity gives closed range after adding 1, and a vector orthogonal to this range is smooth by adjoint hypoellipticity and zero by accretivity. The same argument for the distributional kernel identifies the two domains. The fixed-noise positive Sobolev gain gives compactness. No uniform spectral estimate is used here. If $n=0$, there is no positive $\delta<\gamma_0$. Take $n\ge1$ henceforth.

Here is the structure of the proof.

* Frame derivatives give $\epsilon s=O(1)$ in any bounded decay strip. They also give polynomial regularity in inverse noise.
* With $h=s^{-1/2}$ we work in the covariable $q=h(\xi-s\alpha)$, where $\alpha$ is the contact form and $\xi$ the ordinary Fourier covariable. A variable Sobolev order at $|q|\to\infty$ rules out complete escape after normalization. Only ordinary local pseudodifferential calculus at large $|q|$ is needed for this step.
* For bounded $q$, multiplication of limiting observables is a Weyl product with commutation form $d\alpha$. We obtain a nonzero positive functional satisfying a transport identity with a sum of **anticommutators**. The same normalization gives strong decay of its coherent-state tests on the incoming cone.
* Iterating a split evolution of the tests gives a factor $(J_t^u)^{-1/2}$ on each of two vectors. The diffusion inserts Gaussian translations and modulations. Only the contracting component of their accumulated displacement needs a moment bound. The transport identity then forces (1).

All limits of eigenfunctions below are taken **before** sending the propagation time to infinity.

## 2. A frequency bound and regularity at small noise

Fix a bound $0\le\beta\le b$. Suppress the sequence index and suppose
$$
                 Au=(\beta+i s)u,\qquad s>0.
$$
The velocity reversal $I$ is a unitary involution, $IAI=A^*$. Hence $IA$ is symmetric and $s\langle Iu,u\rangle=0$. The odd part has half the squared norm. The first positive fiber eigenvalue is $n$, so
$$
                   \epsilon n/2\le\beta.
\tag{2}
$$
In what follows constants may depend on $b$.

Lift to the orthonormal frame bundle with the remaining frames over the first vector averaged with probability Haar measure. Use $X=H_0$ and $H_i$, $1\le i\le n$, the canonical horizontal fields. Write $V_a$ for all elementary rotation fields, including $V_i$ rotating the first vector toward $i$. All fields are skew adjoint. On lifted functions $D=-\sum_a V_a^2$ by the sphere Casimir identity. Use this full Casimir on the frame bundle, including on differentiated functions. The frame identities are
$$
 [V_i,X]=H_i,\quad [V_i,H_i]=-X,\quad
 [V_a,H_j]=\text{a constant combination of the horizontal fields},
 \quad [H_i,X]=\sum_a c_{ia}V_a,\qquad [V_a,D]=0 .
\tag{3}
$$
They follow by differentiating rotations of the parallel frame and by the curvature formula for horizontal lifts (see the same reference, §2.2). Skew adjointness follows also from the frame volume and the zero traces of the bracket tables. This works without orientability.

We give estimates also for a smooth frame function $v$, normalized to norm one, satisfying
$$
     (X+\epsilon D-\beta-is)v=F=Bv,
$$
where $B$ is a fixed order-zero classical pseudodifferential operator, possibly zero. Thus $\|F\|\le C$ and $\|ZF\|\le C(1+\|Zv\|)$ for any one frame field $Z$, by the order-zero commutator bound. Use the notation
$$
 U=\|Vv\|,\quad Y=\|(H_i v)_{i>0}\|,\quad T=\|Xv\|,\quad
 P=\|Dv\|=\|VVv\|,\quad Z_1=\|V(H_i v)_{i>0}\|.
$$
Arrays have the Euclidean sum of the component norms. The equality defining $P$ follows from $\sum_a\langle D V_a v,V_a v\rangle=\langle D^2v,v\rangle$, using $[V_a,D]=0$. Denote the operator on the left by $L$. Real parts of the undifferentiated and $V_a$-differentiated equations give
$$
 U\le C\epsilon^{-1/2},\qquad
 \epsilon P^2\le C(1+U^2+UY),\qquad
 T\le s+C+\epsilon P .
\tag{4}
$$
Indeed $[V_a,X]$ involves only the transverse horizontal fields or vanishes. For $i>0$, set $G_i=[H_i,D]$. Expansion of the Casimir commutator by (3) gives
$$
 |\langle G_i v,f\rangle|
 \le C(Y+T)(\|Vf\|+\|f\|).
\tag{5}
$$
Move all rotations to the left of the horizontal derivatives, paying only horizontal derivatives. Testing $L H_i v=H_i F-[H_i,X]v-\epsilon G_i v$ against $H_i v$, absorbing half the squared rotation norm, yields
$$
                  \epsilon Z_1^2\le C(1+Y^2+UY+\epsilon T^2).
\tag{6}
$$
Finally, pair $LV_i v=V_i F-H_i v$ with $H_i v$ and $LH_i v$ with $V_i v$, and add real parts. The drift and imaginary shift cancel. The left side sums to $2\epsilon\operatorname{Re}\sum_i\langle V V_i v,V H_i v\rangle-2\beta\operatorname{Re}\sum_i\langle V_i v,H_i v\rangle$. Thus (5) gives
$$
 Y^2\le C\big(1+U^2+(1+U)Y+
                 \epsilon P Z_1+\epsilon(Y+T)(P+U)\big).
\tag{7}
$$
No constant here depends on $s$. In (7) the commutator contribution is bounded by $\epsilon\sum_i|\langle G_i v,V_i v\rangle|\le C\epsilon(Y+T)(P+U)$. The two terms involving $F$ are bounded by $C((1+U)Y+(1+Y)U)$.

For $v=u/\|u\|$ we have $B=0$, so by the imaginary part and $[V_i,H_i]=-X$, $s\le 2UY$. Put $y=\sqrt{\epsilon}\,Y$. By (2), (4) and (6),
$$
 \epsilon P\le C(1+y)^{1/2},\qquad
 \epsilon T\le C(1+y),\qquad
 \epsilon Z_1\le C(1+y).
$$
For example $\epsilon^2 P^2\lesssim\epsilon+\epsilon U^2+\epsilon UY$ and $\epsilon^2 Z_1^2\lesssim\epsilon+y^2+y+(\epsilon T)^2$. Multiplying (7) by $\epsilon$ gives $y^2\le C(1+y)^{3/2}$. This bounds $y$, and proves
$$
                              \epsilon s\le C.
\tag{8}
$$
Now (8) gives the same three bounds and the same conclusion about $y$ for general fixed $B$ at these eigenvalues.

For clarity, let $\Lambda=1+D-\sum_{i=0}^n H_i^2$. It is elliptic positive and commutes with $D$ by rotation invariance. Take $v=\Lambda^k u/\|\Lambda^k u\|$ for nonnegative integers $k$, with $B=[X,\Lambda^k]\Lambda^{-k}$ of order zero. The preceding bounds give $\|u\|_{H^{2k+1}}\le C_k\epsilon^{-1}\|u\|_{H^{2k}}$ for $\epsilon\le1$. Interpolation with $L^2$ on the right gives, on descending to $M$,
$$
             \|u\|_{H^j}\le C_j\epsilon^{-j}\|u\|,
             \qquad j=0,1,2,\ldots .
\tag{9}
$$
For even indices interpolate the adjacent odd estimate with $L^2$.

Pass to a subsequence along the lower limit in (1), with
$$
 h=s^{-1/2}\longrightarrow0,\qquad
 \mu=\epsilon/h^2\longrightarrow\mu_*\in[0,\infty),\qquad
 \beta\longrightarrow\beta_*.
\tag{10}
$$
In particular $\epsilon\to0$. On $M$ write $D=-\sum_j Y_j^2$ with smooth divergence-free vertical fields. Use base orthonormal charts and multiply their elementary fiber rotations by a base partition whose squares sum to one. Put $P_j=-ihY_j$, so $A=X+\mu\sum P_j^2$.

## 3. Geometry and the weight

The Reeb field of $\alpha$ is $X$, and $E_s\oplus E_u=\ker\alpha$. Invariance of $\alpha,d\alpha$ and contraction in the appropriate time direction prove the inclusion and isotropy of each summand. They are complementary Lagrangians. Write
$$
 \ell=q(X),\qquad q=\ell\alpha+q_\perp,\qquad
 q_\perp=q_-+q_+,
$$
where $q_-$ pairs only with $E_u$ and $q_+$ only with $E_s$. The lift
$$
       \Phi_t(x,q)=(\varphi_t x,S_t(x)q),\qquad S_t=(d\varphi_t)^{-T}
$$
has generator $\mathcal H$. This is the action on the shifted variable $q=h\xi-\alpha/h$, since the flow preserves $\alpha$. It fixes $\ell$, contracts $q_-$ and expands $q_+$ exponentially forward, with uniform constants. We call $q_-$ incoming. On the transverse **covector** space the skew matrix of the commutation relations will be $d\alpha$ evaluated on the dual linear observables. The lift preserves these relations.

Choose a large integer $m>n$, increased below, and a smooth fiber norm with $r=(1+|q|^2)^{1/2}$. Write $L_r=1+\log r$. We can choose the norm and a positive smooth $w$, equal to $r^{m a(x,\hat q)}$ for $r\ge 2$, $-1\le a\le1$ smooth on directions, such that

1. $w=r^m$ on a conic neighborhood of the incoming bundle for $r\ge2$.
2. For some $k_0>0$, uniformly for $0\le\beta\le b$, at all sufficiently large $r$,
$$
     2\mathcal H\log w+2\beta-k_0 L_r\ell^2/r^2\le -4 .
\tag{11}
$$

Here and below smoothness of coefficients is required only of constructed cutoffs and norms. To verify the construction, on the contracting summand take the squared norm $\int_0^T |S_t q_-|_0^2\,dt$ with $T$ so large that its flow derivative is uniformly negative definite, and on the expanding summand use $[-T,0]$ for the opposite sign. Extend both quadratic forms by the invariant projections, calling them $f_-,f_+$. These are continuous with continuous flow derivative and can be approximated together with this derivative by smooth quadratic forms. Indeed in finitely many flow boxes, using frames transported by the flow, convolution approximates the coefficients and their flow derivatives uniformly on smaller boxes. Patch with a smooth partition. Work first on $\ell=0$. The sum defines a norm squared, and for $p=f_+/(f_++f_-)$
$$
   \mathcal H p=\frac{f_-\mathcal H f_+-f_+\mathcal H f_-}{(f_++f_-)^2}
                      \ \ge\ c\,p(1-p)
$$
by uniform equivalence of norms. Near $p=0,1$ the derivative of the log norm has strict negative and positive sign respectively. These strict inequalities on slightly smaller closed regions persist for the approximations. Use the smoothed sum on $q_\perp$ plus $\ell^2$ for the norm.

Take $a$ a smooth nonincreasing function of the smoothed ratio, $+1$ near 0 and $-1$ near 1. Start and end its strictly decreasing transition inside the two regions of strict norm derivative. Thus near the ends of the transition $a$ has magnitude at least $1/2$ with the favorable sign, and throughout the remaining closed middle $\mathcal H a\le-c<0$. Use this construction on $q_\perp$ for $|\ell|/|q|$ small and extend by a smooth angular cutoff away from that region. In the small cone the term $m a\,\mathcal H\log r$ dominates at the ends for large $m$, and $m(\mathcal H a)\log r$ dominates in the middle for large $r$. Outside it $|\mathcal H\log w|\le C L_r$ and $\ell^2/r^2$ is bounded below. This proves (11).

## 4. Scaled operators and the two calculi used below

We give details of the estimates because the small-noise limit need not be polynomial in $h$. An error $O(h^\infty)\|u\|^2$ alone would be inadequate.

Use strict contact coordinates with
$$
       \alpha=dz+\tfrac12\sum_{a,b} B_{ab} x_a\,dx_b,\qquad X=\partial_z,
$$
where $B$ is constant skew on the transverse coordinates. These charts follow by symplectic Darboux on a section, a change of the origin of $z$ by a primitive, and Reeb transport. Denote the full coordinate tuple also by $x$. The volume is constant in such charts. Use half densities, or the equivalent constant-density convention. Define ${\rm Op}_h(a)$ by patching Weyl kernels
$$
 (2\pi h)^{-\dim M}\int e^{i(x-y)\cdot(q/h+\alpha((x+y)/2)/h^2)}
                      a((x+y)/2,q)\,dq .
\tag{12}
$$
Multiply on both sides by the same real chart cutoff, with squares summing to one. Use convex coordinate boxes and extend symbols a little past the cutoffs. Thus ${\rm Op}_h(1)=1$ and adjunction is conjugation. For a base function the operator is multiplication. The operator $h(-iX-s)$ has symbol $\ell$, and $P_j$ has symbol $p_j=q(Y_j)$, since $\alpha(Y_j)=0$ and the fields preserve volume.

### 4.1. Local estimates

Cover by cells of size $h$ with bounded overlap and smooth square partition $\rho_\nu$ of uniformly bounded derivatives in scaled coordinates. For instance use translated lattice cutoffs in each chart times the fixed partition. Around a center $c$ use $x=c+h y$, remove the phase $\exp(i\alpha(c)\cdot(x-c)/h^2)$ from functions and rescale unitarily. Denote by $D_j(v)$ the square root of the sum of the squared local $H^j_y$ norms of the rescaled, gauge-corrected $\rho_\nu v$, including negative indices. In particular $D_0=\|\cdot\|$. On a bounded enlarged cell
$$
                         q=\zeta-\alpha'(c)y
\tag{13}
$$
in the ordinary Weyl symbol, where $\zeta$ is dual to $y$. On overlaps, coordinate changes in scaled variables have uniformly bounded derivatives and inverse derivatives. Differences of gauge phases have bounded positive-order derivatives there, by the covector transformation of $\alpha$ and the distance $O(h)$ from the centers. Thus the norms are equivalent for different such covers. They interpolate by the local Fourier inequality and Hölder's inequality for the sum.

Here are precise calculus conventions. The weights $v$ below are products of fixed powers of $w,r,L_r$ and, where needed, $h+r^{-1}$. A local symbol of size $[v]$ has estimates in the scaled cells
$$
 |\partial_y^\nu\partial_\zeta^\sigma a|
     \le C_{\nu\sigma}\,v\,r^{-|\sigma|} L_r^{N_{\nu\sigma}},
\tag{14}
$$
allowing any fixed finite log powers, with $r\asymp\langle\zeta\rangle$ there. We use this condition on a neighborhood of the diagonal in each enlarged cell. Off this neighborhood we require smooth gauged kernels with all scaled derivatives rapidly decreasing in scaled separation, as verified below. For a stated leading symbol we specify the error separately. Smoothing terms uniformly bounded from every $D_{-k}$ to every $D_k$ are allowed in this notation. In particular for $v=r^a$ such operators map $D_j$ to $D_{j-a-\eta}$ for each $\eta>0$. We use the following rules.

* Products have size the product of the weights, with leading symbol the product modulo that size times $r^{-1}$ in (14). Adjoints have the analogous rule. Changing charts preserves the intrinsic leading symbol modulo the same relative $r^{-1}$.
* For $W={\rm Op}_h(w)$, $B_0=W^*W$, the leading symbol of $[X,B_0]$ is $\mathcal H(w^2)$ modulo $[w^2 r^{-1}]$. If $C={\rm Op}_h(c)$ with $c=-k_0 L_r\ell w^2/r^2$, then $\{\mathrm{Op}_h(\ell),C\}/2$ has leading symbol $\ell c$ modulo $[w^2 r^{-1}]$. Braces denote an anticommutator.
* The diffusion errors satisfy
$$
 [P_j,[P_j,B_0]]\ \text{has size }[w^2(h+r^{-1})^2],\qquad
 [C,P_j^2]\ \text{has size }[w^2(h+r^{-1})].
\tag{15}
$$

We justify the rules. We use the standard local pseudodifferential composition, amplitude reduction, adjoint and Sobolev boundedness theorems for $S^k_{1,\theta}$, $0<\theta<1$ (the usual Hörmander calculus, *The Analysis of Linear Partial Differential Operators III*, Chapter XVIII). The following details explain why no variable-order or uniform-in-noise theorem is implicit. On bounded cells choose a fixed upper power $r^d$ for each weight, increasing it slightly to absorb logarithms. Then (14) embeds with uniform seminorms in $S^d_{1,1/4}$. Expand to any desired finite order in that fixed-order calculus. Each explicit differentiation in frequency gains $r^{-1}$ in (14), and derivatives in position cost only log powers. The remainder loses $3/4$ order per step in the fixed-order bound. For any specified derivatives one expands far enough to put it below even the lower power of the required weight with those derivatives. This proves (14) for the errors, since every additional explicit term has the claimed gain. In a coordinate change the linear frequency substitution depends on position, but each resulting factor of order $r$ is paired with a frequency derivative. Amplitude reduction differentiates at least once in frequency after the leading term. The gauge change shifts by bounded covectors. In (13) the leading covector transformation is therefore the intrinsic transformation of $q$ up to bounded shifts, which cost $[v/r]$. These arguments apply as well to finite compositions using auxiliary cell cutoffs. Cutoffs cancel at leading order by the square partition.

For completeness, far cell pairs in (12) give smooth kernels rapidly decreasing in scaled separation, with any fixed number of scaled derivatives after removing the two gauges. Indeed integrate by parts in $q$ with the linear phase $(x-y)\cdot q/h$. Derivatives of the remaining gauged phase cost at most powers of $1+|x-y|/h$ by Taylor's formula, and derivatives on the Fourier factor cost powers of $q$. Arbitrarily many frequency integrations absorb both. The number of cells in balls of scaled radius $R$ is $O((1+R)^{\dim M})$ for a lattice cover. Summing the bounds gives the stated smoothing mapping properties by the row and column sum estimate. This also handles separated factors in products. For bounded separation one uses one enlarged cell and nested cutoffs about the diagonal. Thus uniform local estimates give the claimed $D_j$ estimates without a factor counting the cells.

For the drift, commute **before** rescaling. In a strict chart this differentiates the symbol in $z$ and the fixed cutoffs, with no derivative of the phase under simultaneous translation. The differentiated cutoff terms cancel in the leading symbol. For (15) work first in each operator's own chart. There $P_j$ has scaled symbol $p_j=(\zeta-\alpha' y)(Y_j(c+hy))$. Its frequency derivative is bounded, and positive position derivatives are $O(1+hr)$, with a further gain $h$ for each position derivative after the first. On the original symbols a scaled position derivative at fixed $\zeta$ costs at most $h+r^{-1}$ times log powers, by (13). The same holds for each repeated derivative, including those on fixed chart cutoffs. In the commutator the undifferentiated terms cancel. A derivative on $p_j$ in frequency pairs with a scaled position derivative on the symbol, and a position derivative on $p_j$ pairs with a frequency derivative. Thus each commutation gains $h+r^{-1}$, retaining the repeated derivative bounds. More explicitly, $k\ge1$ position derivatives on $p_j$ cost $O(h^k r+h^{k-1})$ and those on $\partial_\zeta p_j$ cost $O(h^k)$. For a precise count let $\lambda_0=h+r^{-1}$. In the interior of a scaled cell the symbols of $W,C$ satisfy (14) with the extra factor $\lambda_0^{|\nu|}$, with weights $w,w^2/r$ respectively. The bound for $p_j$ is the same with weight $r$. In a composition term of total pairing degree $k$ there are $k$ position and $k$ frequency derivatives distributed between the two factors. With second factor of weight $v$, the result, even after additional derivatives $\nu,\sigma$, is bounded up to log powers by
$$
                 C\,v\, r^{1-k-|\sigma|}\lambda_0^{k+|\nu|}.
$$
After cancellation of degree zero this gives weight $v\lambda_0$ and preserves the extra derivative bounds. Thus it applies twice. The same count covers Weyl to left symbol conversion terms on a single factor, each paired derivative gaining $\lambda_0/r$. As above the remainder can be taken arbitrarily low for each estimate since $\lambda_0\ge r^{-1}$. Auxiliary cell cutoffs can be taken identically one near the diagonal being computed, so they are not differentiated in this count. Separated kernels remain smoothing under these $P_j$'s by (13). Use the commutator product rule on $W^*W$ and on $P_j^2$ for (15). This proves the rules.

### 4.2. Consequences of the normalization

Set $K=m+4$, and normalize each smooth eigenvector by
$$
                          \|Wu\|^2+D_{-K}(u)^2=1.
\tag{16}
$$
The following consequences will be useful.

(a) $D_{-m-1}(u)\le C$. If $E$ has size $[w^2 r^{-1}]$, then
$$
      |\langle Eu,u\rangle|\le C\big(D_{-1/4}(Wu)^2+D_{-K}(u)\big).
\tag{17}
$$
If $E$ has size $[w^2]$, then
$$
                        \epsilon^a|\langle Eu,u\rangle|=o(1)
                           \quad\text{for every fixed }a>0 .
\tag{18}
$$
All apply to families with uniform symbol bounds.

To prove these statements take $V={\rm Op}_h(1/w)$. Then $R_0=1-VW$ has size $[r^{-1}]$, and
$$
      u=G Wu+R_0^N u,\qquad G=\sum_{j=0}^{N-1} R_0^j V,
      \qquad G\text{ of size }[1/w].
\tag{19}
$$
Choose $N$ as large as needed, fixed for each estimate. The second term is bounded in any prescribed finite $D_j$ by $C D_{-K}(u)$. This proves (a)'s first assertion. In the quadratic forms, terms containing $R_0^N u$ are $O(D_{-K}(u))$ using the fixed polynomial orders of the other factors and (16). For (17), $G^*EG$ has size $[r^{-1}]$, so maps $D_{-1/4}$ to $D_{1/4}$. For (18) it has size $[1]$, so the main term is bounded by $C_\eta D_\eta(Wu)^2$ for every $\eta>0$.

To finish (18), $D_1(Wu)$ is bounded by a fixed polynomial in $1/\epsilon$. Indeed $D_j(u)\le C_j h^{-j}\|u\|_{H^j}$ for integer $j\ge0$ by the scaled gauges, and $1/h\le C\epsilon^{-1/2}$. From $D_0(u)^2\le D_{-K}(u)D_K(u)$ and (9) we obtain $\|u\|\le C\epsilon^{-3K/2}$. Now use the order bound for $W$ and interpolate $D_1(Wu)$ with $D_0(Wu)\le1$, taking $\eta$ sufficiently small. This argument is the reason a polynomial estimate in **inverse noise** suffices even in the presence of log powers.

(b) Suppose $f_R$, $R\ge2$, is a smooth annular cutoff in an incoming cone where $w=r^m$, supported at $r\asymp R$, with uniform bounds $O(R^{-|\sigma|})$ after any fixed number of base derivatives and $\sigma$ fiber derivatives. Then
$$
                              \|{\rm Op}_h(f_R)u\|\le C R^{-m}.
\tag{20}
$$
Indeed its symbol has uniform size $[R^{-m}w]$ and also $R^{-m}$ times a fixed order $m$ bound. In the product ${\rm Op}_h(f_R)G$, the leading symbol $f_R/w$ has scaled derivatives uniformly bounded by $C_{\nu\sigma}R^{-m}$ on its support, and the errors have size $R^{-m}[r^{-1}]$. Use order-zero boundedness, and the fixed order bound times $R^{-m}$ on the $R_0^N$ remainder of (19). Equivalently one can apply the calculus to $R^m f_R$ with uniform constants. No sharp bound in a transition cone is required.

### 4.3. Frozen products on bounded covectors

Call a test a smooth symbol Schwartz in all fiber coordinates, with uniform Schwartz bounds on the compact base. We will also use continuous sections with values in the fiber Schwartz space. Define $\star_x$ by multiplying Fourier exponentials according to
$$
  e^{i q(v)}\star_x e^{i q(v')}=
      e^{-i d\alpha_x(v,v')/2}\,e^{i q(v+v')},\qquad v,v'\in T_xM .
\tag{21}
$$
Extend by Fourier integration. Thus $\ell$ is central, and the transverse product is ordinary Weyl operator composition in linear canonical coordinates. This last identification follows by representing the linear coordinates as position and $-i\partial$ and using translations and modulations. In particular the involution is complex conjugation.

For fixed smooth tests, with quadratic forms evaluated under (16), we have
$$
\begin{aligned}
 {\rm Op}_h(a){\rm Op}_h(b)&={\rm Op}_h(a\star b)+o(1),\\
 [X,{\rm Op}_h(a)]&={\rm Op}_h(\mathcal H a)+o(1).
\end{aligned}
\tag{22}
$$
The errors tend to zero even as maps from $D_{-K}$ to $D_K$. The first rule includes multiplication on either side by $P_j$, $P_j^2$, or $h(-iX-s)$ provided some factor is a test, with symbols $p_j,p_j^2,\ell$. In this convention $p_j\star p_j=p_j^2$.

Here is a proof with the topology of these statements. The kernels between rescaled cells, with derivatives through any fixed order, are rapidly decreasing in separation, as in §4.1. For a Schwartz symbol these bounds use a finite number of fiber Schwartz seminorms and finitely many base derivatives, each base derivative of the symbol accompanied by $h$. In particular for smooth $a$
$$
   \limsup_{h\to0}|\langle {\rm Op}_h(a)u,u\rangle|
                     \le C\sup_{x}\|a(x,\cdot)\|_{\mathcal S_k}
\tag{23}
$$
for a finite $k$, with $\mathcal S_k$ any increasing defining list of Schwartz seminorms in finitely many trivializations. To compare products, first truncate to a fixed large scaled separation in each kernel estimate, with arbitrarily small row and column tails. On bounded enlarged cells freeze the base and use (13). In different strict charts the frozen operators agree under the linear change of coordinates and a gauge. To see this directly, the phase involving $\alpha$ in (12) is its integral on the straight segment from $y$ to $x$ divided by $h^2$. The two chart segments span a strip of area $O(h^3)$ for bounded scaled separation, hence the phase difference is $O(h)$, also in any fixed number of scaled derivatives by Taylor expansion. The linear Fourier phase and density transform by the derivative at the center up to errors tending to zero on Schwartz kernels. Chart cutoff squares sum to one.

In one frozen chart the linear operators in (13) satisfy
$$
       [-i\partial_{y_a}-(\alpha'y)_a,-i\partial_{y_b}-(\alpha'y)_b]
                   =i(d\alpha)_{ab}.
$$
Their Weyl exponentials act by translation times a phase. Multiplying them gives exactly (21). The frozen convolution over the intermediate cell variables can be extended to the whole space by the same rapid tail bounds. This proves the first line of (22), also with the stated differential factors by differentiation of the scaled kernels. For the second line use the exact chart drift computation of §4.1 and freeze the resulting tests, including cutoff derivatives. The sum of differentiated cutoff squares vanishes. All errors tend to zero by the local kernel derivative bounds and the row and column sum argument. In particular (22) does not replace the product by a commutative one.

By (23), passage to a subsequence defines
$$
               \mathcal L(a)=\lim\langle {\rm Op}_h(a)u,u\rangle .
\tag{24}
$$
Use first a countable dense family of smooth tests, the uniform finite-derivative bound and then (23) to extend. We use inner products linear in the first argument. The extension is continuous in the uniform fiber Schwartz topology, with no base derivatives. It satisfies $\mathcal L(\bar a\star a)\ge0$ by (22).

## 5. Nonvanishing and the limiting equation

**Nonvanishing.** Suppose $\mathcal L=0$. For a fixed smooth low cutoff $a_R=\chi(r/R)$, $\chi=1$ up to 1 and 0 from 2 on, $\|{\rm Op}_h(a_R)u\|\to0$ by (22). Also $1-a_R$ is uniformly of size $R^{-1}[r]$, so
$$
 D_{-K}((1-{\rm Op}_h(a_R))u)\le C R^{-1}D_{-m-1}(u).
$$
Taking the limits in this order gives $D_{-K}(u)\to0$. Thus $\|Wu\|\to1$ and $D_{-1/4}(Wu)\to0$, the latter by interpolation with $D_{-K-m-1}(Wu)\le C D_{-K}(u)$. By (17) every form of size $[w^2/r]$ tends to zero.

For symmetric operators $B,C$ preserving smooth functions, put $L=A-\beta-is$. Evaluate $-(BL+L^*B)$ and $h(CL-L^*C)/(2i)$ as quadratic forms on $u$. Since $Lu=0$, the two identities are
$$
\begin{aligned}
 0&=\big\langle ([X,B]+2\beta B-\mu\sum_j\{P_j^2,B\})u,u\big\rangle,\\
 0&=\big\langle (\{\mathrm{Op}_h(\ell),C\}/2+
                         h\mu\sum_j [C,P_j^2]/(2i))u,u\big\rangle .
\end{aligned}
\tag{25}
$$
Take $B=B_0$, $C$ as in §4.1, and add. The imaginary identity supplies precisely the term $-k_0 L_r\ell^2 w^2/r^2$ at leading order. It handles large longitudinal deviation, where the lift alone gives no escape. Since
$\{P^2,B_0\}=2PB_0P+[P,[P,B_0]]$, the first part of the diffusion contributes a nonpositive quantity. The other terms from diffusion are $o(1)$. Indeed (15) gives bounds by $\mu (h+r^{-1})^2$ and $h\mu(h+r^{-1})$ times $[w^2]$, hence by a constant times $\epsilon+r^{-1}$ times that class, using (10). For the latter sum one may split symbols by the two ratios $\epsilon/(\epsilon+r^{-1})$ and $r^{-1}/(\epsilon+r^{-1})$, which satisfy uniform order-zero estimates. Use (17), (18) and the vanishing negative norm for smoothing remainders.

Consequently the sum in (25) is bounded above, up to $o(1)$, by the form with symbol
$$
          e=w^2(2\mathcal H\log w+2\beta-k_0 L_r\ell^2/r^2).
$$
By (11) this form is at most $-2\|Wu\|^2+o(1)$. In detail take a smooth cutoff equal to one for large $r$, supported where (11) holds, times $\sqrt{-e-2w^2}$ for a real symbol $g$. It has size $[w]$ since the radicand divided by $w^2$ is bounded below there and derivatives cost at most log powers with the usual frequency gains. The difference of ${\rm Op}_h(e)+2B_0+{\rm Op}_h(g)^*{\rm Op}_h(g)$ from zero has size $[w^2/r]$, including the bounded-frequency part. Apply (17). We have contradicted (25), so
$$
                                 \mathcal L\ne0.
\tag{26}
$$

**Reduction to the central frequency zero.** Test $h(A-\beta-is)u=0$ on the left by ${\rm Op}_h(a)$. Equations (10), (22) yield $\mathcal L(\ell a)=0$. A test vanishing at $\ell=0$ is divisible by $\ell$ in the same test space, by Taylor's formula near zero and division away from it. Therefore $\mathcal L$ is a nonzero functional $F$ on transverse tests at $\ell=0$. Use a bump equal to one at zero in $\ell$ to extend these tests. In particular $F$ obeys (23) on transverse tests and is positive for the transverse Weyl product. For $a$ transverse, put
$$
      \mathcal D a=\mu_*\sum_j(p_j^2\star a+a\star p_j^2).
$$
The real identity of (25) with a test, (22), and complex linearity now give
$$
                  F(\mathcal H a-\mathcal D a)=-2\beta_* F(a).
\tag{27}
$$
Here $\mathcal H$ acts on the invariant transverse bundle, and the $p_j$ are restricted to it. Equation (27) uses smooth tests. Positivity and (23) also hold for continuous families in the fiber Schwartz topology by approximation.

## 6. Bounds on coherent tests

Use finitely many local continuous symplectic frames adapted to the incoming and outgoing spaces, with uniformly bounded frames and inverses on the closed subpatches used. They exist by choosing local frames in the first summand and using the symplectic pairing for the second. Denote transverse coordinates by $(v,\eta)\in\mathbb R^n\times\mathbb R^n$, incoming first, with the coordinate commutations represented by $(x,-i\partial_x)$ on $L^2(\mathbb R^n)$. Linear changes preserving the commutations preserve (21). We identify a transverse symbol $a$ with its ordinary Weyl operator $a^w$ in this representation. Fourier inversion in $\eta$ and the linear midpoint change identify Schwartz symbols with Schwartz kernels. A rank-one test $|f\rangle\langle g|$ denotes the symbol of the kernel $f(x)\overline{g(y)}$.

Write $g_0$ for a normalized real Gaussian and
$$
       g_z(x)=e^{i p\cdot x}g_0(x-v),\qquad z=(v,p).
$$
Let $\rho$ be a real continuous cutoff supported in one frame patch, $0\le\rho\le1$. We claim for a fixed sufficiently small $c>0$
$$
 F\big(\rho^2 |g_z\rangle\langle g_z|\big)^{1/2}
       \le C\,b_0(z),\quad
 b_0(z)=
 \begin{cases}
 \langle z\rangle^{-m},& |p|\le c|v|,\\
 \langle z\rangle^{K'},&\text{otherwise}
 \end{cases}
\tag{28}
$$
with some finite $K'$ and constants uniform over these cutoffs. For the polynomial bound just use (23), since the Weyl symbol is a translated fixed Gaussian. We prove the better bound.

For $R=|z|$ large and $|p|\le c|v|$, the symbol center $z_x$ in the intrinsic transverse space is in a smaller incoming cone with $r\asymp R$. Choose smooth $f_R$ as in (20) equal to one in a ball of radius $c_1 R$ about every such center at its base point, with $\ell=0$. This is possible by compactness, decreasing $c,c_1>0$, since (11)'s construction made the order constant in a neighborhood. Use a smooth angular cutoff and a scaled radial cutoff. Write $f$ for its transverse restriction and $a=\rho^2|g_z\rangle\langle g_z|$. For each fixed $k,N$,
$$
        \sup_x\|f\star a\star f-a\|_{\mathcal S_k}
                              \le C_{k,N}R^{-N}.
\tag{29}
$$
Indeed translate to the center, which preserves (21). The translated cutoff minus one vanishes on the ball of radius $c_1R$. For one product with the centered Gaussian use the Fourier formula obtained from (21), integrating the Gaussian's Fourier transform at $t$ against $e^{it\cdot q}$ times the cutoff difference at $q$ shifted by a fixed linear function of $t$. For $|q|\le c_1R/2$ only a Schwartz tail contributes. For $|q|\ge c_1R/2$ integration by parts in $t$ gives arbitrary inverse powers of $|q|$ since all cutoff derivatives are uniformly bounded. This works after differentiation. Multiplying the small error on the other side by $f$ costs at most polynomial powers in each seminorm by continuity of the Schwartz product, as does translating back. Applying the same argument on the other side proves (29).

Extend $a$ with a fixed smooth bump in $\ell$ equal to one at zero. The $L^2$ operator norm in (12) of this extension is bounded uniformly in $z$. Indeed in the fiber Fourier transform the center translation changes only a phase, and the remaining Fourier transform is uniformly rapidly decreasing, so the kernel row and column integrals are bounded. For continuous frames first use smooth approximations with uniformly bounded frames and inverses (or approximate the parameters of the Gaussian in each chart), pass to the limit at **fixed** $R$ by (23) and continuity of the product. Therefore (22) and (20) give
$$
                   |F(f\star a\star f)|\le C R^{-2m}.
$$
Together with (29) this proves (28).

For later use, for every continuous vector family $\psi_x$ Schwartz in the patch and supported on a closed subpatch, positivity gives
$$
 F(|\psi\rangle\langle\psi|)^{1/2}
    \le C\int_{\mathbb R^{2n}} b_0(z)
               \sup_x|\langle\psi_x,g_z\rangle|\,dz .
\tag{30}
$$
In fact $F(|f\rangle\langle g|)$ gives a positive semidefinite sesquilinear form on these families, since $|f\rangle\langle f|$ is a square using a unit vector on the patch with a cutoff equal to one on the support. Its seminorm under multiplication by a continuous scalar is bounded by the scalar sup norm times the seminorm, by taking a continuous square root of the difference of the squared bounds. Use
$$
              \psi=(2\pi)^{-n}\int\langle\psi,g_z\rangle g_z\,dz
$$
with a patch cutoff equal to one on the support, and apply the triangle inequality and (28). The reconstruction is Fourier inversion in $p$ followed by $\int |g_0(x-v)|^2dv=1$. It converges in the uniform Schwartz topology by rapid decrease of the coefficients for each continuous family on a compact set.

The key consequence, for sufficiently large $N$, is
$$
               \int b_0(v,p)\langle p\rangle^{-N}\,dv\,dp<\infty .
\tag{31}
$$
On the first cone use $m>n$ in $v$. On the complement $|v|\le c^{-1}|p|$ and $N>K'+2n$ suffices. There is no integrability requirement on the actual eigenfunctions in the outgoing cone beyond the polynomial bound built into (16).

## 7. Transport of tests with diffusion

Define $T_t a=a\circ\Phi_t$ on transverse tests. It is a product automorphism by (21). For a smooth test define $H_\tau a$ by applying, in any fixed order over $j$, the maps
$$
             a^w\longmapsto e^{-\tau\mu_* (p_j^w)^2}\,
                      a^w\,e^{-\tau\mu_* (p_j^w)^2},\qquad \tau\ge0 .
\tag{32}
$$
For a linear observable $p$, the factor $e^{-\tau\mu_*(p^w)^2}$ is the Gaussian average of $e^{i t p^w}$ for a real centered scalar $t$ of variance $2\tau\mu_*$, by the scalar Fourier formula (or direct translation and modulation). Use independent scalars on the two vectors of a rank-one kernel. This description by (21) makes (32) intrinsic, including at $\mu_*=0$. It preserves smooth tests. In smooth trivializations each Weyl exponential is a translation and modulation times a phase, and products are a single such displacement by the sum, up to a scalar of modulus one. For a vector this follows by applying $e^{i(a\cdot x+b\cdot(-i\partial_x))}$ as $e^{ia\cdot(x+b/2)}\psi(x+b)$.

We need the following consequence of (27), for every fixed $t>0$:
$$
       e^{-2\beta_*t} F(a)=\lim_{k\to\infty}F\big((T_{t/k} H_{t/k})^k a\big).
\tag{33}
$$
We give the details to avoid a domain assumption for a time-dependent quadratic evolution. Denote a uniform fiber Schwartz seminorm by $p^{(j)}(\cdot)$, reserving $p_j$ for the linear observables. In any such seminorm, uniformly for $0\le\tau\le1$,
$$
             H_\tau a=a-\tau\mathcal D a+O_j(\tau^2 p^{(j')}(a))
\tag{34}
$$
with some finite $j'$. Expand each left and right displacement through degree three in its scalar, use the vanishing odd Gaussian moments and the second moment, and bound the Taylor remainder by the fourth moment with a polynomial weight. Indeed on a Schwartz kernel the differentiated displacement is bounded by a higher seminorm times a polynomial in the displacement. Finite products give (34).

For fixed $t$, the tests $(T_\tau H_\tau)^l a$, $l\tau\le t$, have all these seminorms uniformly bounded in $l,\tau$. Move every $T$ to the right by the automorphism rule. On the two sides of $T_{l\tau}a$ the random linear observables are now $p_j\circ\Phi_{i\tau}$, $1\le i\le l$, multiplied by independent centered scalars of variance $2\tau\mu_*$. At each base point the net displacement on either side is a centered Gaussian of covariance bounded by $C_t l\tau$, since the flow matrices are bounded on this finite interval. Scalar phases do not affect fiber seminorms. Translation and modulation on a Schwartz kernel cost polynomial factors in the net displacements. Take expectations first at each point and then the supremum. The deterministic $T_{l\tau}$ also has uniform finite-time bounds by linearity on fibers. This proves the assertion. Each finite iterate is smooth in the base for smooth $a$, by differentiating the finite Gaussian integrals in smooth frames.

For a smooth $a$, (27) applied to $T_r a$ gives
$$
      \frac{d}{dr} F(T_r a)=F((\mathcal D-2\beta_*)T_r a).
\tag{35}
$$
On $0\le r\le1$, $\mathcal D T_r a-T_r\mathcal D a$ is $O_j(r p^{(j')}(a))$, since $p_j\circ\Phi_r-p_j$ has coefficients $O(r)$ and the Weyl products with quadratics are differential operators of order at most two. Thus (35), used also on $\mathcal D a$, gives
$$
 F(T_\tau a)=F(a)+\tau F((\mathcal D-2\beta_*)a)+O(\tau^2 p^{(j')}(a)).
$$
Indeed (35) first bounds $F(T_r b)-F(b)$ by $O(r)$ times a fiber seminorm for $b=a,\mathcal D a$, which bounds the variation of the right side of (35) by the commutation estimate. Combining with (34) yields
$$
             F(T_\tau H_\tau a)
             =e^{-2\beta_*\tau} F(a)+O(\tau^2 p^{(j'')}(a)).
$$
The finite-time uniform bounds just proved allow telescoping $k$ times, with error $O_{t,a}(k\tau^2)$. This proves (33) for smooth tests. Both sides extend to continuous test families by smooth approximation, since the iterated operators have uniform bounds for fixed $t$ in the topology of (23). In particular no derivatives of the Anosov splitting are needed.

## 8. The sharp determinant factor

We estimate the right side of (33) uniformly in $k$ for $t\ge1$, $0<\tau=t/k\le1$. Use a finite continuous square partition on the initial base into adapted frame patches. Use another such partition on the terminal base. Restrict first to a terminal test $|f\rangle\langle f|$ in one patch, $f$ a continuous family of Schwartz vectors compactly supported there. At the initial point $x$ and terminal point $\varphi_t x$ in their respective frames,
$$
       S_t|_{\ell=0}=\operatorname{diag}(A_t,A_t^{-T}),
       \qquad \|A_t\|\le C e^{-\kappa t},\qquad
       |\det A_t|\le C (J_t^u(x))^{-1}
\tag{36}
$$
for some $\kappa>0$. These are the inverse transpose action on unstable duals, preservation of the commutation form and uniform equivalence of frame volumes. Direct substitution in the Weyl kernel shows $T_t$ takes the rank-one test to the rank-one kernel of the vector
$$
                 f_{t,x}(y)=|\det A_t|^{1/2} f_{\varphi_t x}(A_t y).
\tag{37}
$$
In fact $a(v,\eta)\mapsto a(A_t v,A_t^{-T}\eta)$ gives the kernel $|\det A_t|K(A_t y,A_t y')$.

After moving the $T$'s right as above, (32) on this kernel gives $|\psi_x\rangle\langle\psi_x|$ with $\psi_x$ the average of the displaced vectors (37) including their phases. This uses the same left product and its adjoint on the right. In the initial frame the displacement has translation $b_x$ and modulation $a_x$. The modulation comes from the **coefficient of position** in $p_j\circ\Phi_{i\tau}$, so each contributing coefficient has norm at most $C e^{-\kappa i\tau}$ by forward contraction on incoming covectors, independently of any intermediate frames. Thus
$$
         \mathbb E|a_x|^2\le C\mu_* \tau\sum_{i=1}^k e^{-2\kappa i\tau}
                    \le C'\mu_* .
\tag{38}
$$
Indeed the sum times $\tau$ is at most $\int_0^\infty e^{-2\kappa r}\,dr$ by monotonicity. All fixed moments are uniformly bounded by Gaussianity. No uniform estimate on $b_x$ is needed.

Put $d_t=\sup_x (J_t^u(x))^{-1/2}$. For every $N$ the displaced vector satisfies
$$
 |\langle e^{ia_x\cdot y} f_{t,x}(y+b_x), g_{(v,p)}\rangle|
               \le C_N d_t\,\langle p-a_x\rangle^{-N}.
\tag{39}
$$
The sup norm of every fixed derivative of (37) is $O_N(d_t)$ by (36), uniformly under translation. Integrate by parts against the modulation difference, using the uniform $L^1$ norms of the derivatives of the translated Gaussian. Averaging, using $\langle p-a_x\rangle^{-N}\le C_N\langle a_x\rangle^N\langle p\rangle^{-N}$, gives
$$
                  \sup_x|\langle\psi_x,g_{(v,p)}\rangle|
                           \le C_N d_t\langle p\rangle^{-N}.
$$
Here one multiplies by the initial patch cutoff and extends by zero. For fixed $t,k$ this is a continuous Schwartz family, as follows from the finite product representation. The bounds are independent of the choice of $x$ in the two patches. In particular the supremum is taken **after** averaging. Equations (30) and (31), followed by the finite initial partition sum, now give
$$
       0\le F((T_\tau H_\tau)^k |f\rangle\langle f|)\le C_f d_t^2 .
\tag{40}
$$
This is uniform for arbitrarily long times.

Some terminal test of this type has strictly positive $F$. Otherwise polarization gives zero on every local finite-rank test. Such tests span a dense subspace in the continuous Schwartz topology by the kernel identification, a partition of unity and density of tensor products in Schwartz space. For example truncate kernels smoothly to a large box, expand there in a smooth periodic Fourier series and multiply by product cutoffs equal to one on the truncated support. This gives finite sums to arbitrary accuracy, uniformly for a compact family, and the continuous coefficients can be included in the first vector. This would contradict (26).

For that test, (33) and (40) imply
$$
                 e^{-2\beta_* t}F(|f\rangle\langle f|)
                      \le C_f\,\exp(-\inf_x\log J_t^u(x)).
$$
Taking logarithms, dividing by $t$ and passing to the lower limit proves $2\beta_*\ge\gamma_0$. This proves (1). If the required $R$ failed for any fixed $0<\delta<\gamma_0$, one could choose $s_j\ge j$ and $0\le\beta_j\le(\gamma_0-\delta)/2$, since $i\lambda=\beta+i s$ for $\lambda=s-i\beta$. This contradicts (1), including the closed lower edge of the strip. $\square$

### Check in constant curvature

If the curvature is $-a^2$, $a>0$, transverse Jacobi fields in the unstable graph have initial data $(w,aw)$. The Jacobi equation gives the pair $e^{at}(\mathcal P_t w,a\mathcal P_t w)$, with $\mathcal P_t$ parallel transport. In the Sasaki metric $J_t^u=e^{nat}$, so the proposed limiting lower bound is $na/2$. In particular on a closed curvature $-1$ surface it is $1/2$. This checks the normalization of the exponent independently of the choice of frames in (36).
