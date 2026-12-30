# String breaking on the two-cusp strip

**PC-11333 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Scope and physical normalization

We solve a classical effective-string problem on the spacelike regulator contour of the fundamental soft loop. The comparison is between an unbreakable string and the same string allowed to nucleate massive boundaries. All surface and boundary costs are local. The results include a coefficient, a rapidity versus length cutoff law, and a separation of the static and rapidity scales for breaking. No equivalence of this model to either four-dimensional gauge theory is claimed.

Use units with light speed and Planck's constant one. Take the convention in which the coefficient of the rapidity gap $Y$ in the logarithm of the soft function is $K_q$, after subtraction of local counterterms. In particular a difference at $b,b_0$ is the coefficient in the logarithm of the ratio. This agrees with the gap convention in [the vacuum soft-function calculation, Eqs. (2), (5), (6)](https://arxiv.org/pdf/2606.19221). Factors or signs in other rapidity anomalous dimensions must be converted first. We compute an extensive coefficient, equivalently a slope between gaps $Y$ and $cY$ for fixed $c>1$ when the length cutoff is removed sufficiently fast. A bounded error in a logarithm does not imply convergence of its pointwise derivative.

In the $(t,x,z)$ subspace of Minkowski space, with the other transverse coordinate fixed, put
$$
 H=b/2>0,\quad a=Y/2,\quad w=\sinh a,\quad
 v=\tanh a,\quad e=\operatorname{sech}a.
$$
The rectangle $B=[0,2H]\times[-L,L]$ has boundary time $t_0=v|z|$. The two outward unit spacelike directions at each cusp have $(t,z)=(\sinh a,\pm\cosh a)$, with time-positive inner product $\cosh Y$. Reversing both time components leaves the model invariant. $L$ is the **projected** half-length, the invariant ray length is $eL$. This distinction matters when taking the lightlike limit.

### Model assumptions

* Maximize spacelike graph area in the time coordinate. The admissible $t$ are all real 1-Lipschitz functions on $B$ with trace $t_0$ on its boundary. Null pieces are allowed as a closure. The area density is $F(\nabla t)=\sqrt{1-|\nabla t|^2}$. We adopt the real suppression $\exp(-\text{action})$ at the selected extremum. This is a saddle prescription. We do not derive a Minkowski path integral contour or include fluctuations.
* The string tension is $\sigma>0$. Write $M=m/\sigma>0$ for the length associated with the mass of **one** screening boundary. A fixed $r>0$ keeps a layer of flux adjacent to each source. The hole set $U$ can be empty or any finite union of Jordan interiors with disjoint closures, piecewise regular $C^1$ boundaries, and closures in $[r,2H-r]\times(-L,L)$. If $H\le r$, only the empty set is allowed. The field $t$ is extended across holes as a common Lipschitz graph, with no area cost there. In units of tension the action is
$$
 I(t,U)=\int_{B\setminus U} F(\nabla t)\,dx\,dz+
 M\int_{\partial U}\sqrt{dx^2+dz^2-dt^2}.
 \tag{1}
$$
The second integral means length along each parametrized trace. We impose no symmetry, maximum hole count or preferred shape in the optimization. The collar $r$ models the finite size of the screened endpoint. It is extra effective input.
* Compare the pure value $S_0=\sup_t I(t,\varnothing)$ with both screened prescriptions
$$
 S_-=\sup_t\inf_U I(t,U),\qquad S_+=\inf_U\sup_t I(t,U).
$$
Always $S_-\le S_+$. The orders bracket possible saddle choices within this model. There is no minimax interchange assumption and no claim that they bound the gauge path integral.

These assumptions draw on the [worldsheet-hole picture](https://arxiv.org/abs/hep-lat/9907023) and [massive interfaces in string decay, Eq. (8)](https://arxiv.org/pdf/0904.1728). A related [two-cusp strong-coupling calculation](https://arxiv.org/abs/2608.10083) concerns a conformal holographic theory. The problem here is flat, with finite rapidity, a boundary mass and free holes. The question of comparing matter contents is posed in [the energy correlator review](https://arxiv.org/abs/2506.09119).

## 2. Result

Define the static widths $W_0=2H$ and $W_-=W_+=2\min(H,r+M)$. At $Y=0$ the long-strip energy is $\sigma W_i$. For nonzero rapidity subtract the two flat arms,
$$
 E_i=S_i-2LeW_i,\qquad i=0,-,+ .
$$
This normalization removes their invariant length cost, with the static ground-sector width appropriate to each case. End costs bounded at fixed $b$ do not affect the answer. Define
$$
 A=\operatorname{arsinh}\min(w,L/b),\qquad
 C_0=\frac{b^2}{2\pi},\qquad
 R_s\cos(r/R_s)=M,\quad h_s=R_s\sin(r/R_s),\quad
 C_s=R_s r+M h_s .                                      \tag{2}
$$
Here and below choose the branch with trigonometric arguments in $(0,\pi/2]$ and cosine positive when the right hand side is positive.

For $H>r$ put $D=H-r$. Introduce
$$
 f(\delta)=\tfrac12(\sec\delta+\sin\delta/\delta),\quad
 \delta_0(D)=\frac{\pi D}{2(r+D)},\qquad
 h_s\delta_s(D)/\cos\delta_s(D)=D.
$$
Let $D_j$ be the unique solution of $D f(\delta_j(D))=M$ for $j=0,s$.

**Theorem.** Uniformly for $w\ge1$, $L\ge 2b$, at fixed $b,r,M$, with errors bounded independently of $w,L$,

1. $E_0=2A C_0+O(1)$ for every $b$.
2. $0<D_0<D_s<M$. Both screened orders satisfy
   $$
   E_\pm=2A C_0+O(1)\quad(H\le r+D_0),\qquad
   E_\pm=2A C_s+O(1)\quad(H\ge r+D_s).
   \tag{3}
   $$
3. If $D_0<D<D_s$, solve
   $$
    D f(\delta)=M,\quad P=D/\delta,\quad h=P\cos\delta,
    \quad R\sin(r/R)=h,\quad B_l=R\cos(r/R),\quad B_i=P\sin\delta .
   $$
   Then
   $$
   C_*=Rr-h B_l+2Mh,\qquad
   E_-=2A C_*+O(1),\quad
   E_-\le E_+\le 2A\min(C_0,C_s)+O(1).
   \tag{4}
   $$
   $C_*$ joins $C_0$ and $C_s$ continuously with matching first derivatives. It is strictly increasing across this interval. We leave the exact $S_+$ coefficient there open.

On each branch with a determined coefficient $C$, the model contribution to $K_q$ is $-\sigma C$ when $A/a\to1$, up to a $b$-independent convention. In particular this holds with the length taken large first, in the sense of equal iterated upper and lower limiting slopes. Equivalently one can use any fixed positive invariant length $eL$ as $Y\to\infty$. No existence of a separate limit of the bounded end terms is needed. If $L/b$ instead grows as $\exp(\rho a)$, $0<\rho<1$, the slope is multiplied by $\rho$. At fixed projected length it vanishes, since even the no-hole action is bounded by the projected area. These statements concern the model and the order of limits at **fixed** $b$. They follow from $\operatorname{arsinh} u=\log(2u)+o(1)$ at infinity.

One consequence is a test using only differences. For fixed $\xi>1$ and both distances on the large-distance branch, the model predicts
$$
 \frac{K_q(\xi b)-K_q(b)}{(\xi^2-1)b^2}
   =-\frac{\sigma}{2\pi}\quad\text{(intact)},\qquad
   =0\quad\text{(breakable)}.                          \tag{5}
$$
The plateau is already compulsory in (3) for a nonempty interval **below** the static breaking distance $2(r+M)$. Thus even the same local action need not give the same breaking scale in the two observables.

## 3. Slicing and the lower bound

The analytic tools used here are elementary calculus and inequalities, Rademacher's differentiability theorem for Lipschitz functions, change of variables, Fubini, the one-dimensional area formula for Lipschitz maps (integration counting preimages), and integration by parts on piecewise smooth regions. We specify the uses of these standard theorems. All bulk gradients are almost everywhere gradients. On curves use the almost everywhere derivative of the Lipschitz trace.

At $t=t_0$ a slice at fixed $z$ with no hole costs $2He$ per unit $z$. A slice with a hole retains at least $2r$ of width and pays at least two boundary crossings of length density $e$ each. Indeed $ds^2=dx^2+e^2 dz^2$ there, and integrating $e|dz|$ counts crossings for almost every level by the one-dimensional area formula. Thus $S_-\ge 2LeW_-$. At $v=0$, (1) is at most its value at $t=0$ for each fixed $U$. Use either no hole or the rectangle spanning the core $[r,2H-r]$ up to bounded end strips. Its two end edges cost at most $4MD$ total. This proves the static assertion for both orders and trivially for the pure strip.

For a stronger bound take any fixed symmetric profile $g(x)$, piecewise smooth, zero at the outside endpoints, positive inside, nondecreasing to $H$, with $|g'|\le1$. Set $G=g(H)\le H$, and
$$
 t=\min\left(\sqrt{v^2z^2+g(x)^2},\ vL+L-|z|\right).
 \tag{6}
$$
The first graph has gradient squared $(v^4z^2+g^2g'^2)/(v^2z^2+g^2)\le1$. Both pieces are 1-Lipschitz and the minimum has the required trace. The cap only affects $|z|\ge L-G$. Before capping, the substitution $vz=g(x)\sinh\eta$ gives
$$
 dx^2+dz^2-dt^2=(1-g'^2)dx^2+g^2d\eta^2+e^2dz^2.       \tag{7}
$$
On the central band $|\eta|\le A'=\operatorname{arsinh}\min(w,vL/(2G))$ we are below the cap. Dropping the last positive semidefinite form bounds area below by $p(x)\,dx\,d\eta$, $p=g\sqrt{1-g'^2}$, and curve length below by $g|d\eta|$. This follows for area by expanding the two-by-two determinant. At a seam of $g$, tangential traces obey the same length bound. The coordinates are regular piecewise in the interior, and on the hole boundaries $g$ is bounded away from zero. The outer edges have zero bulk measure.

For almost every central $\eta$, an uncut slice contributes at least $2\int_0^H p$. If the slice meets a hole, it contributes at least $2\int_0^r p+2M g(r)$ including boundary lengths, by counting crossings in $\eta$. The area formula applies also to multiple holes and nonmonotone arcs. Hence the central contribution is at least $2A' C[g]$, where
$$
 C[g]=2\left(\int_0^r p + \min\left\{\int_r^H p,Mg(r)\right\}\right).
 \tag{8}
$$
Use $2\int_0^H p$ for the pure strip or $H\le r$.

To retain the arm subtraction, write $Z=G\sinh A'/v\le L/2$. For $Z<|z|<L-G$ the area density is at least $e v|z|/\sqrt{v^2z^2+G^2}$ by (6). Equation (7) bounds boundary length below by $e|dz|$. Slicing in $z$ therefore gives at least the static width times the displayed area bound. The integral over $z\ge0$ of $1-vz/\sqrt{v^2z^2+G^2}$ is $G/v$. Omitting the end pieces and charging the full flat cost of $|z|\le Z$ loses only $O(1)$ since $eZ\le G$ and $v\ge1/\sqrt2$. Also $A'=A+O(1)$ because the two length cutoffs differ by a factor bounded above and below for fixed profile. This proves
$$
 E_-\ge 2A C[g]-O(1)                                   \tag{9}
$$
and the corresponding pure bound. Nothing in the error depends on the holes.

## 4. Profiles and thresholds

To motivate the trial shapes, on each smooth segment of (8) the integrand $p=g\sqrt{1-g'^2}$ has no explicit $x$ dependence. Its formal first integral is $p-g'\partial_{g'}p=g/\sqrt{1-g'^2}=N$, a constant. The increasing circular arcs in the $(g,Ng')$ plane give sine profiles. The derivative $\partial_{g'}p=-Ng'$ suggests the boundary condition $Ng'=M$ at a free massive end. This calculation is only a way to select trials. The proof of optimality will use inequalities and requires no regularity or existence theorem for an extremizer.

The pure trial is $g=R_0\sin(x/R_0)$ on $[0,H]$, $R_0=2H/\pi$, reflected on the other half. For the other trials take
$$
 g=R\sin(x/R)\ (0\le x\le r),\qquad
 g=P\cos((H-x)/P)\ (r\le x\le H),\qquad
 h=R\sin(r/R)=P\cos(D/P).
 \tag{10}
$$
The pure trial has $P=R=R_0$ when $D>0$. The screened trial has $R=R_s$. For each $h>0$ there is a unique $P>2D/\pi$ by strict increase of $P\cos(D/P)$ from zero to infinity. The same reasoning gives $R_s$. On $R\ge2r/\pi$, $R\sin(r/R)$ increases strictly from $2r/\pi$ to $r$ in the limit, since $\sin u-u\cos u>0$ for $0<u\le\pi/2$.

Writing $\delta=D/P$, $B_l=R\cos(r/R)$ and $B_i=P\sin\delta$, direct integration gives
$$
 2J_l=2\int_0^r p=Rr-hB_l,\qquad
 2J_i=2\int_r^H p=PD+hB_i,\qquad J_i/h=D f(\delta).
 \tag{11}
$$
Here $p=g^2/R$ on the left and $g^2/P$ on the inside. Thus the pure profile gives $C_0=H R_0$ if $D f(\delta_0)\le M$. The screened profile gives $C_s$ if $D f(\delta_s)\ge M$. In the pure problem the uncut value always applies.

Both angles increase strictly from zero toward $\pi/2$ as $D$ increases. The function $f$ starts at 1 and is strictly increasing. Indeed $(\sec\delta)'\ge\delta$, whereas the magnitude of the derivative of $\int_0^1\cos(u\delta)du$ is at most $\delta/3$. This gives unique thresholds in $(0,M)$. At $D\le M$, $R_0<R_s$ since $\alpha+\cos\alpha<\pi/2$ for $\alpha=r/R_s<\pi/2$. Hence $h_0=R_0\sin(r/R_0)<h_s$. At fixed $D$ the angle decreases with $h$ by $h=D\cos\delta/\delta$. Therefore $\delta_0>\delta_s$, proving $D_0<D_s$.

In the intermediate interval the equality $D f(\delta)=M$ picks $h_0<h<h_s$ and a unique $R_0<R<R_s$. Then $B_i<B_l<M$, since $r/R+\delta<\pi/2$ gives $h\tan\delta<h\cot(r/R)$. Define
$$
 \lambda=\frac{B_l-B_i}{M-B_i},\qquad
 k=1-\lambda,\qquad B_l=kB_i+\lambda M.                \tag{12}
$$
This is a genuine convex weight. For the screened profile use $\lambda=1$, so the last identity still holds. In each case the lower coefficient equals
$$
 2(J_l+kJ_i+\lambda Mh)=Rr+kPD+\lambda Mh.              \tag{13}
$$
For the intermediate case it also equals $C_*$ of (4). Differentiating (11) with $r$ fixed gives $dJ_l=-B_l\,dh$ and $dJ_i=P\,dD+B_i\,dh$ using (10). In the intermediate interval $J_i=Mh$, so $dC_*/dD=2kP$. The pure and screened endpoint profiles are recovered continuously with $\lambda=0,1$, respectively. Thus the derivatives in $D$ join $2R_0$ and zero as asserted. These lower bounds do not by themselves show optimality.

## 5. Upper bounds by a divergence-free field

We give explicit fields to bound **every** graph, including ones lacking boost symmetry. Work by reflection in $x=H$ and $z=0$ for the fields only, with no such restriction on $t$. Use coordinates $(x,z)$ and a stream function $\phi$, setting
$$
 (n_x,n_z)=(-\phi_z,\phi_x).
$$
An upward jump $j=\phi_{\rm right}-\phi_{\rm left}$ across $x=s(z)$ contributes a line field $j(s',1)\,dz$, by distributional differentiation. Fields with this convention have zero divergence. A continuous join of two stream functions needs no line term even if the gradients jump. Reflect $\phi$ oddly about each midline. We will have trace zero along the two midlines almost everywhere.

For a bulk weight $c\ge0$ and $|u|\le1$, Cauchy-Schwarz on $(\sqrt{1-|u|^2},u)$ gives
$$
 c F(u)\le\sqrt{c^2+|n|^2}-n\cdot u .
$$
Likewise along a line of weight $l$,
$$
 l\sqrt{1+s'^2-\dot t^2}
 \le\sqrt{1+s'^2}\sqrt{l^2+j^2}-j\dot t,               \tag{14}
$$
where the dot is the derivative along the line with parameter $z$. The bulk and line pairings against $d(t-t_0)$ sum to zero. To see this, integrate by parts on the smooth patches. The two traces of the stream function on a jump give the tangential derivative of its jump as the net flux, canceled by integrating $j\,d(t-t_0)$ along the jump. Endpoint terms cancel at joins or vanish where $j=0$ or $t=t_0$. Equivalently this is the weak curl identity, first for smooth test functions and then for Lipschitz traces by integration by parts on each arc. In the fields below the only unbounded bulk gradients for fixed cutoffs occur near the outside cusps, with finite integral as seen from the central field below. One can excise a distance $\epsilon$ from the side, where $|t-t_0|\le\epsilon$ and $\int|\phi_z|dz$ stays bounded since the stream is bounded with a fixed number of monotone pieces in $z$ there. For the curved tip below the jump vanishes and the arcs can be cut short and passed to the limit. These observations justify the pairing without differentiability of $t$ across a seam.

Consequently on $z>0$ we can use the pointwise costs
$$
 Q_c=\sqrt{c^2+|n|^2}-v n_z,\qquad
 T_l=\sqrt{1+s'^2}\sqrt{l^2+j^2}-v j                     \tag{15}
$$
and use reflection for $z<0$. These costs are nonnegative. The replacement of $dt$ by $dt_0$ applies to the sum over the entire rectangle, including the lines. Regional estimates below refer to the contributions to this global upper bound. All estimates apply to the action in units of tension.

### Central field and its integral

On a sine piece $g=R\sin(x/R)$ put $p_0=R g'/g=\cot(x/R)$. Use
$$
 \phi=-\min\{z p_0,\ W(q-x)\},\qquad
 q=d+R\cos(d/R),\quad 0<x<d.                            \tag{16}
$$
Here $d$ is the end of the piece, and $W$ a positive multiple of $w$. In the first branch $n_x=p_0$, $n_z=Rz/g^2$, since $p_0'=-R/g^2$. The switch occurs at
$$
 z=W g\,\frac{q-x}{R\cos(x/R)}.
$$
The fraction is at least 1 by the unit Lipschitz bound on cosine and at most $1+\pi/2$ by $\cos u\ge2(\pi/2-u)/\pi$ on this quadrant. Endpoint values use limits. The clamped branch has $(n_x,n_z)=(0,W)$. In particular $|\phi|$ is bounded and the unclamped region near $x=0$ has height $O(Wx)$, with both field components $O((1+W)/x)$ there.

For a cosine piece $g=P\cos((H-x)/P)$ the unclamped stream $-kzP g'/g$ has the same formulas with scale $P$ and multiplier $k$. In general, on an unclamped piece of scale $N$ and weight $c$ the integral of the reflected cost for $|z|\le z_m$ is
$$
 cN\big[\operatorname{arsinh} y + y\sqrt{1+y^2}-v y^2\big],
 \qquad y=z_m/g.                                        \tag{17}
$$
Indeed $1+(Ng'/g)^2=N^2/g^2$ and the cost is $cN(\sqrt{1+(z/g)^2}-vz/g)/g$ on $z>0$. A vertical jump $j=l z/h$ gives exactly (17) with $cN=lh$ and $g=h$. We already included both signs of $z$ here, and only one half in $x$.

For $y\le C w$, with $C$ fixed, the two algebraic terms in brackets have sum at most $1/2+C^2/2$ since $1-v\le1/(2w^2)$. If also $z_m\le L$ then
$$
 \operatorname{arsinh} y\le A+\log\max(1,C,b/g).
$$
This uses $\operatorname{arsinh}(su)-\operatorname{arsinh}u\le\log s$ for $s\ge1$. The extra logarithm is integrable even on the outside piece since $g\ge 2x/\pi$ there. The clamped cost $\sqrt{1+W^2}-vW$ is $O(1/w)$ when $W$ is a fixed positive multiple of $w$, and is **exactly** $e$ when $W=w$. These bounds control the coefficient without assuming a stationary solution.

### Intact sheet and static screened branch

For the pure strip take $d=H$, $R=R_0$, $q=H$, $W=w$ in (16). Its trace at $H$ is zero. Charge the clamped part to the flat subtraction $2LeW_0$. Equations (16) and (17) bound the remainder by $2A R_0 H+O(1)$ after both halves in $x$. This also bounds either screened order with the same subtraction whenever $H\le r+M$, by using no hole.

For $D\ge M$ use one rectangular hole extending over the whole core in $x$ and stopping short of $\pm L$ by an arbitrarily small amount. For an upper bound one may extend the two vertical mass integrals to the ends, add at most $4MD$ for the two horizontal edges, and bound the extra bulk in the end strips by its projected area. This bound is uniform in $t$ and permits taking the end-strip width to zero. It suffices therefore to bound two full collars with full vertical mass lines. Use (16) with $d=r$, $R=R_s$, $q=r+M$, $W=w$, and stream zero inside the core. The jump at $r$ is $M\min(z/h_s,w)$, so (17) applies to its first part and the remainder costs $Me$ per unit $z$. The clamped bulk and line contributions together are covered by $2LeW_+$. The remaining bound is $2A(R_s r+M h_s)+O(1)$. This proves the two orders agree in the large-distance region even with arbitrarily many competing holes.

## 6. Closing a hole before static breaking

It remains to justify the stronger result at $0<D<M$. Here the subtraction still uses $2H$. A hole of arbitrarily large invariant length would overpay the static energy. We give the closure construction explicitly.

Take either the screened profile with $\lambda=1$ (allowed for **any** $0<D<M$ for an upper bound) or the intermediate profile with (12). Bound the action
$$
 k I(t,\varnothing)+\lambda I(t,U),\qquad k=1-\lambda.
 \tag{18}
$$
For each $t$ this bounds $\inf_U I(t,U)$ from above. For $\lambda=1$ it bounds $S_+$ after taking the supremum over $t$ and choosing the displayed trial hole. The mixed bound alone gives no such inference for $S_+$.

Set $Z_1=w hD/M$, $Z_2=Z_1+wD$. First suppose $L>Z_2$. For $0\le z\le Z_1$ the hole covers the core. On the collar use (16) with $d=r$, $q=r+B_l$, $W=w$. At $r$ it is unclamped since $Z_1<wh$. In the core use the unclamped stream $-kzP g'/g$, zero for $k=0$. The jump is precisely $\lambda M z/h$ by (12). Thus the bulk and line bounds (17) give at most
$$
 2A(Rr+kPD+\lambda Mh)+O(1)                            \tag{19}
$$
for this central part including reflections. The bounds on $y$ hold since $g\ge h$ in the core, and the clamped collar contributes $O(1)$ over a length $O(w)$. No static credit is needed here.

On $Z_1<z<Z_2$ write
$$
 u=(Z_2-z)/(wD),\qquad s=H-Du^{2/3}.
$$
The hole cross-section is $(s,2H-s)$. It closes at $H$ and the reflected hole closes likewise at negative $z$. The arcs are piecewise regular, including at the tip when parametrized by $x$. Let $\phi_l^1(x)$ and $\phi_i^1(x)$ denote the collar and core streams just obtained at $Z_1$. In the closure region prescribe the stream on the left half by
$$
 \begin{array}{ll}
 0<x<r: & u\phi_l^1(x)-(1-u)w(H-x),\\
 r<x<H: & u\phi_i^1(x)-(1-u)kw(H-x)
               -\mathbf 1_{x<s}\,\lambda w(H-x).
 \end{array}                                            \tag{20}
$$
There is no jump at $r$ in this open region, because $\phi_i^1(r)-\phi_l^1(r)=\lambda wD$. At $s$ the jump is $j=\lambda wD u^{2/3}$ and attaches continuously to the vertical jump at $Z_1$. The initial and final horizontal traces match the central field and $-w(H-x)$ respectively, almost everywhere. Use $-w(H-x)$ from $Z_2$ to $L$ with no hole. The cost there is exactly the flat-arm cost.

Here is a uniform bound on (20). On the collar, $(\phi_l^1)'$ is either $w$ or $RZ_1/g^2$, bounded above and below by fixed positive multiples of $w$. For the upper bound on the latter use $Z_1\le(1+\pi/2)wg$ in the unclamped part. In the core $(\phi_i^1)'=kPZ_1/g^2$ is similarly comparable to $kw$ when $k>0$. Both initial streams are $O(w)$. Off the jump, $n_x=O(1)$ from the derivative of $u$, while $n_z$ is comparable to $w$ wherever the area weight $c$ is positive (constants can depend on the fixed parameters). Indeed in the core $c=k+\lambda\mathbf 1_{x<s}$ and the extra term adds $\lambda w$ to $n_z$ on $x<s$. Where $c=0$ the field is zero. Thus
$$
 Q_c\le (1-v)n_z+\frac{c^2+n_x^2}{2n_z}=O(1/w)
$$
on the positive-weight region, costing $O(1)$ in total.

For the arc $l=\lambda M>0$, $s'=2u^{-1/3}/(3w)$. From (15) and $\sqrt{1+y^2}\le1+y^2/2$,
$$
 T_l\le (1-v)j+\frac{l^2}{2j}
        +\frac{s'^2}{2}(l+j).
$$
The first term integrates to $O(1)$ since $j\le wD$. The second integrates to $O(1)$ because $|dz|=wD\,du$ and $u^{-2/3}$ is integrable. The same holds for the last term since $s'^2=4u^{-2/3}/(9w^2)$. In particular no rapidity logarithm was spent on the closing arcs. The remaining flat-arm cost fits in the subtraction for $H<r+M$. This proves (19) for the excess.

If $L\le Z_2$, use the rectangle up to arbitrarily thin end strips as in Section 5, now in (18). Use the same central fields all the way to $L$ with the clamp parameter replaced by $W=w(1+D/M+D/h)$. Then $L<Wh$ and the jump remains $\lambda Mz/h$. All unclamped cutoffs still satisfy $y\le Cw$ for fixed parameters. The clamped part costs $O(1)$ since $L=O(w)$, and the horizontal edges cost $O(1)$. This proves the bound uniformly also in this case.

Combining (19) with (9) and (13) proves the theorem. In the intermediate interval the two single choices, no hole and one tapered hole, give the upper bound for $E_+$ in (4).

## 7. Consequences and a numerical certificate

### Explicit finite-cutoff bounds

The errors can be made uniform enough to take some joint limits. For $w\ge1$, $L\ge2b$, choose a row below and put $A_d=\operatorname{arsinh}\min(w,L/(2d))$.

| case | $d$ | $G$ | $W$ | $C$ | $B_{\rm end}$ |
|---|---:|---:|---:|---:|---:|
| pure, any $b$ | $H$ | $R_0$ | $2H$ | $C_0$ | $0$ |
| either screened order, $D\ge M$ | $r$ | $h_s$ | $2(r+M)$ | $C_s$ | $4MD$ |

For the corresponding excess,
$$
 2C(A_d-\log\sqrt2)-6WG
 \ \le\ E\ \le\
 2C(A_d+6+\log\pi)+B_{\rm end}.                         \tag{21}
$$
For the lower bound in the screened row, continue the outer sine profile by the **constant** $h_s$ across the core. This still gives $C_s$ in (8), since $Dh_s\ge Mh_s$. In both rows $G\le d$ and hence $A'\ge A_d-\log\sqrt2$. The losses estimated in Section 3 total at most $2W(eZ+eG+eG/v)\le6WG$. For the upper bound in Section 5 use $y\le3w$ in (17), so that the algebraic terms cost at most 5. The excess over $A_d$ of the inverse hyperbolic sine is bounded by $\log(\pi d/x)$ because $g\ge2x/\pi$ and $\pi>3$. Its mean over the collar is $1+\log\pi$, and the line at $x=d$ obeys the same bound with $\log\pi$ alone. The horizontal end costs give the last column.

For example, fix a positive invariant ray length, $r,M$ and let $b/r\to\infty$ with $b/r=o(Y)$. Then $A_d/a\to1$ in both rows, and (21) gives $E_0/(Y b^2)\to1/(2\pi)$ and $E_\pm/Y\to C_s$. The latter uses the explicit cost of the hole ends. This joint limit would not follow from a bound at fixed $b$ alone.

### A parametrically earlier signal

Keep $r$ fixed and take $M/r\to\infty$ **after** extracting the rapidity coefficients. Then $R_s/M\to1$, $h_s/r\to1$, $C_s\sim 2Mr$, by (2). Both thresholds satisfy
$$
 D_0\sim D_s\sim\sqrt{\pi Mr},\qquad
 \frac{2(r+D_s)}{2(r+M)}\sim\sqrt{\pi r/M}.
$$
Indeed both $D_j/r$ must tend to infinity, since for bounded $D_j/r$ their angles stay away from $\pi/2$ and $D_j f/r$ stays bounded. For the pure angle,
$\pi/2-\delta_0=\pi r/[2(r+D_0)]$. For the screened one, $\cos\delta_s=h_s\delta_s/D_s$. In both cases $\delta_j\to\pi/2$ and $\cos\delta_j\sim\pi r/(2D_j)$. Now use $f\sim1/(2\cos\delta_j)$ in the threshold equation. This separation of scales comes from the area available per rapidity interval compared with the boundary length available in that same interval.

In fact the **whole static energy curve** only fixes $r+M$ once $\sigma$ is fixed. At fixed $r+M$ and $r\downarrow0$ the plateau coefficient tends to zero, whereas at $M\downarrow0$ it tends to $2(r+M)^2/\pi$ in the sense that their difference tends to zero. This follows by rescaling the preceding limit and by $r/R_s\to\pi/2$ in the second limit. Hence even complete static data in this family cannot determine the rapidity curve.

### Cost of nucleating an additional boundary

Add $\tau\ge0$ in area units per connected hole to (1). For fixed $\tau$ all leading results survive. The lower bounds only increase and the upper constructions use at most one hole. More generally, take $b\ge2(r+D_s)$, $eL$ fixed positive, and $\tau/Y\to\theta\in[0,\infty]$. For the infimum-over-holes outside the supremum, one obtains
$$
 \lim_{Y\to\infty} S_+(\tau)/Y=\min(C_0,C_s+\theta).
$$
The empty choice costs $S_0$. Every nonempty choice costs at least $S_+(0)+\tau$ after maximization, and the single-hole construction attains $Y C_s+O(1)+\tau$. The flat-arm terms here are bounded. Thus taking an infinite penalty first can give a different answer from making any finite penalty very large after taking the rapidity limit. This is a statement about a cost parameter, with no identification of $\tau$ with the number of colors or a quark mass.

### Certified example

In arbitrary length units take $r=1/4$, $M=1$. Define $b_j=2(r+D_j)$ for $j=0,s$ and $b_{\rm static}=2(r+M)$. The following are outward-rounded enclosures from the accompanying program.

| quantity | lower | upper |
|---|---:|---:|
| $b_0$ | 1.7752406348 | 1.7752406349 |
| $b_s$ | 1.7848821887 | 1.7848821888 |
| $b_{\rm static}$ | 2.5 | 2.5 |
| $C_s$ | 0.5050998631 | 0.5050998632 |
| $C_0$ at $b=89/50$ | 0.5042665216 | 0.5042665217 |
| $C_*$ at $b=89/50$ | 0.5039220950 | 0.5039220951 |

The last two rows and $C_s$ exhibit a strict difference between the mixed value and taking the lesser of the two separate coefficients. These are model calculations with no fitted data.

The program expands polynomial identities over the rationals, including the pullback, the flux and support formulas, both circular arc differentials, and the matching and tip conditions. It tests integrability of the explicit powers at the tip. Its interval endpoints are integer multiples of $2^{-180}$, rounded outward at every operation. Sine and cosine on $[0,2]$ use Taylor polynomials of degrees 51 and 50 respectively with remainder bounded by $2^{n+1}/(n+1)!$ at degree $n$. It brackets $\pi/2$ by the unique cosine zero in $[1,2]$ and the other roots by opposite certified signs using Section 4. For example the threshold equations in the angle variable use $D=r\delta/(\pi/2-\delta)$ or $D=h_s\delta/\cos\delta$. The nine negative controls change a metric sign, a flux sign, a primitive coefficient, the line mass, the closure stream, the tip exponent, the cutoff allowance, the threshold normalization and the interior coefficient. Each must fail its intended test. These finite checks supplement the analytic proof. They cannot certify an infinite-dimensional extremum or a physical matching assumption.

## 8. What remains open for PC-11333

The comparison gives a mechanism and a falsifiable conditional prediction. A sufficient matching condition, for either gauge theory separately, is that after the arm removal its renormalized soft logarithm in the indicated limit be
$$
 B(Y,\mu)-\sigma E_i(b,Y,L)+R(b,Y,L,\mu),\qquad
 R(b,Y,L,\mu)-R(b_0,Y,L,\mu)=o(Y)
$$
at each fixed pair of distances on the claimed branch, with $B$ independent of $b$ and $A/a\to1$. Subtraction and division by $Y$ give (5). The string tension used for an intact prediction would have to be matched within that theory. A screened theory need not have the same tension. A bound on an error only relative to the **total** long-arm area would be insufficient, since that area can grow much faster than $Y$.

No such matching estimate has been established here. In particular, there is no derivation of the real maximal graph prescription for the timelike coordinate, of the hole optimization from the fermion determinant, or of an error bound for quantum fluctuations, short-distance parts of the nearly null surface, and other saddles. The hard minimum distance $r$ is phenomenological. String breaking in a static Wilson rectangle alone supplies none of these controls. Within the model the remaining narrower mathematical gap is the exact $S_+$ coefficient between $D_0$ and $D_s$.

The available [pure SU(3) soft-loop study, Fig. 4 and adjacent discussion](https://arxiv.org/pdf/2606.19221) reports flattening already around half a femtometer and includes a coarse-lattice comparison of quenched and dynamical double ratios. That observation cautions against interpreting the intact quadratic term as an established description of the measured range. The [continuum dynamical determination](https://arxiv.org/abs/2511.22547) uses a different extraction, and a [chiral effective calculation](https://arxiv.org/abs/2611.09297) also finds near constancy in its regime. None of these is used to set the parameters or certify the theorem. A matched test would measure the ratio of soft loops at $b$ and $\xi b$ at two rapidity gaps in each theory, remove arm terms, divide the change in its logarithm by the gap change and by $(\xi^2-1)b^2$ with the larger distance in the numerator, and compare to (5). One should separately test length convergence and measure the static energy. No matched lattice simulation or determination of the actual asymptotic gauge-theory kernels is supplied here.
