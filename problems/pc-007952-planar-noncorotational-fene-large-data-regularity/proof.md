# A global large-data class for the planar FENE system via a corrected vorticity

**PC-7952 (PC-007952) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

On $\mathbb R^2_x\times B_q$, $B=\{|q|<1\}$, set
$$
 \rho=1-|q|^2,\qquad U=-k\log\rho,\qquad
 M=(k+1)\rho^k/\pi,\qquad H=L^2(B,M\,dq),\qquad h=\psi/M-1 .
$$
Write $A_{ij}=\partial_j u_i$, $D_t=\partial_t+u\cdot\nabla_x$,
$\omega=\partial_1u_2-\partial_2u_1$ and $D^j=\nabla_x^j$ (the full derivative tensor).
We use exactly
$$
 D_tu-\Delta u+\nabla p=\operatorname{div}\tau,\qquad \operatorname{div}u=0,
 \qquad \tau=\int_B q\otimes\nabla_q U\,M(1+h)\,dq ,
 \tag{1}
$$
$$
 M D_th=\nabla_q\cdot\big(M\nabla_qh-MAq(1+h)\big).
 \tag{2}
$$
Divergence of a tensor acts on its last index. We take the no-flux formulation of (2), testing against functions up to the boundary. The mean of $h$ in $H$ is zero at each $x$. All norms of configuration functions take the $H$ norm first. In particular $\|h\|_2=\|\psi-M\|_{L^2(dx\,dq/M)}$. A subscript $p$ alone denotes the spatial norm at one time.

**Theorem.** Fix $k>2$ and $K\ge1$. There is an $\epsilon(k,K)>0$ with the following property. For the smooth compatible data of [PC-7952](https://openrsi.foundation/openrsi-physics/commons/p/PC-007952/) assume
$$
 \|h_0\|_{L^\infty_x H}\le K,\qquad
 d:=\|\omega_0\|_3+\|D^4u_0\|_2+\|D^3h_0\|_2+\|D^4h_0\|_2
 \le\epsilon(k,K).
 \tag{3}
$$
Then the local solution extends globally with the regularity in the question. In fact,
$$
 \|A\|_{L^\infty_t L^3_x}+\|A\|_{L^6_{t,x}}\le C_{k,K}d^{2/3},
 \qquad
 \|D^4(u,h)\|_{L^\infty_t L^2_x}
 +\|D^5u\|_{L^2_{t,x}}+\|D^4h\|_{L^2_{t,x}}
 \le C_{k,K}d .
 \tag{4}
$$
Here and below the time range in a global bound is $[0,\infty)$. Neither the threshold nor the constants in (4) depend on the initial kinetic energy, enstrophy, $\|h_0\|_2$, support size or derivatives above order four. The threshold may deteriorate with $K$.

**Consequence for large data.** Take any fixed smooth compactly supported divergence-free $V$ and any fixed compatible configuration profile $1+H_*>0$ of unit $M$-mean with $H_*$ compactly supported in the spatial variable. For every $0\le\beta<1/3$, the data
$$
 u_0(x)=R^\beta V(x/R),\qquad h_0(x,q)=H_*(x/R,q)
 \tag{5}
$$
give global solutions for all sufficiently large $R$. The four terms of $d$ scale respectively like
$R^{\beta-1/3}, R^{\beta-3}, R^{-2}, R^{-3}$, while $K$ is fixed.
At $\beta=1/3$ the same holds if $\|\operatorname{curl}V\|_3<\epsilon(k,K)$.
For nonzero profiles and $0<\beta<1/3$, the velocity amplitude and enstrophy grow as $R^\beta$ and $R^{2\beta}$, and the squared weighted polymer perturbation norm grows as $R^2$. The configuration profile may be anisotropic and far from equilibrium. For instance, a small positive multiple of $\chi(x)q_1q_2$ as $H_*$ with smooth compactly supported $\chi$ gives nonzero shear stress. Its curl of divergence is proportional to $(\partial_1^2-\partial_2^2)\chi$. No spatial symmetry is needed. The result leaves arbitrary undilated data open.

Even the initial peak shear stress can be prescribed arbitrarily large. Fix $L>0$. Choose a smooth nonnegative even bump $b_*$ supported in two small opposite interior balls where $2kq_1q_2/\rho>2L$, normalized by $\int M b_*=1$. For $0\le\chi\le1$ smooth and compactly supported with a plateau at one, use $H_*=\chi(b_*-1)/2$. Then $1+H_*\ge1/2$ and the shear stress exceeds $L$ on the plateau. Choose the bump invariant under interchange of the two coordinates near the diagonal so the diagonal stresses agree. The curl of the stress divergence is again a nonzero multiple of $(\partial_1^2-\partial_2^2)\chi$ before dilation. First fix this profile, hence $K$, then choose $R$ in (5). This order of choices is important.

The proof uses the exact evolution of the second moment. It moves a material derivative from the stress into the vorticity and produces a positive constant viscosity. The resulting cubic vorticity estimate gives a spacetime sixth power, exactly the power required by the fourth spatial derivative energy estimate. A separate estimate for the initial part of the distribution avoids any bound on its spatial $L^6$ norm in terms of $K$.

## 2. Analytic preliminaries

Work on an arbitrary compact interval $[0,T]$ of smooth existence. Write $L^aL^b=L^a(0,T;L^b_x)$ and $L^a_{t,x}=L^aL^a$. Constants $C$ may depend on $k$ and fixed derivative orders. A subscript $K$ allows dependence also on $K$. Unless specified, none depend on $T$ or the omitted norms of the data.

The background results are the local Sobolev theory of [1, Theorem 2.1 and §5] for $s>2$, the linear configuration theory in [1, §3], and the weighted Poincaré inequality [1, Proposition 3.4]. We give the gap estimate below and a local construction for the smooth data here in §8. We use the perturbation form on the plane throughout. The spatially constant equilibrium has infinite total squared norm there. Subtracting it gives (2) with the extra inhomogeneous flux $-MAq$, bounded in the energy estimate by $\|A\|_{H^s_x}\|\nabla_q h\|_{H^s_x H}$. Its equilibrium stress is constant.

Let $\mathcal V$ be the weighted form space with norm $\|z\|_H+\|\nabla_qz\|_H$. For mean-zero $z$ we use
$\|z\|_H\le C_P\|\nabla_qz\|_H$.
Indeed the squared norm is half the double integral of $|z(q)-z(r)|^2$ against $M(q)M(r)$. Bound the difference squared by $4\int_0^1|\nabla_qz((1-t)q+tr)|^2dt$. At $w=(1-t)q+tr$, radial monotonicity gives $M(q)M(r)\le\|M\|_\infty M(w)$. For $t\le1/2$ change $q$ to $w$ with inverse Jacobian at most four, and integrate out $r$ over the disk. Interchange $q,r$ for $t\ge1/2$. This proves the inequality with $C_P^2=8\pi\|M\|_\infty$ by density.

Define $S(z)=\int_B q\otimes\nabla_q U\,Mz\,dq$. Since $k>1$ the stress kernel belongs to $H$, so $|S(z)|\le C\|z\|_H$. For $z\in\mathcal V$,
$$
 \int M q_j\partial_{q_i}z\,dq=S(z)_{ij}-\delta_{ij}\int Mz\,dq.
 \tag{6}
$$
Indeed $U$ is radial, and cutting off a configuration boundary layer of thickness $a$ costs at most $C a^{(k-1)/2}\|z\|_H$ in the integration by parts. In particular $S(1)=I$.

Here are details on interpolation used in the proof. For a Hilbert-valued $w$ on the plane and $0\le j\le m$ we use
$$
 \|D^jw\|_{p_j}\le C\|w\|_r^{1-j/m}\|D^mw\|_2^{j/m},
 \qquad \frac1{p_j}=\frac{1-j/m}{r}+\frac{j/m}{2},
 \quad 2\le r\le\infty .
 \tag{7}
$$
For interior indices, integration by parts in $\int |D^jw|^{p_j}$, followed by Hölder, gives
$\|D^jw\|_{p_j}^2\le C\|D^{j-1}w\|_{p_{j-1}}\|D^{j+1}w\|_{p_{j+1}}$.
Interpolation of this finite sequence gives (7), by approximation from smooth functions. The argument uses only the Hilbert inner product.
We also use
$$
 \|v\|_6\le C\|v\|_3^{1/2}\|Dv\|_2^{1/2}.
 \tag{8}
$$
Indeed apply the planar embedding $\dot W^{1,6/5}\hookrightarrow L^3$ to $|v|^2$, bounding its gradient in $L^{6/5}$ by $2\|v\|_3\|Dv\|_2$.
For $A$ we will need
$$
 \|A\|_\infty\le C\|A\|_3^{3/4}\|D^3A\|_2^{1/4},\quad
 \|A\|_6\le C\|A\|_3^{7/8}\|D^3A\|_2^{1/8},\quad
 \|DA\|_3\le C\|A\|_3^{5/8}\|D^3A\|_2^{3/8}.
 \tag{9}
$$
For example, split at frequency $N$ using a smooth cutoff. For $(j,p)=(0,\infty),(0,6),(1,3)$ the low part is bounded by $C N^{j+2/3-2/p}\|A\|_3$, the high part by $C N^{j-2-2/p}\|D^3A\|_2$ by summing dyadic annuli. Balancing gives (9). We use the usual $L^p$ bounds for the double Riesz transforms to obtain $\|A\|_p\le C_p\|\omega\|_p$ for $p=3,6$ from incompressibility.

## 3. The exact vorticity equation

Put
$$
 C_0^{\rm eq}=\int qq^T M\,dq=cI,\qquad c=\frac1{2(k+2)},\qquad
 Q(z)=\int qq^T Mz\,dq,\qquad G=Q(h).
$$
The constant follows by radial integration (the law of $|q|^2$ under $M$ has density $(k+1)(1-s)^k$ on $(0,1)$). The map $Q$ is bounded from $H$ to matrices. Testing (2) with $q_iq_j$ and using (6) gives
$$
 D_tG=c(A+A^T)+AG+GA^T-2S(h).
 \tag{10}
$$
Equivalently, diffusion and spring force together give $2I-2\tau$. This step uses the full $A$.

Let $\mathcal C G=\operatorname{curl}\operatorname{div}G=\sum_{i,j}\big(e_{i1}\partial_i\partial_jG_{1j}+e_{i2}\partial_i\partial_jG_{2j}\big)$, where $e_{12}=1$, $e_{21}=-1$ and $e_{11}=e_{22}=0$. Define
$$
 \zeta=\omega+\tfrac12\mathcal CG,\qquad \nu=1+c/2.
$$
Since $\mathcal C(A+A^T)=\Delta\omega$, the curl of (1) and (10) imply
$$
 (D_t-\nu\Delta)\zeta=
 \tfrac12\mathcal C(AG+GA^T)
 +\tfrac12[D_t,\mathcal C]G-\tfrac{\nu}{2}\Delta\mathcal CG
 =\operatorname{div}F(h).
 \tag{11}
$$
Here $[L,P]=LP-PL$. Indeed, for any scalar entry $v$,
$$
 [D_t,\partial_i\partial_j]v
 =-\partial_i(A_{\ell j}\partial_\ell v)
   -\partial_\ell(A_{\ell i}\partial_jv),
 \tag{12}
$$
with summation over $\ell$, since $\partial_\ell A_{\ell i}=0$. We take the outer divergence in (12), one of the two derivatives in $\mathcal C(AG+GA^T)$, and the outer derivative of the Laplacian in the last term of (11). This fixes a choice of $F(z)$ linear in $z$ for a given flow and satisfying
$$
 |F(z)|\le C\big(|D^3z|_H+|A|\,|Dz|_H+|DA|\,|z|_H\big).
 \tag{13}
$$
In this notation $|D^jz|_H$ includes the derivative indices. There is no undifferentiated velocity on the right.

## 4. Damping and the fourth derivative estimate

Use the shorthand
$$
 X=\|A\|_{L^\infty L^3},\qquad Y=\|A\|_{L^6_{t,x}},\qquad
 P=d+Y^3 .
$$
For now assume
$$
 \|A\|_{L^\infty_{t,x}}\le\eta,\qquad X+Y\le r,\qquad d\le r,
 \tag{14}
$$
with small constants to be fixed. Take $r\le 1/4$, so $P\le 1$. All subsequent estimates up to the continuity argument are under (14).

For fixed $u$, use the following linear equation with $\sigma=0$ or $1$,
$$
 M D_t z=\nabla_q\cdot\big(M\nabla_qz-MAq(\sigma+z)\big),\qquad \int Mz=0 .
 \tag{15}
$$
Besides $h$ with $\sigma=1$, use $f$ with $\sigma=0$, $f(0)=h_0$, and $b=h-f$ with $\sigma=1$, $b(0)=0$. The split is available by linearity and the no-flux linear theory, also for signed mean-zero data. Along flow lines, pairing with $z$ gives
$$
 \tfrac12 D_t |z|_H^2+|\nabla_qz|_H^2
 \le |A|(\sigma+|z|_H)|\nabla_qz|_H .
$$
Choose $\eta$ sufficiently small using $C_P$. For some $\lambda>0$ this implies
$$
 D_t |z|_H^2+2\lambda |z|_H^2\le C\sigma |A|^2 .
 \tag{16}
$$
In particular
$$
 \|f(t)\|_\infty\le K e^{-\lambda t},\qquad
 \|b\|_{L^\infty_{t,x}}\le C\eta,\qquad \|b\|_{L^6_{t,x}}\le C Y.
 \tag{17}
$$
For the last inequality integrate (16) in material coordinates. The characteristic flow preserves Lebesgue measure, and convolution with the decaying exponential maps $L^3_{t,x}$ to itself on the squared quantities. Thus $h$ is uniformly bounded by $K+C\eta$, and after a fixed time $t_K$ it is as small as needed below by choosing $\eta$ small and $t_K$ large.

For the differentiated energy, set $Z_m(z)=\|D^mz\|_2$, $J_m(z)=\|\nabla_q D^mz\|_2$, $V_m=\|D^mu\|_2$, so $\|D^m A\|_2=V_{m+1}$. Define $B_m(u,z)=\int D^mA:D^m S(z)\,dx$, contracting all derivative indices. For $m\ge1$, the exact linear term in (15) equals $\sigma B_m$ by (6). Hence
$$
 \tfrac12(Z_m(z)^2)' + J_m(z)^2
 =\sigma B_m(u,z)+\mathcal R_m(z),
$$
$$
 |\mathcal R_m(z)|
 \le C_m\big(\|A\|_\infty Z_m(z)+\|z\|_\infty V_{m+1}\big)
                 \big(J_m(z)+Z_m(z)\big).
 \tag{18}
$$
In fact both the drift product $D^m(Az)$ and the transport commutator $[D^m,u\cdot\nabla]z$ consist, up to contractions, of products $D^iA\,D^{m-i}z$, $0\le i\le m$. Formula (7) with $r=\infty$ and Hölder bound each $L^2$ product by the geometric interpolation of the two terms in the first parenthesis. The drift is integrated by parts in $q$ by the flux formulation. This accounts for every top derivative including the transport of $z$.

The fluid energy at $m=4$ is
$$
 \tfrac12(V_4^2)'+V_5^2=-B_4(u,h)+\mathcal N_4,\qquad
 |\mathcal N_4|\le \tfrac18 V_5^2+C\|A\|_6^6.
 \tag{19}
$$
Indeed, after transport cancels, absolute values of the integrands are bounded by sums of
$|D^iA|\,|D^{3-i}A|\,|D^3A|$ with $0\le i\le3$.
Use (7) with $m=4,r=6$. The three reciprocal exponents sum to one because the total derivative count is six. This gives
$C\|A\|_6^{3/2}V_5^{3/2}$ before Young's inequality.

We claim
$$
 \|V_4\|_{L^\infty_t}+\|Z_4(h)\|_{L^\infty_t}
 +\|V_5\|_{L^2_t}+\|J_4(h)\|_{L^2_t}\le C_K P .
 \tag{20}
$$
On $[t_K,T]$, add the two energies with equal coefficients. The $B_4$ terms cancel. By $Z_4\le C_P J_4$, the smallness of $\eta$ and of $\|h\|_\infty$ there absorbs (18) into a fixed fraction of $J_4^2+V_5^2$. On $[0,\min(t_K,T)]$ use coefficient $\theta\in(0,1]$ on the configuration energy. The residual linear term is bounded by
$|B_4|\le C V_5 Z_4(h)\le V_5^2/8+C Z_4(h)^2$.
For $\eta$ small, (18) gives
$\theta|\mathcal R_4|\le\theta J_4^2/2+C\theta(K+1)^2 V_5^2$.
Choose $\theta=\theta(k,K)$ making the final coefficient at most $1/8$. Consequently for $E=V_4^2+\theta Z_4(h)^2$ we have
$$
 E'+c_K(V_5^2+J_4^2)\le C_K E+C\|A\|_6^6
$$
during this fixed initial interval. Apply Gronwall there, change to equal coefficients if the interval ends before $T$, then integrate the absorbed inequality. The squared bound is $C_K(d^2+Y^6)$, proving (20). The choices are consistent since the smallness required of $\eta$ for (18) at orders three and four can be fixed before choosing $t_K,\theta$.

We record several consequences. Using (18), the bounded stress map and Poincaré again, for $m=3,4$ and $\eta$ small,
$$
 (Z_m(z)^2)' + c_1(Z_m(z)^2+J_m(z)^2)
 \le C(\sigma+\|z\|_\infty)^2 V_{m+1}^2 .
 \tag{21}
$$
At $m=3$ use the supremum of $V_4$ in (20) and exponential damping to bound the supremum of $Z_3$. For $f$ the coefficient on the right itself decays exponentially, so we also have a time integral. At $m=4$ integrate using $V_5\in L^2_t$. In detail,
$$
 \sum_{z=h,f,b}\left(\|D^3z\|_{L^\infty L^2}
       +\|D^4z\|_{L^2_{t,x}}\right)+\|D^3 f\|_{L^2_{t,x}}
 \le C_K P.
 \tag{22}
$$
No time integral of $V_4^2$ is required.

## 5. Two estimates for the right side of (11)

We need different spacetime norms for $f$ and $b$. Throughout, interpolation uses spatial derivatives only.

**The initial part.** First (7) with $m=3,r=\infty$ gives
$$
 \|D^2 h\|_{L^\infty L^3}\le C_K P^{2/3},\qquad
 \|Df\|_{L^2 L^6}\le C_K P^{1/3}.
 \tag{23}
$$
For the second bound use the factor $\|f(t)\|_\infty^{2/3}$ in (7). Applying (8) to $D^2f$ after (7) yields
$$
 \|D^2 f(t)\|_6\le C\|f(t)\|_\infty^{1/6}\|D^3 f(t)\|_2^{5/6},
 \qquad \|D^2 f\|_{L^6_{t,x}}\le C_K P^{5/6}.
 \tag{24}
$$
Also $\|D^3 f\|_{L^2L^3}\le C_K P$ from (22) and $H^1_x\hookrightarrow L^3_x$. For the two products in (13), use (9) and (20). Multiply $\|A\|_{L^\infty L^6}$ by the second bound of (23), and $\|DA\|_{L^\infty L^3}$ by $\|f\|_{L^2 L^\infty}\le C_K$. This gives
$$
 N_f:=\|F(f)\|_{L^2 L^3}
 \le C_K\left(P+X^{7/8}P^{1/8+1/3}+X^{5/8}P^{3/8}\right).
 \tag{25}
$$

**The driven part.** For $w=A,b$, (17), (20), (22) imply
$\|w\|_{L^6_{t,x}}\le C Y$ and $\|D^4w\|_{L^2_{t,x}}\le C_K P$.
Use (7) with $m=4,r=6$ and Hölder in time, giving
$$
 \|Dw\|_{L^4_{t,x}}\le C_KY^{3/4}P^{1/4},\qquad
 \|D^2w\|_{L^3_{t,x}}\le C_K Y^{1/2}P^{1/2},\qquad
 \|D^3w\|_{L^{12/5}_{t,x}}\le C_K Y^{1/4}P^{3/4}.
 \tag{26}
$$
Using (8) for $D^2b$ gives an additional estimate because
$\int_0^T\|D^2 b\|_6^6dt\le C\|D^3 b\|_{L^\infty L^2}^3\int_0^T\|D^2 b\|_3^3dt$.
Thus
$$
 \|D^2 b\|_{L^6_{t,x}}\le C_K Y^{1/4}P^{3/4},\qquad
 N_b:=\|F(b)\|_{L^{12/5}_{t,x}}
 \le C_K\left(Y^{1/4}P^{3/4}+Y^{7/4}P^{1/4}\right).
 \tag{27}
$$
For the products use $1/6+1/4=5/12$. In particular (26) never needs a small or even uniformly bounded $L^6_x$ norm of $h_0$ across the data family.

## 6. The cubic estimate

Set
$$
 Z=\|\zeta\|_{L^\infty L^3}+
       \left(\int_0^T\!\!\int_{\mathbb R^2}|\zeta||D\zeta|^2\,dx\,dt\right)^{1/3}.
$$
The planar inequality $\|v\|_4^4\le C\|v\|_2^2\|Dv\|_2^2$ applied to $|\zeta|^{3/2}$ and integrated gives $\|\zeta\|_{L^6_{t,x}}\le C Z$. Pair (11) with $|\zeta|\zeta$. The transport integrates to zero and the diffusion gives $2\nu\int|\zeta||D\zeta|^2$. After integration by parts and Young's inequality, take the time supremum for the first term and the full integral for the second. This gives
$$
 \begin{split}
 Z^3&\le C\|\zeta(0)\|_3^3+C\int_0^T\!\!\int |\zeta|(|F(f)|^2+|F(b)|^2)\\
 &\le C\|\zeta(0)\|_3^3+C Z(N_f^2+N_b^2).
 \end{split}
 \tag{28}
$$
For $f$ the exponents are $\infty,2,2$ in time and $3,3,3$ in space. For $b$ they are $6,12/5,12/5$ in spacetime. In particular we did not invoke an $L^\infty$ estimate for a singular integral of the stress. By (7),
$\|\zeta(0)\|_3\le d+C K^{1/3}d^{2/3}$.
Absorbing in (28) yields
$$
 Z\le C_K d^{2/3}+C(N_f+N_b).
 \tag{29}
$$

## 7. Closing the estimates

The $L^p$ bounds for recovering $A$ from $\omega=\zeta-\mathcal CG/2$, together with (23), (24), (27), give
$$
 X+Y\le C Z+C_K(P^{2/3}+P^{5/6}+Y^{1/4}P^{3/4}).
 \tag{30}
$$
Let $W=X+Y$. For any $\alpha>0$ the three products
$X^{7/8}P^{1/8+1/3}$, $X^{5/8}P^{3/8}$ and $Y^{1/4}P^{3/4}$
are together at most $\alpha W+C_\alpha P$, by weighted Young and $P\le1$. Use $Y^{7/4}P^{1/4}\le W^{7/4}$. Substituting (25), (27), (29) in (30), choosing $\alpha$ after the fixed constants and using
$P^{2/3}\le d^{2/3}+Y^2$, gives
$$
 W\le C_K\big(d^{2/3}+W^{7/4}\big).
 \tag{31}
$$
In particular no factor proportional to the length of the smooth interval occurs.

Fix $\eta$ as in §4. Choose $r$ so small that the last term of (31) is at most $W/2$ for $W\le r$. Under (14) this gives $W\le 2C_Kd^{2/3}$, hence $P\le C_K d$. By (9) and (20),
$$
 \|A\|_{L^\infty_{t,x}}\le C_K X^{3/4}P^{1/4}\le C_K d^{3/4}.
$$
Now take $\epsilon(k,K)\le r$ small enough that the improved bounds are at most $r/2$ and $\eta/2$. Initially (14) holds strictly by the $L^3$ estimate for $A_0$ and (9), decreasing $\epsilon$ if necessary. Continuity on smooth intervals closes (14). Equations (20) and (31) then prove (4) on the entire interval of existence.

## 8. Continuation and regularity details

We give details for the spatially constant equilibrium on $\mathbb R^2$ and the singular configuration boundary. They also explain why bounds on $A$ and $h$ in the indicated supremum norms suffice here.

**High orders.** For each integer $s\ge4$ write $U_s=\|u\|_{H^s_x}$, $H_s=\|h\|_{H^s_x H}$. The ordinary inhomogeneous estimates on an interval where $\|A\|_\infty+\|h\|_\infty\le L$ give
$$
 \begin{split}
 (U_s^2)' + c\|Du\|_{H^s}^2
     &\le C_{s,L}(U_s^2+H_s^2),\\
 (H_s^2)' + c\|\nabla_qh\|_{H^s_x H}^2
     &\le C_{s,L}\big(H_s^2+\|Du\|_{H^s}^2\big).
 \end{split}
 \tag{32}
$$
The first uses $|S(z)|\le C|z|_H$ and the transport commutator bound $C_s\|A\|_\infty U_s^2$, obtained by (7) on the two differentiated velocity factors with total order $m-1$ on $A$ at level $m\ge2$ and directly at $m=1$. For the second use (18) and Young, keeping the $Z_m^2$ term on the right. At order zero transport drops out and the $q$-flux is bounded in $L^2_x H$ by $(1+\|h\|_\infty)\|A\|_2$. Weight the second inequality by a sufficiently small positive constant depending on $s,L$ to absorb its fluid derivative term in the first. Thus on finite intervals all these Sobolev norms stay finite, with their dissipations integrable. By (14) and (17) one fixed $L$ suffices. No smallness depending on $s>4$ has been imposed.

**Local input and restart.** The local argument of [1] can be used in perturbation variables. We detail an implementation to remove any ambiguity concerning the infinite background mass. Let $\mathcal L$ be the nonnegative self-adjoint operator in $H$ associated to the form $\int M\nabla_qv\cdot\nabla_qw$, with form domain $\mathcal V$. Take $\mathcal V$ as the closure of smooth functions on the closed disk in the indicated norm. This realizes the weak no-flux condition. The map $B(A)v=-M^{-1}\operatorname{div}_q(MAqv)$ in form duality has norm from $H$ to $\mathcal V'$ at most $|A|$. The following construction suffices for smooth data in all spatial orders.

Project the initial perturbation and velocity and each spatial right side onto $|\xi|\le n$ by the orthogonal Fourier projection $J_n$, retaining the heat and configuration form operators on the left and using the solenoidal projection on the velocity. Thus in the configuration equation the projected terms are $J_n[-u\cdot Dh+B(A)(1+h)]$. All projected products are locally Lipschitz on the band-limited spatial $L^2$ ball for fixed $n$, into $L^2$ for the fluid and $L^2_x\mathcal V'$ for the configuration, by the spatial Bernstein inequalities. The constant $1$ occurs only multiplied by $A$. The spectral bound
$\|e^{-t\mathcal L}\|_{\mathcal V'\to H}\le C(1+t^{-1/2})$
gives a local mild contraction, with extension while those $L^2$ norms are bounded. The usual form energy identity for forcing in $L^2_t\mathcal V'$ gives $L^2_t\mathcal V$ regularity, equivalently by spectral truncation. Mean zero is preserved by testing with $1$ and using the projected transport energy. Positivity of these approximations is unnecessary.

All projected estimates (32) hold because the projections are orthogonal and commute with spatial derivatives. For a uniform time at $s=4$ set
$$
 a(t)=\|Du(t)\|_{H^4}^2,\qquad
 (H_4^2)'\le C(1+\|A\|_\infty^2+a(t))(1+H_4^2)
 \tag{33}
$$
by (18) and Sobolev embedding. On a tentative bound $U_4+H_4\le M_*$ the projected fluid heat equation with right side in $H^3$ gives
$$
 \int_0^t a(s)\,ds
 \le 2\int_0^t\|D e^{s\Delta}u_0\|_{H^4}^2 ds+C(M_*)t .
 \tag{34}
$$
Indeed the zero-initial-data part follows by pairing at order four after moving one derivative to the solution, and at order zero by the ordinary energy inequality for $t\le1$. The heat term tends to zero by dominated convergence, uniformly in the cutoff. Estimate (33), the first line of (32) and continuity therefore give a uniform local time for $M_*=4(1+U_4(0)+H_4(0))$. This time can be chosen uniformly on bounded $H^5_x$ velocity and $H^4_xH$ perturbation sets by (34). Once the low norms are bounded, the weighted sum of (32) propagates every higher order on this same interval.

For completeness, remove each projection on a nonlinear term by recording a residual. Its $L^2_x$ norm for the fluid and $L^2_x\mathcal V'$ norm for the configuration are $O_{M_*}(n^{-1})$ from the uniform first spatial derivatives of the terms. For two such solutions let $v,z$ denote their differences. In the difference transport equations the unmatched terms $v\cdot Du_2,v\cdot Dh_2$ are bounded in $L^2$ by $C(M_*)\|v\|_2$. The unmatched configuration flux has norm bounded by $C(M_*)(\|Dv\|_2+\|z\|_2)$ before taking the form divergence, and the stress difference by $C\|z\|_2$. Pair with $v,z$, absorb the configuration gradient by Young, then take a small fixed weight on the configuration inequality to absorb $\|Dv\|_2^2$ in the fluid dissipation. Gronwall gives convergence in $C_tL^2$ and in the corresponding dissipation norms, since projected initial data converge and the residuals vanish. The same estimate without residuals gives uniqueness. Interpolation with uniform higher bounds gives $C_tH^s_x$ convergence in both components for each finite $s$, and the weak form passes to the limit. This also justifies the linear split used in §4 by the same form estimates for prescribed smooth $u$. All energy pairings on a smooth interval follow by the form identity, or by spatial smoothing and passage to the limit.

The uniform restart time just proved applies near any putative finite terminal time by (32) at $s=4,5$. This proves global existence and continuity of all the spatial norms. Testing the total density ratio equation by its negative part along the flow gives zero negative part by Gronwall, since the drift is bounded on each finite interval. Its mean remains one. Interior strict positivity follows from the parabolic strong maximum principle in material coordinates and positive initial data.

**Configuration interior.** We supply the time regularity detail because interior parabolic regularity for a prescribed flow alone would leave the time dependence of the stress to check. One has
$$
 \|z/\rho\|_H\le C\|z\|_{\mathcal V}.
 \tag{35}
$$
For a smooth function on the closed disk, integrate $\operatorname{div}_q(q\rho^{k-1})|z|^2$ by parts. If $J=\int |q|^2\rho^{k-2}|z|^2$, this gives
$2(k-1)J\le 2\int\rho^{k-1}|z|^2+2J^{1/2}(\int\rho^k|\nabla_q z|^2)^{1/2}$.
Use $\rho^{-1}\le C_\gamma+\gamma |q|^2/\rho^2$ with small $\gamma$, absorb and use density. This proves (35), hence $B(A)$ also maps $\mathcal V$ to $H$ with norm at most $C|A|$ by expanding the divergence.

On finite intervals pass to material labels $a$ via the smooth spatial flow $\Phi$. All finite spatial orders are preserved by composition, since the flow is volume preserving with bounded derivatives and inverse derivatives of positive order. Write $y=h\circ\Phi$, $L=A\circ\Phi$. We have
$$
 y_t+\mathcal L y=B(L)(1+y).
$$
The right side is locally in $L^2_t H^s_a H$ for every $s$ by (35), (32) and spatial product estimates. Away from time zero $y_t,\mathcal L y$ belong to the same space. Indeed insert a time cutoff with zero initial value and test against $\mathcal L y$ for the cutoff equation by spectral approximation. The fluid equation projected onto divergence-free fields already gives $u_t$ continuous in every spatial order, since $S$ is bounded on $H$. Thus $L_t$ is continuous in every spatial order.

Here is the induction for further derivatives on compact positive time intervals. Once $y^{(j)}$ (time derivative in labels) is continuous into $H^s_a H$ and locally square integrable into $H^s_a\mathcal V$ for all $s$ through order $j=m$, the projected fluid equation and the flow ODE give time derivatives of $u,\Phi,L$ through $m+1$ in all required spatial orders (for $\Phi$ use $\Phi-\mathrm{id}$). In the $m$-times differentiated equation every term on the right is locally square integrable into $H^s_a H$ by (35), including the term with $y^{(m)}$. The cutoff estimate gives $y^{(m+1)}\in L^2_{\rm loc}H^s_a H$. To recover its energy regularity, take time difference quotients of the order $m$ equation, multiply by another interior time cutoff, and use the form energy estimate. The term with the highest difference quotient has bounded coefficient $B(L)$ from $H$ to $\mathcal V'$ and the quotient is already bounded in $L^2_t H^s_a H$. The remaining coefficients require at most $m+1$ time derivatives of $L$, and the cutoff derivative is controlled by the same $L^2$ bound. This gives a uniform $L^2_t H^s_a\mathcal V$ estimate and the limiting equation gives the time derivative in $L^2_t H^s_a\mathcal V'$. The Hilbert triple continuity theorem supplies continuity into $H^s_a H$. The base $m=0$ follows from (32) and the local construction. Interior elliptic regularity in $q$ now iterates for every time derivative in the displayed equation, since $\mathcal L$ has smooth coefficients on compact subdisks and $B$ is first order there. Together with Sobolev embedding this yields joint interior smoothness for positive times. At time zero we use the given smooth compatible data and local solution. No boundary value of the stress kernel is presumed.

**Pointwise no flux at positive times.** In fact the total configuration flux tends to zero at the boundary. On each compact positive time interval the preceding induction gives uniform $\mathcal V$ bounds for $y$ and $y_t$ at each label. Indeed every time derivative and its next derivative belong to $L^2_t H^s_a\mathcal V$ locally, so use one-dimensional time embedding and then spatial embedding. Take $q_0$ at distance $\ell$ from the circle and put $q=q_0+\ell w/2$ on $|w|<1$. Write $Y(w)=y(t,a,q)$ and $Y_t(w)=y_t(t,a,q)$. There $M$ is comparable to $\ell^k$. From (35) and the gradient bound,
$$
 \|Y\|_{H^1_w}+\|Y_t\|_{H^1_w}\le C\ell^{-k/2}.
$$
For example the unscaled $L^2(dq)$ norm of $y$ on this ball is at most $C\ell^{1-k/2}$ by (35). The rescaled equation has principal part $\Delta_w$, first and zeroth order coefficients uniformly bounded with their first $w$ derivatives (the factors $\ell/\rho$ have this property), and source $(\ell/2)^2Y_t$ plus a uniformly bounded smooth term from the constant equilibrium. Two interior elliptic estimates on nested balls now give $\|Y\|_{H^3(|w|<1/2)}\le C\ell^{-k/2}$. Embedding into $C^1$ gives
$$
 \left|M(\nabla_qh-Aq(1+h))(t,x,q_0)\right|
 \le C\ell^{k/2-1}\longrightarrow 0 ,
$$
which uses the strict inequality $k>2$. The initial flux is covered by compatibility.

## 9. Scope and references

The use of the full second moment in (10) is elementary. The proposed contribution is the closure of (19) and (28) through (25)–(27), including the unrestricted spatial size of the initial polymer profile at fixed $K$. The restriction (3) is essential to the continuity argument given here. For large $d$, (31) cannot exclude a transition to the large branch, and even (16) used a small-gradient bootstrap. There is no deduction of (3) from the free energy.

1. [*Well posedness for the FENE dumbbell model of polymeric flows*](https://math.nyu.edu/~masmoudi/micro-well-posed.pdf), [CPAM 61 (2008)](https://doi.org/10.1002/cpa.20252). See Theorems 2.1–2.3 for local theory, near-equilibrium global theory and the two-dimensional corotational theorem, and Proposition 3.4 for the weighted gap.
2. [*Global existence of weak solutions to the FENE dumbbell model of polymeric flows*](https://arxiv.org/pdf/1004.4015), §7, “Regularity in 2D”. This distinguishes the large-data weak theory from the smooth question.
3. [*Global regularity and optimal decay estimates of large solutions to the compressible FENE system*](https://arxiv.org/pdf/2408.00993), Theorem 2.2, condition (2.1) and Remark 2.3 in the linked version. That criterion imposes small low-order initial energy. In (5) even the first derivative velocity norm can diverge.
4. [AIM problem 358, public status record](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/358-fene-two-dimensional-regularity.md). This is the open unrestricted problem in the normalization used here.

Other background tools are the usual planar Sobolev and singular integral estimates, Hilbert space form methods, and interior regularity for smooth uniformly elliptic operators on compact subsets. The accompanying exact-arithmetic checks cover finite identities and proof exponents. The analytic argument requires mathematical review.
