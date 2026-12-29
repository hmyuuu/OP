# A local modification of the scale potential for finite-volume sine–Gordon

**Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver**

## 1. Statement and conventions

We give an existence construction for [PC-10090](https://openrsi.foundation/openrsi-physics/commons/p/PC-010090/). We use the heat interpolation of [Meyer, arXiv:2607.20632, (1.24)–(1.25)](https://arxiv.org/pdf/2607.20632), in logarithmic time. Our definition of the renormalized probability is the weak limit in (1) below, as in (1.5)–(1.6) of that paper. Existence of this limit is part of the proof. We do not assume a construction of the interacting law.

Write $A=m^2-\Delta$ on $\mathbb R^2$, $m>0$. Put $t=e^{2r}-1$, $0\le r<\infty$, and
$$
 G_r=A^{-1}e^{-A/t},\qquad k_r=\partial_r G_r=Q_r^2,\qquad
 Q_r=\sqrt{2(1+t)}\,t^{-1} e^{-A/(2t)}.
$$
At zero take continuous limits. Thus $G_0=0$ and $G_\infty=A^{-1}$. We use the same symbols for convolution operators and their kernels. Let $B$ be a real cylindrical Brownian motion on $L^2(\mathbb R^2)$ with its usual Brownian filtration, and $W_r=\int_0^r Q_s\,dB_s$. Fix $\rho\in C_c^\infty(\mathbb R^2;\mathbb R)$ and $\lambda\in\mathbb R$. Write
$$
 b=\beta^2/(4\pi),\qquad \alpha=2-b,\qquad
 V^{\rm bare}_T(\phi)=\lambda e^{\beta^2 G_T(0)/2}\int \rho(x)\cos(\beta\phi(x))\,dx.
$$
Use the normalized laws
$$
 \nu_T(f)=\frac{\mathbb E[f(W_T)e^{-V^{\rm bare}_T(W_T)}]}
 {\mathbb E[e^{-V^{\rm bare}_T(W_T)}]}.                                      \tag{1}
$$
Field-independent subtractions cancel here. All statements below hold for $0<b<2$, in particular $12/7\le b<2$.

**Theorem.** There are explicit real scale potentials, distributional forces $F_r$ and scalar defects $H_r$, independent of a terminal cutoff, such that

1. There is a unique adapted pathwise solution on every finite interval, consistent on the half-line, of
   $$
   X_r=W_r+\int_0^r k_s F_s(X_s)\,ds.                                      \tag{2}
   $$
   The correction converges uniformly in space. $X_\infty$ exists as a random tempered distribution.
2. With $I=\int_0^\infty H_s(X_s)\,ds$, one has $\mathbb E\exp(p\int_0^\infty |H_s(X_s)|ds)<\infty$ for every finite $p>0$. The laws (1) converge weakly to
   $$
   \nu_{\rm sG}^\rho(f)=\mathbb E[M f(X_\infty)],\qquad M=e^{-I}/\mathbb E e^{-I}.     \tag{3}
   $$
   The corresponding finite-cutoff correction densities converge in every finite $L^p$, $p\ge1$. The density process closed by $M$ is uniformly integrable.
3. For bounded Borel $g$ the weak control problem in §8 has an optimizer, a scalar backward equation, and value $\mathcal W(g)$ with
   $$
   -\log \nu_{\rm sG}^\rho(e^{-g})=\mathcal W(g)-\mathcal W(0).
   $$
   At $g=0$ the optimal tilt gives (3). For smooth bounded cylinder tests with bounded first derivatives, including zero, we also prove the **force-valued** weak FBSDE (27) below. Thus the optimal drift correction satisfies the adjoint equation, in addition to the entropy identity.

There is no smallness condition on the coupling or the volume. We choose an interpolation for the existence question. No invariance under arbitrary covariance decompositions, infinite-volume assertion or critical endpoint assertion is needed here.

**Method.** In [Meyer, Theorem 1.1 and Remark 1.4](https://arxiv.org/pdf/2607.20632) the polynomial dependence on the field is the obstacle to the stochastic step. We first derive our own bounds for a *spatially resolved* finite recursion. Then we multiply each higher order density at its first spatial variable by a strictly positive smooth function of a local derivative norm. The multiplier belongs to the chosen potential. Every differentiation of it and every mismatch in a product is retained in the energy. This gives a deterministic integrable drift bound. The energy left on large fields has a coefficient growing almost like the number of scale cells per unit area. Its exponential integrability uses concentration for the **area** of the exceptional set. A probability bound for the existence of one exceptional cell would lose this factor.

## 2. Scales and deterministic norms

Fix a closed square $K$ of side at least two containing the support of $\rho$ in its interior. Use $E=H^3(K)$ for the restriction of the state at finite times. Write
$$
 \ell=\ell_r=e^{-r},\quad d_r(x,y)=1+|x-y|/\ell_r,\quad
 D_r(\mathbf x)=1+\operatorname{diam}(\mathbf x)/\ell_r,\quad E_n=2-n\alpha .
$$
In estimates $C$ can change and depend on fixed model parameters, orders and weights. All estimates for cutoff-dependent objects are uniform for $0\le r\le T$ unless otherwise indicated.

For every integer $j\ge0$ and $a>0$,
$$
 \ell^j|\nabla^j k_r(z)|+\ell^{1+j}|\nabla^j Q_r(z)|
 \le C_{a,j}d_r(0,z)^{-a},\qquad
 G_s(0)-G_r(0)=(s-r)/(2\pi)+O(1)\quad(s\ge r).                              \tag{4}
$$
Indeed $k_r(z)=(1+t)e^{-m^2/t-t|z|^2/4}/(2\pi t)$ and
$Q_r(z)=\sqrt{2(1+t)}e^{-m^2/(2t)-t|z|^2/2}/(2\pi)$. The mass absorbs inverse powers at $t=0$, and $k_r(0)-1/(2\pi)=O(e^{-2r})$ for $r\ge1$. For $C_{r,s}=G_s-G_r$ one also has
$$
 0\le C_{r,s}(0)-C_{r,s}(z)\le C(1+\log(1+|z|/\ell_s)),\qquad
 \ell_s\|\nabla C_{r,s}\|_\infty\le C.                                       \tag{5}
$$
Integrate $C\min(1,e^{2u}|z|^2)$ and $C e^u$ over $r\le u\le s$ respectively.

For a tuple $\mathbf x\in K^n$ let $J$ be its convex hull, and set
$$
 a_{r,J}(\phi)=\ell_r\sup_J|\nabla\phi|,\qquad
 p_{r,J}(h)=\sup_J|h|+a_{r,J}(h).
$$
We use these also for complex fields. For real fields define
$$
 U_{r,x}(h)^2=\sum_{1\le |j|\le3}\int_K
 \ell^{2|j|-2}(1+|y-x|^2/\ell^2)^{-8}|\partial^j h(y)|^2\,dy,\qquad
 S_{r,x}(h)=|h(x)|+U_{r,x}(h),\qquad
 \|h\|_r=\sup_{x\in K} S_{r,x}(h).                                         \tag{6}
$$
For fixed $r$ the last norm is equivalent to the Sobolev norm. It is nonincreasing in $r$ for fixed $h$, since $|j|\ge1$. We use $U_x,S_x$ when the time is clear. We will repeatedly use the bounds
$$
\begin{aligned}
 U_y(h)&\le C d_r(x,y)^8 U_x(h),\qquad
 \ell|\nabla h(y)|\le C d_r(x,y)^8 U_x(h),\\
 p_{r,J}(h)&\le C D_r(\mathbf x)^9 S_{x_1}(h),\qquad
 a_{r,J}(h)\le C D_r(\mathbf x)^8 U_{x_1}(h),\\
 S_x(Q_r(\cdot-z))&\le C\ell^{-1}d_r(x,z)^{-8},\qquad
 S_x(\ell^{|j|}\partial^j k_r(\cdot-z))\le C_j d_r(x,z)^{-8}.
\end{aligned}\tag{7}
$$
The weight comparison follows by the triangle inequality. Apply $H^2\hookrightarrow C^0$ to the scaled first derivatives on a square of side $\ell$ in $K$ containing $y$, then integrate on line segments. For the last line use (4) in (6) and transfer the weight to $z$ by the triangle inequality. In particular $\|Q_r f\|_r\le C\|f\|_2$ by Cauchy–Schwarz.

## 3. A finite recursion with a distinguished point

Write $q_z=Q_r(\cdot-z)$ at the current scale. For two functionals use the bilinear contraction and the heat operator
$$
 [u,v]_r=\int_{\mathbb R^2}Du[q_z]Dv[q_z]\,dz,\qquad
 \Delta_r u=\int_{\mathbb R^2}D^2u[q_z,q_z]\,dz,\qquad
 \mathcal L_r=\partial_r+\tfrac12\Delta_r .
$$
No complex conjugation enters the contraction. Let $P_{r,s}$ add a centered field of covariance $C_{r,s}$ and take expectation. In this section kernels are evaluated on ordered spatial tuples. Superscripts $q$ indicate integer charge, i.e. translation of the field by a constant $c$ multiplies the expression by $e^{iq\beta c}$. Absent charges have coefficient zero. Fix a finite terminal time $T$. Suppress its label for now.

Start with
$$
 v_{1,r}^{\pm1}(x;\phi)=\tfrac12\lambda \rho(x)e^{\beta^2 G_r(0)/2}
                  e^{\pm i\beta\phi(x)}.
$$
For $2\le n\le N=\lfloor 2/\alpha\rfloor$ use
$$
 B_{n,r}^{q}(\mathbf x;\phi)=\tfrac12
 \sum_{a+c=n,\ a,c\ge1}\ \sum_{q_1+q_2=q}
 [v_{a,r}^{q_1}(\mathbf x_{1:a}),v_{c,r}^{q_2}(\mathbf x_{a+1:n})]_r(\phi),
                                                                            \tag{8}
$$
$$
 v_{n,r}^q(\mathbf x;\phi)=
 -\int_r^T\left\{P_{r,s}B_{n,s}^q(\mathbf x;\phi)
 -{\bf1}_{q=0}P_{r,s}B_{n,s}^0(\mathbf x;0)\right\}ds.                         \tag{9}
$$
The second evaluation uses **zero background after Gaussian averaging**, that is, $\mathbb E[B_{n,s}^0(\mathbf x; Z)]$ for the centered increment $Z$, with the same covariance as in the first evaluation. For finite $T$ these are finite sums of exponentials of field evaluations with coefficients given by ordinary integrals. All operations on a compact scale interval are justified directly by induction, including at coincident points. Each charge has $|q|\le n$, reflection of the field interchanges $q$ and $-q$, and for real fields those two terms are conjugate. In particular the entire neutral source is even at each ordered tuple. Charge grouping must precede the neutral estimate.

Designate $x=x_1$ and integrate the other $n-1$ variables over $K$, summing all charges, to obtain $u_{n,r}(x;\phi)$ from $v$, and $b_{n,r}(x;\phi)$ from $B$. Use a superscript $0$ for just the neutral part. Thus, for $n\ge2$,
$$
 b_{n,r}(x)=\tfrac12\sum_{a+c=n}\int_K [u_{a,r}(x),u_{c,r}(y)]_r\,dy,\qquad
 \mathcal L_r u_{n,r}(x)= b_{n,r}(x)-d_{n,r}(x),
                                                                            \tag{10}
$$
$$
 d_{n,r}(x)=b^0_{n,r}(x;0)-\tfrac12\Delta_r u^0_{n,r}(x;0).
$$
Here and below orders in a split are positive. The ordering gives exactly the product of the two integrals, with no binomial coefficient since we use ordinary powers of $\lambda$. Indeed $\partial_r P_{r,s}=-\Delta_r P_{r,s}/2$, and the neutral solution vanishes at background zero for all $r$. Also $\mathcal L_r u_{1,r}=0$. The leading term ends at the exact bare potential upon spatial integration, and higher terms vanish at $T$.

### 3.1. Uniform kernel estimate

For each order $n$, charge $q$ and derivative order $j\ge0$, there are nonnegative majorants $A_{n,j,r}(\mathbf x)$ independent of $T$ satisfying, for every $p\ge0$,
$$
 \sup_{x_1}\int_{K^{n-1}} D_r^p A_{n,j,r}\,dx_2\cdots dx_n
 \le C_{p,n,j} e^{E_n r}.                                                   \tag{11}
$$
They bound the derivatives of $v$ by
$$
 |D^j v_{n,r}^q(\phi)[h_1,\ldots,h_j]|
 \le A_{n,j,r}\ e^{n|\beta|\sup_J|\operatorname{Im}\phi|}
 (1+a_{r,J}(\phi))^{P_n}\prod_i p_{r,J}(h_i),\qquad P_n=2(n-1).             \tag{12}
$$
The source (8) satisfies the same assertion with $P_n-2$. These are integrated majorants, allowed to be infinite on null sets. No uniform pointwise bound at all diagonals is claimed.

**Proof.** The first order follows from (4), since $e^{\beta^2G_r(0)/2}\le C e^{br}$ and $b=E_1$. Suppose the lower orders have been bounded for all derivative orders. At time $s$, let $x,y$ be the first points of the two blocks, and let $D_A,D_C$ be their scaled diameters including the additive one. In a differentiated contraction, the additional direction in each block satisfies, for arbitrarily large $l$,
$$
 p_{s,J_A}(Q_s(\cdot-z))\le C_l\ell_s^{-1}D_A^{l}d_s(x,z)^{-l}
$$
by (4), and likewise for the other block. Define the joining factor in the source majorant to be
$$
 \int p_{s,J_A}(Q_s(\cdot-z))p_{s,J_C}(Q_s(\cdot-z))\,dz .
$$
This choice is independent of $l$. The integral is bounded by $C_l(D_A D_C)^l d_s(x,y)^{-l}$ for $l>2$, by splitting according to which distance is at least $|x-y|/2$. The factors $\ell_s^{-2}$ cancel against the area from convolution. This times the two lower majorants, summed over the Leibniz splits, gives a source majorant $A^B_{n,j,s}$. The powers in the field add to $P_n-2$. Since $D_s\le C D_A D_C d_s(x,y)$, choose $l>p+2$, use (11) in both blocks and integrate $y$. The last integral costs $C\ell_s^2$. The exponent is $E_a+E_c-2=E_n$. This proves the source assertion without losing any spatial moments.

Let $Z$ be the centered Gaussian increment of covariance $C_{r,s}$. For any fixed finite power $k$, $\mathbb E(1+a_{s,J}(Z))^k\le C_k D_s^{C_k}$. Indeed the derivatives of orders one through three scaled by $\ell_s^{|j|}$ have point variances bounded by $C_j\int_r^s e^{-2|j|(s-u)}du$ by (4). Cover the hull by $O(D_s^2)$ scaled unit squares, use the Sobolev estimate for the gradient on each and Gaussian moments. Also $a_{s,J}(\phi)=e^{r-s}a_{r,J}(\phi)$ and $p_{s,J}(h)\le p_{r,J}(h)$.

For $q\ne0$ apply the following identity to $f=D^j B_{n,s}^q$ with directions fixed. Write $C=C_{r,s}$, $x=x_1$. Then
$$
 P_{r,s} f(\phi)
 =e^{-q^2\beta^2 C(0)/2}\,
 \mathbb E f\left(\phi+Z-Z(x)+i q\beta(C(\cdot-x)-C(0))\right).                \tag{13}
$$
To see it, extract $e^{iq\beta Z(x)}$ by charge covariance and use the Gaussian characteristic function on each exponential in the remaining field differences. This proof works even for degenerate covariance. By (5) the added imaginary part costs at most a power of $D_s$ in (12) and its scaled gradient is bounded. Thus the charged integrand in (9), differentiated $j$ times, admits the majorant in (12) at scale $r$ with coefficient
$$
 C D_s^{C'} A^B_{n,j,s} e^{-b q^2(s-r)}.
$$

For $q=0$, $f=P_{r,s} B^0_{n,s}$ is even and invariant under constant shifts. In $f(\phi)-f(0)$ replace $\phi$ by $\phi-\phi(x)$ and replace every direction by $h-h(x)$. Each replacement has $p_{s,J}$ at most $2D_s e^{r-s}$ times the corresponding $a_{r,J}$. For zero derivatives use Taylor's formula through the vanishing linear term. For one derivative use $Df(0)=0$ and one integral of the second derivative. For $j\ge2$ use the input directions directly. This supplies at least **two** factors $e^{r-s}$, and at most two extra powers of the field. The coefficient is bounded by
$$
 C D_s^{C'} A^B_{n,\max(j,2),s}e^{-2(s-r)} .
$$
In detail the zeroth-order remainder is
$$
 \int_0^1 (1-\theta)D^2 f(\theta\phi)
       [\phi-\phi(x),\phi-\phi(x)]\,d\theta,
$$
and the first differential is $\int_0^1D^2 f(\theta\phi)[\phi-\phi(x),h-h(x)]d\theta$. The exponential of the imaginary part can be bounded using the original path $\theta\phi$ before subtracting constants, since neutral derivatives are invariant also under complex constant shifts.

Integrate these nonnegative coefficients from $r$ to infinity to define $A_{n,j,r}$, taking finite sums over charges as needed. Since $D_r\le D_s$, the remaining scale gaps are
$$
 bq^2-E_n\ \ge (n-1)\alpha>0\quad(q\ne0),\qquad 2-E_n=n\alpha>0.             \tag{14}
$$
This proves (11)–(12). In particular even an order with $E_n=0$ has a strictly positive integration gap. $\square$

### 3.2. Limits and spatially resolved estimates

The integrated kernels and their field derivatives converge as $T\to\infty$. Here is a quantitative justification that avoids a choice of versions on coincident tuples. For $T'\ge T\ge r$, use the preceding induction for differences with an extra factor $e^{-\xi(T-r)}$ in (11), where $0<\xi<\alpha$. Order one has zero difference. For $s\le T$ expand the product difference with one differenced block, gaining $e^{-\xi(T-s)}$. The source difference still has charge and parity, so (13) and the neutral argument apply to it. For $s>T$ bound the single remaining integrand and use $1\le e^{-\xi(T-r)}e^{\xi(s-r)}$. Thus all gaps (14) decrease by only $\xi$. This proves the difference estimate at each order. More precisely one can take the very same construction of majorants with the two scale decay exponents reduced by $\xi$, and put $e^{-\xi(T-r)}$ outside the majorant. No differentiability in the terminal parameter is used. Integrating before passing to the limit gives convergence in every fixed field derivative on bounded subsets of $E$, locally uniformly in scale, uniformly in the first point. The same applies to the sources. From (10) and the trace bounds below we get convergence also for $\partial_r u$, so (10) holds for the limits.

For clarity, the estimates that follow from (11)–(12) for real fields are
$$
 |D^j u_{n,r}(x;\phi)[h_1,\ldots,h_j]|
 \le C e^{E_n r}(1+U_x(\phi))^{P_n}\prod_i S_x(h_i).                          \tag{15}
$$
Use (7) and take sufficiently many diameter moments, for instance $p=8P_n+9j$ in (11). For $b_n$ the power is $P_n-2$. All bounds hold separately for the neutral components. In particular $|d_n(x)|\le C e^{E_n r}$, since $\int S_x(q_z)^2dz\le C$. In (15), replacing one direction by $q_z$ allows its factor to be replaced by
$C_l\ell^{-1}d_r(x,z)^{-l}$ for **any** $l>2$, using the hull estimate in the proof of (11) before the other variables are integrated. Thus for $a+c=n$ and $\|h_i\|_r\le1$,
$$
 \left|D^j[u_a(x),u_c(y)]_r[h_1,\ldots,h_j]\right|
 \le C_l e^{(E_a+E_c)r}d_r(x,y)^{-l}
 (1+U_x)^{P_a}(1+U_y)^{P_c}.                                                \tag{16}
$$
We omit $\phi$ and $r$ when unambiguous. These estimates hold with the same time-difference gain just proved for changes in terminal cutoff. 
One can now define the limiting $u_n^q$ directly in increasing order. Use the first-order formula and then (8) integrated over all variables but the first, i.e. the first formula of (10) restricted to charge splits $q_1+q_2=q$. Apply (9) to that integrated source with upper endpoint infinity. To justify this description, for fixed $r,s$ the finite integrated sources converge in the Gaussian averages by (15) for the sources and the finite moments of $U_{s,x}(Z)$. For the subsequent integration in $s$, the proof of (11) gives an integrable majorant *after* the Gaussian average and neutral subtraction, bounded at fixed $r,\phi$ by a constant times $e^{-\alpha(s-r)}$ for $n\ge2$. Thus the recursive prescription equals the cutoff limit. The order of averaging and absolute estimation matters for charged terms.


## 4. The modified potential and its defect

Set
$$
 \gamma=(N+1)\alpha-2>0,\qquad
 \eta=\frac{\gamma}{8N},\qquad L=\lceil 6/\eta\rceil,\qquad
 R=e^{\eta r},\qquad \sigma=\alpha-2\eta>0 .
$$
Here $\gamma\le\alpha$ and $4N\eta=\gamma/2$. Define on all of $E$
$$
 f_{1,r,x}=1,\qquad f_{n,r,x}(\phi)=\exp\{-(U_{r,x}(\phi)/R)^{2L}\}\quad(n\ge2),
 \qquad w_{n,r}(x)=f_{n,r,x}u_{n,r}(x).
$$
There is no exclusion of any field configuration or stopping of the dynamics. The function is smooth at $U=0$ since $U^2$ is quadratic. With either the finite or limiting coefficients use
$$
\begin{aligned}
 V_r&=\sum_{n=1}^N\int_K w_{n,r}(x)\,dx,\qquad F_r=-D V_r,\\
 d_r^{\rm vac}&=\sum_{n=2}^N\int_K d_{n,r}(x)\,dx,\\
 H_r&=\mathcal L_r V_r-\tfrac12[V_r,V_r]_r+d_r^{\rm vac}.
\end{aligned}\tag{17}
$$
The symbol $d_r^{\rm vac}$ denotes a scalar and is separate from the spatial distance $d_r(x,y)$. The force acts on a test function by restriction to $K$. In particular $k_r F_r(z)=F_r[k_r(z-\cdot)]$ and the noise coefficient is $Q_r^*F_r$ with $Q_r$ viewed as mapping into $E$. The scalar in (17) is exactly the change produced by adding $\int_0^r d_s^{\rm vac}ds$ to $V_r$. At finite $T$, $V_T=V_T^{\rm bare}$, with no modification of the interaction or the Wick factor.

Here are two estimates for (17). With $v_r=k_rF_r$, using the norm in (6) for field directions and its dual norm $\|\cdot\|_{r,*}$, they are
$$
 \sup_{z\in\mathbb R^2}\ell^{|j|}
 \big(|\partial^j v_r(\phi)(z)|+
   \|D\partial^j v_r(\phi)(z)\|_{r,*}\big)\le C_j e^{-\sigma r},              \tag{18}
$$
$$
 |H_r(\phi)|+\|D H_r(\phi)\|_{r,*}
 \le C e^{-\tau r}+C e^{(2-\sigma)r}
       \int_K {\bf1}_{U_{r,x}(\phi)>R^{1/2}}\,dx,\qquad
 \tau=\min(1,\gamma/2).                                                      \tag{19}
$$
In particular the integral on the right of (19) measures an area. The constant in the drift estimate is independent of the field.

**Proof of (18).** The field derivatives of $f=f_{n,r,x}$ of any fixed order $j$ are bounded by
$$
 C_j e^{-(U_x/R)^{2L}/2}\prod_i S_x(h_i)
$$
for $n\ge2$, also with one $\partial_r$ at fixed field. Indeed the scaled quadratic form $U_x^2/R^2$ has first and second variations bounded by $2U_x U_x(h)/R^2$ and $2U_x(h)U_x(k)/R^2$. Its time derivative and the polarized derivatives thereof obey the same type of bounds, since each weight has bounded logarithmic derivative. Polynomial factors in $U_x/R$ absorb into half the exponential. On $U_x\le R^{1/2}$ the corresponding derivatives of $f-1$, including order zero, are bounded by
$$
 C_j R^{-L}\prod_i S_x(h_i).                                                 \tag{20}
$$
For example, in a differentiated power $(U_x^2/R^2)^L$ every factor is $O(R^{-1})$ there after extracting the direction norms, also when differentiated in time. Apply the chain rule and $1-e^{-z}\le z$ for $z\ge0$.

Consequently (15) for $w_n$ holds with $(1+U_x)^{P_n}$ replaced by $C R^{P_n}$, including $n=1$ because $P_1=0$. This gives the bound $C e^{(2-n\sigma)r}$ times the direction factors. In $D w_n$ and $D^2w_n$ insert the scaled derivative of $k_r(z-\cdot)$ and integrate in $x$. By (7) this gains $C\ell^2$, proving (18). It also gives $\|v_r(\phi)\|_r+\|D v_r(\phi)\|_{r\to r}\le C e^{-\sigma r}$ on $K$ by integrating the squared weights in (6). For finite scales all needed maps are continuously differentiable, with higher field derivatives estimated in the same way. The difference estimate of §3.2 passes to these bounds, and the definitions in (17) have locally uniform limits on bounded sets, including their first field derivatives.

**Proof of (19).** We give details of the cancellations since large volume factors in a defect estimate could prevent uniform integrability. Suppress $r$ in subscripts. Expand $\mathcal L(f_n u_n)$ with the trace product rule and use (10). The exact result for $H$ is the sum of

* the integrals over $x$ for $2\le n\le N$ of
  $$
     (1-f_n(x))d_n(x)+u_n(x)\mathcal L f_n(x)+[f_n(x),u_n(x)]_r,
  $$
* half the integrals over $x,y$ for $a+c=n\le N$ of
  $$
      f_n(x)[u_a(x),u_c(y)]_r-[w_a(x),w_c(y)]_r,                            \tag{21}
  $$
* minus half the integrals over $x,y$ for $a,c\le N$, $a+c>N$, of $[w_a(x),w_c(y)]_r$.

We bound up to one additional field derivative with $\|h\|_r\le1$. Write $\epsilon_x={\bf1}_{U_x>R^{1/2}}$. Each first-group integrand is bounded by
$C e^{(2-n\sigma)r}(R^{-L}+\epsilon_x)$. For the terms containing derivatives of $f_n$, use (20) or the exponential bound absorbing $(1+U_x)^{P_n}$, and use $\int S_x(q_z)^2dz\le C$. The vacuum term uses the bound on $d_n$.

For (21), a bound including that derivative is
$$
 C e^{(4-n\sigma)r}d_r(x,y)^{-8}(R^{-L}+\epsilon_x+\epsilon_y).                \tag{22}
$$
To verify it first bound each term separately without the last parentheses. The $w,w$ term uses (7) for both insertions of $q_z$ and convolution with exponent eight. For the first term only $x$ carries a multiplier. Use (16) with $l>8+8P_c$, transfer $U_y$ to $x$ by (7) and absorb the resulting polynomial at $x$ against $f_n$ or its derivatives. This works because $n\ge2$. On the set where **both** points are small, expand
$$
 (f_n(x)-f_a(x)f_c(y))[u_a(x),u_c(y)]_r
 -f_a(x)u_c(y)[u_a(x),f_c(y)]_r
 -u_a(x)f_c(y)[f_a(x),u_c(y)]_r
 -u_a(x)u_c(y)[f_a(x),f_c(y)]_r .
$$
Every term retains a factor (20), with the same property after one derivative. Use (15), (7) and convolution. This proves (22), including where only one point is large.

The last group obeys the bound without the last parentheses of (22). Integration of $d_r^{-8}$ in either point gives $C\ell^2$. In the last group,
$$
 2-n\sigma=2-n\alpha+2n\eta\le-\gamma+4N\eta=-\gamma/2.
$$
In the other groups $2-n\sigma\le 2-\sigma$ and $R^{-L}\le e^{-6r}$. This proves (19). $\square$

## 5. Forward solutions and the exceptional area

Use superscript $T$ for the finite version of (17) and its solution, with $T=\infty$ giving the unmarked version. On finite intervals the noise is continuous in $E$ since $Q_r$ restricted to $K$ is locally square integrable in Hilbert–Schmidt norm, by (4). This holds on every larger square and for every finite Sobolev order. On $K$, (18) and norm equivalence on compact time intervals give global Lipschitz continuity and boundedness for the drift. Picard iteration of the integral equation gives a unique strong solution up to any finite time in its domain. Using the drift evaluated on this restriction defines it on the whole plane, with consistency and uniqueness. On compact time intervals $X^T\to X$ almost surely in $E$, by the drift difference bound and Gronwall's inequality. The correction converges locally in time also in spatial supremum norm on the whole plane by (18) and the corresponding difference estimate.

For any fixed $\epsilon>0$ let $\chi(z)=(1+|z|^2)^{-3/2}$ and take the state space with norm $\|\chi f\|_{H^{-\epsilon}(\mathbb R^2)}$. The free martingale converges there almost surely and in mean square. Indeed the squared Hilbert–Schmidt norm of $\chi A^{-1/2}$ into $H^{-\epsilon}$ is, up to Fourier constants,
$$
 \iint \langle p\rangle^{-2\epsilon}|\widehat\chi(p-k)|^2(m^2+|k|^2)^{-1}\,dk\,dp<\infty
$$
by transferring the weight to $k$ and using Sobolev regularity of $\chi$ of every nonnegative order. This bounds the integrated trace and gives the claim by Hilbert martingale convergence. The drift tail is bounded in spatial supremum by $Ce^{-\sigma r}$ after time $r$, uniformly in the terminal time. Consequently $X_T^T\to X_\infty$ almost surely in this state space. In addition
$$
 \sup_{T\ge r}\sup_{x\in K}U_{r,x}(X_r^T-W_r)\le C_0                             \tag{23}
$$
pathwise with deterministic $C_0$, by monotonicity of (6) and (18).

We prove the essential probabilistic estimate
$$
 \sup_{0<T\le\infty}\mathbb E
 \exp\left(p\int_0^T
    (|H_r^T(X_r^T)|+\|D H_r^T(X_r^T)\|_{r,*})\,dr\right)<\infty
 \quad(0<p<\infty).                                                         \tag{24}
$$
In fact the integrands have a common random upper bound independent of $T$ with the same property.

First, $U_{r,x}(W_r)$ is the Hilbert norm of a Gaussian vector with uniformly bounded second moment. This follows from (4) as in §3.1, using $\int_K(1+|y-x|^2/\ell^2)^{-8}dy\le C\ell^2$. Diagonalizing the covariance with bounded trace gives $\sup_{r,x}\mathbb E e^{c U_{r,x}(W_r)^2}<\infty$ for a fixed $c>0$ by the product formula for Gaussian squares.

For $a_r=R^{1/2}/4$ define
$$
 Z_r=\left(\int_K(U_{r,x}(W_r)-a_r)_+^2\,dx\right)^{1/2}.
$$
Then $\mathbb E Z_r\le C e^{-c'R}$ by the preceding bound. More importantly, its Gaussian Lipschitz constant is at most $C\ell$. Indeed under a Cameron–Martin shift $h=G_r^{1/2}f$,
$$
 |\delta Z_r|^2\le \int_K U_{r,x}(h)^2dx
 \le C\sum_{j=1}^3 \ell^{2j}\|\nabla^j G_r^{1/2} f\|_2^2
 \le C\ell^2\|f\|_2^2 .
$$
The last step uses $\ell^j |p|^j(m^2+|p|^2)^{-1/2}e^{-(m^2+|p|^2)/(2t)}
\le C_j\ell$ for $j\ge1$. The ordinary Gaussian Lipschitz concentration inequality gives
$$
 \sup_r\mathbb E e^{c_1 (Z_r/\ell)^2}<\infty                                 \tag{25}
$$
for some $c_1>0$, since $\ell^{-1}\mathbb E Z_r$ stays bounded. Equivalently apply finite-dimensional Gaussian concentration to orthogonal projections of the input white noise. The Lipschitz constant is unchanged as an upper bound, the images converge in $L^2(\Omega;E)$ at each fixed time, and one passes by Fatou after centering. Only a one-time concentration inequality is being used.

For comparison, replacing this spatial $L^2$ norm by a supremum would only give a Lipschitz bound of order one from (7) and the Gaussian variances. The gain $\ell^2$ in the square of the Lipschitz bound will cancel the spatial factor $e^{2r}$ in (19).

Choose $r_0$ with $R^{1/2}\ge4C_0$ for $r\ge r_0$. By (23) the exceptional area in (19) is at most $4R^{-1} Z_r^2$ there, since on this set $U_{r,x}(W_r)-a_r\ge R^{1/2}/2$. Thus a common majorant for the left integrands of (24) is deterministic and bounded on $[0,r_0]$, and thereafter bounded by
$$
 C e^{-\tau r}+C e^{-(\sigma+\eta)r}(Z_r/\ell)^2.
$$
For any prescribed $p$, take $r_1\ge r_0$ so large that $p C\int_{r_1}^\infty e^{-(\sigma+\eta)r}dr\le c_1$. Jensen's inequality with the normalized tail weight and (25) bound the exponential moment of the tail. On $[0,r_1]$ use (19) with the full area $|K|$. This gives (24) and the common majorant assertion, by using the minimum of the two bounds where both apply. In particular this argument needs neither scale independence nor a small coupling.

## 6. Identification of the limiting probability

For finite $T$ write $I^T=\int_0^T H_r^T(X_r^T)\,dr$. By local convergence, (19) and the common integrable majorant, $I^T\to I$ almost surely, and (24) gives convergence of $e^{-I^T}$ to $e^{-I}$ in all finite $L^p$. The denominators have a uniform positive lower bound by Jensen. Set $M^T=e^{-I^T}/\mathbb E e^{-I^T}$.

For completeness, at finite $T$ apply Itô's formula to $V_r^T(W_r)$ on $K$. The formula is the Hilbert-space formula on $E$ with the trace in §3. The coefficients are $C^{1,2}$ there by the finite integrals and (6), with locally bounded derivatives on bounded sets, and the noise has finite integrated trace. The stochastic exponential $\mathcal E_T$ driven by $(Q_r^*F_r^T(W_r),dB_r)$ is a true martingale density by Novikov, since its integrand norm is deterministically bounded on $[0,T]$ by (7), (15) and the multiplier bounds. Formula (17) gives the exact factorization
$$
 e^{-V_T^{\rm bare}(W_T)}
 = e^{-V_0^T(0)+\int_0^T d_r^{{\rm vac},T}dr}
   \mathcal E_T\,\exp\left(-\int_0^T H_r^T(W_r)\,dr\right).
$$
Under the exponential tilt $W$ has the law of $X^T$ by Girsanov and uniqueness. Hence (1) is precisely $\mathbb E[M^T f(X_T^T)]$. Passing to the limit for bounded continuous $f$ proves (3). The scalar prefactor cancels before taking any limit. In particular we require no infinite-time absolute continuity of the interacting field with respect to the free field. The closed martingale $\mathbb E[M\mid\mathcal F_r]$ is uniformly integrable, and even the supremum of the difference between the processes closed by $M^T$ and $M$ goes to zero in $L^p$ for $1<p<\infty$ by Doob's inequality.

## 7. Orders at and above the seventh threshold

For $48\pi/7\le\beta^2<7\pi$, $N=7$. In addition to all lower terms the new density in (17) is $f_{7,r,x}u_{7,r}(x)$, where, writing $u_{a,s}^q(x)$ for a single charge integrated over its other points,
$$
 u_{7,r}(x)=-\tfrac12\sum_{a=1}^6
 \sum_{q_1,q_2}\int_r^\infty\int_K
 P_{r,s}[u_{a,s}^{q_1}(x),u_{7-a,s}^{q_2}(y)]_s\,dy\,ds.
$$
Indeed the charges at order $a$ have the parity of $a$. There is no seventh-order neutral subtraction. Both $-f_7 D u_7$ and $-u_7 D f_7$ enter the force density. At the left endpoint $E_7=0$, so a residual seventh-order term would not be time-integrable by the undamped power count alone. The worst seventh-order charged integration gap is $6\alpha=12/7$. The eighth-order raw residual exponent there is $-2/7$. At $\beta^2=7\pi$ one instead takes $N=8$, including its neutral subtraction. The general rule gives a finite number of operations at fixed subcritical frequency. It is an order choice for the reference potential only. The entire remaining defect, including the high orders and the multiplier terms, stays inside the exponential in (3).

## 8. Weak control and the scalar backward equation

Put $A_g=g(X_\infty)+I$. For a predictable $L^2(\mathbb R^2)$-valued noise drift $z$, require the exponential of
$\int(z_s,dB_s)-\tfrac12\int\|z_s\|_2^2ds$ to be a uniformly integrable martingale with terminal density $D^z$ and require finite mean energy under $P^z=D^z P$. Here the integrals defining the exponential are on $[0,r]$ first, with locally finite quadratic variation. Write $\mathbb E^z$ for the tilted expectation. The control uses the filtration of $X$. In fact $W$ is recovered from (2), and $W$ generates the Brownian filtration. To see the latter on a finite interval, deterministic integrands $s\mapsto Q_s f_s$ from time-step Schwartz tests have dense span in the noise space. A vector orthogonal to them is killed by $Q_s$ almost everywhere by separability, and the heat multiplier is injective for $s>0$. This proves equality of the augmented filtrations.

Define
$$
 \mathcal W(g)=\inf_z\ \mathbb E^z\left[A_g+\tfrac12\int_0^\infty\|z_s\|_2^2 ds\right].
                                                                            \tag{26}
$$
Equivalently controls are in the completion of force tests in the norm $\|Q_s^*u_s\|_2$, since the range is dense. Under the tilt the forward equation gets the additional drift $Q_s z_s$. The energy cost equals relative entropy. Indeed, the logarithm of the density under the tilted probability is the stochastic integral against $B^z=B-\int z\,ds$ plus half the energy. The integral is square integrable under that probability. This identity follows on finite intervals by Girsanov and then at infinity by the finite mean energy and the convergence of the density, which is strictly positive almost surely under the tilt. Thus $A_g$ is integrable under every admissible tilt by (24) and the entropy inequality.

Let $D=e^{-A_g}/\mathbb E e^{-A_g}$ and $D_r=\mathbb E[D\mid\mathcal F_r]$ in §§8–9, where there is no longer any tuple diameter. The Brownian representation theorem gives $dD_r=D_r(z_r^*,dB_r)$, since $D_r$ is continuous and strictly positive up to its strictly positive limit. Both $D$ and $D^{-1}$ have moments of every finite order by (24). In particular this stochastic logarithm is well defined and its energy has finite tilted mean. For the latter claim, stop at time $j$ or accumulated energy $j$, whichever occurs first, and use
$\tfrac12\mathbb E^{*}\int_0^{\tau_j}\|z_s^*\|_2^2ds
=\mathbb E[D_{\tau_j}\log D_{\tau_j}]\le\mathbb E[D\log D]$.
Here $P^*=D P$. The stopping times exhaust the half-line since on every compact interval the positive continuous martingale has a positive minimum and finite quadratic variation. In fact the total quadratic variation of $D_r$ is finite almost surely by $L^2$ boundedness, and the infimum of the density over the compactified half-line is positive almost surely. This proves admissibility. For any competitor the cost minus $-\log\mathbb E e^{-A_g}$ equals the entropy of $P^z$ relative to $P^*$, so the infimum is attained at $z^*$. Taking differences of values proves the Laplace identity.

Explicitly, with $Y_r=-\log\mathbb E[e^{-A_g}\mid\mathcal F_r]-\int_0^r H_s(X_s)ds$, the backward equation under $P^*$ is
$$
 dY_r=-(H_r(X_r)+\tfrac12\|z_r^*\|_2^2)dr-(z_r^*,dB_r^*),\qquad
 Y_\infty=g(X_\infty).
$$
This is Itô's formula and martingale convergence. The terminal law under $P^*$ is $e^{-g}\nu_{\rm sG}^\rho/\nu_{\rm sG}^\rho(e^{-g})$, so the law asked for without an observable tilt corresponds to $g=0$.

## 9. The force-valued backward equation

We verify a distributional version of [Meyer, (1.19)](https://arxiv.org/pdf/2607.20632), including the terminal term when present. Let $g(\phi)=G(\phi(\psi_1),\ldots,\phi(\psi_d))$, with smooth compactly supported real tests and $G\in C_b^1$. Work on a square $K'$ containing $K$ and these supports in its interior. Here take $E'=H^3(K')$ and the norms (6) on $K'$ for variations. The construction of $F,H$ still uses $K$. Restriction decreases the variation norm and (18) bounds the drift and its derivative also on $K'$. Write $v_s=k_s F_s$, and use a star on a linear map for its transpose. We claim there is an adapted $(E')^*$-valued $R_r^*$ (the star on this process indicates the optimal tilt), with $z_r^*=Q_r^* R_r^*$ almost everywhere, such that under $P^*$
$$
\begin{aligned}
 X_r&=\int_0^r k_s(F_s(X_s)+R_s^*)\,ds+W_r^*,\qquad W_r^*=\int_0^r Q_s\,dB_s^*,\\
 R_r^*[h]&=\mathbb E_r^*\left[
 -Dg(X_\infty)[h]+\int_r^\infty
 \big(-D H_s(X_s)[h]+R_s^*[D v_s(X_s)h]\big)ds\right],\qquad h\in E'.

\end{aligned}\tag{27}
$$
Here $Dg$ acts on continuous variations via integration against the tests. Since $F=-DV$, the transpose term is the weak form of $D F_s\, k_s R_s^*$ by symmetry of the second derivative. The first equation on the plane uses the extension of a functional by restriction of its tests. This also specifies the meaning of the force in (2), without requiring an unsmoothed force to be an $L^2$ function.

**Linear response.** Let $J_{r,s}$ be the evolution on $E'$ with $J_{r,r}=1$ and $\partial_s J_{r,s}=D v_s(X_s)J_{r,s}$. It exists with inverses on every compact interval by the bounded operator integral equation. From monotonicity of the norms, (18) and Gronwall,
$$
 \|J_{r,s}h\|_s\le C\|h\|_r,\qquad
 \|(J_{r,\infty}-J_{r,s})h\|_{C(K')}\le C e^{-\sigma s}\|h\|_r.
$$
For the second assertion integrate the derivative in supremum norm, defining $J_{r,\infty}$ only as a map to continuous functions. Define
$$
 R_r^*[h]=-\mathbb E_r^*\left[
 Dg(X_\infty)[J_{r,\infty}h]
 +\int_r^\infty D H_s(X_s)[J_{r,s}h]\,ds\right].                             \tag{28}
$$
All these are Bochner conditional expectations of continuous linear functionals on a separable Hilbert space. In the scaled dual norm this is bounded by
$C\mathbb E_r^*[1+\int_0^\infty\|D H_s(X_s)\|_{s,*}ds]$,
which has a maximal function in every finite $L^p(P^*)$ by (24), Hölder and Doob. For a continuous version, put
$$
 A_s'=J_{0,s}^* D H_s(X_s),\quad
 L'=J_{0,\infty}^*Dg(X_\infty)+\int_0^\infty A_s'\,ds,\qquad
 R_r^*=-(J_{0,r}^{-1})^*
          \left(\mathbb E_r^* L'-\int_0^r A_s'\,ds\right).
$$
This is (28) by $J_{r,s}=J_{0,s}J_{0,r}^{-1}$. The Hilbert-valued martingale in the parentheses has a continuous version by Bayes' formula and Brownian representation under $P$ applied to $D L'$, which is square integrable by (24). The remaining factors are continuous on each finite interval. This gives predictability. Using
$J_{r,s}=1+\int_r^s J_{u,s}D v_u(X_u)du$
in (28) and conditioning at $u$ gives the second line of (27). The identity holds also for the continuous endpoint by passage to the limit. Conditional Fubini follows from the preceding bounds, (24), and $\int_0^\infty Ce^{-\sigma u}du<\infty$.

**Identification with the optimal noise drift.** We supply this step because an entropy formula alone would not identify the adjoint. For $j<\infty$ set
$$
 L_j=\exp\left(-g(X_j)-\int_0^j H_s(X_s)ds\right)
$$
using the *limiting* forward equation. Fix $0\le a<b_0<j$, a bounded $\mathcal F_a$-measurable scalar $Y$, and a deterministic $L^2$ time-space direction $f$ supported in $(a,b_0)$. A shift of the noise by $f\,dr$ gives first variation of $X_s$ equal to $\int_a^{b_0\wedge s} J_{r,s}Q_r f_r\,dr$ for $s\ge a$. This follows by differentiating the pathwise Lipschitz integral equation on the finite interval. For example, subtract the two shifted integral equations, divide by the shift size and use the mean value formula for $v_s$ and Gronwall's inequality on $[0,j]$. Variation of constants then gives the displayed first variation. Gaussian integration by parts yields
$$
 \mathbb E\left[Y L_j\int_a^{b_0}(f_r,dB_r)\right]
 =-\mathbb E\left[Y L_j\int_a^{b_0}\left\{
 Dg(X_j)[J_{r,j}Q_r f_r]
 +\int_r^j D H_s(X_s)[J_{r,s}Q_r f_r]ds\right\}dr\right].                      \tag{29}
$$
Indeed the past variable is unchanged under the shift. On this finite interval (18)–(19) give deterministic bounds for the exponential and its directional derivative, so differentiation of the Cameron–Martin identity is legitimate. The braces are bounded by $C\|f_r\|_2(1+\int_0^\infty\|D H_s(X_s)\|_{s,*}ds)$ by (7) and the linear response bounds. Thus (24) and endpoint convergence justify the limit $j\to\infty$ on both sides. Divide by $\mathbb E e^{-A_g}$, use (28), and compare with the martingale representation of $D_r$. We obtain
$$
 \mathbb E\int_a^{b_0} Y D_r(z_r^*-Q_r^* R_r^*,f_r)\,dr=0.
$$
The first integrand coefficient $D_r z_r^*$ is square integrable by the representation theorem. The second is locally square integrable by (28), (7) and conditional Jensen applied to the density-weighted bound under $P$. Density of elementary predictable tests and strict positivity of $D_r$ give the claimed equality. Girsanov now gives the first line of (27). The integral of the added drift converges in $H^1$ by the estimate
$$
 \left\|\int_a^{b_0} Q_s z_s^*ds\right\|_{H^1(\mathbb R^2)}
 \le C_m\left(\int_a^{b_0}\|z_s^*\|_2^2ds\right)^{1/2}.
$$
This last bound follows by Fourier Cauchy–Schwarz and $\int_0^\infty Q_s^2ds=A^{-1}$. Since $H^1$ in two dimensions does not give an $L^\infty$ bound, we verify uniform convergence separately.

For $h=k_r(z-\cdot)$ the norm $\|h\|_r$ is uniformly bounded by (7), and $\|h\|_{L^1}\le C e^{-2r}$. Hence
$|Dg(X_\infty)[J_{r,\infty}h]|\le C(e^{-2r}+e^{-\sigma r})$
by integrating the linear response from $r$ onwards. The remaining term in (28) is bounded by $C\mathbb E_r^*\int_r^\infty \|D H_s(X_s)\|_{s,*}ds$. Its expectation is integrable in $r$ since the common majorant in §5 has exponentially decreasing $L^2(P)$ norm for large scales by (25), and $D\in L^2(P)$. These bounds are uniform in $z$ and justify the asserted supremum convergence by Tonelli. This proves the theorem.

## 10. Scope and reproducibility

The argument constructs the law directly for the heat regularization (1). The modified potential is used for a change of reference process. Its spatial square and smooth multiplier affect that process, while the normalized terminal law is fixed by (1). Time can be returned to the variable $t$ by changing variables in the drift and defect integrals and using the time-changed Gaussian martingale. The construction does not require the finite recursion to converge as a power series in the coupling.

The companion verifier checks finite algebra, power counts and sign conventions. One independent test is the two-coordinate heat flow of covariance rate $\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)$ with bare potential $2\cos\phi_1-4\cos\phi_2$. For $y=e^{-(T-r)}$, heat averaging multiplies Fourier mode $(a,b)$ by $y^{a^2+ab+b^2}$. The program first forms the partition series $Z$ in the coupling, then computes the coefficients of $U=-\log Z$ by $Z'=-U'Z$. At each order it subtracts the zero-background evaluation of the neutral projection of $U$. It compares the result coefficientwise with (8)–(10), using $y\partial_y$ for $\partial_r$, through order eight. This test does not invoke the recursion being tested to construct the input. Neither the finite model nor the symbolic checks replace the analytic proof.
