# Logarithmic asymptotics for the massive relativistic Vlasov–Maxwell system

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. The result

We prove the expansions in [PC-12659](https://openrsi.foundation/openrsi-physics/commons/p/PC-012659/) in both small-data classes. In fact the logarithmic degree at order $k$ is at most $k$, and the coefficient of the first logarithm in the charge vanishes **if and only if** the entire leading charge profile vanishes.

Use units with $c=1$. Write $F=(E,B)$ and, for a species of mass $m>0$ and charge $q$, set

$$
 v(p)=p/\sqrt{m^2+|p|^2},\qquad
 K(p,F)=q(E+v(p)\times B),\qquad
 S=\partial_t+v(p)\cdot\nabla_x .
$$

The species index $\alpha$ is often implicit. Our conventions are

$$
 Sf=-\nabla_p\cdot(K f),\qquad
 (\rho,j)=\kappa\sum_\alpha q_\alpha\int (1,v_\alpha)f^\alpha\,dp ,
$$

$$
 \partial_t E=\nabla\times B-j,\qquad \partial_t B=-\nabla\times E,\qquad
 \nabla\cdot E=\rho,\qquad \nabla\cdot B=0 .
$$

Here $\kappa>0$ includes any fixed charge normalization, e.g. $4\pi$ in [the posing paper](https://arxiv.org/html/2609.29013v1). Since $D_p v$ is symmetric, $\nabla_p\cdot K=0$. For general $c$ in that paper take new variables $ct,x,p/c$, new phase density $c^3 f$, fields $F/c^2$, sources $(\rho/c^2,j/c^3)$ and normalization $\kappa/c^2$. Returning to the original variables replaces $\log t$ by $\log t+\log c$ in the polynomials and rescales their arguments and prefactors.

**Theorem.** Fix the finite species list and $L$. Take smooth initial data satisfying the two divergence constraints, with $f_0^\alpha\ge0$ supported in $|x|,|p|\le L$. The following sizes suffice, with threshold depending only on the fixed parameters.

* In (a), take $\sum_\alpha\|f_0^\alpha\|_{C^1}+\|F_0\|_{C^2}$ sufficiently small with $E_0,B_0$ supported in $|x|\le L$ as in Theorem 1.1 of the posing paper. The divergence constraint then implies global neutrality.
* In (b), take $\sum_\alpha\|f_0^\alpha\|_{C^2}+\|(E_0^{\rm tr},B_0)\|_{C^2}$ sufficiently small where $E_0^{\rm tr},B_0$ are divergence-free and supported in $|x|\le L$, and

  $$
    E_0(x)=E_0^{\rm tr}(x)-\nabla_x\int\frac{\rho(0,y)}{4\pi|x-y|}\,dy .
  $$

  No integral constraint on $\rho(0,\cdot)$ is required. Thus $M(K)=2$ suffices as a **smallness** index for smooth data.

For the resulting global smooth solution put $z=x/t$. For every integer $K_*\ge0$ there are polynomials $P_k(z,l)$ and $Q_k(z,l)$, $0\le k\le K_*$, of degree at most $k$ in $l$ with smooth coefficients such that

$$
 \begin{aligned}
 t^3(\rho,j)(t,tz)&=\sum_{k=0}^{K_*}t^{-k}P_k(z,\log t)
     +O_{C^d}(t^{-K_*-1}\log^{K_*+1}t),\\
 t^2 F(t,tz)&=\sum_{k=0}^{K_*}t^{-k}Q_k(z,\log t)
     +O_{C^d}(t^{-K_*-1}\log^{K_*+1}t).
 \end{aligned} \tag{1}
$$

The first norm is global in $z$, the second is on each $|z|\le1-\delta$. This holds for every fixed spatial derivative order $d$. Constants may depend on higher norms of the data. The $P_k$ have support in a common compact subset of the unit ball. In particular one can take $L_k=k$ and $M_{K_*}=K_*+1$ for the remainder logarithms in the question.

**Method.** At fixed initial position we project the characteristic flow onto $X/t$ using initial velocity as the integration variable. The Jacobian costs one derivative. A second integration by parts on a truncated light cone recovers precisely this derivative up to a logarithm. This gives smooth control of the projected measures before any asymptotic induction. The retarded field then uses only source times comparable with the observation time. The only resonant time integral in the construction is the first position correction.

## 2. Local theory and a field formula

Write $\epsilon$ for the indicated data size. In (b) the Coulomb field has $C^2$ norm bounded by $C\epsilon$ by moving up to two derivatives onto $\rho_0$ and integrating the locally integrable kernel of size $C|x|^{-2}$ over a translated bounded ball. Its derivatives of order $k$ are $O_k(|x|^{-2-k})$ far away. The fields therefore lie in every integer Sobolev space.

We recall the local argument to specify the continuation used below. With momenta confined to a fixed ball use a smooth cutoff equal to one on a larger ball in the transport coefficients, and a cutoff in the current integral. One has local smooth existence with continuation on finite intervals of bounded momentum support and bounded $\|\nabla_{x,p} f\|_\infty$ (summed over species) and $\|F\|_{W^{1,\infty}}$. Indeed let $Y_s$ be the sum of the $H^s_{x,p}$ particle norms and $H^s_x$ field norm, $s\ge6$. The symmetric Maxwell energy estimate uses $\|j\|_{H^s_x}\le C\sum_\alpha\|f^\alpha\|_{H^s_{x,p}}$. Commuting transport and using the Sobolev product rule gives

$$
 Y_s'\le C_s(1+\|F\|_{W^{1,\infty}}+\sum_\alpha\|\nabla_{x,p} f^\alpha\|_\infty)Y_s .
$$

In the commutator with $K$ the two bounds used are $\|\nabla K\|_\infty\|f\|_{H^s}$ and $\|K\|_{H^s_{x,p}}\|\nabla f\|_\infty$ with the momentum cutoff. The free velocity has bounded derivatives and is handled directly. Iterating linear transport with the preceding field and linear Maxwell with the preceding current gives uniform $Y_s$ on a short interval by Sobolev embedding. The difference estimate in $H^{s-1}$ bounds each successive difference by a fixed constant times the time integral of the preceding difference, with zero initial difference. This gives existence and uniqueness, and the displayed estimate propagates higher orders. Bounded forces on this short interval keep the support inside the cutoff by starting with a margin. The constraints propagate by continuity of charge. These estimates also give the stated continuation by restarting with a uniform margin. Only a finite-time continuation argument is needed.

For a smooth weight $\chi=\chi(p,\omega)$ write

$$
 M[\chi](s,y)=\int \chi(p,\omega) f(s,y,p)\,dp .
$$

We use this also for matrix weights and suppress the parameter $\omega\in S^2$. All weight bounds below involve finitely many derivatives on a fixed compact momentum ball. Write $s=t-r$, $y=x+r\omega$, $d_\omega=1+\omega\cdot v$, and set

$$
 T_i=\partial_{y_i}-\omega_i\partial_s,\quad
 \partial_s=(S-v\cdot T)/d_\omega,\quad
 \partial_{y_i}=T_i+\omega_i(S-v\cdot T)/d_\omega . \tag{2}
$$

On the cone $T=\omega\partial_r+r^{-1}\nabla_{S^2}$ when acting on a pulled-back function of $(s,y)$. Here and below the identities are applied before multiplying by angular weights.

The wave sources for $E,B$ are respectively $-\nabla\rho-\partial_t j$ and $\nabla\times j$. After removing the factor $\kappa q$ and the momentum integral, each component has the form $a\cdot T f+h S f$. For $E_i$,

$$
 a_j=-\delta_{ij}+(\omega_i+v_i)v_j/d_\omega,\qquad
 h=-(\omega_i+v_i)/d_\omega .
$$

For $B$, take $v\times$ the three electric rows, since $\nabla f\times v=v\times(-\nabla f-v\partial_s f)$. Define a scalar and a linear functional on field values by

$$
 A=-\omega\cdot a-\operatorname{div}_{S^2}((I-\omega\omega^T)a),
 \qquad C(p,\omega)F=\nabla_p h\cdot K(p,F). \tag{3}
$$

The magnetic $h$ is differentiated in full. Kirchhoff's formula, with $d\bar\omega=d\omega/(4\pi)$, gives componentwise

$$
 F=H+D_{\rm ini}+\kappa\sum_\alpha q_\alpha
 \int_{S^2}\int_0^t \big(M[A](s,y)+r M[C](s,y) F(s,y)\big)\,dr\,d\bar\omega . \tag{4}
$$

Here $H=\partial_t(t\langle F_0(x+t\omega)\rangle)+t\langle\partial_t F(0,x+t\omega)\rangle$ uses spherical averages, and $D_{\rm ini}$ is the sum with the same factors $\kappa q_\alpha$ of $t\langle M[\omega\cdot a](0,x+t\omega)\rangle$. Indeed the wave measure is $r\,dr\,d\bar\omega$. Radial integration by parts gives $D_{\rm ini}$ and $-\omega\cdot a$, angular integration gives the divergence in (3), and momentum integration gives $C$. In particular

$$
 A_E=-\frac{(1-|v|^2)(\omega+v)}{(1+\omega\cdot v)^2},
 \qquad A_B=v\times A_E . \tag{5}
$$

For example, the sphere divergence in (3) is $(\delta_{ij}-\omega_i\omega_j)\partial_{\omega_i} a_j-2\omega\cdot a$ with repeated indices summed. Substitution gives (5).

In **both** cases $H=D_{\rm ini}=0$ for $t>|x|+L$. All compact data terms vanish there, including the initial time derivatives by Maxwell and curl-freeness of the Coulomb part. For each charge point $y'$ the spherical average of $1/|x+t\omega-y'|$ is $1/t$ when $|x-y'|<t$, by direct polar integration. Its $x$ gradient vanishes. This accounts for the entire noncompact initial contribution. On each fixed bounded time interval $H,D_{\rm ini}$ are $O(\epsilon)$ in $C^1_x$ directly from their formulas.

## 3. Dispersion from the initial velocity

Put $\tau=1+t$, $\ell(t)=\log(2+t)$. Choose

$$
 \max_{\alpha,\,|p|\le L}|v_\alpha(p)|<b_0<b_1<b_2<b<1,
 \qquad L<R_0<R_1 .
$$

Use the tube $\mathcal D_t=\{|x|\le R_1+bt\}$. Start by assuming on a time interval from zero that

$$
 \|F(t)\|_{\mathcal D_t}\le\eta\tau^{-2},\qquad
 \|\nabla_x F(t)\|_{\mathcal D_t}\le\eta\tau^{-3}\ell(t), \tag{6}
$$

with supremum norms and a fixed sufficiently small $\eta>0$. All constants in the improvement of (6) are uniform for such $\eta$.

Launch particles at position $a$ with $|a|\le R_0$ and velocity $u$, $|u|\le b_1$. Here $a$ denotes a label, distinct from the row in (3). The characteristic equations in velocity variables are

$$
 \dot X=V,\qquad \dot V=\mathcal A(V)F(t,X),\qquad
 \mathcal A(v)F=\frac q m\sqrt{1-|v|^2}(I-vv^T)(E+v\times B). \tag{7}
$$

This uses $D_p v=(1-|v|^2)^{1/2}(I-vv^T)/m$. Until first exit from $|V|\le b_2$, $X$ stays in the tube and $|V-u|\le C\eta$ by integration. Thus there is no exit. The particle support lies in $|x|\le L+b_2t$ and in a fixed momentum ball.

For $D$ denoting label differentiation, $|DX|\le C+t\sup_{s\le t}|DV(s)|$. The differentiated acceleration is bounded by $C\eta(\tau^{-2}|DV|+\tau^{-3}\ell|DX|)$. The integrability of $\tau^{-2}\ell$ gives by Gronwall, for $t>0$,

$$
 |DV|\le C,\qquad \|D_u V-I\|+\|D_u(X/t)-I\|\le C\eta<1/4 . \tag{8}
$$

In particular $u\mapsto Z=X/t$ is injective on the label ball by the line segment estimate, with uniformly bounded inverse differential. Define

$$
 w(a,u)=f_0(a,p(u))\,m^3(1-|u|^2)^{-5/2},\qquad
 p(u)=mu/\sqrt{1-|u|^2}.
$$

The factor is the momentum Jacobian. Phase volume is preserved in $(x,p)$ by zero divergence. Therefore for any test function $\psi$,

$$
 \int \psi(z)t^3 M[\chi](t,tz)\,dz
 =\int w(a,u)\chi(p(V),\omega)\psi(Z)\,da\,du . \tag{9}
$$

In particular $t^3 M[\chi](t,tz)$ is the integral in $a$ of

$$
 \left.\frac{w(a,u)\chi(p(V),\omega)}{\det D_u Z}\right|_{u=Z(a,\cdot)^{-1}(z)} , \tag{10}
$$

extended by zero outside the image. The determinant is positive by (8). There is a uniform margin to the boundary of each image on the support, by $b_0<b_1$ and (8). Thus $\|M[\chi]\|_\infty\le C\epsilon\tau^{-3}$ globally, using bounded momentum and transport of $f$ at small times.

For observations in $\mathcal D_t$ and all large $t$, any nonzero source on the cone satisfies

$$
 t-s\le |x|+|y|\le R_1+bt+L+b_2s,\qquad s\ge c_0t \tag{11}
$$

for a fixed $c_0>0$. This also holds for moment derivatives by support. Equations (4), (6), (9) give $|F|\le C\epsilon(\tau^{-2}+\eta\tau^{-3})$ there. On bounded time intervals (4) gives $|F|\le C\epsilon$ as well. It remains to improve the gradient estimate.

## 4. Recovering a derivative on the cone

We give the estimate also at high orders. This avoids assuming a smooth scattering map or uniform estimates for its derivatives.

### 4.1. Truncation estimate

Fix $n\ge1$ and a large observation time $t$ in the tube. For $s$ as in (11) suppose that for all weights needed in the estimate,

$$
 |\partial_y^j M[\chi](s,y)|\le C_n B_*(t)\tau^{-3-j},\qquad 0\le j\le n-1. \tag{12}
$$

An order in a derivative superscript here denotes any derivative of that order. The bounds apply also to smooth weights obtained from (2) by angular or momentum differentiation. On the source support suppose $|F|\le C\tau^{-2}$, $|\partial_y^j F|\le C_n\tau^{-2-j}\ell(t)$ for $1\le j<n$, and the first derivatives satisfy (6). There $|\partial_s F|\le C\tau^{-3}\ell(t)$ by Maxwell, (6), and the zeroth moment estimate. Put

$$
 H_n(t)=\sup_{0\le s\le t}\frac{(1+s)^{n+2}}{\ell(s)}
                  \|\partial_x^n F(s)\|_{\mathcal D_s} ,
$$

taking the maximum over components and derivatives. Write $W_n(t)$ for a bound on $\|\partial_x^n f(s)\|_\infty$ for $0\le s\le t$ over all species. For any fixed $D_*>0$, put $r_*=\tau^{-D_*}$. We claim

$$
 \|\partial_x^n F(t)\|_{\mathcal D_t}
 \le C_{n,D_*} B_*(t)\tau^{-2-n}\ell(t)
       + C_n r_* W_n(t)
       + C_n\epsilon\tau^{-3-n}\ell(t)H_n(t). \tag{13}
$$

To see this, differentiate (4) at fixed $r,\omega$. If all $n$ derivatives fall on $F$ in $rM[C]F$, use $\int_0^t r\,dr=t^2/2$ and the small zeroth moment, giving the last term of (13). If $j$ fall on $F$ with $1\le j<n$, use (12) to bound the integral by $C_n B_*(t)\tau^2\tau^{-2-j}\ell(t)\tau^{-3-(n-j)}$. It remains to treat all $n$ derivatives on a moment, with outside factor $G=1$ or $r F_i(s,y)$ for a field component. For $0\le r\le r_*$ the bounded momentum ball gives the middle term of (13).

For $r_*\le r\le t$, write the differentiated particle integrand as $\partial_{y_i} g$, $g=\partial_y^{n-1} f$, and apply (2). The $T$ part is integrated by parts in $r$ and $\omega$ against the smooth weights and $G$. The upper endpoint vanishes by support, and the lower is bounded by $C_n B_*(t)\tau^{-2-n}$. The interior terms are moments of $g$ with new weights times factors bounded by

$$
 C_n\left(\frac{|G|}{r}+|\partial_r G|+\frac{|\nabla_{S^2}G|}{r}\right)
 \le C_n\left(r^{-1}+\tau^{-2}\ell(t)\right)
$$

where the derivatives of $G$ are along the cone. Indeed differentiating $r F_i$ gives terms bounded by $|F|+Cr(|\partial_s F|+|\nabla_y F|)$. Integrating $r^{-1}$ costs at most $(1+D_*)\log\tau$. Finally

$$
 Sg=-\nabla_p\cdot\partial_y^{n-1}(K f).
$$

After integrating in $p$ by parts this gives products of $\partial_y^j F$ and weighted moments of $\partial_y^{n-1-j}f$, $0\le j\le n-1$, times $G$. Their integrated bound is $C_n B_*(t)\tau\cdot\tau^{-n-4}\ell(t)$. This proves (13). In particular the estimates after integration by parts use derivatives **of** moments. Taking absolute values inside the momentum integral before the transfer would lose (12).

### 4.2. Crude estimate for the short interval

For clarity define

$$
 U_n(s)=\max_{|\beta|+|\gamma|\le n,\ \alpha}
 (1+s)^{-|\gamma|}
 \|\partial_x^\beta\partial_p^\gamma f^\alpha(s)\|_\infty .
$$

Under (6) one has $U_1(s)\le C\epsilon(1+s)^{d_1}$ for a fixed $d_1$. For $n\ge2$, assuming the scaled field estimates through order $n-1$ as above and polynomial bounds on $U_{n-1}$, one has

$$
 U_n(s)\le C_n(1+s)^{d_n}(1+H_n(t)),\qquad 0\le s\le t, \tag{14}
$$

for a finite exponent $d_n$ independent of $t,H_n(t)$. Here is the commutation detail. A positive number $k$ of momentum derivatives hitting $v\cdot\nabla_x$ gives a factor $(1+s)^{-k}$ on the weighted particle derivative. With $j$ spatial and $k$ momentum derivatives on the force, $j+k>0$, the factor is at most

$$
 C_n(1+s)^{1-k}\|\partial_x^j F(s)\|_{\mathcal D_s}
$$

on a weighted particle derivative of total order at most $n-j-k+1$. For $j+k=1$ this is $O_n((1+s)^{-1})$ by (6). Derivatives of the weight itself satisfy the same bound as multipliers. This gives the $n=1$ claim by integrating along transport, since all differentiated particle factors are supported in the tube. For $n\ge2$ the remaining terms involve $U_{n-1}$ and at most one factor $H_n(t)$, hence are bounded by a fixed polynomial in $1+s$ times $1+H_n(t)$. Gronwall with coefficient $C_n/(1+s)$ proves (14), enlarging the exponent if needed. Thus $W_n(t)$ can be taken to be the respective right-hand bounds with $s=t$.

### 4.3. Closing the small-data estimates

Apply (13) for $n=1$ with $B_*(t)=\epsilon$, $D_*>d_1+4$ and $H_1(t)\le\eta$ under (6). This gives $\|\nabla F(t)\|_{\mathcal D_t}\le C\epsilon\tau^{-3}\ell(t)$. On the initial bounded interval omitted in (11), direct differentiation of (4), using $U_1$, the initial terms and (6) on the particle support, gives $C\epsilon$ with a fixed constant. Thus both bounds in (6) improve by a factor two for sufficiently small $\epsilon$. This argument starts at $t=0$ by smallness. On any finite interval the same undivided formula (4) and its first spatial derivative bound $F$ in $W^{1,\infty}$ on **all** space, since every field factor in the integrals is multiplied by a moment or its derivative supported in the tube. Together with $U_1$ and bounded momenta this justifies continuation by Section 2. The solution is global.

### 4.4. Closing each higher order without higher smallness

We prove inductively for every $n\ge1$ that $H_n$ is bounded, as are the label derivatives of $V$ and $X/\tau$ through order $n$. This holds for $n=1$ by (6) and (8). For $n\ge2$ define

$$
 J_n(t)=1+\sup_{0\le s\le t,\ a,u,\alpha}
       (|D^n V(s)|+(1+s)^{-1}|D^n X(s)|).
$$

By (10), (12) holds with $B_*(t)=J_n(t)$ up to constants depending on the data and $n$. Indeed each ray derivative is $(D_u Z)^{-1}$ contracted with a label derivative in the inverse chart. At most $n-1$ such derivatives fall on the determinant, so the highest label derivative is $D^n Z$, and occurs at most linearly. All other factors are bounded by induction and (8). The $a$ integral is over fixed finite volume.

Take $D_*>d_n+n+4$ in (13), using (14). The induction hypotheses make $U_{n-1}$ polynomially bounded. Multiplying (13) by $\tau^{n+2}/\ell(t)$ gives for large $t$

$$
 \frac{\tau^{n+2}}{\ell(t)}\|\partial_x^n F(t)\|_{\mathcal D_t}
 \le C_n J_n(t)+ C_n\tau^{-1}H_n(t).
$$

Take a fixed large time after which the last coefficient is at most $1/2$. Taking the running supremum and including the finite initial part by smoothness yields $H_n(t)\le C'_n J_n(t)$. The cutoff time may depend on initial norms, $n$ and the already controlled lower orders. It is independent of the unknown higher-order suprema.

Differentiating (7) $n$ times gives

$$
 |D^n\dot V(t)|\le C_n\tau^{-2}\ell(t)(J_n(t)+H_n(t)).
$$

In fact a spatial field derivative of order $j$ has at most $j$ factors $D^{i}X$, each costing $\tau$ after scaling. An order-$n$ label derivative occurs only linearly, and the order-$n$ field derivative is multiplied only by first label derivatives. Since $D^n X$ is the time integral of $D^n V$ for $n\ge2$, Gronwall with the integrable coefficient $\tau^{-2}\ell(t)$ bounds $J_n$ and then $H_n$. Explicitly, the closed inequality is

$$
 J_n(t)\le C_n+C_n\int_0^t \frac{\log(2+s)}{(1+s)^2}J_n(s)\,ds .
$$

The integral of the kernel over the half-line equals $2\log 2$ by integration by parts. This proves the induction. All the uses of suprema can be made on arbitrary finite intervals before taking the global bound.

## 5. Two operations on asymptotic series

Henceforth $O_\infty$ means a bound in every fixed finite number of derivatives in the displayed space variables, with constants allowed to depend on the number. For labels use the fixed label balls, for moments use all rays, and for fields use compact subsets of $|z|<1$. There is no time differentiation implicit in this notation. Denote the scaled quantities by

$$
 \mathcal M[\chi](t,z)=t^3 M[\chi](t,tz),\qquad
 \mathcal F(t,z)=t^2 F(t,tz).
$$

For large times all moments are supported in $|z|<b$ with a fixed margin. By (10) and Section 4 they are uniformly bounded with all ray derivatives. The estimates hold uniformly for weights with bounded derivatives of the required orders, including angular parameters.

### 5.1. Retardation in ray coordinates

Change variables in (4) to $\lambda=s/t$, $\xi=(z+(1-\lambda)\omega)/\lambda$. On each $|z|\le1-\delta$, for all large times,

$$
 \mathcal F(t,z)=\kappa\sum_\alpha q_\alpha
 \int_{S^2}\int_{\lambda_0}^1
 \left[
 \lambda^{-3}\mathcal M[A](\lambda t,\xi)
 +t^{-1}(1-\lambda)\lambda^{-5}
       \mathcal M[C](\lambda t,\xi)\mathcal F(\lambda t,\xi)
 \right]d\lambda\,d\bar\omega . \tag{15}
$$

One may take $\lambda_0=\delta/4$ by the triangle inequality as in (11), after enlarging the time threshold. Only compact interior values of the field enter the product. A fixed smooth cutoff equal to one around the moment support and supported in $|\xi|<b$ can always be inserted on that field factor. Section 4 gives $O_\infty(\log t)$ for the cut-off scaled field. Thus (15) first gives the improved uniform bound $\mathcal F=O_\infty(1)$ on every compact interior cone, since $t^{-1}\log t$ is bounded.

Say a function has an expansion of order $N$ if it has the form

$$
 \sum_{k=0}^N t^{-k} R_k(\log t)
     +O_\infty(t^{-N-1}\log^{N+1}t),\qquad \deg R_k\le k . \tag{16}
$$

Sums, products and smooth compositions on compact ranges preserve this form by Taylor's formula, also in every fixed derivative norm by the chain rule. The same holds for substitution of an expanding argument in smooth *space* coefficients when the remainder is controlled in all the required space derivatives. In (15) the rule for time rescaling is $t^{-k}R_k(l)\mapsto t^{-k}\lambda^{-k}R_k(l+\log\lambda)$. Consequently moments through order $N$ and fields through order $N-1$ give fields through order $N$ for $N\ge1$. For $N=0$ boundedness of the product suffices. Indeed $\lambda$ is bounded below, each ray derivative costs only a bounded factor $\lambda^{-1}$, and the product already carries $t^{-1}$. All resulting coefficients agree on overlapping cones, by uniqueness of (16) obtained by comparing the first differing polynomial at infinity.

### 5.2. Projection with a moving Jacobian

Suppose $V,Z$ have expansions (16) of order $N$ with common leading term $U(a,u)$ satisfying $\|D_u U-I\|\le1/4$. Then (9) has an expansion of order $N$ for every smooth weight. We give the strong remainder argument explicitly.

Write $\Delta=Z-U$, $\beta=w \chi(p(V),\omega)$, and let $\mathcal P_Y h$ be the density in $z$ obtained by pushing $h(a,u)\,da\,du$ forward by $Y(a,u)$. For $Y_\theta=U+\theta\Delta$, $0\le\theta\le1$, the inverse chart (10) has uniform bounds of all finite orders for large $t$. Indeed the differential is close to identity by (8) and the hypothesis, with a uniform margin for the support of $w$. Implicit differentiation and the determinant formula give $\|\mathcal P_{Y_\theta}h\|_{C^d}\le C_d\|h\|_{C^d}$ for $h$ supported there, using $d+1$ bounded derivatives of $Y_\theta$. For a multi-index $\nu$ write $\Delta^\nu=\prod_i\Delta_i^{\nu_i}$. Taylor expansion of a test function between $U$ and $Z$ gives

$$
 \mathcal M[\chi]=
 \sum_{|\nu|\le N}\frac{(-1)^{|\nu|}}{\nu!}
       \partial_z^\nu \mathcal P_U(\beta\Delta^\nu)
 +\mathcal R ,
$$

$$
 \mathcal R=\sum_{|\nu|=N+1}\frac{(-1)^{N+1}(N+1)}{\nu!}
 \int_0^1(1-\theta)^N\partial_z^\nu
             \mathcal P_{Y_\theta}(\beta\Delta^\nu)\,d\theta . \tag{17}
$$

These distribution identities are identities of smooth functions by the uniform chart estimates. As $\Delta=O_\infty(t^{-1}\log t)$, every $C^d$ norm of $\mathcal R$ is $O_d(t^{-N-1}\log^{N+1} t)$. Expanding the finite sum proves the assertion, including at the edge of the support. This step handles the logarithmically growing translation without integrating a pointwise error over a growing spatial volume.

## 6. Iteration along trajectories

All label images $Z$ eventually lie in a fixed compact interior cone. By (7), the smooth bounds of Section 4 and the improved bound following (15),

$$
 \dot V=t^{-2}\mathcal A(V)\mathcal F(t,Z)=O_\infty(t^{-2}).
$$

Thus there is a smooth $U$ with $V=U+O_\infty(t^{-1})$, $Z=U+O_\infty(t^{-1}\log t)$. Estimate (8) passes to $U$. This starts order zero for $V,Z$, hence for all moments by (17) and for fields by (15). Write $Q_0=(\mathcal E,\mathcal B)$ and

$$
 A_\alpha^*(z)=\mathcal A_\alpha(z) Q_0(z).
$$

This is a velocity acceleration coefficient, distinct from the cone weight $A$. The first integration gives

$$
 V=U-t^{-1}A_\alpha^*(U)+O_\infty(t^{-2}\log t).
$$

In particular the label function

$$
 Y=\lim_{t\to\infty}\left(X-tU+A_\alpha^*(U)\log t\right)
$$

exists in all the label norms, since the time derivative of the expression is $O_\infty(t^{-2}\log t)$. Hence

$$
 Z=U+t^{-1}(Y-A_\alpha^*(U)\log t)+O_\infty(t^{-2}\log t). \tag{18}
$$

Now suppose $V,Z$ have order $N$ and the field has already been constructed to order $N-1$ if $N\ge1$. Apply (17) then (15) to get order $N$ for moments and fields. In (7) this gives

$$
 \dot V=\sum_{k=0}^N t^{-k-2}D_k(\log t)
       +O_\infty(t^{-N-3}\log^{N+1} t),\qquad
 \deg D_k\le k,\quad D_0=A_\alpha^*(U).
$$

For $a>0$ let $\mathcal I_a P=\sum_{i=0}^{\deg P} P^{(i)}/a^{i+1}$ on polynomials (zero goes to zero). Then

$$
 \int_t^\infty s^{-a-1}P(\log s)\,ds=t^{-a}(\mathcal I_a P)(\log t)
$$

by differentiation. Integrate back from $U$, then from the renormalized position limit $Y$. With $l=\log t$ the result is

$$
 \begin{aligned}
 V&=U-\sum_{k=0}^N t^{-k-1}\mathcal I_{k+1}D_k(l)
            +O_\infty(t^{-N-2}\log^{N+1}t),\\
 Z&=U+t^{-1}(Y-D_0 l)
    +\sum_{k=1}^N t^{-k-1}\mathcal I_k\mathcal I_{k+1}D_k(l)
            +O_\infty(t^{-N-2}\log^{N+1}t).
 \end{aligned} \tag{19}
$$

Only the $k=0$ velocity correction integrates to a logarithm. These estimates give order $N+1$ for both trajectories. This closes the induction for arbitrary finite orders. Using the weights $1,v$ in (9) proves (1), with the stated remainders after division by $t^3$ and $t^2$.

## 7. Explicit logarithms and a cancellation criterion

Define the limiting number densities $N_\alpha=\mathcal P_{U_\alpha}w_\alpha\ge0$, and let $R=\kappa\sum_\alpha q_\alpha N_\alpha$. Then $P_0=(R,zR)$. For polynomials in (1) denote the charge and current coefficients by $\rho_{k,l},j_{k,l}$ where the second subscript is the logarithmic power. Equations (17)–(19) give

$$
 \begin{aligned}
 \rho_{1,1}&=\kappa\sum_\alpha q_\alpha\,\nabla_z\cdot(N_\alpha A_\alpha^*),\\
 \rho_{1,0}&=-\kappa\sum_\alpha q_\alpha\,\nabla_z\cdot\mathcal P_{U_\alpha}(w_\alpha Y_\alpha),\\
 j_{1,1}&=z\rho_{1,1}+\kappa\sum_\alpha q_\alpha N_\alpha A_\alpha^*,\\
 j_{1,0}&=z\rho_{1,0}-\kappa\sum_\alpha q_\alpha
       \big(\mathcal P_{U_\alpha}(w_\alpha Y_\alpha)+N_\alpha A_\alpha^*\big).
 \end{aligned} \tag{20}
$$

For example the current follows by subtracting $z$ times the charge and using $V-Z$ in (9). At every order $k\ge1$,

$$
 \rho_{k,k}=\kappa\sum_\alpha q_\alpha
       \sum_{|\nu|=k}\frac{\partial_z^\nu(N_\alpha(A_\alpha^*)^\nu)}{\nu!}. \tag{21}
$$

Indeed the only positive-order displacement attaining logarithmic degree equal to its order is $-t^{-1}A_\alpha^*(U)\log t$. Each velocity coefficient of positive order has strictly smaller degree. For general weights the same formula for the highest logarithm of a single scaled moment uses $N_\alpha \chi(p(z),\omega)$ in place of $N_\alpha$ and omits $\kappa q_\alpha$. Substitution in the first term of (15) with the extra factor $\lambda^{-k}$ gives the highest field logarithm. The second term cannot contribute to that degree.

There is a useful rigidity in (20). In the leading term of (15), the velocity is $v=\xi$ on the support by (9). Equation (5) and $z=\lambda\xi-(1-\lambda)\omega$ give $(\xi-z)\times A_E=0$. Thus

$$
 \mathcal B=z\times\mathcal E,\qquad
 A_\alpha^*(z)=\frac{q_\alpha}{m_\alpha}(1-|z|^2)^{3/2}\mathcal E(z), \tag{22}
$$

where the second identity uses $(I-zz^T)((1-|z|^2)I+zz^T)=(1-|z|^2)I$. It follows that

$$
 \rho_{1,1}=\nabla_z\cdot(W\mathcal E),\qquad
 W=\kappa(1-|z|^2)^{3/2}\sum_\alpha(q_\alpha^2/m_\alpha)N_\alpha .
$$

The nonnegative $W$ has compact support in the unit ball. By Gauss's law $\nabla_z\cdot\mathcal E=R$ and $\nabla_z\cdot\mathcal B=0$. Also

$$
 \nabla_z\times(\mathcal E+z\times\mathcal B)=0 .
$$

Indeed $t\partial_t(t^2B(t,tz))$ at fixed $z$ tends by Faraday's law and (1) in $C^1_z$ to $2\mathcal B+(z\cdot\nabla_z)\mathcal B-\nabla_z\times\mathcal E$. This limit must be zero since $t^2B(t,tz)$ converges. Use the product rule for $\nabla_z\times(z\times\mathcal B)$ to obtain the claim.

The unit ball is simply connected. Choose a scalar $h_*$ with

$$
 \nabla h_*=\mathcal E+z\times\mathcal B=((1-|z|^2)I+zz^T)\mathcal E .
$$

If $\rho_{1,1}=0$, integration by parts against $h_*$ gives

$$
 0=\int W\big((1-|z|^2)|\mathcal E|^2+(z\cdot\mathcal E)^2\big)\,dz .
$$

Thus $\mathcal E$ vanishes on the open set $\{W>0\}$ and so does $R$ by Gauss's law. On $\{W=0\}$ each charged species has $N_\alpha=0$, hence $R=0$ there too. Conversely if $R\equiv0$, the leading field in (15) vanishes because (5) depends on species only through velocity, which is $\xi$ there. Then $D_0=0$ and (17), (15), (19) produce no logarithms at any order. We have proved

$$
 \rho_{1,1}\equiv0\quad\Longleftrightarrow\quad R\equiv0
 \quad\Longleftrightarrow\quad\text{all logarithmic coefficients in (1) vanish}.
$$

Since $\int R(z)\,dz=\int\rho(0,x)\,dx$ by (9), a nonzero total charge forces a nonzero first logarithmic coefficient. The same holds in the neutral case whenever the limiting charges fail to cancel ray by ray.

**Neutral example.** Take two species of equal mass and opposite unit charges. Choose a nonzero nonnegative smooth spatial bump supported in $|x|<L$ and multiply it by two nonnegative smooth momentum bumps of integral one supported in disjoint closed balls in $|p|<L$, one for each species. Multiply both products by the same small positive constant. Then $\rho(0)=0$ pointwise, so $F_0=0$ is admissible. The two initial velocity supports have positive separation. The improved estimate in Section 3 and (7) give $|U-u|\le C\epsilon$, so for small enough data the two limiting velocity supports are disjoint as well. Both have positive mass by (9). Therefore $R\not\equiv0$ and the $t^{-4}\log t$ charge term is present even in this example with zero initial fields.

## 8. Relation to earlier work

[Theorem 1.1 and Remark 1.4 of arXiv:2609.29013](https://arxiv.org/html/2609.29013v1) give the neutral small-data context and anticipate logarithmic expansions. The proof above uses the classical light-cone transport decomposition (see also [arXiv:1406.0165](https://arxiv.org/abs/1406.0165)) and the modified-scattering setting of [arXiv:2306.11725](https://arxiv.org/abs/2306.11725), [arXiv:2208.08360](https://arxiv.org/abs/2208.08360) and [arXiv:2503.01677](https://arxiv.org/abs/2503.01677). [arXiv:2509.04025](https://arxiv.org/abs/2509.04025) studies the obstruction to linear particle scattering. The criterion here detects the obstruction in the first logarithm of the macroscopic charge. For related forward and inverse expansions in the Poisson setting see [arXiv:2404.05812](https://arxiv.org/abs/2404.05812) and [arXiv:2404.15885](https://arxiv.org/abs/2404.15885). The all-order derivative closure in Sections 3–4 and the coupled recursion in Sections 5–6 are proved here directly for the retarded system.
