# The first backreaction coefficient of the smeared KS uplift

**PC-11321 · Partial Result**

In the two-derivative Papadopoulos–Tseytlin (PT) throat with a smeared antibrane source, let $\nu=|N_{\overline{3}}|/(g_s M^2)$ and hold the ultraviolet (UV) four-dimensional normalization fixed as specified below. The small-charge response of the energy relative to the probe energy is

$$
 1-\beta\nu+o(\nu),\qquad
 \boxed{18.661727 < \beta < 18.661729}.                         \tag{1}
$$

Here is the precise scope of this statement.

* We solve a linear boundary problem on the entire open radial half-line, prove uniqueness in the indicated class, and construct a family with that first variation. We evaluate its energy to quadratic order in charge, including the singular tip. These are results for the specified functional. They require no assumption that a nonlinear boundary value problem has a solution.
* **Branch theorem.** Every on-shell family approaching KS satisfying the explicit matching and domination hypotheses in §2 has (1). We do not prove existence of that family. The two-derivative equations use a continuous classical charge parameter. The expansion concerns the right limit at zero.
* **Compactification test.** For the 30 published leading-order rows, we calculate a necessary integrated second-derivative bound for a stable positive-energy continuation with this initial response. The bound allows arbitrary mixing and relaxation of the included scalar fields. We state the extra hypothesis on the initial response explicitly in §7.

The model and energy prescription come from [arXiv:2612.25294v1](https://arxiv.org/pdf/2612.25294), §§II–III and Appendices A–D, especially (5), (7), (A1)–(A5), (D2)–(D3). Its Figure 3 reports a numerical energy curve. Linearized antibrane solutions themselves have a substantial history, including [arXiv:1106.6165](https://arxiv.org/abs/1106.6165). The contribution here is the singular-endpoint calculation of the quadratic **energy**, a convergent formula using only the unperturbed throat and quadratures, an interval enclosure, and the resulting continuation test. No fit to that curve or use of its numerical critical charge enters the proof.

## 1. Functional, conventions and KS

We take the PT reduction, charge dictionary and boundary-subtracted energy as physical inputs. We give the full mathematical problem used here. Divide out the common positive factor $P^4$ of (D2). Write $t=\tau>0$, $q=4\pi\nu$ and use the variables

$$
 Z=A_{\rm PT}+p,\quad X=x+3p,\quad R=e^{4Z},\quad H=e^{2x-4Z},
 \quad D=e^{-2X},\qquad u=(Z,X,y,\Phi,f,k,F).
$$

The original two potentials are $f+q/2,k+q/2$. Thus the original five-form coefficient is $K-q$, where $K=f(F-2)-kF$. The shift keeps $f(0)=0$ and the tip coefficient equal to $-q$ for $F(0)=0$. Define

$$
 b=\left(D/2,\ 3D/2-\cosh y,\ -\sinh y,\ 0,\
 e^{\Phi+2y}(F-2),\ -e^{\Phi-2y}F,\ e^{-\Phi}(f-k)/2\right).
$$

Use the symmetric form $G$ on $u$ given by

$$
 G[du,du]=R(-10\,dZ^2+4\,dZ\,dX+dy^2/2+d\Phi^2/4)
 +\frac{e^{-\Phi-2y}df^2+e^{-\Phi+2y}dk^2+2e^\Phi dF^2}{4H}.
$$

With prime denoting $d/dt$, set $B_u=u'-b$, $B_H=H'+(K-q)/R$. Then
$$
 E=\int_0^\infty \left\{\tfrac12 G[B_u,B_u]+\frac{R}{8H^2} B_H^2\right\}dt.       \tag{2}
$$
Indeed the $x,p,A_{\rm PT}$ kinetic terms become $R[(d\log H)^2/4-10\,dZ^2+4\,dZ\,dX]$. The superpotential becomes $-R(D+\cosh y)+(K-q)/(2H)$. Taking half its gradient in the full kinetic metric gives $(b,-(K-q)/R)$. This verifies the completed squares, including the indefinite gravitational part. We make no minimization argument for (2).

Unsubscripted fields below denote the $q=0$ KS background unless used as variables of a function. Put
$$
 s=\sinh t,\quad c=\cosh t,\quad C=c/s,\quad B=sc-t,\quad W=tC-1,\quad U=t/s.
$$
Here $W$ is an elementary function, distinct from the superpotential. The background is
$$
\begin{split}
 R&=(3B/2)^{2/3},\quad D=2s^2/(3B),\quad e^y=s/(c+1),\quad \Phi=0,\\
 f&=-W(c-1)/s,\quad k=-W(c+1)/s,\quad F=1-U,\\
 K&=2WW',\qquad H(t)=\int_t^\infty K/R,\quad h=H(0),\quad A=h-H .
\end{split}                                                        \tag{3}
$$
All one-dimensional integrals use the radial variable. The constant multiplying $R$ fixes a common coordinate scale such that $R/t^2\to1$ at zero. Rescaling $R$ by a constant and $H$ inversely multiplies both energies by that constant. Direct substitution using $B'=2s^2$, $W'=B/s^2$, $W''=2W/s^2$, $U'=-W/s$ gives both residuals zero. In particular $H>0$, $K=O(t^3)$ at zero, and $H$ is of order $t e^{-4t/3}$ at infinity. Equation (D3) in our units is $E_{\rm pr}=q/(2h)$.

## 2. Class of matched families

For clarity the following are **assumptions**, not consequences inferred from a numerical plot. A family $u_q,H_q$ with $H_q>0$ converges to (3) and has a first variation $(\xi,\eta)$ in $C^1$ on every compact interior interval. For an on-shell family assume interior stationarity of (2) against compactly supported variations and the PT zero-energy constraint. It suffices throughout to have their linearizations. We require the following bounds for small positive $q$, with constants independent of $q$.

1. Near zero, $R_q\asymp t^2$, $H_q\asymp 1+q/t$, $e^{y_q}\asymp t$, $\Phi_q=O(1)$, $|H_q-H|\lesssim q/t$ and
   $$
   |K_q/R_q-K/R|\lesssim q(1+q/t),\qquad
   |H_q'+(K_q+q)/R_q|\lesssim q/t.                              \tag{4}
   $$
   $K_q=K(u_q)$ excludes the explicit charge. The first four components of $B_u$ are $O(q)$ and the last three are respectively $O(qt),O(q/t),O(q)$. Require the first four components of $\xi$ bounded, $\xi_f=O(t^2),\xi_k=O(1),\xi_F=O(t)$.
2. At infinity $R_q\asymp R$, $H_q\asymp H$, $y_q,\Phi_q$ bounded. Up to fixed polynomial factors in $t$, $B_H=O(qH^2/R)$, all components of $B_u$ are $O(q e^{-t})$. Allow
   $$
   \xi_Z\to-\sigma/3,\quad \xi_f,\xi_k\to\sigma-1/2,\quad
   \xi_X,\xi_y,\xi_\Phi,\xi_F,\eta\to0
   $$
   with exponentially small errors for some constant $\sigma$. This is the linear UV matching used here. In KT asymptotics $Z\sim t/3+\text{const}+A_s$ and the **unshifted** potentials behave as $-t+\tau_1$. Fixed $A_s+\tau_1/3$ gives these boundary values for $\sigma=\partial_q\tau_1$. A different UV ensemble can change (1).

Here $\asymp$ means two-sided bounds by positive constants times the indicated function. The particular uniform estimates are sufficient conditions. They address the nonuniform limit $H_q(0)=+\infty$ even though $h$ is finite. Section 4 shows their compatibility with the full linearized system.


## 3. Solving the linear momentum problem

Set $a=1/(2h^2)$, $\ell=K/R$, and write $d\ell\,\xi$ for the field derivative. Introduce the first-order momenta
$$
 av=G(\xi'-b_u\xi),\qquad P_H=\frac{R}{4H^2}(\eta'+d\ell\,\xi-1/R).
$$
Here $b_u$ denotes the Jacobian and $G$ acts as a matrix. The background residuals vanish. Thus differentiating the weak Euler equations on compact subintervals gives $P_H'=0$, since neither $b$ nor $\ell$ depends on $H$. By (4), $P_H=-a$ upon taking $t\downarrow0$. The other equations and the linearized zero-energy constraint are
$$
 v'+b_u^T v=-d\ell,\qquad v\cdot b+\ell=0.                    \tag{5}
$$
In the second equation we used the contraction of the first momentum with the background velocity $(b,-\ell)$, obtained by linearizing kinetic minus potential energy. These steps only require the first variation on interior intervals.

Define
$$
 L=\int_t^\infty\frac{W}{s^2R},\qquad J=\int_t^\infty\frac1R,\qquad
 T=\int_0^t B/R,\qquad J=\tfrac34(2L+W'/R).
$$
The last equality follows by integrating $(W'/R)'=2W/(s^2R)-4/(3R)$. The solution is
$$
\begin{aligned}
 z=v_Z&=4A,& x_* =v_X&=-(z+8BL)/3,\\
 S_f&=4h/3-2J,& w&=(2T-4BJ)/(3s),\\
 d&=U S_f+w,& v_f&=(S_f+d)/2,\qquad v_k=(S_f-d)/2,\\
 v_F&=F'S_f+4sL+Cw,& v_\Phi&=-A-fv_f-kv_k,\\
 v_y&=-s\{\ell+zD/2+x_*(3D/2-C)+f'v_f+k'v_k+F'v_F\}.       \tag{6}
\end{aligned}
$$

To verify uniqueness, the endpoint bounds give $z,x_*,v_y,v_\Phi=O(t^2)$ at zero, $v_f=O(1/t),v_k=O(t),v_F=O(1)$. At infinity the momenta grow at most as a polynomial times $e^{t/3}$, using $G_{\rm flux}=O(1/H)$ and §2.

The $Z,X$ equations are $z'=4\ell$, $x_*'=D(z+3x_*)$. Integrate the latter using $B'/B=3D$ and $K/(RB)=2W/(s^2R)$, excluding the homogeneous $B$ at infinity. This gives the first line of (6). The flux equations read
$$
 v_f'=-v_F/2+(1+U)/R,\quad v_k'=v_F/2+(1-U)/R,\quad
 v_F'=-e^{2y}v_f+e^{-2y}v_k-2F'/R.
$$
Hence the sum is a constant minus $2J$. The difference satisfies
$$
 d'=-v_F+2U/R,\qquad
 (\partial_t^2-1-2/s^2)(d-U S_f)=-4U'/R .
$$
Writing $d-U S_f=I/s$ gives $(I'/s^2)'=4W/(s^2R)$. The two homogeneous terms for $d-U S_f$ are proportional to $1/s$ and $B/s$. The first violates $d-U S_f=(1-U)S_f-2v_k=O(t)$. The second grows as $e^t$ at infinity, violating the momentum bound. This selects $I'=-4s^2L$ and $I(0)=0$, with primitive $(2T-4BJ)/3$. It gives $v_F$ as stated. Since $L=O(t e^{-10t/3})$, $J=O(e^{-4t/3})$, $T=O(e^{2t/3})$ at infinity, the difference and $v_F$ now decay. Equation (5) at infinity gives $4h/3-S_f(\infty)=0$ using $b_Z\to1/3$, $b_X\to0$, $f',k'\to-1$. The dilaton equation integrates to (6) by differentiating $fv_f+kv_k$. Its integration constant is fixed at zero. The last line enforces the constraint. Differentiating that constraint along the background shows the missing adjoint equation holds, since its residual times $b_y=1/s$ is zero.

For later use, (6) gives the stated infrared (IR) orders directly, using $L=O(1/t)$, $T=O(t^2)$, $w=O(t)$, $1-U=O(t^2)$ and $f'=O(t^2),k'=O(1),F'=O(t)$. In the UV, $z,x_*,v_f,v_k$ are bounded, $v_\Phi=O(1+t)$ and $d,v_F=O(\mathrm{poly}(t)e^{-t/3})$. In the braces for $v_y$ the constant terms cancel. Indeed
$$
 f'v_f+k'v_k=-(W'C-W/s^2)S_f+F''d,\qquad F''=W'/s-CF'.
$$
Combining the $z$ and $x_*$ terms gives $zC/3-8BL(3D/2-C)/3$. Thus $v_y=O(\mathrm{poly}(t)e^{-t/3})$.

## 4. Realization of the response

Here we construct the first variation itself, so the computation is not based on freely chosen momenta. Denote $\xi_y,\xi_X,\xi_Z,\xi_\Phi$ by $Y,X_1,Z_1,P_1$. The equations $\xi'=b_u\xi+aG^{-1}v$ for them are triangular.
$$
\begin{split}
 (sY)'&=2asv_y/R,\\
 (BX_1)'&=B\{Y/s+a(z+5x_*)/(2R)\},\\
 Z_1'&=-DX_1+a x_* /(2R),\qquad P_1'=4a v_\Phi/R .
\end{split}
$$
Integrate the first two from zero with zero left boundary, and fix $P_1(\infty)=0$. Leave the constant in $Z_1$ for UV matching. At zero $Y,X_1=O(t)$, $Z_1,P_1$ are bounded with bounded derivatives. At infinity, suppressing polynomial factors, $Y=O(e^{-t})$ and $X_1,P_1,Z_1-Z_1(\infty)=O(e^{-4t/3})$, directly by the estimates after (6).

Write $l=\xi_f,m=\xi_k,r=\xi_F$ and $e=e^{2y}$. Define
$$
 l_0=f'(P_1+2Y)+4aHe v_f,\quad m_0=k'(P_1-2Y)+4aH v_k/e,\quad
 j=-F'P_1+2aH v_F.
$$
Then $l'=er+l_0$, $m'=-r/e+m_0$, $r'=(l-m)/2+j$. Consequently
$$
 r''-(1+2/s^2)r=g,\qquad g=(l_0-m_0)/2+j'.
$$
At zero $l_0=O(t),m_0=O(1/t),j=O(1),j'=O(1)$, the last bound following from the $v_F$ equation and $v_k=O(t)$. At infinity $g,l_0,m_0,j$ decay at least like $e^{-t}$ times polynomials, by (5)–(6). With $u_0=B/s$, $u_\infty=1/s$, their Wronskian $u_0u_\infty'-u_0'u_\infty=-2$ yields
$$
 r(t)=-\tfrac12\left[u_\infty(t)\int_0^t u_0 g+
                      u_0(t)\int_t^\infty u_\infty g\right].
$$
Differentiation verifies the equation. The orders $u_0=O(t^2),u_\infty=O(1/t)$ at zero give $r=O(t),r'=O(1)$. Both $r,r'$ decay at least like $e^{-t}$ times polynomials at infinity. Neither homogeneous mode satisfies both conditions. Recover $l$ by integration from zero and $m=l-2(r'-j)$. They obey the required IR bounds and tend to the same constant $b_0$. Set $\sigma=b_0+1/2$ and $Z_1(\infty)=-\sigma/3$. Finally integrate
$$
 \eta'=(1-4aH^2)/R-d\ell\,\xi,\qquad \eta(\infty)=0.          \tag{7}
$$
Here $d\ell\,\xi=O(1)$ at zero, so $\eta'= -1/R+O(1)$ there. This fixes every integration constant.

An explicit family, stationary through first order on interior intervals, is
$$
 u_q=u+q\xi,\qquad
 H_q(t)=\int_t^\infty \frac{K(u+q\xi)-q+4a qH^2}{R(u+q\xi)} .
$$
This has variation (7). For small $t$, $K(u+q\xi)-K=O(qt^2+q^2t)$ by the IR estimates. The numerator is $K+q[1+O(t^2+qt)]$, so integrating gives $H_q\asymp1+q/t$ and $|H_q-H|=O(q/t)$ near zero. For $t$ bounded away from zero, $K>0$ and grows linearly at infinity, the numerator differs from $K$ by $O(q)$ and $R_q/R=1+O(q)$ uniformly. This proves positivity and comparability there. Both bounds (4) follow directly, the second from $2-4aH^2=O(t^2)$ at zero. For the other residuals, the IR changes in the exponentials of $X,y$ are relative $O(qt)$, and in those of $\Phi$ relative $O(q)$. In $b_k$ the change in $F$ is $O(qt)$ multiplied by $O(t^{-2})$. These give the listed IR bounds using the derivative estimates just proved. At infinity the decaying variations, and cancellation of the common limit in $l-m$, give the listed UV bounds. Thus this family realizes the response without presupposing a nonlinear branch. It need not solve the equations at order $q^2$.


## 5. Extracting the energy through the singular tip

One cannot square just the first variation under the integral in (2). Its $H$ term would have a nonintegrable $t^{-2}$ singularity. Cut at a fixed small $\rho>0$. On $(0,\rho)$ the warp term has the exact decomposition
$$
 \frac{R_q}{8H_q^2}B_H^2
 =\frac{R_q}{8H_q^2}\left(H_q'+\frac{K_q+q}{R_q}\right)^2
   +\frac q2(1/H_q)'-\frac q2\frac{K_q}{R_qH_q^2}.           \tag{8}
$$
The first term and the absolute values of all other kinetic contributions on this interval are $O(q^2)$ pointwise by §2, including the factors $e^{\pm 2y_q}/H_q$. In the last term replacing $K_q/(R_qH_q^2)$ by $\ell/H^2$ costs $O(q)$ inside the ratio. Indeed $(1+q/t)/H_q^2$ is bounded and $\ell=O(t)$ multiplies a change in inverse square of at most $O(q/t)$. Since $1/H_q(0)=0$ for $q>0$ and $(1/H)'=\ell/H^2$ at $q=0$, the core contributes
$$
 \frac{q}{2h}-q^2\frac{\eta(\rho)}{2H(\rho)^2}
       + O(q^2\rho)+o_\rho(q^2)
$$
where the big-O constant is uniform in sufficiently small $\rho$ and the little-o is for fixed $\rho$.

On $[\rho,\infty)$ the UV bounds supply integrable majorants after division by $q^2$ (at worst polynomial times $e^{-2t/3}$). By dominated convergence the coefficient there is
$$
 \int_\rho^\infty \left(2a^2 H^2/R + a^2 V/2\right),\qquad
 V=v^TG^{-1}v .
$$
Since $\eta(\rho)=O(1/\rho)$, replacing $1/(2H(\rho)^2)$ by $a$ in the core coefficient costs $O(\rho)$. Substitute (7) integrated from infinity. Combining the integrals and taking $\rho\downarrow0$ now gives a genuine limit
$$
 E_2=\lim_{q\downarrow0}\frac{E-q/(2h)}{q^2}
 =\int_0^\infty\left\{\frac{a(1-H^2/h^2)}R+\tfrac12 a^2 V-a\,d\ell\,\xi\right\}.
$$
In particular the original $1/\rho$ contributions canceled. All terms here are integrable by the endpoint orders of §§3–4, or for general matched solutions by uniqueness of their linearization.

From (5), $(v\cdot\xi)'=-d\ell\,\xi+a V$. Its boundary value vanishes at zero, in particular $v_f\xi_f=O(t)$ and $v_F\xi_F=O(t)$. At infinity it is
$$
 4h(-\sigma/3)+(4h/3)(\sigma-1/2)=-2h/3 .
$$
The common shift of the two potentials matters even though the unknown $\sigma$ cancels. Hence
$$
 E_2=-2ah/3+\int_0^\infty\left\{\frac{a(1-H^2/h^2)}R-\tfrac12 a^2 V\right\}.
$$
Multiplying by $-8\pi h$ gives the following coefficient in (1).
$$
 \boxed{\displaystyle
 \beta=\pi\left[\frac83+\frac1{h^3}\int_0^\infty
  \left(V-\frac{4A(h+H)}R\right)dt\right]},                  \tag{9}
$$
$$
 V=\frac{x_*z+5x_*^2/2+2v_y^2+4v_\Phi^2}{R}
 +H(4e v_f^2+4v_k^2/e+2v_F^2).
$$
Here $e=e^{2y}$ as in §4. The $8/3$ comes entirely from UV matching. Dropping it would change even the leading fractional loss substantially.

## 6. Numerical proof of (1)

The companion verifier computes (9) directly. It needs no solutions obtained by shooting. This section gives the analytic estimates behind the certificate.

### Endpoint bounds

Use $\delta=2^{-38}$, $b=32$. First, $R\ge t^2$ since $B'=2s^2\ge 2t^2$. For $0<t\le\delta$, elementary power series give
$$
 t\le s\le 2t,\quad c\le2,\quad s-t\le t^3,\quad
 B\le t^3,\quad 0<W\le t^2,\quad 0<W'\le t.
$$
For example $s/t\le1+t^2$ here by the factorial series, hence $B\le2(1+\delta^2)^2 t^3/3$. Integrating yields $A\le4t^2$ and $T\le2t^2$ (in fact $T\le t^2/2$). Also $J\le1/t$, $L\le 2J/3$.

For $t\ge b$, write $E_t=\exp(-4t/3)$. From the exponential definitions,
$$
 e^t/3\le s\le e^t,\quad 1<C\le2,\quad
 e^{2t}/18\le B\le e^{2t},\quad
 1/2\le W'\le 2,\quad W\le 2t,\quad 1/R\le6E_t .
$$
In this and subsequent exponential bounds $e^t$ denotes $\exp(t)$. Integration gives
$$
 H\le48tE_t,\quad J\le5E_t,\qquad
 L\le54t\exp(-10t/3),\qquad T\le2\exp(2t/3).
$$
For $T$ use $B/R=(4B/9)^{1/3}$ and $B\le e^{2t}$ on the whole interval. The other three bounds follow by integrating $48tE_t$, $6E_t$, $108t\exp(-10t/3)$ respectively. Thus $H(b)<10^{-15}$, $L(b)<10^{-42}$. The verifier checks the exponential slack by the first 36 terms of $\exp(32/3)>42000$.

These primitive bounds together with the finite integration below give $0.86985536<h<0.86985537$. Now use $h<1$ to bound the total omitted density in (9).

* At the IR end $|z|\le16t^2$, $|x_*|\le8t^2$, $|S_f|\le3/t$, $|w|\le2t$. Using $v_k=((1-U)S_f-w)/2$ gives $|v_k|\le3t$, $|v_f|\le4/t$, $|v_F|\le14$ and $|v_\Phi|\le17t^2$. The last line of (6), with $D\le4/t$, $|f'|\le2t^2$, $|k'|\le9$ and $|F'|\le t$, gives $|v_y|\le500t^2$. Substitution, with $t^2/9\le e\le t^2$, bounds the absolute density by $4096$.
* At the UV end $|z|\le4$, $|x_*|\le2$, $|S_f|\le2$, $|w|\le24\exp(-t/3)$, $|d|\le30\exp(-t/3)$, $|v_f|,|v_k|\le2$, $|v_F|\le60\exp(-t/3)$, $|v_\Phi|\le 13t$. For the cancellation in $v_y$, set $P=W'C-W/s^2$ and use
  $$
   1\mathbin{-}W'=t/s^2-1/[s(c+s)],\quad
   z C/3-P S_f=\tfrac43[h(C-P)-HC]+2JP .
  $$
  Thus $|C-P|\le42t\exp(-2t)$ and $|P|\le5$. In the braces of (6), bound $\ell$ by $48tE_t$, $|z C/3-P S_f|$ by $200tE_t$, the remaining $8BL|3D/2-C|/3$ by $576tE_t$, $|F''d|$ by $540tE_t$ and $|F'v_F|$ by $360tE_t$. This gives $|v_y|\le2500t\exp(-t/3)\le t$. Using $1/2<e\le1$ in this range bounds the absolute density by $10000 t^2 E_t$. Since $\int_b^\infty t^2 E_t\,dt<b^2 E_b$ for $b=32$, the missing UV integral is less than $10^{-10}$.

### Finite interval arithmetic

All arithmetic in the certificate is rational or uses intervals with endpoints on $2^{-288}\mathbb Z$, rounded out at each operation. Cube roots use checked integer floors and a one-unit upper padding. The verifier bounds $\pi$ by the alternating arctangent series in Machin's identity, which follows by applying the tangent addition law to $4\arctan(1/5)-\arctan(1/239)$ in the first quadrant. Hyperbolic functions use degree 80 for $\exp(t/64)$, with error at most $2/(81!\,2^{81})$, followed by six squarings. Monotonicity encloses $s,c,B,W,s-t$ on each panel.

The integration uses 880 adjacent panels covering $[\delta,32]$. For a function $g$ a jet stores the coefficients $g^{(k)}/k!$ for $0\le k\le12$. Multiplication is convolution, reciprocal follows from multiplying to one, and the $2/3$ power follows by equating coefficients in $3b r'=2b'r$ for $r=b^{2/3}$. With midpoint $m$ and radius $r$, integrate the Taylor polynomial through degree 11 plus the degree-12 coefficient enclosed over the entire panel times $(t-m)^{12}$. Taylor's theorem justifies this because the last power is nonnegative. The same coefficients give a left-half integral. In particular the left half includes odd terms with their signs.

First integrate $K/R,B/R,W/(s^2R)$, accumulating $A,T$ forward and $H,L$ backward. Positivity of the three integrands bounds primitive values throughout a panel by the hull of their endpoint intervals. The midpoint values come from the left-half integrals. The higher jet coefficients follow by integrating the derivative jets. This permits a second pass for the full density in (9). For stability the program evaluates $1-U$ via $(s-t)/s$ and for large $t$ uses the $C-P$ identity above. The three truncated integrals, rounded out further here, are
$$
 [1.88114428,1.88114438],\quad [2.59572045,2.59572047],\quad
 [-2.32229999,-2.32229997]
$$
in order of the two pieces of $V$ and the warp term. The code uses the unrounded enclosures with the total tail allowance $4096\delta+10^{-10}$. The resulting interval is contained in (1).

Independent evaluations of the adjoint equations and constraint through degree two at $t=1,3$ are regression tests. The identities on the whole half-line follow from §3. The certificate also requires failure under seven individual momentum sign changes, loss of the UV term, reversal of the warp integral, halving the response and exchanging two data columns.


## 7. Consequence for the explicit candidates

### Data and normalization

We use the five main and 25 additional leading EFT rows of [arXiv:2406.13751v2, §5 and Appendix B](https://arxiv.org/pdf/2406.13751) as numerical inputs. The two source files are [data.p](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/blob/83c2eb2e24fddad696424cf851fb130c67321ffa/data/dS_examples/data.p) and [data_extra_dS.p](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/blob/83c2eb2e24fddad696424cf851fb130c67321ffa/data/dS_examples/data_extra_dS.p). The verifier embeds the decimal round-trip values, in file order, of **gs**, **gsM**, **V dS**, **corrected CY volume dS**, **c uplift**. They define the input rationals for the numerical statements below. Their precision as physical measurements or as solutions of the leading equations is outside this certificate.

For reproducibility, the compressed file SHA-256 digests, in order, are

~~~text
2c1e8871bbcc6c2636599060b4ab11c1082b58a88d75db74633f1ea2c6632b84
2238ab1461534f1fa316ce6ac78f34c67ba61b10c29cda110eee0ba80cd47252
~~~

The scalars can be extracted without running any serialized code. Use gzip decompression and the byte-array arguments of pickletools.genops at the following zero-based opcode positions. In the first file read five little-endian binary64 numbers starting at the beginning of each argument at positions 3846417, 3846669, 21913, 37021 and 8397667 respectively. In the second file use the argument at position 2789 as 16 consecutive groups of 25 little-endian binary64 numbers. Select groups 7, 8, 1, 4 and 13, counting from zero.

Denote columns one, three, four and five by $g_i,V_i,\mathcal V_{E,i},c_i$. The flux $M_i$ is the integer checked against column two divided by column one (absolute tolerance $10^{-10}$). Use the normalization in [verify_uplifted_minimum](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/blob/83c2eb2e24fddad696424cf851fb130c67321ffa/code/validation.py) and its [gradient_potential_km](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/blob/83c2eb2e24fddad696424cf851fb130c67321ffa/code/kahler_stabilisation.py) return-potential path. There the direct brane term is added after rescaling the F-term potential. Its volume is the corrected **string-frame** volume $g_i^{3/2}\mathcal V_{E,i}$. The separate complex-structure F-term contribution is excluded from the brane term. Thus define
$$
 D_i=\frac{c_i}{g_i^2\mathcal V_{E,i}^{4/3}},\quad
 m_i=\frac{V_i}{D_i},\qquad s_i=\frac{\beta}{g_i M_i^2},\qquad G_i=s_i-m_i .
$$
$D_i$ here denotes an uplift energy and is unrelated to the radial $D$ of §1. Some values rounded out are

| Row | $M_i$ | $m_i$ | $s_i$ | $G_i$ |
|---|---:|---:|---:|---:|
| Main 1 | 16 | 0.984833–0.984834 | 1.109638–1.109639 | 0.124805–0.124806 |
| Main 2 | 16 | 0.441298–0.441299 | 1.276964–1.276965 | 0.835666–0.835667 |
| Main 3 | 18 | 0.380373–0.380374 | 1.302357–1.302358 | 0.921984–0.921985 |
| Main 4 | 20 | 0.501469–0.501470 | 1.155492–1.155493 | 0.654022–0.654023 |
| Main 5 | 16 | 0.962469–0.962470 | 1.564506–1.564507 | 0.602036–0.602037 |
| Extra 01 | 20 | 0.207872–0.207873 | 1.149353–1.149354 | 0.941480–0.941481 |

All 30 satisfy $G_i>0.1247$, all except Main 1 satisfy $G_i>0.60$, and all 25 extras satisfy $G_i>0.64$. Main 1 has the smallest gap, Extra 01 the largest.

### A necessary condition with scalar relaxation

Consider a $C^2$ potential $\mathcal U(\lambda,\varphi)$ in fixed real field coordinates, along a $C^1$ stationary branch $\varphi(\lambda)$ on $[0,1]$ with positive definite Hessian $H_s=\mathcal U_{\varphi\varphi}$ throughout. Use physical coordinates after removing gauge directions and assume positive kinetic metric. Take the energy at 0 to be $V_i$ and write its initial derivative as $D_i(-s_i+r_i)$. The particular matching ansatz $r_i=0$ is what results from multiplying the leading brane term by $E(\lambda q_i)/E_{\rm pr}(\lambda q_i)$ at fixed fields, with $q_i=4\pi/(g_iM_i^2)$, extending the ratio to 1 at zero and no other direct first-order change. This is a formal interpolation of the **relative** response, keeping the leading probe term. It supplies no family of fractional quantized charges in a compact space. The parameter $r_i$ allows other first derivatives, including a change from smearing to localization.

For $u(\lambda)=\mathcal U(\lambda,\varphi(\lambda))$, stationarity implies $u'=\mathcal U_\lambda$ and differentiation gives $\varphi'=-H_s^{-1}\mathcal U_{\varphi\lambda}$. Taylor's integral formula now gives exactly
$$
 \frac{u(1)}{D_i}=-G_i+r_i+
 \frac1{D_i}\int_0^1(1-\lambda)
 \left[\mathcal U_{\lambda\lambda}-
 \mathcal U_{\lambda\varphi}H_s^{-1}\mathcal U_{\varphi\lambda}\right]d\lambda .     \tag{10}
$$
Consequently a positive endpoint requires
$$
 r_i+\frac1{D_i}\int_0^1(1-\lambda)\mathcal U_{\lambda\lambda}\,d\lambda>G_i .
$$
For example, with $r_i=0$ and a direct curvature ceiling $\mathcal U_{\lambda\lambda}\le L_iD_i$, one must have $L_i>2G_i$. The exact mixing cost in (10) can only strengthen that test. The bound is sharp given only the initial data and positivity of the Hessian. A constant quadratic well in the fields plus $V_i-D_i s_i\lambda+D_iL_i\lambda^2/2$ attains the upper bound. These statements refer to a fixed interpolation and field chart. They do not rule out a disconnected minimum or a path through a degenerate point.

## 8. What remains open

The fact that $s_i>1$ for every row is a warning against substituting unit charge in the linear approximation. No remainder estimate here reaches those charges. The numerical fold in [arXiv:2612.25294v1, eq. (8) and §VI](https://arxiv.org/pdf/2612.25294) concerns smeared sources and also lies outside this local derivation. The analysis does not carry that threshold over to a single localized brane. The much larger leading-order collection in [arXiv:2612.06295](https://arxiv.org/abs/2612.06295) is outside the 30-row computation.

In particular the interior and UV conditions do not determine compact throat gluing, the localized source and polarization boundary conditions, the genuine $\mathcal N=1$ loop corrections to the Kähler potential and coordinates, or the higher-derivative single-brane action. These effects can alter the initial derivative, the direct curvature, the existence of the stationary path and the full scalar spectrum. A solution of the card must address all of them and establish brane metastability. Neither survival nor nonexistence of a compact de Sitter minimum follows from (1) or (10).

The mathematical tools used above are elementary differential calculus, linear ordinary differential equations (the inverse used here was displayed explicitly), the dominated convergence theorem, Taylor's theorem with remainder, and finite-dimensional linear algebra. No external nonlinear existence, spectral stability or flux quantization theorem has been assumed.

