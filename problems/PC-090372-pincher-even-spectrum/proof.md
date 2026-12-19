# The even point spectrum of the ground-state pincher

## Result

**Theorem (computer-assisted).** For every matching zero specified in PC-90372, on the complex even space and domain below, the only eigenvalue of $L_0$ in $\mathrm{Re}\lambda\ge0$ is $4\mu$. It is isolated and algebraically simple, with eigenspace $\mathbb C DU$.

Here is the main estimate. Write $b=\lambda/\mu$. Every eigenvalue on the even space, with no restriction on the sign of its real part, satisfies

```math
 \quad\mathrm{Re} b+\frac{11}{20}|\mathrm{Im} b|<\frac{22}{5}.\quad \tag{1}
```

A decaying multiplier puts both the transport term and the fourth derivative into this estimate. A continuous, piecewise differentiable $2\times2$ Hermitian matrix supplies a total derivative that makes the integrand positive. In particular, (1) controls arbitrarily large imaginary parts in the right half-plane.

For context, [Wheeler, v2, Remark 4.16](https://arxiv.org/pdf/2608.21882v2#page=35) asks this question. [Bernoff, Bertozzi and Witelski, Fig. 13](https://www.math.ucla.edu/~bertozzi/papers/surfdiff98.pdf#page=35) give numerical evidence in a different time normalization. The [proposal by Zhang and Cui at the pinned revision](https://github.com/DelicateNorman/pincher-even-spectrum/blob/7801c2ec7f8dd1af47ae101fb2d4ad655034da01/proof.md) gives a partial proof for review in a rectangle of width 8 and half-height 8. Estimate (1) puts the remaining candidates in a triangle inside that rectangle. We give a fresh verification on the triangle, using the proposal's forced shooting idea, growth test and polynomial propagation strategy. We use scaled flux variables on the end, a different quadratic form and an integer interval implementation. No conclusion from the proposal or its computation is assumed.

The problem takes the matched profiles as given. We use that selection, including the tail ball, without re-proving the existence of a match or requiring uniqueness. We make no claim about other profiles, nonaxisymmetric modes or nonlinear evolution.

## 1. Profiles, domain and profile bounds

Write $u=U(x),\ p=U',\ r=U'',\ s=U''',\ W=1+p^2,\ S=\sqrt W$. Put

```math
 K=\frac1{uS}-\frac r{S^3},\qquad J=\frac uS K',\qquad
 F=\frac{J'}{2u},\qquad Dv=v-xv',\qquad \phi=DU.
```

The positive, smooth even solution satisfies $F+\mu\phi=0$. The profile equations for $y=(u,p,K,J)$ are

```math
 y'=f(x,y,\mu)=(p,W/u-WSK,SJ/u,-2\mu u\phi),\qquad
 y(0)=(1,0,1-\gamma,0). \tag{2}
```

We quantify over all center solutions from [Wheeler, Lemmas 3.6–3.7](https://arxiv.org/pdf/2608.21882v2#page=19) in the cube (3.57), (D.12) that agree to order three at 20 with the specified tail of slope $\alpha$ and stable datum $|C_L|\le10^{-11}$. In particular the differentiated expansion $u=\alpha x+O(x^{-3})$ holds at the positive end. For numerical input we need only the following enclosing boxes and the tail condition. With

```math
 (\gamma_*,\mu_*,\alpha_*)=(0.63169185949612983,\ 0.030292801498271463,\ 1.037079401503446),
```

the absolute offsets are bounded respectively by

```math
 (9.25\cdot10^{-15},\ 1.362\cdot10^{-15},\ 1.558\cdot10^{-12}). \tag{3}
```

These enclose $3\cdot10^{-11}$ times the absolute row sums of [Wheeler (D.12)](https://arxiv.org/pdf/2608.21882v2#page=121), as checked with rounded-up entries in `profile_input`. The three offsets may vary independently in estimates. Only actual matches are used globally.

Work on the even subspace $X$ of $H_2^2$ with

```math
 \|v\|_{H_2^k}^2=\sum_{j=0}^k\int_{\mathbb R}(1+x^2)^{-2}|v^{(j)}|^2\,dx,
 \qquad
 L_0=F'[U]+\mu D,\qquad
 \mathcal D=\{v\in H_2^6\ \text{even},\ xv'\in H_2^2\}.
```

The leading coefficient is $-1/(2W^2)$, so local ODE regularity gives smoothness for eigenfunctions and first generalized eigenvectors. At zero, $v'=v'''=0$. The value $v(0)$ is free. For $U_c(x)=cU(x/c)$, $`F[U_c](x)=c^{-3}F[U](x/c)`$ and $DU_c(x)=c\phi(x/c)$. Differentiating at 1 gives $L_0\phi=4\mu\phi$. The expansion gives $\phi^{(j)}=O(x^{-3-j})$ at the positive end, so $\phi\in\mathcal D$, and $\phi(0)=1$.

### Bounds on the infinite end

For $x\ge20$ the following componentwise strict bounds suffice.

```math
 (|u/x-\alpha|, |p-\alpha|, |r|, |s|, |\phi|)
 < (2\cdot10^{-5},5\cdot10^{-5},2\cdot10^{-5},10^{-5},0.002). \tag{4}
```

For clarity we detail their derivation from the profile selection. Put $X_1=x^{4/3}$, $`P_4=x(\alpha+\sum_{n=1}^4 c_n x^{-4n})`$, $V=u-P_4$. The ball of [Wheeler (3.44)–(3.54)](https://arxiv.org/pdf/2608.21882v2#page=20) has remainder norm at most $10^{14} X_1^{-57/4}$. The free stable term is bounded by $10^{-11}(20/x)^{19}$ since its factor is
$`e^{-\kappa(X_1-X_0)}(X_1/X_0)^{-5/4}`$, $X_0=20^{4/3}$, $\kappa=\tfrac34[2\mu(1+\alpha^2)^2]^{1/3}$, and $`\kappa X_0>13`$. Each real coordinate is bounded by the conjugate-pair norm. Each entry in (3.44) is bounded by 4 using $`0.47<\kappa<0.49,\ X_1^{-1}<0.019`$. Thus $V$ and its first three **$X_1$-derivatives** are bounded by

```math
 d_0(20/x)^{19},\qquad d_0=16(10^{14}/20^{19}+10^{-11}).
```

For $V/x,V',V'',V''',DV$ multiply this bound by $1/x,\ell,\ell^2+\ell/(3x),\ell^3+\ell^2/x+2\ell/(9x^2),1+x\ell$, respectively, where $\ell=4x^{1/3}/3$. All resulting terms decrease.

For the polynomial part, set $t_0=x^{-4}$, $`E=-4t_0\partial_{t_0}`$, $`u=x f_0(t_0)`$ formally. Then

```math
 p=(1+E)f_0,\quad l=xK=1/(f_0 S)-Ep/S^3,\quad
 j=xJ=f_0(E-1)l/S,\qquad
 c_n=-[t_0^{n-1}]\frac{(E-1)j}{8n\mu f_0}.
```

The last equality follows from (2) by equating powers. Starting at $f_0=\alpha$ this determines each next coefficient from the previous ones. `tail_coefficients` evaluates this recursion by interval series. Each term $c_n x^{-k}$, $k=4n-1$, contributes at most $|c_n|20^{-k}$ times
$(1/20,k/20,k(k+1)/20^2,k(k+1)(k+2)/20^3,4n)$.
The linear cone cancels from $\phi$. Summing and checking gives (4).

## 2. A rotated energy estimate

All integrals in this section are over the positive half-line. For an eigenfunction define

```math
 g=\frac{11}{20},\quad B_*=\frac{22}{5},\qquad
 t=\frac{x}{5(1+x^2)^{1/3}}-\frac{3x}{10(1+x^2/5)^2},
 \quad T(x)=\int_0^x t(y)\,dy,\quad h=e^{-T}v,\quad \eta=e^{-T}h.
```

Near infinity $T\sim 3x^{4/3}/20$. Products of the test weight $e^{-2T}$ with any polynomial and derivatives of $v$ through order three have vanishing boundary contributions, including quadratic products. Indeed $v^{(j)}/(1+x^2)\in H^1$ for $j\le5$, hence these quotients are bounded. At zero $h'=\eta'=0$ and $\delta J=0$ by parity.

### Derivation of the form

Use the variations induced by $v$. In particular

```math
 \delta K=-S^{-3}v''+(3pr/S^5-p/(u S^3))v'-v/(u^2S),
 \qquad \delta J=(v/u-pv'/W)J+(u/S)(\delta K)'.
```

Write $`i_u=1/u,\ j_u=J/u`$, and define

```math
\begin{aligned}
 a/u &= W^{-2},\qquad k/u =2pr/W^3,\\
 d/u &=3(r^2+ps)/W^3-15p^2r^2/W^4
 -r i_u/W^2+p^2 i_u^2/W^2+3p^2r i_u/W^3-i_u^2/W-pj_u/W,\\
 e/u &=2p i_u^3/W+pr i_u^2/W^2+j_u i_u .
\end{aligned} \tag{5}
```

Differentiation gives $\delta J=-a v'''+(k-a')v''+dv'+ev$. Using $F=-\mu\phi$ when varying the prefactor in $F=J'/(2u)$, integrate by parts to obtain

```math
\begin{aligned}
 \mathcal I&=\int 2u\,\bar\eta\,(\mu B_*-L_0)v\\
 &=\int \left[a\bar\eta'' v''+
 \bar\eta'(kv''+dv'+ev)+2\mu ux\bar\eta v'
 +2\mu u(B_*-2+xp/u)\bar\eta v\right].
\end{aligned} \tag{6}
```

The boundary term from $a\bar\eta'v''$ vanishes. Substituting $v=e^Th,\ \eta=e^{-T}h$ replaces the first and second derivatives on the right and left by

```math
 h'\pm th,\qquad h''\pm2th'+(t^2\pm t')h
```

respectively, taking the plus sign for $v$ and the minus sign for $\eta$, with conjugation on the left. In the drift term the real part of $2\mu ux\bar h h'$ integrates to $-\int\mu(u+xp)|h|^2$.

Let $Z=(h,h',h'')^t$. Taking the Hermitian part after multiplication by $1+ig$ gives

```math
 \int Z^* M Z=\mathrm{Re}((1+ig)\mathcal I)
 =2\mu(B_*-\mathrm{Re} b+g\mathrm{Im} b)\int u|h|^2 . \tag{7}
```

For use in the verifier the entries are given below with $`m=\mu u,\ X_d=x,\ V_d=2B_*-5+xp/u`$.

```math
\begin{aligned}
 M_{00}&=a(t^4-(t')^2)-kt(t'+t^2)-dt^2-et+m(2X_dt+V_d),\\
 2M_{10}&=-4att'+(t'-t^2)k+e
     +ig[-4at^3+(t'+3t^2)k+2dt+e-2mX_d],\\
 M_{11}&=-4at^2+2tk+d,\\
 2M_{20}&=2at^2-kt+ig(2at'+tk),\\
 2M_{21}&=k+ig(4at-k),\qquad M_{22}=a.
\end{aligned} \tag{8}
```

The verifier also reconstructs (8) using exact rational arithmetic in `check_energy_identity`. It forms the outer products from (6) after substitution, using $mV_d$ as the potential after integration by parts. For the drift cross term it leaves just its skew part, subtracting $mX_d$ in positions 01 and 10 from the raw matrix before rotation. Both formulas are linear in $`(a,k,d,e,mX_d,mV_d)`$ and of degrees at most 4 and 2 in $t,t'$, respectively. Agreement on the six basis vectors and a $5\times3$ tensor grid therefore proves the polynomial identity at $g=11/20$.

### A positive form after adding a derivative

Let $Y=(h,h')^t$. We certify a continuous Hermitian $H(x)$ such that $`H_{00}(0)>0`$, $H$ grows at most polynomially and, away from finitely many joins,

```math
 Z^*MZ+(Y^*HY)'=Z^*\mathcal M Z,\qquad \mathcal M\succ0 . \tag{9}
```

Indeed add $H'$ to the leading $2\times2$ block, and also add
$`H_{00},2\mathrm{Re}H_{10},H_{10},H_{11}`$
to entries $10,11,20,21$, respectively, completing by Hermitian symmetry. The last pivot is $`a>0`$. Call the Schur complement of that pivot with just the latter four changes $S(M,H)$. Then (9) is equivalent to

```math
 S(M,H)+H'\succ0 . \tag{10}
```

This is the test in `schur` and `positive2`. A positive lower bound on each diagonal and a lower bound on their product exceeding an upper bound on the squared modulus of the off-diagonal suffice.

Integrating (9), the joins cancel and $`\int Z^*MZ=\int Z^*\mathcal M Z+H_{00}(0)|h(0)|^2>0`$ for a nonzero eigenfunction. Equation (7) and the same inequality for $\bar v$ prove (1).

### Checking (10)

On $x\ge20$, set

```math
 H_{00}=H_{11}=0,\qquad H_{10}=H_{01}=C x^{5/3},\qquad C=0.0385.
```

To verify the inequality on an unbounded interval, write $`\delta=x^{-1/3},\ i_x=\delta^3,\ u_x=u/x`$ (the subscript here means a ratio). In (9) use the scaled jet $(h,\delta h',\delta^2h'')$ and multiply the form by $\delta^4/u$. In (8) the resulting substitutions are

```math
 (a,k,d,e)\mapsto (a,\delta k,\delta^2d,\delta^3e)/u,\quad
 (t,t')\mapsto(\delta t,\delta^2 t'),\quad
 (m,X_d,V_d)\mapsto(\mu,1,\delta^4 V_d).
```

In the four changes for $H$, use $`H_{10}=C/u_x`$ with zero diagonals. The scaled derivative adds $(5/3)(C/u_x)\delta^4$ to entry 10 and its conjugate. These are separate substitutions for the form and its derivative. To evaluate at $\delta=0$ by continuity, put $y=i_x^2,\ z=(1+y)^{1/3}$. Then

```math
 \delta t=\frac1{5z}-\frac{3\delta i_x^3}{10(y+1/5)^2},\qquad
 \delta^2t'=\frac{\delta^4(y+1/3)}{5z^4}
       -\frac{3\delta^2 i_x^4(y-3/5)}{10(y+1/5)^3}.
```

In (5) use $`i_u=i_x/u_x`$ and the identity obtained by differentiating (2),

```math
 j_u=\big[(-p i_u+3pr/W)r-Wp i_u^2-s\big]/W^2 . \tag{11}
```

With (4), `energy_end` verifies positivity on 64 equal closed bins of $20^{1/3}\delta$ in $[0,1]$.

On $[0,20]$ the matrix is constructed and verified in `energy_center`. Work backwards, starting with the exact value at 20. On a candidate interval of length $l$ and right value $H_R$, choose a dyadic left value $H_L$ and use the straight line between them. Here is the choice rule for reproducibility. Start $`H_m=H_R`$. Three times, using profile enclosures at the midpoint, form a dyadic midpoint of the enclosure for $`0.006u I_2-S(M,H_m)`$, call it $A$, and update $`H_m=H_R-lA/2`$. Choose the dyadic midpoint of $H_R-lA$ as $H_L$. This rule only proposes endpoints. We test (10) over the **whole interval** with the hull of the endpoints for $H$, the actual secant $`(H_R-H_L)/l`$ for $H'$, and (8) evaluated on the entire interval. The algebraic right endpoint at 20 is enclosed even in that secant. A failed test bisects the interval and processes the right half first. There is no assumption about convergence to a Riccati solution.

The profile enclosures are described in Section 4. Starting from 400 intervals of length $1/20$, the successful pieces at subdivision depths 0 through 6 number $0,96,984,408,275,446,1528$. The leftmost endpoint satisfies $`0.009313\le H_{00}(0)<0.009314`$. This proves (9).

## 3. Excluding the forced center plane on a triangle

By (1) we need only the closed triangle

```math
 \mathcal T=\{b:\mathrm{Re} b\ge0,\quad
 \mathrm{Re}b+g|\mathrm{Im}b|\le B_*\}.
```

Its vertices are $`B_*,8i,-8i`$, so $|b|\le8$.

### Removing the dilation mode

Introduce a constant complex $\sigma$ and solve

```math
 (L_0-\mu b)v=\mu\sigma\phi . \tag{12}
```

For $q=(v,v',\delta K,\delta J)^t$ the variation of (2) gives

```math
 q'=f_y q+2\mu u(bv+\sigma\phi)e_4,\qquad \sigma'=0, \tag{13}
```

where $e_4$ denotes the fourth coordinate vector in four dimensions. Indeed the variation of $J'=2uF$ includes $2vF=-2\mu v\phi$. For clarity the augmented matrix in the order $(q,\sigma)$ is

```math
 \mathcal A=
 \begin{pmatrix}
 0&1&0&0&0\\
 -W/u^2&2p/u-3SpK&-WS&0&0\\
 -SJ/u^2&pJ/(Su)&0&S/u&0\\
 2\mu(bu-\phi-u)&2\mu xu&0&0&2\mu u\phi\\
 0&0&0&0&0
 \end{pmatrix}. \tag{14}
```

Even initial data have $v'(0)=\delta J(0)=0$. In fact for $v'(0)=0$, $\delta K(0)=-v(0)-v''(0)$ and $\delta J(0)=-v'''(0)$.

Take the fifth and third unit initial vectors in (14), in that order. Denote the corresponding first components by $`w_b,z_b`$. In particular $w_b$ has zero center jet through order three and forcing amplitude one. We show

```math
  \sigma w_b+\eta_0 z_b\notin\mathcal D\quad
  \text{for every }(\sigma,\eta_0)\ne(0,0),\quad b\in\mathcal T. \tag{15}
```

For an eigenfunction $v$, subtract $v(0)\phi$. The difference vanishes at the center and solves (12) with $\sigma=(b-4)v(0)$, so it equals $`\sigma w_b+\eta_0 z_b`$ for some $\eta_0$. By (15) it must vanish with both coefficients zero. Thus $b=4$ and $v$ is a multiple of $\phi$. If $(L_0-4\mu)v=\phi$, then $\mu(v-v(0)\phi)$ solves (12) at $b=4$ with $\sigma=1$, contradicting (15). This proves the root-space statement, with no normalization imposed on eigenfunctions.

### Growth on the infinite end

For $x\ge20$ put

```math
 h_1=[2\mu(1+\alpha^2)^2x]^{1/3},\quad d\tau=h_1\,dx,\quad
 Y^{\rm flux}=
 \left(v,\frac{v'}{h_1},-\frac{S^3\delta K}{h_1^2},
              -\frac{W^2\delta J}{u h_1^3},\sigma\right)^t .
```

In this subsection abbreviate this vector to $Y$ with indices 0 through 4. Let $`l=1/h_1,\ z=l/x,\ c=pr/W,\ f_1=2\mu W^2 l^4`$. Differentiating this rescaling and using (14) gives $dY/d\tau=B Y$ where

```math
 B=\begin{pmatrix}
 0&1&0&0&0\\
 -W(i_u l)^2&(-p i_u+3c)l-z/3&1&0&0\\
 W^2 j_u i_u l^3&-Wp j_u l^2&3cl-2z/3&1&0\\
 f_1(1-b+\phi i_u)&-[W/(1+\alpha^2)]^2&0&(4c-p i_u)l-z&-f_1\phi\\
 0&0&0&0&0
 \end{pmatrix}. \tag{16}
```

This choice uses no conversion to a fourth-order scalar equation.

Define five row functionals $R_i$ by

```math
 RY=(Y_1-Y_2-2Y_3,\ Y_1+Y_2,\ Y_0+Y_3,\ -Y_1+Y_2-Y_3,\ Y_4)^t .
```

With $P=R^t\mathrm{diag}(1,3,-9,-2,-18)R$, use $`Q=Y^*PY`$. The test in `cone_end` proves

```math
 B^*P+PB-P/2\succ0 . \tag{17}
```

It uses 64 closed bins in $t_1=(20/x)^{1/3}$ on $[0,1]$, with $`l=t_1/h_1(20)`$, $1/x=t_1^3/20$, (4) and (11). In each bin test $`b=0,B_*,8i,-8i`$ by Hermitian elimination with strictly positive pivots. Taking the real part on a diagonal is exact for the underlying matrix. Real-affine dependence on $b$ and convexity prove (17) throughout $\mathcal T$.

If $`Q(20)>0`$, (17) implies $Q(x)\ge Q(20)\exp((\tau(x)-\tau(20))/2)$. But $Q$ is bounded above by a constant times $\sum_{j=0}^3|v^{(j)}|^2$ there. This follows from the formulas for $\delta K,\delta J$, (4), (11), and the negative sign of the forcing square. The latter sum is integrable with weight $(1+x^2)^{-2}$ for $v\in\mathcal D$, whereas the lower bound grows exponentially in $x^{4/3}$. Hence strict positivity at 20 suffices for exclusion. This argument permits all weighted-integrable end behavior including an algebraic mode.

### Entry of a whole plane into $`Q>0`$

At $x=20$, apply $R$ to the two scaled columns arising from $`w_b,z_b`$. Let $D_{ij}$ be the determinant of rows $i,j$ of the resulting $5\times2$ array. The compact computation verifies on the whole triangle

```math
 3|D_{01}|^2 >
 \sum_{j=2}^4 n_j\big(|D_{0j}|^2+3|D_{1j}|^2\big),
 \qquad (n_2,n_3,n_4)=(9,2,18). \tag{18}
```

Indeed multiply rows 0 and 1 by $1,\sqrt3$, respectively, and the remaining rows by $\sqrt{n_j}$. Call the resulting first two rows $A_+$ and the last three $A_-$. By Cramer's rule (18) gives invertibility of $A_+$ and $`\|A_-A_+^{-1}\|_F^2<1`$. Thus every nonzero column combination has $`Q(20)>0`$, proving (15). Testing only the leading determinant would omit the bound on the negative terms.

## 4. Verification of the finite computations

All enclosures in the proof can be regenerated by running `python3 verify_all.py` (Python 3.8 or later, standard library). The accompanying `verification_output.txt` is the captured standard output. The computation is deterministic and single-threaded. We detail the inclusion rules so the finite certificates can be checked without trusting a numerical ODE or interval library.

### Arithmetic and time series

The class `I` stores $(m\pm r)/D_0$ for integers $m,r$, $D_0=2^{176}$, $r\ge0$. Decimal data start as fractions. Endpoints are rounded out by integer division. For two factors with pairs $(m,r),(n,s)$, the product has center numerator $mn$ and error numerator $r(|n|+s)+s|m|$ at scale $D_0^2$. To return to scale $D_0$, floor the center and add its discarded remainder to the error before rounding the radius up. `conv` sums these numerators before rounding. Reciprocals use reversed positive endpoints. Square and cube roots use integer floors on the rescaled arguments and add one unit at the upper end. All positivity checks and domain restrictions use explicit failures. Optimization mode is rejected.

Use $N=24,\ \Delta=1/20$. Write $`x=x_*+\Delta z`$ on each step, $0\le z\le1$. Given the left box $`Y_*`$, `tube` constructs an enclosing box $`T_*`$ with $`u>0`$ and verifies

```math
 Y_*+[-\Delta,\Delta]f([x_*,x_*+\Delta],T_*,[\mu])\subset T_* .
```

This follows componentwise by absolute upper bounds. The integral Picard iteration stays there and converges by the factorial estimate for a Lipschitz field on the box. Therefore the actual profile is enclosed on the step.

`series` computes the normalized coefficients by

```math
 (n+1)y_{n+1}=\Delta [z^n]f(x_*+\Delta z,\sum_{j=0}^n y_jz^j,\mu).
```

The square root and reciprocal coefficients are solved from $S^2=W,\ u(1/u)=1$ in order. Starting instead at an arbitrary point in the step and state in $`T_*`$ bounds the normalized derivatives there, in particular $y_{N+1}$. Taylor's theorem therefore encloses the solution on any subinterval of the step by the degree- $N$ left series with that interval coefficient multiplying $z^{N+1}$. This is the input to `energy_at`, which uses (2) to get $r,s$.

### Profile propagation without repeated loss of parameter correlations

Let $\theta\in[-1,1]^2$ represent the signed $\gamma,\mu$ offsets in units $`d_\gamma,d_\mu`$ of their radii in (3). At each left endpoint keep enclosures admitting $y=c_0+L\theta$, with $L$ of size $4\times2$. Initially $`c_0=(1,0,1-\gamma_*,0)^t`$ and only the entry $-d_\gamma$ in the $K$ row of column one is nonzero. Use the full left box from this representation for the tube and the actual Taylor series.

Let $P_N$ be the degree- $N$ Taylor step at $z=1$. For the new $c_0$ take $`P_N(c_0,\mu_*)`$ plus the order $N+1$ enclosure for the **actual** trajectory. The difference between the two Taylor polynomials evaluated at actual and central inputs is the averaged differential along their joining segment applied to $`(L\theta,d_\mu\theta_2)`$. That segment lies inside the full left and parameter boxes. Differentiating the coefficient recursion gives exactly the degree- $N$ linear step (14) at $b=0$, appending to $L$ the row $(0,-d_\mu/[\mu])$ to account for $\delta\mu$. This follows from $`\partial_\mu f_4=-2u\phi`$. The extra row is constant in each step. The first four rows of the propagated matrix enclose the new $L$, since interval boxes contain averages. There is no differentiation of an unknown remainder. This proves the induction used by `center`.

### Polynomial enclosure of the five-dimensional transfer

Set $\zeta=b/8$. We use $|\zeta|\le1$. In the variable $z$, write $A_j=[z^j]\Delta\mathcal A$ using (14) and the profile series. The fundamental matrix starting at the left identity has normalized coefficients

```math
 T_0=I_5,\qquad T_{n+1}=\frac1{n+1}\sum_{j=0}^n A_j T_{n-j}.
```

`local_step` treats these as real interval polynomials in $\zeta$. The sole spectral entry takes coordinate 0 into 3 in zero-based indexing. Between two such uses, a matrix product must pass from 3 through 2 and 1 back to 0. Each matrix factor costs at least one order in $z$, so $T_n$ has spectral degree at most $\lceil n/4\rceil$. This justifies the local caps, including when coefficients depend on the time variable.

For the remainder let $B_j$ majorize the entrywise moduli of $A_j$ **at any base point of the step** using the tube series and adding the moduli of the constant and spectral parts. `step_error` finds a positive column $G_0$ with $`\mathbf1+B_0G_0\le G_0`$. The integral equation bounds the componentwise supremum $s_0$ for each column by $`\mathbf1+B_0s_0`$. Since $`B_0G_0<G_0`$, the Neumann series converges in the weighted maximum norm and $`s_0\le G_0`$. Now compute

```math
 G_{n+1}=\frac1{n+1}\sum_{j=0}^n B_jG_{n-j}
```

with upward rounding. By the differentiated equation these majorize the normalized derivatives of each column of the left fundamental solution at any point of the step. Thus $G_{N+1}$ bounds its error after order $N$ by the integral Taylor remainder, valid also for complex $\zeta$.

`product` composes steps in chronological order by a balanced tree. For polynomial matrices $`P_1,P_2`$ with absolute error matrices $`E_1,E_2`$, put $`[P]=\sum_j|P_j|`$ entrywise using upper moduli. Keep the product coefficients through spectral degree 26. The additional absolute error for $`P_1P_2`$ is bounded by

```math
 [P_1]E_2+E_1([P_2]+E_2)
   +\sum_{j>26}|[\,\zeta^j\,](P_1P_2)|.
```

Ordinary matrix multiplication is used. Real coefficient widths stay in the polynomial. At 20 each additional error is below $10^{-12}$, separately from those widths. As a diagnostic the transfer applied to the exact translation and dilation initial data at $b=1,4$ is checked for consistency with the profile variations at 20. This diagnostic plays no role in the inclusions.

`determinants` applies the real diagonal scaling in Section 3 and then $R$ to columns five and three, carrying absolute errors through the linear combinations. It forms all seven minors with the same product error rule, now keeping all terms up to degree 52.

### Uniform spectral cover

For each minor the resulting enclosure is a polynomial $P$ in real coefficient intervals and an extra complex error of modulus at most $E$ on the unit disk. Begin with $[0,8]+i[0,8]$ in the $b$-plane. A square may be skipped if the lower-left corner satisfies $`\mathrm{Re} b+g\mathrm{Im}b>B_*`$ strictly. Otherwise, for square center $c$ and half-side $h_0$, expand by the binomial formula

```math
 P(c/8+z)=\sum a_jz^j,\qquad \rho=\sqrt2 h_0/8 .
```

Use a lower bound for $|a_0|$ minus $`E+\sum_{j\ge1}|a_j|\rho^j`$ for $D_{01}$, and the corresponding upper bounds with a plus sign for the six mixed minors. To bound a complex rectangle's modulus, use distances of the real and imaginary intervals to zero for the lower bound, and their largest absolute endpoints for the upper bound. The translation routine in `disks` retains integer sums at scale $D_0^2$ before taking these moduli. The polynomial bound covers the entire square. The extra error bound is needed only on its intersection with $\mathcal T$, where $|b/8|\le1$.

Accept only a strictly positive leading lower bound and the strict weighted comparison (18). Otherwise quarter the square. There are 77 successful squares of side $1/2$ and 24 of side $1/4$. The recursion and area check account for the whole original square including the skipped pieces, and the strict skip rule keeps all triangle boundaries. Real coefficients give the reflected test on the lower half. This establishes (18) and completes the exclusion.

## 5. Isolation and algebraic multiplicity on the specified space

For completeness we give the index argument at $4\mu$. This also yields the needed local operator conclusion independently of [Wheeler, Appendix A](https://arxiv.org/pdf/2608.21882v2#page=66).

Multiplication by $\omega=(1+x^2)^{-1}$ identifies $H_2^j$ with unweighted $H^j$, by the product rule and the bounded ratios of the derivatives of $\omega,\omega^{-1}$ to the functions themselves. Under this map $\mathcal D$ becomes

```math
 \mathcal E=\{w\in H^6_{\rm even}:xw'\in H^2\}
```

with the sum norm, since $x(\omega^{-1})'/\omega^{-1}=2x^2/(1+x^2)$. This is a Banach space by distributional convergence. Put $`a_0=1/(2W^2),\ a_\infty=1/(2(1+\alpha^2)^2)`$. Conjugate $4\mu-L_0$ by $\omega$ and multiply the output by $`a_\infty/a_0`$, an isomorphism of even $H^2$. The result differs from

```math
 A=a_\infty\partial_x^4+\mu x\partial_x+5\mu
```

by a compact operator from $\mathcal E$ to even $H^2$. Indeed from (5)–(6) the differential part $-F'[U]$ has leading term $`a_0\partial_x^4`$ and remaining coefficients tending to zero with two derivatives. For example $a=O(|x|),\ k=O(|x|^{-4}),\ d=O(|x|^{-1}),\ e=O(|x|^{-2})$ with differentiated bounds on the ends, and one takes $-(\delta J)'/(2u)-\mu\phi v/u$. The conjugation adds decaying lower-order coefficients to this part. The drift and constant give $\mu x\partial_x+3\mu+2\mu x^2/(1+x^2)$ before output multiplication, and $`a_\infty/a_0-1=O(|x|^{-4})`$ with derivatives. Hence the difference has order at most three with coefficients vanishing together with two derivatives. Compactness follows by local Sobolev compactness and small operator norm on the tails.

Here $A$ is an isomorphism. In Fourier variables with $\partial_x$ represented by $i\xi$, the equation becomes

```math
 (a_\infty\xi^4+4\mu-\mu\xi\partial_\xi)\widehat w=\widehat f.
```

The only $H^2$ homogeneous solution is zero, since away from zero its Fourier transform is a multiple on each half-axis of $\xi^4\exp(a_\infty\xi^4/(4\mu))$. For the inverse take

```math
 \widehat w(\xi)=\int_0^\infty K_s(\xi)\widehat f(e^{\mu s}\xi)\,ds,\quad
 K_s=e^{-4\mu s}\exp[-a_\infty(e^{4\mu s}-1)\xi^4/(4\mu)] .
```

The Fourier operator applied to the integrand equals its negative $s$-derivative. Integrate first up to a finite cutoff for smooth rapidly decreasing data. The term at the upper limit tends to zero in the weighted Fourier norm by dilation. The $H^2$ bound follows by dilation and $K_s\le e^{-4\mu s}$. To bound $\xi^4\widehat w$ with the same Fourier weight $(1+\xi^2)^2$, use Cauchy–Schwarz with measure $`\xi^4 K_s\,ds`$, of mass at most $1/a_\infty$ by $e^{4\mu s}-1\ge4\mu s$. In the second factor integrate over $\xi$ and change to $y=e^{\mu s}\xi$. Bound the weight by $(1+y^2)^2$ and use

```math
 \int_0^\infty e^{-9\mu s} y^4
 \exp[-a_\infty(1-e^{-4\mu s})y^4/(4\mu)]\,ds\le1/a_\infty,
```

by replacing $e^{-9\mu s}$ with $e^{-4\mu s}$ and substituting $1-e^{-4\mu s}$. Thus $w$ is bounded in $H^6$ by the $H^2$ norm of $f$, and the equation controls $xw'$ in $H^2$. Density gives the inverse on all even $H^2$, with parity preserved.

Consequently $4\mu-L_0$ is Fredholm of index zero by compact perturbation of an isomorphism. Its kernel is precisely $\mathbb C\phi$. Its closed range $\mathcal R$ has codimension one and excludes $\phi$ by Section 3. Hence $X=\mathbb C\phi\oplus\mathcal R$, with the corresponding domain splitting since $\phi\in\mathcal D$. The restriction of $4\mu-L_0$ to $\mathcal D\cap\mathcal R$ is bijective onto $\mathcal R$ with bounded inverse to the domain norm by the bounded inverse theorem. A Neumann series keeps this block invertible near $4\mu$. The other block of $\lambda-L_0$ is the scalar $\lambda-4\mu$. This proves isolation and a rank-one simple resolvent pole, completing the theorem.

## Reproduction and checks

Run in the directory containing the verifier.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 verify_all.py
```

The negative controls set the infinite-end energy correction to zero, request the growth inequality at $b=80i,\ x=20$, and test singular and excessive mixed-minor data. Each must fail its respective sufficient test. Those failures say nothing about the existence of eigenvalues. As a reproducibility check, changing the constants `BITS`, `DEN`, `N`, `DEG` to $208,26,26,28$ respectively also passed, with 3,865 energy pieces and the same 101 spectral squares. The captured output uses the default constants.
