# A dimension-independent obstruction for PC-90394

**Partial result.** Let $H(x,y)$ be a finite Hermitian matrix
trigonometric polynomial with frequencies in $\lbrace-1,0,1\rbrace^2$.
Let $E(H)$ be the maximum over the torus of the absolute error
of the ordered eigenvalues from $(1,0,\ldots,0)$, as in
[Physics Commons #3408](https://github.com/OpenRSI-Foundation/physics-commons/issues/3408).
If the top eigenline has odd Chern number, then

```math
E(H)>\frac{7}{2000}=0.0035 .
```

This gives a dimension-independent lower bound of $7/2000$ on the
infimum. It leaves
$`7/2000<E(H)<(49-20\sqrt6)/2`$ undecided. It uses no two-orbital classification.

The starting point is the [opposite-pair observation of Zhang and Cui](https://github.com/DelicateNorman/chern-spectator-orbitals/blob/9e89bf739d983a9e8ed1e061ef833299a873ca69/slices.md).
The complementary observation below uses the *second* eigenvalue of a slice
mean. It supplies two almost constant circles. Their intersection controls
the complex angle between the two tangent directions on the original
circles. A mixed derivative estimate then controls motion into all the other
orbitals at once. The final two real variables describe the positions of
the almost constant circles and a loss in a Cauchy–Schwarz inequality.

The numerical part of the proof consists of rational checks of scalar
inequalities. The accompanying standard-library script **verify_all.py**
implements the checks. Section 7 explains how they cover the continuum.

## 1. Two kinds of circle

Suppose $E(H)\le e=7/2000$. Set

```math
F=2H-I,\qquad d=2e,\qquad L=1+d,\qquad \ell=1-d .
```

For the top projector $P$ we have

```math
\|F-(2P-I)\|\le d,\quad
 \ell^2 I\preceq F^2\preceq L^2 I,\quad
 \|F^2-(1+d^2)I\|\le 2d .                                      \tag{1}
```

All matrix norms are operator norms. The second and lower eigenvalues of $F$ lie in $[-L,-\ell]$ and the first lies in $[\ell,L]$. For either coordinate $i$, let
$F'$ and $P'$ here denote translation by $\pi$ in that coordinate.
The mean $M=(F+F')/2$ depends only on the other coordinate.

* On some circle in direction $i$, one pair $P,P'$ is orthogonal.
  Otherwise the simple leading line of $P+P'$ projects isomorphically
  to $P$, since its eigenvalue is $1+|\langle u,u'\rangle|$ for unit
  spanning vectors. That line is pulled back under the degree-two
  quotient by the translation, contrary to odd Chern number.
  Everywhere on this circle $\lambda_1(M)\le d$, by (1) at the
  orthogonal pair. Thus all opposite pairs there have
  $|\langle u,u'\rangle|\le 2d$, by (1) again. Call this a balanced circle.
* On some circle in direction $i$, $\lambda_2(M)\le-\ell$.
  Indeed $\lambda_3(M)\le-\ell$ whenever the third eigenvalue exists,
  by restricting to the common orthogonal complement of $P,P'$.
  If $`\lambda_2(M)>-\ell`$ everywhere, the top two-plane bundle of $M$
  is defined everywhere and pulled back from a circle. On that plane
  $v\mapsto(Pv,P'v)$ is injective by the same Rayleigh quotient
  bound. Both bundles have rank two, so this is an isomorphism to
  $\mathrm{ran}P\oplus\mathrm{ran}P'$ over the torus.
  By additivity of the first Chern class, the first Chern number
  would be both zero and twice that of $P$, since translation is
  homotopic to the identity. This is impossible.
  On this second circle (1) gives $|\langle u,u'\rangle|\ge1-2d$
  from the eigenvalue $-|\langle u,u'\rangle|$ of $P+P'-I$
  in second place. Consequently
  
```math
\|(F-F')/2\|\le \sqrt{4d(1-d)}+d\le\tau .                 \tag{2}
```

  Here $\tau=d+\lceil 10^9\sqrt{4d(1-d)}\rceil/10^9$.
  On this circle the derivative in direction $i$ has norm
  at most $\tau$, since the oscillating term is a first harmonic.
  Any two values of $F$ there differ by at most $2\tau$.

Translate coordinates so the balanced circles are the coordinate axes.
The circle satisfying (2) parallel to axis $i$ has other coordinate $\eta_i$.
It differs from the balanced one by the overlap tests, so
$`r_i=\cot(\eta_i/2)`$ is finite. Throughout, $i=1,2$ and $j=3-i$.
Write $`R^2=(r_1^2+r_2^2)/2`$.

## 2. Data at the four corners

Write $O=F(0,0)$, $`B_i=F(\pi e_i)`$, $K=F(\pi,\pi)$ with $e_i$
the coordinate vectors. Use

```math
X_i=\partial_iF(0,0),\quad S_i=\partial_iF(\pi e_j),\quad
 Z=\partial_1\partial_2 F(0,0),\quad M_i=(O+B_i)/2 .
```

All three derivative types have norm at most $L$, by first-harmonic
differences. In particular

```math
G_i=r_i^2 X_i+S_i+2r_i Z=(1+r_i^2)\partial_iF(\eta_i e_j),
 \qquad \|G_i\|\le \tau(1+r_i^2).                              \tag{3}
```

These equalities use the interpolation basis
$(1+\cos x)/2,(1-\cos x)/2,\sin x$ in each variable.

Choose a unit top vector $a$ of $O$, let $Q=I-aa^\ast$, and put

```math
x_i=X_i a,\quad b_i=Qx_i,\quad u_i=S_i a,\quad w=Za,\quad
 w_0=a^*w\in\mathbb R,\quad z=|\mathrm{Re}(x_1^*x_2)|.
```

Use $v\cdot v'=\mathrm{Re}(v^\astv')$. On pairs of vectors or scalars,
use the real inner product and root mean square norm

```math
(\mathbf v,\mathbf v')_p=\tfrac12\sum_{i=1}^2 v_i\cdot v_i',
 \qquad \|\mathbf v\|_p^2=(\mathbf v,\mathbf v)_p.
```

Thus $`U=\Vert (u_i)\Vert _p,\ W=\Vert w\Vert ,\ V=\Vert Z\Vert`$ are initially at most $L$.
In estimates these letters may also denote upper bounds on the respective
quantities.

Here and below, $\lbraceA,B\rbrace=AB+BA$. Differentiating (1) in the sense
of the trigonometric Bernstein inequality gives

```math
\|\partial_i(F^2)\|\le4d,\qquad
 \|\partial_1\partial_2(F^2)\|\le8d .                           \tag{4}
```

For completeness, a degree-two matrix polynomial $T$ in one angle has
derivative at zero equal to
$`(1+1/\sqrt2)\Delta_{\pi/4}+(1/\sqrt2-1)\Delta_{3\pi/4}`$, where
$\Delta_s=(T(s)-T(-s))/2$. Translate this formula and apply it twice for
the mixed estimate. By (4), the diagonal blocks of the derivative of
$F$ relative to its top line and complement have norm at most
$f=2d/\ell$ (or its upward rounding). In either block test the
anticommutator on a unit eigenvector of the compressed derivative.
The absolute value of the Rayleigh quotient of $F$ there is at least $\ell$.

Set

```math
m=3d,\quad A=\ell^2-m^2,\quad B=A-f^2,\quad b=\sqrt B,\quad
 c=d+2\sqrt{4d^2+((f+2dL)/b)^2}.
```

Lower rounding of $b$ is allowed. For a top vector $v_i$ at $B_i$
the balanced circle gives $|a^\astv_i|\le2d$. Hence

```math
\|(B_i+I)a\|\le5d,\quad \|M_i a\|\le m,\quad
 |a^*M_i a|\le d+4d^2,\quad \|QM_i a\|\le 5d/2.
```

For example $M_i a$ differs from $`v_i v_i^\asta`$ by at most $d$.
The values at $\pm\pi e_i/2$ are $`M_i\pm X_i`$. Averaging their
squared norms on $a$ gives $`\Vert x_i\Vert ^2\ge A`$, so
$`\Vert b_i\Vert ^2\ge B`$ since $|a^\astx_i|\le f$.

Put $`p_i=b_i/\Vert b_i\Vert`$, $`Q_i=Q-p_i p_i^\ast`$. Then

```math
\|B_i-(2p_i p_i^*-I)\|\le c,\qquad
 \|X_i-(a p_i^*+p_i a^*)\|\le f+1-b .                           \tag{5}
```

Indeed, $-X_i$ is the derivative at $B_i$. Its block bound at $v_i$
gives $`\Vert (I-v_i v_i^\ast)X_i a\Vert \le f+2dL`$.
Thus the sine angle of $p_i$ to the normalized $Qv_i$ is at most
$(f+2dL)/b$. Adding the squared component of $v_i$ along $a$
bounds the squared sine between $`v_i,p_i`$ by $4d^2+((f+2dL)/b)^2$.
The second estimate follows by splitting into diagonal and off-diagonal
blocks at $a$ and using $1-b\ge d$.

## 3. Angles and the size of the domain

For later use set

```math
h=2d+m(L+U)/2,\quad j_0(W)=4d+2mW .
```

At the two points $\pm\pi e_i/2$, the value on $a$ is $`M_i a\pm x_i`$
and the other derivative on $a$ is $`(x_j+u_j)/2\pm w`$.
Apply $|(Fa)\cdot(\partial_j F a)|\le2d$ from (4), taking the sum and
the difference. This yields

```math
\|(x_i\cdot w)_i\|_p\le h,\qquad
 |x_j\cdot(x_i+u_i)|\le j_0(W) .                                \tag{6}
```

For the second inequality exchange the two indices. Each individual
$`|x_i\cdot w|\le h_\ast :=h|_{U=L}`$.
The mixed estimate (4) at the origin gives

```math
|w_0+x_1\cdot x_2|\le4d+dW,\qquad
 \|QZQ-(b_1b_2^*+b_2b_1^*)/2\|\le H_0:=4d+dV+f^2 .             \tag{7}
```

Indeed the mixed derivative is $`\lbraceO,Z\rbrace+\lbraceX_1,X_2\rbrace`$.
In the lower block $QOQ$ is within $d$ of $-Q$ and the two
compressed first derivatives have norms at most $f$.

Here is a preliminary bound on $z$ valid for all $r_i$.
Let $`\zeta=x_1\cdot x_2`$. The two components
$`(x_j\cdot G_i a,\ a\cdot G_i a)`$, divided by $1+r_i^2$, are
within the following coordinate errors of
$`\zeta(r_i^2-1,-2r_i)/(1+r_i^2)`$

```math
j_0(L)+h_*,\qquad f+4dL+5d .
```

The first follows from (3),(6). For the second use (7) and
$|a^\astS_i a|\le f+4dL$ from the diagonal block bound at $v_j$.
The norm of the real two-row map with rows $x_j,a$ is at most
$\sqrt{L^2+f}$ by the Gram matrix row sums. The comparison vector
has length $z$, giving

```math
z\le z_*=\tau\sqrt{L^2+f}
       +\sqrt{(j_0(L)+h_*)^2+(f+4dL+5d)^2}.                    \tag{8}
```

Also (3) dotted with $x_i$ gives
$`(A-\tau L)r_i^2-2h_\ast |r_i|\le L^2+\tau L`$.
The script checks that this forces $`|r_i|<3/2`$.

Let $t$ bound $`|\mathrm{Re}(p_1^\astp_2)|`$. We can take
$t=(z+f^2)/B$, initially using $z_\ast$ for $z$.
Let $`n_{\rm act}^2=1-|p_1^\astp_2|^2`$. By (5), on the balanced axis
$j$ at $\eta_i$, $F$ is within
$`c+2|r_i|(f+1-b)/(1+r_i^2)`$ of the reflection about the unit vector

```math
(r_i a+p_j)/\sqrt{1+r_i^2}.
```

The two values of $F$ so obtained are within $4\tau$ by going via
the intersection of the circles satisfying (2). The distance of two
reflections is twice the sine angle of their lines. Consequently the
two displayed lines have sine angle at most
$\theta=2\tau+c+2R(f+1-b)$, or at most
$\theta_\ast =2\tau+c+f+1-b$ uniformly.
Expanding their squared overlap gives

```math
n_{\rm act}^2+2(1-t)R^2 \le \theta^2(1+R^2)^2 .               \tag{9}
```

In fact the numerator of the squared sine is
$`n_{\rm act}^2+r_1^2+r_2^2-2r_1r_2\mathrm{Re}(p_1^\astp_2)`$
and its denominator is $`(1+r_1^2)(1+r_2^2)\le(1+R^2)^2`$.
With $\theta_\ast$ and $`t_\ast =(z_\ast +f^2)/B`$, (9) excludes
$1/2\le R\le3/2$ by checking both endpoints, since
$R/(1+R^2)$ has its unique maximum at 1. Thus $`R<1/2`$.

## 4. How close the derivatives are to alignment

Use pair notation $`\mathbf x=(x_i)_i,\ \mathbf g=(G_i a)_i`$ and

```math
T=\tau\sqrt{1+2R^2+2R^4},\quad
 D^2=\frac{2T}{L}\big[LT-(\mathbf x,\mathbf g)_p\big].
```

By (3), $`\Vert \mathbf g\Vert _p\le T`$, since $\frac12\sum r_i^4\le2R^4$.
Thus $`0\le D\le 2T<1/2`$ and

```math
\|\mathbf g-(T/L)\mathbf x\|_p\le D.                           \tag{10}
```

This gives a better estimate on $z$. Pair the difference in (10)
with the swapped pair $`(x_j)_i`$. By (3) and (6) the result differs
from $(R^2-1-T/L)\zeta$ by at most $j_0(W)+2Rh$. Consequently use

```math
z\le\bar z=\min\left\{z_*,
       \frac{LD+j_0(W)+2Rh}{1-R^2+T/L}\right\},
 \qquad |w_0|\le z_0=\bar z+4d+dW.                              \tag{11}
```

In the rest of the proof take

```math
t=(\bar z+f^2)/B,\quad n=\sqrt{\theta^2(1+R^2)^2-2(1-t)R^2},
 \qquad k=\sqrt{1-t^2-n^2}.
```

A negative radicand for $n$ is an immediate contradiction by (9).
Use $k$ only when positive. Then $n_{\rm act}\le n$ and
$`|\mathrm{Im}(p_1^\astp_2)|\ge k`$.

Choose $`\mathbf y=(\pm i_{\mathbb C} x_j)_i`$ with the signs chosen
separately so that the two real inner products with $x_i$ are
nonnegative, where $i_{\mathbb C}=\sqrt{-1}$. Thus
$(\mathbf y,\mathbf x)_p\ge k B$. From (10) we have

```math
(\mathbf y,\mathbf g)_p\ge
 \frac{T k B}{L}-
 \min\left\{LD,\frac{LD^2}{2T}+D\sqrt{2(L^2-kB)}\right\}.        \tag{12}
```

For the second bound split $\mathbf y=\mathbf x+(\mathbf y-\mathbf x)$
in the pairing with $\mathbf g-(T/L)\mathbf x$. Its first term is
at least $-LD^2/(2T)$ by the definition of $D$, and
$`\Vert \mathbf y-\mathbf x\Vert _p^2\le2(L^2-kB)`$.
Write $I_0$ for the positive part of the right side of (12).
Since $G_i$ is Hermitian and $Q_j$ removes at least the component
along $a$, we obtain

```math
\|(Q_j G_i x_j)_i\|_p\le P_0:=\sqrt{L^2T^2-I_0^2}.             \tag{13}
```

Indeed $`\Vert (G_i x_j)_i\Vert _p\le LT`$, and the mean of
$`|a^\astG_i x_j|^2`$ is at least the square of the real pairing in (12).
This step uses the imaginary part of a tangent overlap even though
the norm estimates on $Fa$ use only real inner products.

## 5. Controlling the mixed derivative in extra orbitals

By (4) at $B_j$, $`\Vert \lbraceB_j,Z\rbrace+\lbraceS_i,X_j\rbrace\Vert \le8d`$.
Both the derivative in $j$ and the mixed derivative change sign there.
Apply this relation to $a$ and project with $Q_j$. By (5),
$`\Vert Q_j(B_j+I)\Vert \le c`$. Also $`\Vert Q_j X_j\Vert \le f`$, since $Q_j$
kills $X_j a$ and $`\Vert QX_jQ\Vert \le f`$. We obtain

```math
\|(2Q_j w-Q_j S_i x_j)_i\|_p
              \le 8d+cW+5dV+fU .                              \tag{14}
```

To substitute (3) into (14), note

```math
\|Q_jX_i x_j\|\le2fL,\qquad
 2\|Q_j Z x_j\|\le J:=nL^3+2L H_0+2fW .
```

For the first, split $x_j$ along $a$ and its complement.
For the second, apply (7) to $b_j$. Only the term
$`Q_j b_i\Vert b_j\Vert ^2/2`$ survives from the displayed rank-two block,
and $`\Vert Q_j b_i\Vert \le nL`$.
Since $`\Vert (r_i^2)_i\Vert _p\le \sqrt2 R^2`$, (13)–(14) give

```math
\|(Q_j w)_i\|_p\le q:=
 \frac{8d+cW+5dV+fU+P_0+3fLR^2+RJ}{2}.                        \tag{15}
```

Here $2\sqrt2\le3$. All bounds in this step concern the full
orthogonal complement, regardless of its dimension.

To recover $w$, (6) gives
$`\Vert (\mathrm{Re}(p_i^\astw))_i\Vert _p\le g:=(h+fz_0)/b`$.
Expand $`p_i^\astw=(p_i^\astp_j)(p_j^\astw)+p_i^\astQ_jw`$. Taking real parts,
then root mean squares over $i$, gives

```math
k\,\|(\mathrm{Im}(p_j^*w))_i\|_p
             \le (1+t)g+n q.
```

Pythagoras in the three spaces $`a,p_j,\mathrm{ran}Q_j`$
now gives the first of the updates

```math
\begin{split}
 W_{\rm new}^2&=z_0^2+q^2+g^2+\big((1+t)g+nq\big)^2/k^2,\\
 V_{\rm new}&=W+\max\left\{z_0,\,
       H_0+\frac{L^2\sqrt{n^2+t^2}+\bar z+f^2}{2}\right\}.
 \end{split}                                                  \tag{16}
```

For the second, split $Z$ into its diagonal blocks and off-diagonal
part at $a$. The latter has norm at most $W$. For the lower block
use (7) and the norm identity

```math
\|uv^*+vu^*\|=
 |\mathrm{Re}(u^*v)|+
 \sqrt{\|u\|^2\|v\|^2-(\mathrm{Im}(u^*v))^2}.
```

This follows from the two eigenvalues on the span, with the collinear
case by continuity. Apply it to $`b_1,b_2`$, using $1-k^2=t^2+n^2$.

## 6. Final norm comparison

Write $`\mathbf j=(r_i^2x_i+2r_i w)_i`$, so that
$`\mathbf u=(u_i)_i=\mathbf g-\mathbf j`$. From (6),

```math
\begin{split}
 (\mathbf x,\mathbf j)_p &\ge C:=AR^2-2Rh,\\
 \|\mathbf j\|_p^2 &\le J_2:=2R^4L^2+4R^2W^2+8R^3h .
 \end{split}
```

The last term uses $`\Vert (r_i^3)_i\Vert _p\le2R^3`$. Therefore

```math
\begin{split}
 U_{\rm new}&=T+\sqrt{J_2},\\
 (\mathbf x,\mathbf u)_p&\le p:=LT-LD^2/(2T)-C,\\
 \|\mathbf u\|_p^2&\le U_2:=
 \min\big\{U^2,\ T^2-2(T/L)C+J_2+2D\sqrt{J_2}\big\}.             \tag{17}
 \end{split}
```

For the last inequality expand $`\Vert \mathbf g-\mathbf j\Vert _p^2`$ and
use (10) in its cross term. In (16) and (17) we may replace each of
$W,V,U$ by the lesser of its prior bound and its update. All three
updates use the prior bounds. The final comparison may use the updated
$U,W$ immediately.

Let $`m_c=(O+B_1+B_2+K)a/4`$. For $`N_i=(B_j+K)/2`$, evaluating
on the other side of the square at $`\pi e_j\pm\pi e_i/2`$ gives

```math
\|N_i a\|^2+\|u_i\|^2\le L^2,\qquad
 \|(N_i-B_j)a\|^2\le4d+\|u_i\|^2 .
```

The second uses the parallelogram identity on $B_j a,K a$
and $`\Vert N_i a\Vert ^2+\Vert u_i\Vert ^2\ge \ell^2`$.
Thus $`\Vert QN_i a\Vert \le5d+\sqrt{4d+\Vert u_i\Vert ^2}`$.
Expand $`4\Vert m_c\Vert ^2=\Vert M_i a+N_i a\Vert ^2`$. Bound the cross term
separately along $a$ and in $Q$, using Section 2, then average
over $i$. Cauchy–Schwarz gives

```math
\|m_c\|^2\le C_0-\|\mathbf u\|_p^2/4,\quad
 C_0=\frac{L^2+m^2+2(d+4d^2)L+5d(5d+\sqrt{4d+U^2})}{4}.
```

At the four points $(\pm\pi/2,\pm\pi/2)$ the values of $Fa$
are exactly
$`m_c+\sigma_1(x_1+u_1)/2+\sigma_2(x_2+u_2)/2+\sigma_1\sigma_2 w`$,
with independent signs. Averaging the squared norms and using (1)
and (17) gives the necessary inequality

```math
\ell^2\le C_0+L^2/2+p+U_2/4+W^2 .                     \tag{18}
```

## 7. Exact exclusion and reproduction

The program covers $[0,1/2]^2$ in the variables $(R,D)$. Its two
exclusion tests are strict failure of (9) and strict failure of (18).
Each box starts with $U=V=W=L$. Up to five times it bounds the
quantities in (6)–(17), updates $U,V,W$ and tests (18).
If the lower bound for $k$ is nonpositive, or if no test succeeds,
it divides the box into four closed children by bisecting both intervals.
An unresolved box at the depth limit causes failure. This procedure needs
no convergence assumption about the updates.

All computations use rational numbers. For a rational $x\ge0$, the
lower square root is
$\lfloor\sqrt{\lfloor 10^{18}x\rfloor}\rfloor/10^9$.
The upper root adds $10^{-9}$ unless the lower root squares to $x$.
Other upward roundings are rational ceilings on the same grid. In
particular $\tau=d+\lceil10^9\sqrt{4d(1-d)}\rceil/10^9$ is a single
fixed rational throughout, including in the definition of $D$.

The following details specify the interval directions used in
**Certificate.box**. Write the box as $`[r_-,r_+]\times[D_-,D_+]`$,
and let $`T_-,T_+`$ be outward bounds from the corresponding endpoints.

* In (11) use $`D_+,r_+`$ and denominator $`1-r_+^2+T_-/L`$.
  In (9) the upper bound for $n^2$ is
  $`\theta(r_+)^2(1+r_+^2)^2-2(1-t)r_-^2`$, with upper $`t<1`$.
  Negative upper bound excludes the box. Otherwise use upper $n$
  and lower $k$.
* In (12) use $`T_-,D_+`$ and lower $k$ to bound $I_0$ below.
  In (13) use $T_+$ and this lower $I_0$. All the remaining
  positive terms of (14)–(16) take upper bounds, with lower $b,k$
  in denominators.
* In (17) take $`C_-=Ar_-^2-2r_+h`$, upper $J_2$, and
  $`p\le LT_+-LD_-^2/(2T_+)-C_-`$.
  Use $`T_-C_-/L`$ to bound $(T/L)C$ below if $C_-\ge0$,
  and $`T_+C_-/L`$ otherwise. Every positive term on the right of
  (18) then has an upper bound. The energy slack is the left side
  of (18) minus this upper bound.

The run in **verification_output.txt** excludes 19 boxes by (9) and
1,077 by (18), at maximum depth 7. Their areas sum to $1/4$, and
the subdivision includes their boundaries. The smallest certified lower
bound for the energy slack is at least $`7601/500000000>0`$.
This contradicts (18) wherever (9) permits a model, proving the claim.

### Checks and limitation

From this directory, run the following with Python 3.9 or newer.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py
python3 -B -IS -W error verify_all.py --control-only
~~~

The normal run succeeds only if the stronger control fails as expected.
The separate control command exits with status 1 on that failure.
At the trial error $37/10000$, the scalar point $R=3/25,D=2/25$
survives both tests even after 50 updates, with computed energy slack
below $-9/1000$. This shows where this certificate loses force.
That pair of scalars need not come from any Hamiltonian. Excluding
errors up to the benchmark would require further constraints or a
different argument.

The script also checks interpolation and derivative signs on all nine
basis functions. As an independent normalization check, it verifies the
[proposal's benchmark](https://github.com/OpenRSI-Foundation/physics-commons/issues/3408)
identity for the squared length of its Pauli vector by polynomial
interpolation on three values each of $\cos x,\cos y$. Both sides
have degree at most two in each variable, so the identity is global.
The squared length ranges from 24 to 25. The two endpoint errors
coincide at $(5-\sqrt{24})/[2(5+\sqrt{24})]=\varepsilon_\ast$.
The transverse coefficients never vanish, leaving four possible poles.
The unique south preimage is the origin, with negative transverse
Jacobian determinant and hence positive local degree in the south
chart. With $P=(I+\hat d\cdot\sigma)/2$ the trace convention of the
question gives that degree, by the Pauli commutator identity.

For scale, the threshold here is more than 270 times
$\exp(-1-2\sqrt2\thinspace \pi)/4$, the rank-one floor quoted from
[the area bound, #3366](https://github.com/OpenRSI-Foundation/physics-commons/issues/3366).
The script verifies this comparison with the first 33 positive terms
of the exponential series and lower bounds for $\sqrt2,\pi$.
The latter uses Machin's formula
$\pi=16\arctan(1/5)-4\arctan(1/239)$ and the alternating series.
The comparison and benchmark checks are independent of the exclusion.
