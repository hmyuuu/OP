# A reversible metric bound for the standard map at unit kick

**PC-13041 · Partial Result**

## 1. Statement

Let $m$ be probability area on $(\mathbb R/\mathbb Z)^2$. Write $F_K$ for
$y'=y-K\sin(2\pi x)/(2\pi)$, $x'=x+y'$, modulo one, and put $F=F_1$.
All logarithms are natural. Let $\chi$ be the largest Lyapunov exponent
of $F$, defined almost everywhere.

**Theorem.** The following bounds hold for the deterministic map.

* $0\le h_m(F)=\int\chi\,dm < 0.082$ nats per iterate.
* The upper bounds in the table apply to $m\{\chi\ge a\}$.

| $a$ | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Strict upper bound | 0.305 | 0.123 | 0.044 | 0.013 | 0.0043 | 0.0017 | 0.00075 |

* The estimate extends to $h_m(F_K)<0.082+15.593|K-1|$ for real $K$.
* There is an explicit continuous determinant-one metric in which the log of the largest one-step singular value, $d$, satisfies
$$
 0.077 < \int d\,dm < 0.082,\qquad
 \tfrac12\int \tanh^2 d\,dm > 0.0062.
$$
The area of $\{d>a\}$ exceeds the following lower bounds.

| $a$ | 0.05 | 0.10 | 0.15 | 0.20 | 0.30 |
|---|---:|---:|---:|---:|---:|
| Strict lower bound | 0.36 | 0.20 | 0.11 | 0.06 | 0.01 |

The one-step lower bounds depend on the metric. The entropy and limiting
tail bounds are intrinsic. Section 7 gives a quantitative necessary
condition for zero entropy involving just two angular harmonics of
transported tangent lines. It also gives an unconditional recurrence
statement for expanding cones.

The idea is to impose an isometry for one of the two reversing involutions.
The other involution then compares two points in a single grid column.
A partition adapted to these pairs permits exact polynomial integration
even though the log singular value is neither polynomial nor smooth at
isometries. The calculation covers the entire torus.

## 2. Metric and dynamical reduction

Use $(x,v)=(x,x-y)$, a unimodular coordinate change. Put $\tau=2\pi$,
$g_K(x)=2x-K\sin(\tau x)/\tau$, $q_K=g_K'$, and suppress the subscript
at $K=1$. The conjugated map $T_K$ is $S R_K$, where
$$
 R_K(x,v)=(x,g_K(x)-v),\quad S(x,v)=(v,x),\qquad
 J_p=\begin{pmatrix}1&0\\p&-1\end{pmatrix},\quad DR_K=J_{q_K(x)}.
$$
These are well-defined involutions preserving $m$ in absolute Jacobian.
In particular $T_K$ is a smooth area-preserving diffeomorphism.

For symmetric positive definite matrices use $\widehat P=P/\sqrt{\det P}$.
Define $D(P,Q)$ as the log operator norm of the identity from
$\widehat P$ to $\widehat Q$ (matrices represent squared lengths).
The two singular values are reciprocal, so $D$ is symmetric, nonnegative
and satisfies the triangle inequality by composition. It is unchanged
by simultaneous congruence. With
$[P,Q]=P_{11}Q_{22}+P_{22}Q_{11}-2P_{12}Q_{12}$, diagonalization gives
$$
 2\cosh(2D(P,Q))=\operatorname{tr}(\widehat P^{-1}\widehat Q)
 =\frac{[P,Q]}{\sqrt{\det P\det Q}}.                         \tag{1}
$$

Take the field $P$ from Section 3. It has $P(Sz)=S^tP(z)S$ (using the
same letter for the swap matrix). Thus $S$ is an isometry and
$$
 d_K(z)=D(P(z),J_{q_K(x)}^t P(R_Kz)J_{q_K(x)})
$$
is precisely the log norm of $DT_K$ for the metric $\widehat P$. Pull
the metric back through the coordinate change for the original map.

We invoke the multiplicative ergodic theorem in its almost-everywhere
singular-value form and the entropy formula for a $C^{1+\alpha}$
diffeomorphism of a compact manifold preserving a smooth probability.
Here both derivative and inverse derivative are bounded, $m$ is smooth,
and the exponents sum to zero. Consequently $\chi_K\ge0$ and
$h_m(F_K)=\int\chi_K\,dm$. No ergodicity is used. The recurrence
corollary alone also uses the pointwise ergodic theorem, stated there.
For a formulation of the exponent and entropy results in the same
setting see [the large-parameter paper, Proposition 2.10](https://arxiv.org/pdf/2611.09361).
We use no parameter-dependent conclusion from that paper.

The continuous metric is uniformly equivalent to the flat one.
For $g_n^*=\log\|DT_K^n\|_{\widehat P}$,
$0\le g_n^*\le\sum_{j=0}^{n-1}d_K\circ T_K^j$.
For any increasing continuous convex $\Phi$ on $[0,\infty)$, Jensen's
inequality, invariance and bounded convergence give
$$
 \int\Phi(\chi_K)\,dm = \lim_n\int\Phi(g_n^*/n)\,dm
 \le \int\Phi(d_K)\,dm.                                      \tag{2}
$$
In particular for $0\le t<a$,
$$
 m\{\chi_K\ge a\}\le \frac{\int(d_K-t)_+\,dm}{a-t}.          \tag{3}
$$
This also holds with $g_n^*/n$ in place of $\chi_K$ at every $n$.
Controlling the excess above several thresholds is useful because
the mean alone gives very weak estimates far out in the tail.

## 3. Rational data and the surrogate

Here and below, named functions are in the accompanying standalone
`verify_all.py`. The finite construction is specified by this source.
The only inputs are its literal integers. In particular there is no
floating-point metric file.

Use $N=480$, $B=2^{20}$, $H=2^{30}$. On the periodic square grid of
mesh $1/N$, `propose` gives a triple $(a,b,c)$ at each vertex, representing
$$
 P_{ij}=B^{-1}\begin{pmatrix}a&-b\\-b&c\end{pmatrix}.
$$
Interpolate the matrices bilinearly and normalize **after** interpolation.
For reproducibility the search starts from the identity at resolution
120, with 120, 80 and 65 sweeps at resolutions 120, 240 and 480.
`prolong` inserts averages with integer rounding. Each sweep in `relax`
pulls interpolated matrices back by the reflection, combines them with
the swapped copies, rescales and imposes symmetry. Two integer units
are finally added to both diagonal entries. This is a deterministic
way of specifying a witness. No convergence or optimality property of
the search is assumed.

`audit` checks every vertex for positive first diagonal, determinant
at least 1, trace below 360, swap symmetry and $P(-z)=P(z)$.
They extend to the cells. For the determinant, (1) implies
$[A,C]\ge2\sqrt{\det A\det C}$, so
$\sqrt{\det((1-s)A+sC)}\ge(1-s)\sqrt{\det A}+s\sqrt{\det C}$
for $0\le s\le1$. This proves the required bound by convex combination.
The eigenvalues of $\widehat P$ therefore lie between $1/360$ and $360$.

At $x=i/N$, $0\le i\le N/2$, `make_rows` returns integers $u_i,p_i$
within one unit of $HN g(x),Hq(x)$ respectively. Extend by
$g(1-x)=2-g(x)$ and $q(1-x)=q(x)$ and linearly interpolate the scaled
values $u_i/(HN),p_i/H$ to obtain $\tilde g,\tilde q$.
They are approximated independently. The verifier checks the two
seams and strict increase of the position samples.

Here are details of the interval calculation. The identity
$\tau=32\arctan(1/5)-8\arctan(1/239)$ follows from the tangent
addition law (the tangent of $4\arctan(1/5)$ is $120/119$ and
subtracting $\arctan(1/239)$ gives angle $\pi/4$).
Alternating series with 25 terms and the next term enclose $\tau$
strictly between $T=6283185307179586476925/10^{21}$ and $T+10^{-21}$.
At $iT/N$ the degree-39 Taylor polynomials for sine and cosine have
error at most $4^{40}/40!$. Including the argument error gives
$E=4^{40}/40!+10^{-21}$. For the sine quotient the error is also
below $E$, since $T>6$, the sine polynomial has magnitude below 2,
and the reciprocal error is below $10^{-21}/36$. Exact rational
rounding residuals plus $NE$ or $E$ are checked against $1/H$.

Write $\tilde R=(x,\tilde g(x)-v)$ and set
$\tilde d=D(P,J_{\tilde q}^t(P\circ\tilde R)J_{\tilde q})$.
This is a surrogate for a one-step observable. We never iterate it.
The linear interpolation error on an interval of length $1/N$ is
at most $\sup |f''|/(8N^2)$ by the two-node remainder formula.
As $\tau<44/7$,
$$
 N\|g-\tilde g\|_\infty\le\delta_g=\frac{44/7}{8N}+H^{-1},
 \qquad
 \|q-\tilde q\|_\infty\le\delta_q=\frac{(44/7)^2}{8N^2}+H^{-1}. \tag{4}
$$

## 4. Comparing the two observables

For a vertical cell segment parametrized from 0 to 1 let its endpoint
forms be $A,C$ and write $P_s=(1-s)A+sC$. Its speed for $D$ is
$$
 w(s)=\frac{\sqrt{[A,C]^2-4\det A\det C}}{4\det P_s}.
$$
Indeed take both endpoints by a common congruence to $I$ and
$\operatorname{diag}(\lambda,\mu)$. Distances on the segment are
absolute differences of $\tfrac14\log((1-s+s\lambda)/(1-s+s\mu))$,
which is monotone. Differentiation gives the formula, invariant under
the congruence. In particular the integral of speed is exactly $D(A,C)$.

For each cell let $W$ be the maximum of $[A_i,C_j]$ for one bottom
vertex and one top vertex. Bilinearity gives $[A,C]\le W$ for every
vertical segment spanning that cell. By (1),
$4\sinh^2 D(A,C)\le W-2$. Hence
$$
 \int_0^1 w\,ds\le\tfrac12\sqrt{W-2},\qquad
 w^2\le (W^2-4)/16.
$$
In units of grid steps the global speed function $w$ thus has
$$
 \|w\|_1\le U_1=\tfrac12\operatorname{avg}_{cells}\sqrt{W-2},
 \quad \|w\|_2\le U_2=\tfrac14\sqrt{\operatorname{avg}_{cells}(W^2-4)}.
$$
Write $C_1,C_2$ for the mean and root mean square of the vertex
values $c/B$. They bound the respective norms of $P_{22}$ by convexity.

Change the evaluation point in $P$ first and the slope second.
For fixed $x$ the first change is bounded by the integral of $w$
along a vertical translation whose length is at most $\delta_g$ grid
steps. Translation within each column preserves its uniform measure.
For $p=1,2$ the $L^p$ cost is at most $\delta_g\|w\|_p$, by writing
the integral over a fraction from 0 to 1 of the displacement and
using the triangle inequality in $L^p$.

For the second change, $J_{p'}J_p$ is a shear by $p'-p$. At a fixed
form $A$, (1) gives log norm
$\operatorname{arsinh}(|p'-p| A_{22}/(2\sqrt{\det A}))$,
at most $|p'-p|A_{22}/2$ here. Both reflection maps preserve area.
Consequently
$$
 \|d-\tilde d\|_p\le \delta_g U_p+\delta_q C_p/2=:E_p,\quad p=1,2.
                                                               \tag{5}
$$
`errors` uses the integer version $B^2 W$ and rounds roots upward.
It certifies $E_1<0.000324$ and $E_2<0.000463$.
For variation of the true kick, the same argument with displacements
$N|K-1|/6$ and $|K-1|$ gives
$$
 \|d_K-d\|_1\le (NU_1/6+C_1/2)|K-1|.
$$
The coefficient is below 15.593. This estimate uses the single field
computed at unit kick. For instance, $h_m(F_K)<0.1$ throughout
$|K-1|\le0.0011$ by this bound.

## 5. Exact patch integration

### 5.1. Partition and polynomial quantities

By simultaneous inversion symmetry it suffices to average over
$0\le x\le1/2$. In a strip $i\le Nx\le i+1$ write $u=N\tilde g(x)$.
It increases affinely. Split the strip at every integer $u$. In a piece
$k\le u\le k+1$ use two branches
$$
 (b,\sigma)=(k,+1),(k+1,-1),\qquad \alpha=\sigma(u-b).
$$
For $j$ modulo $N$ and $0\le r\le1$ set
$$
 Nv=j+\sigma\alpha r,\qquad
 N(\tilde g-v)=\ell+\sigma\alpha(1-r)\pmod N,\qquad
 \ell=b-j\pmod N.
$$
The first branch covers the fraction $u-k$ from the left of each
vertical cell. The second covers the remaining fraction from the right.
The Jacobian in grid area for coordinates $(Nx,r)$ is $\alpha$.
Degenerate boundary segments have zero area. Swapping $j,\ell$ and
$r,1-r$ exchanges the two argument points. Because $J_{\tilde q}^2=I$,
all quantities integrated below are symmetric under this exchange.
This explains the multiplicity one or two in `integrate`.

For each resulting patch let $\mathbb E$ denote expectation for its
normalized area. Set
$$
 A=P(x,v),\quad C=P(\tilde R(x,v)),\quad Q_*=J_{\tilde q}^t C J_{\tilde q},
 \quad a=\det A,\quad c=\det C,\quad w_0=\sqrt{ac},
$$
$$
 L=-\tfrac14\det(A-Q_*),\qquad V=(a+c)/2,\qquad R_0=(a-c)^2/16.
$$
In particular $L$ can be negative. Formula (1) gives
$$
 \sinh^2\tilde d=\frac{L+(\sqrt a-\sqrt c)^2/4}{w_0}
 \le L+R_0,\qquad
 \rho^2:=\tanh^2\tilde d\ge\frac{L_+}{L_++V}.                 \tag{6}
$$
For the first inequality the numerator is nonnegative, $w_0\ge1$
and $\sqrt a+\sqrt c\ge2$. For the second one use
$\sinh^2\tilde d\ge L_+/V$ since $w_0\le V$.

The only integrals needed are those of $L,L^2,V,V^2,LV,R_0$.
Using a linear horizontal parameter on the piece and $r$ vertically,
$A,C$ have entry degrees at most $(2,1)$. The slope is affine.
Since $4L=[A,Q_*]-a-c$, the degrees of $L$ are at most $(6,2)$.
The six integrands including the weight $\alpha$ therefore have degrees
at most $(13,4)$. The tensor product of the two closed quadrature
rules `WX`, `WY` integrates these polynomials exactly.
`quadtest` checks each monomial up to degrees 13 and 5 by
$$
 (j+1)\sum_{i=0}^n w_i i^j=n^j\sum_{i=0}^n w_i .
$$
The signed weights are applied only to exact polynomials, before
any rounding or inequality.

### 5.2. Integer scaling in the verifier

In `patches`, the integer endpoints of $Hu$ in the strip are
$u_i,u_{i+1}$. Write $D_0=12(u_{i+1}-u_i)$, $M=12H$.
The horizontal node variable `t` is $12Hu$, so `h/D` is
$(t-12u_i)/D_0=Nx-i$, and `a/M` is $\alpha$.
The interpolated slope is $p/Q$, $Q=D_0 H$.
For the vertical nodes $r=0,1/4,1/2,3/4,1$ the common matrix denominator
is $S_0=4BD_0M$. The first point begins at vertical index $j$ and advances
by $\alpha/4$ in direction $\sigma$. The second begins at index
$\ell+\sigma\alpha$ and advances oppositely. In the loop write
$$
 A=S_0^{-1}\begin{pmatrix}x&-y\\-y&z\end{pmatrix},\qquad
 C=S_0^{-1}\begin{pmatrix}X&-Y\\-Y&Z\end{pmatrix}
$$
using local integer variables. Then
$$
 4 S_0^2 Q^2 L=((y+Y)Q-pZ)^2-
 ((x-X)Q^2+p(2QY-pZ))(z-Z),
$$
the expression `nd`. Also `dp,dq` equal $S_0^2 a,S_0^2 c$.
The quadrature denominator for patch expectations is
$\texttt{scale}=(\sum_i w_i^{x} M\alpha_i)\sum_j w_j^y$.
With $d_0=4 S_0^2 Q^2$, $e_0=2 S_0^2$, the six sums
`m,m2,v,v2,mv,r` divided by this denominator and respectively
$d_0,d_0^2,e_0,e_0^2,d_0 e_0,4e_0^2$ are the indicated moments.

The patch area in grid units is the horizontal fraction
$(\texttt{high}-\texttt{low})/(u_{i+1}-u_i)$ times
$\sum_i w_i^x M\alpha_i/(M\sum_i w_i^x)$, stored as `num/den`.
All patches in a strip have the same area denominator.
The exact area sum is checked against $N$ per strip and $N^2/2$
over the half torus.

As an additional cross-check, `reference_patch` independently recomputes
the mass and all six moments at $j=0$ in every branch and piece of strips
0, 1, 57, 120, 198 and 239. It uses direct rational bilinear interpolation
and the mixed expression for $4L$ instead of the scaled determinant.
Exact agreement is required. The general proof uses all patches.

## 6. From patch moments to the theorem

Write $m_1=\mathbb E L$, $m_2=\mathbb E L^2$, $v_2=\mathbb E V^2$,
$e=\mathbb E R_0$, and $A_0=m_2+\sqrt{m_2v_2}$.
All estimates in this section are on a patch until aggregated.

**Mean and second moment.** By (6), Cauchy-Schwarz and concavity,
$$
 \mathbb E\tilde d^2\le m_1+e,\qquad
 \mathbb E\tilde d\le\operatorname{arsinh}\sqrt{m_1+e}.
$$
For $x\ge0$ the verifier uses
$\operatorname{arsinh}x\le x-x^3/(6(1+x^2))$.
Indeed $1-(1+t^2)^{-1/2}\ge t^2/(2(1+x^2))$ on $[0,x]$.

By Cauchy-Schwarz, $\mathbb E[L_+(L_++V)]\le A_0$.
Using (6), $L_+\le\rho\sqrt{L_+(L_++V)}$.
Hence $(m_1)_+^2\le\mathbb E[\rho^2] A_0$.
Also, defining ratios as zero where $L_+=0$,
$$
 \mathbb E[L_+^2/\rho]\le
 \mathbb E[L_+\sqrt{L_+(L_++V)}]\le\sqrt{m_2 A_0}.
$$
Cauchy-Schwarz with factors $\sqrt\rho$ and $L_+/\sqrt\rho$ now gives
$$
 \mathbb E\tilde d\ge\mathbb E\rho\ge
 \frac{(m_1)_+^2}{\sqrt{m_2 A_0}},\qquad
 \tfrac12\mathbb E\rho^2\ge\frac{(m_1)_+^2}{2A_0}.             \tag{7}
$$
Use zero lower bounds at zero denominators. The function
$\tfrac12\tanh^2 x$ is $1/2$-Lipschitz since
$r(1-r^2)\le 2/(3\sqrt3)$ on $[0,1]$.

**Area of large one-step stretch.** For $s=k/100$ in `LEVELS`, put
$Y_s=(1-s^2)L-s^2 V$. If $Y_s>0$, (6) gives $\tilde d\ge\rho>s$.
By Cauchy-Schwarz the area fraction is at least
$(\mathbb E Y_s)_+^2/\mathbb E Y_s^2$, interpreted as zero if needed.
The code uses `a1,a2` for scaled first and second moments.
After aggregation subtract $10^4 E_2^2$ for the exceptional area
$|d-\tilde d|\ge0.01$ to obtain the strict threshold $d>s-0.01$.

**Excess bounds.** For $t=k/100$ in `THRESHOLDS`, set $b=\lfloor Bt\rfloor/B$.
Since $\sinh^2 x\ge x^2+x^4/3$ for $x\ge0$, take $c_0$ and $s_0$
to be $b^2+b^4/3$ and $2b+4b^3/3$ rounded down to units $B^{-2}$
and $B^{-1}$ respectively. Convexity on $x\ge b$ and (6) give
$$
 \mathbb E(\tilde d-t)_+
 \le \frac{\mathbb E(L-c_0)_++e}{s_0}
 \le \frac{m_1-c_0+\sqrt{m_2-2c_0m_1+c_0^2}+2e}{2s_0}.       \tag{8}
$$
Use $u_+=(u+|u|)/2$ for the last step. Also use the mean upper
bound $c_*$ for $\tilde d$ and, when $c_*>2b$, the majorant
$(\tilde d^2+c_*^2)/(2c_*)-b$. It dominates zero and $\tilde d-b$.
The minimum of these expectation bounds is valid on each patch.
To pass to $d$, let $\epsilon=1/200$. Then
$$
 \int(d-t-\epsilon)_+\,dm\le
 \int(\tilde d-t)_+\,dm+E_2^2/(4\epsilon)                    \tag{9}
$$
by $(x-\epsilon)_+\le x^2/(4\epsilon)$.

**Rounding and aggregation.** In `summarize`, `mean,upper` enclose
$m_1$ in units $B^{-2}$, `extra` rounds $e$ up in the same units,
and `second,square_v` round $m_2,v_2$ up in units $B^{-4}$.
In (8) the positive coefficient uses `upper` and the negative
coefficient uses `mean`. Integer square roots for upper bounds use
$\lceil\sqrt n\rceil=1+\lfloor\sqrt{n-1}\rfloor$ for positive $n$,
and zero at zero. Patch outputs are rounded outward to units $1/B$,
with lower bounds negated for summation. Strip totals use exact
area weights and a final upward division. Printed decimals round
outward once more. Comparisons for the theorem use rational values.

For orientation, the verified bounds include
$$
 \int\tilde d\,dm\le0.081340332,\quad
 \int\tilde d^2\,dm\le0.014538302,\quad
 E_1\le0.000323169,\quad E_2\le0.000462699.
$$
Adding (5) and using (2) proves $h_m(F)\le0.081663501$.
The lower bound in (7) after subtracting $E_1$ gives
$\int d\,dm\ge0.077183257$. The squared hyperbolic tangent bound
after subtracting $E_1/2$ is at least $0.006222557$ for its half mean.
Equations (3) and (9), taking the smallest available bound at each
threshold, yield the first table. For example, at $a=0.5$ the excess
above $0.405$ is at most $0.001229593$, to be divided by $0.095$.
The second table follows from the $Y_s$ calculation.
`report` checks all table inequalities. The complete rational calculation
is reproducible from the four-file package.

## 7. A quantitative test for the missing cancellation estimate

This section gives a lower bound with a single unknown dynamical term.
Use $K=1$ and the actual metric $\widehat P$ throughout. For a line in
the tangent plane at $z$, let $\theta$ be its angle in this metric from
the most expanded input axis of $DT(z)$. Use any measurable choice if
$d=0$, where angular terms vanish. Set $r=\tanh d(z)$ and
$$
 C(z,\theta)=-d(z)\cos(2\theta)+\tfrac8{27}r^2\cos(4\theta).
$$
Let $\nu_0$ denote area on the base with uniform angular probability
in the metric at each point. Let $\nu_j$ be the distribution after $j$
iterations of the derivative on lines, including the motion of the
base. Define $C_n=n^{-1}\sum_{j=0}^{n-1}\int C\,d\nu_j$.

**Corollary.** The entropy satisfies
$$
 h_m(F)\ge 0.003687441-\liminf_{n\to\infty} C_n.              \tag{10}
$$
In particular, zero entropy forces $\liminf C_n\ge0.003687441$.
This condition concerns the transported lines. Uniformity is assumed
only at initialization.

To prove it, put $u=\cos(2\theta)$. The one-step log length change for
a vector on this line is
$$
 f(d,u)=\tfrac12\log(\cosh(2d)+u\sinh(2d)).
$$
Differentiating and integrating from zero gives
$$
 f(d,u)-du=(1-u^2)\int_0^d\frac{\tanh(2s)}{1+u\tanh(2s)}\,ds
 \ge (1-u^2)\int_0^r\frac{2v\,dv}{(1+v)^3(1-v)}
 \ge \tfrac{16}{27}(1-u^2)r^2.
$$
Here we bounded the denominator from above by taking $u=1$ inside the integral
and substituted $v=\tanh s$. The maximum of $(1+v)^3(1-v)$ on $[0,1]$
is $27/16$. Since $1-u^2=(1-\cos4\theta)/2$, we obtain
$f\ge (8/27)r^2-C$. Summing the log length changes telescopes.
Each $\nu_j$ projects to $m$, and the total log length gain is at most
$g_n^*$ for each initial unit vector. Thus
$$
 n^{-1}\int g_n^*\,dm\ge \tfrac8{27}\int r^2\,dm-C_n .
$$
Take a subsequence realizing the lower limit of $C_n$ and apply (2)
for the identity function, using the limit there. The constant is
rounded down from the exact lower bound for $(16/27)$ times the half
mean in (7) after error correction.

One can compute $C_n$ without sampling angles. At a terminal point $z$,
let $s_j$ be the log norm of $DT^j(T^{-j}z)$ and $\varphi_j$ the angle
from the present expanding input axis to the most expanded **output**
axis of this past product. When $s_j=0$, including $j=0$, the axis is arbitrary. Replace the two cosines
in $C$ by
$$
 \tanh(s_j)\cos(2\varphi_j),\qquad
 \tanh^2(s_j)\cos(4\varphi_j)
$$
and integrate over $m$ to get $\int C\,d\nu_j$. Indeed in singular
coordinates a uniform initial angle $\psi$ is mapped by the diagonal
singular matrix to an angle whose doubled phase on the unit circle is
$(w+t)/(1+tw)$ for $w=e^{2i\psi}$ and $t=\tanh(s_j)$. This follows
by dividing the complex vector by its conjugate. The averages of this
phase and its square are $t,t^2$, by the convergent geometric series
for $t<1$. Rotation by the output axis gives the stated formula.

**Recurrent expanding cones.** More than $1/9$ of initial points have
the following property. At a set of times of asymptotic frequency
greater than $1/10$ the current point admits an input cone of angular
half-width $\pi/6$ stretched in every direction by a factor above
$e^{0.05}$. Its image has half-width at most
$\arctan(e^{-0.2}/\sqrt3)$ about the expanding output axis.
All angles and lengths here use $\widehat P$.

Indeed on $E=\{d>0.1\}$ take the cone about the expanding input axis.
For its vectors $u\ge1/2$ and the preceding inequality gives
$f(d,u)\ge du>0.05$. The tangent of the angle to the axis is scaled
by $e^{-2d}$ in singular coordinates. By the pointwise ergodic theorem,
for a probability-preserving transformation the forward averages of an
integrable function converge almost everywhere and the limit has the
same integral. Apply this to $T$ and the bounded indicator of $E$.
The limiting visit frequency $p$ has $0\le p\le1$ and
$\int p\,dm=m(E)>0.20$. Since
$\int p\,dm\le0.1+0.9m\{p>0.1\}$, the stated area bound follows.
These cones are selected independently at each visit. There is no
claim that a transported vector stays inside them.

**Open gap.** No upper bound on $\liminf C_n$ strictly below the
constant in (10) is established. Even if (10) gives no positive bound,
the entropy could still be positive. The one-step area estimates permit
cancellation over arbitrarily long products. Neither positivity nor
vanishing of $m\{\chi>0\}$ follows here.

## 8. Scope and reproducibility

Optimization over metrics is an established approach to Lyapunov
exponents. See [A convex optimization approach to the Lyapunov exponents](https://arxiv.org/abs/2307.05400).
The specific reversible grid construction, paired integration, bounds
and angular test above are the proposed contribution. Priority has not been established by a comprehensive literature review. The large-amplitude theorem in
[Positivity of metric entropy of the standard map at large parameters, Theorem 6.2](https://arxiv.org/abs/2611.09361)
uses a plus sine coefficient $k$. Translation in $x$ by half a turn
reverses the sign, so the present magnitude is $k=1/(2\pi)$, outside
its range.

The calculation needs only standard Python integer arithmetic, rational
arithmetic and integer square root. The verifier checks nine corrupted
instances by requiring the expected specific exception, restores all
modified vertices and repeats the field audit before integration.
The mutations cover a displaced knot, two incorrect quadrature rules,
the backward interpolation sign, degeneracy, both symmetries, impossible
moments and the trace cap. The analytic reduction and inequalities are
proved above and are subject to mathematical review. The numerical
checks do not constitute a formal proof of the analytic steps.
