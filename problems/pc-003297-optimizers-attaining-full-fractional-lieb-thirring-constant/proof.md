# Sharp high moments and nonattainment for the fractional Laplacian

**PC-003297 (PC-3297) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

Let $d\ge1$ be an integer, $0<s<1$, $\alpha=2s$, $q=d/\alpha$, $T=|D|^\alpha$ on $\mathbb R^d$, and $p=\gamma+q$. Set

$$
 l_\nu=(2\pi)^{-d}\int_{\mathbb R^d}(1-|\xi|^\alpha)_+^\nu\,d\xi .
$$

**Theorem.** For every such $(d,s)$ and every real $\gamma\ge 1+2C(d,s)$, with the explicit finite constant below,

$$
 L_{\gamma,d,s}=l_\gamma,\qquad
 \operatorname{Tr}(V-T)_+^\gamma < l_\gamma\int V^p
 \quad(0\le V\in L^p,\ V\ne0).
 \tag{1}
$$

Equations (22)–(25) give a two-sided deficit estimate, a criterion for maximizing sequences and a quantitative gap at every finite rank. In particular this rules out an optimizer even with infinitely many bound states. For example $d=1$, $s=1/2$, $\gamma\ge10^{88}$ suffices. The size of the bound reflects the estimates used here. No claim about the smallest possible exponent is intended.

Use the following constants throughout, with $n=\lceil(d+1)/\alpha\rceil$,

$$
\begin{aligned}
 N&=d+2,\quad L=N+1,\quad k=2L+4,\quad m=4k,\\
 U&=2^d\left(1+d\,n!+(3N)^2(8N)^N+
              \frac{6N!\,32^N d\,4^N}{2-\alpha}\right),\\
 B&=\frac{1296\cdot128^d}{s(1-s)}\,U,\qquad
 A=2(2m)^{\lceil q\rceil},\\
 E&=(2k)^k k^2 8^k(m+k)^k(k+5)^2,\\
 C&=A(1+B)^2\,2^{k+1}E .
\end{aligned}
\tag{2}
$$

**Idea.** Raise a cap $b$ on $V$. On the level set where more potential is being added, the required comparison is a diagonal bound for a Riesz mean of the nonnegative operator $T+(b-V)_+$. After scaling, its multiplier is close to a heat multiplier. Absolute approximation loses sharpness. We prove that the error in the *difference* of free and perturbed diagonals is at most $C/(\gamma-1)$ times the heat kernel difference. The crucial input is the polynomial spatial tail of the free stable kernel. It controls the kernel of an oscillatory function of the free heat operator. No regularity or smallness of the killing potential enters this comparison.

## 2. Free and perturbed kernels

Write $P_t=e^{-tT}$, $Q_t=e^{-t(T+W)}$, with an arbitrary bounded measurable $W\ge0$. Denote their kernels by $p_t(x-y)$ and $q_t^W(x,y)$. Use $P=P_1$, $Q=Q_1$ and $K_t=P_t-Q_t$, $K=K_1$. Inequalities between kernels below are pointwise. We never require positive semidefiniteness of $K$.

We give the kernel estimates to fix all constants. The free kernel is a mixture of Gaussian densities. Indeed, take the sum $Y$ of the points of a Poisson process on $(0,\infty)$ of intensity $c u^{-1-s}du$, $c=s/\Gamma(1-s)$. There are almost surely finitely many points above one and the expected sum below one is finite. The elementary Poisson Laplace formula on finite intervals, followed by monotone convergence of the exponent and integration by parts, gives
$\mathbb E e^{-vY}=\exp(-c\int_0^\infty(1-e^{-vu})u^{-1-s}\,du)=e^{-v^s}$.
Thus

$$
 p_1(x)=\mathbb E[(4\pi Y)^{-d/2}e^{-|x|^2/(4Y)}],
 \qquad p_t(x)=t^{-q}p_1(t^{-1/\alpha}x).
$$

Fourier inversion is justified by integrability of $e^{-|\xi|^\alpha}$, also giving finiteness of the mixture at zero by Tonelli. The density is radial nonincreasing and strictly positive. Hence

$$
 p_t(x)\le (u/t)^q p_u(x)\qquad (0<t\le u).
 \tag{3}
$$

For $R=\max(1,|x|^2)$, the bounds $s(1-s)/2\le c\le3s(1-s)$ follow by splitting the gamma integral at one. The chance of just one point above $R$, located in $[R,2R]$, is at least $e^{-3} c R^{-s}/4$. Independently, the points below $R$ have expected sum at most $3R$, hence sum at most $6R$ with probability at least $1/2$. On the intersection, $R\le Y\le8R$. Using $e<3$ and $\pi<4$ gives

$$
 p_1(x)\ge \frac{s(1-s)}{1296\cdot128^d}
             \max(1,|x|)^{-d-\alpha}.
 \tag{4}
$$

For $M=\|W\|_\infty$, expand $Q_t$ by the bounded perturbation series about $T+M$ with insertions $M-W$. The order $j$ kernel lies between zero and $e^{-Mt}(Mt)^j p_t(x-y)/j!$ by convolution. In particular

$$
 e^{-Mt}p_t(x-y)\le q_t^W(x,y)\le p_t(x-y).
 \tag{5}
$$

These kernels are jointly continuous in the spatial variables at fixed positive time. For fixed positive time slices, translate the outer free factors in $L^1$ and use boundedness of the opposite end factor. The convolution majorant before time integration is $M^j p_t(0)$, giving continuity after integration and summation. Rows are $L^2$-continuous by (5), local dominated convergence and the uniform $L^2$ tails of translates over compact sets. Kernel products at positive times therefore hold everywhere. The identity
$K_t=\int_0^t Q_r W P_{t-r}\,dr$
also holds pointwise by the same bounds. Consequently $K_t(x,x)>0$ at every $x$ if $W$ is nonzero on a set of positive measure.

### Free oscillations

For all real $a$, write $e^{iaP}=I+S_a$. We claim that its convolution remainder satisfies

$$
 |S_a(x)|\le B(1+|a|)^L p_1(x).
 \tag{6}
$$

The multiplier $f(\xi)=\exp(ia e^{-|\xi|^\alpha})-1$ has modulus at most $|a|e^{-|\xi|^\alpha}$. Its $L^1$ norm is bounded by $|a|2^d(1+d\,n!)$ using the unit ball volume bound $2^d$ and $e^{-r^\alpha}\le n! r^{-\alpha n}$ for $r\ge1$.

For any unit direction $v$ and $r=|\xi|>0$ we have

$$
 |\partial_v^N f(\xi)|\le 6 N! 32^N (1+|a|)^{N+1} r^{\alpha-N}.
 \tag{7}
$$

Indeed for $|w|\le r/[32(1+|a|)]$, put $z=(r^2+2w\xi\cdot v+w^2)^s$ with the branch positive at zero displacement. The relative change inside the power is at most $(2/32+1/32^2)/(1+|a|)$. The derivative of $(1+u)^s$ on $|u|\le1/2$ has modulus at most two. Hence $|z-r^\alpha|\le r^\alpha/[4(1+|a|)]$, $\Re z\ge3r^\alpha/4$, and $|a\Im e^{-z}|\le r^\alpha e^{-3r^\alpha/4}/4\le1$. Since $|e^{-z}-1|\le |z|$, integrating the exponential along a line segment yields $|\exp(ia e^{-z})-\exp(ia)|\le6|a|r^\alpha$. Cauchy's derivative estimate after subtracting the constant gives (7).

When $|x|\ge1$ use the order $N$ forward difference of $f$ with step $hv$, $h=\pi/|x|$, $v=x/|x|$. In inverse Fourier transformation at $x$ this multiplies by a number of modulus $2^N$. On $r\le 2Nh$ subtract $f(0)$ in each term. After dividing by $2^N$ the integral in absolute value is at most
$2^d(2Nh)^d |a|(3Nh)^\alpha$.
On $r>2Nh$ all points of the difference integral have radius at least $r/2$. By (7), after division by $2^N$ the bound is

$$
 6N!32^N(1+|a|)^L h^N d\,2^d
 \frac{(2Nh)^{\alpha-2}}{2-\alpha}.
$$

Here the difference integral uses $N$ integrations over $[0,h]$. In both estimates we dropped $(2\pi)^{-d}\le1$. Since $h^N(2Nh)^{\alpha-2}\le h^{d+\alpha}$ and $\pi^{d+\alpha}\le4^N$, the two bounds sum to at most $U(1+|a|)^L |x|^{-d-\alpha}$. Together with the $L^1$ bound near zero and (4) this proves (6). The strict restriction $\alpha<2$ is essential to these estimates.

## 3. Controlling a difference of functional calculi by heat loss

Fix $x$ and let $D_m(x)=(P_m-Q_m)(x,x)$. For $t>0$, $u\ge1/2$, $t+u\le m$, telescoping and (3) give

$$
 (K_t P_u)(x,x)\le (2m)^q D_m(x).
 \tag{8}
$$

In fact $K_t P_{m-t}\le K_m$ since the other summand is $Q_t K_{m-t}$. Likewise $Q_l K P_{m-l-1}\le K_m$ for $0<l<m-1$ by splitting the time into $l,1,m-l-1$ in that order.

For nonnegative integers $i,j$ with $i+j+1\le m$ we get

$$
 (P^i K P^j)(x,x)\le A D_m(x).
 \tag{9}
$$

For $i=j=0$, use $K=K_{1/2}P_{1/2}+Q_{1/2}K_{1/2}$ and (5), then symmetry and (8). If just one index vanishes use (8) and symmetry. For $i,j>0$ bound the product by $Q_i K P_j+K_i P_{j+1}$, using $K\le P$ in the second term. The first term is bounded on the diagonal by $(2m)^q D_m$ using (3) and the three-time splitting, and (8) applies to the second. This proves (9).

We now show, with the identity parts canceled, that

$$
 \left|(e^{iaP}-e^{iaQ})(x,x)\right|
 \le A(1+B)^2(1+|a|)^{2L+2} D_m(x).
 \tag{10}
$$

Put $F_u=e^{iuP}$, $G_u=e^{iuQ}$. For $a\ge0$ the bounded-operator Duhamel formula applied twice gives

$$
 F_a-G_a=
 i\int_0^a F_{a-t} K F_t\,dt
 +\int_0^a\int_0^t F_{a-t} K G_{t-r} K F_r\,dr\,dt .
 \tag{11}
$$

Indeed, start from $i\int_0^a F_{a-t}K G_t\,dt$ and substitute $G_t=F_t-i\int_0^t G_{t-r} K F_r\,dr$. This places the perturbed unitary between the two copies of $K$.

For the first integral the kernel of each outer factor is dominated in absolute value by $I+bP$ as a measure, $b=B(1+a)^L$, by (6). Thus the integrand on the diagonal is bounded by $(1+b)^2 A D_m(x)$ by (9). For the second use unitarity of the middle factor. Each of the two outer vectors, for example $K F_r\delta_x$, has squared $L^2$ norm at most

$$
 ((I+bP)K^2(I+bP))(x,x)
 \le ((I+bP)P K(I+bP))(x,x)
 \le (1+b)^2 A D_m(x).
$$

The middle inequality uses only nonnegative kernels and $K\le P$. The largest total time required by (9) here is four. The notation with $\delta_x$ means evaluation of continuous kernel columns. All first integrands have continuous kernels by expansion with $S_u$, and all second integrands do by the $L^2$ continuity of the outer columns. For example $K F_r\delta_x=K(\cdot,x)+K S_r(\cdot-x)$ in $L^2$. Integrating costs $a+a^2/2\le(1+a)^2$. Negative $a$ follow by conjugation. This proves (10). These bounds also justify taking diagonals after Fourier integration. More explicitly, for general $(x,y)$ the first integrands are bounded by the kernel of $(I+bP)P(I+bP)$, bounded by $(1+b)^2p_1(0)$. The second integrands have the same polynomial growth by the outer norm estimates, since $D_m\le p_m(0)$.

## 4. A finite Riesz power

For real $\beta\ge4k$ define on $[0,1]$

$$
 h_\beta(y)=(1+(m/\beta)\log y)_+^\beta,\qquad
 g(y)=h_\beta(y)-y^m,\qquad h_\beta(0)=0.
$$

We construct an extension of $g$ supported in $[0,2]$ with

$$
 \|g\|_\infty,\ \|g^{(k)}\|_\infty\le E/\beta
 \tag{12}
$$

where the derivative is weak. Put $t=-m\log y$ and $f_\beta(t)=(1-t/\beta)_+^\beta$. For $0\le j\le k$,

$$
 |f_\beta^{(j)}(t)-(-1)^j e^{-t}|
 \le \frac{e^{-3t/4}}{\beta}
        [k^2+(k+4)t+t^2],\qquad t\ge0 .
 \tag{13}
$$

Indeed the unsigned derivative is $(1-t/\beta)_+^{\beta-j}$ times $\prod_{i=0}^{j-1}(1-i/\beta)$, which as a prefactor lies between $1-k^2/\beta$ and one. Both exponential terms are bounded by $e^{-3t/4}$. For $t\le\beta/2$ the difference of the exponents $(\beta-j)\log(1-t/\beta)$ and $-t$ has modulus at most $(kt+t^2)/\beta$ by the logarithm series. For $t\ge\beta/2$ use $2\le4t/\beta$.

For a function of $t$ the operator $y^j\partial_y^j$ is $\prod_{i=0}^{j-1}(-m\partial_t-i)$. Its coefficient sum in absolute value is at most $(m+k)^k$. Since $y^{-j}\le e^{t/4}$, (13) and $\sup_{t\ge0}t^i e^{-t/2}\le2^i i!$ give
$\|g^{(j)}\|_{L^\infty(0,1)}\le M_0/\beta$ for $j\le k$, where $M_0=(m+k)^k(k+5)^2$. Extend by zero on the left. On $y=1+u$, $0\le u\le1$, use $(1-u)^k$ times the polynomial of degrees $0$ through $k-1$ obtained by truncating

$$
 (1-u)^{-k}\sum_{j=0}^{k-1} g^{(j)}(1)u^j/j!.
$$

Continue by zero on the right. Derivatives through order $k-1$ match. The full extension polynomial has coefficient sum in absolute value at most $2^k k^2 4^k M_0/\beta$ by the binomial formula. Its degree is at most $2k-1$, so differentiation $k$ times costs at most $(2k)^k$. This proves (12).

With $\widehat g(a)=\int e^{-iay}g(y)\,dy$, integration by parts gives $|\widehat g(a)|\le(2E/\beta)\min(1,|a|^{-k})$. Splitting at $|a|=1$ and using $2L+2=k-2$ gives

$$
 (2\pi)^{-1}\int |\widehat g(a)|(1+|a|)^{2L+2}\,da
 \le 2^{k+1} E/\beta.
 \tag{14}
$$

Fourier inversion in the bounded functional calculus and (10) now give

$$
 \left|[h_\beta(P)-h_\beta(Q)](x,x)-D_m(x)\right|
 \le (C/\beta)D_m(x).
 \tag{15}
$$

For clarity, $h_\beta(Q)=Q R Q$ with $R$ the bounded nonnegative function $h_\beta(y)/y^2$ of $Q$, set to zero at zero. It has continuous kernel by the row property in Section 2. For measurable $S$ of finite measure the localized trace equals the integral of its diagonal on $S$, by taking the squared Hilbert–Schmidt norm of $R^{1/2} Q\mathbf1_S$. The same applies to $P$. Thus operator equality in Fourier inversion identifies the continuous kernels everywhere, by testing against compactly supported functions and using (10)–(14) with the off-diagonal bound following (11).

### Scaling the comparison

Apply (15) with heat time $\tau>0$ in place of one, so that $P,Q$ are replaced by $P_\tau,Q_\tau$ and $D_m$ by $K_{m\tau}(x,x)$. This follows by $x=\tau^{1/\alpha}z$, which changes $\tau(T+W)$ to $T+\tau W(\tau^{1/\alpha}\cdot)$ and gives the same diagonal Jacobian on both sides. Take $b>0$, $\tau=\beta/(mb)$, $W_b=(b-V)_+$, and $V_b=\min(V,b)$ for $V\ge0$. Then

$$
 b^\beta h_\beta(Q_\tau)=(V_b-T)_+^\beta,\qquad
 b^\beta h_\beta(P_\tau)(x,x)= l_\beta b^{\beta+q}.
$$

If $\rho_b$ denotes the diagonal of the first operator and

$$
 D_b^V(x)=p_{\beta/b}(0)-q_{\beta/b}^{W_b}(x,x),
$$

we have proved

$$
 (1-C/\beta)b^\beta D_b^V(x)
 \ \le\ l_\beta b^{\beta+q}-\rho_b(x)
 \ \le\ (1+C/\beta)b^\beta D_b^V(x).
 \tag{16}
$$

Only boundedness of $W_b$ was needed. The function $D_b^V(x)$ is measurable in $(b,x)$, for example by the kernel series in Section 2 after rescaling its time simplices to unit size.

## 5. Integration over the cap

Let $\beta=\gamma-1\ge2C$, so $\beta\ge4k$. Write $H(b)=V_b-T$ and

$$
 F(b)=\operatorname{Tr}H(b)_+^\gamma,\qquad
 F_J(b)=\sum_{j=1}^J(\lambda_j^\downarrow(H(b))_+)^\gamma ,
$$

where the positive levels $\lambda_j(b)=\lambda_j^\downarrow(H(b))$ are in decreasing order, filled with zero. For the positive levels take corresponding orthonormal eigenvectors $u_j(b)$. We use the form and essential spectrum facts from the problem. They also follow by Hölder and the Sobolev embedding $H^s\subset L^{2p/(p-1)}$ since $p>\max(q,1)$, approximation of $V$ in $L^p$ by bounded compactly supported functions, local Rellich compactness and the compact form perturbation theorem. In particular the top essential level is zero.

For $0\le a<b$, min–max and convexity give

$$
 0\le F_J(b)-F_J(a)
 \le \gamma\sum_{j\le J,\,\lambda_j(b)>0}
     \lambda_j(b)^\beta
     \langle u_j(b),(V_b-V_a)u_j(b)\rangle .
 \tag{17}
$$

Indeed use the displayed eigenvectors at $b$ as test vectors at $a$. The sum of their positive-part powered expectations at $a$ is at most $F_J(a)$ by scalar Jensen in the spectral measure and the largest-$J$ eigenvalue bound for $H(a)_+^\gamma$. Take the scalar tangent inequality for $t_+^\gamma$ at the positive eigenvalues at $b$. The same argument at $a$, testing at $b$, bounds the increment from below with the corresponding eigenvectors and weights at $a$.

Each $F_J$ is locally Lipschitz including zero, since the change of each level is bounded by $b-a$. For $a>0$ the sum in (17) is bounded above, including the prefactor, by

$$
 \gamma(b-a)\int_{\{V>a\}}\rho_b(x)\,dx .
 \tag{18}
$$

This uses $0\le V_b-V_a\le(b-a)\mathbf1_{\{V>a\}}$ and the localized trace formula. For fixed $b>0$ the left derivative estimate obtained as $a\uparrow b$ gives at differentiability points

$$
 F_J'(b)\le \gamma l_\beta b^{\beta+q}|\{V\ge b\}|
 \tag{19}
$$

by (16). This majorant is integrable even down to zero and up to infinity, with integral $l_\gamma\int V^p$ by layer integration and

$$
 \gamma l_{\gamma-1}=(\gamma+q)l_\gamma.
 \tag{20}
$$

Identity (20) follows by differentiating the scaled free phase integral at unit height. Integrate (19) from zero, then let $J\to\infty$. This proves finiteness of $F$ and $F(0+)=0$, with no a priori trace summability required.

By (18) the full $F$ is locally Lipschitz on $(0,\infty)$. At a differentiability point $b$ its left difference quotients have limit at most $\gamma\int_{\{V\ge b\}}\rho_b$. The right ones have limit at least $\gamma\int_{\{V>b\}}\rho_b$ by the lower tangent inequality with vectors at $b$, summing by monotone convergence and taking the limit using $0\le (V_{b+h}-V_b)/h\le\mathbf1_{\{V>b\}}$. The two sets agree up to a null set for all but countably many $b>0$. Thus

$$
 F'(b)=\gamma\int_{\{V>b\}}\rho_b(x)\,dx
 \quad\text{for almost every }b>0 .
 \tag{21}
$$

As $b\uparrow\infty$, each level converges to its full-potential value. In fact the capped level is bounded above by the full one and one may test on any finite span of full positive eigenvectors, where form convergence is uniform on the unit sphere by Hölder and $\|V_b-V\|_p\to0$. Monotone convergence of the sums now gives $F(\infty)=\operatorname{Tr}(V-T)_+^\gamma$.

Combining (16), (20), (21) and the endpoint limits gives our quantitative formula. Put

$$
 \mathcal H_\beta(V)
   =\gamma\int_0^\infty b^\beta
          \int_{\{V>b\}} D_b^V(x)\,dx\,db .
$$

Then

$$
 (1-C/\beta)\mathcal H_\beta(V)
 \le l_\gamma\int V^p-\operatorname{Tr}(V-T)_+^\gamma
 \le (1+C/\beta)\mathcal H_\beta(V).
 \tag{22}
$$

The heat integral is finite also directly from $D_b^V\le p_{\beta/b}(0)=(b/\beta)^q p_1(0)$. For every $b>0$, $W_b$ is nonzero on a set of positive measure because $V\in L^p$ on an infinite-volume space. Section 2 gives $D_b^V(x)>0$ everywhere. For $V\ne0$, $|\{V>b\}|>0$ for an interval of positive heights, so (22) is strictly positive on its left since $1-C/\beta\ge1/2$.

## 6. Sharpness

Use $V=\mathbf1_{(0,R)^d}$ and the orthonormal Dirichlet sine products in this cube, extended by zero. For the vector indexed by $j\in\{1,2,\ldots\}^d$, the expectation of $T$ is at most $(\pi |j|/R)^{2s}$ by concavity of $t^s$ in the free Laplacian spectral measure and the Dirichlet gradient energy. Spectral Jensen for the convex function $t_+^\gamma$ yields

$$
 R^{-d}\operatorname{Tr}(V-T)_+^\gamma
 \ge R^{-d}\sum_j(1-(\pi|j|/R)^\alpha)_+^\gamma
 \longrightarrow l_\gamma
$$

for the sum on the right, by Riemann integration over the positive orthant. This proves sharpness and completes (1).

## 7. Consequences for maximizing sequences and finite ranks

Here $\beta,\gamma$ stay fixed in the range of (1). The next integral uses only $V$ and the free heat kernel. Set

$$
 J_t(z)=\int_0^t p_r(z)p_{t-r}(z)\,dr,\qquad
 \mathcal E(V)=\gamma\int_0^\infty b^\beta
 \iint_{\{V(y)<b<V(x)\}}(b-V(y))J_{\beta/b}(x-y)\,dy\,dx\,db .
$$

All integrands are nonnegative. The convolution identity gives $\int J_t=t p_t(0)$, allowing a possible singularity at the origin. In the Duhamel formula for $K_{\beta/b}$ use (5) with $M\le b$. This gives

$$
 e^{-\beta}\mathcal E(V)\le\mathcal H_\beta(V)\le\mathcal E(V).
 \tag{23}
$$

Thus at normalization $\int V^p=1$, vanishing of $\mathcal E$ along a sequence is necessary and sufficient for that sequence to be maximizing.

More quantitatively, put $\eta=\gamma(1+2\alpha/d)$. There exists $c_*>0$ depending only on $d,s,\gamma$ such that at this normalization

$$
 l_\gamma-\operatorname{Tr}(V-T)_+^\gamma
 \ge c_*\int V^p\min(1,V^\eta).
 \tag{24}
$$

To prove this, let $\omega_d$ be the unit ball volume, $R_0=\max(1,(2^{p+1}/\omega_d)^{1/d})$, $R_b=R_0\max(1,b^{-\gamma/d})$. For every $x$, at least half of the ball $|x-y|<R_b b^{-1/\alpha}$ has $V(y)\le b/2$, since $|\{V>b/2\}|\le2^p b^{-p}$. For $t=\beta/b$ and $t/3\le r\le2t/3$, both $p_r(x-y)$ and $p_{t-r}(x-y)$ are bounded below there by $c b^q R_b^{-d-\alpha}$ by (4) and scaling. Here and below $c$ denotes a positive constant depending only on $d,s,\gamma$ and may decrease. Restrict the integral for $D_b^V(x)$ from Section 2 to these times and this low-potential portion of the ball. By (5),

$$
 D_b^V(x)\ge c\,e^{-\beta}(t/3)(b/2)
                  b^{2q}R_b^{-2d-2\alpha} R_b^d b^{-q}
           \ge c\, b^q\min(1,b^\eta).
$$

Equation (24) follows from (22) by integrating just $V(x)/2<b<V(x)$ wherever $V(x)>0$. In particular for normalized maximizing sequences $V_n$ the mass $\int_{\{V_n>\delta\}}V_n^p$ tends to zero at every fixed $\delta>0$. Hence $\sup_{|S|\le M}\int_S V_n^p\to0$ for each finite $M$, by bounding the remaining part by $M\delta^p$ and then sending $\delta$ to zero.

The finite-rank gap obeys the following power bound with a parameter-dependent constant.

$$
 l_\gamma-L_{\gamma,d,s}^{(J)}
 \ge c\, J^{-(1+2\alpha/d)},\qquad J\ge1 .
 \tag{25}
$$

Indeed the ratio is invariant under $V(x)\mapsto a V(a^{1/\alpha}x)$, which multiplies both numerator and denominator by $a^\gamma$, so assume the same unit normalization. Write $S_J(V)$ for the first $J$ terms in the full trace. If $S_J(V)<l_\gamma/2$ the bound follows immediately. Otherwise set $\delta^\gamma=l_\gamma/(2^{\gamma+1}J)$. Since $V\le \delta+V\mathbf1_{\{V>\delta\}}$, min–max bounds each positive level by $\delta$ plus the corresponding zero-padded level for $V\mathbf1_{\{V>\delta\}}$. Scalar convexity and (1) give

$$
 l_\gamma/2\le S_J(V)
 \le 2^{\gamma-1}\left(J\delta^\gamma+
           l_\gamma\int_{\{V>\delta\}}V^p\right).
$$

Consequently $\int_{\{V>\delta\}}V^p\ge2^{-\gamma-1}$. Use (24) and $\min(1,\delta^\eta)\ge c J^{-\eta/\gamma}$, then take the supremum. This proves (25) without assuming existence of a finite-rank optimizer.

## 8. Scope and prior work

The result concerns the unrestricted trace. It uses neither a finite-rank approximation with a presumed compact limit nor any strict binding theorem. The following links locate its relation to previous work.

- The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003297/) and the [finite-rank study, Theorems 1.1 and 1.5 and Remark 1.6](https://arxiv.org/pdf/2610.21716) give the finite-rank context. In the range of (1), (22) also excludes infinite-rank equality.
- The [survey, Section 5.3](https://arxiv.org/pdf/2007.09326) raises high-moment semiclassical sharpness for powers of the Laplacian. Equation (1) gives an affirmative answer for $0<s<1$. The [related public tracker submission on PC-2809](https://github.com/OpenRSI-Foundation/physics-commons/issues/2805) reports bounds and leaves general high-moment sharpness open. None of these sources is used for the new estimates.

**Open boundary.** For each $(d,s)$ this argument leaves the attainment question below $1+2C(d,s)$ unresolved, within the admissible range. It proves no existence case and does not fulfill the separate Lean milestone asking for one. It makes no assertion for powers $s>1$. The accompanying arithmetic checks cover explicit inequalities and identities, while the analytic proof above requires mathematical review.
