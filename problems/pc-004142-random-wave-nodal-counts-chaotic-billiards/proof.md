# A critical point bound for the random plane wave and a sign criterion for billiards

**PC-4142 (PC-004142) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and scope

Let $F$ be the real centered Gaussian plane wave with covariance $J_0(|x-y|)$, let $c$ be the limiting intensity of entire nodal domains in squares and put $\rho_*=4\pi c$. Write $j=j_{0,1}$ and $R=j_{1,1}$ for first positive Bessel zeros. All wavelengths below are expressed in coordinates rescaled by the wavenumber, so the differential equation is $(\Delta+1)f=0$.

**Theorem A.** With no billiard hypothesis,
$$
             0.026283 < \rho_* \le \frac{1}{\pi\sqrt{2}} .
$$
In fact the lower bound counts only domains certified by a critical point and a zero-free circle at distance $R$. The deterministic certificate works in every billiard on disks compactly inside it. The lower bound exceeds 189 times the explicit bound in [Ingremeau and Rivera, Theorem 1.1](https://arxiv.org/pdf/1803.02228). Their normalization in (1) is the one used here. It also more than doubles the $0.011$ bound of [Titov on PC-11717, Theorem 1](https://github.com/DTitovAI/physics-commons-research/blob/7e5015b01b909ce5537fa80f7b6c2948a5163033/pc-11717-marked-circles/proof.md). That work uses a difference-set bound on the area of admissible centers and Poisson weights on angular energies. Here the special radius permits direct counting of critical centers with multiplicity one, and the weight is an indicator of a quadratic cone. We make no claim that a search for other bounds is exhaustive.

**Theorem B.** Let $\Omega$ be any bounded connected Lipschitz planar domain, of area $A$. Take any real orthonormal Dirichlet eigenbasis, including multiplicities, and sample an index $i$ uniformly from $k_i^2\in[E,(1+g)E]$ for fixed $g>0$. Write
$$
           \rho_i=\frac{4\pi\,\#\{\text{nodal domains of }u_i\}}{A k_i^2}.
$$
The following test uses only signs, pooled over this window and a uniform point in $\Omega$. Fix **one** length $0<\ell\le 1/2$. In the rescaled coordinates centered on that point, observe the following vertical segments.

* At horizontal coordinate zero test for opposite signs at heights $\pm\ell/2$. Retain only outcomes with opposite signs, without renormalizing their probabilities.
* For each $n=1,\ldots,m$ use the same heights at horizontal coordinate $x_n=\ell/(n+1)$. If the signs agree, record a blank. Otherwise bisect $n$ times, keeping the half with opposite endpoint signs at each step. Record only the final interval index. Thus a column uses at most $n+2$ sign queries and no absolute sign is recorded.

The axes can be fixed, or independently rotated together by a uniform angle at each root. Use the same convention throughout. If the ball of radius $\ell/k_i$ about the point is not inside the billiard, discard the observation. Zero evaluations have probability zero. Let $q_E(w)$ be the resulting **unconditional** probability of each retained finite word $w$ and $p(w)$ its probability for $F$. Each $p(w)$ is specified independently of nodal counts by a finite multivariate Gaussian integral. List all positions $y_a$ that can occur in the finite binary searches, take the covariance matrix $(J_0(|y_a-y_b|))_{ab}$ and sum over the sign orthants producing $w$. Define
$$
 b=\inf_{m,w:\ p(w)>0}\liminf_{E\to\infty}\frac{q_E(w)}{p(w)},\qquad
 D=\sup_m\limsup_{E\to\infty}\sum_{|w|=m}(p(w)-q_E(w))_+ .
$$
Here the word length counts columns after the initial test. Then $0\le b\le1$ and
$$
\begin{split}
 1-b &\le \min\{1,125D/(2\ell)\},\\
 \limsup_{E\to\infty}\mathbb E_i|\rho_i-\rho_*|
 &\le \max\{\rho_*,4/j^2-\rho_*\}\,(1-b)
 \le 0.666\,(1-b).
\end{split}                                                    \tag{1}
$$
Thus one-sided lower bounds $\liminf_E q_E(w)\ge p(w)$ for these words at just **one** fixed $g>0$ imply the proposed point mass for **all** fixed relative window widths, including convergence of all positive moments. Conversely, failure of concentration forces a deficit on a fixed finite word at **every** choice of $\ell$. Section 8 identifies $b$ exactly as the infimum of the random-wave masses of subsequential limits of the pooled fields modulo nonzero scale. No eigenfunction-by-eigenfunction Gaussian assumption or boundary nodal-length estimate enters (1).

The original question still requires a dynamical input. We do not establish the sign inequalities for a chaotic billiard. They are a strong infinite family of finite-dimensional conditions. The theorem also does not assert that convergence of counts forces those inequalities.

## 2. A disk lemma that prevents overcounting

Call a point good if the closed disk of radius $R$ is available, its center is critical, and the circle contains no zero. We prove that a good point is the unique maximizer of $|f|$ in its nodal domain.

Translate the point to zero. The circle average equals $f(0)J_0(R)$, with $J_0(R)<0$. Rescale so $f(0)=1$. Thus $f<0$ on the circle, and the central domain is compactly contained in the disk. Put
$$
   d\mu(\theta)=\frac{f(R,\theta)}{J_0(R)}\,\frac{d\theta}{2\pi}.
$$
This is a probability with vanishing first trigonometric moment since $J_1(R)=0$. The gradient condition kills the first angular harmonic throughout the disk. All higher denominators $J_n(R)$ are positive by strict increase of the first positive zero with order (also immediate from the radial Rayleigh quotient). The regular Fourier–Bessel expansion gives, in any direction $\phi$ and for $0<r<R$,
$$
 f(r,\phi)=J_0(r)+2J_0(R)\int H_r(\cos(\theta-\phi))\,d\mu(\theta),\qquad
 H_r(z)=\sum_{n\ge2}\frac{J_n(r)}{J_n(R)}T_n(z),
$$
where $T_n(\cos t)=\cos(nt)$. The Bessel series gives geometric decay of the ratios on each smaller disk, allowing termwise differentiation.

**Convexity.** $H_r''\ge0$ on $[-1,1]$. Indeed $T_n''=2n C_{n-2}^{2}$ with the usual Gegenbauer normalization. In dimension six, prescribe the positive boundary data on the sphere of radius $R$
$$
 \frac{1-\eta^2}{(1-2\eta z+\eta^2)^3}
   =\sum_{m\ge0}\frac{m+2}{2}\eta^m C_m^2(z),\qquad 0<\eta<1 ,
$$
where $z$ is cosine with a fixed axis. The identity follows by differentiating the generating function. Extend by $(\Delta+1)v_\eta=0$. Its degree $m$ term acquires the radial multiplier $(R/r)^2 J_{m+2}(r)/J_{m+2}(R)$ by separation of variables. The first Dirichlet eigenvalue in this six-dimensional ball is $j_{2,1}^2/R^2>1$, so testing with the negative part gives $v_\eta\ge0$. Taking $\eta\uparrow1$ at fixed $r$ proves the assertion since $H_r''=4(r/R)^2\lim v_\eta$.

Jensen's inequality now gives $f(r,\phi)\le J_0(r)+2J_0(R)H_r(0)$. The positive ratios $a_n=J_n(r)/J_n(R)$ decrease with $n\ge2$. In fact for $v=J_{n+1}$ and $u=J_n$,
$$
 [s(uv'-vu')]'=(2n+1)uv/s>0
$$
on $(0,R]$, with zero initial flux. Thus $v/u$ increases. Consequently $H_r(0)=-a_2+a_4-a_6+\cdots\ge-a_2$. As $J_2(R)=-J_0(R)$,
$$
             f(r,\phi)\le J_0(r)+2J_2(r)<1 .
$$
The last function starts at one and has derivative $-J_3(r)<0$. This proves uniqueness and injects good points into domains, even if those domains have additional critical points.

When zero is a regular value there is **exactly one** nodal loop in this disk. Two compactly contained domains would give a two-dimensional space of Dirichlet test functions of Rayleigh quotient one by extension by zero. A nonzero combination orthogonal to the first disk eigenfunction would attain the second eigenvalue $j_{1,1}^2/R^2=1$ and hence be an eigenfunction. It vanishes on a boundary collar, a contradiction. The zero set in the disk is a compact regular one-manifold, and each loop gives a distinct interior domain, by taking the component immediately inside it. In particular the central domain has a single analytic Jordan boundary.

## 3. Counting good points in the Gaussian wave

We use the elementary form of marked Kac–Rice. For a smooth Gaussian vector process $Z$ of the same dimension as its parameter, with invertible value covariance, the expected sum of nonnegative marks at zeros has density
$$
 p_{Z(x)}(0)\,\mathbb E[|\det DZ(x)|\,\mathrm{mark}\mid Z(x)=0].
$$
For clarity, locally regress the entire Gaussian field on a standard vector $G$ obtained by whitening $Z(x_0)$. Then $Z(x)=B(x)G+h(x)$, with $B$ invertible locally and residual independent of $G$. Conditional on the residual, apply the area formula to $x\mapsto-B(x)^{-1}h(x)$ with the Gaussian density of $G$ and the mark evaluated at that value. Its Jacobian at a preimage is $|\det DZ|/|\det B|$. This proves the formula, including field-dependent Borel marks, by a countable partition. Sard's theorem excludes nonregular zeros for these square systems. The scalar field $F$ itself has no singular zeros almost surely, by the bounded joint density of $(F,\nabla F)$ and a compact mesh argument (truncate the first two derivatives, then cover by $O(\epsilon^{-2})$ disks with probability $O(\epsilon^3)$ per disk).

Use independent standard normals in
$$
 F(r,\theta)=X_0J_0(r)+\sqrt2\sum_{n\ge1} J_n(r)(X_n\cos n\theta+Y_n\sin n\theta).
$$
This follows by expanding the plane waves in the spectral integral. The series and all derivatives converge locally almost surely by factorial decay. At zero the gradient has coordinates $(X_1,Y_1)/\sqrt2$, density $1/\pi$ at zero, and
$$
      4\det\nabla^2 F=L=X_0^2-\tfrac12(X_2^2+Y_2^2).
$$
Both $L$ and the entire circle trace at radius $R$ are independent of this gradient. Write $N$ for the number of zeros on the circle, almost surely finite and even by transversality. For good-point intensity $\gamma$,
$$
          4\pi\gamma=\mathbb E[|L|\,{\bf1}_{N=0}].
$$
Good points in a square shrunk by $R$ give distinct domains in the original square. Taking expectations and the large-square limit yields $c\ge\gamma$. Here the [Nazarov–Sodin law, Theorem 1](https://arxiv.org/pdf/1507.02017) applies to the atomless, nondegenerate, compactly supported spectral measure on the unit circle. In a square, compact regular zero loops correspond to entire domains via their inner sides, up to null boundary tangencies. The same intensity holds in disks. Faber–Krahn gives a uniform count per area bound $1/(\pi j^2)$.

Choose the following rational coefficients, in order $n=2,\ldots,6$,
$$
 (b_2,\ldots,b_6)=(2.244,\,2.746,\,1.194,\,0.280,\,0.043),
 \qquad Y=\frac12\left(X_0^2-\sum_{n=2}^6 b_n(X_n^2+Y_n^2)\right).
$$
The coefficients simply specify a region on which to use the crossing estimate. No optimality is needed. There $Y>0$ implies $L>0$. Pointwise, except on a null set,
$$
 |L|{\bf1}_{N=0}\ \ge\ L{\bf1}_{Y>0}(1-N/2).
$$
The use of $N/2$ is related to [Ingremeau–Rivera, Lemma 2.1](https://arxiv.org/pdf/1803.02228). The disk lemma permits counting critical points directly, and the quadratic constraint uses angular data in addition to the height.

Let $U=F(R,0)$, $V=\partial_\theta F(R,0)$ and introduce signed measures on the real line by
$$
 M_0(B)=\mathbb E[L{\bf1}_{Y\in B}],\qquad
 M_1(B)=\sqrt{\pi/2}\,\mathbb E[L|V|{\bf1}_{Y\in B}\mid U=0].
$$
Circular stationarity, invariance of $Y,L$ under rotations, and the marked formula on the circle give
$$
       4\pi\gamma\ge M_0((0,\infty))-M_1((0,\infty)).                 \tag{2}
$$
Indeed $\pi p_U(0)=\sqrt{\pi/2}$. These measures have no atoms since even conditional on $U=0$ the finite vector in $Y$ has a density, from the independent residual in $U$.


## 4. Exact transform and finite certificate

Write $H_i(s)=\int e^{sy}\,dM_i(y)$ for $0<\Re s<1$. Define
$$
 t=J_0(R)^2,\quad w_n=2J_n(R)^2,\quad
 a_0=1-t-\sum_{n=2}^6w_n,\qquad d_0=R^2/2-\sum_{n=2}^6n^2w_n .
$$
These residuals are exact variances, since $\mathrm{Var}(U)=1$, $\mathrm{Var}(V)=R^2/2$ and $J_1(R)=0$. Set
$$
 u=(1-s)^{-1},\quad v_n=(1+b_ns)^{-1},\quad p=v_2,\quad
 B=\sqrt u\prod_{n=2}^6 v_n,\quad
 a=a_0+tu+\sum_{n=2}^6 w_nv_n,\quad d=d_0+\sum_{n=2}^6 n^2w_nv_n.
$$
Then
$$
\begin{split}
 H_0&=B(u-p),\\
 H_1&=B\,\frac{\sqrt d}{\sqrt a}
 \left[u-\frac{tu^2}{a}-\frac12
 \left(p-\frac{w_2p^2}{a}+p+\frac{4w_2p^2}{d}\right)\right].
\end{split}                                                       \tag{3}
$$
For real $s$, weighting the normals by $e^{sY}$ has mass $B$ and changes their respective variances to $u,v_n,v_n$. Conditioning on $U=0$ introduces the density ratio $1/\sqrt a$ and subtracts squared covariance divided by $a$ from the variances of $X_0,X_2$. Independently, weighting by $|V|$ contributes $\sqrt{2d/\pi}$ and **adds** $4w_2p^2/d$ to the normalized second moment of $Y_2$, since the $|V|$-weighted second moment of $V$ is $2d$. This proves (3). Holomorphic continuation gives the formulas on the strip using right-half-plane square roots. The same calculation with all three squares in $L$ given positive signs majorizes the transforms of the total variations at real $s$.

For $h=1/12$, $\sigma=1/3$, $T=2\pi/h$ and $s_k=\sigma+ikh$ compute
$$
 S_i=\frac{1}{T}\sum_{k=-1200}^{1200}\frac{H_i(s_k)}{s_k}.
$$
We detail the error since a small difference of signed integrals would be sensitive to an uncontrolled inversion.

**Periodic copies.** The periodic sum of $e^{-\sigma y}{\bf1}_{y>0}$ over translations by $mT$ has Fourier coefficients $1/(Ts_k)$. Integrating against $e^{\sigma y}dM_i$ and using Fejér sums gives the infinite frequency sum. The periodic function is bounded and has no discontinuities charged by the measures. Absolute convergence after integration also follows from the tail estimate below. The resulting integral has integrand
$$
          \sum_{m\in\mathbb Z}e^{-\sigma mT}{\bf1}_{y+mT>0}
$$
against $dM_i$. For $m>0$ use the total variations at tilt zero. For $m<0$ use tilt $2/3$ and $y>|m|T$. At either tilt the combined mass in total variation is below 50. Indeed $B\le 2$, $u\le3$, $p\le1$, $\sqrt d<3$, and $B/\sqrt a\le 1/\sqrt t$ (so a bound of 3 suffices for the latter ratio since $t>1/9$ by the Bessel check). Each adjusted cosine variance is at most its unconditioned value, the adjusted sine variance is at most $2p$. A loose combined bound is $2(3+1)+3\cdot3(3+3/2)<50$. Thus the combined error is at most $100q/(1-q)$ with $q=e^{-T/3}<10^{-10}$ by $\pi>3$ and the exponential series at 24.

**Tail.** For $x=|\Im s|\ge100$ on this line, $|u|,|p|\le1/x$, $|B|\le12x^{-11/2}$ from $\prod b_n>1/12$. Also $\Re a>1/4000$, $\Re d>1/100$, $|d|\le R^2/2<8$, so $|\sqrt d/\sqrt a|<180$. The bracket in $H_1$ is bounded by
$$
    2/x+(4000+2000+200)/x^2\le64/x .
$$
Consequently $(|H_0|+|H_1|)/|s|<140000 x^{-7}$. The two tails together, with the factor $1/T$, cost at most
$$
       \frac{140000}{3}\int_{100}^{\infty}x^{-7}\,dx <10^{-8}.
$$
This uses the decreasing right-endpoint sum. The finite part is enclosed by the verifier as
$$
\begin{array}{rl}
 0.05275636 &< S_0 < 0.05275639,\\
 0.02647312 &< S_1 < 0.02647316,\\
 0.02628322 &< S_0-S_1 < 0.02628325 .
\end{array}
$$
Combining with the periodic error below $2\cdot10^{-8}$ proves $4\pi\gamma>0.026283$.

**Arithmetic details.** All displayed decimal thresholds are rationals. The program uses scaled integer intervals and outward rounding, integer square root, and Machin's arctangent identity for $\pi$. It brackets $R$ by bisection from $[3.83,3.84]$ using alternating Bessel series. To locate the root ordinal, $\sqrt{x}J_1(x)$ satisfies $v''+(1-3/(4x^2))v=0$, so its first positive zero and subsequent zero spacings are at least $\pi$ by the Dirichlet Poincaré inequality (integrate by parts from zero using $v=O(x^{3/2})$). Thus the bracket contains the first zero. $J_0'=-J_1$ gives $j>2.4048$ from the positive value there and $J_0(R)<0$. The checks include the residual intervals
$$
 1/4000<a_0<0.00030,\qquad 1/100<d_0<0.015.
$$

## 5. Upper bound and a supply of short sign observations

For the upper bound count zeros of $(F,F_y)$, where subscripts are derivatives. The value density at zero is $1/(\sqrt2\pi)$. At such a zero the absolute Jacobian is $|F_x F_{yy}|$. The two variables conditional on the zero are independent centered Gaussians with variances $1/2,1/8$ by the expansion above. Thus the intensity is $1/(2\sqrt2\pi^2)$. Every compact regular loop has at least two horizontal-coordinate extrema, hence $\rho_*\le1/(\sqrt2\pi)$. This elementary estimate suffices for (1).

Call the Jordan boundaries in Section 2 certified loops. They are pairwise disjoint, unique to their good centers, and have length at least $2\pi j$ by Faber–Krahn and isoperimetry. The expected number of their intersections with a vertical segment of length $\ell$ is at least
$$
        (2/\pi)\,2\pi j\,\gamma\,\ell =4j\gamma\ell .
$$
Indeed the marked length measure is stationary and isotropic, bounded in expectation locally by that of the full nodal set (or use the line zero formula and Crofton). Its intensity is at least $2\pi j\gamma$ by shrinking squares as above. Integrate intersections over translated segments by coarea and average the absolute horizontal tangent projection over angles to obtain $2/\pi$. All these marks are measurable, for instance by enumerating isolated critical points on a countable exhaustion and continuing regular loops by local graphs.

Let $K$ count **all** intersections and $K_c$ the certified ones on the segment. The one-dimensional formula gives $\mathbb EK=\ell/(\pi\sqrt2)$. The probability of odd $K$ is $\arccos J_0(\ell)/\pi$ by the angle formula for two Gaussian signs. This is at least $0.7\ell/\pi$ since
$$
 J_0(\ell)\le1-\ell^2/4+\ell^4/64
 \le1-(1/4-1/256)\ell^2\le\cos(0.7\ell).
$$
For the event $G$ of a single crossing, certified, we have
$$
 {\bf1}_G\ge K_c-\tfrac32(K-{\bf1}_{K\ {\rm odd}}).
$$
For $K\ge2$ this follows from $K\le\tfrac32(K-{\bf1}_{K\ {\rm odd}})$, and for smaller $K$ it is equality. Hence
$$
         \mathbb P(G)\ge
       \frac{\ell}{\pi}\left(4\pi j\gamma-\tfrac32(1/\sqrt2-0.7)\right)
       >\frac{2\ell}{125}.                                      \tag{4}
$$
The final comparison uses $\pi<3.14160$ and $1/\sqrt2<0.708$. The crossing is transverse almost surely.

## 6. Compactness up to scale at a uniform root

For a given eigenfunction at a uniform $x$, let $f(y)=u_i(x+y/k_i)$ in the fixed or chosen rotated frame. The observation process is projective, so multiply by a scalar to normalize $\|f\|_{L^2(B_1)}=1$ and identify the two signs. To work on a single space, use a smooth cutoff equal to one on the ball of half the available scaled radius, supported inside the available ball. When radius $\le 2$ use a fixed normalized entire wave instead. The probability of any cutoff on a fixed compact goes to zero by the vanishing area of shrinking boundary collars. The resulting laws on normalized $C^\infty_{\rm loc}$ functions modulo sign are probabilities on a Polish space.

We give the compactness detail because without it a limit of sign observations could lose whole regions of the field. We will obtain tightness for the pooled laws. Constants for interior estimates may depend on an arbitrarily small exceptional proportion of indices.

### 6.1 Interior length for most of a window

Normalize the actual eigenfunctions to unit global $L^2$. By Dirichlet heat kernel domination,
$$
 \sum_{i\ {\rm in\ window}} |u_i(x)|^2
 \le e\, (1+g)E/(4\pi)
$$
using time $1/((1+g)E)$. The number of indices is asymptotic to $Ag E/(4\pi)$ by Weyl's law. Given any $\delta>0$, choose a fixed interior compact $K_0$ with complement of sufficiently small area. By integration and Markov's inequality, outside a proportion $\le\delta$ of indices at least half the mass is on $K_0$ for all large $E$.

We supply details of the interior analytic argument. For these indices and any fixed interior compact $K$,
$$
                  \mathcal H^1(\{u_i=0\}\cap K)\le C_{K,\delta} k_i .
                                                                  \tag{5}
$$
Write $k=k_i$. First, every fixed interior ball has supremum at least $e^{-Ck}$, with a ball-dependent constant. The harmonic lift $e^{kt'}u_i(x)$ in three variables has local $L^2$ norms on bounded cylinders at most $e^{Ck}$. Cover $K_0\times\{0\}$ by a finite net and join its centers to a point in the target ball by interior paths. One can use a common sufficiently small radius $r$ for a finite chain cover with $4r$ enlargements interior and steps $\le r$ (first choose paths for a finite cover by interior disks, then refine). Some ball of radius $r$ has lift supremum bounded below by a positive constant from the mass on $K_0$. The mean-value estimate transfers this to an $L^2$ lower bound on its $2r$ ball. Log-convexity of harmonic ball norms in log radius, immediate from the orthogonal homogeneous harmonic expansion, transfers that bound to $r$ at cost at most an exponential in $k$ using the $4r$ upper bound. Iterate along the chain and project onto the target ball, losing at most another exponential.

On a fixed small box about any point of $K$, $u_i$ extends holomorphically to a complex polydisk much larger than the box with bound $e^{Ck}$. Indeed take the Poisson integral of the lift on an interior ball and restrict to $t'=0$. The kernel extends with bounded denominator on a fixed small complex fraction of the ball, and interior mean-value estimates bound its real boundary data. Shrink the box first so disks of radius ten times its side about any point of the box in either coordinate are available.

Here is the needed one-variable estimate. On such a disk with holomorphic bound $M$, at a real center with nonzero value $a$, both the number of zeros on the real interval of the box and the interval average of $\log(M/|u_i|)$ are at most $C\log(M/|a|)$. For the count use Jensen on a disk of radius eight side lengths. For the average, divide $u_i/M$ by the disk Blaschke factors for zeros inside a concentric disk of radius between three and four side lengths with zero-free boundary. The remaining negative log modulus is nonnegative harmonic there, controlled by Harnack from the center. Each removed factor contributes at most a constant to the average by integrability of $\log(1/|s|)$ after scaling (its modulus is bounded below by the distance to the zero divided by twice the disk radius). Jensen bounds the number of factors.

Start at $(a_1,a_2)$ inside the box with $|u_i|\ge e^{-Ck}$ by the preceding lift argument. Along the line of fixed $a_1$, the averaged log loss is $O(k)$. Apply the zero count to horizontal lines through the points of this line and integrate. The resulting integrated crossing count is $O(k)$. Interchanging coordinates gives the vertical estimate. By coarea their sum bounds length since the two absolute tangent projections sum to at least one. Interior analytic nodal sets are rectifiable, also seen from the leading harmonic term at each zero. A finite box cover proves (5).

### 6.2 From circles to bounded growth

Fix a compact set of roots losing arbitrarily little area, and enlarge it slightly inside $\Omega$. For a circle of radius $1/k_i$ centered at the root plus any fixed scaled displacement, the number of intersections with the nodal set is tight under pooled sampling. Indeed integration over centers is bounded by $2\pi/k_i$ times the length in the enlargement by the area formula applied to $(z,\theta)\mapsto z-k_i^{-1}(\cos\theta,\sin\theta)$ on nodal arcs. Use (5), discard the exceptional indices, and take $\delta$ arbitrarily small. The estimate is uniform in a rotation of a fixed displacement. It applies simultaneously to any fixed finite list.

For completeness the following elementary argument gives the local growth estimate needed here, related to [Roy-Fortin, §3](https://arxiv.org/pdf/1408.7101). For a unit-wavenumber solution on a neighborhood of the unit disk, if its real boundary trace $h$ has at most $M$ sign changes then
$$
             \sup_{B_{1/2}}|f|\le C_M \sup_{B_{1/8}}|f| .           \tag{6}
$$
Indeed for the $2m$ sign changes $z_l$ on the unit circle use $P(z)=\prod_l(z-z_l)$. Up to a unit phase $z^{-m}P(z)$ is real there and changes sign exactly at these points. Hence
$$
 \int |Ph|\,d\theta/(2\pi)
 =\left|\int z^{-m}Ph\,d\theta/(2\pi)\right|
 \le 2^{2m}\max_{|q|\le m}|\widehat h(q)|.
$$
Every Fourier coefficient of $Ph$ is bounded by this quantity. The recurrence
$\widehat{Ph}(q)=\sum_{l=0}^{2m}P_l\widehat h(q-l)$ bounds subsequent coefficients by a polynomial in $q$ times the same low-frequency maximum. Explicitly, truncate the sequence to $q\ge1-m$, setting earlier entries to zero. Its convolution with $P$ has coefficients bounded by twice the displayed bound, since for $1-m\le q\le m$ only low terms are used and for $q>m$ no truncation occurs. Invert with $1/P$, whose power series coefficients grow at most polynomially by multiplying $2m$ geometric series with unimodular ratios. Use reality for the other half. When $m=0$ the constant-sign trace gives the result directly. The low coefficients are controlled by $\sup_{B_{1/8}}|f|$ by Fourier–Bessel separation, and the polynomial bound is summable after multiplication by $J_{|q|}(r)/J_{|q|}(1)$ for $r\le1/2$. These ratios are $O(2^{-|q|})$ by the series, and none of the required denominators vanish. This proves (6).

The $L^2(B_1)$ normalization bounds the initial inner supremum by the interior estimate for the harmonic lift. A finite grid of centers, with steps at most $1/4$, propagates (6) to every fixed larger disk with arbitrarily high probability. Derivative bounds on smaller disks follow by the same lift. This proves tightness in local smooth topology by diagonal compactness. More precisely for each disk and derivative order the bounds are tight along any sequence of windows tending to infinity, and finitely many initial laws can be included by increasing the bounds. Allocate summable failure probabilities to the countable list of bounds.

## 7. A crossing germ identifies the entire wave

Every pooled subsequential limit $\nu$ lives on the Polish space $\mathcal X$ of entire nonzero solutions normalized as in Section 6 modulo sign. It is translation invariant for the action that translates and renormalizes. For each fixed scaled translation the difference in sampling is at most a vanishing boundary error, by translating the uniform root in the chosen frame. The cutoff has no effect on compact sets in the limit, and renormalization is continuous there by unique continuation. In particular under $\nu$ the value at any fixed point is nonzero almost surely, by Fubini and the zero-area property of nonzero analytic functions. Thus all finite word events are continuity sets. Let $\beta$ denote the law of $F$ in $\mathcal X$. It is invariant and ergodic. Indeed $J_0(r)\to0$ implies mixing on finite Gaussian observations and hence by approximation on the full field, and passing to the projective factor preserves ergodicity.

The full observation map $W$ takes values in a countable product of finite alphabets, with a separate discard symbol. Ignore the Borel null set of zeros at any possible evaluation site. Almost surely on $G$ of (4), all sufficiently late columns have a unique transverse crossing, with ordinate $y(x_n)$ on a real analytic graph $y(x)$, by the implicit function theorem and compactness of the rest of the segment. The graph lies on the boundary of a certified domain. If any other entire solution $v$ has this same infinite word, it vanishes somewhere in each of the same final intervals for all large $n$. On a fixed compact this implies
$$
            |v(x_n,y(x_n))|\le C_v\ell\,2^{-n}.
$$
Since $x_n=\ell/(n+1)$, a first nonzero Taylor coefficient of the analytic composite at zero is impossible. Thus $v$ vanishes on the graph and by analytic continuation around the entire connected regular loop. On its interior the original wave is one-signed and has Dirichlet eigenvalue one. That eigenvalue is the simple first eigenvalue there. The restriction of $v$ is nonzero by unique continuation, so the two waves are proportional on that domain and hence everywhere. In $\mathcal X$ they are identical.

Consequently $W$ is injective on $G$ and $W^{-1}W(B)=B$ on the allowed space for every Borel $B\subset G$, even when the competing field has critical zeros elsewhere. Images of such sets are Borel by the Borel injection theorem. In defining $G$ we impose the almost sure regularity and nonvanishing conditions above. The property of having a bounding good center can also be tested by exhausting compact boxes, listing nondegenerate critical points, and checking the circle sign and connection to the interior side of the crossing. This gives a Borel version of $G$.

## 8. Detecting the random-wave part of the pooled law

For any such limit $\nu$, write its Lebesgue decomposition relative to $\beta$ as
$$
                   \nu=\alpha\beta+\nu_s,\qquad \nu_s\perp\beta .
$$
The density of the absolutely continuous part is constant by invariance, uniqueness of decomposition and ergodicity of $\beta$. For example use rational translations, for which mixing still implies ergodicity. By convergence on word events, on each retained cylinder its $\nu$ probability is at least $b$ times the $\beta$ probability. The same holds on the whole retained word space for all Borel subsets by the monotone class theorem. Pull back from $W(G)$ using Section 7. Removing a $\beta$-null support of $\nu_s$ from $G$ now gives $\alpha\ge b$, since $\beta(G)>0$. In particular $b\le1$. Conversely for every word with positive reference probability we may take a subsequence attaining the lower limit of its probability ratio and then extract a pooled limit. Its coefficient $\alpha$ is at most this ratio. Hence the infimum of the coefficients over all pooled limits is exactly $b$.

For the additive estimate, on every retained finite word algebra the positive deficit of $\nu$ against $\beta$ on any event is at most $D$ by the definition in Section 1. This upper bound passes to the full retained sigma algebra by increasing and decreasing limits. Apply it to the image of $G$ with the singular support removed to find
$$
              (1-\alpha)\,\beta(G)\le D.
$$
Taking the infimum of $\alpha$ and using (4) proves the first inequality of (1). No assumption of dominance on discarded events or upper bound on word probabilities was used.


## 9. Recovering the empirical distribution

The last step needs control of absolute deviations across indices, even when their spatial laws differ. For the chosen root let $\mathcal D_i$ be its actual nodal domain in scaled coordinates and set $Z_i=4\pi/|\mathcal D_i|$. The identity and bound
$$
             \mathbb E_x Z_i=\rho_i,\qquad 0\le Z_i\le M:=4/j^2
                                                                    \tag{7}
$$
follow by integrating on each domain and applying Faber–Krahn. For Dirichlet eigenfunctions, the restriction to a nodal domain belongs to its $H^1_0$ and has Rayleigh quotient $k_i^2$ before scaling. One can truncate the signed positive part above a small level on that domain and pass in $H^1$ using continuity up to the Lipschitz boundary with zero values. For a related use of reciprocal volumes under full local convergence see [Physics Commons PC-1617, issue 947](https://github.com/OpenRSI-Foundation/physics-commons/issues/947).

For $\beta$-almost every wave the origin domain is bounded or has infinite area. For the proof, the expected number of distinct domains visiting the interior of a unit square is finite. Those entirely inside are bounded in number by Faber–Krahn, and the others that cross the sides are bounded by the number of nonzero side intervals, of finite expectation by the line zero formula. Closures merely touching the boundary cause no problem. For each finite-area domain take as center its two marginal area medians. These finite coordinates are unique since an open connected domain projects to an interval with strictly increasing area distribution on it. Each unit lattice square sends one unit for every such domain visiting its interior to the half-open square containing the center. By integer translation invariance and Tonelli, expected receipt equals expected expenditure per square. An unbounded open connected domain visits infinitely many squares, so none of finite area can occur, almost surely.

Define $Z(f)=4\pi/|\mathcal D(f,0)|$ with zero for infinite area. For $\beta$,
$$
                       \mathbb E_\beta Z=\rho_* .                 \tag{8}
$$
Indeed, average the same score over roots in a growing square, keeping only domains with closure in that square. Each contributes exactly $4\pi$ to the integral. The missing expected score per area goes to zero by first removing a fixed-width boundary layer and then letting that width tend to infinity, by bounded convergence for bounded domains, with infinite ones contributing zero.

If scaled waves converge locally smoothly modulo scale to a $\beta$-typical wave and the available radii diverge, then $Z_i\to Z(f)$. Every compact subset of the origin domain eventually belongs to the approximating origin domain, by finitely many connecting paths and a positive sign margin. This suffices for infinite area. For a bounded domain its boundary is a finite union of regular loops, with an outer collar on the opposite-sign side of each loop. For arbitrarily small fixed collar width, the outside parallel curves keep the opposite sign for all sufficiently large indices. They confine the root component to the domain enlarged by those collars, so its area converges. These statements use the actual domains even though the field convergence is on compacts.

Take any subsequence realizing the upper limit in (1). Retain also the mark $s_i=\operatorname{sgn}(\rho_i-\rho_*)$ (choose $+1$ at equality), $Z_i$ and the inverse available radius capped at one. Pass to a joint weak limit by tightness. The last coordinate is zero almost surely. The two field subprobabilities for the marks are separately invariant, since each mark is constant across roots of an index. Their absolutely continuous parts are therefore $\alpha_{+}\beta,\alpha_{-}\beta$ with $\alpha_{+}+\alpha_{-}=\alpha$. Off a common $\beta$-null support of the singular parts, the score coordinate agrees almost surely with $Z(f)$ by the preceding continuity argument, for instance using a Skorokhod realization of the joint convergence. The argument may use any realization of the actual domains compatible with the cutoff and radius, since both the paths and the barriers are eventually inside the uncut ball. Equivalently, one can include the index, root and frame at each step by regular conditional sampling.

By (7) the mean absolute deviation equals $\mathbb E[s_i(Z_i-\rho_*)]$. In the limit the two absolutely continuous pieces contribute zero separately by (8). The remaining mass $1-\alpha$ contributes at most $(1-\alpha)\max(\rho_*,M-\rho_*)$. Use $\alpha\ge b$ and Theorem A to obtain (1). Boundedness gives convergence of all positive moments when $b=1$. In particular a positive limiting upper mean absolute deviation $d$ forces, for any $0<\epsilon<d/0.666$, some finite retained word with lower limiting ratio below $1-\epsilon$.

**Changing the window.** The case $b=1$ for one fixed $g$ implies the conclusion for any other fixed relative width. Given $g'>0$, cover $[E,(1+g')E]$ by finitely many consecutive windows starting at $(1+g)^m E$, $m=0,\ldots,m_0$, of relative width $g$. The total absolute deviation in each is $o(E)$, and the target window has order $E$ indices. Overlap at endpoints can only increase the upper bound. Moreover the cumulative average through energy $E$ tends to zero, by first covering $[\epsilon E,E]$ and then sending $\epsilon$ to zero using (7) and Weyl's law. Equivalently there is a density-one subsequence converging to $\rho_*$. For the latter assertion choose increasing cutoffs beyond which the fraction deviating by more than $1/n$ is below $1/n$ in every prefix, and use the $n$th tolerance between successive cutoffs. Up to an index in the $n$th block, all deletions from earlier blocks also exceed the $n$th tolerance.

## 10. Interpretation and prior work

The question is the distributional proposal of [Blum, Gnutzmann and Smilansky](https://arxiv.org/pdf/nlin/0109029), with the card's leading Weyl normalization. The percolation calculation of [Bogomolny and Schmit](https://arxiv.org/pdf/nlin/0110019) supplies a model. We use no identification of its constant with $\rho_*$. See also [Jain and Samajdar, §IV](https://arxiv.org/html/1709.03650) for the billiard context.

[Ingremeau, Proposition 5.3 and Corollaries 6–7](https://arxiv.org/pdf/1712.03431) obtains deterministic count results under local weak convergence, using a length hypothesis for the planar upper bound. [Romaniega and Sartori](https://arxiv.org/pdf/2011.03467) study counts and local growth for sums of monochromatic waves. A related criterion in [Qian, PC-8236, issue 11032](https://github.com/OpenRSI-Foundation/physics-commons/issues/11032) uses intensities on a prescribed short arc and a nonresonant disk to recover the Berry field. Our observations use neither intensities nor a prescribed trace of field values. The reduction here starts with subprobabilities for bisections accumulating at a **single crossing**, pooled over the window. Analytic continuation on a positive-probability family of closed loops turns such observations into a test of the ergodic component, and retaining the sign of the count deviation transfers the resulting mass bound to the empirical distribution. The test ignores amplitudes entirely. Its use of arbitrarily fine relative precision and arbitrarily many columns is essential to the argument given here.

Neither the second-moment information of quantum ergodicity nor the random-wave estimate of Theorem A proves that the sign probabilities have the required lower limits. This is the remaining issue for Sinai, stadium and other chaotic billiards.
