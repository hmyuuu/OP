# Which part of the boundary deficit is determined by a spectral window?

**PC-12907 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

For the Dirichlet Laplacian on a smooth bounded Euclidean domain we separate the mean interior nodal volume of actual eigenmodes into a term computed from the spectral projector and a discrepancy in the one-point law of the rescaled two-jet (value, gradient and Hessian). We compute the projector term through the boundary scale. In dimension two its logarithm is $\log(k/w)$ for bandwidth $w$, hence only **half** the proposed logarithm at the width in the question. In higher dimensions it gives the full half-space coefficient. We identify a fourth cumulant in the discrepancy, evaluate the corresponding Gaussian pairing term in every dimension, and prove an unconditional obstruction for actual planar eigenbases. The fourth cumulant cannot be negligible at two distinct polynomial bandwidths in the range considered. This obstruction uses no nodal measurements. The remaining discrepancy at one prescribed width is open.

## 1. Statement

Let $\Omega\subset\mathbb R^s$, $s\ge2$, be bounded and connected with $C^\infty$ boundary. Write $V=|\Omega|$, $S=|\partial\Omega|$. Fix **any** complete real orthonormal Dirichlet eigenbasis $\phi_j$ with frequencies $k_j>0$, including multiplicities. Put

$$
 f_j=\sqrt V\,\phi_j,\qquad
 \sigma_j=\frac{\mathcal H^{s-1}(\{f_j=0\}\cap\Omega)}{Vk_j},
$$

$$
 \rho=\frac{\Gamma((s+1)/2)}{\sqrt{s\pi}\,\Gamma(s/2)} .
$$

Define $\langle\,\cdot\,\rangle$ by weights $W((k_j-k)/w)/N$, where $N$ is their unnormalized sum, $0\le W\in C_c^\infty(\mathbb R)$ is fixed and nonzero, and

$$
 w=\ell^{-1}(k\ell)^\alpha,\qquad 1/2\le\alpha<1,\qquad \ell>0\ \text{fixed}.
$$

Frequencies and lengths can be expressed in units with $\ell=1$, as in the proofs. Write $\overline{g}=V^{-1}\int_\Omega g(x)\,dx$. The target is [the live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012907/), in the notation of [the proposing paper, (2), (3), (22), (41)–(42) and the conjecture following (43)](https://arxiv.org/pdf/1212.4666). We use the card's frequency window. For $s\ge3$ fix

$$
 I_s=\lim_{T\to\infty}\int_0^T\left(1-\rho_s(t)/\rho\right)dt ,
$$

where $\rho_s(t)$ is the mean interior nodal density at height $t$ for the unit-frequency reflected Gaussian field of §3. Convergence is proved in §6.

### The observable

At a point $x$ let

$$
 J_j=(u,p,H)=(f_j,k_j^{-1}\nabla f_j,k_j^{-2}\nabla^2 f_j),
 \quad \operatorname{tr}H=-u,\quad M=\langle J_j\otimes J_j\rangle.
$$

Use an independent fair random sign for each sampled jet when speaking of its law, so $M$ is its covariance. All tests below are even. Define $R=(u^2+|p|^2)^{1/2}$ and

$$
 D(u,p,H)=\frac{\operatorname{sgn}(u)}{2\rho}
 \left(\frac{u|p|^2+p^THp}{R^3}-\frac{\operatorname{tr}H}{R}\right),
$$

$$
 G(M)=\mathbb E_{Z\sim N(0,M)}D(Z).
 \tag{1}
$$

Set $D=0$ on $u=0$. For the empirical integral in (2) below, integrate first in the interior and exhaust the domain as in §2. Neither $D$ nor $G$ requires detecting zeros. The discrepancy is

$$
 \mathcal E_\alpha(k)=\overline{\langle D(J_j)\rangle-G(M)} .
 \tag{2}
$$

In particular the Gaussian in (1) is local and uses **each mode's own frequency** before forming the covariance. No joint Gaussian law in space is assumed. For $M$ the spectral sum, $G$ is basis independent.

**Theorem 1 (reduction at the boundary scale).** With $b=S/(32\pi V)$,

$$
 \frac{\langle\sigma_j\rangle}{\rho}
 =1+\mathcal E_\alpha(k)-
 \begin{cases}
 b\,\log(k/w)/k+O(k^{-1}), &s=2,\\
 (S/V) I_s/k+o(k^{-1}), &s\ge3 .
 \end{cases}
 \tag{3}
$$

Consequently, at $\alpha=1/2$ the proposed leading term holds **if and only if**

$$
 \mathcal E_{1/2}(k)=
 \begin{cases}
 -\dfrac{S}{64\pi V}\dfrac{\log(k\ell)}k+
 o(\log(k\ell)/k),&s=2,\\
 o(k^{-1}),&s\ge3 .
 \end{cases}
 \tag{4}
$$

Thus an approximation by the matched Gaussian accurate to little-oh of the target correction in (2) would contradict the planar prediction. Ordinary weak convergence to a random wave gives no such accuracy for (1).

### A polynomial statistic of the actual modes

Put

$$
 P(u,p)=\frac18u^4-\frac14u^2|p|^2-\frac{s}{8(s+2)}|p|^4,
$$

$$
 \Phi(M)=\mathbb E_{N(0,M)}P,\quad
 A_\alpha=\overline{\langle P\rangle-\Phi(M)} .
 \tag{5}
$$

Here and below $\langle P\rangle$ evaluates the polynomial on the actual jets. The difference is a specified contraction of the fourth cumulant, since the Gaussian expectation subtracts exactly the three covariance pairings. Define $B_\alpha$ by (2) with $D$ replaced on both sides by $D-P$. At the claimed precision it is also the discrepancy of the part of $D$ of bulk Hermite degree at least six, as proved below.

**Theorem 2 (fourth-order term).** One has $\mathcal E_\alpha=A_\alpha+B_\alpha$ exactly, with

$$
 \overline{\langle P\rangle}
 =\left\langle\overline{\frac{f_j^4}{24}
       -\frac{s}{8(s+2)}\frac{|\nabla f_j|^4}{k_j^4}}\right\rangle ,
$$

$$
 \overline{\Phi(M)}=
 \begin{cases}
 -b\,\log(k/w)/k+O(k^{-1}),&s=2,\\
 (S/V)Q_s/k+o(k^{-1}),&s\ge3,
 \end{cases}
 \tag{6}
$$

where, for $s\ge3$,

$$
 m_s(z)=\frac{\Gamma(s/2)}{\sqrt\pi\,\Gamma((s-1)/2)}
                (1-z^2)^{(s-3)/2}\quad(-1<z<1),
$$

$$
 Q_s=\frac{\pi}{2}\left(\int_{-1}^1 m_s(z)^2\,dz\right)
       \frac{4s^2-11s+3}{4(s+2)(2s-3)(2s-1)}>0 .
 \tag{7}
$$

In particular $Q_3=\pi/200$. The planar logarithm in the matched calculation comes entirely from fourth order. Higher dimensions even give a positive pairing contribution, so a fourth-order truncation alone has no general justification.

**Theorem 3 (obstruction at two bandwidths).** In $s=2$ fix $1/2\le\beta<\alpha<1$. The two windows may have different fixed profiles. For either $X=A$ or $X=\mathcal E$,

$$
 \limsup_{k\to\infty}\frac{k|X_\alpha(k)|}{\log(k\ell)}
 +\limsup_{k\to\infty}\frac{k|X_\beta(k)|}{\log(k\ell)}
 \ \ge\ b(\alpha-\beta).
 \tag{8}
$$

If the signed scaled limits exist finitely, they obey $L_\alpha-L_\beta=-b(\alpha-\beta)$. For example, at exponents $1/2$ and $3/4$ at least one of the absolute limsups for $A$ is at least $S/(256\pi V)$. This concerns every fixed actual eigenbasis, irrespective of dynamics. It does not select which width has the large cumulant or imply that $B$ is small.

We also give a genuine Gaussian spectral superposition theorem in §8. The modal results use no hypothesis on the classical flow and apply in particular when it is chaotic within the smooth class. No claim is made for corners, or that chaos presently controls (4).

## 2. Closed formula with the Dirichlet flux

The regular-zero divergence method is related to [the closed Kac–Rice formula (5), with $g=1$](https://arxiv.org/pdf/1901.01629). We need singular zeros and a wall on which the function vanishes identically. Here are details.

For one mode of frequency $\lambda$, set $Y=\operatorname{sgn}(u)p/R$ off its zero set, zero there. Off the zeros, $\operatorname{div}_xY=-2\rho\lambda D$. In distributions on the open domain,

$$
 \operatorname{div}_xY=2\,\mathcal H^{s-1}\!\restriction_{\{u=0\}\cap\Omega}
                         -2\rho\lambda D\,dx .
 \tag{9}
$$

At regular zeros the normal jump is 2. To justify the entire formula, use interior real analyticity of Helmholtz solutions (also immediate by harmonic lifting). The singular zeros have zero $\mathcal H^{s-1}$ measure. Indeed, stratify by finite vanishing order $m\ge2$. The leading homogeneous term is harmonic, and the gradients of order $m-1$ derivatives span at least two directions. Otherwise the symmetric tensor of order $m$ is a pure power of a single linear form, impossible by harmonicity. Two such derivatives vanish on the order-$m$ stratum and cut out a smooth codimension-two manifold locally. Countable covers suffice.

For clarity, the classical derivatives of $p/R$ away from its undefined set are locally integrable even at a singular zero. At that point choose $s$ independent directions $v$ on which the leading polynomial does not vanish. Along each positive radial segment in such a direction, $u$ has order $m$ and $p$ order $m-1$. Thus $|p/R|$ tends to 1 but is strictly less than 1 nearby. For each $v$ choose $s$ independent linear functionals $a$ for which $a(p)/R$ is nonconstant on that segment (exclude a proper subspace). The numerator

$$
 2R^2\partial_v a(p)-a(p)\partial_v(R^2)
$$

is analytic and has some nonzero $v$-derivative, possibly of order zero, at the point. In a small box that derivative stays nonzero. Rolle's theorem uniformly bounds the number of numerator zeros on parallel lines. Almost every such line misses the singular set by projection. On it the bounded quotient thus has uniformly bounded variation. Fubini, then inversion of the two finite choices of bases, give the claimed integrability. The zero set has locally finite measure, in fact the global bound $O_\Omega(\lambda)$ holds by [the sharp Dirichlet nodal upper bound, Theorem 1](https://arxiv.org/pdf/2104.09012). Excise a compact portion of the singular set by a finite ball cover with arbitrarily small sum of radii to the power $s-1$, using doubled-ball cutoffs. The gradient cost against bounded $Y$ tends to zero. Local integrability and the measure-zero assertion remove the other errors in (9).

Let $d(x)=\operatorname{dist}(x,\partial\Omega)$, and take $\chi_\varepsilon=\chi(d/\varepsilon)$ with $\chi$ smooth nondecreasing, zero on $[0,1]$ and one on $[2,\infty)$. Use the limit of these cutoff integrals for empirical averages involving $D$. At almost every boundary point the inward normal derivative is nonzero. This follows by applying [boundary unique continuation, Theorem 1.1](https://arxiv.org/pdf/2004.10721) to the harmonic lift $e^{\lambda z}u(x)$ on a local product patch. The boundary graph has arbitrarily small slope after rotation and localization, and a positive-measure exceptional set would lift to one of positive surface measure. The local patch can be taken in a bounded Lipschitz cylinder. Thus $Y\cdot\nabla d\to1$ along almost every inward normal. Normal coordinates and dominated convergence give $\int Y\cdot\nabla\chi_\varepsilon\to S$. Testing (9) yields the exact identity

$$
 \frac{\langle\sigma_j\rangle}{\rho}
   =\overline{\langle D\rangle}-\frac{S}{2\rho V}\langle k_j^{-1}\rangle .
 \tag{10}
$$

In particular the limit exists independently of the cutoff profile. The subtraction is essential in $s\ge3$.

## 3. Bulk and reflected identities

Let $U$ be the real stationary Gaussian wave with covariance

$$
 r(|x-y|)=\int_{\mathbb S^{s-1}}\cos((x-y)\cdot\theta)\,d\mu(\theta),
$$

where $\mu$ is probability surface measure. Write $M_0$ for its two-jet covariance at unit frequency. It is positive definite on the vector space $\operatorname{tr}H=-u$. Indeed zero variance requires a constant plus a quadratic form and a linear form to vanish separately in even and odd parity on the sphere, giving just the trace constraint. Write $M_D(t)$ for the covariance at height $t$ of $(U(x)-U(x^*))/\sqrt2$, star denoting reflection in the wall. A subscript $D$ on a covariance denotes Dirichlet reflection.

For a covariance with first blocks $a=\mathbb E u^2,\ c=\mathbb E(up),\ C=\mathbb E(pp^T)$ define

$$
 K(M)=\frac{1}{\rho\sqrt{2\pi a}}\,
        \mathbb E |N(0,C-cc^T/a)|.
 \tag{11}
$$

This is the relative Gaussian zero density for a field with that first jet. At bulk $a=1,c=0,C=I/s$ it equals 1 by radial integration. One direct justification of (11) is to split off an independent scalar normal coefficient with a deterministic nonvanishing multiplier on a small patch (regress the field on its value at the patch center). Conditional on the remaining smooth field, the zeros are a level set of the negative remainder divided by the multiplier. Integrate the coefficient density by coarea, then condition at each point on the field being zero. The gradient of the quotient on that level supplies the gradient norm divided by the absolute multiplier, yielding (11). A partition and exhaustion suffice. The compact sphere spectrum gives a smooth version by differentiating the covariance and using Gaussian increment bounds.

A useful local identity, also with a smooth deterministic shift of the field, is

$$
 \mathbb E D(J)= \rho^{-1}p_u(0)\mathbb E(|p|\mid u=0)
    -\frac1{2\rho}\operatorname{div}\mathbb E\left[\operatorname{sgn}(u)p/R\right]
 \tag{12}
$$

for ordinary unit-scale derivatives and nondegenerate Gaussian first jet, with $p_u$ the marginal density. To see this, smooth the sign by convolution and insert $R_\eta=(R^2+\eta^2)^{1/2}$. Differentiate the expected vector field. The sign derivative gives an approximate delta of mass 2 multiplied by $|p|^2/R_\eta$, bounded by $|p|$ and tending to $|p|$ at $u=0$. Gaussian conditioning gives the limit. The remaining terms are dominated by a constant times $1+|H|/R$, locally uniformly integrable by Gaussian regression. Passing in distributions proves (12), with smooth expectations on patches of nondegeneracy. In particular $G(M_0)=1$.

The first jet of the reflected wave has full rank at $t>0$. In its sphere representation the value and normal derivative use factors proportional to $\sin(tz)$ and $z\cos(tz)$, linearly independent on $-1<z<1$, where $z=\theta_s$. Tangential derivatives have independent directions with a factor $\theta_i\sin(tz)$ in the complementary phase, or equivalently give a positive scalar block by tangential symmetry. Thus $K(M_D(t))=\rho_s(t)/\rho$. At $t=0$ the inward mean flux

$$
 F(t)=\mathbb E[\operatorname{sgn}(u)p_s/R]
$$

tends to 1 from inside, since the normal derivative is almost surely nonzero. At infinity it tends to zero by convergence to bulk. Hence

$$
 \int_0^T (G(M_D(t))-1)\,dt
 =\int_0^T(K(M_D(t))-1)\,dt+\frac{1-F(T)}{2\rho}.
 \tag{13}
$$

Bounds at zero follow also from §5. Notice that the flux in (13) cancels the wall in (10).

### Which fourth polynomial occurs?

Let $Z\sim N(0,M_0)$ and let $D_m(j)$ be the coefficient of $q^m$ at zero in
$\mathbb E D(\sqrt{1-q^2}Z+qj)$. These are the usual orthogonal Hermite components by the Gaussian Mehler formula (expand the shifted density relative to the original one). Here $D\in L^2$ at bulk since $R$ is the norm of an $(s+1)$-dimensional nondegenerate normal and $s+1>2$. Odd terms vanish and $D_0=1$. Only finite Taylor coefficients are used on actual modes.

Take $j$ to be the jet of a deterministic unit-scale Helmholtz solution $f$. Homogeneity of $D$ permits a shift by $h j$ with $h=q/\sqrt{1-q^2}$. In (12) the first term for the shifted stationary wave is

$$
 e^{-h^2u^2/2}\frac{\mathbb E|Z_p+hp|}{\mathbb E|Z_p|}
 =1+h^2 P_2+h^4P+O(h^6),\qquad P_2=(|p|^2-u^2)/2 .
 \tag{14}
$$

Indeed the shifted gradient density supplies $\exp(shp\cdot Z_p-sh^2|p|^2/2)$ inside the norm-weighted expectation. The weighted radial second and fourth moments are $(s+1)/s,(s+1)(s+3)/s^2$, and the corresponding directional moments are $1/s,3/(s(s+2))$. This gives (5). All differentiations here are of Gaussian densities with polynomially integrable derivatives.

The flux in (12) for the shifted bulk is a smooth function of the shifts $(hu,hp)$. Its coefficients of orders $q^2,q^4$ are polynomials in $(u,p)$. They vanish at $u=0$ by independence and sign symmetry of the unshifted bulk value. It follows that $D_2-P_2$ and $D_4-P-P_2$ are divergences of polynomial vector fields vanishing on a Dirichlet wall, with the factor $-1/(2\rho)$ included in the fields. For mode $j$ the divergence uses $k_j^{-1}\nabla_x$. Thus

$$
 \overline{D_2(J_j)}=0,\qquad
 \overline{D_4(J_j)}=\overline{P(J_j)} .
 \tag{15}
$$

We used the energy identity $\overline{|p|^2}=\overline{u^2}$. Green's identity tested with $u^3$ gives $\overline{u^2|p|^2}=\overline{u^4}/3$, proving the first part of (6). For the reflected field the same polynomial flux for $D_4-P-P_2$ vanishes at zero in expectation and tends to zero at infinity by isotropy. Also, if $a_D(t)=1-r(2t)$, then

$$
 \operatorname{tr} C_D-a_D=a_D''/2,\qquad a_D'(0)=a_D'(\infty)=0
 \tag{16}
$$

by the Helmholtz equation. Consequently $\int_0^T(\mathbb E_{M_D(t)} D_4-\Phi(M_D(t)))\,dt\to0$. This argument only uses a common frequency on the half-space model. We will transfer the integrated result, without taking spatial derivatives through a mixture of different wavelengths.

## 4. Local spectral input and the loss of coherence

This section details the spectral estimate used in the proof. We invoke a sharp local projector theorem as an external input. We give the conversion to differentiated window estimates since taking derivatives of an undifferentiated Weyl remainder would not suffice.

Use $\ell=1$ and set

$$
 D_k=\frac{|\mathbb S^{s-1}|}{(2\pi)^s}
 \int_0^\infty W((\lambda-k)/w)\lambda^{s-1}\,d\lambda\asymp k^{s-1}w.
$$

Let $\widetilde M$ be the sum of jet products formed with $\phi_j$ in place of $f_j$, weighted by $W/D_k$. Thus $M=(VD_k/N)\widetilde M$. Let $\nu_k$ be the probability law of $r_*=\lambda/k$ given by the radial weight in $D_k$. Use $h=1/k$, $t=kd$, $T=k/w$, $m=(s-1)/2$. Work in the frame of the nearest boundary point in a small fixed collar. There,

$$
 \widetilde M=M_0+L_k(t)+O(e_k(d)),\qquad
 L_k(t)=\int (M_D(r_*t)-M_0)\,d\nu_k(r_*),
 \tag{17}
$$

where, with $D'=d+h$,

$$
 e_k(d)=w^{-1}+
 \begin{cases}
 \dfrac{k^{1/2}}{w}\min\{(D')^{1/2},\,k^{-1}(D')^{-3/2}\}, &s=2,\\
 0,&s\ge3 .
 \end{cases}
 \tag{18}
$$

Off the collar the error relative to $M_0$ is $O_N(k^{-N})$ for every fixed power, and the same interior assertion holds at any fixed positive distance. We will use

$$
 \begin{aligned}
 |L_k(t)|&\le C_n(1+t)^{-m}(1+t/T)^{-n},\\
 |L_k(t)-(M_D(t)-M_0)|&\le C(t/T)(1+t)^{-m}\quad(0\le t\le T).
 \end{aligned}
 \tag{19}
$$

**Proof of (17)–(19).** The precise projector input is [Pointwise Spectral Asymptotics out of the Diagonal near Boundary, Theorems 1.1 and 1.2, Remark 1.3(iii), pp. 2–4](https://arxiv.org/pdf/2107.04807). Apply it at energy one to $-\lambda^{-2}\Delta$ with semiclassical parameter $1/\lambda$ and $\lambda\asymp k$. The symbol is elliptic, its unit energy surface strongly convex and microhyperbolic in momentum, and the coefficients in smooth boundary normal charts meet the stated regularity. We use it only at pairs $x',y'$ within a fixed multiple of $h$ of $x$ (the multiple can be as large a fixed constant as needed). In the collar the direct and negative reflected Weyl ball integrals have a joint error

$$
 O(k^{s-1})+\mathbf{1}_{s=2}\,O\big(\min\{k^{3/2}(D')^{1/2},
                                           k^{1/2}(D')^{-3/2}\}\big).
 \tag{20}
$$

In fact the distance parameter of that theorem is $|x'-y'|+d(x')+d(y')$. For $d=O(h)$ use its case (ii)(a) and the small-distance bound even if that parameter is zero. Otherwise it is comparable to $d$ when $d$ exceeds a large multiple of $h$. For $s=2$ below the threshold in (ii)(a) use (a), and above it use (ii)(c), shrinking the collar and taking the theorem's $\delta<1/9$. Indeed $d$ then dominates $k^{-2/3+2\delta}$ and a large fixed multiple of $d^2$. The two bounds in [Remark 1.3(iii), also in the monograph on p. 3243](https://www.math.utoronto.ca/ivrii/Victor_Ivrii_Microlocal_Analysis%2C_Sharp_Spectral_Asymptotics_and_Applications.pdf#page=3366) exchange at distance $k^{-1/2}$. This explains (20), including the planar correction. No derivative bound on that correction is invoked.

For a product of derivatives of total order $l$ start with the scalar window multiplied by $(k/\lambda)^l$. In scaled coordinates $X,Y$ of size $O(1)$ additionally insert $\exp((\lambda/k)(z_1+z_2))$ for bounded real auxiliary variables. The total variation in $\lambda$ of the resulting weight is bounded uniformly. Stieltjes integration by parts and division by $D_k$ turn (20) into $O(e_k)$. Radial differentiation of the Weyl ball gives the sphere integral. Here are details concerning coordinates in this step.

* In boundary normal coordinates use Lebesgue half-density conjugation, restoring the physical kernel by the inverse square roots of the volume densities at the endpoints. The frozen ball at the midpoint has the metric volume factor there. The direct term on a wavelength box therefore has amplitude $1+O(h)$ and, in a frame orthonormal at the center, differs from the flat direct phase by $O(h)$. The normal coordinate is exactly distance, with metric $\mathrm d x_s^2+g_{x_s}$ and no mixed entries. In the conjugated operator the additional order-zero potential has size $O(\lambda^{-2})$ with all fixed derivatives. The projector estimate is uniform for these bounded coefficient families. Including that potential in a frozen ball changes its integral by $O(\lambda^{s-2})$ by the volume of the intervening shell, within (20).
* For the reflected term the normal difference is the **sum** of the two distances. Use tangential coordinates orthonormal at the foot point. Freezing the tangential metric at the wall instead of the midpoint and dropping the volume factors make $O(d+h)$ changes in amplitude and in the scaled tangential separation, which is bounded. The normal phase is unchanged. After angular integration the error is $O((d+h)(1+kd)^{-m})$. Indeed the sphere transform and any fixed number of derivatives have decay $O((1+|v|)^{-m})$ at vector argument $v$ by stationary phase at the two poles. This error is absorbed by (18), since $w\le k$ for $s\ge3$, and for $s=2$ it is $O(k^{-1/2}\sqrt{D'})$ which is $O(1/w)$ for $d\le k/w^2$. For larger $d$ one uses the radial smoothing as detailed just below.

More explicitly, any of these sphere integrals at argument of size comparable to $t\ge1$ has a two-phase expansion in $e^{\pm i r_*|v|}$ with amplitudes of order $t^{-m}$ bounded with all fixed $r_*$ derivatives after removal of the phases. This follows by stationary phase, or by writing the polar integral with density $(1-z^2)^{(s-3)/2}$ times a smooth polynomial after azimuthal averaging. At each end scaling the endpoint variable by $|v|$ gives the bound, with derivatives of the phase-removed integral gaining a factor of the endpoint distance for each frequency derivative. Equivalently split the endpoint distance dyadically at $|v|^{-1}$ and integrate by parts arbitrarily often on larger shells. The nonstationary middle is rapidly decreasing. Integration by parts in $(\lambda-k)/w$ therefore supplies the additional factor $(1+t/T)^{-n}$, uniformly also for interpolated tangential changes and the auxiliary weights. Thus in the plane the coordinate error is at most $C k^{-1/2}w^{-1/2}\le C/w$ for $d\gtrsim h$ and $O(h)$ closer in. These estimates apply to interpolating the changes by the fundamental theorem of calculus. They give the first bound in (19), since reflected jet entries insert only fixed angular polynomials. The second follows by the mean value theorem using $|r_*-1|=O(T^{-1})$.

For precision about differentiation, away from the boundary by more than the box radius use scaled Cartesian coordinates in the frame of the foot point. Replacing the normal coordinates by the tangent-plane coordinates in the reflected kernel changes the scaled normal sum by $O(h)$ by Taylor expansion of distance at $x$, and changes bounded tangential differences by $O(d+h)$ as above. On boxes meeting or close to the wall keep scaled normal coordinates so that both kernels satisfy zero boundary values in each variable. There all flat-versus-true coefficient errors are $O(h)$ in every fixed scaled smooth norm. The auxiliary extension of the true kernel is harmonic separately in $(X,z_1)$ and $(Y,z_2)$ for the corresponding scaled metrics. Its flat comparison is the direct minus reflected radial average just obtained with the same auxiliary weights, hence separately flat harmonic. The difference has supremum $O(e_k)$ on enlarged boxes. In either group of variables its equation has a smooth forcing of size $O(h)$ with all fixed derivatives from applying the operator difference to the flat comparison (zero in Cartesian boxes). Interior or flat-boundary local elliptic estimates on nested boxes bound each fixed derivative in the first group by $O(e_k)$. Differentiate the second equation in the first group, whose variables do not enter the second operator, and repeat to bound mixed derivatives. The same estimates hold for any fixed total order. Returning to physical rescaled jets at the center costs $O(h)$ on wall boxes by the coordinate chain rule. At $z_1=z_2=0$ the spectral factor $(k/\lambda)^l$ cancels the $l$ derivative frequency factors exactly. This proves (17) up to the wall.

For fixed positive distance one can use finite propagation directly. Evenly extend $W((\lambda-k)/w)(k/\lambda)^l$ from positive frequencies (zero near zero). Its cosine transform cut off to times smaller than the distance gives identical local kernels for the Dirichlet and free wave equations by uniqueness in the domain of dependence. The omitted smooth time tail has all fixed weighted derivative $L^1$ norms $O_N(k^{-N})$ by rescaling the window and integration by parts, since $w\ge\sqrt k$. Its inverse transform has the same rapid bounds with arbitrary polynomial spectral weights. Polynomial eigenfunction derivative bounds by elliptic regularity and polynomial counting by comparison with an enclosing box sum the error, also after differentiation. This proves the fixed-interior assertion. Finally integrating the value block in (17) gives $N/(VD_k)=1+O(k^{-1/2})$ by (18)–(19) (even absolute integration of $(1+kd)^{-m}$ suffices). In particular the spectral mean is defined for all sufficiently large $k$. $\square$

## 5. Transferring nonlinear statistics to the wall

Consider four functions of the covariance given by

$$
 H_* = G,\quad K,\quad \Phi,\quad \Psi(M)=\mathbb E_{N(0,M)}D_4.
$$

The first two are invariant under positive scalar multiplication of $M$. For all four put

$$
 H_*^\circ(M)=H_*(M)-H_*(M_0)-dH_*(M_0)[M-M_0].
$$

All four remainders vanish to second order at $M_0$. Here and throughout, expectation of a polynomial uses only its finite Gaussian moments, also at singular covariances.

To verify the assertions, $G$ is smooth at $M_0$ by differentiation of the density on the trace-constrained jet space, since $1+|H|/R$ is locally integrable with any Gaussian weight there. $K$ is smooth by (11). Their differentials are multiples of $\operatorname{tr}C-a$. Indeed the functions depend only on the first-jet covariance and the covariance of the Hessian with the first jet, by regression and linearity in $H$ for $G$. The only additional rotation-invariant linear functional on those cross blocks is $\mathbb E(u\operatorname{tr}H)=-a$ (odd tensors drop by inversion). Scale invariance gives the claimed difference. On $\widetilde M$ this linear term integrates to zero exactly by the energy identity, and on $M_D(t)$ its integral from 0 to $T$ tends to zero by (16).

Wick pairings give

$$
 \Phi=\frac38 a^2-\frac14(a\,\operatorname{tr}C+2|c|^2)
       -\frac{s}{8(s+2)}((\operatorname{tr}C)^2+2\operatorname{tr}(C^2)).
 \tag{21}
$$

The bulk value vanishes. Its linear term is $(a-\operatorname{tr} C)/2$, which integrates to zero as above. Thus $\Phi^\circ=\Phi+(\operatorname{tr} C-a)/2$ is exactly the right side of (21) evaluated at the deviations $a-1,C-I/s,c$. For $\Psi$ the expectation of a fourth Hermite polynomial is quadratic homogeneous in the covariance difference. This follows by expanding the Gaussian expectation of $\exp(v\cdot J-v^TM_0v/2)$ at $v=0$. Homogeneity in the difference alone would not settle the effect of multiplying $M$ by a scalar. We address that point below.

**Control near zero.** All covariance entries are bounded. For $t$ in any compact subset of $(0,\infty)$, (17)–(19) give uniform convergence to $M_D(t)$, including positive definiteness of the first block $(u,p)$. By regression, $G$ is continuous there even if the entire jet is degenerate. For $K$ we use only the monochromatic model and the common-frequency jets $\widetilde M^{\rm com}$ obtained by replacing every $k_j$ in the derivative denominators by $\kappa=\langle k_j^2\rangle^{1/2}$, retaining weights $W/D_k$. For $0<t\le t_0$ small we have the uniform bounds

$$
 |G(\widetilde M)|\le C(1+|\log t|),\qquad K(\widetilde M^{\rm com})+K(M_D(t))\le C .
 \tag{22}
$$

For the first, use the normal and one tangential component of $p$. At the wall the normal component and the rescaled mixed second derivative $H_{ns}$ (here $n$ is tangential and $s$ normal) have limiting variances $2/s,2/[s(s+2)]$ and zero cross covariance. This follows by reflection and the sphere second and fourth moments. Tangential first derivatives vanish there. In the Gaussian representation by independent mode coefficients, Taylor expansion along the normal in mean square shows that $(p_s,p_n/t)$ has covariance bounded below by a fixed positive matrix. Indeed $p_n/t$ equals the wall mixed derivative sum with extra factors $k_j/k$ plus $O_{L^2}(t)$, and $p_s$ differs from its wall value by $O_{L^2}(t)$. The extra factors tend uniformly to one and (17)'s derivative argument supplies bounded higher jet variances. Diagonalizing the two components, their norm dominates $c_1\sqrt{Z_1^2+t^2 Z_2^2}$ for independent standard normals. The conditional mean of $|H|$ given these standardized coordinates is bounded by $C(1+|Z_1|+|Z_2|)$ by orthogonal projection. Polar integration gives (22)'s logarithm. For $K$, $\|u\|_2\asymp t$ by the same Taylor expansion. The tangential conditional standard deviations are $O(t)$, and the normal one is at most $\|p_s-u/(\kappa d)\|_2=O(t)$ by Taylor's theorem, since $\kappa/k\to1$. In the monochromatic model use $t$ in place of $\kappa d$. This proves the second bound of (22). With individually scaled gradients a single such regression coefficient need not remove the leading normal component, which is why we use the closed observable $G$ for those jets.

**Transfer formula.** For $H_*=G,\Phi,\Psi$,

$$
 \overline{H_*(M)}=H_*(M_0)+\frac S{Vk}
 \begin{cases}
 \displaystyle\int_0^T H_*^\circ(M_D(t))\,dt+O(1),&s=2,\\[3pt]
 \displaystyle\int_0^\infty H_*^\circ(M_D(t))\,dt+o(1),&s\ge3 .
 \end{cases}
 \tag{23}
$$

The same formula applies to $K$ with the common scaling specified in §8. The upper endpoint $T$ on the first line keeps the accumulated logarithm only up to the coherence length of the window.

We first use $\widetilde M$. The constants and first derivatives have already been dealt with. For the remainder the estimates near zero apply on any bounded $t$ interval. At large $t$, all matrices lie near $M_0$ and replacing a perturbation $L$ by $L+E$ costs $O(|L||E|+|E|^2)$ by Taylor's formula. In $s\ge3$ the error squared from (17) integrates to $o(1/k)$ over the domain, since it is $O(1/k)$ uniformly and $o(1/k)$ at every fixed interior point by the fixed-interior estimate and (19). Also $\int |L_k|^2 dx=O(1/k)$ since $2m>1$. Thus Cauchy–Schwarz removes the error on the tail. In normal coordinates $dx=(1+O(t/k))\,dS\,dt/k$, dominated convergence with majorant $C(1+t)^{-2m}$ on the tail gives the second line.

In the plane write $E$ for the error in (17). Uniformly along the wall, the large-$t$ range satisfies

$$
 \int |E|^2\,dt=O(1),\qquad
 \int |E|\,|L_k|\,dt=O(1).
 \tag{24}
$$

For the first, the constant part costs $O(k/w^2)$. For the rest split the distance integral at $k^{-1/2}$, bounding by

$$
 C\frac{k^2}{w^2}\left(\int_0^{k^{-1/2}}(d+h)\,dd
                      +k^{-2}\int_{k^{-1/2}}^\infty d^{-3}\,dd\right)
 =O(k/w^2).
$$

For the second use the small-distance branch as an upper bound everywhere and (19), giving $O((\sqrt T+T)/w)=O(1)$. Past $T$ the integral of $|L_k|^2$ is $O(1)$ by (19). Before $T$ replacement by the monochromatic perturbation costs at most $C\int_1^T(t/T)(1+t)^{-1}dt=O(1)$ on the tail. The normal Jacobian error costs $O(1+T/k)$ in these units. The bounded $t$ part costs $O(1)$ by (22) for $G$ and by boundedness for the polynomials. This proves the first line for the unnormalized sum.

For $G$ there is no scalar normalization effect. For $\Phi$ multiplication by $(VD_k/N)^2=1+O(k^{-1/2})$ has negligible effect by the bounds just proved. For $\Psi$, write $\epsilon=VD_k/N-1$ and $L=\widetilde M-M_0$. Since $\Psi$ is quadratic in the difference from $M_0$ and $L$ is bounded, the normalization error in its integral is $O(|\epsilon|\int |L|\,dx+\epsilon^2)$. We have $|\epsilon|\le C\int|L|\,dx$ from the value block. In dimension two that integral is $O(k^{-1/2})$ by absolute integration of (19) and Cauchy–Schwarz on the error. For $s\ge3$ it is $o(k^{-1/2})$ by $k^{-1}\int_0^{O(k)}(1+t)^{-m}dt=O(k^{-1}\log k)$ and the squared error estimate. This completes (23).

## 6. The constants

For the reflected first jet put $r=r(2t)$, $q=-r'(2t)$ and $v=-r''(2t)$, with derivatives in the scalar argument. Then

$$
 a-1=-r,\quad c=q e_s,\quad C-I/s=
 \operatorname{diag}\left(-\frac{r-v}{s-1},\ldots,-\frac{r-v}{s-1},v\right).
 \tag{25}
$$

Indeed $r,v,q$ are respectively the averages of $\cos(2tz),z^2\cos(2tz),z\sin(2tz)$ under $m_s$. Differentiation of the direct-minus-image covariance gives these signs. The density $m_s$ is also defined by (7) for $s=2$.

Expansion of (11) at bulk yields

$$
 K=1+\tfrac12(\operatorname{tr} C-a)+\Phi^\circ+O(\|(a-1,c,C-I/s)\|^3).
 \tag{26}
$$

For example, factor out $a^{-1/2}$ and take the spherical average of
$\sqrt{1+s\theta^T(C-I/s-cc^T/a)\theta}$. Use $\int(\theta^T B\theta)^2 d\mu=((\operatorname{tr}B)^2+2\operatorname{tr}(B^2))/(s(s+2))$ by rotational invariance. This proves (26). The linear term has zero improper integral by (16). For $s\ge3$ the rest is absolutely integrable at infinity by decay of the reflected kernel. This proves convergence of $I_s$ as posed, including the potentially conditional linear term in dimension three.

In $s=2$, $r(x)=J_0(x)$ and the two stationary points give, with $\theta_0=2t-\pi/4$,

$$
 r=(\pi t)^{-1/2}\cos\theta_0+O(t^{-3/2}),\quad
 q=(\pi t)^{-1/2}\sin\theta_0+O(t^{-3/2}),\quad
 v=r+O(t^{-3/2}).
$$

The amplitude follows from the two quadratic stationary phases with Hessians of absolute value one in the angular variable and density $1/(2\pi)$. In the centered version of (21) this gives

$$
 \Phi^\circ(M_D(t))=\tfrac7{16} r^2-\tfrac12 q^2+O(t^{-2})
 =\frac{-1+15\cos(4t-\pi/2)}{32\pi t}+O(t^{-2}).
 \tag{27}
$$

Integration by parts bounds the oscillatory integral from 1 to $T$. By (26), (13), (16) and the flux comparison after (16), the four integrals in (23) all have leading term $-\log T/(32\pi)$ up to $O(1)$.

For $s\ge3$, $\int_0^\infty\Phi^\circ(M_D(t))\,dt$ can be evaluated exactly by Plancherel. Each product of even cosine transforms is replaced by $\pi/2$ times the integral of the two densities multiplied, with the same rule for odd sine transforms. This factor uses both the half-line and the doubled frequency. With $X=z^2$ and weight $m_s^2/\int m_s^2$, (21) and (25) give the normalized integral

$$
 \mathbb E\left[\frac18-\frac{s}{8(s+2)}
 \left((2X-1)^2+2X^2+\frac{2(1-X)^2}{s-1}\right)\right].
 \tag{28}
$$

Here the term linear in $X$ from $r(2v-r)/4$ cancels the sine square contribution outside the brackets. The beta integral gives $\mathbb E X=1/(2s-3)$, $\mathbb E X^2=3/((2s-3)(2s-1))$, reducing (28) to (7). Positivity follows by expanding the numerator at $s=3$. This completes (6).

By (13), (16) and (23) the $G$ term in higher dimensions is $1+(S/Vk)(-I_s+1/(2\rho))+o(k^{-1})$. Since $\langle k_j^{-1}\rangle=k^{-1}(1+O(w/k))$, (10) proves (3) and (4) in all dimensions. Equations (15) and (23) with the flux comparison show that the discrepancy for $D_4$ equals $A_\alpha$ up to $O(k^{-1})$ in the plane and $o(k^{-1})$ in higher dimensions. The discrepancy for the constant and quadratic components is identically zero by moment matching. This proves the claim about $B_\alpha$ in Theorem 2. No interchange of an infinite Hermite series with an empirical law is involved.

## 7. A multiscale obstruction for actual modes

We supply the averaging argument because replacing a fixed wide profile by a nearby convolution without an error estimate could swamp the correction.

In units $\ell=1$ write $B=k^\alpha$, $a_0=k^\beta$, $\eta=a_0/B$, and $F_k(\lambda)=W((\lambda-k)/B)$. Take the narrower profile $U_1$ of integral 1, and introduce

$$
 (\mathcal T g)(\lambda)=\int_0^\infty
   U_1((\lambda-c)/c^\beta)g(c)\,\frac{dc}{c^\beta}.
$$

For functions supported within $C B$ of $k$ use the seminorms
$\|g\|_r=\max_{0\le i\le r}B^i\sup|g^{(i)}|$. Then

$$
 \|(I-\mathcal T)g\|_r\le C_r\eta\|g\|_{r+1}.
 \tag{29}
$$

To verify it, set $\lambda=k+Bx$, $c=k+By$ and change variables to $z=(\lambda-c)/c^\beta$. On the support $x=y+\eta z(1+By/k)^\beta$, and the Jacobian after including $dc/c^\beta$ is the reciprocal of $1+\beta z c^{\beta-1}$. For bounded $z$ this map in $y$ is increasing on the relevant interval. Its inverse is $x+O(\eta)$ in every fixed $C^r$ norm there by implicit differentiation, and the reciprocal factor is $1+O(\eta)$ in those norms. The chain rule and the fundamental theorem of calculus give (29) after integration against $U_1$. Supports enlarge by only $O(a_0)$ at each application, so this proof applies on enlarged fixed intervals for any fixed number of iterations.

For an integer $r_0$ chosen below take $g_k=\sum_{i=0}^{r_0-1}(I-\mathcal T)^i F_k$. Thus

$$
 \mathcal T g_k=F_k+O(\eta^{r_0}),\qquad g_k=F_k+O(\eta),
 \tag{30}
$$

uniformly with support $|c-k|\le C'B$ for the second and the analogous frequency support for the first. For any polynomially bounded sequence $y_j=O((1+k_j)^p)$ this gives

$$
 \langle y\rangle_\alpha(k)=\int\langle y\rangle_\beta(c)\,d\omega_k(c)
                  +o(k^{-1}),\qquad
 d\omega_k(c)=\frac{g_k(c)N_\beta(c)}{c^\beta N_\alpha(k)}\,dc ,
 \tag{31}
$$

where the $N$'s use the indicated profiles. Indeed the number in the enlarged band is $O(k^{s-1}B)$ by §4 applied to a smooth majorant. Choose $r_0(\alpha-\beta)>p+2$. The signed measure has mass $1+o(k^{-1})$ by the constant sequence and negative mass $O(\eta)$ by (30), positivity of $F_k$ and $N_\beta(c)\asymp k^{s-1}a_0$, $N_\alpha(k)\asymp k^{s-1}B$. Thus its total variation is $1+o(1)$. The exponent gap is fixed. No positivity assumption about a deconvolution is needed.

Apply (31) to $\overline{P(J_j)}$ and to $\sigma_j/\rho-1$. The first sequence is polynomially bounded by smooth-domain elliptic regularity and Sobolev embedding, the second by the bound used in §2. Equations (6) and (3), respectively, express their means at exponent $\gamma$ as

$$
 X_\gamma(k)-b(1-\gamma)\log k/k+O(k^{-1}).
$$

On the support of $\omega_k$, $\log c/c=(1+o(1))\log k/k$ uniformly. Therefore

$$
 X_\alpha(k)-\int X_\beta(c)\,d\omega_k(c)
 =-b(\alpha-\beta)\log k/k+o(\log k/k).
 \tag{32}
$$

Taking absolute values or signed limits proves Theorem 3. In particular, the claim about $A$ is a constraint purely on integrals of fourth powers and the spectral projector, regardless of any nodal-set conjecture.

## 8. The actual Gaussian spectral superposition

For comparison let

$$
 Y_k(x)=\sum_j \sqrt{W((k_j-k)/w)}\,\xi_j\phi_j(x),\qquad
 \xi_j\ \text{independent standard real normals},
$$

$$
 \kappa^2=\langle k_j^2\rangle.
$$

The superposition satisfies

$$
 \frac{\mathbb E\,\mathcal H^{s-1}(\{Y_k=0\}\cap\Omega)}{\rho V\kappa}
 =1-
 \begin{cases}
 b\log(k/w)/k+O(k^{-1}),&s=2,\\
 (S/V)I_s/k+o(k^{-1}),&s\ge3 .
 \end{cases}
 \tag{33}
$$

The root mean square frequency avoids a bulk bandwidth bias. In particular (33) does not assert the same subleading coefficient if the denominator is changed to $k$.

Here are the details needed to apply (23) to (11). The first blocks of $\widetilde M^{\rm com}$ use the additional factor $(\lambda/\kappa)^l$ at total derivative order $l=0,1,2$ relative to (17). This factor and its rescaled derivatives obey the same uniform variation bounds. For the direct part the only nonzero changes are the second moments, multiplied by
$\int\lambda^2d\nu_k/\kappa^2=1+O(1/k)$, with $\lambda=kr_*$ in the integral. To check this precision, integrating the sharp ball asymptotics used in (20) yields the global counting function $V|\mathbb S^{s-1}|\lambda^s/(s(2\pi)^s)+O(\lambda^{s-1})$. Indeed the reflected ball is bounded by $C\lambda^s(1+\lambda d)^{-(s+1)/2}$ by radial Fourier integration (the polar slice has exponent $(s-1)/2$), and the planar correction bound in (20) integrates to $O(\lambda^{3/4})$ by splitting at $\lambda^{-1/2}$. The interior uses Theorem 1.1 of the same projector input. Apply Stieltjes integration by parts to the window times $(\lambda^2-\int\lambda^2d\nu_k)/k^2$. The main integral vanishes and the weight has total variation $O(w/k)$, so division by $N\asymp k^{s-1}w$ gives $O(1/k)$.

The reflected blocks still obey the first bound in (19), and in the second bound $t/T$ can be replaced by $(1+t)/T$, which gives the same integrated estimates. The $O(1/k)$ direct error contributes a negligible squared integral, including in the interior. The first-order term again integrates to zero, now by the definition of $\kappa$. The value variance is positive throughout the open domain for large $k$ by (22)'s Taylor argument near the wall, the positive reflected variance at bounded positive heights, and (17)–(19) at large heights. The coarea argument of §3 therefore gives the left side of (33) as $\overline{K(\widetilde M^{\rm com})}$. Apply (23) and §6. This proves (33).

## 9. Interpretation and scope

There are two distinct averages. Choosing an eigenmode and measuring its nodal set is the question asked. Superposing a whole spectral window with independent normal coefficients gives (33). In dimension two the latter procedure suppresses the reflected covariance beyond distance of order $1/w$. Its square accumulates a logarithm only from $1/k$ to $1/w$. Equations (1)–(4) quantify what is missing for the actual mean without changing the wavelength of any eigenmode. In higher dimensions the integrable nonlinear tail permits passage to the infinite half-space. The two-width obstruction shows why assuming Gaussian accuracy at the correction scale across many windows is problematic even for a polynomial statistic.

For context, the [fourth-chaos reduction for planar random waves](https://arxiv.org/abs/2007.04228) concerns fluctuations of a Gaussian wave. The [square billiard boundary-effect study](https://arxiv.org/abs/1903.10602) treats a Gaussian ensemble at degenerate arithmetic energy levels. Here the deterministic reduction, the nonzero shift (32) for fixed eigenbases and the smooth-window calculation address different quantities. We make no priority claim based on a search alone.

The spectral input is stated explicitly in §4. No estimate on mixing, quantum ergodicity rate, or small values of deterministic jets has been presumed. In particular (2) contains an unbounded test near simultaneous small value and gradient. Bounding it at one fixed width, or proving the nonzero asymptotic in (4), is the remaining step. The theorems neither establish nor refute the proposed mean for chaotic eigenmodes.

### Verification scope

The accompanying program checks finite identities by exact polynomial and rational calculations. These include the three-dimensional divergence numerator in (9), the tilt expansion (14), the distinction between the raw coefficient $1/8$ in (5) and its paired coefficient $3/8$ in (21), the vanished integrated linear term, the powers used in (24), the constants in (27)–(28), and the sign in (32). As a separate finite example it compares the $(3,4),(4,3)$ doublet of the square $(0,\pi)^2$ with its rotation of cosine $4/5$ and sine $3/5$. Orthogonality allows exact Fourier integration since the scalar products of interest are even in each variable. The two empirical quartics differ while their paired values agree. The square is only an algebra check. The analytic estimates, cited projector theorem and limiting arguments are mathematical parts of the proof. The program is not a formal proof assistant or a numerical test of chaos.
