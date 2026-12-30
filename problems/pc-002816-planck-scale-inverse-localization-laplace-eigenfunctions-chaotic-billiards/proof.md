# Quantitative inverse localization by exact bouncing-ball modes in circular stadia

**PC-2816 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

Let $R=\pi/2$, $t>0$, $L=Rt$. Take the **Dirichlet** stadium $S_t$ whose open rectangle is $Q_t=(-L,L)\times(-R,R)$ and whose wings are semicircles of radius $R$. The joining diameters belong to the domain. Put
$$
 C_t=\sqrt{2/(\pi L)}=2/(\pi\sqrt t),\qquad
 v_{nk}(x,y)=C_t\sin(k(x+L)/t)\sin(n(y+R))\,1_{Q_t},
 \qquad e_{nk}=n^2+k^2/t^2 .
$$
Each $v_{nk}$ has unit norm. All unqualified norms on a domain are for Lebesgue $L^2$. Fix any compact parameter interval $I\Subset(0,\infty)$ of positive length. Constants can depend on $I$.

**Theorem 1 (individual modes).** There is an exceptional set $\mathcal E\subset(0,\infty)$ of Hausdorff dimension at most $1-1/12000$. For each fixed $t\notin\mathcal E$, in every sufficiently large dyadic block $M\le n<2M$, all but $O(M^{1-1/4000})$ integers $n$ have the following property. Write $N=n^{1/2000}$. Simultaneously for **every** integer $1\le k\le N$ the interval
$$
 [e_{nk}-N^{-2},e_{nk}+N^{-2}]
$$
contains just one eigenvalue $\lambda_{nk}$, simple in the full stadium, with a real unit eigenfunction of suitable sign satisfying
$$
                     \|u_{nk}-v_{nk}\|^2\le C N^{-1}.             \tag{1}
$$
In particular there are $\gtrsim M^{1+1/2000}$ distinct such eigenvalues in a block, counted by their vertical indices. Density one here refers to the vertical integers. The selected family has zero density in the whole Laplace spectrum by the leading Weyl law.

**Theorem 2 (local profiles).** Fix any such stadium and any patch and frame as in the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002816/). Write $d(z)=E_z^T(0,1)^T$. For $z_0\in U\cap\overline Q_t$ the targets include **every**
$$
         \varphi(X)=a\sin(d(z_0)\cdot X+\beta),
              \qquad |a|\le C_t,\qquad \beta\in\mathbb R.       \tag{2}
$$
The zero target works in every patch, including a patch entirely in a wing. For every sufficiently large good $n$ of Theorem 1 and **each** $N/2\le k\le N$, the same $u_{nk}$ realizes all these targets on target-dependent sets. More precisely put $\eta=N^{-1/12}$. For any fixed nonnegative integer $j$, on a set of area at least $c\eta^6$ within distance $O(\eta^2)$ of $z_0$,
$$
 \big\|u_{nk}(z+E_z\,\cdot/\sqrt{\lambda_{nk}})-\varphi
        \big\|_{C^j(\{|X|\le\eta^{-1}\})}\le C_j\eta .           \tag{3}
$$
Here $z_0$ is fixed, and for the wing assertion one may take any interior wing point of $U$. Constants are uniform in $a,\beta$. In addition, at almost every **fixed** $z\in Q_t$ the empirical laws of profiles over the good pairs in dyadic blocks converge locally smoothly in distribution to
$$
        X\longmapsto C_t\sin\alpha\,\sin(\beta+d(z)\cdot X),      \tag{4}
$$
where the two angles are independent uniform angles. The statement holds for any choice of frame at that point. At almost every wing point the corresponding law is concentrated on zero.

**Theorem 3 (prescribed center with rates).** For each $t$ of Theorem 2, outside a set of centers of Hausdorff dimension at most $2-1/4800$ both the law above and the following stronger approximation statement hold. Put $P=M^{1/2000}$ and $\epsilon_M=P^{-1/12}$. Fix such a center $z$ and a derivative order $j$. In every sufficiently large dyadic block, **each** target (2) with $z_0=z$ in the rectangle has error at most $C_j\epsilon_M$ on the ball of radius $\epsilon_M^{-1}$ at that very center for at least $c\epsilon_M^2 MP$ distinct exact eigenfunctions of Theorem 1. In a wing this conclusion holds for zero. Thresholds can depend on $t,z,j$, uniformly in the target parameters. The exceptional set of centers can depend on $t$.

These are assertions about individual exact eigenfunctions, with no freedom to renormalize locally. An arbitrary radius $r$ of the caps follows by scaling space by $r/R$, eigenvalues by $(R/r)^2$ and unit function amplitudes by $R/r$, so the maximum in (2) is $1/(r\sqrt t)$ there. The conclusions settle the card's quantifiers for the indicated data only. They leave general waves, other geometric directions and amplitudes, nonzero targets deep in the wings, exceptional fixed lengths, exterior Neumann conditions and closed hyperbolic surfaces open. The law (4) pertains only to the selected modes and gives no obstruction to different profiles on other sequences.

### Prior results and what changes here

The [source preprint, introduction and Appendix A](https://arxiv.org/pdf/2502.01291) discusses the random-wave route. [Bouncing-ball modes in ergodic billiards, Theorems 1–2](https://arxiv.org/pdf/2609.36501) varies a horizontal stretch including the wings. Two public tracker contributions are particularly important.

* [PC-7256, issue 9442](https://github.com/OpenRSI-Foundation/physics-commons/issues/9442) develops the complex-length method for circular caps. Denote its pinned [guide argument](https://github.com/bochencs/pc7256-bunimovich-stadium-rectangle-scarring/blob/b2c10e98e66a5647dbaec6ee3356191acbb9a978/GUIDE-7256.md) by G and its [observation](https://github.com/bochencs/pc7256-bunimovich-stadium-rectangle-scarring/blob/b2c10e98e66a5647dbaec6ee3356191acbb9a978/OBSERVATION-7256.md) and [junction](https://github.com/bochencs/pc7256-bunimovich-stadium-rectangle-scarring/blob/b2c10e98e66a5647dbaec6ee3356191acbb9a978/JUNCTION-7256.md) arguments by O and J.
* [PC-6797, issue 14349](https://github.com/OpenRSI-Foundation/physics-commons/issues/14349), specifically [the pinned proof, Theorem 3 and Appendices A–C](https://github.com/hmyuuu/OP/blob/bd75d03c1e1d003a2cde835839a1a213c868b60f/problems/pc-006797-bounded-laplacian-counts-bouncing-ball-windows-fixed-stadium/proof.md), denoted by P, already gives qualitative norm approximation and simplicity for each fixed $k$ on a subsequence for almost every $1\le t\le2$. Thus even the elementary qualitative consequence for vertical waves in that range should be distinguished from the new estimates.

These are public proof submissions, subject to review. The principal new estimate here is a power bound on the threshold response. The new argument in §3 replaces the qualitative propagation step of G §4. It compares **two currents with a controlled volume term** using a fourth horizontal derivative inside the disk and a weighted angular average at its rim. This permits polynomially shrinking windows, a growing range of $k$, a density estimate in every dyadic block, a dimension drop and the shrinking spatial tolerances in (3). We give the details of the inherited estimates too. The only specialized compactness input needed for the count is isolated in §5 and derived in the appendix following O, J and P. Background facts used include Sobolev trace and elliptic estimates, the spectral theorem, min-max, harmonic measure, Plancherel and the $L^2$ boundedness theorem for smooth order-zero Weyl operators. No random-wave or spectral spacing hypothesis is imposed.

## 2. The infinite guide and preliminary bounds

Translate the right cap center to the origin. Let $Y=(-R,R)$, $\Gamma=\{0\}\times Y$, $C=\{x>0,\ x^2+y^2<R^2\}$ and $\Sigma$ its circular rim. Attach the entire strip $x<0,\ y\in Y$ to $C$, with exterior Dirichlet wall. Set
$$
 h=1/n,\quad z=n^2+i,\quad e_m(y)=\sqrt{2/\pi}\sin(m(y+R)),
 \quad q_m=\sqrt{z-m^2}=p_m+i b_m,\quad p_m,b_m>0,\quad 2p_m b_m=1 .
$$
Let $G$ be the $e_n$ trace coefficient of the guide resolvent of $\delta_\Gamma e_n$ at $z$. Our goal is
$$
                              |G|\lesssim h^{1/80}.              \tag{5}
$$
The source lies in the dual of the form domain. For the estimates use
$T=|G|+h^{1/4}$, $S=T^{-1/2}$, and let $u$ be the resolvent applied to $S\delta_\Gamma e_n$. Thus $S\le h^{-1/8}$. With $g=u|_\Gamma$, $d=u_x|_{0+}$ and diagonal $Q=(q_m),\ P_0=(p_m)$,
$$
 u(x,y)=\sum g_m e^{-iq_m x}e_m(y)\quad(x<0),\qquad
 d=-iQg-Se_n,\qquad g_n=SG .
$$
Indeed the derivative jump is $-Se_n$. Testing by $u$ yields
$$
 \sum p_m|g_m|^2=\|u\|^2_{x<0}\le\|u\|^2=S^2\operatorname{Im}G\le1,
 \qquad \|\nabla u\|\lesssim n.
$$
This also gives $|G|\le1/p_n$ by the unscaled inequality. For integrations by parts one can subtract $S\sin(q_n x)e_n/q_n$ cut off in the strip and zero in the cap. This removes the jump. Local Dirichlet regularity on the $C^{1,1}$ wall gives piecewise $H^2$ including the joining points.

Here are the preliminary estimates from the method of G §§1–3, keeping the source factor. Write $D=\partial_\nu u$ on $\Sigma$, $B=\int_\Sigma \nu_x|D|^2$, $\nu_x=x/R$. Translation and horizontal dilation on the cap give
$$
 \begin{split}
 B&=2\sum p_m^2|g_m|^2+O(S^2+1+\|u_x\|_C),\\
 2\|u_x\|_C^2+\sum b_m |g_m|^2
    &\le RB+O(1+\|u_x\|_C).
 \end{split}                                                     \tag{6}
$$
In fact the translation interface term is $\|d\|^2+\sum(n^2-m^2)|g_m|^2$, and $|q_m|^2+n^2-m^2=2p_m^2$. For $x\partial_x$ use the real energy difference $-\operatorname{Re}\int d\bar g=-\sum b_m|g_m|^2+S\operatorname{Re}g_n$, where $S|g_n|\le1$. The imaginary shift costs at most twice the product of the solution and multiplier norms. Since $p_m\le n+1$, these imply $B+\|u_x\|_C^2\lesssim n$. The multiplier $x^2(y\partial_y+1/2)$ gives $\|xu_y\|_C^2\lesssim n$ since its rim term is $O(B)$ and the cross term is bounded by $4R\|u_x\|_C\|xu_y\|_C$. The divergence correction is bounded and the shift costs $O(1+\|xu_y\|_C)$. Testing with $x^2\bar u$ now yields
$$
          \|h u_x\|_C+\|xu\|_C+\|x h\nabla u\|_C\lesssim\sqrt h. \tag{7}
$$

For $m>n$ apply the bilinear Green formula to $e^{iq_m x}e_m$ in $C$. The interface determinant has modulus $2|q_m g_m|$. On the rim $|e_m(y)|\lesssim m x^2$ by the endpoint zeros. Cauchy–Schwarz with weight $\nu_x$ and $\int_\Sigma e^{-2b_m x}x^3\,ds\lesssim b_m^{-4}$ gives
$$
 |g_m|\lesssim \sqrt B\,m/b_m^3,\quad
 \sum_{m>n}|g_m|^2\lesssim B/n,\quad
 \sum_{m>n}|q_m g_m|^2\lesssim B.                               \tag{8}
$$
Sum using $b_{n+j}^2\ge nj$ for $j\le n$ and $b_m\gtrsim m$ for $m>2n$. Together with the strip estimate this yields
$\|g\|\lesssim1,\ \|Qg\|\lesssim\sqrt n,\ \|g_y\|\lesssim n$.

For $c=Qg$ we also need
$$
                     \|y P_0^{1/2}c\|\lesssim n^{3/4}.           \tag{9}
$$
The angular derivative $w=(x\partial_y-y\partial_x)u$ solves the same homogeneous equation in $C$ with zero rim trace. Its interface data are $-yd,\ g_y+yQ^2g$ for value and right derivative. Consequently
$0\le\|w\|^2_C=\operatorname{Im}\int_Y(g_y+yQ^2g)\overline{-yd}$.
These pairings hold by density in the zero-extension $H^{1/2}_{00}$ trace space, since $w$ vanishes on the arc, and $y$ is nonzero at the endpoints so $d$ has that trace regularity too. With $M_y$ multiplication by $y^2$, the leading term is $-\operatorname{Re}\langle c,M_y Qc\rangle$ in the convention conjugate-linear first. The $g_y$ term is $O(n^{3/2})$. Pairing $Q^2g$ against $S y^2 e_n$ costs $O(Sn)$ by moving $\bar z+\partial_y^2$ onto $y^2 e_n$.

The difference between the Hermitian part of $M_y Q$ and $P_0^{1/2}M_y P_0^{1/2}$ has entries
$$
 \tfrac12(M_y)_{ml}\big((\sqrt{p_m}-\sqrt{p_l})^2+i(b_l-b_m)\big).
$$
Its norm is $O(\sqrt n)$. Indeed $(M_y)_{ml}=a_{m-l}-a_{m+l}$ with $a_j=(1+(-1)^j)/j^2$ for $j\ne0$, by cosine integration. The variations of $p_m$ and of $b_m-m$ are bounded by $C\sqrt{n|m-l|}$, by the square-root difference in one quadrant below $2n$, and bounded derivatives and $O(n)$ size above $2n$, splitting at the join. These differences give summable rows and columns after multiplication. The remaining $(l-m)(M_y)_{ml}$ is bounded by discrete Hilbert transform on the two parity classes for the difference kernel (bounded sawtooth Fourier multiplier), and the sum kernel is dominated by $C/(m+l)$, bounded by Schur's test with weights $m^{-1/2}$. Truncation and $\|c\|^2\lesssim n$ prove (9).

## 3. A quantitative current comparison

Set $s=h^{1/3}$, $\tau=h^{3/20}$, $\ell=h/\tau$. On the open disk of radius $R$ define $U$ by using $u$ on the right and $u-S\sin(q_n x)e_n/q_n$ on the left. The value and first derivatives match, so $(-h^2\Delta-1-ih^2)U=0$ throughout. Only $x\ge-3s$ will matter. In this part of the disk
$$
 \|U\|+\|h\nabla U\|\lesssim1,\qquad
 \|hU_x\|+\|xU\|+\|xh\nabla U\|\lesssim\sqrt h.                 \tag{10}
$$
On the right use (7). On each strip slice the bounds for $u,hu_y,hu_x$ are $O(1),O(1),O(\sqrt h)$ by (8) and the trace bounds. The weight $x$ gains $O(s^{3/2})$ in the integrated norms. The subtracted term has size $O(S|x|)$ also after a scaled vertical derivative, and its scaled horizontal derivative is $O(hS)$. These costs fit (10).

Let $A$ average rotations about the origin with a nonnegative smooth kernel supported in $[-\ell,\ell]$ obtained by dilating a fixed unit integral bump. Put
$$
               V=AU,\qquad W=(h\partial_x)^4 V .
$$
Both solve the homogeneous equation throughout the disk. On the right rim where $\cos\theta>2\ell$ (polar angle $\theta$ from the positive horizontal axis), $V$ vanishes. No wall condition on $W$ is used. Let $\chi(r)$ be a smooth nonincreasing radial cutoff, one up to $R/3$ and zero from $2R/3$ on. Let $b(x)$ increase smoothly from zero at $-2s$ to one at $-s$, with $0\le b'\lesssim1/s$. Set $H(f)=\operatorname{Im}(\bar f h\nabla f)$, so $\operatorname{div}H(f)=-h|f|^2$ for either solution.

### 3.1. Comparing the currents on the annulus

Write $c_\theta=\cos\theta$, $D_r=h\partial_r$, $D_\theta=h\partial_\theta$. On $R/3\le r<R,\ x\ge-2s$, for fixed $j\ge0$ and $l=0,1$,
$$
 \|D_\theta^j D_r^l V\|\lesssim_j\tau^j,\qquad
 \|c_\theta D_\theta^j D_r^l V\|\lesssim_j\tau^j\sqrt h .        \tag{11}
$$
Differentiate the averaging kernel for the angular derivatives. The radial derivative commutes with rotations, and shifting the weight through the average costs $O(\ell)\le O(\sqrt h)$. This proves (11) from (10).

On the support of $\chi'$ with $x\ge-2s$,
$$
 \|W-c_\theta^4 V\|+\|D_r W-c_\theta^4 D_r V\|
                         \lesssim \tau\sqrt h+\tau^4+h.        \tag{12}
$$
Indeed $h\partial_x=c_\theta D_r-r^{-1}\sin\theta D_\theta$. Commuting derivatives past smooth coefficients costs $O(h)$ in these norms, since
$$
 D_r^2V=-(1+ih^2)V-(h/r)D_r V-r^{-2}D_\theta^2 V
$$
reduces any fixed higher radial derivatives to (11) with bounded coefficients. Modulo $O(h)$ the fourth power is the ordinary binomial. The pure radial term reduces to $c_\theta^4(1+r^{-2}D_\theta^2)^2 V$. Every term other than $c_\theta^4V$ either contains both $c_\theta$ and an angular derivative, or contains at least four angular derivatives. The same reduction holds with one extra radial derivative. In particular no estimate on high angular derivatives of the unaveraged wave is required. This proves (12).

Choose $F(\theta)=c_\theta^4\psi(c_\theta/\tau)$ with a smooth cutoff zero below 1 and one above 2. On this annulus $c_\theta^4$ can be replaced by $F$ in (12) at cost $O(\tau^4)$, since on the negative side $|c_\theta|\lesssim s$. In particular the error is $O(h^{3/5})$ and the compared norms are $O(\sqrt h)$. On the support of $F$ in the annulus $b=1$. More explicitly, the error when comparing currents comes from products of an error of norm $O(h^{3/5})$ with a term of norm $O(h^{1/2})$. Thus
$$
  \int b\,\nabla\chi\cdot H(W)
       =\int F^2\nabla\chi\cdot H(V)+O(h^{11/10}).
$$
The right integral is $O(h^2+h\tau)$ by testing the current identity for $V$ with $(1-\chi)F^2$. There is no boundary flux because $F$ stays on the zero-trace part of the rim. The angular term is bounded by a constant times
$\|F'V\|\|F D_\theta V\|\lesssim h\tau$ by (11) and $|F'|+|F|\lesssim |c_\theta|$.

Test the current identity for $W$ by $b\chi$. The volume term $h\int b\chi|W|^2$ is $O(h^2)$. Indeed $\|h\partial_x V\|\lesssim\sqrt h$ in a slightly enlarged region by (10), since a rotation introduces an $O(\ell)$ multiple of $h\partial_y U$. Apply the interior scaled derivative estimates to this solution on balls of radius $O(h)$ with bounded overlap, possible since $h\ll s$. We conclude
$$
                   \left|\int b'\chi H_x(W)\right|
                              \lesssim h^{11/10}.              \tag{13}
$$

### 3.2. Computing that current in the strip

Use the strip wave $u_< =\sum_{m<n}g_m e^{-iq_m x}e_m$. For $-3s\le x\le-s/2$ and integers $4\le j\le6$,
$$
 \|(h\partial_x)^j u_<\|_Y+\|h\partial_y(h\partial_x)^j u_<\|_Y
       \lesssim\sqrt h,\qquad
 \|y(h\partial_x)^j u_<\|_Y\lesssim h^{3/4}.                    \tag{14}
$$
The first bound uses $|hq_m|\lesssim1$ and $\|Qg\|\lesssim\sqrt n$. To see the second put $a=P_0^{1/2}c$, so $\|a\|\lesssim n$ from $\sum p_m|g_m|^2\le1$ on the open channels and (8) on the closed ones. The wave derivative has coefficients, up to a constant of modulus one,
$$
     B_m a_m,\qquad B_m=1_{m<n}\,h^j q_m^{j-1}p_m^{-1/2}e^{-iq_m x}.
$$
Uniformly $|B_m|\lesssim h^{3/2}$ and
$|B_{m+1}-B_m|\lesssim h^{3/2}(h^{1/2}+s)$. For detail, on $1\le m\le n-1$ interpolate in the index. There $p\asymp|q|\gtrsim\sqrt n$, $|q'|\lesssim n/p$. With $v=p/n$ the prefactor has size $O(h^{3/2}v^{j-3/2})$ and its derivative is $O(h^{3/2}h v^{j-7/2})$. The exponential derivative contributes at most $O(h^{3/2}s v^{j-5/2})$ to the product. At the last jump $v=O(\sqrt h)$. Now $\sin y=-\cos(y+R)$ shifts sine coefficients by one in both directions with factor $-1/2$ (the zero sine drops out). Commute it past $B$ using the difference bound and apply (9) to $\sin y\,a$. Since $|y|\lesssim|\sin y|$ on $Y$, this proves (14).

On the enlarged strip the modes $m>n$ are negligible to all powers of $h$ after any fixed scaled derivatives, by $e^{-b_m s/2}$, $b_m\gtrsim\sqrt{n(m-n)}$ and (8). The corrected $n$th term and its scaled vertical derivative after $j$ horizontal derivatives cost $O(h^j(1+S))$. For mixed derivatives of total order at most 6 without the four horizontal factors, bounded slice norms suffice and follow from the same series there.

In $-2s<x<-s,\ r\le 2R/3$, use $L^2$ with measure $dx\,dy/s$. Then for $j=4,5$,
$$
 \|(h\partial_x)^j V-(h\partial_x)^j u_<\|\lesssim h^{3/5}.     \tag{15}
$$
Moving $(h\partial_x)^j$ through the rotations costs $O(\ell)$ by the mixed bounds, since the rotated region stays in the enlarged strip. On $(h\partial_x)^j U$, the scaled angular derivative $xh\partial_y-yh\partial_x$ has norm $O(s\sqrt h+h^{3/4})$ by (14). Integrating along rotations costs at most this bound times $\ell/h=1/\tau$, proving (15). All these estimates use the larger strip with the same measure normalization, so no slice restriction of a rotated $L^2$ bound is needed.

Replace the factors of the current in (13) using (15), at cost $O(h^{11/10})$. Extend to the full transverse interval with $\chi$ replaced by one, at cost $O(h^{3/2})$ by (14) on $|y|\ge R/4$. Orthogonality now gives the exact signed current of $\partial_x^4$ on the outgoing modes. Since $b_m\lesssim 1/\sqrt n$ there and $\int b'=1$,
$$
 \int b'(x)\sum_{m<n}h p_m |h q_m|^8 |g_m|^2e^{2b_m x}\,dx
          \lesssim h^{11/10},\qquad
 \sum_{m<n}p_m |g_m|^2(hp_m)^8\lesssim h^{1/10}.
$$
Hölder interpolation against $\sum p_m|g_m|^2\le1$ gives $\sum_{m<n}p_m^2|g_m|^2\lesssim n h^{1/80}$. The other $p_m$ are bounded. By (6) and (8),
$$
 B\lesssim n h^{1/80},\qquad \|d\|/\sqrt n+\|g-g_n e_n\|
                                      \lesssim h^{1/160}.       \tag{16}
$$
For the lower trace modes use $p_m\gtrsim\sqrt n$, and for $d$ use $|q_m|\lesssim p_m$ on these modes.

### 3.3. Recovering the threshold coefficient

Use the two probes of G §5. For $a=1/2,3/2$ let $\zeta_a=\sqrt{(n+a)^2-z}$ with positive real part and put
$v=\sum_a e^{-\zeta_a x}\sin((n+a)(y+R))$. On the rim the endpoint values cancel at $x=0$, giving the bound
$C e^{-c\sqrt n x}(\sqrt n x+n x^2)$ by subtraction and $R-|y|=O(x^2)$. Thus $\int_\Sigma|v|^2/\nu_x\lesssim1$. Green's formula gives
$|\int_Y(dv-gv_x)|\lesssim\sqrt B$ at the diameter. Divide by $\sqrt n$ and apply (16). After removing the factor $\sqrt{2/\pi}$ the coefficient of $g_n$ up to sign is
$$
    \sum_{a=1/2,3/2}\frac{\zeta_a}{\sqrt n}\sin(\pi a)
       \left(\frac{1}{2a}-\frac{1}{2(2n+a)}\right)
$$
by integration of the sine products. The real part of this sum exceeds $3/8$ for $n\ge64$ since $\sqrt{2a}\le\operatorname{Re}(\zeta_a/\sqrt n)\le\sqrt{2a+(a^2+1/2)/n}$. The absolute value of the full coefficient tends to
$\sqrt{2/\pi}\,(1-1/\sqrt3)>0$. Hence $|G|/\sqrt T=|g_n|\lesssim h^{1/160}$. Squaring and using $T=|G|+h^{1/4}$ proves (5), separating $|G|\le h^{1/4}$ if necessary.

## 4. From the guide to moving spectral windows

Work on the translated right half, with rectangle $(-L,0)\times Y$. The artificial boundary at $-L$ is Dirichlet or Neumann according to odd or even reflection. In both cases the exterior wall is Dirichlet. Use half-domain unit eigenvectors $u_j$, counting both lists with multiplicity, with energies $\lambda_j$ and $f_{jm}(x)=\int_Y u_j(x,y)e_m(y)\,dy$. Take a basis with definite $y$ parity. Put
$$
 P_{j,<}=\sum_{m<n}\|f_{jm}\|^2,\qquad P_{j,=}=\|f_{jn}\|^2
$$
on the straight interval. We need two estimates, a quantitative version of P §§2–3,6. First,
$$
 H_n(t)=\sum_j\frac{|f_{jn}(0)|^2}{1+(\lambda_j-n^2)^2},
 \qquad \int_I H_n(t)\,dt\lesssim n^{-1/80}.                  \tag{17}
$$
Second, with $N=n^{1/2000}$ and $A=N^{-2}$, for each $1\le k\le N$,
$$
 \int_I\sum_{|\lambda_j-e_{nk}(t)|\le 2A}P_{j,<}\,dt
                          \lesssim A .                        \tag{18}
$$

We detail the uniformity in these statements. Fix a distance $r$ from the interface, either zero or in a compact cell $[d/2,d]$ with $0<2d<\min_{t\in I}L$. Place a source $e_l\delta_{x=-r}$ there. Retain the part to its right and eliminate the left rectangle of length $w$, physically $L-r$. For $z'=n^2+b+iD_0$ use $q_m=p_m+i b_m=\sqrt{z'-m^2}$ temporarily, so $2p_m b_m=D_0$. The boundary derivative contributed by the rectangle is $T_m=q_m\cot(q_m w)$ for the Dirichlet end and $-q_m\tan(q_m w)$ for the Neumann end. With $u+iv=q_m w$ and $\sigma=1,-1$ respectively,
$$
 D_m=-\operatorname{Im}T_m=
 \frac{p_m\sinh(2v)-\sigma b_m\sin(2u)}
      {\cosh(2v)-\sigma\cos(2u)}.                              \tag{19}
$$
Keep $\operatorname{Re}w$ in a fixed positive interval enclosing all physical lengths in its interior and $\operatorname{Im}w\ge0$.

We use $(b,D_0)=(0,1)$ or $0<b_*\le b\lesssim_I N^2$, $D_0=3A$, with $b_*$ fixed. For $m<n$, $p_m\gtrsim\sqrt{n(n-m)}$, so $v\gtrsim_I b_m$ implies $p_m\sinh(2v)\ge 2b_m$ for large $n$. Hence $D_m\ge(p_m/2)\tanh v$ and $D_m\gtrsim p_m$ at heights $\ge1/p_m$. For $m>n$, $b_m\gtrsim\sqrt{n(m-n)}$ and $\sinh(2v)\ge4b_m^2/D_0$ eventually even at height zero, yielding $D_m\gtrsim p_m$. For $m=n$ in the first case the real-length value is strictly positive by the interval energy identity $D_m=D_0\int|v_m|^2$ for the solution normalized to value one at the section. It stays bounded below in a fixed shallow strip by continuity. In the second case $p_n\ge\sqrt{b_*}$, and the same large-$p$ estimate works if $p_n$ exceeds a fixed sufficiently large number. In the bounded remaining range use the numerator of (19) on the real axis, with $a=\operatorname{Re}w$,
$$
  p_n\sinh(2b_n a)-\sigma b_n\sin(2p_n a)
          \ge b_n(2p_n a-|\sin(2p_n a)|)>0 .
$$
It increases with height since the derivative is at least $2(p_n^2-b_n^2)>0$. Thus the half disks used below are admissible.

On the right part solve the variational equation
$$
 \int(\nabla u\cdot\nabla\bar v-z'u\bar v)+\sum_m T_m g_m\bar v_m=\bar v_l ,
$$
where $g_m,v_m$ denote section trace coefficients and the exterior wall trace vanishes. For fixed $z'$, $T_m=m+O_{z'}(1/m)$ locally uniformly. Subtract the coercive form with $1,m$ in place of $-z',T_m$. The difference is compact by interior compactness and trace truncation using $\sum m|g_m|^2\lesssim\|u\|_{H^1}^2$ from the zero-extension trace theorem. Testing gives
$$
 D_0\|u\|^2+\sum D_m|g_m|^2=\operatorname{Im}g_l,\qquad
                         |g_l|\le 1/D_l .                     \tag{20}
$$
The homogeneous problem has trivial kernel, so the Fredholm inverse exists. Local uniform truncation of the subtracted forms gives holomorphy inside and continuity on the base. In particular $\operatorname{Im}g_l$ is nonnegative harmonic. On the real axis the spectral expansion reads
$$
       \operatorname{Im}g_l=\sum_{j\text{ in sector}}
       \frac{D_0 |f_{jl}(-r)|^2}{(\lambda_j-n^2-b)^2+D_0^2}.   \tag{21}
$$
The form-dual source suffices by resolvent testing. All aggregated projection quantities are measurable by continuous form identification under variation inside the straight part, and approximation of spectral indicators.

For (17) take $l=n,r=0,(b,D_0)=(0,1)$. At a fixed positive small height the coefficients for $m\ne n$ differ from the infinite guide's $-iq_m$ by $O(|q_m|e^{-c(p_m+b_m)})$, while the $n$th difference is bounded. Subtract the two variational equations using each solution conjugated as test for the other. This bounds $|g_n-G|$ by
$$
 C|g_n G|+\sum_{m\ne n}|T_m+iq_m|\,|g_m g_m^\infty|,
$$
where $g^\infty$ uses the unit guide source. The sum is $O(e^{-c'\sqrt n})$ by (20), its infinite analogue, $1/p_m=2b_m$ and weighted Cauchy–Schwarz. As $|g_n|\lesssim1$, (5) now bounds $|g_n|$ by $O(n^{-1/80})$ at this height.

For a half disk of radius $\rho$ above the real axis, harmonic measure from height $\rho/2$ at the central abscissa has density on the diameter at offset $x$ equal to
$$
 \frac1\pi\left(\frac{\rho/2}{x^2+\rho^2/4}
              -\frac{2\rho}{x^2+4\rho^2}\right)
$$
by reflection and disk inversion. It is $\ge1/(2\pi\rho)$ for $|x|\le\rho/2$. Cover $I$ in length coordinates by finitely many such middle intervals of fixed small radius. Positivity and (21) give (17).

For (18) first freeze $b=k^2/t_0^2$ for a parameter $t_0\in I$. For $l=m<n$ use half disks of radius $2/p_m$ over a subinterval $J$ in parameter, translated and scaled to the length coordinate. By (20) their poles cost $O(1/p_m)$. At most $1+R|J|p_m/2$ disks suffice. Hence the integral over $J$ of $\operatorname{Im}g_m$ is $O(|J|/p_m+1/p_m^2)$. Integrate also over $d/2\le r\le d$. For the indicated energies the straight coefficient is a sine or cosine of horizontal frequency $\sqrt{\lambda_j-m^2}\gtrsim\sqrt n$ times a constant. Its entire squared norm is bounded by a uniform multiple of its cell integral, by the elementary oscillatory integral. Summing (21) gives
$$
 \int_J\sum_{|\lambda_j-n^2-b|\le 3A}P_{j,<}\,dt
           \lesssim A\left(|J|+(1+\log n)/n\right).
$$
Here $\sum_{m<n}1/p_m=O(1)$ and $\sum_{m<n}1/p_m^2=O((1+\log n)/n)$. Partition $I$ into $O_I(1+N^2/A)$ intervals so the center changes by at most $A$ on each and freeze it there. The sum of interval errors is bounded, proving (18).

## 5. Isolation and stability of an individual eigenfunction

We first record the uniform implication
$$
 |\lambda_j-n^2|\le C_I N^2,\quad P_{j,<}<\gamma
                 \quad\Longrightarrow\quad P_{j,=}>3/4          \tag{22}
$$
for some $\gamma>0$ and all sufficiently large $n$. Choose $C_I$ large enough to cover the windows. This is the junction step. For clarity suppose it fails along a sequence with $P_{j,<}\to0$. In the straight part the $n$th coefficient has uniformly bounded supremum and first derivative $O_I(1+N)$ **for the windows in (18)**, since the offset is positive and the end condition fixes sine or cosine. For a general negative offset in (22) the normalized hyperbolic sine or cosine instead has supremum $O_I((1+N)^{1/2})$ and derivative $O_I((1+N)^{3/2})$ by integrating over the final length $(1+N)^{-1}$ or using the linear limit. More explicitly for rate $\kappa\ge1$ use the last length $\min(L/2,1/\kappa)$ and for bounded rates use compactness of the normalized ODE solutions.

Subtract the threshold mode multiplied by a smooth cutoff one at $x\le-2h^{1/4}$ and zero at $x\ge-h^{1/4}$. Its remaining squared mass is $O(h^{1/4}(1+N))=o(1)$. By orthogonality the new norm is at least $1/2$. Its residual under $-h^2\Delta-1$ is $o(h)$ by the ODE, the derivative bounds, the two cutoff costs $O(h^{-1/4}),O(h^{-1/2})$ and $hN^2=o(1)$. For $m=n+j'>n$, the old coefficients, writing $\kappa_m=\sqrt{m^2-\lambda_j}$, have the form
$$
 f_{jm}(x)=a_m(e^{\kappa_m x}\mp e^{-\kappa_m(2L+x)}),\quad
 |a_m|\lesssim\sqrt{\kappa_m}\|f_{jm}\|,\qquad
 \sqrt h\,\kappa_m\gtrsim\sqrt{j'}.                             \tag{23}
$$
Integrate on $[-1/\kappa_m,0]$ for the bound. Their total mass left of $-K\sqrt h$ is $O(e^{-cK})$. Cut the field off to zero near $-d$ with transition in $(-d,-d/2)$. There and on a slightly wider band it has $o(1)$ norm, hence $o(1)$ scaled gradient on the transition by the equation tested against a squared cutoff. This costs $o(h)$ in residual. Normalize to get a unit field satisfying the hypotheses of the appendix, including definite $y$ parity. By Appendix A there must be a nonzero demodulated limit. By (23) and Appendix B there cannot be one. This proves (22).

Define a strong good set for $n$ by $H_n\le N^{-11}$ and the condition that the total of $P_{j,<}$ over all $k\le N$ and all corresponding $2A$ windows is $<\gamma$. By (17), (18) and Markov's inequality its complement in $I$ has length
$$
       O(N^{11} n^{-1/80}+NA)=O(N^{-1}).                       \tag{24}
$$
At such a parameter every vector of the chosen basis in those windows satisfies (22).

In each of the two half-domain sectors the horizontal orthonormal basis with Dirichlet condition at the interface and the chosen end condition has eigenvalues $\nu_l=l^2/t^2$ for even $l$ in the Dirichlet sector or odd $l$ in the Neumann sector. With normalized horizontal modes $\phi_l$, put $v_l=\phi_l e_n$ extended by zero. Their normalized reflections are $v_{nl}$ up to sign. For $u_j$ and $v_l$ in the **same** sector, integration by parts gives, with $s_j=\lambda_j-n^2$,
$$
 |s_j-\nu_l|\,|\langle v_l,u_j\rangle|
       =\sqrt{2\nu_l/L}\,|f_{jn}(0)| .                         \tag{25}
$$
Across sectors the overlap is zero by orthogonality and (25) is not used. The sum of squared overlaps over $l$ is $P_{j,=}$. For $|s_j-\nu_k|\le2A$ the contribution from all $l\ne k$ is
$$
 \lesssim |f_{jn}(0)|^2\sum_{l\ne k}\frac{l^2}{(l^2-k^2)^2}
             \lesssim (1+N^4) H_n\lesssim N^{-7}.
$$
Thus each such unit vector has squared overlap $>1/2$ with the same $v_k$ in the full direct sum. Bessel's inequality permits at most one. Conversely (25) bounds the squared projection loss of $v_k$ outside the window of radius $A/2$ by
$$
  C k^2 H_n\sup_{|s-\nu_k|> A/2}
               \frac{1+s^2}{(s-\nu_k)^2}
       \lesssim N^6 A^{-2}H_n\lesssim N^{-1}.                  \tag{26}
$$
This proves existence, simplicity even in the doubled domain, and (1) by sign choice. The factor $1/\sqrt2$ in the reflection preserves norms. Neighboring levels of different vertical indices separate since $N^2=o(n)$.

### Parameter thickness and Hausdorff dimension

For $M\le n<2M$ these conclusions with radius $A$ persist at every $t'\in I$ within $M^{-3}$ of a strong good parameter $t$. Here are details needed because the norm estimate is for an individual mode. The map between stadia stretches $x$ by $t'/t$ in the rectangle and translates each wing by the joining displacement. It is bi-Lipschitz, preserves the form domains by pullback, and the mass and energy forms change by relative $O(\delta)$ with $\delta=|t'-t|$ by the elementary Jacobian formulas. Min-max moves relevant eigenvalues by $O(\delta M^2)=O(M^{-1})$ and the centers by $O(\delta N^2)$. Hence the $A/2$ and $2A$ margins give the claimed count.

Transport the original unit eigenfunction by composition to a vector $w$ at $t'$ of norm $1+O(\delta)$. The transported weak equation gives
$$
 |(q_{t'}-\lambda m_{t'})(w,v)|
           \lesssim\delta(M\|\nabla v\|+M^2\|v\|),
$$
where $q,m$ are energy and mass forms and $\lambda$ is the original eigenvalue. In the new orthonormal basis, duality with the energy-plus-$M^2$ norm gives
$\sum_i |\lambda'_i-\lambda|^2|w_i|^2/(\lambda'_i+M^2)\lesssim\delta^2 M^2$.
All other indices have gap at least $A$ from $\lambda$ for large $M$, so their total squared weight is $O(\delta^2 M^4/A^2)=o(N^{-1})$. The rectangle model transports up to a scalar $1+O(\delta)$. This proves persistence of (1) with a uniform enlarged constant.

Partition $I$ into equal cells of lengths comparable to and at most $M^{-3}$. Mark a pair (cell,$n$) if the cell has no strong good parameter for $n$. By (24) the sum of marked lengths over the block is $O(M^{1-1/2000})$. Cells marked for more than $M^{1-1/4000}$ indices have total length $O(M^{-1/4000})$, hence number $O(M^{3-1/4000})$. Their limsup has dimension at most $1-1/12000$ by summing the $d'$-powers of diameters over dyadic $M$ for every $d'>1-1/12000$. Outside that limsup the persistence argument applies. Take a countable exhaustion in $t$. This proves Theorem 1.

## 6. Wave profiles and their distribution

Work first a distance $>2(D+3)/\sqrt{\lambda_{nk}}$ from the edges of the rectangle inside it, or that far from the edges of one open wing inside the wing. Write $D\ge1$, $A=N^{-2}$, $\lambda=\lambda_{nk}$, $w=u_{nk}-v_{nk}$. For the admissible centers $Z$ in either region,
$$
 \int_Z \|w(z+E_z\,\cdot/\sqrt\lambda)\|_{C^j(B_D)}^2\,dz
        \lesssim_j (1+D)^2(N^{-1}+A^2/\lambda^2).              \tag{27}
$$
Here $B_D$ is centered at zero. In rescaled coordinates the equation for the difference has right hand side bounded in every fixed derivative by $O_j(A/\lambda)$, since the rectangle factors have scaled frequencies bounded by one and in the wing the model vanishes. Use the interior $C^j$ estimate on unit balls from the $L^2$ norm on doubled balls and smooth forcing, bounding each local norm by the one on $B_{D+3}$. Squaring and integrating, the ball integral is bounded by $\pi(D+3)^2\|w\|^2$ via Fubini since the frame maps each ball onto itself. This proves (27), with no differentiated frame.

Set $D=\eta^{-1}$, $\rho=\eta^2$. Inside the rectangle choose an axis-aligned square of side $\rho$ within $O(\rho)$ of $z_0$, at distance at least $\rho$ from its edges, contained in $U$. This works also at an interior joining diameter. Both $k\rho$ and $n\rho$ tend to infinity for $N/2\le k\le N$. Inside the square impose
$$
  |C_t\sin(k(x+L)/t)-a|\le\eta,\qquad
  \operatorname{dist}(n(y+R)-\beta,2\pi\mathbb Z)\le\eta .
$$
Each condition selects a fraction $\gtrsim\eta$ by full periods, choosing a short interval about a preimage even at the amplitude endpoints. Thus the area is $\gtrsim\rho^2\eta^2=\eta^6$. By (27) the area with difference norm exceeding $\eta$ is $O_j(N^{-1}\eta^{-4})=O_j(\eta^8)$. For the remaining centers the model differs from (2) in $C^j(B_D)$ by at most
$$
 C_j\big[\eta+(1+D)(\rho+N/n+N^2/n^2)\big]\lesssim_j\eta
$$
by smoothness of the frame, the horizontal displacement and $n/\sqrt\lambda=1+O(N^2/n^2)$. For a wing square and the zero target omit both phase restrictions. This proves (3). Any fixed ball, including a translated one, is eventually inside $B_D$. Taking sufficiently large good indices gives the strict tolerance, the specified cutoff and positive area required in the restricted cases.

For (4) take all good pairs in each dyadic block with $1\le k\le N$. On compact subsets strictly within a region, (27) for fixed integer $D,j$ bounds the integral of the average squared error over the pairs by $O_{D,j}(M^{-1/2000})$. This is summable over dyadic blocks, hence the average tends to zero almost everywhere, simultaneously on a countable exhaustion and for all these seminorms. One may use a rotation-invariant derivative norm or its uniform equivalent, proving the assertion simultaneously for frame choices. The model profile differs by $o(1)$ on each fixed ball in each fixed derivative from (4) with angles $k(x+L)/t,n(y+R)$ respectively. At almost every point both single-angle steps divided by $2\pi$ are irrational. For a nonzero integer coefficient on the first angle, summation over $k$ of the corresponding exponential is uniformly bounded by the geometric sum. For the first coefficient zero and the second nonzero, sum over all $n$ with monotone weights $\lfloor n^{1/2000}\rfloor$ by partial summation, then remove the negligible fraction of missing rows. Division by the number of pairs gives zero in both cases. The torus Fourier criterion gives independent uniform angles. The averaged difference tends to zero also in the bounded metric obtained by summing truncated seminorms with weights $2^{-j-D-1}$, by Cauchy–Schwarz and truncation. This proves weak convergence of the laws, understood on each fixed ball or after smooth extension outside growing interior balls. In particular each neighborhood of an allowed wave at a typical fixed point has positive lower frequency within these pairs.

### A quantitative statement at a fixed center

Here are the details for Theorem 3. Cover each open region by countably many compact rectangles strictly inside it and add the joining diameters to the exceptional set. On each compact rectangle, use a square mesh of side $M^{-1}$, keeping all cells meeting it. For each good pair call a cell bad if somewhere on the cell the rescaled difference in (27) has norm $>\epsilon_M$ on the ball of radius $\epsilon_M^{-1}$. Use an orthogonally invariant norm, taking suprema of Euclidean tensor norms of derivatives through order $j$. If a cell is bad, at **every** center of that cell the norm exceeds the same threshold on the ball of radius $\epsilon_M^{-1}+5$, since $\sqrt{\lambda_{nk}}\le3M$ eventually. In particular no derivative with respect to the center is used. Formula (27) bounds the total bad area for this pair by $O(P^{-1}\epsilon_M^{-4})=O(P^{-2/3})$.

Sum over the $\asymp MP$ pairs. Cells bad for a fraction greater than $P^{-1/4}$ have total area $O(P^{-5/12})$ and number $O(M^{2-1/4800})$. Summation over dyadic $M$ bounds the limsup dimension by $2-1/4800$. Take the union over the compact rectangles and $j$. At each remaining center the fraction of errors above $\epsilon_M$ tends to zero even for these growing balls. This strengthens the almost-everywhere comparison establishing (4).

For either normalized step $\theta=(x+L)/(2\pi t)$ or $(y+R)/(2\pi)$ in the rectangle we may also assume
$$
               \|q\theta\|_{\mathbb R/\mathbb Z}\ge c_z q^{-2}
                           \qquad(q=1,2,\ldots).
$$
Failure entails infinitely many approximations $|\theta-p/q|<q^{-3}$, including multiples in the rational case. At denominator $q$ the corresponding strips in a bounded rectangle need $O(q^4)$ squares of side $O(q^{-3})$. Summing shows the excluded dimension is at most $5/3$.

For any $H$ consecutive integer iterates of such a rotation, the pigeonhole approximation gives a reduced $p/q$ with $q\le H$ and $|\theta-p/q|\le 1/(qH)$, so $q\ge\sqrt{c_z H}$. In each complete block of $q$ consecutive iterates the points are within $1/H$ of a translated equally spaced grid, by absorbing the starting angle into the translation. Complete blocks use at least $H/2$ iterates. Every interval of length a fixed positive multiple of $\epsilon_M$ therefore captures $\gtrsim\epsilon_M H$ iterates for $H\asymp M$ or $H\asymp P$, since $\epsilon_M\sqrt P\to\infty$.

Apply this first to the vertical phase with $M\le n<2M$. Removing $O(MP^{-1/2})$ missing rows is harmless. In each retained row use $N/2\le k\le N$ to reach a length $\gtrsim\epsilon_M$ interval about a preimage of the desired amplitude. This gives $\gtrsim\epsilon_M^2 MP$ pairs for each target. Losing $O(P^{-1/4}MP)$ to the first estimate still leaves the claimed number since $\epsilon_M^2=P^{-1/6}$. The model comparison in (3) now has no frame drift and works on the stated larger ball with $\epsilon_M$ in place of $\eta$. In a wing only the error estimate is needed. This proves Theorem 3.

## Appendix A. Why mass cannot disappear at the junction

We include the compactness argument used in (22) to make the dependence on O §§1–5 and P Appendix A explicit. It needs no rate. Let $w_h$ be unit Dirichlet fields on a cap with adjoining fixed strip, zero near its left end, with
$$
 \|(-h^2\Delta-1)w_h\|=o(h),\qquad
 \lim_{K\to\infty}\limsup_{h\to0}
        \|1_{x<-K\sqrt h}w_h\|^2=0.                           \tag{28}
$$
We show some subsequence has a nonzero weak limit for one of
$h^{1/4}e^{-i\sigma y/h}w_h(\sqrt h X,y)$, $\sigma=\pm1$, after zero extension in $X$.

### A.1. Two waves

Write $w=w_h$. Integration against a fixed smooth real field $Z\cdot\nabla+\operatorname{div}Z/2$ gives
$$
 \int_{\partial}(Z\cdot\nu)|h\partial_\nu w|^2
  =2\operatorname{Re}\int\sum_{ij}(\partial_i Z_j)
                  h\partial_i\bar w\,h\partial_j w+o(1).
$$
Indeed $\|h\nabla w\|^2=1+o(1)$, the residual times the test norm is $o(1)$ and the divergence correction costs $O(h^2)$. Scaled energy and mass have the same limits against fixed smooth weights by the equation. Translation in $x$ gives vanishing $\nu_x$-weighted flux. Taking $Z=(x,0)$ gives $\|h\partial_x w\|\to0$, and $Z=(0,y\chi(x))$ supported away from zero on the right forces vanishing vertical energy there. By (28) mass and energy concentrate at $x=0$. Taking $Z=(x,y)$ bounds total flux since the normal weight equals $R$ on the relevant walls. Finally $Z=(0,f(y))$ with $f'\ge0$, $f'=1$ near the ends in collars of thickness $2\delta$, $|f|\lesssim\delta$, gives
$$
 \limsup_h\int_{|y|>R-\delta}(|w|^2+|h\nabla w|^2)\lesssim\delta. \tag{29}
$$
For the mass comparison insert a fixed smooth majorant in the doubled collar first.

Use $D_x=-i\partial_x$ and likewise for other variables in the appendices. On any compact interior $y$ interval containing zero, cut off horizontally near the axis within the domain, extending to the line. The new residual is $o(h)$ since cutoff derivatives act off the concentration. Apply a smooth horizontal frequency cutoff supported in $|hD_x|\le1/2$ and one near zero. This loses $o(1)$ in norm by horizontal energy and in scaled vertical derivative on smaller intervals by testing the omitted equation with a squared vertical cutoff. Write $Q_*=\sqrt{1-(hD_x)^2}$ on that band. For the result $v$, the half sums $(v+\sigma Q_*^{-1}hD_yv)/2$ satisfy the first order equation with operator $hD_y-\sigma Q_*$ and residual $o(h)$. Variation of constants gives
$$
 w=w_++w_-+o(1),\quad hD_yw=w_+-w_-+o(1),\quad
 w_\sigma=e^{i\sigma y Q_*/h}f_{\sigma,h}                       \tag{30}
$$
in interior spacetime $L^2$. Unitarity and the spacetime bound give bounded initial data, and comparing on an overlap gives the same data up to $o(1)$ on nested intervals. The data concentrate at horizontal momentum zero by repeating the cutoff with any smaller band, so $Q_*$ acts as $1+o(1)$ on them. The signs decouple after integration against a smooth interior function of $y$ times any uniformly bounded horizontal multiplication independent of $y$, by integrating $hD_y$ by parts and using $(hD_y-\sigma)w_\sigma=o(1)$. Thus the left-tail condition holds for each wave on compact intervals and $2R\sum_\sigma\|f_{\sigma,h}\|^2\to1$ by (29).

After dilation and demodulation the individual waves become
$$
 F_{\sigma,h}(y)=e^{i\sigma y(Q_h-1)/h}F_{\sigma,h}(0),\quad
 Q_h=\sqrt{1-hD_X^2},\qquad |\sqrt h D_X|\le1/2 .
$$
The band-projected groups converge strongly on fixed vectors by Fourier transformation. Pass to weak subsequential limits at zero. At each fixed $y$ the weak limit is $F_\sigma(y)=e^{-i\sigma yD_X^2/2}F_\sigma(0)$. These also give the spacetime limits stated after (28), since the opposite sign disappears by integration by parts. Assume both limits zero.

### A.2. Directions at infinity

For a smooth function $a$ of direction $(X,P)/|(X,P)|$ let $A_a$ be its Weyl quantization at parameter one, smoothly cut to zero in the unit disk and unchanged outside radius two. We use kernel $(2\pi)^{-1}\int e^{i(X-X')P}a((X+X')/2,P)\,dP$ with this cutoff. The operators are bounded by the Calderón–Vaillancourt theorem. On bounded weakly null data $F$, expectations agree up to $o(1)$ with the integrals of $a$ against
$$
 (2\pi)^{-1}|\langle \pi^{-1/4}e^{-(\,\cdot-X)^2/2+iP(\cdot)},F\rangle|^2\,dX\,dP .
$$
Indeed Gaussian integration convolves the Weyl symbol with $\pi^{-1}e^{-|z|^2}$. The difference and its derivatives vanish at infinity since positive derivatives decay as inverse powers of the radius. It defines a compact operator by norm truncation and Hilbert–Schmidt approximation. Bounded disks lose all mass by weak nullity. Plancherel gives total mass $\|F\|^2$ and a Gaussian-smoothed position marginal.

Take weak limits $\mu_\sigma$ on the direction circle at time zero. At time $y$ the limiting expectation is
$$
                       \int a(X+\sigma yP,P)\,d\mu_\sigma .    \tag{31}
$$
For detail let $\Pi$ project to the band above. The exact commutator $i[D_X^2,A_a]$ has symbol $2P\partial_X a$ including the cutoff, hence is bounded. On the band $B_h=[Q_h,\Pi A_a\Pi]/h$ satisfies
$Q_hB_h+B_hQ_h=-\Pi[D_X^2,A_a]\Pi$. Integrating the right hand side sandwiched between $e^{-sQ_h}$ on both sides for $s\ge0$ gives a uniform bound since $Q_h\ge\sqrt3/2$. In expectation both exterior $Q_h$ can be replaced by one at cost $o(1)$. Differentiating an expectation thus gives the commutator with $\sigma i D_X^2/2$ up to $o(1)$. Using the time-dependent test $a(X+\sigma(y-t)P,P)$ at time $t$ cancels this derivative except for compact cutoff errors, which integrate to $o(1)$ by weak nullity and bounded convergence. This proves (31).

The position marginal and (28) force $\operatorname{supp}\mu_\sigma\subset\{X\ge R|P|\}$. Indeed sectors strictly inside $X<0$ outside a disk of radius $K$ have $X<-cK$. Integrate over a compact time interval, first pass to the limit and then send $K$ to infinity using the Gaussian tail. By (31) and continuity $X+\sigma yP\ge0$ on the support for all $|y|<R$.

### A.3. Wall flux

In the cap use $s=x^2/(2h)$, $y=bY$, $b=(1-2hs/R^2)^{1/2}$, $hs<s_0<R^2/4$. Put $J=b\sqrt{h/(2s)}$, $V=J^{1/2}w$, $D=hD_Y$, $\alpha=(R^2-2hs)^{-1}$, $j=(\log J)'/2$. The scaled energy becomes
$$
 \int 2hs\,|(D_s+\alpha YD+ij)V|^2+b^{-2}|DV|^2\,ds\,dY.      \tag{32}
$$
This follows from $\partial_x=(x/h)(\partial_s+h\alpha Y\partial_Y)$ at fixed $y$. Choose $\chi_h=\chi_1(s)\chi_0(hs)$ zero for $s\le1$, one for $s\ge2$ near $hs=0$, supported below the upper patch boundary. With real $\phi\in C_c^\infty(\mathbb R)$ put $A=\chi_h\phi(D_s)\chi_h$ on the full line. Let $\eta$ rise from zero to one in $R-2\delta<Y<R-\delta$ with $|\eta'|\lesssim1/\delta$, or use the reversed bottom cutoff. Then
$$
 \limsup_h\left|\int\eta'(Y)\operatorname{Re}\langle AV,DV\rangle_s\,dY\right|
                          \lesssim_\phi\delta .               \tag{33}
$$
Indeed test (32) by $\eta AV$, preserving the Dirichlet trace, take imaginary parts and divide by $h$. The residual costs $o(1)$. The current uses $2hs\alpha YD_sV+(2hs\alpha^2Y^2+b^{-2})DV$ in place of $DV$. This changes the integral by $o(1)$ for fixed $\delta$ by energy concentration at $hs=0$ and (32), since $\sqrt{hs}\,D_s V$ is bounded there on $s\ge1$ and the same estimate localizes away from $hs=0$.

For the remaining terms expand the form operator. Its potential $\partial_s(2hsj)+h\partial_Y(2hs\alpha Yj)+2hsj^2$ is $O(h)$ on $s\ge1$. After moving outer vertical derivatives into the pairing, the required commutators of $A$ with $D_s(2hs)D_s$, $(2hs\alpha)D_s$, its adjoint and $2hs\alpha^2Y^2+b^{-2}$ have norm $O(h)$. In the kernel $\chi_h(s)K(s-s')\chi_h(s')$ with $K$ the inverse Fourier transform of $\phi$, integration by parts gives highest derivatives of $K$ times differences $O(h|s-s'|)$ of coefficients. Lower derivatives cost $O(h)$ by bounded $s\chi_h',s\chi_h'',\chi_h'$ and coefficient derivative bounds. Thus the kernels are bounded by $C h(1+|s-s'|)^{-2}$. After division the bound is a constant times the collar integral of $|V|^2+|DV|^2$, of limsup $O(\delta)$ by concentration and (29). This proves (33).

For fixed $\delta$ use (30) on the interior support of $\eta'$. The extra factor $b$ in $DV$ tends to one on the mass. Mixed terms cancel in the real pairing by self-adjointness. For each sign the limiting unsigned term is
$$
 \int \eta'(y)\int \Phi_{\sigma,y}(X+\sigma yP,P)\,d\mu_\sigma\,dy,\qquad
 \Phi_{\sigma,y}(X,P)=1_{X>0}\phi(P/X-\sigma y/R^2),            \tag{34}
$$
with zero on $X\le0$, smooth on the direction circle by compact frequency support.

To verify (34), change $Y$ to $y=b(s)Y$ in the kernel. The second point is at $y'=yb(s')/b(s)$. For bounded $t'=s-s'$, $(y'-y)/h=yt'/R^2+o(1)$ on the concentrating mass. After factoring out $e^{i\sigma y/h}$, the two heights can be identified with $o(1)$ error by the fundamental theorem of calculus and $\|(hD_y-\sigma)w_\sigma\|=o(1)$. For $|t'|\le M_0$ the cost is at most $C_{M_0}$ times this norm on a slightly larger interval, using the bounded height Jacobians and translation in the unitary $s$ variable. The phase approximation costs $O_{M_0}(hs+hs')$ and the tail costs $C_\delta\int_{|t'|>M_0}|K(t')|dt'$. All other $b$ factors tend to one there and $\chi_0$ may be removed by concentration.

In the dilated horizontal coordinate the resulting kernel on $X,X'>0$ is
$$
 \sqrt{XX'}\,\chi_1(X^2/2)\chi_1(X'^2/2)
        K(mZ)e^{i\sigma ymZ/R^2},\qquad
         m=(X+X')/2,\quad Z=X-X'.
$$
The Weyl kernel of $\Phi_{\sigma,y}$ with cutoff $\chi_1(X^2/2)^2$ on $X>0$ replaces the amplitude by $1_{m>0}m\chi_1(m^2/2)^2$. Their difference is Hilbert–Schmidt. For bounded $m$ both vanish near $m=0$ and have square-integrable tails. For large positive $m$, $|Z|\le m$, the difference before $K$ is $O(Z^2/m)$, and elsewhere $O(m)$ suffices by rapid decay of $K(mZ)$. Integrate the squares with variable $mZ$. Hence the error vanishes on the weakly null waves. The cutoff differs from the radial one only on a bounded set of the angular support. This proves (34) by (31).

Let $\delta\downarrow0$ in (33). The two unsigned terms at each $y_0=\pm R$ must be equal for every $\phi$. For $X+\sigma y_0P>0$ the argument of $\phi$ is
$$
       \frac{P}{X+\sigma y_0P}-\frac{\sigma y_0}{R^2}
           =-\frac{\sigma y_0 X}{R^2(X+\sigma y_0P)} .
$$
On the support $X\ge R|P|$ we have $X>0$, so opposite signs occupy disjoint open half-lines. Nonnegative tests on each force support at $X+\sigma y_0 P=0$ for each end. The two end conditions are incompatible on the circle. This contradicts $\sum\mu_\sigma(S^1)=1/(2R)$ and proves the nonzero-limit assertion.

## Appendix B. The scaled return cannot occur

We give the remaining argument of J §§2–3 and P Appendix B for the fields of §5. Pass to subsequences fixing the parity of $n$ and the $y$-reflection sign $\epsilon_y$. Then $F_-(y)=\epsilon_y F_+(-y)$. At the upper wall one has
$$
             F_-(R)=-(-1)^n e^{-iX_+^2/R}F_+(R),
             \qquad X_+=\max(0,X).                             \tag{35}
$$
To see this without passing traces through a weak limit, the scaled upper wall on fixed compact $X$ sets is $b_h(X)=\sqrt{R^2-hX_+^2}$. Use a test
$e^{iy/h}\psi_++e^{-iy/h}\psi_{-,h}$ supported near the top with $\psi_+$ smooth, compactly supported in $X$ and arbitrary at $R$, and $\psi_{-,h}=-e^{2ib_h/h}\psi_+$. It vanishes on the wall. The amplitudes converge through two weak derivatives in $L^2$ on the support since $2(b_h-R)/h\to-X_+^2/R$ in local $W^{2,\infty}$ and $2R/h=\pi n$. Transfer $-h\partial_X^2-h^2\partial_y^2-1$ to the test and divide by $h$. The residual tends to zero and zero extension gives
$$
 \sum_{\sigma=\pm1}\int_{-R}^R
    \langle F_\sigma,(-\partial_X^2-2i\sigma\partial_y)
                    \psi_\sigma\rangle\,dy=0 .
$$
Integration by parts using the free groups from A.1, continuous in $L^2$ to the endpoints, leaves $\langle F_+(R),\psi_+(R)\rangle=\langle F_-(R),\psi_-(R)\rangle$, proving (35). Thus with $f=F_+(-R)$ and $\mathcal U=e^{-iR D_X^2}$,
$$
              f=c_0 e^{-iX_+^2/R}\mathcal U f,\qquad |c_0|=1.   \tag{36}
$$

Both endpoint states have exponentially decreasing left tails in $L^2$. In fact (23) gives $h^{1/4}|a_{n+j'}|\lesssim (1+j')^{1/2}$ even with the bounded normalization factor. For each fixed $j'$, $\kappa_{n+j'}\sqrt h\to\sqrt{2j'}$ by $hN^2\to0$. After diagonal extraction on compact intervals in $X<-1$, the reflected exponential disappears and demodulation leaves only the positive vertical frequency. The lower and remaining threshold modes vanish in norm. Thus
$$
             F_+(X,y)=\sum_{j'\ge1}c_{j'}e^{\sqrt{2j'}X+ij'y},
                 \quad |c_{j'}|\lesssim (1+j')^{1/2} .
$$
The majorant with $e^{c\sqrt{j'} X}$ is summable in $L^2(X<-1)$ uniformly in $y$ and gives exponential tails. Continuity gives the conclusion also at both endpoints.

Use the unitary Fourier transform with negative phase. Set $g=e^{iX^2/(4R)}f$ and $H(X)=\widehat g(X/(2R))$. The free kernel gives $\mathcal U f=c_1 e^{iX^2/(4R)}H$, $|c_1|=(2R)^{-1/2}$. Thus $g,\widehat g$ have exponential left tails, while $\widehat H(\xi)=2R g(-2R\xi)$ has exponential right tail. For $X>0$, (36) becomes $g=c_2 e^{-iX^2/(2R)}H$. To bound the positive tail pair this expression with $g$ using a smooth nonnegative cutoff $\chi(X/K)$ supported on $(1/2,3)$ in its argument and equal to one on $[1,2]$. Discard frequencies $\xi<-bK$ of $g$ and $\zeta>bK$ of $H$, $b=1/(8R)$, at exponentially small cost. The remaining Fourier kernel is proportional to
$$
           \int\chi(X/K)e^{i[(\zeta-\xi)X-X^2/(2R)]}\,dX .
$$
The phase derivative has magnitude at least a constant times $K+(\xi+bK)+(bK-\zeta)$ on this support. Rescale by $K$ and integrate by parts $l$ times to bound the kernel by $C_l K[K(K+(\xi+bK)+(bK-\zeta))]^{-l}$. Squaring and integrating on the two half-lines gives arbitrary power decay of its Hilbert–Schmidt norm. Thus the dyadic mass of $g$ decreases faster than any power. By (36), $|\widehat g(X/(2R))|=\sqrt{2R}|g(X)|$, giving frequency moments too. In particular $f\in H^1$ and $Xf\in L^2$.

The momentum expectation in (36) is now legitimate. The free group preserves it, so differentiating the extra phase gives
$0=-(2/R)\int X_+|\mathcal U f|^2\,dX$. Consequently the phase acts as one and $f=c_0\mathcal U f$ globally. Its Fourier transform is supported on a level set of $e^{-iR\xi^2}$, of measure zero. Thus $f=0$, forcing both limits zero, contrary to Appendix A. This completes (22) and the proof.

## Verification boundary

The separate verifier certifies finite algebra, some estimates reduced to rational inequalities, exponent identities and consistency checks. The differential equations, compactness arguments, limits, spectral theory, almost-everywhere quantifiers and novelty assessment depend on the written argument and the cited literature. No Lean proof or official checker verdict is claimed.

