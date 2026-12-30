# Velocity superlevel sets and continuation for inverse-power Boltzmann flow

**PC-2402 (PC-002402) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

The main estimate below uses only balls on which a fixed fraction of velocities have high density. In particular it gives a continuation test with the unweighted weak velocity space $L^{3/(3+\gamma),\infty}$, integrated in time after taking a spatial supremum. The ball test can be strictly smaller. The argument retains a portion of the collision loss through the angular singularity and uses it to absorb gains from sets occupying small volume fractions. The estimate is local in the **height** of the weighted distribution as well. For any finite-time breakdown in the continuation regimes below, a time integral at each sufficiently large dyadic height has a fixed positive lower bound.

Take $0<s<1,\ \gamma=1-4s,\ a=3+\gamma=4(1-s)>0$, and write $R_v=\langle v\rangle=(1+|v|^2)^{1/2}$. Use the equation and elastic collision law of [the card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002402/). Fold the angular kernel onto $0<\theta\le\pi/2$ by adding the reflected kernel, which preserves $Q(f,f)$. With $\alpha=\theta/2$, let
$$
 \beta(\alpha)=4\pi\sin(2\alpha)b_{\rm folded}(2\alpha),\qquad 0<\alpha\le\pi/4 .
$$
Include normalization constants in $b$. Assume $\beta\ge0$, comparable to $\alpha^{-1-2s}$ near zero and integrable away from zero. Angular limits below are taken by deleting a neighborhood of zero and then shrinking it. For the smooth continuation statements that invoke external theorems take the standard two-sided comparability on the **entire folded interval**, as in those results. No angular differentiability is used in our estimates.

Let $f\ge0$ be a classical solution on $[0,T)$, $T<\infty$, on $\mathbb T^3$ or $\mathbb R^3$. Work with smooth solutions whose derivatives of every order have all polynomial velocity sup bounds on compact time intervals before $T$, uniform in space. It suffices to impose this from any positive starting time for the estimates and to use that time as the origin. On the whole space take finite mass and energy as in the question. No size, lower density or spatial symmetry hypothesis is made. Put
$$
 |h|_l=\sup_{x,v}R_v^l|h(x,v)|,\qquad A_m(t)=|f(t)|_m.
$$
Omit $x$ for a velocity slice. Fix any $m\ge8$.

For $0<\delta<1$ and an open interval $I\subset(0,\infty)$ define
$$
 K_I(t)=\sup\left\{\lambda r^a:
 |\{w\in B_r(y): f(t,x,w)>\lambda,\ R_w^m f(t,x,w)\in I\}|
      >\delta |B_r| \right\}.                                      \tag{1}
$$
Vary $x$ over the spatial domain, $y\in\mathbb R^3$ and $r,\lambda>0$. Empty suprema are zero. Write $K=K_{(0,\infty)}$. Strict inequalities and lower semicontinuity of the superlevel volume by Fatou allow a countable dense set of parameters, giving measurable functions. The same notation on one velocity slice suppresses the supremum over $x$.

**Theorem 1.** There exist $\delta,\kappa\in(0,1)$ and $C<\infty$ depending only on $m,s,\beta$ such that
$$
 A_m(t_2)\le A_m(t_1)\exp\left(C\int_{t_1}^{t_2}K(t)\,dt\right)
       \qquad (0\le t_1<t_2<T).                                      \tag{2}
$$
If $L\le A_m(t)\le2L$ throughout the interval, (2) holds with $K_{(\kappa L,4L)}$ in place of $K$.

**Theorem 2.** Take $m=16$ and the full comparability specified above. On the torus, for every $0<s<1$, finiteness of $\int_0^T K(t)\,dt$ gives a smooth extension past $T$. The same holds in whole space for $1/4<s<1$, with smoothness and rapid velocity decay of derivatives locally in space at positive times after the restart. In all cases of Theorem 1 the integral bound for $m=16$ propagates all polynomial velocity sup bounds on $f$ up to $T$.

In the extension regimes, failure of smooth continuation forces, for **each** sufficiently large $L$,
$$
 \int_0^T K_{(\kappa L,4L)}(t)\,dt\ \ge\ (\log 2)/C .               \tag{3}
$$
It also forces $\|K\|_{L^{1,\infty}(t_0,T)}\ge 1/C$ on every terminal interval, in the convention $\sup_{\lambda>0}\lambda|\{t:K(t)>\lambda\}|$. The constants in the two assertions may be taken from (2).

**Scope.** We do not establish the required integral bounds unconditionally or construct a singularity. The theorems give obstructions to singularity formation. In particular they leave the global alternative in the question open.

## 2. Fixed-angle identity and small velocities

Use $Q(g,h)$ with $g$ at the starred velocity and $h$ at the unstarred one. For $G(d)=d^\gamma$, or a radial kinetic factor specified later, put
$$
 c=\cos\alpha,\quad p=\sin\alpha,\quad d=|w-v|,\quad
 z=v+d(p/c)e,\quad e\in\mathbb S^2\cap(w-v)^\perp .
$$
Write $\mathbb E_e$ for uniform circle average. At fixed angle the gain minus loss, to be integrated against $\beta(\alpha)d\alpha$, equals
$$
 \int_{\mathbb R^3}g(w)
 \left[c^{-3}G(d/c)\mathbb E_e h(z)-G(d)h(v)\right]dw.              \tag{4}
$$
The gain also equals
$$
 \int_{\mathbb R^3}h(w)p^{-3}G(d/p)
                \mathbb E_e g(v+d(c/p)e)\,dw.                       \tag{5}
$$
Restrictions on the two gain velocities travel with their respective factors. Indeed, with incoming relative radius $\rho$ the two outgoing displacements from $v$ are perpendicular with lengths $\rho c,\rho p$ by the elastic formula. At fixed angle the incoming direction and azimuth give the rotation-invariant frame law, hence the same uniform law on ordered orthogonal directions after this fixed change of frame. The radial volume factor $\rho^2d\rho$ transforms by $c^{-3}$ or $p^{-3}$. This also proves the identity for restricted gains and explains the exponent $a$ for the power law. More explicitly, write $k=(v_*-v)/\rho$, and use $-\sigma$ as the scattered direction, at angle $2\alpha$ to $k$. Then the displacements are $\rho(k-\sigma)/2$ for the starred factor and $\rho(k+\sigma)/2$ for the unstarred one. All splittings of divergent pieces are first made at positive angular cutoff.

Write $R=R_v$ and
$$
 U=\{w:R_w<\varepsilon R\}
$$
for a small constant $\varepsilon$ depending on $m$. Both gain velocities cannot be in $U$, since the sum of their squared brackets is at least $R^2$. For $w\in U$ neither point $v+d(p/c)e,\ v+d(c/p)e$ is in $U$, by the same geometry. The following estimate holds whenever $G(d/b)/G(d)\le b^{-1}$ for $0<b\le1$, $d>0$, which includes the physical powers and the capped hard factors used later.
$$
 \sum_{(b,b')=(c,p),(p,c)}
 b^{-3}\frac{G(d/b)}{G(d)}
 \mathbb E_e\!\left[\left(\frac{R}{R_{v+d(b'/b)e}}\right)^m\right]
 \le 1-\tfrac12 p^2,\qquad w\in U.                                  \tag{6}
$$
To check it put $q=d/R$. Then $|q^2-1|\le 2\varepsilon+\varepsilon^2$, $|v\cdot e|=|w\cdot e|\le\varepsilon R$. The squared bracket ratio in the denominator after multiplication by $b^2$ is
$$
 b^2 R_{v+d(b'/b)e}^2/R^2=1+(q^2-1)b'^2+2qbb' v\cdot e/R .
$$
The perturbation is $O(\varepsilon b')$, with average $O(\varepsilon b'^2)$. Taylor's formula for the power $-m/2$ on $[1/2,3/2]$ bounds each summand by $b^{m-4}(1+C_m\varepsilon b'^2)$. Since $m-4\ge4$, the leading sum is at most $c^4+p^4=1-2p^2c^2$, and the error is at most $C_m\varepsilon p^2c^2$ after increasing $C_m$. Choosing $\varepsilon<1/8$ sufficiently small proves (6).

Suppose now that $f(v)=F>0$ is a contact in one velocity slice,
$$
 f(w)\le F(R/R_w)^m \quad\text{for all }w.
$$
By (4) for the low starred gain factor, (5) for the low unstarred one and (6) for their sum, **all** gains with a factor in $U$ are paid for by the loss with $w\in U$. Thus for an upper bound use
$$
 g(w)=F^{-1}f(w)\mathbf 1_{w\notin U},\qquad
 g(v)=1,\qquad 0\le g\le B=\varepsilon^{-m}
$$
in both slots and multiply by $F^2$. The truncation is separated from $v$. For the remaining collision integral we use the pure kinetic power.

## 3. Reserving loss for the angular and radial tails

Let
$$
 d\mu(w)=|w-v|^\gamma\,dw,\qquad J=\int g(w)\,d\mu(w)<\infty.
$$
The normalized expression from (4) is
$$
 \int g(w)\,d\mu(w)\int_0^{\pi/4}
        \beta(\alpha)\left[c^{-a}\mathbb E_e g(z)-1\right]d\alpha. \tag{7}
$$
Choose $\eta>0$ small and cut the angle at $u(d)=\eta/(1+d/R)$.
For $\alpha<u(d)$ the displacement has length at most $2\eta R$. The smooth upper envelope $(R/R_z)^m$ equals one at $v$, has Hessian bounded by $C_m R^{-2}$ there and throughout this neighborhood, and the linear term averages to zero. Thus the bracket is at most $C_m(1+d/R)^2\alpha^2$. Its upper integral is at most
$$
 C\eta^{2-2s}(1+d/R)^{2s}.
$$
The loss for $\alpha\ge u(d)$, just on $[u(d),2u(d)]$, is at least $c_0\eta^{-2s}(1+d/R)^{2s}$, with $c_0>0$ independent of $\eta,d,R$. Fix $\eta$ small enough that at least half this loss remains. Consequently (7) is bounded above by the gain for $\alpha\ge u(d)$ minus $b_0 J$ for a fixed $b_0>0$. One can take the limit here directly for smooth $f$. For the remaining slice $g$ the absolute value of the circle-averaged difference at small shifts is bounded using the local Hessian of $f/F$, and $\int g(1+d/R)^{2s}d\mu$ is finite since $m>a+2s$.

For $d>DR$, $D>4$, one has $g(w)\le C_m(R/d)^m$. On the retained angles $\alpha d\ge\eta R/2$, so this bound is at most $C_m\min(D^{-m},(2\alpha/\eta)^m)$. Swap gain factors by (5), applying this estimate to the **old** $w$ and then dropping both restrictions. The resulting upper bound is
$$
 C_m J\int_0^{\pi/4}\beta(\alpha)p^{-a}
           \min(D^{-m},(2\alpha/\eta)^m)\,d\alpha .
$$
It tends to zero relative to $J$ by dominated convergence, since $m-a-2s>0$. Fix $D$ so the coefficient is at most $b_0/4$. On $d\le DR$ the retained angles are at least $\alpha_0=\eta/(1+D)>0$. Cap $\beta$ on this fixed interval at a sufficiently large constant. The discarded positive part costs at most $2^{a/2}B J$ times its angular $L^1$ norm, which can be made at most $b_0J/4$. After enlarging the domain of integration of the capped gain, we have proved
$$
 Q(f,f)(v)/F^2 \ \le\
 C_1\int_{d\le DR}g(w)\,d\mu(w)
        \int_{\alpha_0}^{\pi/4}\mathbb E_e g(v+d\tan\alpha\,e)\,d\alpha
       - b_1 J,\qquad b_1=b_0/2>0 .                                \tag{8}
$$
The distance-dependent cutoff keeps the Taylor bound uniform on the scale of the contact. The full angular collision frequency is infinite.

## 4. Absorbing sparse sets

Let $d\sigma_0$ be probability measure on $\mathbb S^2$ and $P$ the normalized great-circle average over perpendicular directions. For $0\le H\le B'$ and $M=\int H\,d\sigma_0$,
$$
 \int HPH\,d\sigma_0\le C(B')^{3/4} M^{5/4}.                       \tag{9}
$$
Indeed $P$ is self-adjoint by frame symmetry. Given a starting direction $\omega$, the dot product with the direction after two steps has the law of $\cos\phi$ for uniform $\phi\in[0,2\pi]$, with uniform azimuth. The kernel of $P^2$ relative to $d\sigma_0$ is therefore $2/(\pi\sqrt{1-(\omega\cdot\omega')^2})$. The part where the sine of the angle is less than $h\le1$ has integral at most $C h$, and the rest is bounded by $C/h$. Consequently
$$
 \|P^2H\|_\infty\le C(B'h+M/h)\le C\sqrt{B'M}
$$
on choosing $h=\sqrt{M/B'}$ (zero cases are immediate). Use $\|PH\|_2^2=\langle H,P^2H\rangle$ and $\|H\|_2^2\le B'M$ in Cauchy-Schwarz to obtain (9).

Set $\ell=\tan\alpha_0$ and partition $0<d\le DR$ into $r/2<d\le r$, $r=2^{-j}DR,\ j=0,1,\ldots$. Associate to each shell
$$
 H_r(\omega)=\int_{\ell/2}^1 g(v+r u\omega)\,du,\qquad
 M_r=\int H_r\,d\sigma_0 .
$$
For this shell the inner radius $\rho=d\tan\alpha$ in (8) ranges in $[\ell r/2,r]$ and $d\alpha\le 2\,d\rho/r$. The outer radial measure is $d^{a-1}\,dd$. More explicitly, integrating first in $\rho$ bounds the angular integral by $2PH_r(\omega)$ for $w=v+d\omega$. Substituting $d=ru$ then bounds the shell gain including $C_1$ by $C_2 r^a\int H_rPH_r\,d\sigma_0$, with $C_2=8\pi C_1\max(1,2^{1-a})$ or any larger constant. Moreover
$$
 \sum_r r^a M_r\le C_3 J .                                         \tag{10}
$$
In fact on the enlarged shell $d/r\in[\ell/2,1]$, $r^{a-1}\le C_\ell d^{a-1}$ with a constant also depending on $a$, and the enlarged shells have bounded overlap.

Fix $0<\tau<1$ with $C_2 C B^{3/4}\tau^{1/4} C_3\le b_1/2$, using $C$ from (9). All shells with $M_r\le\tau$ together cost at most $b_1J/2$. Each of the other shells costs at most $C_2 B^2 r^a$. On such a shell the product measure $du\,d\sigma_0$ where $g(v+ru\omega)>\tau/2$ is greater than $\tau/(2B)$. Since volume measure divided by $|B_r|$ is $3u^2du\,d\sigma_0$, the ball $B_r(v)$ has fraction greater than
$$
 \delta=3(\ell/2)^2\tau/(2B)
$$
with
$$
 f(w)>(\tau/2)F,\qquad
  (\tau/2)\varepsilon^m R^m F < R_w^m f(w) \le R^m F .              \tag{11}
$$
This is where the small-velocity deletion matters a second time.

Let $I$ contain the half-open height range in (11). If there are no such shells the contact has nonpositive collision term. Otherwise sum from the largest such radius $r_*$ down, using $a>0$ and $(\tau/2)F r_*^a\le K_I$. The result is the slice estimate
$$
                  Q(f,f)(v)\le C F K_I.                            \tag{12}
$$
Here $C$ may be taken to be $2 C_2 B^2/(\tau(1-2^{-a}))$. Absorbing the sparse shells before the geometric sum avoids a logarithmic loss even for the very soft powers.

## 5. Evolution, levels and the temporal endpoint

For a slice write $W_a(h)=\sup_{\lambda>0}\lambda|\{h>\lambda\}|^{a/3}$, the weak $L^{3/a}$ quasi-norm. Directly from (1), with $V=|B_1|$,
$$
 K(t)\le (\delta V)^{-a/3}\sup_x W_a(f(t,x,\cdot))
          \le \delta^{-a/3} A_a(t).                                \tag{13}
$$
For the second inequality a superlevel set lies in a ball of radius $(A_a/\lambda)^{1/a}$. For every $p_0>0$ we also have
$$
 K(t)\le\delta^{-1/p_0}\sup_{\substack{x,y\\ r>0}}
 r^a\left(\frac1{|B_r|}\int_{B_r(y)} f(t,x,w)^{p_0}\,dw\right)^{1/p_0},         \tag{14}
$$
where again $x,y$ are arbitrary. In particular for $\gamma\le0$, $p_0=1$ yields the critical mass quantity $V^{-1}\sup r^\gamma\int_{B_r}f$, up to the factor $\delta^{-1}$. For $\gamma>0$ take (13) or $p_0\le 3/a$ in (14).

At a positive maximum of $R_v^m f$ the spatial transport term vanishes. The maximum is locally Lipschitz in time by the assumed derivative bounds. On the torus the derivative wherever it exists equals the time derivative at any maximizing point, by comparison with that fixed point in both time directions. Equation (12) gives $A_m'\le C A_m K$. If $A_m=0$, the derivative is zero at interior differentiability times by nonnegativity. On a level interval in Theorem 1 use (11) with $\kappa=\tau\varepsilon^m/4$.

For clarity, in the whole space use
$$
 A^\xi(t)=\max_{x,v}\big(R_v^m f(t,x,v)-\xi\langle x\rangle\big)_+
$$
and first work on a compact time interval with $A_m\ge l>0$. The maxima converge uniformly to $A_m$ by monotone convergence of continuous functions to a continuous limit on that interval (or use their uniform Lipschitz bound). For small $\xi$ all maximizing velocities are uniformly bounded by $2\sup A_{m+1}/l$. The penalty is constant in $v$, so we have an exact velocity contact with $R^mF\in[A^\xi,A_m]$. The spatial gradient of the unpenalized quantity has magnitude at most $\xi$. Thus
$$
 (A^\xi)'\le C A_m K+O(\xi)
$$
almost everywhere, with $K_{(\kappa L,4L)}$ allowed if $A_m\in[L,2L]$ and $A^\xi\ge L/2$. Integrate, take the limit and use Gronwall. For the unrestricted inequality apply this on components of $A_m>0$, taking limits at endpoints by continuity and (13). This proves Theorem 1.

If $\int K<\infty$ for $m=16$, (2) bounds $A_{16}$. For every $m'\ge8$ the corresponding statistic with its own fraction is then bounded by (13), so (2) propagates **all** polynomial orders. In particular local mass, energy and positive entropy densities are bounded above.

If $A_m$ is unbounded, take the first passage to $2L$ and the last preceding passage through $L>A_m(0)$. The level version of (2) proves (3). For the temporal assertion let $W=\|K\|_{L^{1,\infty}(t_0,T)}$. If $0<W<\infty$, at a new record $A_m(t)=M$ since $t_0$ we have $K\le c_* M$ on $[t_0,t]$ by (13). The layer-cake formula gives
$$
 \log(M/A_m(t_0))\le C W\,[1+\log^+(c_*M(T-t_0)/W)].
$$
Let $M$ tend to infinity to get $CW\ge1$. If $W=0$ or $A_m(t_0)=0$, (2) already precludes unbounded growth. This proves the claimed necessary conditions once the restart step is justified.

## 6. Soft potentials, including the whole space

Here $1/4<s<1$, so $-3<\gamma<0$. We use [Classical solutions of the Boltzmann equation with irregular initial data, Theorem 1.1, (1.6) and Propositions 4.4 and 4.8](https://arxiv.org/pdf/2207.03497). The external input is local existence from a nonnegative datum with bounded $R_v^q f$, $q>3+2s$, positive on some phase ball, for a time bounded below uniformly at bounded norm and fixed $q$ and kernel (see the time in Proposition 4.4). It supplies the same weighted bound, continuity to continuous data and, for data decaying to every order, smoothness with all weighted derivative bounds locally in positive time and space. Take $q=16$ in whole space. For lifted periodic data take a fixed $q\ge16$ large enough also for Theorem 1.4 of that paper with a fixed small Hölder exponent in $(0,1)$. Restart at $t_1<T$ close enough to $T$ for that lifespan to cross $T$, using the uniform bounds of Section 5. A continuous nonzero nonnegative slice gives the required ball. A zero slice stays zero by (2) and extends by zero.

We give the overlap argument because whole-space data of finite mass need not be uniformly positive in $x$. Write $n$ for the new solution, $o$ for the old one and $h=n-o$. Then
$$
 (\partial_t+v\cdot\nabla_x)h=Q(n,h)+Q(h,o).
$$
On a closed overlap ending strictly before $T$, at any contact in one slice
$$
 |h(w)|\le H R_w^{-8},\qquad h(v)=\pm H R^{-8},\qquad H>0,
$$
we claim
$$
 \pm R^8[Q(n,h)+Q(h,o)](v)\le C H.                                 \tag{15}
$$
Here $C$ depends on the bound for $|n|_{16}$ and weighted bounds for $o$ and its first two velocity derivatives on the overlap. No bound for derivatives of $n$ is used. For the part of (4) where $z\notin U$, keep the **entire** loss. When $d\tan\alpha\le R/4$, this restriction is automatic. Use circle Taylor cancellation on the signed upper envelope for $h$ in $Q(n,h)$ and on $o$ in $Q(h,o)$, with $c^{-a}-1=O(\alpha^2)$. After factoring out $G(d)$, the first bracket is bounded above after signing by $CH R^{-8}(1+d^2/R^2)\alpha^2$, the second in absolute value by $C R^{-8}(1+d^2/R^2)\alpha^2$. For larger displacements the same bounds follow from $R_z\ge\varepsilon R$ on the retained gain and $d\cdot\alpha\gtrsim R$, also bounding the loss. Integration uses
$$
 \sup_v\int R_w^{-8}|w-v|^\gamma(1+|w-v|^2/R^2)\,dw<\infty .
$$
The factors $d^2/R^2$ in the Taylor estimates are valid since the envelope Hessian costs $R^{-2}$ and $|D_v^2 o|_{10}$ is bounded. The formula follows by splitting $d<1$ from $d\ge1$, using $\gamma>-3$ and $\gamma\le0$.

For the omitted gains with $z\in U$ use (5). The new integration variable $w\in U$ has $d\asymp R$ and the partner satisfies $R_{v+d(c/p)e}\gtrsim R/p$. Indeed $|v\cdot e|\le\varepsilon R$, and $d/R$ is close to one, as in (6). Thus the high factor contributes at most $CH(p/R)^8$ for $h$ or $C(p/R)^{16}$ for $n$. The low factor has bounded velocity integral with the appropriate factor $H$ if it is $h$. As $8-a>2s$ and $d^\gamma\lesssim1$, these terms prove (15).

For any $\zeta>0$ compare $R_v^8|h|$ to
$$
             e^{(C+1)(t-t_1)}(\zeta+\xi\langle x\rangle).
$$
If reached, a first contact is attained, since the velocity is bounded by some $V_\zeta$ from the two weighted sup bounds and space is confined for fixed $\xi>0$. There is strict separation at the initial time and continuity on compact sets. At contact, (15) applies with $H$ the barrier at that $x$. Its material derivative exceeds $CH$ for $\xi V_\zeta<\zeta$, a contradiction. Let $\xi$ and then $\zeta$ tend to zero. This proves agreement on every overlap.

For periodic data $n(T)$ is periodic by continuity, smooth with all weighted derivatives on a period cell since $T$ is interior to the new interval. The slice is positive on a uniform velocity ball by [Self-generating lower bounds and continuation, Theorem 1.2](https://arxiv.org/pdf/2005.13668) applied to the now periodic solution through $T$, starting at an earlier nonzero time. Its condition (1.2) follows from the velocity bounds, including the extra $L^p_v$ requirement when $\gamma+2s<0$, and the initial phase ball repeats by periodicity. Use [Theorem 1.4 of the local existence paper](https://arxiv.org/pdf/2207.03497) **at $T$**. The slice has the required kinetic Hölder bound (bounded first derivatives suffice for a small exponent on a time slice) and satisfies (1.10). Both $n$ and each lattice translate solve the weak equation from this same datum with the required time-integrable $q$-weighted norm. They coincide with the solution constructed there for a positive common time depending on the slice. No uniform lower estimate for the uniqueness time as $t_1\uparrow T$ is needed.

In the whole space, finite total mass and energy persist. Here are details to address the spatial tails in using that local theorem. For the smooth solution including the extension, local conservation holds for $1$ and $|v|^2$ by the elastic weak identity. This follows first with angular cutoff by exchanging incoming and outgoing directions, then by the smooth local weighted bounds and circle cancellation (or by the bilinear estimate of Section 7 for the untruncated power). Use a smooth compact spatial cutoff $0\le\chi(x/L)\le1$, one on the unit ball in the scaled variable, with $|\nabla\chi|\le C\chi^{3/4}$, obtained as a fourth power. Let $E_L=\int\chi(x/L)R_v^2 f\,dx\,dv$. The flux estimate and Hölder give
$$
 |E_L'|\le C L^{-1} E_L^{3/4}
       \left(\int_{\{|x|\le C L\}}R_v^6 f\,dx\,dv\right)^{1/4}
       \le C L^{-1/4} E_L^{3/4},
$$
where the last constant uses only the uniform order-16 velocity bound. This bounds $E_L$ uniformly from its initial value (regularize the fourth root at zero). Each individual flux satisfies the same upper bound with $E_L$ on the right. Let $L\to\infty$ using Fatou first for finiteness and then dominated convergence for equality.

## 7. A local smooth restart for the hard and Maxwell cases

This section supplies the hard-potential existence step. We give the proof because a local result producing just a weak solution does not on its own justify a restart in the smooth class. This step uses only the near-zero power bound and integrability away from zero.

**Lemma.** For $0\le\gamma<1,\ 0<s<1/2$ and the angular assumptions of Theorem 1, every nonnegative smooth periodic datum with all spatial and velocity derivatives bounded with every polynomial velocity weight has a local smooth nonnegative solution in that class. It is unique among such solutions. Here the angular assumptions concern the folded equation, which agrees with the original quadratic operator. All bilinear terms in its differentiated equation use this same folded kernel. Vacuum is allowed.

In the proof approximate $G(d)=d^\gamma$ by $G_N(d)=\min(d^\gamma,N^\gamma)$, $N\ge2$, using $1$ if $\gamma=0$, and delete $\alpha<1/N$. Constants below are independent of $N$ except where stated. For the estimates write $G$ for either radial factor. We use
$$
 1\le G(d/c)/G(d)\le c^{-\gamma},\qquad
 0\le c^{-3}G(d/c)/G(d)-1\le C\alpha^2 .                            \tag{16}
$$
In particular (6) holds. The analogous quadratic error for the uncapped soft factor follows directly from $c^{-a}-1$.

### 7.1 Three bounds in the sup norm

Use $l\ge8$, with $U$ chosen as in (6) for $m=l$. Constants in these bounds can depend on $l$. Call the part of (4) with $z\notin U$ and **all** of the loss $Q_{\rm out}(g,h)$. The omitted gain is expressed by (5) with $w\in U$.

Fix $\lambda=(1+2s)/2\in(2s,1)$ and an integer $P\ge2/(1-\lambda)$. One may use $P=8$ throughout the physical hard and Maxwell range. First, the absolute bound
$$
 |Q_{\rm out}(g,h)|_l
 \le C_l |g|_8\big(|h|_{l+P}+|\nabla_v h|_l\big)                   \tag{17}
$$
holds for signed inputs. Indeed, when $d\tan\alpha\le R/4$, the exclusion is inactive. Bound the difference $h(z)-h(v)$ by the smaller of $C |h|_{l+P}R^{-l-P}$ and $C |\nabla_v h|_l R^{-l}(d\cdot\alpha)$. The geometric interpolation with powers $1-\lambda,\lambda$ costs $R^{-l-P(1-\lambda)}(d\cdot\alpha)^\lambda$. For larger displacements use the size bound on the retained gain and loss separately, since $d\cdot\alpha\gtrsim R$. Including (16), the bracket after division by $G(d)$ is bounded by
$$
 C_l (|h|_{l+P}+|\nabla_v h|_l) R^{-l-2}(1+d^\lambda)\alpha^\lambda .
$$
The integral of $\alpha^\lambda\beta$ is finite and
$\int R_w^{-8}d^\gamma(1+d^\lambda)\,dw\le C R^2$. This proves (17) with the indicated $P$. On the omitted gain the high partner in (5) has bracket at least $c_1 R/p$, $d\asymp R$, as in Section 6. Use $|g|_{l+P}$ on that partner, $|h|_8$ on $U$, and integrate $p^{l+P-3-\gamma}\beta$. It follows that
$$
 |Q(g,h)|_l\le C_l|g|_{l+P}(|h|_{l+P}+|\nabla_v h|_l).              \tag{18}
$$
For later limit passages one can instead use circle Taylor to order two on the small shifts, keeping a factor $\alpha^2$ and a weight $l+4$ on $h,D_v^2h$. Indeed the integral of $R_w^{-8}d^\gamma(1+d^2)$ is at most $C R^3$ also for $-3<\gamma<0$ by splitting at $d=1$. For large shifts $d\cdot\alpha\gtrsim R$ one again pays $(d\cdot\alpha)^2$. The omitted gain has the same integrable bound with extra weight 4. This proves continuity of $Q$ on smooth rapidly decreasing slices for the full physical range and justifies angular limits there. Spatial and velocity differentiations distribute by Leibniz, since simultaneous velocity translation of both inputs translates the output. These estimates also hold locally in $x$.

Second, at a positive contact $f(v)=A_l R^{-l}$ for nonnegative $f$,
$$
                  R^l Q(f,f)(v)\le C_l |f|_8 A_l.                   \tag{19}
$$
Use (6) to discard the low contributions. In (4) for $w\notin U$ keep the loss and exclude $z\in U$ from the gain. On $d\tan\alpha\le R/4$ circle Taylor on the upper envelope and (16) give an upper bound for the bracket divided by $G(d)$ of $C_l A_l R^{-l}(1+d^2/R^2)\alpha^2$. For larger displacements this bound follows from $R_z\ge\varepsilon R$ on the retained gain. The integral
$$
 \int_{R_w\ge\varepsilon R} R_w^{-8}d^\gamma(1+d^2/R^2)\,dw
 \le C_\varepsilon
$$
is uniform since $d\le(1+1/\varepsilon)R_w$ there. This proves (19).

Third, at a signed contact $\pm h(v)=H R^{-l}$, $|h(w)|\le H R_w^{-l}$, for $f\ge0$,
$$
 \pm R^l\,[Q(f,h)+Q(h,f)](v)
 \le C_l H\big(|f|_{l+P}+|\nabla_v f|_l\big).                       \tag{20}
$$
Pair the gain of $Q(f,h)$ with $f(w)$ in $U$ and the gain of $Q(h,f)$ with its $f$ in $U$, using (4) and (5), respectively. The loss of $Q(f,h)$ from $U$ pays for both by (6) on the signed envelope. In the rest of $Q(f,h)$ one has $w\notin U$ and unrestricted $z$. For $z\notin U$ use the proof of (19) with $H$ instead of $A_l$. For $z\in U$ use the omitted gain bound following (17) with high $f$ and low $h$. The rest of $Q(h,f)$ is precisely $Q_{\rm out}(h,f)$, bounded by (17). This proves (20), without putting a derivative on $h$.

### 7.2 Construction and common lifespan

For fixed $N$, the free transport group $S(t)u(x,v)=u(x-tv,v)$ is strongly continuous on continuous periodic functions with $R_v^l u$ vanishing uniformly at velocity infinity, and on the corresponding $C^k_{x,v}$ spaces with that property for all derivatives through $k$. This follows by truncation in velocity and the chain rule. The cutoff $Q_N$ is a bounded bilinear map at each such order for $l\ge8$, with constant allowed to depend on $N$. At order zero split the gain according to which outgoing bracket is at least $R/\sqrt2$, using (4) or (5) to integrate the other input with weight $R_w^{-l}$. The loss is immediate. Continuity and vanishing follow by approximation with compact velocity support (for continuity one may fix the incoming relative vector as integration variable). Use translation covariance for derivatives. The same split gives the tame bound at order zero by
$$
 C_{N,l}(|g|_8|h|_l+|h|_8|g|_l).
$$
Picard iteration in the mild equation now gives a local solution and the norm blowup alternative by the contraction estimate for a bounded bilinear map. Nonnegativity follows, for example, by iterating with the gain of the previous nonnegative iterate and the linear loss frequency of that iterate multiplying the new unknown along characteristics. On a fixed norm ball these gain and frequency maps are Lipschitz, and the time integral and difference of integrating factors give a contraction for small time. This has the same unique mild limit.

The order-zero tame estimate and Gronwall propagate all higher weights on every closed subinterval of the base lifespan. At each fixed weight, differentiated equations are linear in the highest derivatives with products of lower derivatives as sources, and the streaming commutator replaces one velocity derivative by a space derivative of the same total order. Induction and Gronwall thus propagate every derivative for that $N$. This justifies taking classical maxima in the following uniform estimates.

By (19), $A_8'\le C A_8^2$, then $A_l'\le C_l A_8 A_l$. There is a common positive interval with all order-zero weights bounded uniformly in $N$. For $k\ge1$ put
$$
 H_{k,l}=\max_{|\nu|=k}|D_{x,v}^\nu f_N|_l ,
$$
where $f_N$ is the cutoff solution and $A_l$ in this construction refers to it. At a maximizing derivative and sign, (20) controls the two top terms. Every mixed term has orders $j,k-j$ with $1\le j\le k-1$ and is bounded by (18). The commutator costs at most $C_k H_{k,l}$. These are almost-everywhere upper differential estimates on locally Lipschitz maxima, also valid at differentiability times with zero maximum.

Start with $Y=H_{2,8}$. For every fixed $b\ge8$,
$$
                       H_{1,b}\le C_b(1+\sqrt Y).
$$
Indeed a coordinate difference quotient of step $0<h\le1$ costs $C h^{-1}A_{2b-8} R^{-2b+8}+C h Y R^{-8}$ at velocity $v$, by Taylor and comparability of brackets within unit distance. Take $h=R^{8-b}/\sqrt{1+Y}$. This interpolation uses only order-zero weights already bounded. Hence (20) costs $C Y(1+\sqrt Y)$, and the mixed terms at order two cost at most $C(1+\sqrt Y)(1+\sqrt Y+Y)$. We obtain
$$
                         Y'\le C(1+Y)^{3/2}.
$$
Shortening the interval once gives uniform bounds for $Y$ and all first derivative weights. At order two for any higher $l$, (18) and (20) now give $H_{2,l}'\le C_l(1+H_{2,l})$. At each higher order the identical induction works since the extra velocity derivative in (18) can reach order $k$ only in the second slot with weight $l$, multiplied by a bounded lower derivative. All weights and orders are therefore bounded on **one** positive interval.

Equation (18), or the order-two Taylor estimate after it, gives uniform time derivative bounds by the equation, iterating for mixed and higher time derivatives with extra polynomial weights for streaming. Arzelà-Ascoli and a diagonal subsequence give smooth local convergence up to the initial time and retain all weighted bounds. To pass to the collision term at fixed $v$, use (4), (16) and small-shift circle cancellation with uniform second derivatives. For large shifts $d\cdot\alpha\gtrsim R$ use the uniform sup bound times $C d^2\alpha^2$. With the first input decaying as $R_w^{-8}$ these give an integrable majorant independent of $N$. Pointwise convergence for positive angles proves the equation. Nonnegativity passes to the limit. Finally for two smooth solutions their difference solves the linearized equation in (20) with $f$ equal to their arithmetic mean. Gronwall at weight 8 proves uniqueness. This completes the lemma.

### 7.3 Applying the lemma

For $0<s\le1/4$ we have $0\le\gamma<1$ and $0\le\gamma+2s=1-2s\le2$. Section 5 bounds the mass and energy densities. Apply [Self-generating lower bounds and continuation, Corollary 1.3(a)](https://arxiv.org/pdf/2005.13668) on the torus. Its nonzero phase-ball hypothesis holds for continuous nontrivial data and its bounds depend on the mass and energy upper bounds, the seed, the kernel, the positive waiting time, the derivative and weight and a finite time horizon. This is the regularity step based on [Global regularity estimates, Theorem 1.2](https://arxiv.org/pdf/1909.12729). Equivalently use the uniform Gaussian lower estimate of Theorem 1.2 of the former paper on a terminal strip, the entropy upper bound from Section 5, then the latter theorem there. The lower bounds stay uniform for bounded time horizons as specified just after the former theorem. This uses only the regularity part of the corollary.

Thus all derivatives have all uniform velocity weights up to $T$ on a terminal strip. The next time derivative gives Cauchy convergence of each in every such sup norm. The resulting nonnegative smooth trace at $T$ is admissible in the lemma. The old and new time jets match by differentiating the equation recursively, using continuity of $Q$ from Section 7.1. This gives the asserted smooth extension and finishes Theorem 2.

**Macroscopic corollary.** On the torus for $0<s\le1/4$ with the full kernel comparability, the sole bound
$$
                 \sup_{t<T,x}\int R_v^2 f(t,x,v)\,dv<\infty
$$
also suffices for smooth continuation in our class. Indeed the regularity step just used starts directly from this bound, and the lemma restarts the resulting smooth trace. This corollary bypasses the superlevel criterion. It explains what is missing from a direct use of the macroscopic approach on the hard branch. One needs control of the spatial supremum of the local mass and energy, whereas conservation gives their spatial integrals. On the physical line the same regularity range $\gamma+2s\ge0$ extends to $s=1/2$, with continuation for $1/4<s\le1/2$ also following directly from part (b) of that corollary. For $s>1/2$, $\gamma+2s<0$ and this particular derivative estimate no longer applies.

## 8. Further consequences and tests of strength

### 8.1 An integrable logarithmically weakened criterion

Let $\Phi:[0,\infty)\to[1,\infty)$ be continuous nondecreasing with
$$
             \int_1^\infty \frac{du}{u\Phi(u)}=\infty .
$$
In (1) without the band restriction, replace $\lambda r^a$ by $\lambda r^a/\Phi(\lambda)$ and call the result $K^\Phi$, keeping the same fraction $\delta$. Then **$\int_0^T K^\Phi<\infty$ suffices** for all conclusions about boundedness and continuation stated in Theorem 2. Indeed if $A_{16}$ were unbounded, take consecutive dyadic levels $L$ in the proof of (3). The last-upcrossing intervals before the first passage to $2L$ have disjoint interiors. Throughout each, $\lambda\le2L$ for every admissible superlevel. Thus $\int K^\Phi$ on that interval is at least $(\log 2)/(C\Phi(2L))$. These contributions have divergent sum by monotonicity and the integral hypothesis.

For example the single quantity
$$
 \int_0^T\sup_{\substack{x\\\lambda>0}}
 \frac{\lambda}{1+\log^+\lambda}
       |\{v:f(t,x,v)>\lambda\}|^{(3+\gamma)/3}\,dt                 \tag{21}
$$
suffices, by (13)'s first comparison applied at each height. This log improvement concerns the height of the unweighted distribution. No moment factor is placed inside the observable.

### 8.2 Separation on smooth profiles

The inequalities in (13) can each be strict by unbounded factors. For the second, translate a fixed smooth bump arbitrarily far in velocity. For the first, fix a smooth nonnegative bump supported in the unit ball, equal to one on the half ball, with values at most one. Use $n^3$ copies on a cubical grid of spacing $1/n$ in a bounded cube, with radius $h=\sigma/n$ and height $h^{-a}$. Fix $0<\sigma<1/10$ sufficiently small depending on $\delta$. A ball of radius $r\ge 1/n$ meets at most $(2n(r+h)+2)^3\le(5nr)^3$ supports. Its occupied fraction is at most $125\sigma^3<\delta$. For smaller balls $\lambda r^a\le\sigma^{-a}$. Hence $K$ is bounded independently of $n$, but $W_a\gtrsim n^a$ by the total core volume. Even the mass grows like $n^a$ at fixed $\sigma$. Multiplying by a spatial bump of shrinking support can keep total mass and energy bounded without changing the supremum comparison. These are static examples only.

### 8.3 A thin velocity layer cannot sustain certain singularities

A concrete application distinguishes (1) even from the critical weak space integrated in time. Write $u=T-t$. Suppose near $T$, uniformly in $x$,
$$
 f(t,x,v)\le H(t,x,v)+u^{-1-a/2}
   \mathbf 1_{\{|v\cdot n(t,x)-b(t,x)|\le u\}},
 \qquad |n(t,x)|=1,\qquad
 \int^{T}\sup_x W_a(H(t,x,\cdot))\,dt<\infty ,
$$
where $H\ge0$. The plane may move and turn arbitrarily. Then no breakdown occurs in the regimes of Theorem 2. Indeed on a ball in (1) either $H>\lambda/2$ on more than a $\delta/2$ fraction or the layer term exceeds $\lambda/2$ on more than that fraction. For the first case apply (13) with $\delta/2$. In the second, the intersection volume is at most $2\pi u r^2$, so $r\le 3u/\delta$ and $\lambda r^a\le 2(3/\delta)^a u^{-1+a/2}$, integrable since $a>0$. This conclusion does not require a bound on speed along the plane.

For comparison, smooth profiles of that height with a plateau of thickness comparable to $u$ and fixed tangential area can have mass density of order $u^{-a/2}$ and $W_a$ of order $u^{-1-a/6}$, whose time integral diverges. This compares hypotheses only and does not construct such an evolution.

### 8.4 Optimal velocity power for a linear contact inequality

For the pure-power kernel the only $p_0\in(0,\infty]$ allowing a universal estimate
$$
           Q(h,h)(v)\le C h(v)\|h\|_{L^{p_0,\infty}_v}
$$
at every $R_v^m$-weighted maximum of every nonnegative smooth compactly supported $h$ is $p_0=3/a$. The same uniqueness of the exponent holds for strong $L^{p_0}$, with the usual convention at infinity. Sufficiency follows from (12) and (13).

For necessity choose a smooth radial cutoff $\psi$ supported in the unit ball with $0\le\psi\le1$, equal to one near zero and with $Q(\psi,\psi)(0)>0$. To verify existence, first use the unit ball indicator at zero in (4). For $d<1$, $d\tan\alpha\le d$, so its collision value is
$$
       \frac{4\pi}{a}\int_0^{\pi/4}\beta(\alpha)(c^{-a}-1)\,d\alpha>0 .
$$
Approximate from inside by such smooth cutoffs equal to one on $B_{1-1/j}$. For $j\ge2$ and $\tan\alpha\le1/2$ the second gain factor is exactly one wherever the first is nonzero. This supplies an integrable $O(\alpha^2)$ majorant of the bracket there. Away from zero use bounded convergence under the finite angular measure. Fix one cutoff with positive value of $Q$.

Set
$$
 h_r(w)=(R_{v_r}/R_w)^m\psi((w-v_r)/r).
$$
Use $v_r=0$ for $r\downarrow0$ and $v_r=r^2(1,0,0)$ for $r\uparrow\infty$. In both limits $h_r(v_r)=1$ is a weighted contact and $h_r(v_r+r\,\cdot)\to\psi$ in smooth compact support topology. Scaling (4) and using circle cancellation for continuity yields
$Q(h_r,h_r)(v_r)/r^a\to Q(\psi,\psi)(0)>0$.
Either velocity norm scales as $r^{3/p_0}$ up to fixed factors. The two limits force $a=3/p_0$. This proves optimality only for the displayed contact estimate. The log criterion above uses time evolution and makes no such linear estimate.

## 9. Relation to existing results and open boundary

* [Pointwise bounds and obstructions to blowup, Theorem 1.1 and Sections 5 and 7](https://arxiv.org/pdf/2605.20426) gives the integrated weighted sup criterion $A_a$ and the strategy of exploiting the sign of small-velocity contributions. Its Theorem 1.3 gives soft continuation. Equations (6)–(12) here give an explicit sufficient weight range and replace that coefficient by a volume test local to the contact height. Simply estimating the full soft collision potential by critical weak $L^{3/a}$ would encounter an endpoint divergence.
* [Unconditional pointwise bounds in space dimension one, Sections 3–4](https://arxiv.org/pdf/2612.02164) uses loss absorption for cutoff hard spheres with a one-dimensional flux argument. [Public tracker issue 1838 for PC-667](https://github.com/OpenRSI-Foundation/physics-commons/issues/1838) describes an occupancy and great-circle argument for cutoff hard spheres. Those are relevant precedents for the geometric idea. The present contribution concerns the singular angular integral, the distance-dependent retention of loss, the critical shell summation for variable $\gamma$, and the localized height and time criteria. We make no priority claim for the great-circle estimate itself.
* [Decay estimates and continuation, Theorems 1.1–1.3](https://arxiv.org/pdf/2311.02235) treats soft potentials using pointwise-in-time bounds on suitable moments and velocity integrability. [Regularity conditional to pressure and moment bounds](https://arxiv.org/abs/2408.03067) concerns a different set of hypotheses. The hard continuation argument above uses a separate smooth restart lemma. It does not infer smooth existence from the weak-solution conclusion of [Local well-posedness for hard potentials](https://arxiv.org/abs/2602.19148).
* The [very-hard singularity construction](https://arxiv.org/abs/2612.22151) assumes $\gamma>\sqrt3$, outside $\gamma=1-4s<1$. No singular solution in that work supplies the missing alternative here.

The critical observable is invariant under velocity translations and scales by amplitude times velocity scale to the power $3+\gamma$, just as the collision rate does. Conservation laws integrated in $x$ do not by themselves give its time integrability after the spatial supremum. What remains is to control this concentration dynamically for arbitrary large data or to construct data producing an actual breakdown. For the whole-space hard and Maxwell cases we have only the velocity estimates here. For kernels comparable only near zero with merely integrable folded remainder, the a priori estimates require no additional hypothesis, but we have used standard full comparability when invoking external regularity or existence. The proposed advances are analytic and require expert review.

## 10. An explicit instance for reproducibility

Here is an optional fully specified set of constants for the central collision estimate. Take $s=1/2,\gamma=-1,a=2,m=16$ and normalize the folded angle measure by
$$
 t=\tan\alpha,\qquad \beta(\alpha)\,d\alpha=t^{-2}\,dt,\quad 0<t\le1.
$$
In this section $t$ denotes angle alone. This is a member of the card's class. One may use
$$
 \delta=2^{-1606},\qquad \kappa=2^{-1538},\qquad C=2^{1866}
$$
in (2)–(3) for this normalization. These deliberately loose constants certify existence and are unsuitable for estimating realistic lifetimes. We record the details so the finite inequalities can be checked independently.

1. Take $\varepsilon=\eta=2^{-16}$, $B=2^{256}$. In (6) the perturbation has absolute value at most $7\varepsilon b'$ and the absolute value of its mean is at most $3\varepsilon b'^2$. This uses $q\le2$. Taylor for $x^{-8}$ has quadratic remainder coefficient at most $8\cdot9\cdot2^9$ on $[1/2,3/2]$. Thus the factor after averaging is bounded by $1+E b'^2$, where $E=24\varepsilon+49\cdot8\cdot9\cdot2^9\varepsilon^2<1$. The sum with the fourth powers is $1-(2-E)c^2p^2$.
2. Cut directly in $t$ at $u=\eta/(1+d/R)$. The Hessian of $R^{16}R_z^{-16}$ on $|z-v|\le R/2$ has operator norm bounded by $(16+16\cdot18)2^{18}/R^2$. Here $c^{-2}=1+t^2$, so the averaged bracket is bounded above by $C_0(1+d/R)^2 t^2$ with $C_0=1+304\cdot2^{18}$. The small integral costs at most $C_0\eta(1+d/R)$. Loss on $[u,2u]$ gives $(1+d/R)/(2\eta)$, leaving at least $b_0=1/(4\eta)$ times $J$.
3. Set $D=2^{16}$. When $d>DR,\ t\ge u$, $g(w)\le\min((2/D)^{16},(4t/\eta)^{16})\le(2/D)^{12}(4t/\eta)^4$. After swapping, $p^{-2}t^{-2}\le2t^{-4}$, hence the coefficient of $J$ costs at most $2(2/D)^{12}(4/\eta)^4\le b_0/2$.
4. Put $b_1=b_0/2$, $\ell=2^{-33}\le\eta/(1+D)$. In (8) take the inner integral in $dt$ over $[\ell,1]$ at displacement $(d\cdot t)e$. Use $C_1=2\ell^{-2}$ and $C_2=32C_1$ since $4\pi<16$ and the radial substitution costs at most 2. In (10) take $C_3=35\cdot 2^{34}$. The ratio of endpoint radii is $2^{34}$, giving multiplicity at most 35, and the radial density $d^{a-1}=d$ loses at most $2^{34}$ relative to $r$. The factor $4\pi>1$ in $J$ can be dropped.
5. Use 2 in (9) since the near integral is $2\arcsin(h)/\pi\le h$ by convexity and the far kernel is at most $1/h$. With $\tau=2^{-1280}$, $2C_2 B^{3/4}\tau^{1/4} C_3\le b_1/2$. The asserted $\delta$ is below the fraction in Section 4, $\kappa=\tau\varepsilon^{16}/4$, and $2C_2 B^2/(\tau(1-2^{-2}))\le C$.

The accompanying `verify_all.py` checks the scalar certificate, collision geometry and additional symbolic identities, including endpoint inequalities for the physical exponents. Its negative controls perturb proof inputs. Analytic limit arguments, imported PDE results and novelty require separate review.

