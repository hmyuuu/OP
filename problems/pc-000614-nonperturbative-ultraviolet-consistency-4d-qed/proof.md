# Screening of long photon modes in compact lattice QED with many staggered fields

**Partial Result for [Physics Commons PC-614](https://openrsi.foundation/openrsi-physics/commons/p/PC-000614/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and conventions

Consider the periodic four-dimensional lattice of side $L$, an even integer at least 8, with $V=L^4$ sites. On positively oriented bonds put $U_\mu(x)\in U(1)$ with product probability Haar measure. Write $e^{iF_p}$ for the oriented product around a plaquette, $-\pi<F_p\le\pi$, and $W_p=|1-e^{iF_p}|^2$. Set $W=\sum_p W_p$, counting each unoriented square once. The probability density is proportional to

$$
 e^{-\beta W/2}\, D_m(U)^N,\qquad
 D_m(U)=\det\left(m+\tfrac12\sum_{\mu=1}^4\eta_\mu(T_\mu-T_\mu^*)\right),
 \quad \eta_\mu(x)=(-1)^{\sum_{j<\mu}x_j}.
 \tag{1}
$$

$T_\mu f(x)=U_\mu(x)f(x+e_\mu)$ uses **antiperiodic** fermionic boundary conditions in every direction. The boundary signs are external to $U$. This is the compact Wilson photon action with $N\ge1$ unrooted staggered fields, minimal unit link charge and inverse bare squared coupling $\beta\ge0$. The case $\beta=0$ is included as an induced-action endpoint. No expansion of the measure in the bare coupling is used. The staggered hopping part is anti-Hermitian and anticommutes with site parity, so $D_m\ge0$. Write $1$ for the trivial gauge field, which has $D_m(1)>0$ even at $m=0$. Define $S=-\log(D_m(U)/D_m(1))$, allowing $+\infty$.

All norms on cochains use counting measure. Write $d$ for the forward coboundary, $d^*$ for its adjoint. At each nonzero lattice momentum $k=2\pi n/L$ in the first Brillouin zone, let $v$ be any real unit two-cochain in the image of $d$ with support in the pair $\pm k$ in Fourier space. Define the finite-volume electromagnetic coupling by

$$
 g_v^2=\mathbb E\langle v,F\rangle^2 .
 \tag{2}
$$

We also treat the version with $\sin F$ componentwise. At quadratic Maxwell action $\beta\|dA\|_2^2/2$ on real transverse potentials, the linear version gives exactly $1/\beta$. For momentum along axis 1, a normalized cosine or sine in the $12$ plaquettes measures the transverse photon propagator multiplied by $4\sin^2(k_1/2)$. The source couples to a gauge-invariant field strength. This definition fixes the field normalization by the unit matter transport in (1). It is a finite-resolution charge scheme. No identification with a particle scattering charge in an infinite-volume limit is assumed.

**Theorem.** Fix $M<\infty$ and take $0\le m\le M/L$. Constants may depend on $M$. Put $\ell=\log L$.

1. There is $c>0$ independent of $L$ such that
   $$
   S\ \ge\ c\left(W+L^{-3}\sum_{\mu,y}|1-H_\mu(y)|^2\right),
   \tag{3}
   $$
   where $H_\mu(y)$ is the straight $U$ holonomy on the line with transverse coordinate $y$. In particular the determinant maximizer is unique modulo gauge. The plaquette part alone holds for all $0\le m\le1$ with an absolute constant.
2. For $4\mid L$, at **every** integer $N\ge1$ and every $\beta\ge0$, for any set $E$ of plaquettes,
   $$
   \mathbb E\exp\{c'(N+\beta)\sum_{p\in E} W_p\}\le \exp(C|E|).
   \tag{4}
   $$
   At sufficiently large fixed $N+\beta$, the probability that a specified dual bond belongs to a connected component of occupied magnetic-current bonds of size at least $r$ is at most $\exp[-c''(N+\beta)r]$. This includes zero bare gauge stiffness and massless matter.
3. For sufficiently large $L$ divisible by four, assume $0\le\beta\le N\ell$ and either
   $$
   N\ge C_0 L^4\ell
   \quad\text{or}\quad
   \beta\ge C_0 L^2\ell^2 .
   \tag{5}
   $$
   Here $C_0$ is a sufficiently large constant. Uniformly for $0<|k|=o(1)$,
   $$
   \boxed{\displaystyle
   \frac{1}{N g_v^2}=\frac{\beta}{N}
         +\frac{2}{3\pi^2}\log\frac1{|k|}+O(1).}
   \tag{6}
   $$
   The same holds for the sine version. The $O(1)$ is bounded uniformly once $|k|$ is sufficiently small. A fixed finite orthonormal family of such modes, each multiplied by
   $\sqrt{\beta+N(2/(3\pi^2))\log(1/|k|)}$ on the corresponding field coordinate, converges in joint moments to independent standard real Gaussians. The family may depend on $L$.
4. Under the same hypotheses as part 3, with $Lm\to m_*\ge0$ on the unit physical torus, the curvature multiplied in physical units by $\sqrt{\beta+N(2/(3\pi^2))\log L}$ has the free Maxwell curvature limit in law in $H^{-s}$ for each $s>2$, in the zero harmonic sector. In the gauge of Section 5 the joint smeared Schwinger functions with any fixed finite number of labeled fermion groups converge to the product of Maxwell and free Dirac Schwinger functions. Section 10 specifies the fields, gauge extension and taste counting. This statement includes $m=0$ at every cutoff.

With spacing $a=R/L$ and fixed physical side $R$, fixed nonzero $n$ gives a fixed physical wave vector $2\pi n/R$. Even $Ng_v^2$ goes to zero. For (6) a growing physical box is also possible if the integers are scaled to keep a fixed nonzero physical momentum and the **bare** mass still satisfies the stated bound. The coefficient is the usual four Dirac tastes per staggered field times $1/(6\pi^2)$. The content of (6) is a bound on the **full integral** uniform in a joint cutoff and flavor limit, including fixed positive $\beta$ and $\beta\downarrow0$. The coefficient by itself is familiar.

## 2. Reflection at a pair of cuts

We give details because both the small-mass bound and the probability estimates depend on which reflections are allowed. The argument works in lower dimensions too. First take $m>0$. Any coordinate can be put first in the staggered ordering by diagonal signs. Swapping adjacent coordinates $i,j$ uses $(-1)^{x_i x_j}$. In the normal direction use two opposite cuts between layers. Move the antiperiodic seam to one cut by diagonal signs. Gauge-transform the gauge links crossing both cuts to one. The crossing bonds are disjoint. Order each half from the same cut inwards, so the right half is in reflected order. With $\tau=1/2$, the matrix has form

$$
 \begin{pmatrix}P&\tau EE^*\\-\tau EE^*&Q^*\end{pmatrix}.
 \tag{7}
$$

$E$ embeds the two boundary layers into a half. $P$ is the open half matrix, and $Q$ is the same construction for the reflected right links, inverting normal links when their orientation reverses. Indeed tangential hopping signs flip across the reflection, reversed normal hopping changes sign, and the seam makes the two left-to-right entries have the same sign. An overall boundary sign can be changed by a constant sign on one half. Both open matrices are mass plus anti-Hermitian hopping. With $X=\tau E^*P^{-1}E$, $Y=\tau E^*Q^{-1}E$, the determinant is

$$
 \det P\,\overline{\det Q}\,\det(I+Y^*X).
 \tag{8}
$$

The last factor is the inner product of lists of all minors with matching row and column sets between the two lists, including the empty minor, by Cauchy–Binet. Thus log determinant is bounded above by the average for the two fields obtained by reflecting one half onto the other. These copies have trivial crossing plaquettes. More precisely the gain in that average is at least

$$
 \frac{\|X-Y\|_{\rm HS}^2}{2(1+\tau^2/m^2)^2}.
 \tag{9}
$$

For a proof, normalize the columns of $\binom I X$ by $(I+X^*X)^{-1/2}$, and similarly for $Y$. The squared absolute normalized determinant in (8) is the determinant of $I-B^*B$, where projection onto the orthogonal complement of the second graph gives
$B=(I+YY^*)^{-1/2}(X-Y)(I+X^*X)^{-1/2}$.
Use $-\log(1-u)\ge u$ and $\|X\|,\|Y\|\le\tau/m$ in operator norm.

Here are two consequences for maximization.

* With no added term, maximize log determinant, breaking ties by the smallest count of nontrivial plaquettes. If any plaquette is nontrivial, cut through it. Both copies maximize, and their average count drops, a contradiction. For a flat field, reflection in a direction sets its holonomy to one and preserves the tangential holonomies. Repetition gives the trivial field.
* More generally add to log determinant a sum of gauge-invariant defects supported **within** slices perpendicular to each of a set $J$ of spectator directions, invariant in sum under those reflections. Examples are a multiple of $\sum_{p\parallel ij}W_p$ for $J$ complementary to $i,j$, or a multiple of the sum of line defects in direction $i$ for $J$ complementary to $i$. On copying, the average of the added term is unchanged. Minimize the number of nontrivial plaquettes involving a spectator among the maximizers. By the same counting argument all plaquettes involving a spectator are trivial at the selected maximizer. Each spectator holonomy is then independent of the base point. Reflect successively to set these holonomies to one, retaining all previous properties. Parallel transport puts spectator links at one and all other links independent of the spectator coordinates. The construction is path independent on spectator tori by flatness and trivial cycles.

For these fields log determinant is the **sum** over spectator antiperiodic momenta $p_j=(2b_j+1)\pi/L$ of the log determinants in the remaining dimensions at mass

$$
 t(p)=\left(m^2+\sum_{j\in J}\sin^2 p_j\right)^{1/2}.
 \tag{10}
$$

Indeed order spectators last. In the square of the hopping matrix the mixed terms cancel and the spectator part is the scalar sum of squared central differences. Use $\log D_m=\tfrac12\operatorname{Tr}\log(m^2-\mathrm{hopping}^2)$. The same decomposition holds for the reference. Thus a gap for a positive fraction of slices in momentum space can pay for a real-space defect at the maximizer of the augmented functional. This is how we avoid dividing by the original mass.

## 3. A quantitative two-dimensional estimate and its lift

In dimension two let $3/2\le t^2\le3$. We prove

$$
 \log D_t(1)-\log D_t(U)\ge bW,\qquad b=1/200000.
 \tag{11}
$$

For a single normal cut, identify tangential layers by parallel transport across that cut. The squared Hilbert–Schmidt mismatch of the two tangential hopping matrices with the alternating normal sign removed is $\tfrac12\sum_{\rm cut} W_p$. Each link occurs in two matrix entries with modulus factor $1/2$. Maximize this norm over parallel cuts and call the maximum $D$. Use a maximizing cut and its opposite in (7). In estimating just the first boundary diagonal block, gauge each half along its normal bonds starting with the chosen boundary. This does not change that block of its inverse. No agreement at the far boundary is required for this estimate. At depth $h$ the mismatch between corresponding tangential matrices is at most $(2h+1)D$ by telescoping in the common parallel frame from layer $-h-1$ to layer $h$. The staggered signs of the two compared blocks of $P,Q$ agree.

Let $R_h$ denote the first diagonal inverse block of the tail starting at depth $h$, with $R_{L/2}=0$. Its inverse is
$S_h=tI+B_h+\tau^2R_{h+1}$, where $B_h$ is the signed tangential hopping. Each $\|R_h\|\le 1/t$ for nonempty tails. Denote differences of the two recursions by $\Delta$. Then $\|\Delta R_h\|_{\rm HS}\le t^{-2}\|\Delta S_h\|_{\rm HS}$. Consequently

$$
 \|\Delta S_0\|_{\rm HS}\ge D\left(1-\sum_{h\ge1}(2h+1)(1/6)^h\right)=8D/25.
$$

Since $\|S_0\|\le t+1+\tau^2/t\le4$, the inverse mismatch is at least $D/50$. Thus (9) gives a gain at least
$\tau^2 D^2/[2(1+1/6)^2\,50^2]>4bD^2$ when $D>0$. The average loss of $bW$ under copying is at most $4bD^2$ from the two cuts. A maximizer of $\log D_t+bW$ must therefore have $D=0$. The flat comparison of Section 2 proves (11).

For $m\le1$, take two spectators in four dimensions. At least $L/6$ antiperiodic momenta in each have $\sin^2 p\ge3/4$. Indeed the two good intervals each have length $\pi/3$, giving at least $2\lfloor L/6\rfloor$. Thus at least $L^2/36$ masses in (10) obey (11). On the rest use the zero-defect comparison of Section 2. At a spectator-independent maximizer the total defect in the chosen orientation is $L^2$ times its two-dimensional value. Applying Section 2 to the augmented functional therefore gives $S\ge(b/36)\sum_{p\parallel ij} W_p$. Average over the six orientations. This gives $b/216$ for the coefficient of $W$. For any fixed larger upper mass bound the identical proof works with $4$ in the bound on $\|S_0\|$ increased and $b$ decreased accordingly.

For three spectators the remaining one-dimensional determinant with line phase $u$ is proportional to
$\cosh(L\operatorname{arsinh}t)+\cos u$. To see this, pair opposite sine eigenvalues. The product over $L/2$ momenta of $t^2+\sin^2((2\pi b+\pi+u)/L)$ follows by factoring $T_{L/2}(1+2t^2)-\cos(\pi+u)$ with $T_n$ the Chebyshev polynomial. The log loss is at least
$(1-\cos u)/(\cosh(L\operatorname{arsinh}t)+1)$. Even a single spectator triple $(\pi/L,\pi/L,\pi/L)$ gives a positive coefficient depending only on $M$ for $m\le M/L$. Use the augmented functional with coefficient proportional to $L^{-3}$ per line, then average the four bounds with the plaquette bound. For example the line penalty for one direction can be taken as $[2(1+\cosh\sqrt{M^2+3\pi^2})]^{-1}$ times the average line defect. This proves (3) by continuity down to zero mass, exponentiating before taking the limit and using $M+1$ if necessary.

We record also the upper bound for a constant potential $h/L$ with $h\in[-\pi,\pi]^4$,

$$
 c|h|^2\le S(0,h)\le C |h|^2\qquad (|h|\le1).
 \tag{12}
$$

Here and below $S(A,h)$ uses links $\exp i(A+h/L)$. The lower bound holds on the whole cube by (3). For the upper bound change one twist at a time. In the squared hopping matrix the constant covariant translations commute. The same one-dimensional product therefore holds with other momenta shifted by their twists. Each increment is bounded by $C h_j^2 e^{-L\operatorname{arsinh}t}$. The sum over the other three momenta is bounded uniformly, since on bounded $t$ the inverse hyperbolic sine dominates a positive multiple of $t$ and $|\sin p|$ dominates distance to $\pi\mathbb Z$ times $2/\pi$. Grouping mesh points by distance in lattice mesh units gives a convergent exponential sum, uniformly in the shifts.

## 4. Bounds in the interacting measure

### Normalization

Set $T=N+\beta$, $r=3V-3$, and let $Z$ use the normalized determinant $e^{-S}$. We claim
$$
 Z\ge e^{-CV}T^{-r/2}N^{-2},\qquad
 \int e^{-NS-\beta W/2+c_1 TW}\,dU\le e^{CV}T^{-r/2}N^{-2}.
 \tag{13}
$$

For the upper bound reserve half of (3) and choose $c_1>0$ small enough to retain a penalty proportional to $TW$. There are $r$ independent plaquette rows over the reals. Fourier transformation gives rank three per nonzero momentum and zero at the origin. Add one straight cycle per direction, independent by evaluation on constants. These $r+4$ angles are independent Haar under product Haar since an integer matrix of full row rank maps tori onto. Drop the remaining penalties. The circle integral of $e^{-s|1-z|^2}$ is at most $C/\sqrt s$ for $s>0$. Thus the cost for four selected lines is bounded by $C L^6/N^2$, which suffices.

For the lower bound gauge-fix a spanning tree avoiding wrap bonds. Tree reduction leaves $r+4$ independent Haar chords, as follows also by conditioning on the tree. Pick one wrap chord per direction. Put angles $h_j$ of size at most $\epsilon/\sqrt N$ on the entire corresponding seam, then add independent uniform errors of size at most $\epsilon/\sqrt T$ on all chords except the four selected ones. The parametrization has unit Jacobian, is injective for small fixed $\epsilon$, and gives $\beta W\le CV$. For fixed other bonds the determinant on one bond is a nonnegative trigonometric polynomial of degree at most one, since forward and backward entries each occur at most once per permutation. Its arc average about any angle is at least $\operatorname{sinc}(\epsilon/\sqrt T)$ times its central value, since its constant term is nonnegative. Iterate and then use Jensen for the $N$th power. Here $\operatorname{sinc} x=\sin x/x\ge e^{-C x^2}$ near zero. The loss is at most a factor $\exp(CNr/T)$, and (12) costs another bounded factor after the power. This proves (13). In particular
$$
 \mathbb E e^{c_1 T W}\le e^{CV}.
 \tag{14}
$$

### Reflections under the integral

For gauge-invariant functions of links internal to a half, reflection gives the Cauchy–Schwarz bound under (1). Here is a direct verification. Condition on the crossing links and gauge-transform them to one, leaving product Haar internally and preserving all internal observables of this type. Formula (8) is a positive semidefinite kernel in the two half configurations. Its integer power is also such a kernel by tensor products. Each crossing photon factor is proportional to $e^{\beta\cos(u-v)}$ for matched tangential bond angles. Its Fourier coefficients are nonnegative by the power series of $\exp((\beta/2)(z+z^{-1}))$. Internal weights split into two copies. This proves the bound, also by a limit at $m=0$. Moving the external antiperiodic seams does not affect the measure. Translation invariance follows since translations of staggered signs are removed by diagonal site signs on the even torus.

To obtain (4), fix an orientation $ij$ and fix the two parities of the base point along $i,j$. The resulting class consists of $V/4$ plaquettes in disjoint site blocks of side two in these directions and one in the others. Mark any subset of these blocks by the factor $e^{c_1 TW_p}$. For cuts along block boundaries, the log expectation is bounded above by the average of the two reflected log expectations. Subtract a constant per mark equal to the all-marked log expectation divided by the number of blocks. The maximum of this adjusted quantity over subsets occurs at a constant marking. Indeed among maximizers minimize the count of neighboring block disagreements. Cutting at a disagreement reduces the average count, while both copies must maximize. The cut pairs exist because the number of blocks per direction is even **when $4\mid L$**.

Both constant markings give zero adjusted value. By (14) the cost per mark is at most $4C$. Hölder across the 24 classes proves (4) with $c'=c_1/24$.

An occupied dual bond means that the oriented principal flux sum around its primal three-cube is a nonzero multiple of $2\pi$. Some face has $|F_p|\ge\pi/3$, hence $W_p\ge1$. A plaquette meets four such cubes. For any $r$ specified distinct occupied bonds the union of their at most $6r$ faces has total $W$ at least $r/4$. Apply (4) and count connected sets rooted at the given bond by walks of length $2(r-1)$ in the bond adjacency graph of degree at most 14, traversing spanning trees. A larger component contains a connected subset of size $r$ at the root. This proves the magnetic-current assertion. It gives no direct bound on a coherent long-wavelength photon fluctuation at fixed $N$.

### A second concentration bound

For $\beta>0$ we need an estimate on linear combinations, with no cost per occupied site. Replace $\cos F_p$ in the photon action by $\cos(F_p-b_p)$ and call the partition function $Z(b)$. Then $Z(b)\le Z(0)$. Indeed for each crossing square the Fourier coefficients now have extra unit phases. In the feature-space proof of Cauchy–Schwarz above these give a diagonal unitary, so $Z(b)$ is bounded by the geometric mean of the two copied integrals with crossing shifts zeroed. Reflect all internal shifts as oriented two-cochains. At a maximum on the torus of shifts with the fewest nonzero entries, a cut through a nonzero shift would reduce the average count. This proves the assertion. For real coefficients $s_p$ choose $\sin b_p=s_p/\beta$, $\cos b_p\ge0$ where $|s_p|\le\beta$, and $b_p=0$ elsewhere. Use $1-\cos b_p\le\sin^2 b_p$ on the former set and $|s_p|\le s_p^2/\beta$ on the latter. Thus

$$
 \mathbb E e^{\langle s,\sin F\rangle}\le e^{\|s\|_2^2/\beta}.
 \tag{15}
$$

## 5. Coordinates and localization of the curl

We use two elementary lattice estimates. On mean-zero periodic functions
$\|u\|_4\le C\|du\|_2$ in four dimensions. The version with right side $C(\|du\|_2+L^{-1}\|u\|_2)$ holds without centering. One proof extends periodically and cuts off on a box of side $3L$ with slope $O(1/L)$. On $\mathbb Z^4$, bound $|f|$ along each coordinate by the line sum of $|\nabla_j f|$. Multiplying the four bounds to power $1/3$ and summing by the discrete Loomis–Whitney inequality (iterated Hölder) yields $\|f\|_{4/3}\le C\|\nabla f\|_1$. Apply to $|u|^3$ and use Cauchy–Schwarz. For centered functions remove the lower-order term by the Fourier gap. On the real space $\mathcal A$ of mean-zero co-closed one-cochains the same estimate gives $\|A\|_4\le C\|dA\|_2$ since the Hodge Laplacian $\Delta$ is the scalar lattice Laplacian componentwise.

The operator $K=d^*\Delta^{-1}$ with zero mode omitted has row norms bounded in $\ell^2$, since
$V^{-1}\sum_{k\ne0}|\widehat k|^{-2}\le C$, $\widehat k_j=2\sin(k_j/2)$, by counting shells. Also $\|dK\|_{2\to2}\le1$ and $\|Kf\|_4\le C\|f\|_2$.

If all $|F_p|<1$, the Bianchi relation gives $dF=0$, since $6<2\pi$. Each parallel coordinate two-torus has flux $2\pi$ times an integer independent of transverse position by closure. The component sum divided by $L^2$ is the same flux. If these normalized sums are smaller than $2\pi$ in absolute value, the harmonic part vanishes. Then $A=KF\in\mathcal A$ satisfies $dA=F$. The remaining flat links are gauge equivalent to $\exp(ih/L)$ for unique $h$ modulo $2\pi$ in each component. This follows by removing the four cycle phases and integrating along paths. In this chart, Haar modulo gauge is constant times $dA\,dh$ for Lebesgue measure on $\mathcal A$ and a fundamental cube. Indeed the parametrization is a linear map followed by the quotient exponential, locally of full rank by the orthogonal decomposition into gradients, constants and $\mathcal A$. Injectivity follows from principal curl and the four remaining phases.

Let $\rho=\epsilon_0/\sqrt\ell$ with $\epsilon_0$ a sufficiently small fixed constant. Call a probability or error **negligible** if it is $O_D(N^{-D})$ for every fixed $D$, for a single choice of the threshold $C_0$. Given $0<\delta<1/4$, choose $C_0$ in (5) so that except for negligible probability the chart applies and $\|A\|_4\le\delta\rho$. Here is the proof.

Under the first condition use (14) and $\|F\|_2^2\le(\pi^2/4)W$. The probability of $\|F\|_2>c\delta\rho$ is at most $\exp(CV-c_*T\delta^2\rho^2)$ for a fixed positive $c_*$. Increasing $C_0$ makes this negligible. Small norm implies both criteria for the chart by Cauchy–Schwarz. Use the bound for $K$.

Otherwise $N<C_0 L^4\ell$ and $\beta\ge C_0 L^2\ell^2$. Here $N\le L^6$ for large $L$. By (4), (15), a union bound and the row estimate, except for probability $O(\exp(-c\ell^2))$,
$$
 \|F\|_\infty \le C\ell/\sqrt T,\qquad
 \|K\sin F\|_\infty+\max_{ij}|L^{-2}\sum_x\sin F_{ij}(x)|
 \le C\ell/\sqrt\beta.
$$
Indeed (15) gives a Gaussian tail with exponent $-\beta t^2/(4\|w\|_2^2)$ for either sign of a linear functional with coefficients $w$ at level $t$. The error $\|F-\sin F\|_2\le C L^2\ell^3/T^{3/2}$ is $o(\rho)$, proving the flux criteria. We supplement the maximum bound by a second-moment norm bound. Set $Y=K\sin F$. By (15) and an independent standard Gaussian vector $G_0$ in link space,
$$
 \mathbb E e^{s\|Y\|_2^2}
 \le \mathbb E_{G_0}e^{2s\|K^*G_0\|_2^2/\beta}
 \le \exp(C s V/\beta),\qquad s=c\beta/L^2 .
$$
The first inequality integrates the linear tilt $\sqrt{2s}\,K^*G_0$. The second follows by diagonalization since $\|K\|_{\rm op}\le CL$ and $\operatorname{Tr}KK^*\le CV$, taking $c$ small. Hence $\|Y\|_2\le C L^2/\sqrt\beta$ except with probability $\exp(-cL^2)$. It follows that
$$
 \|A\|_4\le\sqrt{\|Y\|_2\|Y\|_\infty}+C\|F-\sin F\|_2
       \le C L\sqrt{\ell/\beta}+o(\rho).
$$
This proves the assertion in the second regime.

## 6. Determinant estimates in a small neighborhood

Use Hermitian Euclidean $4\times4$ gamma matrices, $\{\gamma_i,\gamma_j\}=2\delta_{ij}I$. The naive spin matrix
$B=m+\sum_j\gamma_j(T_j-T_j^*)/2$ has determinant $D_m^4$. Indeed conjugating sitewise by $\gamma_1^{x_1}\cdots\gamma_4^{x_4}$ gives four copies of the staggered matrix, with the same seams for even $L$. We work with $-\tfrac14\log|\det B|$ up to a constant. In the following estimates $a=A+h/L$ is a real link potential, with $\|h/L\|_4\le |h|$. Write $P$ for the momentum projection onto all momenta for which **every** component has distance $\pi/L$ to $\pi\mathbb Z$, with all spins. Its rank is $4\cdot4^4$, independent of $L$. Let $Q=1-P$.

We need a fourth-derivative estimate both for the full determinant at small $h$ and for the compressed determinant on $Q$ at **every** $h\in[-\pi,\pi]^4$. Write $S_Q$ for the corresponding negative quarter log normalized at zero. Uniformly for $\|A\|_4\le c_2$,
$$
 |D^4 S_Q(A,h)[u_1,u_2,u_3,u_4]|
       \le C\ell \prod_i \|u_i\|_4.
 \tag{16}
$$
Directions are expressed as link fields, including constant ones. The full $S$ satisfies the same estimate for $|h|\le1$.

Here are details of the uniformity. At $A=0$ the relevant inverse $G$ (extended by zero on omitted modes) has norm at each retained $p$ at most $C/r_p$ where $r_p$ is distance to $\pi\mathbb Z^4$. Indeed the singular value before inversion is $(m^2+\sum\sin^2(p_j+h_j/L))^{1/2}$. On $Q$ at least one component distance is at least $3\pi/L$, so shifts of size at most $\pi/L$ per component preserve the bound. The number of points of mesh distance in $[j,j+1)$ to the corners is $O((1+j)^3)$ by unit cell volumes. Hence the average of $(C/r_p)^4$ is $O(\ell)$, and $\|G\|_{2\to2}\le CL$. Also $\|G\|_{2\to4}\le C$. Split into the 16 nearest-corner regions and modulate each to zero by lattice signs, removing the antiperiodic twist by a phase of slope $\pi/L$ per direction. The scalar Sobolev bound of Section 5 applies to each piece, since the resulting first differences and $L^{-1}$ times the function are bounded in $\ell^2$ by the input norm. This applies to the adjoint too.

For diagonal multiplication $M_u$, $\|M_u G\|_{\rm op}\le C\|u\|_4$, and
$$
 \|M_u G\|_{\mathcal S_4}^4
 =\sum_{x,y}|u_x|^2|u_y|^2\|(GG^*)_{xy}\|_{\rm HS}^2
 \le C\ell\|u\|_4^4.
$$
The last step uses Cauchy–Schwarz on each translate and Parseval. Shifts, constant spin matrices, projected ranges and phases on the left preserve the estimates up to constants. The perturbation times $G$ has norm at most $C\|A\|_4$ by $|e^{ix}-1|\le|x|$. The inverse at $A$ is thus $G$ times a bounded factor on its domain by the Neumann series. A $j$th derivative of $B$ is a finite sum of shifts multiplied by products of $j$ direction fields (possibly translated) and bounded factors. Group one field with the inverse in $\mathcal S_4$, and each other multiplier separately in $\mathcal S_4$. Consequently the derivative times the inverse has $\mathcal S_{4/j}$ norm at most $C\ell^{1/4}\prod\|u_i\|_4$. Differentiating the log determinant four times gives traces of products with derivative orders summing to four. Schatten Hölder proves (16), also for real parts. This argument justifies differentiability without a mass gap independent of $L$.

Both functions are even under simultaneous negation of $A,h$. For the compression, complex conjugation preserves $Q$ and conjugate gamma matrices are unitarily equivalent to the originals (the ordered Clifford monomials form a trace-orthogonal basis of the complex matrix algebra, so the correspondence defines a star automorphism and hence is inner). Translation invariance makes the derivative in a mean-zero direction at $A=0$ vanish for every allowed $h$. It follows for either function $J$ that
$$
 |J(A,h)-J(0,h)-J(A,0)+J(0,0)|
 \le C\ell\bigl(\|A\|_4^2 |h|^2+\|A\|_4^3 |h|\bigr).
 \tag{17}
$$
Indeed expand twice in $A$ with integral remainder, difference the second derivatives in $h$, and use vanishing of the third derivative at the origin with (16).

### The four constant modes

For $\|A\|_4\le\delta\rho$, (12) and (17) show that $S(A,h)-S(A,0)\ge c |h|^2$ for $\rho/4\le |h|\le1$, taking $\epsilon_0$ small enough. We show also a positive constant lower bound for $|h|\ge1$, including twists where the free determinant vanishes.

On $P$ define the scaled Schur complement
$$
 R(A,h)=L\left(PBP-PBQ(QBQ)^{-1}QBP\right)|_P .
$$
Uniformly in the cube, $\|R(0,h)\|\le C_M$ and
$\|R(A,h)-R(0,h)\|\le C_M(\|A\|_4+\|A\|_4^2)$.
Indeed each unit vector on $P$ has sup norm $O(L^{-2})$, so multiplication by the perturbation on either side of $P$ costs $C L^{-2}\|A\|_2\le C L^{-1}\|A\|_4$. The inverse in the middle costs $CL$. Also $|\det R(0,0)|$ is bounded below by a positive constant. The fixed-dimensional determinant is Lipschitz on bounded sets. At $A=0$, the factor
$\exp[-4(S_Q(0,h)-S_Q(0,0))]$ is bounded above uniformly. The following line factorization verifies this even at twists producing a free zero mode.

For a twist change in direction $j$, group the $Q$ product by fixed transverse momentum. If any transverse component lies outside the nearest set the full line is present, and its absolute determinant ratio is at most one when changing that twist from zero, by the one-dimensional formula. For each of the at most $4^3$ other transverse momenta, remove the four nearest longitudinal momenta. The ratio on this punctured line is bounded by a constant. In fact with $t^2=m^2+\sum_{i\ne j}\sin^2(p_i+h_i/L)$, $Lt\le C_M$, the full scalar product $\prod_{p_j}(t^2+\sin^2(p_j+h_j/L))$ has ratio
$$
 \left(\frac{\cosh(L\operatorname{arsinh} t)+\cos h_j}
 {\cosh(L\operatorname{arsinh} t)+1}\right)^2 .
$$
Writing $s=\pi-|h_j|$, this is at most $C_M((Lt)^2+s^2)^2$. Of the four removed factors two have shifted distance $s/L$ and two have distance $(2\pi-s)/L$. The ratio of their product to the unshifted product is at least $c_M((Lt)^2+s^2)^2$. Cancellation gives the bound, by continuity also at zero. The spin determinant uses the square of this scalar product. Changing the four twists successively proves the asserted upper bound.

Thus
$$
 \frac{D_m(A,h)^4}{D_m(A,0)^4}
 \le \exp[C\ell(\|A\|_4^2+\|A\|_4^3)]
 \left(\frac{D_m(0,h)^4}{D_m(0,0)^4}+C_M\|A\|_4\right).
$$
Here $D_m(A,h)$ denotes evaluation on the corresponding links. By (3) the free ratio is uniformly below one on $|h|\ge1$. Choose $\epsilon_0$ small, then $L$ large. This proves the desired gap. On $|h|\le1/N$, (12) and (17) give $N(S(A,h)-S(A,0))\le C$. The photon weight is independent of $h$. Integration in these four variables bounds the conditional probability of $|h|>\rho/4$ by $C N^4\exp(-cN\rho^2)$.

## 7. Strong convexity where the measure concentrates

Use Euclidean coordinates $z=(dA,h)$ in $\operatorname{im}d\oplus\mathbb R^4$, with $A$ the inverse on $\mathcal A$. On
$$
 \mathcal B=\{\|A\|_4<\rho,\quad |h|<\rho\}
$$
the chart is valid since $\|dA\|_\infty\le4\rho$. Its density is proportional to $\exp(-H)$, $H=NS(A,h)+\beta W/2$. The inner set with both radii $\rho/4$ has probability one up to negligible error. Write $H_0''=H''(0)$ and $J_b=\operatorname{diag}(T I,N I)$ in $z$ coordinates. By (3) on each nonconstant direction and (12) on the constant modes, $H_0''\ge c J_b$. There is no mixed constant and nonconstant block by translation. Evenness, (16), the Sobolev bound and $|\cos t-1|\le t^2/2$ imply on $\mathcal B$
$$
 \begin{split}
 |(H''-H_0'')[w,w]|
 &\le C N\ell\rho^2\|w\|^2+C\beta\rho^2\|w_{\rm curl}\|^2
 \le C' N\epsilon_0^2\|w\|^2 .
 \end{split}
 \tag{18}
$$
The last inequality uses $\beta\le N\ell$. Reduce $\epsilon_0$ as necessary. Thus $H''\ge c_* J_b$ on this convex set. In choosing constants, first fix the small neighborhood and $\epsilon_0$, then fix $\delta$ and increase $C_0$.

We use the following standard form of the Brascamp–Lieb variance inequality. For a density proportional to $e^{-H}$ on a bounded convex domain with $H''\ge B>0$ there,
$\operatorname{Var} f\le\mathbb E\,\nabla f^t B^{-1}\nabla f$.
For clarity, one proof after linear rescaling uses the weighted Neumann operator $\mathcal L=\Delta-\nabla H\cdot\nabla$ on smooth convex subdomains. Integration by parts gives
$\int(\mathcal L u)^2\ge\int\|\nabla^2u\|^2+\int|\nabla u|^2$ with density included, as the second fundamental form term is nonnegative. The first nonconstant Neumann eigenvalue is at least one. Smooth convex exhaustion proves the stated variance bound here (one may round the two ball constraints by high even powers). This uses standard bounded-domain elliptic spectral theory. Linear tilts keep the same bound. Integrating the second derivative of the tilted log partition function yields sub-Gaussian centered linear marginals with variance proxy $w^t B^{-1}w$.

Denote expectation conditioned on $\mathcal B$ by $\mathbb E_b$. All linear coordinates are centered by simultaneous sign symmetry. Smooth even cutoffs $\chi$ equal to one on the inner set and supported inside $\mathcal B$ can be taken with gradient bounded by $C/\rho$ by the Sobolev estimate, for instance by using the fourth powers of the normalized radii. Derivatives of $\chi$ are supported on a negligible set. All integrations by parts below include this cutoff before errors are discarded. On $\mathcal B$ the variables $z,H',H''$ are bounded by polynomials in $N,L$ because the inverse bound of Section 6, finite matrix size and the linear change with norm $O(L)$ suffice. Also $L$ is polynomially bounded in $N$ by (5) and the upper bound on $\beta$. Polynomial costs on the exceptional set are harmless. For the original curvature observables outside $\mathcal B$, use $\|F\|_2\le\pi\sqrt{6V}$.

## 8. The Hessian at the trivial field

We compute the logarithmic term with a uniform bounded remainder in curl coordinates. The details distinguish an infrared finite-volume effect from a spurious photon mass. Use unitary Fourier normalization, and midpoint phases for link components so that $d$ has symbol $i\widehat k\wedge$. Let $K_m(k)$ denote the Hessian of $S$ on potentials. It annihilates $\widehat k$ for $k\ne0$ by gauge invariance. Its entries are real and even in $k$ by total spatial inversion and self-adjointness. The naive operator has hypercubic covariance by spin conjugation, including reflections. At the origin $K_m(0)=O(L^{-2})$ by (12), since a constant potential $h/L$ has squared norm $L^2|h|^2$.

In the following sum $p$ ranges over the antiperiodic mesh, $s_j(p)=\sin p_j$, and
$G(p)=(m-i\gamma\cdot s(p))/(m^2+|s(p)|^2)$. The second derivative of $-\tfrac14\log\det B$ is a term independent of $k$ (two variations of one link), plus
$$
 -\frac{1}{4V}\sum_p
 \cos(p_i+k_i/2)\cos(p_j+k_j/2)
 \operatorname{tr}\big[G(p)\gamma_i G(p+k)\gamma_j\big].
 \tag{19}
$$
Indeed the first variation vertex is $i\gamma_i\cos(p_i+k_i/2)$ times the Fourier amplitude divided by $\sqrt V$, and the second derivative on a link uses the two opposite phases at the same midpoint. We subtract the value at zero, keeping $K_m(0)$ as bounded above. This step retains the contact term correctly.

Here is a sum-to-integral justification of the leading term. All momenta here are in lattice units. Put $q=|k|$, so $q\ge2\pi/L$. Let $r_p$ be as in Section 6. In the union of balls $r_p\le 4q$ the contribution of (19) and its zero counterpart is $O(q^2)$ by $2/(r_p r_{p+k})\le r_p^{-2}+r_{p+k}^{-2}$ and shell counting on the shifted mesh. On $r_p>4q$ Taylor expand to degree two in $k$, symmetrizing under $k\mapsto-k$. The third derivative is bounded by $C r_p^{-5}$ using the inverse derivative rule, so the averaged remainder is $O(q^2)$. Away from fixed small corner balls the quadratic term is $O(q^2)$. Within each ball the degree-two coefficient can be replaced by that of the massless continuum integrand at that corner, at an averaged error $O(1)$ in the coefficient. In detail, writing $u$ for displacement from the corner and $r=|u|$, rescale $u$ and the differentiation variable by $r$. Two derivatives contribute $r^{-2}$ and the two inverses $r^{-2}$. In the rescaled expression denominators stay bounded away from zero, sine divided by $r$ and cosine have errors $O(r^2)$ with two derivatives after removal of corner signs. Replacing $m/r$ by zero costs $O_M(m/r)$ by smoothness. Thus the error is bounded by $C_M(r^{-2}+m r^{-5})$, integrable in the stated averaged sense since $m/q=O_M(1)$. The signs cancel by replacing each gamma matrix by its corner-signed version.

For a homogeneous degree $-4$ coefficient the mesh average on the annulus equals the integral with measure $d^4u/(2\pi)^4$ up to $O(1)$. Indeed the gradient is $O(r^{-5})$, giving $O((Lq)^{-1})$ from cell oscillations and the same order or smaller from cells meeting the boundary. Corner neighborhoods are taken on the momentum torus. This establishes a fixed hypercubic quadratic tensor times $\log(1/q)$ with remainder $O_M(q^2)$ in $K_m(k)$, including $K_m(0)$. Gauge invariance forces that tensor to be a multiple of $q^2 I-kk^t$. Explicitly reflections and permutations permit $a q^2 I+b kk^t+c\,\operatorname{diag}(k_i^2)$. Applying the Ward identity on sequences along an axis and a two-axis diagonal, using $\widehat k=k+O(q^3)$, forces $c=0$, $b=-a$.

For $k$ along axis 1, component 22, the continuum summand including the trace factor is
$$
 -\frac{|u|^2+u_1 k_1-2u_2^2}{|u|^2 |u+k|^2}.
$$
Its quadratic coefficient is $r^{-4}(1-2n_2^2-2n_1^2+8n_1^2 n_2^2)$, $n=u/r$. The spherical averages are $1/4$ for a square and $1/24$ for a mixed pair of squares, so the angular factor is $1/3$. With 16 corners and $|S^3|=2\pi^2$ this gives
$$
 a=\frac{16}{8\pi^2}\frac13=\frac{2}{3\pi^2}.
 \tag{20}
$$
On the transverse link subspace $d$ multiplies norms by $|\widehat k|$. As $|\widehat k|^2=q^2+O(q^4)$, the block of $H_0''$ on the exact two-form modes at $\pm k$ is therefore
$$
 \lambda_k I+O_M(N),\qquad \lambda_k=\beta+Na\log(1/q).
 \tag{21}
$$
There are no other coupled blocks by translation invariance. The uniform statement concerns small nonzero $q$ only.

## 9. From curvature of the density to the observable

Let $v$ be as in (2), extended by zero in the constant coordinates. On $\mathcal B$ write $X=v\cdot z$ and $\partial_v H=\lambda_k X+R_v$. By (18) and (21), $\|\nabla R_v\|\le C N$ in the full chart. Also $R_v$ is odd. The variance bound of Section 7 gives $\mathbb E_b R_v^2\le CN$.

For an upper bound use the constant Hessian lower bound $B=H_0''-C'N\epsilon_0^2 I$ in (18), positive by choice of $\epsilon_0$. Then $\mathbb E_b X^2\le v^t B^{-1} v\le(\lambda_k-CN)^{-1}$ for small enough $q$. For a matching lower bound, integrating $\partial_v(\chi X e^{-H})$ and $\partial_v(\chi \partial_v H\,e^{-H})$ gives
$$
 \mathbb E_b[X\partial_v H]=1+\text{negligible},\qquad
 \mathbb E_b[(\partial_v H)^2]=\mathbb E_b[\partial_v^2 H]+\text{negligible}\le\lambda_k+CN .
$$
Cauchy–Schwarz proves the other side to bounded additive error in inverse variance divided by $N$. Discarding conditioning as in Section 7 proves (6).

For finitely many orthonormal modes write $Y_i=\sqrt{\lambda_{k_i}}X_i$. Their fixed moments are bounded by the tilted variance bound with the same $B$. For every fixed polynomial $f$, integrate $\partial_{v_i}(\chi f(Y)e^{-H})$ and divide by $\sqrt{\lambda_{k_i}}$. Orthogonality gives
$$
 \mathbb E_b Y_i f(Y)=\mathbb E_b\,\partial_i f(Y)
        +O_f(\sqrt{N/\lambda_{k_i}})+\text{negligible}.
$$
The error tends to zero by the score remainder estimate. Recursing on degree gives exactly the standard Gaussian limiting moments.

Finally, $D_v=\langle v,\sin F-F\rangle$ on $\mathcal B$ is odd and its squared gradient is at most $C\sum_p v_p^2 F_p^4$ by orthogonal projection onto the curl subspace. Linear marginal bounds give $\mathbb E_b F_p^4\le C/N^2$ and therefore $\mathbb E_b D_v^2\le C/N^3$. This preserves (6) because $\lambda_k\le C N\ell$. To pass higher moments, the variance inequality applied to $D_v^j$ gives
$$
 \mathbb E_b |D_v|^{2j}
 \le (\mathbb E_b D_v^j)^2
   +Cj^2 N^{-1}(\mathbb E_b |D_v|^{2j})^{1-1/j}
                     (\mathbb E_b\|\nabla D_v\|^{2j})^{1/j}.
$$
Jensen with weights $v_p^2$ bounds the last factor by $C_j/N^2$, and induction using the lower moments gives $\|D_v\|_{2j}\le C_j N^{-3/2}$. This and the negligible exceptional probability prove the claimed sine result.

## 10. The continuum fields in this joint limit

### Maxwell curvature

Set $b_L=\sqrt{\beta+Na\ell}$ with $a=2/(3\pi^2)$ as in (20). On the unit torus interpolate by the trigonometric polynomial with coefficients
$$
 \mathcal F_{ij,L}(n)=\frac{b_L}{L^2}
 \sum_x \exp[-2\pi i n\cdot(x+(e_i+e_j)/2)/L] F_{ij}(x)
 \qquad (|n|_\infty<L/2)
$$
and zero coefficients outside. Dropping Nyquist faces keeps the fields real. This is the unit-spacing plaquette flux divided by the physical area $L^{-2}$, then multiplied by $b_L$ and Fourier transformed with cell volume $L^{-4}$. One may again use $\sin F$.

The limit has zero constant coefficient. At each pair $\pm n\ne0$ it is centered real Gaussian white noise on two-forms projected onto
$\{n\wedge u:u\in\mathbb C^4\}$, independently for distinct pairs with the conjugacy condition. In real orthonormal sine and cosine coordinates the covariance is the orthogonal projector. This is Maxwell curvature with quadratic action $\|\mathcal F\|_2^2/2$ on exact forms, in the sense of finite Fourier marginals. Indeed on $\mathcal B$ the lattice curvature is exact, with projectors obtained by replacing $n$ by $\widehat k$ for $k=2\pi n/L$. They converge for each fixed $n\ne0$. Choose orthonormal frames converging to the continuum frames by projection and orthonormalization. Section 9 gives convergence in moments since $b_L^2/\lambda_k\to1$. The sine error bound there applies to **any** real unit test, so also to the complementary components and the zero mode. Outside $\mathcal B$ all fixed moments cost negligible error.

For any fixed $p\ge2$, each coefficient has $L^p$ norm bounded by $C_p$ when $|n|\le\sqrt L$, and by $C_p\sqrt\ell$ everywhere. For the first bound use the tilted inequality with $B$ from Section 9 and (21), since $\log(1/|k|)\ge\ell/2-O(1)$ at nonzero modes in that range. For the second use $B\ge c N I$. These estimates include the sine errors. By the triangle inequality in $L^{p/2}$ the squared $L^p$ norm of the $H^{-s}$ tail above frequency $J$ is bounded, for $L$ large, by
$$
 C_{p,s}\left(\sum_{|n|>J}(1+|n|^2)^{-s}+\ell L^{2-s}\right).
$$
The same summability holds for the limit. Finite projection followed by $L\to\infty$ and $J\to\infty$ proves convergence in law, for instance against bounded Lipschitz functions, and convergence of smeared moments. The normalization $b_L$ is essential. With the original unit-charge normalization the curvature vanishes in this topology.

### Inverses at and near zero mass

Here we need to integrate unbounded observables. Let $Z^{\rm raw}_m$ be the partition function **without** dividing by $D_m(1)^N$. In the original staggered matrix write $G_m^{\rm st}$ for the inverse. The naive inverse has the same operator norm by spin diagonalization. The zero determinant locus has Haar measure zero since the determinant is a nonzero trigonometric polynomial. With
$$
 d_L=(NVL)^{-1},\qquad m'=(m^2+d_L^2)^{1/2}
$$
we have, for almost every configuration,
$$
 \frac{D_{m'}(U)}{D_m(U)}
 =\prod_j\left(1+\frac{d_L^2}{m^2+\omega_j^2}\right)^{1/2}
 \ge (1+d_L^2\|G_m^{\rm st}\|_{\rm op}^2)^{1/2},
$$
where the hopping eigenvalues are $i\omega_j$. Use the preceding concentration arguments with upper mass parameter $M+1$ for **both** masses, choosing the theorem threshold accordingly. On the same inner chart $\|G_m^{\rm st}\|_{\rm op}\le CL$ by Section 6. The $N$th power of the ratio there is at most $\exp(CNVL^2d_L^2)\le C$. The inner chart carries at least half the probability at $m'$ for large $L$. Integrating on that chart first gives
$$
 \mathbb E_m(1+d_L^2\|G_m^{\rm st}\|_{\rm op}^2)^{N/2}
 \le Z^{\rm raw}_{m'}/Z^{\rm raw}_m\le C .
 \tag{22}
$$
In particular every fixed moment of the inverse norm has at most polynomial growth once $N$ exceeds the moment order. Hölder therefore makes the contribution from the exceptional set negligible even for products of any fixed number of propagators. This use of a tiny mass increment does not discard the zero-mass theory.

### Dirac tests and products

Group any fixed number of disjoint **quartets** of the $N$ staggered fields. Each quartet is exactly one naive spinor by the local unitary in Section 6. Unused fields remain in the determinant weight. The 16 corners of one naive spinor give 16 Dirac species per quartet. Choose the representative $U=\exp i(A+h/L)$ of Section 5 whenever its small-flux chart applies, with principal $h$. Elsewhere choose a spanning-tree gauge. The prescription is for gauge-fixed fermion correlators. The residual constant phase cancels in the contractions.

For a smooth antiperiodic spinor test $f$ on the unit torus and $\xi\in\{0,1\}^4$, use lattice vector
$f_{\xi,L}(x)=L^{-2}(-1)^{\xi\cdot x} f(x/L)$. Define smeared fermion and conjugate insertions with another factor $L^{-1/2}$ each, so the conditional contraction is
$$
 L^{-1}\langle f_{\xi,L},B(U)^{-1} g_{\zeta,L}\rangle .
 \tag{23}
$$
This is the physical spinor scaling $L^{3/2}$ against cell volume $L^{-4}$. Conditional means here are Grassmann contractions at fixed gauge field, defined by the finite-dimensional determinant rule for pairings. On $\mathcal B$ the inverse perturbation bound of Section 6 gives
$$
 L^{-1}\|B(U)^{-1}-B(1)^{-1}\|_{\rm op}
 \le C(\|A\|_4+|h|)=O(\rho).
$$
Indeed apply the resolvent identity with the link perturbation times the free inverse on the right. The test norms are bounded. By (22) the replacement by the free contraction holds in every fixed $L^p$ of the gauge measure.

For finite Fourier tests, different corners have disjoint supports for large $L$. At a common corner and physical antiperiodic momentum $p\in 2\pi(\mathbb Z+1/2)^4$, the scaled inverse symbol converges to
$$
 \left(m_*+i\sum_j(-1)^{\xi_j}\gamma_j p_j\right)^{-1}.
$$
The limiting Dirac matrix is invertible at every such $p$, including when $m_*=0$. Uniform approximation of smooth tests by Fourier polynomials extends the conclusion by the uniform scaled free inverse bound. The signed gamma matrices are equivalent Dirac representations. For several insertions the conditional Grassmann expectation is zero for unequal numbers of spinor and conjugate insertions in any quartet and otherwise a signed product of determinants of contractions, with the usual ordering signs. These finite polynomials converge in every fixed $L^p$ to the free ones. Hölder and the Maxwell moment bounds give joint factorization, proving part 4. No assertion is made for observables summing over a growing number of labels, or for a gauge-invariant asymptotic charged state.

## 11. Scope and comparisons

The uniform small-mass estimate (3), its fixed-flavor application (4), and the joint-limit theorem (5)–(6) with its field limits are the proposed contributions. Here are points of comparison, with sources identified by title or identifier.

* [Flux rigidity and finite-size ground states of square-lattice fermions, Theorem 9](https://hexagonmath.org/pdf/2612.00394v1#page=9) gives determinant reflection and a quantitative high-frequency comparison on tori. Sections 2–3 use that strategy and give the needed calculation. In its displayed bound the positive part vanishes for $t^2\le5\Omega^2$. With four hoppings $1/2$, $\Omega=3/2$. The additional maximization in the two spectator directions, retaining the target plaquettes, is essential here. The resulting coefficient stays positive at $m=0$. The independent argument for line holonomies also controls the constant modes.
* [Stability of the π-flux phase for a discrete gauge theory](https://arxiv.org/abs/2501.10065) gives a related use of reflection and chessboard estimates in a different gauge group and Hamiltonian setting. [On the triviality of QED with a large number of flavors](https://doi.org/10.1016/0370-2693(89)91693-6) studies many-flavor lattice behavior. [Is there a Landau pole problem in QED?](https://arxiv.org/abs/hep-th/9712244) reports noncompact simulations. Here no numerical extrapolation or supposition about the dominant saddle is needed.
* [Renormalization flow of QED](https://arxiv.org/abs/hep-ph/0405183) and [Asymptotically safe QED](https://arxiv.org/abs/2005.07586) motivate quite different scenarios in truncated flows. The present calculation retains the entire finite lattice determinant and integrates all compact link configurations. It introduces no separate Pauli coupling.
* A [public QF3 literature review, section on charge screening](https://github.com/jpbruneton/open_quantum_problems/blob/main/docs/reviews/2026-12-14-literature-update.md) describes a recent claim for a weak fixed bare charge, a twisted noncompact photon and a Wilson electron. Its correctness is not assumed. Our charge theorem allows the strongly coupled compact endpoint but requires a diverging number of staggered fields.

The analytic tools used here include finite-dimensional spectral and Schatten inequalities, discrete Hölder and Fourier estimates, and the convex-domain variance bound in Section 7. No external QED construction or claimed triviality theorem is an input. The accompanying exact checks cover specific identities and finite tests. The analytic proof requires expert review.

**Open boundary.** At fixed finite flavor count (4) controls local defects, even in large boxes. It does not give the required small norm of the transverse potential or the conditional twist control as $L\to\infty$. In particular (5) cannot be continued to fixed $N$ by the argument given here. The result neither tunes a physical electron mass through an interacting construction nor yields a relativistic continuum theory at nonzero charge. It does not settle Simon's conjecture.
