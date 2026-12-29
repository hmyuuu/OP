# Additivity for optimized Furry molecules by a comparison of screened fields

**PC-12919 (PC-012919) · Proposed Full Solution**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and argument

Fix $K\ge2$, take positive integer charges at pairwise distinct points in $\mathbb R^3$, and write $Z=\sum_{j=1}^K Z_j$, $Z_j/Z\to z_j>0$, $Z/c=\kappa\in(0,1)$ fixed. All energies use the same $c$ at each $Z$. Let
$$
 D_0=c\boldsymbol\alpha\cdot p+c^2\beta,\qquad p=-i\nabla,\qquad
 V_n=\sum_j Z_j/|x-R_j|,\quad D_R=D_0-V_n,\quad
 P_R={\bf1}_{(0,\infty)}(D_R).
$$
Use the distinguished extensions. Denote by $E_R$ the infimum on normalized elements of $\bigwedge^Z\operatorname{Ran}P_R$ of the sum of $D_R-c^2$, the electron pair repulsions and
$U=\sum_{j<k}Z_jZ_k/|R_j-R_k|$. Write $E_j$ for the corresponding one-centre neutral energy, with its own one-centre projection $P_j$.

**Theorem.** As $Z\to\infty$,
$$
 \inf_R E_R=\sum_j E_j+o(Z^{5/3}).
$$
In fact for any sequence with $E_R\le\inf_{R'} E_{R'}+o(Z^{5/3})$, the minimum distance $d$ satisfies $d Z^{5/21}\to\infty$.

We compare both sides with the *same* quantum atomic variational quantities. Write
$$
 D(\rho)=\tfrac12\iint\frac{\rho(x)\rho(y)}{|x-y|}\,dx\,dy,\qquad
 X(g)=\tfrac12\iint\frac{|g(x,y)|_{\rm HS}^2}{|x-y|}\,dx\,dy .
$$
For $0\le g\le P_R$, let $\rho_g=\operatorname{tr}_{\mathbb C^4}g(x,x)$, and put
$$
 H_R(g)=\operatorname{Tr}[(D_R-c^2)g]+D(\rho_g)+U.
$$
Use finite kinetic form trace throughout. We interpret $\operatorname{Tr}Ag$ for an unbounded form by summing expectations on the columns of $\sqrt g$, whenever the absolute form has finite trace. A one-body matrix of a normalized antisymmetric state is normalized here to have trace the particle number, so it is a positive contraction. Denote by $g_j$ a rotation-invariant minimizer of $H_j$ with $\operatorname{Tr}g_j\le Z_j$ and by $H_j^*$ its value. We will show that both energies in the theorem equal
$\sum_j (H_j^*-X(g_j))+o(Z^{5/3})$.

The proof has three main steps.

1. Leading-order saturation fixes the occupied phase space to within $o(Z)$ in trace norm. This suffices for cancellation of exchange and for the correlation bound.
2. On scales $Z^{-1/3}\ll s\lesssim Z^{-5/21}$ the atomic **quantum** reduced Hartree–Fock fields have the Sommerfeld profile. We prove this by localized variations and a first-exit argument.
3. Use the maximum of the shifted atomic fields as a molecular Coulomb dual test. Near each nucleus retain the exact atomic variational problem. Only in the exterior do we use a phase-space estimate, with error $o(s^{-7})$. The strict gain where atomic tails overlap absorbs the cutoff cost.

Thus no individual expansion of a spectral sum to third order is required. In estimates $C$ may change from line to line. Constants can depend on the limiting data. Set
$$
 b=Z^{-1/3},\qquad t=Z^{-5/21},\qquad
 T=T_c(p)=\sqrt{c^4+c^2p^2}-c^2,\qquad P_0={\bf1}_{(0,\infty)}(D_0).
$$

## 2. Forms and two projection estimates

We give the analytic details since negative spectral leakage, if estimated just to Scott accuracy, would spoil this comparison.

### 2.1 Domains

In units of length $1/c$ and energy $c^2$, write $A=D_R/c^2$ after dilation. When $cd\ge a>0$, uniformly,
$$
 (1+A^2)^{1/2}\asymp (1+p^2)^{1/2}                         \tag{1}
$$
as quadratic forms in these units. Here and below the separation condition is vacuous for one centre. We use the distinguished extension with operator domain in $H^{1/2}$ [1, Theorem 1], and the single-centre bound $|A_j|\ge C_\kappa(1+p^2)^{1/2}$ [2, Corollary 1.2], uniform for couplings in $[0,\kappa]$. In particular the negative spectrum of each $A_j$ is bounded away from zero in absolute value.

Here are details of localization for (1). An $H^{1/2}$ vector with distributional image under the Dirac expression in $L^2$ belongs to the operator domain, by testing against the distinguished domain and using self-adjointness. The integration by parts used here extends by $H^{1/2}$ continuity of the pairing by Kato's inequality $1/|x|\le(\pi/2)|p|$. Use smooth cutoffs near individual centres of radii less than $a/3$, and an exterior cutoff, forming a quadratic partition of unity. Multiplication maps the graph domain into the corresponding atomic or free graph domain with bounded norm, by the product rule and boundedness of the other potentials there. Interpolation with $L^2$ at exponent $1/2$ and the single-centre bound give the lower inequality in (1), by recombination. For the reverse, on the operator domain pair $Au$ with $\operatorname{sgn}(A)u$. The pairing is bounded by $C\|u\|_{H^{1/2}}\|(1+A^2)^{1/4}u\|_2$ by the inequality just proved. Add the $L^2$ term and divide. Smooth compactly supported functions are in the operator domain and dense in $H^{1/2}$, giving the asserted equivalence. For each fixed distinct configuration the same reasoning applies with its own constants. In particular first-order localization
$\sum_l\chi_l(D_R-c^2)\chi_l=D_R-c^2$ for $\sum_l\chi_l^2=1$ holds as a form identity for real smooth partitions with bounded derivatives.

### 2.2 Transfer to a different projection

Use physical units. Let $D$ be the source Dirac operator, $P$ its positive projection, and $B$ a target with projection $P_B$, $Q_B=1-P_B$, satisfying $B|_{\operatorname{Ran}Q_B}\le-\delta_0 c^2$ for some fixed $\delta_0>0$. This holds for the free and atomic targets, and will be checked separately for the dissociation trial in §3.1. Let $\chi$ be a real cutoff of modulus at most one with
$F=B\chi-\chi D$ bounded. We use it only when the singularities cancel or are cut away, so the graph mapping follows as above. Then
$$
 Q_B\chi P=-\int_0^\infty e^{uB}Q_B F P e^{-uD}\,du .        \tag{2}
$$
Indeed differentiate $e^{uB}Q_B\chi P e^{-uD}$ between domain vectors. The target negative gap alone gives exponential decay. With $\|F\|\le Cc/s$, (2) implies
$$
 \|Q_B\chi P\|\le C/(cs),\qquad
 \|(|B|+c^2)^{1/2}Q_B\chi P\|\le C/s .
$$
For the latter, the left semigroup with the weight is bounded by $C(c+u^{-1/2})e^{-\delta c^2u}$. Thus for $0\le g\le P,\ \operatorname{Tr}g\le Z$, replacing $\chi g\chi$ by $P_B\chi g\chi P_B$ in the trace against $B-c^2+W$, $W$ bounded real, costs at most
$$
 C Z\big(s^{-2}+\|W\|_\infty/(cs)\big).                    \tag{3}
$$
The unperturbed part is block diagonal and the trace-norm change is at most $2\sqrt{\operatorname{Tr}g}\|Q_B\chi\sqrt g\|_{\rm HS}$. For $b\le s\le C_0t$ and $\|W\|_\infty=O(Z^{4/3})$, (3) is $o(s^{-7})$, since $Zs^5+Z^{4/3}s^6=o(1)$.

### 2.3 Uniform kinetic bound including short distances

We prove for $cd\ge a$ and $0\le g\le P_R,\ \operatorname{Tr}g\le Z$ that
$$
 \operatorname{Tr}(D_R-c^2)g
 \ \ge\ \delta_1\operatorname{Tr}Tg-C Z^{7/3}.              \tag{4}
$$
For sequences with nonpositive one-body energy we will also need
$$
 \int V_n\rho_g\le CZ^{7/3},\qquad
 \lim_{\epsilon\downarrow0}\limsup_{Z\to\infty}Z^{-7/3}
 \int_{\min_j |x-R_j|<\epsilon b}V_n\rho_l=0.              \tag{5}
$$
Here $l$ is the low-band compression defined below. We use $\int\rho_f^{1+q/3}\le C\operatorname{Tr}|p|^q f$ for positive contractions and $q=1,2$. For instance, at each $x$ the square root of the density from frequencies $|p|>k$ is at least $(\sqrt{\rho_f(x)}-C k^{3/2})_+$, by the triangle inequality on the columns of $\sqrt f$ and the low-frequency projector diagonal. Integration against $qk^{q-1}dk$ proves the claim.

Split $g$ by compression into $l$ on $0<D_R\le2c^2$ and $h$ above. Their one-body energies add, $g\le2(l+h)$, and (1) bounds $\operatorname{Tr}(T+c^2)h$ by $C\operatorname{Tr}(D_R-c^2)h$.

Work temporarily in the units of (1). Let $M$ be the supremum of the mass on any unit ball of **any** positive contraction $f$ of trace at most $Z$ in the low band $0<A\le2$. It is finite since $M\le Z$. For a smooth cutoff $m$ equal to one on the ball and supported on the doubled ball, $0\le m\le1$, we have
$$
 \|m\sqrt f\|_{\rm HS}^2+\|A m\sqrt f\|_{\rm HS}^2\le CM.
$$
Indeed $AfA/4$ is also allowed, and the larger ball is covered by a bounded number of unit balls. Use the product rule. Thus (1) and the $q=1$ density inequality give $\int\rho_{m f m}^{4/3}\le CM$. Hölder on the unit ball gives $M\le C M^{3/4}$, hence $M=O(1)$.

Take the partition of 2.1 with inner cutoffs $\chi_j$ and exterior $\chi$ vanishing on smaller fixed balls. The preceding graph bound also applies with a fixed constant to $\chi_j$ and $1-\chi$. Thus all inner localized absolute form traces on $l$ are $O(1)$. In (2) with exterior $\chi$ and free target,
$$
 |F|^2\le C\sum_j(1+|x-cR_j|)^{-2}.
$$
The density of $f_u=e^{-uA}l e^{-uA}$ has mass $O(1)$ per unit ball. Summing shells out to radius $Z^{1/3}$ and using the total trace outside gives $\|F e^{-uA}\sqrt l\|_{\rm HS}^2\le C Z^{1/3}$. Integrate the weighted semigroup estimate to obtain
$$
 \|(|A_0|+1)^{1/2}(1-P_0)\chi\sqrt l\|_{\rm HS}^2
 \le C Z^{1/3}.                                             \tag{6}
$$
Consequently in physical units, by first-order localization,
$$
 \operatorname{Tr}(D_R-c^2)l\ge
 \operatorname{Tr}T\chi l\chi-\int V_n\chi^2\rho_l-C Z^{7/3}.
$$
For clarity, the negative free block subtracts twice its absolute free energy when replacing $D_0-c^2$ by $T$.

For any positive contraction $k$ of trace at most $Z$ write $k_<,k_>$ for its compressions to $|p|\le c$ and its complement. Then
$$
 \rho_k\le 2(\rho_{k_<}+\rho_{k_>}),\qquad
 \int(\rho_{k_<}^{5/3}+c\rho_{k_>}^{4/3})\le C\operatorname{Tr}Tk .   \tag{7}
$$
Apply Young's inequality to $k=\chi l\chi$. On the support of $\chi$ and within $b$ of a nucleus the integral of $V_n^{5/2}+c^{-3}V_n^4$ is $O(Z^{7/3}+Z^2)$ by radial integration using the nearest centre, with lower cutoff $\mathrm{const}/c$. Outside these balls $V_n\le Z/b$. Thus the potential term is bounded by $\tfrac12\operatorname{Tr}Tk+CZ^{7/3}$. Since
$\operatorname{Tr}Tl\le 2\operatorname{Tr}Tk+O(c^2)$ by the bound for $1-\chi$, (4) follows including the high compression.

Suppose now $\operatorname{Tr}(D_R-c^2)g\le0$. By (4) on $l$, its negative energy in magnitude and the high energy are $O(Z^{7/3})$. In particular $\operatorname{Tr}h=O(Z^{1/3})$, and $\int V_n\rho_h\le CZ^{7/3}$ by Kato and (1). The inner cutoffs on $l$ cost $O(c^2)$ in potential by the same Kato bound. On the exterior cutoff repeat (7) within $\epsilon b$, using Hölder. The two terms are bounded by
$$
 C(Z^{7/3})^{3/5}(\epsilon^{1/2} Z^{7/3})^{2/5}
 +C(Z^{7/3})^{3/4}(Z^2)^{1/4}.
$$
Here $\operatorname{Tr}T\chi l\chi=O(Z^{7/3})$ by the estimate with half the kinetic term absorbed above. This proves (5). Also (6) improves to $o(Z^{1/3})$. Indeed $f_u$ still has nonpositive one-body energy, since
$(\lambda-1)e^{-2u\lambda}\le e^{-2u}(\lambda-1)$ on the low band. So $\operatorname{Tr}[(|A_0|-1)f_u]\le C Z^{1/3}$ by (4) in dilated units, where $A_0$ is the free operator in those units. Using (7) in these units and the uniform $L^{5/2}$ and $L^4$ norms of $|F|^2$ gives a bound $C(Z^{1/5}+Z^{1/4})$ for the squared source norm in (6).

It follows that $k_0=P_0\chi l\chi P_0$ satisfies
$$
 \|k_0-g\|_1=o(Z),\qquad
 \operatorname{Tr}(D_R-c^2)g
 \ge\operatorname{Tr}T k_0-\int V_n\rho_l-o(Z^{7/3}).         \tag{8}
$$
Here $\|\cdot\|_1$ is trace norm. The first claim follows by Hilbert–Schmidt Cauchy–Schwarz from the discarded masses $O(Z^{1/3})$, $O(1)$ and (6). The second drops the high positive energy.

## 3. Variational tools

### 3.1 Atomic upper bounds and the trace constraint

For an atom suppress the index, writing $m=Z_j,\ P=P_j,\ D_a=D_0-m/r$. A reduced Hartree–Fock minimizer at trace at most $m$ exists. Here are details for fixed parameters. A minimizing sequence has bounded trace of $1+|D_a|$ on the positive space. Extract a weak-* limit of $(1+|D_a|)^{1/2}g(1+|D_a|)^{1/2}$ in trace class, and undo the weights. This preserves the operator constraints and the trace cap. Localized densities converge against compactly supported continuous functions by (1) and local Rellich compactness. The positive Coulomb integral is lower semicontinuous by truncating its kernel on compact sets. The negative part of $D_a-c^2$ on $P$ is compact by the essential spectrum [1], so the one-body term is lower semicontinuous as well. Rotation averaging preserves the projection and lowers or preserves the convex energy. Write $g_a$ for a rotation-invariant minimizer. Its potential $W=\rho_{g_a}*|x|^{-1}$ is radial, bounded by $W(0)\le CZ^{4/3}$ by Newton's theorem and (5), since the minimum is at most zero. It is continuous including at zero by the radial formula and finiteness there.

First variation along line segments and the trace multiplier give a number $\mu\ge0$ such that
$$
 \mu(m-\operatorname{Tr}g_a)=0,\quad
 g_a\ \text{minimizes}\quad
 \operatorname{Tr}L f,\qquad L=D_a-c^2+W+\mu,\quad 0\le f\le P,        \tag{9}
$$
among finite form-trace competitors without a number constraint. Indeed minimize the linearized functional without $\mu$ at trace at most $n$. Its value is finite, convex and nonincreasing for $n>0$, so take a supporting slope $-\mu$ at $m$. If the cap is slack one can take zero. Testing (9) against zero and using (4) gives $\mu\le CZ^{4/3}$. Define
$$
 Q(r)=m-\int_{|x|\le r}\rho_{g_a},\quad
 v(r)=m/r-W(r)=\int_r^\infty Q(u)u^{-2}\,du,\quad u_a=v-\mu .           \tag{10}
$$
In particular $0\le v(r)\le Q(r)/r$, and $Q$ is nonnegative and nonincreasing.

We record the upper bounds
$$
 E_j\le H_j^*-X(g_j),\qquad \inf_R E_R\le \sum_j[H_j^*-X(g_j)].        \tag{11}
$$
For details, truncate to finitely many natural orbitals. This converges in one-body energy and direct and exchange energy by finite form trace, Kato's inequality and monotone convergence of the direct terms. In a finite basis adjoin dummy orbitals with zero energies and interactions and fill fractionally to the integer $m$. At fixed sum of any two fractional occupations the determinant energy polynomial (direct minus exchange included) is concave, since the mixed coefficient is the nonnegative two-orbital antisymmetrized repulsion. Moving to an endpoint repeatedly gives an integral choice with no increase. Dummies can be realized in the limit at infinity.

For precision about changing projections, keep the charges and $c$ fixed. Cut each chosen positive orbital off smoothly on a ball of radius $L$, with derivative $O(1/L)$, and separate centres by at least $10L$. Project the translated cutoff vectors by $P_R$. The discarded parts tend to zero in $H^{1/2}$ by (2) with source atomic and target molecular, as justified next. In physical units the molecule has $\|D_R f\|\ge \delta c^2\|f\|$ for large $L$. Indeed use a quadratic partition into balls of radius $3L$ and the exterior of balls of radius $2L$. Compare locally with atomic and free operators up to bounded $O(Z/L)$ potentials and use
$\sum\|D_R\chi_i f\|^2=\|D_R f\|^2+c^2\sum\||\nabla\chi_i|f\|^2$.
Hence the target gap required for (2) holds, $F=O((c+Z)/L)$, and (1) is uniform. For dummies take disjoint normalized upper-component smooth packets of width $L$ at distance at least $10L$ from centres and each other. Their $D_R-c^2$ residual tends to zero, so their discarded components likewise tend to zero in form norm. The same construction works for one atom. The finite Gram matrix tends to identity, so orthonormalizing changes the vectors by $o(1)$ in $H^{1/2}$. All forms involved are continuous on such bounded finite lists by Kato, also for pair Coulomb by applying it in one variable with the other fixed. Before projection the cross interactions vanish in the limit by separation, and packet self energies tend to zero by scaling. This proves (11).

### 3.2 Electrostatic duality with point charges

For a test field $V=V_n-B$, take $B$ bounded continuous, in the homogeneous Dirichlet space $\dot H^1$ with representative in $L^6$. Denote
$$
 b_j(V)=\lim_{x\to R_j}(V(x)-Z_j/|x-R_j|),\qquad
 \mathcal F(V)=\lim_{\eta\downarrow0}
 \left(\frac1{8\pi}\int_{\min |x-R_j|>\eta}|\nabla V|^2
       -\sum_j\frac{Z_j^2}{2\eta}\right).
$$
For the fields below, expansion gives
$$
 \mathcal F(V)=U-\sum_j Z_j B(R_j)+(8\pi)^{-1}\|\nabla B\|_2^2 .
$$
Indeed the cross integrals with a pole reduce to spherical averages at its cutoff by integration by parts, with no term at infinity by decay for these fields. Deleting balls at other poles in a pole–$B$ integral has vanishing cost by Cauchy–Schwarz. Consequently
$$
 \begin{aligned}
 H_R(g)&\ge \operatorname{Tr}(D_0-c^2-V)g+\mathcal C(V),\\
 \mathcal C(V)&=U-(8\pi)^{-1}\|\nabla B\|_2^2
 =\sum_j Z_j b_j(V)-\mathcal F(V).
 \end{aligned}\tag{12}
$$
This is completion of the Coulomb square for $\rho_g$. For a single atom $\mathcal C(v)=-D(\rho_{g_a})$, and (9) implies
$$
 H_a^*=\operatorname{Tr}L g_a-\mu m+\mathcal C(v).           \tag{13}
$$
The regular parts in (12) will supply precisely the term $-\mu m$.

## 4. Phase space at two kinds of scales

We give the estimates used both for leading order and for the exterior comparison. Set
$$
 n(w)=2\int_{|q|^2/2<w}\frac{dq}{(2\pi)^3}
       =a_0 w_+^{3/2},\quad a_0=\frac{2^{3/2}}{3\pi^2},\qquad
 J(w)=2\int(w-|q|^2/2)_+\frac{dq}{(2\pi)^3}=\tfrac25 a_0 w_+^{5/2}.
$$
Let $b\le s\le C_0 t$. A scaled potential $w(x)=s^{-4}w_s(x/s)$ in this section has uniformly bounded, equicontinuous profiles supported in a bounded number of balls of fixed radii with possibly moving centres. Let $|\theta|\le1$ be smooth with derivative $O(1/s)$. In particular no compact support is required of $\theta$ in the lower estimate.

### 4.1 Lower estimate

If $0\le k\le P_0\theta^2 P_0$, $\operatorname{Tr}k\le Z$, then
$$
 \operatorname{Tr}(T-w)k\ge-\int\theta^2 J(w)-o(s^{-7}).               \tag{14}
$$
Take a real normalized smooth window of compact support in the unit ball, dilate to width $\ell=\lambda s$ with $\lambda>0$ small and fixed, translate to $y$, and modulate by $e^{ip\cdot x}$, calling the result $G_{y,p}$. These packets with the four basis spinors resolve the identity in $dy\,dp/(2\pi)^3$. Write $f_k(y,p)$ for the sum of their four expectations of $k$. Then
$$
 f_k\le 2,\qquad f_k\le 2\theta(y)^2+O(\lambda+1/(c\ell)).
$$
For the first use the rank-two multiplier $P_0(p)$ in Fourier space. For the second replace $P_0 G_{y,p}e_i$ by $G_{y,p}P_0(p)e_i$ with norm error $O(1/(c\ell))$ by the multiplier derivative, then average $\theta^2$. Integrating $T_c(p)f_k$ gives the kinetic trace with absolute error $C Z/\ell^2$, by evenness of the window's Fourier density and the Hessian bound $\|\nabla^2T_c\|\le1$.

For the potential use $w^\ell(y)=\sup_{|x-y|\le\ell} w(x)$ in the packet integral. After averaging this majorizes $w(x)$, including for signed potentials. In scaled variables this changes the profile by at most its uniform modulus of continuity at $\lambda$ on slightly enlarged supports. Thus, writing $d\nu=dy\,dp/(2\pi)^3$,
$$
 \operatorname{Tr}(T-w)k\ge
 -\int (w^\ell-T_c)_+ f_k\,d\nu-C Z/\ell^2 .
$$
Using the second occupation bound proves (14) upon first passing to the limit at fixed $\lambda$, then sending it to zero. Indeed $Zs^7/\ell^2=o(1)$, and $s^4 T_c(q/s^2)\to |q|^2/2$ uniformly on bounded sets, with the contributing $q$'s uniformly bounded since $cs^2\to\infty$. The phase volume scales as $s^{-3}$. When $\theta=1$, the first occupation bound permits retaining the additional nonnegative term $\int(w^\ell-T_c)_+(2-f_k)\,d\nu$ on the right of (14). The same conclusion holds if $\lambda\to0$ with $Z$ and $Zs^7/\ell^2\to0$.

### 4.2 Trial insertions in one atom

Suppose $\theta$ is supported in a fixed scaled annulus $0<r_1\le |x|/s\le r_2<\infty$ about the atom and has a fixed smooth profile. If $u_a$ of (10) has bounded equicontinuous scaled profiles there, one can insert $0\le f\le P\theta^2P$ such that
$$
 \operatorname{Tr}L f\le -\int\theta^2 J(u_a)+o(s^{-7}).                \tag{15}
$$
Use a smooth quadratic partition on the support of $\theta$ into cells of fixed small scaled diameter, and let $m_i$ be its factors times $\theta$, so $\sum m_i^2=\theta^2$. Before projection take the sum of $m_i$ times free positive Fermi projectors times $m_i$, with momenta $|p|^2/2\le (u_a(x_i))_+$ for points of the cells. It is bounded by $\theta^2$ and has trace $O(s^{-3})$. In each cell integrate the two plane spinors $m_i e^{ip\cdot x}e_+(p)$, where $e_+(p)$ ranges over an orthonormal basis of $\operatorname{Ran}P_0(p)$, in $dp/(2\pi)^3$. Their expectation of $D_0-c^2-u_a$ before projection is $\int m_i^2(T_c(p)-u_a)$, by the first-order product rule.

For each such vector $\psi$,
$$
 \|(D_a-c^2-T_c(p))\psi\|_2
 \le c\|\nabla m_i\|_2+C(Z/s)\|m_i\|_2 .
$$
By the spectral theorem the squared norm of its discarded part weighted by $(|D_a|+c^2)^{1/2}$ is bounded by $c^{-2}$ times the squared residual. Integrating, the total weighted square is $O(s^{-5})$, with constants allowed to depend on the fixed partition. The trace-norm change is $O(s^{-3}/(cs))$. In $L$ the additional bounded term $W+\mu=O(Z^{4/3})$ thus costs $o(s^{-7})$ by the scale estimates after (3), since $s^{-3}\le Z$. Refine the partition after taking the limit, using continuity and the kinetic limit in 4.1. This gives (15) by a diagonal choice. The same proof allows extra smooth cutoffs multiplying $\theta$ and any prescribed bounded nonnegative scaled Fermi levels in place of $s^4(u_a(x_i))_+$.

## 5. Leading saturation and many-body errors

### 5.1 Atomic reference fields

Use the neutral spin-two Thomas–Fermi (TF) atom with kinetic density $(3/5)a_0^{-2/3}\rho^{5/3}$. Write $\phi_j$ for its screened field, $\rho_j^0=n(\phi_j)$, and $e_j^0$ for its minimum at charge $Z_j$. We use the classical neutral TF facts [3, Theorems 2.1 and 2.3]. The field is positive and radial, $b^4\phi_j(R_j+b y)$ is the charge $Z_j/Z$ profile and
$$
 \phi_{\rm unit}(r)\sim A_* r^{-4}\quad(r\to\infty),
 \qquad A_*=(12/(4\pi a_0))^2 .
$$
Also $e_j^0=-\int J(\phi_j)+\mathcal C(\phi_j)$, with the one-centre constant in (12), by the TF equation. The TF density has mass $Z_j$. Scaling and the limit of charge ratios give uniform estimates on fixed annuli and uniform tails in scaled $L^1$ for the densities and pressures. In particular $e_j^0$ is negative of order $Z^{7/3}$.

We have $H_j^*\le e_j^0+o(Z^{7/3})$. To see this, approximate the limiting scaled TF density by smooth nonnegative densities of mass strictly less than $z_j$ on compact annuli, in $L^1\cap L^{5/3}$ and in the nuclear integral (truncate first). Use the trial construction of 4.2 with $s=b$, cutoff one on the support and Fermi levels giving these densities, in successively finer cells. Before projection the scaled densities are the corresponding sums of the cell densities times squared cutoffs and converge to the prescribed ones. The kinetic and nuclear integrals converge by the formula for plane spinors. Compression reduces trace, and changes the one-body energy by $o(Z^{7/3})$ and the trace norm by $o(Z)$. To verify the direct term, both before and after projection $\operatorname{Tr}T f=O(Z^{7/3})$ for fixed profiles and partition. Before, use $T\le p^2/2$, and after, use (4). Thus $\operatorname{Tr}|p|f=O(Z^{5/3})$ by splitting at $c$ and Cauchy–Schwarz. The scaled densities $b^6\rho_f(R_j+b\,\cdot)$ are bounded in $L^{4/3}$ by the density inequality in 2.3 and differ by $o(1)$ in $L^1$. Interpolate to $L^{6/5}$ and use Hardy–Littlewood–Sobolev. Taking the limits in the stated order proves the upper estimate.

### 5.2 Leading lower bound and separation

Consider also a molecule along an almost minimizing sequence, choosing pure states within $o(Z^{5/3})$ of the optimized infimum, with one-body matrix $g$. By (11) the total energy is negative for large $Z$. Positivity of repulsion and $D_R$ on the chosen subspace give $U\le Zc^2$, hence $cd\ge a>0$ by comparability of charges. The one-body energy is nonpositive. Therefore (4) and positivity of repulsion give $U\le CZ^{7/3}$, hence $d\ge c_1 b$ with $c_1>0$. Also
$$
 \operatorname{Tr}Tg=O(Z^{7/3}),\qquad
 \int\rho_g^{4/3}\le C\operatorname{Tr}|p|g=O(Z^{5/3}).              \tag{16}
$$
The same bounds apply to the atomic minimizers and to approximate neutral atomic ground states. By the Lieb–Oxford inequality [4] the actual energy is at least $H_R(g)-O(Z^{5/3})$.

Use (12) with $\Phi=\max_j\phi_j$, also for a single atom. This field agrees with its own pole's profile near each nucleus. The gradient of a finite maximum equals a maximizing gradient almost everywhere, with equal gradients almost everywhere on ties. Thus $\mathcal C(\Phi)\ge\sum_j\mathcal C(\phi_j)$ by (12) and the renormalized integral. The bounded continuous $V_n-\Phi$ has norm $O(Z^{4/3})$ by choosing the nearest nucleus and using the separation, and belongs to $\dot H^1\cap L^6$ by cancellation at the poles and decay at infinity. By (8) and $\|g-l\|_1=o(Z)$,
$$
 \operatorname{Tr}(D_0-c^2-\Phi)g
 \ge\operatorname{Tr}T k_0-\int\Phi\rho_l-o(Z^{7/3}).
$$
Apply 4.1 at scale $b$ after smoothly cutting out distances $<\epsilon b$ to each pole and distances $>M b$ from all poles. On the retained bounded scaled profile one can replace $l$ by $k_0$ in the integral by trace norm. The errors on omitted regions divided by $Z^{7/3}$ vanish as $\epsilon\downarrow0,\ M\to\infty$ by (5) and $V_n\le Z/(Mb)$ in the far region, allowing fixed factors in the cutoffs. Thus
$$
 H_R(g)\ \ge\ \sum_j e_j^0+
 \int\left(\sum_j J(\phi_j)-J(\Phi)\right)-o(Z^{7/3}).               \tag{17}
$$
The same reasoning applies to $g_j$. Together with (11) and the TF trial bound, these estimates imply leading equality in each case and $d/b\to\infty$ for the molecular sequence. Indeed a pair a bounded scaled distance apart gives a strictly positive scaled overlap integral by continuity and positivity on an open ball away from both poles.

### 5.3 What equality implies

For clarity we prove the trace-norm consequence of the leading argument. For this step use one common window width $\ell=b^{3/2}$ in 4.1, which still gives $Z/\ell^2=o(b^{-7})$. Define the phase sets
$$
 \Omega_j=\{(y,p): |p|^2/2<\phi_j(y)\}.
$$
For each atom define a positive contraction $B_j$ by integrating the rank-one packet projectors on $\Omega_j$ with the two **upper** coordinate spinors (in the usual representation) and measure $dy\,dp/(2\pi)^3$. Then $\operatorname{Tr}B_j=Z_j$. We claim
$$
 \|g_j-B_j\|_1=o(Z),\qquad \|g-\textstyle\sum_j B_j\|_1=o(Z)          \tag{18}
$$
for the corresponding atomic and molecular matrices, with a single term also for an approximate atom.

Indeed on any compact subset of the limiting occupied region in the variables $((y-R_j)/b,b^2p)$ away from the pole and strictly below the Fermi boundary, the integrated deficit $2-f_{k_0}$ is $o(Z)$ in physical phase measure. To see this retain the nonnegative deficit times the positive energy gap in the proof of (14) with $\theta=1$. On this compact set the gap is at least $\delta b^{-4}$ for all sufficiently small inner and large outer cutoffs. The other errors normalized by $b^{-7}$ tend to zero in the successive limits of 5.2. A nonzero normalized deficit would contradict leading equality. On bounded scaled momenta the contribution to $f_{k_0}$ from the two lower spinors is uniformly $o(1)$, since $k_0\le P_0$ and $(b^{-2}+\ell^{-1})/c=o(1)$. Replacing $k_0$ by the original matrix costs $o(Z)$ in integrated occupations by (8).

The union of the $\Omega_j$'s has twice its phase volume equal to $\sum Z_j-o(Z)$ for the relevant list of atoms. This follows by exhaustion by compact interiors as above, disjoint at large $Z$, TF scaling and the boundary having measure zero. Hence the contraction $B$ defined by the union has $\operatorname{Tr}gB=\sum Z_j-o(Z)$, and differs from the sum by $o(Z)$ in trace norm by positivity. Since the traces of $g,B$ are at most the indicated total charge,
$\|g-B\|_1\le\|g(1-B)\|_1+\|(1-g)B\|_1=o(Z)$ by factoring out square roots and applying Hilbert–Schmidt Cauchy–Schwarz. This proves (18), and also $\operatorname{Tr}(g-g^2)=o(Z)$ by $\operatorname{Tr}g^2\ge(\operatorname{Tr}gB)^2/\operatorname{Tr}B^2$. The diagonal of $B_j$ is the TF density convolved with the squared window. Consequently the atomic scaled densities converge in $L^1$ to the neutral TF densities of charges $z_j$.

### 5.4 Exchange cancellation

For any of the actual states under consideration let $\tau=g-g^2$. Then
$$
 \int\rho_\tau^{4/3}\le C\operatorname{Tr}|p|\tau
 \le C\big((\operatorname{Tr}\tau\,\operatorname{Tr}Tg)^{1/2}
             +c^{-1}\operatorname{Tr}Tg\big)=o(Z^{5/3}).
$$
We use the fermionic correlation inequality [5, §9.3] in the following form. The pair energy is bounded below by
$$
 D(\rho_g)-X(g)-
 C\left(\int\rho_g^{4/3}\right)^{3/4}
   \left(\int\rho_{g-g^2}^{4/3}\right)^{1/4}.
$$
It applies on the full spinor space to every normalized antisymmetric state with finite indicated integrals. The projection version in its proof uses spatial ball projectors tensored with spin identity, so imposes no condition on the one-electron subspace. By (16) the error is $o(Z^{5/3})$.

Here are details of continuity for exchange. If $f,k$ are positive, uniformly bounded, satisfy (16)'s kinetic estimate and $\|f-k\|_1=o(Z)$, then $X(f-k)=o(Z^{5/3})$. Indeed $A=(f-k)^2\le C(f+k)$, $\operatorname{Tr}A=o(Z)$, and Kato in one variable gives $X(f-k)\le C\operatorname{Tr}|p|A$, estimated as for $\tau$. By the triangle inequality for $X^{1/2}$ and the $O(Z^{5/3})$ bound on each exchange, the exchange values differ by $o(Z^{5/3})$. Apply this to $g$ and $\sum g_j$ by (18). To separate the latter, truncate each $g_j$ by smooth cutoffs on balls of radius $d/3$, equal to one on the half balls. Each trace-norm change is $o(Z)$ by density convergence and Cauchy–Schwarz. The kinetic bound persists. For example split an input at $|p|=c$, use $T\le p^2/2$ and the product rule on the low part, and $T\le c|p|$ on the high part. The fractional product estimate for a cutoff $\eta$ is
$$
 \langle\eta f,|p|\eta f\rangle\le C\langle f,|p| f\rangle+C d^{-1}\|f\|^2
$$
by integrating $\min(1,|x-y|^2/d^2)|x-y|^{-4}$ in the difference-quotient form. The extra high term is absorbed since $cd\gg1$, and the low term costs $O(Z/d^2)$. Truncated kernels have disjoint supports. We have proved
$$
 E_{\rm state}\ge H_R(g)-\sum_j X(g_j)-o(Z^{5/3}).                    \tag{19}
$$
For a single atom the identical argument with one term and (11) already yield $E_j=H_j^*-X(g_j)+o(Z^{5/3})$.

## 6. The atomic field on intermediate scales

We prove the following for each of the radial minimizers in (9), with no assumed rate in (18). For **every** sequence $s/b\to\infty,\ s\le C_0t$,
$$
 s^4\mu\to0,\qquad s^4 v(sr)\to A_* r^{-4},\qquad
 s^3Q(sr)\to4A_* r^{-3}                                      \tag{20}
$$
locally uniformly on $0<r<\infty$.

### 6.1 Local equation for limits

Suppose $b\le s\le C_0t$ and along a subsequence
$q_s(r)=s^3Q(sr)$ is locally bounded on $0<r<\infty$, and $s^4\mu\to M<\infty$. By monotonicity take a further subsequence with $q_s\to q$ at continuity points. Formula (10) gives locally uniform convergence
$$
 v_s(r)=s^4 v(sr)\longrightarrow V(r)=\int_r^\infty q(u)u^{-2}\,du
$$
by monotonicity, the uniform bound at the left endpoint of each interval, and equicontinuity. In particular $V(\infty)=0$. We show
$$
 (r^2 V')'=4\pi r^2 n(V-M),\qquad q=-r^2 V'.                 \tag{21}
$$

Choose $\theta(x)=\theta_0(x/s)$ smooth supported in a compact annulus and $\chi^2+\theta^2=1$ a smooth real partition, for instance by taking $|\theta_0|\le1/2$. By (9), the competitor $P\chi g_a\chi P+f$ with $f$ from (15) is allowed, since its sum is bounded by $P$. First-order localization and (3) with source and target atomic, and bounded part $W+\mu$, give
$$
 \operatorname{Tr}L\theta g_a\theta
 \le -\int\theta^2 J(u_a)+o(s^{-7}).                           \tag{22}
$$
For the lower bound, perturb the potential $u_a$ by $\xi s^{-4}h(x/s)$ for a real smooth annular test $h$ and any fixed real $\xi$. Multiply the perturbed potential by a smooth cutoff supported on a slightly larger annulus, retaining the original values on the support of $\theta$. Only continuity of the profile is needed. Transfer $\theta g_a\theta$ to $P_0$ by (3), since the nuclear potential on the support is $O(Z/s)$, and the bounded part in the free comparison is $O(s^{-4})$. Use (14) with this $\theta$. It follows that
$$
 \xi s^3 \int \theta^2 h(x/s)\rho_{g_a}(x)\,dx
 \le\int\theta_0(y)^2[J(v_s(|y|)-s^4\mu+\xi h(y))
                     -J(v_s(|y|)-s^4\mu)]\,dy+o(1).
$$
Taking both signs and then $\xi\to0$ yields weak convergence of $s^6\rho_{g_a}(s\,\cdot)$ on annuli to $n(V-M)$, by choosing $\theta_0$ constant nonzero on the test support. The distributional derivative of $q_s$ therefore gives (21). The continuous representative of $q$ is forced by this equation, and monotonicity gives locally uniform convergence of $q_s$.

A necessary boundary observation is
$$
 M>0\quad\Longrightarrow\quad V=0\ \text{for all sufficiently large }r. \tag{23}
$$
In fact choose $R$ large enough that $v_s(r)\le M/4$ for $r\ge R$, using bounded $q_s(1)$. Take $\theta$ zero inside $Rs$ and one beyond $2Rs$, with smooth complementary $\chi$, and use (22)'s competitor with $f=0$. This gives $\operatorname{Tr}L\theta g_a\theta\le o(s^{-7})$. On the support $L$ is $D_0-c^2$ plus at least $M s^{-4}/2$ for large indices. The free form contributes at least $-CZ/s^2$ by (3) with zero bounded part. Thus the number beyond $2Rs$ is $o(s^{-3})$. Since $\mu>0$ forces trace $m$, this proves (23). The ODE (21) is locally unique at every positive radius, even at $V=M$. Hence (23) implies $V\equiv0$ if $M>0$.

At $s=b$, (18) gives the nonzero neutral TF limit for $q_b,v_b$ by (10). The multiplier is bounded on that scale by (9), so the preceding argument shows $b^4\mu\to0$.

### 6.2 Continuation from the TF scale

For the neutral TF limit the scaled residual charge at large $r$ satisfies $r^3 q_b^{\rm lim}(r)\to4A_*$, by integrating the TF density tail using $4\pi a_0\sqrt{A_*}=12$. Choose a fixed large $L_0$. Start at $s=L_0b$ and continue toward $C_0t$, imposing the open conditions
$$
 2A_*<s^3 Q(s)<8A_*,\qquad s^4\mu<A_* .                     \tag{24}
$$
They hold initially and on every fixed interval of ratios $L_0\le s/b\le L_1$ for sufficiently large $Z$, by the TF limit and the choice of $L_0$.

If a first exit occurs along a subsequence, take $s$ at that exit. Then $s/b\to\infty$. For every $0<r<1$, the earlier bounds give $2A_*r^{-3}\le q_s(r)\le8A_*r^{-3}$ eventually, and for $r\ge1$ monotonicity supplies a uniform upper bound. The hypotheses of 6.1 hold after extraction. The limiting field is nonzero, so $M=0$.

We spell out the rigidity needed here. For any such limit put $y(\tau)=r^4 V(r)/A_*,\ \tau=\log r$. Then
$$
 y''-7y'+12y=12y^{3/2},\qquad
 \frac{d}{d\tau}\left(\tfrac12(y')^2+6y^2-\tfrac{24}5 y^{5/2}\right)
 =7(y')^2 .                                                 \tag{25}
$$
Toward $-\infty$, $y$ stays bounded above and away from zero by integrating the two-sided bounds on $q$, and $y'=4y-r^3q/A_*$ is bounded. Thus $y'$ is square integrable on a negative half-line. Translating toward $-\infty$ and using the equation gives subsequential $C^1_{\rm loc}$ limits, all constant by square integrability and necessarily 1. Therefore $y\to1$ at that end. If it ever exceeds 1 there is a point with $y>1,\ y'>0$, after which $y''\ge7y'$, contradicting $y=O(e^{3\tau})$ at $+\infty$ from $V(r)\le q(1)/r$. If it ever drops below 1 there is a point with $0<y<1,\ y'<0$, after which $y''\le7y'$ while in that interval, forcing a crossing of zero with negative derivative. This contradicts nonnegativity. Thus $V=A_*r^{-4}$ everywhere.

At the exit this gives $s^3Q(s)\to4A_*$ and $s^4\mu\to0$, strictly inside (24), which contradicts continuity and first exit. With (24) now proved, the same compactness and rigidity argument applies to every sequence in (20). This proves (20), including convergence of the first radial derivatives of $v_s$.

## 7. Molecular comparison at the required precision

Keep the molecular almost minimizers of §5. We have $d/b\to\infty$. For now take any
$$
 b\ll s\le d,\qquad s\le C_0 t .
$$
Write $v_j,u_j=v_j-\mu_j,L_j$ for (9)–(10) about the respective centres, $r_j=|x-R_j|$. Fix $L\ge2$ and a smooth function $0\le\zeta\le1$ equal to one up to 1 and zero from 2 on. Put
$$
 F_j(x)=\zeta(r_j/(Ls))(u_j(x))_+,\qquad V=\max_j F_j .
$$
By (20) and monotonicity, on $r_j\le s/4$ one has $V=u_j>0$ for large $Z$. Indeed the other radii are at least $3s/4$, and the limiting profile is strictly decreasing. Thus $V_n-V$ meets the requirements of (12), since near each pole it equals $W_j+\mu_j$ plus the other bare potentials, and at infinity it equals $V_n$. Each $W_j$ has finite Dirichlet integral by its Coulomb energy.

### 7.1 Field cost

Except on $Ls<r_j<2Ls$, the squared gradient of $F_j$ is bounded by that of $v_j$. On the shell (20) gives $v_j\le 2A_*(Ls)^{-4}$ and $|\nabla v_j|\le 8A_*(Ls)^{-5}$ for all sufficiently large $Z$ at fixed $L$. Thus its shell integral of $|\nabla F_j|^2$ is at most $C(Ls)^{-7}$, with $C$ independent of $L$. Taking the maximum uses at most the sum of the gradient squares. Subtracting the same pole divergences and using $b_j(V)=b_j(v_j)-\mu_j$ gives
$$
 \mathcal C(V)\ge\sum_j(\mathcal C(v_j)-Z_j\mu_j)-C L^{-7}s^{-7}.      \tag{26}
$$
Here $b_j(v_j)$ uses just the single pole. There is no error proportional to $Z_j$ from the outer truncation. For an explicit constant choose $|\zeta'|\le2$ by smoothing a ramp with slope of magnitude 2 supported strictly inside the transition interval. Then $|\nabla F_j|\le12A_*(Ls)^{-5}$ on the shell. Using the full ball of radius $2Ls$ for its volume in the integral divided by $8\pi$ allows $C=192K A_*^2$ in (26).

### 7.2 Inner quantum comparison and exterior pressure

Take smooth real cutoffs $\chi_j=1$ up to $s/8$ and zero from $s/4$ on about centre $j$, with complementary $\theta_j=(1-\chi_j^2)^{1/2}$ smooth (choose sine and cosine). Let $\theta=(1-\sum\chi_j^2)^{1/2}$, also smooth. All have fixed profiles on their transition annuli and gradients $O(1/s)$.

On the support of $\chi_j$, $D_0-c^2-V=L_j$. In the trace there replace $\chi_j g\chi_j$ by $k_j=P_j\chi_j g\chi_j P_j$. The other nuclear potentials are $O(Z/s)$ there, so (3) costs $o(s^{-7})$. Crucially $k_j\le P_j\chi_j^2P_j$. Add to $k_j$ the trial insertion of (15) for cutoff
$\eta_j=\theta_j\,\zeta(r_j/(2Ls))$, supported on a compact scaled annulus. By (20) its hypotheses hold. The sum is bounded by $P_j$ since $\chi_j^2+\eta_j^2\le1$. By (9),
$$
 \operatorname{Tr} L_j k_j\ge
 \operatorname{Tr} L_j g_j+\int\eta_j^2 J(u_j)-o_L(s^{-7}).           \tag{27}
$$
In this section $o_L$ denotes a little-oh at each fixed $L$.

For the exterior, the bare field is $O(Z/s)$ on the support of $\theta$. In the form against $\theta g\theta$, we may extend $V$ into the deleted balls by multiplying it by smooth cutoffs zero up to $s/16$ and one from $s/8$ on. The result has bounded equicontinuous scaled profiles supported on the indicated union of balls by (20), even if the scaled centres move apart. Use (3) for the free target with the negative of this extension as bounded term, then (14) with $P_0\theta g\theta P_0\le P_0\theta^2P_0$. This gives
$$
 \operatorname{Tr}(D_0-c^2-V)\theta g\theta
 \ge -\int\theta^2 J(V)-o_L(s^{-7}).                                \tag{28}
$$
Summing by first-order localization, and using (12), (13), (26) and (27), yields
$$
 H_R(g)-\sum_j H_j^*
 \ \ge\ \int\left[\sum_j\eta_j^2 J(u_j)-\theta^2 J(V)\right]
             -C L^{-7}s^{-7}-o_L(s^{-7}).                          \tag{29}
$$
The bracket is nonnegative pointwise. Indeed wherever $F_j>0$, $\eta_j=\theta_j\ge\theta$ and $J(u_j)\ge J(F_j)$. Therefore the bracket dominates
$\theta^2(\sum_j J(F_j)-\max_j J(F_j))$.

### 7.3 Optimization

If $d/t$ stays bounded on any subsequence, take $s=d$ there. A ball of radius $s/16$ about a closest pair's midpoint has distance at least $7s/16$ from **every** centre, by the triangle inequality, and at most $9s/16$ from the pair. Thus $\theta=1$ there. Both pair fields are at least $(A_*/2)s^{-4}$ for large $Z$ by (20). Even if a third field wins the maximum, the sum minus maximum retains at least the smaller of the two pressures. The integral in (29) is consequently at least
$$
 c_* s^{-7},\qquad c_*=\frac{4\pi}{3\cdot16^3}J(A_*/2)>0 .
$$
In particular $c_*/A_*^2=1/(10240\sqrt{2})>1/15360$. Take $L=16K$ so that $192K A_*^2 L^{-7}<c_*/2$, and then $Z$ large. By (19) this contradicts (11) and almost minimality, since $s^{-7}\gtrsim Z^{5/3}$. Hence $d/t\to\infty$.

Now take $s=t$ and use just nonnegativity in (29). Divide by $t^{-7}=Z^{5/3}$, take the lower limit and then $L\to\infty$. Together with (19) and (11) this gives
$$
 \inf_R E_R=\sum_j[H_j^*-X(g_j)]+o(Z^{5/3})=\sum_j E_j+o(Z^{5/3}).
$$
All arguments were along arbitrary sequences of nearly minimizing configurations and states. No existence of a minimizing nuclear arrangement or electronic eigenstate is needed. This proves the theorem.

## References and scope

1. [Dirac–Coulomb operators with general charge distribution I, Theorem 1](https://arxiv.org/pdf/2003.04004). Distinguished realization and essential spectrum.
2. [Lower bounds on the moduli of three-dimensional Coulomb–Dirac operators via fractional Laplacians with applications, Corollary 1.2](https://arxiv.org/pdf/1612.06591). The one-centre form comparison is used only at strictly subcritical couplings.
3. [The Scott conjecture for large Coulomb systems, §2.1](https://arxiv.org/pdf/2204.10081). Neutral TF facts and conventions. The classical atomic Sommerfeld tail enters at the starting scale of §6.2.
4. [Improved lower bound on the indirect Coulomb energy](https://doi.org/10.1002/qua.560190306). Used only at leading order.
5. [Lecture notes on functional analysis, §9.3, pp. 183–191](https://www.math.lmu.de/~nam/LectureNotesFA2021.pdf#page=184). Correlation bound including exchange. See also [Fermion correlation inequalities derived from G- and P-conditions](https://arxiv.org/abs/1203.3086).
6. For context, [The ground state energy of heavy atoms, the leading correction](https://arxiv.org/pdf/1411.5811) treats the Furry atomic Scott term. [The ionization conjecture in Hartree–Fock theory](https://arxiv.org/abs/math-ph/0012026) develops exterior screening comparisons for nonrelativistic atoms. Neither supplies the mesoscopic Furry limit (20) as an input here.

The result compares energies through the stated precision. It gives no separate formula for the atomic $Z^{5/3}$ coefficient or a bounded molecular binding energy.
