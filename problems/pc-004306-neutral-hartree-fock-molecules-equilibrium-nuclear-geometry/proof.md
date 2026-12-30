# Exchange at large separation binds equal-charge Hartree–Fock dimers

**PC-4306 · Proposed Full Solution to the two specified requests**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

Use Hartree atomic units. Write $A_Z(n)$ for the unrestricted spin-orbital Hartree–Fock infimum of one nucleus of charge $Z$ with $n$ electrons, and $B_Z(R)$ for the **total** energy infimum of two such nuclei at distance $R$ with $2Z$ electrons. Use complex two-component spinors throughout.

**Theorem 1.** For every integer $Z\ge1$ there are $c>0$, $\kappa>0$ and $R_0<\infty$ such that for all $R>R_0$,

$$
 B_Z(R)\ \le\ 2A_Z(Z)-c\,e^{-2\kappa R}R^{4/\kappa-1}\log R .
 \tag{1}
$$

The infimum over $R$ is attained in $(0,\infty)$ and is strictly below every dissociation threshold. In particular

$$
 \min_{0<R<\infty} B_2(R)<2A_2(2)=\lim_{R\to\infty}B_2(R).
 \tag{2}
$$

Thus two helium nuclei **do bind** in the variational sense asked for. The proof gives no numerical onset distance or resolvable well depth. In particular it does not predict attraction in the range normally used in chemical calculations. An upper bound on the energy gives no force sign.

**Theorem 2.** Take two fixed finite neutral fragments, in electronic minimizing determinants. Define the rate of a determinant with occupied spinors $u_i$ by

$$
 \kappa=\sup\{\lambda:\ \textstyle\sum_i\int e^{2\lambda |x|}|u_i(x)|^2\,dx<\infty\}.
$$

It is finite, positive and independent of the origin and occupied basis. If their rates agree, the fragments can be oriented at every sufficiently large distance between chosen origins so that a single determinant lowers the sum of their energies by at least the term subtracted in (1), with fragment-dependent constants. Two copies always qualify. Section 8 gives a further restriction on possible nonbinding partitions of arbitrary charge lists.

This addresses the two explicit requests on the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004306/) for a class and for helium. Section 9 gives a charge-only criterion for arbitrary lists in terms of a countable family of finite tests. A terminating classification for every charge list remains open here. In particular no assertion of binding for arbitrary unequal atoms follows.

**Mechanism.** In the middle of the bond an overlap density has substantial mass in a tube of length proportional to $R$ and width proportional to $\sqrt R$. Testing its Coulomb norm against a logarithmic cutoff gains $\log R$ in the exchange energy. The apparent larger cost of making the orbitals orthogonal cancels by the isolated Fock equations. Independent rotations control electrostatics without symmetry hypotheses. The main analytic issue is to obtain a common sharp envelope and a nonvanishing leading term somewhere, even if some occupied channels have zero leading coefficients.

## 2. Functional, compactness and preliminary decay

For functions use $D(f,g)=\iint\overline{f(x)}g(y)/|x-y|\,dx\,dy$, also for mutual energies of real charge measures on disjoint nuclear sets. For a finite-rank Hermitian kernel $P$ built from $H^1$ spinors put

$$
 \rho_P(x)=\operatorname{tr}_{\rm spin}P(x,x),\qquad
 X(P)=\iint\frac{\|P(x,y)\|_{\rm HS}^2}{|x-y|}\,dx\,dy .
$$

With $V=\sum_a Z_a/|x-R_a|$ and nuclear repulsion $U$, set

$$
 {\cal E}(P)=\operatorname{Tr}((-\Delta/2-V)P)
       +\tfrac12 D(\rho_P,\rho_P)-\tfrac12 X(P)+U .
 \tag{3}
$$

The admissible $P$ are rank-$N$ orthogonal projectors on $L^2(\mathbb R^3;\mathbb C^2)$ with range in $H^1$. We also evaluate (3) on other kernels for comparison. The derivative of (3) is the Fock operator
$F_P=-\Delta/2-V+\rho_P*|\,\cdot\,|^{-1}-K_P$ where the exchange operator has kernel $K_P(x,y)=P(x,y)/|x-y|$. Each distinct pair's direct minus exchange energy is nonnegative, by the squared antisymmetric two-spinor product. More explicitly, for $P=\sum_i |u_i\rangle\langle u_i|$, even without orthonormality,

$$
 \rho_P(x)\rho_P(y)-\|P(x,y)\|_{\rm HS}^2
 =\tfrac12\sum_{ij}|u_i(x)\otimes u_j(y)-u_j(x)\otimes u_i(y)|^2 .
$$

Coulomb forms here are continuous on finite lists in $H^1$ by Hardy's inequality and Cauchy–Schwarz.

### 2.1. A compactness argument including electron counts

We give details to avoid assuming any planar binding theorem. Denote by $E(S,n)$ the infimum including free nuclear positions for a nonempty list $S$ and $n$ electrons. We can also hold the positions within a list fixed. Separation gives subadditivity for disjoint lists, with the total electron count allowed to **exceed** the sum of the counts used. Indeed approximate the orbitals by compactly supported smooth ones, reorthonormalize, translate the groups apart, and put any unused electrons in mutually distant expanding bumps. This also proves monotonicity in $n$.

For bounded energies from above, Hardy and Young inequalities bound both the total kinetic energy and $U$ from above, since the negative attraction is at most an arbitrarily small multiple of the kinetic energy plus a constant. Collisions are excluded. In any minimizing sequence, extract a subsequence with a partition into nuclear groups at bounded internal distances, tending apart from one another, and internal positions converging after translations. This follows by subselection of all pair distances and the triangle inequality. There can be just one group. Translate the occupied spinors into each frame $j$ and take weak $H^1$ limits $v_{ij}$, strong locally in $L^2$ and almost everywhere. On the direct sum of all frames the map $e_i\mapsto (v_{ij})_j$ is contractive by testing on disjoint balls of increasing radii, first taking the sequence limit. Thus $P_j=\sum_i |v_{ij}\rangle\langle v_{ij}|\le I$ and $\sum_j\operatorname{Tr}P_j\le n$.

The liminf dominates $\sum_j {\cal E}_j(P_j)$. For kinetic energy use weak lower semicontinuity on disjoint balls. For the pair term use Fatou on the nonnegative pointwise direct minus exchange integrand, keeping pairs in each ball. Attraction converges since outside large balls centered on the nuclei its magnitude is uniformly small, and the part within radius $\eta$ of any nucleus is $O(\eta)$ by Hardy. The remaining bounded truncated potentials converge against the local densities. Nuclear repulsions converge within groups and vanish across groups.

Diagonalize the $P_j$. In the occupation numbers the sum is affine separately with nonnegative coefficients on products of distinct occupations. Transferring mass between two fractional entries at fixed sum gives a concave quadratic or a line, so an endpoint never costs more. Iterate until at most one fractional entry remains. Both adjacent integers for this last entry are feasible because the bound on the sum is integral. This yields honest determinants on the limiting groups, of counts $n_j$ summing to at most $n$, with total energy at most the liminf. Subadditivity forces equality for a minimizing sequence, including attainment for each selected group at its own count. For fixed positions the same argument applies with one group. For prescribed diverging dimers the liminf argument gives a lower bound by the minimum over the atomic counts, and the reverse limsup follows by the separated trials.

If a group has fewer electrons than its total nuclear charge $Q$, one additional electron strictly improves its attained energy at those positions. Use the span of $n_j+1$ smooth radial functions scaled to the annulus $L<|x|<2L$ with a common fixed spin, and take a normalized combination orthogonal to the occupied space. Its kinetic energy is $O(L^{-2})$ uniformly. By the spherical shell formula, attraction contributes $-Q\langle 1/r\rangle$ and the direct term is at most $n_j\langle 1/r\rangle$. Exchange can only lower this. This proves the improvement. Consequently in a neutral minimizing sequence the rounded counts exhaust the electrons, and fixed neutral geometries have minimizers.

### 2.2. Canonical equations

For a fixed neutral minimizer the infimum with one fewer electron is strictly higher, by applying the preceding argument to that count and adding electrons successively if needed. Orbital variations and a unitary change of occupied basis give $F_Pu_i=\epsilon_i u_i$. Removing $u_i$ changes the energy by $-\epsilon_i$, so each $\epsilon_i<0$. More generally this holds at any attained count with a strict one-electron removal gap.

Here are details on the preliminary regularity used below. Write
$J_{ji}=(u_j^\dagger u_i)*|\,\cdot\,|^{-1}$. These potentials are bounded and tend to zero by Hardy, Cauchy–Schwarz and approximation in $H^1$. The equations give $u_i\in H^2$ by Hardy and the Fourier transform, hence boundedness. Off the nuclei this is a local elliptic system for the orbitals together with $-\Delta J_{ji}=4\pi u_j^\dagger u_i$. Interior elliptic estimates give smoothness with all derivatives uniformly bounded outside a large ball. It is real analytic there and on the whole complement of the nuclei by analytic elliptic regularity for the semilinear system in real and imaginary parts. The latter fact is used only to exclude a nonzero compactly supported solution. See [analytic elliptic system, equations (39)–(40)](https://arxiv.org/pdf/0812.1429#page=10). For a single atom even this input can be dropped as explained below.

Put $c_i=\sqrt{-2\epsilon_i}$. The vector equation after multiplication by two is $(-\Delta+\operatorname{diag}(c_i^2)+o(1))u=0$ at infinity, with a bounded matrix remainder tending to zero, acting also on the finite spin indices. For every $0<\lambda<\min_i c_i$, $e^{\lambda r}u\in L^2$. Indeed test with $g^2 u$, where $g=\chi(r)e^{\lambda\min(r,T)}$ and $\chi$ vanishes in a large ball and equals one beyond a fixed transition annulus. Taking real parts replaces the kinetic term by $\|\nabla(gu)\|^2-\||\nabla g|u\|^2$. Off the annulus the weight costs at most $\lambda^2\|gu\|^2$, absorbed by the positive matrix part. Pass to the limit in $T$. For any exponent strictly below the actual rate, local elliptic estimates on unit balls then give pointwise decay with that exponent also for each fixed derivative, absorbing polynomial factors by starting at a slightly higher exponent. These preliminary facts agree with [the standard HF existence and decay results, §§2–3](https://math.caltech.edu/SimonPapers/55.pdf).

## 3. Sharp tail lemma for the occupied vector

**Lemma.** For any of the fixed neutral minimizers in §2, some $\kappa\in\{c_i\}$ is its actual rate. With $b=1/\kappa$,

$$
 u_i(r\omega)=e^{-\kappa r} r^{b-1}
         \big(a_i(\omega)+O(r^{-1})\big),
 \qquad \omega\in S^2 .
 \tag{4}
$$

The errors are uniform, the $a_i$ are smooth spinors, at least one is nonzero, and $a_i=0$ if $c_i\ne\kappa$. The lemma makes no identification of the active index with a prescribed orbital.

Write $w=r u$, $L=-\Delta_{S^2}$, and

$$
 P_c=-\partial_r^2+L/r^2+c^2-2/r,\qquad
 \operatorname{diag}(P_{c_i})w=-Ww,\quad
 \|\Omega^\alpha W\|_\infty=O_\alpha(r^{-2}).
 \tag{5}
$$

Here $\Omega^\alpha$ denotes any product of infinitesimal rotations $x_j\partial_k-x_k\partial_j$. Indeed $K_Pu_i=\sum_j J_{ji}u_j$, so the matrix in (5) is

$$
 W_{ij}=2\delta_{ij}\left(-V+\sum_h J_{hh}\right)
             -2\left(J_{ji}-\delta_{ij}/r\right)
$$

acting identically on the two spin components. The nuclear and direct monopoles cancel by neutrality, and orthonormality gives $J_{ji}=\delta_{ji}/r+O(r^{-2})$. The estimates hold with angular derivatives. To see this split the source with a smooth radial cutoff at $|y|\simeq r/2$. In the interior, subtract $1/r$ from the kernel and bound each angular derivative of the difference by $C_\alpha |y|/r^2$ on $|y|\le 2r/3$. In the exterior transfer rotations to the source by simultaneous rotational invariance and integration by parts. The tail and its rotated derivatives are exponentially small by §2. The finite nuclear terms have the same elementary expansion. The $L^2$ measure for $w$ is $dr\,d\omega$.

### 3.1. A weighted estimate

For a smooth radial weight $f$ set $p=f'$, $v=e^f z$ for $z$ supported in an exterior annulus. The conjugate of $P_c$ is $A+B$ with
$A=-\partial_r^2+L/r^2+c^2-2/r-p^2$ symmetric and $B=2p\partial_r+p'$ skew. Then

$$
 \|e^f P_c z\|^2\ \ge
 \int \left\{(4p^2+4p'-4p/r)|v'|^2+
 \left[\frac{4p}{r}\big(p(p+rp')-c^2\big)+H\right]|v|^2\right\},
 \tag{6}
$$

$$
 H=(4p-4p^2)/r^2+2(p/r)''-p'''-(p')^2-2pp'' .
$$

Indeed the commutator $[A,B]$ contributes $4p'|v'|^2$ and
$4pL/r^3-4p/r^2+4p^2p'-p'''$ in form sense. Expand $\|Bv\|^2$ by parts. Use $\|Av+(2p/r)v\|^2\ge0$ on $\|Av\|^2$, which cancels the angular term. These operations give (6). In particular no angular frequency cutoff is involved. In a channel with $c^2-p^2-2/r\ge d>0$, taking the real part against $v$ instead controls $\|v\|\le d^{-1}\|e^f P_c z\|$.

These inequalities extend to the weights used below by cutting off at infinity and passing to the limit whenever the weighted function and its first radial derivative are square integrable and the weighted right side is square integrable. For a solution we first apply a fixed inner cutoff. Its commutator is supported in a fixed annulus. Contributions there stay bounded for weights uniformly bounded there.

The rate $\kappa$ is finite. Otherwise apply (6) with $p=\lambda$ constant tending to infinity, on $r>D>0$ outside the nuclei. The scalar coefficient is at least $C\lambda^3/r$ for all large $\lambda$, and the derivative coefficient is positive. Absorb $W$ by (5) after squaring the right side and using the triangle inequality. With the cutoff equal to one beyond $D+1$ this bounds
$\lambda^3\int_{r>D+1} e^{2\lambda r}|w|^2/r$ by $C_D e^{2\lambda(D+1)}$. Hence $w$ vanishes beyond $D+1$, impossible by analyticity and normalization. For an atom centered at zero the same proof works with cutoff from $D$ to $2D$ for every $D>0$, since $\sup_{r>D}r\|W\|^2<\infty$. Then let $D\downarrow0$.

### 3.2. Uniform control up to the true rate

Separate the channels into $S=\{i:c_i<\kappa\}$ and $F=\{i:c_i\ge\kappa\}$. Either can initially be empty. For $\lambda<\kappa$ sufficiently close to $\kappa$ let
$h_\lambda=e^{-\lambda r}r^{1/\lambda}$ and take $f=-\log h_\lambda$. On $S$, $p=\lambda-1/(\lambda r)$ and $p+rp'=\lambda$. Thus (6) controls
$\|v'\|+\|r^{-1/2}v\|$ by $C\|e^f P_c z\|$ on a fixed sufficiently far exterior region, uniformly in $\lambda$. This uses a strict gap and $H=O(r^{-2})$.

Fix an angular order $k$. Let $s(r),y(r)$ be the norms of the lists of $\Omega^\alpha w/h_\lambda$ for $|\alpha|\le k$ on $S,F$ respectively, in angular $L^2$ including spin. Put

$$
 N^2=\int_D^\infty s(r)^2\,dr/r,\qquad
 M=\sup_{r\ge D}y(r).
$$

For each such $\lambda$ these are finite by §2. Rotations commute with $L$ and the divided right side of the differentiated equations has norm at most $C_k r^{-2}(s+y)$. With the cutoff going from zero to one on $[D-1,D]$, the estimate on $S$ gives

$$
 N+\|\partial_r(\Omega^{\le k} w_S/h_\lambda)\|_{L^2(r>D)}
 \le C_{k,D}+ C_k D^{-3/2}(N+M).
 \tag{7}
$$

Here $\int_D^\infty r^{-4}s^2\le D^{-3}N^2$ and $\int_D^\infty r^{-4}y^2\le M^2/(3D^3)$.

On $F$ the divided operator is

$$
 -\partial_r^2+2p\partial_r+L/r^2+
 c_i^2-\lambda^2+\frac{(1/\lambda)(1-1/\lambda)}{r^2}.
$$

Write $Y$ for the list on $F$ with norm $y$. For $y_\varepsilon=(y^2+\varepsilon^2)^{1/2}$ one has
$y_\varepsilon'=\operatorname{Re}\langle Y,Y'\rangle/y_\varepsilon$ and
$y_\varepsilon''\ge\operatorname{Re}\langle Y,Y''\rangle/y_\varepsilon$ by Cauchy–Schwarz. Pair the divided equations with $Y/y_\varepsilon$. Positivity of $L$ and $c_i^2-\lambda^2\ge0$ give
$-y_\varepsilon''+2p y_\varepsilon'\le C_k r^{-2}(s+y)$. As $p\ge p_0>0$, integration from infinity gives

$$
 y_\varepsilon'(r)\le C_k\int_r^\infty e^{-2p_0(t-r)}(s(t)+y(t))\,dt/t^2 .
$$

For the regularized norm the boundary term vanishes by subcritical decay. Integrate from $D$ and remove the regularization. Using $\int_D^\infty s(t)t^{-2}dt\le N/(\sqrt2 D)$ gives
$M\le C_{k,D}+ C_k D^{-1}(N+M)$. Together with (7), choosing $D$ large for this $k$ gives uniform bounds. A missing list contributes zero.

Pass to $\lambda\uparrow\kappa$ by local convergence and Fatou. Put $h=e^{-\kappa r}r^b$. In every angular Sobolev norm we have $w_F=O(h)$ and $w_S=O(r^{1/2}h)$. For the latter use the one-dimensional $H^1$ bound on $[r,r+1]$ from (7). Rotation derivatives give equivalent sphere Sobolev norms by ellipticity of their sum of squares.

### 3.3. Extracting the coefficient

Use the scalar radial equation in each channel

$$
 (-\partial_r^2+c_i^2)w_i=g_i,\qquad
 g_i=2w_i/r-Lw_i/r^2-(Ww)_i .
 \tag{8}
$$

All bounds in this paragraph hold in every fixed angular Sobolev norm, using two extra orders on the right as needed. For $c_i<\kappa$ both homogeneous coefficients are excluded at infinity. Hence
$w_i(r)=-\int_r^\infty \sinh(c_i(t-r))g_i(t)\,dt/c_i$.
For $c_i>\kappa$ use the particular solution
$\int_D^\infty e^{-c_i|t-r|}g_i(t)\,dt/(2c_i)$ plus a multiple of $e^{-c_i r}$. Both formulas preserve a bound $O(h r^a)$ on the source for any fixed real $a$, also for the first radial derivative. This follows by the exponential gap, bounding the ratio of polynomial factors by a power of $1+|t-r|$ for $t,r\ge D\ge1$.

First (8) on $S$ improves $O(r^{1/2}h)$ to $O(r^{-1/2}h)$. Now all channels are $O(h)$, so all $c_i\ne\kappa$ channels are $O(h/r)$. For $c_i=\kappa$ write $v_i=w_i/h$. Then

$$
 -v_i''+2(\kappa-b/r)v_i'
 =-\big(L+b(1-b)\big)v_i/r^2-(Ww)_i/h.
 \tag{9}
$$

The right side is $O(r^{-2})$. Integrate the first-order equation for $v_i'$ from infinity with the exponentially decreasing kernel as in §3.2. The boundary term vanishes by subcritical decay. This gives $v_i'=O(r^{-2})$ and $v_i=a_i+O(r^{-1})$. Sobolev embedding on the sphere gives the stated smoothness and uniformity.

### 3.4. The coefficient cannot vanish in every channel

If all $a_i=0$, including the possibility of no channel at $\kappa$, then for every integer $m\ge0$ we have $w,w'=O(h r^{-m})$ in every angular Sobolev norm. Indeed a bound of order $m$ for $w$ improves by one power in (8) off the threshold. At the threshold (9) gives $v_i'=O(r^{-m-2})$ and integration to the zero limit gives $v_i=O(r^{-m-1})$. These formulas give the derivative bounds too.

Choose $\delta>0$ so small that all $c_i>\kappa$ exceed $\kappa+2\delta$. For fixed large $m_0>0$ use

$$
 f_T=\kappa r+m_0\log r+\delta T\log(1+r/T),
 \qquad p=\kappa+m_0/r+\delta T/(T+r),\qquad T\ge1.
$$

For each fixed $T$ these weights are admissible under the preceding all-orders bounds. On a sufficiently far exterior region $p\le\kappa+2\delta$, $p+rp'=\kappa+\delta T^2/(T+r)^2\ge\kappa$. For $j=1,2,3$, $|p^{(j)}|\le C_j r^{-j}$ with constants independent of $m_0,T$ once $r\ge m_0/\delta$. In particular $|H|\le C/r^2$ there with $C$ independent of $m_0,T$. For $c_i\le\kappa$ the main scalar term in (6) is at least $4\kappa^2 m_0/r^2$. Choose $m_0$ large and then the inner radius large. The derivative coefficient is positive. The other channels have the positive real-part estimate of §3.1. Together these control $\|e^{f_T}w/r\|$ on the exterior uniformly in $T$ after the inner cutoff, absorbing $O(r^{-2})w$ and bounding the fixed cutoff error there. Fatou as $T\to\infty$ gives $e^{(\kappa+\delta)r}r^{m_0-1}w\in L^2$ on the exterior. This contradicts the definition of $\kappa$ and proves the lemma.

## 4. Cost of forming the joint determinant

Fix two fragments as in Theorem 2, with origins $0,Re$ for a unit vector $e$. Rotate their positions and spinor arguments independently about these origins. Independent constant spin unitaries are also allowed. Let $a_i,b_j$ now denote their **orbitals** in this placement, and $P_A,P_B$ the respective projectors. All constants below can be chosen uniformly in the rotations. Put

$$
 r=|x|,\quad t=|x-Re|,\qquad
 H_0(r)=e^{-\kappa r}(1+r)^{b-1},\qquad
 s=e^{-\kappa R}R^{2b},\quad b=1/\kappa>0 .
$$

By (4) and boundedness, $|a_i|\le C H_0(r)$ and $|b_j|\le C H_0(t)$. We need

$$
 \int H_0(r)H_0(t)\,dx=O(s),\qquad
 \int H_0(r)H_0(t)(1/r+1/t)\,dx=O(s/R).
 \tag{10}
$$

Use $dx=(2\pi/R)rt\,dr\,dt$ for functions of the radii on $|r-t|\le R\le r+t$. At fixed $u=r+t\ge R$ extend to $0\le r\le u$. For the first integral use $r(1+r)^{b-1}\le(1+r)^b$ and the same for $t$. The inner integral is $O(u^{2b+1})$. For the second use $\int_0^u(1+r)^{b-1}dr=O(u^b)$ and $(1+t)^b=O(u^b)$. Integrating $e^{-\kappa u}$ gives (10). The same second estimate holds for an inverse distance to any nucleus relative to its own origin, by shifting that origin a bounded amount, which changes the envelope by a bounded factor and $R$ by $O(1)$. Also $\|H_0(r)H_0(t)\|_\infty=O(s)$, by $r+t\ge R$ and the exponential.

Let $\Phi$ have columns $(a_i,b_j)$, $G=\Phi^*\Phi$, $P_0=\Phi\Phi^*=P_A+P_B$, and $P=\Phi G^{-1}\Phi^*$. The off-diagonal blocks of $G-I$ are $O(s)$, the diagonal blocks zero. Thus for large $R$, $P$ is an admissible joint projector and $C=G^{-1}-I$ has diagonal blocks $O(s^2)$ and off-diagonal blocks $O(s)$. Set $Q=P-P_0$. Exactly,

$$
 {\cal E}(P)-{\cal E}(P_0)=
 \operatorname{Tr}(F_{P_0}Q)+\tfrac12 D(\rho_Q,\rho_Q)-\tfrac12 X(Q).
 \tag{11}
$$

Let $D_\epsilon$ denote the diagonal matrix of isolated occupied multipliers. With $V_A,V_B$ the respective positive nuclear potentials put
$T_B=-V_B+\rho_{P_B}*|\,\cdot\,|^{-1}-K_{P_B}$ and define $T_A$ similarly. The column equations give

$$
 \Phi^*F_{P_0}\Phi=G D_\epsilon+M,
 \qquad M=\Phi^*( (T_B a_i)_i,(T_A b_j)_j ).
$$

The entire isolated contribution cancels since
$\operatorname{tr}(C G D_\epsilon)=\operatorname{tr}((I-G)D_\epsilon)=0$.
For the diagonal blocks of $M$, potentials of the opposite fragment give $O(1/R)$ by exponential localization and the $O(1/t)$ far bound on every electronic Coulomb potential of $B$. For precision, on $r\le R/2$ the local potentials of $B$ are $O(1/R)$ and on the complement use exponential decay of the $A$ factors and local integrability at the finitely many singularities. For exchange use
$0\le K_{P_B}\le \rho_{P_B}*|\,\cdot\,|^{-1}$ in form sense, by Coulomb positivity and pair nonnegativity, then Cauchy–Schwarz.

The off-diagonal entries $\langle b_j,T_B a_i\rangle=\langle T_B b_j,a_i\rangle$ are $O(s/R)$ by (10). Indeed the electronic terms of $T_B b_j$ are sums of occupied $B$ spinors times potentials bounded by $C/(1+t)$. The nuclear terms use the shifted version of (10). The same reasoning applies with groups exchanged. Hence $\operatorname{Tr}(F_{P_0}Q)=O(s^2/R)$.

Finally $|\rho_Q|\le C_1[s^2(H_0(r)^2+H_0(t)^2)+sH_0(r)H_0(t)]$ has both $L^1$ and $L^\infty$ norms $O(s^2)$. Splitting the kernel at distance one gives $D(\rho_Q,\rho_Q)=O(s^4)$. Drop the nonpositive $-X(Q)/2$ for an upper bound. Thus with $\mu_A=\sum_{a\in A}Z_a\delta_{R_a}-\rho_{P_A}\,dx$ and similarly for $B$,

$$
 {\cal E}(P)-{\cal E}_A(P_A)-{\cal E}_B(P_B)
 \le D(\mu_A,\mu_B)-\sum_{ij}D(q_{ij},q_{ij})+O(s^2/R),
 \qquad q_{ij}=a_i^\dagger b_j .
 \tag{12}
$$

For clarity, the mixed trace $\operatorname{tr}_{\rm spin}(P_A(y,x)P_B(x,y))$ is $\sum_{ij}q_{ij}(x)\overline{q_{ij}(y)}$. Its integral against the Coulomb kernel is real. The two cross terms in $X(P_0)$ therefore cancel the factor $1/2$ in (3), leaving each Coulomb norm with coefficient $-1$.

## 5. Rotation average of the electrostatics

Average the two spatial orientations independently with normalized Haar measure. Each signed measure becomes a mixture of uniform shells with radial signed measure $\nu$. This follows by Fubini, since full mutual absolute energies are finite and uniformly bounded at large $R$. Each $\nu$ has mass zero, a bounded-support nuclear part, and an electronic part bounded in magnitude by $C r^{2b}e^{-2\kappa r}dr$ for $r\ge1$. Near zero the electronic bound is $Cr^2dr$.

For two unit shells of radii $r,t>0$, the averaged kernel is

$$
 K_R(r,t)=\frac1{2rt}\int_{|r-t|}^{r+t}\frac{u}{\max(R,u)}\,du .
$$

Indeed the difference of two independent uniform shell vectors is isotropic with radial density $u/(2rt)$ on that interval. Apply Newton's shell formula. Replacing $1/\max(R,u)$ by $1/R$ integrates to $1/R$, so

$$
 0\le 1/R-K_R(r,t)
 =\frac{(r+t-R)_+^2-(|r-t|-R)_+^2}{4Rrt}
 \le\frac{(r+t-R)_+^2}{4Rrt}.
 \tag{13}
$$

A zero radius uses $K_R(0,t)=1/\max(R,t)$. Neutrality removes $1/R$ in the mutual energy. Choose a fixed radius $D>1$ enclosing the nuclei of both fragments in their own frames. For $r,t>D$, (13) bounds the absolute contribution of the difference by

$$
 \frac{C}{R}\int_R^\infty e^{-2\kappa u}(u-R)^2
 \left(\int_0^u r^{2b-1}(u-r)^{2b-1}\,dr\right)du
 =O(e^{-2\kappa R}R^{4b-2}).
$$

The inner integral is a finite beta factor times $u^{4b-1}$ since $b>0$. If $r\le D$, the difference vanishes for $t\le R-D$ and is bounded by $(t+D-R)_+/R^2$ otherwise, directly from the shell average, including $r=0$. This gives $O(e^{-2\kappa R}R^{2b-2})$ and likewise when $t\le D$. In particular

$$
 \left|\mathbb E D(\mu_A,\mu_B)\right|=O(s^2/R^2).
 \tag{14}
$$

This is an estimate on the signed average. There is no assertion of uniform smallness of the permanent multipoles at individual orientations.

## 6. Lower bound on exchange

Pick one channel in each fragment with a nonzero coefficient in (4), and directions where those coefficients are nonzero. Rotate the directions to $e,-e$ respectively. Choose a fixed spin unitary on the second fragment so the real part of the Hermitian product of the facing coefficients is positive. All these changes preserve the individual energies. By continuity there are open sets of the two spatial rotations, of fixed positive product measure, for which this real part stays uniformly positive also in small cones around $e,-e$.

Write $x=ze+x_\perp$, $\rho=|x_\perp|$. On

$$
 R/4<z<3R/4,\qquad \rho<R^{3/4}
$$

both directions lie in those cones for all large $R$. On this region for the chosen overlap $q$ the uniform version of (4) gives
$\operatorname{Re}q\ge c_1 e^{-\kappa(r+t)}R^{2b-2}$. On the smaller core $\rho\le\sqrt R$, $R/3\le z\le 2R/3$ we have $r+t\le R+C$ by $\sqrt{z^2+\rho^2}\le z+\rho^2/(2z)$ and its counterpart at $R-z$. The core has volume proportional to $R^2$.

Take a nonnegative smooth cutoff $\eta$ supported in $(1/4,3/4)$, equal to one on $[1/3,2/3]$, bounded by one. Use $\psi=\eta(z/R)\xi(\rho)$ with

$$
 \xi(\rho)=
 \begin{cases}
  1 & \rho\le\sqrt R,\\
  \log(R^{3/4}/\rho)/\log(R^{1/4}) & \sqrt R<\rho<R^{3/4},\\
  0 & \rho\ge R^{3/4}.
 \end{cases}
$$

Then $\operatorname{Re}\int q\psi\ge c_2s$. Also
$\int|\nabla\psi|^2\le C(R/\log R+R^{1/2})$.
The transverse integral uses $2\pi\int|\xi'|^2\rho\,d\rho=8\pi/\log R$ and the longitudinal part uses the bounding disk area divided by $R$. For the potential $V_q=q*|\,\cdot\,|^{-1}$, $-\Delta V_q=4\pi q$ and $\|\nabla V_q\|_2^2=4\pi D(q,q)$. Integration by parts and Cauchy–Schwarz give

$$
 D(q,q)\ge\frac{4\pi|\int q\psi|^2}{\int|\nabla\psi|^2}
 \ge c_3\,s^2\log R/R .
 \tag{15}
$$

These identities follow also by approximation in $L^{6/5}$ for $q$ and in the homogeneous gradient norm for the compactly supported piecewise smooth test. The test is important because simply omitting the exterior in a signed or complex Coulomb integral need not give a lower bound.

On all other orientations every exchange norm is at least zero. Keep the same spin unitary throughout the average. Equations (12), (14), (15) therefore bound the average energy difference from above by

$$
 C s^2/R-c_4s^2\log R/R,\qquad c_4>0 .
$$

For sufficiently large $R$ some orientation attains at most $-c_4s^2\log R/(2R)$ as a difference. This proves Theorem 2. With two copies of any minimizing neutral atom the positions of the two nuclei are unchanged by these rotations about their own centers. This proves (1).

### 6.1. An explicit check with two hydrogen atoms

Here is a separate quantitative test of the mechanism. For $Z=1$ even the parallel-spin determinant of the two translated exact $1s$ functions has energy at most

$$
 -1-\tfrac16 R^3 e^{-2R}\qquad(R\ge 2^{20}).
 \tag{16}
$$

This deliberately conservative distance is only a sufficient bound in this example. Let the real spatial factors be $a=\pi^{-1/2}e^{-r}$, $b_1=\pi^{-1/2}e^{-t}$, $q=ab_1$, $S=\int q$, $V_*=\int q/r$, $J=\int a^2/t$, $D_*=D(a^2,b_1^2)$ and $K_*=D(q,q)$. The two-by-two inverse Gram matrix for the one-body term and the squared wedge for the pair term give

$$
 (1-S^2)({\cal E}+1)=
 1/R-2J+D_*+2S V_*-S^2/R-K_* .
 \tag{17}
$$

In fact the one-body diagonal is $-1/2-J$, the off-diagonal $-S/2-V_*$ and the normalized pair term $(D_*-K_*)/(1-S^2)$. By the shell formula $D_*\le1/R$ and $J=1/R-(1+1/R)e^{-2R}$, the latter by integrating $4r^2e^{-2r}/\max(r,R)$. In the variables $u=r+t$, $v=r-t$, the measure $q\,dx$ after azimuthal integration is $e^{-u}(u^2-v^2)du\,dv/(4R)$ on $u\ge R$, $|v|\le R$. Integration yields
$S=e^{-R}(1+R+R^2/3)$ and $V_*=e^{-R}(1+R)$.

Use the test of §6 with longitudinal cutoff equal to one on $[0,1]$ and linear ramps down to zero of length $1/4$ at both ends. The radial cutoff is one up to $2\sqrt R$, logarithmic out to $R$, and zero beyond. Write $L_*=\log(\sqrt R/2)\ge9\log 2\ge6$, the latter by integrating the tangent to $1/x$ at $3/2$ on $[1,2]$. Since $\int\eta^2=7/6$, $\int|\eta'|^2=8$ and
$\int_0^R \rho\log^2(R/\rho)\,d\rho=R^2/4$, the gradient energy is bounded by

$$
 \pi R\left(\frac{7}{3L_*}+\frac4{L_*^2}\right)\le \pi R/2 .
$$

On $R\le u\le R+6$ and $|v|\le 99R/100$, $z=R/2+uv/(2R)$ lies in $[0,R]$ and $\rho^2=(u^2-R^2)(R^2-v^2)/(4R^2)\le3R+9\le4R$. The cutoff equals one there. Replacing $u^2$ by $R^2$ and scaling $v$ from the full interval by $99/100$ gives
$\int q\psi\ge (99/100)(63/64)e^{-R}R^2/3$, since $e^6>2^6$. By (15) the coefficient of $R^3e^{-2R}$ in a lower bound for $K_*$ is $8[(99/100)(63/64)/3]^2$. An upper bound for the corresponding coefficient of all positive costs in (17) after combining electrostatics is

$$
 2(1+1/R)/R^3+2(1/3+1/R+1/R^2)(1+1/R).
$$

The difference exceeds $1/6$ already at $R=2^{20}$ and the cost bound decreases. Since $0<1-S^2\le1$ this proves (16). No hydrogen constants are used for helium.

## 7. Dissociation and helium

For every $Z$ the limit at infinity is

$$
 T_Z=\min_{m+n\le 2Z}\{A_Z(m)+A_Z(n)\}
$$

by §2.1. For a minimizing choice with the fewest electrons both atomic infima are attained, since rounding in §2.1 cannot lose electrons without contradicting minimality of the count. If the sum were below $2Z$, some atom would be positive and adding an electron would improve the sum. Thus the sum is $2Z$. Each occupied atom has a strict removal gap, again by minimality of the count. For $m=n=Z$ (1) gives an energy strictly below $T_Z$. Otherwise the two ions have charges $q,-q$ with $q\ne0$. The separated determinants give an upper bound
$T_Z-q^2/R+O(R^{-2})$.

For the last assertion one can cut off the orbitals smoothly inside balls of radius $R/4$, leaving them unchanged up to $R/8$, and reorthonormalize within each group. By §2.2 the errors in $H^1$ and internal energies are exponentially small. The groups are now disjoint, with no cross exchange. The first-order kernel remainder is bounded by $C(|x|+|y|)/R^2$ in coordinates relative to their centers, and the first absolute moments are uniformly bounded. The same construction applies to groups with multiple nuclei or no electrons.

In all cases the infimum is strictly below $T_Z$. The compactness argument in §2.1 then yields attainment, since the two nuclei cannot diverge or collide. This proves the general attainment claim without an assumption on the energetics of negative ions.

For helium we can also identify the exact limit. A normalized spatial exponential $(a^3/\pi)^{1/2}e^{-ar}$ occupied with both spins gives energy
$a^2-4a+5a/8$. For the last term use the radial probability $4a^3r^2e^{-2ar}dr$ twice with kernel $1/\max(r,t)$, splitting at $r=t$. Taking $a=27/16$ gives

$$
 E=A_2(2)\le-729/256<-5/2 .
$$

The one-body operator $-\Delta/2-2/r$ has ground energy $-2$ with multiplicity two including spin, and is at least $-1/2$ on the orthogonal complement by the hydrogenic spectrum. In an $n$-dimensional occupied space, $n=3,4$, choose $n-2$ orthonormal vectors orthogonal to this ground doublet and complete the occupied basis. Drop the nonnegative pair energies involving the chosen vectors. Thus $A_2(n)\ge E-(n-2)/2$. Since $A_2(1)=-2$ and $A_2(0)=0$,

$$
 A_2(1)+A_2(3)\ge E-5/2>2E,\qquad
 A_2(0)+A_2(4)\ge E-1>2E .
$$

Monotonicity covers any missing electrons for the minimum defining $T_2$. This proves (2).

## 8. Additional restriction for general charge lists

For a neutral list $S$ put $E(S)=E(S,\sum_{a\in S}Z_a)$. Call a neutral fragment strictly bound if its infimum is strictly below the sum for each proper partition into neutral groups, vacuously for an atom. The following test reduces the set of possible equality cases.

**Corollary.** If any proper neutral partition has sum $E(S)$, or a minimizing sequence escapes by nuclear separation, there is a proper partition into strictly bound, attained neutral groups with sum $E(S)$ having both properties below.

* Across any two groups the sets of rates of their minimizing determinants are disjoint. In particular no two groups have the same multiset of nuclear charges.
* For each group and every minimizing configuration and determinant, all permanent electric multipoles vanish, meaning $\int H\,d\mu=0$ for every homogeneous harmonic polynomial $H$ of positive degree.

**Proof.** Consider all proper nuclear partitions and integer electron counts with total at most the neutral count for which the summed infima equal $E(S)$. The hypothesis makes this set nonempty by §2.1. Maximize the number of groups and then minimize the total count. Each group attains its infimum. Indeed apply §2.1 to a minimizing sequence of that group and substitute the resulting groups and counts. Any strict improvement would contradict subadditivity for the full list, any further split contradicts maximality, and any electron loss contradicts minimality. The count therefore exhausts the electrons by the positive-ion argument. Every occupied group has a strict removal gap. Oppositely charged groups could lower the sum by §7 and the other groups could be sent to infinity. Thus all are neutral. They are strictly bound by maximality. Theorem 2 excludes any common rate since we could choose the corresponding minimizers and lower the sum.

For completeness, suppose one minimizing fragment $A$ has a first nonzero multipole of degree $\ell\ge1$. In exterior directions the potential of this signed charge has a leading term $|x|^{-\ell-1}Y(x/|x|)$ with $Y$ a nonzero real spherical harmonic. This follows by the power series of the Newton kernel, whose degree-$j$ coefficient is $|y|^j P_j(\hat x\cdot\hat y)$ times $|x|^{-j-1}$, and the spherical harmonic addition formula. Orient $A$ so $Y(e)\ne0$. The gradient of that leading term at $e$ is a nonzero vector $d$ by the radial derivative.

Consider any second minimized fragment $B$. Cut off and orthonormalize both lists as in §7. Keep $A$ fixed and rotate the whole of $B$ independently around its origin before translating that origin to $Re$. The **average unperturbed interaction is exactly zero**, since the rotated mean charge of $B$ is radial, neutral, and supported inside its ball, disjoint from $A$. Fix one such orientation with interaction at most zero. Now translate only the electrons of $B$ by $\tau d/|d|$, keeping its nuclei fixed. For the uncut isolated determinant the internal energy change is $O(\tau^2)$ uniformly in rotation. Its first derivative is zero by minimality. Kinetic and pair energies are translation invariant and the attraction potentials of its density have bounded second derivatives near all the nuclei. Indeed $H^2$ gives local Hölder continuity of the density and the Poisson equation gives interior $C^{2,\alpha}$ regularity for some $\alpha>0$. Using the cut orbitals instead changes the energy by an exponentially small amount uniformly for $|\tau|\le1$, by translation invariance of the $H^1$ norm and Hardy.

For the cut potential of $A$, uniformly for $|y|\le R/4+1$,

$$
 \nabla V_{\mu_A^{\rm cut}}(Re+y)
   =R^{-\ell-2}d+O((1+|y|)R^{-\ell-3}).
$$

To verify this, Taylor expand the gradient kernel in the source position to order $\ell$ at $Re+y$, using separation at least $R/2-1$ on the segments. Absolute moments through $\ell+1$ are bounded, cut moments differ from full moments exponentially little, and each Taylor term is harmonic in the source. Lower terms therefore contribute at most exponentially small errors. The derivative of the order-$\ell$ term varies by $O(|y|R^{-\ell-3})$ from its value at $Re$. Integrating against the translated electronic density of $B$ and using its bounded first moment, the interaction changes by
$-n_B\tau |d|R^{-\ell-2}+O(\tau R^{-\ell-3})$ for $0\le\tau\le1$, with $n_B>0$. Choose $\tau=\varepsilon R^{-\ell-2}$ for a sufficiently small fixed $\varepsilon>0$. This gain dominates the quadratic internal cost and the exponential errors, contradicting equality. This proves the corollary.

In particular one may discard all other partitions when testing for equality. If there is no partition meeting the two restrictions and the internal strict binding requirement, the neutral list is strictly bound and attains its energy by §2.1. The corollary alone gives no converse for a partition merely satisfying those restrictions. It leaves unresolved, for example, the general comparison for two different atoms with disjoint rates and no permanent multipoles. Equality with a dissociation threshold would not by itself exclude a coexisting finite minimizer.

## 9. An arithmetic criterion for general charge lists

We give a second, effective formulation to make the scope of the general result precise. It is independent of the sharp tail lemma. The inputs to each finite test are integers. The criterion for attainment has an unbounded universal quantifier, so it does not promise a terminating decision. Strict binding, on the other hand, admits a finite certificate whenever true.

**Theorem 3.** From any charge list $S$ one can construct rational closed intervals $I_L(S)$ and $I_{M,L}(S)$ by finite computations, for integers $L\ge1$, $M\ge |S|$. They have lengths tending to zero as $L\to\infty$, uniformly in $M$. The neutral list admits an equilibrium if and only if

$$
 \exists M\ge |S|\quad\forall L\ge1\quad
 I_{M,L}(S)\cap I_L(S)\ne\varnothing .
 \tag{18}
$$

It is strictly bound if and only if for some $L$,

$$
 \sup I_L(S)<\sum_{G\in\mathcal P}\inf I_L(G)
 \quad\text{for every proper partition }\mathcal P\text{ of } S.
 \tag{19}
$$

Here $|S|$ counts nuclei. We specify the finite computations and error bounds. Fix $Q=\sum_{a\in S} Z_a$, also usable as an upper bound in subproblems. For a nonempty sublist $G$ and $0\le n\le Q$, let $E_M(G,n)$ constrain the nuclei to $[-M,M]^3$, with the first at zero and $M\ge |G|$. For both this and the unconstrained infimum, test with nuclei at successive integers on an axis and send the electrons away. The upper bound is $Q^2$. For energies at most $Q^2+1$ and $S_1=\sum_i\|\nabla u_i\|^2$, Hardy gives

$$
 {\cal E}\ge S_1/2+U-2Q\sqrt{n S_1}
 \ge S_1/4+U-4Q^2 n,\qquad S_1/4+U\le6Q^3 .
$$

Thus we may require nuclear distances at least $1/(6Q^3)$ in all bounded-box problems. Infimizing sequences eventually satisfy that requirement.

**Finite electronic approximation.** Set $D=M+2L+1$. In the cube $(-D,D)^3$ use the orthonormal Dirichlet sine products with each positive index at most $DL$ and both spins, extended by zero. Let $F_{M,L}(G,n)$ minimize (3) with the preceding nuclear constraints and $P=\sum_{i=1}^n |v_i\rangle\langle v_i|$ for $n$ vectors in this space with Gram matrix at most $I$. Then

$$
 E_M(G,n)\le F_{M,L}(G,n)\le E_M(G,n)+C_Q/L,
 \qquad C_Q=3Q^2+384Q^5 .
 \tag{20}
$$

For the lower bound on $F$ use occupation rounding at fixed nuclei and monotonicity in the count. To prove the upper bound, take a near-minimizing determinant for $E_M$. Write $d$ for distance to the nearest nucleus and $\theta=(\pi/2)\min(1,\max(0,d/L-1))$. Retain $w_i=(\cos\theta)u_i$. The partition into cosine and sine raises total kinetic energy by at most $2Q/L^2$ by expanding both squared gradients and using $|\nabla\theta|\le 2/L$ almost everywhere. Discard the sine kinetic term and pay at most $Q^2/L$ in lost attraction. Pair repulsion only decreases because its pointwise integrand acquires the two squared cutoffs. The retained Gram matrix is at most $I$ and $\sum_i\|\nabla w_i\|^2\le24Q^3+4Q/L^2\le A^2=32Q^3$.

Project the retained functions orthogonally to the indicated sine modes. Their supports before projection are inside the cube. The omitted Laplacian eigenvalues exceed $L^2$ by the sine spectrum. Thus $\|v_i-w_i\|_2\le A/L$, gradients are bounded by $A$, the Gram constraint persists and kinetic energy cannot increase. Attraction changes by at most $4QA^2/L$ per orbital by Hardy. For the pair term write

$$
 W_{ij}(x,y)=w_i(x)\otimes w_j(y)-w_j(x)\otimes w_i(y).
$$

The repulsion is $\tfrac14\sum_{ij}\int |W_{ij}|^2/|x-y|$. Each $W_{ij}$ and its projected counterpart have $x$-gradient norm at most $2A$, and their difference has norm at most $4A/L$ by the product difference formula. Hardy in $x$ centered at $y$ bounds the change per ordered pair before the factor $1/4$ by $32A^2/L$. Altogether projection costs at most $12Q^2 A^2/L$, proving (20).

The finite minimum $F$ can be enclosed in a rational interval of length at most $1/L$. Here are implementation-independent details establishing effectiveness. The real and imaginary coefficients lie in $[-1,1]$ with polynomial Gram inequalities, expressible by principal minors. Nuclear repulsion is algebraic on the separated domain, using positive auxiliary distance variables. For every electronic Coulomb matrix element clip its kernel at height $1/\varepsilon$ for rational $\varepsilon>0$. The change tends effectively to zero uniformly in the nuclei. For normalized basis products one can bound it by $4\varepsilon$ times the product of the two $x$-gradient norms of the factors in the matrix element, by $1_{|x-y|<\varepsilon}/|x-y|\le\varepsilon/|x-y|^2$, Hardy and Cauchy–Schwarz. This also works for an attraction centered at a nucleus. The finitely many norms have elementary upper bounds from the sine indices.

For the clipped integrals use rational rectangular sums with an explicit Lipschitz bound. Each sine product has magnitude at most one and gradient norm pointwise at most $4L$ on the cube by the index bound. The clipped kernel is bounded by $1/\varepsilon$ and Lipschitz in the difference variable with constant $1/\varepsilon^2$. Thus the product rule supplies a computable mesh giving any prescribed uniform error by multiplying the bound by cell diameter and total volume. Evaluate the fixed sine factors and kinetic constants to rational precision by their convergent series with remainder bounds, using for instance the alternating series for $\pi/4$. The remaining clipped distances at mesh points are piecewise algebraic in the nuclei. Distribute absolute error below $1/(4L)$ over the finitely many scalar terms after expansion, using coefficient magnitudes at most one and including all prefactors. The resulting objective is semialgebraic over the rationals on a compact semialgebraic set. [Effective quantifier elimination over real closed fields](https://researchportal.bath.ac.uk/en/publications/effective-quantifier-elimination-over-real-closed-fields/) permits rational bisection of its minimum to width $1/(2L)$, first doubling the bracket if needed. Enlarge by $1/(4L)$ on both sides. Together with (20), extending the lower end further by $C_Q/L$ gives the promised $I_{M,L}$ at the neutral count, and intervals for the auxiliary counts as well.

**Removing the nuclear box.** Minimize the sum of $E_{5|S|L}(G,n_G)$ over all partitions of $S$, including the one-group partition, and nonnegative integer counts with $\sum n_G\le Q$. Call this minimum $J_L$. Then

$$
 J_L-3Q^2/L\le E(S)\le J_L .
 \tag{21}
$$

The upper bound is separation. For the lower bound connect nuclei at distances at most $5L$ and use connected components as groups. Each lies, after translation, in the specified box. Their $2L$ neighborhoods are disjoint. Use the cosine cutoff above for distance to each group, together with the sine for distance to the union. These form a squared partition of unity with summed squared gradients at most $4/L^2$ almost everywhere. Retain the group kernels separately. Kinetic cost is at most $2Q/L^2$. For each nucleus, any lost attraction comes from distances at least $L$, so costs total at most $Q^2/L$. Discard cross nuclear repulsion and use the pointwise nonnegative pair integrand as before. The retained contractions have total trace at most $Q$, so joint rounding by §2.1 yields integer allocations with no increase. This proves (21).

Form intervals for $J_L$ by summing the corresponding group intervals and taking minima of the lower and upper endpoints separately. Decrease the lower endpoint by $3Q^2/L$ for $I_L$. Its width is at most $(|S|(1+C_Q)+3Q^2)/L$. All tests are now finite rational comparisons. Equation (19) follows by shrinking widths and finiteness of the partitions. For (18) the all-$L$ intersection condition for a fixed $M$ is exactly equality of the boxed and unboxed energies. A boxed neutral minimum exists by §2.1 and the collision bound. Conversely any finite minimizer fits in some translated box. This proves Theorem 3, including possible attainment at threshold. The construction is intended for computability, with no practical complexity claim.

## 10. Relation to prior results and verification

The [2004 discussion, pp. 477–478](https://link.springer.com/content/pdf/10.1007/s00023-004-0176-6.pdf) and [2019 discussion before Theorem 1.3](https://arxiv.org/pdf/1812.11754#page=3) describe the difficulty for Hartree–Fock. No step here assumes the planar assertion in the [Part III abstract](https://www.osti.gov/biblio/6215122) or extends the [Part IV Hartree result](https://www.osti.gov/biblio/5637592) by analogy. A logarithm in a related exchange calculation has precedent in [the hydrogen Heitler–London splitting, Eq. (5)](https://arxiv.org/pdf/2001.04111#page=2). That formula concerns a different comparison. Here the lower bound (15) is proved directly for complex many-orbital overlap densities and the energy comparison is with unrestricted fragment infima.

The analytic inputs used as standard results include the Sobolev and compact embedding theorems, Hardy's inequality, interior elliptic regularity including the analyticity input specified in §2, Newton's formula, the spherical harmonic addition formula, and the hydrogenic spectrum for the exact helium limit. Theorem 3 also uses the elementary Dirichlet cube spectrum and effective real quantifier elimination. The sharp tail lemma, the cancellation and the exchange estimate are proved above. No numerical atomic eigenvalue, uniqueness, spatial symmetry, spin restriction, or fitted potential is used.

The accompanying `verify_all.py` checks finite algebraic parts of the argument in exact arithmetic. It does not certify the analytic estimates by formal proof, implement the §9 search or compute a separation threshold for helium. In particular the quantifiers in the tail lemma and the uniformity of the large-distance bounds require mathematical review.

