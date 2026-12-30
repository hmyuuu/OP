# A uniformity theorem and a finite-momentum counterexample for bilayer rung pairing

**PC-011142 · Partial Result · Theory**

## 1. Question and precise claims

Can electrostatic layer splitting favor a spatially oscillating superconducting gap in a two-orbital nickelate model? We treat the static pairing-only mean-field problem. The main distinction is between local and global momentum selection. In one example the normal-state susceptibility has a strict local maximum at zero momentum, yet a real standing wave has lower grand potential than **every** spatially uniform gap, even a large one.

We use the [high-pressure four-band parametrization, Table I and Eq. (2)](https://arxiv.org/pdf/2305.15564) as the normal Hamiltonian at $r=1,V=0$. The [displacement-field proposal](https://arxiv.org/abs/2512.15023) motivates the local interlayer singlet on the planar orbital. Its effective one-orbital calculation does not supply the multisheet susceptibilities or free-energy bounds below. [Ladder correlations](https://arxiv.org/abs/2602.04945) concern a different geometry. [Two-orbital cluster calculations](https://arxiv.org/abs/2506.07741) also motivate allowing pairing on the axial orbital in our mirror theorem. We do not derive the attraction from the microscopic Coulomb interaction.

### Hamiltonian

Use unit lattice constant, $k_B=1$, real spin-independent hoppings, no magnetic field, no spin-orbit term, no pre-existing density waves, no disorder, and two layers per square-lattice cell. Write $x=d_{x^2-y^2}, z=d_{3z^2-r^2}$, order the basis $x_1,x_2,z_1,z_2$, and let $X,Z$ be the real off-diagonal and diagonal Pauli matrices on the layers. With $p=\cos k_x,\ b=\cos k_y$, the one-spin Hamiltonian is

$$
h(k)=\begin{pmatrix}
 e_x I+.005 X+VZ & r(p-b)(.478 I-.068 X)\\
 r(p-b)(.478 I-.068 X)&e_z I-.635 X+VZ
\end{pmatrix},
$$

$$
e_x=.776-.966(p+b)+.276pb-\mu,\qquad
e_z=.409-.220(p+b)-.068pb-\mu.
$$

All decimals in the definitions are exact. $2V$ is the layer energy difference. $r$ rescales **both** mixed-orbital hoppings only. At $r=1$ the original fit uses eV. The model parameters $T=.020,V=.120$ would be 20 and 120 meV in that convention. Under an assumed common energy narrowing by a factor $s$, multiply every energy including $V,T,\Delta$ by $s$ and divide inverse couplings and susceptibilities by $s$. For example $s=1/4$ gives 5 meV and 30 meV. This exact change of scale supplies no evidence for such a renormalization. In particular $r=.35$ is a substantial additional deformation, with no asserted experimental calibration.

The gap couples opposite spins, with symmetric orbital-layer matrix
$D_R=\operatorname{diag}(\Delta_x(R) X,\Delta_z(R) X)$ in cell $R$. We vary complex periodic gaps of arbitrary supercell. No other mean fields are varied. The chemical potential is held fixed.

### Conclusions

1. **Mirror theorem.** At $V=0$ any periodic gap can be replaced by uniform nonnegative gaps of the same respective root mean squares without increasing the free energy, at every $T>0$, for arbitrary $r,\mu$ and cooperative costs specified below. Spatial variation costs strictly for the hoppings above. This is a nonlinear statement.
2. **Biased published hoppings.** At $(T,V,\mu)=(.020,.120,0)$ with only $\Delta_x$ active and $r=1$, zero is the unique global maximizer of the linear pair response on the continuous Brillouin torus. Write $u=\max(|q_x|,|q_y|)$ in $[-\pi,\pi]^2$. Then
   $$
   \chi(0)-\chi(q)\ \ge\
   \begin{cases}
   3.73\,u^2 & u\le .04,\\
   .0056 & u>.04 .
   \end{cases}
   $$
   This conclusion concerns continuous instability of the normal state. It leaves first-order transitions at this bias undecided.
3. **Biased reduced hybridization.** Keep $T,V,\mu$ and the same gap channel, set $r=.35$, and put $Q=(\pi/10,0)$. The coefficient of $|q|^2$ in $\chi(0)-\chi(q)$ is between .27 and .35. Nevertheless $\chi(Q)>.937$ while $\chi(0)<.888$. More strongly, for every inverse cost coefficient $\lambda\in[.925,.935]$ the gap $\Delta_x(R)=\cos(Q\cdot R)/5000$ beats the normal state and every uniform gap. The latter free-energy conclusion persists for real translation-invariant spin-independent hopping perturbations preserving $h(-k)=h(k)=h(k)^T$ with $\sup_k\|\delta h(k)\|\le .000002$. A sign-changing stationary solution with nodes exists in a period-20 cell at the unperturbed point. We do not identify the unrestricted minimizing texture.

The certified normal electron counts per Ni including both spins are $(1.493,1.509)$ and $(1.309,1.326)$ respectively. This is a comparison at fixed $\mu$, **not** fixed filling. Neither accessibility of the deformed band structure nor a PDW in an actual sample follows.

## 2. Functional and normalization

Take a supercell of $m$ primitive cells. Angle brackets denote the normalized integral over its Bloch zone or, for primitive quantities, the original zone. A cell average in real space is denoted by an overbar. The matrices below use the supercell and a single particle-up, hole-down Nambu block, with real-space hopping real symmetric. The hole kinetic operator in the same Bloch fiber is $-h$ since $h(-k)^T=h(k)$. Write

$$
\mathcal H_D=\begin{pmatrix}h&D\\D^\dagger&-h\end{pmatrix},
\quad G=(i\omega-h)^{-1},\quad \omega=\omega_n=(2n+1)\pi T,\quad n\ge0.
$$

The grand potential difference per primitive cell **divided by two** is defined by

$$
F(D)=\overline{\Delta^\dagger \Lambda\Delta}
-\frac Tm\sum_{n\ge0}\left\langle\log\left|\det(I+G D G^\dagger D^\dagger)\right|\right\rangle . \tag{1}
$$

Here $\Lambda$ is real symmetric positive definite on the active orbitals. In the one-channel case its entry is $\lambda$. This definition fixes every coupling factor. For a pairing-only decoupling with physical quadratic cost $2\Delta^\dagger\Lambda\Delta$, the fermion term follows by taking the determinant ratio of $i\omega-\mathcal H_D$ and $i\omega-\mathcal H_0$ via a block Schur complement. Combining frequencies of opposite signs gives the modulus and a factor two canceled by the stated division. Equivalently, the independent Nambu block contributes $-T\operatorname{Tr}\log(2\cosh(\mathcal H_D/(2T)))$ before division up to gap-independent terms, by the Euler product $\cosh y=\prod_{n\ge0}(1+4y^2/((2n+1)^2\pi^2))$. All determinants in (1) are nonzero by Hermiticity of $\mathcal H_D$. The high-frequency summands are $O(\omega^{-2})$ on bounded sets with the same convergence for gap derivatives used below. For fixed period the spectral formula, eigenvalue perturbation bound and bounded slope of $\log\cosh$ give at most linear growth of the electronic gain with gap size. Thus $F$ is smooth and coercive.

## 3. Nonlinear mirror theorem

Allow any real translation-invariant symmetric hopping commuting with the cellwise layer exchange $\mathcal M=I_{\rm orb}\otimes X$. Assume $\Lambda_{xz}\le0$ if both channels are active. Since $D=D_0\mathcal M$ with $D_0$ diagonal and $\mathcal M$ commuting with $G^\dagger$, both exchange matrices cancel in (1). Set $d_a=(\overline{|\Delta_a|^2})^{1/2}$ and omit indices with $d_a=0$ by compressing $G$ to the active support in the determinant expansion. Write $d$ for the repeated positive diagonal, $U=D_0/d$ on this support and $A=\sqrt d\, G\sqrt d$. By cyclicity the determinant becomes $\det(I+A U A^\dagger U^\dagger)$.

For subsets $I,J$ of equal cardinality, put $U_I=\prod_{i\in I} U_{ii}$. Expansion into principal minors and Cauchy–Binet give

$$
\det(I+A U A^\dagger U^\dagger)=
\sum_{I,J}|\det A_{I,J}|^2 U_J\overline{U_I}.
$$

Applying Cauchy–Schwarz with these nonnegative weights bounds its modulus by
$$
\big[\det(I+A |U|^2 A^\dagger)\det(I+A^\dagger |U|^2 A)\big]^{1/2}.
$$

Each log determinant is concave in $|U|^2$ by concavity of log determinant on positive matrices (second variation $-\operatorname{Tr}(B^{-1}E B^{-1}E)$). Primitive translations act unitarily within each supercell Bloch fiber, including phases at the boundary. They commute with $A$ and permute the diagonal entries within each orbital and layer. Averaging translated $|U|^2$ gives the identity. Jensen's inequality therefore bounds the log modulus above by $\log\det(I+AA^\dagger)$, attained by $\Delta_a=d_a$. The interaction cost cannot rise by real-part Cauchy–Schwarz and the sign of $\Lambda_{xz}$. This proves the comparison.

At large frequency the compressed $G$ has leading term $I/(i\omega)$, hence is invertible. Strict concavity forces spatially constant magnitudes for equality. For phases, equality in the weighted inequality forces $U_I=U_J$ whenever a minor is nonzero, since the empty minor fixes the proportionality. In particular an active hopping edge gives such a singleton pair at large frequency by the term $h/(i\omega)^2$ of $G$. One may enlarge the cell by repeating the pattern to avoid any coincident boundary edges, which leaves the normalized integral unchanged by zone folding. The axial and planar nearest-neighbor hoppings separately connect all cells of their respective layers. Thus each nonzero orbital has spatially constant phase. No relative-phase uniqueness is needed. The proof includes hybridization, arbitrary gap amplitudes and complex superpositions. A layer potential spoils the commutation step.

## 4. The biased one-channel functional

Let $g=g_n(k)$ be the $x,x$ layer block of the full $G$, with entries $g_{11},g_{22},g_{12}=g_{21}$. Define

$$
B(g,h)=\tfrac12\operatorname{Re}\operatorname{Tr}(gXh^\dagger X),\qquad
\chi(q)=2T\sum_{n\ge0}\langle B(g(k),g(k+q))\rangle. \tag{2}
$$

Here the second argument of $B$ is another two-by-two matrix. Expanding (1) to first order in its quadratic matrix product and using Fourier orthogonality gives $\sum_q(\lambda-\chi(q))|\Delta_q|^2$ with the Fourier convention $\sum|\Delta_q|^2=\overline{|\Delta_x|^2}$. Evenness under component reflections and interchange of axes follows from $h$ (interchange conjugates by an orbital sign). Differentiating twice and integrating by parts gives
$$
\chi(0)-\chi(q)=c|q|^2+O(|q|^4),\qquad
c=T\sum_{n\ge0}\langle B(\partial_{k_x} g,\partial_{k_x} g)\rangle . \tag{3}
$$

For constant gap with squared magnitude $t$, the compressed determinant is $1+2At+Dt^2$, where in this section $A=B(g,g)$ and $D=|\det g|^2$. It is real, equals one at zero and cannot vanish. Write the fermion gain as $S(t)$. Then

$$
F_{\rm unif}=\lambda t-S(t),\qquad
S'(t)=T\sum_{n\ge0}\left\langle\frac{2A+2Dt}{1+2At+Dt^2}\right\rangle . \tag{4}
$$

The particle count per Ni is
$$
\nu=2+2T\sum_{n\ge0}\langle\operatorname{Re}\operatorname{Tr}G\rangle. \tag{5}
$$
Indeed each one-spin eigenvalue $E$ contributes $1/2-2T\sum E/(\omega^2+E^2)$ by logarithmic differentiation of the cosh product. Spin degeneracy cancels the two Ni per primitive cell.

The numerical certificates proved below give

| $r$ | $\nu$ | $\chi(0)$ | $\chi(Q)$ | $c$ | uniform slope |
|---|---|---|---|---|---|
| 1 | (1.493, 1.509) | (.867, .871) | below $\chi(0)$ | positive | unused |
| .35 | (1.309, 1.326) | (.884, .888) | (.937, .941) | (.27, .35) | $\sup_{t\ge0}S'(t)<.923$ |

In particular moving out along a small momentum initially lowers the response in the second case. Checking only gradient stiffness would miss the larger finite-momentum response.

## 5. Nonlinear consequence and a stationary modulated solution

We first record two useful derivative bounds. For the uniform real amplitude $d=\sqrt t$, let $R_d=(i\omega-\mathcal H_d)^{-1}$ and $P_0=\partial_d\mathcal H_d$, of norm one and rank four per primitive cell. The second $d$ derivative of the log determinant ratio is $-\operatorname{Tr}(R_dP_0 R_dP_0)$, taking the real part on the real axis. By evenness in $d$, the $t$ derivative is one half the average of this expression along $[0,d]$ including its continuous limit at zero. It is bounded by $2/\omega^2$ for every $t$. Changing $h$ by at most $\epsilon$ in operator norm changes $R_d$ by at most $\epsilon/\omega^2$ by the resolvent identity. It follows that both $S'(t)$ and $\chi(Q)$ change by at most $4T\epsilon\sum_{n\ge0}\omega^{-3}$, the latter directly by (2). This is below .0007 for $\epsilon=.000002$. Thus (4) and $S(0)=0$ give $F_{\rm unif}\ge0$ for the whole stated interval of $\lambda$.

Take $\Delta_x(R)=a\cos(Q\cdot R)$ with $a=1/5000$. In (1) the matrix added to the identity has rank at most $2m$ and norm at most $a^2/\omega^2$. The log series beyond the linear trace is bounded after normalization by
$$
T a^4\sum_{n\ge0}\frac{\omega^{-4}}{1-a^2/\omega_0^2}<.00006\,a^2 .
$$
Consequently
$$
F_{\rm trial}\le \tfrac12 a^2(.935-.937+.0007)+.00006\,a^2<-a^2/2000 .
$$
The amplitude modulates, with nodes, and the two Fourier modes carry opposite momenta. This comparison excludes a possible uniform minimum reached by a first-order jump. It does not assume a stable quartic expansion near the transition.

At the unperturbed point, minimize (1) over real, $y$-independent, 20-periodic sequences $d_j$ with $d_{-j}=d_j$ and $d_{j+10}=-d_j$. The trial belongs to this closed subspace, so coercivity gives a nonzero minimizer of negative energy. It has $d_5=d_{15}=0$ and changes sign. It is stationary even for unrestricted complex variations in the cell. Indeed reflection, translation by ten combined with global sign reversal, and conjugation preserve (1) and generate a finite group acting orthogonally on the real vector space of complex gaps. Conjugation invariance follows from real hopping and pairing matrices in real space, with Bloch momentum reversed. At a fixed point the gradient is fixed, so its vanishing within the common fixed subspace implies vanishing throughout. Repetition in larger compatible cells gives stationarity there by averaging variations over translations by the original cell, using zone folding. This argument establishes a self-consistent modulated stationary point, with no claim of stability to symmetry-breaking perturbations, fundamental period exactly 20, or a particular global ordering wavevector. A global minimizer in the full complex 20-by-1 cell also exists and must be nonuniform, but its modulus need not have nodes.

## 6. How the continuum integrals are certified

The numerical part is a finite integer/rational proof implemented by [verify_all.py](verify_all.py). All matrix norms below are spectral. We give the error arguments to specify exactly what its finite comparisons imply.

### 6.1 Analytic strips and frequency tails

The row-sum bound gives $\|h\|\le H=4.25$. The coefficient matrix of either cosine has norm at most $L=1.5$ for $r=1$ and $L_r=1.29$ for $r=.35$. On the two orbital norms it is dominated by
$$
\begin{pmatrix}1.242&.546 r\\ .546 r&.288\end{pmatrix},
$$
whose upper bounds are checked by the two-by-two determinant test. Use $L$ for either case when convenient. On shifting one momentum coordinate by imaginary part at most $\alpha$, the perturbation norm is at most $L_r\sinh\alpha$ (use $L_1=L$). The scalar cosine changes by at most $\sinh\alpha$. Thus the analytically continued Green functions, including Nambu resolvents with any real uniform gap, have norm at most $1/d$ for $0<d\le\omega-L_r\sinh\alpha$, by the inverse perturbation estimate. Conjugates in real-axis products are continued with the opposite frequency and appropriate transpose, or by reflection conjugation. No modulus is continued as a holomorphic operation.

For a periodic integrand bounded in each such one-coordinate strip by $M_0$, the error of the normalized $N\times N$ rectangular rule is at most
$$
M_0\,4s/(1-s),\qquad s\ge e^{-\alpha N},\quad s<1. \tag{6}
$$
Indeed, in one dimension shifting the Fourier integral gives coefficient bound $M_0e^{-\alpha |j|}$. The grid keeps nonzero multiples of $N$ as error. Sum this geometric series and telescope the two coordinate averages. Only one coordinate at a time is complex. For (2), (4), (5) the respective bounds per term including $T$ are $2T/d^2,\ 2T/d^2,\ 8T/d$. For (4) use the averaged second derivative in §5, independent of $t$. For (3) use $2T(2L)^2/d^4$ for $n<16$, since the differentiated $h$ has norm at most $L\cosh\alpha\le 2L$ there, also when the other coordinate is shifted. The factor two in this last integrand budget is slack.

The function **strip** takes $\alpha=\min(.0375(2n+1),.75)$ for the full hoppings and $\min(.045(2n+1),.75)$ for the reduced ones when $n<16$. Thereafter it takes $1,1.25,1.5$ starting at $n=16,24,40$ respectively. It bounds $\sinh\alpha$ above by its series through degree 19 plus one hundredth of the last term, sufficient by consecutive-term ratios for $\alpha\le1.5$. The reciprocal of the degree-80 positive exponential sum at $\alpha N$ bounds $s$ from above in the sense that it is a valid choice for $s$. Rounding is outward. At $r=.35$ the size for $n<16$ is $20\lceil29/(2n+1)\rceil$, a multiple of 20 so that both shifts $\pm Q$ are exact grid shifts. At $r=1$ the sizes are given in §7. For both, $N=20$ at $16\le n<128$. Folded sampling uses reflection in each axis and, for invariant integrands, interchange of axes. The shifted response averages the two shifts before folding. The derivative calculation averages the two axes.

Write $U_p(k)=\sum_{n\ge k}\omega_n^{-p}$ for $p>1$. Integration of the decreasing convex power, using the midpoint inequality for the upper bound, gives
$$
\frac{(k+1/2)^{1-p}}{(p-1)(2\pi T)^p}\le U_p(k)
\le\frac{k^{1-p}}{(p-1)(2\pi T)^p}\quad(k>0).
$$
For (2), the real part of $G$ has norm at most $H/\omega^2$, and its imaginary part has norm at most $1/\omega$ and differs from $-I/\omega$ by at most $H^2/\omega^3$ by spectral decomposition. The same bounds hold on compression. Hence $|B(g,g')-1/\omega^2|\le 3H^2/\omega^4$ for any two momenta. For (5),
$|\operatorname{Re}\operatorname{Tr}G+\operatorname{Tr}h/\omega^2|\le4H^3/\omega^4$ and $\langle\operatorname{Tr}h\rangle=2.370$. These bound the tails starting at 128. Equation (4) needs only the upper bound $2T U_2(128)$, and the absolute tail of (3) is at most $T L^2 U_4(16)$.

### 6.2 A simultaneous bound for all uniform gaps

For each frequency and momentum grid point form $A,D$ from (4). On any interval $[l,h]$ use the degree-two Bernstein basis $(1-v)^2,2v(1-v),v^2$, where $t=(1-v)l+vh$. The paired numerator and denominator coefficients in (4) are
$$
\left(2A+D(x+y),\ 1+A(x+y)+Dxy\right),\qquad
(x,y)=(l,l),(l,h),(h,h).
$$
When the three denominators are positive the fraction is a convex combination of the three ratios. The code verifies positivity and bounds each ratio from above, using the **upper** denominator if the upper numerator is negative. For the last half-line $t=l+w$, $w\ge0$, use monomials $1,w,w^2$, with ratios given by the endpoint, $D/(A+Dl)$, and zero. Here $D>0$ since the imaginary part of $g$ is negative definite. The linear denominator is checked positive. The breakpoints are squares of
$$
(0,40,70,90,100,110,120,130,140,150,160,180,200,220,250,300,400)/1000 .
$$
The maximum of coefficient ratios is taken locally, summed over momenta and frequencies for each interval, then maximized over intervals, adding (6) and the tail. The quadrature estimate applies to the true smooth fraction at each common $t$, never to a nonsmooth maximum. This produces $S'(t)\le .922894$ simultaneously on the half-line.

### 6.3 Arithmetic of the sampled resolvents

In the following formula all entries denote ordinary complex numbers. Let $a=i\omega-e_x,\ b'=i\omega-e_z,\ J=-.005,\ K=.635$, and $u,v$ the coefficients of $I,X$ in the **negative** off-diagonal orbital block. Define
$$
\begin{aligned}
D_0&=(b')^2-V^2-K^2,\quad p_0=u^2+v^2,\quad q_0=2uv,\\
A_0&=aD_0-p_0 b'+q_0 K,\quad C_0=V(D_0+u^2-v^2),\\
E_0&=JD_0-q_0 b'+p_0 K,\\
g&=\frac{D_0(A_0 I+C_0 Z-E_0 X)}{A_0^2-C_0^2-E_0^2}.
\end{aligned}
$$
This follows by eliminating the $z$ block in $i\omega-h$. Swapping orbitals gives the axial block. The routine **green** implements these complex polynomial products as integer pairs, clearing all powers of the common scale $S_0=10^{42}$ before a single final division per output component. Independent Cramer minors check both blocks at a rational test momentum for each $r$.

Here are conservative rounding details.

* The integer bounding $\pi S_0$ is checked by Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ and alternating series. The identity also follows by tangent addition with angles in the principal range. Grid cosines use reflection to $[0,\pi/2]$ and 30 nonconstant Taylor terms. The argument error is below $2/S_0$. Each term recurrence rounds by less than $1/S_0$ and after the first term the propagation ratio is below .21. The degree-62 remainder is below $1/S_0$. Total error is below $100/S_0$.
* Input errors including frequency, hopping floors and cosine errors perturb $i\omega-h$ by less than $10^4/S_0$ in norm. This holds also for the two nearby real cosine inputs used for derivatives. Inverse norms at most $1/\omega<16$ before and after real symmetric rounding (using the rounded frequency in the latter) give component errors below $10^{-34}$ after division. Thus the floors for $A,D$ at scale $10^{18}$ are enclosed by adding and subtracting two units, even for the degree-four product with entries bounded by 16. Upper ratios are rounded upward to that same scale. For (2) and (5) a total $10^{-12}$ sampling arithmetic allowance easily covers products of entries with these errors over 128 terms.
* For (3) use $\sin^2 k_x$ times the bilinear form on the cosine derivative. A centered cosine difference at step $\eta=10^{-8}$ has operator error at most $\eta^2 L^3/\omega^4$ before rounding, by the third derivative of the affine resolvent. It is below $2.3\cdot10^{-11}$ even with rounding, while the derivative norm is below 381. The sum over the first 16 frequencies, including the sine-square factor and its rounding, has error below $10^{-7}$. Quadrature acts on the exact derivative, with the difference error added only at the real nodes.

## 7. Excluding all nonzero momenta at full hybridization

A plot or a discrete maximum does not settle this claim. We work with Fourier coefficients and separately bound the error by a constant and by a multiple of $u^2$.

### 7.1 A signed real-space expansion

Denote primitive Fourier coefficients by subscripts $R\in\mathbb Z^2$. Write $f=g_{11}, h_2=g_{22}, b_0=g_{12}$. They are even separately in each momentum component. Correlating Fourier series in (2) gives the loss
$$
\chi(0)-\chi(q)=2T\sum_{n\ge0}\sum_R
\left(\operatorname{Re}(f_R\overline{(h_2)_R})+|(b_0)_R|^2\right)
[1-\cos(R_xq_x)\cos(R_yq_y)]. \tag{7}
$$

These weights can have either sign. To bound the high-frequency negative contribution put $a_\pm=(f\pm h_2)/2$, and write $\delta$ for translation by $q$ minus the identity on functions of $k$. At each frequency the loss is
$$
T\langle|\delta a_+|^2+|\delta b_0|^2-|\delta a_-|^2\rangle .
$$
Layer reversal takes $V$ to $-V$, so $a_-$ is a diagonal entry of half the difference of two resolvents. By the resolvent identity its magnitude is bounded by $V/\omega^2$ and each directional derivative by $2VL/\omega^3$ (differentiate the two resolvent factors). Thus for $n\ge16$ the total loss is bounded below by
$$
-\min\{4TV^2 U_4(16),\ 16TV^2 L^2 u^2 U_6(16)\}.
$$

### 7.2 Folding and alias control

For $0\le n<16$ take the grid sizes
$$
(768,256,192,128,96,96,64,64,64,64,48,48,48,48,48,48).
$$
An exact normalized discrete Fourier coefficient equals the sum of all true coefficients in that residue class modulo $N$. The code uses (7) with these folded coefficients and centered representatives. Signs of Nyquist coordinates do not matter in the cosine product. We compare this procedure to the infinite series.

For each scalar entry $f$ and $r_R=\|R\|_\infty$, the strip bound and Parseval on the four shifted tori give
$$
\sum_R e^{2\alpha r_R}|f_R|^2\le 4/d^2.
$$
The maximum exponential weight at each $R$ is bounded by the sum of the four directional weights. For one product $f_R\overline{h_R}$ in (7), off-diagonal terms from folding involve $R,R+Nm$, $m\ne0$. For fixed $m$, the sum of absolute products is at most $(4/d^2)s^{\|m\|_\infty}$ by weighted Cauchy–Schwarz and the triangle inequality. The total geometric multiplier is $8s/(1-s)^2$. The loss factor for every folded representative is at most $\min(2,(N/2)^2u^2)$ since
$$
0\le1-\cos x\cos y\le\min(2,(x^2+y^2)/2).
$$

For the diagonal terms only $r_R\ge N/2$ can change their loss factor. The absolute change is at most $\min(2,r_R^2u^2)$ since both factors are nonnegative. Both $e^{-2\alpha r}$ and $r^2e^{-2\alpha r}$ are decreasing there because $\alpha N>2$. The same weighted inequality bounds this error by $(4/d^2)s\min(2,(N/2)^2u^2)$. With $s<.01$ the two multipliers together are at most $10s$. There are two products including the square in (7), hence the folding error per frequency is at most
$$
4T(4/d^2)\,10s\min(2,(N/2)^2u^2). \tag{8}
$$

### 7.3 Exact implementation of the cosine transform with bounded rounding

**dct** takes values $a_i$ on $0\le i\le m=N/2$ extended evenly around the length-$N$ circle. Let $F_j$ be the unnormalized transform. For lengths 4 and 6 the code uses the exact short formulas. Otherwise the length-$N/2$ transform of $a_i+a_{m-i}$ gives $F_{2j}$. The length-$N/2$ transform of $2\cos(2\pi i/N)(a_i-a_{m-i})$ gives $F_{2j-1}+F_{2j+1}$ by the cosine addition identity. Start with twice $F_1$ at $j=0$ and recover successive odd modes by subtraction. Applying this separately to both real components in both axes and dividing by $N^2$ gives the folded entries.

For inputs bounded by $M_1\ge1$ in ordinary units the absolute internal error of the transform divided by $N$ is at most $E_N M_1/S_0$, where
$$
E_4=E_6=0,\qquad E_N=(N/4)(2.5 E_{N/2}+210)+1 .
$$
Indeed the odd input has size at most $5M_1$ with error $\le401M_1/S_0$ by the cosine bound. Its normalized propagation through the half-length transform incurs a factor $1/2$ relative to the full length. At most $N/4$ such errors accumulate in the odd recurrence, plus the initial halving floor. The even branch is smaller. The verifier checks $E_N<10^{15}$ at every size. For the two passes one can use $M_1=17$ and $17N$, respectively, since first-pass unnormalized entries are bounded by $17N$. Normalized exact transforms have sup-to-sup norm at most one. Including initial resolvent errors and the final floor, component errors are below $10^{-24}$. Thus $N^2/10^{19}$ added to the prefactor of (8) covers the rounded products, accounting for all multiplicities. The computed weights need not have exact axis-interchange symmetry. We orient $q$ using symmetry of the true response before applying the bound.

### 7.4 A finite cover of the continuous torus

Sum the first 16 folded weights including $2T$ and multiplicities into $W_{ij}$, $i,j\ge0$ absolute indices. Coordinates other than 0 and the Nyquist coordinate have multiplicity two per axis. Choose $|q_x|=u\ge|q_y|$. Discard positive terms with $i>64$. Group remaining positive weights by $i$, splitting $j=0$ from $j>0$. Keep all negative weights.

* For $u\le1/25$, use positive terms with $1\le i\le32$. Here $\cos(iu)\ge0$ and the loss factor is at least $i^2u^2(1/2-i^2/(24\cdot625))$ by the cosine series. For negative terms use $(i^2+j^2)u^2/2$ as an upper bound on the factor.
* For $u\ge1/25$ use intervals $[k\pi/2048,(k+1)\pi/2048]$ for $26\le k<2048$ (they overlap the first region). At their centers $u_c$, the positive-factor lower bounds are $1-\cos(iu_c)-i\pi/4096$ for $j=0$ and $1-|\cos(iu_c)|-i\pi/4096$ otherwise. Subtract the cosine arithmetic allowance and clip below at zero. This follows from the unit Lipschitz constant. For the negative weights group by $\min(7,\lfloor(i^2+j^2)/64\rfloor)$. If $A_-$ is the sum of absolute weights in a group and $B_-$ their sum weighted by $i^2+j^2$, its total deduction is at most $\min(2A_-,B_-u_{\rm right}^2/2)$.

After subtracting the folding, rounding and tail errors (at most $.003944u^2$ for the first region or $.000377$ for the second), the resulting lower bounds are $3.739236u^2$ and $.005608$ respectively, rounded down. These prove the claimed strict comparison without a minimum momentum cutoff.

## 8. Scope, dependencies and checks

The only external mathematical tools used are elementary finite-dimensional spectral and determinant identities, the Euler product for cosh, elementary Taylor and integral estimates, Fourier orthogonality and Parseval, contour shifting for periodic analytic functions, and standard compactness, differentiation and convexity results. The model itself is an assumption. The certificate is for thermodynamic Bloch integrals of the stated functional. It does not replace the band fit by a finite lattice or infer a many-body phase from the susceptibility alone.

The [verifier](verify_all.py) checks the constants, rational sums and inequalities above. Its independent inverse test changes the mixed interlayer hopping sign, removes the planar interlayer hopping, reverses the axial bias, removes orbital mixing, and reverses the axial hopping between layers, one at a time. The other tests double an odd transform mode, remove a stabilizing quartic determinant term in a test bound, and undersample the first frequency. Each must be rejected for the expected reason. These tests address implementation errors. They do not formalize the analytic arguments. The unmodified stdout is in [verification_output.txt](verification_output.txt).

The distinction between a uniform local maximum and a winning finite momentum matters for model searches. Even a correct positive gradient cost can coexist with a lower-energy standing wave. Conversely, the published hopping ratios at the specified bias yield a strict linear obstruction in the planar rung channel. The proof supplies neither a map from pressure, strain or gate voltage to the deformed parameters nor competition with intralayer, interorbital, density-wave and other channels. Fluctuations, screening, and fixed-density thermodynamics are outside the calculation.

**Open experimental question.** A trial with gap proportional to $\cos(Q\cdot R)$ has signed harmonics at $\pm Q$ and squared magnitude proportional to $1+\cos(2Q\cdot R)$. A spectral peak at either wavevector alone does not identify such a gap. Even a spatially varying tunnel coupling multiplying a uniform anomalous signal can modulate a Josephson map. A test would require independent control of the tunneling matrix element and phase-sensitive pairing information alongside normal-state, charge, spin and interference controls. No such data are supplied or inferred here. No other nickel-based family is settled by this calculation.

