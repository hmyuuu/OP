# Three-phonon scattering and the signed change in the CsPbI₃ mobility exponent

**Physics Commons PC-011348 · Partial Result**

## 1. Result and scope

In a harmonic dipole model the Taylor order of an electron–phonon vertex and the number of phonon lines crossing the electron self-energy diagram are different indices. A bare cubic vertex gives both a new positive three-line rate and a signed correction to the amplitude in the one-line rate. Their distinction matters even if one knows the **entire** three-line rate as a function of energy and temperature.

The results below use a cubic CsPbI₃ linear spectrum reconstructed from public first-principles data and the mobility ratio $B=\mu_{12}/\mu_1$ from the corresponding SERTA tables. Here subscripts 1 and 12 denote linear and linear plus quadratic **bare** truncations. We prove the following conditional statements.

* **A local example with rate degeneracy.** Three cubic tensors give the same three-line spectrum, including a rate of $8.51512$ ps$^{-1}$ at 300 K and electron kinetic energy $k_BT$. Yet their changes to the fitted exponent lie respectively in $[0.1041,0.1400]$, $[0.0400,0.0525]$ and $[-0.0482,-0.0254]$. The enclosures hold for **every** nonnegative two-line rate giving the input retention at each temperature. With zero contraction and a 50% larger amplitude the direct channel alone gives $[0.0868,0.1132]$. Sections 5–7 specify the model and give the mobility bounds.
* **An all-orders test.** Two dimensionless budgets suffice. One measures amplitude changes in the first two line counts. The other measures higher-line spectral mass, with a logarithmic weight for small **net** frequency. Budgets 0.005 and 0.01 as defined in §4 imply $|\Delta\gamma|<0.05755$.
* **Why both budgets are needed.** Under the dispersive hypotheses of §8 there are symmetry-allowed finite-range cubic perturbations with arbitrarily small higher-line mass in the second budget, yet $|\Delta\gamma|>0.08$, of either sign. This holds in the long-range approximation where the internal momenta sum to zero in the dipole tensor. The limiting operation matters.

The first result uses **assumed cubic responses** for CsPbI₃. The third result is an identifiability obstruction within a class of polarization models. It gives no likelihood to any member. None of these theorems determines the actual cubic response. The comparator from the same two public curves on a common grid is $0.0787243$ to $0.0787244$.

### Sources and assumptions

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011348/) sets the question. The existing [long-range formalism](https://arxiv.org/pdf/2412.09470) already gives a general polarization Hamiltonian in Eqs. (42), (49)–(50). The [first-principles formulation](https://arxiv.org/abs/2412.09456) treats the quadratic vertex. The [CsPbI₃ calculation, v2](https://arxiv.org/pdf/2603.10954v2), especially Eqs. (4)–(12), (S15)–(S16), (S31)–(S33) and §§S2–S3, supplies the baseline approximation. The data are from the [public calculation archive](https://archive.materialscloud.org/doi/10.24435/materialscloud%3A1p-en) via the [pinned public repository](https://github.com/MHoutput/1e2ph-spectral/tree/ba2104c4d6752cde24538dbbca57f7d637df995f). Section 5 identifies each array. The general electrostatic Hamiltonian, Wick's theorem and the parabolic-band kernel are prior tools. The two-budget estimate, the worst-case treatment of the two-line rate and the two cubic constructions are the results developed here.

Assume a nondegenerate gas of electrons, one isotropic parabolic band of mass $m=0.17m_e$, a fixed high-frequency dielectric scalar $\epsilon_\infty$, harmonic Gaussian equilibrium, and weak scattering treated to second order **in the whole fluctuation potential**. Keep the electronic intraband overlap equal to one, the dipole pole only, no dynamical carrier screening and no sequential scattering. Use the self-energy relaxation-time approximation (SERTA) without a transport angular factor. Keep the electronic band and phonon model fixed when varying the response. Compute the pole residue at vanishing total momentum and extend the pole to the parabolic momentum integral over $\mathbb R^3$. Take the longitudinal limit for a lone polar leg. Ignore imaginary modes and legs below 0.1 THz as in the reference nonlinear baseline. These are model assumptions, including the formal continuation of the cubic phase over 140–500 K. No structural stability at 300 K is asserted. The supplemental full-linear benchmark near 1.16 is for holes without spin–orbit coupling (§S3). We use no experimental exponent to fix a coefficient.

External principles used are electrostatic Poisson theory, the harmonic oscillator occupation and Gaussian Wick rules, Fermi's golden rule and the SERTA formula. Mathematical tools include the spectral theorem, mixed derivative symmetry for smooth functions, Jensen's inequality, dominated convergence, and elementary calculus. We give the normalizations and the contraction, transport and numerical arguments below.

## 2. Dipole derivatives and line counts

Let $N$ primitive cells of volume $\Omega$ have periodic boundary conditions. Write the dipole per cell in units of the positive elementary charge $e$ as a length $d_R$. Use $d(Q)=N^{-1}\sum_R e^{-iQ\cdot R}d_R$. For an electron gaining momentum $\hbar Q$ the dipole contribution to the potential energy is

$$
 V_Q=\frac{i e^2}{\epsilon_0\Omega}
       \frac{Q\cdot d(Q)}{Q\cdot\epsilon_\infty Q}.
\tag{1}
$$

Indeed the charge density is $-iQ\cdot e d(Q)/\Omega$ and the electron charge is $-e$. The sign convention must be the same for all orders. Near $Q=0$ only the pole is kept. At zero total crystal momentum, if $\mathcal F$ is the total clamped-ion electric enthalpy, on a smooth insulating branch at zero applied field,

$$
 D^{(n)}_{i;a_1\ldots a_n}
 =\partial_{u_{a_1}}\cdots\partial_{u_{a_n}}\sum_R d_{R,i}
 =-\frac1e\,\partial_{\mathcal E_i}\Phi^{(n)}_{a_1\ldots a_n},
 \qquad
 \Phi^{(n)}=\partial_u^n\mathcal F .
\tag{2}
$$

This follows by differentiating $\partial_{\mathcal E_i}\mathcal F=-e\sum_R d_{R,i}$. Indices $a$ include cell, atom and Cartesian axis. Translation invariance removes a uniform translation on any leg. In (2) the required new input for $n=3$ is the **field derivative of the third-order force constants**. A field derivative of the dynamical matrix has two displacement indices. A second field derivative of that matrix still has only two. Equation (2) treats the unscreened source of the pole with screening as in (1). We exclude extra terms from a displacement-dependent screening convention.

For $\lambda=(q,\nu)$ let $A_\lambda=a_{q\nu}+a^\dagger_{-q\nu}$ and use displacement vectors $L_{a\lambda}=e^{iqR_a}e_{\kappa\alpha,\nu}(q)\sqrt{\hbar/(2M_\kappa\omega_\lambda)}$ with unit-normalized mass-weighted eigenvectors in a cell-phase convention, $L_{a,-\lambda}=L_{a\lambda}^*$. Then $u_a=N^{-1/2}\sum_\lambda L_{a\lambda}A_\lambda$. Define the symmetric length tensor

$$
 d^{(n)}_{i;\lambda_1\ldots\lambda_n}
 =N^{-1}\sum_{a_1\ldots a_n}D^{(n)}_{i;a_1\ldots a_n}
           \prod_j L_{a_j\lambda_j}
\tag{3}
$$

at $\sum q_j=0$ modulo a reciprocal vector. Equivalently sum all relative lattice translations with one cell fixed. Before taking the pole limit the momenta sum to $Q$ modulo a reciprocal vector, using the Fourier component of the source. The coefficient of the ordered product of $n$ fields is $N^{-n/2}/n!$ times

$$
 g^{(n)}=\frac{i e^2}{\epsilon_0\Omega}
               \frac{Q\cdot d^{(n)}}{Q\cdot\epsilon_\infty Q}.
\tag{4}
$$

For $n=3$ this prescribes two independent Brillouin zone (BZ) momenta, the third approaching $-q_1-q_2$. There is no restriction to three small momenta. Inversion allows odd powers of a polar variable in a polar dipole.

Let $C_\lambda=2n_\lambda+1=\coth(\hbar\omega_\lambda/(2k_BT))$. Thermal Wick ordering removes all internal pairs, using $\langle A_\lambda A_{\lambda'}\rangle=\delta_{\lambda',-\lambda} C_\lambda$ in a paired mode basis. For $r\ge1$ the remaining coefficient with $r$ open legs, in the convention (4), is

$$
 \widetilde d^{(r)}_{\boldsymbol\lambda}
 =\sum_{j\ge0}\frac{1}{2^j j!\,N^j}
 \sum_{\rho_1\ldots\rho_j}
 d^{(r+2j)}_{\boldsymbol\lambda,\rho_1,-\rho_1,\ldots,\rho_j,-\rho_j}
 \prod_{l=1}^j C_{\rho_l}.
\tag{5}
$$

There are $(r+2j)!/(r!\,2^j j!)$ choices of internal pairs. The factorial and volume powers in (4) give (5). The constant mean is subtracted. Between two thermally Wick-ordered vertices all pairs must cross, so the ranks must agree and there are $r!$ cross matchings. This is also obtained by multiplying Gaussian generating exponentials with their respective equal-time variances subtracted. Their thermal expectation is the exponential of the cross covariance, with its specified operator order. The cross covariance per mode is $(n_\lambda+1)e^{-i\omega_\lambda t}+n_\lambda e^{i\omega_\lambda t}$. This argument applies to coincident labels as well. We assume finite polynomials or absolute convergence of the contractions and convergence of the rate sums below. No convergence of a Taylor series for the real crystal is assumed.

Thus the physical one-line amplitude through cubic order uses $d^{(1)}+(2N)^{-1}\sum_\rho C_\rho d^{(3)}_{\lambda,\rho,-\rho}$. It has an interference term in its square. The independent three-line rate uses $|d^{(3)}|^2/6$. A calculation specifically of the fully crossing three-line diagram should report the latter alone. A comparison of two **bare Hamiltonian truncations** at second order in $V$ needs both. An already thermally fitted one-line amplitude should not be dressed twice. This is not a complete expansion to fixed order in displacement variance, since, for example, a quartic vertex can dress a quadratic one.

## 3. Rate kernel and mobility

Write $f=\omega/(2\pi\,10^{12}\ {\rm s}^{-1})$ in numerical THz, $\theta=h\,10^{12}\ {\rm s}^{-1}/k_B$, $x=E/(k_BT)$, and $\ell_0^2=\hbar/(4\pi\,10^{12}\ {\rm s}^{-1}m_u)$ with $m_u$ the atomic mass unit. Define a nonnegative measure on signed frequencies for each rank. For every ordered tuple with total momentum zero and every sign tuple $s_j=\pm1$, put mass

$$
 \frac{|\widehat Q\cdot\widetilde d^{(r)}|^2}
 {r!\,\ell_0^2 N^{r-1}}\,
 \prod_{j=1}^r\left(n_j+\frac{1+s_j}{2}\right)
 \quad\text{at}\quad F=\sum_j s_j f_j .
\tag{6}
$$

The external sum over transferred momentum has absorbed one power of $N$. In the continuum the remaining $r-1$ momenta have normalized BZ measures. Cubic symmetry makes the projected spectrum isotropic under the pole approximation used here. Positive $F$ means electron energy loss. Reversing the signs yields the detailed balance ratio $\exp(\theta F/T)$. Net zero transfer requires special care below.

For $F>0$ set $y=\theta F/T$ and let $L,H$ be the masses at $-F,+F$. Define $K$ by summing (or integrating)

$$
 L\,\operatorname{asinh}\sqrt{x/y}
 + H\,\operatorname{acosh}\sqrt{\max(1,x/y)}.
\tag{7}
$$

With $G_0^2=(e^2/(\epsilon_0\epsilon_\infty\Omega))^2\ell_0^2$, the rate and mobility in SI are

$$
 \Gamma(x)=c_T K(x)/\sqrt{x},\qquad
 c_T=\frac{\Omega G_0^2}{2\pi\hbar^2}\sqrt{\frac{2m}{k_BT}},
 \qquad
 \mu=\frac{4e}{3m\sqrt\pi\,c_T}
       \int_0^\infty\frac{x^2 e^{-x}}{K(x)}\,dx .
\tag{8}
$$

For the rate, golden rule supplies $(2\pi/\hbar)\Omega/(2\pi)^3$ times $G_0^2$ and the final-state integral. With $A=\hbar^2/(2m)$, $p=|k+Q|$, the radial delta gives $p/(2A)$ when accessible. The angular integral of $1/|p-k|^2$ over final directions is $2\pi\log((p+k)/|p-k|)/(pk)$, with $p,k$ here magnitudes. The log is twice the appropriate function in (7). For the mobility, the Maxwell energy density is $2\sqrt{x}e^{-x}/\sqrt\pi$, the mean velocity component squared is $2k_BT x/(3m)$ and the derivative of the distribution gives $1/(k_BT)$. Substitution gives (8).

At fixed $x>0$, either function in (7) is $\frac12\log(1/y)+O_x(1)$ near zero. Even a leg cutoff does not exclude an arbitrarily small **difference** frequency. An atom at zero gives a divergent unscreened SERTA pole integral. For finite total mass, finiteness of the logarithmic moment at zero is necessary and sufficient for finite $K(x)$ at each such $x$. This follows by the two-sided asymptotic and boundedness away from zero. A linewidth, finite momentum correction or transport factor could change that statement.


## 4. What integrated mobility tables can certify

Use the probability law $P_1(dx)=w(x)\,dx/I_1$, with $w=x^2e^{-x}/K_1$ and $I_1=\int w$. At each temperature let

$$
 U=\Gamma_1/(\Gamma_1+\Gamma_2),\qquad 0\le U\le1,\qquad
 \mathbb E_1 U=B=\mu_{12}/\mu_1 .
$$

Here $\Gamma_2$ is the bare quadratic two-line rate. We deliberately relax its detailed shape to any measurable nonnegative rate satisfying this one constraint. For added change $h_x\Gamma_1$ including any interference, with $h_x>-1$, the new mobility relative to the old one is exactly

$$
 R=\frac{\mu_{\rm new}}{\mu_{12}}
   =\frac{1}{B}\mathbb E_1\frac{U}{1+h_x U}.
\tag{9}
$$

For an unweighted least-squares fit with intercept of $\log\mu$ on $\log T$, put $l_i=\log T_i$, $c_i=(l_i-\bar l)/\sum_j(l_j-\bar l)^2$. Then $\Delta\gamma=-\sum_i c_i\log R_i$. The positive coefficients sum to $P_+<1.168048$ on the grid of `140,150,...,500` K. Thus a common interval $a\le\log R_i\le b$ gives $|\Delta\gamma|\le P_+(b-a)$ even for unrelated changes at different temperatures.

**Two-budget theorem.** At each temperature suppose the thermally dressed amplitudes of ranks 1 and 2 differ from the bare ones by at most $\epsilon<1$ in relative norm at every $x>0$. The norm is the square root of (6)–(7) summed on those two ranks, applied to the **difference of amplitudes**, with the same modes, occupation and kinematic factors. A sufficient condition is the corresponding pointwise relative bound per projected vertex. Write $M_1$ for the total mass in (6) for the bare linear vertex, $dS_+$ for the combined measure of ranks $r\ge3$, and assume

$$
 J_T=\int \big(1+\log^+(T/(\theta |F|))\big)\,dS_+(F)\le q M_1.
\tag{10}
$$

No common sign assumption on Taylor coefficients enters. In the numerical baseline below,

$$
 \frac{1}{(1+\epsilon)^2+3q}\le R\le \frac{1}{(1-\epsilon)^2}.
\tag{11}
$$

To prove this, the triangle and reverse triangle inequalities bound the dressed low-rank rate divided by $\Gamma_{12}$ between $(1\pm\epsilon)^2$. For $y\ge1$, (7)'s functions are at most $\sqrt x$. For $y<1$, $\operatorname{asinh}\sqrt{x/y}\le\operatorname{asinh}\sqrt{x}+\frac12\log(1/y)$ by the logarithm formula, and this also bounds the emission function. Hence $K_+\le (1+\sqrt x)J_T$. Put $D=K_+/K_1$. The positive baseline mobility law is $P_{12}=U P_1/B$. Consequently

$$
 \mathbb E_{12}[UD]\le\frac{\mathbb E_1 D}{B}\le q\,\mathcal C_T,\qquad
 \mathcal C_T=\frac{M_1}{B I_1}
        \int_0^\infty\frac{x^2e^{-x}(1+\sqrt x)}{K_1^2}\,dx .
\tag{12}
$$

Under $P_{12}$, $R$ averages the reciprocal of the new rate divided by $\Gamma_{12}$. Apply Jensen's inequality to that reciprocal for the lower bound and drop the positive higher ranks for the upper bound. The interval computation in Section 9 proves $\max_T\mathcal C_T<2.983$. This proves (11). In particular $\epsilon=0.005,\ q=0.01$ give the claimed $0.05755$ fit bound. At 300 K the same test places $R$ between $1/1.040025$ and $1/0.990025$. This test is sufficient, potentially conservative. There is no evidence here that these budgets hold for the crystal.

## 5. Reconstructing the inputs

The calculation uses the following files at commit `ba2104c4d6752cde24538dbbca57f7d637df995f`. The verifier embeds just the numerical inputs it needs, in text form.

* [Zero-field modes](https://github.com/MHoutput/1e2ph-spectral/blob/ba2104c4d6752cde24538dbbca57f7d637df995f/data/CsPbI3/CsPbI3_a6.276_EDIFF1e-08_disp0.005_E0.0z_super222.yaml). Use the first wave vector, $\Gamma$, frequencies and real $z$ components of modes 4–15 in atom order Cs, Pb, $I_x,I_y,I_z$. Here $I_i$ lies on the Pb–I bond along $i$. The cubic cell has side 6.276 Å, with masses $(132.905452,207.2,126.904470,126.904470,126.904470)m_u$.
* [Born tensors](https://github.com/MHoutput/1e2ph-spectral/blob/ba2104c4d6752cde24538dbbca57f7d637df995f/data/CsPbI3/BORN_CsPbI3_a6.276_EDIFF1e-08_disp0.005.txt). Use $\epsilon_\infty=5.964064$ and $Z_{zz}=(1.37817,4.84271,-0.77119,-0.77119,-4.67850)$. The sum is zero.
* [Electronic mobility table](https://github.com/MHoutput/1e2ph-spectral/blob/ba2104c4d6752cde24538dbbca57f7d637df995f/results/CsPbI3/super222_cutoff01/mobility_info.npz) and [array definitions](https://github.com/MHoutput/1e2ph-spectral/blob/ba2104c4d6752cde24538dbbca57f7d637df995f/mobility_plots.py). Take `mus[130::10]` and `mus2[13:]` from `Ts` and `Ts2` starting at 140 K. Include a half-unit last-place interval after rounding to eight decimals. The raw arrays are for electrons in cm²/(V s), before the plot's constant electron-plus-hole multiplier. We fit both on the 37 common temperatures. The original linear fit has a denser grid. No claim of unrounded identity of slopes is needed.

For each degenerate triplet of frequency $f_j$ use $p_j^2=\sum_{\nu\in j}|\sum_\kappa Z_{\kappa,zz} e_{\kappa z,\nu}/\sqrt{M_\kappa/m_u}|^2$. Squared polarities are numerical in inverse atomic mass units. Mode group 7–9 at $s=0.4027877691$ THz is silent to the stated precision. The three remaining groups give the transverse data. To reconstruct the longitudinal data, a long-wavelength longitudinal displacement creates a restoring field $-P_\parallel/(\epsilon_0\epsilon_\infty)$ by Gauss's law. In the charged direction of each triplet the squared-frequency matrix therefore becomes $\operatorname{diag}(f_j^2)+\kappa p p^\top$ with

$$
 \kappa=\frac{e^2}{\epsilon_0\epsilon_\infty\Omega m_u(2\pi\,10^{12}\ {\rm s}^{-1})^2}.
$$

Solving the eigenvector equation gives components proportional to $p_j/(f_j^2-f^2)$. Hence solve $1+\kappa\sum_j p_j^2/(f_j^2-f^2)=0$ between consecutive poles and above the last. The function increases strictly for positive $f$ between poles. Normalization gives the new squared polarity $1/[\kappa^2\sum_j p_j^2/(f_j^2-f^2)^2]$. The following rounded values **define** the subsequent reduced model.

| TO frequency (THz) | TO $p^2$ | LO frequency (THz) | LO $p^2$ |
|---:|---:|---:|---:|
|0.2640983126|0.03274933329|0.5640974693|0.00153457504|
|0.7962454209|0.01872411840|1.0279835156|0.00761496150|
|2.6266114211|0.25785409952|3.9378500407|0.30017801466|

The linear kernel uses the LO columns, with $L=(p^2/f)n_f,\ H=(p^2/f)(n_f+1)$, $n_f=(e^{\theta f/T}-1)^{-1}$. This follows from the displacement length in (3) projected longitudinally. The SI numerical convention fixes $h=6.62607015\,10^{-34}$, $k_B=1.380649\,10^{-23}$, $e=1.602176634\,10^{-19}$, $\epsilon_0=8.8541878188\,10^{-12}$, $m_u=1.66053906892\,10^{-27}$ and $m_e=9.1093837\,10^{-31}$. All are fixed inputs, not uncertainty intervals on physical constants.

Each interval for (8) with $K_1$ contains the corresponding $\mu_1$ entry, with relative endpoint discrepancies below 0.003. We **calibrate** the normalized law $P_1$ using the LO shape, input $B$ as the exact retention within table rounding, and multiply (9) by the tabulated $\mu_{12}$ when quoting mobilities. The linear integration check does not assume or establish exact equality of the absolute numerical normalizations. This hybrid convention lets the original quadratic calculation constrain an otherwise unknown energy-dependent rate without identifying it with a constant or recomputing it on a different phonon model.

## 6. A local cubic response and its 18 sidebands

We now define an optical **model** on the simple cubic lattice. Each cell has a vector dipole length $X$ with the linear polar oscillator strengths above and an independent silent triplet $Y$. Use units Å for displacements. For nonzero crystal momentum use one longitudinal and two transverse polar directions with their respective frequencies and strengths independent of momentum magnitude. Equivalently the spectral covariance matrix of $X$ has the LO weights multiplying $\hat q\hat q^\top$ and the TO weights multiplying $I-\hat q\hat q^\top$ inside the cubic BZ, with the length scale $\ell_0^2$ and the thermal factors of (6). The lone external polar leg uses the longitudinal limit. The silent triplet has flat frequency $s$, independent components, mass $M_I$, and independent cells. At $\Gamma$ it can be represented by $Y_z=(u_{I_x,z}-u_{I_y,z})/\sqrt{2}$ and cyclic permutations. These are the silent $T_{2u}$ coordinates. The model extends them to independent local coordinates. This flat-band extension is an assumption, especially important for the lowest TO mode.

For $\{i,j,k\}=\{x,y,z\}$ take the odd part of the dipole to be

$$
 d_i=X_i\,[1+aY_i^2+c(Y_j^2+Y_k^2)] .
\tag{13}
$$

Under signed axis permutations $Y$ transforms as a vector times the permutation parity, so its squares permute as required. Equation (13) respects all cubic symmetries. The coordinates are internal, hence invariant under uniform translation. The only cubic derivatives in this basis are $\partial_{X_i}\partial_{Y_l}^2d_i=2a$ for $l=i$ or $2c$ otherwise, with permutations. For example, for a polar mode of unit direction $\xi$ and frequency $f$, and two silent modes of component $l$, the ordered tensor is

$$
 d_i^{(3)}=2a_{il}\,\xi_i\frac{\ell_0 p_f}{\sqrt f}\,
                  \frac{\hbar}{4\pi\,10^{12}\ {\rm s}^{-1}s M_I},
 \qquad a_{ii}=a,\quad a_{il}=c\quad(l\ne i).
\tag{14}
$$

All lengths here must be converted consistently with $a,c$ in Å$^{-2}$. Equation (4) now specifies the matrix element including its pole. Other allocations follow by symmetry, unequal silent components give zero. The quadratic rate is kept as the independent baseline input of Section 4.

Write $C_f=2n_f+1$, $v_T=\hbar C_s/(4\pi\,10^{12}\ {\rm s}^{-1}sM_I)$, $t=v_T/v_{300}$, and

$$
 b=(a+2c)v_{300},\qquad
 \eta^2=2(a^2+2c^2)v_{300}^2,\qquad |b|\le\sqrt{3/2}\,\eta .
\tag{15}
$$

These are the mean and variance (respectively $b,\eta^2$) of the dimensionless modulation at 300 K, using $\operatorname{Var}(Y_l^2)=2v_T^2$ with $T=300$. The bound is Cauchy–Schwarz, saturated at $a=c$. The mean modulates the full one-line amplitude by $1+bt$. The centered part gives a three-line spectrum independent of $b$ at fixed $\eta$.

To see the latter explicitly, $\langle Y_l(R,\tau)Y_m(0,0)\rangle=\delta_{lm}\delta_{R0} v_T D_s(\tau)$ with $D_s=[(n_s+1)e^{-i\omega_s\tau}+n_s e^{i\omega_s\tau}]/C_s$. The centered square has covariance $2\delta_{lm}\delta_{R0}v_T^2D_s^2$. This confines the $X$ covariance to the same cell, so one must average over **all** its wave vectors. By cubic symmetry the angular projector averages to $I/3$, giving weights $m=1/3$ for LO and $2/3$ for TO. Off-diagonal components vanish. This explains why a soft transverse mode can control this example despite the purely longitudinal linear rate. In momentum space the independent silent legs supply the balancing momentum.

For each of the six polar frequencies put $A=n_s,\ B_s=n_s+1$. Form the following three signed transfers and coefficients.

| $F$ | $P$ | $M$ |
|---|---:|---:|
|$f-2s$|$A^2$|$B_s^2$|
|$f$|$2AB_s$|$2AB_s$|
|$f+2s$|$B_s^2$|$A^2$|

Put masses $mp_f^2(n_f+1)P/(f C_s^2)$ at $F$ and $mp_f^2 n_f M/(f C_s^2)$ at $-F$. If $F<0$ the first is absorption. These are just the product of the polar covariance and $D_s^2$. They obey detailed balance and sum over signs and shifts to $mp_f^2 C_f/f$ for each polar branch. The smallest $|F|$ is $0.0093301173$ THz, which is retained. Denote the resulting kernel (7) by $K_3^*$. The direct three-line rate and the full change in (9) are

$$
 \Gamma_3=c_T\eta^2t^2 K_3^*/\sqrt x,\qquad
 h_x=2bt+b^2t^2+\eta^2t^2 K_3^*/K_1 .
\tag{16}
$$

At 300 K, $v_{300}\in[0.30698451,0.30698452]$ Å². For $\eta=0.04$ the two isotropic tensors have $a=c=\pm\eta/(\sqrt6\,v_{300})$ (magnitude $0.05319465$ Å$^{-2}$ to the displayed upper precision). A zero-trace tensor has $a=\eta/(\sqrt3\,v_{300})\simeq0.07522858$ Å$^{-2}$, $c=-a/2$. The comparison fixes the entire three-line kernel. At $x=1$ and 300 K, $\Gamma_1\in[277.714367,277.714368]$ ps$^{-1}$, $K_3^*/K_1\in[19.163395,19.163396]$, and the lowest TO triplet supplies $[0.882874,0.882875]$ of $K_3^*$. The direct rate is $[8.515120,8.515121]$ ps$^{-1}$ for all three tensors. The substantial role of the flat low TO branch cautions against assigning these numbers to the real dispersions.


## 7. Transport bounds without a guessed two-phonon lifetime

For either $\sigma=1$ or $-1$ and any scalar $\lambda$, the identity $\mathbb E_1 U=B$ gives

$$
 \sigma(R-1)\le \frac{1}{B I_1}
  \int_0^\infty w(x)\left[
  (\lambda-\sigma) B+\sup_{0\le u\le1}
   \left(\frac{\sigma u}{1+h_xu}-\lambda u\right)\right]dx .
\tag{17}
$$

This uses just a pointwise affine majorant. There is no assumption of sharp duality. For $\lambda=\sigma/(1+d)^2$, $d>-1$, the candidates are $0$, $\sigma/(1+h_x)-\lambda$, and $d^2/(|h_x|(1+d)^2)$ when $0<\sigma d<\sigma h_x$. Indeed the interior stationary point is $u=d/h_x$ and is a maximum only for $\sigma h_x>0$. The supremum decreases with $h_x$ for positive sign and increases for negative sign. One can therefore use the adverse endpoint on each integration cell. The verifier tries to find $d$ making the mean maximizing $u$ close to $B$. **Any** returned $d$ in the search range gives a valid bound. The search never substitutes an assumed $U$ for the uncertainty class.

The common-grid data give $\mu_1(300)\simeq41.73408$, $\mu_{12}(300)\simeq37.64181$ cm²/(V s), $\gamma_1\simeq0.893285$, $\gamma_{12}\simeq0.972010$. Combining (16)–(17) with the signed fit weights yields these outward bounds. The sign column is $b/(\sqrt{3/2}\,\eta)$. The mobilities are calibrated electron mobilities in cm²/(V s).

| $\eta$ | sign | $R(300)$ | $\mu_{\rm new}(300)$ | $\Delta\gamma$ | $\gamma_{\rm new}$ |
|---:|---:|---:|---:|---:|---:|
|0.04|+1|[0.8851,0.8966]|[33.31,33.75]|[0.1041,0.1400]|[1.0761,1.1121]|
|0.04|0|[0.9719,0.9758]|[36.58,36.73]|[0.0400,0.0525]|[1.0120,1.0245]|
|0.04|−1|[1.0639,1.0741]|[40.05,40.43]|[−0.0482,−0.0254]|[0.9238,0.9466]|
|0.06|0|[0.9390,0.9471]|[35.34,35.65]|[0.0868,0.1132]|[1.0589,1.0852]|
|0.10|−1|[1.0470,1.0665]|[39.41,40.15]|[0.0904,0.1283]|[1.0624,1.1003]|

The middle row of the first three also gives the **direct-channel-only** answer for all three at $\eta=0.04$. The last row illustrates that higher room-temperature mobility can coexist with a higher exponent. The inequalities distinguish a fit from a local logarithmic derivative or a rate ratio at a representative electron energy.

## 8. A dispersive obstruction to certification by the three-line rate alone

Here we drop the flat internal branches. Keep the same linear pole and retention inputs. Assume a translation-invariant cubic harmonic lattice in the thermodynamic limit. Use a vector $X_i(R)$ giving the linear dipole in the long-wavelength limit, and a silent $T_{2u}$ coordinate $Y_i(R)$. For example center on Pb and average each type of neighboring ion over symmetry-equivalent sites (two opposite bond iodines of a given orientation, eight corner Cs). Use the Born-weighted sum of those displacements and the central Pb for $X$, and the cyclic iodine differences of Section 6 with those averaged displacements for $Y$. These linear forms obey translation invariance. Mode cuts are applied symmetrically. No statistical independence between $X$ and $Y$ is required.

Assume that $V_T=\langle|Y|^2\rangle_T$ is finite and nonzero, with its positive harmonic frequency measure supported on $(0,6]$ THz. The upper bound 6 is a hypothesis for the numerical example. For each of the three ways to allocate one $X$ and two $Y$ legs assume that (6) for that product separately has finite (10) on the total-zero momentum surface with normalized continuum BZ measure. Equivalently require the corresponding squared-amplitude, Bose- and log-weighted integrands to be integrable over two independent momenta. This excludes a macroscopic exactly elastic resonance. These assumptions have examples, including the nonresonant optical model above and sufficiently small continuous changes of its frequencies that preserve the gaps to zero transfer.

For an integer $L\ge0$, put $m_L=(2L+1)^3$. With $r$ in lattice units, add only the cubic perturbation

$$
 \delta d_i(R)=\frac{b}{V_{300}}X_i(R)
       \frac1{m_L}\sum_{\|r\|_\infty\le L}|Y(R+r)|^2,\qquad b=\pm0.08 .
\tag{18}
$$

Each perturbation has finite range, cubic symmetry and zero first and second displacement derivatives at equilibrium. It can be included in the field enthalpy as $-e\mathcal E\cdot\sum_R\delta d(R)$, leaving both the zero-field energy and its phonon spectrum fixed in this effective theory. There is no claim that the electronic structure realizes such freedom.

**Contraction.** The $Y,Y$ pair gives exactly $bV_T X_i/V_{300}$. In the cross contractions the open $Y$ has momentum tending to zero. For fixed $L$, the phase factor for that leg tends to one. The matrix $\sum_r\langle X_i(R)Y_j(R+r)\rangle$ summed over the cube vanishes. Axis sign flips eliminate off-diagonal entries, and swapping the two axes other than $i$ changes the sign of $Y_i$ while preserving $X_i$. Thus the pole amplitude rescales by $1+bV_T/V_{300}$ for every $L$.

**Direct spectrum.** In a symmetrized cubic term the Fourier factor for each allocation is $W_L(q_Y+q'_Y)=W_L(-q_X)$ at total momentum zero, where $W_L(q)=m_L^{-1}\sum_r e^{iq\cdot r}$. Its magnitude is bounded by one and tends to zero away from reciprocal vectors by the finite geometric sum. The exceptional surface has measure zero in the two-momentum integral. Bound the squared sum of three contributions by three times the sum of their squares. The integrability assumption and dominated convergence give $J_T/M_1\to0$ for the entire finite temperature grid. The signs in (18) give identical direct spectra at each $L$. In the flat independent model the direct rate scales exactly as $1/m_L$, because the $Y$ pair selects coincident cells and the BZ average of $|W_L|^2\hat q\hat q^\top$ equals $I/(3m_L)$ by cubic symmetry and Fourier orthogonality. We take the pole limit for each fixed range before increasing it. This proof does not justify extending a narrow momentum feature to finite electronic transfers in a more complete theory. Neither a fixed upper range nor an electronic locality estimate is imposed.

**Numerical separation.** The harmonic variance ratio $t=V_T/V_{300}$ is a positive weighted average of $\coth(\theta f/(2T))/\coth(\theta f/600)$. Its bounds are the two endpoint values $T/300$ and the ratio at 6 THz. To see monotonicity, $d\log\coth z/d\log z=-2z/\sinh(2z)$ increases for positive $z$ because $\sinh u/u$ increases. The derivative of the log ratio with respect to log frequency therefore has fixed sign. With $h=(1+bt)^2-1$ constant in $x$, (9) without the direct term is bracketed by $1/(1+h)$ and $1/(1+Bh)$ in either order, by the chord and tangent bounds for $u/(1+hu)$. Its curvature has sign $-h$. Write $R_d$ for this dressed-only ratio.

The rate after dressing relative to the baseline is $A_x=1+hU\in[0.75,1.29]$ by the endpoint test. Adding the direct rate gives $R=\mathbb E_{12}(A_x+UD)^{-1}$. Under the probability measure $P_{12}/(A_x R_d)$, apply Jensen to $(1+UD/A_x)^{-1}$. By (12) and $R_d\ge 1/1.29$,

$$
 0\le\log R_d-\log R\le
 \log\left(1+\frac{1.29\cdot3q}{0.75^2}\right).
$$

This also proves convergence of the mobility ratios. With the same fit weights, the results are

| $b$ | limiting $R_d(300)$ | limiting $\Delta\gamma$ | $\Delta\gamma$ for any range satisfying $q\le0.001$ |
|---:|---:|---:|---:|
|+0.08|[0.8573,0.8696]|[0.0914,0.1500]|[0.0834,0.1580]|
|−0.08|[1.1608,1.1815]|[−0.1771,−0.1028]|[−0.1851,−0.0948]|

For a concrete finite example take the optical model of Section 6 with $V_T=3v_T$. The local version of (18) then has $\eta^2=2b^2/3$. Multiply the 18 sideband pairs by $(2b^2/3)t^2/m_L$ before evaluating (10). For $L=4$ the verifier gives $\max_T J_T/M_1\le0.0007576708$ for both signs. This is a $9^3$-cell averaging example. No such range estimate is assumed for the material.

More generally some finite ranges work for any positive prescribed budget on the direct term under the hypotheses of this section. Equation (18) probes a contraction on the momentum slice $(0,q,-q)$ whereas the direct rate integrates a square over $(q_1,q_2,-q_1-q_2)$. Smallness in that integral gives no uniform control of the slice in this class. This mechanism is distinct from the small net frequency issue in Section 3.

## 9. Arithmetic certificate

`verify_all.py` uses integer interval endpoints in units of $10^{-26}$ and exact rational input conversion. Bounds apply to the specified numerical model and rounded table intervals. They exclude errors of the density functional, the mode cutoff, the table generation and the model choice.

1. The verifier encloses $\pi$ by $16\arctan(1/5)-4\arctan(1/239)$ with alternating series. The identity follows by the tangent addition formula with the angle in the first quadrant. Square roots use integer square root and one upper unit. Logarithms reduce to powers of two and $\log(p/q)=2\operatorname{atanh}((p-q)/(p+q))$ for $1\le p/q\le2$. After odd power 55 the tail is bounded by $2t^{57}/(57(1-1/9))$ with $t=(p-q)/(p+q)$. Exponentials reduce by halving to $[0,1]$, sum through order 28, add at most term 28 divided by 28 for the tail, square back and use reciprocals as needed. All operations round outward. The secular roots are bracketed by opposite interval signs before unique rounding.
2. For (8), (12) and (17) use $z=xT/\theta$ from $10^{-4}$ to 400, inserting all energy thresholds and points at successive factors 1.01 rounded down in the integer scale. There are 1546 finite cells. Both functions in (7) are monotone, so endpoint values enclose each positive kernel. In each cell integrate $x^2e^{-x}$ exactly up to interval roundoff by subtracting $(x^2+2x+2)e^{-x}$ at the endpoints, then divide by the kernel interval. Enclose $K_3^*/K_1$ by positive interval division. For (12) use $1+\sqrt{x_{\rm right}}$ and the lower $K_1$. For (17) multiply the upper bracket by the upper cell mass if positive and the lower mass otherwise. Trial parameters use only integer arithmetic and are certified by the analytic supremum, independent of optimization accuracy.
3. At the first endpoint $x_0<1$ set $c_0=\sum L/\sqrt{1+y}$ on the linear spectrum. For $x\le1$, $K_1\ge c_0\sqrt x$ by $\operatorname{asinh}u\ge u/\sqrt{1+u^2}$. Thus the left mass is at most $x_0^2/c_0$ and the left integral in (12) is bounded by $x_0(1+\sqrt{x_0})/c_0^2$. At the last endpoint $X>1$ use $K_1(X)$ as a lower bound and integrate $x^2e^{-x}$ and $2x^3e^{-x}$ respectively to infinity. In (17) both tails may use 11 times their mass as an upper bound, since $h_x\ge-1/2$, $|\lambda|\le4$, $0\le B,u\le1$. The verifier uses $-1/2\le d\le2$.
4. The numerical tests check charge neutrality, the silent triplet, total oscillator strengths, detailed balance and sideband sums, linear calibration, rate and mobility bounds and fit orientation. An independent Gaussian moment recursion tests the cubic contraction and cross permutations. Eight mutated calculations must each fail their specific check. Analytic statements involving arbitrary spectra or asymptotic limits use the proofs above.

## 10. Remaining material calculation

One route to the missing data is to evaluate third-order force constants at opposite small electric fields with the same equilibrium structure, differentiate as in (2), enforce permutation and translation symmetries, Fourier transform and contract with the mass-normalized eigenvectors in (3). A lower-cost first diagnostic is the signed trace in (5). In real displacement coordinates it is half the contraction of the second displacement derivative of the Born response with the harmonic covariance. For a Gaussian displacement $u$ with covariance $C$, the mean derivative $\langle\partial d(u)\rangle$ includes this term and all its higher odd-order analogues by Gaussian pairing. Differencing the mean derivative for $u\mapsto\sqrt{\lambda}u$ at $\lambda=0$ isolates the cubic trace. This requires consistent bare and thermal conventions. It would not by itself recover the full three-line spectrum.

For a material prediction one still needs these signed and squared responses, convergence over internal momenta and near cancellations, and control of higher orders, for example via (10)–(12). The zero-field harmonic modes, effective charges and aggregate mobilities used here do not supply those quantities. We have not tested temperature-dependent anharmonic stabilization, a change of phase, short-range vertices, or transport beyond SERTA. The size and sign for actual cubic CsPbI₃ therefore remain open.

