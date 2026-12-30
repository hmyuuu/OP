# How much pairing can a remote electronic polarization supply?

**Partial Result for [PC-008870](https://openrsi.foundation/openrsi-physics/commons/p/PC-008870/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A passive polarizable sheet lowers the screened repulsion in a neighboring metal. Two effects complicate turning that statement into a bound on superconductivity. The gap can reverse sign in frequency or momentum, and moving spectral weight in the dielectric also changes the screening of the metal's repulsion. We solve two extremal problems that take these effects into account.

* With the full momentum variable and dynamical metallic screening, we determine the **sharp norm budget** of the incremental interaction under static and second-moment bounds on the neighboring sheet and a single-particle spectral normalization bound. The optimization reduces exactly to a positive frequency matrix. For a MoSe₂/hBN/WSe₂ model at 300 K with 1 nm separation, relative permittivity 4.5 and intrinsic screening length at most 4.5 nm, the incremental term supplies less than 0.430 of the unit instability eigenvalue. A separate dispersive example gives less than 0.477 even with unrestricted passive response at high momentum.
* In a Fermi-circle model with instantaneous Thomas–Fermi screening by the conducting sheet we determine the **sharp supremum of the net pairing eigenvalue** over all stiffness-eligible densities, all angular harmonics and all passive spectra in a specified cone. It crosses one at an effective Rydberg energy between 12188.08347 and 12188.08348 times the thermal energy. The supremum is approached in high angular harmonics. A computer-assisted bound on the infinite frequency operator rules out an earlier instability with a frequency-changing isotropic gap.

These results answer different questions. The first limits attribution at a fixed normal state. The second excludes an instability in a more specialized model. Neither establishes superconductivity in a material or excludes the mechanism in general.

## 1. Common conventions and the physical question

Write $\tau=k_BT$, $g=e^2/(4\pi\epsilon_0)$, $\omega_n=(2n+1)\pi\tau$ and $\nu_j=2\pi\tau j$ in energy units. The measure in the plane is $d^2k/(2\pi)^2$. We use a single pairing channel of time-reversed partners with no sum over additional flavors in its Cooper bubble. A continuous pairing instability in the stated ladder approximations requires an eigenvalue of one. A top eigenvalue below one excludes the instability. We use the supremum of the Rayleigh quotient when an eigenvalue need not exist.

In a strictly two-dimensional continuum with parabolic kinetic energy, total areal density $n_e$, band mass $m$ and density interactions, the phase stiffness $D_s$ in the convention $D_s|\nabla\phi|^2/2$ obeys
$$
D_s\le\frac{\hbar^2 n_e}{4m},\qquad
\tau_{\rm BKT}\le\frac{\pi}{2}D_s(T_{\rm BKT}^-)
\le \frac{\pi\hbar^2n_e}{8m}=\frac{E_F}{8}. \tag{1}
$$
The first inequality follows by taking the diamagnetic curvature under a pair phase twist and dropping the nonnegative current susceptibility. The second uses the BKT jump, assuming that description applies. The last equality uses two equally occupied species. See [the stiffness bound and its hypotheses](https://doi.org/10.1103/PhysRevX.9.031049). These are **necessary** tests. For a transition at or above 300 K one needs $E_F\ge 8k_B(300\,{\rm K})>0.2068$ eV. This test alone leaves a large range of high densities. Our projected optimization explicitly includes that entire range. We do not impose (1) on a three-dimensional phase-locked stack.

A pointwise repulsive kernel need not have a nonpositive pairing spectrum. A useful account of the frequency sign change is [Twists and turns of superconductivity from a repulsive dynamical interaction](https://arxiv.org/abs/2207.02408). No fixed sign of the gap or fitted Coulomb pseudopotential is used below.

## 2. Theorem A — a sharp bound on the incremental interaction

### 2.1 Model and meaning of dominance

Use electrostatic sheets without tunneling in a uniform scalar background $\kappa>0$. At in-plane wave number $q>0$ set $v=2\pi g/(\kappa q)$. The intersheet matrix element is $v e^{-qd}$ for separation $d>0$. Write $a=v\Pi_m\ge0$ and $b=v\Pi_X\ge0$ for the dimensionless **proper** density responses at imaginary frequency, with the positive screening sign. The metal's $a(q,i\nu)$ can be fully dynamical. Independent sheet polarizations are resummed by adding their proper responses to the inverse Coulomb matrix. This is the scalar dielectric or RPA closure. For related bilayer modeling see [Enhancing Plasmonic Superconductivity in Layered Materials via Dynamical Coulomb Engineering](https://arxiv.org/abs/2508.06195).

Let $K$ have kernel
$$
 -\sqrt{\tau}\,|G_n(k)|\,W(|k-k'|,i\nu_{n-m})\,\sqrt{\tau}\,|G_m(k')|.
 \tag{2}
$$
The operator sums over $m\in\mathbb Z$ and integrates over $k'$. The Green functions obey $|G_n(k)|\le1/|\omega_n|$, which follows from a positive normalized spectral measure by integrating $|i\omega_n-\epsilon|^{-1}$. Momentum restrictions are allowed by extension by zero. The time-reversal product is assumed to give the modulus squared. Additional fixed self-adjoint terms may be present in the total kernel.

Define $\Delta K=K_{\rm on}-K_{\rm off}$ by switching on $b$ at **fixed** $G,a$ and background. All induced changes of screened Coulomb exchange in this closure are counted. At a unit eigenvector $\psi$ of eigenvalue one we test whether
$$
\langle\psi,\Delta K\psi\rangle\ \ge\ 1/2. \tag{3}
$$
Thus dominance here means supplying at least half the net pairing Rayleigh quotient. A majority of all positive contributions in this additive decomposition would also require (3). Alternative definitions such as being indispensable for a small increase through one, or being the largest of several smaller terms, need not require it. Independently of terminology, a bound $B$ on $\|\Delta K\|$ implies that the off kernel must have spectral top at least $1-B$ if the on kernel reaches one. It bounds the increase in the spectral top by the same $B$. This follows by testing the same vector in both forms. It does not bound a change of $T_c$ or a self-consistent change of $G$.

### 2.2 Exact optimization

For almost every $q$, assume
$$
 b(q,i\nu)=\int_{(0,\infty)}\frac{s}{s+\nu^2}\,d\sigma_q(s),\qquad
 \int d\sigma_q\le b_0(q),\qquad \int s\,d\sigma_q\le b_0(q)\Omega(q)^2. \tag{4}
$$
The measures are nonnegative, with $s$ the squared excitation energy. The second constraint is optional, represented by $\Omega=\infty$. Assume measurable inputs with $b_0\ge0$ finite and $\Omega>0$. These are constraints on the response of the added channel. A spectral gap alone does not provide the upper moment constraint.

**Theorem A.** Set
$$
 p_n=\frac{4}{\pi^2(2n+1)^2},\quad
 B_j=\frac{g}{4\kappa\tau}\int_0^\infty e^{-2qd}
 \frac{b_0(q)}{1+b_0(q)+(\nu_j/\Omega(q))^2}\,dq,\quad
 M_{nm}=\sqrt{p_np_m}\,B_{n-m}. \tag{5}
$$
Then $\|\Delta K\|\le\|M\|$. In the relaxation given by (2), (4), $a\ge0$ and the Green-function bound, the supremum equals $\|M\|$. It is attained in frequency response for finite moment caps by a **single oscillator at each $q$**. With only the static cap the supremum is exactly $B_0$.

**Proof.** Eliminating the second sheet first gives $v(1-z)$, with $z=e^{-2qd} b/(1+b)$. Resumming the active sheet gives the exact identity
$$
 W_{\rm off}-W_{\rm on}
 =\frac{v}{1+a}-\frac{v(1-z)}{1+a(1-z)}
 =\frac{vz}{(1+a)[1+a(1-z)]}\in[0,vz]. \tag{6}
$$
In particular, the metal cannot amplify this difference on the imaginary axis in this closure. For $\nu\ne0$, fill the missing mass in (4) at $s=0$ and use concavity and monotonicity of $s/(s+\nu^2)$. The bound is $b\le b_0/(1+\nu^2/\Omega^2)$. At zero use the mass directly. Equality holds simultaneously for $b_0\delta_{\Omega^2}$. Since $b/(1+b)$ increases, this maximizes the right side of (6).

Take absolute values in the bilinear form. For each frequency pair, translation by the transferred momentum preserves the $L^2$ norm. Cauchy–Schwarz bounds the convolution by the product of those two norms times the integral of the majorant of (6). The polar measure $q\,dq/(2\pi)$ cancels the Coulomb singularity. Finally $\tau/|\omega_n\omega_m|=\sqrt{p_np_m}/(4\tau)$. This proves the bound. Since $\sum p_n=1$, $M$ is Hilbert–Schmidt and $\|M\|\le B_0$. Entrywise positivity gives the supremum on nonnegative vectors even if the tested gap has sign changes.

For sharpness in the relaxation set $a=0$ and $G_n=1/(i\omega_n)$. Use any finitely supported nonnegative frequency vector times a normalized indicator of a disk of radius $L$. One may restrict the momentum domain to this disk. The normalized area of overlap with any fixed translate tends to one as $L\to\infty$. The integrable bound in (5) permits dominated convergence. Taking the supremum over the frequency vectors gives $\|M\|$. Infinite caps are obtained by sending the corresponding pole energies to infinity, using dominated convergence in Hilbert–Schmidt norm. With no moment constraint the limiting matrix is $B_0\sqrt p\,\sqrt p^{\,t}$. This construction proves optimality of a bound from limited information. A flat dispersion with independent vanishing metallic polarizability is not a proposed physical conductor. $\square$

### 2.3 Other sheets and repeated screens

For finitely many independent sheets in the same scalar background, the contribution of any subset is bounded by the **sum** of the individual (5) bounds, even if the other sheets remain present. To see this, at fixed $q,\nu$ the normalized screened interaction is the Green kernel with right side $2q\delta_{z'}$ of
$$
 -\partial_z^2+q^2+2q\sum_i b_i\delta_{z_i},
$$
with decay at infinity. Its free kernel is $e^{-q|z-z'|}$. The integral equation at the sheets is exactly the stated matrix resummation. Nonnegativity follows by testing against the negative part of the solution. The resolvent identity then shows pointwise decrease as any $b_i$ increases. Adding one sheet at $z_i$ changes the normalized diagonal at zero by $b_i G_{\rm old}(0,z_i)G_{\rm new}(z_i,0)$, where $G$ here denotes the normalized electrostatic Green kernel. The first factor after $b_i$ is at most $e^{-q|z_i|}$. The second is at most the single-sheet value $e^{-q|z_i|}/(1+b_i)$. Telescope and apply the preceding convolution estimate. The result extends by monotone limits for convergent sums of bounds. It concerns pairing in one active layer, with no interlayer Cooper hopping.

### 2.4 Explicit static and dynamic tests

Take the intrinsic screening length convention $b_0(q)=r_0 q/\kappa$, so that an isolated sheet has static dielectric denominator $\kappa+r_0 q$ in the saturation case. For constant $\Omega$,
$$
 B_j=\frac{g}{8\kappa d\tau}J\left(\frac{2\kappa d}{r_0}
 [1+(\nu_j/\Omega)^2]\right),\qquad
 J(A)=\int_0^\infty e^{-u}\frac{u}{A+u}\,du. \tag{7}
$$
This follows from $u=2qd$. One also has $J(A)\le\min(1,1/A)$, so the large-distance upper bound decays at least as $d^{-2}$. Each entry decreases with increasing $d,\kappa,T$ and increases with $r_0,\Omega$. Here those comparisons hold with the other model parameters fixed. The following outward bounds at 300 K use $\kappa=4.5$, $r_0=4.5$ nm unless specified.

| Test | Certified implication in the relaxation |
|---|---|
| One sheet, $d\ge1$ nm | $\|\Delta K\|<0.430$ and the off spectral top must exceed 0.570 at onset |
| Two such sheets, each $d\ge1.5$ nm | Sum below 0.442 |
| One sheet, $\kappa\ge3,\ r_0\le6$ nm, $d\ge1.6$ nm | Below 0.459 |
| Static information only | Unique $d$ at which $B_0=1/2$ in $(0.9086,0.9088)$ nm |
| $d=0.90$ nm, static only | $0.50768<B_0<0.50770$, inconclusive for (3) |
| Same $d$, $\Omega\le2$ eV | $\|M\|<0.493$ at the cap |
| Same $d$, variable common $\Omega$ | Unique $\|M\|=1/2$ in $(3.87,3.88)$ eV |

Strict monotonicity of (7) gives the distance crossing. For finite positive $\Omega$ the matrix is compact with strictly positive entries. Its norm has a nonnegative maximizing eigenvector, necessarily strictly positive by the eigenvector equation. Increasing $\Omega$ increases every off-diagonal entry, hence strictly increases the norm. Continuity follows by dominated convergence. The frequency crossing describes the sharp relaxation, not a minimum excitation energy needed in a material.

### 2.5 A dispersive spacer with no large-$q$ information

A constant $\kappa=4.5$ extrapolated to infinite frequency would be a restrictive approximation. Here is a different sufficient condition. Let $d\ge1$ nm, allow $\kappa=\kappa(q,i\nu)\ge1$ and require only at $q\le2.5$ nm$^{-1}$ that
$$
 \kappa\ge 1+\frac{3.5}{1+(\nu/6\,{\rm eV})^2},\qquad
 \kappa b\le\frac{(4.5\,{\rm nm})q}{1+(\nu/2\,{\rm eV})^2}.
 \tag{8}
$$
These are hypotheses on imaginary-axis functions. They do not follow from a visible-wavelength refractive index. At larger $q$ allow arbitrary $b\ge0$.

Set $x=(\nu/6\,{\rm eV})^2$, $k=4.5$, $\rho=(4.5\,{\rm nm})q$. In the low-$q$ interval the reflection coefficient including the background factor is bounded by
$$
 \frac{b}{\kappa(1+b)}
 \le\frac{\rho}{\kappa^2(1+9x)+\kappa\rho}
 \le\frac{\rho}{k^2+k\rho}.
$$
For the second step insert the minimum $(k+x)/(1+x)$ and clear $(1+x)^2$. The denominator difference has coefficients $2k+7k^2+(1-k)\rho$, $1+18k-k^2+(1-k)\rho$, $9$ in orders one through three, all positive for $\rho\le11.25$. Extend this static integral to infinity and add the entire bare vacuum tail from $q_c=2.5$ nm$^{-1}$. Equation (6) and the same rank-one majorization yield
$$
 \|\Delta K\|\le B_0(d=1\,{\rm nm})+\frac{g}{8d\tau}e^{-2dq_c}<0.477
 \quad (T\ge300\ {\rm K}). \tag{9}
$$
Here $B_0$ uses the nominal static parameters. This trades the uniform dielectric extrapolation for a finite momentum window and an explicit spectral restriction.

## 3. Theorem B — exact net pairing supremum in a projected model

Here the metal screens instantaneously, the vertex is evaluated on a Fermi circle, and the pair bubble uses a symmetric energy shell. We impose no prescribed separation or oscillator budget on the dielectric. The net operator includes the repulsion at every frequency.

### 3.1 Model

Use two species as in (1). Define
$$
 a_*=\frac{\kappa\hbar^2}{mg},\quad
 {\rm Ry}_*=\frac{\hbar^2}{2ma_*^2},\quad
 \eta=\frac{{\rm Ry}_*}{\tau},\quad R=\frac{E_F}{\tau},\quad
 t=k_Fa_*=\sqrt{R/\eta}.
$$
Let $D=m/(2\pi\hbar^2)$ be the per-species density of states. At angular difference $\theta$ put $q=2k_F|\sin(\theta/2)|$. The metallic proper response is set to $2D$ at **all** transfer frequencies. Thus the dimensionless Coulomb vertex before adding the dielectric is
$$
 u_t(\theta)=\frac{Dv}{1+2Dv}
 =\frac{1}{2(1+t|\sin(\theta/2)|)}.
$$
This frozen response is a model assumption. A dynamical electron gas does not obey this formula at arbitrarily large frequency.

Allow all vertices of the following class, even and periodic in angle, with independently chosen measurable positive measures of mass at most one at each angle,
$$
 w(\theta,j)=u_t(\theta)\left[1-\int f_x(j)\,d\alpha_\theta(x)\right],
 \qquad f_x(j)=\frac{x^2}{x^2+j^2},\qquad x>0. \tag{10}
$$
Here $w=DW$, $x$ is a mode energy in units $2\pi\tau$. The spectral condition implies and is stronger than $0\le w\le u_t$.

For example, insert a passive sheet from (4) into (6) with frozen $a=2Dv$. Its fractional reduction of $u_t$ is
$$
 \frac{z_0}{1+a}\frac{b}{1+c b},\qquad
 z_0=e^{-2qd},\qquad c=1-\frac{a z_0}{1+a}>0.
$$
For finitely many oscillators write $b=h^t(L+\nu^2 I)^{-1}h$ with positive diagonal $L$. The rank-one inverse identity replaces $L$ by $L+c hh^t$ in $b/(1+cb)$. Diagonalization gives a positive sum of poles. Its scaled static value is at most one by (6). Finite atomic approximation gives the same bounds for general spectra by dominated convergence at the Matsubara points. This also works for finitely many passive sheets. First include the frozen metal in the positive Coulomb matrix $V$, then put the oscillator strengths in columns of $H_0$ so the remaining proper response is $H_0(L+\nu^2 I)^{-1}H_0^t$. The screened matrix is
$$
 V-VH_0(L+H_0^tVH_0+\nu^2 I)^{-1}H_0^tV.
$$
Positivity at zero controls the fractional mass in the active diagonal. The class (10) is intentionally larger than a stack at fixed nonzero spacing.

Integrate the bare pair bubble over $-E_F\le\xi\le E_F$, with constant density of states already in $w$. For $n\in\mathbb Z$ define
$$
 h_n^2=\tau\int_{-E_F}^{E_F}\frac{d\xi}{\omega_n^2+\xi^2}
 =\frac{2}{\pi|2n+1|}\arctan\frac{R}{\pi|2n+1|},
 \qquad S(R)=\sum_n h_n^2=\int_0^R\frac{\tanh(y/2)}{y}\,dy. \tag{11}
$$
The last equality follows by the partial fractions of $\tanh$. In angular harmonic $\ell=0,1,\ldots$ the symmetrized net operator on $\ell^2(\mathbb Z)$ is
$$
 K^{(\ell)}_{nm}=-h_n h_m\langle w(\theta,n-m)\cos(\ell\theta)\rangle,\qquad
 \langle b\rangle=\frac1\pi\int_0^\pi b(\theta)\,d\theta. \tag{12}
$$
It is compact by (11). Allowing all harmonics and both frequency parities bounds the subspaces selected by Fermi statistics. A contraction applied as $C^*KC$, or subtraction of a positive semidefinite form, preserves the positive upper bounds below. This observation does not justify arbitrary vertex corrections or a larger shell.

### 3.2 Sharp value

Define
$$
 \mu(t)=\langle u_t\rangle=\frac1\pi\int_0^\infty\frac{dv}{t+\cosh v},\qquad
 H(\eta)=\max_{R\ge8}\frac{\mu(\sqrt{R/\eta})\,S(R)}{\pi}. \tag{13}
$$

**Theorem B.** For $21\le\eta\le12200$, the supremum of the spectral top in (12) over $R\ge8$, (10) and all harmonics is **exactly** $H(\eta)$. It is approached even in the even-frequency, even-angular sector. For $0<\eta<21$ an upper bound is $H(21)$. The sharp threshold for a spectral top above one in this enlarged class obeys
$$
 12188.08347<\eta_c<12188.08348. \tag{14}
$$

| Hypothesis | Upper bound on spectral top at all eligible densities |
|---|---|
| $\eta\le21$ | 0.351173 |
| $\eta\le527$ | 0.648221 |
| $\eta\le12188.08347$ | strictly below one |

At 300 K the last row includes $m/(m_e\kappa^2)\le23$, since $\mathrm{Ry}_*=\mathrm{Ry}\,(m/m_e)/\kappa^2$. The precision in (14) concerns the mathematical model. Near (14) the maximizing Fermi energy at 300 K is itself of order 100 eV. The maximization is deliberately unconstrained by material feasibility beyond the stiffness test.

### 3.3 Nonzero angular harmonics and matching construction

For $\ell\ge1$ put
$$
 P=\langle u_t(\cos\ell\theta)_+\rangle,\quad
 N=\langle u_t(-\cos\ell\theta)_+\rangle,\quad
 \mu_\ell=P-N.
$$
We will use
$$
 N\le\mu/\pi,\qquad 0\le\mu_\ell\le\mu_1,\qquad
 \frac{\mu_1}{\mu}=1-\frac{2}{t^2}+\frac{1-2t/\pi}{t^2\mu}. \tag{15}
$$
Indeed $u_t$ is decreasing and convex on $[0,\pi]$, with derivative zero at $\pi$. On each full cosine period pair the left half with its reflection in the midpoint. The sum of the two weights decreases from the edge toward the midpoint by convexity. The function $(-\cos\ell\theta)_+$ increases on that half and has mean $1/\pi$. The covariance is nonpositive, as seen by integrating the product of the two functions' oppositely signed differences. The possible last half-period has the same property directly. This proves the first inequality. Integrating twice gives
$$
 \mu_\ell=\frac{1}{\pi}\int_0^\pi u_t''(s)\frac{1-\cos(\ell s)}{\ell^2}\,ds.
$$
Now $|\sin(\ell s/2)|\le\ell|\sin(s/2)|$ proves the second inequality. Polynomial division using $\cos\theta=1-2\sin^2(\theta/2)$ gives the ratio. It increases with $t$ because $u_{t_2}/u_{t_1}$ for $t_2>t_1$ and $\cos\theta$ are both decreasing in $\theta$. Apply the same covariance identity with equal signs.

Take a real unit vector $y$, sufficient for these real symmetric forms, and put $b_n=h_n y_n$, $A=(\sum b_n)^2\in[0,S]$. Each $f_x(n-m)$ is positive semidefinite by
$$
 f_x(j)=\int_0^\infty x e^{-xv}\cos(jv)\,dv.
$$
The quadratic form $F_\theta$ of the mixture in (10) on $b$ therefore satisfies
$$
 0\le F_\theta\le\left(\sum b_n^+\right)^2+
 \left(\sum b_n^-\right)^2
 =\frac{\|b\|_1^2+A}{2}\le\frac{S+A}{2}.
$$
For the upper bound, discard all opposite-sign products and bound the remaining entries by one. Hence
$$
 (y,K^{(\ell)}y)\le P(S-A)/2+NA\le S\max(P/2,N). \tag{16}
$$
With $P=\mu,N=0$ this also gives $\mu S/2$ for the isotropic sector at every $R$. For $t\le4$ the verified inequality $\mu_1(4)/\mu(4)<1/\pi$ and (15) give $\max(P/2,N)\le\mu/\pi$ for nonzero harmonics. Section 4 covers the rest.

For the reverse inequality choose even $\ell$, use no correction on $\cos(\ell\theta)<0$, and use full mass at $x$ on the complement. Take $y=h/\sqrt S$. As $x\to\infty$, dominated convergence in (12) gives $NS$. As even $\ell\to\infty$, $N\to\mu/\pi$ by averaging a bounded periodic function against a continuous weight. This proves a lower bound $\mu S/\pi$ at every $R,t$. The limiting spectra require arbitrarily fine momentum selectivity and unbounded excitation energies. Sharpness concerns (10) alone.

### 3.4 Isotropic sector with odd frequency

Reflection $n\mapsto -1-n$ commutes with (12). In the odd subspace the instantaneous term vanishes. Fold to $i,j\ge0$ in the unitary pair basis. For one pole the remaining kernel, omitting its angular weight, is
$$
 h_i h_j[f_x(i-j)-f_x(i+j+1)]\ge0.
$$
The Schur test with vector $h_i$ bounds the norm by $b_*(R)=2\arctan(R/\pi)/\pi$ times the largest row sum below. For $p=i+1/2$,
$$
 \sum_{j\ge0}\frac{f_x(i-j)-f_x(i+j+1)}{2j+1}
 =\frac{\pi x\coth(\pi x)\,p}{2(p^2+x^2)}\le1. \tag{17}
$$
For the identity unfold over all integer $j$ with denominator $2j+1$, then put $k=j-i$. In the partial fractions of $1/[(k+p)(k^2+x^2)]$, the symmetric sums of $1/(k+p)$ and $k/(k^2+x^2)$ vanish. The remaining series uses $\sum_{k\in\mathbb Z}(k^2+x^2)^{-1}=\pi\coth(\pi x)/x$. For $x\le1/2$, the fraction is largest at $p=1/2$, and $\pi x\coth(\pi x)\le1+\pi^2x^2/3\le1+4x^2$ by the same series. For $x\ge1/2$ use $p/(p^2+x^2)\le1/(2x)$ and $(\pi/4)\coth(\pi/2)<1$. The odd bound is thus $\mu b_*(R)$. For $R\ge21$, $S(R)>\pi$ and this suffices.

### 3.5 Isotropic sector with even frequency

Normalize a full pole to mass one, put $a_i=2h_i^2$ for $i\ge0$ and $g_x(k)=k^2/(k^2+x^2)$. The folded operator is the **negative** of
$$
 L_{ij}=\sqrt{a_i a_j}\,C_{ij},\qquad
 C_{ij}=\frac{g_x(i-j)+g_x(i+j+1)}2. \tag{18}
$$
An unused fraction of mass gives a negative semidefinite bare term. Convex averaging over angles and poles therefore needs only the following certificate.

**Lemma.** For $8\le R\le320000$ and every $0<x<\infty$,
$$
 \sup_{\|y\|=1}-(y,Ly)<0.318\,S(R). \tag{19}
$$

**Proof with finite certificate.** For arbitrary bounded real $v_i$, the rank-one matrix with entries $\sqrt{a_i a_j}v_i v_j$ is positive semidefinite. Subtracting it from $L$ and using the Hilbert–Schmidt norm bounds the left side by
$$
 \left(\sum_{i,j\ge0} a_i a_j(C_{ij}-v_i v_j)^2\right)^{1/2}. \tag{20}
$$
This covers all sign patterns. The file `verify_all.py` implements the following inequalities with exact integers.

1. In a band cell $R\in[L_0,R_0]$ bound every weight above at $R_0$ and the normalization below by $S(L_0)$. Group $i$ starting at $b=0$ into blocks $[b,c)$ with $c=\max(b+1,\lfloor23b/20\rfloor)$, repeating from $b=c$ until $b\ge60R_0$. Include the full remaining tail as one block. The weight $a_i=4\arctan(R_0/(\pi p))/(\pi p)$, $p=2i+1$, is convex in $p>0$ because both factors $1/p$ and $\arctan(\mathrm{const}/p)$ are positive, decreasing and convex. A block sum is at most its size times the average of its two endpoint weights. The tail is at most $R_0/(\pi^2 b)$ from $\arctan z\le z$ and the midpoint integral bound for $(i+1/2)^{-2}$. Round block upper masses $w_B$ up in units $10^{-12}$.
2. Represent two finite blocks by their odd endpoint ranges $[p,q],[a,b]$ with the first block at or above the second. Twice the absolute difference is in $[\max(0,p-b),q-a]$, twice the sum argument in $[p+a,q+b]$. Evaluate $z^2/(z^2+4x^2)$ at these endpoints, then average the two lower and two upper bounds. The implementation floors the two evaluations in units $10^{-10}$, rounds their mean down for a lower bound, and rounds it up plus one unit for an upper bound. The extra unit covers the mean of the two discarded fractional parts. For any tail pair use $[0,1]$.
3. Take $v$ constant on each block. For each block pair with enclosure $[l,r]$ accumulate $w_Bw_D\max(r-v_Bv_D,v_Bv_D-l)^2$, including both orders. This bounds the square of (20). The two iterations in `residual` only select rational trial values with denominator $10^5$. Accuracy of those iterations is immaterial. The inequality is checked directly on the final vector.
4. At each $R_0$ start with $x=0.05$ and step by a factor 1.3 rounded down to a multiple of $10^{-6}$ until $x\ge2R_0$. Below the first node, every nonzero integer argument of $g$ changes by at most $0.05^2$, and zero is unchanged. Above the last node, $C$ decreases entrywise toward zero, so use (20) at that node with $v=0$ to cover the entire remaining ray.
5. Between nodes interpolate the **matrices** linearly in $\log x$. For any argument the second derivative of $g$ in that variable has modulus $|4g(1-g)(1-2g)|\le2/(3\sqrt3)$. The entry error in $C$ is at most $[2/(3\sqrt3)](\log 1.3)^2/8<0.0034$. After weighting this costs at most $0.0034S(R)$ in norm. The spectral top is convex in a self-adjoint matrix by its variational characterization. The same allowance covers the first ray.

The 26 contiguous band cells and 1306 pole nodes in `verification_output.txt` give an upper ratio at most 0.3134036 including this allowance. This proves (19) with slack. $\square$

## 4. Completing the unbounded optimization

We give the analytic reductions behind `angular` and `peak`, so that neither large $\eta$-dependent frequency ranges nor high harmonics require extrapolation.

### 4.1 Shape of the scalar functions

In (13) substitute $\sin(\theta/2)=1/\cosh v$, then integrate using $\tanh(v/2)$ to get
$$
 \pi\mu(t)=
 \begin{cases}
 \arccos(t)/\sqrt{1-t^2} & 0<t<1,\\
 1 & t=1,\\
 \operatorname{arcosh}(t)/\sqrt{t^2-1} & t>1.
 \end{cases} \tag{21}
$$
In particular $\mu$ decreases and $S$ increases. The maximum in (13) exists since $\mu(t)=O(\log(t)/t)$ and $S(R)=O(1+\log R)$ for large arguments.

Both $\mu(e^z)$ and $S(e^z)$ are log-concave in $z$. For the former, the integrand $1/(e^z+\cosh v)$ is jointly log-concave by convexity of log-sum-exp. For the latter use the integral over $v\le z$ of $\tanh(e^v/2)$, whose logarithmic derivative $e^v/\sinh(e^v)$ decreases. For completeness, integration over the one auxiliary variable preserves the log concavity used here. For two positive slices $f,g$ on intervals with integrals $F,G$, let $T$ be the increasing map matching their normalized cumulative distributions. Then $T'=fG/(g(T)F)$. At mixture weight $\lambda\in(0,1)$, evaluate the intermediate slice at $(1-\lambda)v+\lambda T(v)$. Joint log concavity bounds it below by $f(v)^{1-\lambda}g(T(v))^\lambda$, and the Jacobian is at least $(T')^\lambda$ by weighted AM–GM. Integration gives at least $F^{1-\lambda}G^\lambda$. This argument uses the interval interiors, with limits at the integrable ends.

Consequently for either function $f=\mu,S$ and $A>B>0$, $f(Az)/f(Bz)$ is nonincreasing in $z>0$. Also
$$
 U_\eta(t)=\mu(t) S(\eta t^2)/\pi
$$
is log-concave in $\log t$. For $t\ne1$, $R=\eta t^2$,
$$
 \frac{d\log U_\eta}{d\log t}
 =\frac{t(t\mu(t)-1/\pi)}{(1-t^2)\mu(t)}
  +\frac{2\tanh(R/2)}{S(R)}. \tag{22}
$$

### 4.2 Four comparisons

Fix $21\le\eta\le12200$. In the following finite comparisons, the verifier checks the displayed strict inequalities by interval arithmetic. Let $F=U_{21}(1.9)$ and $r(t)=\mu_1(t)/\mu(t)$.

* **Nonzero harmonics, $t\ge4$.** The derivative (22) at $\eta=21,t=4$ is negative. Thus $U_{21}$ decreases thereafter. For $(l,h)=(4,5),(5,8),(8,12)$ the checks are
$$
 U_{21}(l)\,[1+\pi r(h)]/2<F,\qquad
 (\pi/2)U_{21}(12)<F.
$$
The first bounds $PS/2$ on each interval using (15), and the last uses $P\le\mu$ on the remaining ray. The $NS$ term in (16) is already bounded by $U_\eta(t)$. At fixed $t\ge4$, the ratio $U_\eta(t)/U_\eta(1.9)$ decreases with $\eta$ by the ratio property for $S$. Thus all these upper bounds remain below $U_\eta(1.9)\le H(\eta)$.
* **Odd isotropic, $8\le R\le21$.** The check is $\mu(\sqrt{8/21})b_*(21)<F$. Compare at fixed $R$ to the reference $R_1=21(1.9)^2>21$. The ratio $\mu(\sqrt{R/\eta})/\mu(\sqrt{R_1/\eta})$ is nonincreasing in $\eta$ by the ratio property for $\mu$. This extends the comparison to every eligible $\eta$. Above 21 use (17) and $S(21)>\pi$.
* **Even isotropic, $R\le320000$.** Multiply (19) by $\mu(t)$ and use $0.318<1/\pi$.
* **Isotropic, $R\ge320000$.** Use $\mu S/2$ from (16). At $\eta=12200$ put $t_0=\sqrt{320000/12200}$. The derivative (22) there is negative and $(\pi/2)U_{12200}(t_0)<U_{12200}(0.57)$. This covers the full ray at this endpoint. Comparing at fixed $R$ to the smaller reference $R_2=12200(0.57)^2$, the ratio $\mu(\sqrt{R/\eta})/\mu(\sqrt{R_2/\eta})$ is nondecreasing in $\eta$. Hence the check at 12200 covers all smaller $\eta$ under consideration.

Together with (15)–(19) and the matching construction these prove the equality in Theorem B. For $\eta<21$, compare at **fixed $R$** with $\eta=21$. All of $\mu,P,N$ are smaller because the positive envelope decreases pointwise as $t$ grows. Thus the bounds (16), (17) and (19) individually continue to work. We have not assumed monotonicity of the eigenvalues of a signed kernel.

### 4.3 The crossing

$H$ is continuous by uniform decay at infinity on compact $\eta$ ranges and strictly increasing by testing a maximizing $R$ at a larger $\eta$. The verifier brackets the maximizer of $U_\eta$ by checking opposite derivative signs at $t_c\pm10^{-6}$. For a center slope $s$ from (22), an upper tangent to $\log U_\eta$ gives
$$
 U_\eta(t_c)\le H(\eta)\le
 \frac{U_\eta(t_c)}{1-|s|10^{-6}/(t_c-10^{-6})}.
$$
Here $e^x\le1/(1-x)$ for $0\le x<1$. The centers are 1.90699543 at 21, 0.92879024 at 527 and 0.56910716 at both endpoints of (14). The endpoint enclosures are respectively
$$
 [0.999999999959,0.999999999960],\qquad
 [1.000000000056,1.000000000057].
$$
The construction in Section 3.3 works also above 12200. Thus all $\eta>\eta_c$ permit a spectral top above one in the abstract class. No claim of a physical phase transition follows in that direction. $\square$


## 5. Verification of the scalar and frequency certificates

### 5.1 Integrating the remote interaction without quadrature assumptions

For $A>0$ let $L_n(u)=\sum_{j=0}^n\binom nj(-u)^j/j!$, $P_n=L_n(-A)$ and
$$
 Q_n=\int_0^\infty e^{-u}\frac{P_n-L_n(u)}{A+u}\,du.
$$
The quotient is a polynomial of degree at most $n-1$. The Rodrigues formula $L_n=e^u(d/du)^n(e^{-u}u^n)/n!$ gives orthogonality to lower degrees by $n$ integrations by parts and $\int_0^\infty e^{-u}L_n^2\,du=1$ by its leading coefficient. Thus
$$
 \int_0^\infty\frac{e^{-u}}{A+u}\,du-\frac{Q_n}{P_n}
 =\frac1{P_n^2}\int_0^\infty\frac{e^{-u}L_n(u)^2}{A+u}\,du
 \in[0,1/(AP_n^2)].
$$
It follows that
$$
 1-AQ_n/P_n-P_n^{-2}\le J(A)\le 1-AQ_n/P_n. \tag{23}
$$
Both $Y=P,Q$ satisfy $(n+1)Y_{n+1}=(2n+1+A)Y_n-nY_{n-1}$ for $n\ge1$. This follows by matching coefficients in the polynomial recurrence and integrating the difference, using $\int e^{-u}L_n(u)\,du=0$ on the positive ray for $n\ge1$. The initial pairs are $(1,1+A)$ and $(0,1)$. In `laguerre` with $A=p/q$ the recurrence is scaled by $n!q^n$ and run to $n=40$ exactly. For (9) the exponential in the denominator is bounded below by its positive Taylor terms through degree 39.

### 5.2 Norm of the infinite frequency matrix

Use the convolution identity
$$
 \sum_n p_n p_{n+j}=
 \begin{cases}1/3&j=0,\\2/(\pi^2 j^2)& j\ne0.\end{cases}
$$
Indeed $p_n=1/[\pi^2(n+1/2)^2]$. For $j\ne0$, partial fractions leave two sums of inverse squares and a telescoping difference of simple poles. The zero case follows from the fourth-power sum over odd integers. Consequently
$$
 \|M\|_{\rm HS}^2=\frac{B_0^2}{3}+\frac4{\pi^2}\sum_{j\ge1}\frac{B_j^2}{j^2}. \tag{24}
$$
The series beyond $m=511$ inside the sum is bounded by $B_m^2/m$. Reflection symmetry and nonnegative entries give a maximizing even vector. In detail, the spectral top equals the norm by taking absolute values in a Rayleigh quotient. A nonnegative maximizing eigenvector added to its reflection is an even eigenvector. In the folded even and odd bases the matrices have entries $\sqrt{p_ip_j}(B_{|i-j|}\pm B_{i+j+1})$ for $i,j\ge0$, all nonnegative by (7). If $L_\pm$ are positive lower bounds on trial Rayleigh quotients in these two subspaces, then
$$
 L_+\le\|M\|\le\sqrt{\|M\|_{\rm HS}^2-L_-^2}. \tag{25}
$$
This subtraction removes at least the certified odd contribution from the sum of squares. It materially sharpens the 3.87 eV test.

The verifier uses trial entries $\sqrt{p_i}v_i$ on $0\le i<256$, zero outside. For the even trial $v_i$ is the sum of two lower integer approximations to $10^{15} B_i$ and $10^{15} B_{i+1}$. The odd trial also multiplies by $2i+1$. The numerator products have two factors of $p$ and one of $B$, the denominator one of $p$. Their ratio therefore requires the factor $10^{-30}$ used by `transfer`. Directed bounds on differences use the lower first term and upper second term, floored at zero. Only the trial vectors have finite support. Equation (24) includes the entire tail.

### 5.3 Elementary constants and (11)

The classical partial fractions of the trigonometric functions used here can all be obtained by taking the logarithmic derivative of the sine product, separating odd integers and substituting imaginary arguments. In particular
$$
 \frac{\tan z}{z}=\sum_{j\ge1,\ j\ {\rm odd}}\frac{8}{\pi^2 j^2-4z^2}.
$$
This gives the odd inverse-power sums, (11) by integration, and the needed coth series follows directly from the cotangent expansion. We use the standard sine product as an external mathematical identity.

For clarity, `constant` does not assume a tabulated weak-coupling prefactor. Write $S(R)=\log R+C+\delta(R)$. Differentiation gives $\delta(R)=\int_R^\infty 2/[y(e^y+1)]\,dy$, so $0<\delta(R)\le2e^{-R}/R$. Compute $C$ at $R=32$ by (11), evaluating the first 32 positive odd terms directly. For the others expand $\arctan(32/(\pi j))/j$ through power 33 of the arctangent. Before the factor $4/\pi$, the omitted sum is between $-(32/\pi)^{35}/(35^2 64^{35})$ and zero by the integral test on all integers $j\ge65$. The full positive odd sum of $j^{-2k}$ equals $(\pi/2)^{2k}T_k/2$ where $T_k$ is the coefficient of $z^{2k-1}$ in $\tan z$. Its recurrence comes from $(\tan z)'=1+\tan^2 z$. Subtract the finite prefix. The result encloses $C$ between 0.1256329596120 and 0.1256329596121. For exponentials in the small remainder estimates it suffices that $e>2.718$, immediate from its series.

The generic interval operations use endpoints in units of $10^{-80}$, with outward integer division, integer square roots, and exact rational inputs. The elementary functions use the Machin identity for $\pi$, reciprocal and half-angle arctangents, and $\log y=2\operatorname{atanh}((y-1)/(y+1))$ after extraction of powers of two. The series check enforces reduced arguments at most $1/2$. The absolute tail after 140 terms is below $2^{-280}$, or at most two endpoint units when stopping early because the next power is at most one unit. Integer block arithmetic in (20) and the integer trials in (25) use their own stated scales. The small-block cross-check separately evaluates exact fractions for individual entries. The negative controls each require rejection by the intended test.

## 6. Material interpretation and prior work

Consider **electron-doped monolayer MoSe₂ / hBN / neutral monolayer WSe₂**, with no maintained population of indirect excitons. The neighbor is intended to contribute virtual electronic excitations. The following distinctions matter for using the results.

* [Charge transfer dynamics in MoSe₂/hBN/WSe₂ heterostructures](https://arxiv.org/abs/2209.14521) reports fabrication with a 1 nm hBN barrier. It also observes finite photoinduced transfer. Our $d$ is the separation of ideal charge sheets in the electrostatic exponent. Taking $d\ge1$ nm for the example and neglecting tunneling are modeling choices. Barrier thickness alone does not calibrate the electrostatic form factors.
* [High-field spectroscopy of encapsulated WSe₂](https://arxiv.org/pdf/1709.00123) uses $\kappa=4.5$ and $r_0=4.5$ nm in its screened interaction model, including the supplementary calculations. We take them as nominal parameters. Promoting $r_0q/\kappa$ to an upper bound on the proper response at every relevant $q$, treating the background as uniform and frequency independent, and attributing the entire response to the proposed glue are explicit extrapolations. Neither the 2 eV moment budget nor the two inequalities (8) are established experimental inputs. The latter give a separate test for momentum-resolved calculations. A bright exciton line by itself cannot fix an integral over the loss spectrum.
* [Magnetotransport of K-valley electrons in MoSe₂](https://arxiv.org/abs/1804.10104) reports a cyclotron mass near $0.8m_e$. Using this as the continuum kinetic mass in (1) would require $n_e>6.91\times10^{13}\ {\rm cm}^{-2}$ at 300 K. In Theorem B it gives $\eta<21$ with the nominal $\kappa$. These are conditional translations. A low-temperature cyclotron mass need not equal the mass controlling the optical sum at high density. Other bands, valleys and lattice effects can invalidate the two-species extrapolation.

Thus at the nominal separation Theorem A excludes a majority contribution as defined in (3) under its hypotheses. If the off kernel is known independently to have spectral top at most 0.570 it also excludes an onset. Theorem B gives a net exclusion **within its own assumptions** at every density passing (1). The two estimates are not to be added. A different partition of normal dressing, exchange between layers, trion vertices, a real exciton fluid, nonlocal fields across the finite thickness, multiple coherently participating bands or a different stiffness law require new analysis.

For context, [the original thin-metal model](https://doi.org/10.1103/PhysRevB.7.1020) and [the silicon–jellium calculation](https://www.nist.gov/publications/dynamical-screening-metal-semiconductor-interface-and-excitonic-superconductivity?pub_id=620486) study specific mechanisms or interfaces. A positive screened interaction alone does not give our eigenvalue bounds. [The strong electron–exciton calculation cited on the card](https://arxiv.org/abs/2310.10726) explicitly includes a condensate and trion scattering in its model and discusses a Fermi energy near 30 meV. At that illustrative Fermi energy (1) gives only 3.75 meV, about 44 K, if the single-layer stiffness assumptions hold. Neither Theorem A nor B is a bound on its full vertex. [Rigorous bounds for dispersive phonons](https://arxiv.org/abs/2409.00532) address a different Eliashberg operator. The additions claimed here are the sharp incremental optimization (5) with its moment and distance tests, and the sharp signed optimization (13) with its infinite-frequency isotropic certificate. This is a scoped novelty claim based on comparison with the cited work, not a guarantee of priority.

For numerical units we use the exact SI $k_B=1.380649\times10^{-23}$ J/K and elementary charge $1.602176634\times10^{-19}$ C. The intervals $13.60569311\le\mathrm{Ry}/{\rm eV}\le13.60569314$ and $0.0529177210\le a_0/{\rm nm}\le0.0529177212$ are conservative inputs around the [2022 CODATA recommendations](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf). Use $g=2\mathrm{Ry}\,a_0$ and $\hbar^2/m_e=2\mathrm{Ry}\,a_0^2$. Measurement uncertainties and the material model itself are external to the arithmetic certificate.

## 7. What remains open

The card asks for a realizable ordinary-pressure structure with dominant excitonic pairing **and** phase coherence near 300 K. The results give obstructions and quantitative tests. They neither certify a successful device nor prove nonexistence. For a material claim one still needs the momentum- and frequency-dependent proper sheet responses, an assessment of the vertex and normal-state approximations, and an actual finite-temperature stiffness. Even a unit ladder eigenvalue together with a permissive upper bound in (1) would leave the last requirement open.

