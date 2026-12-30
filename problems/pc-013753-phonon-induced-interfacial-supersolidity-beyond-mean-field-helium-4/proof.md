# A bound on the current carried by an ordered Bose layer next to an acoustic wall

**PC-13753 · Partial Result**

## 1. What is established

Take a zero-temperature continuum Bose slab. Couple the weighted density near one face linearly to quantized acoustic oscillators. The main results are as follows.

* **Theorem 1** gives a sufficient test for layer stiffness from *untwisted* correlation functions of the coupled many-body system. A loss of uniform twist response bounds the error in **every** local current measurement, including a signed probe of a Bragg harmonic. The loss itself is bounded by a frequency-weighted density spectrum. Even a large interaction with waves exactly normal to the flow direction in the interface costs nothing in this bound. There is no phonon vacuum contribution.
* **Theorem 2** proves coexistence in a particular family. A repulsive core, a possibly attractive tail, a smooth-in-plane wall and a two-dimensional band of acoustic modes are allowed. Two competing pairs of opposite wavevectors have enhanced coupling. In a layer of fixed width one obtains spontaneous stripe order, positive twist response **along** the stripes and a nonvanishing Fourier component of that response at the ordering wavevector. The estimates are uniform in the depth of the slab. For almost every choice of the competing wave numbers the corresponding unpinned Bragg weights vanish along a specified sequence with just the enhancements switched off.
* **Section 5** bounds the correction from a translation-breaking pin and proves a strict separation of pinned and unpinned response deficits across the stripes in a parameter regime.
* **Section 6** gives a version of the coexistence result for a fixed Lennard-Jones fluid with the full attractive tail. It includes the conventional helium pair-model scale. Its sufficient wall parameters are extreme.

The enhancement is a spectral filter of zero limiting bandwidth. It gives a collective long-range interaction and explicitly selects candidate wavelengths and an axis, while leaving the origin of the stripes free. The proof allows strong short-range correlations and exchange between layer and bulk. It does not identify a realizable filter, fit a helium potential, or prove a phase for physical liquid helium-4. The precise order of limits and the significance of boosts are discussed below.

The [live question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013753/) asks for a current response resolved within the layer. The motivating [Phys. Rev. B **114**, L260503 (2026)](https://doi.org/10.1103/xfj1-gndb) treats an elastic instability in mean field. The idea of resolving a *total* twist response by where the current runs is related to the spatial decomposition of winding in [Superfluidity of dense helium-4 in Vycor](https://arxiv.org/abs/physics/0502039). The argument here uses a ground-state energy Hessian. Neither reference is an input theorem.

## 2. Finite-volume conventions and mathematical inputs

Use units with helium mass and reduced Planck constant equal to one. For length unit $a$, the energy and speed units are $\hbar^2/(m_4 a^2)$ and $\hbar/(m_4 a)$. There are $N$ identical spinless bosons on the in-plane square torus of side $L$, area $A=L^2$, with $0<z<H$ and Dirichlet ends. Write $r_i=(x_i,y_i)$ and $R_i=(r_i,z_i)$. Use periodic distances in plane. Let

$$
 H_p=-\tfrac12\sum_i\Delta_{R_i}+U(R_1,\ldots,R_N)
$$

with a real measurable permutation-invariant scalar potential. It may include a chemical potential at fixed $N$. Assume it is bounded below at fixed volume and $N$, locally bounded off coincidences, and invariant under simultaneous translation along a unit in-plane vector $e$. Take the Friedrichs form from smooth periodic functions supported away from the ends and coincidences. In Theorem 2 the core may diverge at coincidence. The labeled configuration region off coincidences is connected.

Choose finitely many nonzero torus momenta, one from each retained opposite pair. For each $q$ use two real unit-mass oscillator coordinates $X_q$ and set

$$
 F_q=\sum_i w(z_i)(\cos(q\cdot r_i),\sin(q\cdot r_i)),\qquad
 H_0=H_p+\sum_q\left[-\tfrac12\Delta_{X_q}+\tfrac{\omega_q^2}2 |X_q|^2
 -\omega_q-\frac{g_q}{\sqrt A}X_q\cdot F_q\right].
 \tag{1}
$$

Here $0\le w\le1$ is measurable and supported near the wall, $\omega_q>0$, and $g_q$ is real. In particular $\omega_q=c|q|$ models acoustic surface motion. In this normalization $g_q$ proportional to $|q|$ gives a finite static strain susceptibility. Both quadratures are essential for continuous translations. Subtraction of the energy of the two uncoupled vacua is just a choice of zero. Define

$$
 \lambda_q= g_q^2/(2\omega_q^2).
$$

Holding particles fixed and translating the oscillator centers gives the form inequality

$$
 H_0\ \ge\ H_p-A^{-1}\sum_q\lambda_q |F_q|^2. \tag{2}
$$

Only the oscillator part was bounded. No replacement of the dynamical interaction by an instantaneous potential is assumed.

We use the following standard external mathematical facts.

1. We use the Friedrichs form construction, compact Sobolev embedding on bounded boxes, the spectral theorem and Rayleigh's minimum principle. The confining oscillator controls tails in $X$. Linear oscillator multiplication with bounded particle coefficients has arbitrarily small relative operator bound with respect to the decoupled Hamiltonian shifted positive. The Kato–Rellich theorem for relative bound below one gives the same operator domain and preserves an operator core. Thus the resolvent is compact. Finite products of particle eigenfunctions and oscillator Hermite functions span an operator core (finite linear combinations suffice).
2. We use local elliptic regularity and the strong positivity theorem for nonnegative Schrödinger eigenfunctions with locally bounded potential on a connected open region. The minimizing function can be made nonnegative by taking the modulus, and is strictly positive and locally $C^1$ away from coincidences and boundaries. A sign-changing real minimizer would have a zero there, contradicting positivity of its modulus. This gives simplicity, and permutation symmetry follows by uniqueness. We denote the normalized real ground state by $\psi$ and its energy by $E$. All these assertions concern fixed finite $N,L,H$.
3. We use Kato’s analytic perturbation theorem for a simple isolated eigenvalue of an analytic family of closed forms with common domain. Bounded vector potentials in the kinetic energy satisfy the form bounds by Cauchy–Schwarz. We use the theorem in its form-domain version, which follows by expanding the resolvent between the form domain and its dual near a contour around the eigenvalue, then projecting the original vector by contour integration and normalizing. We also use Fourier Parseval on a torus, elementary trigonometric inequalities, Fubini–Tonelli, and sequential compactness of bounded real sequences. The localization identity and the oscillator commutator used below are derived explicitly. No hypothesis about condensation, a uniform spectral gap, a liquid equation of state or a thermodynamic linear-response limit is used.

## 3. Theorem 1. A bound for a local measurement of a global twist

In the kinetic energy of each atom replace $-i\nabla_{R_i}$ by
$-i\nabla_{R_i}+(u+v b(R_i))e$, leaving the wall untwisted. Here $b$ is any bounded real measurable probe and $e$ has zero vertical component. Define

$$
 K(b,1)=A^{-1}\partial_v\partial_u E(u,v)|_0,\quad
 m_b=A^{-1}\left\langle\sum_i b(R_i)\right\rangle,\quad
 s_b=m_{b^2},\quad n=N/A .
$$

The angle around a cycle parallel to $e$ is $Lu$ for a coordinate axis. In physical units, $K$ is multiplied by $m_4/a^2$ to give the response of integrated mass current per area to the velocity $\hbar u/(m_4 a)$. Differentiating in $v$ measures the symmetrized mass current weighted by $b$ including its diamagnetic term. A spatially nonuniform $v b$ is only a probe. The physical twist is $u$. In particular the two complementary windows add to $K(1,1)$, and an isolated layer's particle number need not be conserved. A diagonal curvature under a shear field alone would answer a different question.

Let $T=H_0-E$ and sum over the two components $d$ of $F_q$. Define

$$
 \begin{aligned}
 I_e &=\frac{2}{A^2}\sum_q\lambda_q\frac{(q\cdot e)^2}{\omega_q^2}
 \sum_d\left\|\frac{\omega_q}{T+\omega_q} F_{qd}\psi\right\|^2,\\
 B_e &=\frac{2}{A^2}\sum_q\lambda_q\frac{(q\cdot e)^2}{\omega_q^2}
 \left\langle |F_q|^2\right\rangle .
 \end{aligned} \tag{3}
$$

For $n>0$ the following inequalities hold, including in any source field preserving the stated translation along $e$.

$$
 \boxed{\quad 0\le D:=n-K(1,1)\le\frac{n I_e}{n+I_e}\le I_e\le B_e,
 \qquad |K(b,1)-m_b|\le\sqrt{s_b D}.\quad} \tag{4}
$$

For $N=0$ all responses vanish. The spectral factor in (3) is a squared suppression factor $[\omega_q/(\omega_q+\Delta)]^2$ at excitation energy $\Delta$. One can use the easier equal-time bound $B_e$ without resolving excitations. This is a sufficient test. A large right hand side gives no verdict.

### Proof

Equip real vector fields on full particle and oscillator configuration space with squared norm $A^{-1}\int\psi^2 |\cdot|^2$. Denote the inner product by $(\ ,\ )$. Let $a_b$ have particle entries $b(R_i)e$ and oscillator entries zero, and put $a=a_1$. Write $P$ for orthogonal projection onto the closure of full gradients of real, symmetric, periodic functions, initially smooth with compact support off the excluded sets. Then

$$
 K(b,1)=(a_b,a)-(Pa_b,Pa). \tag{5}
$$

To see this, for a real linear combination $d$ of the two twist fields minimize the normalized energy to second order under vector potential $t d$. The derivative of the normalized ground state can be taken imaginary by conjugation symmetry and a phase choice. An imaginary tangent $i\psi f$ can be realized by $\psi\exp(it f)$, with energy increment exactly $t^2\|d+\nabla f\|^2 A/2$. The second-order coefficient of any normalized curve with that tangent is the same by ground-state stationarity. These tangents are dense for the minimization. For a smooth compactly supported real tangent amplitude $b_0$, divide by $\psi$ on its support and approximate the resulting $C^1$ function by smooth ones there, symmetrizing. The core amplitudes are form dense, and the quadratic expression in a tangent is continuous in form norm (a multiple of $i\psi$ has no effect). Equivalently the zero-field tangent cost follows from integrating $(H_0-E)\psi=0$ against $\psi f^2$, giving $\langle\psi f,T\psi f\rangle=\int\psi^2|\nabla f|^2/2$. Analyticity supplies an actual minimizing tangent. Taking the infimum and polarizing gives (5). In particular $D=\|Pa\|^2$, and the last inequality of (4) follows by Cauchy–Schwarz.

Let $J(X_1,X_2)=(-X_2,X_1)$. A common particle displacement $te$ together with the rotation of each $X_q$ by $t q\cdot e$ leaves (1) and its positive ground state invariant. Differentiating the expectation of a test function shows that the field with particle entries $e$ and oscillator entries $(q\cdot e)J X_q$ is orthogonal to gradients. We can improve its norm. For each oscillator,

$$
 \int \psi^2 (J\nabla_{X_q}\log\psi)\cdot\nabla_{X_q} f
 =\tfrac12\int (J\nabla_{X_q}\psi^2)\cdot\nabla_{X_q} f=0
$$

by antisymmetry and integration by parts. Hence $P(a+W)=0$ for the purely oscillator field

$$
 W_q=(q\cdot e)J\big(X_q+\omega_q^{-1}\nabla_{X_q}\log\psi\big). \tag{6}
$$

The derivative term removes all rotations of a free oscillator vacuum. These fields are square integrable by the kinetic and confining form bounds.

For $C_{qd}=(\omega_q X_{qd}+\partial_{X_{qd}})/\sqrt{2\omega_q}$, direct commutation gives

$$
 [H_0,C_{qd}]=-\omega_q C_{qd}+\frac{g_q}{\sqrt{2A\omega_q}}F_{qd},
 \qquad
 C_{qd}\psi=\frac{g_q}{\sqrt{2A\omega_q}}(T+\omega_q)^{-1}F_{qd}\psi .
$$

For the second equality test against the finite product core above, moving $C_{qd}^*$ onto the test function in the eigenvalue equation. Such a raising operation preserves that core, and the commutation on the test side involves only oscillator derivatives. The resulting weak equation extends by operator-core density and $T+\omega_q$ has bounded inverse. This requires no third derivatives of the eigenfunction. Inserting in (6) gives

$$
 \|W\|^2=\frac1A\sum_{q,d}\frac{2(q\cdot e)^2}{\omega_q}\|C_{qd}\psi\|^2=I_e.
$$

The spectral theorem gives $I_e\le B_e$. Since $a$ and $W$ occupy disjoint entries, for any real $s$,

$$
 D=\|P(a-s(a+W))\|^2\le (1-s)^2 n+s^2 I_e .
$$

Minimizing at $s=n/(n+I_e)$ proves (4). In particular, the bound remains useful for a fixed-width probe even if $n$ grows with depth, provided $s_b$ and the weighted surface intensity stay bounded. $\square$

### A finite imaginary-time test

In (3) each squared norm can be obtained from the coupled system's imaginary-time two-point function
$G(\tau)=\langle F_{qd}\psi,e^{-\tau T}F_{qd}\psi\rangle$.
It includes any elastic part. The norm squared equals

$$
 \int_0^\infty \omega_q^2 \tau e^{-\omega_q\tau}G(\tau)\,d\tau
$$

by integrating each nonnegative spectral contribution. Since $G$ is nonnegative and nonincreasing, a time cutoff $u>0$ (local notation) gives the rigorous upper estimate

$$
 (1-r)G(0)+rG(u),\qquad r=(1+\omega_q u)e^{-\omega_q u}.
$$

Indeed use $G(0)$ before $u$ and $G(u)$ thereafter. More slices allow upper sums with the exact integrated kernel weights. Thus (4) admits a test with a finite number of imaginary-time inputs per mode and no analytic continuation or gap assumption. It requires ground-state input, with actual error control if obtained numerically. A bound on the pin moment in Section 5 for a symmetry-breaking probe along the twist direction needs separate long-time information.

## 4. Theorem 2. A correlated slab with a wavevector competition

Here is one quantitative existence regime. Constants are chosen for transparent inequalities and have no proposed interpretation as measured material parameters.

**Geometry.** Let $L$ be a positive integer multiple of 12 and $H\ge6$ a multiple of 3. The coupled layer is $S=\{0<z<1\}$. Set $w=1$ up to $z=3/4$, then decrease linearly to zero at 1 and stay zero.

**Particles.** Use a measurable radial pair potential $V$ finite and locally bounded for $r>0$, with

$$
 V(r)\ge 2\kappa\quad(0<r<\sqrt3),\qquad V\ge-1,\qquad V(r)=0\quad(r\ge2).
$$

For instance one can use $2\kappa(\sqrt3/r)^{12}$ inside the core and $-1$ between the core and the cutoff. Add a wall potential $U_w(z)$ of absolute value at most 1 supported in $S$. Work at chemical potential 16, i.e. include $-16N$ and minimize over integer $N\ge0$. For every twist measurement first choose any minimizing sector at zero twist and then differentiate **in that sector**. There is no chemical-potential minimization through a level crossing in the derivative.

**Wall.** Retain all momenta $0<|q|\le\pi$ up to sign, choosing positive $x$ on the $x$ axis. Let $p$ be the indicator of the centered unit square periodized in plane, with $\widehat p(q)=\int p(r)e^{-iq\cdot r}\,d^2r$ (no area divisor). Choose distinct integers $m_1,m_2$ in $[L/4,L/3]$. Put $Q_j=(2\pi m_j/L,0)$ and set

$$
 \omega_q=c|q|,\qquad
 \lambda_q=\eta |\widehat p(q)|^2+\Lambda\,\mathbf1_{q\in\{Q_1,Q_2\}} ,
 \qquad g_q=\omega_q\sqrt{2\lambda_q}.
 \tag{7}
$$

The background couples a growing number of modes with both components of momentum, including arbitrarily low frequencies. All $g_q$ in this band are nonzero for $\eta>0$. The two enhancements are changes in the coupling to *moving* modes. There is no static corrugation.

**Parameters.** Use the following sufficient values.

$$
 \kappa=2^{25},\quad \Lambda=2^{22},\quad \eta=1,\quad c=2^{10}. \tag{8}
$$

A selecting field, when used, adds $-h F_{Q_j,1}$ with $0<h\le1$ (component 1 is cosine). At $h=0$ both continuous in-plane translations act on the full system.

**Conclusion.** At $h=0$,

$$
 \sum_{j=1}^2 \frac{\langle |F_{Q_j}|^2\rangle}{A^2}\ \ge\ \frac1{1024}.
 \tag{9}
$$

Take any sequence with $L\to\infty$, either fixed depth or $H\to\infty$, with distinct limiting candidate wave numbers. Along a subsequence a single index $j$ carries at least $1/2048$ throughout. Use its selecting field on that subsequence. With $e=e_y$, define $b_j(R)=w(z)\cos(Q_j\cdot r)$. For fixed $h>0$ up to 1, once $h A^2\ge 2^{23}$,

$$
 \boxed{\quad m_{b_j}\ge 1/128,\qquad
 \min\{K(\mathbf1_S,1), K(w,1), K(b_j,1)\}\ge 1/256.\quad} \tag{10}
$$

Consequently the same lower bounds hold for the iterated lower limits along that subsequence, first increasing the area then sending $h\downarrow0$. They also hold along joint limits with $h\downarrow0$ satisfying the displayed size condition. The phase of the source can be translated arbitrarily, translating the measured harmonic accordingly. Equation (9) and the nonzero quasi-average in (10) are the senses of spontaneous density order used here. The harmonic current measurement is signed, so a laterally uniform current gives zero in that channel. The layer mass per area is at most $3/2$. In particular the sharp-window response divided by its own mass is at least $1/384$.

### 4.1. Packing estimates and existence

Partition the slab into unit cubes $C$ and call their occupancies $n_C$. For the layer let $M_S=\sum_{C\subset S}n_C$. For every configuration

$$
 \begin{aligned}
 &M_S^2/A\le \sum_{C\subset S} n_C^2,\\
 &\frac1A\sum_{q\ \mathrm{retained}} |\widehat p(q)|^2 |F_q|^2
 \le 2\sum_{C\subset S} n_C^2.
 \end{aligned} \tag{11}
$$

Indeed, $f(r)=\sum_i w(z_i)p(r-r_i)$ has modulus of its Fourier coefficient equal to $|\widehat p(q)||F_q|$ in the unnormalized convention. At a given $r$, at most four layer cubes contribute up to null boundaries. Bound $f^2$ by four times the sum of squares of their contributions. The integral of the squared contribution from one cube is at most $n_C^2$ because its supremum and integral are both at most $n_C$. Parseval, omitting the zero mode and taking one representative of each conjugate pair, proves (11).

Inside a cube the pair cost is at least $\kappa n_C(n_C-1)$ almost everywhere. A cube has at most $5^3=125$ possible cubes within interaction distance, counting itself as an overestimate. Offsets of absolute value 3 in any coordinate give distances at least 2. Charging $n_C n_{C'}\le (n_C^2+n_{C'}^2)/2$ to both ends and counting unordered edges gives

$$
 \sum_{i<k}V(|R_i-R_k|)
 \ge (\kappa-125/2)\sum_C n_C^2-\kappa N. \tag{12}
$$

By (2) and (11) both wall contributions together cost at worst $(2\eta+2\Lambda)\sum_{C\subset S} n_C^2$ in negative energy. Including the field, the grand energy is bounded below by

$$
 (\kappa-125/2-2\eta-2\Lambda)N^2/(AH)-(\kappa+18)N.
$$

The quadratic coefficient is positive. Thus the infimum $G_h$ is attained at finite $N$ in every finite box. The same arguments apply at $\Lambda=0$.

### 4.2. A local comparison uniform in depth

In a minimizing state at the chosen $h$, define

$$
 t^2=\max_{k\in\{0,\ldots,H-1\}}\frac1A\sum_{C\subset\{k<z<k+1\}}\langle n_C^2\rangle .
$$

The expected mass of any one such slice is at most $At$. We prove

$$
 (\kappa-500-2\eta-2\Lambda)t^2\le(\kappa+77)t,
 \qquad t\le 3/2\quad\text{at (8)}. \tag{13}
$$

Here are details of the removal comparison. Set a real retention factor $\chi(z)=\cos\theta(z)$ and a removal factor $\sigma(z)=\sin\theta(z)$ in $[0,1]$. Multiply the wavefunction by all products assigning one of these factors to each atom. The sum of squared products is one. We use the standard partial trace of a positive density matrix, characterized by preserving expectations of all observables on the retained factors. For nonnegative form energies this follows by spectral truncation and monotone convergence. In each assignment trace out the removed atoms, retaining the oscillators unless specified otherwise. The result, summed over assignments, is a normalized mixture of admissible states with varying numbers of retained particles, symmetric on each retained set. This construction also works first on the form core and then by form approximation. Discarding removed coordinates cannot violate the core condition on the retained ones. The kinetic energies before tracing sum to the original kinetic energy plus
$\frac12\langle\sum_i |\theta'(z_i)|^2\rangle$, by differentiating the products and using $\chi\chi'+\sigma\sigma'=0$. Discarded kinetic energy is nonnegative. A kept pair is weighted by $\chi_i^2\chi_k^2$ and a kept one-body term by $\chi_i^2$.

Choose a maximizing slice of index $k$. If $k\le2$, remove the whole interval $0<z<3$, with $\theta=\pi/2$ there and linearly falling to 0 on $[3,4]$, zero above. Call this the surface removal. If $k\ge3$, take $\theta=\pi/2$ on $[k,k+1]$, falling linearly to zero over one unit on either side, clipped to the box. Then the layer is untouched. In both cases at most four entire slices cover the support of removal. The following are upper bounds on the energy change per area.

1. Kinetic localization costs at most $4(\pi^2/8)t$. Removing the chemical and one-body wall terms costs at most $4(16+1)t$. If the source is removed it costs at most $t$. Their sum is at most $77t$ using $\pi^2<10$.
2. Deleting the within-cube repulsion of the maximizing slice saves at least $\kappa(t^2-t)$. Loss of attractive pairs costs at most $500t^2$. To see the latter, charge ordered pairs with the first cube in the removal support, allowing double counting. For any of four first slices and 125 offsets the expected sum of products is at most $At^2$ by Cauchy–Schwarz over the cubes and the state. The shifted cubes belong to one slice or are absent.
3. In an interior removal the oscillator and coupling expectations are unchanged, since $\chi=1$ throughout the support of $w$. In the surface removal discard the oscillators too, and use their uncoupled vacuum for the residual state. By (2), (11) the cost is at most

$$
 2\eta t^2+\Lambda D_Q^2,\qquad
 D_Q^2= A^{-2}\sum_{j=1}^2\langle |F_{Q_j}|^2\rangle\le 2t^2.
 \tag{14}
$$

Since no such competitor has grand energy below $G_h$, the sum of the upper bounds must be nonnegative. This yields (13), also when $t=0$. The estimate does not sum an unknown bulk energy density over the slab.

### 4.3. Forcing Bragg order

Use the surface removal at $h=0$ even if the maximizing slice is elsewhere. Drop the savings of repulsive energy and keep the unrelaxed $D_Q^2$ in (14). The residual particle state is supported at $z\ge3$. Insert in $S$ exactly one boson per disjoint unit cube centered in plane at

$$
 (l L/m_1,3s),\qquad 0\le l<m_1,\quad 0\le s<L/3
$$

with $z$ interval $(0,1)$. Use the normalized product of the three first Dirichlet sine functions in each cube, extended by zero, and symmetrize all atoms. Supports of the orbitals and residual states are disjoint in the appropriate particle slots, so symmetrization preserves the additive expectations of the local kinetic and multiplication terms. Different inserted cubes are separated by at least 2 between their supports, as are inserted and residual atoms. All new interparticle potentials vanish. The extra cost per inserted atom is at most $3\pi^2/2+1-16<0$ before coupling.

There are at least $A/12$ inserted atoms. In one orbital the expected $w$ is at least $3/4$, since the removed triangular weight has integral $1/8$ and the vertical probability density is at most 2. In the centered $x$ interval the middle half has probability at least $1/2$ by monotonicity away from the center. There the cosine at $Q_1$ is at least $\cos(\pi/6)\ge5/6$ and everywhere it is at least $1/2$. Its average is at least $2/3$. Independence within this trial orbital yields $\langle F_{Q_1,1}\rangle_{\rm ins}/A\ge1/24$.

Give the fresh $Q_1$ oscillator its vacuum width and mean
$g_{Q_1}\langle F_{Q_1}\rangle_{\rm ins}/(\sqrt A\,\omega_{Q_1}^2)$, keeping the others in vacuum. This produces an energy change per area at most $-\Lambda/576$. This product is only a comparison state. Comparing its grand energy to $G_0$ proves

$$
 \Lambda D_Q^2\ge \Lambda/576-(500+2\eta)t^2-77t . \tag{15}
$$

Equations (8), (13) and (15) imply (9). In particular the gain has to show up as a macroscopic density correlation in the **exact** ground state even if the wall and fluid are entangled. There is no variational assumption on that state.

### 4.4. Selecting the phase and detecting its current

In a zero-field minimizing sector choose a winning index $j$ in (9) and let $C=F_{Q_j,1}/A$. Joint translation invariance makes the phase of the vector uniform in law under rotation. Thus $\langle C\rangle=\langle C^3\rangle=0$ and $v_C=\langle C^2\rangle\ge1/4096$. Along an infinite sequence at least one index wins infinitely often.

Use the normalized vector proportional to $(1+64C)\psi$ as a trial state in the selecting field. Its expectation of $C$ is

$$
 \frac{128v_C}{1+4096 v_C}\ge1/64.
$$

By the ground-state identity in Section 3 its zero-field cost is

$$
 \frac{64^2}{2(1+4096v_C)}
 \left\langle\sum_i |\nabla_i C|^2\right\rangle
 \le \frac{64^2}{2A}\left(16+\frac{4\pi^2}{9}\right)t
 \le \frac{2^{16}}{A}.
$$

Here $C$ is a bounded Lipschitz multiplier in each finite sector, with derivatives only in the layer. The form identity extends by the product rule or approximation. Comparing the two bounds

$$
 G_0-h A\langle C\rangle_h\le G_h
 \le G_0+2^{16}/A-h A/64
$$

gives $m_{b_j}=\langle C\rangle_h\ge1/128$ under the stated size condition. The selected first moment cannot come solely from events of vanishing probability, since $\langle C^2\rangle_h\le t^2$ by (11) and Cauchy–Schwarz bounds the contribution of an event of probability $p$ by $t\sqrt p$. Translation of the source changes the phase with identical estimates.

Now (4) applies at that field in direction $e_y$. Both large enhancements vanish from $B_{e_y}$ because $Q_j\cdot e_y=0$. For all other terms use $q_y^2/\omega_q^2\le1/c^2$ and (11). Then

$$
 D\le B_{e_y}\le 4\eta t^2/c^2,\qquad
 |K(b,1)-m_b|\le 2\sqrt{\eta t^3}/c\le1/256
 \tag{16}
$$

for every $|b|\le\mathbf1_S$. Since $m_{\mathbf1_S}\ge m_w\ge m_{b_j}$, this proves (10). In particular the *same* depth weight and lateral harmonic witness density order and modulated current. The estimates hold for every minimizing sector at the field, even when it differs from the trial sector.

For clarity, the slab also supports an extensive interior response as depth grows. Use disjoint sine cubes on a grid of spacing 3, with vertical intervals $(3l+2,3l+3)$ for $0\le l<H/3$ and vacuum oscillators. All $AH/27$ cubes avoid the wall and source terms. Each costs $3\pi^2/2-16<-1$, giving $G_h\le-AH/27$. From (12), $\sum_C n_C^2\ge N$ and (14) one gets

$$
 G_h\ge-81 N-(2\eta+2\Lambda)t^2 A .
$$

Consequently $\liminf_{H\to\infty}N/(AH)\ge1/(81\cdot27)$ uniformly in $L$. By (4), (13), (16) and additivity, $K(1-\mathbf1_S,1)/H$ has at least this same lower limit. This statement concerns twist response. It does not characterize bulk positional order.

### 4.5. Switching off the enhancements

For a comparison independent of the candidate frequencies, take $L_\ell=12\,2^\ell$ with any prescribed admissible $H_\ell$ and set $h=\Lambda=0$, keeping the full background coupling. Choose any one minimizing sector at each size independently of the candidates. For $\alpha\in[1/4,1/3]$ let $m=\lfloor L_\ell\alpha\rfloor$, $q(\alpha)=(2\pi m/L_\ell,0)$. On this interval $|\widehat p(q(\alpha))|\ge1/2$ by the chord bound $\sin x\ge 2x/\pi$ on $[0,\pi/2]$. Therefore by (11) and (13),

$$
 \int_{1/4}^{1/3}\frac{\langle|F_{q(\alpha)}|^2\rangle_{\rm off}}{A^2}\,d\alpha
 \le \frac{8(3/2)^2}{L_\ell}.
$$

Indeed each momentum interval has length at most $1/L_\ell$. The right sides are summable in $\ell$. Tonelli gives convergence of the integrand to zero for almost every fixed $\alpha$. Take any two distinct such values as the limiting fractions for the enhancements, rounding as above. They are distinct on the grid for all large sizes. Both weights vanish in the comparison sequence. With (8) at least one has a positive lower bound on a subsequence by (9), and (10) applies there. This proves the asserted switch in unpinned Bragg weight. It does not exclude other orders in the comparison system or locate a critical coupling. $\square$

## 5. What a sliding density pattern can hide

There is a quantitative distinction between the two directions. It also gives a test for more general pinned models. Allow a bounded additional real particle potential $V_p$ differentiable in operator norm under uniform particle translation along $e$ at fixed finite size. Use the actual ground state and $T$ including $V_p$. Set $B=\sum_i e\cdot\nabla_i V_p$ and use the reduced inverse on $\psi^\perp$. Define

$$
 R_e=\frac{2}{A}\langle B\psi,T^{-3}B\psi\rangle
 =\frac1A\int_0^\infty \tau^2\langle B\psi,e^{-\tau T}B\psi\rangle\,d\tau .
 \tag{17}
$$

Then (5), $I_e\le B_e$ and the mixed error estimate in (4) still hold, and

$$
 |\sqrt D-\sqrt{R_e}|\le\sqrt{I_e},\qquad
 \sqrt D\le \inf_{s\in\mathbb R}
 \big[\sqrt{(1-s)^2 n+s^2 I_e}+|s|\sqrt{R_e}\big]. \tag{18}
$$

Thus $\sqrt{s_b}(\sqrt{B_e}+\sqrt{R_e})<m_b$ suffices for a positive measured current even with a pin along the flow. Uniform positive margins are needed to pass to lower limits.

To prove this, let $\mathcal L$ differentiate the joint translation and oscillator rotation used in Section 3, acting by evaluation at the moved coordinates. The translated Hamiltonian has derivative $B$ and constant eigenvalue. Simplicity, bounded differentiability of the perturbation and the real positive phase choice give
$\langle B\rangle=0$ and $\mathcal L\psi=-T^{-1}B\psi$ by differentiation. The integral in (17) follows by spectral resolution. The antisymmetric integration by parts in (6) continues to hold, so

$$
 (a+W,\nabla f)=A^{-1}\int\psi^2\mathcal L f
 =2A^{-1}\langle T^{-1}B\psi,\psi f\rangle .
$$

Divide the squared expression by $\|\nabla f\|^2=2\langle\psi f,T\psi f\rangle/A$ and take the supremum. Form density as in Section 3 and Cauchy–Schwarz (with extremizer $\psi f=T^{-2}B\psi$ in the closure) give $\|P(a+W)\|^2=R_e$. The reverse triangle inequality and the decomposition $a=a-s(a+W)+s(a+W)$ now give (18).

**A strict separation of limits within the family.** Increase $c$ in (8) to $2^{24}$ at fixed static weights $\lambda_q$, changing $g_q$ according to (7). All order and along-stripe bounds above persist. With no source and flow along $x$, (4), (11) and (14) give

$$
 D_x(0)\le 2(2\eta+2\Lambda)(3/2)^2/c^2 < 2^{-22}.
$$

With the selecting field of (10), use the tangent $f=\sum_i w(z_i)\sin(Q_j\cdot r_i)$ in (5). This bounded Lipschitz function in each sector is admissible by the same form approximation. For $q=|Q_j|$,

$$
 D_x(h)\ge\frac{(a,\nabla f)^2}{\|\nabla f\|^2}
 \ge\frac{q^2 m_{b_j}^2}{(q^2+16)t}
 \ge\frac{2}{18(3/2)128^2}>2^{-18}, \tag{19}
$$

using $q^2\ge\pi^2/4>2$. Equation (19) bounds the **loss** from below. At this speed $I_x(h)<2^{-22}$ as well by the same static estimate. Hence $R_x(h)>(2^{-9}-2^{-11})^2$ even as $h\downarrow0$ after area growth. In particular an explicit $h^2$ prefactor in the force correlation does not justify dropping it. These separated bounds compare the deficits relative to each state's own mass, allowing the minimizing particle numbers to differ. They require no convergence of individual deficits. For $y$ the selecting force is identically zero. This explains the choice of direction in (10).

## 6. Extension to a fixed Lennard-Jones fluid

We can dispense with the large tunable core and finite range in Section 4. Use the same minimum-image distance as before and put

$$
 V(r)=a_0(r^{-12}-r^{-6}),\quad 1\le a_0\le64,
 \qquad |\mu|\le16,
 \qquad \Lambda=2^{144},\quad 0<\eta\le1,\quad \eta/c^2\le 2^{-192}. \tag{20}
$$

Here $-\mu N$ replaces $-16N$. The speed can be fixed at one if the background weight is sufficiently small. The singular core is fixed independently of the enhancement. The huge enhancement is a sufficient mathematical choice and might drive extreme adsorption. For context, with length unit $\sigma$ the conventional Lennard-Jones parameterization has $a_0=4/d^2$ for $d=\hbar/(\sigma\sqrt{m_4\epsilon})$. The illustrative value $d\simeq0.426$ in [The phase diagram of ultra quantum liquids, Eqs. (1)–(3)](https://arxiv.org/pdf/2006.01156#page=3) is inside the range. The mathematical theorem uses only the stated interval for $a_0$.

**Corollary.** Equations (9) and (10) hold under (20) with the size condition in (10) replaced by $hA^2\ge2^{81}$. The uniform bound on $t$ becomes $2^{58}$. Section 4.5 applies with this larger bound. At fixed $\mu$ the change of grand energy per volume from switching on the entire dynamical coupling is $O(1/H)$ uniformly in area. If the uncoupled bulk grand energy density exists on an open chemical-potential interval within the indicated range and is differentiable at the chosen $\mu$, the bulk mean number density and the interior $y$ twist response per volume tend to minus that derivative. No differentiability is assumed for the surface conclusions. At $\mu=16$ there is also an unconditional positive lower bound on the interior response per volume for increasing depth.

**Proof.** For $n$ particles in one unit cube their internal pair energy is at least

$$
 2^{-28}n^5-16 n^2. \tag{21}
$$

Indeed $V\ge r^{-12}/2-32$ by completing a square in $r^{-6}$, and $V\ge-16$. For $n\ge16$ subdivide into $m^3$ equal cubes with $m=\lfloor(n/2)^{1/3}\rfloor$. At least $n-m^3\ge n/2$ pairs are internal to the small cubes since a nonempty cell with $j$ atoms has at least $j-1$ pairs. Their positive contributions from the first bound total at least $nm^{12}/(4\cdot3^6)\ge2^{-28}n^5$ using $m\ge(n/2)^{1/3}/2$. The subtraction of 32 per pair on all pairs costs at most $16n^2$. For smaller $n$ the second bound alone suffices.

For distinct unit cubes at maximum coordinate offset $d$ (periodic in plane), the negative pair part is bounded by 16 at $d=1$ and $64/(d-1)^6$ at $d\ge2$. At most $(2d+1)^3-(2d-1)^3=24d^2+2$ offsets occur. The total of the bounds over offsets is at most

$$
 26\cdot16+64\cdot98\sum_{j\ge1}j^{-4}
 \le26\cdot16+64\cdot98\cdot4/3 < 2^{14}
$$

by integral comparison and $d=j+1\le2j$. Thus the grand energy is bounded below by the expectation of

$$
 \sum_C [2^{-28}n_C^5-(16+2^{13})n_C^2]-18N
 -(2\eta+2\Lambda)\sum_{C\subset S}n_C^2 .
 \tag{22}
$$

This is coercive in $N$ at fixed volume and bounded below by a constant times minus volume uniformly, by minimizing the scalar polynomial per cube.

In the removal comparison the four affected slices cost at most $4(2^{14}+16)t^2=65600t^2$ per area in possible lost attraction, using the same ordered offset estimate, and the within-cube negative terms in (21). In the maximizing slice all pairs are removed, so additionally credit $2^{-28}t^5$ by the power-mean inequality applied jointly over state probabilities and the $A$ cubes of that slice. For other affected cubes even partially deleted pairs cost at most 16 each. Therefore

$$
 2^{-28}t^5\le(65600+2\eta+2\Lambda)t^2+77t .
$$

For $t\ge1$ this gives $t^3\le2^{28}(65600+2+2^{145}+77)\le2^{174}$, proving the claimed bound. It also applies with the coupling and field switched off.

For insertion at zero source, all new interactions between distinct orbitals and with the residual atoms are nonpositive. The single-atom cost before coupling is at most 32, with at most $A/9$ inserted atoms. In place of (15),

$$
 D_Q^2\ge \frac1{576}
 -\frac{65602\cdot 2^{116}+77\cdot 2^{58}+32/9}{2^{144}}
 >\frac1{1024}.
$$

The phase selection trial costs at most $2^{74}/A$, giving (10)'s density bound with the modified size condition. In (16) the squared current error is at most $4\cdot2^{174-192}=2^{-16}$. This proves the three absolute current bounds. The fraction relative to layer mass is at least $2^{-66}$. The estimate for switching off the two enhancements follows from (11) exactly as in Section 4.5, with $8\cdot2^{116}/L_\ell$ as the integrable-sequence bound.

Finally let $G_{\rm bare}$ omit both coupling and source but keep the particle potential including the ordinary wall. Its vacuum product is a trial state at zero source and can be translated to have nonpositive source energy. In the opposite direction use (2) and the actual ground state's layer bound. Thus

$$
 0\le G_{\rm bare}-G_h\le A[(2\eta+2\Lambda)2^{116}+2^{58}].
$$

The same argument allows dropping the ordinary wall on the bare side at the expense of an additional $A2^{58}$ in absolute difference, by testing the two bare minimizers against each other. For any chosen minimizing sector $N$ the affine function $G_h(\mu)-N(\mu'-\mu)$ bounds $G_h(\mu')$ from above at fixed field, index and box. Divide by volume and take difference quotients on both sides of $\mu$ to squeeze the density at a differentiability point of the common bulk limit. Equation (16) and layer additivity then give the same limit for $K(1-\mathbf1_S,1)/H$. Even without differentiability at $\mu=16$, the bulk trial in Section 4.4 gives $G_h\le-AH/27$. In (22) the first sum with $-18N$ is at least $-2^{28}N$ (split at $n_C=2^{14}$). The last term costs at most a constant times area in expectation. Thus the interior response per volume has lower limit at least $1/(27\cdot2^{28})$ for $H\to\infty$. $\square$

## 7. Interpretation and open gap

Both examples have continuum bosons in one connected fluid region with a dynamical wall. No plane of zero transmission separates the layer. The wavefunction used in (4) can depend on all coordinates. In these examples, for nonzero coupling and a nonempty sector, it cannot factor into an atom state times a wall state. Dividing a putative positive product eigenfunction equation by the product would express $\sum_q g_q X_q\cdot F_q$ as a sum of a particle-only and a wall-only function. Taking differences at two particle configurations with different coupled densities contradicts this. The collective terms in (7) still impose a special long-range structure. No argument extends the example to a smooth band of equally enhanced modes.

The order diagnostic is macroscopic Fourier weight together with a phase chosen by an arbitrarily weak field. The transport diagnostic is the derivative at zero twist in finite volume, then size growth and removal of the stripe selector. These results neither construct a unique infinite-volume pure state nor interchange that derivative and the size limit. Additional order breaking translations along $y$ has not been excluded. In that event a further selector along $y$ could matter, as (17)–(19) illustrate. A twist stiffness in the stated sense alone gives no critical velocity or proof of persistent flow under arbitrary pinning.

Both examples have two enhanced couplings. No measured choice of the pair potential, wall response, adsorption or pressure has been verified to meet these inequalities. The argument does not show liquid bulk structure, roton selection, or positive stiffness across the stripes. In particular a three-dimensional liquid helium-4 slab with a physically specified wall could have no Bragg peak, could freeze into an insulating layer, or could sustain the requested coexistence. Establishing which occurs requires additional microscopic input and control of the order and current diagnostics for that system. The results here are a sufficient correlation test, a solvable regime of that test and a limitation on its unpinned interpretation.
