# The logarithmic coefficient of exact correlation in the closed-shell hydrogenic limit

**Partial Result for PC-6158 · PC-006158**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

Work in Hartree atomic units with two spin states, spin-summed densities, natural logarithms and pure antisymmetric states. Put

$$
 F_\lambda[n]=\min_{\Psi\mapsto n}\langle T+\lambda W\rangle_\Psi,\qquad
 W=\sum_{i<j}|x_i-x_j|^{-1},\quad T=-\tfrac12\sum_i\Delta_i,
 \qquad C_\lambda[n]=F_\lambda[n]-F_0[n]-\lambda F'_{0+}[n].
$$

Thus $T_S=F_0$, $U+E_X=F'_{0+}$ and the requested correlation functional is $C_1$. All searches use normalized states of finite kinetic energy. Define

$$
 N=N_m=2\sum_{j=1}^m j^2,\qquad A_C=\frac{2(1-\log 2)}{3\pi^2}.
$$

Write $n_{N,Z}$ for the interacting ground density at nuclear charge $Z$, and $n^0_m$ for the density of the filled first $m$ hydrogen shells at charge one, without repulsion.

**Theorem.** Both inner limits below exist, are finite and agree for every $m$. As $m\to\infty$,

$$
 \boxed{\displaystyle
 \lim_{Z\to\infty} C_1[n_{N_m,Z}]
 =\lim_{\lambda\downarrow0}\frac{C_\lambda[n^0_m]}{\lambda^2}
 =-A_C N_m\log N_m+o(N_m\log N_m).}                         \tag{1}
$$

The first limit allows integer $Z$. Equivalently, if one introduces a coupling $\gamma$ multiplying the electron repulsion at $Z=N_m$, takes the resulting exact ground density, and evaluates $C_\gamma/\gamma^2$ there, its limit at $0+$ is the same inner limit. This follows by dilation as in §2.

This proves the coefficient in the perturbative Bohr-atom regime suggested on the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006158/). The hydrogenic estimate in [Simple hydrogenic estimates for the exchange and correlation energies of atoms and atomic ions](https://arxiv.org/abs/2007.01917), Eq. (8) and Appendix B, motivates the result. Here the two excitation sums come directly from Coulomb matrix elements. There is no local-density assumption on correlation. The proof also gives the leading logarithm for the unrestricted doubles sum including the continuum, and shows that both the exchange interference in that sum and the constrained singles correction are lower order.

The order of limits is essential. There is no uniform perturbation estimate here at $Z=N_m$ and physical coupling one. Section 9 gives a separate exact restriction on the proposed neutral-system linear coefficients. The neutral logarithm, existence of the neutral linear term and its value remain unresolved.

**Relation to prior work.** The coefficient itself is predicted in the literature. The contribution here is the derivation for the two exact inner limits in (1). The estimates in the hydrogenic paper cited above use a local approximation for the large-$N$ correlation term. The semiclassical expansion in [Atoms and Quantum Dots With a Large Number of Electrons](https://arxiv.org/abs/0912.4463), especially its §XI, discusses the distinction between its Hartree and exchange reference and the full Hartree–Fock energy. Here the reference is fixed by a density-constrained right derivative. The central steps are to recover exact prescribed densities to first order in state space (§2), control the extreme excitation energies (§4), and show convergence on each intermediate energy interval without a uniform-gas substitution (§§5–8).

## 2. Density constraints at a closed shell

For fixed $m$, set $H_0=T-\sum_i|x_i|^{-1}$, let $\Phi$ be its normalized ground determinant, $E_0$ its energy and $A=H_0-E_0$. The one-body energies are $-1/(2j^2)$ with spatial multiplicity $j^2$. Hence $\Phi$ is simple with a gap. On the complex orthogonal complement of $\Phi$, viewed as a real space, the norm $\|w\|_A^2=\langle w,Aw\rangle$ is equivalent to the form $H^1$ norm by the gap and infinitesimal form boundedness of the potentials. Write

$$
 g=-A_\perp^{-1}(1-|\Phi\rangle\langle\Phi|)W\Phi,\quad
 D w(x)=2N\operatorname{Re}\sum_{\sigma}\int
 \overline{\Phi(x,\sigma,X)}w(x,\sigma,X)\,dX,\qquad L=\ker D.
$$

Here $X$ includes all other spins and positions, and $L$ is taken in the indicated complement. The derivative $D$ maps continuously into $L^1$. Put $p=\Pi_{L^\perp}g$, using the real $A$ metric.

We first prove that the common inner limit is

$$
                         -\|g-p\|_A^2.                          \tag{2}
$$

Some care with this step avoids an assumption of noninteracting potential representability.

For the Hamiltonian $H_0+\lambda W$, the normalized ground vector with positive overlap with $\Phi$ is $\Psi_\lambda=\Phi+\lambda g+O_m(\lambda^2)$ in $H^1$ for small positive $\lambda$. This is isolated simple eigenvalue perturbation theory (Coulomb multiplication is infinitesimally operator bounded relative to the Laplacian by Hardy's inequality, so the contour resolvent expansion also works into the operator domain). Let its density be $n_\lambda$. Under $x\mapsto Zx$, the physical Hamiltonian is unitarily equivalent to $Z^2(H_0+W/Z)$, and the search scales by
$F_s[Z^3 n(Z\,\cdot)]=Z^2 F_{s/Z}[n]$, including the corresponding right derivative by the chain rule. Thus the first limit concerns $C_\lambda[n_\lambda]/\lambda^2$.

For any density used here, the right derivative is the minimum of $\langle W\rangle$ among kinetic minimizers. Indeed a kinetic bound and a fixed density give local Rellich compactness and tightness by the one-body marginal, hence strong $L^2$ compactness. The density is closed under this convergence. The positive Coulomb form is lower semicontinuous. These facts give existence, and minimizers for $F_s$ approach kinetic minimizers along subsequences as $s\downarrow0$, by comparison with a kinetic minimizer. Bounding the difference quotient below by their repulsions and above by the least repulsion among kinetic minimizers proves the assertion. This implements the right-derivative convention discussed in [Exchange-only virial relation from the adiabatic connection](https://arxiv.org/abs/2310.19144).

### 2.1. Recovery at the prescribed density

Only singles contribute to $D$, since its pairing with a test function is a one-body matrix element. Here a single replaces one occupied orbital by an orbital orthogonal to the occupied space. The decomposition by number of replacements reduces $A$. The vector $g$ has only singles and doubles, by the two-body nature of $W$. The vectors $g,p,g-p$ are real spin singlets. Indeed conjugation and global spin rotations preserve the constraint kernel and the metric and fix the closed shell and its response (choose a real orbital basis). In particular $p$ is a real singlet single. Such singles are precisely determinant derivatives replacing each real occupied spatial orbital $\phi_i$ by $\phi_i+\lambda b_i$ for both spins, $b_i$ real and orthogonal to every occupied orbital. This follows also by commuting the two-by-two spin matrix of each occupied-to-virtual coefficient with every spin rotation. Form-domain singles have $b_i\in H^1$ by projecting out the other orbitals.

We will use the following recovery property. Let the target density $n_*$ be either $n_\lambda$ or $n^0_m$, and $w$ a real singlet single with $Dw=Dg$ or $Dw=0$, respectively. There are normalized closed-shell determinants of density **exactly** $n_*$ with tangent arbitrarily close to $w$ in $H^1$. More precisely there are families with first derivatives $w_j\to w$ and, for each fixed $j$, remainders $o_j(\lambda)$ in $H^1$.

To see this, write $d=N/2,\ \phi=(\phi_1,\ldots,\phi_d)^T,\ r=|\phi|,\ u=\phi/r,\ r_*=\sqrt{n_*/2}$. The function $r$ is positive and $|\nabla\phi|\le C_m r$ a.e. On compact sets this follows from the $1s$ orbital and bounded first derivatives. At infinity all orbitals and their derivatives are $O_m((1+|x|)^{m-1}e^{-|x|/m})$, and the $ms$ orbital gives the matching lower bound there. In particular $u\in W^{1,\infty}$. One has

$$
                       r_*=r+\lambda u\cdot b+o(\lambda)
                       \quad\text{in }H^1,                       \tag{3}
$$

where $b=(b_i)$ represents $w$. For the moving density take the pointwise Hilbert norm of the vector $U_\lambda=\sqrt{N/2}\,\Psi_\lambda(x,\cdot)$, including the first spin in the fiber. At zero this norm is $r$, and $|\nabla U_0|\le C_m r$ by orbital orthogonality. For clarity, the derivative of the norm in $L^2$ follows by its Lipschitz bound and pointwise differentiation for the linearized path. For its gradient use $\nabla|U|=\operatorname{Re}\langle \widehat U,\nabla U\rangle$, with unit vector zero at zeros. The term with $(\nabla U_\lambda-\nabla U_0)/\lambda$ converges in the pairing in $L^2$ by boundedness and convergence in measure locally of the directions. The other term is bounded pointwise by $2C_m |(U_\lambda-U_0)/\lambda|$, since $|\widehat U_\lambda-\widehat U_0|\le2|U_\lambda-U_0|/r$. It converges in $L^2$ by the subsequence criterion, taking a further a.e. convergent subsequence with an $L^2$ majorant for the strongly convergent difference quotients. The derivative equals $Dw/(4r)=u\cdot b$. The fixed-density case is immediate.

Set $v=(I-uu^T)b$. Approximate $v$ in $H^1$ by $v_j=(I-uu^T)c_j$ with $c_j$ smooth and compactly supported, and put $a_j=v_j/r$, a compactly supported Lipschitz field. Use candidate spatial orbitals

$$
       r_*\,\frac{u+\lambda a_j+\sum_\nu z_\nu e_\nu}
                       {|u+\lambda a_j+\sum_\nu z_\nu e_\nu|},
$$

with finitely many compactly supported Lipschitz fields $e_\nu\perp u$. The trace of their Gram matrix is already $d$. At the base point the $z$-derivatives can be chosen to span the trace-free real symmetric matrices. In fact a trace-free symmetric $B$ annihilating all such derivatives must have $Bu$ parallel to $u$ everywhere, by testing projected smooth fields against $r^2Bu$. Continuity and connectedness put $u$ in one eigenspace, and $\int r^2 uu^T=I$ forces that space to be the whole space. Thus $B=0$.

Choose a basis of derivatives (empty for $d=1$). The implicit function theorem with $r_*$ an $L^2$ parameter solves the trace-free Gram equations near zero. The first-order Gram defect at $z=0$ tends to zero with $j$ because the orbital tangent $u(u\cdot b)+v_j$ tends to $b$, which is orthogonal to the occupied space componentwise. Hence $z'(0)\to0$. The normalized direction fields depend smoothly in $W^{1,\infty}$ on the finite parameters near zero, so (3) yields the claimed $H^1$ expansion after taking determinants. This proves recovery.

### 2.2. Quadratic minimization

At density $n_\lambda$ choose a kinetic minimizer $Y_\lambda$ of least repulsion and fix its phase by nonnegative overlap. Its $A$-energy is bounded above by that of $\Psi_\lambda$, since the external energy is fixed. Thus $Y_\lambda=c_\lambda\Phi+\lambda y_\lambda$, $y_\lambda\perp\Phi$ bounded in form norm, $c_\lambda=1+O(\lambda^2)$. Any weak limit $y$ satisfies $Dy=Dg$ by the $L^1$ density expansion. The unique minimum-norm solution is $p$. Recovery with $w=p$ gives $\limsup\|y_\lambda\|_A\le\|p\|_A$, first taking $\lambda\downarrow0$, then $j\to\infty$. Consequently $y_\lambda\to p$ strongly in form norm.

For any such bounded tangent $y_\lambda$, the energy of $H_0+\lambda W$ after subtracting $E_0+\lambda\langle W\rangle_\Phi$ is

$$
 \lambda^2\big(\|y_\lambda-g\|_A^2-\|g\|_A^2\big)+o(\lambda^2)
$$

by form continuity. Subtracting the energy of $Y_\lambda$ from that of $\Psi_\lambda$ gives $C_\lambda[n_\lambda]$, proving (2). At the fixed density $n^0_m$ the unique kinetic minimizer up to phase is $\Phi$. The constrained interacting minimizer again has bounded tangent, by comparison with $\Phi$ and the unconstrained ground energy and gap (or absorb the linear cross term by completing the square). Its weak limit belongs to $L$. The quadratic minimum on $L$ is attained at $g-p$. For recovery here one needs doubles as well. We give the details next.

Approximate the real double component in $H^1$ by finite sums $B$ of double replacements with smooth compactly supported virtual spin orbitals orthogonal to the base occupied space. Such virtuals are form dense there by correcting finitely many overlaps using compact smooth dual test functions. Tensor products are form dense before antisymmetrization (e.g. approximate smooth compact functions on boxes by Fourier series), and the occupied and virtual projections are bounded in $H^1$. Keep the spectator orbitals in $B$ fixed. For a nearby real spatial orbital list $f\in(H^1)^d$ correct each virtual in $B$ by the same dual test functions to be orthogonal to both spin copies of $f$. The finite overlap matrix remains invertible. Call the sum $B(f)$. Its norm squared and density depend smoothly on $f$, the latter in a finite span of products of base and compact test orbitals. Each such product divided by $r^2$ is in $W^{1,\infty}$. For the determinant part prescribe

$$
       r_*(f,\lambda)
       =r\left(\frac{1-\lambda^2 n_{B(f)}/(2r^2)}
                          {1-\lambda^2\|B(f)\|^2}\right)^{1/2}.
$$

The density here is quadratic without normalization. The formula defines a smooth $H^1$ parameter near $(\phi,0)$, equals $r$ at zero and has zero first derivative there. Its square integrates to $d$. Apply the preceding direction and Gram construction for the single component of $g-p$ with this radius. Solve for $f$ equal to the resulting list by the implicit function theorem in $H^1$, since the list's derivative in the input $f$ at zero vanishes. The state

$$
 \sqrt{1-\lambda^2\|B(f)\|^2}\,\Phi(f)+\lambda B(f)
$$

is normalized with density $n^0_m$. Both cross terms vanish by the two virtual factors orthogonal to all orbitals of $\Phi(f)$, even for a one-body test. Its tangent is the recovered single plus $B$. Taking the approximations to their limits proves the matching upper bound in the quadratic minimization. This finishes (2) for both paths.

**Kinetic and potential contributions.** Write $T_C(N,Z)$ for the true ground kinetic energy minus $F_0[n_{N,Z}]$, and $W_C(N,Z)$ for the true repulsion minus $F'_{0+}[n_{N,Z}]$. For fixed $m$ the proof gives separately

$$
 \lim_{Z\to\infty}T_C(N_m,Z)=\|g-p\|_A^2,\qquad
 \lim_{Z\to\infty}W_C(N_m,Z)=-2\|g-p\|_A^2 .
$$

Indeed the external energies of $\Psi_\lambda$ and $Y_\lambda$ cancel, so their kinetic difference divided by $\lambda^2$ tends to $\|g\|_A^2-\|p\|_A^2$. Dilation gives the first identity, and subtracting it from (2) gives the second. Their respective leading coefficients in units of $N_m\log N_m$ are consequently $A_C$ and $-2A_C$.

## 3. Reduction to two spectral sums

Use the spatial one-body operator and projections

$$
 h=m^{-1},\quad H=-h^2\Delta/2-|x|^{-1},\quad
 \mu=-1/2,\quad P=1_{H\le\mu},\quad Q=1-P.
$$

The original charge-one coordinate is $h^{-2}x$, so one-body energies and the pair multiplier $V(x,y)=|x-y|^{-1}$ both acquire a common factor $h^2$ relative to these new operators. The occupied shell $n$ now has energy $E_n=-1/(2h^2n^2)$. Denote the exchange operator by $K(x,y)=P(x,y)/|x-y|$ per spin. On Hilbert-Schmidt operators from $P$ to $Q$, let $D_1$ be output energy minus input energy. On maps from $P\otimes P$ to $Q\otimes Q$ let $D_2$ be the corresponding sum of two differences. These are commuting spectral differences in the left and right factors, with lower bounds $c h$. Write

$$
 M=(Q\otimes Q)V(P\otimes P),\quad J f(x,y)=f(y,x),\qquad
 \mathcal D_h=2\langle M,D_2^{-1}M\rangle_{\rm HS}
              -\operatorname{Re}\langle M,D_2^{-1}MJ\rangle_{\rm HS},
 \qquad
 \mathcal S_h=2\langle QKP,D_1^{-1} QKP\rangle_{\rm HS}.
$$

Here $MJ$ swaps the input indices. All these expressions include the continuous virtual spectrum. Hardy's inequality and finite input rank give the Hilbert-Schmidt assertions for $M,QKP$.

We claim

$$
                 h^2\mathcal D_h\le\|g-p\|_A^2
                     \le h^2(\mathcal D_h+\mathcal S_h).           \tag{4}
$$

Indeed doubles belong to $L$. With ordered spin indices their sum has weight $1/4$ times the squared antisymmetrized matrix element. In the spatial notation the two squares each have spin multiplicity four, the interference multiplicity two, giving $2|M|^2-\operatorname{Re}\overline M(MJ)$ after summing symmetrically. This is $\mathcal D_h$ after division by the positive gap. For singles, contraction of the occupied orbitals leaves the local Hartree multiplier of $2P(x,x)$ minus $K$ on each spin. Any real local multiplier paired with a vector in $L$ gives zero real part by the definition of $D$. Thus projecting onto the single part of $L$ discards the Hartree response and can only decrease the exchange response norm. The two copies give the stated $\mathcal S_h$. These contraction rules follow by expanding the determinants along the interacting pair, with the unmatched orbitals forced equal by orthogonality. Each squared matrix element divided by a gap carries one net $h^2$. This proves (4).

We will show

$$
 h^5\mathcal S_h=o(\log(1/h)),\qquad
 h^5\mathcal D_h\sim
 \frac{2(1-\log2)}{3\pi^4}
       \left(\int_\Omega k(x)^3\,dx\right)\log(1/h),             \tag{5}
$$

where $\Omega=\{0<|x|<2\}$ and $k(x)=\sqrt{2/|x|-1}$ there.

## 4. Global estimates, including the nucleus and continuum

Throughout, $C$ denotes a constant independent of $h$ and the energy scale $t$, with fixed test functions allowed in it. We use half-open dyadic bins $t\le D_i<2t$, $t=2^j$, $j\in\mathbb Z$. Nonempty bins satisfy $t\ge c h$.

### 4.1. Shell bounds

Write $\rho_n$ for the spinless diagonal of shell $n$. With $s=2|x|/(h^2 n)$ one has

$$
 \rho_n(x)=\frac{e^{-s}}{\pi h^6 n^4}\sum_{j=0}^{n-1}L_j(s)^2
 \le \frac{C}{h^6 n^3}(1+|x|/h^2)^{-1/2}
                          e^{-c|x|/(hn)^2}.                     \tag{6}
$$

For the identity, the normalized hydrogen radial functions and the spherical harmonic addition formula give in place of the sum

$$
 \sum_{l=0}^{n-1}(2l+1)\frac{(n-l-1)!}{(n+l)!}
                  s^{2l}[L_{n-l-1}^{2l+1}(s)]^2.
$$

Hold $s$ fixed and sum with weights $z^{n-1}$, $0<z<1$. The [Hille–Hardy identity, DLMF 18.18.27](https://dlmf.nist.gov/18.18.E27) gives

$$
 \frac{e^{-2sz/(1-z)}}{(1-z)s\sqrt z}
 \sum_{l\ge0}(2l+1)I_{2l+1}(a),\qquad a=2s\sqrt z/(1-z).
$$

The Bessel recurrence telescopes the sum to $aI_0(a)/2$, giving the generating function of the asserted partial sums by the same identity at index zero. Continuity handles $s=0$. For the bound, majorize the finite sum by $e\sum_{j\ge0}z^jL_j(s)^2$ at $z=e^{-1/n}$. Since $I_0(a)\le C e^a/\sqrt{1+a}$ by its angular integral, the remaining exponential is $\exp[-s(1-\sqrt z)/(1+\sqrt z)]$. This proves (6).

Let $P_t=1_{\mu-2t\le H\le\mu}$ and $b_t(x)=h^3P_t(x,x)$. For $r=|x|>0$,

$$
 b_t\le C e^{-cr}\min\{(t+h)r^{-1/2},r^{-3/2}\},
 \qquad h^3 P(x,x)\le C e^{-cr}\min\{h^{-3},r^{-3/2}\}.          \tag{7}
$$

Indeed $n\ge h^{-1}(1+4t)^{-1/2}$ in $P_t$, so the sum of $n^{-3}$ there is $O(h^2(t+h))$ by integral comparison including the endpoint (for $t\ge1$ use the full tail from the first index). In the full sum, $\sum_{n\le m}n^{-3}\exp(-cr/(hn)^2)\le C e^{-c'r}\min(1,h^2/r)$ by grouping $n$ dyadically. These give (7). In any fixed bounded multiple of a small window about $\mu$, an interval of length $w$ on either side has scaled density bounded by $C(w+h)e^{-cr}r^{-1/2}$ since the indices are comparable to $m$ and their spacing in energy is comparable to $h$.

### 4.2. Bounds on one doubles bin

The estimates needed, with the bin indicator denoted by $B_t$ on the doubles space, are

$$
 \frac{h^5}{t}\|B_tM\|_{\rm HS}^2\le
 \begin{cases}C,&ch\le t\le1,\\
 C(1+\log t)t^{-3/2},&t\ge1.
 \end{cases}                                                   \tag{8}
$$

Both input orbitals are in $P_t$. Split $V=V_a+U_a$ using $V_a(z)=\eta(|z|/a)/|z|$, $z=x-y$, for a smooth nonincreasing cutoff equal to one up to 1 and zero from 2 onwards. The near part has squared norm at most $C h^{-6}a\|b_t\|_2^2$ by discarding output restrictions and integrating $V_a^2$. For the far part multiply the matrix elements by $D_2$, i.e. take the commutator with $H_x+H_y$, then use $D_2\ge t$ on the bin. This gives the bound

$$
 C h^{-6}\left[
  \frac{h^2}{t^2 a}\|b_t/r\|_{3/2}\|b_t\|_3+
  \frac{h^4}{t^2 a^3}\|b_t\|_2^2
 \right]                                                       \tag{9}
$$

on its squared norm. In detail, the first derivative terms are bounded before integration by using the scaled kinetic density $\tau=h^3\sum_{i\in P_t}|h\nabla\phi_i|^2$, where now $\phi_i$ are scaled eigenfunctions. One has $\tau\le 2 b_t/r+(h^2/2)\Delta b_t$ distributionally by the eigenvalue equation. Majorize $|\nabla U_a|^2$ by $C(a^2+|z|^2)^{-2}$. Move the Laplacian to this majorant by parts. Its Laplacian in absolute value and $|\Delta U_a|^2$ are bounded by $C(a^2+|z|^2)^{-3}$. Their $L^1$ scales are $a^{-3}$, versus $a^{-1}$ for the first majorant. Hölder and convolution give (9). The commutator is legitimate on the finite input space as $U_a$ is smooth with bounded derivatives.

For $t\le1$, both norm products in (9) are $O(t^2)$ by (7). Take $a=h/t$. Moreover taking $a=R h/t,\ R\ge1$, the far part alone satisfies

$$
            (h^5/t)\|B_t (Q\otimes Q)U_a(P\otimes P)\|_{\rm HS}^2
                    \le C/R.                                   \tag{10}
$$

For $t\ge1$, splitting the radial integrals at $1/t$ gives $\|b_t\|_2^2\le C(1+\log t)$, $\|b_t/r\|_{3/2}+\|b_t\|_3\le C\sqrt t$. Taking $a=h/\sqrt t$ proves (8). All the low-bin estimates remain valid with any fixed positive lower and upper multiples of $t$ as bin edges, with adjusted constants. In particular the proof did not replace the virtual continuum by bound states.

## 5. A local spectral calculation at two lengths

We give details of the short-time argument because a fixed-energy Weyl remainder taken separately at the edges of a shrinking window need not resolve the off-diagonal signal. For related smooth-potential propagator methods see [Universality for free fermions and the local Weyl law for semiclassical Schrödinger operators](https://arxiv.org/abs/2109.02121), §2, especially Proposition 2.11 in the preprint. The construction below is local away from the Coulomb pole.

Fix $0<\epsilon<1$. In this section and the bin limits take **any sequence**

$$
       h\downarrow0,\quad t\downarrow0,\quad t\ge h^{1-\epsilon},
                         \qquad \ell=h/t.
$$

For real $f\in C_c^\infty(\mathbb R)$ put $F_f=f((H-\mu)/t)$ with integral kernel denoted by the same letter. Uniformly on compact subsets of $\Omega$, for bounded $z$,

$$
 \frac{h^3}{t} F_f(x,x+hz)\ \longrightarrow\
  \frac{k(x)}{(2\pi)^3}\int_{S^2}e^{ik(x)\omega\cdot z}\,d\omega
                            \int f(u)\,du.                       \tag{11}
$$

For $z$ in a fixed compact annulus away from zero there are real phases $\theta_h(x,z)$ independent of $f$, converging smoothly there to $k(x)|z|$, such that

$$
 \frac{h^3}{t^2} F_f(x,x+\ell z)
 = \frac{1}{2\pi^2|z|}\int f(u)
       \sin\!\left(\frac{\theta_h(x,z)}{t}
                         +\frac{u|z|}{k(x)}\right)du +o(1).
                                                                    \tag{12}
$$

On each bounded ball in $z$ the left side in (12) is bounded by $C/(t+|z|)$. We also use

$$
 h^3P(x,x+hz)\longrightarrow (2\pi)^{-3}
                  \int_{|p|\le k(x)} e^{ip\cdot z}\,dp             \tag{13}
$$

locally uniformly for bounded $z$.

### 5.1. Proof of the kernel formulas

Here are the localization and error details. For energies $E$ in a compact negative interval and $y$ in the spatial compact set one can replace $\delta_y$ on the input side by the column

$$
      (2\pi h)^{-3}\beta(x)\int e^{i(x-y)\cdot p/h}\chi(p)\,dp
$$

where $\beta=1$ on a neighborhood of the set and is smooth with compact support away from zero, and $\chi$ is smooth, compact and one on a sufficiently large ball. The error after the spectral multiplier is $O(h^\infty)$ pointwise there. Indeed for each normalized eigenfunction, on the excluded momenta, pairing $\beta e^{ix\cdot p/h}$ with it is $O_J(h^J\langle p\rangle^{-J})$ for every $J$. To verify this, conjugate $H-E$ by the exponential. Divide $\beta$ by $|p|^2/2-1/|x|-E$ on its support, apply $H-E$ to the resulting oscillatory function and pair with the eigenfunction. The residual amplitude gains $h/\langle p\rangle$ with all fixed spatial derivatives by the product rule. Iterate and integrate over excluded momenta. There are $O(h^{-3})$ eigenfunctions in the interval and their pointwise bounds are polynomial by (6). This proves the replacement, also for fixed smooth multipliers supported in such an interval.

Use spectral Fourier inversion on this column with a smooth time cutoff $\chi_0(s)$ equal to one near zero, supported in a sufficiently short fixed interval. The multiplier kernel is then, to arbitrary power accuracy,

$$
 \frac1{(2\pi h)^4}\int f((E-\mu)/t)\chi_0(s)
        e^{i(S(s,x,p)-y\cdot p+sE)/h}a(s,x,p;h)\,dp\,ds\,dE.      \tag{14}
$$

Indeed the omitted time integral, after energy integration, has a rapidly decreasing factor $(t/h)\widehat f(st/h)$ up to sign and phase. Since $t/h\ge h^{-\epsilon}$, unitarity in the graph norm of $H$ bounds this tail to every power. Graph norm controls point evaluation with a polynomial loss in $h^{-1}$ by Hardy, interpolation and $H^2$ embedding, and the column graph norm is polynomial as well.

For completeness the propagator in (14) is obtained by solving

$$
 S_s+|\nabla_x S|^2/2-1/|x|=0,\quad S(0,x,p)=x\cdot p
$$

on the short flow from the support of $\beta\chi$. Smoothly extend the potential outside a slightly larger annulus for the construction. The characteristic map from initial position at fixed $p$ to final position is the identity at time zero and stays locally invertible with uniformly small derivative change, giving the smooth solution there. The transport operator is
$\partial_s+\nabla S\cdot\nabla+\Delta S/2$.
Take the leading amplitude transported from $\beta\chi$ and for each successive power of $h$ solve the transport equation with source $i\Delta a_{\rm previous}/2$ and zero initial value. All supports stay away from the pole. Direct substitution into $ih\partial_s-H$ leaves a residual of arbitrarily high order by taking sufficiently many terms, even in graph norm after the polynomial Fourier prefactor. Duhamel's formula and the same graph bound justify (14) for the original $H$. In particular only short times in a smooth region have been used.

Near $\mu$ on the chosen compact set put $k_E=\sqrt{2(E+1/|x|)}$. Set $p=\rho\omega$. At $x=y$ the stationary point in $(s,\rho)$ is $(0,k_E)$, Hessian determinant $-k_E^2$ and signature zero. The time support can be chosen so that for nearby $x,y$ this is the only branch. In fact the time derivative forces $\rho$ near $k_E>0$, and the radial derivative then determines small $s$ by the implicit function theorem. Away from it one integrates by parts, using the time derivative also near $p=0$. Ordinary stationary phase with smooth compact parameters reduces the fixed-$E$ integrand to

$$
 (2\pi h)^{-3}\int_{S^2}
              e^{i\psi(E,x,y,\omega)/h} b(E,x,y,\omega;h)\,d\omega,
$$

up to any prescribed power by taking enough terms. The amplitude has a smooth expansion with leading value $k_E$ at $y=x$ (radial Jacobian $k_E^2$ divided by $k_E$). The phase is $k_E(x-y)\cdot\omega+O(|x-y|^2)$ with smooth Taylor remainder. These computations already yield (11).

For $d_0=|x-y|>0$ the phase divided by $d_0$ is smooth in distance and direction down to zero. It has just two nondegenerate angular critical points near the poles, with limiting Hessians $\mp k_E I_2$. Their critical values before division are $+D_E(x,y)$ and $-D_E(x,y)$, since $S(-s,x,-p)=-S(s,x,p)$ and the original phase changes sign. Here

$$
 D_E=d_0(k_E+O(d_0)),\qquad \partial_E D_E=d_0(1/k_E+O(d_0))
$$

with smooth remainders. Angular stationary phase for $d_0/h\ge1$ gives the leading angular integral $4\pi(h/d_0)\sin(D_E/h)$, with error $O((h/d_0)(d_0+h+h/d_0))$. The signs come from the two signature factors $\mp i$. For $d_0\le h$ use the bounded integral. Integrate over $E=\mu+tu$ and set $y=x+\ell z$. Taylor expansion **in energy only** gives (12) with $\theta_h=D_\mu(x,x+\ell z)/\ell$ and phase error $O((t+\ell)|z|)$, plus the stated ball bound. In particular a spatial phase error $O(\ell^2/h)$ has not been discarded.

For (13), a smooth fixed compact negative energy multiplier $b_0(H)$ on the microscopic scale has the limit in (13) with the indicator replaced by $b_0(|p|^2/2-1/|x|)$. In (14) use $b_0(E)$ and set $s=h v$, then integrate in $E$ and use rapid decay and dominated convergence. This works through local turning energies as well. Approximate the indicator by such functions, cutting at $-L$ and smoothing near $\mu$. The upper-edge error is $O(w+h)$ after scaling for smoothing width $w$, by (7) and kernel Cauchy-Schwarz. For the lower tail sum (6) over $hn\le C/\sqrt L$, retaining half the exponential to obtain $O(e^{-c_K L})$ on each spatial compact $K\Subset\Omega$. This proves (13).

### 5.2. Tightness and bulk exhaustion

The rescaled kernels $G_f(x,z)=(h^3/t^2)F_f(x,x+\ell z)$ satisfy

$$
 \int |G_f(x,z)|^2\,dz=(h^3/t) F_{f^2}(x,x)
                  \longrightarrow \frac{k(x)}{2\pi^2}\int f^2.    \tag{15}
$$

All this mass is captured by bounded annuli in $z$ as their radii tend to zero and infinity. Indeed on each such annulus (12) squared has average

$$
        \frac{1}{8\pi^4 |z|^2}
              \left|\int f(u)e^{iu|z|/k(x)}du\right|^2 .
$$

The other term integrates to zero in the limit by nonstationarity in the radius, uniformly on the spatial compact. Integrating the average over all $z$ gives the right side of (15) by one-dimensional Plancherel and reality of $f$. Positivity proves uniform tightness. We will only need this $L^2$ control at large separations.

For nonnegative smooth $f$ the total scaled mass $(h^3/t)\operatorname{Tr} F_f\to\int f$. Indeed $(H-\mu)/t$ on the relevant shell $n$ has value $(hn-1)/t+O(t)$, with Riemann mesh $h/t$ and multiplicity $n^2$. The limit is exhausted inside $\Omega$ by (11) since

$$
 \int_\Omega k\,dx=2\pi^2,\qquad
 \int_\Omega k^3\,dx=2\pi^2.                                    \tag{16}
$$

Both follow by $r=2s$ and the beta integral. The scaled diagonal outside an increasing compact exhaustion of $\Omega$ is consequently small in $L^1$ in the iterated limit, and also in $L^2$ by the uniform $L^3$ bound from (7). This applies to sharp subwindows by smooth majorization. It avoids assuming regularity at the turning surface.

## 6. The singles term is sublogarithmic

Here are details allowing a singular exchange kernel and the sharp occupied projector. Write $\|\cdot\|_2$ for the Hilbert-Schmidt norm of operators in this section. For $t\ge ch$,

$$
                  h^3\|h K P_t\|_2^2\le C\min(t,1).             \tag{17}
$$

First, the kernel $hP(x,y)U_a(x-y)$ defines an operator of norm at most $C h/a$. In fact $U_a$ decomposes into smooth rescaled annuli by telescoping the cutoff at doubled radii. The $L^1$ norms of their Fourier transforms sum to at most $C/a$ by scaling. Multiplying a projection kernel by a plane wave of $x-y$ is unitary conjugation.

On an input annulus $s\le |y|<2s$ use $a=h\sqrt{s}/8$. The complementary near kernel restricted to this input has norm at most $C/\sqrt{s}$ by Schur's test. For $s\ge h^2$, $|x|\asymp s$ on its support and $|P(x,y)|\le C h^{-3}s^{-3/2}$ by (7) and Cauchy-Schwarz. Integrating $hV_a$ costs $O(ha^2)$. For $s<h^2$ use $C h^{-6}$ for the kernel of $P$, giving $C h^{-3}s\le C/\sqrt{s}$. The far bound is also $C/\sqrt{s}$. Sum by the triangle inequality over dyadic $s$, multiplying each bound by the square root of the $b_t$ mass there. For $s\le1$ these products are bounded by $C\sqrt t\,s^{3/4}$ if $t\le1$, and by $Cs^{1/4}$ otherwise. For $s\ge1$ there is exponential decay in $s$ and the same respective $\sqrt t$ or constant factor. This proves (17).

Now take a sequence as in §5. There is a local scalar approximation in the following sense. For every $\delta>0$ a real $b\in C_c^\infty(\Omega)$, independent of the sequence parameters, can be chosen so that

$$
        \limsup (h^3/t)^{1/2}\|(hK-b)P_t\|_2\le\delta .           \tag{18}
$$

To see this, first insert a smooth spatial cutoff $\xi$ on the input of $hK$, supported compactly inside $\Omega$, equal to one on a large compact subset and between zero and one. The omitted piece is small in the norm of (18) by the summable estimates just given at small and large radii and §5.2 on the remaining finitely many annuli. Then keep just the near kernel with $a=Lh$ for large fixed $L$, at cost $O(1/L)$ by the Fourier bound and $\operatorname{Tr} P_t\le C h^{-3}t$. Denote this truncated operator, including $\xi$, by $T_L$.

In the variable $y=x+hz$ its kernel times $h^3$ tends by (13) to

$$
 B_L(x,z)=\xi(x)\frac{\eta(|z|/L)}{|z|}
                 (2\pi)^{-3}\int_{|q|\le k(x)}e^{iq\cdot z}\,dq.
$$

The support is in a fixed spatial compact inside $\Omega$ for small $h$, with $|z|\le 2L$, and the bound is $C_L/|z|$. Consequently for $f\ge0$ smooth compact and a smooth real multiplier $b$ of compact bulk support,

$$
 \lim\frac{h^3}{t}\|(T_L-b)F_f^{1/2}\|_2^2
  =\int dx\,\frac{k(x)\int f}{(2\pi)^3}
       \int_{S^2}\left|\int B_L(x,z)e^{ik(x)\omega\cdot z}dz-b(x)\right|^2
                                   d\omega .                    \tag{19}
$$

Indeed expand the square with kernel $F_f(x+hz,x+hz')$, applying (11) and dominated convergence, with the multiplier terms given by setting the corresponding $z$ to zero. The inner Fourier integral is real and independent of $\omega$ by radial symmetry in $z$. Take $b$ equal to that integral, smooth by rescaling the $q$ ball and differentiating on the bulk compact. With $f\ge1$ on $[-2,0]$, (19) bounds the required sharp-window norm by positivity. This proves (18).

A smooth multiplier itself obeys

$$
 \frac{h^3}{t}\|1_{[t,2t)}(D_1) Q b P\|_2^2
 \le \frac{h^3}{t^3}\|[H,b]P_t\|_2^2\le C_b(h/t)^2 .
$$

Use the product rule and the integrated kinetic bound of §4.2 (or $\|h\nabla\phi_i\|^2=-2E_i$ for an eigenstate by dilation). Thus (18) gives a vanishing normalized contribution $h^5$ times the singles sum on one such bin. On every bin the bound is $C\min(t,1)/t$ by (17). The dyadic averaging in §8 proves the first part of (5).

## 7. The doubles coefficient on one bin

For a sequence as in §5 use four scaled nonnegative spectral variables on $M$ given by

$$
 u_i=(\mu-E_{{\rm in},i})/t,\quad
 v_i=(E_{{\rm out},i}-\mu)/t,\quad
 d=u_1+v_1+u_2+v_2=D_2/t .
$$

Use the order $(u_1,v_1,u_2,v_2)$ and Lebesgue measure $d^4w$ in these variables. For a test function $F$ of the four variables set

$$
 \nu_h(F)=(h^5/t)\langle M,F M\rangle_{\rm HS},\qquad
 \sigma_h(F)=(h^5/t)\operatorname{Re}\langle M,F MJ\rangle_{\rm HS}.
$$

These are a positive measure and a signed measure. The latter in absolute variation is dominated by half the sum of $\nu_h$ and its input swap, by Cauchy-Schwarz in the joint spectral representation. We prove on $1/2<d<3$, including the coordinate faces, the weak limits against continuous compactly supported tests

$$
 \begin{aligned}
 d\nu &=\frac{1}{2\pi^4}\int_\Omega dx
        \int_0^\infty\frac{dq}{q^4}\,
         1_{\{u_1+v_1<k(x)q,\ u_2+v_2<k(x)q\}}\, d^4w,\\
 \sigma&=0.
 \end{aligned}                                                   \tag{20}
$$

The first formula is a mixture of densities on the nonnegative orthant. The measure is finite on the indicated band by (16), since the larger pair sum is at least $d/2$.

### 7.1. Truncations

First use product tests $\prod_{i=1}^2 f_i(u_i)g_i(v_i)$ with smooth compact supports in the positive half-line whose joint support lies in the band. Equations (8)–(10) and Cauchy-Schwarz allow replacing $V$ in both factors by the near kernel $V_{R\ell}$ at cost $O(R^{-1/2})$ in the forms, uniformly for $R\ge1$. The same estimates apply after swapping the input. For fixed $R$ we can further insert $\xi(x)\xi(y)$ into the near multiplier with $\xi$ as in §6, at a cost going to zero as its region of equality to one exhausts $\Omega$. Indeed the squared normalized error is bounded by

$$
 C R\,\|(1-\xi)b_{C t}/t\|_{L^2}\,\|b_{C t}/t\|_{L^2}
$$

by the near estimate of §4.2 applied on the input, with a fixed sufficiently large $C$. This tends to zero in the iterated limit by §5.2. The constants in this spatial approximation may depend on $R$. Denote the resulting multiplier by $V_*$, and put $w_R(z)=\eta(|z|/R)/|z|$.

### 7.2. Direct and crossed traces

For clarity, let $A_i=F_{f_i(-\,\cdot)}$ and $C_i=F_{g_i}$. They are supported in $P$ and $Q$ respectively. After truncation the direct integral is

$$
 \frac{h^5}{t}\int V_*(x,y)V_*(x',y')
      A_1(x,x')A_2(y,y') C_1(x,x')C_2(y,y')\,dx\,dy\,dx'\,dy'.      \tag{21}
$$

All kernels are real symmetric. The crossed integral replaces the two input factors by $A_1(x,y')A_2(y,x')$ with the variables on the first copy indexing the input energies. This follows by expanding both matrix elements and summing each index separately.

Put $y=x+\ell z,\ x'=x+\ell a,\ y'=y+\ell b$. Then $|z|,|z+b-a|\le2R$. The Jacobian, two Coulomb factors, four kernel factors and external normalization give

$$
                 \ell^9\ell^{-2}(t^2 h^{-3})^4 h^5/t=1 .
$$

We may initially restrict $|a|,|b|\le L$ and let $L\to\infty$ afterwards. Here are details justifying this and the oscillatory limits.

**Large displacements.** For the excluded region use $2|V_* V_*'|\le |V_*|^2+|V_*'|^2$, retaining both support restrictions. For the first square fix $x,y$. Use Cauchy-Schwarz in $x',y'$ between the input pair and the output pair. In scaled variables each pair has bounded $L^2$ norm by (15), a product of two row bounds even when the endpoints are crossed. The output pair has vanishing tail by (15). For the second square use the other endpoints as fixed. The integral in $z$ of $w_R^2$ is finite. This proves the tail claim uniformly in the limiting sense.

**Coincidences.** On bounded sets (12) majorizes the direct integrand, up to constants, by

$$
       |z|^{-1}|z+b-a|^{-1}|a|^{-2}|b|^{-2}.
$$

The first two factors have uniformly bounded integral in bounded $z$ by Cauchy-Schwarz. The crossed bound has the last two factors replaced by $1/(|a||b||z+b||a-z|)$. Use twice-product bounded by sum of squares on the two kernel pairs. The second resulting bound is integrable by swapping $x',y'$, which changes the scaled displacements to $z+b,a-z$ and reverses $z+b-a$. This supplies integrable majorants independent of $t,h$. Thus neighborhoods of coincident points can be removed at arbitrarily small cost.

**Oscillatory terms.** On separated compact sets, insert (12). All phases in the exponentials divided by $t$ have smooth numerators converging with their derivatives. In the direct trace a pair on the same edge has identical phase for both multipliers. Terms with uncancelled phase on either edge integrate to zero by nonstationarity in its displacement, since the limiting nonzero part is a sum of signed $2k(x)|a|$ and/or $2k(x)|b|$. In the crossed trace the limiting numerator divided by $k(x)$ is

$$
              \pm|a|\ \pm|b|\ \pm|z+b|\ \pm|a-z|.
$$

Its $a$-gradient cannot vanish unless $a,z$ are collinear, a null set. Remove a small neighborhood of that set by the same domination. On the remainder the gradients are bounded away from zero on compact pieces, so one integration by parts suffices with smooth cutoffs. Sharp cutoffs can be approximated in the majorant integral. Amplitudes depending on base points shifted by $\ell z$ converge uniformly there. This proves the zero crossed limit. In particular no random-phase hypothesis on eigenfunctions is required.

The surviving direct pair on a displacement $a$ has average

$$
 L_{fg,k}(a)=\frac{1}{8\pi^4|a|^2}
     \int_0^\infty\!\int_0^\infty f(u)g(v)
                           \cos((u+v)|a|/k)\,du\,dv .
$$

Thus the direct limit for fixed cutoffs is

$$
 \int dx\,\xi(x)^4\int dz\,da\,db\,
 w_R(z)w_R(z+b-a)L_{f_1g_1,k(x)}(a)L_{f_2g_2,k(x)}(b).             \tag{22}
$$

### 7.3. Fourier evaluation and sharp edges

Use $\widehat f(q)=\int e^{-iq\cdot x}f(x)\,dx$, with $q$ also denoting the length when scalar. For each $k>0$, the functions $L$ have an integrable inverse-square singularity and rapid decay at infinity by integration by parts in $u$. Thus the integral of absolute values in (22) at fixed $x$ is bounded by $\|w_R\|_2^2\|L_1\|_1\|L_2\|_1$. Radial transformation gives

$$
 \widehat L_{fg,k}(q)=\frac{1}{4\pi^2 q}
       \int f(u)g(v)\,1_{\{u+v<kq\}}\,du\,dv .                  \tag{23}
$$

Indeed the radial integral of $\sin(qr)\cos(\alpha r)/r$ is $\pi/2$ for $q>\alpha\ge0$ and zero for $0<q<\alpha$, by exponential damping and the arctangent integral. The damped integrals are uniformly bounded before taking limits. Also $\widehat w_R(q)\to4\pi/q^2$ for $q>0$, with bound $C/q^2$, by integrating the radial sine transform by parts and using the smooth cutoff.

By Plancherel the inner integral of (22) is the integral of $|\widehat w_R|^2\widehat L_1\widehat L_2$ against $d^3q/(2\pi)^3$. The absolute bound from (23), with absolute values on the tests, is integrable also in $x$ since the larger pair sum is bounded below on the support and $\int k^3<\infty$. Remove $\xi$ first, then take $R\to\infty$. The radial prefactor is

$$
       \frac{4\pi}{(2\pi)^3}\,(4\pi)^2
                  \left(\frac1{4\pi^2}\right)^2=\frac1{2\pi^4}.
$$

This proves (20) for the product tests.

For extension to the faces, any one scaled energy in $[0,\delta]$ costs at most $C R(\delta+h/t)$ in near **squared** normalized mass on the band. For an input index use the thin-interval version of (7) on that factor and the $O(t)$ bound on the other in the near estimate. For an output index take the adjoint, keeping both output energies within $3t$ of $\mu$, so for small $t$ both are negative. The far squared error is $C/R$ by (10). Use the sum of twice each bound, take the sequence limit, then $\delta\downarrow0$ and $R\to\infty$. This also controls the signed measure by its variation bound. Away from faces finite sums of the product tests approximate continuous compact tests uniformly by a partition of unity on small coordinate boxes inside the band. The masses are bounded by (8). This completes (20). Since $d=1,2$ are null for the limiting positive measure and its input swap, continuous approximation also works for $1_{\{1\le d<2\}}/d$ in both limits.

## 8. Summing the logarithm

On a single bin, $h^5$ times the contribution to $\mathcal D_h$ therefore tends to

$$
 \frac1{\pi^4}\int_\Omega dx\int_0^\infty \frac{dq}{q^4}
       \int_0^{kq}\int_0^{kq}
       \frac{\alpha\beta}{\alpha+\beta}
        1_{\{1\le\alpha+\beta<2\}}\,d\alpha\,d\beta .
$$

Here $\alpha=u_1+v_1,\ \beta=u_2+v_2$ each give a length factor from splitting the excitation energy, and the direct spin weight is two. Set $\alpha=kqX,\ \beta=kqY$. The $q$-integral becomes a logarithm of the ratio of the bin endpoints. The remaining unit-square integral is

$$
 I=\int_0^1\!\!\int_0^1\frac{XY}{X+Y}\,dX\,dY
     =2\int_0^1 X^2dX\int_0^1\frac{s}{1+s}ds
     =\frac23(1-\log2).
$$

Thus the single-bin constant is

$$
                     \frac{\log2}{\pi^4}\, I\int_\Omega k^3\,dx .
$$

For fixed $\epsilon$, the bins with $h^{1-\epsilon}\le t\le1/\log(1/h)$ have this limit uniformly, since every sequence in that range has the limit just proved. Their count divided by $\log(1/h)$ tends to $(1-\epsilon)/\log2$. The bins from $ch$ up to this range contribute $O(\epsilon\log(1/h)+1)$ to the normalized sums by (8), (17) and Cauchy-Schwarz for the swapped term. The bins above it through one contribute $O(1+\log\log(1/h))$ and the higher bins have a summable bound. The single-bin limit for singles is zero, as is that of the exchange interference. Letting $\epsilon\downarrow0$ proves (5).

Finally $h^3 N_m\to 2/3=\int_\Omega k^3/(3\pi^2)$ and $\log N_m=3\log(1/h)+O(1)$. By (2), (4) and (5) the magnitude of the common inner limit divided by $N_m\log N_m$ tends to

$$
        \frac{I\int_\Omega k^3}{\pi^4}\,
                    \frac{1}{3\cdot (2/3)}
          =\frac{2(1-\log2)}{3\pi^2}.
$$

This proves (1).

## 9. A restriction on the neutral extension

For the scaling in the question let $S_a(v,N_0)=(a^{4/3}v(a^{1/3}\,\cdot),aN_0)$ with positive integer $a$. Fix consistent ground-density choices for identical systems, or assume the proposed limit holds for all ground-density choices with the same value. Write $R=(v,N_0)$, $E_C(R)$ for its exact correlation energy, and

$$
 b_R(j)=\frac{E_C(S_jR)}{jN_0}+A_C\log j.
$$

Then

$$
                b_{S_aR}(j)= b_R(aj)-A_C\log a                 \tag{24}
$$

exactly, since $S_j S_a=S_{aj}$. Thus if $b_R$ converges, the coefficient exists on every integer rescaling of that reference and satisfies $B(S_aR)=B(R)-A_C\log a$. In particular universal equality of the proposed linear coefficients for all neutral references is impossible if the limits exist. The combination $B(R)+A_C\log N_0$ is invariant along these rescalings. This argument makes no claim about its dependence on geometry. For a one-center reference the same rule follows by taking the atomic expansion along multiples of its charge.

The open problem in [Seven Useful Questions in Density Functional Theory](https://arxiv.org/abs/2207.05794), §5.3, requires a joint large-electron, large-charge result. In scaled charge-one variables the physical neutral coupling is $1/N_m$, while (2) uses a limit at fixed $m$. The gap, tangent construction and perturbation errors in §2 have no estimate here that justifies this substitution. In particular (1) does not imply an $O(N_m)$ error even after the inner limit, and (24) does not give the atomic $B_C$.

## Verification scope

The accompanying exact-arithmetic program checks algebraic identities and estimates used in the argument, including the shell polynomials, scaling exponents, oscillatory normalization, spin contractions and the final interval. Its finite tests do not establish the functional-analytic or limiting arguments. Those are given above. No numerical data for interacting atoms enter the proof.

