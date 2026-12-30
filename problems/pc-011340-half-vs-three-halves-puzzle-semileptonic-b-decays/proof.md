# Two continuum tests of spin symmetry at small recoil in semileptonic B decay

**PC-11340 · Partial Result**

## 1. Result and scope

There is a way to test for an anomalous $1^+$ S wave without fitting either $1^+$ line shape. The measurement correlates the lepton quadrupole with the daughter direction in $D^*\to D\pi$. At the endpoint this gives the **physical** S and D intensities and their real interference in the spatial current, with no heavy-quark assumption. At a small nonzero recoil, ordinary averaging of the same three observables shifts the inferred S intensity down by a term of leading interest. A single signed angular weight removes that term. Independent moments on **the same recoil shell**, in either $D\pi$ or $D^*\pi$, predict the resulting matrix in a joint expansion in velocity and inverse masses.

In this paper S, P and D refer to the relative orbital motion of the observed hadron pair. The internal P-wave assignment of a quark-model excitation is a different use of the letter P. The channel subscripts $\pi$ and $*$ denote $D\pi$ and $D^*\pi$, respectively.

Here is the main prediction. Use $r=|\mathbf v_B|$ (spatial part of the four-velocity in the hadron-pair rest frame), match the bachelor pion energy $E$ in that frame, and set $b=1/(2m_b)$, $c=1/(2m_c)$. To tree level in current matching let

$$
 K_S=E(3b-c),\qquad K_D=2Ec,\qquad K=\operatorname{diag}(K_S,K_D).
$$

Write $G$ for the real Gram matrix of two arbitrary complex continuum amplitudes $s(E),d(E)$ in the normalization below. If $\lambda$ counts both inverse masses in hadronic units, the measurable matrices of Sec. 3 satisfy

$$
 \widehat G_a=G+O(\lambda+r^2),\qquad
 \boxed{\ \widehat B-K\widehat G_a K
       =O(\lambda^3+\lambda r^2+r^4),\quad a=\pi,*.\ }                 \tag{1}
$$

The endpoint matrix $\widehat B(0)$ is exact kinematically. The prediction for it uses HQET. Equation (1) includes the sign of the S–D interference and avoids division by the potentially small $3b-c$. Section 5 gives **inequalities with explicit constants** in terms of amplitude error budgets. The orders in (1) assume tree matching or the corresponding matched coefficients in Sec. 4. Omitted perturbative matching and nonuniform hadronic corrections must be budgeted separately.

For orientation, the leading reduced spatial spectral powers at $r=O(\lambda)$ are

| pair and wave | leading power |
|---|---:|
| $D\pi$, S | $r^2 G_{SS}$ |
| $D\pi$, D | $2r^2 G_{DD}$ |
| $D^*\pi$, S | $(3K_S^2+2r^2)G_{SS}$ |
| $D^*\pi$, D, summed over total spin | $2(3K_D^2+2r^2)G_{DD}$ |

Thus the ratio of S/D in the second channel to S/D in the first, for nonzero leading powers, is

$$
 \boxed{\ \mathcal R_{\rm lead}(E,r)=
 \frac{3E^2(3b-c)^2+2r^2}{12E^2c^2+2r^2}\leq 1\quad (0<b<c).\ }       \tag{2}
$$

Even complicated common S-wave dynamics cancel here. The inequality is for leading **matched differential** spectra with the stated matching convention. An excess in both channels can come from a large common $s$. An excess in the second relative to the prediction from the first tests spin breaking, the expansion, or the extraction itself. The inclusive Uraltsev sum is not used as an exclusive normalization. No inequality for the four full branching fractions follows.

## 2. Conventions and experimental access

Assume a spin-zero parent, the Standard Model left-handed current $J=V-A$, a massless neutrino, no real or virtual photon corrections, and a fixed charge channel with corresponding heavy-spin partners. Use an on-shell $D^*$ with its two-pseudoscalar decay as a spin analyzer (narrow-width approximation, including a definite assignment of the decay pion). No narrow-width assumption is made for an excited charmed meson. Backgrounds, acceptance, migration and the $D^*$ branching fraction must be removed. The theory refers to distributions before detector response.

Use relativistically normalized external states. Divide the hadronic matrix element by $\sqrt{m_B m_H}$, with $H=D,D^*$ the outgoing ground-state meson. Use the same pion normalization in both channels. In the pair rest frame write

$$
 v'=(1,\mathbf0),\quad v=(\sqrt{1+r^2},r e),\quad
 p_\pi=(E,\sqrt{E^2-m_\pi^2}\,n),\quad
 M_X=E+\sqrt{m_H^2+E^2-m_\pi^2},\quad q=m_Bv-M_X v'.
$$

Take $E>m_\pi$, $q^2>m_\ell^2$, away from the light-cone boundary. Matching $E,r$ need not match $M_X,q^2$. Use canonical spin axes, obtained by boosts without rotation from the pair frame into the $D^*$ and lepton-pair rest frames separately. In the latter let $H_i$ denote the reduced spatial current and $H_t$ its time component. For the vector channel $H_i(a)=H_{ij}a_j$ with a real unit analyzer $a$ in the $D^*$ rest frame. Either daughter direction can be used. Repeated Cartesian indices in tensor formulas are summed. Write $\langle\cdot\rangle$ for a normalized spherical average, with a subscript specifying the direction. Set

$$
 Q(n)=3nn^T-I,\quad N(n)a=n\times a,\quad
 F_{ij}(H)=\operatorname{Re}(H_i H_j^*)-\delta_{ij}|H|^2/3.
$$

The spatial spectral power $I_{X,L}$ is the squared norm of the degree-$L$ spherical harmonic projection **of the amplitude in $n$**, summed over current indices and physical $D^*$ polarizations when present, averaged over $n,e$. The $e$ average is redundant for a total rotational scalar. These powers are reduced densities. The removed factors can be specified without a convention for differential Jacobians. For four-body phase space use

$$
 d\Phi_4=(2\pi)^4\delta^4(p_B-\textstyle\sum p_i)
       \prod_i\frac{d^3p_i}{(2\pi)^3 2p_i^0}.
$$

Divide the rate per $d\Phi_4$ by
$(G_F^2 |V_{cb}|^2/2)(m_Bm_H)/(2m_B)\,4q^2(1-\rho)$, $\rho=m_\ell^2/q^2$.
In the cascade also divide the density per $d\Omega_a/(4\pi)$ by three times the daughter branching fraction, since $3\langle a_i a_j\rangle_a=\delta_{ij}$. At $r=0$ take limits after division by the phase-space density. There are no counts at a point of zero phase space.

Let $u$ denote the charged-lepton direction in the lepton-pair frame. The resulting density has the form

$$
 W(u)=|H|^2-(1-\rho)u_i u_j\operatorname{Re}(H_i H_j^*)+
       \rho |H_t|^2+\text{terms odd in }u .
$$

Indeed, with metric $(+---)$ the spin-summed symmetric tensor is
$8(p_\ell^\mu k^\nu+p_\ell^\nu k^\mu-g^{\mu\nu}p_\ell\cdot k)$
(where $k$ is the antineutrino momentum). This follows from the left-handed Dirac trace. Insert $|\mathbf p_\ell|=\sqrt{q^2}(1-\rho)/2$ and opposite three-momenta. The antisymmetric spatial tensor and time-space cross terms are odd. Thus

$$
 F_{ij}=-\frac{15}{2(1-\rho)}
       \left\langle(u_i u_j-\delta_{ij}/3)W\right\rangle_u,\qquad
 \langle W\rangle_u=\frac{2+\rho}{3}|H|^2+\rho |H_t|^2.             \tag{3}
$$

The spatial result works for either lepton separately. An angularly integrated massive-lepton rate needs the additional time power. For any homogeneous quadratic $f(a)$, in particular any component of $F(H(a))$,

$$
 f(v_0)=\left\langle
 \left[\tfrac{15}{2}(a\cdot v_0)^2-\tfrac32 |v_0|^2\right]f(a)
 \right\rangle_a .                                                   \tag{4}
$$

Both inversions follow by contracting the isotropic fourth moment
$\langle u_i u_j u_k u_l\rangle=(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/15$, fixed by tracing twice. Thus evaluations below at particular analyzer orientations are ordinary integrals, requiring no infinitesimal bins in $a$.

## 3. The observables and the cancellation

Fix axes with $z=n$ and $x,y$ completing a right-handed frame. Average over $e$ at fixed $n$, with $x,y$ independent of $e$. Operationally one can average over a uniform auxiliary rotation of $x,y$ about $n$ for each event. By rotational covariance this uses the usual polar angle of $e$ relative to $n$ and relative azimuths only. A choice forcing $e_y=0$ event by event would invalidate the averages below. Let $\Delta_{ij}=F_{ii}-F_{jj}$ (no sum). Use a vector argument for the analyzer in the star channel. For a triple $(T,L,R)$ form the symmetric matrix
$$
 {\cal C}(T,L,R)=
 U\begin{pmatrix}T&R\\R&L\end{pmatrix}U^T,\qquad
 U=\tfrac13\begin{pmatrix}2&1\\-1&1\end{pmatrix}.                    \tag{5}
$$
This converts transverse and longitudinal coefficients $t=s-d,\ l=s+2d$ into $s,d$. Use $\mathcal G(f,g)$ for the real Gram matrix with diagonal and off-diagonal entries $|f|^2, |g|^2,\operatorname{Re}(fg^*)$.

### Exact endpoint theorem

At zero recoil the most general spatial amplitudes allowed by rotations are
$$
 H_\pi(0)=p n,\qquad
 H_*(0,a)=\left[V_S I+V_D Q(n)+C N(n)\right]a .                    \tag{6}
$$
Indeed the stabilizer of $n$ fixes only its span and its commuting matrices are scalar and antisymmetric in the transverse plane with an independent longitudinal entry. The three tensors are of degrees $0,2,1$ in spherical harmonics. The label $V$ on the even terms agrees with the vector current by parity. No assumption about phases or mixing has been made.

Define $m=(x+z)/\sqrt 2$ and
$$
 {\cal P}=(\Delta_{xz}(x),\ \Delta_{zx}(z),\ 2F_{xz}(m)),\qquad
 w(e)=\frac{9-15e_y^2}{4},\qquad
 \widehat B={\cal C}\left(\langle w(e){\cal P}\rangle_e\right).        \tag{7}
$$
At $r=0$, in the order shown, the entries of $\mathcal P$ are
$|V_S-V_D|^2, |V_S+2V_D|^2,\operatorname{Re}[(V_S-V_D)(V_S+2V_D)^*]$.
The $C$ term lies along $y$ or vanishes in all three evaluations. Consequently
$$
 \widehat B(0)=\mathcal G(V_S,V_D),\quad
 I_{*,S}(0)=3\widehat B_{SS}(0),\quad I_{*,D}(0)=6\widehat B_{DD}(0).
$$
The factors follow from $\operatorname{tr} Q=0$, $\operatorname{tr} Q^2=6$. Also $\Delta_{zx}$ for $D\pi$ gives $|p|^2$ at zero recoil. With $\rho>0$ the second equation of (3) then gives $|H_{\pi,t}(0)|^2$, an S wave by rotations, though the subtraction is poorly conditioned for light leptons.

### Two independent slope measurements

For $r>0$ define $\widehat G_a=\mathcal C(T_a,L_a,R_a)$ by the following table. Here a subscript $a$ labels the channel, while a vector argument still selects the analyzer. Each entry is an integrand to be averaged over $e$ and divided by $r^2$.

| | $a=\pi$ | $a=*$ |
|---|---|---|
| $T$ | $\frac{15}4(e_x^2-e_y^2)\Delta_{xy}$ | $\frac{15}4(e_x^2-e_y^2)\Delta_{yx}(z)$ |
| $L$ | $\frac{15}2(e_z^2-e_x^2)\Delta_{zy}$ | $\frac{15}2(e_z^2-e_x^2)\Delta_{yz}(x)$ |
| $R$ | $15 e_x e_z F_{xz}$ | $-15 e_x e_z F_{xz}(y)$ |

To see what these measure, retain the entire endpoint (6) and add the leading spatial slopes
$$
 H_\pi=p n+rX,\qquad
 H_*(a)= H_*(0,a)+ir X\times a,\qquad
 X=(sI+dQ)e=(t e_x,t e_y,l e_z)^T.                                 \tag{8}
$$
Section 4 derives these slopes. Every table entry annihilates a constant and all terms linear in $e$. For the pion channel the slope products in the three rows of the table are $|t|^2(e_x^2-e_y^2)$, $|l|^2e_z^2-|t|^2 e_y^2$, and $\operatorname{Re}(tl^*)e_x e_z$, after removing $r^2$. The cross product in the star channel gives exactly the same three expressions with the displayed sign in $R$ included. Using $\langle e_x^4\rangle=1/5,\ \langle e_x^2e_z^2\rangle=1/15$ recovers $\mathcal G(s,d)$ from either channel.

For (7) there is a subtlety. Each component of $\mathcal P$ acquires **the same** quadratic term $-r^2|t|^2 e_y^2$. For example, $X\times x=(0,l e_z,-t e_y)$ and $X\times z=(t e_y,-t e_x,0)$. At $m$ the $x,z$ entries have opposite sign. The terms linear in $e$ average to zero. Thus in (8)

$$
 {\cal C}(\langle{\cal P}\rangle_e)
 =\mathcal G(V_S,V_D)-\frac{r^2 |s-d|^2}{3}
     \begin{pmatrix}1&0\\0&0\end{pmatrix}.
$$

The bias survives at the same order as the desired signal for $r\sim\lambda$. Solving $\langle w\rangle=1,\ \langle w e_y^2\rangle=0$ for an affine function of $e_y^2$ gives (7) and cancels it exactly. This is the minimum spherical $L^2$ norm solution of these two constraints, since any difference is orthogonal to $1,e_y^2$. This statement concerns the geometric norm only. Statistical optimality depends on the event density and detector.

## 4. Heavy-quark input and continuum derivation

### Assumptions

Use the following results and assumptions of heavy-quark effective theory (HQET) in a common velocity-label scheme. The tree current expansion and derivative identities can be compared with [hep-ph/9705467, Eqs. (2.7)–(2.15) and (3.5)–(3.10)](https://arxiv.org/abs/hep-ph/9705467). The spin decomposition and the application to continuum states are given here.

1. The static Lagrangian is $\bar h_v iv\cdot D h_v$, independent of heavy spin and flavor. At equal velocities the spin-flavor charge acts as the identity on the light state. Use scattering out-states with unitary strong evolution and the same pion convention in the two spin channels. The static ground doublet consists of a spectator heavy spin $1/2$ coupled to a light spin $1/2$. A ground meson plus an outgoing pion has this tensor product at infinity with the pion direction specified. Acting on the heavy spin commutes with static strong evolution. This does not imply elastic scattering or real production amplitudes.
2. The static equations of motion hold in the matrix elements. With the heavy rest phases removed the total derivative of a bilinear gives initial minus final residual momentum. At tree level the first derivative current is obtained by replacing the $b$ field by $(1+i\!\not D_\perp/(2m_b))h_v$ and the adjoint $c$ field by $\bar h_{v'}(1-i\overleftarrow{\not D}_\perp/(2m_c))$. The other first-order terms are insertions of the subleading HQET Lagrangian against the leading current. A common residual mass convention is understood.
3. Take the heavy limit at fixed $0<m_c/m_b<1$, with $E,m_\pi$ fixed on hadronic scales. The outgoing heavy field can be labeled by the **pair** velocity. Its residual spatial momentum includes the recoil against the pion. The energy gap above the static ground state at rest is $E$, since the asymptotic heavy meson kinetic energy vanishes. Spin splitting, changes of normalization and shifts of internal kinematics are higher-order effects. Assume smooth amplitudes in the components of $r e$, with uniformly bounded derivatives through third order near the endpoint, an ordinary HQET expansion through first order with bounded second-order remainders there, and commutation with the first recoil derivative. For continuum normalization one can first use packets and then take smooth density limits. Assume these operations are valid on the energy domain under consideration. Thresholds, sharp poles moving through a bin or an enhanced mixing denominator can invalidate uniform estimates. The finite bounds in Sec. 5 state precisely what needs to be controlled instead.

These assumptions include nonperturbative physics. They are not proven for the physical charm mass in this work. All dimensional orders below use a fixed hadronic reference scale. The powers of $\lambda$ describe the heavy-mass expansion at fixed ratio, independently of the small-$r$ expansion.

### Static spin and the first recoil derivative

Denote the two-spin singlet by $|0\rangle$ and choose Cartesian vector states $|a\rangle=\sigma_h^a|0\rangle$ for Cartesian basis labels $a$. A Pauli matrix on the light spin obeys $\sigma_l^j|0\rangle=-\sigma_h^j|0\rangle$. The static current acts on the heavy spin, times a matrix $F_{\rm light}$ from the initial to the asymptotic final light spin. At equal velocities the overlap with the ground-state-plus-pion scattering state vanishes by orthogonality to the ground state. Equivalently the spatial integral of the static charge has zero energy transfer whereas the gap is $E>0$.

The light overlap is odd under simultaneous inversion of $r e,n$ because the ground states have equal intrinsic parity and the additional pion has negative parity. In a canonical spin basis the linear coefficient in $r e$ must therefore be even in $n$. Among $2\times2$ spin matrices a term proportional to the identity would need a vector even in $n$, which does not exist. The tensor multiplying a Pauli matrix can contain only $I$ and $Q$ since $N$ is odd. Hence

$$
 F_{\rm light}=r e_k M_{kj}\sigma_l^j+O(r^2),\qquad M=sI+dQ.            \tag{9}
$$

This identifies the connection to the light-cloud quantum numbers. The first derivative of the overlap is a rank-one operator on the light degrees of freedom. From an initial $j=1/2$ it can reach only $1/2$ or $3/2$. In the asymptotic state the pion has spin zero, so coupling the final ground light spin $1/2$ to orbital zero gives only $1/2$. Coupling it to orbital two gives $3/2$ or $5/2$, of which the rank-one selection rule removes $5/2$. Thus $s,d$ probe the two static light sectors including their continuum. This argument does not assert that either sector is saturated by its lowest resonance.

The static spatial $V-A$ at common rest is $-\sigma_h^i$. Changes of spinor projectors or boosts at first order multiply a vanishing overlap. In particular the boost to the dilepton frame is $O(r)$ and there is no static time amplitude at $r=0$. Then
$-\sigma_h^i\sigma_l^j|0\rangle=(\delta_{ij}+i\epsilon_{ija}\sigma_h^a)|0\rangle$.
This proves the slopes in (8), up to the arbitrary overall vector-state phase fixed here. The corrections to the slopes are $O(\lambda)$. The full endpoint amplitudes $p,C,V_S,V_D$ are $O(\lambda)$ under the stated power counting.

### Derivative current at zero recoil

Let $B^\mu$ be the static light matrix for $iD^\mu$ on the incoming field with heavy spin indices factored out, and $L^\mu$ that for $i\overleftarrow D^\mu$ on the outgoing field. More explicitly, the identities below hold with a fixed static spin operator between the heavy fields and thus for the reduced matrices by spin symmetry. Put $\bar\Lambda$ equal to the static residual energy of the ground state. The equations of motion and translations give

$$
 L^0=0,\qquad v^0 B^0=r e_k B^k,\qquad
 B^0+L^0=(\bar\Lambda v^0-\bar\Lambda-E)F_{\rm light}.
$$

Equating the linear coefficients for every $e$ gives
$B^k(0)=-E M_{kj}\sigma_l^j$. The total residual three-momentum difference at $r=0$ is zero, so $-L^k(0)=B^k(0)$. The recoil derivative was essential. Setting both velocities equal before using the equations would miss this normalization.

At equal rest velocities $P_+\gamma^iP_+=P_+\gamma^0\gamma_5P_+=0$, $P_+=(1+\gamma^0)/2$. Thus the subleading Lagrangian insertions against these leading projected currents vanish, also for a continuum state. Parity selects spatial $V^i$ for the even $D^*\pi$ waves, and $-A^0$ for the time component of $D\pi$. To first order the spatial vector operator is

$$
 \sum_k (b\,\sigma_h^i\sigma_h^k+c\,\sigma_h^k\sigma_h^i) B^k(0).
$$

Indeed the small lower components of a heavy spinor with rest velocity label and residual momentum $\mathbf k$ are $\boldsymbol\sigma\cdot\mathbf k/(2m_Q)$ times its upper components. Multiplication by the off-diagonal spatial Dirac velocity matrix gives the two orderings, with equal derivative momenta as just proved. On the singlet the light Pauli matrix supplies another minus sign. Using $\sigma_i\sigma_j=\delta_{ij}I+i\epsilon_{ijk}\sigma_k$ and symmetry of $M$ gives the triplet coefficient

$$
 E\{(b-c)\operatorname{tr}(M)I+2c M\}
       =K_S s I+K_D d Q .                                             \tag{10}
$$

Similarly the axial charge operator is $(b+c)\sigma_h^k B^k(0)$. Consequently
$$
 V_S=K_S s+h_S,\qquad V_D=K_D d+h_D,\qquad
 H_{\pi,t}(0)=-3E(b+c)s+h_t,\qquad h_i=O(\lambda^2) .                \tag{11}
$$

All signs use (6), (8), (9). The relative sign in (10) matters when measuring $\operatorname{Re}(s d^*)$. The $3b-c$ cancellation in magnitude agrees with the one-particle result for $g_{V1}$ in [arXiv:1606.09300, Eq. (12)](https://arxiv.org/abs/1606.09300), allowing for state phases. The argument here never replaces $E$ by a resonance pole mass difference. The S and D amplitudes can have distinct cuts and phases.

### Matching and mixing qualifications

The tree expressions do not estimate radiative errors. For example, a way to use nontrivial real Wilson coefficients in a spin-symmetric scheme preserving the derivative identity is to define the common leading spatial axial coefficient $C_A\ne0$ and derivative coefficients $b_V,c_V,a_A$ by replacing $b,c$ in the two Pauli orderings by $b_V,c_V$ and $b+c$ in the charge by $a_A$. The orderings span the allowed tensors $\delta_{ik}I,i\epsilon_{ikj}\sigma_j$ after removing total spatial derivatives and equation-of-motion terms at rest. The axial charge has only $\sigma_k$. With $s,d$ now including $C_A$ in (8), use $b_V/C_A,c_V/C_A,a_A/C_A$ for the corresponding coefficients in (10)–(11). These definitions leave the numerical matching calculation open. If using tree coefficients for matched QCD amplitudes allow terms of order $\alpha_s\lambda$ in $h_i$ as well as $\lambda^2$, hence potentially $\alpha_s\lambda^2$ in (1). The ordering in (2) then requires $|K_S|\leq |K_D|$ for the chosen matched coefficients.

Ordinary order-$\lambda$ changes of the final states, including spin mixing, change the slopes at order $\lambda$ and the suppressed even endpoint amplitudes at order $\lambda^2$. This follows also from the vanishing leading operator for the latter. The conclusion is conditional on regular state or scattering-amplitude perturbation theory. No small physical mixing angle follows merely from heavy masses. The next section permits independently specified errors even if this counting fails.

## 5. Quantified deviations on a finite shell

The following bounds require no probabilistic interpretation. In each channel $a=\pi,*$, let $H^{\rm ev},H^{\rm od}$ be the even and odd parts under $e\mapsto-e$ at fixed $n$ and fixed analyzer. Let $L_\pi=X,\ L_*(v_0)=i X\times v_0$ and $A=\max(|t|,|l|)$. Both slopes have norm at most $A$ for a unit analyzer. For every component and all directions take nonnegative upper bounds

$$
 |H_a(0)|\le P_a,\quad
 |H_a^{\rm ev}-H_a(0)|\le r^2 D_a,\quad
 |H_a^{\rm od}-rL_a|\le r B_a,\quad |h_i|\le H_i^{\rm err}.            \tag{12}
$$

The first three inequalities here are componentwise in every rotated orthonormal frame. One may use bounds on the vector norm instead. The letters $D_a,B_a$ denote scalar error budgets only. The expected sizes are $P_a=O(\lambda)$, $D_a=O(1)$, $B_a=O(\lambda+r^2)$ by Taylor expansion and Sec. 4. Set
$$
 \delta_a=2P_aD_a+r^2 D_a^2+2A B_a+B_a^2,\qquad
 u_S=1,\quad u_D=2/3 .
$$

For any pair of components the even part of the real product differs from the sum of its endpoint product and $r^2$ times its slope product by at most $r^2\delta_a$. The mixed even-odd terms vanish, and expanding the two remaining products gives the four terms displayed. All the weights are even. The $L^2$ norms squared of the three table weights, **including** a factor two in the weight for a difference of two diagonal products, are $15,60,15$. For each of the three entries in (7) the corresponding squared norm is $4\langle w^2\rangle=9$. Cauchy–Schwarz and the absolute row sums $u_i$ of $U$ imply

$$
 \begin{split}
 |(\widehat G_a-G)_{ij}|&\le 8u_i u_j\delta_a,\\
 |(\widehat B-\mathcal G(V_S,V_D))_{ij}|&\le 3u_i u_j r^2\delta_* .
 \end{split}                                                        \tag{13}
$$

Here $8>\sqrt{60}$. In particular for $f_S=s,f_D=d$,

$$
\begin{aligned}
 |(\widehat B-K\widehat G_a K)_{ij}|
 &\le u_i u_j(3r^2\delta_*+8|K_i K_j|\delta_a)\\
 &\quad+|K_i f_i|H_j^{\rm err}+|K_j f_j|H_i^{\rm err}
             +H_i^{\rm err}H_j^{\rm err}.
\end{aligned}                                                       \tag{14}
$$

This proves (1) and allows testing the absolute size of corrections near a canceled leading amplitude. For example, with $[x]_+=\max(x,0)$ the necessary endpoint correction obeys

$$
 |h_S|\ \ge
 \left[\sqrt{[\widehat B_{SS}-3r^2\delta_*]_+}
       -|K_S|\sqrt{[\widehat G_{a,SS}+8\delta_a]_+}\right]_+.         \tag{15}
$$

This is the reverse triangle inequality and (13). If an upper end of a squared-amplitude interval is negative the budgets are already inconsistent. Finite-shell matrices need not be positive semidefinite. One can widen the intervals for measured moment uncertainties. No numerical values of (12) are inferred from the static limit. They require dynamical or independent information. In particular a broad resonance fit does not supply a bound on $D_a$.

### A restricted mixing diagnostic

A specific hypothesis sometimes worth testing is an energy-independent real orthogonal rotation of two **already produced** amplitudes in an interval. Normalize the D amplitude by $\sqrt{2}$, so both squared components now carry the same endpoint power factor 3. With $J=\operatorname{diag}(1,\sqrt{2})$ the two matrices to compare in this model are $A_0=J K G K J$ and $A_1=J\mathcal G(V_S,V_D)J$. For a rotation by $\theta$ acting by $\left(\begin{smallmatrix}\cos\theta&-\sin\theta\\\sin\theta&\cos\theta\end{smallmatrix}\right)$ on the amplitude column, the traces must agree and

$$
 (A_{1,11}-A_{1,22})+2iA_{1,12}
   =e^{2i\theta}\big[(A_{0,11}-A_{0,22})+2iA_{0,12}\big].            \tag{16}
$$

This follows by multiplication. It is necessary and sufficient for the rotation relation between the real matrices, even after integrating both with the same positive weight. The phase ratio must be common to all bins with nonzero denominator. An isotropic input fixes no angle and requires an isotropic output. Under this hypothesis the two matrices have identical trace and determinant in a single bin. Those two invariants alone are sufficient there since equal real symmetric spectra are related by a rotation, with an eigenvector sign freely adjustable. Equation (13) supplies entrywise allowances for using the measured matrices. For a norm bound on the amplitude correction from such a rotation, $\|(R_\theta-I)v\|=2|\sin(\theta/2)|\|v\|$ also for complex $v=JK(s,d)^T$. This follows by squaring. Thus an angle bound gives a direct contribution to the endpoint error budget. Mixing of two propagating poles with distinct complex denominators need not act in this way. Failure of (16) cannot exclude general hadronic mixing.

## 6. From the moments to physical partial waves

The table of powers in Sec. 1 follows by projecting (8) on $n$. The two terms of $X$ have degrees zero and two, and $\langle Q^TQ\rangle_n=2I$. For $X\times a$ the polarization sum of squared norms is $2|X|^2$. Constant and linear terms in $e$ have zero integrated interference. Dropping the P term is exact after the S or D projection. The even star endpoint then contributes $3|V_S|^2$ and $6|V_D|^2$ respectively, giving the table on inserting (11).

The D wave in $D^*\pi$ also admits a spin decomposition. Fix a current index $i$. The three functions $Q_{aj}(n)$ with polarization index $a$ and basis label $j$ transform as a vector in the coupled orbital-spin space and have Gram matrix $2I$. The angular momentum product $2\otimes 1=1\oplus2\oplus3$ has a single such vector. For the slope $i_{\rm imag}\epsilon_{ika} Q_{kl}(r e_l)d$ (here $i_{\rm imag}=\sqrt{-1}$), projection onto this basis gives coefficient
$i_{\rm imag} d\,\epsilon_{ijl}(r e_l)/2$. Indeed
$$
 \langle Q_{aj} Q_{kl}\rangle_n
 =\tfrac35(\delta_{ak}\delta_{jl}+\delta_{al}\delta_{jk})
        -\tfrac25\delta_{aj}\delta_{kl}.
$$
Contracting with $\epsilon_{ika}$ gives $\epsilon_{ijl}$, and the basis norm squared supplies the divisor two. There is no spin 3 at this order because the current vector and one velocity vector can source at most spin 2. The endpoint term lies entirely in spin 1. Thus the leading star D powers at $J_{\rm tot}=1,2$ respectively are
$$
 (6K_D^2+r^2)|d|^2,\qquad 3r^2|d|^2 .
$$
In particular the spatial $J_{\rm tot}=2$ strengths for $D\pi$ and $D^*\pi$ are in the ratio $2:3$ with the phase spaces stripped off. Total spin here refers to the hadron pair, not to the light cloud.

For explicit rate error bounds use $m_\pi^{\rm pol}=1,\ m_*^{\rm pol}=3$ for the polarization counts and $N_a=\sqrt{3m_a^{\rm pol}}$. Let $q_{\rm ev},q_{\rm od}$ be the leading even and odd **amplitude norms** for a wave from the table. The $r^2$ terms give $q_{\rm od}^2$ and the $K_i^2$ terms give $q_{\rm ev}^2$. For wave $i=S,D$ take

$$
 \epsilon_{\rm od}=N_a r B_a,\qquad
 \epsilon_{\rm ev}=N_a r^2 D_a+
 \begin{cases}
 0 & (a=\pi),\\
 \sqrt{3}\,H_S^{\rm err} &(a=*,\ i=S),\\
 \sqrt{6}\,H_D^{\rm err} &(a=*,\ i=D).
 \end{cases}
$$

Each angular projection is contractive in the stated squared-integral norm. Applying the triangle and reverse triangle inequalities separately to even and odd pieces gives

$$
 \sum_{\xi={\rm ev,od}}[q_\xi-\epsilon_\xi]_+^2
 \ \le I_{a,i}\le\
 \sum_{\xi={\rm ev,od}}(q_\xi+\epsilon_\xi)^2 .                      \tag{17}
$$

In particular the table has absolute errors $O(\lambda r^2+r^4)$ in $D\pi$ and $O(\lambda^3+\lambda r^2+r^4)$ in $D^*\pi$ with regular tree counting. Replacing $G$ by either measured slope matrix costs at most (13) multiplied by the corresponding table coefficient. For $r\sim\lambda$, with leading powers bounded away from zero in units of $\lambda^2$, (2) has $O(\lambda)$ absolute power corrections. Use (17) near zeros where a ratio can be unstable. The inequality in (2) is the identity
$3(K_D^2-K_S^2)=9E^2(c-b)(c+3b)$.

### Including the electron or muon mass

Retain the exact lepton weights of (3) in the tree-level hadronic approximation. In the time component the static rest vector current acts as the identity on heavy spin, and the axial charge vanishes between static projectors. Equation (9) then gives zero first-order static time slope to the singlet and $-r X\cdot a$ to the triplet. The change of frame again multiplies a vanishing static endpoint. At the endpoint a scalar time current to $D^*\pi$ must be proportional to $n\cdot a$, hence is a P wave. With $K_t=3E(b+c)$, the leading time powers in the same row order as the table are therefore

$$
 K_t^2 |s|^2,\qquad 0,\qquad r^2|s|^2,\qquad 2r^2|d|^2 .
$$

The zero means a vanishing term at the order retained. For instance the scalar time amplitude to $D\pi$ in a D wave needs two recoil vectors. For time powers the argument of (17) works with separately supplied time-component budgets as in (12), the just-derived time slopes, $N_a=\sqrt{m_a^{\rm pol}}$, and endpoint error $H_t^{\rm err}$ only for the pion S wave. All other time endpoint errors after S or D projection are zero by rotations.

For each channel define $\chi_a=3\rho_a/(2+\rho_a)$ at its own $q^2$. After integration over the lepton direction and division by the common spatial coefficient in each channel, the power is $I_{a,i}+\chi_a I_{a,i}^{\rm time}$. Thus the leading double ratio for these angularly integrated differential rates becomes

$$
 \mathcal R_{\rm lead}^{\ell}=
 \frac{3K_S^2+(2+\chi_*)r^2}{3K_D^2+(2+\chi_*)r^2}
 \frac{r^2}{r^2+\chi_\pi K_t^2}\leq 1 .                             \tag{18}
$$

Both factors lie in $[0,1]$ for the tree kernels and nonzero denominators. No equality of the two $\rho$ values was assumed. Positive lepton weights permit adding the corresponding bounds from (17). At fixed light lepton mass some kinematic mass terms can be smaller than omitted hadronic corrections. Keeping these weights exact does not increase the order of hadronic accuracy.

### Finite bins and a counterexample to an integrated inference

Returning to the spatial powers, for a common nonnegative measure $d\mu(E,r)$ in the shared kinematic region the leading star powers integrate to
$$
 \int I_{*,i}^{(0)}\,d\mu =
 \int \left(2+\frac{3K_i^2}{r^2}\right) I_{\pi,i}^{(0)}\,d\mu
 \qquad (i=S,D,\ r>0).                                               \tag{19}
$$
Use the table or the moments directly if the support reaches the endpoint. Equation (17) integrates with nonnegative weights, and (14) integrates by the triangle inequality with $K$ **inside** the integral. In a real sample, divide out the different kinematic densities first. The two spatial weights in (19) differ and vary across a bin. Equation (2) does not order the ratios of raw integrals.

For an exact illustration only, use $m_b=5,\ m_c=3/2,\ E=1/2$ in GeV and $r=1/10$. Then $K_S=-1/60$, $K_D=1/3$, and (2) gives $25/424$. At this order comparable star S and D strengths would require $D\pi$ S/D of $424/25$ in that cell. The proximity to cancellation makes this especially sensitive to power corrections. For a different example take two cells $(E,r)=(1/2,1/1000),(2/5,1/10)$ with integrated leading pion powers $(S,D)=(1,0),(0,1)$. The common measure can absorb any overall normalization. The integrated pion ratio is one, while the leading star ratio is $(2506/3)/(70/3)=179/5$. Smooth energy amplitudes can take the specified values at two distinct energies. The example concerns only the leading kernels and illustrates why the cross-multiplied pointwise inequality does not integrate as a ratio. It is neither data nor a claim that the heavy expansion is accurate for these inputs.

## 7. What angular measurements can and cannot settle

### A finite-mass ambiguity

The power counting in (1) cannot be omitted from the slope claim on kinematic grounds alone. Consider a $D\pi$ spatial seed $n+i r e$ with zero time component. Multiply **all** components alternatively by $1+i r (n\cdot e)$ and $1-i r (n\cdot e)$. These are smooth covariant functions of the available vectors near the endpoint. Their moduli agree at every angle and recoil. Every current bilinear, even with complete lepton information, agrees. Yet at linear order the two even amplitudes are
$$
 ir\big[(1\pm 1/3)I\ \pm Q/3\big]e .
$$
Their S powers divided by $r^2$ tend to $16/9$ and $4/9$. This is a kinematic ambiguity, with no assertion that both solutions realize the same QCD scattering phases. Replacing the constant coefficient of $n$ by $p=O(\lambda)$ suppresses the ambiguity of the slope to $O(\lambda)$, consistent with (13). The star endpoint is different because at $r=0$ no scalar depending on $n\cdot e$ survives smoothly. The exact extraction (6)–(7) needs no phase choice.

### Published measurements

[HFLAV, Sec. 6.1.5, Tables 34–37](https://arxiv.org/pdf/2411.18639#page=74) compiles *products* of semileptonic and strong branching fractions for resonance assignments. In particular the two rescaled tagged entries in Table 37 for the charged-parent scalar product are $0.054\pm0.022\pm0.005$ and $0.308\pm0.040\pm0.047$ in percentage points. A deterministic consistency check illustrates the scale of the issue. Allow each result to move by twice the **sum** of its quoted statistical and systematic errors. The lower result reaches $0.108$ and the upper result comes down to $0.134$. A further common allowance of at least $0.013$ percentage points **per entry** is necessary and sufficient for these intervals to touch. This convention is a stress test, with no distributional assumption or confidence-level interpretation. The table itself reports a combination confidence level below $0.1\%$.

Even the mutually compatible narrow products do not provide the angular tensors in Sec. 3. They include different phase spaces, branching fractions and line-shape assumptions. They cannot substitute for the matched moments in (1) or (19). A direct comparison would publish (7) and the two slope triples with covariance in common $E,r$ cells, test the two determinations of $G$, then test (14), including the interference. The $D^*\pi$-only version of (1) is useful if the scalar assignment in $D\pi$ remains disputed. A nonzero residual beyond the budgets tests the stated spin and extraction hypotheses jointly. Neither agreement nor failure uniquely identifies a pole.

### Prior results, claim boundary and open gap

Restored rotational symmetry at an endpoint is standard, as discussed in [arXiv:1309.7802](https://arxiv.org/abs/1309.7802) and [arXiv:1312.1923](https://arxiv.org/abs/1312.1923). The one-particle HQET endpoint factors are established results cited in Sec. 4. Partial-wave and dispersive treatments of $D\pi$ including two-pole dynamics already exist, for example [arXiv:2311.00864](https://arxiv.org/abs/2311.00864). Angular interference in $D\pi$ is also used to probe the scalar phase in [Eur. Phys. J. C, DOI 10.1140/epjc/s10052-025-15035-7](https://doi.org/10.1140/epjc/s10052-025-15035-7). [arXiv:2601.09480](https://arxiv.org/abs/2601.09480) discusses lattice progress and residual systematics. The contribution proposed here is the combination of the exact star-channel endpoint inversion, the signed finite-recoil subtraction, two independent slope inversions, and a continuum matrix and spectral comparison with explicit errors. The angular identities and conditional predictions are derived above. Priority relative to all unpublished or public work is not certified.

The external mathematical inputs are the Pauli and Dirac algebra, rotational covariance, orthogonality and addition of angular momenta, the phase-space rule, and elementary norm and Taylor inequalities. The only dynamical basis for (1)–(2) is specified in Secs. 2 and 4. In particular, the short-distance matching beyond tree level, numerical control of (12) at physical masses, the $D^*$ width treatment beyond the analyzer approximation, radiative corrections, absolute continuum functions and the unfolded joint angular data are missing. No extrapolation across the full recoil range is justified here. The origin and size of the reported broad-state excess remain open.

## 8. Reproducibility

The standalone verifier implements rational polynomials with an exact imaginary unit. It integrates monomials on a sphere using zero for any odd exponent and
$$
 \left\langle \prod_{j=1}^3 x_j^{2a_j}\right\rangle =
 \frac{\prod_j (2a_j-1)!!}{(1+2\sum_j a_j)!!}
$$
otherwise, with $(-1)!!=1$. This follows by evaluating the Gaussian integral with density proportional to $\exp(-|x|^2/2)$ in Cartesian and polar coordinates and dividing out the radial moment. It checks coefficient identities rather than sampling phases or directions. Checks include the dual angular kernels, direct spinor contractions, both slope tables with arbitrary complex endpoint coefficients, the bias and its subtraction, the spin projections, the massive-lepton ratio, weight norms, envelope algebra, illustrative numbers, the angular ambiguity, and rotation invariants. The quoted experimental decimals are hard-coded for arithmetic checking only. Eleven altered calculations must fail at designated identities. No check of algebra can certify the assumed QCD regularity, validate experimental extraction or determine physical error budgets.
