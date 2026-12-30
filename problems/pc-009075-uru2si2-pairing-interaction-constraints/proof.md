# Can the longitudinal modes in URu₂Si₂ select a nodal singlet?

**Partial Result for [PC-9075 (PC-009075)](https://openrsi.foundation/openrsi-physics/commons/p/PC-009075/)** · 30 December 2026

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

The location of the commensurate excitation has two descriptions. At the ordering wavevector it can scatter between opposite signs of an unfolded interlayer harmonic. In a zone folded by that vector its center is a forward transfer. The missing link is the projected matrix element. We give three results for longitudinal exchange in a common pseudospin frame.

* If scattering to the same side of the horizontal mirror dominates its reflected counterpart, an equal-spin odd-parity competitor matches or beats **every** mirror-odd even-parity singlet, including the entire scalar $E_g$ sector. This criterion applies at each temperature with retardation and arbitrary common positive mass weights.
* In a more restricted class with reflection-independent squared vertices, two dispersing neutron line shapes give an absolute small-pocket obstruction even **within** the singlet channel. If all active states lie within $0.082$ Å$^{-1}$ of the folded center, the linearized $E_g$ eigenvalue stays below one at and above 1.5 K for any finite coupling in a specified wide parameter box. At $0.084$ Å$^{-1}$ the class already allows a supercritical $E_g$ trial. We also give finite-coupling bounds and a second, narrower fit box.
* Without the vertex restriction we construct two reciprocal, frequency-independent vertices. They have identical boson response, identical diagonal Eliashberg renormalization at every site and frequency, identical coupling and identical first instability temperature, 1.5 K. One selects precisely an $E_g$ doublet, the other a single $B_{1g}$ singlet. Even rescaling the latter vertex arbitrarily cannot bring its $E_g$ block to threshold at 1.5 K. A vertical velocity moment separates the examples. On a smooth connected sphere the same two onsets and representations persist with arbitrarily close normal responses.

These are conditional results about selection, strength and identifiability. Neither vertex has been measured. We do not determine the actual interaction or establish chirality in the material.

## 1. Physical inputs and scope

### What is being tested

The [magnetic-exciton proposal, Eqs. (4)–(9) and Fig. 3](https://arxiv.org/pdf/1108.4638) uses an Ising interaction, a static harmonic projection, and a nearest-interlayer $E_g$ candidate. In its reciprocal lattice units one component is $\sin(\pi k_x)\cos(\pi k_y)\sin(\pi k_z)$. It changes sign under $Q_0=(1,0,0)$, equivalent to $(0,0,1)$ modulo the body-centered reciprocal lattice. If $Q_0$ becomes reciprocal in hidden order, a scalar intraband gap at one reduced momentum cannot be assigned opposite values just by translating it by $Q_0$. The unfolded sign can survive as band or orbital structure. Reconstruction is motivated by [momentum-resolved spectroscopy](https://www.nature.com/articles/ncomms5326) and is an assumption here. We consider the tetragonal, inversion-symmetric case with a horizontal mirror, without deciding the microscopic hidden order.

[Polarized neutron scans, §4.1 and Figs. 1–3](https://arxiv.org/pdf/1004.1899) support predominantly longitudinal weight and distinguish a continuum from the peaks. [The low-temperature neutron fit, Eqs. (1)–(2) and Table I](https://arxiv.org/pdf/1607.00967) supplies the following model inputs. We use its ambient-pressure hidden-order row at 2 K, continued to the transition. Energies and half widths are in meV, slopes in meV Å, physical wave numbers in Å$^{-1}$. Set $k_B$ in meV/K and $t=2\pi k_BT$.

| Quantity | Reported value | Interval used |
|---|---:|---:|
| $Z$ gap $d$ | $2.3(4)$ | $[1.9,2.7]$ |
| $Z$ half width $g$ | $0.9(1)$ | $[0.8,1.0]$ |
| $\Sigma$ gap $d$ | $4.2(2)$ | $[4.0,4.4]$ |
| $\Sigma$ half width $g$ | $0.7(1)$ | $[0.6,0.8]$ |
| in-plane $v$ | $23.7(5)$ | $[23.2,24.2]$ |
| vertical $w$ | $32.5(7)$ | $[31.8,33.2]$ |

The $Z$ fit paper flags resolution dependence. The [cold-neutron study, §4.1 and Fig. 6](https://arxiv.org/pdf/1004.1899) gives a much sharper low-energy scale near $1.70(5)$ meV. We therefore also test **W**, enlarging only the $Z$ intervals to $d\in[1.65,2.7]$, $g\in[0,1]$. **Z** denotes the original box, **S** the satellite box. These independent ranges are stress tests, with zero width a limiting case. They have no joint statistical coverage interpretation. Using $a=4.128$ Å and $\delta=0.407(6)$ from [the fit paper, p. 1](https://arxiv.org/pdf/1607.00967), we allow satellite offsets of length $[0.59,0.67]$ in the plane, enclosing $2\pi\delta/a$.

Write $x=(\mathbf r,z,b)$ for a momentum and sheet, $y=(\mathbf r',z',b')$. In reduced coordinates the peak centers are $\mathbf q=0$ and the in-plane star of satellites. Use the following exchange contribution at nonnegative boson index $l$.

$$
 W_l(x,y)=\frac{J(x,y)}
 {d^2+(g+lt)^2+v^2|\mathbf r-\mathbf r'-\mathbf q|^2+w^2(z-z')^2}.                 \tag{1}
$$

Indeed the fit has, after removing detailed balance, a difference of Lorentzians at $\pm E$ divided by $E$, with $E^2=d^2+v^2|\cdots|^2+w^2(z-z')^2$. Up to a positive constant this is the imaginary part of $[E^2-(\omega+ig)^2]^{-1}$. Evaluating the causal function at $ilt$ gives (1). A temperature-independent normalization absorbs the fit prefactor at the reference temperature, polarization factors as modeled, and the squared electron vertex. We never infer $J$ from a neutron intensity. In particular, the measured first moments in barns times meV do not determine the quasiparticle coupling. The two examples in §5 can keep every neutron prefactor fixed.

Equation (1) extends a **local** fitted shape over the transfers sampled by the vertex, with one chosen lift of each peak. This extrapolation, basal-plane isotropy, the omission of further reciprocal images and of additional continua, and the continuation in temperature are model choices. The statements concern the specified sum of positive branches. A fully periodic fit or a broad background must separately pass the inequalities below. An arbitrary interaction flat in $z$ with a $z$-reflection-independent vertex drops out of the mirror-odd pairing numerator and can add positive normal cost. We do not assume that all of the observed continuum has this property.

### Linear problem

Let $d\mu$ be any invariant positive Fermi-surface measure including sheet weights, or its finite patch version. Take the sum $W_l$ reciprocal, invariant under simultaneous crystal operations, bounded in row integral, with summable transfer tail. These hold for (1) with bounded integrable rows of $J\ge0$ and symmetry-related satellite coefficients. Use intraband pairs and allow scattering between their sheets. The spin factor in the pair potential is $-\sigma_z\otimes\sigma_z$ in one common inversion-compatible Kramers frame with real scalar orbital vertices even under simultaneous inversion. The gap equation thus has sign $\sigma=-1$ for opposite spins and $+1$ for equal spins. All spin factors are absorbed consistently into $W$. Projection on a definite parity already implements exchange of the two outgoing labels with the appropriate sign. A general spin-orbit-dependent matrix vertex need not reduce to this form.

Define
$$
 N_l(x)=\int W_l(x,y)d\mu(y),\qquad
 D_n(x)=2n+1+N_0(x)+2\sum_{l=1}^n N_l(x),\qquad n\ge0.
$$
In the wide-band, constant radial density approximation use the conventional linearized self-energy and gap sums with the same exchange in both. In detail, the sum against the sign of the intermediate frequency is $\sum_{m\ge0}(N_{|n-m|}-N_{n+m+1})=N_0+2\sum_{l=1}^nN_l$. Hence $Z_n=D_n/(2n+1)$. Setting $u_n=\Delta_n/(2n+1)$, the eigenproblem for frequency parity $\epsilon=\pm1$ becomes
$$
 \rho D_n(x)u_n(x)=\sigma\sum_{m\ge0}\int
 [W_{|n-m|}(x,y)+\epsilon W_{n+m+1}(x,y)]u_m(y)d\mu(y).                 \tag{2}
$$
The top Rayleigh quotient reaching one is the linear instability criterion. We write $\lambda=\sup_x N_0(x)$ (essential supremum). It is the maximal additional first-frequency mass enhancement in this model. It differs in definition from a static attractive harmonic coupling. The reference band has all renormalizations other than the tested exchange incorporated. Using measured fully dressed masses as the reference without undoing the same contribution could double count it. There is no claim of Migdal control for these narrow bands. We neglect vertex corrections, further pairing interactions, disorder and pairs made of electrons in distinct nondegenerate bands.

All bounds below are quadratic-form bounds, initially on finite frequency support. Absolute summability and the row bound give bounded convolution on $L^2(d\mu)\otimes\ell^2$, by the elementary symmetric Schur inequality. This justifies extension and use of $D^{-1/2}$ on both sides. For a finite patch space this last diagonal factor is compact, so a positive top value is attained. For odd frequency, the bracket in (2) is nonnegative and has row sum $D_n-(2n+1)$. Taking moduli and using $2ab\le a^2+b^2$ gives $\rho\le\lambda/(1+\lambda)<1$. This is a special case of the type of obstruction in [odd-frequency Eliashberg theory](https://arxiv.org/abs/2207.01825). We now take even frequency.

## 2. The mirror obstruction

Let $M$ reflect $z$, $C$ rotate the plane by $\pi$, and $I=CM$ invert. Bands transform along with states. A scalar $E_g$ singlet is odd under both $M$ and $C$, and even under $I$. This is true of both $xz,yz$ and all higher harmonics of this representation. Use representatives $z>0$ for mirror pairs, with $C$ preserving that half. States fixed by $M$ have zero mirror-odd amplitude. We use charts with no nontrivially permuted boundary states of positive measure.

**Theorem 1.** Suppose the total interaction obeys
$$
 B_l(x,y)=W_l(x,y)-W_l(x,My)\ge0 \quad(z,z'>0,\ l\ge0).               \tag{3}
$$
Then the maximal equal-spin odd-parity eigenvalue is at least the top $E_g$ singlet eigenvalue. This comparison allows any common positive symmetry-invariant diagonal cost.

**Proof.** On the upper half, mirror-odd functions see $B$ in place of $W$. For any such singlet $u$ set $h_n(x)=|u_n(x)|$ on this half, and extend oddly under $M$. Now $h$ is $C$-even, so is inversion odd, allowed for equal spins. Its norm and cost are unchanged. Each opposite-spin term $-B\operatorname{Re}(\bar u u')$ is at most $B|u||u'|$ for each transfer. Sum and take suprema. If the maximum is attained and $B$ is strictly positive on all upper-half pairs at all transfers, equality would require opposite phase on almost every pair in the nonzero support. Three such points contradict this, or a positive self-edge does in an atomic space. Thus the comparison is then strict. More generally equality for a nonzero maximizer requires a phase reversal along every active edge up to null sets. $\square$

A useful refinement uses the total upper-half kernel $B^+_{nm}=B_{|n-m|}+B_{n+m+1}$, which may have either sign. Give the trial unit upper-half cost. With phase difference $\theta$ between its entries, let $\int_*$ include both site integrals and both frequency sums. The excess of the competitor's quotient over the singlet's is exactly
$$
 \int_* B^+ |u||u'|(1+\cos\theta).                                    \tag{4}
$$
In particular, to lead strictly the singlet needs the negative part weighted this way to exceed the positive part. For a single pole a negative $B_l$ requires the reflected squared vertex divided by the direct one to exceed $1+4w^2zz'/s_l$, where $s_l$ is the direct denominator in (1), assuming nonzero direct vertex. This gives a test for a proposed band calculation. The comparison does not require a sign for the singlet quotient itself.

With $J(x,My)=J(x,y)$ separately on each branch, (3) follows immediately because reflection increases the denominator. No restriction on in-plane scattering or pocket sizes is needed here. Conversely the neutron polarization cannot establish (3), which concerns the *projected* kernel. This distinguishes the result from a positivity comparison for [time-reversal-even phonon exchange](https://arxiv.org/abs/1402.7061), and from finding competing channels in a specific [magnetic-exciton strong-coupling calculation](https://arxiv.org/abs/cond-mat/0401520).

## 3. A strength ceiling even when competitors are suppressed

Assume now $|\mathbf r|^2+z^2\le R^2$ on all active sheets relative to the same folded center. Require the squared weights $J$ independent of reflecting either endpoint by $M$, and **for the central pole only** also independent of applying $C$ to either endpoint separately. Sheet-selective and highly nonuniform weights are allowed. Keep the reciprocal and simultaneous symmetries of §1. All $Z$-type modes may be absent, and likewise the satellites. The cap on $\lambda$ below is for the **sum**.

**Theorem 2.** In each row of this table the full $E_g$ quotient of (2) is strictly below one for every $T\ge1.5$ K, within the stated temperature continuation. An endpoint is included. The right two columns give separate supercritical trials at 1.5 K relaxing just one bound. Here $R$ is in Å$^{-1}$.

| Allowed branches | Excluded up to $R$ | Cap on $\lambda$ | Trial $R$ | Trial $\lambda$ |
|---|---:|---:|---:|---:|
| W + S | .082 | any finite | .084 | 100 |
| Z + S | .110 | any finite | .113 | 200 |
| W + S | .100 | 4 | .100 | 4.30 |
| W + S | .190 | 1.05 | .190 | 1.12 |
| Z + S | .190 | 1.65 | .190 | 1.75 |

These trials address the strength of the block. Theorem 1 still applies. The large couplings in the first two rows only locate mathematical limits of the equations. They would be particularly questionable physically.

### 3.1 Reduction to a single scattering pair

For the central pole average over $y, Cy, My, CMy$ using invariance of measure. The numerator contains the alternating sum and the mass the ordinary sum, with the same $J/4$. Relabel the four corners starting at the shortest transfer, absorbing any sign in an absolute value. Put
$$
 a=4v^2|\mathbf r\cdot\mathbf r'|,\quad b=4w^2|zz'|,\quad
 s_l=m+(lt)^2+2glt,
$$
where $m$ is the shortest static denominator, at least $d^2+g^2$. For $f(s)=1/s$ the resulting unsigned pairing and normal factors are
$$
 P_l=f(s_l)-f(s_l+a)-f(s_l+b)+f(s_l+a+b),\qquad
 L_l=f(s_l)+f(s_l+a)+f(s_l+b)+f(s_l+a+b).                        \tag{5}
$$
In particular
$$
 P_l=\frac{ab(2s_l+a+b)}{s_l(s_l+a)(s_l+b)(s_l+a+b)}.
$$
It is decreasing in $s_l$ and increasing in $a,b$, by integrating $2/(s_l+x+y)^3$ over the rectangle. $L_l$ decreases in all three variables. This double cancellation uses parity of the full sector, with no polynomial-gap ansatz.

For each satellite average only over $y,My$ with factor $J/2$. Now
$$
 P_l=f(s_l)-f(s_l+b),\qquad L_l=f(s_l)+f(s_l+b).                    \tag{6}
$$
Take $m$ at the smaller vertical distance with the actual in-plane detuning. Reciprocity holds after pairing opposite satellites upon interchanging $x,y$. Orbit averaging on the whole space with the indicated factors works also at stabilizers. In both cases define $u=(|\mathbf r|^2+|\mathbf r'|^2)/(2R^2)$. Then
$$
 0\le u\le1,\quad a\le4(24.2R)^2 u,\quad b\le4(33.2R)^2(1-u),\qquad
 m_{\Sigma}\ge d^2+g^2+23^2(0.59-2R\sqrt u)^2.                  \tag{7}
$$
The satellite estimate uses $|\mathbf r-\mathbf r'|\le2R\sqrt u$ and $R\le.190$. The common variable $u$ prevents simultaneously maximizing both contrasts.

For a cap $\Lambda$ put $\alpha=1/\Lambda$, or zero with no cap. For each edge separately set
$$
 K_{ij}=P_{|i-j|}+P_{i+j+1},\qquad
 A_i=L_0+2\sum_{l=1}^iL_l+\alpha(2i+1)L_0.                       \tag{8}
$$
If for each edge there exists a positive $h$ with $Kh<A h$ componentwise and a common strict ratio bound $r<1$, the exclusion follows. Indeed apply
$2|u_i(x)u_j(y)|\le |u_i(x)|^2h_j/h_i+|u_j(y)|^2h_i/h_j$ before integrating. Symmetry of the scalar pair matrix bounds the bilinear form by $r$ times half the sum of the two endpoint costs (8). The vector $h$ can differ **on each edge**. Summing the normal terms reconstructs $N_0+2\sum_{l\le i}N_l$, and the last terms cost only $\alpha(2i+1)N_0\le2i+1$. This also explains saturation at high coupling. Using only the anomalous vertex would lose the obstruction.

### 3.2 Certificate covering all frequencies and temperatures

Here and in §5 the verifier uses the following elementary test. Given a decreasing nonnegative $P_l$ and increasing $A_i$, choose $h_0\ge\cdots\ge h_H>0$ and set $h_i=h_H$ thereafter. The exact product is
$$
 (Kh)_i=h_H\left(P_0+2\sum_{l\ge1}P_l\right)
 +\sum_{j=0}^{H-1}(P_{|i-j|}+P_{i+j+1})(h_j-h_H).                 \tag{9}
$$
Indeed the row sum is independent of $i$. For $i\ge H$ both indices in the finite sum only increase. It suffices to check rows $0$ through $H$. Constant $h$ works if the row sum is below $A_0$. All tests use upper products and lower costs. The integer iterations in `schur` merely propose decreasing vectors. Only the inequalities accept a box.

For (5)–(7) we have $m\le1024$ and $b\le160$ in meV$^2$, by the radius bound, $|\mathbf q|\le.67$ and the velocity and fit limits. Both (5) and (6) have $L_0-P_0\ge2/(m+b)$ and $P_l\le b/(lt)^4$ for $l>0$. Thus for $t\ge128$ meV the positive-transfer part of the row sum is at most $4b/t^4<2/(m+b)$ by the integral test. The verifier checks a stronger sufficient constant inequality using $b<t^2$ there. This leaves a compact domain $0.812\le t\le128$, including 1.5 K. Taking the fit literally that far above hidden order is just a mathematical continuation.

For clarity, the following is a reproducible interval proof protocol for the remaining domain.

1. `cover` starts with $u\in[0,1]$, the indicated half-width interval, $m\in[d_{\min}^2+g_{\min}^2,1024]$ and the preceding $t$ interval. Endpoints use units of $10^{-6}$ for $u,m$ (meV$^2$ for $m$) and $10^{-3}$ meV for $t,g$. It tightens the lower bound on $m$ by (7) and the lower endpoint of $g$, dropping only empty intervals. It uses $23$ as a weaker lower velocity and rounds $\sqrt{u_{\max}}$ up by integer square root plus one unit. The upper bounds on $a,b$ use opposite ends of the $u$ interval. Splits cover closed boxes with shared endpoints.
2. `test_box` uses the lower $m,t,g$ and upper $a,b$ for $P$, upper endpoints for $L$'s denominators. `contrast` rounds up and `normal` rounds down in units $10^{-16}$ meV$^{-2}$. The normal numerator for (5) after clearing the four factors is $(2s+a+b)[s(s+a+b)+(s+a)(s+b)]$. All rounding in (9) is outward because $h_j-h_H\ge0$.
3. With $H=10$ evaluate through $2H$. Starting at $j=2H+1$, bound each of four consecutive blocks $[j,2j-1]$ by $jP_j$ and double $j$. The remaining one-sided sum is bounded by $b/[3t^4(j-1)^3]$. Formula (9) then covers the entire half-line. Failure to certify or split a nonempty box aborts the program. A finite cover with strict inequalities gives a common $r<1$, including the large-$t$ estimate above.

The counts in [the transcript](verification_output.txt) include tested parents as well as successful children. There is no discretization assumption about the momenta, detuning, half widths or temperatures in the exclusion.

### 3.3 Near-boundary trials

For each trial take two equal-weight sheets on $C_4$ stars with directions $\pm\hat x,\pm\hat y$, both vertical signs, in-plane radius $R\sqrt{11/20}$ and height $R\sqrt{9/20}$ on the first. Scale both by $f=.999$ on the second. Retain only intersheet scattering within the same unoriented in-plane axis, with constant weight there. This satisfies both independent flips. Use $v=24.2,w=33.2$ and $(d,g)=(1.65,0)$ in W or $(1.9,.8)$ in Z. With $X=v^2 R^2(11/20)$ and $Y=w^2 R^2(9/20)$, put
$$
 m=d^2+g^2+(1-f)^2(X+Y),\quad a=4fX,\quad b=4fY.
$$
The $xz$ component changes sign with the $x$ direction, vertical sign and sheet, and vanishes on the other axis. Rotating gives $yz$. Thus the opposing sheet sign makes the repulsive interaction give exactly the positive matrix (8) with (5), after scaling the common row to $N_0=\lambda$ and taking $\alpha=1/\lambda$. The verifier uses positive 32-entry trial vectors extended by zero and bounds the quotient from below with upward costs and downward matrix elements. All five lower bounds exceed one. The tiny sheet splitting is a choice in the intraband equations. No claim is made that interband Cooper pairs would be negligible for such nearly coincident physical sheets.

For orientation, the [low-field oscillation summary, Fig. 1(d) discussion](https://arxiv.org/pdf/1708.06122) reports approximately 90, 200, 400 and 1100 T. The circular Onsager radii $\sqrt{2eF/\hbar}$ are in $(.052,.054),(.077,.079),(.110,.112),(.182,.184)$ Å$^{-1}$ respectively. The first two are on the scale of the W exclusion. These are extremal cross-sectional areas converted to radii. They give neither a three-dimensional outer bound nor a location in the folded zone. Consequently the table cannot be applied unconditionally to a named sheet, much less to the whole compound.

## 4. Equal normal kernels with different pairing harmonics

We next allow the vertex to depend on the relative signs of the two momenta. The construction is finite in momentum and infinite in frequency. It illustrates an inverse problem even with exact knowledge of the normal renormalization. It uses the central pole with the **central reported** values $d=2.3,g=.9,v=23.7,w=32.5$. Other poles can be present in the same fixed neutron response in both models with vanishing coupling to these patches. All vertex weights below are nonnegative squares multiplying (1). They need no frequency dependence.

Use 16 equal-weight points on two rings at $\theta_j=j\pi/4$, $0\le j<8$, with
$$
 \mathbf r_j=v^{-1}(\cos\theta_j,\sin\theta_j),\qquad
 z=\tau/(\sqrt{2}w),\qquad \tau=\pm1,
$$
where a unit energy of 1 meV is implicit. The radius from the origin lies between .047 and .048 Å$^{-1}$. The dispersive shift for an angular step $i$ and vertical multiplier $s=\tau'/\tau$ is $2(1-\cos(i\pi/4))+(1-s)$ in meV$^2$. Use these weights including patch measure, up to a common positive scale. Split the listed weight equally over distinct steps with signs $\pm$.

| step $i$ | $s$ | total weight | shift |
|---|---:|---:|---:|
| 0 | $-1$ | $p$ | 2 |
| 4 | $+1$ | $p$ | 4 |
| $\pm2$ | $+1$ | $1-p$ | 2 |
| $\pm2$ | $-1$ | $1-p$ | 4 |
| $\pm1$ | $-1$ | $1/4$ | $4-\sqrt2$ |
| $\pm3$ | $+1$ | $1/4$ | $2+\sqrt2$ |

Use $p=p_a$ on even $j$ (axes) and $p=p_d$ on odd $j$ (diagonals). Only even steps carry $p$, so this is reciprocal. All unlisted weights vanish. Real square roots give symmetric, inversion-even scalar matrix elements times $\sigma_z$. Under the tetragonal group the two sets are separately invariant, with $\sigma_z$ transforming as the axial mode. No assumption of continuous rotational symmetry is needed. This is a projected finite-patch model, without a proposed microscopic orbital Hamiltonian.

Suppressing $l$, let
$$
 x=d^2+(g+lt)^2+3\ge9.1,\quad \delta_*=\sqrt2-1,\quad c=1/\sqrt2,
$$
$$
 U=1/(x-1),\quad V=1/(x+1),\quad R'=1/(x-\delta_*),\quad S'=1/(x+\delta_*),
$$
$$
 P=U+V,\quad Q=(R'+S')/4,\quad F=U-V,\quad G=(R'-S')/4,\qquad L=P+Q.       \tag{10}
$$
These symbols are local to §§4–5. Each row sees exactly the same four weighted poles for every choice of $p_a,p_d$. The common scale is $\lambda/L_0$. Thus $N_l=\lambda L_l/L_0$ at every patch and the full normal term is identical at every temperature for fixed $\lambda$. The unscaled denominator in (2) is (8) with $\alpha=1/\lambda$ and $L$ from (10).

### All angular sectors

On each set use $e^{ik\theta_j}\tau^e$ for $k=0,1,2,3$ and $e=0,1$. Here $e$ indexes vertical parity. Inversion parity is $(-1)^{k+e}$. A real basis is obtained by combining conjugates. Each block has two amplitudes, one per set. Its orbital matrix before the spin sign has diagonal entry $D(p)$ evaluated on each set and off-diagonal $O$. This table follows by summing $\cos(ki\pi/4)s^e$ against each step.

| $k,e$ | $D(p)$ | $O$ |
|---|---:|---:|
| $0,0$ | $P$ | $Q$ |
| $0,1$ | $(1-2p)F$ | $-G$ |
| $1,0$ | $pF$ | $cG$ |
| $1,1$ | $-pP$ | $-cQ$ |
| $2,0$ | $(2p-1)P$ | 0 |
| $2,1$ | $-F$ | 0 |
| $3,0$ | $pF$ | $-cG$ |
| $3,1$ | $-pP$ | $cQ$ |

There are 16 amplitudes in total. The phase convention on the diagonals accounts for the opposite off-diagonal signs at $k=1,3$. The verifier checks the individual pole coefficients for the equivalent full eight-angle transform through $k=4$, with the rest related by conjugation. The oblique terms exchange the two sets. Their coefficients are independent of $p$, so the same computation gives the table when the two parameters differ.

Useful uniform inequalities follow directly from (10).
$$
 \frac{20}{81}<\frac{Q}{P}=\frac{x^2-1}{4(x^2-\delta_*^2)}<\frac14,\qquad
 \frac{F}{P}=\frac1x,\qquad \frac{G}{Q}=\frac{\delta_*}{x}.                 \tag{11}
$$
In particular every odd-parity row in absolute value sums to less than $P/4$. All spin choices there are harmless for the comparison with $P$.

We will also use that the frequency matrix from any individual pole $[(g+lt)^2+E^2]^{-1}$ is positive semidefinite for the plus sign in (2). Here is one proof. The causal function in §1 has positive imaginary part for positive real frequency, and decays quadratically. Cauchy's formula by closing in the upper half-plane, or partial fractions, gives
$$
 \frac{1}{(g+\nu)^2+E^2}=\frac2\pi\int_0^\infty
 \frac{\omega\operatorname{Im}[E^2-(\omega+ig)^2]^{-1}}{\omega^2+\nu^2}\,d\omega.
$$
Each sequence $1/(\omega^2+l^2t^2)$ is positive definite on the integers by the Fourier integral of $e^{-\omega |y|}/(2\omega)$ at $lt$. Reflecting the sequence of test amplitudes about $-1/2$ evenly and dividing the full quadratic form by two gives the plus matrix. The zero-width case follows by continuity. In particular, a repulsive $-P$ cannot give a positive quotient even on a frequency-changing gap. For $k=e=0$, discard the nonpositive diagonal $-P$ and bound the rest by $Q<P/4$.

## 5. Same first transition, distinct leading singlets

**Theorem 3.** There exist $\lambda_*$ and $p_*$ satisfying
$$
 .923<\lambda_*<.924,\qquad 1-\sqrt2/8<p_*<.83,
$$
such that the following two systems with the common coupling $\lambda_*$ have their first linear instability at exactly 1.5 K.

| system | $p_a$ | $p_d$ | leading orbital subspace |
|---|---:|---:|---|
| A | $p_*$ | $p_*$ | $\tau(\cos\theta,\sin\theta)$, a single $E_g$ doublet |
| B | $0$ | $1/8$ | $\cos(2\theta)$, a single $B_{1g}$ state |

The systems have the same $W$ row sums even as functions of transfer frequency and the same external magnetic spectrum. At 1.5 K the entire $E_g$ block of B remains subcritical for all finite overall coupling.

### 5.1 Matching at the target temperature

Let $\mathcal R(A)$ denote the top quotient with frequency numerator $A_{|i-j|}+A_{i+j+1}$, and cost (8) from (10). Its dependence on temperature and $\lambda$ is understood. For positive sequences used here the top is attained at a strictly positive vector and is simple. This follows from compactness and the Rayleigh principle by taking moduli, then using strict positivity of every entry to exclude a second orthogonal maximizer. Continuity follows by norm continuity of the mass-normalized operator (summable tails locally uniform for $T>0$). Increasing $\lambda$ strictly increases a positive maximum by decreasing the bare cost.

In B the $k=2,e=0$ singlets see $P$ on the axes and $3P/4$ on the diagonals. The axial mode is exactly $\cos(2\theta)$ on the discrete set. For $k=1,3$ with $e=1$, the absolute row sum is at most $P/8+cQ<.31P$. In applying a scalar bound to a two-component sequence, take the Euclidean norm at each frequency. The symmetric angular matrix has norm bounded by its maximum absolute row sum. The bounds in §4 dispose of every other sector, including odd frequency by §1. Hence B selects $B_{1g}$ whenever $\mathcal R(P)=1$.

The verifier brackets this last equation at 1.5 K. At .923 it proves $\mathcal R(P)<1$ by (9) with $H=64$. At .924 it proves $\mathcal R(P)>1$ by a finite 64-entry trial. The intermediate value theorem and strict monotonicity define the unique $\lambda_*$. The stronger any-coupling statement about B uses (9) with $H=20$, numerator $.31P$ and $\alpha=0$, even replacing $L$ by the smaller $P$ in this upper-bound test. For these tests the one-sided tail from $l=2H+1$ is at most $2/[t^2(2H)]$ for $P$, by integration. The code encloses $\delta_*^2$ by $[.171572,.171573]$ and $t$ by $[.812164,.812165]$ meV using the SI definitions and an alternating arctangent enclosure of $\pi$. The same interval for $t$ is used for the trials in §3.3.

In A, resolving the two set amplitudes gives a pair of conjugate leading candidates with $A=pP+cQ$. They are the same-sign set combination at $k=1$ and opposite-sign at $k=3$, i.e. $\tau e^{\pm i\theta}$. The other eigenvalue $pP-cQ$ is strictly smaller in modulus for $p>0$. At $p=1-c/4$ we have $A<P$ at every transfer, while at $p=.83$ we have $A>P$ by (11). At fixed $\lambda_*$ continuity and strict monotonicity in $p$ give the unique $p_*$ in the stated interval with $\mathcal R(A)=1$. The $k=2,e=0$ block is repulsive there since $2p_*-1>0$. The $k=e=0$ and odd-parity bounds are below the leading eigenvalue as $A>.82P$. All comparisons hold at any temperature with the indicated weights. This also verifies that tuning the degeneracy between A and B has introduced no accidental leading degeneracy within either system.

### 5.2 Why this is the first transition on cooling

The cost in (2) also changes with temperature. Comparing just the anomalous entries would leave a gap. Here is a direct comparison for the two **unequal** normal and pairing sequences above. Related scalar results for a common phonon kernel are discussed in [the dispersive bounds](https://arxiv.org/abs/2409.00532) and [the comparison principle](https://arxiv.org/abs/2611.20496). We do not assume their extension to different sequences.

Fix either leading numerator $A=P$ or $A=p_*P+cQ$ and $L=P+Q$, at fixed $\lambda=\lambda_*<1$. Let $h_n>0$ be a maximizing vector at some temperature in the variable of (2) and $d_n$ its cost from (8). Then $h_n$ **and** $d_n h_n$ are nonincreasing. To see this, start with a nonnegative decreasing sequence on the half-line, reflect it evenly about $-1/2$ and convolve with $A_{|l|}$. The result decreases on the positive side. For an indicator of $[-m-1,m]$ the decrement from $n$ to $n+1$ is $A_{|n-m|}-A_{n+m+2}\ge0$, and superposition gives the claim. Division by $d_n$ preserves the cone. Equivalently, first work on a finite compression, iterate its strictly positive matrix after dividing by the cost (zero continuation outside), and use the finite Perron theorem. The symmetrized compressions converge in norm by compactness, and their positive normalized top vectors converge by simplicity and isolation. This proves both monotonicities in the limit.

At each $l\ge1$ define the two coefficients multiplying $A_l$ and $L_l$ in the numerator and the cost respectively.
$$
 B_l=2\sum_{j\ge0}h_j h_{j+l}+\sum_{j=0}^{l-1}h_j h_{l-1-j},\qquad
 2S_l=2\sum_{j\ge0}h_{j+l}^2 .
$$
We claim $B_l>(5/2)S_l$. In fact $d_j\le(1+\lambda)(2j+1)L_0/\lambda$, and $d_{j+l}-d_j\ge 2l L_0/\lambda$. Consequently
$$
 h_j\ge\left(1+\frac l{2j+1}\right)h_{j+l},\qquad
 h_{j+l}\le\frac{2l+1}{2l+1+j}h_l .
$$
The reflected sum in $B_l$ is at least $l h_l^2$. The potentially positive deficit from the first sum is at most
$$
 \sum_{j\ge0}\left(\tfrac12-\frac{2l}{2j+1}\right)h_{j+l}^2
 <\tfrac12(2l+1)^2 h_l^2 \sum_{j\ge2l}(2l+1+j)^{-2}
 \le \frac{(2l+1)^2 h_l^2}{2(4l+1/2)}\le l h_l^2 .
$$
For the penultimate inequality integrate the convex inverse square on unit cells centered at the integers. The last is $(l-1)(4l+1)\ge0$. This proves the claim.

For an increase of $t$, let $\Delta$ denote the decrease of a sequence value at fixed $l>0$. Then $0<\Delta Q_l<\Delta P_l/4$. Indeed $Q=x/[2(x^2-\delta_*^2)]$, $P=2x/(x^2-1)$ and $(x^2+y)/(x^2-y)^2$ increases in $y$ for $0\le y\le1$ here. Therefore
$$
 \Delta A_l/\Delta L_l\ge4/5.
$$
For A use $p_*>1-c/4$ in $(p_*+c r)/(1+r)$ with $0<r<1/4$. For B the bound follows directly. Zero-transfer and bare terms are fixed. For the maximizing vector at the **higher** temperature, cooling strictly increases the numerator minus cost, since each increment $B_l\Delta A_l-2S_l\Delta L_l$ is positive. The sums converge by the transfer tail and $h\in\ell^2$. Thus any quotient at least one at higher temperature would force one strictly greater than one at the lower target, a contradiction. Cooling below the target likewise yields a supercritical trial. All other sectors are bounded as in §5.1. This proves Theorem 3 without presuming monotonicity of every subleading eigenvalue.

### 5.3 Chirality and a discriminating moment

The linear equation in A fixes a doublet. On these rings it is exactly proportional to the samples of $(k_z k_x,k_z k_y)$. With an **additional** local positive quartic term proportional to the angular average of $|\eta_x\cos\theta+\eta_y\sin\theta|^4$, the minimum at fixed $|\eta|$ is chiral. The average squared modulus is $|\eta|^2/2$, and equality in the mean-square lower bound for the quartic requires constant modulus. Angles $0,\pi/2,\pi/4$ then require equal component magnitudes and relative phase $\pm\pi/2$. Those conditions suffice at every angle. Equivalently the quartic is $(2|\eta|^4+|\eta_x^2+\eta_y^2|^2)/8$. This assumes the usual positive local fermionic contribution dominates. Additional free-energy terms can change the result. A finite ring samples no equator or pole, hence cannot establish actual nodes. [Local superfluid measurements](https://arxiv.org/abs/2102.07860) support nodal behavior while leaving intrinsic chirality unsettled.

An independent handle on the vertex is available in the example. For vertical velocities proportional to $\tau$, define the static transport moment
$$
 \mathcal T_z=\frac{\sum_{x,y}W_0(x,y)(1-\tau_x\tau_y)}
 {\sum_{x,y}W_0(x,y)}.
$$
It is a normalized quadratic form of the scattering Laplacian on the vertical current. For a boson spectrum the static value uses inverse-frequency-weighted exchange, so its experimental analogue would require spectral and velocity information. With $\bar p=(p_a+p_d)/2$ the step table gives
$$
 \mathcal T_z=\frac{2[\bar p U+(1-\bar p)V+R'/4]}{L}\bigg|_{l=0},\qquad
 .133<\mathcal T_z^{\rm A}-\mathcal T_z^{\rm B}
 =2(p_*-1/16)F_0/L_0<.136.                                       \tag{12}
$$
The bounds use $x_0=9.1$ and the certified brackets. The sign reflects an increased fraction of vertical reversals at the lower of the two tunable pole energies. This is a contrast in a dimensionless exchange moment, **not** a prediction of a resistivity ratio. Transport lifetimes, vertex corrections, actual Fermi velocities and other sheets matter. A normal self-energy measures a row sum and cannot recover this angular correlation. Even (12) need not fix the representation for a general vertex. In the two examples it separates them without observing the gap.

## 6. A smooth connected surface

The exact degeneracy of certain transfer lengths in the point construction could raise a concern about its physical meaning. Here is a stability result with a weaker, quantitative-in-principle notion of matching. It also allows a strictly positive coupling to the satellite modes. The result is existential and allows strongly anisotropic matrix elements.

**Corollary.** Take the single sphere through the 16 sites of §4 with uniform probability measure. For every tolerance $\eta>0$ there are two smooth, strictly positive squared vertices for the central pole, with the same arbitrarily small positive satellite coupling in both models, for which

* the first transitions are both at 1.5 K and the leading representations are respectively one $E_g$ and one $B_{1g}$,
* $\sup_{T\ge1.5\,{\rm K},x}\sum_{l\ge0}|N_l^{\rm A}(x)-N_l^{\rm B}(x)|<\eta$,
* both maximal static row sums differ from $\lambda_*$ by less than $\eta$.

In particular the diagonal $Z_n$ can be uniformly as close as desired. The exact equalities of all row sums and the all-coupling claim about B in Theorem 3 are asserted only for the discrete construction.

**Proof.** Take disjoint equal geodesic caps $C_i$ of radius $\epsilon$ about the sites, each of measure $m_\epsilon$. Choose rotated copies $b_i$ of a smooth radial cutoff, between zero and one, supported there and equal to one off an outer annulus of relative area at most $\epsilon$. Use the actual momentum differences in (1). With $w_{ij}$ the individual weights of §4, choose the central squared vertex
$$
 J_\epsilon(x,y)=\frac{\kappa}{m_\epsilon}\sum_{ij}w_{ij} b_i(x)^2 b_j(y)^2+\epsilon .
$$
Use weight $\epsilon$ on each symmetry-related satellite. Here $\epsilon$ is dimensionless (angular cap radius), with fixed units of vertex strength implicit in the additive constants. The positive square roots are smooth and have the required symmetries. Write $\kappa_*=\lambda_*/L_0$. Take $\kappa,p$ near $\kappa_*,p_*$ for A and use the same $\kappa$ and fixed axial and diagonal values from §5 for B. The cap definition is independent of these parameters.

For $x\in C_i$ the row sum is $\kappa b_i(x)^2 L_l+O(\epsilon/(1+l^2))$ and off the caps it is $O(\epsilon/(1+l^2))$. The errors are uniform for $T\ge1.5$ K and for parameters in compact neighborhoods. Indeed (1) and its spatial derivatives after removing $J$ are uniformly bounded by a constant times $(1+l^2)^{-1}$. Replacing the denominator by its value at the centers thus costs this order times $\epsilon$, and the missing integration mass of the cutoff costs the same. The leading term is independent of $p$. The estimates also hold for first derivatives in $T,\kappa,p$ near the target by differentiating the rational factors. They imply the normal-response assertions once $\kappa\to\kappa_*$.

To see spectral convergence, embed the discrete operator isometrically using $1_{C_i}/\sqrt{m_\epsilon}$ with counting measure on the sites. Extend the embedded **mass-normalized** operator by zero on its orthogonal complement. The continuum operator differs in norm by $O(\sqrt\epsilon)$, also for those first derivatives. In detail, on the inner caps the kernel after multiplication by $m_\epsilon$ differs by
$$
 O(\epsilon)\frac{(1+|n-m|^2)^{-1}+(1+(n+m+1)^2)^{-1}}
 {\sqrt{(2n+1)(2m+1)}} .
$$
This follows from the row estimate, the lower bound on the cost by the bare term, and the product rule for its inverse square root. On pairs touching the annuli, for the cap-supported term the same bound holds with $O(1)$ in place of $O(\epsilon)$, but their relative product measure is $O(\epsilon)$. The small uniform background satisfies the original estimate on the whole sphere without multiplication by $m_\epsilon$. Squaring and integrating proves the claimed Hilbert-Schmidt estimate since the displayed frequency factor is square summable (sum along each transfer using Cauchy-Schwarz). This treatment avoids assuming uniform convergence of the diagonal cost to a step function on the annuli.

The discrete eigenvalues at one are isolated in each physical problem. For A restrict first to the $E_g$ component with $C_4$ eigenvalue $i$, whose top eigenvalue is simple. The other component is enforced by the vertical mirror in the tetragonal group. For B use $B_{1g}$. The embedded and continuum problems commute with the same symmetries. Integrating the resolvent on a small circle around the simple eigenvalue gives convergence of its projection and first derivatives, by the resolvent identity and the preceding norm estimates. Thus the simple branch converges in $C^1$ locally, and the full leading multiplicities persist. No identification of vectors on different shrinking caps is required beyond the isometry specified above.

At the target the derivative of B's limiting eigenvalue with respect to $\kappa$ is strictly positive. In the unscaled quotient only the bare cost varies as $1/\kappa$ and the maximizing vector is nonzero. Similarly A's derivative with respect to its common $p$ is positive because $P$ has positive entries and the leading vector is positive. These derivatives follow by differentiating the simple eigenvalue equation and cancelling the eigenvector derivative by self-adjointness. First solve B's crossing for $\kappa_\epsilon\to\kappa_*$ by bracketing with nearby parameter values. Then solve A's crossing for $p_\epsilon\to p_*$ at that same scale. Both solutions exist by continuity and the derivative bounds.

Finally the limiting crossing slopes in $T$ are strictly negative. The proof in §5.2 applies to $-\partial_t A_l,-\partial_t L_l$ in place of their finite decreases, with strictness already at $l=1$. Local $C^1$ convergence preserves the crossing directions. On every compact higher-temperature interval separated from the crossing there is a strict subcritical margin by continuity and §5.2. For large $T$, the zero-transfer matrix alone has quotient at most $\sup_x N_0(x)/(1+\sup_x N_0(x))$ by the symmetric row bound. The remaining terms have norm $O(t^{-2})$ uniformly in small $\epsilon$ by their row integrals. These three regions exclude any earlier crossing. This proves the corollary. $\square$

The smooth vertices grow in peak magnitude as the caps shrink. The corollary does not establish non-uniqueness for a bounded microscopic family with fixed spatial range. It demonstrates the instability of symmetry inference from the normal rows and transition temperature without such prior information. On this centered sphere an $E_g$ scalar gap must vanish on the equator and at the poles by $M$ and $C$, respectively. Additional zeros are possible.

## 7. What could invalidate or use these results

1. **Change the vertex.** The mirror theorem needs only (3), a common spin frame and a common cost. A fitted matrix element can be tested with (4) at all transfers, including the band labels. For a fixed mass-normalized kernel, a gap $s$ between the odd competitor and the best singlet survives additive self-adjoint perturbations of norm less than $s/2$ in both blocks by the Rayleigh principle. Without a quantitative margin, small departures from (3) may matter. Strong spin-orbit texture, interband pairs, a missing mirror or an additional interaction can all evade the theorem. The constructions explicitly change the matrix elements at fixed boson spectrum.
2. **Test the size and mass assumptions separately.** A proposed folded Fermi surface and a projection respecting the independent flips can be screened with (5)–(9) edge by edge, including experimental errors. Large off-center sheets and reciprocal images with nonzero vertical offsets require new bounds. The data above do not supply the full Fermi surface, the exchange contribution to the reference-band mass, or the vertex. A normal mass number alone is insufficient even in the patch example.
3. **Measure or calculate correlations of incoming and outgoing states.** The distinctions in (3) and (12) require sheet- and momentum-resolved matrix elements or extra angular moments. A useful comparison is a common fit to polarized spectra, normal quasiparticle renormalization, a transport spectrum, and a phase-sensitive gap constraint. The [normal and pairing self-energy inversion literature](https://arxiv.org/abs/1601.02493) illustrates why different projections matter. The present pair of examples holds the complete normal kernel row sums and onset fixed, even with dispersive, damped poles.
4. **Keep the evidence levels separate.** The construction treats the magnetic response as fixed externally. It does not enforce electronic feedback on the neutron line shape, reproduce the full neutron map, infer a hidden-order parameter or exclude other pairing interactions. The exchange scale in §5 is tuned to the target. Its value is a conditional requirement, not a material measurement. The [materials review, §3.1.3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10448998/) and [hidden-order review](https://arxiv.org/abs/1912.09145) provide broader context.

The results claimed here beyond the static exciton proposal are the specific mirror comparison for time-reversal-odd Ising exchange, the two-reflection strength bound with near-boundary examples, and the fixed-normal-response, fixed-onset alternatives with the full competing spectrum controlled. They are proposed as a theoretical partial result. Establishing priority and assessing the projected model require expert review.

### Verification and dependencies

The accompanying [standard-library program](verify_all.py) checks numerical inequalities and exact algebraic tests. It does not formally verify the prose proofs or ascertain the empirical inputs. It runs offline with integer arithmetic, fractions and integer square roots. The noncomputational dependencies are standard Fourier and complex analysis, the variational spectral theorem for compact self-adjoint operators, the resolvent projection formula for isolated eigenvalues, finite-dimensional Perron theory, and elementary integration and inequalities. No theorem about a material's actual gap or the uniqueness of a general anisotropic Eliashberg transition is assumed. The positive-cost gap equation, its physical approximations and the instability interpretation are explicit model inputs.

The main certificate routines correspond to the following parts of the argument.

| Code | Check |
|---|---|
| `physical_scales`, `identities` | SI conversion, bounds on the fit geometry, scalar inequalities, independent samples of (5)–(6) |
| `cover`, `test_box`, `schur` | closed interval subdivision and the full frequency upper bounds (7)–(9) |
| `witness`, `rayleigh`, `cost` | five lower certificates with finite trial support |
| `table`, `harmonics`, `sector_split` | angular transform over $\mathbb Q(\sqrt2)$, set dependence and quartic moments |
| `critical`, `weak` | target coupling bracket and system B's all-scale $E_g$ obstruction |
| `controls` | rejected changes in pole geometry, reciprocity, angular sign, mixed difference, both coupling endpoints and an attainment trial |

The exact stdout is in [verification_output.txt](verification_output.txt).
