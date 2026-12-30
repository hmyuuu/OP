# Five rho–rho threshold amplitudes from one charge channel

**PC-9085 · Partial Result**

## Scope and results

Write $A_{SI}$ for the coefficient of $1/N$ in $\lim_{k\to0}(S_{00}(k)-1)/(2ik)$ for two rhos in the ’t Hooft limit of four-dimensional continuum $SU(N)$ QCD with fixed flavor count, fixed masses and exact up–down isospin. The first index is spin. We give two results with different assumptions.

1. **Forward reconstruction.** For a regular threshold, the forward difference $C(1)-C(0)$ defined below determines all five $32\pi m_\rho A_{SI}$. Its rank drops to three if only transverse spin is used. With the usual planar pole hypothesis and a finite number of subtractions we give explicit, convergent, two-sided matrix bounds using only physical same-charge forward samples, a list of subthreshold pole **positions** and an upper bound on the inverse masses squared above threshold. No light-pole residues or subtraction constants need be supplied. A stronger one-subtraction hypothesis gives a pure pole sum and sign tests.
2. **A heavy-mass calculation.** For an equal-mass heavy doublet we compute the entire leading spin-independent Coulomb exchange contribution. In the maximally charged channel we also compute a spin combination whose first nonzero term probes the magnetic contact potential. These are exact results within the specified effective Hamiltonian expansion. Interpreting them as asymptotic QCD predictions requires the stated matching and scale assumptions.

Neither part supplies the strong-interaction data at general fixed quark masses. In particular no numerical QCD scattering lengths at light masses are inferred from the example in §5.

## 1. Which amplitude is meant

Use relativistic normalization $2E(2\pi)^3\delta^3(\mathbf p-\mathbf p')$ and $S=1+i(2\pi)^4\delta^4(P_f-P_i)\mathcal M$. Put $m=m_\rho|_{N=\infty}>0$, $T=4m^2$, and use $\mathcal M^{[1]}$, the coefficient of $1/N$ in the connected invariant amplitude for canonically normalized rhos. We work in ordinary parity-conserving QCD, with natural units.

We assume a massive one-rho pole at planar order and the standard large-$N$ meson expansion, with the four external pole residues taken out. This is the **large-$N$ expansion first**, followed by the threshold limit of its leading scattering term. At masses allowing rho decay, a finite-$N$ S matrix of asymptotic rhos need not exist. We make no interchange of that S matrix with a large-$N$ limit. A stable finite-$N$ definition would require a regular expansion up to threshold to agree. Lighter two-hadron cuts, external widths and iterations are assumed absent from the leading connected coefficient away from singularities.

Assume a finite, direction-independent threshold in canonical spin axes, no uncancelled threshold pole, and regular forward crossing at $s=0,T$. A positive mass gap in the exchanged sector and a nonresonant threshold are the intended regime. In particular a strictly massless exchanged particle may require a separate nonforward limit even when a numerator cancels a forward pole. The calculations below do not resolve that case or a pole tuned to threshold.

Let $t_{SI}$ be the eigenvalue of the constant threshold tensor $\mathcal M^{[1]}$ on the indicated spin and isospin. The two-body phase-space measure is $k\,d\Omega/(16\pi^2\sqrt{s})$, obtained by using the energy delta function with derivative $2k/E$ in the center of mass. Include $1/2!$ in the completeness relation for two members of the same boson multiplet, summing ordered internal indices. On the normalized constant angular wave the constant kernel has angular eigenvalue $4\pi$. Thus the leading term in $S_{00}-1$ is $i k\,t_{SI}/(8\pi\sqrt{s}\,N)+o(k)/N$. The constant has no matrix element to higher orbital waves. This gives the sign and normalization

$$
                  \boxed{A_{SI}=t_{SI}/(32\pi m)}.                 \tag{1}
$$

We use the diagonal matrix element even if other species are degenerate.

## 2. Threshold algebra and a charge-channel inversion

Use the three pairings $s=(12)(34),\ t=(13)(24),\ u=(14)(23)$ to label delta products $D_s,D_t,D_u$ on four real Cartesian indices, with particles 1,2 incoming. Thus $D_s{}_{ij,kl}=\delta_{ij}\delta_{kl}$, $D_t$ is the identity and $D_u$ swaps the pair. For each of spin and isospin these span the invariant operators since $3\otimes3=1\oplus3\oplus5$ without multiplicities. The projectors are $D_s/3,(D_t-D_u)/2,(D_t+D_u)/2-D_s/3$, as follows by taking the trace, antisymmetric part and symmetric traceless part of a matrix.

A swap of either incoming or outgoing legs simultaneously interchanges $t,u$ in spin and isospin. Consequently the coefficient matrix in $\sum_{p,q} W_{pq} D_p^{\rm spin}D_q^{\rm iso}$ and its allowed eigenvalues are

$$
 W=\begin{pmatrix}a&b&b\\ c&d&e\\ c&e&d\end{pmatrix},
 \qquad
 \begin{array}{ll}
 t_{22}=2(d+e),& t_{11}=2(d-e),\\
 t_{02}=t_{22}+6b,& t_{20}=t_{22}+6c,\\
 t_{00}=t_{22}+6b+6c+9a .
 \end{array}                                                    \tag{2}
$$

Indeed $D_s,D_t,D_u$ act on spin $S$ by $3\delta_{S0},1,(-1)^S$, and likewise for $I$. The other four eigenvalues vanish.

### Crossing in fixed spin axes

Use $w=s/T$ at $t=0$. Write $C(w)$ and $F(w)$ for the $9\times9$ spin matrices of $\mathcal M^{[1]}$ for ordered $+-\to+-$ and $++\to++$, respectively, on their common analytic continuation. The latter is pure $I=2$. Charged vectors $(1,\pm i,0)/\sqrt2$, conjugated for outgoing particles, contract the isospin deltas into $(1,1,0)$ and $(0,1,1)$ respectively.

Take beam axis 3, metric $+---$, and transverse polarizations along axes 1 and 2. For either momentum $p=(E,0,0,p_z)$ take

$$
 \epsilon_3(p)=(p_z,0,0,E)/m .
$$

This is the boost of the **same** rest axis on both beams. It commutes with boosts in the beam plane in the sense $\epsilon_3(\Lambda p)=\Lambda\epsilon_3(p)$. In forward kinematics crossing legs 2 and 4 sends the second momentum to its negative, $s$ to $T-s$, and the charge to its conjugate. Each longitudinal vector on these legs changes sign, while a transverse one stays fixed. Real linear polarizations and analytic continuation of the covariant contractions thus give

$$
 C(w)=\mathcal X F(1-w),\qquad
 (\mathcal X B)_{ij,kl}=\eta_j\eta_l B_{il,kj},
 \qquad(\eta_1,\eta_2,\eta_3)=(1,1,-1).                          \tag{3}
$$

Equivalently this follows before any change of frame by extending the two collinear momenta to complex momenta and crossing the real isovector amplitude with all four momenta incoming. The two longitudinal vectors have mutual product $1-2w$. In a parity-even forward tensor transverse indices occur in pairs, and any longitudinal contractions with the opposite momentum also occur in pairs. The latter products are proportional to $w(w-1)$, so this convention introduces no square-root branch in those components. We assume the ordinary Lorentz-covariant crossing law. $\mathcal X$ is an involution. It can destroy positivity, as partial transposition of $D_s$ gives the swap $D_u$ before conjugation by the longitudinal signs.

### The five-entry formula

At $w=1$, $C$ has spin pairing coefficients $(a+b,c+d,c+e)$ and $F$ has $(2b,d+e,d+e)$. Set

$$
 \Delta=C(1)-C(0)=C(1)-\mathcal X F(1).
$$

In the following subscripts denote Cartesian slots with a comma between the initial and final spin pairs. Direct substitution yields

$$
\begin{array}{lll}
 x=\Delta_{11,22}=a+b-d-e, & y=\Delta_{12,12}=c-e,
 &z=\Delta_{12,21}=c+e-2b,\\
 h=\Delta_{33,11}=a+b+d+e, & j=\Delta_{31,31}=y,
 &k_*=\Delta_{31,13}=c+e+2b,\\
 l=\Delta_{33,33}=x+y+z .
\end{array}                                                     \tag{4}
$$

In particular

$$
\boxed{\begin{aligned}
 b&=(k_*-z)/4,& e&=(k_*+z-2y)/4,& c&=y+e,\\
 a&=(h+x)/2-b,& d&=(h-x)/2-e .
\end{aligned}}                                                   \tag{5}
$$

Equations (2) and (5) define a linear map $\mathcal L$ with $\mathcal L(\Delta)=(t_{00},t_{02},t_{11},t_{20},t_{22})$. The transverse restriction has only $x,y,z$ multiplying the three transverse pairings, which are independent and freely specifiable by (5). It has rank three. Two mixed components restore rank five. For instance $t_{22}=h-x$ and $t_{02}-t_{22}=3(k_*-z)/2$. These provide independent checks against the same-charge threshold measurement. This inversion uses a **difference**, so energy-independent forward subtraction matrices drop out.

## 3. Spectral hypotheses and a one-subtraction consequence

Here is the precise extra input used for the bounds. Write $\lambda_n=M_n^2/T,\ r_n=1/\lambda_n$. Suppose for some known integer $p\ge1$

$$
 C(w)=\sum_{a=0}^{p-1} Q_a w^a+
        \sum_n W_n\,\frac{(r_n w)^p}{1-r_n w}.                  \tag{6}
$$

All poles have $0<r_n<\infty,\ r_n\ne1$. There are finitely many distinct $r_n>1$, known or covered by a finite list $L$ of exact positions greater than 1. Their real symmetric weights are unrestricted. The remaining poles obey $0<r_n\le q<1$ with known $q$, $W_n\succeq0$, and $\sum_{r_n<1}r_n^p\operatorname{tr}W_n<\infty$. Here $B\succeq0$ means real symmetric positive semidefinite. A positive matrix measure in this last sum works as well.

We take these planar assumptions as additional input. The conventional motivation is single-meson factorization at leading order. The crossed channel of $+-$ at fixed forward transfer is $++$, which cannot create an ordinary quark-antiquark meson. We assume there are no leading exotic poles in that channel, no other left singularities, and no extra fixed-transfer singularity. At a physical direct pole above threshold the coefficient of $1/(\lambda_n-w)$ is a Gram matrix of production vertices by ordinary pole factorization with positive-norm intermediate states. It equals $\lambda_n W_n$. Below threshold momenta are continued and no such sign is imposed. The use of positivity is on $C$, **after** crossing the same-charge data.

For meromorphic amplitudes, (6) follows, for example, by Cauchy's formula applied on expanding circles to $C(\zeta)/[\zeta^p(\zeta-w)]$, assuming $\sup\|C\|=o(|\zeta|^p)$ on those circles and the stated summability. The pole at zero supplies the Taylor polynomial and the remaining residues give the displayed subtracted kernels. We use (6) itself as the hypothesis. There is no assumption that a finite set of exchanges exhausts QCD. For context, [the recent four-rho bootstrap](https://arxiv.org/pdf/2612.41357) discusses planar exchange, subthreshold signs and high-energy bounds in §§4–5. The present threshold inversion, finite-sample construction and heavy calculation are derived here. The [source attached to the card](https://arxiv.org/abs/2610.35176) studies the charged pion pair.

If $p=1$, (4)–(6) give a direct single-meson sum rule

$$
 32\pi m\, A=\mathcal L\left(\sum_n\frac{W_n}{\lambda_n-1}\right). \tag{7}
$$

It needs masses and forward on-shell residues. In particular increasing $p$ while retaining only this pole sum would in general miss polynomial terms. Put $U=\sum_{\lambda_n<1}W_n/(\lambda_n-1)$. Then $\Delta-U\succeq0$. This gives sign tests even for arbitrary light residues when those are supplied. For example, if $v=|33\rangle-(|11\rangle+|22\rangle)/2$,

$$
 t_{20}-t_{02}-4t_{22}\ \ge\ 2v^{\mathsf T}U v,\qquad
 t_{20}-t_{02}\ \ge\ 3u^{\mathsf T}Uu,\quad
 u=(|12\rangle+|21\rangle)/\sqrt2
$$

since $v^{\mathsf T}\Delta v=3(c-b)-2t_{22}$ and $u^{\mathsf T}\Delta u=2(c-b)$. In particular dropping the light part without a sign argument would change these bounds.

## 4. A finite-data theorem for arbitrary $p$

The difficulty in continuing from $w\le0$ to $w=1$ is that there can be poles in between. The following weights integrate every such pole exactly and give a matrix error estimate from the same measurements.

**Data.** Choose a degree $d_f\ge0$ and $n\ge p+|L|+2d_f+1$ distinct nodes $w_0=0,\ w_i<0$ for $i>0$. Measure only $F(1-w_i)$, including polarizations, and form $C_i=\mathcal X F(1-w_i)$. All sampling energies are physical $s\ge T$ in the same-charge channel. No measurement of the opposite-charge channel is used.

**Construction.** Take any real polynomial $G$ of degree at most $d_f$ with $G(1)=1$. Form polynomials

$$
 D(r)=\prod_{i=1}^{n-1}(1-rw_i),\qquad
 P(r)=\prod_{\ell\in L}\frac{\ell-r}{\ell-1},\qquad
 B(r)=D(1)r^p P(r)G(r)^2,\qquad
 E(r)=\frac{D(r)-B(r)}{1-r}.
$$

Both $E,B$ have degree at most $n-1$ since $B(1)=D(1)$. Find weights by the two identities

$$
 \frac{E(r)}{D(r)}=\sum_i\frac{\alpha_i}{1-rw_i},
 \qquad
 \frac{B(r)}{D(r)}=\sum_i\frac{\beta_i}{1-rw_i}.                 \tag{8}
$$

They exist uniquely. After clearing $D$, evaluation at the $n-1$ roots of $D$ determines the nonzero-node coefficients, and evaluation at 0 gives the last coefficient. Define

$$
 Z=\sum_i\alpha_i C_i-C_0,\qquad H=\sum_i\beta_i C_i,
 \qquad b_q=1/(1-q).
$$

**Conclusion.** In Loewner order,

$$
             \boxed{0\preceq H\preceq\Delta-Z\preceq b_q H}.       \tag{9}
$$

In particular the conclusion includes explicit error bars on each length, even for linear combinations of entries of indefinite sign.

**Proof.** The identities (8) imply

$$
 \frac1{1-r}-\sum_i\frac{\alpha_i}{1-rw_i}
       =\frac{B(r)}{(1-r)D(r)} .                                \tag{10}
$$

The right side and the second fraction in (8) vanish through order $p-1$ at 0. Comparing Taylor coefficients shows that $\sum_i\alpha_i w_i^a=1$ and $\sum_i\beta_i w_i^a=0$ for $0\le a<p$. Thus the subtraction polynomial is reproduced at 1 by the first weights and killed by the second. For each pole separately the subtracted kernel in (6) differs from $1/(1-rw)$ by a polynomial of degree $<p$. The same cancellation applies. Every light pole has $B(r_n)=0$, so it contributes zero to the **error** and to $H$, regardless of its sign or size. Its effect on the desired value is already in $Z$. We get

$$
 H=\sum_{r_n<1} W_n\frac{B(r_n)}{D(r_n)},\qquad
 \Delta-Z=\sum_{r_n<1} W_n\frac{B(r_n)}{D(r_n)}\frac1{1-r_n}.
$$

Both sums converge absolutely by (6). On $[0,q]$ all factors in $P,D$ are positive and $B\ge0$, while $1\le(1-r)^{-1}\le b_q$. This proves (9). The proof uses no cancellation of separately divergent unsubtracted sums.

### Component intervals and noise

Set $Y=Z+(1+b_q)H/2$. For a row $\mathcal L_a$ of (2),(5), let $s_a$ be the sum of the absolute coefficients after collecting like entries. A sufficient interval for $32\pi m A_a$ has center $\mathcal L_a(Y)$ and radius

$$
 R_a=s_a\,(b_q-1)\operatorname{tr} H/2.                        \tag{11}
$$

Indeed the operator norm of the symmetric error is at most $(b_q-1)\|H\|/2$, which is bounded by the trace expression and controls every entry. If each input entry has absolute error at most $\varepsilon$, crossing preserves this entrywise bound. Compute the center with the observed values and replace $\operatorname{tr}H$ by $\max(0,\operatorname{tr}H_{\rm obs})$ in (11). Enlarge the resulting radius by

$$
 s_a\varepsilon\left[1+\sum_i|\alpha_i|+(5b_q-4)\sum_i|\beta_i|\right].   \tag{12}
$$

In fact the center uses a factor $(1+b_q)/2$ on $H$ and the trace error is bounded by $9\varepsilon\sum|\beta_i|$. This also works if the polynomial was selected from noisy data, by applying the deterministic inequalities to the selected weights. It does not cover uncertain pole positions or a wrong $p$ or $q$. Arbitrary approximations to the light masses do not give exact zeros in (10).

There is an extension when independent residue bounds are available. Allow the actual light positions to lie in compact intervals $I_\ell\subset(1,\infty)$ with a bound $b_\ell$ on the sum of their weight norms in each interval, and choose nominal zeros there. Define

$$
 d_H=\sum_\ell b_\ell\sup_{I_\ell}|B/D|,\qquad
 d_Z=\sum_\ell b_\ell\sup_{I_\ell}|B/[(1-r)D]|.
$$

For exact samples remove the light residuals from $H$ and $\Delta-Z$ before applying the matrix inequalities. By (8)–(10) their norms are at most $d_H,d_Z$. The trace of the corrected $H$ differs by at most $9d_H$. The same center and nonnegative trace prescription as for (12) therefore work with an additional radius $s_a[d_Z+(5b_q-4)d_H]$. This covers bounded uncertainties in light positions even if the corresponding weights are indefinite. The exact-position result requires no such residue bounds.

### Convergence and a choice using the data

For one explicit convergent scheme let $n=p+|L|+2d_f+1$. With $T_d$ the Chebyshev polynomial $T_d(\cos\theta)=\cos(d\theta)$, choose

$$
 G(r)=T_{d_f}(2r/q-1)/T_{d_f}(2/q-1).
$$

Put $a_q=2/q-1,\ \rho_q=a_q+\sqrt{a_q^2-1}>1$. On $[0,q]$, $|G|\le 2\rho_q^{-d_f}$ by the elementary identity $T_d(a_q)=(\rho_q^d+\rho_q^{-d})/2$. Take all nodes in $[-\delta,0]$ with $0<\delta<\rho_q-1$. Since $D(1)/D(r)\le(1+\delta)^{n-1}$,

$$
 \operatorname{tr}H\le
 4P(0)(1+\delta)^{p+|L|}
 \left(\frac{1+\delta}{\rho_q}\right)^{2d_f}
 \sum_{r_n<1} r_n^p\operatorname{tr} W_n .
$$

Thus the exact-data intervals shrink to points. No convergence at fixed nonzero measurement error follows.

One can instead minimize $\operatorname{tr}H$ over the coefficients of $G$ subject to $G(1)=1$. Every trace moment

$$
 M_j=\sum_{r_n<1}\frac{D(1)r_n^{p+j}P(r_n)}{D(r_n)}
             \operatorname{tr}W_n,\qquad 0\le j\le 2d_f
$$

is obtained by the second expansion in (8) with numerator $D(1)r^{p+j}P(r)$, using the same data. The objective is $g^{\mathsf T}(M_{i+j})g$ for $G(r)=\sum g_i r^i$. The matrix is PSD by the displayed formula. A minimum exists as the distance squared from zero to the image of an affine subspace under the matrix square root, a closed affine subspace in finite dimensions. Solve $(M_{i+j})g=\nu\mathbf1,\ \mathbf1^{\mathsf T}g=1$, allowing singular matrices. Any solution minimizes by expansion about that solution. This cannot increase the exact-data trace bound over the Chebyshev choice.

If there are at most $d_f$ distinct heavy poles of nonzero weight, a polynomial vanishing on them and normalized at 1 exists. The minimum is then zero, $H=0$, and the answer is exact without having supplied **any** heavy masses or residues. The same inference from a measured exact zero assumes (6). For a small nonzero minimum, (9) bounds the remaining error.

## 5. What the finite example checks

The following artificial amplitude fixes independent ground truth for the verifier. Put $z_s=s/T,\ z_t=t/T,\ z_u=u/T$. Use the product of polarization dot products in pairing $i$, times the isospin deltas in pairing $j$, and sum over $i,j$ with coefficients

$$
 K_{ij}=\begin{cases}
 d_0+\alpha z_i+\sum_\nu g_\nu/(\lambda_\nu-z_i),&i=j,\\
 e_0+\beta z_i+\gamma z_j,&i\ne j.
 \end{cases}
$$

A permutation of the legs permutes the three pairings everywhere, giving crossing and Bose symmetry. The five polynomial parameters by themselves span the threshold space $a=d_0+\alpha,b=e_0+\beta,c=e_0+\gamma,d=d_0,e=e_0$. This example tests polynomial ambiguities under a finite-subtraction hypothesis. It is not claimed to meet a one-subtraction bound.

Choose $(d_0,e_0,\alpha,\beta,\gamma)=(1,-2,3,5,-1)$, and pairs $(\lambda,g)=(1/3,2),(3/4,1),(2,1),(3,3),(5,2)$. For $C(w)$ the $s$-pole numerator at $w=\lambda$ is $g\,f f^{\mathsf T}$, where $f$ is the flattened diagonal matrix $\operatorname{diag}(1,1,2\lambda-1)$. This follows by contracting the two longitudinal vectors and the transverse ones. Thus $W=g f f^{\mathsf T}/\lambda$. The $t$ exchange at zero transfer is constant and the $u$ pole absent in $C$. The contact terms have degree at most three at forward kinematics. Accordingly $p=4,q=1/2,L=\{3,4/3\}$ work. The code takes $w_i=-i/[2(n-1)]$, evaluates $F(1-w_i)$ and compares the crossed matrices with the directly built $C(w_i)$.

The known threshold eigenvalues follow from (2) by adding $\sum g/(\lambda-1)$ to $a$ and $\sum g/\lambda$ to $d$. With 15 nodes the degree-four Chebyshev check gives rational intervals rounded outward. The conservative multiplier of a uniform entry error exceeds $5\times10^{18}$ for this choice. The test illustrates severe ill-conditioning. With 13 exact nodes the degree-three data-selected polynomial gives zero error. Both calculations are tests on synthetic data only.

## 6. A calculable mass regime independent of the dispersion argument

### 6.1 Statement and assumptions

Consider a sequence of theories with degenerate heavy $u,d$ of mass $M$, taking the planar coefficient at each fixed mass first. Let $\kappa=\lim C_F\alpha_s$ at the inverse Bohr radius, with $C_F=(N^2-1)/(2N)$, $R=2/(M\kappa)$. Assume $\kappa\ll1$, $M\gg M\kappa\gg M\kappa^2\gg\Lambda_{\rm QCD}$, in a consistent nonrelativistic mass and coupling scheme at leading order. The rho means the lowest isotriplet vector $1S$ state. At this order $m=2M+O(M\kappa^2)$ in a threshold mass convention. Nothing requires the vector to be a light-quark meson along this sequence.

The following hypotheses specify the effective-theory result.

* Use the equal-mass four-constituent Schrödinger Hamiltonian with kinetic energy $\sum \mathbf p_i^2/(2M)$, pairwise color interaction $\alpha_s T_i^a T_j^a/r_{ij}$ summed over pairs and adjoint index, and no annihilation. The two isolated singlets bind with this same Coulomb interaction. At leading order in $1/N$ the two possible singlet pairings are decoupled, with perturbative rearrangement at order $1/N$. Take the first on-shell coefficient at nonzero relative momentum before threshold, with a regular Born expansion and no resonant enhancement. We compute this coefficient, including all internal Coulomb binding. The large-$N$ heavy Hamiltonian is discussed in [arXiv:2407.18298, §2](https://arxiv.org/pdf/2407.18298). A related quark-interchange approximation appears in [arXiv:nucl-th/0007025](https://arxiv.org/abs/nucl-th/0007025).
* For the spin correction use the tree magnetic potential below. Spin-independent modifications can change the common exchange integral by relative $o(1)$. Assume the spin-independent dynamics is flavor blind and conserves constituent lines, the external ground states admit ordinary perturbation theory, and the only spin terms through relative order $\kappa^2$ are the tree magnetic, tensor and spin-orbit terms with possible relative $o(1)$ matching corrections. More precisely the omitted spin-dependent effects on the $1/N$ lengths are assumed $o(R\kappa^2)$. We assume this weak-coupling power counting. Deriving the matching and bounding nonperturbative errors remain outside this calculation. See [the heavy-quark EFT review](https://arxiv.org/abs/hep-ph/0410047) for context.
* In $I=2$ choose $u\bar d\,u\bar d$. No quark can annihilate with an antiquark of the same flavor. This is the regime where the calculation gives a conditional leading QCD prediction. For other isospins we report only a line-conserving contribution. We have no estimate uniform in $M$ for annihilation through nearby one-meson poles there.

Under these assumptions the exact leading Coulomb contribution in order $00,02,11,20,22$ is

$$
 \boxed{\displaystyle
  A^{\rm Coul}/R=(-13/12,\ 13/6,\ 0,\ 13/6,\ -13/3).}              \tag{13}
$$

In particular the heavy exotic-channel predictions including the spin test are

$$
 \boxed{\begin{aligned}
 A_{22}/R&=-13/3+o(1),& A_{02}/R&=13/6+o(1),\\
 (A_{02}+A_{22}/2)/R&=-\kappa^2+o(\kappa^2),\qquad&
 A_{02}/A_{22}&=-1/2+(3/13)\kappa^2+o(\kappa^2).
 \end{aligned}}                                                  \tag{14}
$$

The spin test cancels the need for the spin-independent radiative correction to the leading coefficient. In the same approximation $\Delta_{\rm hf}=m_\rho-m_{\rm PS}=M\kappa^4/3+o(M\kappa^4)$ for the isotriplet pseudoscalar partner. Thus $\kappa^2$ in the ratio can equivalently be replaced by $\sqrt{6\Delta_{\rm hf}/m_\rho}$ at this accuracy.

### 6.2 Color, spin and statistics

Label quarks 1,3 and antiquarks 2,4. Denote the two unit color tensors by $A=\delta_{12}\delta_{34}/N$, $B=\delta_{14}\delta_{32}/N$, with inner product $1/N$. For $N\ge3$ the singlet tensors are spanned by these contractions, by splitting a fundamental times an antifundamental into the scalar and traceless matrices. The generators are normalized by $\operatorname{tr}T^aT^b=\delta^{ab}/2$, with antiquarks carrying $-T^{a*}$. Completeness on traceless matrices gives

$$
 \sum_a T^a_{ij}T^a_{kl}=(\delta_{il}\delta_{jk}-\delta_{ij}\delta_{kl}/N)/2.
$$

This yields the stated $C_F$ by contraction. In the $A$ state every intercluster color matrix element vanishes on the diagonal because the generators are traceless. Between $B,A$ the two crossed quark-antiquark pairs 14,23 give $-C_F/N$ each, since they are singlets on the bra. The like pairs 13,24 give $+C_F/N$ by the identity or by color neutrality of each incoming meson. The off-diagonal elements are consequently first order in $1/N$ with $\kappa$ fixed. At $N=\infty$ the color Gram matrix is the identity and each pairing has only its own internal binding.

Let $\Phi$ be a product of $A$, two isolated normalized bound states, and a free relative wave, in an allowed even orbital channel. Use $P_{ij}$ for full swaps of particles, with a superscript for a swap of particular indices. Since $P_{13}P_{24}\Phi=\Phi$, the antisymmetrized wave with unit asymptotic norm in the even relative space is $(1-P_{24})\Phi/\sqrt2$. The two terms occupy different cluster configurations at large separation. The short-range overlap at finite separation must be accounted for in the transition kernel.

Specifically, the on-shell first-order kernel is computed with $H_{\rm full}-E$. In a nonorthogonal channel basis with metric $1+g$, orthonormalization gives $H_1-\{g,H_0\}/2$ at first order by expanding $(1+g)^{-1/2}$. Between equal-energy $H_0$ eigenstates this is precisely the subtraction of $Eg$. Equivalently act on the incoming cluster wave with $H_{\rm full}-E$, which leaves only $V_{\rm inter}$ because the internal Hamiltonian and relative kinetic energy give $E$. Since $P_{24}$ commutes with the full Hamiltonian, the two factors $1/\sqrt2$ and $(1-P_{24})^2=2(1-P_{24})$ give a zero direct term and the single exchange term

$$
                   K=-\langle\Phi_f|P_{24} V_{\rm inter}|\Phi_i\rangle.   \tag{15}
$$

This is the kernel on even relative wave functions integrated over full relative space. With relative plane waves $e^{i\mathbf k\cdot\mathbf R_{\rm rel}}$, their even projection is a cosine, equal to one at threshold. There is no second exchange factor. At this order further intercluster insertions cost another $1/N$ under the nonresonance assumption. We use the nonrelativistic Born relation $A=-\mu_{\rm rel}[N K]_{\rm planar}/(2\pi)$, $\mu_{\rm rel}=m/2=M$ at leading order. Indeed the outgoing free resolvent kernel of $E+\nabla^2/(2\mu_{\rm rel})$ is $-\mu_{\rm rel} e^{ik r}/(2\pi r)$, and the constant term of the scattered wave is the partial amplitude $(S_{00}-1)/(2ik)$. This is the even partial-wave convention of (1).

For two constituent spin-$1/2$ triplets coupled to $S$, the spin swap $P^{s}_{24}=1/2+2\mathbf s_2\cdot\mathbf s_4$. Projecting onto each triplet makes each constituent spin half its cluster spin by symmetry. Thus

$$
 \sigma_S=\langle P^s_{24}\rangle
      =\tfrac12+[S(S+1)-4]/4\in\{-1/2,0,1\}
$$

in ascending order. Isospin gives the identical $\sigma_I$ since the conjugate doublet is unitarily equivalent to a doublet by the same antisymmetric tensor on both antiquarks. A line-conserving scalar in spin and flavor therefore contributes the common multiplier $\sigma_S\sigma_I$. In particular the zero for $11$ in (13) makes no assertion about its annihilation contribution.

### 6.3 Two Coulomb integrals

The two-body orbital is $R^{-3/2} f(r/R)$, $f(r)=e^{-r}/\sqrt\pi$, by direct substitution in the Schrödinger equation with reduced mass $M/2$. For the moment measure distances in units of $R$. With translation volume removed (set $\mathbf x_1=0$), the product of four orbitals is $f_{12}f_{34}f_{14}f_{32}$. The change from the two internal coordinates and relative cluster position to the three remaining particle positions has unit absolute Jacobian. Define $J_{ij}$ by integrating this product times $1/r_{ij}$ over the three positions. For the distance $r=r_{13}$ let $S_f=f*f$, $H_f=(f/r)*f$, with ordinary convolution in three dimensions. Then

$$
 S_f(r)=e^{-r}(1+r+r^2/3),\qquad H_f(r)=e^{-r}(1+r).
$$

Indeed, for distances $r_1,r_3$ from two centers use $\xi=(r_1+r_3)/r,\ \nu=(r_1-r_3)/r$. The volume element after azimuthal integration is $\pi r^3(\xi^2-\nu^2)d\xi\,d\nu/4$, from $2\pi r_1 r_3\,dr_1dr_3/r$. Integrating $-1\le\nu\le1,\ \xi\ge1$ reduces the two integrals to $r^3\int_1^\infty e^{-r\xi}(\xi^2/2-1/6)d\xi$ and $r^2\int_1^\infty e^{-r\xi}\xi\,d\xi$. Integration by parts proves the formulas, including their continuous limits at zero.

Integrating positions 2 and 4 first now gives

$$
 J_{13}=J_{24}=4\pi\!\int_0^\infty r S_f^2\,dr=25\pi/3,\qquad
 J_{14}=J_{23}=4\pi\!\int_0^\infty r^2 S_f H_f\,dr=21\pi/2
$$

by $\int_0^\infty r^n e^{-2r}dr=n!/2^{n+1}$. Restoring units contributes $R^2$. Equations (15) and the color factors give

$$
 A^{\rm Coul}=\frac{M}{2\pi}\,2\kappa R^2(J_{13}-J_{14})\sigma_S\sigma_I
              =-\frac{13}{3}R\,\sigma_S\sigma_I ,
$$

proving (13).

### 6.4 Why the first spin correction can be isolated

For $I=2$, every spin-independent rearrangement contribution proportional to $\sigma_S$ cancels in $A_{02}+A_{22}/2$. In the stated planar line-conserving expansion one constituent permutation is required, and all spin-independent kernels have precisely this factor. A scalar correction to an external triplet orbital or to the meson mass is common to both channels and cancels as well. With unperturbed $S$-waves and zero external momentum, a single spatial vector or traceless rank-two orbital tensor integrates to zero by rotation invariance. This removes single spin-orbit and tensor insertions, including one external $D$-wave admixture against a scalar kernel. Corrections to external triplet $S$-waves from the internal spin contact use the same triplet eigenvalue $1/4$ in both channels. We therefore need only the intercluster spin contact at this order.

The tree Pauli magnetic exchange in momentum space has spin part

$$
 -\frac{4\pi\alpha_s}{M^2}\,T_i^a T_j^a
 \left(\mathbf s_i\cdot\mathbf s_j-
 \frac{(\mathbf s_i\cdot\mathbf q)(\mathbf s_j\cdot\mathbf q)}{\mathbf q^2}\right).
$$

This is the matching convention from the two magnetic currents $i\,\mathbf s\times\mathbf q/M$ at opposite transfers, contracted with the spatial minus sign relative to Coulomb exchange. Angular averaging gives $2\mathbf s_i\cdot\mathbf s_j/3$, hence the contact is

$$
 -\frac{8\pi\alpha_s}{3M^2}\,T_i^a T_j^a
       (\mathbf s_i\cdot\mathbf s_j)\,\delta^3(\mathbf r_{ij}) .
$$

For a singlet it gives the positive triplet-minus-singlet splitting $8\pi\kappa/(3M^2)\,|\psi(0)|^2=M\kappa^4/3$.

Replacing $1/r_{ij}$ by $\delta^3(\mathbf r_{ij})$ in the orbital integral gives a dimensionless 1 for pair 13 by normalization and $f(0)\int f(r)S_f(r)d^3r=7/2$ for pair 14. Pair 24 and 23 give the same respective values. For even $S$, the expectation of $P^s_{24}\,\mathbf s_i\cdot\mathbf s_j$ on the coupled triplets equals

$$
 C_{13}=C_{24}=\tfrac12-\sigma_S/4,\qquad
 C_{14}=C_{23}=\sigma_S/4.
$$

For the first relation use $\mathbf s_i\cdot\mathbf s_j=P^s_{ij}/2-1/4$ and the even cluster swap. For the second, commute the swap through the dot product to obtain a triplet dot product acting to the left. With $\sigma_I=1$, the contact alone contributes

$$
 \frac{A_{S2}^{\rm contact}}{R\kappa^2}
       =-\frac43\left(C_{13}-\frac72 C_{14}\right).
$$

The bracket in the $S=0$ channel plus half the $S=2$ bracket is $3/4$. This proves the spin combination and, dividing by the leading $A_{22}$, the ratio in (14). The individual contact terms are only part of the corrections to the two individual lengths.

## 7. Verification boundary and open gap

The verifier uses integer and rational arithmetic. It checks the projector and crossing maps on a basis, the polynomial identities, positive matrix differences by exact Schur complements, both sample schemes against the known crossed amplitude, finite-color examples of the Fierz contractions, the constituent spin states and the radial polynomials. As an extra check of $J_{14}$, with Fourier transform $\int e^{-i\mathbf p\cdot\mathbf x}f(\mathbf x)d^3x$, the transforms of $f,f/r$ are $8\sqrt\pi/(1+p^2)^2,4\sqrt\pi/(1+p^2)$. Multiplying three of the former by one of the latter and integrating $d^3p/(2\pi)^3$ gives $512\,{\rm B}(3/2,11/2)$, using the Euler beta integral. The code checks this value divided by $\pi$. Ten mutations must each fail at the indicated check.

The proof uses the standard scattering normalization, crossing, assumed planar analytic structure, and separately the heavy effective Hamiltonian and matching assumptions specified above. No algebra test establishes these hypotheses in continuum QCD. To obtain the requested five general values one still needs nonperturbative amplitude data with adequate precision and spectral information for §4, or equivalent input such as the full pole data and the stronger asymptotic condition in §3. No such determination, proof of the required analytic bounds in QCD, or resolution of singular mass choices is supplied here.
