# Scalar dispersion and the cost of infrared matching on a cubic loop graph

**PC-12681 · Partial Result**

## 1. Result and scope

Consider the scalar sector of a fixed cubic loop Hamiltonian. Keep every edge spin in $\{0,\tfrac12\}$, allow arbitrary Gauss-invariant geometry density matrices in that space, and replace geometry operators in the matter Hamiltonian by their instantaneous expectations. The test field is massless. Identify the mean cell volume with $(ah)^3$, with $h$ the fixed comoving spacing. Take the mean coefficients to be translation invariant and invariant under proper cubic rotations. Use the same time coordinate and scalar normalization throughout, as specified below.

Here are the results for this model.

* The two nonzero-volume vertex types have **opposite** signed inverse-volume matrix elements on the positive oriented-volume branch. We compute them from fundamental holonomies and fluxes. The ratios of the isotropically averaged gradient coefficient to the kinetic coefficient, in the units of §2, are $7/6$ and $2$.
* On an all-spin-$\tfrac12$ graph the test oscillator cannot simultaneously reproduce the unit gradient speed and the positive kinetic-bounce hybrid mass on any open bounce interval. Even matching the mass alone on $|t|\le t_*$ forces a sharp worst-case relative error of at least $0.12255966$ in the **spatial part** of the squared frequency on the shell $|k|h=1$.
* Allowing spin zero, require both coefficients to match in the infrared throughout $|t|\le t_*$. For the traceless convention of §2 the **least possible peak fraction of mean volume in negative orientation** lies in $(0.235796197,0.235796198)$. For the full matrix convention it lies in $(0.232312885,0.232312886)$. We optimize over the bounce cell size as well as over states. There is an attaining family in each case. In particular restriction to positive orientation, even allowing zero volume, precludes this match.
* In the matched model the entire conformal frequency is fixed on the admitted band,
  $$
  \boxed{\displaystyle
  \omega_{\rm test}^2(\mathbf k,\eta)=s_H(\eta)
       +\frac4{h^2}\sum_{i=1}^3\sin^2(k_i h/2).}                 \tag{1}
  $$
  The matching constraint is essential. A sine dispersion alone does not establish that a microscopic state can give (1).

These are conditional theorems about a **test scalar** and an inverse problem for its oscillator coefficients. Matching to $s_H$ is a demand imposed on this model. No microscopic evolution generating the optimizing density matrices is assumed or proved. In particular the calculation does not identify the test field with the gauge-invariant matter–metric perturbation $v_{\mathbf k}$.

### Background and external inputs

We use the massless limit of kinetic domination, a special case of the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012681/). Take as inputs the effective flat bounce and the hybrid mass in [arXiv:2402.08375, Eqs. (14), (17)–(18)](https://arxiv.org/pdf/2402.08375). Write $w=t/t_*$, $dt=a\,d\eta$, put the bounce at zero and allow arbitrary $a_B>0$. With $G$ Newton's constant and $\rho_*$ the critical density,
$$
 t_*^{-2}=24\pi G\rho_*,\qquad
 a=a_B(1+w^2)^{1/6},\qquad p=\rho=\rho_* /(1+w^2),\qquad
 s_H=\frac{8\pi G}{3}a^2\rho
     =\frac{a^2}{9t_*^2(1+w^2)}.                               \tag{2}
$$
The hybrid infrared target is $v''+(k^2+s_H)v=0$, primes denoting conformal derivatives. We compare coefficients, without an adiabatic or initial vacuum assumption. The frequency here is an oscillator coefficient in a time-dependent background.

The microscopic input is the fixed-graph matter operator of [arXiv:2101.07659, Eqs. (2.24)–(2.30), (2.55), (2.61), (2.64)–(2.68)](https://arxiv.org/pdf/2101.07659). We restate the needed prescription. We borrow neither a solution of its gravitational evolution nor a near-bounce reduction of its dust system. Its §10, in particular Eq. (10.24) in the arXiv version, discusses a different coupled problem including dust and a late-time approximation. The single-mode moment analysis of [arXiv:2605.16592](https://arxiv.org/abs/2605.16592) does not enter our calculation.

Besides these physical inputs we use finite-dimensional spectral calculus for Hermitian matrices, the standard $SU(2)$ spin addition rule ($j_1\otimes j_2$ contains each spin from $|j_1-j_2|$ to $j_1+j_2$ in unit steps once), and the spin-network decomposition on a finite graph. The last says that for fixed edge labels the Gauss-invariant space factors into the invariant tensors at the vertices. It follows by taking the matrix element basis for each edge in the Peter–Weyl theorem, assigning the two representation indices to the two ends, identifying the dual with the equivalent spin representation and projecting independently onto invariants at each vertex. We also use uniqueness for linear ODEs with continuous coefficients and elementary calculus. All additional finite spectral claims are certified below.

## 2. Microscopic prescription

Use an even periodic cubic lattice, with at least four sites on each side and equal side lengths. At each vertex write all six edges as outgoing. An edge with label zero still has a holonomy in the operator before projection. Denote its spin generators by $J_{i\pm}$, put $D_i=J_{i+}-J_{i-}$ and use
$$
 T=\sum_{abc}\epsilon_{abc}D_1^a D_2^b D_3^c,\qquad
 A=\beta\ell_P^2/4>0,\qquad Q=-A^3 T,\qquad V=|Q|^{1/2}.         \tag{3}
$$
Here $\ell_P^2=\hbar\kappa$ in the microscopic source's convention. Its reference length $a_{\rm ref}$ is unrelated to the cosmological scale factor. In its notation $p^a=-(\ell_P^2/a_{\rm ref}^2)J^a$, so $a_{\rm ref}^2\beta X^i=-A D_i$. The sign in (3) matters. Positive orientation means $Q>0$. Use length unit $\sqrt A$ below, setting $A=1$. The physical volume unit is $A^{3/2}$, the inverse-volume unit $A^{-3/2}$, and the gradient coefficient unit $\sqrt A$. No equality between $\sqrt A$ and a particular cosmological cutoff is needed.

Let $U_{is}$ be the fundamental holonomy, $s\in\{-1,1\}$, and $\sigma_a$ the Pauli matrices. The commutator $[J^a,U]=-(\sigma_a/2)U$ implies
$$
 U J^a U^{-1}=J^a+\sigma_a/2.
$$
Conjugating the volume power before restricting spins therefore amounts to replacing $D_i$ by $D_i+s\,\boldsymbol\sigma/2$ on a common auxiliary doublet. This uses the outgoing generator at the vertex, and generators on other incident edges commute with $U$. Denote the shifted determinant by $T_{is}$. Thus
$$
 U_{is} V^{1/3}U_{is}^{-1}=(T_{is}^2)^{1/12}=Y_{is}.
$$
This reduction preserves every original edge spin, including spin zero. It also follows by applying unitary conjugation to the spectral projections. All matrices after the shift are finite.

There is a convention issue in Eq. (2.64) of the operator source. Reconstructing a matrix from its components along $\tau_a=-i\sigma_a$ projects onto its traceless part, since $\operatorname{tr}(\tau_a\tau_b)=-2\delta_{ab}$. The direct commutator matrix on the same line need not be traceless. We give results for both literal prescriptions. Let $P$ act only on auxiliary indices, with either
$$
 P(M)=M-\tfrac12\operatorname{tr}_2(M)\mathbf1_2
 \quad\text{(traceless)},\qquad
 P(M)=M\quad\text{(full matrix)}.
$$
In both cases set
$$
 \Delta_i=P(Y_{i+}-Y_{i-}),\qquad
 C=\sum_{ijk}\epsilon_{ijk}\operatorname{tr}_2(\Delta_i\Delta_j\Delta_k),
 \qquad \mathcal I=18\,i_{\rm c} C,                              \tag{4}
$$
where $i_{\rm c}=\sqrt{-1}$. Indeed the commutator matrix is $i_{\rm c}P(Y_{is}-V^{1/3}\mathbf1_2)$. In the alternating triple product the three sums weighted by $s_1s_2s_3$ take three differences. The prefactor $-18\cdot64/(\beta\ell_P^2)^3$ becomes $-18$ in our units. The factor $i_{\rm c}^3$ gives (4). Auxiliary trace is taken **after** multiplication, without cycling noncommuting entries. Reversal of the three factors shows $C^\dagger=-C$. All $T_{is}$ are imaginary in the usual spin-$\tfrac12$ basis, as every determinant term has one $\sigma_y$. Thus $C$ is real skew and $\mathcal I$ Hermitian. Simultaneous spin rotations rotate the auxiliary doublet as well, so the trace gives a gauge scalar.

Write $\phi_n,\pi_n$ for canonical scalar site variables with $\pi_n$ the integrated momentum. Use a positive proper-time lapse and the symmetrized scalar Hamiltonian. With $\delta_{is}\phi_n=\phi_{n+s e_i}-\phi_n$, its terms at site $n$ are
$$
 \tfrac12 \mathcal I\pi_n^2+
 \tfrac12\,\frac1{8}\sum_{s_1,s_2,s_3}\sum_{ij}
 s_i s_j\,\mathcal B_{ij}
 (\delta_{i s_i}\phi_n)(\delta_{j s_j}\phi_n),\qquad
 \mathcal B_{ij}=\tfrac12\{\mathcal I,D_i\cdot D_j\}.              \tag{5}
$$
The braces mean anticommutator. There is no potential. Proper cubic symmetry kills the off-diagonal expectations by two-axis sign flips, and equates the diagonal expectations. Define
$$
 I=\langle\mathcal I\rangle,\qquad
 B=\left\langle\tfrac13\sum_i\mathcal B_{ii}\right\rangle,\qquad
 L=ah,\qquad \langle V\rangle=L^3.                            \tag{6}
$$
We assume $I,B>0$ and sufficient smoothness for two time derivatives of the normalized field factor. These are mean conditions. We impose no microscopic energy positivity, no small-fluctuation assumption and no backreaction. A time-dependent geometry state is external data. This expectation prescription discards matter–geometry correlations. We retain the full expectations of operator products in (5).

## 3. Exact reduction to two vertex types

### 3.1 Invariant tensors and orientation

Call a half-spin edge active. Gauss invariance requires an even number of active edges by the central element $-\mathbf1$ of $SU(2)$. If one axis has no active edge, $T=0$ and the two shifts on each other axis still have zero determinant. Then (4) and (5) give zero geometry coefficients. Otherwise, up to proper cubic rotations, the only possibilities are

* four active edges, single positive edges on axes 1 and 2 and a pair on axis 3,
* six active edges, a pair on every axis.

A sign of a single edge can always be reversed along with a reversal of the paired axis by a proper rotation. Under a signed permutation of axes the determinant transforms by its determinant sign, and the $\Delta_i$ transform as a vector because $T_{is}^2$ is insensitive to an overall determinant sign. Thus (3)–(4) have the same orientation convention for every representative related by a proper rotation.

On a pair of active edges use the singlet $|0\rangle$ and the Cartesian triplets $|a\rangle=D^a|0\rangle$. In fact the $D^a$ are odd under pair exchange, $\langle0|D^a D^b|0\rangle=\delta_{ab}$ by rotational symmetry and $D^2=3$ on the singlet. Thus $D^a|b\rangle=\delta_{ab}|0\rangle$. The identity $D^2=3-(J_++J_-)^2$ gives eigenvalue 1 on the triplet.

For six edges there are five singlets. The three pairs have total spins $000$, the three permutations of $110$, or $111$, each contributing one invariant. The determinant interchanges $000$ and $111$ with magnitude $\sqrt6$ by the six orthogonal terms of the alternating tensor. It annihilates the other three since it flips all pair parities and the complementary sectors contain no invariant. The same selection rule holds for $\mathcal I$. Under exchange of one pair the $\Delta$ on its axis changes sign and the others are unchanged. Consequently (4) flips all three parities. On the two-dimensional block both $Q$ and $\mathcal I$ are imaginary Hermitian in a real invariant basis, hence proportional.

For four edges couple the two singles as one pair for counting purposes. The singlets have pair spins $00$ and $11$. Again $Q$ and $\mathcal I$ are imaginary Hermitian in a real singlet basis. For the product of singlets, $(J_1\times J_2)^a|0\rangle=-i_{\rm c}J_1^a|0\rangle$ on the singles, by $J_2|0\rangle=-J_1|0\rangle$ and the angular momentum commutator. The other pair contributes $D_3^a|0\rangle$. Therefore the off-diagonal magnitude of $T$ is $\sqrt3/2$.

On either block write $d_n$ for the eigenvalue of $\mathcal I$ on $Q>0$, $n=4,6$. The negative branch gives $-d_n$. On the six-edge block the two eigenvalues of $D_i^2$ in the pair basis are 3 and 1, so the anticommutator divided by two gives $2\mathcal I$. For the four-edge block the two single axes each give $\tfrac34\mathcal I$ and the pair gives $2\mathcal I$. The zero-volume sectors make no contribution to the trace of (5) since the $D_i^2$ preserve pair spins. This proves the following table, including for coherent superpositions after taking expectations of the listed operators.

| Active edges | $V$ | $\mathcal I$ at $Q>0$ | $\sum_i\mathcal B_{ii}/3$ at $Q>0$ |
|---|---|---|---|
| 4 spanning three axes | $u=(3/4)^{1/4}$ | $-g=d_4$ | $-r g$, $r=7/6$ |
| 6 on the nonzero block | $v=6^{1/4}$ | $d=d_6$ | $2d$ |

### 3.2 Finite certificate for the signs and magnitudes

The signs in the table use the following rigorous enclosures. Decimal endpoints in this proof denote rationals.

| Choice of $P$ | $d$ | $g$ |
|---|---|---|
| Traceless | $(3.92062850,3.92062851)$ | $(7.09923117,7.09923118)$ |
| Full matrix | $(3.73841624,3.73841625)$ | $(11.14475011,11.14475012)$ |

Here are explicit arithmetic details of the computer-assisted step. Use the unnormalized real product $S$ of singlets $(|10\rangle-|01\rangle)$ ordered by adjacent pairs, with the singles first in the four-edge case. Let
$$
 N=S^tS=2^{n/2},\quad 8T=i_{\rm c}K,\quad R=KS,\quad
 K R=-m S,\qquad m=48\ (n=4),\quad 384\ (n=6).
$$
Then $Q$ has positive eigenvector $(S-i_{\rm c}R/\sqrt m)/\sqrt{2N}$. From (4) one gets
$$
 d_n=-\frac{18}{N\sqrt m} R^t C S.                            \tag{7}
$$
In particular the sign is determined with respect to $Q$ in (3), without choosing an independent ordering of eigenvectors for the inverse.

For each shift construct $8T_{is}=i_{\rm c}K_{is}$ by using $\sigma_+-\sigma_-$ in each occupied pair slot, a single Pauli on a single edge and $s\sigma_{\rm aux}$ added in the shifted slot. Here the subscripts $+,-$ label the two spins. The matrices $K_{is}$ are integer skew. On a bit $b$, $\sigma_x$ flips, $\sigma_z$ multiplies by $(-1)^b$, and $\sigma_y$ flips and multiplies by $i_{\rm c}(-1)^b$. Each determinant term has exactly one imaginary factor to strip. Set $M=-K_{is}^2$. The following sets of nodes annihilate $M$ in the sense that $\prod_{\lambda}(M-\lambda\mathbf1)=0$.

| Block and shift | Nodes |
|---|---|
| Four, paired axis, either sign | $0,12,28,76$ |
| Four, single axis, plus | $0,48,96$ |
| Four, single axis, minus | $0,16,64,96$ |
| Six, any | $16$ times the set consisting of $0,1,4,6,14,38$ and the roots of $x^2-21x+4$ and $x^2-21x+100$ |

For reproducibility, the exact loop in **powers** in the verifier starts each column at $e_j$, accumulates the integer linear combination of its successive powers under $M$ using the monic polynomial from the table, and checks every entry is zero. The two quadratic factors in the last line scale to $x^2-336x+256c$ for $c=4,100$. The matrices have size 32 or 128. Distinct nonnegative nodes and Hermiticity justify the exact formula
$$
 Y_{is}=\sum_{\lambda}(\lambda/64)^{1/12}
            \prod_{\mu\ne\lambda}\frac{M-\mu\mathbf1}{\lambda-\mu}.
$$
The verifier constructs the interpolant coefficients with directed rounding, applies it to the saved integer columns, forms the signed difference and applies the selected projection for each axis as in (4), and sums all six permutations and both auxiliary diagonal entries in (7). For each $n$ it independently checks the unshifted $K$ block and the pair Casimirs on $S,R$. Integer bounds in units of $10^{-52}$ enclose arithmetic. A lower $p$-th root endpoint for a nonnegative integer numerator $j$ is the largest integer $l$ with $l^p\le j(10^{52})^{p-1}$, and the upper endpoint uses ceiling. Reciprocals require exclusion of zero. These finite checks prove the stated open intervals by strict endpoint comparisons. In particular treating the two readings of the source as identical would give distinguishable results.

### 3.3 Feasible means and a global construction

Let $H_j$ be the probability of the nonzero block of type $j=4,6$, and $M_j$ the probability of its positive branch minus that of its negative branch. The diagonalization above gives
$$
 \begin{aligned}
 &H_j\ge |M_j|,\quad H_4+H_6\le1,\quad L^3=u H_4+v H_6,\\
 &I=d M_6-g M_4,\qquad B=2d M_6-rg M_4,\\
 &\nu=\frac{\langle V\mathbf1_{Q<0}\rangle}{\langle V\rangle}
      =\frac12\left(1-\frac{uM_4+vM_6}{L^3}\right).
 \end{aligned}                                                  \tag{8}
$$
This uses no independence between vertices. If only the mean operators are uniform we may translation-average the state and use the resulting volume fractions averaged over sites.

Conversely these weights can be realized on a whole torus, which matters because labels are shared across edges. For six active edges use the uniform spin graph and the chosen branch intertwiner everywhere. For four use all third-axis edges, and on each of the first two axes use just the bonds from even coordinate to the next odd coordinate along that axis. This gives exactly one active edge on each such axis at every site. Rotate the corresponding intertwiner to the pattern at each vertex. Mix over translations and proper cubic rotations. Use global mixture weights $(H_j\pm M_j)/2$ for these graphs with the indicated orientations. Put the remainder on the entirely trivial graph, or on the zero-volume six-edge invariant sector when working with six edges alone. This realizes (8) and cubic symmetry. The construction can be made at every time by varying mixture probabilities. It asserts kinematic feasibility only.

## 4. From the graph to the canonical oscillator

For $i=j$ in (5), the same sign occurs twice. Its average gives half the sum of the squared forward and backward differences. Summing over all sites gives the forward square once, without cross terms between opposite edges. In particular no spurious zero arises at the zone face. In conformal time the expected Hamiltonian is
$$
 H_\eta=\tfrac a2\sum_n\left[I\pi_n^2+
                  B\sum_i(\phi_{n+e_i}-\phi_n)^2\right].
$$
Translations admit Fourier characters with $q_i=h k_i=2\pi m_i/N_{\rm side}$ modulo $2\pi$. Use $-\pi\le q_i<\pi$ and identify the two representatives of a zone face. Each link contributes $|e^{i q_i}-1|^2=4\sin^2(q_i/2)$. Continuous-band statements below use the continuous symbol, equivalently suprema over arbitrarily large even tori and limits of their modes, including limits approaching a specified shell. There is no assumption of continuum modes beyond this band.

For a real Fourier degree of freedom, Hamilton's equations give $\phi'=aI\pi$ and $\pi'=-aB\sum_i4\sin^2(q_i/2)\phi$. Eliminate $\pi$, define the canonical field $f=z\phi$, and use
$$
 z=(aI)^{-1/2},\quad c=L\sqrt{I B},\quad X=\sqrt{B/I},\qquad
 z^2=hX/c.
$$
The kinetic term after eliminating $\pi$ is $z^2\phi'^2/2$. A total derivative removes the mixed term after the rescaling. Equivalently $(z^2\phi')'=z f''-z''f$. Hence
$$
 f''+\left[\frac{c^2}{h^2}\sum_i4\sin^2(q_i/2)-\frac{z''}{z}\right]f=0.
                                                                    \tag{9}
$$
The coefficient of $k^2$ at small $k$ is $c^2$. Exact infrared matching means $c=1$ and $z''+s_H z=0$. This proves (1) if the two requirements can be met.

For physical wave vector $\mathbf p_{\rm phys}=\mathbf k/a$ we have $\mathbf q=L\mathbf p_{\rm phys}$. In particular $|\mathbf q|=1$ is an inverse-cell-length wave number. In the matched case the leading lattice correction and a global Taylor bound are
$$
 \omega_{\rm test}^2=s_H+k^2-\frac{h^2}{12}\sum_i k_i^4+E,\qquad
 |E|\le\frac{h^4}{360}\sum_i |k_i|^6,                            \tag{10}
$$
by expanding $2(1-\cos q_i)$ through degree five. The direction dependence at fixed $q=|\mathbf q|$ matters. Define the spatial response relative to $k^2$ at unit speed,
$$
 R(\mathbf q)=\frac{\sum_i4\sin^2(q_i/2)}{q^2}.
$$
For $0<q\le\pi$, its minimum is $R_a(q)=2(1-\cos q)/q^2$ on an axis, and its maximum is $R_d(q)=R_a(q/\sqrt3)$ on a body diagonal. Indeed $2(1-\cos\sqrt{x})$ has decreasing derivative $\sin\sqrt{x}/\sqrt{x}$ on $[0,\pi^2]$, since $\sin t-t\cos t$ has derivative $t\sin t$. Concavity at fixed sum of squares gives the extrema by the simplex vertices and the equal split. Also $R_a$ decreases by concavity and the zero at the origin. At $q=1$, $R_a$ lies in $(0.9193953882,0.9193953883)$ and $R_d$ in $(0.9725290338,0.9725290339)$. Thus a single radial function would lose information even with cubic symmetry.

## 5. What the kinetic bounce requires

With (2), $z''+s_H z=0$ becomes
$$
 (1+w^2) z_{ww}+\tfrac w3 z_w+\tfrac19 z=0.                     \tag{11}
$$
Let $y$ be its even solution with $y(0)=1$, $y_w(0)=0$. On $0\le w\le1$ we have
$$
 1-w^2/18\le y\le1,\qquad -w/9\le y_w\le0.
$$
In fact, as long as $y>0$, conformal concavity gives $y_w\le0$ and (11) then gives $y_{ww}\ge-1/9$. Integrating rules out a first zero. For **every** positive solution, uniqueness and the reflection symmetry give
$$
 \frac{z(w)+z(-w)}{2}=z(0)y(w).                               \tag{12}
$$
No time symmetry of the state has been presumed.

To evaluate the endpoint put $\xi=w^2/(1+w^2)$ and $y=(1+w^2)^{1/6}F_0(\xi)$. Differentiation gives
$$
 \xi(1-\xi) F_0''+(\tfrac12-\tfrac32\xi)F_0'+\tfrac19 F_0=0
$$
with derivatives here in $\xi$. Matching powers gives $F_0(0)=1$ and the ratio of successive terms at $\xi=1/2$,
$$
 \frac{t_{j+1}}{t_j}=\frac{(6j-1)(3j+2)}{18(2j+1)(j+1)}.
$$
The series and its differentiated series converge on compact subsets of $|\xi|<1$ by the ratio test, and substitution gives the required even initial conditions. All terms after the first are negative and each magnitude ratio at $1/2$ is less than $1/2$. Summing through $j=108$ and including a residual in $[t_{108},0]$ gives, with $b=2^{1/6}$,
$$
 y(1)=b F_0(1/2)\in(0.9535689563,0.9535689564),\qquad
 Y=y(1)^2\in(0.9092937544,0.9092937545).                         \tag{13}
$$

### Six active edges at every site

Here $X=\sqrt2$ by (8), so $c z^2=h\sqrt2$. Unit speed forces $z$ constant, incompatible with (11) for $z>0$. If we insist only on matching the mass, (12) gives at least one endpoint with $c\ge c(0)/Y$. The even solution attains speed range $[c(0),c(0)/Y]$.

For a region of wave vectors with response infimum $l>0$ and supremum $m$, minimize over these mass-matching states the supremum of $|c^2 R-1|$ in both time and wave vector. At the bounce and at the faster endpoint respectively the error is at least $1-c(0)^2 l$ and $c(0)^2 m/Y^2-1$. Balancing the two bounds gives the optimum
$$
 E_*=\frac{m/Y^2-l}{m/Y^2+l},\qquad c(0)^2=\frac2{m/Y^2+l}.    \tag{14}
$$
For the three regions below, use $z=z(0)y$ with this speed normalization. To see feasibility take $L_B^3=v/2$, $H_6=L^3/v\in[1/2,1/\sqrt2]$, $M_6=c/(\sqrt2 Ld)$ and all four-edge weights zero. Indeed $c<1.2$, $L>0.9$, $d>3.7$ imply $0<M_6<H_6$. Section 3.3 supplies the remaining zero-volume probability on the same six-edge graph. These states attain (14), since the extremes of $c^2 R$ are then the two used in the bound.

| Region | $(l,m)$ | $E_*$ to eight decimals |
|---|---|---|
| $q\to0$ | $(1,1)$ | 0.09480153 |
| $q=1$ | $(R_a(1),R_d(1))$ | 0.12255966 |
| $0<q\le1$ | $(R_a(1),1)$ | 0.13625387 |

These errors are relative to the continuum spatial term $k^2$. The total squared frequency also contains $s_H$. For the trigonometric enclosures the verifier sums $2(1-\cos x)/x^2$ through power $x^{40}$, bounding the alternating remainder by the next term for $x^2=1,1/3$.

## 6. Sharp orientation cost when spin zero is allowed

We now impose **both** matching conditions. The cell size at the bounce can vary between candidates. The objective is $\inf\sup_{|w|\le1}\nu(w)$ with $\nu$ from (8). The following proof includes the probability constraint on the whole time interval.

### 6.1 Two necessary inequalities

Unit speed implies $I=1/(LX)$ and $B=X/L$. Inverting the two rows of (8) yields
$$
 M_4=\frac{W(X)}{L},\qquad M_6=\frac{J(X)}{L},\qquad
 W(x)=\frac{x-2/x}{g(2-r)},\qquad J(x)=\frac{x-r/x}{d(2-r)}.
$$
Define
$$
 F(x)=uW(x)+vJ(x)=\alpha x-\beta_0/x,\qquad
 \alpha=\frac{u/g+v/d}{2-r}>0,\quad
 \beta_0=\frac{2u/g+rv/d}{2-r}>0,\qquad \lambda=1-u/v>0 .
$$
The volume equation and nonnegative probabilities give
$$
 \nu=\frac12\left(1-\frac{F(X)}{L^4}\right),\qquad
 F(X)\le L^4,\qquad
 \frac{L^3}{v}+\lambda\frac{|W(X)|}{L}\le1.                    \tag{15}
$$
Indeed $H_4+H_6=L^3/v+\lambda H_4$. Also $X=z^2/h$ at unit speed. If $x=X(0)$, (12) and positivity imply that one endpoint has $X\le Yx$ and the other $X\ge Yx$. Both have $L=bL_B$. In particular if $\nu$ vanished identically, $F(X)=L^4$ would have to increase from the bounce to **both** endpoints, which is impossible since $F$ is strictly increasing and $Y<1$.

### 6.2 The extremizing bounce value

For $x\ge2$ define
$$
 D(x)=F(x)^{1/4},\qquad
 P_*(x)=\frac{b^3 D(x)^3}{v}+
             \lambda\frac{W(Yx)}{bD(x)}.                       \tag{16}
$$
Here $D(2)>0.94$, $b^3 D(2)^3/v>3/4$ and $Yx>1.8>\sqrt2$. The first two inequalities follow from §3.2 and are also checked by intervals. For fixed $x$ define $P_x(L)=L^3/v+\lambda W(Yx)/L$. The endpoint with larger $X$ requires $P_x(bL_B)\le1$, with $L_B\ge D(x)$.

For clarity, on $L\ge bD(2)$ the first summand in $P_x$ exceeds $3/4$. At any point with $P_x\le1$ the second is below $1/4$, and
$$
 \frac{dP_x}{d\log L}=3L^3/v-\lambda W(Yx)/L>0 .
$$
Moreover at every crossing of level one the derivative is positive, so no crossing down into the feasible set is possible there. Hence if $x\ge2$ is feasible then $P_*(x)\le1$. The same positive-crossing argument applies to (16) as a function of $x$, since $D$ and $W(Yx)$ increase strictly. Direct interval substitution gives $P_*(2)<1<P_*(5/2)$. There is a unique solution $x_*\in(2,5/2)$ to $P_*(x_*)=1$ on $[2,\infty)$ and no feasible $x>x_*$. This last assertion also covers the possibility of an arbitrary asymmetric initial derivative of $z$.

Use now the endpoint with **smaller** $X$. If $F(Yx)\le0$ its $\nu$ is at least $1/2$. Otherwise $F(x)>0$, and by (15)
$$
 \sup\nu\ \ge\
 \frac12\left(1-\frac{F(Yx)}{b^4 F(x)}\right)
 \ \ge\ \boxed{\displaystyle
 \nu_*=\frac12\left(1-\frac{F(Yx_*)}{b^4 F(x_*)}\right)}.        \tag{17}
$$
The second inequality holds also for $x<2$ with $F(Yx)>0$ because
$F(Yx)/F(x)=(\alpha Y x^2-\beta_0/Y)/(\alpha x^2-\beta_0)$
has positive derivative in $x^2$ wherever $F(x)>0$. At $x_*$ the numerator is positive, so the other case with lower bound $1/2$ cannot improve (17).

### 6.3 Attainment, including intermediate times

Choose
$$
 L_B=D(x_*),\qquad L=L_B(1+w^2)^{1/6},\qquad X=x_*y(w)^2,
 \qquad H_4=M_4=W(X)/L,\qquad H_6=(L^3-u H_4)/v,\qquad M_6=J(X)/L.
                                                                    \tag{18}
$$
Then $X\in(1.8,2.5)$ and $M_4,M_6>0$. Since $F(X)\le F(x_*)=L_B^4\le L^4$, we have $H_6\ge M_6$. The required total probability
$$
 P_{\rm tot}=L^3/v+\lambda W(X)/L
$$
equals one at $|w|=1$ by (16). To check all earlier times differentiate for $0<w\le1$. By §5,
$$
 \left|\frac{d\log X}{d\log L}\right|
 =\frac{6(1+w^2)|y_w|}{w y}\le\frac4{3(17/18)}<\frac32.
$$
Consequently
$$
 \frac{dP_{\rm tot}}{d\log L}\ \ge\
 \frac{3(0.94)^3}{v}
 -\frac{\lambda\,[\,5/2+(3/2)(5/2+10/9)\,]}{0.94\, g(2-r)}
 >0 .
$$
Here $XW'(X)=(X+2/X)/(g(2-r))$. The last strict inequality holds for both conventions. By evenness and continuity, $P_{\rm tot}\le1$ everywhere. Thus (18) gives actual mixture probabilities by §3.3. They yield $c=1$, $z=\sqrt{h x_*}\,y$ and the required $s_H$. Finally $F(X)>0$ decreases with $|w|$ whereas $L$ increases, so the peak of $\nu$ is exactly (17). This proves the claimed infimum is a minimum.

| Convention | $x_*$ | $L_B$ in units $\sqrt A$ | $\nu_*$ |
|---|---|---|---|
| Traceless | $(2.254125,2.254126)$ | $(1.01151816,1.01151818)$ | $(0.235796197,0.235796198)$ |
| Full matrix | $(2.342552,2.342553)$ | $(1.01844032,1.01844034)$ | $(0.232312885,0.232312886)$ |

The verifier brackets (16) by 72 bisections with strict interval signs, then evaluates (17) on the final bracket. It also checks enclosures of the two coefficient equations, the volume equation and the active boundary constraints at the bounce and endpoint. Equations (15)–(18) give the continuous proof. The optimal cell size is of order $\sqrt A$ in both conventions. Hence for this construction the shell $q=1$ in §4 probes a physical wave number of order $1/\sqrt A$ near the bounce.

## 7. Checks and limit of the result

The companion verifier uses only Python integers and the standard library. It also expands the eight signed link products per axis as Laurent polynomials and checks the seven coefficients of the spatial operator. The ten negative controls double the auxiliary shift, perturb a spectral node, alter a flux ratio, reverse the sign of the inverse, change its fractional power, double the first nonconstant series coefficient, decouple the two signs on a diagonal link term, cancel the leading lattice correction, change the four-edge average and replace the fourth power of the endpoint scale by a third power. Each must fail at a specified check. No floating point comparisons or online inputs are used. The verifier certifies the finite algebra and numerical inequalities. The reduction of the physical model, the calculus arguments and the interpretation are given in the text.

The optimizing mixture includes sectors with a negative signed kinetic coefficient. It may have large fluctuations and is not shown to be a semiclassical background. Requiring a physical state propagated by a specific gravitational Hamiltonian, or separate positivity in every sector, can further restrict feasibility. Neither restriction is silently used to obtain the minimum. The number in (17) is a fraction of volume, not a probability of a cosmological event.

**Remaining gap.** The hybrid scalar has constraints and metric perturbations. Even neglecting backreaction does not remove their mixing with the inflaton. Equation (5) supplies only the matter part, and (2) supplies an external background and comparison mass. To answer the full question one needs a microscopic state and dynamics, the admitted modes and possible graph evolution, and a regular near-bounce reduction of the coupled scalar sector to its physical canonical variable. Metric elimination could change the spatial symbol as well as the mass. The spin restriction, time-dependent mixture and volume calibration used here are additional hypotheses. Thus (1) and the sharp obstruction are benchmarks for a specific microscopic test-field construction. They do not select a dispersion for hybrid quantum cosmology itself.
