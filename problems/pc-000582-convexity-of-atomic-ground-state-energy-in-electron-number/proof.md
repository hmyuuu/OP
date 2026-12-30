# A supporting interval at filled atomic shells and screening at their edges

**Partial Result for PC-582.**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

Use Hartree units and the full space $\bigwedge^J L^2(\mathbb R^3;\mathbb C^2)$.
Let $E_Z(J)$ be the bottom of
$\sum_i(-\Delta_i/2-Z/|x_i|)+\sum_{i<j}|x_i-x_j|^{-1}$,
with zero vacuum energy. Write
$$
 M_n=2\sum_{s=1}^n s^2,\quad M_0=0,\qquad
 \epsilon_s=-1/(2s^2),\quad \delta_n=\epsilon_{n+1}-\epsilon_n,\quad
 D_J=E_Z(J-1)+E_Z(J+1)-2E_Z(J).
$$
All results below hold for real charges in the stated ranges, hence in particular for the requested integer charges.

**Theorem 1.** For $n\ge1,\ Z\ge400n^4$, put $d=Z\delta_n$ and
$\mu=Z(\epsilon_n+\epsilon_{n+1})/2+3n/2$. Simultaneously for **all** integers $J\ge0$,
$$
 E_Z(J)-E_Z(M_n)-Z\mu(J-M_n)
 \ \ge\ Z(d/2-75n/2)|J-M_n|.
 \tag{1}
$$
In particular $D_{M_n}\ge Z^2\delta_n/2$. For every chemical potential $\nu$ with $|\nu-Z\mu|<Z(d-75n)/2$, the count $M_n$ uniquely minimizes $E_Z(J)-\nu J$ over all counts. The $M_n$-electron ground level is simple, separated from the rest of its spectrum by at least $Z(d-57n)$.

**Theorem 2.** For every $n\ge2,\ Z\ge10^6 n^5$,
$$
\begin{array}{ll}
 D_J\ge Z/(4n^2)   & J=M_{n-1}+1,\ M_n-1,\\
 D_J\ge Z/(50n^2)  & J=M_{n-1}+2,\ M_n-2 .
\end{array} \tag{2}
$$
The constants are sufficient, with no claim of optimality. These are results about highly charged ions. The general conjecture, in particular the comparison at $Z=J=3$, is left open here.

### What changes relative to earlier results

The [Problem 52 record](https://openrsi.foundation/openrsi-physics/tasks/frontier-atomic-convexity/) already reports eventual positivity at all these counts. The explicit closed-shell sufficient charge in [#379](https://github.com/OpenRSI-Foundation/physics-commons/issues/379) grows as $n^7$. The open-shell sufficient charges in [#390, shell theorem](https://github.com/DTitovAI/physics-commons-research/blob/29c23e0df204732a569173f9e2bcbe7527577d98/problem-52-open-shells/shells.md) and [#789, theorem](https://github.com/bochencs/frontier-p52-second-shell-convexity/blob/06403efd3f118b37e2ea17a69fff0384375e78e0/Proof.md) grow as $n^{15}$, from a squared interaction estimate of order $n^{10}$ multiplied by $n^2/\delta_n$. [#1041](https://github.com/OpenRSI-Foundation/physics-commons/issues/1041) covers through 182 electrons with a uniform large charge. Earlier small-count bounds can be better.

The proposed advances are the powers **4 and 5**, the global supporting inequality (1), and the uniform reduction in §8. For example $Z=10^6n^5$ eventually falls below all three earlier all-shell sufficient thresholds. Since $M_n\sim 2n^3/3$, the closure result reaches counts of order $Z^{3/4}$ and the edge results reach order $Z^{3/5}$. These statements concern the indicated sequences only.

At $n=20$, (1) starts at $Z=64\,000\,000$ for $M_{20}=5740$, compared with $\lceil 2[20\cdot21\cdot421/3]/\delta_{20}\rceil=1\,014\,343\,025$ for the general sufficient condition of #379. At $J=4941,4942,5738,5739$, (2) starts at $Z=3\,200\,000\,000\,000$. The explicit sufficient conditions of #390 and #789 cited above each exceed $10^{19}$ for their respective positions here. These comparisons concern the published formulas and do not assert sharp boundaries of the methods.

The proof uses a filled self-consistent determinant to remove linear terms in orbital changes. A bound by the *number of excitations* then gives (1). Near an edge, the absolute second-order core correction can be too large to discard. We keep the same scalar and the same one-body operator across the four occupancies $0,1,2,3$. Their structure follows from exterior multiplication and the energy denominators of the inactive orbitals. We use the three-particle deletion argument of #789 after this reduction. No energy data or numerical approximation to a self-consistent solution enter.

## 2. Reference projector

Dilate lengths by $x=Zr$ and divide the energy by $Z$, so the Hamiltonian is
$$
 H=d\Gamma(Zh_0)+W,\qquad h_0=-\Delta/2-|x|^{-1},\qquad W=\sum_{i<j}w(x_i,x_j),\quad w(x,y)=|x-y|^{-1}.
$$
Here $d\Gamma$ denotes the sum of a one-body operator. Position labels in fields below include spin, integrated with counting measure. We use the standard hydrogenic spectrum $\epsilon_s$ of multiplicity $2s^2$ with continuum from zero, and the usual hydrogenic orbitals (the moments used are derived in §9). We use the spectral theorem and min-max principle, the three-dimensional Hardy inequality $\||x-y|^{-1}f(x)\|_2\le2\|\nabla f\|_2$ for fixed $y$, and the standard form theory of semibounded operators. Hardy implies infinitesimal form boundedness of every Coulomb term at fixed particle number.

Let $m=n$ or $n-1$ with $m\ge1$, $Z\ge32n^4$ and $d\ge150n$. We construct a real spin-independent rotationally invariant projection $P$ of rank $M_m$ with
$$
 F=Zh_0+V_P-K_P,\quad V_P=w*\rho_P,\qquad K_P(x,y)=w(x,y)P(x,y),
\quad 0\le V_P-K_P\le 3n,\quad
 \operatorname{Tr}(-\Delta P)\le4n. \tag{3}
$$
$P$ fills the lowest $M_m$ orbitals of $F$. Here $\rho_P$ denotes the spin-summed diagonal. Only existence is needed.

Minimize
$$
 \operatorname{Tr}(h_0\gamma)+\frac1{2Z}
 \iint w(x,y)\,[\rho_\gamma(x)\rho_\gamma(y)-|\gamma(x,y)|_{\rm HS}^2]\,dx\,dy
$$
over real rotation-invariant spatial matrices tensored with the spin identity, $0\le\gamma\le1$, $\operatorname{Tr}\gamma\le M_m$, with finite kinetic energy. In this display $x,y$ are spatial and the matrix norm sums the spin entries. Write $T=\operatorname{Tr}(-\Delta\gamma)/2$, $U=\int\rho_\gamma/|x|$. By hydrogenic filling at charge $b>0$,
$T-bU\ge-b^2m$. The interaction integrand is nonnegative by Cauchy-Schwarz. For the free filled determinant $T=m$, $U=2m$, and the radial direct field is bounded by $2m$ by Newton's theorem. Thus the infimum is at most $-m+2n^4/Z$.

For detail on compactness, $b=2$ bounds $T$ along a minimizing sequence. Extract a weak-star limit of $(1-\Delta)^{1/2}\gamma(1-\Delta)^{1/2}$ in trace class against compact operators. Undo the weights to obtain an admissible limit, with trace and kinetic energy lower semicontinuous by finite-rank testing. After localization by a smooth compactly supported multiplier on both sides the convergence of $\gamma$ is in trace norm, since the multiplier times $(1-\Delta)^{-1/2}$ is compact by local Rellich compactness (approximate both compact factors in norm). This gives local $L^1$ convergence of densities and local $L^2$ convergence of kernels. Pass to an almost everywhere subsequence and use Fatou on the nonnegative integrand. The nuclear integral converges by cutting off at large radius using the trace and at radius $\eta$ using $1/r\le\eta/r^2$ there and Hardy. This proves attainment.

With $b=5/4$ and the energy upper bound,
$$
 U\le (9/4)m+8n^4/Z\le (5/2)n,\qquad
 T\le U-m+2n^4/Z\le 2n
$$
(the latter uses the bound retaining $m$). Newton gives $V_\gamma\le U$. The exchange operator is positive by positivity of the Coulomb quadratic form applied to products with each occupied orbital, and $K_\gamma\le V_\gamma$ by the direct-minus-exchange square. Coulomb positivity follows for instance from the Fourier multiplier $4\pi/|q|^2$.

The derivative along any admissible segment shows that $\gamma$ minimizes the linear functional with operator $Zh_0+V_\gamma-K_\gamma$. By min-max its first $n$ shell clusters lie in $[Z\epsilon_s,Z\epsilon_s+3n]$ with their original ranks, separated by gaps, and negative. Indeed the essential lower edge is at least zero by nonnegative perturbation and the next level is bounded below by its free value. The unique linear minimizer fills the first $m$ clusters, since the last is strictly negative with a gap above. It has all required symmetries by spectral calculus. Thus $\gamma=P$ and (3) follows. This variational argument does not assume uniqueness of a nonlinear solution.

## 3. Density estimates

For trace-class $0\le\gamma\le1$ on the one-particle space, with $\tau=\operatorname{Tr}(-\Delta\gamma)$,
$$
 \int\rho_\gamma^{5/3}\le\tfrac12\tau. \tag{4}
$$
Indeed the low-momentum projection $|p|^2\le t$ has spin-summed diagonal $t^{3/2}/(3\pi^2)$. The compression of $\gamma$ by this projection is bounded by the projection itself. In the orbital expansion of the density, the triangle inequality for the vector of weighted orbital values bounds the high-momentum density below by
$(\sqrt{\rho_\gamma}-t^{3/4}/\sqrt{3\pi^2})_+^2$.
Its integral over all spatial $x$ and $t\ge0$ is bounded by $\tau$ by the spectral layer formula. The scalar integral gives $(9/35)(3\pi^2)^{2/3}\int\rho_\gamma^{5/3}$, proving (4).

For densities $a,b$ write $I(a,b)=\iint a(x)b(y)w(x,y)^2\,dx\,dy$. At distances below $L$, Young's convolution inequality bounds this by
$$
 14 L^{2/5}\|a\|_{5/3}\|b\|_{5/3}, \tag{5}
$$
using $\|w^2{\bf1}_{r<L}\|_{5/4}=(8\pi\sqrt L)^{4/5}$.
For $a=b=\rho_P$ take $L=n^2$. The remaining integral is at most $M_m^2/L^2\le4n^2$. Thus
$$
 I(\rho_P,\rho_P)\le 49n^2. \tag{6}
$$

We also need a radial version. If $a$ is radial, $1\le l\le n$, $\int a\le2n^2l$, $\int a/r\le3l$ and $\int a^{5/3}\le2l$, then
$$
 I(a,a)\le40l^2(1+\log(n/l)). \tag{7}
$$
Take $L=l^2$ in (5), giving at most $33l^2$. Averaging the complementary kernel over the relative angle at radii $r,s$ gives
$\frac1{2rs}[\log((r+s)/\max(L,|r-s|))]_+\le\log(1+2r/L)/(2rs)$.
For $u=\int a/r$, Jensen with weight $a/r$ bounds this contribution by
$u^2\log(1+2\int a/(Lu))/2$. One may increase $u$ to $3l$ (add weight at radius zero in Jensen). This gives at most $(9/2)l^2(1+2\log(n/l))$, since $7/3<e$. This proves (7).

## 4. A form bound relative to the filled determinant

Use the filled determinant $\Omega$ as vacuum. Write $Q=1-P$ and resolve the electron annihilator as $c_x=b_x+h_x^\dagger$ in a real basis. Here $b$ annihilates a particle in $Q$, and $h$ annihilates a hole in the conjugate of $P$. The two types anticommute. Let $\mathcal P,\mathcal H$ count particles and holes, let $\mathcal K=\mathcal P+\mathcal H$, and put $p=\langle\mathcal P\rangle$, $h=\langle\mathcal H\rangle$ in a unit vector $\psi$. Thus $J-M_m=\mathcal P-\mathcal H$ on each sector. A colon denotes normal ordering relative to $\Omega$.
$$
 H=E_*+{:}d\Gamma(F){:}+R,\qquad E_*=\langle\Omega,H\Omega\rangle .
$$
The middle term is $d\Gamma_b(F_Q)-d\Gamma_h(F_P^{\mathsf T})$. Define
$$
 B_x^\dagger=\int w(x,y)b_y^\dagger h_y^\dagger\,dy,\qquad
 W_z=\tfrac12\iint w(x,y) z_x^\dagger z_y^\dagger z_y z_x\,dx\,dy\quad(z=b,h).
$$
With $\operatorname{Re}X=(X+X^\dagger)/2$, the residual is
$$
\begin{aligned}
 R={}&W_b+W_h-D+T_0+2\operatorname{Re}(C_b-C_h)+\operatorname{Re}L,\\
 D={}&\iint w(x,y)b_x^\dagger h_y^\dagger h_y b_x\,dx\,dy,\qquad
 T_0=\iint w(x,y)b_x^\dagger h_x^\dagger h_y b_y\,dx\,dy,\\
 C_z={}&\int z_x^\dagger B_x^\dagger z_x\,dx,\qquad
 L=\int b_x^\dagger h_x^\dagger B_x^\dagger\,dx .
\end{aligned} \tag{8}
$$
To obtain this identity expand $\frac12\iint w c_x^\dagger c_y^\dagger c_y c_x$. Two contractions give the determinant energy and one gives the normal-ordered direct minus exchange (two direct and two exchange choices). Among the uncontracted terms, exchanging the two positions identifies the two copies each of $-D,T_0,C_b,-C_h$ and the adjoints of the latter two. Moving both hole creators to the left in the pure hole term gives positive sign. The all-creation term has coefficient $1/2$. The verifier also checks this as an identity in formal fields.

All field manipulations can first be made on finite sums of wedges in smooth form-domain orbitals projected into $P,Q$. In matrix elements of normal products the fields are ordinary orbital sums. For norm bounds on a created vector one can compress the output to finite orbital spaces increasing to the full space. Bounds below use only the contraction property of these projections. The formulas extend by form density, since $P$ has finite rank in $H^1$ and Coulomb is form continuous. In particular estimates are uniform in the unoccupied space, which includes the continuum.

We claim
$$
 R\ge-18n(\mathcal K+1),\qquad
 |\langle R\rangle|\le 2\langle W_b+W_h\rangle+18n(p+h+1). \tag{9}
$$
Here and below expectations in inequalities are in unit vectors unless specified.

* $0\le D\le3n\mathcal P$ since $\|h_y\|^2=P(y,y)$ with the spin label fixed. Also $T_0\ge0$ by Coulomb positivity on the vector field $h_x b_x\psi$, and $\langle T_0\rangle\le3np$ by bounding the integrand by $w\sqrt{P(x,x)P(y,y)}\,\|b_x\psi\|\|b_y\psi\|$ and using the arithmetic-geometric mean with crossed weights.
* By Cauchy-Schwarz on $b_y b_x\psi$ and $h_y^\dagger b_x\psi$ with weight $w$, $2|\langle C_b\rangle|\le2\sqrt{2\langle W_b\rangle\,3np}\le\langle W_b\rangle+6np$.
* Put $j(x)=\int w(x,y)^2\rho_P(y)\,dy$ in spatial notation. The pair kernel of $B_x^\dagger$ has squared Hilbert-Schmidt norm at most $j(x)$ by projecting the functions $w(x,\cdot)\phi_i$ for occupied $\phi_i$ into $Q$. In a singular value expansion $B_x=\sum_i s_i h_i' b_i'$ in paired orthonormal modes. Cauchy-Schwarz gives $\|B_x\psi\|^2\le j(x)h$ by using $\|b_i'\|\le1$ and summing hole occupations. The commutator $[B_x,B_x^\dagger]=\sum_i s_i^2(1-b_i'{}^\dagger b_i'-h_i'{}^\dagger h_i')$ gives $\|B_x^\dagger\psi\|^2\le j(x)(h+1)$. Since $B_x$ commutes with $h_x$,
$$
 |\langle C_h\rangle|\le\sqrt h\left(\int\|h_x B_x\psi\|^2 dx\right)^{1/2}\le7nh.
$$
Similarly $|\langle L\rangle|\le\sqrt p(\int\|h_x^\dagger B_x^\dagger\psi\|^2 dx)^{1/2}\le7n\sqrt{p(h+1)}$ by (6).

Combining these estimates with $2\sqrt{p(h+1)}\le p+h+1$ proves both claims in (9). The lower bound uses the positive $W_b$ to pay for $C_b$.

### Proof of Theorem 1

Take $m=n$. Since $n^3\delta_n=n(2n+1)/(2(n+1)^2)\ge3/8$, the hypotheses of §2 hold. The midpoint $\mu$ in the statement separates $P,Q$ with distance at least $(d-3n)/2$ on each side. Hence
$$
 H-E_*-\mu(J-M_n)\ge (d/2-39n/2)\mathcal K-18n .
$$
If $J\ne M_n$, use $\mathcal K\ge|J-M_n|\ge1$ and $E_Z(M_n)/Z\le E_*$. This proves (1) since equality holds trivially for $J=M_n$ there. Adding the two neighbors gives the curvature bound since $d\ge150n$. At $M_n$, on the orthogonal complement of $\Omega$ one has $\mathcal K\ge2$. The variational principle gives a level at or below $E_*$ and the second min-max value at or above $E_*+d-57n$. The strict gap proves simplicity and isolation, with the stated gap after rescaling.

## 5. Separating an active shell

For the rest assume $n\ge2$ and $Z\ge10^6 n^5$. Thus $d\ge500000 n^2$ since $n^3\delta_n\ge1/2$ here. Use one of two fixed references throughout each comparison.

| reference $m$ | physical sector | active objects |
|---|---|---|
| $n-1$ | $J=M_{n-1}+k$ | particles |
| $n$ | $J=M_n-k$ | holes |

Here $0\le k\le3$. In each case the whole $n$th cluster of $F$ (conjugated for holes) is active. Denote it by $S$. Other particle and hole modes are called inactive. Let $G$ project onto the states with no inactive excitations in the indicated sector, identified with $\bigwedge^k S$, and $B=1-G$ in that sector.

### Control of the clusters

For a unit vector $u$ in cluster $s\le n$, let $P_s^0$ be the free shell projection. By (3),
$\|(h_0-\epsilon_s)u\|\le6n/Z$. Hence $v=(1-P_s^0)u$ satisfies $\|v\|\le6n/d$.
From $h_0\ge-\Delta/4-4$ by Hardy and $\epsilon_s<0$,
$$
 \|\nabla v\|^2\le16\|v\|^2+4(6n/Z)\|v\|\le20(6n/d)^2.
$$
Since the free shell has gradient norm $1/s$ on unit vectors,
$\|\nabla u\|\le 1/s+30n/d\le\sqrt2/s$. Using $\langle h_0\rangle\ge\epsilon_s-3n/Z$ and retaining the sharper gradient estimate gives
$$
 \langle u,r^{-1}u\rangle\le
 \tfrac12(1/s+30n/d)^2+1/(2s^2)+3n/Z\le 3/(2s^2).
$$
Consequently the density of any $l$ complete clusters among $1,\ldots,n$ obeys all assumptions of (7) by (4). The unitary polar factor $U_s$ of $P_s^0$ restricted to the cluster intertwines spatial and spin rotations, respects reality, and satisfies
$\|U_s u-u\|\le12n/d$. Indeed all singular values are between $\sqrt{1-(6n/d)^2}$ and 1, and the two spaces have equal dimension.

### Energy cost

Subtract the affine term $E_*+Z\epsilon_n(J-M_m)$ from $H$, calling the result $H'$. It equals $A+L_S+R$ where $A$ is the second quantization on inactive modes of $|F-Z\epsilon_n|$ (transposed for holes), zero on active modes, and $L_S$ is a signed one-body term on the active modes of norm at most $3n$ per excitation. Inactive particle modes have energy at least $d$, inactive holes in cluster $s<n$ at least $(n-s)d-3n$. Thus
$$
 A|_B\ge d-3n\ge 9d/10,\qquad
 \mathcal K\le k+2 A/(d-3n). \tag{10}
$$
The latter follows because the minority species is entirely inactive. On $G$, the compression is $L_S+W_S$, where $W_S$ is the Coulomb pair sum compressed to the active modes, with positive sign also for holes. For a unit $g\in G$ put $e_g=\langle g,H'g\rangle$. Hardy on one coordinate gives $\|w_{ij}g\|\le2\sqrt2/n\le4/n$ in active coordinates, so $|e_g|\le9n+12/n\le33n$.

With $\beta=2000 n/d$ the estimates needed on $B$ are
$$
 \begin{array}{ll}
 H'-e_g\ \ge(1-\beta)A &\text{on all of } B,\\
 H'-e_g\ \le(1+\beta)A &\text{on } B\text{ with }\mathcal K\le7 .
 \end{array} \tag{11}
$$
For the first, the loss by (9) is at most $21n\mathcal K+51n$, absorbed by (10). For the second let $\mathcal T$ sum $-\Delta$ over all excitations with the corresponding compressions. On each species, $-\Delta\le4h_0+16$ and $h_0\le F/Z$. All modes through cluster $n$ have negative $F$, and above it $F\le |F-Z\epsilon_n|$. Thus $\mathcal T\le4A/Z+16\mathcal K$. For at most seven excitations, $W_b+W_h\le3(\mathcal T+\mathcal K)$ by applying $w_{ij}\le1-\Delta_i$ in form sense, averaging the two endpoints, and counting partners. Inserting this in (9) gives an upper loss at most $24A/Z+900n$ in normalized vectors, bounded by $\beta A$ by (10). These are compressed form inequalities, without any assertion that $H'$ preserves the cutoff.

## 6. The weighted coupling out of the active space

For unit $g\in G$ define
$$
 S(g)=\|A_B^{-1/2}B Rg\|^2=S_0(g)+S_2(g)+S_4(g). \tag{12}
$$
The subscripts count the *increase* in $\mathcal K$. The outputs are orthogonal and $A$ preserves that grading. Annihilation of a particle-hole pair kills $g$. All terms containing an annihilator of the absent species in normal order vanish. In particular $D,T_0$ do not contribute.

The same-species interaction gives $S_0(g)\le 2(12/n)^2/d\le288/d$. For the term $C_z$ with the present species $z$, pairing with a unit test vector of output degree $k+2$ gives
$$
 \|C_z g\|^2\le (k+1)\int\|B_x^\dagger z_x g\|^2 dx
 \le4 I(\rho_g,\rho_P).
$$
Indeed the number of $z$ objects at output is $k+1$, and $B_x z_x g=0$. Here $\rho_g$ is the density of the $k$ active objects. Its mass is at most 3 and $\int\rho_g^{5/3}\le 3/n^2$ by Pauli exclusion, the cluster gradient estimate and (4). Using even $6/n^2$ and splitting at $L=n^{3/2}$ in (5) gives
$I(\rho_g,\rho_P)\le14\cdot12^{3/5}+6\le70$. Therefore $S_2(g)\le560/d$.

### The four-creation vector

Write $Y=L/2$ in (8). It acts by exterior multiplication by its vacuum vector $y=Y\Omega$, with two particles and two holes. Each monomial has at least one inactive excitation since one species is entirely inactive. Set
$$
 u=A^{-1/2}y,\qquad s_*=\|u\|^2
$$
on this excitation sector, using the same additive inactive operator at every $k$. Since active creators have zero cost and $A$ only acts on inactive variables, $A_B^{-1/2}Yg$ is exterior multiplication of $g$ by $u$. Our exterior convention gives norm one to a wedge of orthonormal vectors.

We show
$$
 s_*\le400 n/d. \tag{13}
$$
Take occupied eigenorbitals $\phi_i$ of $F$ with cluster indices $s_i$. For each pair $i<j$ of created holes the particle coefficient of $y$ is the projection of $w(\phi_i\wedge\phi_j)$ onto $\bigwedge^2 Q$, up to sign. This follows by expanding $Y$ and combining the two orders of the occupied pair. In that component $A$ costs at least
$(9d/10)r_{ij}$ with $r_{ij}=\max(1,n-s_i,n-s_j)$. This includes the case of two active holes since the two particles are then inactive. Denote the squared norm before projection by $a_{ij}$. For any subset of occupied orbitals,
$$
 \sum_{i<j\text{ in subset}} a_{ij}\le I(a,a)
$$
where $a$ is their summed density. Indeed the squared wedge is bounded by the sum of the two ordered product densities. Let $F_0(t)=\sum_{r_{ij}\le t}a_{ij}$. For $1\le t\le n$ this subset consists of $l\le\min(n,2t)$ entire clusters. By (7),
$$
 F_0(n)\le40n^2,\qquad F_0(t)\le160 t^2(1+\log(n/t)).
$$
For the latter use monotonicity of $l^2(1+\log(n/l))$ up to $n$, splitting at $2t=n$. Empty sums vanish. The identity $1/r=1/n+\int_r^n t^{-2}dt$ now gives
$$
 \sum_{i<j}a_{ij}/r_{ij}
 =F_0(n)/n+\int_1^n F_0(t)t^{-2}dt
 \le40n+320n=360n,
$$
which proves (13). The energy weights of the deeper holes are essential for this power of $n$.

## 7. The common scalar and the one-body correction

Decompose the exterior space into inactive factors followed by active factors. In $u$ group coefficients by an orthonormal basis of inactive wedges, writing $u=\sum_\alpha f_\alpha\otimes u_\alpha$. Each $u_\alpha$ is an active form of degree $r=0,1$ or $2$ since only one of the two species is active. Write $c^\dagger(v)$ for exterior multiplication by $v$, $c(v)$ for its adjoint. Then
$$
 S_4(g)=\sum_\alpha\|c^\dagger(u_\alpha)g\|^2\le10s_* .
$$
Indeed the squared norm of exterior multiplication on a $k$-vector is bounded by $\binom{k+r}{r}\|u_\alpha\|^2$ by Cauchy-Schwarz over the possible subsets of output indices.

For a one-form $v$ set $\gamma_v=|v\rangle\langle v|$ and for a two-form let $\gamma_v$ be its unnormalized one-body density matrix of trace $2\|v\|^2$. The canonical anticommutation relations give
$$
 c(v)c^\dagger(v)=\|v\|^2-d\Gamma(\gamma_v)
       +{\bf1}_{r=2}c^\dagger(v)c(v),\qquad r=1,2.
$$
For degree two expand $v=\sum_{i<j}v_{ij}e_i\wedge e_j$ and extend $v_{ij}$ antisymmetrically. The double contractions give the squared norm, the single contractions have coefficient $-\sum_l v_{il}\overline{v_{jl}}$ at $c_i^\dagger c_j$, and the uncontracted term is positive. Degree zero gives just the scalar. Thus, defining $T_*=\sum_{\alpha:r>0}\gamma_{u_\alpha}$,
$$
 S_4(g)=s_*-\langle g,d\Gamma(T_*)g\rangle+q(g),\qquad
 q(g)=\sum_{\alpha:r=2}\|c(u_\alpha)g\|^2 . \tag{14}
$$
$T_*$ is independent of $k$, real in the real bases and invariant under spatial and independent spin rotations. Indeed $y$ is obtained by the invariant interaction on the filled vacuum, $A$ respects both actions, and the inactive basis is traced out. The conjugate action on holes is understood. Convergence holds in trace norm by (13).

The two-form remainder satisfies $q(g)\le96/d$. To see this, view the degree-two part of $y$ as a matrix with columns indexed by active pairs, rows by inactive pairs. On the particle side both holes are inactive. Contracting against a unit active pair $v$ gives, up to conjugation and sign, the projection of $wv$ onto occupied pairs by the symmetry of the two-body matrix. On the hole side both particles are inactive, and the contraction gives the projection onto unoccupied pairs. Thus the operator norm is at most $4/n$ by Hardy on an active coordinate. Passing to $u$ applies an inverse square root to the **row** space only, of norm at most $\sqrt{2/d}$. Consequently $\sum_{r=2}|u_\alpha\rangle\langle u_\alpha|\le32/(dn^2)$ times the identity on active pairs. Taking its expectation against the pair density of $g$ of trace $\binom k2$ proves the bound. This argument avoids multiplying by the dimension of the active shell.

Together (12)–(14) give the uniform estimates
$$
 0\le S(g)\le5000 n/d,\qquad
 0\le S(g)-s_*+\langle g,d\Gamma(T_*)g\rangle\le1000/d. \tag{15}
$$
Although $s_*$ itself can only be bounded here on the scale $n/d$, the remainder after retaining the one-body term costs $1/d$.

## 8. Uniform reduction of the exact energies

Denote the bottom of $H'$ in the sector by $\lambda_k$ and put $a_k=\min_{g\in G,\|g\|=1}(e_g-S(g))$. Then
$$
 |\lambda_k-a_k|\le 2\cdot10^7 n^2/d^2 . \tag{16}
$$
For the lower bound write a normalized form vector as $t g+b$, $t\ge0$, $b\in\operatorname{Ran} B$. Only $R$ has matrix elements between the two spaces. These are well defined since $G$ is spanned by determinants of eigenorbitals of $F$, hence $Rg$ is square integrable by Hardy. Subtract $a_k$, use $e_g-a_k\ge S(g)$ and apply (11) on the complementary space. Cauchy-Schwarz with $A_B^{\pm1/2}$ gives the lower bound
$$
 t^2 S(g)+(1-\beta)\langle b,A b\rangle
 -2t\sqrt{S(g)\langle b,A b\rangle}
 \ge-\frac{\beta}{1-\beta}S(g).
$$
If $t=0$ any $g$ works. For the upper bound choose a minimizing $g$ and $b=-A_B^{-1}B Rg$. This has at most seven excitations, $\langle b,A b\rangle=S(g)$ and $\|b\|^2\le2S(g)/d$. It lies in the form domain by the kinetic estimate in §5. Testing on $g+b$ with (11) gives
$$
 \lambda_k\le e_g-\frac{(1-\beta)S(g)}{1+\|b\|^2}
 \le a_k+(\beta+2S(g)/d)S(g).
$$
Both estimates imply (16) by (15), $\beta\le1/2$ and $d\ge5$. This comparison uses the actual spectral infimum, including unbound trial states.

Transport the active problem by $U_n$ (its conjugate on holes) to the free hydrogenic shell $S_n^0$. Let $f$ be the transported one-body operator of $L_S+d\Gamma(T_*)$. This is the **same** operator at all four occupancies on a given side. Define
$$
 b_k=\min_{\wedge^k S_n^0}\left(d\Gamma(f)+ W_{S_n^0}\right),\qquad b_0=0,
$$
where the minimum denotes the lowest eigenvalue. The two-body interaction on the conjugate space is identified with ordinary Coulomb by using real spatial orbitals and the standard spin basis. For each pair the transport changes the interaction expectation by at most $144/d$ on any unit vector. Indeed transporting only those two coordinates moves the vector by at most $24n/d$, and the sum of the two norms after applying $w$ is at most $4/n+2/n$. The other coordinates can be transported unitarily on both sides of the comparison. Therefore
$$
 \boxed{\left|\frac{E_Z(J)}{Z}-E_*-Z\epsilon_n(J-M_m)+s_*-b_k\right|
 \le \frac{1432}{d}+\frac{2\cdot10^7 n^2}{d^2}
 \le \frac{3}{1000n^2}.} \tag{17}
$$
Here (15) pays $1000/d$ and three pairs pay $432/d$. In particular the large common shift cancels in curvature, while the one-body correction remains **inside** the minimization. Taking separate absolute errors for the full second-order terms would lose this improvement.

## 9. Free-shell inequalities and conclusion

We include the details of the free-shell ingredient to specify exactly what is used from the arguments in #390 and #789. In the free shell the radial moments are
$$
 \langle 1/r\rangle=1/n^2,\qquad
 \langle r^2\rangle_{n\ell}=\tfrac12 n^2(5n^2+1-3\ell(\ell+1)).
$$
For $x=2r/n$, the hydrogen radial probability is proportional to
$x x^\alpha e^{-x}(L_j^\alpha(x))^2dx$, $j=n-\ell-1$, $\alpha=2\ell+1$. By Laguerre orthogonality it suffices to take the coefficient returning to $j$ in multiplication by $x$ and by $x^3$. The standard three-term coefficients to $j+1,j,j-1$ are $-(j+1),2j+\alpha+1,-(j+\alpha)$, respectively. This gives $2n$ and $4n(5n^2+1-3\ell(\ell+1))$, by summing the seven three-step returns. An excursion to $-1$ has vanishing return coefficient. This yields both moments, diagonal by angular and spin orthogonality, and the shell gradient norm follows from $h_0$. For $n\ge2$ the compressed $r^2$ is at most $(21/8)n^4$.

Write $a=\min f=b_1$. For two active objects,
$\langle |x_1-x_2|^2\rangle\le(21/2)n^4$. Jensen on the actual coordinate distribution gives $b_2-2a\ge\sqrt{2/21}/n^2>3/(10n^2)$.

For the upper bound on $b_2$, rotational invariance and spin independence of $f$ ensure that a complete orbital angular momentum sector times the spin doublet minimizes $f$. This uses multiplicity one of each $\ell=0,\ldots,n-1$ in the spatial shell. Average determinants of independently chosen basis orbitals in that sector, one of each spin. Exchange between opposite spins is zero, and the averaged direct integral is that of the normalized radial sector density against itself. The angular average $1/\max(r,s)\le 1/r$ gives
$b_2\le2a+1/n^2$.

On three objects each pair expectation of $f_i+f_j+w_{ij}$ is at least $b_2$, by antisymmetry of the pair marginal. Half the sum of these three operators leaves half the repulsion to add back. The pointwise identity
$\sum_{i<j}|x_i-x_j|^2=3\sum_i |x_i|^2-|\sum_i x_i|^2$
and Jensen over the probability distribution and the three pairs give
$\langle\sum_{i<j}w_{ij}\rangle\ge\sqrt{8/7}/n^2$. Hence
$$
 b_1+b_3-2b_2\ge a-\tfrac12 b_2+\frac{\sqrt{8/7}}{2n^2}
 \ge\frac{\sqrt{8/7}-1}{2n^2}>\frac1{30 n^2}.
$$
The affine and constant terms in (17) cancel, even when the three occupancies are in reverse order. The total possible loss is $12/(1000n^2)$ in scaled energy. Subtracting this from the two margins proves (2).

## 10. Scope of the verification and references

The accompanying program checks the scalar inequalities, the polynomial radial identities and fermion algebra, including independent finite exterior-algebra tests. The proof above supplies the infinite-dimensional arguments. In particular no finite-matrix experiment is extrapolated to the continuum. There is no Lean certification.

The mathematical inputs beyond elementary inequalities are standard spectral and form theory, weak-star compactness in trace class, local Rellich compactness, Hardy and Young inequalities, Newton's theorem, Fourier positivity of Coulomb, the hydrogenic spectrum and eigenfunctions, Laguerre orthogonality and recurrence, and the usual spin and rotation decomposition. The needed kinetic density estimate, existence of the reference, residual estimates and elimination of the complement were derived here. No numerical values of atomic or Hartree–Fock energies are assumed.

* [PC-582](https://openrsi.foundation/openrsi-physics/commons/p/PC-000582/) and the [Problem 52 record](https://openrsi.foundation/openrsi-physics/tasks/frontier-atomic-convexity/) specify the problem and prior scope. The all-shell arguments compared in §1 are linked there and in §1 above.
* [Unique Solutions to Hartree-Fock Equations for Closed Shell Atoms](https://arxiv.org/abs/1012.5179) is related work on the reference model. We use no uniqueness theorem for that model.
* [Fermion Correlation Inequalities Derived from G- and P-Conditions](https://arxiv.org/abs/1203.3086) and [The Correlation Energy of the Electron Gas in the Mean-Field Regime](https://arxiv.org/abs/2405.01386) provide context for correlation bounds and particle-hole methods. Neither is invoked as an atomic gap estimate.
* [Ground state energy is not always convex in the number of electrons](https://arxiv.org/abs/2409.08632) concerns several fractional-charge centers. It does not give a counterexample to the single-center statement.

No conclusion is drawn here for other charges or occupancies outside (1) and (2), except for direct consequences of the supporting inequality. The methods leave open the sign within general partially occupied shells and at ordinary charge-to-electron ratios.
