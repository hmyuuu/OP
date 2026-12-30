# Resolving chiral spin with two-baryon sources in cold parity-doublet matter

**PC-7885 (PC-007885) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

We study the two-isospin, two-parity baryon quartet with a spin-independent band and a fluctuating chiral four-vector. A one-baryon two-point test is exactly blind to the breaking in this model. Two chiral-spin rotations of one pair source attain the entire SU(4) variation of the zero-total-momentum pair response for a fixed relative-momentum and frequency filter. We bound one splitting from below by a positive weighted sum of squared, dressed pion and scalar vertices. For a unit four-vector the splitting also obeys a kinetic-energy-weighted sum rule. These results hold at finite fugacity without an expansion in the coupling.

In a three-dimensional interacting lattice gas we prove two-sided bounds throughout a thermodynamic filling interval. At weak coupling the relative discrepancy of the full response is small, with a Cooper logarithm in its leading term. The two connected responses have **opposite signs** and their relative discrepancy stays of order one, even as their magnitudes vanish. This exposes a normalization issue in diagnosing emergent symmetry. The weak-coupling proof is uniform in spatial volume and requires the coupling small compared with temperature. The physical QCD density band remains open.

## 1. Physical question and choice of effective theory

Use the parity basis of [the proposal, Sec. 6, Eqs. (22)–(29)](https://arxiv.org/pdf/2204.05083) and [the review, Sec. 12](https://arxiv.org/pdf/2209.10235). Let $X,Y,Z$ be the Pauli matrices in parity space and $\tau_i$ those in isospin. The $R,L$ fields here are the sum and difference of the two parity fields divided by $\sqrt{2}$. Their label is the eigenvalue of $X$. Spin is a spectator. In particular SU(4) in this paper acts on **parity and isospin**. It is different from Wigner's spin-isospin group.

Define
$$
 \Gamma_1=Z,\qquad \Gamma_{1+i}=Y\tau_i\ (i=1,2,3),\qquad
 \Gamma_{1234}=X,\qquad J=1\otimes i\tau_2 .
$$
Missing factors are identities. The four generators of the Clifford algebra are Hermitian involutions, pairwise anticommuting. Products in ascending index order are denoted by $\Gamma_A$, with $\Gamma_\varnothing=1$. The six bivectors generate the chiral group, since their real span is that of $i\tau_i,iX\tau_i$. Conjugation rotates the four $\Gamma_a$ as an SO(4) vector. Intrinsic parity $Z$ reverses the last three, extending this to O(4).

Take a finite spacetime torus of $N$ sites with antiperiodic fermion time. For each of two identical physical spins the quadratic baryon matrix in a meson history is
$$
 M=K\otimes1+gR,\qquad R_x=\phi_{x1} Z+\sum_i\phi_{x,1+i}Y\tau_i,\qquad G=M^{-1}.                 \tag{1}
$$
Here $K$ is real in position space, translation invariant and scalar on the quartet. It can be nonsymmetric and include a real baryon chemical potential. The real mesons have a positive translation- and internally O(4)-invariant prior. The first component is scalar-isoscalar and the other three are pseudoscalar-isovector. This is a nonderivative heavy-baryon coupling. In a uniform scalar background it shifts the two bands oppositely. Independent pion and scalar strengths would explicitly break the stipulated chiral symmetry. A common strength can be varied without doing so. More general mirror models have additional couplings, as in [the nuclear matter analysis, Sec. II](https://arxiv.org/pdf/2309.06566).

We retain the internal reflection separately from spatial inversion. This extra symmetry holds for (1) with this prior. A parity operation that also reverses momentum would require care in a spin-dependent model. We use the exact chiral limit, equal populations, and no external order-selecting source. No sign assumption on a three-color quark determinant is made.

All expectations $\mathbb E$ include the factor $(\det M)^2$ and normalization. Indeed $J M^* J^\dagger=M$ in position space, with $*$ entrywise conjugation and $JJ^*=-1$. The determinant is real, and the two spins make the weight nonnegative. Assume a nonzero partition function, a prior-null singular set, real $g$, and existence of the moments used below. The example in Sec. 5 is uniformly invertible. The term "restored" for the general algebra below means symmetry of the ensemble. Finite-volume averaging alone cannot diagnose spontaneous breaking. Section 5 also bounds fluctuations in the thermodynamic limit.

## 2. The exact pair test

Use unitary Fourier transforms. Write $p$ for a fermionic momentum including frequency, $-p$ for its conjugate mode, and $G_{pk}$ for a conditional $4\times4$ block. Thus $G_{-p,-k}=J G_{pk}^* J^\dagger$. O(4) implies
$$
 \mathbb E G_{pk}=\delta_{pk} S_p\,1 .
$$
In fact the commutant of the chiral rotations alone is spanned by $1,X$, and reflection removes $X$. Accordingly even a large coupling can give perfect one-baryon agreement.

Fix an inversion-symmetric set $P$ of modes. The pair carries baryon number of magnitude two. For a quartet matrix $F$ with $\mathrm{tr}(F^\dagger F)/4=1$, use the annihilation source
$$
 {\cal B}_F(P)={1\over 2\sqrt N}\sum_{p\in P,ij} F_{ij}^*\,c_{p i\uparrow}c_{-p j\downarrow}.
$$
Use the reverse order for the conjugate Grassmanns, so $C(F)=\langle{\cal B}_F\overline{\cal B}_F\rangle$. Denote its Euclidean response by $C(F)$, with the same filter at both ends. This is a frequency-filtered four-field correlator. It need not be a positive static susceptibility for an arbitrary time-nonlocal source. With $F=TJ$, conditional Wick contraction gives
$$
 C(TJ)={1\over 4N}\sum_{p,k\in P}\mathbb E\,
 \mathrm{tr}(T^\dagger G_{pk}T G_{pk}^\dagger).                              \tag{2}
$$
The opposite spin labels eliminate the exchange contraction. In detail the trace before use of the antiunitary relation is $\mathrm{tr}(F^\dagger G_{pk} F G_{-p,-k}^{\,t})$. A quartet rotation acts by congruence $F\mapsto UFU^t$ up to the passive choice of inverse. We use the full responses unless a connected normalization is specified. Subtracting the product of averaged propagators subtracts the same scalar for every normalized source.

Write $C_t=C(\Gamma_A J)$ for $|A|=t$ and $D_t=C_0-C_t$. Assume $C_0>0$. Define the response discrepancy by
$$
 \Delta_P=\sup_{U\in SU(4),\,F}
 {|C(UFU^t)-C(F)|\over C_0}.
$$

**Theorem 1.** For (1) one has
$$
 \boxed{\displaystyle\Delta_P={\max(D_1,D_4)\over C_0},\qquad
 0\le D_1\le C_0\Delta_P\le 4D_1.}                                        \tag{3}
$$
Both differences are obtained from $J$ by rotations in chiral spin alone. Moreover, write $G_e,G_o$ for the even and odd parts under $G\mapsto XGX$. Use the norm
$$
 \|H\|_2^2={1\over4N}\mathbb E\,\mathrm{Tr}(H^\dagger H)
$$
with full trace over modes and quartet. Also write $P$ for the orthogonal projector. Then
$$
 C_0=\|PGP\|_2^2,\qquad D_4=2\|P G_o P\|_2^2.                               \tag{4}
$$
Thus $D_4$ isolates transitions between the doublet's $R,L$ labels in a fixed background, even when their averaged amplitude vanishes.

**Proof.** Expand $G_{pk}=\sum_A u_A(p,k)\Gamma_A$ using trace orthonormality. Reflection of any single internal axis changes the sign of exactly the terms containing that index. Consequently the covariance $\mathbb E u_A u_B^*$ vanishes for distinct subsets, and permutations equate diagonal entries of equal grade. Set
$$
 w_r=N^{-1}\sum_{p,k\in P}\sum_{|A|=r}\mathbb E|u_A(p,k)|^2 .
$$
Conjugation by $\Gamma_A$ on $\Gamma_B$ has sign $(-1)^{|A||B|-|A\cap B|}$. Hence the response matrix in the basis $\Gamma_A J$ is diagonal, and
$$
 (C_t)_{t=0}^4=
 \begin{pmatrix}
 1&1&1&1&1\\
 1&-1/2&0&1/2&-1\\
 1&0&-1/3&0&1\\
 1&1/2&0&-1/2&-1\\
 1&-1&1&-1&1
 \end{pmatrix}(w_r)_{r=0}^4 .                                               \tag{5}
$$
Here the row is the grade of the source and the column is the grade of the background propagator. This five-channel transform is invertible. For example, multiplying its columns by $\binom4r$ gives a matrix squaring to $16I$. In particular measured responses give five nonnegative weights, a consistency test on the model.

The six antisymmetric matrices have grades $0,1,4$ and the ten symmetric ones grades $2,3$, since $(\Gamma_A J)^t=-(-1)^{t(t-1)/2}\Gamma_A J$ for grade $t$. Congruence preserves the norm in each sector. The spread in the first is $\max(D_1,D_4)$, while the other obeys
$$
 |C_2-C_3|=|-w_1/2-w_2/3+w_3/2+2w_4|
 \ \le\ D_1=3w_1/2+w_2+w_3/2+2w_4 .
$$
Any mixed source gives at most the larger spread by orthogonality. The rotations $\exp(i\pi Z/4)$ and $\exp(i\pi X/4)$ send $J$ to $iZJ$ and $iXJ$, respectively, attaining the two differences. Finally $D_4=2(w_1+w_3)\le4D_1$, proving (3) and (4). In particular equality of just $C_0,C_1$ forces **all** nonscalar conditional blocks in this window to vanish almost surely. This last implication uses positivity. It would not follow just by counting chiral multiplets. $\square$

## 3. A lower bound in terms of dressed couplings

Write $\widehat\phi_a(q)$ for the unitary transform at transfer $q=p-k$ and $\mathcal D_a(q)=\mathbb E|\widehat\phi_a(q)|^2$. We use $\mathcal D$ for meson propagators and $D$ for pair splittings. One-point meson means vanish. Define the fully dressed, amputated Euclidean three-point coefficient by
$$
 \sqrt N\,\mathbb E\big[u_{\{a\}}(p,k)\widehat\phi_a(q)^*\big]
       = S_p S_k \mathcal D_a(q)\,\lambda_a(p,k).                                    \tag{6}
$$
These are projections of the connected meson-baryon-baryon correlator. Where amputation is singular use the unamputated formula below. With these conventions the tree value is $-g$ for free unit-normalized external legs (equivalently after division by the free propagators). The combination $\mathcal D_a|\lambda_a|^2$ is unchanged by real rescaling of the meson field.

**Theorem 2.** For an invertible amputation,
$$
 \boxed{\displaystyle C_0\Delta_P\ \ge\ D_4\ \ge\
 {2\over N^2}\sum_{p,k\in P}|S_p|^2|S_k|^2
 \sum_{a=1}^4 \mathcal D_a(p-k)|\lambda_a(p,k)|^2.}                                \tag{7}
$$
Indeed each squared coefficient in $w_1$ bounds its orthogonal projection on the random variable $\widehat\phi_a(q)$ in the probability space. Thus before amputation the lower bound is $2/N$ times the sum of $|\mathbb E[u_{\{a\}}\widehat\phi_a^*]|^2/\mathcal D_a$, omitting zero variances. Equation (4) supplies the remaining nonnegative grade-three term. This proof permits self-interacting and retarded mesons. Pion and scalar contributions cannot cancel in this bound.

Let $B_S=N^{-1}\sum_{p\in P}|S_p|^2$ and let $\overline W$ average $\sum_a \mathcal D_a|\lambda_a|^2$ over the product of the normalized $|S|^2$ weights. If $B_S>0$, a tolerance $\Delta_P\le\epsilon$ requires
$$
 \overline W\le {\epsilon C_0\over 2 B_S^2}.
$$
For instance, **if** $C_0\le L B_S$ with $L$ bounded and $B_S$ grows as a Cooper logarithm, the allowed mean exchange strength falls at least inversely with that logarithm at fixed tolerance. Pair enhancement may invalidate the first condition. No normal-ground-state assumption enters (7).

## 4. A sum rule and the cost of restricting both legs

For $|\phi_x|=1$, $R$ is unitary and anticommutes with $X$. Let $d_p$ be the eigenvalue of $K$. For each ordered pair of modes let $c_{pk}$ and $d^{(4)}_{pk}$ denote the summands of $C_0,D_4$ including $1/N$ in (2). These are response kernels, with a single outgoing and incoming relative mode. The odd equation of motion $K G_o=-g R G_e$ gives, for each $k$,
$$
 \boxed{\displaystyle
 \sum_p |d_p|^2 d^{(4)}_{pk}=g^2\sum_p(2c_{pk}-d^{(4)}_{pk}).}                \tag{8}
$$
This reconstructs $g^2$ from pair responses when the denominator is nonzero. It also explains the need to distinguish external low-energy cuts from an unrestricted sum rule. With all modes, $\Delta\ge 2g^2/(\max_p|d_p|^2+g^2)$, by (8). This does not by itself give the same floor after a cut.

Here is one exact infrared consequence for soft transfers. Let $P'\subset P$, $\Lambda=\max_{p\in P}|d_p|$, and assume $P'R(1-P)=0$ almost surely, as for a strict transfer cutoff with a sufficient margin around $P'$. Multiplying the odd equation by $R$ gives
$$
 |g|\|P'G_e P'\|_2=\|P'R P K G_o P'\|_2\le\Lambda\|P G_o P\|_2 .
$$
Adding the core odd contribution yields
$$
 \Delta_P\ge {2g^2\over \Lambda^2+g^2}\,{C_0(P')\over C_0(P)} .              \tag{9}
$$
Without that support assumption the right side of the norm inequality needs an additional $\|P'R(1-P)K G_o P'\|_2$. The explicit example next uses no transfer restriction.

## 5. An interacting thermodynamic interval with a certified splitting

We now give a sufficient small-coupling result, including the determinant feedback on the mesons. Units are spatial and temporal lattice units. The lattice has three periodic spatial directions of side $L_s$ and an even time extent $m=1/T$. Let $z=e^\mu$ be the one-step fugacity, where the chemical potential is measured relative to a band reference. Set
$$
 A(\mathbf p)=1+\tfrac12\cos p_1+\tfrac1{16}(\cos p_2+\cos p_3),\quad
 K=1-zA{\cal S},\quad d_p=1-zA(\mathbf p)e^{-i\omega},\quad
 \omega=(2j+1)\pi/m\in(-\pi,\pi).
$$
Here $\mathcal S$ is the backward time shift with the fermionic boundary sign. The massive baryon's common rest energy has been absorbed into the reference. Take unit rotors $\phi_x\in S^3$ with independent uniform base measures tilted by
$$
 \exp\left(\kappa\sum_{\langle x y\rangle}\phi_x\cdot\phi_y\right),
$$
one bond in each positive lattice direction from each site, periodic also in bosonic time. This is a nonlinear, disordered chiral medium, with the scalar component fluctuating even though the radial degree of freedom is frozen. The Yukawa interaction produces genuine four-baryon interactions upon integration, for example a second cumulant proportional to the rotor covariance. We use neither a mean field nor a quenched average.

**Theorem 3.** Take
$$
 m=512,\quad 15/16\le z\le17/16,\quad 0<|g|\le1/4096,\quad
 0\le\kappa\le1/8192,\quad
 P=\{p: |zA-1|\le1/8,\ |\omega|\le1/8\}.
$$
Here and below $\xi=zA-1$ is signed. Put $B_P=N^{-1}\sum_{p\in P}|d_p|^{-2}$ and $B=B_{\rm all}$, using their spatial thermodynamic limits for limiting statements. Let $n=\partial_\mu\log{\cal Z}/(8N)$ be filling per internal state. The thermodynamic limits exist, the meson order parameter has bounded susceptibility, and continuous nondecreasing $n$ covers $[0.49,0.51]$. Throughout this interval of fugacities,
$$
 \boxed{\quad \Delta_P=D_4/C_0,\qquad
 0.90< {\Delta_P\over 2g^2 B_P}<1.10,\qquad 3/5<B_P<5 .\quad}               \tag{10}
$$
For example at $|g|=1/4096$, $6.4\times10^{-8}<\Delta_P<6.6\times10^{-7}$. At $g=0$ the splitting is zero. This is a weakly coupled existence example in a fixed regulator, with the scale of $g$ chosen to make a rigorous error estimate possible. This estimate leaves the size of the QCD vertex undetermined.

**Further conclusions at every nonzero coupling in Theorem 3.** Let $C_t^c=C_t-B_S$ be the connected four-fermion response and normalize its SU(4) variation by $C_0^c$. Then
$$
 C_0^c>0,\qquad 1.71<\Delta_P^c={D_4\over C_0^c}\le2,\qquad
 C_4^c<-0.71 C_0^c .                                                       \tag{10a}
$$
The three-point lower bound (7) accounts for more than 99.97 percent of this splitting in absolute units, and the dressed strength is controlled,
$$
 0.9997<{2B_S^2\overline W\over D_4}\le1,\qquad
 0.90<{\overline W\over g^2}<1.10 .                                         \tag{10b}
$$
Here the connected subtraction uses the exact dressed one-body lines. With the full normalization almost all the signal is shared propagation. With the connected normalization the test directly probes interactions. Both conventions have the same unnormalized violation.

### 5.1 Controlling the annealed rotor covariance

Write $G_f=K^{-1}$ (tensored with $1$), $\delta=\min_p |d_p|$, and $a=|g|/\delta<1$. In inequalities one can replace $a$ by an upper bound below one. Then $\|G\|_{\rm op}\le1/[\delta(1-a)]$ by the geometric series. Let $H$ be the log weight relative to product Haar measure, including $2\log|\det M|$. On the product of unit three-spheres,
$$
 \max_x|\nabla_x H|\le b=8\kappa+{8a^2\over1-a},\qquad
 \|\mathrm{Hess}\,H\|_{\rm op}\le h=b+8\kappa+{8a^2\over(1-a)^2}.             \tag{11}
$$
To see this, a tangent variation $v$ gives a block matrix $V_x=v_x\cdot\Gamma$ with $\|V_x\|_{\rm op}=|v_x|$. At one site the determinant derivative is $2g\,\mathrm{Tr}(G V)$. The $G_f$ term vanishes by tracelessness and $\|G-G_f\|_{\rm op}\le a/[\delta(1-a)]$. Along product geodesics $R''_x=-|v_x|^2 R_x$, so the same gradient estimate controls the diagonal acceleration term. The remaining term $-2g^2\mathrm{Tr}(GVGV)$ is bounded in absolute value by $8g^2\|G\|_{\rm op}^2\sum_x|v_x|^2$ by Hilbert-Schmidt Cauchy–Schwarz. The rotor bonds contribute at most $8\kappa$ to each of the gradient, acceleration and mixed derivative bounds.

For $h\le1$ the probability measure satisfies
$$
 \mathrm{Var}(f)\le(2-h)^{-1}\mathbb E|\nabla f|^2 .                       \tag{12}
$$
For clarity, the standard geometric inputs here are the Bochner identity, Ricci tensor $2$ times the product metric, and the spectral theorem for a smooth weighted Laplacian on a compact connected manifold. Indeed for $\mathcal L=\nabla^2+\nabla H\cdot\nabla$, with $\nabla^2$ the Laplacian, integration of the Bochner identity gives
$$
 \mathbb E(\mathcal L f)^2=\mathbb E\left[
 |\mathrm{Hess}\, f|^2+(\mathrm{Ric}-\mathrm{Hess}\,H)(\nabla f,\nabla f)\right].
$$
Applying this to a first nonconstant eigenfunction of $-\mathcal L$ gives (12). In particular volume-normalized averages of any smooth local rotor order parameter with bounded derivatives have variance $O(1/N)$, including under sufficiently small uniform sources. This rules out a hidden ordered rotor mixture in this regime.

For any real $f=\sum_x v_x\cdot\phi_x$ with $\sum |v_x|^2=1$, symmetry gives $\mathbb E f=0$, $\mathbb E|\nabla f|^2=3/4$, and $\nabla^2 f=-3 f$. Integration by parts yields
$$
 3(\mathbb E f^2-1/4)=\mathbb E[f\,\nabla H\cdot\nabla f].
$$
The gradient norm of the second factor is at most $h+b$, since the Hessian of $f$ on each sphere is $-(v_x\cdot\phi_x)$ times the metric. Apply (12) to that factor and put $d=(h+b)/3$. For $s_f=\sqrt{\mathbb E f^2}$ one has $|s_f^2-1/4|\le d\,s_f$, hence $|s_f-1/2|\le d$. This spectral bound on the real covariance extends to complex vectors by splitting real and imaginary parts. Thus when $d<1/2$,
$$
 (1-2d)^2\le\sum_{a'=1}^4 \mathcal D_{a'}(q)\le(1+2d)^2                            \tag{13}
$$
at **every** transfer, independently of the volume. A comparison of total Boltzmann weights would generally lose this uniformity.

### 5.2 Propagator error in the window

Let $L=-gG_f R G_f$. Its block formula and (13) imply
$$
 (1-2d)|g|B_P\le\|P L P\|_2\le(1+2d)|g|B_P,\qquad
 \|L P\|_2\le(1+2d)|g|\sqrt{B B_P}.                                        \tag{14}
$$
Indeed each squared norm has the summand $g^2 |d_p d_k|^{-2}\sum_{a'} \mathcal D_{a'}(p-k)/N^2$ on the indicated rectangle. The exact even and odd equations yield
$$
 G_e-G_f=-gG_f R G_o,\qquad G_o-L=(gG_f R)^2G_o.
$$
With $s=\sqrt{B/B_P}$ put
$$
 y={a s(1+2d)\over1-a^2},\qquad e=2d+a y .
$$
Bounding the right column $G_o P$ before imposing the left cut gives
$$
 (1-e)|g|B_P\le\|P G_o P\|_2\le(1+e)|g|B_P,\qquad
 \|P(G_e-G_f)P\|_2\le y |g|B_P.                                            \tag{15}
$$
In particular $w_2+w_4\le y^2g^2 B_P^2$. If $e<1$ and $2y\le1-e$, then
$D_1\le 3(w_1+w_3)/2+2(w_2+w_4)\le D_4$.
Writing $u=|g|\sqrt{B_P}$ and assuming $uy<1$, (4) and the triangle inequality now give
$$
 { (1-e)^2\over (1+uy)^2+u^2(1+e)^2}
 \le {\Delta_P\over 2g^2 B_P}\le
 { (1+e)^2\over (1-uy)^2}.                                                 \tag{16}
$$
For the connected test, the averaged odd part vanishes. Orthogonal projection onto deterministic matrices gives
$$
 C_0^c=\|PG_oP\|_2^2+\|P(G_e-\mathbb E G_e)P\|_2^2,\qquad
 {2\over 1+[y/(1-e)]^2}\le {D_4\over C_0^c}\le 2 .
$$
Indeed the even variance is bounded by the squared distance to $P G_f P$. Also $\sqrt{B_S}=\|P\mathbb E G P\|_2$ lies between $(1\pm uy)\sqrt{B_P}$, meaning the bounds with the minus and plus sign respectively. Each $S_p$ is nonzero since the averaged even correction on the block relative to $1/d_p$ is bounded by $|g|\|G_o\|_{\rm op}\le a^2/(1-a^2)<1$ in the example, using the odd geometric series. Equation (13) and O(4) give strictly positive meson variances.

The squared residual of the projection used in (7), including the entire grade-three term, is bounded by the squared error of **any** predictor linear in the corresponding meson modes. In particular $L_{pk}=-g\sum_a\Gamma_a\widehat\phi_a(p-k)/(\sqrt N d_p d_k)$ is such a predictor. Hence
$$
 0\le D_4/2-B_S^2\overline W\le\|P(G_o-L)P\|_2^2
       \le (ay)^2g^2B_P^2 .
$$
This gives the lower fraction $1-[ay/(1-e)]^2$ in (10b) and
$$
 { (1-e)^2-(ay)^2\over(1+uy)^4}\le {\overline W\over g^2}
 \le{(1+e)^2\over(1-uy)^4}.
$$
No diagrammatic resummation is used.

### 5.3 Existence of the spatial limits

We detail the limit because a small total perturbation at fixed volume would be insufficient. Keep $m$ fixed. The lower bound $\delta\ge\sin(\pi/m)$ for $m\ge 2$ even follows by minimizing $|1-r e^{-i\omega}|$ over $r\ge0$. The band is positive. The gap and covariance bounds are uniform in the spatial box for the parameters in (10). The window estimates use boxes sufficiently large that the window is nonempty.

First the log determinant per site admits uniform approximation by spatial averages of smooth bounded finite-range functions, up to a convergent constant. Use
$$
 2\log|\det M|=2\log|\det K_{\rm quartet}|
 +2\,\mathrm{Re}\sum_{j\ge1}{(-1)^{j+1}\over j}\mathrm{Tr}[(gG_f R)^j].
$$
The normalized tail is bounded by $8\sum_{j>J}a^j/j$. The free constant converges by Fourier sums. Approximate the continuous free Fourier multiplier at the finitely many frequencies uniformly by spatial trigonometric polynomials, which gives the asserted approximation term by term in operator norm. This argument also works after a tilt by any real smooth local observable summed over its translates. For the finite-range approximants the pressure per site converges by tiling into cubes of side $\ell$, cutting interactions across boundaries at log-weight cost $O(1/\ell)$ per site plus a vanishing leftover fraction. The reference measure factorizes over cubes. The uniform approximation transfers pressure convergence to the original model.

For such a local tilt, its summed Hessian has bounded operator norm independent of volume by finite overlap, so a small tilt preserves a uniform positive gap in (12). The normalized second derivative of pressure in the tilt is bounded by (12), since the squared gradient of the sum is $O(N)$. Difference quotients with uniform $O(|\text{tilt}|)$ error then imply convergence of the expectation of every smooth translated local average. Real and imaginary parts can be treated separately. Expanding $G$ by the same uniform geometric series and approximating $G_f$ as above proves convergence of normalized traces of finite products of $G,G^\dagger$ and continuous Fourier multipliers. A sharp $P$ with boundary of spatial measure zero at each frequency is approximated in normalized Hilbert-Schmidt norm by continuous multipliers bounded by one, using Riemann sums. The other factors have uniformly bounded operator norms. Thus (2), (4) and the needed density trace have limits. The spatial shell has regular boundary.

**Convergence of the dressed bound.** For the Fourier functions in (6) we give the additional summability argument. In this paragraph constants may depend on the fixed time extent and parameters. Write $r(x,y)$ for periodic lattice distance. Uniformly in the box,
$$
 \|G_{xy}\|_{\rm op}\le C e^{-\alpha r(x,y)}
$$
for some $\alpha>0$. Indeed conjugating $M$ by the diagonal weight $e^{\alpha r(x,y)}$ with fixed center $y$ changes it by $O(\alpha)$ in operator norm by the finite hopping range and bounded row and column sums. Use the uniform inverse bound and take $\alpha$ small. The same estimate gives exponential decay of the off-diagonal blocks of $\mathrm{Hess}\,H$ by the two-propagator formula after (11).

For a single field component $f=\phi_{z_0,a}$ at a site $z_0$, solve $-\mathcal L v=f$ with mean zero. Smooth solvability follows by compact elliptic spectral theory and (12). The differentiated equation is
$$
 (-\mathcal L_{\rm cov}+\mathrm{Ric}-\mathrm{Hess}\,H)\nabla v=\nabla f ,
$$
where the covariant connection Laplacian has the same drift (the gradient form of the Bochner identity). Its negative is nonnegative by weighted integration by parts. Multiplication by the weights $w_x=e^{\eta r(x,z_0)}$ on the site tangent spaces commutes with that Laplacian and Ricci, since the tangent splitting is parallel. Conjugation changes the Hessian by $O(\eta)$ in norm, since each off-site block is multiplied in the difference by at most $e^{\eta r(x,y)}-1$ in absolute value and the exponential tails have summable row and column bounds. Taking the inner product of the conjugated equation with $w\nabla v$ and using $2-h>0$ gives $\mathbb E|w\nabla v|^2\le C$ for small $\eta>0$. Thus, componentwise,
$$
 |\mathbb E[f\,U]|
 =|\mathbb E[\nabla v\cdot\nabla U]|
 \le C(\mathbb E|w^{-1}\nabla U|^2)^{1/2}.
$$
For $U$ a field at $x$ this is exponentially small in $r(x,z_0)$. For $U$ an entry of $G_{xy}$, its derivative at $b'$ is bounded by $C e^{-\alpha(r(x,b')+r(b',y))}$ by differentiating the inverse. The last display then decays exponentially in $r(x,z_0)+r(y,z_0)$, possibly at a smaller rate, by the triangle inequality and summing the remaining exponential.

Each fixed-separation expectation converges by the local approximation above, also for an entry of $G$ by operator-norm approximation. Translation invariance cancels the center sum against Fourier normalization in (6). Thus the two- and three-point functions there converge as absolutely summable Fourier series sampled on the momentum grid, with uniform tails. One may use signed representatives for relative times with the antiperiodic boundary factors. The uniform amputation bounds from Sec. 5.2 and Riemann summation give convergence of $B_S$ and $\overline W$.

The density is continuous in $\mu$ as well. On the indicated compact range $\partial_\mu M=K-1=\partial_\mu^2 M$ has bounded norm. The second $\mu$ derivative of $H$ is $O(N)$ by differentiating the trace. The gradient of $\partial_\mu H$ at a site has a volume-independent bound by cyclically moving its single site variation next to $G(\partial_\mu M)G$. By (12) the variance of $\partial_\mu H$ is $O(N)$. This bounds $\partial_\mu n$ uniformly before the limit.

To see monotonicity, the time-block determinant for each spin factors as
$$
 \det M=\prod_t\det(1+gR_t)\,
     \det(1+z^m B_m\cdots B_1),\qquad
 B_t=A^{1/2}(1+gR_t)^{-1} A^{1/2}.
$$
Here $R_t$ is a spatial slice. This follows by factoring out the diagonal blocks, eliminating successive time slices with the single antiperiodic minus sign, and a similarity by $A^{1/2}$. Each first factor is constant since $R_x$ has two eigenvalues of each sign. The $B_t$ are positive Hermitian for $|g|<1$. For both spins combine them by direct sum. The coefficient of $z^{mj}$ in the remaining determinant is the trace of the product of the $j$th exterior powers of these combined matrices. Although products need not be positive matrices, the **integrated** coefficient is nonnegative. On the space of slice fields use the measure including the spatial bond factor. The temporal kernel $\exp(\kappa\sum_{\mathbf x}\phi_{\mathbf x}\cdot\phi'_{\mathbf x})$ defines a positive operator $W$ by its power series in tensor powers of the slice vector. With $F$ multiplication by the positive exterior-power matrix, the integral is $\mathrm{Tr}[(F^{1/2} W F^{1/2})^m]\ge0$, with $W$ acting trivially on the finite internal space. The bounded kernel is Hilbert-Schmidt, sufficient for $m\ge2$. Thus $n$ is the normalized mean occupancy, nondecreasing by the variance formula for a polynomial with nonnegative coefficients. The limit inherits this order.

### 5.4 Numerical bounds by elementary inequalities

For fixed $p_2,p_3$, solve for $c=\cos p_1$ at $\xi=zA-1$. The conditional density in $\xi$ is $2/(\pi z\sqrt{1-c^2})$ inside the band. On $|\xi|\le1/8$ we have $|c|\le13/20$, and the density lies between $1/2$ and $1$. On $|\xi|\le1/4$ we have $|c|\le11/12$ and the density is at most $2$. These bounds hold also after transverse averaging.

On the inner strip $|d_p|^2=\xi^2+2(1+\xi)(1-\cos\omega)$ is at least $\xi^2+\omega^2/3$ for all frequencies, by $\sin(|\omega|/2)\ge|\omega|/\pi$. Inside $P$ it lies between $\xi^2+3\omega^2/4$ and $\xi^2+9\omega^2/8$ by the Taylor bounds for cosine. There are ten positive frequencies in $P$. For $H_j=\sum_{l=0}^{j-1}1/(2l+1)$, restricting the lower integral to $|\xi|\le|\omega|$ and extending the upper to the line gives
$$
 {16\over17\pi}H_{10}\le B_P\le {4\over\sqrt3}H_{10}.
$$
For all frequencies the inner strip contributes at most $2\sqrt3 H_{256}$. The region $1/8<|\xi|\le1/4$ contributes at most $4\int_{1/8}^{1/4}\xi^{-2}\,d\xi=16$, and the rest at most $16$. Thus $3/5<B_P<5$, $B<46$, $s<9$. The bounds just obtained apply to the limits, with the inequalities of Sec. 5.2 first applied in finite volume and then passed to the limit (all final margins are strict).

Since $\sin(\pi/512)>3/512$, we may use $a=1/24$. With $8\kappa\le1/1024$ we find $h<0.032$, $d<0.016$, $e<0.048$, $y<0.388$. Substitution into (16) and the connected and projection estimates with $u\le3/4096$ gives (10)–(10b), using the unrounded rational bounds from (11)–(16).

For density, $\partial_\mu M=K-1$ gives
$$
 n=1-(4N)^{-1}\mathbb E\,\mathrm{Tr}[G(1+gR)] .
$$
The trace selects $G_e$ in the first term and $G_o R$ in the second. Use $G_e-G_f=-gG_f R G_o$ and (14) without cuts to get
$$
 |n-n_f|\le {g^2 (B^{3/2}+B)(1+2d)\over1-a^2}<10^{-4},
 \qquad n_f=\int { (z A)^m\over1+(z A)^m}\,{d^3p\over(2\pi)^3}.
$$
The free formula also follows from the block determinant. The distribution of $A$ is symmetric around $1$ and has density at least $1/2$ within $1/32$ of $1$. At $z=17/16$, on $A\ge31/32$ one has $zA\ge527/512$. At $z=15/16$, on $A\le33/32$ one has $zA\le495/512$. Both sets have measure at least $33/64$. Since $(1+15/512)^{512}>109$ already by the quadratic binomial truncation, the high-end filling and low-end vacancy are each at least $(33/64)(109/110)-10^{-4}>0.51$. This completes the proof. $\square$

## 6. Cold scaling and scope

At fixed fugacity in this range, first take the spatial limit, then let $m$ increase through even integers with $g\ne0$, $m|g|\to0$ and $\kappa\to0$. Uniformly on the fugacity range,
$$
 B_P=\rho_z(0)\log m+O(1),\qquad
 \Delta_P=2g^2\rho_z(0)\log m\, [1+o(1)],                                    \tag{17}
$$
where $\rho_z$ is the spatial density of $\xi$. To verify the coefficient, $\rho_z$ is uniformly Lipschitz on the strip by the bound on $c$. At each retained frequency replacing $\rho_z(\xi)$ by $\rho_z(0)$ costs $O(1+|\log|\omega||)$ in the $\xi$ integral. Replacing the squared denominator by $\xi^2+\omega^2$ costs $O(1)$, by integrating a constant times $(|\xi|\omega^2+\omega^4)/(\xi^2+\omega^2)^2$. Extending the latter integral to the line adds $O(1)$. The summed errors divided by $m$ are bounded, and the main sum is $\rho_z(0)$ times twice the odd reciprocal sum up to a cutoff proportional to $m$. This gives the first claim. The contribution from outside $P$ is bounded uniformly, so $s\to1$. Equations (11)–(16) give the second. In this limit the dominant breaking has grade one. In particular $D_1/D_4\to3/4$ since the grade-three amplitude is bounded by $\|P(G_o-L)P\|_2\le ay|g|B_P$ and $w_2+w_4\le y^2g^2B_P^2$.

In the same scaling limit $\Delta_P^c\to2$ and $\overline W/g^2\to1$ by Sec. 5.2. In particular the relative symmetry of the full response coexists with maximal relative breaking in the connected pair test.

This scaling result does **not** exchange the weak-coupling and zero-temperature limits. For fixed $g$ there can be a pairing instability, and no expansion here decides the ground state. The finite-temperature bound (10) is nonzero at fixed nonzero coupling. Smallness of the discrepancy in (10) does not imply equality of arbitrary higher correlators, or even equality of every response with arbitrary external kinematics. The bound is for an entire internal source space at the specified filter. Theorems 1 and 2 can be applied again with different filters.

### Position relative to prior work

* [The parity-doublet construction](https://doi.org/10.1103/PhysRevD.98.014030) and the sources in Sec. 1 supply the internal group and the qualitative decoupling question. They motivate the choice of test.
* [Spin-3/2 Clifford methods](https://arxiv.org/abs/cond-mat/0302165) and [the antiunitary criterion](https://arxiv.org/abs/cond-mat/0407272) are established tools. [Two-nucleon inequalities](https://arxiv.org/abs/nucl-th/0407088) and [general correlation bounds in sign-free models](https://doi.org/10.1103/PhysRevB.112.125110) are particularly relevant precedents for a preferred pair channel. The dominance of a conjugate pair on its own is not our novelty claim.
* [Sign-free Fermi-liquid instability analysis](https://arxiv.org/abs/2302.11262) motivates caution about the deep infrared. [Parity-doubled neutron pairing](https://arxiv.org/abs/2409.05670) studies a different, neutral sector using a mean-field pairing ansatz. We have retained the two isospins and computed a normal ensemble response without choosing a condensate.

The proposed advances are the exact reduction of the full filtered SU(4) spread to two chiral-spin rotations, its dressed meson lower bound and sum rule, and a volume-uniform two-sided low-energy estimate with an actual thermodynamic filling interval. This is a claim relative to the works examined, not a guarantee of priority.

### What remains for PC-7885

The rotor theory realizes a disordered regime ab initio. It does not derive a preceding chiral phase transition, the baryon band, or its field normalization from QCD. Its half filling is unrelated to a specified number of nuclear saturation densities. A fixed-length four-vector excludes an independent radial excitation. Repulsive interactions, spin-dependent vertices, explicit chiral breaking, additional low-energy fields and competing phases could invalidate the hypotheses. Three-color QCD at baryon chemical potential has no positivity argument supplied by (1). In particular neither (7) nor (10) has been proved for QCD. Determining the actual dressed strengths and whether the required smallness and symmetry occur together over any physical density interval remains open.

## 7. What the executable checks

The companion verifier checks finite algebra and rational inequalities, including the margins of Theorem 3. It also performs a separate exact integration of (1) with one spatial orbital, two time slices, $A=1$, $\kappa=0$ and variable $z,g$. This test is independent of the estimates using the spectral gap. The antiperiodic time blocks are
$$
 M=\begin{pmatrix}1+gR_1&z\\-z&1+gR_2\end{pmatrix}.
$$
For grade-averaged contractions one may fix the first rotor along axis 1 and the second in the 1,3 plane at dot product $c$. This uses real matrices. Grade averaging is basis independent under the internal O(4). For two independent uniform $S^3$ vectors the relative cosine has density $2\sqrt{1-c^2}/\pi$, with even moments $\mathrm{Cat}_j/4^j$ at order $2j$ by elementary beta integration. Each response times $(\det M)^2$ is a product of two cofactors, of degree at most eight in the second rotor since only four rows depend on it. Reflection removes odd powers of the perpendicular component. Nine distinct rational cosines with rational sines therefore suffice for exact polynomial quadrature. The script contracts the two spins directly, compares with (5), and uses $K^\dagger K=(1+z^2)1$ to check the full-filter identity
$$
 D_4/C_0={2g^2\over 1+z^2+g^2}.
$$
A separate projection test takes $N=4$, $K=2I$, $g=1/2$ and a constant meson with uniform orientation and either radius one or an equal prior mixture of radii one and two. For radius $r$, write $x=4-g^2r^2$. The inverse has scalar part $2/x$ and vector part $-gr/x$ times the orientation. The annealed weight is proportional to $x^{4N}$. Only zero transfer contributes. One radius saturates (7) exactly. Two radii give a nonzero projection residual because the coefficient divided by $r$ now fluctuates.

The analytic inputs beyond elementary finite algebra include the Bochner and gradient identities, compact elliptic spectral theory, uniform trigonometric approximation of continuous periodic functions, and standard Hilbert-Schmidt trace and integration rules. We supply the needed gap, decay, and thermodynamic-limit arguments in Sec. 5. The verifier does not formalize functional analysis, the limiting arguments, the literature review or the physical applicability of the model. Those parts require expert review.
