# Local limits of free neutral Coulomb minimizers

**PC-586 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

In atomic units let $X=(X_1,\ldots,X_k)$ be distinct points of $\mathbb R^3$, each carrying the **same** integer charge $Z\ge1$. Write $E_X(n)$ for the form infimum on normalized antisymmetric $H^1$ states of $n$ electrons with two spin values, including the nuclear repulsion. The form is
$$
 T+V=\tfrac12\sum_{i=1}^n(-\Delta_i)+
 \sum_{a<b}\frac{z_a z_b}{|x_a-x_b|},
$$
where the last sum includes all particles, with charges $Z,-1$. Put
$$
 E(k,n)=\inf_X E_X(n),\quad E_K=E(K,ZK),\quad
 e=\inf_{K\ge1} E_K/K .
$$
An empty set of nuclei has energy infimum zero for any electron count. All positions and electronic states are free in space. Constants denoted by $C$ may depend on $Z$.

**Theorem.** The following assertions hold for every fixed $Z$.

1. The free neutral energies satisfy
   $$
       0<E_K-Ke\le C K^{2/3}.
       \tag{1}
   $$
2. Write $M_i(R)=\#\{j:|X_j-X_i|\le R\}$, including $i$, and
   $\delta=E_X(ZK)/K-e$. For $R\ge R_0(Z)$, $\delta R\le1$, and every integer $m\ge1$,
   $$
   \frac1K\#\{i:M_i(R)\le m\}
     \le C m\left(\frac{\log\log R}{\log R}\right)^{1/4}.
     \tag{2}
   $$
   In particular this holds for **every** minimizing configuration up to $R=c_Z K^{1/3}$. The constants are very inefficient.
3. Along **any** sequence $K\to\infty$ with $\delta\to0$, the laws of the nuclear counting measures viewed from a uniformly chosen nucleus are tight for vague convergence. Every limit gives probability one to infinite, locally finite, simple configurations $\xi$ containing the origin. Almost surely, for each $0<b<1/4$, the count in the ball of radius $R$ is eventually at least $(\log R)^b$. Moreover the configuration is recurrent under translations. There are points $x_j\in\xi$ going to infinity with $\xi-x_j\to\xi$ locally, in the same orientation. In particular one can select centers and a subsequence of exact minimizers converging locally to such a configuration.

There is also a mean square charge estimate (12), including its fixed-radius version (12a) below. No periodic boundary conditions, a priori spacing, density, ionization conjecture, or assumption on the charges of fragments is used. The words “uniformly chosen” matter. The theorem allows an exceptional set of centers. It does not establish positive bulk density, a full-sequence limit, or even one nonzero period.

The proof first retains a charge term in a localization inequality. It uses that term twice, to round a localized ensemble back to exactly $K$ neutral atoms' worth of matter and to prevent a positive fraction of finite charged groups from balancing against a few large groups. The spatial rate also requires estimates on binding that are uniform in the nuclear geometry. Those are proved in §§5–7.

For a shorter route to the qualitative infinite and recurrent limit, use §§2–3, the qualitative argument at the end of §8, and §9. That route uses the established finite neutral binding theorem in place of our quantitative §§5–7. It does not need the energy rate of §4.

### Context and inputs

The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000586/) asks for three independent periods. See also the [original formulation, p. 442](https://math.caltech.edu/SimonPapers/R27.pdf) and the [crystallization survey, §3.3](https://arxiv.org/pdf/1504.01153). The [thermodynamic-limit paper, §2.3, Theorem 10](https://arxiv.org/pdf/0806.1709) studies expanding domains. A limit per volume there does not give (1) or the local conclusion for free, fixed-composition minimizers. Localization here is inspired by its §1.1.2 and Lemma 5. The radius mixture, Fourier remainder and subsequent estimates are derived below. The qualitative attraction of neutral molecules is classical, see the [van der Waals theorem](https://collaborate.princeton.edu/en/publications/universal-nature-of-van-der-waals-forces-for-coulomb-systems/) and the [2025 survey, §2.2](https://doi.org/10.5802/crphys.249). We need quantitative control as both size and geometry vary.

The one specialized electrostatic input used without proof is the Lieb–Yau inequality in [Theorem 1, equation (2), here](https://arxiv.org/pdf/0806.1709). We use standard analysis, including the form variational principle, Hardy's inequality, compact Sobolev embedding on bounded domains, Fourier inversion, the harmonic mean-value formula, and elementary weak convergence of probability measures. We include the kinetic estimate and the localization and binding arguments to specify their scope.

## 2. Stability and an affine lower bound

Let $d_i$ be the distance to the closest other nucleus (infinity for one nucleus), and $d(x)$ the distance to the nuclear set. The quoted inequality gives pointwise
$$
 V\ge -C\sum_j d(x_j)^{-1}+c_Z\sum_i d_i^{-1},\qquad c_Z>0.
$$
For any fixed $\tau>0$ this implies
$$
 \tau T+V\ \ge\ c_Z\sum_i d_i^{-1}-C_{\tau,Z}(n+k).
 \tag{3}
$$
Indeed the spin-summed density $\rho$ satisfies $T\ge c\int\rho^{5/3}$. To see this, the one-body matrix $\Gamma$ is between 0 and 1 by antisymmetry. Split its square root at momentum $|p|^2=u$ on the output side. At each position the row norm, summing both spins, of the low part is at most $(2|B_{\sqrt u}|/(2\pi)^3)^{1/2}$ by $\Gamma\le1$. Thus the squared row norm of the high part is at least $(\sqrt\rho-Cu^{3/4})_+^2$. Integrate in $u,x$ to obtain the claim by Plancherel. The part of $d^{-1}$ above 1 has $5/2$-power integral bounded by $Ck$ by integration on unit balls, so Young's inequality proves (3).

Separated compactly supported clusters, antisymmetrized across disjoint supports and sent apart, prove subadditivity in $(k,n)$. Smooth compactly supported trial states suffice by Hardy's inequality and density. In particular $E_K/K\to e$ by subadditivity, and $-\infty<e<0$ by (3) and a one-electron atomic trial with any remaining electrons sent away. At fixed positions $E_X(n)$ is nonincreasing in $n$.

Write $q=Zk-n$ and $p=Zk+n$, the charge and the sum of absolute charges. There exists $\lambda\in[0,-e/Z]$ such that
$$
 D(k,n)=E(k,n)-ek-\lambda q\ge0 .
 \tag{4}
$$
In fact, every ratio $(E(k,n)-ek)/q$ for positive $q$ is at least every such ratio for negative $q$. Combine integer copies in the proportions giving zero charge and apply the definition of $e$. The free electron and bare nucleus give the stated endpoints. Choose any separating slope. Write $D_X(n)$ for the same expression using $E_X(n)$. All these deficits are nonnegative. The comparison value $ek+\lambda q$ is additive, and subadditivity applies to the optimized energies. No convexity in the electron number of a fixed molecule is needed.

## 3. Ball localization with a retained charge square

Let $0<\alpha\le1/(2B)$, $B=32768$, and $a=1-B\alpha$. Use a ball of **diameter** $s$ centered at $y$, integrating with measure
$$
 d\mu=\frac{dy}{|B_{s/2}|}\,w_\alpha(s)\,ds,\qquad
 w_\alpha(s)=\frac{\alpha^2}{3}(s+\alpha s^2)e^{-\alpha s}.
$$
Here $B_r$ denotes a radius-$r$ ball. This diameter law has mass one. For the indicator $I$ of the ball,
$$
 \int I(x)I(x')\,d\mu=h(|x-x'|),\qquad h(r)=e^{-\alpha r}.
 \tag{5}
$$
For fixed diameter the normalized overlap is $1-3r/(2s)+r^3/(2s^3)$ for $0\le r\le s$, zero otherwise, by two spherical caps. Its value and first derivative vanish at the endpoint. After mixing, the second derivative for $r>0$ is $3r\int_r^\infty w_\alpha(s)s^{-3}ds=\alpha^2e^{-\alpha r}$. Decay at infinity proves (5).

Let
$$
 j(x)=\frac{105}{32\pi}(1-|x|^2)_+^2,\quad
 f=I*j,\quad H=h*j*j,\quad d=1-aH(0).
$$
The radial probability density $j$ is supported in the unit ball. We have
$$
 0\le f\le1,\quad \int f(x)d\mu=1,\quad
 \int f(x)f(x')d\mu=H(x-x'),\quad B\alpha\le d\le(B+2)\alpha.
$$
Also
$$
 \int |\nabla\sqrt f(x)|^2\,d\mu\le C\alpha .
 \tag{6}
$$
Indeed $|\nabla\sqrt f|^2\le I*|\nabla\sqrt j|^2$ by Cauchy–Schwarz, and this last convolution is uniformly bounded. For $s\ge2$ the derivative is supported in a boundary layer of volume $O(s^2)$. For $s<2$ integrate the convolution itself. The normalized bound $C\min(1,1/s)$ has average $O(\alpha)$.

### 3.1 Fourier comparison

We prove that the continuous extension of
$$
 G(r)=\frac{1-aH(r)-d e^{-r}}{r}-\frac{\alpha}{8}H(r)
 \tag{7}
$$
is positive definite. Since $H$ is differentiable and radial, $G(0)=d-\alpha H(0)/8$. Use Fourier transform with phase $e^{-i\xi\cdot x}$, $k=|\xi|>0$ in this subsection only. Put $J(u)=|\widehat j(u)|^2$. Integration by parts and $\int|\nabla j|=35/8$ give $J(u)\le\min(1,25/u^2)$. The radial spectral probability of $h$ is
$$
 d\nu(u)=\frac{4\alpha}{\pi}\frac{u^2\,du}{(u^2+\alpha^2)^2},
 \qquad \widehat h(k)=\frac{8\pi\alpha}{(k^2+\alpha^2)^2}.
$$
The transform of $(1-aH)/r$, multiplied by $k^2/(4\pi)$, is
$$
 A(k)=1-a\int L(u/k)J(u)d\nu(u),\qquad
 L(t)=\frac1{2t}\log\left|\frac{1+t}{1-t}\right|.
$$
This follows by averaging $k^2/|\xi-u\omega|^2$ over directions. The logarithmic singularity is integrable. The formulas hold distributionally as well, by convolution with the spectral density, since $4\pi/k^2$ is locally integrable. With $J$ replaced by 1 the integral equals $k^2/(k^2+\alpha^2)$ by the transform of $h/r$. Hence
$$
 A\ge B\alpha+a\frac{\alpha^2}{k^2+\alpha^2}.
$$
We need
$$
 A\ge d\frac{k^2}{1+k^2}
       +\frac{\alpha^2 k^2 J(k)}{4(k^2+\alpha^2)^2}.
 \tag{8}
$$
For $k\le1$ this follows from $d\le(B+2)\alpha$ and $a\ge1/2$. For $k\ge1$, use $H(0)=\int J\,d\nu$. The possible loss $d-A$ is at most
$$
 \int (L(u/k)-1)_+J(u)d\nu(u)
 \le 40\alpha/k^2+5000\alpha/k^3.
$$
On $u\le k/2$ use the series $L(t)=\sum_{j\ge0}t^{2j}/(2j+1)$, hence $L-1\le2t^2$, $d\nu\le2\alpha\,du/u^2$, and $\int J\,du\le10$. On the complement use $J\le100/k^2$ and $\int_{1/2}^\infty L(t)t^{-2}dt\le25$. For the latter, bound the integrand up to 2 by $4\log(3/|1-t|)$, then by $2/t^4$. Since $d/(1+k^2)\ge B\alpha/(2k^2)$ and the last term in (8) is $\le\alpha/(4k^2)$, this proves (8). Thus $\widehat G\ge0$. Testing with smooth approximations to finite sums of point masses and using continuity of $G$ proves the assertion, including the diagonal.

### 3.2 Integrating actual integer subsystems

For each ball keep each nucleus independently with probability $f(X_i)$. Localize electrons by the one-particle isometry $u\mapsto(\sqrt f\,u,\sqrt{1-f}\,u)$ and retain the first summand, tracing out the second. Equivalently, expand the product of the two choices on each coordinate, grouping by the kept set. Antisymmetry holds within either group. At the level of position probabilities this is independent thinning conditional on the positions. The first and second factorial densities are therefore multiplied by $f$ and $f\otimes f$. For the kept kinetic energy, each differentiated electron contributes $\frac12|\nabla(\sqrt f\,u)|^2$ in that coordinate after summing the other choices. Integration gives $T+O(\alpha n)$ by (6), with the mixed term zero since $\int f\,d\mu=1$. These formulas follow first on smooth states and extend by the form bounds. Use $\int_*$ for integration over balls together with the resulting probabilities of sectors and nuclear choices. Vacuum terms of value zero can always be omitted. Use lower-case $k,n,q,p$ for the resulting counts, charge and absolute charge. Then
$$
 \int_* k=K,\quad \int_* n=ZK,\quad \int_* q=0,\quad
 \int_*q^2=\left\langle\sum_{i,j}z_i z_j H(x_i-x_j)\right\rangle
             +(1-H(0))\sum_i z_i^2 .
 \tag{9}
$$
Here and below the original system is neutral. Let $V_Y$ be the pair energy with kernel $e^{-r}/r$. By (7), applying positivity to all charges and subtracting the diagonal,
$$
 \langle V\rangle\ge a\int_*\langle V_{\rm kept}\rangle+
 d\langle V_Y\rangle+\frac{\alpha}{16}\int_*q^2-C\alpha K.
 \tag{10}
$$
In detail, the diagonal cost of $G$ together with that of $\alpha H/8$ is $d\sum_i z_i^2/2$, before the replacement in (9).

For the leftover interaction we have
$$
 (1-a)T+d V_Y\ge-C\alpha K .
$$
Indeed (5) at parameter 1 writes $V_Y$ as the average of ordinary Coulomb energies of sharp subsets. Dropping the positive term in the pointwise inequality of §2 and using that a subset only increases distances to the closest nucleus gives $V_Y\ge-C\sum_j d(x_j)^{-1}$. Each electron has total inclusion weight one. Apply the kinetic estimate of §2 since $d/(1-a)$ is bounded.

Combining (4), (6), (9), (10), and using the free infimum in each kept sector gives, with $\delta$ now the trial energy per nucleus minus $e$,
$$
 a\int_*D(k,n)+\frac{\alpha}{16}\int_* q^2
       \le K(\delta+C\alpha).
 \tag{11}
$$
The adjustment from $aKe$ to $Ke$ is $O(\alpha K)$. In particular, if $\delta\le C_0\alpha$, with constants now also depending on $C_0$,
$$
             \int_*D\le C K\alpha,\qquad \int_*q^2\le CK.
 \tag{12}
$$
This is an integrated **second moment**, including fluctuations in the electronic state. The integral over translations has the normalization in (5). It is not a uniform bound for each ball. The argument uses no assumption about electronic screening.

### 3.3 A single radius

There is a useful consequence without random selection of particles or radii. Write $\sigma=\sum_i z_i\delta_{x_i}$ for the instantaneous signed charge measure, with electron positions distributed according to the state. For $R=1/\alpha$ in (12),
$$
 \frac{1}{|B_R|}\int_{\mathbb R^3}
 \left\langle\left|(\mathbf{1}_{B_R}*j*\sigma)(y)\right|^2\right\rangle dy
 \le CK.
 \tag{12a}
$$
Indeed the multiplier on $|\widehat\sigma|^2$ in Plancherel's formula is
$$
 |B_R| J(k)\left|3\frac{\sin v-v\cos v}{v^3}\right|^2,
 \qquad v=kR .
$$
The absolute value inside the square is bounded by 1 as a normalized ball transform and by $6/v^2$ for $v\ge1$. Thus the multiplier is at most $24\widehat H(k)$, using $\widehat H=8\pi R^3 J/(1+v^2)^2$. Apply (9) and (12). The estimate keeps the unit-scale smoothing $j$. In particular (1) supplies (12a) for all sufficiently large radii through $c_ZK^{1/3}$ in exact minimizers.

## 4. Returning to exactly $K$ nuclei

Here $K$ is a large target integer. Set $\ell=c K^{1/3}$, $\alpha=1/\ell$, with a fixed small $c>0$. Apply (12) to a possibly much larger source of $N$ nuclei with trial excess per nucleus $\le1/\ell$. Such a source exists by the definition of $e$. In this application the right sides of (12) use $N$.

For any subset of $k\ge2$ nuclei inside a set of diameter $s+2$,
$$
 k^{4/3}\le C(s+2)\sum_{i\ {\rm in\ subset}}d_i^{-1}.
 \tag{13}
$$
Indeed the disjoint balls of radii $d_i/2$ have total volume $O((s+2)^3)$, as $d_i\le s+2$. Apply Hölder. By (3), $\sum d_i^{-1}\le CN$ for the source. At each diameter the integrated inclusion weight of each nucleus over translations is one. Thus (13) and the finite mean $O(\ell)$ of $s$ give
$$
 \int_{*,\, k>K/16} k\le C(\ell+2)K^{-1/3}N\le N/4
$$
for small enough $c$ and large $K$. This removed part has measure at most $16N/K$, hence absolute charge integral at most $CN/\sqrt K$ by (12). Additionally discard $|q|>\ell^2$. Among the remaining sizes this removes nuclear mass at most $CKN/\ell^4=o(N)$ and absolute charge integral at most $CN/\ell^2$. Keep the nonvacuum types. They form a finite list of integer pairs with nonnegative real weights, total nuclear mass at least $N/2$, total deficit at most $CN/\ell$, and absolute **net** charge at most $CN/\ell$.

Neutralize the net charge by adding real weight of the free electron type or bare nucleus type. Their deficits per unit of charge are bounded by (4), so the new deficit per nucleus is at most $C/\ell$. This neutral list is a positive combination of neutral single types and neutral pairs of oppositely charged types. To see this, match positive and negative charge weights, splitting weights as needed. Each nonempty neutral piece contains nuclei. One piece has deficit per nucleus at most $C/\ell$. Scale its real multiplicities to nuclear mass $K/2$, then round each down to an integer. At most $K/8$ nuclei are lost and the charge imbalance is at most $2\ell^2$ for large $K$. The deficit cannot increase in this rounding. For positive residual charge add free electrons. For negative charge $-u$ add $\lceil u/Z\rceil$ bare nuclei and then $Z\lceil u/Z\rceil-u$ electrons. This costs $O(\ell^2+1)$ in deficit.

Consequently for some $3K/8\le b\le 3K/4$, subadditivity gives $E_b-eb\le C K^{2/3}$. It gives
$$
 E_K-eK\le CK^{2/3}+E_{K-b}-e(K-b).
$$
Since $K-b\le5K/8$, geometric summation down to bounded sizes proves the upper bound of (1). No rates of convergence for the source were assumed.

## 5. Quantitative localization of bound electrons

For the rest of the binding argument $p\ge2$ may be an integer **upper bound** on the sum of absolute charges under consideration. Use
$$
 h_p=\lceil\log_2(2p)\rceil,\qquad
 L=L_p=2^{65536\,p h_p}.
$$
For nuclei in $B_D(0)$, $D\ge1$, put $Q=Zk$, and write $E_t=E_X(t)$ **only in §§5–6 when referring to fixed nuclei**, with $E_t^s$ its Dirichlet version confining electrons to $B_s(0)$. Closed containment of nuclei in a ball is sufficient. The following estimates hold for $Q+n\le p$.
$$
 \begin{array}{ll}
 E_{n-1}-E_n\ge (LD)^{-1} & (1\le n\le Q),\\[2mm]
 0\le E_n^s-E_n\le s^{-10},\quad s=L^2D
  & \text{if }n=0\text{ or }E_{n-1}-E_n\ge(2LD)^{-1}.
 \end{array}
 \tag{14}
$$

### 5.1 A shell test

For $t<n\le Q$, $r\ge1024p^2D$, put $m=n-t$. Attach $m$ disjoint spherical $s$-wave orbitals to a state confined to $B_{2r}$, in consecutive shells of equal width $4r/m$ between radii $4r$ and $8r$. Use the normalized first Dirichlet sine in the radial variable divided by radius and with normalized angular constant. Antisymmetrization costs nothing because supports are disjoint. Per new electron, kinetic energy is $\pi^2m^2/(32r^2)$, attraction to the core including its electrons is at least $m/(8r)$ by spherical averaging, and the share of shell repulsions is at most $(m-1)/(8r)$ by the same averaging, counting each pair once. Therefore
$$
 E_t^{2r}\ge E_n+(n-t)/(16r).
 \tag{15}
$$

Localize an arbitrary state of $n-1$ electrons into inside and outside using the cosine and sine of an angle increasing linearly from 0 to $\pi/2$ between radii $r,2r$, constant elsewhere. Multiplying on each coordinate and summing the squared gradients gives the IMS error at most $2/r^2$ times the mass in that annulus, since the two squares sum to one. Within each assigned set the localized state is antisymmetric. Keep the inside energy, drop outside kinetic energy and all repulsions involving outside electrons. Each outside electron's nuclear attraction is bounded in magnitude by $2Q/|x|$. Put $T_j=\int_{|x|\ge r_j}\rho(x)dx$, $r_j=2^j r_0$, $r_0=1024p^2D$, $u_j=T_j-T_{j+1}$. At $r=r_j$, (15) gives the lower bound on the state's energy
$$
 E_n+\frac{1+T_{j+1}}{16r_j}-\frac{b_j}{r_j},
 \qquad
 b_j=2p/r_j+2p\sum_{l\ge j}2^{j-l}u_l .
 \tag{16}
$$
The expected number of missing electrons relative to $n$ is at least $1+T_{j+1}$.

At most $\log_2(1+p)$ indices have $1+T_j>2(1+T_{j+1})$. On the other indices,
$$
 \sum_{\rm other}\frac{b_j}{1+T_{j+1}}
 \le 8p/r_0+8p\sum_{l\ge0}\frac{u_l}{1+T_l}
 \le 8p/r_0+8p\log(1+p).
$$
Here the geometric sum is at most 2, and the last estimate integrates $1/(1+t)$ over consecutive tail intervals. Among the first $1024p h_p$ indices some index thus has $b_j/(1+T_{j+1})\le1/32$. Since $32r_j\le LD$, (16) proves the first assertion in (14) by taking the infimum. No bound-state decay theorem is used.

### 5.2 Truncation from an energy gap

For $n>0$ set $g=(2LD)^{-1}$ and suppose $E_{n-1}-E_n\ge g$. In a minimizing sequence write $T(r)$ for the tail mass of the current state and $\varepsilon$ for its energy excess above $E_n$. At $r\ge 4p^2/g$, use the same IMS localization. In any sector losing an electron the inside energy is at least $E_n+g$ by monotonicity. The whole outside attraction costs at most $2p^2/r\le g/2$ there. In the all-inside sector one can use $E_n^{2r}$. Thus
$$
 \frac g2 P_{\rm loss}
 +(1-P_{\rm loss})(E_n^{2r}-E_n)
 \le \varepsilon+2T(r)/r^2,\qquad
 T(2r)/p\le P_{\rm loss}\le T(r).
 \tag{17}
$$
Take limsups of the tail recursion along this sequence at the 16 radii $s/2^{16},\ldots,s/2$. Even the smallest satisfies the radius condition and $4p/(gr^2)\le1/s$ since $L\ge2^{35}p$ (and $D\ge1$). Hence $\limsup T(s/2)\le p s^{-15}$. Returning to (17) at $r=s/2$ gives the second assertion of (14). The zero-electron case is exact.

## 6. Two ways to lower a separated energy

All groups below have nuclear radii at most $D\ge1$ about their respective centers, with each group's $Q+n\le p$. Use $s=L^2D$. The positions within a group can be kept up to rigid motion. A gain means that the optimized energy at the combined counts is below the sum of the fixed-group energies by at least the stated amount. The deficits of the groups then sum to at least that much by (4).

### 6.1 Opposite charges

A positive group and a negative group have gain at least $1/(16s)$. An electron at infinity can serve as the negative group. Indeed adding one electron to the positive group lowers energy by at least $1/(LD)$ by (14) **provided $p$ bounds the combined absolute charge**, as we require here. If removing one from the negative group costs at most $1/(2LD)$, transfer it and separate the groups. Otherwise (14) confines both original states at cost $\le2s^{-10}$. Separate their centers by $4s$, take independent uniform rotations, and use the antisymmetrized product. By the spherical mean formula applied twice the average cross energy is $q_1q_2/(4s)\le-1/(4s)$. This proves the claim in either case. The free-electron group falls in the transfer case.

### 6.2 Two nonempty neutral groups

Here $p$ need only bound each group separately. The gain is at least
$$
                    4/(L s^6).
 \tag{18}
$$
We give the quantitative argument because the dependence on diameter is important. Take normalized Dirichlet ground states in the radius-$s$ balls. Existence follows by compact embedding of $H^1_0$ into $L^2$ on a finite product of bounded balls, with the Coulomb form infinitesimally kinetic-bounded by Hardy's inequality. Let $V_{nn}$ denote nuclear repulsion in one group. We have
$$
 E_n^s\le V_{nn}+s^{-10},\qquad
 T+V\ge T-2p\sqrt{2nT}+V_{nn}\ge T/2-4p^3+V_{nn}
$$
in expectation by (14), sending electrons away for the first inequality, and Hardy and Cauchy–Schwarz for the second. Thus $T\le10p^3$.

Let $u=\sum_a z_a (x_a)_1$ be the first body-frame component of the charge dipole, and $f_0(u)=u/\sqrt{1+u^2}$. Then
$$
 \langle u f_0(u)\rangle\ge\langle f_0^2\rangle\ge 2^{-12}p^{-3}.
 \tag{19}
$$
In fact integrate by parts in the first component of one electron. The zero trace gives $\langle f_0'\rangle\le2\sqrt{20p^3}\langle f_0^2\rangle^{1/2}$. If $\langle f_0^2\rangle<1/2$, Jensen gives $\langle f_0'\rangle=\langle(1-f_0^2)^{3/2}\rangle>1/4$, proving (19). The other case is immediate.

Use independent Haar rotations $O,P$, center displacement $4s e_3$, corresponding cross interaction $U$, and
$$
 F=O_{31}P_{31} f_0(u)f_0(v)
$$
where $v$ is the second group's dipole component. Denote rotation average by an overbar. For any harmonic function $b$ on a neighborhood of the closed ball of radius $|x|$,
$$
 \int O_{31} b(Ox)dO=\frac{x_1}{3}\partial_3 b(0).
$$
Indeed for $x\ne0$ the conditional mean of $O e_1$ given $Ox$ is $x_1 Ox/|x|^2$, and the spherical first moment follows by the divergence theorem and the volume mean of the derivative. Zero is immediate. Apply this formula in both groups to the cross kernel $|4s e_3+y-x|^{-1}$, harmonic separately throughout both balls. Its mixed $x_3,y_3$ derivative at the two origins is $-2/(4s)^3$. With brackets now in the unperturbed product state this gives
$$
 \overline{\langle U\rangle}=0,\qquad
 \overline{\langle UF\rangle}=
 -\frac{2\langle u f_0(u)\rangle\langle v f_0(v)\rangle}{9(4s)^3}
 \le -w,\qquad w=2^{-34}p^{-6}s^{-3}.
$$
There is no multipole truncation.

Multiply the product by $1+tF$, $t=w/(4p^2)$. The multiplier is symmetric within each group, and the disjoint spatial supports allow full antisymmetrization with the same Rayleigh quotient. Subtract the sum of the Dirichlet eigenvalues times the squared norm. By testing the product eigenvalue equation against the squared multiplier times the product, the remaining numerator is exactly
$$
 \langle U(1+tF)^2\rangle+\tfrac12t^2\left\langle\sum_i|\nabla_i F|^2\right\rangle.
$$
We have $|U|\le2p^2/s$, $|F|\le1$, $\sum|\nabla_i F|^2\le2p$. The averaged numerator is at most $-2tw+4p^2t^2=-tw$, so some rotations give gain at least $tw/4=2^{-72}p^{-14}s^{-6}$ since the squared norm is at most 4. Subtracting $2s^{-10}$ still leaves (18), as $L\ge 2^{80}p^{14}$. In particular duplicating a fixed neutral group gives
$$
                    D_X(n)\ge 2/(L s^6).
 \tag{20}
$$

## 7. Bounds independent of nuclear diameter

Return to $E_K$ for the optimized neutral energy. Define
$$
 \beta_p=L_p^{-10p},\qquad
 \gamma_1=1,\qquad
 \gamma_p=L_p^{-50p}\gamma_{\lfloor p/2\rfloor}^{\,6}\quad(p\ge2).
$$
We claim
$$
 \begin{aligned}
 D(k,n)+D(k',n')&\ge\beta_p
   &&(q>0,\ q'<0,\ Z(k+k')+n+n'\le p),\\
 D(k,Zk)&\ge\gamma_p
   &&(1\le k,\ 2Zk\le p).
 \end{aligned}
 \tag{21}
$$
In the first line the two systems can be independently optimized. Both bounds hold for every separating slope in (4). The quantitative distinction between the two lines will be useful.

### 7.1 Splitting at an empty interval of length scales

For one configuration, or two separately, put edges between nuclei at distance at most $t$ **within** their system. Start at $t=A\ge1$, and increase $t$ by factors $L^6$. For some $t=A L^{6j}$, $0\le j\le p-1$, the partition into connected components is the same at $t$ and $L^6 t$. There are fewer than $p$ possible component decreases. Each group fits in a radius $D=pt$ about one of its nuclei, and distinct groups of the same system have mutual distance greater than $S=L^6 t$.

For clarity, at such a split the sum of the fixed-system deficits is at least the minimum, over all electron allocations respecting the separate original counts, of the sum of the fixed-group deficits and free-electron deficits, minus
$$
                              100p^2/S.
 \tag{22}
$$
For each group take the cosine cutoff from §5 as a function of distance to its **nuclear set**, with transition from $S/8$ to $S/4$. These supports are disjoint within a system. Complete the sum of squares with the corresponding exterior sine, equal to 1 away from all supports. The distance functions are 1-Lipschitz. The IMS error is at most $8\pi^2 p/S^2$. Every attraction to a nucleus outside the assigned group costs at most $8Z/S$ per electron and nucleus, including electrons sent to the exterior. Drop the intergroup repulsions and exterior kinetic energy. The sector lower bound follows by antisymmetry within assigned groups, even for entangled states, and the affine terms sum exactly. This proves (22). With no nuclei one may put all electrons directly at infinity in the comparison.

Whenever a sector contains charges of both signs, §6.1 bounds its total deficit below by $1/(16L^2pt)$. A negative exterior count can be split into single free electrons. The error (22) leaves at least $1/(32L^2pt)$, since $L^4\ge3200p^3$. For the first line of (21) both signs must occur in every sector, by the **separate** count constraints, including when one of the original systems contains no nuclei. Take $A=1$. Since $t\le L^{6(p-1)}$, the remaining bound exceeds $\beta_p$. Take independent infima.

### 7.2 Neutral induction

For a nonempty neutral system use $A=\gamma_{\lfloor p/2\rfloor}^{-1}$. The assertion at $p=1$ is vacuous. If there is just one nuclear group, use (20) directly on the original system, without (22). It gives at least
$$
 2L^{-13}p^{-6}t^{-6}\ge L^{-50p}A^{-6}.
$$
If there are several groups, any sector with both signs has the bound $1/(32L^2pt)\ge L^{-50p}A^{-6}$ after the error. Otherwise all are neutral and there are no exterior electrons. One nonempty group has absolute charge sum at most $\lfloor p/2\rfloor$, hence its deficit alone is at least $1/A$ by induction. The error (22) leaves $1/(2A)$ or more. These comparisons use $t\le A L^{6(p-1)}$ and $L\ge2^{80}p^{14}$. This proves (21) and the strict lower bound of (1).

For the rate it suffices that for an absolute $C_1$,
$$
 \beta_p\ge\exp[-C_1 p^2\log(2p)],\qquad
 \gamma_p\ge\exp[-C_1 p^3].
 \tag{23}
$$
Indeed $h_p\le p$ for integers $p\ge2$ by $2p\le2^p$. In the logarithm of the neutral recursion the previous cubic bound contributes at most $6/8$ of the next one. For example $C_1=2^{25}$ suffices for both.

### 7.3 Attainment

For completeness the same arguments give finite neutral minimizers. For fixed nuclei the first line of (14) and (17) imply tightness of every neutral electronic minimizing sequence in position space. In fact $P_{\rm loss}$ has limsup at most $4n/(g r^2)$ for each sufficiently large $r$. Bounded kinetic energy, local Rellich compactness and tightness give strong $L^2$ compactness along a subsequence. Hardy and Cauchy–Schwarz give continuity of the Coulomb expectations under this convergence with bounded kinetic energy, and the kinetic form is lower semicontinuous.

For a nuclear minimizing sequence, (3) excludes collision at fixed $K$. Pass to a subsequence on which each pair distance stays bounded or tends to infinity. Bounded distance defines equivalence classes. If there are several, their diameters are uniformly bounded and the minimum interclass distance tends to infinity. Apply the splitting proof (22) with $S$ tending to infinity below this distance. In each allocation, either a positive and a negative group (possibly a free electron) can be combined by §6.1, or two nonempty neutral groups by §6.2. The gain over the sum of allocated energies is bounded below uniformly in the sequence by a positive constant, since $p,D$ can be fixed. Remaining groups can be sent apart. This contradicts approach to $E_K$. Thus after translation the nuclei are precompact. Continuity of $E_X(n)$ at distinct positions follows by testing near-minimizers with uniformly bounded kinetic energy in both directions. For example truncate each attractive kernel at height $1/\epsilon$, incurring at most $4\epsilon\int|\nabla_i\psi|^2$ per unit charge by Hardy, then use uniform continuity of the truncated kernel. This proves attainment.

## 8. Counting neighbors

Fix a configuration as in (2), using a ground state or approximating to excess at most $2/R$. Choose $\alpha=1/R$ and use (12). Let $P$ be a large integer, and let $1\le m\le\sqrt P$. Write $p'=Zk+n$ for each localized type. We show that the integrated measure of types with $1\le k\le m$ is small.

* The measure of $p'>P$ is at most $2ZK/P$, since $\int_* p'=2ZK$. Its absolute charge integral is at most $CK/\sqrt P$ by (12).
* Among $p'\le P$, call a charged type costly if $D(k,n)\ge\beta_{2P}/2$. The measure of these types is at most $CK/(R\beta_{2P})$, and their absolute charge integral is at most $CPK/(R\beta_{2P})$.
* All other charged types with $p'\le P$ must have the **same sign**, if there are any, by (21). Their absolute charge integral is bounded by the sum of the two preceding charge bounds, by $\int_*q=0$. Their measure is no larger, since nonzero charges are integers.
* Every neutral type with $1\le k\le m$ has deficit at least $\gamma_{2Zm}$ by (21). Its class has total measure at most $CK/(R\gamma_{2Zm})$.

In particular
$$
 \frac1K\int_* k\,\mathbf{1}_{1\le k\le m}
 \le C m\left[P^{-1/2}+\frac{P}{R\beta_{2P}}
                       +\frac{1}{R\gamma_{2Zm}}\right].
 \tag{24}
$$
No uniform gap for an individual charged type was inferred from neutrality.

The left side controls the desired fraction. Restrict diameters to $R/4\le s\le R/2$, a set of fixed positive probability by the scaled law (5). If nucleus $i$ is kept, every kept nucleus is within $s+2\le R$ of it. Thus $M_i(R)\le m$ ensures $k\le m$ on its inclusion. Integrating its inclusion probability over translations gives one at each such diameter. Sum over $i$.

Take $P=\lfloor c_1\sqrt{\log R/\log\log R}\rfloor$ with $c_1>0$ sufficiently small. By (23), for all sufficiently large $R$, $\beta_{2P}\ge R^{-1/2}$ and $\gamma_{2Zm}\ge R^{-1/2}$ for $m\le\sqrt P$, since $m^3\le P^{3/2}$. Thus (24) proves (2) for these $m$. For larger $m$ enlarge the constant and use the trivial bound of one. Equation (1) gives the claimed range for minimizers.

### Qualitative argument using only strict binding

For this alternative, assume only the classical finite neutral binding conclusion $E_{2k}<2E_k$ for every $k\ge1$, as follows from [§2.2, equation (12) of the survey](https://doi.org/10.5802/crphys.249) by separating two copies. Then $D(k,Zk)>0$. Nor can two fixed types of opposite charge both have zero deficit. Otherwise take $|q'|$ copies of the positive type and $q$ copies of the negative one. Subadditivity would give a nonempty neutral type of zero deficit. Thus for fixed $P,m$ one can use in (24) the strictly positive minimum of $D+D'$ over opposite pairs of sizes $p',p''\le P$, and the strictly positive minimum of $D(k,Zk)$ for $1\le k\le m$, in place of the explicit gaps. At each fixed large $R$, (12) applies eventually along a sequence with $\delta\to0$. Take the limsup along that sequence, then $R\to\infty$, finally $P\to\infty$ with $m$ fixed. The limiting upper bound on the small-count probability is zero. This suffices for infinitude and hence recurrence in §9.

## 9. Passage to rooted configurations

Let $\xi_i=\sum_j\delta_{X_j-X_i}$ denote a counting measure, and sample $i$ uniformly. Assume $\delta\to0$. Equation (3) gives $\sum d_j^{-1}\le CK$ for the sequence after dropping finitely many terms.

For fixed $R\ge1$ partition space into half-open cubes of side $R$, with counts $n_C$. Applying (13) to each cube and including singletons gives $\sum n_C^{4/3}\le C(1+R)K$. A radius-$R$ ball about a root in a cube only meets a bounded number of neighboring cubes, for instance use the $5^3$ block about that cube. If $b_C$ is the total count of the block, then $\sum b_C^{4/3}\le C(1+R)K$ by bounded overlap. Hence
$$
 \Pr\{M_i(R)>u\}\le C(1+R)u^{-1/3}
 \tag{25}
$$
by summing $n_C\le b_C$ over blocks with $b_C>u$. Bounds on all integer balls with summable exceptional probabilities give tightness by the diagonal compactness criterion for locally finite counting measures (temporarily allowing multiplicities).

Every limit has a point at zero, by testing on the compact singleton. For simplicity, at most $CK\epsilon$ nuclei have $d_j<\epsilon$. The probability that such a nucleus is within $R$ of the root is at most
$$
 C(1+2R)u^{-1/3}+C u\epsilon.
$$
Indeed discard roots with $M_i(2R)>u$ by (25). A bad nucleus seen by any remaining root has at most $u$ nuclei within $R$ of itself. The event of two points counting multiplicity in the open radius-$R$ ball at mutual distance less than $\epsilon$ is open for vague convergence of counting measures, by testing on smaller open neighborhoods. The bound passes to the limit by Portmanteau. Send $\epsilon$ to zero and then $u$ to infinity, and exhaust space to prove simplicity.

For fixed large $R$, the event of at most $m$ points in the **closed** radius-$R$ ball is open for these integer measures. Equation (2) eventually applies at this $R$, so it bounds the limiting probability too. Sending $R\to\infty$ proves infinitude. For the growth statement apply (2) at $R_j=\exp(2^j)$ with $m_j=\lceil(\log R_{j+1})^b\rceil$. The resulting series converges for $b<1/4$. Borel–Cantelli and monotonicity give the assertion, simultaneously by a countable set of exponents approaching $1/4$.

### Recurrence

Write $\theta_x\xi=\xi-x$ for recentering. For every nonnegative Borel test $F(\xi,x)$, the limiting law satisfies
$$
 \mathbb E\sum_{x\in\xi}F(\xi,x)=
 \mathbb E\sum_{x\in\xi}F(\theta_x\xi,-x).
 \tag{26}
$$
In each finite system this just interchanges the ordered pair of nuclei. To justify passage without any first-moment assumption on the rooted counts, take any nonnegative continuous compactly supported spatial cutoff $\phi$ and bounded continuous $f(\xi,x)$. Use
$$
 F(\xi,x)=\frac{\phi(x) f(\xi,x)}
 {1+\xi(\psi)+(\theta_x\xi)(\psi)}
$$
with $\psi\ge0$ continuous of compact support and at least 1 on both the support of $\phi$ and its reflection. Here $\xi(\psi)$ denotes integration. The denominator is invariant under interchanging the pair. Both sums are bounded by $\|\phi\|_\infty\|f\|_\infty$ and continuous by joint continuity of translation and vague convergence on compactly supported tests (the integrands converge uniformly on the fixed compact spatial support). Hence the two finite weighted measures agree on bounded continuous tests and thus on all Borel sets. Cancel the positive denominator by monotone truncation and take cutoffs increasing to one to obtain (26).

For a member $U$ of a countable base for the vague topology, mark all points $x$ for which $\theta_x\xi\in U$. If their number is finite and positive, send mass one from the root divided equally among these marks, and otherwise send zero. This defines a nonnegative Borel $F$ giving the amount sent to $x$. The left side of (26) is the probability of finitely many but at least one mark. The received mass on the right is either zero or infinite because the configuration is infinite and the marking rule is independent of the initial root. Since the left side is finite the right side must vanish. Almost surely every basic neighborhood of the root configuration therefore occurs at infinitely many points, and local finiteness gives returns at arbitrarily large distances. Shrinking neighborhoods prove the stated recurrence.

Finally choose a configuration in the support of a limiting law with the almost sure properties. Every open neighborhood has positive limiting probability, so a diagonal choice of actual roots from a subsequence converges to it. For simple locally finite limits this is ordinary matching on each bounded ball whose boundary misses the limit, by isolating points in disjoint small balls. No rotations are needed for this conclusion.

## 10. Exact boundary

This rules out finite rooted limits at typical nuclei even for sequences with vanishing excess energy per nucleus. The quantitative lower count grows very slowly. The translation vectors in the recurrence statement can change with the required tolerance and window. These conclusions allow zero spatial density and absence of exact translation symmetry. PC-586 still requires the selection of an actual periodic limit with three independent translations for some $Z$. Neither that selection nor its impossibility follows here. The separate exact-arithmetic script checks specified identities and estimates in this argument. The infinite-dimensional inequalities, compactness and variational constructions require mathematical review.
