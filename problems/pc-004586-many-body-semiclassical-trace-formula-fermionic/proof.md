# A two-body fermionic scatterer with a controlled first encounter correction

**PC-004586 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

One itinerant fermion repeatedly traverses a layer that mixes the occupations of $N$ fermionic dimers. Between traversals, pair interactions give the $D=2^N$ configurations phases controlled by only $N(N+1)/2$ parameters. We construct a deterministic, time-independent Hamiltonian, derive a periodic-ray trace formula with a uniform error, and prove that its energy-averaged form factor in a smooth bin of unit area about $m$ is

$$
                 2m/D-2m^2/D^2+O(D^{-7/3})
                 \qquad(9\le m\le \sqrt N/5,\ m\in\mathbb Z).
$$

The unit is the limiting return time. The principal difficulty is that two-body phase matching permits pairs of histories with different multisets of configurations. A rigidity argument isolates the only potentially dangerous families of such pairs. Each carries a cubic sign cancellation. Among permutations, a rank-two calculation and an encounter multiplicity correction give the two terms above. The result concerns a ray-splitting classical limit, short scaled times and a specified smoothing. It leaves the smooth fermionic mean-field encounter problem open.

## 1. Model, observable and theorem

### 1.1 A static sector with pair interactions

Use spinless fermions on the one-particle space

$$
 \mathcal{H}_1=L^2([0,1/2])\oplus\bigoplus_{i=1}^N \mathbb C^2_i .
$$

Work in the joint number sector with one particle in the interval and one in each dimer. In the exterior product, fixing the order of these summands identifies the sector unitarily with $L^2([0,1/2],\mathbb C^D)$. Its channel $x\in\{0,1\}^N$ specifies the occupied orbital in every dimer. Each dimer bilinear acts in its own slot since the two fermionic signs from the preceding slots cancel. Put

$$
 F_1=2^{-1/2}\begin{pmatrix}1&1\\1&-1\end{pmatrix},\qquad
 A=\pi\sum_i (I-F_1)_i/2,\qquad
 F=e^{-iA}=F_1^{\otimes N},\qquad F_{xy}=D^{-1/2}(-1)^{x\cdot y}.
$$

The matrices in the sum are multiples of commuting projections. List the $p=N(N+1)/2$ functions $f_j(x)$ as $x_i$ in order, followed by $x_i x_l$, $i<l$, in lexicographic order. Set $b=N+1$ and

$$
      V(x)=p^{-1}\sum_{j=1}^p (1+b^{-j}) f_j(x).
      \tag{1}
$$

Write $V$ also for the resulting diagonal matrix. The small offsets in (1) implement a finite separation bound.

For $B$ large let $h=B^{-6}$, $a=B^{-3}$, and impose Neumann conditions at both endpoints on

$$
 H_{N,B}=-h^2\partial_s^2 I + 2 B^{-4} V
               + B^{-3}{\mathbf{1}}_{[0,a]}(s) A.                  \tag{2}
$$

Here $V$ acts throughout the interval. On Fock space $x_i$ is the number operator of orbital 1 in dimer $i$, and $A$ is the sum of the corresponding one-particle bilinears. The last term is their product with the second quantization of the interval indicator on the mobile summand. Thus (2) uses at most two-body operators throughout. In particular the mobile particle controls hopping in each dimer and the dimers interact directly. All summand numbers commute with the Hamiltonian. Complex conjugation is time reversal with square $+1$. There is no free choice of a mixing matrix at a boundary.

There is no residual constant channel decomposition. Indeed (1) separates distinct words of length one by the radix argument in §3.2. A channel matrix commuting with the long-segment potential must be diagonal. Commutation with $A$ then makes its entries equal along every single-bit flip since each flip has nonzero amplitude in $A$. The binary cube is connected.

In the chosen sector the real bounded matrix potential is nonnegative. The operator is self-adjoint with compact resolvent on the Neumann $H^2$ domain. Indeed the free cosine basis gives a self-adjoint operator with compact resolvent, and at imaginary spectral parameter of magnitude larger than the potential norm the perturbed resolvent follows by a norm-convergent geometric series in the potential times the free resolvent. Surjectivity at both imaginary signs gives self-adjointness. Eigenfunctions and their first derivatives match continuously across $a$.

### 1.2 Bulk statistic

Use the spectral coordinate $k=\sqrt E/h$, the integrated free density coordinate up to a constant. Write $k_j=\sqrt{E_j}/h$, counting multiplicity. Set

$$
 I_B=[B^6,B^6+B^5],\quad W=B^5,\qquad
 d\nu(k)=\sum_j\delta_{k_j}(dk)-\frac{D}{2\pi}\,dk .
$$

This samples an interior window of energy near 1 of shrinking relative width. In this coordinate the smooth leading level density is $D/(2\pi)$, so $T_H=D$. In particular the time $T$ dual to $k$ is measured in units of the limiting round trip. We justify the density below.

Fix a real even smooth function $\chi$ supported in $(-3/4,3/4)$, with $\chi(0)=1$ and $\int\chi=1$. For example convolve the unit box on $[-1/2,1/2]$ with an even nonnegative smooth kernel of integral one supported in $[-1/8,1/8]$. Define

$$
 K_{N,B}(m)=\frac{2\pi}{DW}
 \int_{\mathbb R}\chi(T-m)
 \left|\int_{I_B}e^{-iTk}\,d\nu(k)\right|^2dT .              \tag{3}
$$

The divisor $DW/(2\pi)$ is the leading number of levels in $I_B$. Since each level's self-pair contributes $\int_{\mathbb R}\chi(T-m)\,dT=1$, the self-pairs alone in the uncentered sum therefore have asymptotic weight one. We use the actual spectrum in (3), with no average over Hamiltonians.

**Theorem.** For $B\ge C_0(N+1)^2$ with a sufficiently large absolute $C_0$ and integers $9\le m\le N$, put $L=\binom m2$, $J=m!\binom m4$ and

$$
 \mathcal E_{N,m}=
 \left[m!(1+L/2)(1+\tbinom L2)\right]D^{-2}
 +(2^{2m^2+1}+J+J^2+Jm!)(3/8)^N .
 \tag{4}
$$

Then

$$
 \begin{aligned}
 \left|K_{N,B}(m)-\frac{2m}{D}+\frac{2m^2}{D^2}\right|
 &\le \frac{\mathcal E_{N,m}}{D}\\
 &\quad + O_\chi\!\left(
 \frac{D(1+m)(N+1)^2 +D^{m-1}p b^p}{B}\right).
 \end{aligned}                                                   \tag{5}
$$

The constants are uniform in $N,m,B$. One explicit joint limit is

$$
             B=b^{2p} D^{N+5},\qquad 9\le m\le\sqrt N/5 .
             \tag{6}
$$

The last error in (5) is then $o(D^{-3})$, $2^{2m^2}\le D^{2/25}$, and $\log_2(m!)=O(\sqrt N\log N)=o(N)$. Since $\log_2(8/3)>4/3+2/25$, (5) gives the abstract's bound. Taking $B\to\infty$ first also works. The large scale in (6) ensures deterministic phase separation. No claim of optimality is made.

The bulk orthogonal benchmark in this normalization is $2\tau-\tau\log(1+2\tau)$ for $0<\tau<1$ [3, Eq. (1)]. At $\tau=m/D$ its first two terms are those in (5). For an identical smoothing of the benchmark they are $2m/D-2(m^2+\int u^2\chi(u)\,du)/D^2$, up to $O((m+1)^3/D^3)$ by Taylor expansion. Thus for ordinary nonnegative bins the match to the smoothed benchmark through $o((m/D)^2)$ is for $m\to\infty$ in (6). For fixed $m$ the formula gives the mass at the central harmonic. One may also annul the second moment by adding a multiple of the difference of two even unit-mass smooth bumps supported away from zero inside the bin with different second moments. That signed test preserves the height and area. We make no pointwise continuum assertion between harmonics.

## 2. Classical returns and a trace formula with error

### 2.1 Two reflecting segments

In the long segment the classical channels are the occupation configurations. A ray goes to the right mirror, returns to the thin layer, and emerges in a channel $y$ from $x$ with limiting intensity $|F_{yx}|^2=1/D$. We derive this scattering law below. The classical return dynamics is a full shift on $D$ symbols with the uniform product measure. Equivalently, for a deterministic symbolic realization use

$$
 (u,v)\longmapsto (Du-j,(v+j)/D),\qquad j=\lfloor Du\rfloor
$$

on the unit square with its digit coding. The two-sided symbol space avoids endpoint ambiguities. The shift preserves the product measure and is mixing since cylinders become independent at disjoint times and finite-coordinate functions approximate square-integrable functions. It has block entropy $m\log D$ for $m$ returns. Each length-$m$ word repeated forever is a marked periodic ray with period dividing $m$. The square map realizes the itineraries only. Physically we use ray splitting, with a stochastic classical scattering law. Constant roof time gives a clock harmonic structure and the suspended flow is not mixing in continuous time.

Fix a center $k\in I_B$ and let $\kappa=k+v$, $|v|\le B+10$. Multiplication of the eigenvalue equation by $B^{12}$ gives the two constant matrix potentials

$$
 C_l=2B^8V+B^9 A,\qquad C_r=2B^8V,\qquad
 \ell_l=a,\quad \ell_r=1/2-a .
$$

For each side use outward distance from the interface into that segment. In a real orthogonal eigenbasis of $C_s$, for eigenvalue $c$ put $q=\sqrt{\kappa^2-c}$, $r=q/\kappa$. All modes are open since $\|V\|\le2$, $\|A\|\le\pi N$. At the interface express the value and outward derivative as $u+w,i\kappa(u-w)$. A solution satisfying Neumann at the far end has data proportional to $(\cos(q\ell_s),q\sin(q\ell_s))$. Thus the return $w=R_s u$ has eigenvalue

$$
     \frac{\cos(q\ell_s)+ir\sin(q\ell_s)}
          {\cos(q\ell_s)-ir\sin(q\ell_s)} .                       \tag{7}
$$

This expression is regular even at zeros of the cosine. Matching the two sides identifies the incoming wave on either side with the outgoing wave from the other. Hence $\kappa$ is a spectral point exactly when $U(\kappa)=R_l R_r$ has eigenvalue 1, with multiplicity equal to its eigenspace dimension. This follows from the bijection of matching data and solutions. Each $R_s$ is unitary.

Uniformly on this window,

$$
 \begin{aligned}
 M(k)&=e^{ik} F\exp(-iB^8 V/k),\\
 \|U(k)-M(k)\|&\le C(N+1)^2/B,\\
 \|-i U(\kappa)^* U'(\kappa)-I\|&\le C(N+1)B^{-3}.
 \end{aligned} \tag{8}
$$

Indeed (7) differs from $\exp(2iq\ell_s)$ by $O(c/\kappa^2)$ since $r$ is bounded away from zero. Expand the comparison phase using
$2q\ell_s=2\kappa\ell_s-\ell_s c/\kappa+O(\ell_s c^2/\kappa^3)$.
The phase remainder is $O((N+1)^2 B^{-3})$ on the left and $O(B^{-2})$ on the right. At $k$ the left linear phase shift is $-B^6 A/k-2B^5 V/k=-A+O((N+1)/B)$, and the right shift is $-B^8 V/k+O(1/B)$. For Hermitian matrices the norm change of their unitary exponentials is at most the norm change of the exponents, by differentiating the product along a straight interpolation. This also handles noncommutativity on the left. The scalar phase derivative in (7) is

$$
 \frac{2\ell_s+2r'\sin(q\ell_s)\cos(q\ell_s)}
 {\cos^2(q\ell_s)+r^2\sin^2(q\ell_s)},\qquad
 r'=\frac{c}{q\kappa^2},
$$

since $q'r=1$. Its difference from $2\ell_s$ is bounded by $C(\ell_s |c|/\kappa^2+|c|/\kappa^3)$. Add the two logarithmic derivatives with unitary conjugation to obtain (8).

To check the physical channel interpretation, use amplitudes $u_q,w_q$ on the right with derivative $iQ_r(u_q-w_q)$, where $Q_r=(\kappa^2 I-C_r)^{1/2}$ is diagonal. Set $D_\pm=(I\pm Q_r/\kappa)/2$. The reference amplitudes in (7) on the right are $u=D_+u_q+D_-w_q$, $w=D_-u_q+D_+w_q$. Imposing $u=R_l w$ gives the actual left reflection seen from the right,

$$
 u_q=(D_+-R_lD_-)^{-1}(R_lD_+-D_-)w_q.
$$

Since $D_-=O(B^{-4})$, the inverse exists by a geometric series and the reflection differs from $R_l$ by $O(B^{-4})$ in norm. Flux normalization by conjugation with $(Q_r/\kappa)^{1/2}$ changes this by at most the same order. The scalar factor $e^{2ika}$ in $R_l$ has no effect on intensities. Thus the outgoing probability vector for any incident channel converges in total variation to the uniform vector, since the sum of the absolute differences of squared moduli of two unit vectors is bounded by twice their Euclidean distance. Indeed reference unitarity gives $0=\kappa(\|u\|^2-\|w\|^2)=u_q^*Q_ru_q-w_q^*Q_rw_q$, so the flux-normalized vectors have equal norms. This is the splitting rule for individual rays. Interference between different histories is retained in the trace.

The large action $k$ comes from the mobile coordinate, and a subleading but growing action $B^8 V/k$ resolves dimer interactions. No orbital has a large occupation.

### 2.2 Controlling the zeros at degeneracies

We record the elementary finite-dimensional phase argument used here. If $U(v)$ is a smooth unitary path with
$c_0 I\le -i U^*U'\le c_1 I$, continuous lifted phases may be followed with every secant slope in $[c_0,c_1]$. Locally cut the circle away from the spectrum and sort the phases. The Hermitian phase matrix obtained by that branch of the logarithm is smooth (use a contour enclosing the eigenvalues inside the branch). Its ordered eigenvalues are locally Lipschitz by the variational characterization of Hermitian eigenvalues. At a differentiability point the slope of any branch in a cluster is a Rayleigh quotient of the compressed derivative. Indeed take a converging subsequence of normalized eigenvectors at displaced parameters and project the differentiated difference equation onto the old eigenspace. For a phase matrix $P$, the compression of $P'$ equals that of $-iU^*U'$, by differentiating $U=e^{iP}$ on the eigenspace. Integrating the slope bounds and joining local lists at common endpoints proves the assertion, including crossings.

If $e^{i\theta_j}$ are the eigenvalues of $M(k)$, the phases at $U(k)$ can be matched within $O((N+1)^2/B)$ by applying the same argument along $M(k)\exp(itP)$, $0\le t\le1$, where $P$ is a smallest-angle Hermitian logarithm in the convention $e^{iP}=M(k)^*U(k)$. Its norm is at most $(\pi/2)\|U(k)-M(k)\|$. By (8) the slopes are positive and close to one for the actual path. Consequently the levels relative to $k$ match the comb

$$
                v_{jn}=2\pi n-\theta_j,\qquad n\in\mathbb Z
                \tag{9}
$$

within $C\epsilon$, $\epsilon=(N+1)^2/B$, in $|v|\le B$, allowing partners in a buffer of width $C\epsilon$ beyond the ends. Indeed each lifted phase differs from $\theta_j+v$ by $O(\epsilon+(N+1)|v|B^{-3})$, and each crossing of $2\pi n$ is unique on that lift. The argument also bounds the level count on any unit interval in the window by $CD$. Integrating the slope bounds along $I_B$ gives $DW/(2\pi)+O(D+DW(N+1)B^{-3})$ levels by counting crossings. This verifies the bulk normalization.

### 2.3 Periodic solutions in the density

Let $\nu_k$ be the centered measure in the relative coordinate $v$, and $\nu_k^0=\sum_{jn}\delta_{v_{jn}}-D\,dv/(2\pi)$. For $g\in C_c^1$ supported in $[-B/2,B/2]$, the pairing with their difference is bounded by

$$
 CD\epsilon\sum_{l\in\mathbb Z}\sup_{[l-2,l+2]}|g'| .
 \tag{10}
$$

That is, (10) bounds $\left|\int g\,d(\nu_k-\nu_k^0)\right|$. This follows by the preceding matching and the unit-interval count (take $B/(N+1)^2$ larger than a fixed constant). For smooth compact tests the oscillatory trace formula is therefore

$$
 \begin{aligned}
 d\nu_k^0(v)&=\frac{dv}{2\pi}\sum_{m\ne0} e^{imv}
                                  \operatorname{tr} M(k)^m,\\
 \operatorname{tr} M(k)^m
 &=D^{-m/2}\sum_{X=(x_1,\ldots,x_m)}
 (-1)^{\sum_s x_s\cdot x_{s+1}}
 \exp\!\left(imk-i\frac{B^8}{k}\sum_s V(x_s)\right),
 \quad m>0,\quad x_{m+1}=x_1 .
 \end{aligned} \tag{11}
$$

The first identity is the Fourier series of the periodized test function paired with (9), with the constant removed. The second is matrix multiplication. Negative harmonics are conjugates. The marked words give primitive repetitions their actual number of distinct starts. The action, the reflection signs, and the square roots of the return probabilities all enter (11). To express the result per unit energy one pushes forward the measure by $E=h^2(k+v)^2$, equivalently multiplying the density in wave number by $1/(2h\sqrt E)$ and substituting $\sqrt E/h$. The estimate is for tests in the indicated unfolded window.

## 3. From the measured spectrum to an exact matching rule

### 3.1 Localizing the two-point function

A pointwise substitution of approximate levels into a long Fourier sum could lose the precision of the first correction. Instead put

$$
 A_m(z)=\int\chi(T-m)e^{-iTz}\,dT .
$$

For any integer $q_0>0$, integration by parts gives bounds $C_{\chi,q_0}(1+|z|)^{-q_0}$ for $|A_m|$, and the same times $1+m$ for $|A_m'|$. Take $\eta$ to be the convolution of ${\mathbf{1}}_{[-\pi,\pi]}/(2\pi)$ with a smooth nonnegative even probability density supported on $[-1,1]$. In particular $\int\eta(v)e^{inv}\,dv={\mathbf{1}}_{n=0}$ for integer $n$.

Expanding (3) gives the kernel $A_m(y-x)$ in the two spectral coordinates. Insert $\int_{I_B}\eta(x-k)\,dk$ in this double integral. Only bounded strips near the ends in $x$ are affected. Their contribution before multiplication by $2\pi/(DW)$ is $O_\chi(D^2)$ by the unit-interval count for the total variation and the summable decay of $A_m$. With $v=x-k,\ w=y-k$, one can then use the local integral

$$
 \int \eta(v) A_m(w-v)\,d\nu_k(v)\,d\nu_k(w)                 \tag{12}
$$

at each $k$, initially with $|w|\le B/2$ and a smooth cutoff equal to one on $|w|\le B/3$ of uniformly bounded derivative. Specifically, dropping the original tails costs $O_\chi(WD^2 B^{-3})$ before normalization by summing the decay with $q_0\ge 5$. Reinstating points beyond either edge of $I_B$ in this local integral costs $O_\chi(D^2)$ after integrating in $k$, since the omitted tail at distance $d$ from an edge is $O_\chi(D^2(1+d)^{-3})$. The bounds apply on both sides of each endpoint by (8).

Replace both measures by $\nu_k^0$ in (12). Per center the error is $O_\chi(D^2(1+m)\epsilon)$ by (10) first in $w$, then in $v$, using compact support in $v$ and summable bounds in $w$ also for the differentiated kernel. Removing the cutoff for the comb costs $O_\chi(D^2 B^{-3})$. In the $w$ integral (11) gives exactly

$$
       \sum_{n\ne0}\chi(n-m)e^{inv}\operatorname{tr} M(k)^n
       = e^{imv}\operatorname{tr} M(k)^m .
$$

This identity also follows by periodizing the rapidly decreasing kernel and using Fourier inversion. The remaining $v$-integral against $\eta(v)\,d\nu_k^0(v)$ selects harmonic $-m$ with the $1/(2\pi)$ prefactor from (11), yielding $\frac{1}{2\pi}\operatorname{tr}M(k)^m\operatorname{tr}M(k)^{-m}=\frac{1}{2\pi}|\operatorname{tr}M(k)^m|^2$. Multiplying by the normalization prefactor $2\pi/(DW)$ from (3) cancels the $1/(2\pi)$ factor, giving

$$
 K_{N,B}(m)=\frac1{DW}\int_{I_B}|\operatorname{tr}M(k)^m|^2\,dk
               +O_\chi(D(1+m)\epsilon).                          \tag{13}
$$

This step uses the support and height of the time bin. The answer is independent of its precise profile to the stated accuracy.

### 3.2 Dephasing with only quadratic occupation data

View $X$ as an $N\times m$ binary matrix with columns $x_s$. Let

$$
 Q(z)=\sum_{s=1}^m z_s z_{s+1}\pmod2,\qquad
 \sigma(X)=(-1)^{\sum_{i=1}^N Q(X_{i,*})}.
$$

The difference $d_j=\sum_s [f_j(x_s)-f_j(y_s)]$ is integral with $|d_j|\le m<b$. If $\sum_j(1+b^{-j})d_j=0$, multiplication by $b^p$ and reduction modulo $b$ forces $d_p=0$. Division and repetition force every $d_j=0$. Consequently

$$
 \Delta=\sum_s[V(x_s)-V(y_s)] =0
          \quad\Longleftrightarrow\quad XX^{\mathsf T}=YY^{\mathsf T}
          \quad\text{over the integers},                         \tag{14}
$$

and otherwise $|\Delta|\ge b^{-p}/p$. The diagonal entries count the one-body occupations. For $\Delta\ne0$ the phase $-B^8\Delta/k$ has monotone derivative of absolute value at least $|\Delta|/(4B^4)$ on $I_B$. One integration by parts, bounding the variation of the reciprocal derivative by its maximum, bounds the normalized integral by $12/(B|\Delta|)$. In (13) there are $D^{2m}$ pairs with weight $D^{-m}$ inside the trace square. Thus the second error in (5) follows, and the remaining problem is purely discrete:

$$
 S_{N,m}=D^{-m}\!\sum_{XX^{\mathsf T}=YY^{\mathsf T}}\!
                  \sigma(X)\sigma(Y),\qquad
 K_{N,B}(m)=\frac{S_{N,m}}D+
 O_\chi\!\left(\frac{D(1+m)(N+1)^2+D^{m-1}p b^p}{B}\right).
 \tag{15}
$$

**A separate finite-dimensional consequence.** Let $U=F\operatorname{diag}(\exp(-i\sum_j \phi_j f_j(x)))$ with independent uniform coefficient angles. Exactly $S_{N,m}=\mathbb E|\operatorname{tr}U^m|^2$ by integration of each character, for every $m$. This gives the same estimate (4) on the unnormalized trace square also for a kicked fermionic dimer model. For this ensemble the mean trace has modulus $D^{-m/2}$ since only the all-zero word has zero counts. Subtracting its square is immaterial at the accuracy of (22). The independence here concerns $p$ coefficients. The $D$ phase entries themselves satisfy many identities. An additional common uniform angle, if desired, makes the trace mean zero without changing its squared modulus.

## 4. The extra pairs allowed by two-body interactions

Let $S^{\rm perm}_{N,m}$ use only pairs where $Y$ is obtained by permuting the columns of $X$, counting each pair once. We prove

$$
 |S_{N,m}-S^{\rm perm}_{N,m}|
 \le (2^{2m^2+1}+J+J^2+Jm!)(3/8)^N,\qquad m\ge9 .
 \tag{16}
$$

The small first factor per row in this bound is crucial. An unsigned estimate that merely bounds all exceptions by order $2^{-N}$ would affect the desired coefficient.

### 4.1 Orthogonal maps on part of the cube

Turn each binary row $z$ into $u={\mathbf{1}}-2z\in\{\pm1\}^m$, regarded as a column vector in this section. Equality (14) states that the two lists of sign vectors have the same real Gram matrix even after appending ${\mathbf{1}}$ to each list. This follows by expanding the dot products and using the diagonal entries of (14), and the converse follows by reversing the expansion. Thus there exists an orthogonal map $O$ fixing ${\mathbf{1}}$ and taking each left sign row to its mate. Indeed linear relations have zero squared norm on both sides, so the induced map of spans is well defined and isometric. Complete orthonormal bases to extend it.

It suffices to use at most $2^{2m^2+1}$ maps. Start with ${\mathbf{1}}$, choose an ordered list of at most $m$ pairs of cube vectors specifying a spanning basis together with it, and fix one extension for each consistent list. The count is bounded by $\sum_{j=0}^m 2^{2mj}$. The extension reproduces all rows of the pair that supplied the list. This avoids any assumption of full rank.

For a fixed $O$ let $P(O)=\Pr[Ou\in\{\pm1\}^m]$ for a uniform sign vector. The normalized number of pairs it covers is $P(O)^N$, since $D^m=2^{mN}$. We claim that if $P(O)>3/8$, either $O$ is a permutation or it has the form

$$
 O=\Pi R_H,\qquad R_H|_H=\tfrac12{\mathbf{1}}_4{\mathbf{1}}_4^{\mathsf T}-I_4,
 \qquad R_H|_{H^c}=I,\qquad |H|=4,                              \tag{17}
$$

with $\Pi$ a permutation. Here $R_H$ is block diagonal.

In a nonsingleton row of $O$, first suppose two nonzero coefficients have different magnitudes. Fix the remaining signs. No adjacent vertices of the two-sign square can both give an output sign since the output change has magnitude strictly between 0 and 2. Two successes must be opposite vertices, and their outputs differ by the unequal-magnitude assumption. Thus the remaining sum must be zero and the two magnitudes must sum to 1. In the latter case at least one other coefficient is nonzero by the unit norm. Conditioning on all but one such remaining sign shows that the zero sum has probability at most $1/2$. So the row succeeds with probability at most $(1+1/2)/4=3/8$.

If the $s$ nonzero magnitudes in a row are equal, they are $1/\sqrt s$, so $s$ must be a square to have any success. The success fraction is $2^{1-s}\binom{s}{(s-\sqrt s)/2}$. For $s=9,16$ it is respectively $168/512$ and $16016/65536$. For $s\ge25$ it is at most $2\binom{18}{9}2^{-18}<3/8$, since the maximal atom of a sum of fair signs cannot increase upon convolution with another sign. This leaves $s=1,4$. A singleton is positive and a four-entry row has three positive halves and one negative half since $O{\mathbf{1}}={\mathbf{1}}$. A four-entry row succeeds exactly for even sign parity on its support. Two distinct such supports impose two independent binary equations, giving probability $1/4$. Thus all four-entry rows have the same support. Orthogonality forces all its four columns to be occupied only by these rows and their minus positions to be distinct, proving (17).

### 4.2 Cancellation for the four-coordinate exceptions

For a fixed exceptional map, one row succeeds with probability $1/2$. Conditioned on success, its input is uniform on the even-parity four-block times the unrestricted outside cube. This accounts for potentially order $D^{-1}$ in $S_{N,m}$. In bits, $R_H$ keeps a constant four-block fixed and complements every weight-two block. Use three free bits $u_1,u_2,u_3$ with fourth bit their sum modulo two. Each block bit changes by addition of

$$
 c(u)=u_1+u_2+u_3+u_1u_2+u_1u_3+u_2u_3\quad\text{in }\mathbb F_2
$$

as is seen by checking weights 0 through 3 of the free triple.

The sign on a matched row is $(-1)^{Q(z)+Q(z')}$, where $z'$ includes $\Pi$. In the cycle giving $Q(z')$, pulled back by $\Pi$, some outside vertex has just one neighbor in $H$. Indeed $m-4>4$, so among the at most four gaps outside $H$ at least one has length at least two. At its first vertex the coefficient of that outside bit contains the quadratic part of $c$ exactly once. No such cubic term arises in $Q(z)$. All terms have degree at most three since $c^2=c$ on bits. Thus the polynomial is nonconstant of degree three. For a nonzero multilinear binary polynomial of degree $d$, the fraction of ones is at least $2^{-d}$. Fix the bits outside any monomial of maximal degree. Its coefficient stays one so the sum modulo two on the free subcube is one. Applying this to the sign exponent and its complement bounds the absolute conditional sign mean by $3/4$. With the success probability included the $N$-row signed contribution is at most $(3/8)^N$.

The per-map bound is attained. Take $H=\{1,2,3,4\}$ and let $\Pi$ reverse that consecutive block. Put $d=z_1+z_4$ modulo two. The sign exponent on successful rows is

$$
 (c+d)(z_m+z_5)+c(d+1).
$$

The first term comes from the edges leaving the block, the second from its three internal edges. Averaging over the two exterior bits gives one when $c=d$ and zero otherwise. Of the eight even blocks, the two constant ones and four weight-two blocks satisfy $c=d$. The unconditional signed mass is therefore $3/8$.

For completeness, two distinct maps in (17), or one such map and a permutation, can agree only on a proper linear subspace. Given success of the first map, a proper subspace has conditional probability at most $3/4$. Take a nonzero linear functional vanishing on it. If any outside coefficient is nonzero, condition on the other coordinates for a bound $1/2$. Otherwise the eight even sign vectors on four sites consist of the two signs of four mutually orthogonal vectors (the all-ones vector and the three balanced vectors with first sign positive). At most three of those directions can lie in the kernel. The unconditional overlap is therefore at most $3/8$ per row.

Sum the signed exceptional contributions over the at most $J$ distinct maps. Removing permutation pairs costs at most $Jm!(3/8)^N$, and correcting repeated coverage costs at most $J^2(3/8)^N$ by pairwise overlaps. Any uncovered nonpermutation pairs lie in the small-probability part of the finite list of extensions and cost at most $2^{2m^2+1}(3/8)^N$ in absolute value. This proves (16). In particular the two-body constraint cannot just be replaced by permutation matching without a cancellation estimate.

## 5. Permutation pairs and reconnection counts

All cycles below are undirected Hamilton cycles on the **time labels** $1,\ldots,m$. Let $C$ be their natural cyclic order. For cycle $C'$ put

$$
 P_{C'}(z)=\sum_{ij\in C\triangle C'} z_i z_j\pmod2,\quad
 Z_{C'}(X)=\prod_{r=1}^N(-1)^{P_{C'}(X_{r,*})}.
$$

Treat $X$ as uniform. Let $n_x$ be its column multiplicities, $h_X=\prod_x n_x!$, and $R_X=\sum_{i<j}{\mathbf{1}}_{x_i=x_j}$. Each distinct $Y$ in the column orbit occurs $h_X$ times among the permutations, while each labeled cycle occurs $2m$ times from starts and orientations. Exactly

$$
 S^{\rm perm}_{N,m}=2m\sum_{C'}\mathbb E[Z_{C'}(X)/h_X].     \tag{18}
$$

When $R_X=0,1$, $1/h_X=1-R_X/2$. For distinct unordered pairs of labels the two equalities have joint probability $D^{-2}$, even when they share an index. A union bound therefore gives

$$
  \mathbb E\left|1/h_X-1+R_X/2\right|
             \le (1+L/2)\binom L2 D^{-2}.                      \tag{19}
$$

### 5.1 Unrestricted averages

For a binary polynomial $P$ of degree at most two with zero constant term, define its polar matrix $G$ by
$P(z+w)+P(z)+P(w)=z^{\mathsf T}Gw$. If the rank is $r$, its absolute sign mean on uniform bits is zero or $2^{-r/2}$. Square the mean, substitute the second argument $z+w$, and sum first over $z$. This gives $2^{-r}$ times the sign mean of $P$ on $\ker G$, where $P$ is linear. The matrix is alternating, of even rank, as follows by splitting off two vectors with pairing 1 and passing to their orthogonal complement until the remaining pairing vanishes. This proof applies also after a linear identification of variables.

Here $G$ is the adjacency matrix of the symmetric difference. Rank zero means $C'=C$. Rank at least four contributes at most $D^{-2}$ per cycle by independence of the $N$ rows. For rank two, factor the pairing through its two-dimensional symplectic quotient. Each vertex is labeled by the image of its basis vector in $\mathbb F_2^2$. The zero label is isolated and two nonzero labels pair to 1 exactly when distinct. Thus the active graph is complete bipartite or complete tripartite, allowing empty classes to be dropped. Color the removed edges red and the added ones blue. At each active vertex the red and blue degrees agree and are either one or two.

In the bipartite case the two class sizes must each be 2 or 4. The $4,4$ case would already exhaust the red cycle on eight vertices, impossible for $m\ge9$. With three positive sizes, each pair sum must be 2 or 4. Up to order the possibilities are $1,1,1$, $1,1,3$, $2,2,2$. The first two have odd total edge counts, the last exhausts the red cycle on six vertices. This leaves precisely the following reconnections.

* **Two-edge reconnection, $K_{2,2}$.** The red edges are disjoint. Removing any two disjoint cycle edges leaves two paths. Exactly one of the two new matchings joins them into a single cycle. The other closes each path separately, possibly with a duplicate edge. There are $m(m-3)/2$ choices.
* **Exchange of two visits, $K_{2,4}$.** The two degree-four vertices each lose both neighbors, and their neighbor sets are disjoint and avoid the two vertices. They have cyclic distance at least three. The added edges exchange their neighbor sets, exactly the cycle obtained by swapping these labels. Conversely every such pair works, giving $m(m-5)/2$ choices.

For either graph $P_{C'}$ is the product of the parities on its two parts. Those are independent fair bits, giving a positive mean $1/2$. Consequently

$$
 \left|\sum_{C'}\mathbb E Z_{C'}-1-\frac{m(m-4)}D\right|
       \le \frac{m!}{2m}D^{-2}.                                 \tag{20}
$$

### 5.2 One repeated configuration

Condition on $x_i=x_j$ and identify $z_i=z_j$ in $P_{C'}$. If the resulting polynomial is nonzero its absolute sign mean is at most $1/2$ (zero for a nonzero linear form), hence the conditional average of $Z_{C'}$ is at most $1/D$ in modulus. The cost of conditioning is another $1/D$.

We count the cycles giving the zero polynomial. The edges with both endpoints outside $\{i,j\}$ must agree individually since each has its own monomial. Conversely agreement there suffices. Each outside vertex has the same number of incident edges to the pair in either cycle by degree two. Whether $ij$ occurs is then determined by the total residual degree at the pair, so its linear monomial after identification also cancels.

Deleting $i,j$ leaves a single path if they are adjacent. Its endpoints can be attached to $i,j$ in two ways, with edge $ij$. Otherwise there are two paths and each must connect the two deleted vertices to recover a single cycle. A nonsingleton path has two orientations and a singleton has one. At distance two exactly one path is a singleton. Thus there are two cycles at distance one or two and four at every greater distance. There are $m$ pairs at each of the first two distances. The total identity count is $4L-4m=2m(m-3)$, giving

$$
 \left|\sum_{C'}\mathbb E[R_X Z_{C'}]-\frac{2m(m-3)}{D}\right|
       \le \frac{m!}{2m}L D^{-2}.                               \tag{21}
$$

These paths are the two loops at an encounter in configuration space. In particular short loops cannot be assigned the generic multiplicity.

Substituting (19)–(21) into (18) gives the main terms

$$
  2m\left[1+\frac{m(m-4)-m(m-3)}{D}\right]
                   = 2m-\frac{2m^2}{D}.                         \tag{22}
$$

The error is bounded by $m!(1+L/2)(1+\binom L2)D^{-2}$. With (16) and (15) this proves (5).

To check the diagonal interpretation separately, count distinct partners obtained only by time shift or reversal. Each contributes with positive sign. The count is $2m$ unless a nonidentity dihedral symmetry fixes the word. A nontrivial shift has at most $m/2$ cycles and a reflection at most $\lfloor m/2\rfloor+1$ cycles. Their union has probability at most $2m D^{1-\lceil m/2\rceil}$ by assigning one letter to each cycle. Hence the actual diagonal contribution to $S_{N,m}$ differs from $2m$ by at most $4m^2 D^{1-\lceil m/2\rceil}$. The order $1/D$ term in (22) is genuinely off diagonal. Its negative sign results from subtracting duplicate partners in the unrestricted reconnections.

## 6. Scope and relation to the literature

The [problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-004586/) asks for classical periodic solutions and encounter correlations for interacting fermions. The reviews [1] describe the many-body program, with the fermionic challenge explicit in the 2026 outlook. A commuting-variable Fock propagator is constructed in [2]. Here the small parameter instead enters through an itinerant channel. The other $N$ fermions remain Pauli-limited at every step. Their joint trajectory, interaction action and interference signs are essential in (11)–(22). Fixing one fermion per dimer also gives a spin representation, a restriction on the family considered.

The graph approach [3] already identifies the orthogonal correction from orbit pairs under length assumptions. Work on kicked fermions [4] and the two leading orders for kicked systems [5] uses a random-phase approximation. Rigorous leading results also exist for a different self-dual spin model [6]. For the closest comparison, [7, Eq. (17), §IV and Appendix A] treats the random-phase model of a kicked spin chain and discusses justifying the phase approximation. In fact $F_1=P\exp(-i\pi X/4)P$, with $X$ the bit flip and $P=\operatorname{diag}(1,i)$. Under the trace the two copies of the diagonal factor on adjacent steps combine into a shift of the one-site angles. Thus the finite-dimensional consequence above is at a specific transverse kick of that type. The reconnection mechanism and target coefficients have these antecedents.

The specific advance here is the controlled replacement **with error below the first correction** in (16) for actual quadratic occupation phases, together with (13)–(15) realizing that sum in a deterministic static two-body spectrum. The $D$ actions cannot be rationally independent. To see why extra pairs occur, observe that the two lists $000,011,101,110$ and $111,100,010,001$ have equal one- and two-site counts. The finite-dimensional consequence of (15) separates the combinatorial issue from the choice of a mobile coordinate.

The construction resolves a restricted scattering regime. It needs a shrinking interaction layer, long-range dimer couplings, scale separation, and averaging over many levels. The classical chaos proved here is that of the ray itineraries. There is no derivation of a smooth deterministic flow on a fermionic mean-field phase space, no result for fixed positive $m/D$, and no proof of full random-matrix universality. These qualifications motivate the partial-result designation.

### Sources

1. [Semiclassical roots of universality in many-body quantum chaos](https://arxiv.org/abs/2205.02867), especially the discussion of many-body interference, and [Quantum chaos in many-body systems of indistinguishable particles](https://arxiv.org/pdf/2604.12745#page=27), §4, Outlook.
2. [The semiclassical propagator in fermionic Fock space](https://arxiv.org/abs/1409.4196), construction with commuting variables.
3. [The Leading Off-Diagonal Correction to the Form Factor of Large Graphs](https://arxiv.org/pdf/nlin/0107056), Eq. (1) for the benchmark, pp. 1–2 for the graph and length hypotheses.
4. [Random matrix spectral form factor in kicked interacting fermionic chains](https://doi.org/10.1103/PhysRevE.102.060202), abstract and random-phase assumption.
5. [Leading and beyond leading-order spectral form factor in chaotic quantum many-body systems across all Dyson symmetry classes](https://arxiv.org/pdf/2502.04152#page=3), discussion immediately after Eq. (13).
6. [Exact Spectral Form Factor in a Minimal Model of Many-Body Quantum Chaos](https://arxiv.org/abs/1805.00931), self-dual kicked chain and odd-time result.
7. [Many-body quantum chaos: Analytic connection to random matrix theory](https://arxiv.org/pdf/1712.02665), pp. 4, 6–8 on phase averaging, its justification and the diagrams for the first correction.

The source comparisons identify the benchmark and background. All estimates on the proposed Hamiltonian and its orbit sum were derived above.
