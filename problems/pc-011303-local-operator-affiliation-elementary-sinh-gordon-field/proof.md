# From crossed sinh–Gordon form factors to a local closed operator

[Physics Commons PC-11303](https://openrsi.foundation/openrsi-physics/commons/p/PC-011303/) · Full Solution claim

**Contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and strategy

**Theorem.** Let $\mu>0$, $0<B<2$, and let $\mathcal A$ be the scalar factorizing wedge net of [BC15, §2.4] with

$$
 \alpha=\pi B/2,\qquad s=\sin\alpha,\qquad
 S(z)=\frac{\sinh z-is}{\sinh z+is}.
$$

Take any double cone $O$ and any complex compactly supported Gevrey function $g$ of finite order $\sigma>1$ with support in $O$. Use the elementary odd form factors in §2 with the crossing and disconnected terms in §3. On the union $\mathcal D_b$ of the bounded-energy spectral subspaces the resulting form is represented by a unique operator with that domain. It is closable. Its closure $T_g$ is affiliated with $\mathcal A(O)$. For real $g$ the initial operator is symmetric. No assertion of essential self-adjointness or common invariant domain for products of the $T_g$ is needed.

In particular the theorem concerns the prescribed bootstrap field in the scattering representation. It does not identify that net with a separate construction by functional integration.

Here is the quantitative result behind the theorem. Write $f_{m,n}$ for a crossed coefficient with the factorials left outside. Use $\omega(t)=(1+t)^\delta-1$, $\delta=1/\sigma$. The norm $\|\cdot\|^\omega_{m\times n}$ is the mean of the two $L^2$ operator norms obtained by damping on just one side, as in (8) below. For each fixed $n$ there exist $c_n,C_n>0$ such that

$$
 \|f_{m,n}\|^\omega_{m\times n}+\|f_{n,m}\|^\omega_{n\times m}
 \le C_n \exp\!\left(-\frac{c_n m^2}{\log^3(m+2)}\right)
 \qquad(m\ge0).                                                    \tag{1}
$$

Both boundary nodes required by the double-cone theorem satisfy this estimate. There is no uniformity assumption in $n$.

Three steps matter for the boundary problem.

1. A binary label in each summand of the form factor determines which crossing pairs have poles. Flip the labels on one side. There are then two Schur Pfaffians. Expand **only along the fixed side**, leaving a full product on all but at most $n$ particles of the large side.
2. For that remaining product a positive truncation of a logarithmic potential gives a uniform pointwise loss of order $m^2/(1+R)^3$ in the logarithm on a rapidity box of radius $R$. The smearing and a single energy weight control its complement. The extracted poles are tensor products of one-variable singular integrals.
3. For each finite-particle input in a weighted core the output has all exponential moments of particle number. Both components of its graph vector are therefore entire vectors of each complementary wedge field. This allows exponentiation on the graph even with bounds that depend arbitrarily on the fixed particle number.

References in brackets are linked in §9. The public result for PC-4055 is discussed there. No convergence theorem for correlation functions is assumed. Unless marked absolute, constants in bounds may depend on the fixed model parameters and smearing, and can change between occurrences.

## 2. Formula, conventions and bootstrap checks

Use $p(z)=\mu(\cosh z,\sinh z)$, the Minkowski pairing of signature $(+,-)$ and $\widetilde g(q)=\int g(x)e^{iq\cdot x}\,d^2x$. Let $b=B/4=\alpha/(2\pi)$, $\hat b=1/2-b$. Denote the minimal factor by $F$, normalized at real infinity. The elementary formula is [K, (2.23), (2.28), (2.31), (2.34)–(2.36)] differentiated in the exponential parameter at zero, equivalently [KS, (2.28), (2.30), (2.32)]. We reverse the order of the conventional vacuum arguments and use $d\theta$ in place of $d\theta/(2\pi)$, thus absorbing $(2\pi)^{-1/2}$ per leg. Explicitly, put

$$
 W_d(z)=F(z)\left(1-\frac{is d}{\sinh z}\right),\quad
 d\in\{-1,0,1\},\qquad
 c=\frac{-i}{\sqrt{2\pi s F(i\pi)}} .
$$

With $a$ a fixed real field normalization, define

$$
 U_k(\zeta)=ia\,c^k\!
 \sum_{\ell\in\{0,1\}^k}(-1)^{\sum_j\ell_j}
 \left(\sum_j(-1)^{\ell_j}\right)
 \prod_{i<j}W_{\ell_j-\ell_i}(\zeta_j-\zeta_i),\qquad
 G_k(\zeta)=\widetilde g\left(\sum_j p(\zeta_j)\right)U_k(\zeta).        \tag{2}
$$

Here $U_0=0$ and $U_1=2ia c$. The normalization $a$ can be chosen as $2\pi b$ divided by the Lagrangian coupling in [KS, (2.30)]. In particular, $a\ne0$ gives the nonzero elementary field. The relative normalization between sectors is fixed by the choice of rapidity measure in [K, (1.2), (2.15)]. We verify the $2\pi$ in it directly by the residue.

### 2.1. A Fourier representation and the minimal factor

To fix all signs and constants, take $\widehat h(\lambda)=\int e^{-i\lambda x}h(x)\,dx$ with inverse measure $d\lambda/(2\pi)$. Define

$$
 D(x)=\tfrac12\log\left(1+s^2/\sinh^2 x\right),\qquad
 \widehat H(\lambda)=\frac{\widehat D(\lambda)}{2\cosh^2(\pi\lambda/2)} .
$$

$H$ here denotes a scalar function, and we use $H_{\rm phys}$ for the Hamiltonian. Factoring $|\sinh(x+i\alpha)/\sinh x|$ gives

$$
 D(x)=\sum_{j\ge1}\frac{1-\cos(2j\alpha)}{j}e^{-2j|x|},\quad
 \widehat D(\lambda)=4\sum_{j\ge1}\frac{1-\cos(2j\alpha)}{4j^2+\lambda^2}
 =\frac{2\pi\sinh(\alpha\lambda/2)\sinh((\pi-\alpha)\lambda/2)}
 {\lambda\sinh(\pi\lambda/2)} .                                      \tag{3}
$$

The series for $D$ is valid off zero and in $L^1$, by the summability of the integrals. The last equality follows by expanding $\cosh(\lambda(\pi/2-u))$ on $0\le u\le\pi$ with period $\pi$. Its coefficient of $e^{2iju}$ is $2\lambda\sinh(\pi\lambda/2)/(\pi(\lambda^2+4j^2))$ by integration, and one subtracts its values at $0,\alpha$. Values at $\lambda=0$ are taken by continuity.

The inverse transform $H(z)$ is even, real on the real axis and bounded with all derivatives on closed substrips of $|\Im z|<\pi$. Indeed $\widehat D\le 4$ by (3). Substituting (3) in the inverse transform shows that

$$
 F(z)=\exp[-H(z-i\pi)]\quad (0<\Im z<2\pi)                            \tag{4}
$$

is precisely the integral in [K, (2.23)] after the variable change $x=\pi\lambda$. In particular $F(i\pi)>0$ and $F(2\pi i-z)=F(z)$.

For completeness we prove the shift identity

$$
 F(z)F(z+i\pi)=\frac{\sinh z}{\sinh z+is}.                             \tag{5}
$$

On $z=x+i\pi/2$, the Fourier transform in $x$ of $H(z-i\pi)+H(z)$ is $\widehat D(\lambda)/\cosh(\pi\lambda/2)$. This equals the transform of $\log(1+s/\cosh x)$. Indeed for $0<v<\pi$,

$$
 \int_{\mathbb R}\frac{e^{-i\lambda x}\,dx}{\cosh x+\cos v}
 =\frac{2\pi\sinh(v\lambda)}{\sin v\,\sinh(\pi\lambda)} .
$$

Integrate over the rectangle of height $2\pi i$ with poles at $i(\pi\pm v)$, whose derivatives of the denominator are $\mp i\sin v$. The vertical sides vanish at infinity, giving the formula for $\lambda\ne0$, then use continuity. Apply it to $\cos u/(\cosh x+\sin u)$ with $v=\pi/2-u$ and integrate $u$ from zero to $\min(\alpha,\pi-\alpha)$, using the limit at $v=0$. This gives $2\pi[\cosh(\pi\lambda/2)-\cosh((\pi/2-\alpha)\lambda)]/(\lambda\sinh(\pi\lambda))$, as required. Equation (5) follows on the line and by analyticity on $0<\Im z<\pi$.

Iterating (5) gives meromorphic continuation to the plane. Comparing at $z,-z$ and using the reflection identity gives $F(z)=S(z)F(-z)$. Near the real axis use $F(z)=e^{H(z)}\sinh z/(\sinh z+is)$. Thus $F$ has a simple zero at zero and each $W_d$ is regular there. The $W_d$ are bounded on $0\le\Im z\le\pi$ away from a neighborhood of $i\pi$, where only $d\ne0$ gives a pole, simple. These statements follow from (4) away from the lower edge and the last expression near that edge. On both edge lines, after removal of the indicated poles, the smooth factors used below have uniformly bounded derivatives of every fixed order. One can use Cauchy estimates in a narrow strip, chosen with width less than $\min(\alpha,\pi-\alpha)/2$, and the exponential asymptotics of $\sinh$ at either real infinity.

### 2.2. Exchange, periodicity, residues and oddness

In the language of [BC15, Definition 5.3], (FD1) now holds because all ordered differences lie in the open strip of height $\pi$. The rational part after extracting $\prod_{i<j}F(\zeta_j-\zeta_i)$ is symmetric by relabeling the bits, and $2\pi i$-periodic in every argument. Hence exchange of adjacent arguments gives the multiplier $S(\zeta_{j+1}-\zeta_j)$ for expressing the original in terms of the exchanged function. Also incrementing the last argument by $2\pi i$ has the effect of moving its original value to the front, by reflection of $F$. The smearing factor respects both identities. For an arbitrary slot $j$, move the shifted argument to the last position, cycle to the front, then exchange back to position $j$. This gives $G_k(\zeta+2\pi i e_j)=G_k(\zeta)\prod_{i\ne j}S(\zeta_i-\zeta_j)$ with $e_j$ the coordinate vector. These are (FD2) and (FD3).

Take the residue with respect to $\zeta_2-\zeta_1$ at $i\pi$. Only $(\ell_1,\ell_2)=(0,1),(1,0)$ contribute. The sign from these two bits is $-1$, their contribution to the inner sum of signs is zero, and the pair residue is $is(\ell_2-\ell_1)F(i\pi)$. For $j>2$, put $u=\zeta_j-\zeta_1$ and $h=\sinh u$. By (5) the two minimal factors multiply to $h/(h-is)$. The two rational factors multiply to $1-is/h$ for $(0,1)$ and $1+is/h$ for $(1,0)$, independently of $\ell_j$. The resulting spectator factors are $1$ and $S(-u)$ respectively. Since $-c^2 isF(i\pi)=i/(2\pi)$ and the two momenta cancel, we get

$$
 \operatorname{res}_{\zeta_2-\zeta_1=i\pi}G_k
 =-\frac{1}{2\pi i}
 \left(1-\prod_{j=3}^k S(\zeta_1-\zeta_j)\right)G_{k-2}(\zeta_3,\ldots,\zeta_k).
                                                                    \tag{6}
$$

For positions $l<r$, moving them to the first two places cancels paired exchanges past positions $j<l$ by $S(v+i\pi)=S(v)^{-1}$. The intervening positions supply $\prod_{l<j<r} S(\zeta_j-\zeta_l)$. Use the product in (6) over all spectators with $\zeta_1$ replaced by $\zeta_l$. This is (FD4), as $S(0)S(\pm i\pi)=1$. Residues are computed at generic points and extended as meromorphic identities.

To see parity directly, for even $k\ge2$ assume $U_{k-2}=0$. In the symmetric rational part in $X_j=e^{\zeta_j}$ the only possible denominators are products of $X_i\pm X_j$, each to power one. Symmetry excludes simple poles at equality. At opposite values the residue vanishes by the calculation above for $U$, since the extracted minimal product is generically finite and nonzero there. Every denominator factor therefore cancels. The homogeneous degree-zero polynomial left over is constant. On taking successively widely separated real rapidities, the rational pair factors tend to one, and the signed bit sum is zero for $k\ge2$ by summing a free bit. This proves the induction. In particular no assumption on a recursion for equal bits has entered the calculation.

## 3. Crossed coefficients and the locality criterion

Work on the $S$-symmetric Fock space over $L^2(\mathbb R,d\theta)$ of [BC15, §2]. The $j$-particle wave functions obey the same adjacent exchange rule as in §2.2. Let $z^\dagger,z$ be the creation and annihilation distributions there, and write $E(u)=\sum_j\cosh u_j$, so $H_{\rm phys}=\mu E$ on each sector. In the normal expansion, crossing means

$$
 \begin{split}
 f_{m,n}(\theta,\eta)&=G_{m+n}(\theta+i0,\eta+i\pi-i0),\\
 f^-_{m,n}(\theta,\eta)&=G_{m+n}(\theta-i\pi+i0,\eta-i0),\\
 A_g&=\sum_{m,n\ge0}\frac1{m!n!}
 \int f_{m,n}(\theta,\eta)
 z^\dagger(\theta_1)\cdots z^\dagger(\theta_m)
 z(\eta_1)\cdots z(\eta_n)\,d^m\theta\,d^n\eta .
 \end{split}                                                       \tag{7}
$$

The minus node is recorded for the reflected form. Approaches have strictly increasing imaginary parts within each block, and all differences of later minus earlier imaginary parts are less than $\pi$. Boundary values are first taken against compactly supported smooth tests. Normal ordering includes all spectators. For example, on sector $k$, $n$ annihilations evaluate the first $n$ slots in reverse order and leave $k-n$ untouched, then $m$ creations project onto the $S$-symmetric output. This supplies the disconnected contractions with precisely the exchange multipliers and the factorials in (7). Equivalently, (7) is the coefficient convention of [BC15, (2.30)–(2.34), (5.6)].

For real $g$ the adjoint coefficient is the same after interchanging blocks and reversing the order inside both. Indeed $F(-\bar z)=\overline{F(z)}$ by (4), and $W_d(-\bar z)=\overline{W_d(z)}$. Under reversal of the argument order also complement the reversed bits, keeping $d$ unchanged for the reversed pairs. The bit weight changes by $(-1)^{k+1}$, exactly the sign from conjugating $ia c^k$. Shift all reversed conjugate rapidities by $i\pi$ to interchange the nodes' two blocks and reverse the total momentum. Thus $A_g^*=A_{\bar g}$ as forms.

For a distribution kernel $f$ let $\|f\|_{m\times n}$ be the least bound on its pairing with $\bar\psi(\theta)\chi(\eta)$ for smooth compactly supported unit $L^2$ tests. Use

$$
 \|f\|^\omega_{m\times n}=
 \tfrac12\left(\|e^{-\omega(E(\theta))}f\|_{m\times n}
             +\|f e^{-\omega(E(\eta))}\|_{m\times n}\right).          \tag{8}
$$

The function $\omega$ of §1 is a smooth increasing subadditive analytic indicatrix. Subadditivity follows by concavity and $\omega(0)=0$, and $\int_0^\infty\omega(t)/(1+t^2)\,dt<\infty$. In [BC15, Definition 2.1] one may take the analytic extension function $2^{\delta/2}(1-iz)^\delta/\cos(\pi\delta/2)$ since $(1+|z|)/\sqrt2\le |1-iz|\le1+|z|$ in the closed upper half-plane and its argument before powering has modulus at most $\pi/2$.

Let $\mathcal D_\omega$ consist of finite-particle vectors in $\mathrm{dom}\,e^{\omega(H_{\rm phys}/\mu)}$. We use [BC15, Theorems 2.3 and 5.4(iii)], in the formulation of [BC19, §2 and Theorem 2.2]. In the present notation, besides (FD1)–(FD4) one needs

* (FD5) finiteness of (8) at both nodes for all $m,n$,
* (FD6) for $O_r=\{x:|x^0|+|x^1|<r\}$ and $\Im\zeta$ ordered in $(0,\pi)$ or $(-\pi,0)$,

$$
 |G_k(\zeta)|\le C_k d^{-k/2}
 \prod_j\exp\{\mu r|\Im\sinh\zeta_j|+C'_k\omega(\cosh\Re\zeta_j)\},
                                                                    \tag{9}
$$

where $d$ is the distance of the vector of imaginary parts to the boundary of its ordered simplex.

The conclusion is a form on $\mathcal D_\omega$ weakly commuting there with the complementary wedge generators, in the sense of [BC15, Definition 2.4]. The hypotheses on $S$ hold even at $s=1$, since $\Im\sinh z\ge0$ on the physical strip, so $|S|\le1$ there and the denominator never vanishes. The remaining identities are immediate from the formula for $S$. Sections 4–6 verify (9) and the stronger (1).

## 4. Separating the kinematic poles

We use the Schur Pfaffian identity [BC19, Lemma B.1]

$$
 P(z_I):=\prod_{i,j\in I,\ i<j}\tanh((z_j-z_i)/2)
 =\operatorname{Pf}\big[\tanh((z_j-z_i)/2)\big]_{i,j\in I}.             \tag{10}
$$

For odd size append a last dummy index with entries $1$ above it in its column. This follows also by sending the last rapidity to $+\infty$ in the even identity. For the even identity, clear the denominators $X_i+X_j$ with $X_i=e^{z_i}$. The alternating numerator must be a multiple of the Vandermonde by degree. The constant is one by taking large successive positive gaps and expanding the resulting Pfaffian of the matrix with all upper entries one along its first row. Empty products and Pfaffians equal one.

**A split into two blocks.** Choose an initial block $L$ and the remaining block $R$. Assign color $\ell_i$ to $i\in L$ and $1-\ell_i$ to $i\in R$. In each bit summand extract a factor (10) for **each** color from the product of $W$'s. The argument in (10) is the original complex rapidity. The remaining pair factors are

$$
 V_{ij}=\begin{cases}
 W_{\ell_j-\ell_i}(z)/\tanh(z/2)&\text{same color},\\
 W_{\ell_j-\ell_i}(z)&\text{different colors},
 \end{cases}\qquad z=\zeta_j-\zeta_i.                              \tag{11}
$$

Within a block, same color means equal bits, so the division at zero is regular. Different colors there give a regular $W_d$ at zero as well. Across blocks same color means unequal bits, so division cancels the pole at $i\pi$. Different colors across blocks have no pole at $i\pi$. In particular all $V_{ij}$ and their derivatives of every fixed order are uniformly bounded in a neighborhood of the two-block node, with the lower block at imaginary part zero and the upper at $\pi$, or both shifted by $-i\pi$.

**Simplex bound.** Suppose $g$ has support in $O_r$. For fixed $k\ge1$, shift the imaginary parts to $(0,\pi)$ if necessary by adding $\pi$ to each, solely to choose a split. The middle interval $[\pi/3,2\pi/3]$ contains a gap of length at least $\pi/(3(k+1))$ when partitioned by those imaginary parts which fall inside. Split the list at the midpoint of such a gap. Within either block the imaginary differences are at most $2\pi/3$. Across the blocks they are at least $\pi/(3(k+1))$. Thus (11) is bounded uniformly by a $k$-dependent constant throughout this configuration, by §2.1 and the cancellations just described. Empty blocks cause no problem.

In the two Pfaffians there are at most $\lfloor k/2\rfloor$ non-dummy factors per term in total. Each costs at most $C(1+1/d)$, since $\pi-\Im(\zeta_j-\zeta_i)\ge d$ and the only pole of $\tanh(z/2)$ on the closed difference strip is simple at $i\pi$. This bounds $U_k$ by $C_k d^{-\lfloor k/2\rfloor}$. Finally $|\Im\cosh z|\le|\Im\sinh z|$, so the support bound on $\widetilde g$ proves (9). The vacuum component $G_0$ vanishes.

**Boundary decomposition.** Now fix the split prescribed by (7) and write $x$ for the concatenated real coordinates $(\theta,\eta)$. Both nodes have the same rapidity differences. Write $M$ for the size of the larger block, $N$ for the smaller one (choose either in a tie), and $K=M+N$. In each Pfaffian, expand by a row of the smaller block until no such rows remain, counting only actual indices as rows of that block. A row can pair with a dummy, another small index, or a large index. The remaining Pfaffian on large indices, possibly with dummy, is again the product (10).

A term before taking the boundary, apart from its sign, scalar weight and smearing, is

$$
 \left(\prod_{\substack{i<j\\i,j\in I}} W_{\ell_j-\ell_i}(\zeta_j-\zeta_i)\right)
 \left(\prod_{\substack{i<j\\i\notin I\ \mathrm{or}\ j\notin I}} V_{ij}\right)
 \prod_{(i,j)\in P}\tanh((\zeta_j-\zeta_i)/2),
$$

where $I$ consists of the untouched large indices, and $P$ lists the extracted non-dummy pairs, ordered within each pair. The second product ranges over pairs having at least one endpoint outside $I$. Three properties of this formula will be used.

* There are at most $(K+1)^N$ terms per bit assignment. Each contains $l\le N$ disjoint crossing pairs, with boundary factors $\coth((x_j-x_i-i0)/2)$ for $i\in L,j\in R$. Other extracted pairs give smooth bounded $\tanh$ factors or constants.
* The unpaired large indices $I$ number $q=M-l$. Recombine (11) on $I$ with the remaining products (10). This restores **every** $W$ between indices in $I$.
* At most $2N$ real indices lie outside $I$. Thus there are at most $2NK$ pair factors (11) still separate, besides at most $N$ extracted smooth factors. Their product and any derivative in at most $N$ distinct coordinates cost at most $C_N^{K+1}(K+1)^{2N}$ by the product rule. None of the coordinates in the crossing pairs belongs to $I$.

These are identities of meromorphic functions before passage to the boundary. Locally the smooth coefficients converge with all derivatives, and the disjoint pole factors converge as tensor products in independent difference coordinates. For example $1/(u-i\epsilon)$ converges to $\mathrm{pv}(1/u)+i\pi\delta_0$ with uniformly bounded Fourier multipliers. The smooth remainder of $\coth(u/2)-2/u$ has no pole on the real line. This proves existence and independence of the boundary approaches, including at multiple coincidences. The decomposition avoids overlapping principal values.

## 5. A real-axis bound uniform in the bits

**Lemma.** For $q\ge1$, $|x_j|\le R$ and arbitrary bits,

$$
 \prod_{i<j\le q}|W_{\ell_j-\ell_i}(x_j-x_i)|
 \le \exp\left\{C q\log(q+2)-c_s\,q^2/(1+R)^3\right\},              \tag{12}
$$

where $C$ is absolute and $c_s>0$ depends only on the coupling. An empty set of indices costs one.

**Proof.** By (5) and (4), the pair log modulus is $H(x)-D(x)$ for equal bits and $H(x)$ for unequal bits. This remains true in the extended sense at zero. Let $D_J$ be the first $J$ terms of (3), a pointwise lower bound on $D$ with nonnegative, integrable Fourier transform. For the measures $\rho=\sum_i\delta_{x_i}$ and $\nu=\sum_i(-1)^{\ell_i}\delta_{x_i}$ abbreviate
$Q_L(\xi)=\iint L(x-y)\,d\xi(x)d\xi(y)$.
Since the equality indicator is $(1+(-1)^{\ell_i+\ell_j})/2$, the log product is bounded above by

$$
 \tfrac12 Q_{H-D_J/2}(\rho)-\tfrac14 Q_{D_J}(\nu)
       +\tfrac q2(D_J(0)-H(0)).                                    \tag{13}
$$

The second term is nonpositive by Fourier inversion, and $D_J(0)\le 2(1+\log J)$. No diagonal of the singular $D$ is used.

On all frequencies,

$$
 0\le\widehat D-\widehat D_J\le 2/J,\qquad
 \widehat H-\tfrac12\widehat D_J
 =-\tfrac12\tanh^2(\pi\lambda/2)\widehat D+
   \tfrac12(\widehat D-\widehat D_J).
$$

In particular $\widehat D\ge 8s^2/5$ on $[-1,1]$ from the first term, and $\tanh(\pi|\lambda|/2)\ge|\lambda|/2$ there by concavity. The symbol is at most
$-(s^2/5)\lambda^2{\mathbf{1}}_{|\lambda|\le1}+1/J$.
To make the **integrated** error small, apply this bound only up to $|\lambda|\le\sqrt J$, and beyond that use the upper bound $\widehat H\le 8e^{-\pi|\lambda|}$. The resulting positive error in $Q$ is at most

$$
 \frac{q^2}{2\pi}\left(\frac{2}{\sqrt J}+\frac{16}{\pi}e^{-\pi\sqrt J}\right)
 \le\frac{q^2}{2\pi\sqrt J}\left(2+\frac{16}{\pi^2}\right)
$$

since $|\widehat\rho|\le q$ and $e^u\ge u$ for $u>0$. Take $J=(q+1)^2$. On $|\lambda|\le(1+R)^{-1}$ we have $\Re\widehat\rho\ge q/2$ by $\cos t\ge1-t^2/2$. Thus

$$
 \int_{-1}^1\lambda^2|\widehat\rho(\lambda)|^2d\lambda
 \ge q^2/[6(1+R)^3].
$$

Inserting this in (13), the positive terms are bounded by $q(1+2\log(q+1))+q/3$, using $\pi>3$ and $H(0)>0$. This proves (12) with $C=4$ and $c_s=s^2/(120\pi)$. $\square$

The truncation in (13) is useful because the bound applies even when the two colors have coincident coordinates. Applying it after the pairing expansion avoids a separation cutoff at any crossing pole.

## 6. Kernel estimates

### 6.1. Singular integrals with smooth coefficients

We give a localized variant of [BC19, Lemma 5.3]. Suppose the pole coordinates are relabeled as $u_j$ on the output side and $v_j$ on the input side, $1\le j\le l$. Write $w(t)=(1+t^2)^{1/2}$. Suppose a smooth coefficient $h$ satisfies

$$
 L_h=\max_{J\subset\{1,\ldots,l\}}
 \sup_{x\in\mathbb R^K}\left|\left(\prod_{j\in J}\partial_{u_j}\right)h(x)\right|
                 \prod_{a=1}^K w(x_a)<\infty,                       \tag{14}
$$

where the weight product is inside the supremum and the derivative product means mixed differentiation. Then

$$
 \left\|h(x)\prod_{j=1}^l\coth((u_j-v_j\pm i0)/2)\right\|_{m\times n}
 \le C^{K+1} L_h.                                                  \tag{15}
$$

The signs may differ and reversing a difference is harmless.

To prove this, take an even smooth compact cutoff $\chi$ equal to one near zero, supported in $[-1,1]$. Split each factor into $2\chi(t)/(t\pm i0)$ and a bounded smooth remainder. The localized singular kernel acts by bounded convolution on $L^2$ by the principal-value Fourier multiplier and convolution with the integrable transform of $\chi$. For each set $P$ of localized factors, let $T_j$ on coefficients substitute $u_j=v_j$. Expand the identity on $h$ as $\prod_{j\in P}[T_j+(1-T_j)]$. If $J\subset P$ are the difference factors, the fundamental theorem of calculus writes their contribution as $\prod_{j\in J}(u_j-v_j)$ times an average of the mixed derivative in (14), evaluated along the corresponding segments and with the $P\setminus J$ coordinates substituted. This cancels those singular denominators distributionally. The factors $2\chi(u_j-v_j)/(u_j-v_j\pm i0)$ for $j\in P\setminus J$ are kept as convolution kernels. The coefficient remaining is independent of $u_j$ for $j\in P\setminus J$. It is bounded by $C^{K+1}L_h$ times the inverse weights on **all variables except both members of those remaining pairs**. Indeed for $J$ the segments have length at most one on cutoff support, and the omitted weights are at least one. Bounded remainders on other pairs do not affect independence. 

For each fixed value of the remaining paired input variables, the free output and free input variables therefore give a Hilbert–Schmidt operator of norm at most $C^{K+1}L_h$, by $\int w^{-2}=\pi$. Take the direct integral in those paired inputs, then apply the tensor product of the remaining bounded convolutions to produce the paired outputs. Summing at most $3^l$ terms establishes (15), also for empty blocks.

### 6.2. Decay from one-sided damping

For every fixed multi-index $\gamma$, compact Gevrey regularity gives

$$
 |\partial^\gamma \widetilde g(p)|\le C_\gamma e^{-a_\gamma |p|^\delta}
 \quad(p\in\mathbb R^2),\qquad a_\gamma>0 .
$$

Indeed multiplying by a fixed monomial preserves the Gevrey derivative bound $C A^j(j!)^\sigma$ on the compact support. Integrate by parts $j$ times along the largest momentum component and take $j$ the integer part of a sufficiently small multiple of $|p|^\delta$, using $j!\le j^j$.

Use $X=E(\theta)$, $Y=E(\eta)$, $T=X+Y$. At either node the total momentum is $\pm(p(\theta)-p(\eta))$, using sums within blocks. Multiply the smearing by $e^{-\omega(X)}$ or $e^{-\omega(Y)}$. Derivatives in at most $N$ distinct rapidities of this product satisfy

$$
 |\partial_J(\text{damped smearing})|
 \le C_N(1+T)^{d_N} e^{-a_N T^\delta}                              \tag{16}
$$

for constants $a_N>0,d_N\ge0$. In fact each differentiated momentum component costs at most $\mu T$ and positive-order derivatives of $\omega$ are bounded. The time component controls $\mu|X-Y|$, and $T\le |X-Y|+2X$ and $T\le |X-Y|+2Y$. This proves (16) including the case of an empty block.

### 6.3. Summing for fixed input or output number

Consider one term of §4 at either node, after including one damping factor, with $h$ its coefficient after extraction of the $l$ crossing factors. Derivatives in (14) never hit the restored product on $I$. Take $R=\max_i|x_i|$ for $K>0$, so $R\le\log(2T)$ and $\prod w(x_i)\le(1+R)^K$. By §§4–5 and (16), the weighted derivatives in (14) are bounded by

$$
 \exp\!\left\{C_N(K+1)\log(K+2)+K\log(1+R)
       -\frac{c_s q^2}{(1+R)^3}-a'_N T^\delta\right\}                \tag{17}
$$

with $a'_N>0$. This absorbs the fixed power of $1+T$, the bit weight and normalization. The constants may depend on the smearing, mass, coupling and normalization. The $R$-dependent positive term can be absorbed at cost $O_N((K+1)\log(K+2))$, retaining half the negative energy term. Indeed $\log(1+R)\le \log(2T)$ for $T\ge1$, and maximizing $K\log(2T)-a'_N T^\delta/2$ gives that cost.

For $M\ge 2N$ we have $q\ge M/2$ and $K\le 2M$. If $R\le (3/\delta)\log(M+2)$, the negative $q^2$ term dominates by at least a constant times $M^2/\log^3(M+2)$ in magnitude. Otherwise $T^\delta\ge 2^{-\delta}(M+2)^3$. Using (15), and summing over at most $2^K(K+1)^N$ terms, adds at most $O_N((K+1)\log(K+2))$ to the logarithmic bound. This is $o(M^2/\log^3(M+2))$ for fixed $N$. Each remaining finite case has finite (14) by (17). Thus (1) holds, also with $f^-$, proving (FD5). In particular the argument works for every fixed number of particles, irrespective of the choice of weighted side.

## 7. From the estimates to a closed graph

Write $\mathcal N$ for the particle number operator and $P_k$ for the sector projection. On sector $k$ the normal monomial in (7), including its factorials, has weighted-input bound for $n\le k$

$$
 \left\|\frac{z^{\dagger m}z^n(f_{m,n})}{m!n!}
           e^{-\omega(H_{\rm phys}/\mu)}P_k\right\|
 \le \frac{2\sqrt{k!(k-n+m)!}}{(k-n)!\,m!\,n!}\,
        \|f_{m,n}\|^\omega_{m\times n}.                             \tag{18}
$$

For $n>k$ it vanishes. Indeed, annihilation contributes $\sqrt{k!/(k-n)!}$, creation contributes $\sqrt{(k-n+m)!/(k-n)!}$ with an orthogonal projection. Use the input part of (8) on the $n$ active variables with identity on the spectators. The extra multiplier $e^{\omega(E_{\rm active})-\omega(E_{\rm total})}$ is a contraction. This proves (18) first on compact smooth tests, then by continuity, as in [BC19, (3.2)]. Reversal of variable order is unitary on the full $L^2$ spaces. The opposite part of (8) gives the corresponding statement for the adjoint form.

The output in (18) has number $k-n+m$. For each finite $k_0$ and $t\ge0$, multiply (18) by $e^{t(k-n+m)}$ and sum absolutely over $k\le k_0$, $n\le k$ and $m\ge0$. The factorials cost at worst $\exp(O_{k_0}((m+1)\log(m+2)))$, so (1) gives a finite sum. Therefore (7) defines an operator on $\mathcal D_\omega$ satisfying

$$
 \|e^{t\mathcal N}A_g\xi\|\le C_{k_0,t}\|e^{\omega(H_{\rm phys}/\mu)}\xi\|,
 \qquad \xi\in\mathcal D_\omega,\quad P_{\le k_0}\xi=\xi.             \tag{19}
$$

Convergence in the weighted output space follows by completeness, or by closedness of $e^{t\mathcal N}$. Its form adjoint is represented on the same dense domain by $A_{\bar g}$. Hence $A_g$ is closable. Restriction to $\mathcal D_b$ has the same closure $T_g$, since for any $\xi\in\mathcal D_\omega$ the spectral cutoffs $\mathbf{1}_{[0,L]}(H_{\rm phys})\xi$ converge in the input norm in (19), with unchanged number bound. The mass gap gives $\mathcal D_b\subset\mathcal D_\omega$. In particular arbitrary bounded-energy $L^2$ inputs are included. Matrix elements against the dense set $\mathcal D_b$ determine each output uniquely.

## 8. Affiliation by exponentiation on the graph

First take the standard double cone $O_r$. By §§2–6 and [BC15, Theorem 5.4(iii)] the form of $A_g$ is $\omega$-local. For clarity we show why this suffices with (19), without any simultaneous summability condition in $m,n$.

Let $L$ denote the self-adjoint closure of a real complementary wedge field in [BC15, (2.41)–(2.46)]. For the right bounding wedge use $z^\dagger(h^+)+z(h^-)$, with real $h\in\mathcal D^\omega$ supported in the opposite left wedge. For the left bounding wedge use the reflected version, with opposite support. Here $h^\pm(\theta)=(2\pi)^{-1}\widetilde h(\pm p(\theta))$, and $\mathcal D^\omega$ requires compact smooth $h$ with $e^{\omega(\cosh\theta)}h^\pm$ bounded and square integrable. The reflection is complex conjugation with reversed slots on Fock space, together with spacetime reflection of the real test. These fields preserve $\mathcal D_\omega$ on that domain by subadditivity, the usual sector bounds for creation and annihilation, and invariance of the weight under slot reversal. The theorem gives

$$
 \langle L\psi,A_g\xi\rangle=\langle\psi,A_g L\xi\rangle
       \qquad(\psi,\xi\in\mathcal D_\omega).                        \tag{20}
$$

For the reflected version this follows by adjoint and antiunitary conjugation of the corresponding form identity for $J A_g^* J$. The inner product is linear in the second variable.

Here are the required domain details. On vectors of particle number at most $k$, $L$ costs at most $C_L\sqrt{k+1}$ and increases the number bound by at most one. Thus

$$
 \|L^j P_k v\|\le C_L^j\sqrt{(k+j)!/k!}\,\|P_k v\|
 \le (\sqrt2 C_L)^j\sqrt{j!}\,2^{k/2}\|P_k v\|.                      \tag{21}
$$

Finite-particle vectors are analytic, and the symmetric field on $\mathcal D_\omega$ has self-adjoint closure by the analytic vector theorem. In particular $\mathcal D_\omega$ is a core for $L$. For $v\in\mathrm{dom}\,e^{\mathcal N}$ the sum of $2^{k/2}\|P_k v\|$ is finite by Cauchy–Schwarz. Applying (21) to partial sums and using closedness of the spectral powers $L^j$ shows that $v$ is an entire vector, with $\sum_j |t|^j\|L^jv\|/j!<\infty$ for all real $t$. The power series with coefficients $(it)^j/j!$ equals $e^{itL}v$ by the spectral theorem, for example by restricting first to bounded spectral intervals of $L$.

Equation (20) and the core property imply $A_g\xi\in\mathrm{dom}\,L$ and $LA_g\xi=A_g L\xi$. Since $L\mathcal D_\omega\subset\mathcal D_\omega$, iteration gives

$$
 (L^j\xi,L^j A_g\xi)=(L^j\xi,A_g L^j\xi)\in\mathrm{graph}(A_g)
 \qquad (\xi\in\mathcal D_\omega).
$$

Both entries at $j=0$ are entire vectors by (19) and (21). Sum the pairs with coefficients $(it)^j/j!$ in the Hilbert direct sum. Closedness of the graph of $T_g$ yields

$$
 (e^{itL}\xi,e^{itL}A_g\xi)\in\mathrm{graph}(T_g).
$$

By graph density and boundedness the same invariance holds on the whole graph. Both signs of $t$ occur, so the graph projection commutes with $e^{itL}\oplus e^{itL}$.

For either bounding wedge $W_*$ the relevant unitaries generate $\mathcal A(W_*)'$ by [BC15, (2.44)–(2.45)]. The entries of the graph projection therefore belong to both bounding wedge algebras, hence to their intersection $\mathcal A(O_r)$. For explicit polar data, its $(1,1)$ and $(2,1)$ entries are $(1+T_g^*T_g)^{-1}$ and $T_g(1+T_g^*T_g)^{-1}$ by the closed-graph projection formula (minimize $\|u-x\|^2+\|T_gu\|^2$ for projection of $(x,0)$). Borel functional calculus of the former recovers the spectral projections of $|T_g|$. The polar partial isometry of the latter is that of $T_g$, since $t/(1+t^2)$ is strictly positive for $t>0$ and zero at zero. This proves affiliation.

Finally every nondegenerate double cone in $1+1$ dimensions is a translate and proper boost of some $O_r$. Compact Gevrey regularity is preserved by the pullback. The differences in (2) are boost invariant, and the Fourier factor transforms with total momentum, so (7) is covariant under [BC15, (2.4)] on $\mathcal D_b$. Indeed translation phases cancel on untouched slots, and a boost translates all rapidities by the same real number. Every finite boost preserves $\mathcal D_b$ as a union since it changes total energy by at most a fixed factor. Passing to closures and using covariance of the wedge net proves the theorem for $O$. The two bounding wedges suffice by isotony, as every containing wedge contains the corresponding bounding wedge. $\square$

## 9. Sources and scope of the advance

* [BC15] [Characterization of local observables in integrable quantum field theories](https://arxiv.org/abs/1402.6127), [journal version](https://doi.org/10.1007/s00220-015-2294-z). The scattering representation, the net, the normal expansion and the implication from (FD) to form locality are used as specified in §§3 and 8.
* [BC19] [Towards an explicit construction of local observables in integrable quantum field theories](https://arxiv.org/abs/1806.00269), [journal version](https://doi.org/10.1007/s00023-019-00847-7). See §§2–3, Lemma 5.3, Theorem 5.6 and Appendix B. The Ising Pfaffian method, singular integral estimates and the distinction between form locality and affiliation are precedents. Here the pair products depend on the bits and $S$ is nonconstant. The fixed-side estimate and graph argument bypass the extra domain hypothesis in Proposition 3.5(b) by proving the needed graph invariance directly.
* [K] [On convergence of form factor expansions in the infinite volume quantum Sinh–Gordon model in 1+1 dimensions](https://arxiv.org/abs/2007.01740), [journal version](https://doi.org/10.1007/s00222-023-01192-7). See §2 for the formula, Theorem 1.1 for spacelike two-point estimates and (5.11)–(5.14) for the two Fourier channels.
* [KS] [Wightman axiomatics of the bootstrap construction of the 1+1 dimensional Sinh–Gordon model](https://arxiv.org/abs/2511.10800), §2.2.1. Only the specification of the elementary field is used. No Wightman convergence assumption is invoked.
* [PC-4055, issue 7074](https://github.com/OpenRSI-Foundation/physics-commons/issues/7074), [public proof, Theorem 3.3](https://github.com/wwwbxy123/physics-commons-solutions/blob/c0d58f5afda2d4513e975d62d617d591c8f01c8a/pc-4055/proof.md). This related submission uses a color flip and low-frequency Fourier coercivity on separated complex contours for multipoint integrals. Those ideas inform the organization of the estimates here. Its separation-dependent pointwise bound is insufficient at coincidence for arbitrary $L^2$ inputs and is not used as a premise. Section 5 gives an elementary proof tailored to the remaining real variables.

The claimed new result is the all-fixed-sector boundary operator estimate (1) for the elementary sinh–Gordon field and the resulting closure and affiliation theorem. The key combination is to extract two color Pfaffians termwise at the boundary, retain the complete real interaction on the unpaired large block, and exponentiate on graph vectors using number moments. The argument makes no claim about temperedness for unrestricted Schwartz smearings, convergence of general field products or uniqueness of a self-adjoint extension.
