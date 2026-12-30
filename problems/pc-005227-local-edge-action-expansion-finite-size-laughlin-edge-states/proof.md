# The first finite-size correction to the disk Laughlin metric

**PC-5227 / PC-005227 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Use the neutral current $J(z)=i\partial\varphi(z)=\sum a_j z^{-j-1}$, with
$a_0=0,\ [a_i,a_j]=i\delta_{i,-j}$ (the index $i$ in the commutator is an integer).
Creation means $a_{-m}$ for $m>0$. Define

$$
 T_{111}=\operatorname{Res} z^2:J^3:,\qquad
 T_{22}=\operatorname{Res} z^3:(\partial J)^2:
        =2\sum_{m\ge1}(1-m^2)a_{-m}a_m.
$$

The residue includes the contour normalization $1/(2\pi i)$. The sign convention for the second field matters. In this normalization $a_m^*=a_{-m}$ and positive modes kill the vacuum. Let $\mathcal I$ send each product of creation operators on the vacuum to the corresponding product of $\sqrt p\sum_i(z_{{\rm phys},i}/R_N)^m$ on the normalized ground state. We study $G_{N,M}=\mathcal I^*\mathcal I$ and $S_{N,M}=-\log G_{N,M}$ on total creation degree at most $M$. Rotation invariance makes the degree blocks independent of any larger cutoff.

In Bargmann units $z=z_{\rm phys}/(\sqrt2\ell_B)$, write
$\Omega=\Delta^p/\|\Delta^p\|$ in the Gaussian measure $\prod_i e^{-|z_i|^2}d^2z_i/\pi$.
Set

$$
 t=(pN)^{-1},\qquad c=\tfrac12(1-1/p),\qquad
 h_N=\frac{\|\sum_i\partial_{z_i}^2\Omega\|^2}{4pN}-c.
$$

**Theorem.** Use the uniform planar pair gaps specified in §2. For each $p=2,3$,

$$
 h_N=O_p(N^{-1/4}),\qquad
 S_{N,M}=-\frac{T_{111}}{6\sqrt p\,N}
             +\frac{h_N}{6N}T_{22}+o_{p,M}(N^{-3/2}).                 \tag{1}
$$

Both fields are restricted to the cutoff and the error is in operator norm. In particular the card holds through $K=2$, with an $O_{p,M}(N^{-5/4})$ error after the cubic alone. The coefficient in front of the second field in (1) is a **sequence**. The card through $K=3$ for all fixed cutoffs at a given $p$ is equivalent to existence of a finite limit of $\sqrt N h_N$. Sufficiency follows from (1), necessity by testing the one-mode vector of degree two, where $T_{22}$ has eigenvalue $-12$. No convergence of that rescaled sequence or expansion at higher orders is asserted.

The main step is a transfer of the pair center coordinate across a smoothed inverse of a pair Gram operator. It gives a first-order commutator correction to an otherwise scalar moment calculation. Varying the two degrees in an exact identity makes that correction independent of a radial index to leading order. Decay in the index eliminates it. A separate estimate at growing modes bounds the one remaining scalar.

## 2. External inputs and notation

On the symmetric or antisymmetric $N$-body Bargmann space let $q=p-2$ and $H=\sum_{i<j}P_{ij}^{(q)}$ with unit orthogonal projectors onto relative degree $q$ in $u=(z_i-z_j)/\sqrt2$, unrestricted in $s=(z_i+z_j)/\sqrt2$. The external result used here is

$$
 H^2\ge\gamma H,\qquad \gamma>0
 \quad\text{uniform in particle number and homogeneous degree}.        \tag{2}
$$

Specifically one can take the planar theorem labelled “Bosonic contact gap” in the [analytic $V_0$ manuscript](https://github.com/aseidelusa/laughlin-spectator-formalism/blob/59d97f250f8a9876b5d9d235f772ff7bbad5dc54/bosonic_v0/analytic/bosonic_laughlin_gap.tex) and the two-field bound in the [analytic $V_1$ manuscript](https://github.com/aseidelusa/laughlin-spectator-formalism/blob/59d97f250f8a9876b5d9d235f772ff7bbad5dc54/fermionic_v1/analytic/Fermionic_V1_Human_Checkable_Proofs.tex), both stronger than $1/100$. See also [arXiv:2612.41373, §§I.4–I.6](https://arxiv.org/html/2612.41373v1#S1.SS6) and the separate fermionic [planar bound, Corollary 1.3](https://arxiv.org/pdf/2610.12700). These are external research proofs. This paper proves the implication from (2), without recertifying the gap manuscripts. No clustering, plasma fluctuation theorem or locality hypothesis is used.

Let $P$ project onto the kernel and $Q=1-P$. In each polynomial sector the kernel is exactly $\Delta^p$ times symmetric polynomials, by parity and divisibility by the distinct pair factors. Excess degree is measured from $pN(N-1)/2$. Put

$$
 x_i=\sqrt t z_i,\quad y_i=\sqrt t\partial_i,\quad
 X_{ab}=\sum_i x_i^a y_i^b,\quad B_m=X_{m0},\quad
 C_m=X_{m+1,1},\quad D_m=C_m-B_m,\quad Y_{n,s}=X_{n+s,s}.
$$

The index $s$ on $Y$ is a nonnegative integer, distinct from the pair coordinate. An overbar on an operator denotes compression to $P$, and $\sharp$ its adjoint there. We often omit the bar for operators preserving $P$. All calculations take place before imposing a top cutoff. Every fixed finite list of shifts can use a larger fixed cutoff for intermediate vectors. Norm estimates between fixed levels always use the physical norm until an equivalence of norms is proved. For $N\ge M$, products of $B_j$ indexed by partitions give a basis through degree $M$, by the power-sum description of symmetric polynomials. Thus the metric is strictly positive there. Since $R_N=\ell_B\sqrt{2pN}$, the card maps $a_{-m}$ to $\sqrt p B_m$.

Each of $B_m,C_m,D_m$ preserves $P$, since a symmetric polynomial vector field $\sum x_i^{m+1}\partial_{x_i}$ differentiates each difference into a multiple of it. In the polynomial coordinates $B_j$ on edge states,

$$
 D_m=t V_m,\qquad
 V_m=\sum_{j\ge1}j B_{m+j}\partial_{B_j}
       +\frac p2\sum_{i=1}^{m-1}B_i B_{m-i}
       -\frac{p(m+1)}2B_m.                                          \tag{3}
$$

Indeed the log derivative of the Vandermonde contributes the divided differences of $x^{m+1}$. The two endpoint power sums give $pNB_m$ before multiplication by $t$. Normal ordering gives, with $(b)_r=b(b-1)\cdots(b-r+1)$,

$$
 [X_{ab},X_{ef}]
   =\sum_{r\ge1} \frac{t^r}{r!}
       ((b)_r(e)_r-(a)_r(f)_r)X_{a+e-r,b+f-r}.                        \tag{4}
$$

Zero-coefficient terms are always omitted. For a preserving $U$,

$$
 [U^\sharp,\bar Y]=\overline{[U^*,Y]}+(QY^*P)^*(QU^*P).              \tag{5}
$$

To see (5), insert $I=P+Q$ between the two factors of each full product and use $P U^* Q=0$. We call the last term the leakage term, as it involves the components outside the zero modes.

## 3. Pair extraction and uniform bounds

For an allowed relative degree $l$, $A_l$ takes the coefficient of $u^l/\sqrt{l!}$ at the last pair and multiplies by $\sqrt{\binom N2}$. Its output is a function of the tag $s$ and $N-2$ spectators. Write $A=A_q$, so $A^*A=H$. On the tag put $w=\sqrt{t/2}\,s,\ d=w^*=\sqrt{t/2}\,\partial_s$. Define

$$
 \alpha=\tfrac12\sqrt{t p(p-1)}\,A_p P,\qquad
 F_{ab}=\frac{A X_{ab}P}{\sqrt t\, b(b-1)}\quad(b\ge2).
$$

For $b<2$ the numerator vanishes. For fixed indices on fixed levels we have

$$
 F_{ab}=w^a d^{b-2}\alpha+O(t),\qquad
 \|QX_{ab}P\|=O(\sqrt t),\qquad
 \limsup_{N\to\infty}\|d^j\alpha\|\le C_p/\sqrt{j+1}.                \tag{6}
$$

In the last bound the constant is independent of the fixed level and $j$.

Here and below we also use the following uniform versions. Let $J_*= \lfloor t^{-1/4}\rfloor$. For indices and input excess degrees at most a fixed multiple of $J_*+1$, constants may depend on this multiple. Then

$$
 \|\bar X_{ab}\|\le \frac{C}{t\sqrt{(a+1)(b+1)}},\quad
 \|QX_{ab}P\|\le C\sqrt t\,b^{3/2},\quad
 \|d^j\alpha\|\le \frac C{\sqrt{j+1}},\quad
 \|F_{ab}-w^a d^{b-2}\alpha\|\le C t b^{3/2}\quad (b\ge2,\ a\le C'(b+1)).          \tag{7}
$$

**Proof.** Let $k_x(z)=\exp(z\bar x-|x|^2/2)$ and $k_{l,x}$ be the magnetic translate of the $l$-th normalized monomial, namely $k_x(z)(z-x)^l/\sqrt{l!}$. Denote annihilation by $b(f)$. On a zero mode, annihilation in $k_x$ costs at most one. For bosons $b(k_x)^2$ kills the vector by evaluation at coincidence. For fermions use exclusion. Any annihilation preserves the zero conditions on the remaining particles. The coherent resolution with measure $d^2x/\pi$ thus bounds annihilation in $k_{l,x}$ by
$\int e^{-|v|^2/2}|v|^l/\sqrt{l!}\,d^2v/\pi\le C^{l+1}$
by Gaussian integration. The resolution itself follows by integrating monomials.

The tag coherent evaluation of $A_l$ at $\sqrt2 x$ is annihilation in the normalized pair $k_{\sqrt2 x}(s)u^l/\sqrt{l!}$. For a normalized symmetric tensor or wedge this pair map uses the factor $\sqrt{\binom N2}$ in first quantization. In product coordinates it is a sum of products of two annihilators with the tensor coefficients divided by $\sqrt2$. Expanding $(z_i-z_j)^l$ gives coefficients of squared sum one in the displaced product basis with $l+1$ terms. Thus the squared norm of the tag evaluation on a unit zero mode is at most $C^{l+1}$.

For clarity, the tail estimates needed to integrate these pointwise bounds follow just from degree. A zero mode at excess $h$ has each degree at most $L=p(N-1)+h$, and the extracted tag has degree at most $2L$. Outside this range of squared radii one can also bound the squared coherent evaluations by $N$ or $N^2$ times
$e^{-r}\sum_{a\le L'} r^a/a!$, with $r$ the squared radius, $L'=L$ or $2L$, by Cauchy–Schwarz. For $S=1/t$ or $2/t$ respectively, $L'\le S+O(S^{1/4})$. On $S+S^{2/3}\le r\le 2S$ the Poisson lower-tail bound is $e^{-c_0(r-S)^2/S}$, and beyond $2S$ it is $e^{-c_0r}$, by exponential Markov. These tails remain negligible after multiplication by $(r/S)^j$, $j=O(S^{1/4})$, since $j/S=o(S^{-1/3})$. Inside, the radial integral of that weight is at most $CS/(j+1)$. The norm squared of a scaled derivative of order $j$ is bounded by the corresponding coherent weighted integral because falling factorials are bounded by rising ones. This proves the first bound in (7) by Cauchy–Schwarz on $\sum_i\langle y_i^a\psi,y_i^b\phi\rangle$, and gives

$$
 \|d^j A_l P\|\le C^{l+1}/\sqrt{t(j+1)}.
$$

Scaled tag multiplication of order $a=O(J_*+1)$ costs at most a constant on these outputs by the degree bound and the factorial norm ratio.

In $AX_{ab}P$ the spectator terms vanish. Expand the tagged pair as $(w\pm\sqrt{t/2}\,u)^a(d\pm\sqrt{t/2}\,\partial_u)^b$ and add both signs. The term with $h$ relative creations and $r$ relative annihilations is

$$
 2\binom ah\binom br (t/2)^{(h+r)/2}
 \frac{\sqrt{(q+r-h)!\,q!}}{(q-h)!}\,
 w^{a-h}d^{b-r} A_{q+r-h}P,                                          \tag{8}
$$

where $0\le h\le q$, $r-h\ge2$ is even. The leading term has $(h,r)=(0,2)$. After division as in $F$, each remaining norm is bounded by

$$
 \frac{C^{r+1}(a\sqrt t)^h(b\sqrt t)^{r-2}}{\sqrt{b-r+1}}
$$

using $\binom br\le b^r/r!$. Replacing the last denominator by $\sqrt b$ costs at most $\sqrt{r+1}$. Summing the geometric majorants starting at $(0,4)$ or $(1,3)$ gives $C(t b^2+t ab)/\sqrt b$. This gives the final bound of (7) for each fixed $C'$. For general $a$ the displayed majorant still gives $\|F_{ab}\|\le C/\sqrt b$. Finally (2) gives $\|Qv\|\le\gamma^{-1/2}\|Av\|$. This proves (6)–(7). $\square$

## 4. Moving the tag coordinate through an inverse

We need a bounded self-adjoint $G$ on the auxiliary space, preserving total degree, such that

$$
 A^*GA=Q,\qquad \|G\|\le C,\qquad
 \|[G,w]\|+\|[G,d]\|\le C\sqrt t,\qquad
 \|[[G,u],v]\|\le Ct\quad(u,v\in\{w,d\}).                            \tag{9}
$$

This $G$ is auxiliary, distinct from the physical Gram matrix $G_{N,M}$.

**Construction.** Write $V$ for the coefficient-one parent among the spectators. Use coherent kernels in the tag with arguments $x,y$ now in tag units. Set $b_x$ equal to the pair annihilator in $k_x(s)u^q/\sqrt{q!}$. Its factors for $q=0$ are $b(k_{x/\sqrt2})^2/\sqrt2$, and for $q=1$ they are the two annihilators in levels zero and one displaced to $x/\sqrt2$, up to a fixed sign. The kernel of $AA^*$ is $b_x b_y^*$. Commuting the factors into normal order gives

$$
 AA^*=I+E+R,\qquad R(x,y)=b_y^* b_x .
$$

The two contractions give the tag overlap (evaluate in the vacuum). Each single contraction in $E(x,y)$ is a fixed numerical factor times an overlap of displaced levels at $x/\sqrt2,y/\sqrt2$ times a creation at $y/\sqrt2$ and annihilation at $x/\sqrt2$. The overlap is bounded by $C e^{-c_0|x-y|^2}$, by direct Gaussian integration of levels zero and one. These formulas apply also if the spectator sector has fewer than two particles.

On $\operatorname{ran}A$, $R=V$ as an action, since

$$
 (RA\psi)(x)=\int b_y^* b_x b_y\psi\,d^2y/\pi= V b_x\psi .
$$

Pair annihilators commute for both statistics and $\int b_y^* b_y\,d^2y/\pi=V$ on the spectator sector by the tag resolution. Hence $K=I+V+E$ agrees with $AA^*$ on the closed range of $A$, which reduces $K$. The completion on the rest of the space avoids having to commute through a projection onto that range.

For fermions the operator norm of the single contraction kernel has the indicated Gaussian bound. For bosons, at any center $v$, the occupation $\nu_v$ in $k_v$ satisfies

$$
 \nu_v\le C_\epsilon I+\epsilon\binom{\nu_v}{2}
          \le C_\epsilon I+\epsilon V .
$$

The second inequality follows because two particles in this orbital lie in relative degree zero. Thus a single contraction between spectator vectors $\xi,\eta$ is bounded by

$$
 C e^{-c_0|x-y|^2}
 \|(C_\epsilon+\epsilon V)^{1/2}\xi\|
 \|(C_\epsilon+\epsilon V)^{1/2}\eta\|.
$$

Cauchy–Schwarz and the integrable convolution bound on coherent evaluations give
$-\tfrac12 V-C\le E\le \tfrac12 V+C$ with uniform constants, choosing $\epsilon$ small. In particular $K+b\ge (1+V)/2$ for a fixed sufficiently large $b>0$.

The first and second commutators of $K$ with the **unscaled** tag multiplication and derivative are bounded as forms between two $(1+V)^{1/2}$ norms. Indeed only $E$ contributes. For any such kernel $T$, the kernel of $[T,\partial_s]$ is

$$
 \int (\bar y-\bar z)\langle k_x,k_z\rangle T(z,y)\,d^2z/\pi ,
$$

by $\partial_s k_y=\bar y k_y$ and the coherent representation of $\partial_s$ by symbol $\bar z$. Take adjoints for multiplication. Each operation retains a Gaussian bound with a possibly smaller exponent. This proves the form estimates even for mixed commutators.

Let $U=(K+b)^{-1}$. Its first and second unscaled commutators are uniformly bounded in norm by the inverse rule, since $U^{1/2}(1+V)U^{1/2}\le 2I$. Choose a real smooth function $g$ zero below $\gamma/3$ and equal to $1/x$ above $2\gamma/3$. Then $G=g(K)=f(U)$, where $f(v)=g(v^{-1}-b)$ for positive $v$ in the relevant interval. Near zero this is $v/(1-bv)$, so use a smooth compactly supported extension. The Fourier integral of $f$ preserves both commutator bounds. In detail, commuting $e^{i\tau U}$ once by the differentiated product integral costs $C|\tau|$, and twice costs $C(|\tau|+\tau^2)$, integrable against $|\widehat f|$. All these manipulations can be made between finite homogeneous sectors, since $K,U$ preserve total degree and the tag operations have shifts $\pm1$. Thus there is no unbounded-operator domain assumption. Rescaling proves the commutator part of (9). The identity $A^*GA=Q$ follows from (2) by singular values on each sector. This proves (9).

## 5. The leading representation

First use only (2) and (7). For fixed indices on fixed levels, (4)–(5) give

$$
 [\bar X_{ab},B_j]=t b j\,\bar X_{a+j-1,b-1}+O(t).                  \tag{10}
$$

Indeed for an arbitrary first entry and a preserving second one the extra term is $(QB_j^*P)^*QX_{ab}P$. All higher terms of (4) cost $O(t)$. In particular $[B_m^\sharp,B_m]$ is bounded. Hence $B_m$ on fixed levels is bounded by induction up the levels, using the norm squared on a unit vector as the adjoint norm squared plus the commutator expectation. This bounds each fixed product on the vacuum, without an inverse Gram estimate.

Write $R_j=\langle\Omega,X_{jj}\Omega\rangle$ and $r_j=R_j-1/(pt(j+1))$. Then

$$
 r_0=0,\qquad r_1=-1/2,\qquad r_j=O_j(1).                            \tag{11}
$$

Indeed $R_1$ follows from homogeneity. Take the vacuum expectation of (5) for $D_m,B_m$. By (3) the result on the left is $O(t)$, and on the right the term of order $r=1$ in (4) is $tm((m+1)R_m-mR_{m-1})$. All remaining terms are $O(t)$ by (7). This gives (11) recursively.

For fixed $a,b$ with $b>a$, $\bar X_{ab}\Omega=0$. Commuting through products by (10) proves $\bar X_{ab}$ is bounded on each fixed basis vector. For $a>b$ we need only matrix elements at this stage, which follow by adjunction. More explicitly, between fixed products all off-diagonal matrix elements of $t\bar X_{ab}$ are $O(t)$ for $a\ne b$, while for $a=b$ they agree with those of $1/(p(a+1))$ up to $O(t)$, by commuting through the product and using (11). It follows from (10) with $a=0,b=m$ that the moments of products agree up to $O(t)$ with Fock moments of independent modes of squared norm $m/p$. Commute a lowering mode across the ket, pairing it with each equal creation mode, then use induction on the number of factors. The limiting Gram matrix is positive definite. This proves norm equivalence on every fixed cutoff and

$$
 G_{N,M}=I+O_M(t).
$$

Returning to (10), its right side is now $jI/p+O(t)$ when $b-a=j$, and $O(t)$ otherwise. Commuting on vacuum products for $b>a$, then taking adjoints for $a>b$, gives

$$
 \bar X_{ab}=
 \begin{cases}
 B_{a-b}+O(t)&a>b,\\
 B_{b-a}^\sharp+O(t)&a<b,\\
 R_a I+O(t)&a=b .
 \end{cases}                                                       \tag{12}
$$

For the diagonal case the leading commutator in (10) vanishes and the vacuum sector is one-dimensional.

Let $B_m^\circ=(m/p)\partial_{B_m}$ denote the Fock adjoint. For $n\ge m$ and fixed $s\ge0$, (3), (12) and norm equivalence imply

$$
 \frac{[D_m^\sharp,\bar Y_{n,s}]}{t}
 = [V_m^\circ,B_n]+O(t)
 =\begin{cases}
     n B_{n-m}+O(t)& n>m,\\
     -m(m+1)I/2+O(t)& n=m .
   \end{cases}                                                     \tag{13}
$$

The adjoint of the derivation in (3) is $\sum_{j\ge1}(m+j)B_j\partial_{B_{m+j}}$. The quadratic adjoint differentiates only indices strictly below $m$.

## 6. A moment identity with one commutator correction

Define maps between fixed edge levels by

$$
 L_{ij}=(d^i\alpha)^*G d^j\alpha,\quad
 Z_{ij}=(d^{i-1}\alpha)^*[G,w]d^j\alpha,\quad
 W_{ij}=Z_{ji}^* .
$$

A term with missing indices is zero when its multiplier vanishes. In particular put $Z_{0j}=W_{i0}=0$.
By (6) and (9),

$$
 \limsup_N\|L_{ij}\|\le\frac{C}{\sqrt{(i+1)(j+1)}},\qquad
 \limsup_N t^{-1/2}\|W_{ij}\|\le\frac{C}{\sqrt{(i+1)j}}\quad(j>0). \tag{14}
$$

Here the two input levels for the bilinear form may differ. The constants are independent of those fixed levels. All adjoints of these maps are physical adjoints.

Set $k=n+s,\ i=k-1,\ j=m+s-1$. Apply (5) to $D_m,Y_{n,s}$. The leakage term, divided by $t$, is

$$
 m(k)_2\Big[
 (m+1)(L_{ij}+Z_{ij}+sW_{ij})
 -(m-1)(L_{i-1,j-1}+sW_{i-1,j-1})\Big]+O(t).                       \tag{15}
$$

Indeed, for $k\ge2$ the exact term after division by $t$ is

$$
 m(k)_2 F_{s,k}^*G\big[(m+1)F_{1,m+1}-(m-1)F_{0,m}\big]
$$

by (9), omitting the second summand for $m=1$. If $k=1$ there is no leakage. Insert (6). For the $C_m$ part the unweighted product is
$\alpha^* w^{i-1} d^s G w d^{m-1}\alpha$.
Move the single $w$ to the left and $d^s$ to the right. Before the outer factors $\alpha^*,\alpha$ are included the three retained terms are

$$
 w^i G d^j,\qquad w^{i-1}[G,w]d^j,\qquad s w^i[d,G]d^{j-1}.
$$

The last term is omitted for $s=0$. Exchanging $d,w$ costs $t/2$, and double commutators cost $O(t)$. These errors are estimated after restoring the two copies of $\alpha$, since the outside powers act on those copies and are uniformly bounded there by degree. The $B_m$ part has no right $w$. This proves (15).

### 6.1. Distinct modes

Fix $d_0=n-m>0$. In the full commutator divided by $t$, (4) and (12) give $nB_{d_0}+O(t)$, since the first coefficients differ by $(m+1)k-s-mk=n$. Compare with (13). Write $L_j=L_{j+d_0,j}$, and likewise $Z_j,W_j$, only for this paragraph. For $j\ge1$ take $m=1,\ldots,j+1$, $s=j+1-m$. Then

$$
 (m+1)(L_j+Z_j+sW_j)-(m-1)(L_{j-1}+sW_{j-1})=O(t).                 \tag{16}
$$

For $j\ge2$ the quadratic coefficient of this polynomial in $m$ is $W_{j-1}-W_j$, hence $O_j(t)$ by three evaluations. Thus $W_j=o(\sqrt t)$ for each fixed $j\ge1$. Indeed telescope to any fixed larger $J$, take $\limsup_N$ after division by $\sqrt t$, then let $J$ increase in (14). Taking $m=1,2$ in (16) now gives $L_{j-1}=o(\sqrt t)$ for every $j\ge1$. At $j=1$ the coefficient of $W_0$ vanishes at both evaluations. Consequently

$$
 L_{ij}=o(\sqrt t)\quad(i\ne j)                                    \tag{17}
$$

using adjoints for the other ordering.

### 6.2. Equal modes

Now let $n=m,\ k=m+s=j+1\ge2$. Write

$$
 e_k=r_k+k/2,\qquad H_j=L_{jj}-\frac{c}{j+1}I,\quad
 Z_j=Z_{jj},\quad W_j=W_{jj}.
$$

The compression of the full commutator in (5) divided by $tm$ is

$$
 \left((k+1)r_k-k r_{k-1}+\frac{2k-m-1}{2p}\right)I+O(t).
$$

In fact the $r=2$ contribution is
$t k(k-1)((m+1)R_{k-1}-(m-1)R_{k-2})/2$. The reverse contraction has degree at most one in the differentiated creation variable, so has no second term. Substituting $r_k=-k/2,\ L_{jj}=c/(j+1)$ in the full expression plus leakage gives $-k+(2k-m-1)(1/(2p)+c)=-(m+1)/2$. Subtract this particular solution. Equations (13) and (15) give

$$
 \begin{split}
 0={}&((j+2)e_{j+1}-(j+1)e_j) I\\
 &+j(j+1)\left[(m+1)(H_j+Z_j+sW_j)-
                  (m-1)(H_{j-1}+sW_{j-1})\right]+O(t).             \tag{18}
 \end{split}
$$

Vary $m$ at fixed $j$ just as in (16). The quadratic coefficient and (14) again give $W_j=o(\sqrt t)$ for all $j\ge1$, and here $Z_j=W_j^*$. Subtracting consecutive evaluations in $m$ gives $H_j=H_{j-1}+o(\sqrt t)$ for $j\ge1$, including $j=1$ as before. At $j=1$, (18) gives $3e_2 I+4H_0=o(\sqrt t)$, since $e_1=0$. This identifies the same scalar on **every** fixed level. On the vacuum $H_0=h_N$, since $B_2^*\Omega$ lies below the kernel and $AB_2^*P=2\sqrt t\,\alpha$ exactly. Recursion from (18) now gives

$$
 L_{jj}=\left(\frac c{j+1}+h_N\right)I+o(\sqrt t),\qquad
 r_k=-k/2-\tfrac23 k(k-1)h_N+o(\sqrt t).                            \tag{19}
$$

Indeed the recursion for the error in $r_k$ has forcing $-2k(k-1)h_N$ in $(k+1)e_k-k e_{k-1}$. Taking $j$ arbitrarily large *after* the limsup in $N$, (14) already proves $h_N=o(1)$. This suffices for the $K=2$ assertion independently of §8.

## 7. Reconstruction of the metric

For $m,n$ fixed apply (5) to $B_m,B_n$. Equations (4), (6), (9), (12), (17) and (19) give

$$
 [B_m^\sharp,B_n]=
 \begin{cases}
 t mn B_{n-m}+o(t^{3/2})&n>m,\\
 mI/p+t m^2(m^2-1)h_N I/3+o(t^{3/2})&n=m .
 \end{cases}                                                       \tag{20}
$$

For $m>n$ take adjoints. To check the second line for $m\ge2$, its correction divided by $tm^2$ is

$$
 r_{m-1}+\frac{m-1}{2p}+(m-1)^2 L_{m-2,m-2}+O(t),
$$

with scalars interpreted as multiples of $I$. The constant cancels. The coefficient of $h_N$ is $(m-1)^2-2(m-1)(m-2)/3=(m^2-1)/3$. The case $m=1$ is exact by center-of-mass differentiation.

In the Fock coordinates put

$$
 U_N=\frac{T_{111}}{6\sqrt p}-\frac{h_N}{6}T_{22},\qquad
 T_{111}=3\sum_{i,j\ge1}
  (a_{-i-j}a_i a_j+a_{-i}a_{-j}a_{i+j}).
$$

With $B_m=a_{-m}/\sqrt p$, the double commutator
$[[B_m^\circ,U_N],B_n]$ is $mn B_{n-m}/p$ for $n>m$, and $m^2(m^2-1)h_N/(3p)$ for $m=n$, with the adjoint rule for the other ordering. On fixed levels expand

$$
 B_m^\sharp=G_{N,M}^{-1}B_m^\circ G_{N,M}
 =B_m^\circ+[B_m^\circ,G_{N,M}-I]+O_M(t^2),
$$

using larger cutoffs wherever required. By (20), since $1/N=pt$, the operator $E=G_{N,M}-I-U_N/N$ has $[[B_m^\circ,E],B_n]=o(t^{3/2})$ on each fixed set of levels. Its vacuum value vanishes exactly. Commuting $[B_m^\circ,E]$ through each fixed product of creators gives $o(t^{3/2})$, since it kills the vacuum. Commuting $E$ through creators using adjunction then gives the same bound for $E$. This is an operator-norm conclusion by finite dimension. Finally the error of linearizing $-\log$ at $I$ is $O_M(t^2)$, proving (1) with $h_N=o(1)$.

## 8. A quantitative estimate for the remaining scalar

Here only vacuum matrix elements are used in the recurrences. We supply details because fixed-index bounds alone need not give a power rate. Write $J_*=\lfloor t^{-1/4}\rfloor$ as in §3, and allow mode numbers up to $J_*+2$. All constants in this section are uniform as $N$ grows. We will use (18) for $s=0,1$ only, and retain an explicit error without expanding first commutators.

**Elementary growing-mode estimates.** In (4) with all indices at most $C m$, coefficient magnitudes at order $r$ are bounded by $2(Cm)^{2r}/r!$ before multiplying by $t^r$. Whenever the resulting two indices before subtraction of $r$ are both at least $m$, (7) bounds the compressed monomial by $C'(r+1)/(tm)$ since $m/(m-r+1)\le r+1$ for $r\le m$, and the bound is trivial for $r>m$. Hence the sum from $r=l$ on costs $O_l(t^{l-1}m^{2l-1})$ for $l=1,2,3$, as $tm^2$ is bounded. Replacing $m$ in this condition by a fixed positive fraction of $m$ only changes constants.

Using this estimate and (7) in (5) yields $\|[B_m^\sharp,B_m]\|\le Cm$ on low excess levels through $2J_*+4$. In particular

$$
 \|B_m\Omega\|\le C\sqrt m,\quad
 \|B_i B_{m-i}\Omega\|\le Cm,\quad
 \|D_m\Omega\|\le Ct m^2.                                           \tag{21}
$$

For the middle bound, place the larger creation on the left. Its adjoint kills the smaller excitation except at equality, where the output is the vacuum times the squared norm. For the last bound use (3). Taking the expectation of $[D_m^\sharp,B_m]$ now gives

$$
 |(m+1)r_m-m r_{m-1}|\le C m^2,\quad
 |r_m|\le C m^2,\quad
 \|B_m\Omega\|^2=m/p+O(t m^4).                                      \tag{22}
$$

In fact the left side before division by $tm$ in the first estimate is bounded by $Ct m^{5/2}$ from (21) plus $Ct m^3$ for the leakage and orders $r\ge2$ of (4). Telescope and then use (5) for the last estimate.

For $i+j=m$ with $i,j\ge1$ we also have

$$
 |\langle B_i B_j\Omega,B_m\Omega\rangle|\le Ct m^{7/2}.             \tag{23}
$$

Commute $B_i^\sharp$ past $B_m$. The leakage contributes at most $Ct m^3$ in norm before pairing with $B_j\Omega$. For orders $r\ge2$, even when $i$ is small, the first estimate of (7) gives an upper bound $C(r+1)/(t\sqrt{im})$ on $\bar X_{m-r,i-r}$, so the sum is bounded by $Ct(im)^{3/2}$. For the first term $tim\,\bar X_{m-1,i-1}$ it suffices to bound
$|\langle B_j\Omega, X_{m-1,i-1}\Omega\rangle|\le Cm$. This follows by (5) with $B_j$ and $X_{m-1,i-1}$, since the reverse compressed product has zero vacuum expectation, both output indices in (4) are $m-1-r$, and leakage costs at most $Ct m^3$. This proves (23).

Combining (3), (21)–(23), for $s=0,1$ we obtain

$$
 \frac{\langle\Omega,[D_m^\sharp,\bar Y_{m,s}]\Omega\rangle}{tm}
       =-\frac{m+1}2+O(t m^4).                                     \tag{24}
$$

For $s=1$ the additional term is $\|D_m\Omega\|^2/(tm)=O(t m^3)$. No growing-dimensional inverse Gram bound is involved.

**Transfer at growing indices.** Write $\lambda_j=\langle\Omega,L_{jj}\Omega\rangle$ and $h_j'=\lambda_j-c/(j+1)$. For $k=m+s=j+1\ge2,\ s=0,1$, equation (18) in vacuum becomes

$$
 \begin{split}
 & (j+2)e_{j+1}-(j+1)e_j+
 j(j+1)\big[(m+1)h_j'-(m-1)h_{j-1}'\big]\\
 &\hspace{30mm}=O\big(t(j+1)^4+\sqrt t\,(j+1)^2\big).               \tag{25}
 \end{split}
$$

To verify the error, orders $r\ge3$ of (4) cost $O(t m^4)$ after division by $tm$. Replacing $R$ by its leading value in the second-order term also costs $O(t m^4)$ by (22). In the two normalized leakage products of (15), (7) costs $O(t m^{3/2})$ on either factor of size $O(m^{-1/2})$, hence $O(tm)$ on the product. There are at most two coordinate moves across $G$ since $s\le1$. Each costs $O(\sqrt t/m)$ by (9) and (7), with degrees shifted by at most two, and the scalar commutator $[d,w]$ costs $O(t/m)$. The outside factors after division by $tm$ are $O(m^3)$. Together with (24) these are exactly the errors in (25).

At the same $j$, subtract the cases $(m,s)=(j+1,0),(j,1)$ and divide by $j(j+1)$. This gives

$$
 |h_j'-h_{j-1}'|\le C(t j^2+\sqrt t).
$$

The last moment satisfies $|h_{J_*}'|\le C/(J_*+1)$ by (7), (9). Thus

$$
 |h_N|=|h_0'|\le C((J_*+1)^{-1}+t J_*^3+\sqrt t\,J_*)=O(t^{1/4}),
$$

as claimed. In particular the quadrupole norm squared is $2(p-1)N+O(N^{3/4})$ in the units of §1.

## 9. Scope and comparison

The prediction of a local action and the symmetry calculation of its first fields are prior work, see [arXiv:1207.7119](https://arxiv.org/abs/1207.7119) and [arXiv:1801.04935, especially (54) and Appendix B](https://arxiv.org/pdf/1801.04935). The $O(1/N)$ fermionic moment estimate in [2611.01496v1, Proposition 3](https://hexagonmath.org/pdf/2611.01496v1) and the compression estimate and radial recursion in [the revised manuscript](https://hexagonmath.org/2611.01496v2) are important precursors. The gap and the spectator representation are also prior inputs, as specified in §2. The proposed advance here is to evaluate the correction at the scale of that error for both statistics. The tag commutator control, variation at fixed radial index and growing-mode estimate above explain why a possible independent diagonal term at order $1/N$ disappears. They also isolate a single scalar governing the next order without assuming a scaling-dimension rule.

Even the quantitative bound allows $\sqrt N h_N$ to grow. Establishing its finite limit, and controlling the successive coefficients and their locality at every higher order, remain open in this work. The accompanying exact finite checks test the algebra and normalizations. The limiting estimates are mathematical arguments in this document.
