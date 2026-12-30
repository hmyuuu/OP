# Persistence of arithmetic clustering in nearly right isosceles triangular billiards

**PC-2547 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and quantifiers

The question concerns a **fixed** ergodic scalene triangle. We give a quantitative obstruction to uniformity, including the full order-one term of the rigidity, and a criterion for the two limits on any one fixed triangle. The obstruction involves a sequence of shapes. We do not establish either a counterexample or universality at fixed shape.

Write $T_*=\{0<y<x<\pi\}$. Map this reference triangle affinely to $T$, labelling corresponding vertices, with linear part $F$. Change overall scale so that

$$
 A=F^{-1}F^{-t}=I+B,\qquad \operatorname{tr} B=0,\qquad \delta=\|B\|_{\rm op}.
$$

This shape coordinate is independent of translations, rotations and scaling. We use the labelling near the reference one. The pullback Dirichlet operator is $H_B=-\nabla\cdot A\nabla$ on $T_*$. Its spectrum, counted with multiplicities, is $E_j(B)$. Use units in which the physical kinetic energy is the positive Dirichlet Laplacian. Put

$$
 W_B(E)=a_B E-b_B\sqrt E+c_B,\qquad
 a_B=|T|/(4\pi),\quad b_B=|\partial T|/(4\pi),\qquad x_j=W_B(E_j(B)).
$$

We can drop the constant $c_B$ by translation. This unfolding is invariant under overall similarity with the corresponding energy rescaling. Write $a=a_0=\pi/8$, $g_j=x_{j+1}-x_j$, $I_n=[x_n,x_{2n}]$, $d_n=|I_n|$. Only the increasing high-energy branch matters. Use a right-continuous counting staircase $N$. We take

$$
 D_n(L)=\frac{1}{d_n-L}\int_{x_n}^{x_{2n}-L}
 \min_{\alpha,\beta}\frac1L\int_0^L |N(u+v)-\alpha-\beta v|^2\,dv\,du .
$$

This is the sliding-interval Dyson–Mehta statistic with uniform starting position. All logarithms are natural.

### Theorem A. A range of shape changes with arithmetic statistics

Fix $0<C<\infty$. Uniformly over

$$
                     \delta\le C n^{-3/4}(\log n)^{-8},                \tag{1}
$$

the following hold as $n\to\infty$.

**Successive spacings.** For any thresholds $(\log n)^{-1}\le z_n=o(\sqrt{\log n})$,

$$
 \frac{1}{n}\#\{n\le j<2n:g_j>z_n\}
       \sim \frac{K_{\rm LR}}{a\sqrt{\log n}},                       \tag{2}
$$

where $K_{\rm LR}$ is the Landau–Ramanujan constant. Thus the gap law converges weakly to a unit atom at zero, although the mean tends to one.

**Rigidity.** For each fixed $L>0$,

$$
 \begin{aligned}
 D_n(L)&=\frac{L}{30\pi}\left(\log n+\log(4/a)+b_*\right)
       +\frac1{4\pi}\sum_{1\le h<L/a} c(h)\,K_L(ah)+o(1),            \\
 K_L(d)&=\frac L{30}(1-z)_+^3(2-9z-3z^2),\quad z=|d|/L,\\
 c(h)&=\frac8h\left|2^{v_2(h)+1}-3\right|\sigma_1(h/2^{v_2(h)}),\\
 b_*&=2\gamma-1+2\frac{L_\chi'(1)}{L_\chi(1)}
            -2\frac{\zeta'(2)}{\zeta(2)}+\frac{\log 2}{3}.
 \end{aligned}                                                       \tag{3}
$$

Here $\chi$ is the nonprincipal character modulo four, $L_\chi$ its Dirichlet function, $\gamma$ Euler's constant, and $\sigma_1$ the sum of positive divisors. The error is uniform on compact subintervals of $0<L<\infty$. More generally,

$$
 D_n(L)\sim \frac{L}{30\pi}\log\frac{n}{\max(1,L)^2}
 \quad\text{uniformly for}\quad
 (\log n)^{-1}\le L\le n^{1/3-\kappa}                               \tag{4}
$$

for any fixed $0<\kappa<1/3$. If the shape bound is strengthened to
$\delta\le C n^{-3/4-\epsilon}$, $0<\epsilon<1/4$, the lower cutoffs in (2) and (4) may both be lowered to $n^{-\epsilon/4}$.

For every large $n$ there are ergodic scalene triangles with all angles irrational relative to $\pi$ in the open annulus
$\tfrac{C}{2} n^{-3/4}(\log n)^{-8}<\delta<C n^{-3/4}(\log n)^{-8}$. Indeed the classical dense $G_\delta$ theorem for ergodic polygons applies to triangles [1]. The excluded equalities of sides and rational angles lie on countably many closed sets with empty interior. The annulus is nonempty by varying $A$ among positive trace-two matrices. This uses only the classical generic theorem. The spectral estimates themselves require no dynamics.

In this annulus the elementary comparison $(1-\delta)E_j(0)\le E_j(B)\le(1+\delta)E_j(0)$ allows errors growing as $n^{1/4}(\log n)^{-8}$ level spacings. The point of (1) is that the actual mean-square staircase error decays. In particular, for each $0<\beta<4/3$, a triangle at sufficiently small distance $\delta>0$ still has the asymptotics (2)–(3) at $n=\lfloor\delta^{-\beta}\rfloor$ as $\delta\downarrow0$. This bounds from below the window index after which a fixed-tolerance GOE rigidity fit could hold for *all* later windows. It gives no infinite sequence of failures for one positive $\delta$.

### Theorem B. Fixed-shape criterion

For a fixed triangle let $M_s(u)=N(u+s)-N(u)$. Average over starts in $I_n$ for which the intervals used lie inside $I_n$, dividing by the length of the allowed set of starts. Write

$$
 P_n(s)=\operatorname{avg}_u {\bf1}_{M_s(u)=0},\qquad
 A_n(s)=\operatorname{avg}_u (M_s(u+s)-M_s(u))^2 .
$$

Use subscript G for expectations in the unit intensity bulk GOE process. The following are equivalent.

1. The empirical successive gap measure converges weakly to the GOE successive gap law, and $D_n(L)\to D_{\rm G}(L)$ for every fixed $L>0$.
2. $P_n(s)\to P_{\rm G}(s)$ and $A_n(s)\to A_{\rm G}(s)$ for Lebesgue-almost every $s>0$.

The two equivalences hold separately. The limits of the three functions of length are then locally uniform on positive lengths. Section 7 gives a third equivalent condition for rigidity using a weighted squared spectral sum. No uniform second-moment assumption on the raw counts is imposed. Neither count limit is inferred from classical ergodicity.

## 2. An estimate on the lattice

Set $R=\sqrt n$. In estimates, $x$ ranges over $J=[c_0R^2,C_0R^2]$ with arbitrary fixed $0<c_0<C_0$. Use

$$
 \|f\|_{2,J}^2=R^{-2}\int_J|f(x)|^2\,dx .
$$

All constants may depend on the fixed interval and fixed cutoffs. A factor $R^{o(1)}$ may absorb logarithms and the maximal divisor bound at integers $O(R^2)$.

**Lemma 1.** Let $1\le s\le D,\ sD\le R$, $q\in\mathbb Z^2$, $1\le Q=|q|\le c_1 R$, with $c_1>0$ sufficiently small depending on $c_0$. For a fixed $C_1$ let

$$
 F_q(x)=\#\{k\in\mathbb Z^2:\ |\,|k|^2-x|\le C_1s,\quad
                  |\,|k+q|^2-x|\le C_1D\}.
$$

Then uniformly

$$
                   \|F_q\|_{2,J}\ll (sD/R)^{1/2}\log(2R).           \tag{5}
$$

**Proof.** Any contributing $k$ satisfies $|k|\asymp R$ and

$$
 |2k\cdot q+Q^2|\ll D .
$$

The strip contains $O(RD)$ lattice points in the disk of radius $O(R)$, by thickening by one unit and using $D\ge1$. Split into the two signs of the component perpendicular to $q$, assigning zero to either side. It suffices to bound the integral of the square on each side separately. In that square two contributing points $k,k'$ have squared lengths differing by $O(s)$. Their components along $q$ differ by $O(D/Q)$. If $D/Q$ is at least a small constant times $R$, then $|k'-k|\ll D/Q$ directly. Otherwise the strip and the small choice of $c_1$ keep the absolute perpendicular components $\gg R$. Subtracting their squares and dividing by the sum of their magnitudes gives a difference

$$
 O\big((s+(Q+D/Q)D/Q)/R\big)=O(D/Q).
$$

Thus in both cases the difference $h=k'-k$ has length $O(D/Q)$.

The diagonal contributes $O(RD)$ pairs. For nonzero $h$ group dyadically

$$
 |h|\asymp H,\qquad |h/\gcd(|h_1|,|h_2|)|\asymp U,\qquad
 1\le U\ll H\ll D/Q .
$$

Since $|2k\cdot h+|h|^2|\ll s$, the direction of $h$ lies within angular distance

$$
 \theta=C_2(Q+D/Q+s/H)/R
$$

of one of the two directions of $q$. Indeed the cosines of the angles of $k$ with $q,h$ are respectively $O((Q+D/Q)/R)$ and $O((H+s/H)/R)$. For large right hand side the assertion just uses the full circle. Distinct oriented primitive directions of size $\asymp U$ have separation $\gg U^{-2}$ by the integer determinant, with opposite directions separated by $\pi$. There are therefore $O((1+U^2\theta)H/U)$ possible $h$.

For fixed $h$ the allowed values of $k\cdot h$ are multiples of the gcd and occupy an interval of length $O(s)$. Each such line has lattice spacing $\asymp U$. The number of $k$'s is $O((1+sU/H)R/U)$. Multiplying, the pair count in the group is

$$
 \ll R(H/U^2+s/U+H\theta+sU\theta)\ll RD .
$$

For the last bound, $H\theta\ll D$ and
$sH\theta\ll(sD+sD^2/Q^2+s^2)/R\ll D$ by $sD\le R$. There are $O(\log^2(2R))$ groups. Each pair contributes an overlap in $x$ of length at most $2C_1 s$. This proves (5). $\square$

## 3. Stability of the staircase

Write $N_B^e(x)=\#\{j:E_j(B)\le x\}$, before unfolding.

**Proposition 2.** For each such $J$,

$$
 \|N_B^e-N_0^e\|_{2,J}\ll \mathcal E,\qquad
 \mathcal E=
 \begin{cases}
  (\log R)^{-1}&\text{under (1)},\\
  R^{-\epsilon/2+o(1)}&\text{under the stronger power bound}.
 \end{cases}                                                        \tag{6}
$$

**Reduction to finitely many modes.** Extend functions on $T_*$ by odd reflection in the diagonal and odd reflection in each coordinate to the torus $(\mathbb R/2\pi\mathbb Z)^2$. Multiply the extension by $1/\sqrt8$ to preserve norm. The resulting subspace is odd in each coordinate and antisymmetric under their exchange. The unperturbed basis consists of normalized restrictions of
$\sin(mx)\sin(ly)-\sin(lx)\sin(my)$, $m>l>0$ integers, of energy $m^2+l^2$. Completeness follows by the torus Fourier expansion.

Let $P$ be the unperturbed projection through $C_3 R^2$, with $C_3$ large compared with $C_0+1$, and $P^\perp=1-P$. For $u=Pu$ the norm of the strong perturbation $-B:\nabla^2 u$ is $O(\delta R^2)\|u\|$, by the torus expansion for second derivatives and restriction. The cross term against $v=P^\perp v$ in the form domain is bounded by $C\delta R^2\|u\|\|v\|$ by integration by parts, since the unperturbed cross term vanishes. The high block of $H_B-x$ is bounded below by $cR^2$ by ellipticity. Completing the square and using the variational principle gives

$$
 N_{P,B}(x)\le N_B^e(x)\le N_{P,B}(x+\eta),
       \qquad \eta=C_4\delta^2 R^2,                                \tag{7}
$$

where $N_{P,B}$ counts eigenvalues of the compression on $P$. Indeed the full form dominates the shifted low form plus a strictly positive high form. We can work throughout on a slightly enlarged $J$ for this fixed cutoff.

**Fourier coefficients of the reflected perturbation.** With $B_{11}=-B_{22}=b,\ B_{12}=B_{21}=c$, the extended form on the symmetry subspace has matrix field

$$
 \widetilde B(x,y)=
 \begin{pmatrix} b f& c g\\c g&-b f\end{pmatrix},\quad
 f=\operatorname{sgn}(\cos y-\cos x),\quad
 g=\operatorname{sgn}(\sin x)\operatorname{sgn}(\sin y).
$$

This follows by conjugating $B$ by the reflection matrices in the eight chambers. Boundaries have measure zero. Both multipliers have zero average. Since
$f=\operatorname{sgn}\sin((x+y)/2)\operatorname{sgn}\sin((x-y)/2)$,
their Fourier coefficients, with exponent $e^{iq\cdot x}$, are

$$
 \widehat f(q)=\frac{-4}{\pi^2(q_1+q_2)(q_1-q_2)}
   \quad(q_1\pm q_2\text{ odd}),\qquad
 \widehat g(q)=\frac{-4}{\pi^2 q_1q_2}\quad(q_1,q_2\text{ odd}),
$$

zero otherwise. For the half-angle identity one can first expand on the $4\pi$-torus, where odd harmonics in the two factors give precisely the stated integer frequencies. Equivalently take products of Fejér sums and use bounded convergence.

Let $w_q=|\widehat f(q)|+|\widehat g(q)|$. On $|q|\le C_5 R$ these satisfy

$$
 w_0=0,\qquad w_q\ll (1+|q|)^{-1},\qquad
 \sum w_q\ll\log^2(2R),\qquad
 \#\{q:w_q>y\}\ll y^{-1}\log(2R)\quad(y>0).                         \tag{8}
$$

The last two estimates follow by summing over pairs of nonzero integers in the two product denominators. The matrix of the perturbation in normalized plane waves $k,l$ has entry $k^t\widehat{\widetilde B}(k-l)l$, bounded on the cutoff by $Ct w_{k-l}$, $t=\delta R^2$. We use the full plane-wave matrix only for norm and rank bounds, compressing back to the symmetry subspace. In particular the zero coefficient refers to plane waves. Matrix elements within degenerate eigenspaces may be nonzero.

**Inertia estimate.** Take $\rho=(\log R)^{-3}$ under (1), or $\rho=R^{-\epsilon}$ for the power bound. Remove the unperturbed energies within $\rho$ of $x$ from both compressed matrices. The error in comparing their counts is bounded by twice the dimension removed, by interlacing. Its $\|\cdot\|_{2,J}$ norm is $O(\sqrt{\rho\log R})$. Indeed the deleted intervals around distinct integers are disjoint for large $R$, and the sum of squared multiplicities is bounded by $\sum_{m\le C_3R^2} r_2(m)^2\ll R^2\log R$, proved independently in Section 5. Here $r_2$ counts all ordered signed representations. We also use $r_2(m)\le4\tau(m)=R^{o(1)}$ for positive $m\ll R^2$, where $\tau$ counts divisors.

On the remaining space apply congruence by $|H_0-x|^{-1/2}$. The reference matrix becomes a sign matrix with eigenvalues $\pm1$. Let $Z$ denote the conjugated perturbation. If $Z=Z_1+Z_2+Z_3$ with Hermitian parts, $\|Z_1\|_{\rm op}\le1/4$, then the absolute difference in nonpositive inertia is bounded by

$$
               \operatorname{rank}Z_2+4\|Z_3\|_{\rm HS}^2 .          \tag{9}
$$

In fact remove eigencomponents of $Z_3$ of modulus at least $1/2$ as a rank perturbation. All smaller ones together with $Z_1$ leave the sign counts unchanged. Use the usual Hilbert–Schmidt norm. Compression cannot increase the three bounds.

Partition retained plane waves into distance shells labelled $s=1,2,4,\ldots$, where the first shell has $\rho<|\,|k|^2-x|<2$, and others have distance in $[s,2s)$. Use shell pairs $s\le D$, including transposes, and write $T_0=(1+t)/\rho$. Then $T_0\ll R^{1/2}(\log R)^{-5}$ under (1), or $T_0\ll R^{1/2-\epsilon}$ for the power bound. The normalized entries are bounded by

$$
                 C M w_q,\qquad M=T_0/\sqrt{sD},\quad q=l-k.        \tag{10}
$$

There are $O(\log^2 R)$ shell pairs. The following rules use symmetric masks, so all three pieces are Hermitian. The radial shells commute with the projection onto the symmetry subspace. For an off-diagonal pair we label the wave in the smaller distance shell by $k$ before assigning the shift, and include the transpose with it.

* When $sD>R$, the block norm is $O(M\log^2(2R))$ by row and column sums from (8). Summed over these pairs the norms are $o(1)$.
* For $sD\le R$ and $|q|>c_1R$, each entry is $O(M/R)$. The two shells have at most $sR^{o(1)},DR^{o(1)}$ members, by the integer multiplicity bound. Thus the block norm is at most $T_0 R^{-1+o(1)}$. These and the preceding blocks comprise $Z_1$.
* For the remaining shifts with $M w_q>1$, put the entries into $Z_2$. For each shift the rank is at most the number of entries, bounded up to a factor of two by $F_q(x)$ in (5). For $M w_q\le1$ put the entries into $Z_3$. Their squared Hilbert–Schmidt contribution is bounded by $C M^2 w_q^2 F_q(x)$ per shift and pair. The entries in the full matrix are disjoint before compression, counting each orientation just once.

For the last two costs combined, (5), Minkowski and (8) give per shell pair an $L^2$ bound

$$
 \ll \sqrt{sD/R}\log(2R)\sum_q\min(1,M^2w_q^2)
 \ll \sqrt{sD/R}\, M\log^2(2R).
$$

Indeed integrate $\#\{q:w_q>\sqrt v/M\}$ for $0<v<1$. The zero shift is absent. Summing (9) now costs $O(T_0R^{-1/2}\log^4(2R))$. Adding the deleted modes proves (6) for the compression. For (7), the extra reference shift $N_0^e(x+\eta)-N_0^e(x)$ costs $O(\sqrt\eta R^{o(1)})$ by the same integer argument. This proves (6). $\square$

## 4. Transfer to the requested windows

Let $N_B$ now count unfolded levels. The determinant of $I+B$ is $1-\delta^2$. Thus $a_B=a+O(\delta^2)$, and $b_B=b_0+O(\delta)$ by the distortion of side lengths. With the constants dropped, $W_B-W_0=O(\delta^2R^2+\delta R)=O(R^{-1/2})$ throughout any fixed positive energy band comparable to $R^2$. Derivatives there are bounded above and away from zero. Changing variables in (6) and accounting for the reference shift by the integer argument yields on every fixed unfolded band $J'$ of the same type

$$
 \|N_B-N_0\|_{2,J'}\ll\mathcal E,\qquad
 R^{-2}\int_{J'}|N_B-N_0|\ll\mathcal E^2 .                           \tag{11}
$$

For the second inequality the difference is integer-valued. The reference disk count gives $N_0^e(x)=ax+O(\sqrt x)$ by unit-square comparison and removal of axes and diagonals. Hence $x_n(0)=n+O(R)$, $x_{2n}(0)=2n+O(R)$. Min-max and the coefficient estimates move these endpoints by $O(1+t)$, so $d_n=n+O(R)$ uniformly.

Use $J'$ wide enough to contain both windows with margin comparable to $n$. The total length of the intervals between $x_j(B)$ and $x_j(0)$, $n\le j\le2n$, is bounded by $\int_{J'}|N_B-N_0|$. Indeed at a cut all separated ordered index pairs cross in the same direction. Thus the average absolute gap change is $O(\mathcal E^2)$.

At $B=0$ the distinct energies are sums of two squares with a positive unequal representation. Only squares and twice squares could be lost from the full set. The energy endpoints are $X+O(R),2X+O(R)$ where $X=n/a$. Landau's theorem [2] gives $K_{\rm LR} X/\sqrt{\log X}\,(1+o(1))$ distinct energies in the window. The number of pairs of distinct represented integers up to $3X$ with separation at most $H$, $1\le H\ll X$, is $O(HX/\log X)$ by [2, Theorem 3.2 and (3.2)]. Since the unfolding derivative is bounded below, all but $o(n/\sqrt{\log n})$ positive reference gaps exceed $2z_n$. The number of gaps whose change exceeds $z_n$ is $O(n\mathcal E^2/z_n)=o(n/\sqrt{\log n})$ under either choice of cutoffs. This proves (2), including the stated moving thresholds. The mean is $d_n/n$.

For rigidity, view the best-line residual as an orthogonal projection in $L^2([0,L],dv/L)$ onto the complement of the affine functions. Its norm is at most one as an operator. On the perturbed set of starts, the difference of the square roots of the averaged squared residuals for $N_B,N_0$ is $O(\mathcal E)$ by (11), Fubini and the reverse triangle inequality. Take $0<L\le n^{1/3-\kappa}$. For the reference spectrum any such interval contains at most $(1+L)R^{o(1)}$ levels by the divisor bound. Its squared residual is therefore $O((1+L)^2 R^{o(1)})$ uniformly, by subtracting the initial constant. Changing back to reference endpoints and denominator for this reference average costs $O((1+t)(1+L)^2R^{-2+o(1)})$ in squared residual. In particular

$$
 |\sqrt{D_{n,B}(L)}-\sqrt{D_{n,0}(L)}|
 \ll \mathcal E+(1+L)R^{-3/4+o(1)}.                                 \tag{12}
$$

## 5. Computing the reference rigidity

For a finite multiset $Y$ of positions, extend its counting staircase to the entire line. Let the normalization be $d>0$ and average over all starts with measure $du/d$. Denote the resulting rigidity by $\mathcal D(L)$. Write

$$
 V(r)=\frac1d\int_{\mathbb R} M_r(u)^2du
      =\frac1d\sum_{y,y'\in Y}(r-|y-y'|)_+ .
$$

Then

$$
 \mathcal D(L)=\mathcal T V(L)
 :=2\int_0^1(1-2v+v^3)V(Lv)\,dv
 =\frac1d\sum_{y,y'\in Y}K_L(y-y').                               \tag{13}
$$

To see this, the affine projection kernel for normalized measure on the unit interval is $p(v,w)=1+12(v-1/2)(w-1/2)$. The squared residual equals half the double integral of $p$ times squared differences of the function, since the rows integrate to one. Average over starts and integrate $p(w+v,w)$ over $0\le w\le1-v$, obtaining $2(1-2v+v^3)$. Integration against $(Lv-|y-y'|)_+$ gives the kernel in (3). Quadratic terms in $V$ vanish under $\mathcal T$.

Use $Y=(x_j(0))_{n\le j\le2n}$, $d=d_n(0)$. In the interior the omitted levels contribute just a constant. The two extra boundary strips of starts cost $O(L(1+L)^2R^{-2+o(1)})$, and the denominator change has the same bound, by the local divisor estimate. For $L\le n^{1/3-\kappa}$, replacing $d$ by $n$, replacing the energy window by $X<m\le2X$ with complete multiplicities, and replacing unfolded differences by $a(m-m')$ altogether cost $O((1+L)^2R^{-1+o(1)})$. Indeed there are $O(R)$ endpoint levels affected by the disk estimate, each level has only $(1+L)R^{o(1)}$ potential partners, and the kernels are $O(L)$ and uniformly Lipschitz in distance, with arguments changing by $O((1+L)/R)$ on potential partners. The derivative bound follows from the polynomial including its zero at the support edge. Replacing the multiplicities by $r_2(m)/8$ has the same error, since only $O(R)$ integers on axes or diagonals are exceptional. This gives

$$
 D_{n,0}(L)=
 \frac{ K_L(0)S_0+2\sum_{1\le h<L/a}K_L(ah) S_h}{64 n}
            +O((1+L)^2R^{-1+o(1)}),\qquad
 S_h=\sum_{X<m\le2X}r_2(m)r_2(m+h).                                \tag{14}
$$

Extending the upper endpoint in $S_h$ adds at most $O(h R^{o(1)})$ terms counted with multiplicity per shift. Its contribution is $O((1+L)^3R^{-2+o(1)})$.

For fixed $h\ge1$, the classical shifted sum asymptotic [3, (2)] gives $S_h=c(h)X+o(X)$. For an elementary bound sufficient on the shorter part of (4), set $u=k'-k=g v$, $g>0$, $v$ primitive, for points with $|k'|^2-|k|^2=h$. Then $g\mid h$, $0<|v|\ll R/g$, and $2k\cdot u=h-|u|^2$ gives $O(1+R/|v|)$ choices of $k$ in the disk. Summing gives $S_h\ll R^2\sum_{g\mid h}1/g$ for $1\le h\le n^{1/3}/a$. Thus the total off-diagonal term in (14) is $O(L^2)$, since the divisor sum has bounded average.

For clarity we derive the diagonal through the constant term. By the two-squares formula $r_2(m)/4=(1*\chi)(m)$, the Dirichlet series of $r_2(m)^2/16$ is $\zeta(s)^2 G(s)$ where

$$
 G(s)=\frac{L_\chi(s)^2}{(1+2^{-s})\zeta(2s)} .
$$

Indeed the factors for $p=2,p\equiv1,p\equiv3\bmod4$, respectively, with $z=p^{-s}$, are $1/(1-z),(1+z)/(1-z)^3,1/(1-z^2)$ for the full series. If $g(m)$ are the coefficients of $G$, then

$$
 \sum_{m\le y}g(m)=O(\sqrt y\log(2y)),\qquad
 \sum_{m\le y}|g(m)|\ll y\log(2y).
$$

The coefficients of $L_\chi^2$ sum to $O(\sqrt y)$ by splitting the hyperbola at $\sqrt y$ and using bounded character sums. Convolve with $\mu(k)$ on squares $k^2$ and $(-1)^j$ on powers $2^j$ to get the first bound. Majorize the character convolution by the divisor function for the second.

In the convolution of $g$ and $\tau$ up to $Y$, first take $m\le\sqrt Y$ for the $g$ index. Use
$\sum_{l\le y}\tau(l)=y\log y+(2\gamma-1)y+O(\sqrt y)$
by the elementary hyperbola method. The error sums to $O(Y^{3/4}\log(2Y))$. For $m>\sqrt Y$, sum first over $\sqrt Y<m\le Y/l$ for $l\le\sqrt Y$, costing $O(Y^{3/4}\log^2(2Y))$ by the signed bound. Partial summation extends the main-term sums to $G(1),G'(1)$ with error $O(Y^{3/4}\log^2(2Y))$ after multiplication by the main factors. As $G(1)=1/4$ and $G'(1)/G(1)=b_*-2\gamma+1$, we get

$$
 \sum_{m\le Y}r_2(m)^2=4Y(\log Y+b_*)+O(Y^{3/4}\log^2(2Y)).
$$

Consequently $S_0=4X(\log X+2\log2+b_*)+o(X)$. Since $K_L(0)=L/15$, (14) proves (3) at the reference shape. On compact positive length intervals the reference square root is $O(\sqrt{\log n})$, so multiplying the error in (12) by the sum of square roots gives $o(1)$. This proves (3) throughout (1).

**Growing intervals.** To obtain (4) beyond $o(\log n)$ we use the quantitative shifted estimate [3, Theorem 1.1, first range]. It gives

$$
 S_h=c(h)X+O_\alpha(X^{2/3}h^\alpha)
 \quad(1\le h\le n^{1/3-\kappa}/a)
$$

for any $\alpha>0$. Indeed $h^{3/2+3\theta}\le X$ here for large $n$, even with the trivial admissible bound $\theta=1/2$ for the exponent in [3]. For $1\le L\le n^{1/3-\kappa}$ the resulting error is $O_\alpha(L^{2+\alpha}n^{-1/3})=o(L)$ by taking $\alpha<\kappa$. The geometric error in (14) is also $o(L)$.

Put $k(z)=K_1(z)$, $Y_0=L/a$. The kernel has $\int_0^\infty k=0$ by (13) applied to the quadratic $V$, or direct integration. On the positive half-line it is compactly supported and $C^2$. The trapezoid rule with step $r/Y_0$ gives

$$
 \sum_{d\ge1} k(rd/Y_0)=-k(0)/2+O(r/Y_0),\qquad 1\le r\le Y_0 .
$$

The same expansion holds with factor $(-1)^d$ inside the sum, by twice the sum at step $2r/Y_0$ minus the original sum. The trapezoid error follows by integrating the linear interpolation error on each cell, and is valid also when the doubled step is between one and two.
Writing $h=rd$, the elementary identity
$c(h)=8\sum_{rd=h}(-1)^{rd+d}/r$
follows by separating the powers of two in the divisor sum. The sign is positive for odd $r$ and $(-1)^d$ for even $r$. Therefore

$$
 \sum_{1\le h<L/a} c(h)K_L(ah)
 =8L\sum_{r\le Y_0}\frac1r\left(-\frac{k(0)}2+O(r/Y_0)\right)
 =-\frac{4L}{15}\log L+O(L).
$$

The diagonal and the shifted main term now give $D_{n,0}(L)=L\log(n/L^2)/(30\pi)+O(L)$ for the growing range. For the stated lengths below one, (14) and the elementary off-diagonal bound give $L\log n/(30\pi)+O(L)$. The reference square root is comparable to $\sqrt{L\log n}$ in both ranges, and (12) is little-oh of this uniformly, including the smaller power-law cutoff when applicable. This proves (4) and finishes Theorem A.

## 6. Fixed shapes and the two count tests

Here $T$ is fixed. We use the two-term Dirichlet Weyl law for polygons [4],
$N^e(E)=a_T E-b_T\sqrt E+o(\sqrt E)$. In particular

$$
 d_n\sim n,\qquad
 \sup_{u\in[n/2,3n]}\#\{j:x_j\in[u,u+C]\}=o(\sqrt n)
                                                                    \tag{15}
$$

for fixed $C$, by subtracting the law at the two ends with an extra unit of margin. The billiard nonperiodicity condition is also transparent here. For each finite side word the unfolded endpoint for a periodic orbit through an interior point is a fixed reflected image of that point. A nonzero displacement fixes a direction and a zero displacement cannot give a positive unfolded length. Vertex and tangent singularities are null. Countably many words give zero phase volume. This argument concerns periodic trajectories and supplies no chaotic spectral law.

For the void fraction,

$$
 (d_n-s)P_n(s)=\sum_{j=n}^{2n-1}(g_j-s)_+ .
$$

Subtract this from $\sum g_j=d_n$. Thus the gap test is exactly convergence of the expectations of $\min(g,s)$, since the stationary GOE void probability is $1-\mathbb E_{\rm gap}\min(g,s)$. Here “gap” denotes the forward gap at a typical point (Palm sampling). The stationary identity follows by assigning empty starts to the interval between successive points containing them. Each gap $g$ contributes $(g-s)_+$ length and the points have intensity one. The mean Palm gap is one by the same partition at $s=0$. These expectations are 1-Lipschitz in $s$, so convergence almost everywhere promotes to local uniform convergence. Their right derivatives give the gap survival probabilities. More explicitly, tightness follows from $d_n/n\to1$, and every weak subsequential limit agrees on all the bounded functions $\min(g,s)$, which determine a probability on $[0,\infty)$. This proves the gap assertion in both directions.

For the remaining assertions take $Y=(x_j)_{n\le j\le 2n}$, $d=d_n$, and use whole-line averages as in (13), writing $\mathcal A(s)$ for the whole-line adjacent-count square. The differences from $D_n,\ A_n$ tend to zero locally uniformly in positive lengths. Indeed, on admissible starts the truncated counts yield the same observables up to null endpoints. For lengths bounded by $C$, the extra strips have bounded length and the integrands are bounded by a constant times the square of the local count in length $2C+2$, hence $o(n)$ uniformly by (15). The relative normalization adjustment $O(1/n)$ times the supremum $o(n)$ also vanishes. These estimates account for possible multiplicities at the cuts.

## 7. A form factor characterization with both endpoints controlled

On $0<t<\infty$ define

$$
 d\mu_n(t)=\left|\sum_{y\in Y}e^{ity}\right|^2\frac{dt}{\pi d},
 \qquad d\mu_{\rm G}(t)=S(t/(2\pi))\frac{dt}{\pi},
 \qquad w(t)=\frac{t^2}{(1+t^2)^2}.
$$

The GOE target uses the standard bulk two-level structure factor including self pairs [5],

$$
 S(v)=
 \begin{cases}
 2v-v\log(1+2v),&0\le v\le1,\\
 2-v\log((2v+1)/(2v-1)),&v>1 .
 \end{cases}
$$

Only its boundedness and nonnegativity matter below. The half-line conventions use angular frequency, with both signs already counted. The third condition equivalent to the rigidity limit in Theorem B is

$$
                w\mu_n\ \Longrightarrow\ w\mu_{\rm G}
        \quad\text{as finite measures on }[0,\infty],               \tag{16}
$$

where the interval includes the endpoint at infinity, and the target assigns zero mass to both endpoints. Here and below one can discard finitely many initial windows to guarantee positive denominators.

Put

$$
 \begin{aligned}
 U_r(t)&=2(1-\cos rt)/t^2,\\
 H_L(t)&=\frac1{t^2}\min_{\alpha,\beta\in\mathbb C}
              \int_0^1 |e^{itLv}-\alpha-\beta v|^2\,dv,\\
 J_s(t)&=16\sin^4(st/2)/t^2 .
 \end{aligned}
$$

By Plancherel for interval counts, $V(r)=\int U_r\,d\mu_n$. Also

$$
 \mathcal D(L)=\int H_L\,d\mu_n,\qquad
 \mathcal A(s)=\int J_s\,d\mu_n.
$$

Indeed $\mathcal T U_{\cdot}(t)(L)=H_L(t)$ by the projection calculation in (13), and $4U_s-U_{2s}=J_s$ by differencing the two adjacent counts. The same formulas give the GOE expectations with $\mu_{\rm G}$ by the bulk covariance formula. There $V$ can use centered counts since its $r^2$ mean term is killed by both operations. In particular $D_{\rm G}(L)=O(L)$, $A_{\rm G}(s)=O(s)$ by scaling, since $H_1,J_1$ are integrable.

Here are the needed properties of the weights.
* $H_L/w$ extends continuously and strictly positively to the compactified interval, with limits $L^4/720$ and 1. At zero project the Taylor expansion, using that the residual of $v^2$ is $v^2-v+1/6$ with squared norm $1/180$. At infinity the two projection coefficients vanish by integration by parts. Positivity inside follows because a nonconstant exponential cannot be affine.
* $J_s/w$ has limit $s^4$ at zero and is bounded uniformly for lengths in compact sets. Its integral in $s$ over any bounded measurable $E\subset(0,\infty)$ of positive length extends continuously to infinity with value $6|E|$, by $16\sin^4(z/2)=6-8\cos z+2\cos 2z$ and the Riemann–Lebesgue lemma. This integrated weight has a strictly positive minimum on the compactification, since each interior frequency has a discrete zero set in $s$.
* The first extension is jointly continuous for $L$ in compact positive intervals. For the second weight, joint continuity holds up to zero on every bounded frequency interval.

It follows that (16) gives both limits locally uniformly. For $J_s/w$, first discard the high tail by tightness away from infinity, then use uniform approximation by a finite mesh in $s$.

**Necessity from rigidity.** Convergence at any one $L>0$ bounds the masses of $w\mu_n$. Extract a weakly convergent subsequence on the compactification, with limit $\nu$. If the rigidity converges almost everywhere to the target, continuity gives

$$
                  \int (H_L/w)\,d\nu=D_{\rm G}(L)\quad (L>0).
$$

Positivity and the $O(L)$ bound as $L\downarrow0,\ L\to\infty$ exclude atoms at infinity and zero, respectively. Write $\mu=\nu/w$ in the interior. We have

$$
                       \mu([u,2u])\ll u \qquad(u>0),                \tag{17}
$$

by taking $L=1/u$ and using $H_L(t)=L^2 H_1(Lt)$ with a positive minimum of $H_1$ on $[1,2]$. The same bound holds for $\mu_{\rm G}$. Define

$$
                    V_*(r)=\int U_r(t)\,d(\mu-\mu_{\rm G})(t).
$$

It is continuous, even, and $O(|r|)$ by summing the dyadic bounds against $\min(r^2,4/t^2)$. Thus $\mathcal T V_*=0$ by absolute integration.

For the Euler derivative $D=L\,d/dL$ and $I_j f(L)=\int_0^1 v^{j-1}f(Lv)\,dv$, we have $(D+j)I_j f=f$. Hence on positive lengths

$$
 (D+1)(D+2)(D+4)\mathcal T f=-2(D-2)f
$$

in distributions, using $\mathcal T=2(I_1-2I_2+I_4)$. Consequently $V_*=cL^2$ there, and linear growth forces $c=0$. Its second derivative on the entire line is twice the cosine transform of $\mu-\mu_{\rm G}$ in tempered distributions. This follows by testing against a Schwartz function and integrating by parts for each frequency, justified by (17) and the bound on $U_r$. Fourier injectivity on even extensions gives $\mu=\mu_{\rm G}$. Every subsequential limit is therefore the target.

**Necessity from adjacent counts.** Suppose $\mathcal A_n(s)\to A_{\rm G}(s)$ almost everywhere, with $n$ displayed on the whole-line statistic. Some measurable subset $E$ of $[1,2]$ of positive measure has $\sup_n\mathcal A_n(s)\le C$ throughout. To see this, take the union over integer $C$ of these sets. Integration over $E$ and the positive minimum above bound the masses of $w\mu_n$. Take a subsequential limit $\nu$ again. The mass bound implies boundedness of $\mathcal A_n$ on every compact length interval. For any such interval $I$ of positive length, dominated convergence gives

$$
 \int_I A_{\rm G}(s)ds
 =\nu(\{0\})\int_I s^4ds+6|I|\nu(\{\infty\})
           +\int_I\int_{(0,\infty)} J_s(t)\,d\mu(t)\,ds .
$$

The end masses vanish using $I=[r,2r]$ at large and small $r$. Interior integrals are continuous in $s>0$ by bounded convergence with respect to $\nu$. Thus they equal $A_{\rm G}(s)$ everywhere. Take $s=1/u$ and use $J_1>0$ on $[1,2]$ to obtain (17). Now $4V_*(s)=V_*(2s)$, and iteration with the linear bound gives $V_*=0$. Fourier injectivity finishes as before. This proves (16) and Theorem B. $\square$

The control at both ends of the frequency interval matters. Convergence tested only on bands separated from zero and infinity would leave two possible contributions to the rigidity undetermined. Also, the argument recovers a weighted limit. It does not assert convergence of the unweighted two-point measure at frequency zero.

## 8. Dependencies, context and remaining question

The spectral perturbation bound (6) and its use for (2)–(4) are the main proposed contribution. Theorem B supplies a separate fixed-triangle reduction. The affine projection formula, the GOE target, and the following outside results are inputs.

1. Generic ergodicity for polygons with a prescribed number of vertices, as stated in [arXiv:chao-dyn/9709006, p. 4, item (ii)](https://arxiv.org/pdf/chao-dyn/9709006#page=4). We use it for existence in open shape annuli only.
2. [Quantum Ergodicity for Point Scatterers on Arithmetic Tori, Theorems 3.2–3.3 and (3.2)](https://arxiv.org/pdf/1311.1396#page=8) for the classical sieve upper bound and the Landau count. These concern representability without multiplicity.
3. [The additive problem for the number of representations as a sum of two squares, equations (1)–(2) and Theorem 1.1](https://arxiv.org/abs/2009.01667) for the shifted counts with multiplicity in (3) and the growing-length extension (4). The elementary two-squares identity also follows by factoring in the Gaussian integers.
4. [Pólya's conjecture for Euclidean balls, discussion around (1.4)](https://arxiv.org/pdf/2203.07696#page=3) and the spectral asymptotics reference cited there for the polygonal two-term Weyl law. It is used for fixed-shape boundary strips only.
5. [On the Spectral Form Factor for Random Matrices, (1.3) and the discussion of the unfolded two-point function](https://arxiv.org/pdf/2109.06712) for the normalization of the bulk target. The target is the infinite bulk process throughout.
6. Background for the [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002547/) includes the numerical studies [Quantum chaos in triangular billiards](https://arxiv.org/abs/2110.04168) and [Generic spectral properties of right triangle billiards](https://arxiv.org/abs/nlin/0011034). Neither numerical data set enters the proof.

Standard analytic tools used include the variational principle for closed Dirichlet forms, finite-dimensional inertia and interlacing, Fourier series and Plancherel, weak compactness of bounded positive measures on a compact metric space, uniqueness of the tempered Fourier transform, and the elementary divisor bound. The exact verifier tests finite identities and examples. It does not certify asymptotic quantifiers, external theorems or novelty.

For any fixed scalene triangle, $\delta$ is strictly positive and (1) eventually fails. The outstanding problem is to prove the two limits of Theorem B for every fixed triangle with the hypotheses of the card, or to violate at least one required limit for such a single triangle. No choice of a single triangle follows from the varying annuli, which contract to an excluded shape.

## 9. A finite certificate for the actual Dirichlet operator

There is also an independently reproducible finite example, with its own explicit shape bound independent of the asymptotic constants in (1). For **every** $0\le\delta\le1/(1000n)$ at $n=65536$,

$$
 \#\{n\le j<2n:g_j\le1/200\}=28981,\qquad
                       D_n(1/4)>\frac{21}{10}\,(1/4)/15 .                      \tag{18}
$$

By the existence argument of Section 1 this includes ergodic scalene triangles with all angles irrational relative to $\pi$.

Here are the exact checks behind (18). Enumerate $m>l>0$ with $m^2+l^2\le6n$, with multiplicities $p(e)$. This contains more than $2n$ levels. The two reference endpoints are $e_-=167765,e_+=335029$. There are 36555 distinct energies in $(e_-,e_+]$, and $\sum_{e_-<e<e_+}p(e)^2=160899$. Write $\delta_0=1/(1000n)$. For every index in the window, min-max gives $E_j(B)\in[(1-\delta_0)e,(1+\delta_0)e]$ at reference energy $e$. On this entire band
$1/3<W'_B<2/5$, since $3/8<a_B=\pi/(8\sqrt{1-\delta^2})<2/5$,
$b_B\le(2+\sqrt2)/(4\sqrt{1-\delta})<1$ and the energies exceed $10^4$. Elementary bounds $3<\pi<22/7,\ \sqrt2<3/2$ suffice.

Thus each group with a single reference energy has diameter at most $u=(2/5)2\delta_0e_+<1/200$ and different groups are separated by at least $(1-2\delta_0 e_+)/3>1/4$. This proves the count by subtracting the number of transitions from $n$. Put $L=1/4$. Intervals of length $L$ cannot meet two groups. For the strictly interior groups all starts meeting them are admissible. Their integrated contributions are given exactly by (13) before division by the length of the start window. The other contributions are nonnegative. Each interior ordered pair contributes at least

$$
 k_-=\frac L{30}(1-u/L)^3(2-9u/L-3(u/L)^2)>0,
$$

by bounding both positive factors. Since $d_n-L\le (2/5)(e_+-e_-+2\delta_0 e_+)$, direct rational substitution gives $160899\,k_- / [(2/5)(e_+-e_-+2\delta_0 e_+)]>(21/10)L/15$, proving (18).

For comparison $0\le S\le1$ in Section 7. On $[0,1]$ the first formula increases to $2-\log3<1$ (its derivative is decreasing and still positive at one). For $v>1$, expand $\log((1+x)/(1-x))$ at $x=1/(2v)$ to bound $v\log((2v+1)/(2v-1))$ between 1 and $\log3$. Hence $D_{\rm G}(L)\le L/15$, by comparison with constant structure factor one, which gives $V(r)=r$ by Plancherel. Likewise $\operatorname{Var}_{\rm G} M_s\le s$, so $\mathbb E_{\rm G}[M_s(M_s-1)]\le s^2$. Adjacent pairs of gap at most $z<s$ contribute at least $2(s-z)\Pr_{\rm gap}(g\le z)$ to this expectation by translation averaging. Taking $s=2z$ gives the GOE upper bound $2z=1/100$ at the threshold of (18). These are comparisons to limiting GOE values. A finite-window discrepancy is compatible with pointwise convergence.
