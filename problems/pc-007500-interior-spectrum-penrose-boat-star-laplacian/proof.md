# A low-energy counting law and gap bound for the Penrose boat–star Laplacian

**PC-7500 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

Let $H=D-A$ on the tiles of a Penrose P1 tiling, counting a pair of edge neighbours once, even if the tiles share several edges. Let $\Sigma=\sigma(H)$ and let $\nu$ be the density of states per tile, of total mass one. Use the usual Penrose local isomorphism class. All constants below may depend on this class. The energy scale uses unit hopping.

**Theorem.** There are $c_*>0$, $C<\infty$ and $E_0>0$ such that, for $0<E<E_0$,
$$
 \left|\nu([0,E])-c_*E\right|\le CE^{3/2},
 \qquad
 \left|\nu([0,E))-c_*E\right|\le CE^{3/2}.                       \tag{1}
$$
Consequently, for every interval $I\subset[0,E]$, including singletons and either convention at either endpoint,
$$
 \big|\nu(I)-c_*\,\mathrm{length}(I)\big|\le 2CE^{3/2},
$$
with $\nu(\{0\})=0$ by (1) and continuity from above. This has three consequences.

* Every one-sided window of width $K E^{3/2}$ at sufficiently small $E$ meets $\Sigma$, for one fixed $K$.
* Every complementary interval $(a,b)$ with sufficiently small $a>0$ satisfies $b-a\le K a^{3/2}$.
* The atomic mass at $E$ is $O(E^{3/2})$. For $I\subset[0,E]$ of length $w$ with $E^{3/2}=o(w)$, the mean density $\nu(I)/w$ tends to $c_*$.

For the first conclusion use (1) up to $2E$ and take $K>2^{5/2}C/c_*$. For the gap assertion use the open right window at $a$. We also have $0\in\Sigma$ by closedness. Thus the rescaled sets $E^{-1}(\Sigma\cap[0,E])$ fill $[0,1]$ to Hausdorff error $O(\sqrt E)$, by taking windows to the left. A fixed relative gap cannot recur down a sequence of inflation scales. These are restrictions on the exact spectrum. Arbitrarily thin gaps could still be dense. Neither the existence of an interval nor the density of the interior is proved.

We give the proof, including the regularity argument for this particular discrete operator. Its two main ingredients are as follows.

1. Translations with small internal displacement change the graph only along a bounded number of strips per large box. An initial energy estimate there gives a power rate of approximation by a constant-coefficient resolvent. That rate in turn gives a sharper strip estimate.
2. At a chosen energy, a change of the mass term makes a spectral count on the graph equivalent to a threshold count for a plane operator. Only its low-frequency compression needs a first-order error bound. Coupling to the other frequencies enters quadratically.

The proof uses two passes through the estimates. Lemma 2 suffices for (11) and the first application of (15)–(17), establishing (12). Only this preliminary rate is used in §6. Equation (21) then enables a second application of (15)–(17) in §7.

This addresses the lower-edge direction of Questions 8.1–8.2 in [1]. A qualitative diffusive limit or even $\nu([0,E])\sim c_*E$ alone would give no such control on these short windows. The constants in (1) are existential. All estimates here are asymptotic, with no finite-patch extrapolation.

## 2. The geometric input

We use the following standard facts about Penrose tilings.

* P1, with the substitution of [1, Definition 3.1], belongs to the mutual local derivability class of the Penrose rhombi [1, §1.1]. In particular, after fixed choices of scale and orientation, one obtains P1 by a translation-equivariant rule of bounded radius from the rhomb tiling. We can forget decorations after applying this rule. We only use the rule to transfer **agreement of patches**.
* We use the $A_4$ description of the rhombi [2, §§2–4, especially (10), (11), (29)] and strict ergodicity of the Penrose hull [2, §4]. For clarity, the actual acceptance tests we need are specified below.

It suffices to work first with one nonsingular tiling and its translates. The graph has finite local complexity, bounded degrees, and bounded edge lengths between tile marks. Its spectrum is the same on the hull. Indeed finitely supported approximate eigenvectors are transplantable with their one-step neighbourhoods, and every finite patch recurs by minimality. In particular the passage from a generic cut to an arbitrary member does not require estimates on sites lying exactly on window boundaries.

Lengths are measured in the projection normalization for the rhombi. This choice affects the density per unit area and the diffusion matrix, but leaves the counting measure per tile unchanged. Write $\zeta=\exp(2\pi i/5)$ and
$$
 \Lambda=\{(z,z^\star)=(\textstyle\sum n_j\zeta^j,\sum n_j\zeta^{2j})
                   : n_j\in\mathbb Z,\ \sum_{j=0}^4 n_j=0\}.
$$
We use the same change of scale on both planes to remove the common projection factor. The physical projections of the four basis vectors $e_i-e_4$, $i<4$, and their internal companions generate a full lattice in the product. Indeed the discrete Fourier transform on the real zero-sum space has just the two conjugate pairs of nonzero modes. The rhomb tests are indexed by translates by this lattice of finitely many pairs of faces. Choose distinct $i,j,k$, the first two unordered, and denote the remaining indices by $l,m$. The physical rhombus is

$$
 \tfrac12(\zeta^i+\zeta^j-\zeta^k+[-1,1]\zeta^l+[-1,1]\zeta^m),
$$

with internal acceptance triangle of vertices $0,\zeta^{2i}-\zeta^{2k},\zeta^{2j}-\zeta^{2k}$. Include also the simultaneous negatives. A rhombus translated by $z$ is present when the cut parameter minus $z^\star$ is in its triangle. Repeated descriptions cause no problem. There are 60 tests before lattice translation.

**Lemma 1 (returns and strips).** For $0<h\le1$, every $y\in\mathbb R^2$ admits a translation $p$ with
$$
 |p-y|\le 26/h .
$$
The P1 tiling and its translate by $p$ coincide locally outside a set $F$ which, in each ball of radius $R=1/h$, is covered by at most a constant number of constant-width straight strips. Fixed enlargements of $F$ are allowed, with modified constants. The same conclusion holds in balls of radius $C_0 R$ for each fixed $C_0$.

*Proof.* Multiplication by $\tau=1+\zeta+\zeta^{-1}=(1+\sqrt5)/2$ is an automorphism on the zero-sum integer module, since there $\tau^2-\tau=1$ and the inverse is $\tau-1$. Its companion is $-1/\tau$. Scale the lattice basis by this automorphism to the least power $n$ with $\tau^n\ge 4/h$. Rounding the coordinates of $(y,0)$ in this basis gives errors bounded by $4\tau^n<16\tau/h<26/h$ and $4\tau^{-n}\le h$. Use the resulting physical component as $p$.

A changed test must have its internal anchor within $h$ of one of the sides of the acceptance triangle in anchor coordinates for the original cut. Indeed, translating by $p$ reindexes every lattice face by the same lattice vector, changing the internal test argument by $p^\star$ up to sign. The segment between the two test arguments must cross a side when membership changes. For a side direction $d^\star$, $d=\pm(\zeta^a-\zeta^b)$, put
$$
 L_d(z)=\det(d,z)/\sin(2\pi/5).
$$
This belongs to $\mathbb Z[\tau]$. Its algebraic conjugate is $\det(d^\star,z^\star)/\sin(4\pi/5)$, by expanding the determinant in pairs of powers of $\zeta$. In fact the five normalized sines in the first plane are $0,1,\tau-1,1-\tau,-1$. Thus any nonzero difference of levels times its conjugate has absolute value at least one, by the integer norm $N(a+b\tau)=a^2+ab-b^2$.

In one physical ball of radius $R$, the real levels for a fixed side range over length at most $5R$, and the companion levels of the changed tests over length at most $8h$. Here $|d|,|d^\star|\le2$, $\sin(2\pi/5)>4/5$, $\sin(4\pi/5)>1/2$. Distinct real levels are separated by at least $1/(8h)$. Hence at most 41 lines occur per side, at most $60\cdot3\cdot41$ for the anchors. Enlarge by a fixed distance for the tile diameters, the local rule, and any desired fixed neighbourhood. A larger ball is covered by boundedly many radius-$R$ balls. This proves the lemma. $\square$

In particular for $1\le r\le R$, a ball of radius $C_0 r$ contains $O(r)$ marks near $F$, and the $s$-neighbourhood of $F$ there has area and mark count $O(sr)$ for $1\le s\le r$. All strip assertions below include any fixed neighbourhoods needed for short paths.

## 3. Elementary graph estimates

Choose one interior mark in each prototile, transported with the tile, using a symmetry-invariant choice or a consistent translation rule. Write $x$ also for a marked tile. Marks have uniform separation and covering radius. Use $j u$ for the plane function equal to $u_x$ on the interior of tile $x$. Let $du$ be edge differences with each unoriented edge used once. Then $\|ju\|_2\asymp\|u\|_2$ and $\|du\|_2^2=\langle u,Hu\rangle$. Constants in local estimates can enlarge a ball by fixed factors or fixed distances as indicated. Local edge norms count edges with at least one endpoint in the region.

Two marks within any fixed distance are joined by a uniformly bounded path staying in a fixed neighbourhood. A perturbed segment between interior points avoids vertices and crosses only a bounded number of tiles, by packing. Such paths between boundedly many neighbours per mark have bounded multiplicity. For $U=ju$ this gives

$$
 \|U(\cdot+y)-U\|_2\le C(1+|y|)\|du\|_2 .                         \tag{2}
$$

First prove this for unit or shorter translations by the path bound and integration, then telescope. If $\widetilde U$ is convolution with a fixed smooth unit-ball probability kernel, the $L^2$ norms of $U-\widetilde U$ and $\nabla\widetilde U$ are bounded by $C\|du\|_2$, also locally with a fixed enlargement. This follows by subtracting $U$ inside the convolution with the derivative. Two useful consequences for large $r$ are

$$
 \inf_c\|u-c\|_{2,B_r}\le C r\|du\|_{2,B_{2r}},\qquad
 \inf_c\|u-c\|_{2,B_r}\le C \|du\|_{1,B_{2r}}.                    \tag{3}
$$

For the first use the plane Poincaré inequality on $\widetilde U$ and the tile area bounds. For the second use the two-dimensional $BV$ Poincaré–Sobolev inequality on $U$ on a slightly larger ball. Total variation is bounded by the sum of jumps times shared lengths, at most $C\|du\|_1$. Multiple shared edges enter only this constant. The same bounds hold with plane norms on the left.

We also have, for $F$ of Lemma 1,
$$
 \|u\|_{2,F}^2\le C(R^{-1}\|u\|_2^2+R\|du\|_2^2).                \tag{4}
$$

Tile the plane by squares of side $R$. For each strip in a square integrate the one-dimensional inequality
$\sup |v|^2\le C(R^{-1}\int |v|^2+R\int |v'|^2)$
on normal segments of length comparable to $R$ in an enlarged square, using $\widetilde U$. Integrate along the strip, sum using bounded overlap, and bound the smoothing error by (2). Tiles of marks in the set fit in fixed enlargements. This proves (4).

A graph cutoff $\chi$ between $B_r$ and $B_{2r}$ has differences $O(1/r)$ by bounded edge length. Testing $Hu$ against $\chi^2(u-c)$ and taking real parts yields
$$
 \|du\|_{2,B_r}^2\le C r^{-2}\|u-c\|_{2,B_{3r}}^2
                          + C r^2\|Hu\|_{2,B_{3r}}^2 .            \tag{5}
$$
Indeed the edge expression equals $|d(\chi(u-c))|^2-|d\chi|^2\operatorname{Re}((u_x-c)\overline{(u_y-c)})$, and one uses Young's inequality for the source. Take the cutoff one on the incident edges of the smaller ball. The same estimate holds for fixed nested radius ratios, with adjusted constants.

**Lemma 2 (initial strip energy).** There is a $\beta\in(0,1)$ such that
$$
 \|du\|_{2,F}^2\le C R^{-\beta}
                 (\|du\|_2^2+R^2\|Hu\|_2^2).                   \tag{6}
$$

*Proof.* Write $G(s)$ for the energy on edges incident to marks at distance at most $s$ from $F$. Cover the $r$-neighbourhood by mesh squares of side $r$ meeting it. Apply (5) and the second inequality of (3) on balls covering these squares. In each enlarged ball of radius $O(r)$ the gradient contribution is bounded by $C r^{-2}(\sum |du|)^2$. Split this sum at distance $\epsilon r$ from $F$, using the nearer endpoint. There are $O(\epsilon r^2)$ near edges and $O(r^2)$ others, for $\epsilon r$ larger than a fixed constant. Cauchy–Schwarz on each part and bounded overlap give, with fixed $A>1$,
$$
 G(r)\le C\epsilon G(Ar)+C\{G(Ar)-G(\epsilon r)\}
                      +C r^2\|Hu\|_2^2
$$
whenever $Ar\le R$. The constants are independent of $\epsilon$. Choose $\epsilon$ with $C\epsilon<1/2$ and use $G(\epsilon r)\le G(r)$. This gives
$G(\epsilon r)\le\theta G(Ar)+C r^2\|Hu\|_2^2$ with $\theta<1$. Iterate down from $R$ by the ratio $\epsilon/A$, stopping at bounded radii large enough to cover $F$. Any sufficiently small $\beta>0$ with $\theta<(\epsilon/A)^\beta$ and $\beta<1$ works by the geometric sum. Bounded $R$ is automatic. $\square$

## 4. Averaging a plane operator

Let $\rho$ be the number of tiles per unit area. It is positive and finite. Equivalently it is the spatial mean of $m(x)=1/|\text{tile containing }x|$, since boundary tiles give a perimeter error on large squares. Here and below spatial means can be taken by averaging translates over growing squares. We recall the justification of the operator averages at the end of this section.

Normalize
$$
 J=\sqrt{\rho}\,j,\qquad B=J^*J=\operatorname{diag}(\rho|\text{tile}|),
 \qquad R_t=(I+t^{-2}H)^{-1},\qquad
 \|u\|_t^2=\|u\|^2+t^{-2}\|du\|^2 ,
$$
where $0<t<1$. We will need smallness of the following form on the energy scale $t^2$.
$$
 |\langle u,(B-I)u\rangle|\le C\sqrt t\,\|u\|_t^2 .               \tag{7}
$$

In fact the left side is $\big|\int(\rho-m)|ju|^2\,dX\big|$. Replace $m$ by a translate $m_p$ using Lemma 1 with $h=\sqrt t$. The change in the integral is at most $C(h+t^2/h)\|u\|_t^2$ by (4). From $p$ to an arbitrary $y$ the remaining translation of length at most $26/h$ may be put on $|ju|^2$, at a cost $C(1+1/h)t\|u\|_t^2$ by (2). Averaging $m_y$ yields (7). In particular
$\|R_t^{1/2}(B-I)R_t^{1/2}\|\le C\sqrt t$.

For $\lambda=1,2$ let
$$
 M_\lambda=I+\lambda(B-I),\quad
 Q_{\lambda,t}=t^{-2}H+M_\lambda,\quad
 S_{\lambda,t}=J Q_{\lambda,t}^{-1} J^* .
$$
The case $\lambda=1$ uses area as the mass, up to the common factor $\rho$. By (7), $Q_{\lambda,t}$ lies between $(1\pm C\sqrt t)R_t^{-1}$ in form order, so both operators are well defined for small $t$. Inverting after factoring $Q_{\lambda,t}$ as $R_t^{-1/2}[I+\lambda R_t^{1/2}(B-I)R_t^{1/2}]R_t^{-1/2}$ gives
$$
 \|S_{2,t}-S_{1,t}\|\le C\sqrt t .                               \tag{8}
$$
For $u=Q_{\lambda,t}^{-1}J^*f$ we have
$$
 \|u\|+t^{-1}\|du\|+t^{-2}\|Hu\|\le C\|f\|.                     \tag{9}
$$
Use coercivity first and then the equation with $M_\lambda$ bounded.

Write $T_y$ for translation on the plane, and $S^y=T_y S T_y^*$ for the operator on the translated tiling. For $p$ provided by Lemma 1 and $t\le h\le1$ we claim
$$
 \|S_{\lambda,t}-S_{\lambda,t}^p\|\le C(h^\beta+h+t).             \tag{10}
$$
If (6) holds with $\beta=1$, so does (10).

Here are the transfer details. Denote the two graphs by 1 and 2. Transfer values from 1 to 2 by taking the value at a nearest mark of 1, with identical tiles matched to themselves. Call this map $P_{21}$, and define $P_{12}$ in reverse. They have bounded multiplicity, move marks a bounded distance, and coincide with the identity on common patches away from $F$. On either graph the difference of values used across a transferred edge is a sum along a uniformly short path. In particular
$$
 \|J_2P_{21}u-J_1u\|\le C\|d_1u\| ,
$$
by integration over intersecting tiles, and gradients on exceptional edges after transfer are bounded in $\ell^2$ by the original gradients on a fixed enlargement $F'$ of $F$. Use $u=Q_1^{-1}J_1^*f$, $v=Q_2^{-1}J_2^*g$. In the difference of pairings $\langle S_1 f,g\rangle-\langle f,S_2 g\rangle$, switch the first output to $J_2P_{21}u$ and the second to $J_1P_{12}v$, at total cost $Ct\|f\|\|g\|$. This leaves
$$
 \langle P_{21}u,Q_2 v\rangle-\langle Q_1 u,P_{12}v\rangle .
$$
All identical vertex and edge terms off the exceptional neighbourhood cancel. What remains is bounded in modulus by
$$
 C\left(t^{-2}\|d_1u\|_{2,F'}\|d_2v\|_{2,F'}
               +\|u\|_{2,F'}\|v\|_{2,F'}\right).
$$
Now (4), (6), (9) and $R=1/h\le1/t$ give (10).

Let $K_{\lambda,t}$ be the mean of $S_{\lambda,t}^y$ over translations, in weak operator sense. It commutes with translations and has a real nonnegative Fourier multiplier $m_{\lambda,t}(\xi)$, in the convention $e^{ix\cdot\xi}$. From (2), (9) and self-adjointness,
$\|S_{\lambda,t}^y-S_{\lambda,t}^p\|\le Ct(1+|y-p|)$.
Taking $h=\sqrt t$ in (10) gives for $b=\beta/2>0$
$$
 \|S_{\lambda,t}-K_{\lambda,t}\|\le C t^b .                       \tag{11}
$$
The same estimate holds for every translate.

For the averaging statements, take the invariant probability measure on the translation hull. The operators on it are covariant under translation. For fixed sufficiently small $t$, a compactly supported plane matrix element of $S_{\lambda,t}$ is continuous in the tiling topology. Indeed one can uniformly approximate the inverse by polynomials on a common compact positive spectral interval, and a polynomial uses a finite patch with tile integrals continuous under small translations. This argument also extends coercivity from translates to the hull by testing finite support. Strict ergodicity gives the stated averages, first for compactly supported tests, then by boundedness. The same averaging argument applies to $m$ tested against $L^1$ functions. Operator inequalities against a fixed translation-invariant operator pass to the hull by weak limits. In particular (11) holds there. We will use this observation also with fixed Fourier projections on each side.

## 5. Obtaining a power rate without a regularity hypothesis

We prove that for some positive definite real symmetric $2\times2$ matrix $D_0$ and $\eta>0$,
$$
 \|S_{\lambda,t}-G_t\|\le C t^\eta,\qquad
 \widehat{G_t f}(\xi)=\frac{\widehat f(\xi)}
                              {1+t^{-2}\xi^T D_0\xi}.           \tag{12}
$$
Only a positive exponent is needed in this step. We include the argument to avoid presupposing quantitative homogenization for this graph.

**Regularity of the averaged symbol.** For each fixed order $k$,
$$
 \|\partial^k m_{\lambda,t}\|_\infty\le C_k t^{-k}.                \tag{13}
$$
To see this conjugate the plane operator by modulation and insert graph modulations at the marks. For a unit direction $e$ and complex scalar $z$ the modulated inclusion has factor $\exp(iz\,e\cdot(X-x))$ on tile $x$ at plane point $X$, and the reverse inclusion has the opposite exponent. Both are analytic and bounded on $|z|\le c t$. On the graph the off-diagonals acquire factors $\exp(iz\,e\cdot(x-y))$. The form change for $Q$ is bounded by
$$
 C t^{-2}\{ |z|(\|du\|\|v\|+\|u\|\|dv\|)
                          +|z|^2\|u\|\|v\|\}.
$$
Indeed pair the two orientations of each edge. The linear part is antisymmetric and can be written with a difference on one of the two functions, and the remainder is quadratic by bounded edge lengths. Thus the change between two factors $R_t^{1/2}$ is small for $c$ small. The inverse is analytic with uniform bounds by a Neumann series. For real $z$ the result is the conjugated plane operator. Cauchy's estimates, also after averaging, give (13) for directional derivatives of the translated multiplier. Equivalently one may first convolve the symbol with a smooth probability kernel, use these bounds on all derivatives and then pass to a smooth representative. Reality of the original operator and self-adjointness imply evenness.

We also have for $0<s\le1$
$$
 \|\mathbf 1_{|\xi|\ge s}(D_{\rm Fourier}) S_{\lambda,t}\|
                      \le C t/s ,                               \tag{14}
$$
where the first factor denotes orthogonal Fourier projection. Smooth the output at unit scale as after (2). The error is $O(t)$ in operator norm and the smoothed gradient is $O(t)$, which proves (14) by Plancherel. Averaging gives the same bound on the multiplier in that region.

**A rate improvement for the averaged symbol.** Take $\lambda=1$ here, and write
$$
 A_t=S_{1,t},\qquad k_t(q)=m_{1,t}(tq).
$$
We have $0\le A_t\le I$ because $Q_{1,t}\ge B=J^*J$, and $k_t(0)=1$. To see the latter take a smooth compactly supported plane unit vector $f$ and $f_L(X)=L^{-1}f(X/L)$. Test the variational formula for $\langle f_L,A_t f_L\rangle$ with $u_x=f_L(x)/\sqrt\rho$. Then $\|Ju-f_L\|=O(L^{-1})$, $\|du\|=O(L^{-1})$, uniformly in the tiling by bounded diameters and packing. At fixed $t$ the lower bound $2\operatorname{Re}\langle f_L,Ju\rangle-\|Ju\|^2-t^{-2}\|du\|^2$ tends to 1. Average and use concentration at zero of the Fourier mass and continuity of the symbol.

For $t\le s\le2t$ put $d=t^2/s^2$. Since $Q_{1,s}=d Q_{1,t}+(1-d)B$, multiplication by the inverses gives the exact identity
$$
 A_t[I-(1-d)A_s]=d A_s .
$$
Let $a(t)$ bound $\|A_t-K_{1,t}\|$ uniformly on the hull. Averaging the last identity changes a product into a product of averages plus the average of the product of the two centred factors. In particular, with $u=k_t(q)$ and $v=k_s(tq/s)$,
$$
 e(q)=u[1-(1-d)v]-d v,\qquad
 \|e\|_\infty\le a(t)a(s).                                        \tag{15}
$$
By (13) derivatives of $e$ through order eight are bounded uniformly in these rescaled coordinates. The table gives the two bounds used below, with the interpolation step in the middle column.
$$
\begin{array}{c|c|c}
 a(t)&\text{step }h_0& \|e\|_{C^3}\le C t^p\\ \hline
 C t^b & t^{b/4} &p=b\\
 C t\log(2/t)&t^{1/4}&p=9/8
\end{array}
$$
Indeed, interpolation at $0,h_0,\ldots,7h_0$ on a line starting at any point bounds a directional derivative of order $j\le3$ by $C h_0^{-j}(\|e\|_\infty+h_0^8)$, by Taylor's theorem and the fixed invertible Vandermonde matrix. Polarization handles mixed derivatives. In the second row $t^{5/4}\log^2(2/t)=O(t^{9/8})$. The first row is available by (11). The second row will follow from §7.

On a fixed small ball in $q$ all $k_t$ are at least $1/2$, by (13) and the value at zero. Put $f_t=1/k_t-1$ there. Dividing (15) by $-d\,u v$ gives
$$
 \| f_t(\cdot)-d^{-1} f_s(\sqrt d\,\cdot)\|_{C^3}\le Ct^p .        \tag{16}
$$
Write $D_t=\tfrac12\nabla^2 f_t(0)$. Thus $\|D_t-D_s\|\le Ct^p$ on comparable scales. Summing down the dyadic sequence and using the estimate between consecutive scales yields a single limit $D_0\ge0$ with $\|D_t-D_0\|\le Ct^p$. Nonnegativity follows from $f_t\ge0=f_t(0)$. For the supremum $L(t)$ of third derivatives on that small ball, taking $s=2t$ gives
$$
 L(t)\le \tfrac12 L(2t)+Ct^p .
$$
Iterating up to a fixed small scale gives $L(t)=O(t^\alpha)$ with $\alpha=b$ in the first row and $\alpha=1$ in the second row. In the latter case the error series is bounded by $Ct^p\sum_{j\le\log_2(c/t)}2^{(p-1)j}=O(t)$. Evenness gives zero first derivative at the origin. Taylor's formula and inversion now prove
$$
 k_t(q)=g(q)+O(t^\alpha),\qquad
 g(q)=(1+q^TD_0q)^{-1}                                            \tag{17}
$$
on the small ball.

This estimate holds on any fixed ball, with a constant depending on the ball. In fact for $s=2t$, (15) gives $k_t(q)=F(k_{2t}(q/2))+O(t^p)$ with $F(v)=v/(4-3v)$, which maps $[0,1]$ into itself with Lipschitz constant 4. The same recursion holds exactly for $g$. A fixed number of iterations suffices. In particular $D_0$ is positive definite, since (14) gives $g(q)\le C/M$ on any fixed circle $|q|=M$ by passage to the limit, impossible in a null direction for large $M$.

**First application.** For $|q|\le t^{-b/8}$ use $n$ iterations until this entire ball divided by $2^n$ fits in the small ball, with $2^n\le C t^{-b/8}$. The first row gives a total error at most $C4^n(2^nt)^b=O(t^{b-(2+b)b/8})$. All the scales tend to zero. Outside this range use (14) with cutoff $t^{1-b/8}$ and ellipticity of $D_0$. This proves (12) with $\eta=b/8$ by (11) and (8). The second application below will only need (17) on fixed balls, with the same limit matrix because it is defined by the same Hessians.

## 6. Sharpening the strip estimate

The goal is (6) with exponent one, including a square-integrable source. We give the local details, since a loss at this step would change the window size in (1).

For a plane ball centred at any mark set
$$
 U=ju,\quad \omega(r)=\inf_c\left(\frac{1}{|B_r|}\int_{B_r}|U-c|^2\right)^{1/2},
 \qquad F_r=\|Hu\|_{2,B_r}.
$$
Here $F_r$ is a number, unrelated to the strip set $F$.

**Harmonic approximation.** There exist fixed $\sigma,\kappa>0$ such that on each sufficiently large ball $B_r$ there is a function $v$ with $\mathcal L v=0$ on $B_{\sigma r}$, where $\mathcal L=-\nabla\cdot D_0\nabla$, satisfying
$$
 \left(\frac{1}{|B_{\sigma r}|}\int_{B_{\sigma r}}|U-v|^2\right)^{1/2}
                  \le C\{r^{-\kappa}\omega(r)+r F_r\}.               \tag{18}
$$

Let $\bar u$ minimize the oscillation formula. Take $u_0=\chi(u-\bar u)$ with $\chi$ one on $B_{r/2}$, zero outside $B_{2r/3}$ and cutoff differences $O(1/r)$. Then
$$
 \|u_0\|\le C r \omega(r),\qquad
 \|du_0\|\le C(\omega(r)+r F_r)
$$
by (5) inside $B_r$ and tile area bounds. Put $\ell=r^{1-\delta}$, $t=1/\ell$, with $0<\delta<\eta/8$ fixed, and $W=G_t j u_0$. Since $S_{1,t} j u_0=j Q_{1,t}^{-1} B u_0$, (12) gives
$$
 \|W-jQ_{1,t}^{-1}B u_0\|\le C\ell^{-\eta}\|u_0\|.
$$

In $B_{r/4}$, $jQ_{1,t}^{-1}B u_0-ju_0=-\ell^2 j Q_{1,t}^{-1} H u_0$ has norm at most
$C\ell^2 F_r+C\ell^2 e^{-c r/\ell}\|u_0\|$.
Indeed on $B_{2r/5}$ the source is $Hu$, and away from it the resolvent between the inside and outside sets has norm $C e^{-c r/\ell}$. For this last bound conjugate $B+\ell^2 H$ by $\exp(c\,\mathrm{dist}(x,B_{r/3})/\ell)$ with distance truncated at $r$. The same oriented-edge expansion as in (13), using bounded edge differences of the distance, bounds the conjugated inverse uniformly for small $c$. Apply it from inside to outside and use self-adjointness for the reverse direction.

Consequently, writing $A=\|W-ju_0\|_{L^2(B_{r/4})}$,
$$
 A\le C\{\ell^{-\eta}r \omega(r)+\ell^2 F_r\}.
$$
In the ball $\mathcal L W=\ell^{-2}(ju_0-W)$. Subtract the zero-boundary solution of this last equation there to obtain a harmonic function. Its difference from $W$ in $L^2$ is at most $C(r/\ell)^2 A$ by the Dirichlet energy estimate and Poincaré. Divide by a constant times $r$, restore the subtracted constant, and use $(r/\ell)^2\ell^{-\eta}=r^{2\delta-\eta(1-\delta)}$. This proves (18) for $\sigma=1/4$ and $\kappa=\eta(1-\delta)-2\delta>0$.

**Iteration.** Let $a_r+p_r\cdot X$ be the best plane affine fit to $U$ in $L^2(B_r)$, taking the centre as origin. Let $e_r$ be its root mean square error divided by $r$. We have $\omega(r)/r\asymp |p_r|+e_r$. For a sufficiently small fixed $\theta\in(0,\sigma/2)$,
$$
 \begin{split}
 e_{\theta r}&\le \tfrac12 e_r+
       C_\theta\{r^{-\kappa}(|p_r|+e_r)+F_r\},\\
 |p_{\theta r}-p_r|&\le C_\theta e_r .                            \tag{19}
 \end{split}
$$
For the first bound subtract the affine fit from $v$ in (18). This difference is harmonic. Its second derivatives on $B_{\sigma r/2}$ are bounded by $C r^{-2}$ times its root mean square on $B_{\sigma r}$, by the interior derivative estimate for constant-coefficient harmonic functions. Approximate it by its affine Taylor polynomial. After division by $\theta r$ the contribution from the original affine error is at most $C\theta e_r$. The cost of (18) is bounded by the remaining term with $C_\theta$, using the fixed area ratio. Choose $\theta$ to absorb $C\theta$. For the second bound project the residual of the old fit onto affine functions on the smaller ball and use the exact scaling of linear functions.

Iterate from $r=R$ at $r_j=\theta^j R$ as long as radii stay above a fixed large constant. For large fixed $L_0$, (19) bounds $|p_{\theta r}|+L_0 e_{\theta r}$ by
$(1+C r^{-\kappa})(|p_r|+L_0 e_r)+C F_r$.
The product stays bounded since $\sum_j r_j^{-\kappa}$ is bounded uniformly in $R$. At the final bounded radius the fit controls each central incident edge by the lower bound on tile areas, choosing the stopping constant larger than several diameters. Using (3) at the initial radius gives, at any mark $x$,
$$
 \left(\sum_{y\sim x}|u_y-u_x|^2\right)^{1/2}
 \le C\left\{R^{-1}\|du\|_{2,B_{2R}(x)}
               +\sum_j\|Hu\|_{2,B_{r_j}(x)}\right\}.              \tag{20}
$$

Now take the $\ell^2$ norm over $x$ near $F$. Each radius-$r$ ball in the sum has multiplicity at most $Cr$ at any point by Lemma 1. By Minkowski and $\sum_j\sqrt{r_j}\le C\sqrt R$ we obtain
$$
 \boxed{\displaystyle
 \|du\|_{2,F}\le C(R^{-1/2}\|du\|+R^{1/2}\|Hu\|).}               \tag{21}
$$
For bounded $R$ enlarge $C$. This summation over the strips avoids a logarithmic loss from bounding the source separately at individual marks.

## 7. A sharper comparison at low frequencies

Write $P_r$ for projection onto $|\xi|\le r$, $D_r^{\rm band}=P_r-P_{r/2}$, and $L_{\lambda,t}=S_{\lambda,t}-K_{\lambda,t}$. In this section the improved estimate (21) is available.

**One frequency band.** For either value of $\lambda$ and $t\le r\le 1$ we have
$$
 \|D_r^{\rm band} L_{\lambda,t} P_r\|\le C t,\qquad
 \|P_t L_{\lambda,t} P_t\|\le C t .                              \tag{22}
$$
First suppose $g$ is a unit plane vector in the band and $v=Q_{\lambda,t}^{-1}J^*g$. Testing against $v$, the unit-scale smoothing argument in (14) gives
$$
 c\|v\|_t^2\le |\langle Jv,g\rangle|
               \le C r^{-1}\|dv\|\le C(t/r)\|v\|_t .
$$
So $\|v\|\le Ct/r$, $\|dv\|\le Ct^2/r$, and $\|Hv\|\le Ct^2$ by the equation. For $r=t$ these estimates also hold for arbitrary unit $g$ by (9).

Choose $A\ge104$ fixed and put $h=Ar$ for $r\le 1/A$. Repeat the transfer proof of (10) with this $v$ on the translated graph and the ordinary unit-input solution $u$ on the other. Equations (4) and (21), with $R=1/h$, give
$$
 \begin{array}{ll}
 \|u\|_{2,F'}\le C\sqrt h,&\|du\|_{2,F'}\le C\sqrt h\,t,\\
 \|v\|_{2,F'}\le C\sqrt h\,t/r,&
 \|dv\|_{2,F'}\le C\sqrt h\,t^2/r .
 \end{array}
$$
In the last estimate the source term $C t^2/\sqrt h$ fits because $r\le h$. The two transferred forms therefore cost $C h t/r$ in total and switching the outputs costs $Ct$. For $L=D_r^{\rm band} L_{\lambda,t}P_r$, or $L=P_t L_{\lambda,t}P_t$ at $r=t$, it follows that $\|L-T_p L T_p^*\|\le C_A t$ for the near return $p$ of Lemma 1. Both projections commute with translations. For arbitrary $y$ choose the return near $y$, so
$$
 \|T_p L T_p^*-T_y L T_y^*\|\le 2r|p-y|\|L\|
                  \le (52/A)\|L\| .
$$
The mean of $T_y L T_y^*$ is zero. Average and absorb half the norm to prove (22). For $r>1/A$ the first assertion follows directly from (14) for both operators. These bounds pass to the hull as after (11).

In $P_{2r}L_{\lambda,t}P_{2r}-P_rL_{\lambda,t}P_r$ at least one side is the new band. Its norm is bounded by $2Ct$ by (22) and adjunction when $2r\le1$. Sum at radii $2^j t$ up to a radius between $1/2$ and 1, and use (14) for the rest. Thus
$$
 \|L_{\lambda,t}\|\le Ct\log(2/t),\qquad
 \|P_{Mt}L_{\lambda,t}P_{Mt}\|\le C_Mt                            \tag{23}
$$
for fixed $M\ge1$ (only a bounded number of doublings for the latter). In particular the **second row** following (15) applies. Equation (17) with $\alpha=1$ and (23) show that $S_{1,t}$ differs from $G_t$ by $O_M(t)$ between two $P_{Mt}$.

**Changing the mass.** To test the desired counting measure we need this same estimate for $S_{2,t}$. Put $W(X)=1-m(X)/\rho$, a bounded plane multiplication operator of mean zero. Then
$$
 B-I=J^* W J,\qquad S_{2,t}-S_{1,t}=-S_{2,t}W S_{1,t}.
$$
For $0<r\le1$,
$$
 \|P_r W P_r\|\le C r .                                          \tag{24}
$$
Indeed, if $h=Ar\le1$, $W-T_p W T_p^*$ vanishes off the exceptional strips. For a plane unit vector of frequencies at most $r$, its squared mass there is $O(h+r^2/h)$ by the normal-segment proof of (4) applied directly to the function, whose gradient norm is at most $r$. Use Cauchy–Schwarz on the strips, and average and absorb exactly as in (22), since the mean of the translated compression is zero. For larger $r$ boundedness suffices.

Let $P=P_{Mt}$ for fixed $M$. In $P S_{2,t} W S_{1,t} P$ split each $S$ into $K+L$. The term with two $K$ factors is $O_M(t)$ by (24) since the averages preserve frequency supports. The term with two $L$ factors is $O(t^2\log^2(2/t))$. For a mixed term it suffices by adjunction to bound $P L_{\lambda,t} W P$. Insert $P$ and the successive bands with upper radii $r=2^jMt$ up to a radius between $1/2$ and 1 between $L_{\lambda,t}$ and $W$. The low part costs $O_M(t)$ by (23). Each band costs $Ct\,r$ by (22) and (24), since $P\le P_r$. The sum is $O(t)$, and the remaining high part costs $O(t)$ by (14). This proves
$$
 \|P(S_{2,t}-G_t)P\|\le C_M t .                                  \tag{25}
$$

**Schur comparison.** Take $M$ so large that both $Y=S_{2,t}$ compressed on $P^\perp$ and $G_t$ there have norm at most $1/8$, by (14) and ellipticity. The lower-right block of $Y-1/2$ on this complement is strictly negative. Its Schur complement on $P$ is
$$
 P(Y-1/2)P+ P Y (1-P)\,[1/2-(1-P)Y(1-P)]^{-1}_{P^\perp}
                                  (1-P)Y P .
$$
The second term has norm $O(t^2\log^2(2/t))$ by (23), since $K_{2,t}$ commutes with $P$. Thus the Schur complement is within $C_Mt$ of $P(G_t-1/2)P$. This completes the comparison on the frequency scale that contributes at the threshold.

## 8. Passing to the density of states

We give details for infinite-volume comparisons, including strict and weak thresholds. Let $\mathcal T$ denote expected trace per unit area for a covariant family of positive operators. On the graph localize by projection onto marks in $[0,1)^2$ and on the plane by multiplication by the indicator of that square. In each case take the trace of the compression and average over the invariant probability measure. Thus $\mathcal T(I_{\rm graph})=\rho$ and $\mathcal T(\mathbf 1_I(H))=\rho\nu(I)$. This is the usual density of states, equivalently obtained by finite-volume normalized eigenvalue counts in the weak limit. For polynomials the equivalence follows from finite range, negligible boundary and unique ergodicity, then by uniform polynomial approximation on a common spectral bound. Its support lies in $\Sigma$. For a fixed Fourier projection on a measurable frequency set of finite area $V$, the trace is $V/(2\pi)^2$ by Plancherel.

Here are sufficient trace comparison rules. For any bounded covariant map $U$ between the spaces (also allowing direct sums),
$\mathcal T(U^*U)=\mathcal T(UU^*)$.
Indeed insert the partition by integer translates of the unit square on the output to sum the expected squared Hilbert–Schmidt norms of the blocks from the origin cell to cell $n$. Invariance identifies these with the terms from $-n$ to the origin. The identity holds also for infinite sums by positivity. The projections, inverses on separated blocks and polar decompositions used below are measurable covariant families by operator calculus, with graph fibres indexed for instance by ordering marks cell by cell.

For a self-adjoint $Z$ write $n_{>}(Z)=\mathcal T(\mathbf 1_{(0,\infty)}(Z))$, and use $n_{\ge}$ for $[0,\infty)$. A closed covariant subspace on which the form is strictly positive on nonzero vectors has trace dimension at most $n_{>}(Z)$, by the injective projection to the positive subspace and the polar decomposition of this map. The same argument works for nonnegative forms and $n_{\ge}$. Thus both counts are monotone under form order and invariant under bounded invertible covariant congruences, by applying the subspace argument in both directions. Schur elimination is such a congruence. These rules do not require discrete eigenvalues.

For $\diamond$ equal to $>$ or $\ge$, use $n_\diamond$ for the corresponding count at zero. The Schur comparison in §7 implies
$$
 \mathcal T(\mathbf 1_{(1/2+C_Mt,\infty)}(G_t))
 \ \le n_\diamond(Y-1/2)\le
 \mathcal T(\mathbf 1_{[1/2-C_Mt,\infty)}(G_t)).                  \tag{26}
$$
Indeed the complementary block contributes zero, and the thresholds on the right and left exclude the entire complementary frequency region.

**The counting mass.** Put $Q=Q_{2,t}=H/t^2+2B-I$. For $z>0$, $Y=(JQ^{-1/2})(JQ^{-1/2})^*$ has the same counts at $z$ as $Q^{-1/2} B Q^{-1/2}$ by polar decomposition. Congruence by $Q^{1/2}$ and division by $z$ give exactly
$$
 n_\diamond(Y-z)=
 n_\diamond\left(I-H/t^2+(z^{-1}-2) B\right).                    \tag{27}
$$
In particular $z=1/2$ tests the exact graph energy $t^2$ for either endpoint convention, with no mass error. This explains the auxiliary, possibly signed, diagonal mass $2B-I$.

For $0<z<1$ the frequency region where the symbol of $G_t$ exceeds $z$ is an ellipse with area $\pi t^2(z^{-1}-1)/\sqrt{\det D_0}$ and boundary of area zero. At $z=1/2\pm C_Mt$ we have $z^{-1}-1=1+O(t)$. Inserting this into (26), using (27), and dividing by $\rho$ proves (1) with $E=t^2$ and
$$
 c_*=\frac{1}{4\pi\rho\sqrt{\det D_0}} .
$$
Here $n_{>}(I-H/t^2)=\rho\nu([0,t^2))$ and $n_{\ge}(I-H/t^2)=\rho\nu([0,t^2])$ by positivity of $H$. Subtracting the appropriate endpoint counts proves the interval assertion. $\square$

## 9. Sources and relation to earlier work

1. [Discontinuities of the Integrated Density of States for Laplacians Associated with Penrose and Ammann–Beenker Tilings](https://arxiv.org/abs/2209.01443), *Experimental Mathematics* 33 (2024). See §1.1 for the local derivability class, (1.1)–(1.2) for the measure convention, §3 for the precise model and §8 for the questions. We use the positive sign $D-A$ of the problem statement.
2. [Patch frequencies in rhombic Penrose tilings](https://doi.org/10.1107/S2053273323004990), *Acta Crystallographica A* 79 (2023), 399–411. We use the geometric construction and strict ergodicity described there. No patch-frequency table is needed.
3. For comparison, [Homogenization of Penrose tilings](https://www.numdam.org/item/CRMATH_2009__347_11-12_697_0/) concerns continuum variational problems and [Quenched invariance principle for the random walk on the Penrose tiling](https://arxiv.org/abs/1311.7023) treats a walk on rhombi. Neither identification of tile graphs nor transfer of a convergence rate between those models is assumed here.
4. [Approximate Correctors and Convergence Rates in Almost-Periodic Homogenization](https://arxiv.org/abs/1603.03139) gives context for large-scale regularity from quantitative homogenization in the continuum. Sections 3–7 above derive the estimates used here directly for tile graphs.
5. [Finding spectral gaps in quasicrystals](https://arxiv.org/abs/2205.10622) and [Computing the spectrum and pseudospectrum of infinite-volume operators from local patches](https://arxiv.org/abs/2403.19055) concern spectral enclosure methods. The present bound controls all gaps in an asymptotic regime and does not certify any particular gap as open.

## 10. Reproducible checks

The accompanying exact checker verifies the lattice identities, all signed face descriptions and side projections used in Lemma 1, the scalar constants for rounding and line separation, and finite algebraic steps in the analytic proof. These include the graph cutoff identity, scale matching, all 32 moments of the degree-seven interpolation formulas for derivatives of orders zero through three, the power margins, the mass change and the signs in the threshold comparison. It also tests noncommuting finite matrices with counting and area weights and checks that deliberately corrupted inputs fail. The analytic estimates, Penrose local derivability and infinite-volume trace arguments are mathematical parts of the proof. They are not inferred from passing finite tests.
