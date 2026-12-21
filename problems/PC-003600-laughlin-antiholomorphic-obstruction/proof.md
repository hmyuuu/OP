# PC-3600 — Isometric CFT trial defects and conditional bounds on antiholomorphic insertions

## Result and scope

**Partial result.** Equation (1) defines a family of trial states on the continuum sphere. The empty correlator is exactly the Laughlin state. With identical insertions, the electronic polynomial stays in the lowest Landau level (LLL). Equations (4) and (8)–(11) give the exact finite-flux one-body density matrix and Berry connection without a plasma screening hypothesis. In the flat, well-separated bulk limit each defect has **limiting mean charge** $-e/m$, defined by integrating its local mean excess electron density and multiplying by $-e$.

The transport result concerns the **normalized trial line for identical defects**. For the bulk paths for which (12) tends to zero, its Aharonov–Bohm (AB) subtracted holonomy tends to $e^{i\pi w/m}$ for braid exponent sum $w$. In the section (1) this factor comes from endpoint continuation. The residual connection integral tends to zero. Section 5 gives a bounded parent-interaction energy expectation and estimates for fixed local orbital correlations far from the defects.

**Identification with the physical Laughlin quasielectron remains open.** At $m=3$ the local density moment of (5) is $-1/3$, whereas the conventional antiparticle of the Laughlin quasihole has moment $-2/3$. Section 3 shows that the trial value is incompatible with the expected mutual braid if one assumes screened local fusion with an ordinary quasihole to the vacuum. Neither that fusion process nor a mixed braid is constructed here.

The insertion depends on both $\eta$ and $\bar\eta$ even projectively. It uses a fixed, regularized electron mode prescription in an enlarged CFT that changes the action of the bare Laughlin vertex in sectors with insertions. Section 6 proves conditional occupation and decay bounds for strictly antiholomorphic rays. It leaves general cores and the unchanged Laughlin vertex problem open. Section 7 checks a separate projected disk proposal at $m=3$.

### Comparison with the sources

* [Hansson, Hermanns, Simon and Viefers, Sec. V.C](https://arxiv.org/abs/1601.01697) explain the branch cuts from fusing inverse holes onto mobile electrons, and give regularizations with integer exchange exponents. Here all fractional powers involve external points only.
* [Kjäll, Ardonne, Dwivedi, Hermanns and Hansson, Sec. VII](https://arxiv.org/abs/1711.01211) discuss screening, shifts on the cylinder, and, separately in VII.D, a projected Girvin–Jach proposal. I use neither their cylinder prescription nor their modified ground state in the theorem.
* A particularly relevant precedent is [Bochniak, Nussinov, Seidel and Ortiz, Sec. IV, especially Eqs. (30)–(39)](https://arxiv.org/abs/2110.06216), also [published here](https://doi.org/10.1038/s42005-022-00946-8). The fusion of one electron with $m-1$ quasiholes and the splitting of the connection are theirs. Their cluster term involves the interacting hole wave function. My change is to take the **one-particle polar isometry before lifting to the electrons**. This generally changes the state even at one defect. For $n=2,m=3$ at the origin, the Slater terms with indices $(0,3)$ and $(1,2)$ acquire unequal magnitudes under multiplication by $z^2$ on each particle, whereas their magnitudes remain equal under the isometry. The isometry reduces the cluster term to a multiple of a filled-band calculation and permits bounds on the trial connection and the mean-density tails. Multiplying a wave function by a scalar branch alone would leave its total geometric holonomy unchanged.

## 1. State and monodromy

Let $m\ge3$ be odd, $r=m-1$, $k$ the number of defects, $N=n+k$ the electron number, $n\ge1$. Define

```math
 D=m(n-1),\qquad F=D+rk=m(N-1)-k,\qquad
 \nu_n=\frac{n}{D+1}=\frac1m+\frac{r}{m(D+1)}.
```

Use a sphere of flux $F$ with $R^2=F\ell^2/2$ for $`F>0`$. In an affine chart the LLL $H_b$ of degree $b$ has orthonormal basis $`e^b_j(z)=\sqrt{\binom bj}\,z^j`$, $0\le j\le b$. The metric factor $`(1+|z|^2)^{-b/2}`$ is implicit. Equivalently these are symmetric powers of a two-dimensional unitary spinor. With uniform probability measure $d\mu$ on the sphere the squared norm is $`(b+1)\int |f(z)|^2(1+|z|^2)^{-b}d\mu`$. In particular $K_b(z,u)=(1+z\bar u)^b$ reproduces evaluation.

Let $L_n$ be the unit vector proportional to $`\prod_{i<j}(z_i-z_j)^m`$ in $\bigwedge^n H_D$. In homogeneous spinors every difference is a determinant. Thus $L_n$ is an $SU(2)$ singlet. Its one-body density matrix commutes with the representation of spin $D/2$, so is $\nu_n I$ by irreducibility and trace $n$. Equivalently it is diagonal by axial rotations and its consecutive diagonal entries agree by the raising operator.

For distinct finite points define

```math
 p(z)=\prod_{a=1}^k(z-\eta_a)^r,\quad
 M:H_D\longrightarrow H_F,\quad Mf=p f,\qquad
 U=M(M^\dagger M)^{-1/2}.
```

Here $M$ is injective, the square root is positive and $U^\dagger U=I$. Write $`\Delta=\prod_{a<b}(\eta_a-\eta_b)`$, $\beta=r^2/m$. The section, up to positive scalar factors and a constant phase, is

```math
 \boxed{\quad
 \Psi=\Delta^\beta\,
 \left(\bigwedge_{a=1}^k K_F(\cdot,\eta_a)\right)
 \wedge \left[(\bigwedge^n U)L_n\right].
 \quad}                                                     \tag{1}
```

Exterior products use the convention that distinct orthonormal orbitals give a unit Slater vector. In particular the empty prescription returns $L_N$.

Let $J_s$ be the matrix with columns $`\partial_{\bar\eta_a}^jK_F(\cdot,\eta_a)`$ for $`0\le j<s`$, grouped by point. Write $P_s$ for the orthogonal projector onto its range. Orthogonality to its columns means vanishing to order $s$ at every point, by differentiating evaluation. Thus $J_s$ has rank $ks$ for $1\le s\le r$, and $UU^\dagger=I-P_r$. The occupied coherent orbitals are orthogonal to the entire image of $U$. This proves nonvanishing for distinct points, with squared norm $`|\Delta|^{2\beta}\det(J_1^\dagger J_1)`$. At coincidence the unnormalized section stays finite and may vanish. The electronic polynomial is antisymmetric, of degree at most $F$ in each coordinate, and regular even at the defect positions. The LLL metric is implicit.

The isometry is single-valued and symmetric in the defect labels. Along an elementary counterclockwise exchange, the first wedge changes sign and the scalar gives $e^{i\pi\beta}$. Since $1+\beta=m-1+1/m$, the product is $e^{i\pi/m}$. A braid of exponent sum $w=\Delta_{\rm path}\arg\Delta/\pi$ gives $e^{i\pi w/m}$. This is continuation of a real-analytic multivalued section along paths in the space of defect positions. We use $A=i\langle\widehat\Psi,d\widehat\Psi\rangle$ and add the endpoint phase to $\int A$ for the total geometric phase. Our positive orientation is that of the holomorphic electronic coordinate. The coherent electron has positive Berry curvature in this convention.

## 2. One repeated CFT insertion

Here is a mode realization to specify exactly how much CFT structure (1) uses. In particular, it does not take a list of centres as input to an extra choice of electron kernel. The auxiliary current modes calculate the polynomial from repeated identical insertions.

Use an ordinary chiral boson $\phi$ with vertex $V_q={:}\exp(iq\phi){:}$ and contractions $(z-w)^{qq'}$ between vertices. Add an independent nonchiral free boson with unit-charge left and right vertices $W,\bar W$ and currents $J,\bar J$. Add an independent complex right-moving fermion with modes satisfying $`\{\bar\psi_{j+1/2},\bar\psi^\dagger_{-l-1/2}\}=\delta_{jl}`$ and positive modes annihilating the vacuum. Use the graded tensor product for the odd Laughlin electron and fermion, or equivalently Klein signs. The left and right unit vertices together are even. Insert the same field at each centre

```math
 \mathcal P(\eta,\bar\eta)
   =V_{r/\sqrt m}(\eta)\, W(\eta)\bar W(\bar\eta)\,
      \bar\psi^\dagger(\bar\eta).                            \tag{2}
```

As usual take the charge-cancelling outgoing boson vacua at infinity. For $\phi$ the total charge is $(mN-k)/\sqrt m$ and for the two auxiliary currents it is $(k,k)$. With the charge grading $q_\phi/\sqrt m$ minus auxiliary fermion number, each electron term below has grading $1$ and (2) has grading $-1/m$. Section 3 determines the limiting mean electric charge independently from the density.

Use the sector of flux $F$ and auxiliary charge $k=J_0$. Set $D=F-rk$. For $`h>0`$, the positive current mode $J_h$ has eigenvalue $`\sum_a\eta_a^h`$ on the product of auxiliary vertices acting on the vacuum. Indeed the simple current pole gives $`[J_h,W(\eta)]=\eta^h W(\eta)`$, and the vacuum contribution vanishes. The barred formula is conjugate. All these modes commute. Define the polynomial of modes

```math
 p_J(z)=z^{rk}\left[\exp\!\left(-r\sum_{h=1}^{rk} J_h u^h/h\right)\right]_{\le rk}\Big|_{u=1/z}.
```

The brackets truncate the power series in $u$. On the indicated product it gives $p$ by the series for $\log(1-x)$. Let $M_J$ be the matrix of multiplication by $p_J$ in the orthonormal bases. Use $`M_{\bar J}^{\,t}`$ for the formal adjoint obtained by replacing the positive modes by barred positive modes and transposing the real-coefficient matrix. Only on the eigenvalues does this implement the matrix adjoint. The positive modes themselves remain positive.

For a chart $`|\eta|<1`$ take $c=2^{-rk/2}$ and $X=c M_J$, $`X^\sharp=c M_{\bar J}^{\,t}`$. More generally in $`|\eta|<B`$ take $c=(1+B^2)^{-rk/2}$. Define scalar polynomials

```math
 q_0(x)=1,\qquad q_{l+1}(x)=q_l(x)(3-xq_l(x)^2)/2.
```

For regularization index $l$ the electron mode operator is

```math
 \mathcal E_l(z)
 =\left[c\, q_l(XX^\sharp)\,[V_{\sqrt m}]_{0:F}\right](z)
    +\sum_{j=0}^F \binom Fj z^j\bar\psi_{j+1/2}.               \tag{3}
```

The inner brackets take the first $F+1$ polynomial coefficients, expressed in the orthonormal basis. Concretely one may first use formal variables for the $V$'s, extract their coefficients in the boson block by contours and reassemble the indicated linear combinations. That block has only nonnegative integer powers in these electron variables. All currents in (3) act to the left of the auxiliary vertices in the sense of the ordered product $`\langle{\rm out}|\prod_i\mathcal E_l(z_i)\prod_a\mathcal P_a|0\rangle`$, with the currents acting on the ket to their right. The $\phi$ block can then be continued to any electronic coordinates. For each $l$ these are finite mode operations. At $k=0$ the first term is exactly the projected original vertex and the second term gives no contractions. The sector rules in (3) are fixed once for all $k$.

To evaluate the correlator, exactly $k$ fermionic electron terms must contract. Their determinant has entries $`(1+z_i\bar\eta_a)^F`$ by the mode anticommutator. The auxiliary bosons give $`|\Delta|^2`$ and the $\phi$ block gives $\Delta^\beta$ times the $n$-electron Laughlin polynomial multiplied by $p$ on every one of those $n$ coordinates. The cross power $r$ is even. Expansion with the fermionic signs gives the exterior product in (1) with $U$ replaced by

```math
 U_l=c\,q_l(c^2 MM^\dagger)M .
```

The extra $`|\Delta|^2`$ is positive away from collisions and changes neither the normalized connection nor the monodromy.

For convergence, multiplication by one linear factor from degree $b$ to $b+1$ is, up to rotations and the factor $`\sqrt{1+|\eta|^2}`$, multiplication by $z$. Its singular values are $\sqrt{(j+1)/(b+1)}$. The singular values of $cM$ therefore lie in $(0,1]$ with lower bound $c\sqrt{D!/F!}$. Each singular value $y$ is iterated by $y\mapsto y(3-y^2)/2$, increasing to $1$. This proves the limit (1), with the same answer in all bounded charts using this affine coordinate. It also gives convergence of first derivatives on compact sets at fixed flux. Indeed, on the input space $`T_l=I-U_l^\dagger U_l`$ obeys $`T_{l+1}=(3T_l^2+T_l^3)/4`$, so after its norm becomes small both it and its derivative tend to zero by the product rule. Then $`U_l=U(I-T_l)^{1/2}`$ with a smooth positive square root. The prescription takes the limit in correlators. It makes no claim of a norm limit for the electron mode on arbitrary CFT states.

Thus (2) is a point insertion in a conformal block of the enlarged theory with the identical-insertion monodromy of Section 1. The electron modes (3) act nonlocally. A point label in this block therefore supplies no proof that a local pinning potential in the Laughlin fluid realizes the trial line.

### A finite-mode variant

One may even dispense with the limit in (3) if only the stated bulk properties are required. In a fixed chart $`|\eta|<B`$ use $l=(F+1)^2$ iterations. For fixed $m,k,B$ and $F\to\infty$ the initial singular values are at least $c F^{-rk/2}$. Until a singular value reaches $1/2$ it grows by a factor at least $11/8$. After $O_{m,k,B}(\log F)$ iterations every eigenvalue of $T_l$ is at most $3/4$, and a fixed number of further iterations makes $`\|T_l\|\le1/4`$. Differentiating the recursion for $T_l$ bounds the derivative amplification by $`(6\|T_l\|+3\|T_l\|^2)/4`$, at most $9/4$ initially and less than $1/2$ once $`\|T_l\|\le1/4`$. The initial first derivatives in chart coordinates are bounded by constants depending on $m,k,B$ by the linear factor norm bound. Thus at the specified iteration $`\|T_l\|+\|dT_l\|=O(e^{-c_1 F^2})`$ for some $`c_1>0`$.

The derivatives of $U$ grow at most polynomially in $F$. For example differentiate the spectral-integral identity
$H^{-1/2}=(2/\pi)\int_0^\infty(H+t^2 I)^{-1}dt$
for $H=c^2M^\dagger M$ (diagonalize to check it). Its derivative norm is at most $`\|dH\|/(2\lambda_{\min}(H)^{3/2})`$. The singular-value bound suffices. Hence $U_l-U$ and its first derivatives are exponentially small by $`U_l=U(I-T_l)^{1/2}`$. The two $n$-fold exterior maps and their derivatives incur at most polynomial additional factors by telescoping the tensor products of contractions. The norms of the sea vectors $`(\bigwedge^n U_l)L_n`$ approach one. By the quotient rule, the two normalized sea vectors and their first derivatives differ by $O(e^{-c_2 F^2})$ for some $`c_2>0`$. The normalized coherent wedge contributes the same connection in both cases, because the sea lies in the same orthogonal subspace. Thus bounded-observable expectations and the connection have exponentially small errors, and even summing $O(N^2)$ bounded pair terms is harmless. The exchange law is unchanged exactly, and all singular values stay positive. The limiting formulas below concern (1). This variant uses finite, possibly very high degree, mode polynomials at each flux.

## 3. Exact density and spatial bounds

The one-body density matrix of (1) is

```math
 \gamma=\nu_n(I-P_r)+P_1.                                   \tag{4}
```

Indeed the span of the $k$ added orbitals is fully occupied, its orthogonal complement inside the $r$-jet space empty and the remaining block is the isometric image of the singlet density matrix. Cross terms vanish by fixed numbers in orthogonal spaces. The local number per unit area is $(F+1)/(4\pi R^2)$ times the expectation of (4) in a normalized evaluation vector. For a single defect at the origin, the first $r$ occupations are $1,0,\ldots,0$ and the rest are $\nu_n$. In the flat limit the excess over $\nu_n I$ per unit area is

```math
 \frac{e^{-x}}{2\pi\ell^2}
 \left(1-\frac1m\sum_{j=0}^{r-1}\frac{x^j}{j!}\right),
 \qquad x=\frac{|z_{\rm phys}-\eta_{\rm phys}|^2}{2\ell^2}.
                                                               \tag{5}
```

This follows from the binomial-to-Poisson limit of the coherent-state orbital probabilities. The integral is $1-r/m=1/m$ excess electrons, giving limiting mean charge $-e/m$. At finite size the total excess over the constant $\nu_n I$ is $k(1-r\nu_n)$ by the ranks in (4). The uniform background differs from the thermodynamic one by $O(1/F)$ in magnetic units.

### Local density moment and the mutual braid

Write $T$ for one trial defect and $\delta\rho_T$ for (5), a **number** density. Use the moment of [Nardin and Mazza, Eq. (14)](https://arxiv.org/pdf/2306.13972#page=4) in units of $\hbar$. First take the flat limit about the centre at fixed radial cutoff $x\le X$, then send $X$ to infinity. For fixed $X$ the orbital probabilities converge uniformly on the disk and the uniform background correction contributes $O((X+X^2)/F)$ to the moment. This order of limits excludes any global angular momentum from the regulator. The limiting profile has an integrable polynomial times Gaussian tail.

After angular integration the area element is $`2\pi\ell^2\,dx`$. The moment of orbital $j$ is $`\int_0^\infty (x-1)e^{-x}\frac{x^j}{j!}\,dx=\frac{(j+1)!-j!}{j!}=j`$. Hence

```math
 J_T=\int_{\mathbb R^2}(x-1)\,\delta\rho_T\,d^2z_{\rm phys}
     =0-\frac1m\sum_{j=0}^{r-1}j
     =-\frac{(m-1)(m-2)}{2m}.
```

At $m=3$ the radial excess is $`(2-x)e^{-x}\,dx/3`$, giving $J_T=-1/3$. For comparison, [Nardin and Mazza, Eq. (15)](https://arxiv.org/pdf/2306.13972#page=4) give the conventional Laughlin series $J_p=-p^2/(2m)+p/2$, with $p=+1$ for the ordinary quasihole $H$ and $p=-1$ for its antiparticle $E$. The latter is the target for a physical quasielectron in the Laughlin phase. The paper distinguishes this target from the spin of Laughlin's original derivative ansatz. At $m=3$, $J_H=+1/3$ and $J_E=-2/3$. The difference $`J_T-J_E=1/3`$ survives reduction modulo one.

[Nardin, Ardonne and Mazza, Eq. (9)](https://arxiv.org/pdf/2211.07788#page=3) give $`\kappa_{aa}=2J_a-J_{aa}`$ modulo one for a full braid of identical particles. Their [extension immediately following (9)](https://arxiv.org/pdf/2211.07788#page=4) gives

```math
 \kappa_{ab}\equiv J_a+J_b-J_{ab}\pmod 1 .
```

Here $\kappa$ is the AB-subtracted phase of a full counterclockwise braid in turns, and $J_{ab}$ is the moment of the rotationally symmetric stacked object. The disk argument uses rotationally covariant transport and screening. Far from the edge, two separated local density perturbations add, and the edge angular momentum is unchanged as the same pair is moved and stacked. Integrality for the centred stack then fixes that edge term modulo one. Applying the formula to $T,H$ would require such a common family, with the isolated moments above. Local fusion to the vacuum is an **additional** condition giving $J_{TH}\equiv0$ modulo one. Cancellation of mean charges alone does not imply it.

Under these conditions, at $m=3$ the two predictions in turns are

```math
 \begin{aligned}
 \kappa_{TH}&\equiv -1/3+1/3-0=0,\\
 \kappa_{EH}&\equiv -2/3+1/3-0=-1/3
 \end{aligned}
 \qquad\pmod 1 .
```

The second line is the expected Laughlin mutual braid. In fact, for every odd $m\ge3$ the discrepancy is $`J_T-J_E=2-m/2-1/(2m)\equiv(m-1)/(2m)`$ modulo one. A common change of spin convention linear in the charge cancels for opposite charges. Recovering $-1/3$ at $m=3$ with the trial moment and the same relation would require $J_{TH}\equiv1/3$, inconsistent with vacuum fusion. The zero above is a **conditional prediction**. We have no mixed trial path on which to compute a holonomy.

### What the identical-defect test measures

Put two identical centres at $0,t$ in (1) and let $t\to0$ at fixed flux. The ray has a limit even though the displayed section vanishes. Discard the scalar branch and divide the coherent wedge by $\bar t$. Expanding the kernel gives

```math
 \frac{K_F(\cdot,0)\wedge K_F(\cdot,t)}{\bar t}
 \longrightarrow e_0^F\wedge \sqrt F\,e_1^F .
```

The multiplier tends to $z^{2r}$, still injective, so its polar isometry tends to the shift by $2r$ in the orthonormal bases. Thus in the flat limit the first two orbitals are filled and the uniform sea is missing from the first $2r$ orbitals. The same moment calculation gives

```math
 J_{TT}=1-\frac{(2r)(2r-1)}{2m},\qquad
 2J_T-J_{TT}=\frac{r^2}{m}-1\equiv\frac1m\pmod 1 .
```

At $m=3$ this gives $J_{TT}=-1$ and the combination is $+1/3$, consistent with the identical-defect full braid in Section 4. This algebraic agreement involves no ordinary quasihole. Equation (1) supplies no mixed family, screened transport through stacking with $H$, or vacuum fusion channel. The sphere has no disk edge, and neither the density tails below nor the correlation and energy estimates in Section 5 establish those hypotheses or a gapped local Hamiltonian realizing the rays. The trial moment, the screened vacuum-fusion assumptions and the expected mutual braid cannot all hold together. We have not determined which physical hypothesis would fail in an attempted extension.

### Spatial bounds for separated centres

Here are estimates justifying localization and controlling derivatives used below. Use

```math
 d_{ab}=\sqrt F\,\sin(\theta_{ab}/2),\qquad
 ds_F=\sqrt F\,|d\eta|/(1+|\eta|^2),
```

where $\theta$ is the central angle. In the flat limit these lengths are in units of $\sqrt2\ell$. Let $`d=\min_{a\ne b}d_{ab}`$ for $k\ge2$. Constants in the estimates can depend on fixed $m,k$. An orthonormal frame for each $s$-jet space is obtained by rotating the first $s$ orbitals at zero. Indeed the subspace orthogonal to it consists of sections with a zero of order at least $s$ there, a rotation-invariant description.

Between two such frames, matrix elements for bounded indices $i,j$ are bounded by

```math
 C_{i,j}(1+d_{ab})^{i+j}\exp(-d_{ab}^2/4)                    \tag{6}
```

for sufficiently large $F$. To see this, rotate one point to zero. In the spinor polynomial for the $j$-th orbital, the two linear factors have moduli of coefficients $`(c_0,s_0)`$ and $`(s_0,c_0)`$ with $`s_0=d_{ab}/\sqrt F`$, $`c_0^2=1-s_0^2`$. The absolute coefficient in the normalized $i$-th orbital is bounded by the sum over $h$ of

```math
 \sqrt{\binom Fj/\binom Fi}\binom{F-j}{i-h}\binom jh
 c_0^{F-i-j+2h}s_0^{i+j-2h},
```

using only valid indices. The powers of $F$ cancel after inserting $s_0$ and $`c_0^{F-i-j}\le e^{-d_{ab}^2/4}`$ for $F\ge 2(i+j)$. Along a unit-speed tangent one can choose the infinitesimal rotation with zero spin about the local axis. It mixes $j$ with $j\pm1$ with coefficients bounded by $\sqrt{j+1}$ and $\sqrt j$, by the spin ladder matrices divided by $\sqrt F$. This proves the same type of bound on first derivatives in such frames, allowing one more power of $1+d_{ab}$.

Let $B_s$ concatenate the orthonormal frames, and $`G_s=B_s^\dagger B_s`$. Define the positive, frame-independent determinant $`g_s=\det G_s`$. At large separation $`G_s=I+E_s`$ with zero diagonal blocks, and both $`\|E_s\|`$ and its directional derivative for unit total speed are bounded by $C(1+d)^{2s}e^{-d^2/4}$. The polynomial times Gaussian is eventually decreasing, so this estimate is uniform even when some pairs are much farther apart. For $`\|E_s\|\le1/2`$,

```math
 P_s=B_sG_s^{-1}B_s^\dagger,\quad
 \|P_s-B_sB_s^\dagger\|_1\le C\|E_s\|,\quad
 |d_{\rm ext}\log g_s|\le C(1+d)^{2s}e^{-d^2/4}.              \tag{7}
```

Here $`\|\cdot\|_1`$ is trace norm and $d_{\rm ext}$ denotes exterior derivative. The trace bound follows from bounded rank and the inverse formula, and the derivative from $`\mathrm{Tr}G_s^{-1}d_{\rm ext}G_s`$. Derivatives of $g_s$ are independent of frame rotations.

By (6), the individual jet projectors have Gaussian tails, with polynomial factors, tested against an evaluation vector. Their traces outside a ball of radius $b$ tend uniformly to zero as $b\to\infty$, since $d\mu$ integrated over azimuth is $`2u\,du/F`$ in radial distance $u=\sqrt F\sin(\theta/2)$. Integrating a projector density over a region tests it against an operator between $0$ and $I$, by the coherent-state resolution of identity. Thus (7) controls the integrated error as well. In balls with $1\ll b\ll d$ and $b^2/F\to0$ each excess tends to $1/m$. This argument excludes a displacement of the mean-density core at large separation. In fact the occupation at each specified centre is exactly one.

## 4. The Berry connection

Write $\mathcal A_s$ for the connection of the unit wedge in the column order of $J_s$ and $A_U=i\mathrm{Tr}U^\dagger dU$. In this section $d$ in differential expressions denotes exterior derivative. For the normalized state (1),

```math
 A=\mathcal A_1+\nu_n A_U-\beta\,d\arg\Delta.               \tag{8}
```

For example, differentiate an orthonormal moving one-body basis completed from the occupied coherent subspace and the columns of $U$. Its infinitesimal matrix acts in an exterior power by summing over slots. Taking the expectation contracts this matrix with the one-body density. Equation (4) gives the first two terms. Orthogonalizing a column frame by the positive inverse Gram square root preserves its wedge phase. The last term follows from $i e^{-i\varphi} d e^{i\varphi}=-d\varphi$.

The key determinant identity is

```math
 A_U=r^2\,d\arg\Delta-\mathcal A_r.                           \tag{9}
```

To prove it, complete the columns of $M$ by the low monomials $C=(1,z,\ldots,z^{rk-1})$. The determinant $[M,C]$ is a nonzero constant in fixed bases by monicity. Write $J_r=M B+C T$. Then

```math
 T=(J_r^\dagger C)^{-1}J_r^\dagger J_r .
```

The determinant of $J_r^\dagger C$ is a nonzero constant times $\Delta^{r^2}$. These are derivatives through order $r-1$ of consecutive monomials. One obtains the determinant by separating each point into $r$ nearby points in the ordinary Vandermonde, dividing by the within-group Vandermondes and taking the Taylor limit. Each cross pair contributes $r^2$ factors. Hence the phase of $[M,J_r]$ is a constant phase times $e^{-ir^2\arg\Delta}$. Passing to the unitary frame $`[U,J_r(J_r^\dagger J_r)^{-1/2}]`$ changes the determinant only by a positive number. The trace connection of a unitary frame is minus the derivative of its determinant argument. This proves (9), including its sign.

Put $`a(u)=\mathrm{Im}(\bar u\,du)/(1+|u|^2)`$ and $d^c=i(\bar\partial-\partial)/2$. The columns of $J_s$ are antiholomorphic. Normalizing their wedge gives

```math
 \mathcal A_s=d^c\log\det(J_s^\dagger J_s)
 =s(F-s+1)\sum_a a(\eta_a)+d^c\log g_s.                     \tag{10}
```

For the second equality, going from the original columns to orthonormal frames at each point divides the Gram determinant by the product of its one-point determinants. At $u$ the one-point determinant is a constant times $`(1+|u|^2)^{s(F-s+1)}`$. For an explicit derivation rotate the point to zero with $z=(u+v)/(1-\bar u v)$. The unitary spinor action on sections multiplies $f(z)$ by $`(1-\bar u v)^F/(1+|u|^2)^{F/2}`$. The derivative evaluation rows at zero are triangular combinations of the rows at $u$ with diagonal $`(1+|u|^2)^{j-F/2}`$. Taking the squared determinant gives the stated power. Finally $`d^c\log(1+|u|^2)=a(u)`$.

One coherent electron has connection $F a$ and curvature corresponding to the magnetic flux, since $da$ is half solid angle. The electromagnetic subtraction for $-e/m$ is $`A_{\rm AB}=(F/m)\sum_a a(\eta_a)`$. Combining (8)–(10) gives the finite-size identity

```math
 \boxed{\begin{aligned}
 A-A_{\rm AB}
 &= -\frac r m\left(1+\frac{r^2(k-1)}{D+1}\right)\sum_a a(\eta_a)
     +\frac{r^3}{m(D+1)}\,d\arg\Delta\\
 &\hspace{8mm}+d^c\log g_1-\nu_n\,d^c\log g_r .
 \end{aligned}}                                             \tag{11}
```

The first term is a curvature correction on the sphere. In particular no order-one coefficient of $d\arg\Delta$ survives in flat space.

For a braid let $L$ be its total length in $ds_F$, and $\mathcal S$ its total signed area in magnetic units, so $F\int\sum a=\mathcal S$ in the bulk chart (individual open segments concatenate by permutation). For sufficiently large minimum separation $d$ the absolute residual phase in radians is bounded by

```math
 C_{m,k}\left(
 \frac{|\mathcal S|}{F}+\frac{|w|}{D+1}
       + L(1+d)^{2r}e^{-d^2/4}\right).                       \tag{12}
```

This follows directly from (7) and (11). For $k=1$ the determinant and winding corrections are absent. The bound goes to zero for ordinary fixed-shape bulk braids scaled to large separation with $d^2/F\to0$, or in the iterated flat and large-separation limits. It is not uniform over arbitrarily many repetitions of a loop, nor does it discard the curvature phase of a macroscopic spherical cap.

For the normalized trial line, adding the endpoint phase from Section 1 gives the AB-subtracted holonomy

```math
 \exp\!\left(i\pi w/m+i\int_{\rm path}(A-A_{\rm AB})\right)
 \longrightarrow e^{i\pi w/m}
```

for fixed $w$ when (12) vanishes. This gives $1/(2m)$ turn for a counterclockwise exchange and $1/m$ turn for a full counterclockwise braid of **identical** defects. A scalar rephasing of the section shifts the endpoint and connection contributions oppositely. The limit concerns their sum.

### A numerical scale for two defects at $m=3$

In a flat chart with one centre fixed at zero and the other circling at radius $`\sqrt{2x}\,\ell`$, put $y=e^{-x}$. Then

```math
 g_1=1-y,\quad g_2=1-(2+x^2)y+y^2,\qquad
 \frac1{2\pi}\oint(A-A_{\rm AB})=
 x\left(\frac{g_1'}{g_1}-\frac{g_2'}{3g_2}\right).           \tag{13}
```

Indeed $K_F(z/\sqrt F,u/\sqrt F)\to e^{z\bar u}$ with all fixed derivatives. At a real displacement $\sqrt x$ the overlap between the first two orbitals and their translates is
$`e^{-x/2}\left(\begin{smallmatrix}1&-\sqrt x\\\sqrt x&1-x\end{smallmatrix}\right)`$,
by expanding $e^{\sqrt x z-x/2}(1,z-\sqrt x)$. Taking the determinant of the block Gram matrix gives $g_2$. On a circle $d^c f(x)=xf'(x)d\theta$. For $x\ge24$ the absolute value of (13) is below $2\cdot10^{-7}$ turns. An upper bound is

```math
 \frac{xy}{1-y}+\frac{x(x^2+2)y}{3[1-(x^2+2)y]}.
```

Each numerator decreases and each denominator increases on this interval. At 24 use $`e^{24}>26\,000\,000\,000`$ by summing through order 79. This estimate applies only to (1).

## 5. A test beyond the one-body density

For fixed $m,k$ with $k$ positive the total expectation of any fixed positive linear combination of the usual forbidden pair projectors of relative angular momentum $1,3,\ldots,m-2$ is $O_{m,k}(1)$ as $F\to\infty$ (with fixed coefficients). This tests the short-distance pair correlations of the state independently of its one-body density.

Rotate a test point to the origin using the same spinor rotation in degrees $D,F$. This transforms $M$ into multiplication by the rotated homogeneous polynomial, up to a constant. Write $u$ for the smallest distance from the test point to a defect in the units of (6). Consider $u\gg1$. Divide the multiplier by its nonzero constant coefficient to get $`1+b_1 z+\cdots+b_{rk}z^{rk}`$. Since each rotated zero has modulus at least $u/\sqrt F$, including the possible zero at infinity, $`|b_h|\le\binom{rk}h(\sqrt F/u)^h`$. Call the scaled multiplication matrix $B$ and set $\alpha=b_1/\sqrt F$.

Identify bounded-index basis vectors in the two spaces by index. With $`a^\dagger e_j=\sqrt{j+1}e_{j+1}`$ and $a$ its adjoint, on every fixed initial segment

```math
 B=I+\alpha a^\dagger+O(u^{-2}),\quad
 B^\dagger=I+\bar\alpha a+O(u^{-2}),\quad
 T=B^\dagger B=I+\alpha a^\dagger+\bar\alpha a+O(u^{-2}).
```

The errors are in norm on the stated columns. The entries of $B$ are $b_h\sqrt{\binom Dj/\binom F{j+h}}$ in row $j+h$, column $j$, with $b_0=1$. This gives the expansions since $F^{-1}\le u^{-2}$, and products are valid by the fixed bandwidth. In particular $`\|(T-I)^2 e_j\|=O(u^{-2})`$.

Let $U'$ be the polar isometry of $B$. It differs from the rotated $U$ by just a scalar phase. The scalar inequality

```math
 |1-\sqrt t(3-t)/2|
   =(\sqrt t-1)^2(\sqrt t+2)/2 \le (t-1)^2,\qquad t\ge0,
```

and $B=U'\sqrt T$ imply

```math
 U'e_j=B(3I-T)e_j/2+O(u^{-2})
      =\left[I+(\alpha a^\dagger-\bar\alpha a)/2\right]e_j+O(u^{-2}). \tag{14}
```

This step avoids a uniform condition-number assumption on $B$.

In degree $D$ let $`S e_j=\sqrt{(j+1)(D-j)}e_{j+1}`$. The spin rotation
$`V=\exp[(\alpha S-\bar\alpha S^\dagger)/(2\sqrt D)]`$
has precisely the displayed first-order expansion on fixed columns. The second-order remainder is bounded by half the norm of the squared generator on the column, using the integral Taylor remainder and unitarity. It is $O(u^{-2})$. Thus in $H_F$ each fixed low orbital $e_j^F$ differs from $U' V^\dagger e_j^D$ by $O(u^{-2})$. For this inverse statement apply (14) also on the neighboring columns and use the first-order expansion of $V^\dagger$ with the isometry bound for its remainder.

Fermion annihilation in a one-body vector has norm at most the vector norm by the canonical anticommutator. Replacing a fixed number of those local modes and their adjoints by the rotated isometric copies therefore costs $O(u^{-2})$ in expectation of fixed bounded-degree products. The copies are exactly orthogonal to the added electrons and $L_n$ is a singlet. Consequently all fixed local orbital correlation functions of equal creation and annihilation degree recover the corresponding Laughlin values at that rate.

For clarity, consider a normalized highest-weight pair of relative angular momentum $`h<m`$, $h$ odd. Its polynomial at the origin in flux $b$ is proportional to $`(z_1-z_2)^h`$, completed homogeneously in each spinor. It has total spin $b-h$, since its $z$-degree is $h$ and the simultaneous raising derivative annihilates it. The pair coefficients in the normalized product basis are proportional to

```math
 (-1)^j\binom hj/\sqrt{\binom bj\binom b{h-j}},\quad 0\le j\le h .
```

After normalization the coefficients at $b=F,D$ differ by $O(1/F)$ by expansion of the fixed-length products of binomial factors. At $D$ this pair annihilator kills $L_n$ because every occupied pair has the factor $`(z_1-z_2)^m`$, hence has no terms of total degree $h$. Every rotation kills it as well. By (14) the norm of the corresponding pair annihilation on (1) is $O(u^{-2})$ when far from the centres. At other points it is bounded by a constant because the number of orbital terms is fixed.

Integrating the rank-one pair projectors of these rotated highest weights over $d\mu$ gives the projector onto spin $F-h$ divided by $2(F-h)+1$. Indeed the orbit spans the irreducible spin multiplet by successive lowerings, the integral commutes with rotations, and its trace is one. The expectation summed over unordered electron pairs equals the corresponding squared pair-annihilation norm summed over an orthonormal basis of the multiplet, by exterior algebra. Thus it is bounded by

```math
 C F\int (1+u)^{-4}d\mu
 \ \le\ C' k\int_0^{\sqrt F} v(1+v)^{-4}\,dv=O(1).
```

This also bounds the contribution from test centres farther than $b\gg1$ from every defect by $O(b^{-2})$. The proof concerns an energy expectation, with no assertion of an isolated eigenvalue.

## 6. Why strict antiholomorphy poses a separate obstacle

The following necessary condition applies even without a CFT ansatz. At a moving centre $t$ in the plane in units $\sqrt2\ell$, let $c_j(t)$ annihilate the $j$-th translated LLL orbital. Put $`n_j=\langle c_j^\dagger c_j\rangle`$ and $`f_j=\langle c_{j+1}^\dagger c_j\rangle`$ in a smooth unit vector $\psi(t)$. Suppose its ray is antiholomorphic, i.e. locally a nonzero vector depending analytically on $\bar t$ times a scalar. Write $`v=(I-|\psi\rangle\langle\psi|)\partial_{\bar t}\psi`$. The perpendicular part of $\partial_t\psi$ is zero. Its Berry curvature in $t=X+iY$ is $`2\|v\|^2\,dX\wedge dY`$ by differentiating $i\langle\psi,d\psi\rangle$.

With orbitals $`e^{z\bar t-|t|^2/2}(z-t)^j/\sqrt{j!}`$ one gets

```math
 \partial_t f_j
 =\sqrt{j+1}(n_{j+1}-n_j)
   +\langle v,c_{j+1}^\dagger c_j\psi\rangle .                \tag{15}
```

Indeed differentiation of the ket orbital $j+1$ gives $-\sqrt{j+1}$ times orbital $j$ plus a diagonal scalar. Differentiation of the bra orbital $j$ gives $\sqrt{j+1}$ times bra $j+1$ and the opposite scalar. The parallel state derivatives cancel by unit normalization. The squared norm multiplying $v$ is the probability of occupation of $j$ and vacancy of $j+1$, bounded by $`\min(n_j,1-n_{j+1})`$.

For a disk or smooth domain $\Omega$, denote area averages by brackets and put $\Phi=\int_\Omega dA$ where $A$ is the Berry one-form. Integrating (15), using $`|f_j|\le1`$, the divergence theorem and Cauchy–Schwarz gives

```math
 \sqrt{j+1}\,|\langle n_{j+1}-n_j\rangle_\Omega|
 \le \frac{|\partial\Omega|}{2|\Omega|}
  +\sqrt{\frac{\Phi}{2|\Omega|}\,
    \min(\langle n_j\rangle_\Omega,1-\langle n_{j+1}\rangle_\Omega)}. \tag{16}
```

Here the flux is real and has no $2\pi$ ambiguity. If the area-normalized curvature tends to the AB value $`\Phi/(2|\Omega|)\to 1/m`$ on large disks, and the mean central occupation tends to one, then

```math
 \liminf\langle n_1\rangle_\Omega\ \ge\ 1-1/m .
```

Indeed any subsequential limit $b$ satisfies $1-b\le\sqrt{(1-b)/m}$. Equivalently for exact central saturation $f_0=0$, so (15) yields the pointwise inequality $`\|v\|^2\ge1-n_1`$. This latter inequality is sharp as an inequality between local derivatives, e.g. a single moving coherent electron has $n_1=0$ and $`\|v\|^2=1`$.

For (1) the occupied evaluation vector and empty first derivative orbital at each centre give $`n_0=1,n_1=0`$ for a single defect. More generally at multiple centres $n_0=1$ and $n_1$ is exponentially small at large separation by (6)–(7), due to the other coherent orbitals. Even at finite flux, the one-centre version of (15) at zero follows using $`t=\sqrt F\,\eta`$ and the spin ladder matrices, whose first coefficient in these units is $1$. By (10) its actual half-curvature there is $`1-\nu_n r(F-r+1)/F<1`$. Thus **no scalar normalization, branch or gauge makes (1) antiholomorphic**. This obstruction also applies to other saturated, first-orbital-empty cores with sub-electronic curvature. It leaves open cores with a different occupation profile.

### A sharp decay restriction without central saturation

Here is a more general obstruction. It uses a bulk condition on **unwrapped** Berry fluxes. Let $\nu=1/m$. On each fixed disk of the moving coordinate $t$, eventually assume nonvanishing antiholomorphic lifts $s_N(\bar t)$ of the rays. Other defects can recede to infinity. Suppose the curvature measures converge weakly on compact subsets to $`2\nu\,dX\,dY`$. This follows, for example, from AB convergence of the real Berry integrals in smooth single-valued gauges on every fixed disk (arbitrary centre and radius), since the measures are positive. To see the implication, masses on compact sets are bounded by larger disks. Integrate the disk-mass convergence against continuous compactly supported functions of the disk centre at fixed small radius, use Fubini and divide by disk area. The disk averages of the test functions approximate them uniformly as the radius shrinks. A large-loop condition alone, or convergence only modulo $2\pi$, is not assumed to imply this local condition.

Take any $t$-independent observable $0\le Q_N\le I$ and suppose its **normalized** expectations averaged over the angle of $t$ tend to $p(x)$ at $`|t|^2=x`$, where $p$ is continuous. An example is occupation of the coherent orbital at a fixed observation point while the defect moves around it. In a homogeneous bulk this is the radial density profile in units of the filled LLL density. Then necessarily

```math
 p(x)=e^{-\nu x}\sum_{j\ge0} a_j\frac{(\nu x)^j}{j!},
 \qquad 0\le a_j\le1.                                       \tag{17}
```

In particular, for any constant $p_\infty$, a bound

```math
 |p(x)-p_\infty|\le C(1+x)^b e^{-\alpha x},
 \qquad \alpha>2\nu,\quad x\ge0                              \tag{18}
```

forces $p\equiv p_\infty$. This excludes **every nonzero finite orbital correction to a uniform density** in the translated radial profile, since such a correction is $e^{-x}$ times a polynomial and $`1>2/m`$. This includes (5) but does not require its central occupation or sign pattern.

**Proof of (17).** Work on a fixed open disk of radius $R$ about zero. Write $`b_N\,dX\,dY`$ for half the curvature. By (15)'s curvature calculation or differentiation of the norm,
$`\nabla^2\log\|s_N\|^2=4 b_N`$ and $b_N\ge0$. On this disk form

```math
 u_N(t)=\frac2\pi\int_{|z|<R}\log|t-z|\, b_N(z)\,d^2z,
```

and let $u$ be the same expression with $b_N$ replaced by $\nu$. The identity $`\nabla^2\log|t|=2\pi\delta_0`$ follows by integrating the radial derivative around a small circle. The masses are uniformly bounded and the boundary has zero limiting mass. Hence $u_N$ is uniformly bounded above and $u_N\to u$ in local $L^1$. In detail, replace the logarithm by $`\max(\log|t-z|,\log\epsilon)`$. The truncated integrals converge pointwise by weak convergence and are bounded at fixed $\epsilon$. The integrated truncation error is bounded by a constant times $\int_0^\epsilon s\log(\epsilon/s)ds$ uniformly, by positivity and Fubini.

The difference $`\log\|s_N\|^2-(u_N-u+\nu|t|^2)`$ is harmonic. On a disk it is twice the real part of an antiholomorphic function, by harmonic conjugation. Rescale the lift by the exponential of minus that function. Its squared norm now tends in local $L^1$ to $`e^{\nu |t|^2}`$ and is locally uniformly bounded above, using the upper bound on the potentials. This gauge change leaves normalized expectations fixed.

Expand the new lift as $`\sum_j v_{N,j}\bar t^j`$. The angle averages of its norm squared and its unnormalized $Q_N$ expectation are respectively power series in $x$ with coefficients $`\|v_{N,j}\|^2`$ and $`\langle v_{N,j},Q_N v_{N,j}\rangle`$. Each second coefficient lies between zero and the corresponding first one. The series converge in local $L^1(dx)$ to $e^{\nu x}$ and $e^{\nu x}p(x)$, respectively. For the second assertion multiply the normalized expectations by the squared norm, replace the latter by its radial limit using $0\le Q_N\le I$, and apply bounded convergence to the angular averages.

On any smaller closed interval $[0,\rho]$ with $`\rho<R^2`$, a bound at some $x_0\in(\rho,R^2)$ dominates both series termwise by a geometric majorant of ratio $\rho/x_0$. Subsequence extraction of coefficients thus gives analytic limits, unique by the $L^1$ limits and continuity. The first limiting coefficients are $\nu^j/j!$, so the second have the form in (17). Uniqueness makes them consistent as $R$ increases.

**Proof of (18)'s consequence.** For $`\mathrm{Re}s>0`$, termwise Laplace transformation gives

```math
 \int_0^\infty e^{-sx}(p(x)-p_\infty)\,dx
 =\sum_{j\ge0}\frac{(a_j-p_\infty)\nu^j}{(s+\nu)^{j+1}}.
```

The series is analytic outside $`|s+\nu|\le\nu`$ and vanishes at infinity. Under (18) the integral is analytic in $`\mathrm{Re}s>-\alpha`$, which contains the entire closed disk. The overlap is connected, so the two representations glue to an entire function vanishing at infinity. By Liouville's theorem it is zero. Uniqueness of the Laurent coefficients gives $`a_j=p_\infty`$ for all $j$.

The exponent $2\nu$ is sharp with only the ray and bounded-observable hypotheses. For instance $a_j=\nu+2\nu^2(-1)^j$ lies in $[0,1]$ for the stated fillings. In an orthonormal basis $e_j$ take $`s(\bar t)=\sum_j(\sqrt\nu\,\bar t)^j e_j/\sqrt{j!}`$ and diagonal $`Q e_j=a_j e_j`$. Its half-curvature is $\nu$ and its excess is $2\nu^2e^{-2\nu x}$, even integrating to $\nu$ in $dx$. This establishes sharpness for abstract rays and bounded observables only. Ordinary exponential decay in **distance** is compatible with the obstruction, since (18) concerns squared distance.

## 7. Independent check of the disk proposal

I interpret the proposed droplet test as the local operator of [Kjäll et al., Eqs. (59)–(61) and the text immediately following](https://arxiv.org/abs/1711.01211), distinct from the cylinder zero-mode modifications. Use the full planar LLL projector without a hard angular-momentum cutoff. Write $z,t$ in units of $\sqrt2\ell$, $`x=|t|^2`$, and $`\delta(z)=\prod_{i<j}(z_j-z_i)`$. At $m=3$ their ground state before projection has polynomial $\delta^4\bar\delta$. With the prescribed Gaussian the projection integral against the Bargmann kernel has weight $`e^{-\lambda\sum |w_i|^2}`$, $\lambda=4/3$. Up to fixed factors per variable,

```math
 \int_{\mathbb C}e^{z\bar w} w^a\bar w^b e^{-\lambda |w|^2}\frac{d^2w}{\pi}
  =\lambda^{-a-1}\partial_z^b z^a ,
```

by angle integration and the factorial moment. The power of $\lambda$ after multiplication is common to all terms since the total analytic degree is fixed. Inserting external unit antichiral vertices multiplies by $`\prod_{i,a}(\bar w_i-\bar t_a)`$ and their mutual antichiral Vandermonde. Thus, suppressing scalar constants and real Gaussian factors, the exact projected polynomials for zero, one and two defects (one pinned at zero) are

```math
 G=\delta(\partial)\delta^4,\qquad
 D_t G,\qquad \bar t\,D_tD_0G,\qquad D_t=\prod_i(\partial_i-\bar t).    \tag{19}
```

The mutual factor is up to a constant sign. It is fermionic, shifting a full-circle Berry integral by one turn. It cannot give a fractional full-braid monodromy. The derivatives here act on the projected *modified* ground state.

Let $`W_1(x),W_2(x)`$ be the squared norms of $`D_tG,D_t D_0G`$ dropping the mutual factor, up to constant multiples. Distinct powers $\bar t^j$ have different total electronic degrees, hence are orthogonal. A Slater with increasing exponents $a$ in the unnormalized monomial basis has squared norm $`N!\prod_i a_i!`$. Consequently both $W$'s have nonnegative integer coefficients after removing $N!$. A circuit $`t=\sqrt x\,e^{i\theta}`$ gives the following Berry turns by differentiating $\bar t^j$ in the normalized state

```math
 B_i=x W_i'(x)/W_i(x),\qquad B_{\rm full}=1+B_2,\qquad
 B_{\rm AB}=x/3.
```

The matched one-defect subtraction $`B_2-B_1`$ and direct electromagnetic subtraction $B_2-x/3$ need not agree at small $N$.

For example at $x=8$, i.e. radius $4\ell$, the computed values in turns are

| $N$ | $B_1$ | $B_2$ | $B_2-x/3$ | $`B_2-B_1`$ |
|---:|---:|---:|---:|---:|
| 5 | 4.01578682 | 4.57409954 | 1.90743287 | 0.55831272 |
| 6 | 3.68481791 | 4.62237029 | 1.95570363 | 0.93755238 |
| 7 | 2.94657975 | 3.91081604 | 1.24414937 | 0.96423629 |

An exact finite-size result for $N=7$ is

```math
 0.840 < B_2-B_1 < 0.972\qquad(7\le x\le 9).
```

Thus the matched result on this interval is farther than $1/3$ turn modulo one from $+1/3$. This bound is specific to seven electrons. The droplet has no demonstrated scale separation between the core size, loop radius and distance to the edge. In particular, a value of the direct subtraction close to $1/3$ modulo one at one radius would not verify bulk statistics.

### Reproduction and checks

Run the accompanying standard-library verifier with Python 3.9 or later using

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py > verification_output.txt
```

The captured output includes both conventions for the scalar factor between the two identical disk insertions. All disk arithmetic prior to decimal display is integral or rational. The following details specify the algorithm and the scope of the checks.

**Vandermonde coefficients.** Let $C_a$ be the coefficient in $\delta^4$ of a monomial with exponents sorted in decreasing order. Symmetry permits sorting. If $`a_1>4(N-1)`$ the coefficient is zero, and equality reduces to deleting the first variable. Otherwise

```math
 (a_1-4(N-1))C_a
 =4\sum_{j>1}\sum_{h=1}^{a_j} C_{\mathrm{sort}(a+h e_1-h e_j)} .
```

This follows by applying $`z_1\partial_1`$ to the product and expanding $`z_1/(z_1-z_j)`$ in $`z_j/z_1`$. Each recursion increases the largest power or reduces the variable count. The base constant is $1$.

**Projected Slater coefficients.** For increasing $a$ of sum $3N(N-1)/2$, the coefficient of $G$ is

```math
 \frac{\sum_{\sigma}\mathrm{sgn}(\sigma)C_{\mathrm{sort}(a+\sigma)}
                    \prod_i(a_i+\sigma_i)!}{\prod_i a_i!},
```

where $\sigma$ permutes $0,\ldots,N-1$. Enumerating $a_i-(i-1)$ in one-based indexing as a partition enumerates all possible Slaters with $a_N\le4(N-1)$. The verifier splits the determinant by subsets and stores multisets in a base greater than $N$, so count addition has no carries. For $N=3,4$ it independently multiplies the full polynomial and differentiates by brute force.

**Disk interval certificate.** Acting by $D_t$ on a determinant lowers each exponent by zero or one, with derivative coefficient equal to the original exponent for each lowering. Repeats give zero and the remaining order cannot reverse. The factor $(-1)^j$ is common to a sector and drops out of its norm. Add amplitudes before squaring. For the interval certificate form the numerator $`x(W_2'W_1-W_1'W_2)`$ and denominator $`W_1W_2`$. Substitute $x=(t+(t+1)u)/(20(1+u))$ for integers $`140\le t<180`$ and clear the denominator to degree $14$. Both strict inequalities hold coefficient by coefficient, including the leading terms for the endpoints $u=\infty$. These intervals cover $[7,9]$.

**Sphere connection.** The sphere checks compare two exact calculations for $k=2$ at $0,t$ under rigid rotation. If $L_z$ here counts polynomial degree, the direct connection in turns is $\mathrm{Tr}(\gamma L_z)-nD/2-2rn-\beta$. Indeed the rotating multiplier is $`e^{2ir\theta}e^{-i\theta L_z^{F}}M e^{i\theta L_z^D}`$, and the polar part transforms identically. Independently, after removing the first $s$ rows spanned by the fixed jet at zero, Cauchy–Binet gives the moving jet determinant up to a constant as

```math
 \sum_{\substack{I\subset\{s,\ldots,F\}\\|I|=s}}
  \left(\prod_{i\in I}\binom Fi\right)
  \prod_{i<j\in I}(j-i)^2\,
  |t|^{2(\sum_{i\in I}i-s(s-1)/2)}.
```

The derivative rows give falling factorials with monic leading terms, hence the Vandermonde. Its logarithmic derivative with respect to $`\log |t|^2`$ gives the jet turns in (8)–(9). Omitting the fractional correction is an intentionally failing control. For non-rigid tangents at three and four real centres the verifier also recovers $p$ independently from the power sums and checks (9) by differentiating $M$ and $J_r$ along imaginary velocities. For either full column rank matrix $C$ the unit-wedge connection is $`-\mathrm{Im}\mathrm{Tr}[(C^\dagger C)^{-1}C^\dagger dC]`$ by differentiating the wedge determinant and removing its real normalization derivative.

**Numerical cross-checks.** A 70-digit decimal calculation additionally iterates the polar map, forms all four-electron amplitudes at $m=3$, $n=2$, $k=2$, $t=1$, and checks the norm, occupations and angular Berry integral against the exact results. This is a numerical cross-check. For (13), rational Taylor bounds through order 180 with a geometric bound on the remaining terms enclose the exponential and the displayed remainder before rounding.

**Local moments.** For $m=3,5,7$ the verifier integrates the one-defect and stacked two-defect excess profiles by factorial moments. It checks the identical moment combination and the arithmetic of the conditional comparison with the ordinary quasihole. This calculation assumes the vacuum value for the mixed stacked moment solely to test compatibility.

The finite computations check the formulas and a finite droplet prediction. Bounds (6)–(12) control the limiting mean charge and the identical-defect trial-line holonomy. The antiholomorphic results are conditional on the hypotheses in Section 6. Both identification with the physical Laughlin quasielectron and a strictly antiholomorphic insertion in the unchanged Laughlin correlator remain open.

