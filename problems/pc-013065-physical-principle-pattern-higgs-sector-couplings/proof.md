# A sharp lower bound on flavor-changing Higgs and top decays from a single flavon

**Physics Commons PC-13065 · Partial Result**

## 1. Result and scope

In one explanation of flavor hierarchies, each Yukawa entry counts insertions of a field whose vacuum value breaks a family symmetry. Mixing its radial mode into the Higgs makes that count observable. Can unmeasured quark rotations hide **all** the flavor change while the scalar potential indicates nonzero mixing with this field?

Here is a quantitative answer in a specified tree-level effective theory. Let $c=\kappa_V$, let $\kappa_3$ be the normalized light cubic, and put

$$
 t=\frac{\kappa_3-c^3}{1-c^2},\qquad 0<c<1.
$$

For the six unordered same-charge quark pairs, take the four flavor-changing Higgs widths (both conjugate states) and the two top widths into a Higgs. With positive, purely kinematic weights $C_{ij}\omega_{ij}$ specified in Section 4, the theorem is

$$
 \boxed{\displaystyle
 {\cal W}=2\sum_{ij}\frac{\Gamma_{ij}}{C_{ij}\omega_{ij}}
 \ \ge\ t^2\,\mu_Q(V),\qquad
 \mu_Q(V)=\min_{A\sim Q}\left(\|\operatorname{off}A\|_F^2+
 \|\operatorname{off}(V^\dagger A V)\|_F^2\right).} \tag{1}
$$

Here $V$ is the CKM matrix, $Q$ the diagonal left quark charges and $\sim$ unitary similarity. The coefficient is **optimal** over arbitrary complex monomial coefficients and freely chosen integer right charges, at fixed masses, mixing matrix and scalar parameters. The proof includes attainability despite the integral spectra. For three distinct integer left charges the least possible coefficient over such charges is attained at $(2,1,0)$. For nonuniversal integer charges allowing repetitions it is attained at $(0,0,1)$.

For every unitary $V$ in the magnitude intervals of Section 6, the respective coefficients are at least **0.052035532291** and **0.001705272391**. The hierarchical example $(3,2,0)$ gives at least **0.057151349464**. Section 7 certifies much tighter global minima at one specified complex $V$, with interval width $10^{-15}$. Section 8 gives a converse test with phase-resolved couplings and determines all higher local Higgs contacts. These are conditional statements about a class of mechanisms. They do not identify the mechanism in nature.

## 2. Definition of the model

Use canonical kinetic terms, one electroweak doublet $H$ and one complex gauge singlet $S$. Write $H^0=(v+\phi)/\sqrt{2}$ in unitary gauge and $S=(f+\sigma+i\eta)/\sqrt{2}$, with $v,f>0$. Impose, at the scale of the tree calculation,

$$
 X=(H^\dagger H-v^2/2)/v,\qquad Y=(S^\dagger S-f^2/2)/f,\qquad
 {\cal V}=\tfrac12 (X,Y){\cal M}^2(X,Y)^T+\tfrac12 m_\eta^2\eta^2 .
$$

The last term is a soft phase-symmetry breaking, $m_\eta^2>0$. The real symmetric matrix has eigenpairs $((c,s),m_h^2)$ and $((-s,c),M^2)$ with $c^2+s^2=1$, $M>m_h>0$, $m_h$ about 125 GeV. Thus the displayed vacuum is a global minimum by positivity and the scalar Hessian is as prescribed. The canonical light field is $h=c\phi+s\sigma$. The potential is restricted. In particular there is no independent singlet cubic or linear portal.

Assume three families with a unitary charged current, no extra fermion admixtures, and nonzero, pairwise distinct masses within each charge sector. In a weak basis the only mass operators are

$$
 -{\cal L}_Y=\sum_{F=u,d}\sum_{i,j} y^F_{ij}\,
 \overline{Q_{Li}} H_F F_{Rj}(S/\Lambda)^{q_i+r^F_j}+\mathrm{h.c.},
 \qquad H_d=H,\quad H_u=i\tau_2 H^* .
$$

A global family selection rule can assign charges $q_i,-r^F_j,0,+1$ to $Q_{Li},F_{Rj},H,S$ respectively. Assume integers with **all** sums nonnegative, $\epsilon=f/(\sqrt2\Lambda)\in(0,1)$ and arbitrary finite complex $y^F_{ij}$ including zeros. This is the single leading monomial assumption. It excludes opposite powers made with $S^*$, additional neutral insertions, derivative and kinetic operators. The rule alone would allow neutral insertions. We do not require that soft breaking or quantum corrections preserve this truncation. We make no anomaly cancellation, perturbative UV completion or naturalness assertion.

For motivation take $Q=(3,2,0)$, $r^u=(5,2,0)$ and $r^d=(4,3,3)$, in the sign convention here. In units $v/\sqrt2$ the mass matrix is $\operatorname{diag}(\epsilon^{q_i})y^F\operatorname{diag}(\epsilon^{r^F_j})$. For fixed coefficients with nonvanishing trailing principal minors, products of the largest $k$ singular values scale as $\epsilon$ to the sum of the $k$ smallest left and $k$ smallest right charges. Indeed, the matrix on the $k$th exterior power consists of the minors, each with the row and column powers factored out. Its operator norm equals this singular-value product by singular value decomposition, and lies between its largest absolute entry and a dimension constant times that entry. Taking ratios gives the powers $(8,4,0)$ and $(7,5,3)$ in increasing mass order.

The components $i$ of the heaviest left singular vector are $O(\epsilon^{q_i-q_3})$ by the row norms divided by the largest singular value. Those of the lightest are $O(\epsilon^{q_1-q_i})$ by the same argument for the two-row minors omitting $i$ on the second exterior power (the complementary unitary minors have the lightest vector's moduli). Orthogonality then bounds components 1 and 3 of the middle vector by $O(\epsilon)$ and $O(\epsilon^2)$. Taking overlaps gives $|V_{12}|,|V_{23}|,|V_{13}|=O(\epsilon),O(\epsilon^2),O(\epsilon^3)$, respectively, allowing cancellations. This hierarchy motivation and choice of charges are familiar from [Hunting the Flavon, Eqs. (10)–(13)](https://arxiv.org/pdf/1603.06950). The optimization below does not impose the asymptotic coefficient hypothesis. Its lower bound survives imposing coefficient cuts, while saturation may be lost.

## 3. From the potential to the chiral couplings

Set the heavy fields to zero in the **local vertices**, without solving their equations of motion. Along $h$, $(X,Y)^T=(c,s)^T h+(c^2/v,s^2/f)^T h^2/2$. Define $\kappa_3=v{\cal V}'''(0)/(3m_h^2)$ and $\kappa_4=v^2{\cal V}''''(0)/(3m_h^2)$. Projection onto the two eigenvectors gives

$$
 \kappa_V=c,\qquad t=vs/f,\qquad
 \kappa_3=c^3+s^2 t,\qquad
 \kappa_4=\kappa_3^2+\frac{M^2}{m_h^2}c^2 s^2(c-t)^2 . \tag{2}
$$

The gauge coupling follows from the doublet kinetic term. Equations (2) fix $t$ including its sign, $s=\operatorname{sgn}(t)\sqrt{1-c^2}$ and $f=vs/t$. A measured quartic fixes $M$ if $c\ne t$, subject to $M>m_h$. For $c=t$ it requires $\kappa_4=\kappa_3^2$ and leaves $M$ free. For $0<c<1$, $t=0$ is impossible at finite $f$. At $c=1$ there is no light flavon component and the division defining $t$ from the cubic is inapplicable.

Let $M_F$ be the vacuum mass matrix. Write $L_F^\dagger M_F R_F=D_F$ with positive diagonal masses, $V=L_u^\dagger L_d$. Use $A_F=L_F^\dagger Q L_F$, $B_F=R_F^\dagger\operatorname{diag}(r^F)R_F$ and $\mathcal L_F(K)=A_F K+K B_F$. Hence $A_d=V^\dagger A_u V$. With $z=h/v$ the weak-basis mass entry is multiplied by $(1+cz)(1+tz)^{q_i+r^F_j}$. In a fixed mass basis the Yukawa matrix $G_F$ defined by $-h\bar F_L G_F F_R$ plus its conjugate in the Lagrangian obeys

$$
 vG_F=cD_F+t\,\mathcal L_F(D_F),\qquad
 \sum_i\left(\frac{vG_{F,ii}}{m_i}-c\right)
 =t\left(\sum_i q_i+\sum_i r^F_i\right).                         \tag{3}
$$

Every diagonal entry is real. In the hierarchy example the trace shifts are $12t$ and $15t$. For a fixed charge assignment either nonzero trace multiplier calibrates the same $t$ without using a scalar self-coupling. All these statements refer to tree vertices in the given field convention.

## 4. The rate theorem and its sharpness

For $i<j$ in mass order suppress $F$ and put $a=m_i$, $b=m_j$. For $uc,ds,db,sb$ assume $m_h>a+b$, set $e=-1$ and let $\Gamma_{ij}$ sum $h\to i\bar j,j\bar i$. For $ut,ct$ assume $b>m_h+a$, set $e=+1$ and take $\Gamma_{ij}$ for unpolarized $t_{\rm quark}\to ih$ (one parent). Define

$$
 \begin{split}
 d&=e(a^2+b^2-m_h^2),\quad \lambda=d^2-4a^2b^2,\quad
 C_{ij}=\frac{\sqrt{\lambda}}{\pi v^2}
 \begin{cases}3/(8m_h^3)& e=-1,\\1/(32b^3)& e=+1,\end{cases}\\
 L&=d(a^2+b^2)+4e a^2 b^2,\qquad
 N=2ab[d+e(a^2+b^2)],\qquad
 \omega_{ij}=\frac{(b^2-a^2)^2\lambda}{L}.
 \end{split}                                                       \tag{4}
$$

In particular $C\omega$ has units of mass. These are partonic Born widths. We use the standard relativistic spin sums $\not p\pm m$, chiral projectors $P_{R,L}=(1\pm\gamma_5)/2$, and the integrated two-body phase space factor $\sqrt\lambda/(16\pi m_{\rm parent}^3)$ multiplying the angle-independent spin-summed, initial-state-averaged squared amplitude.

To see the interference explicitly let $u=vG_{ij}$ and $w=vG_{ji}^*$. In the trace of $(\not p_i+a)(uP_R+wP_L)(\not p_j+eb)(u^*P_L+w^*P_R)$ the diagonal terms give $2p_i\cdot p_j=d$ each and the cross terms give $2eab$ each. This follows from $P_R\gamma^\mu=\gamma^\mu P_L$, $\mathrm{tr}P_R=\mathrm{tr}P_L=2$ and the two-gamma trace. Multiplication by $3\cdot2$ for color and conjugate Higgs decays, or $1/2$ for the top spin average with color cancelling, gives

$$
 \Gamma_{ij}/C_{ij}=d(|u|^2+|w|^2)+4eab\,\mathrm{Re}(u w^*).
$$

Set $x=A_{F,ij}$, $y=B_{F,ij}$. Hermiticity gives $(u,w)=t(bx+ay,ax+by)$. The real symmetric form in $(x,y)$ after extracting $t^2$ has diagonals $L$ and off-diagonals $N$. It is positive definite since $d>2ab$ and $b>a$. Its determinant is $(b^2-a^2)^2\lambda$ by congruence. Thus

$$
 \frac{\Gamma_{ij}}{C_{ij}\omega_{ij}}
 = t^2\left(|x|^2+\frac{L}{\omega_{ij}}\left|y+\frac{N}{L}x\right|^2\right).
                                                                    \tag{5}
$$

Discard the square, sum and use Hermiticity to count both off-diagonals. This proves (1).

**Attainment.** Compactness supplies a minimizing $A$. Take $A_u=A$, $A_d=V^\dagger A V$. Independently in each sector prescribe the Hermitian zero-diagonal matrix $E$ with upper entries $-Nx/L$, using the corresponding pair weights. To make $B$ with this off-diagonal and integer spectrum we use the following elementary completion argument.

Let $\rho=\|E\|_{\rm op}$ and choose increasing integer targets $r_i$ separated by more than $2\rho$ with $\min r_i+\min q_i\ge0$. For $\|z-r\|_\infty\le\rho$, the ordered eigenvalues $\ell_i(z)$ of $\operatorname{diag}z+E$ satisfy $|\ell_i(z)-z_i|\le\rho$. Indeed the ordered diagonal entries are already sorted and the Hermitian min-max principle applied between $\operatorname{diag}z\pm\rho I$ gives the claim, as well as continuity by applying the same estimate to a change in $z$. The continuous map $z\mapsto r+z-\ell(z)$ sends this cube into itself. Brouwer's fixed point theorem gives $\ell(z)=r$ (for $\rho=0$ simply take $z=r$). When $\mu_Q(V)<1/4$, even **any prescribed distinct** integer right charges satisfying the sum condition work, after sorting, since $|N|<L$ implies $\rho\le\|E\|_F\le\sqrt{\mu_Q(V)}<1/2$.

Choose $L_u$ to diagonalize $A$ as above, $L_d=L_u V$, and $R_F$ realizing the completed $B_F$. Set

$$
 y^F_{ij}=\frac{\sqrt2}{v}\epsilon^{-q_i-r_j^F}
                (L_F D_F R_F^\dagger)_{ij}.
$$

These choices recover every input and annul all squares in (5). This proves optimality with the stated freedoms. For fixed degenerate right charges, such as the down charges in Section 2, we only assert the inequality. The sharpness construction can require very large or small Wilson coefficients.

## 5. A rotation-independent analytic bound

Write $S(A)$ for the objective in (1) and use the two orthonormal bases $e_i$ and $V e_j$. In either basis the off-diagonal norm squared equals the sum of the variances $\langle A^2\rangle-\langle A\rangle^2$ in its three vectors. A row with probabilities $p_k$ in an eigenbasis has variance $\sum_{k<l}p_kp_l(q_k-q_l)^2$, by expansion. Shifts and overall sign of the charges leave $S$ unchanged. With sorted charges, shrinking any adjacent gap weakly decreases this variance pointwise. Thus minimizing over nonuniversal integer spectra reduces to a unit rank-one projector (collapse all but one gap and shrink that gap to one, using sign and shift if needed). Over distinct integers it reduces to $(2,1,0)$.

For a unit vector $w$ define

$$
 J(w)=\sum_{\mathcal B}\left(1-\sum_{b\in\mathcal B}|\langle b,w\rangle|^4\right),
 \qquad D_{ij}=\min\{1/2,1-|V_{ij}|^2\},
$$

where the sum runs over the two bases. For $A=ww^\dagger$, $S=J(w)$. If $J(w)<1/2$, each basis has a unique probability above $1/2$ because $\sum p^2\le\max p$. Let their positions be $i,j$. Then

$$
                         J(w)\ge D_{ij}.                            \tag{6}
$$

Indeed write the two maxima as $\cos^2\alpha,\cos^2\beta$ with angles in $[0,\pi/4)$. Align phases along $w$ and use Cauchy-Schwarz on its orthogonal complement to get $|V_{ij}|\ge\cos(\alpha+\beta)$. Concentrating all remaining probability into one slot only decreases impurity. Thus

$$
 J(w)\ge\frac{\sin^2(2\alpha)+\sin^2(2\beta)}{2}
 =\frac{1-\cos(2\alpha+2\beta)\cos(2\alpha-2\beta)}2 .
$$

For $\alpha+\beta\ge\pi/4$ this is at least $1/2$ since the second cosine is nonnegative. Otherwise it is at least $\sin^2(\alpha+\beta)\ge 1-|V_{ij}|^2$. This proves (6), a use of the familiar [Landau–Pollak angle method](https://arxiv.org/abs/0709.1438).

For distinct $q_1>q_2>q_3$ let $g=q_1-q_2$, $k=q_2-q_3$, and denote the extreme eigenvectors by $w_1,w_3$. The variance in each row is

$$
   g^2 p_1(1-p_1)+k^2 p_3(1-p_3)+2gk p_1p_3 .
$$

Summing gives $S\ge g^2J(w_1)+k^2J(w_3)$. If $S<\min(g^2,k^2)/2$, both columns have strict predominant slots in each basis, and these slots are distinct by orthogonality. Consequently

$$
 \begin{split}
 \mu_{(0,0,1)}&\ge\min_{ij}D_{ij},\\
 \mu_Q&\ge\min\left\{\frac{\min(g^2,k^2)}2,\
         \min_{i\ne l,\ j\ne n}(g^2D_{ij}+k^2D_{ln})\right\}.
 \end{split}                                                       \tag{7}
$$

This retains the effect of the large 1–2 mixing for distinct charges even if the third generation almost decouples. For universal left charges the optimal coefficient vanishes, since diagonal right generators can then eliminate every flavor-changing vertex.

## 6. Inputs and quantitative bounds

For a reproducible range take the componentwise endpoints in the [2025 PDG CKM review, Eq. (12.27)](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-ckm-matrix.pdf). In millionths the intervals for $|V|$ are

$$
 \begin{pmatrix}
 [974190,974510]&[224330,225690]&[3647,3822]\\
 {}[224190,225550]&[973330,973650]&[41140,42620]\\
 {}[8410,8770]&[40430,41880]&[999084,999147]
 \end{pmatrix}.
$$

They define a conditional box intersected with unitarity. This SM fit uses flavor information that new physics could change. We assign no joint confidence level and do not infer a CKM fit in this model.

All off-diagonal $D_{ij}$ are $1/2$. Put $d_i=1-|V_{ii}|^2$. The respective lower bounds $\underline d_i$ from the upper endpoints are $0.050330259900$, $0.052005677500$ and $0.001705272391$. By (7) the uniform lower constants for $(0,0,1),(2,1,0),(3,2,0)$ are respectively $\underline d_3,\underline d_1+\underline d_3,\underline d_1+4\underline d_3$, giving the numbers in Section 1.

For a point calculation define $G_{ij}(z)$ to be identity except for the indicated block

$$
 \frac{1}{1+|z|^2}\begin{pmatrix}1-|z|^2&2z\\-2z^*&1-|z|^2\end{pmatrix}.
$$

Use exact decimals and set

$$
 V_* =G_{23}(0.02092416)
 G_{13}\left(0.00186601\,\frac{200-129i}{200+129i}\right)
 G_{12}(0.11396625).
$$

It is exactly unitary, has nonzero $\mathrm{Im}(V_{11}V_{22}V_{12}^*V_{21}^*)$, and lies in all nine intervals. At this point the following are strict enclosures, each with upper endpoint equal to the displayed lower endpoint plus $10^{-15}$.

| Left spectrum | Lower endpoint for $\mu_Q(V_*)$ |
|---|---:|
| $(0,0,1)$ | 0.001763671509026 |
| $(2,1,0)$ | 0.052493903537468 |
| $(3,2,0)$ | 0.057871914886348 |

## 7. Proof of global enclosures

Here and below $\|\cdot\|$ without a subscript is the Frobenius norm. The next argument turns a rational approximate stationary point into a global certificate. It has three steps, isolating the possible assignments, controlling changes in diagonals on each assignment, and bounding the residual of a trial matrix. No assumption of convergence of a search algorithm enters.

### 7.1. Isolating an assignment

Use $V=V_*$ and a trial $A_0=U Q U^\dagger$ specified below. The verifier establishes $S_0=S(A_0)<b=3/50$. It suffices to consider $S(A)\le S_0$. Group equal eigenvalues into one spectral projector $P_r$ for each distinct value $r$. Write $p_r=\langle w,P_r w\rangle$ in any of the six basis vectors. The row variance obeys

$$
 \operatorname{var}_w A\ge (1-\textstyle\sum_r p_r^2)/2\ge(1-\max_r p_r)/2
$$

by integral gaps. Thus the predominant value, or label, has probability above $1-2b=22/25$. In each basis the count of labels equal to $r$ differs from $\mathrm{tr} P_r$ by at most $6b<1$, so they agree as integers. The labels of $e_i$ and $Ve_i$ agree as well. If they differed, decomposing their overlap along the first vector's predominant eigenspace and its complement would bound $|V_{ii}|$ by $2\sqrt{2b}<0.97$, a contradiction.

For $(0,0,1)$ the common assignment $p$ of eigenvalues to rows costs at least $d_{p^{-1}(1)}$ by (6), where $p^{-1}(r)$ denotes the position of a unique value. For $(2,1,0)$ and $(3,2,0)$ it costs at least $d_{p^{-1}(q_1)}+q_2^2 d_{p^{-1}(0)}$ by the two extreme columns. The verifier compares each of these bounds to $S_0$. All assignments except the displayed order cost more than $S_0$, with one symmetry exception. For $(2,1,0)$ the reverse order is equivalent via $A\mapsto2I-A$, which preserves $S$ exactly. The verifier also checks the labels of the trial in both bases. Hence we can assume $A$ and $A_0$ have matching labels.

### 7.2. A diagonal estimate for equal labels

Let $\Delta=A-A_0$ and let $\mathcal D$ collect the two lists of three diagonal entries, in the two bases. For a basis vector $w$ with common label $l$ put

$$
 E_w=\sum_{r\ne l}(r-l)^2\|P_rw\|^2 .
$$

Use superscript $0$ for the trial. Since the pair contributions involving $l$ in the variance sum to $p_l E_w$, one has $\sum_w E_w\le 2S(A)$. The diagonal change is a sum of differences of squared lengths weighted by $r-l$. Cauchy-Schwarz and the reverse triangle inequality give

$$
 |\langle w,\Delta w\rangle|^2\le
 2(E_w+E_w^0)\sum_r\|(P_r-P_r^0)w\|^2.
$$

Moreover,

$$
 \sum_r\|P_r-P_r^0\|^2=2\sum_{r\ne j}\mathrm{tr}(P_rP_j^0)
 \le 2\sum_{r,j}(r-j)^2\mathrm{tr}(P_rP_j^0)=2\|\Delta\|^2.
$$

The traces are nonnegative since $\mathrm{tr}(P_rP_j^0)=\|P_rP_j^0\|^2$. Summing the preceding estimates gives

$$
  \|\mathcal D\Delta\|_2^2\le 8(S(A)+S_0)\|\Delta\|^2
  \le16 b\|\Delta\|^2.                                              \tag{8}
$$

Grouping repeated values avoids choosing eigenvectors in a degenerate subspace.

### 7.3. Residual certificate and rational witnesses

Let $\operatorname{pin}$ retain the diagonal and zero everything else. Form

$$
 H=\operatorname{pin} A_0+V\operatorname{pin}(V^\dagger A_0 V)V^\dagger,\qquad
 F=U^\dagger H U .
$$

Let $F_0$ keep the equal-charge blocks of $F$ and set $H_0=UF_0 U^\dagger$, $\rho^2=\|F-F_0\|^2$. The verifier establishes $\rho^2<10^{-20}$ and that eigenvalues of the block for $r$ exceed those of the block for $j<r$ by at least $\beta(r-j)$, with $\beta=9/5$. It checks diagonal differences with $2/1000$ subtracted, since every block has size at most two and within-block off-diagonal modulus at most $1/1000$. The eigenvalue deviation bound follows by taking the largest component of a block eigenvector in its eigenvalue equation.

Thus $H_0-\beta A_0$ commutes with $A_0$ and has eigenvalues ordered compatibly with $A_0$. For such a Hermitian matrix $K$, $\mathrm{tr}(KA_0)\ge\mathrm{tr}(KA)$. To see this, order the common basis decreasingly in both eigenvalues. Each first-$k$ sum of diagonal entries of $A$ is at most the sum of the largest $k$ charges, since the weights in this sum are between zero and one and add to $k$ by unitarity. Summation by parts with the successive nonnegative drops of the eigenvalues of $K$ proves the claim. In particular

$$
 2\,\mathrm{tr}\big(H_0(A_0-A)\big)\ge\beta\|\Delta\|^2
$$

since the two matrices on the orbit have equal norm. Now $S(A)=2\|A\|^2-\|\mathcal D A\|_2^2$. Expanding the second term, applying (8) and bounding the residual by Cauchy-Schwarz proves

$$
 \begin{split}
 S(A)-S_0
 &=2\,\mathrm{tr}\big(H(A_0-A)\big)-\|\mathcal D\Delta\|_2^2\\
 &\ge(\beta-16b)\|\Delta\|^2-2\rho\|\Delta\|
 \ge -\rho^2/(21/25).
 \end{split}                                                       \tag{9}
$$

This covers a global minimizer by Section 7.1. The trial supplies the upper bound.

For reproducibility let $U=(I+K)(I-K)^{-1}$, where $K$ is anti-Hermitian. The table gives the imaginary diagonal of $10^{12}K$ followed by its three complex upper entries as (real, imaginary). The inverse exists since an anti-Hermitian matrix has imaginary spectrum. This Cayley transform is unitary by direct multiplication.

| $Q$ | Imaginary diagonal | 12 | 13 | 23 |
|---|---|---|---|---|
| 001 | 5525, −5535, 10 | 34133, −918 | 384430140, −850231511 | 10461058118, 37762 |
| 210 | 3428249, −5997456, 2598159 | 56772481774, −45590676 | −784080887, −839108495 | 10602144149, 41997574 |
| 320 | 5480359, −7638006, 2191945 | 56755002215, −64562978 | −591556459, −843294024 | 10548534448, −2531783 |

For each row the exact arithmetic in `global_bound` checks the inequalities just described, including $L_*< S_0-\rho^2/(21/25)\le S_0<L_*+10^{-15}$ for the corresponding lower endpoint $L_*$ of Section 6. Exploratory numerical rotations were used to find the witnesses. Their rational values and the inequalities suffice independently of that step.

## 8. An inverse theorem and independent determination of the cubic

Suppose the complex matrices $G_u,G_d$ are available in consistent mass and CKM phase conventions. Assume $V_{ij}\ne0$ for every entry, nondegenerate positive masses and scalar data as in (2) with $t\ne0$. The following test is necessary and sufficient for the Yukawa part with **some** integer charges and unrestricted coefficients.

**Step 1.** Set $X_F=(vG_F-cD_F)/t$. Require real diagonals. For $i\ne j$ form the zero-diagonal Hermitian matrices

$$
 O_{F,ij}=\frac{m_j X_{F,ij}-m_i X_{F,ji}^*}{m_j^2-m_i^2},\qquad
 P_{F,ij}=\frac{m_j X_{F,ji}^*-m_i X_{F,ij}}{m_j^2-m_i^2}.
$$

They are precisely the off-diagonals of $A_F,B_F$ by the invertible two-by-two system in Section 4.

**Step 2.** Define the entrywise quotients $Z_{ij}=(V O_d-O_u V)_{ij}/V_{ij}$. Require that they are real and

$$
            Z_{ij}=Z_{i1}+Z_{1j}-Z_{11}\quad\text{for all }i,j.
$$

Indeed $A_u V=V A_d$ requires $Z_{ij}=a_i-b_j$ for the missing left diagonals. The conditions suffice by taking $a_i=Z_{i1}-Z_{11}$ and $b_j=-Z_{1j}$. All solutions differ by the same real constant on both diagonals. Complete $A_u,A_d$ accordingly and set $B_{F,ii}=X_{F,ii}/m_i-A_{F,ii}$ with off-diagonal $P_F$.

**Step 3.** Require that **every** sum of an eigenvalue of $A_u$ and one of either $B_F$ belongs to $\mathbb Z_{\ge0}$. This is invariant under $(A_F,B_F)\mapsto(A_F+\alpha I,B_F-\alpha I)$. It is necessary by the exponent hypothesis. For sufficiency subtract the smallest left eigenvalue from both left matrices and add it to the rights. The right spectra are now nonnegative integers by the test. The left spectra are also nonnegative integers by taking differences of sums at any one fixed right eigenvalue. The construction at the end of Section 4 with these generators realizes the data. If charges are prescribed one must additionally match their spectra under a common shift and permutations.

This determines the maps $\mathcal L_F$ uniquely, including in the presence of repeated charges. In particular the entire local coupling sequence in the fixed mass basis is fixed. Let $\mathcal M_F(z)$ denote the mass matrix along the light field. With $P_n(x)=\prod_{j=0}^{n-1}(x-j)$ and $P_0=1$, for $n\ge1$,

$$
 \mathcal M_F^{(n)}(0)=
 t^n P_n(\mathcal L_F)D_F + n c t^{n-1}P_{n-1}(\mathcal L_F)D_F .       \tag{10}
$$

These derivatives use $z=h/v$. In the charge basis the matrix units diagonalize the map with eigenvalues $q_i+r_j^F$, so (10) is the ordinary derivative of the entrywise powers.

There is an additional way to test the potential. Repeat steps 1–2 with $Y_F=vG_F-cD_F$ in place of $X_F$, without dividing by any unknown $t$. The resulting maps $\mathcal T_F=t\mathcal L_F$ are fixed by homogeneity and shift invariance. For $J_F=\mathcal M_F''(0)$, (10) reads

$$
       2cY_F+\mathcal T_F(Y_F)-J_F=tY_F.                            \tag{11}
$$

A single nonzero entry of $Y_F$ and the corresponding measured contact in $J_F$ fix $t$ by this equation. All such ratios must coincide and be real, and zero entries must give zero on the left. This gives an independent prediction $\kappa_3=c^3+(1-c^2)t$ and the integer test can then be applied. If both $Y_F$ vanish there is no such determination. A measured two-Higgs production amplitude would need separation of propagator and other contributions to extract $J_F$.

For charged leptons and three massive Dirac neutrinos in the same monomial model, the common left generator follows from the shared lepton doublet. In particular (3), (10) and the inverse test apply with the charged-current matrix $L_e^\dagger L_\nu$ in place of $V$ and $(e,\nu)$ in place of $(u,d)$ under the same mass and nonzero-entry hypotheses. Equation (5) uses the Higgs-decay sign with color multiplicity one for all open lepton pairs. Invisible neutrino flavors need not be experimentally resolvable. No Majorana mass operator is assumed.

## 9. Observable scale, tests and qualifications

For any simultaneous upper bounds $U_{ij}$ on the defined widths, and a valid positive lower bound $\mu_{\rm low}$, the model requires

$$
 |\kappa_3-c^3|\le(1-c^2)
      \sqrt{\frac{2}{\mu_{\rm low}}\sum_{ij}\frac{U_{ij}}{C_{ij}\omega_{ij}}}.
$$

A test with errors must allow correlated uncertainties in $c,\kappa_3$, the masses and $V$. Marginal limits cannot simply be read as a joint confidence region. For fixed scalar inputs another expression of (1) is that **at least one** channel reaches its own threshold $C_{ij}\omega_{ij}t^2\mu_{\rm low}/12$. There is no positive lower bound asserted for any named channel alone.

For a sensitivity illustration take $c=399/401$, $s=40/401$, $t=1/100$, $v=246$, $m_h=125$ and $M=500$ in GeV for dimensional inputs. This fixes $f=246\cdot4000/401$ GeV, $\kappa_3\in(0.98521141,0.98521142)$ and $\kappa_4\in(1.12357118,1.12357119)$. Use $Q=(3,2,0)$ and the uniform bound $0.057151349464$. For explicit tree kinematics use idealized masses $(0.002,1.27,173)$ and $(0.005,0.095,4.2)$ GeV. The resulting threshold intervals are as follows.

| Pair | Parent | Threshold in GeV |
|---|---|---|
| $uc$ | $h$ | $(1.893,1.894)\,10^{-10}$ |
| $ut$ | top | $(9.258,9.259)\,10^{-8}$ |
| $ct$ | top | $(9.241,9.242)\,10^{-8}$ |
| $ds$ | $h$ | $(1.050,1.051)\,10^{-12}$ |
| $db$ | $h$ | $(2.066,2.067)\,10^{-9}$ |
| $sb$ | $h$ | $(2.063,2.064)\,10^{-9}$ |

These numbers illustrate the scale, without claiming a viable point or a consistent running-mass fit. For example, with an illustrative total top width of 1.4 GeV the top thresholds correspond to branching fractions near $6.6\times10^{-8}$. For perspective the [ATLAS combined searches](https://arxiv.org/abs/2404.02123) reported observed 95% upper limits $2.6\times10^{-4}$ and $3.4\times10^{-4}$ for $u$ and $c$. Moreover alignment can put all flavor change in the down sector. The [ATLAS and CMS Run 2 pair-production combination](https://arxiv.org/abs/2602.23991) reported an individual 95% interval $-0.71<\kappa_\lambda<6.1$, wide compared with the shift here. These comparisons illustrate sensitivity only. Modified Yukawas, contacts, widths and heavy exchange change the experimental templates, so translating published single-parameter intervals into an exclusion would require a new fit.

**Sensitivity to additional operators.** At fixed physical masses let $R$ be an additive correction to the six chiral pairs $(u,w)$ in Section 4. Define $\|R\|_{\cal W}^2$ by twice the sum of their positive trace forms divided by $\omega_{ij}$. The triangle inequality gives the controlled relaxation

$$
  \sqrt{{\cal W}_{\rm corrected}}\ge
  \max(0,|t|\sqrt{\mu_Q(V)}-\|R\|_{\cal W}).
$$

For example, a factor $(S^\dagger S/\Lambda^2)^j$ increases the radial exponent by $2j$. If $M_F^{[j]}$ denotes its vacuum mass contribution rotated with the **total** mass diagonalizers, the correction to $vG_F$ is exactly $2t\sum_{j\ge1}j M_F^{[j]}$ for a finite tower. The original generator term of (3) still acts on the total $D_F$ by linearity. Without control of this correction even exact alignment is possible by canceling the derivatives against an independent extra coefficient in each entry. For example, at fixed weak-basis mass entry $m$ and exponent $n$ choose contributions $(1+n/2)m$ and $-nm/2$ at $j=0,1$. Their sum is $m$ and their radial derivative vanishes. Independent changes to the potential can likewise invalidate the extraction of $t$ from (2).

## 10. Relation to previous work, verification and remaining gap

The starting mechanisms are established. [Higgs–Flavon Mixing and the muon–tau channel](https://arxiv.org/abs/1603.06614) studies a lepton portal. [Hunting the Flavon](https://arxiv.org/abs/1603.06950) treats an explicit quark texture, setting the portal to zero in its benchmark. [Flavoring the production of Higgs pairs](https://arxiv.org/abs/2410.19700) includes a softly broken complex singlet and heavy-flavon phenomenology. The incompatibility of up and down alignment has a precedent in [combined neutral-meson mixing bounds](https://arxiv.org/abs/0903.2118). The proposed advance here is the optimal, mass-weighted six-width inequality tied to the cubic, the three-family global certificates with integer spectra, and the inverse contact test. I did not find this combination of results in the cited work. This focused comparison cannot establish priority against every publication.

**Dependencies.** The proof uses finite-dimensional spectral and singular value decompositions, the Hermitian min-max principle, compactness in finite dimensions, Brouwer's fixed point theorem for a cube, elementary inequalities and the relativistic tree-level spin and phase-space conventions specified above. The experimental numbers are external inputs or comparisons. No empirical conclusion follows from the numerical certificate alone.

**Reproduction.** Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py`. The verifier uses exact fractions and Gaussian rationals. Sparse polynomial identities check the cubic, quartic and both chiral square completions. The point and box checks implement Sections 6–7. A complex two-sector example constructs the first two derivatives directly from the weak monomials and checks the recovered generators, traces and contacts. Width enclosures use integer square roots and the alternating arctangent series through term 12 with the next term as a bound. The identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by taking the tangent of $4\arctan(1/5)-\arctan(1/239)$, which is 1 with the angle in the first quadrant. The negative controls must fail at their specified checks. The script verifies algebra and finite witnesses. The analytic reductions, fixed point argument and experimental interpretations require reading the proof.

**Open gap.** [PC-13065](https://openrsi.foundation/openrsi-physics/commons/p/PC-013065/) asks what determines the actual couplings. This construction explains a possible pattern of powers and gives falsifiable correlations under explicit hypotheses. It leaves the charges, complex coefficients and scalar potential parameters as inputs. It does not derive the full flavor data, test technical naturalness, supply loop matching and hadronic corrections, perform a combined fit or distinguish this mechanism uniquely from compositeness, radiative hierarchies or other scalar sectors. The physical origin remains open.

