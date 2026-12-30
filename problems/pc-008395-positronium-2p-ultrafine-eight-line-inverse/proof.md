# Recovering the positronium 2P ultrafine interval from polarization-resolved spectra at one field setting

**PC-8395 (PC-008395) · Partial Result · Theory of measurement**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

The spin-changing microwave line needed for this interval loses its strength at zero field. We give an alternative to extrapolating an unresolved blend. In a specified static $n=2$ model, prepare a single triplet-like $2S$ eigenstate and take spectra in three linear polarizations. Eight frequencies then determine the field-free ultrafine combination locally, including the effects of an unknown transverse Stark coupling and three independently unknown magnetic transition matrix elements. The proof reduces an inverse eigenvalue problem to three scalar residuals and certifies a whole neighborhood by interval arithmetic. With two known magnetic ratios, six frequencies suffice. Two parameter sets give identical six-line frequencies and intervals differing by over 74.68 kHz when just one ratio is allowed to vary by ±40 ppm.

For an explicit synthetic spectrum we find sharp worst-case error thresholds and a substantial bias from using peak positions. We give a conditional bound for suppressing the latter. The main experimental requirements still include state preparation, matched field and velocity classes, line metrology and independent control of Hamiltonian corrections. No experimental interval is inferred.

## 1. Observable and scope

In cyclic frequency units the requested quantity is

$$
\Delta=\frac{E(2^1P_1)-[E(2^3P_0)+3E(2^3P_1)+5E(2^3P_2)]/9}{h}.
$$

We use a Hamiltonian of **downward transition frequencies**, $(E_{\rm ref}I-H)/h$, with MHz as unit. Write $a,b,c,s$ for the three triplet entries in order of increasing $J$ and the singlet entry before the explicitly modeled field terms. They may include any common shift. Hence

$$
\boxed{\Delta=(a+3b+5c)/9-s.} \tag{1}
$$

This sign matters. The order-$m\alpha_{\rm fs}^6$ prediction has coefficient $683/172800$ and gives about 74 kHz on dividing the energy by $h$. See [Phys. Rev. A 96, 022515](https://doi.org/10.1103/PhysRevA.96.022515), [the corrected level formulas, Appendix B](https://arxiv.org/pdf/2401.05922), and [the independent expression, Eq. (6.4)](https://arxiv.org/pdf/2603.08846). No QED constraint on (1) enters either inverse.

The [2025 microwave experiment, Secs. II–VI and Data Availability](https://harvest.aps.org/v2/journals/articles/10.1103/trnb-hgr6/fulltext) used axial polarization, observed overlapping spin-changing components with widths of order 100 MHz, and reported limitations of the strength fit. Its raw data are available by request. State depletion and higher fields were already proposed there. The [2026 Ramsey result for the triplet $J=2$ line](https://doi.org/10.1103/668h-zh4w) quotes 0.48 MHz statistical and 0.05 MHz systematic uncertainties. A kHz budget for multiple lines remains ambitious.

Prior work includes [forward diagonalization in crossed fields](https://doi.org/10.1103/PhysRevA.7.447), [mixing, strengths and decay in the full manifold](https://doi.org/10.1103/PhysRevA.93.012506), [polarization-sensitive spectroscopy](https://indico.cern.ch/event/1345563/contributions/5875082/) and [field-independent averages by traces in other atoms](https://doi.org/10.1088/1367-2630/17/5/053024). The contribution here is the particular selection of transitions, inversion, ambiguity and conditioning results below. A search of public sources did not establish priority conclusively.

## 2. Which spectra to take

Use rest-frame axes with magnetic field along $z$ and net static electric field along $x$. The latter can include $\mathbf v\times\mathbf B$. Assume one common field pair throughout. Let $T_j$ be the Cartesian spin-vector basis of the triplet $2S$, $T_*$ its singlet, $X_{ij}$ a triplet $2P$ with orbital vector $i$ and spin vector $j$, and $p_i$ a singlet $2P$. The zero-projection spin state along $y$ is $T_y$, a coherent combination of the two $m_z=\pm1$ states.

Identify $X$ with a matrix, using the Frobenius inner product. The rotation action $X\mapsto RXR^\top$ splits the nine components into trace, antisymmetric and symmetric traceless parts. Write their orthogonal projections as

$$
P_0 X=I\,{\rm tr}(X)/3,\quad P_1 X=(X-X^\top)/2,\quad
P_2 X=(X+X^\top)/2-P_0X .
$$

These are the $J=0,1,2$ spaces, of dimensions $1,3,5$. We impose the following model assumptions.

* The triplet block is $aP_0+bP_1+cP_2$, the singlet block $sI$. Add $d$ to every $z$ **orbital** diagonal in both blocks. This permits an axial spin-independent tensor shift after absorbing its transverse part. The input $d$ must be known or bounded separately.
* The magnetic map from $p_i$ into triplet space is $\sum_J k_J P_J(e_i e_z^\top)$, with its transpose in the opposite direction. Equal $k_J$ give the ordinary spin-difference operator up to phase and scale. The three coefficients permit separate real reduced matrix elements for the three rotation channels. We work on the positive branch near equal couplings.
* A transverse electric dipole term couples $T_j$ to $X_{xj}$ with the same real amplitude $f$ for each $j$. Take $f>0$ by phase choice. The singlet Stark term $T_*\leftrightarrow p_x$ and the $S$ magnetic term $T_*\leftrightarrow T_z$ can have arbitrary amplitudes. The bare triplet $S$ diagonal is $r$ in the chosen frequency frame.
* All matrices are real symmetric. There are no other terms at this stage. In particular there is no axial electric field, no unknown spin-dependent diagonal field correction, and no coupling to other principal shells. Section 8 treats a restricted decay model separately.

Projecting the maps gives four invariant blocks. The five states $X_{xz},X_{zx},p_x,T_z,T_*$ never enter the proposed transitions. This removes dependence on the $2S$ singlet energy, its fast decay and the $2S$ Zeeman coupling within the model.

Put $w=(b+c)/2,\ v=(b-c)/2>0,\ F=f^2$. In the following, $\mathbf 1=(1,1,1)^\top$ and $e_i$ denotes a coordinate vector in the appropriate space. The other blocks are

$$
B=\begin{pmatrix}
 w&-v&(k_2+k_1)/2\\
 -v&w+d&(k_2-k_1)/2\\
 (k_2+k_1)/2&(k_2-k_1)/2&s
\end{pmatrix}_{X_{yz},X_{zy},p_y},
\quad
D=\begin{pmatrix}
 w&-v&f\\-v&w&0\\f&0&r
\end{pmatrix}_{X_{xy},X_{yx},T_y},
\tag{2}
$$

$$
C=\begin{pmatrix}
 cI+(a-c)\mathbf1\mathbf1^\top/3+d e_z e_z^\top & L & f e_x\\
 L^\top &s+d&0\\
 f e_x^\top&0&r
\end{pmatrix}_{X_{xx},X_{yy},X_{zz},p_z,T_x},
\quad L=\frac{k_0-k_2}{3}\mathbf1+k_2e_z .
\tag{3}
$$

Prepare the eigenstate $u$ of $D$ connected to $T_y$. Use its energy as reference, so its eigenvalue in (2) is zero. In the bare $S$ frame it has frequency $-r$. The unknown $r$ thus includes the Stark shift of the initial state. The common shift by $r$ in the $P$ entries cancels in (1).

In the electric dipole approximation a probe with polarization $i$ exchanges $T_j$ and $X_{ij}$, and $T_*$ and $p_i$, in units of the common radial amplitude. Applying it to $u=(u_1,u_2,u_3)$ gives the following complete list of accessible blocks. Number the $P$-like roots by **increasing frequency within each block**, omitting the $S$-like root when present.

| Probe | Vector in final block | Six lines | Two additional lines |
|---|---|---|---|
| $z$ | $B\colon (0,u_3,0)$ | $B_1,B_2,B_3$ | |
| $x$ | $D\colon (u_3,0,u_1)$ | $D_1,D_2$ | |
| $y$ | $C\colon (0,u_3,0,0,u_2)$ | $C_4$ | $C_1,C_3$ |

The unused $C_2$ still contributes to the $y$ spectrum. In particular, $B_2$ and $C_3$ are in separate scans. Line strengths are unnecessary for the inverse. A beam incoherently populating both transverse spin states does not implement this selection rule.

## 3. Exact reduction

Let $j=D_1,\ k=D_2$ and $p(x)=\prod_{i=1}^3(x-B_i)$. Two measured roots and a known zero give

$$
 x(x-j)(x-k)=(x-r)[(x-w)^2-v^2]-F(x-w).
$$

Matching the trace, constant term and linear coefficient, followed by the trace of $B$, gives

$$
 w=\frac{j+k-r}{2},\quad
 v^2=\frac{w((k-j)^2-r^2)}{4(w-r)},\quad
 F=\frac{r(w^2-v^2)}{w},\quad
 s=\sum_i B_i-2w-d. \tag{4}
$$

Thus $b=w+v,\ c=w-v$. Only one scalar $r$ remains to specify this part of the solution. In particular, an initial-level shift is not interchangeable with a simple displacement of the measured $D$ doublet.

Set $U=k_2^2,\ V_1=k_1^2,\ t=w+d$. Rotating the first two coordinates of $B$ to their normalized sum and difference gives diagonals $c+d/2,b+d/2$, mutual element $-d/2$, and couplings $k_2/\sqrt2,k_1/\sqrt2$. Consequently

$$
\begin{aligned}
 p(x)={}&(x-s)[(x-w)(x-w-d)-v^2]\\
 &-\tfrac12[U(x-b-d/2)+V_1(x-c-d/2)-d k_1 k_2],\\
 N={}&U+V_1=2[(t-s)d-v^2-p'(t)] .
\end{aligned}\tag{5}
$$

After the trace is fixed, matching one derivative and one value proves cubic equality. The derivative fixes the linear coefficient and can be evaluated at a different argument from the value.

For a measured $C$ root $x$ define

$$
 m=x-c,\quad h_x=F/(x-r),\quad h_0=h_xm/(2m-h_x),\quad
 D_x=(3m-h_0)/2-d,\quad \epsilon_x=(d-h_0)/D_x ,
$$
$$
 O_x=x-d+(m-d)\epsilon_x,\qquad n_x=x-s-d .
$$

The required residual is

$$
 R(x)=(O_x-a)(n_x-U/D_x)-(k_0+k_2\epsilon_x)^2/3=0 . \tag{6}
$$

To see this, eliminate $T_x$ first. The triplet part of $xI-C$ becomes $D_0-A\mathbf1\mathbf1^\top$ with $D_0={\rm diag}(m-h_x,m,m-d)$ and $A=(a-c)/3$. Write $J=\mathbf1^\top D_0^{-1}\mathbf1$, $V=\mathbf1^\top D_0^{-1}L$, $W=L^\top D_0^{-1}L$. The remaining determinant divided by $\det D_0$ is

$$
 (1-AJ)(n_x-W)-AV^2.
$$

This polynomial-in-$A$ identity also holds at $AJ=1$. Multiplication by $3/J$ and completing the square gives (6), since

$$
 3/J=O_x-c,\quad W-V^2/J=U/D_x,\quad 3V/J=k_0+k_2\epsilon_x .
$$

The first two inverse diagonal entries sum to $2/(m-h_0)$, which verifies these identities directly. All pivots used for the selected roots are separated from zero by the interval checks. Avoiding the nearly singular $C_2$ equation is intentional.

### 3.1 Six lines with specified magnetic ratios

Write $\alpha=k_1/k_2-1,\ \beta=k_0/k_2-1$. These symbols refer to the magnetic ratios only. Compute $U=N/[1+(1+\alpha)^2]$. Evaluation of (5) at $t$ reduces the inverse to one root

$$
 G(r)=p(t)+(t-s)v^2+
 \frac{U}{2}\left[\frac{d\alpha^2}{2}+v\alpha(2+\alpha)\right]=0 . \tag{7}
$$

With $x=C_4$, recover

$$
 a=O_x-\frac{U(1+\beta+\epsilon_x)^2}{3(n_x-U/D_x)} . \tag{8}
$$

Equations (4), (7), (8) and (1) determine the target without a calibrated $f$ or overall Zeeman scale. A common magnetic factor can vary strongly while the ratios remain fixed.

### 3.2 Eight lines with independent magnetic couplings

Instead evaluate (5) at $e=c+d/2$. Put $g=b-c,\ V_g=g^2+d^2$ and

$$
 T=2p(e)+(e-s)d^2/2-gN/2 .
$$

Then $T=g(U-N/2)+d k_1k_2$. The pair $(U-N/2,k_1 k_2)$ lies on the circle of radius $N/2$. Solving the line-circle intersection gives

$$
 Q=\sqrt{V_g(N/2)^2-T^2},\quad
 U=N/2+(gT-dQ)/V_g,\qquad k_1k_2=(dT+gQ)/V_g . \tag{9}
$$

The opposite sign gives a negative product throughout the certified box. Take $k_2=\sqrt U$ and $k_1=\sqrt{N-U}$. Finally solve

$$
 \mathcal R(r,a,k_0)=(R(C_1),R(C_3),R(C_4))^\top=0 .\tag{10}
$$

This uses the common $J=2$ reduced element in the two different polarizations. It imposes no fixed ratio among $k_0,k_1,k_2$. All steps are reversible in the stated domain. In particular, (4) fixes the whole $D$ polynomial, (5) the whole $B$ polynomial and (6) places the selected three roots of $C$. The root order check below rules out a spurious assignment. The unused roots and absolute strengths are predictions for testing the model.

## 4. A certified neighborhood at an experimentally relevant scale

Here and below, every decimal input to a certificate is exact. The design is **synthetic**. In the bare triplet $S$ frame choose

$$
 (a_*,b_*,c_*)=(18498,13012,8627),\qquad
 s_*=(a_*+3b_*+5c_*)/9-0.074,
$$
$$
 (k_0,k_1,k_2)=(1119.9888,1120.0112,1120),\qquad f=80,\quad d=0.002 .
$$

The scale $k_J\simeq 2\mu_B B/h$ corresponds roughly to 400 G and $f\simeq 6ea_0 E/h$ to 10.4 V/cm. A purely motional field that large at 400 G would require about 26 km/s transverse speed. These scale translations use the [fundamental constants table](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) and the dipole scale in [Eq. (6) of the microwave study](https://harvest.aps.org/v2/journals/articles/10.1103/trnb-hgr6/fulltext). They do not set any inverse input. The choice $d=2$ kHz is illustrative. In the simple internal diamagnetic model $e^2 B^2(x^2+y^2)/(4m_e)$ the transverse minus longitudinal orbital expectation is $(2/5)\langle r_{\rm orb}^2\rangle$ with $\langle r_{\rm orb}^2\rangle=30(2a_0)^2$ for a hydrogenic $2P$ orbital. This gives a positive $d$ of order 2 kHz in downward frequencies. These factors follow by integrating $r_{\rm orb}^4\exp(-r_{\rm orb}/(2a_0))$ and the angular densities proportional to the squared Cartesian direction cosines. For the diamagnetic term and motional field see [the external-field treatment, Sec. 5](https://www0.mi.infn.it/~trezzi/papers/PsVarenna.pdf).

The frequency origin shift is about $0.616817$ MHz. Use the following rounded frequencies as exact centers $Y^0$ of data boxes. The verifier brackets each actual synthetic line to within 0.5 Hz of the tabulated center. The last column gives a conservative lower bound on squared dipole amplitude throughout the **wide eight-line** box in units with the common radial matrix element set to one.

| Line | $Y^0$ (MHz) | Squared amplitude exceeds |
|---|---:|---:|
| $B_1$ | 8391.699990 | 0.40 |
| $B_2$ | 11109.208157 | 0.20 |
| $B_3$ | 13325.314749 | 0.36 |
| $D_1$ | 8627.987698 | 0.49 |
| $D_2$ | 13012.862753 | 0.49 |
| $C_1$ | 8330.587532 | 0.063 |
| $C_3$ | 11425.757124 | 0.026 |
| $C_4$ | 18556.119376 | 0.32 |

**Theorem 1 (uniform local recovery).** Vary every selected line independently by at most 0.040 MHz about this table and $d$ by at most 0.001 MHz about 0.002.

1. For each $|\alpha|,|\beta|\le 0.00025$ the six-line equations have a unique solution with $0.01\le r\le1.4$, $v>0,f>0,k_J>0$. In order $(B_1,B_2,B_3,D_1,D_2,C_4,d,\alpha,\beta)$ the derivative signs of (1) are
   $$(+,-,+,-,+,+,-,-,-).$$
   The sum of absolute derivatives in the six line coordinates is below 3.21. The absolute $d$ derivative is below 0.258. The two ratio derivatives lie in $(-940,-927)$ and $(-13,-12)$ MHz, respectively.
2. With all eight lines the positive-branch equations have a unique solution in
   $$
   |(r,a,k_0)-(0.617,18498.617,1119.99)|\le (0.60,5,12)
   $$
   componentwise, with $v>0,f>0$. In table order followed by $d$, the derivative signs are
   $$(+,-,-,+,+,-,+,+,+).$$
   The line derivative sum is below 16.42 and the absolute $d$ derivative below 1.81. On the smaller box of ±2 kHz per line and ±0.1 kHz in $d$, the line derivative sum is below 15.64.

All claims concern a specified branch. They exclude neither remote algebraic aliases nor model violations. In particular, the independent $d$ input has not been eliminated.

### Proof and reproducible certificate

The expressions are small enough for natural interval evaluation with first derivatives. The accompanying Python file implements all the following enclosures. Constants used for inequalities below are rounded outwards. Printed diagnostic values are rounded to nearest.

For six lines the lower endpoint of $r$ gives $G>0$ throughout the input box and the upper endpoint gives $G<0$. Interval differentiation bounds $G_r$ between $-4350000$ and $-4330000$. This proves existence and uniqueness by continuity and strict monotonicity. Implicit differentiation gives the enclosure for each input $y$ as
$$
 \Delta_y^{\rm total}=\Delta_y-\Delta_r G_y/G_r .
$$
All other quantities are explicit. The inequalities are evaluated in `six_box` and `main`.

For eight lines put $X=(r,a,k_0)$, with box center $X^0$ and radii $h_i$ as above. Append $d$ to $Y$. Let $M$ be the exact rational inverse of the matrix of interval midpoints of $\mathcal R_X(X^0,Y^0)$ computed by the verifier. Consider
$$
 \Phi(X,Y)=X-M\mathcal R(X,Y),\quad A=I-M\mathcal R_X,\quad P=-M\mathcal R_Y .
$$
Vertical bars on intervals below mean the larger endpoint magnitude. Write $e_j$ for the input radii. The checks in `eight_box` establish
$$
 q=\max_i\frac{\sum_j |A_{ij}|h_j}{h_i}<0.056,\qquad
 \max_i\frac{|(M\mathcal R(X^0,Y^0))_i|
 +\sum_j |A_{ij}|h_j+\sum_j |P_{ij}|e_j}{h_i}<0.661 .
$$
The second bound follows as a self-map test by integrating the derivatives on a straight segment. The first makes the map a contraction in the weighted sup norm. Completeness of the box, the contraction mapping theorem and invertibility of $M$ prove the assertion about solutions. For the small box centered at the same point with $X$ radii $(0.035,0.040,0.220)$ the respective bounds are 0.003 and 0.657. The small root also lies in the wide box.

The fixed-point derivative satisfies $J=X_Y=AJ+P$. For column $j$, first enclose $|J_{ij}|$ by
$$
 h_i\max_k(|P_{kj}|/h_k)/(1-q).
$$
Four substitutions of the interval matrices into $AJ+P$ tighten this enclosure. The chain rule $\Delta_Y+\Delta_XJ$ proves the signs and bounds. Positive $F,U,N-U$ and the two branch-product signs in (9) are checked. For single inputs `refine_eight` starts with the wide box and intersects it six times with
$$
 x_m-M\mathcal R(x_m,Y)+A(X,Y)(X-x_m),
$$
where $x_m$ is its current midpoint. This encloses the established root by the mean-value formula. Scalar refinement uses signed bisection. No local least-squares fit, assumed Gaussian noise or floating-point root is used.

**Root labels and strengths.** At the design point `isolate` constructs each characteristic polynomial independently of the inverse by determinants at consecutive integer arguments and Newton interpolation. Disjoint brackets with opposite signs in number equal to the degree prove simplicity and exhaust the spectrum. For the inverse boxes compare the matrices after subtracting $rI$ to the design matrices in the bare frame. The norm of their difference is bounded by
$$
 \max_{\lambda=a,b,c,s}|\lambda-r-\lambda_*|
 +\max_J |k_J-k_{J*}|+|f-80|+|d-0.002| .
$$
The first two bounds use orthogonal projectors. For the second, the embedding $e_i\mapsto e_i e_z^\top$ is isometric and an off-diagonal symmetric dilation preserves the norm of the coupling map. The same argument applies to the Stark term. This total is below 75 MHz for six lines and 85 MHz for eight. Hermitian eigenvalue perturbation (Weyl's inequality) gives disjoint ±100 MHz windows within each block. The zero and measured frequencies, translated by $-r$, lie in their claimed windows.

For eight lines there is a useful sharper enclosure of the unused $C_2$. Put $\bar c=c-r$. In the bare frame the residual of $(1,-1,0,0,f/\bar c)$ at $\bar c$ has just one nonzero entry $F/\bar c$. The vector has norm at least one, so some eigenvalue lies within $|F/\bar c|<2$ MHz by the spectral theorem. This interval lies in the $C_2$ window alone. All adjacent gaps **within a block** now exceed 293 MHz. In the six-line certificate every required eigenvalue, including the initial one, has a gap above 2200 MHz from its own block neighbors. No such gap is required across different polarizations.

A normalized nonzero column of $\operatorname{adj}(xI-H_{\rm block})$ is a unit eigenvector at a simple root. Interval cofactors, strictly positive norm enclosures and the three probe vectors in Section 2 give the table. The six-line strength floors for its selected rows are the same. These tests in `uniform_visibility` complete the proof of Theorem 1. They do not guarantee a beam intensity or detector efficiency.

## 5. A sharp precision requirement and a non-identifiability result

For a rectangular set of possible true centers, treat every input value in the box as admissible. Consider only the parameter branch specified by Theorem 1. The signs imply that the exact largest $\Delta$ occurs by taking each positive-sign input to its upper limit and each negative-sign input to its lower limit. Reverse every choice for the smallest $\Delta$. The image fills the interval by continuity. Every corner corresponds to a model spectrum, including the center shift and positive couplings, by Theorem 1. The midpoint of this interval minimizes the maximum absolute error. No estimator seeing just these bounds can do better, since the two endpoint worlds allow exactly the same reported central data. This is a **conditional minimax radius for the stated observation**, with independent bounded errors and no additional priors.

**Six-line obstruction.** Fix the six central values, $d=0.002$ and $\beta=0$. Vary only the specified ratio parameter $\alpha$, allowing the other reconstructed quantities to adjust.

| $\alpha$ (ppm) | $r$ (MHz) | $\Delta$ (kHz) |
|---:|---:|---:|
| −40 | 0.585147 | 120.552220 |
| 0 | 0.610483 | 83.208269 |
| +40 | 0.635817 | 45.867265 |
| +90 | 0.667482 | −0.804848 |

The first and third rows prove a radius exceeding 37.34 kHz **even with exact six-line centers** under ±40 ppm freedom. The second and fourth rows even reverse the sign. These are examples in an enlarged Hamiltonian family. They make no assertion that real positronium has such a mismatch. The large sensitivity comes chiefly from the $v\alpha(2+\alpha)$ term of (7), whereas $\beta$ enters only through (8).

**Sharp box results.** Now let $d=0.002\pm0.0001$ MHz. The six-line comparison uses independent ±10 ppm bounds about zero on both ratio parameters. The eight-line comparison has no such bounds. The following interval bounds in kHz are rounded outward. The midpoint column is approximate.

| Scheme | Allowed error per line | Range of $\Delta$ | Midpoint, approx. | Radius |
|---|---:|---:|---:|---:|
| Six | 5 kHz | [57.7565, 108.6598] | 83.2082 | [25.4516, 25.4517] |
| Eight | 2 kHz | [42.6402, 105.3684] | 74.0043 | [31.3640, 31.3641] |

The eight-line output at the rounded central frequencies and nominal $d$ is 74.004598 kHz to displayed precision. The departure from the injected 74 kHz illustrates amplification of sub-Hz rounding. On the entire wide eight-line input box the output extends below −551 and above +699 kHz. Good conditioning in an algebraic sense alone would be insufficient.

For a concrete design criterion, require a radius below **37 kHz**, half the nominal scale in the card. This is a choice of engineering target, not a statistical significance convention. With the same nuisance bounds, monotonicity and the two opposite corners give the following threshold brackets.

| Scheme | Per-line error giving radius below 37 kHz | Radius (kHz) | Per-line error giving radius above 37 kHz | Radius (kHz) |
|---|---:|---:|---:|---:|
| Six | 8617 Hz | 36.999329 | 8618 Hz | 37.002521 |
| Eight | 2361 Hz | 36.994470 | 2362 Hz | 37.010067 |

The radius increases strictly with the common line tolerance, since all frequency derivatives have strict signs. The two brackets are therefore unique within the wide boxes. They concern total line errors. Smaller correlated-error sets or extra measurements can change the numbers.

### 5.1 A redundant strong line tests the match between polarizations

The omission of $C_2$ gives a sensitive check before evaluating a small difference of GHz frequencies. In the spin-independent Stark model of Section 2 the $x$ and $y$ scans should share an almost coincident pair, $D_1$ and $C_2$. Their splitting starts at **fourth order in $f$** when the complementary matrices stay off resonance. It has a fixed positive sign on the certified boxes.

To prove this, use the symmetric and antisymmetric combinations of $X_{xx},X_{yy}$ in $C$. The antisymmetric combination has bare frequency $c$, and coupling $f/\sqrt2$ to $T_x$. The other combination couples to $T_x$ with the same amplitude and belongs to the three by three matrix
$$
 H_3=\begin{pmatrix}
 c+2L_0&\sqrt2 L_0&\sqrt2 p_0\\
 \sqrt2 L_0&c+L_0+d&q_0\\
 \sqrt2 p_0&q_0&s+d
 \end{pmatrix},\qquad
 (L_0,p_0,q_0)=\tfrac13(a-c,k_0-k_2,k_0+2k_2).
$$
Similarly in $D$ the two rotated triplet states have frequencies $c,b$ and equal-magnitude coupling to $T_y$. Write $x_C=C_2,\ x_D=D_1,\ t_i=x_i-c$, $u=F/2$ and
$$
 R_C=[(x_C I-H_3)^{-1}]_{11},\qquad R_D=1/(x_D-b).
$$
Two eliminations give $t_i=u/(x_i-r-uR_i)$. Subtract these equations **before** numerical evaluation to get the exact identity
$$
 \boxed{x_C-x_D=\frac{t_D\,u(R_C-R_D)}{x_C-r-uR_C+t_D}.} \tag{11}
$$
The two factors proportional to $u$ explain the cancellation of the leading Stark shift. Here the off-resonance condition for the expansion includes $c-r\ne0$ and existence of the complementary resolvents at $c$ in the zero-Stark limit.

For a direct enclosure use $|t_C|<2$ from the residual argument in Section 4, also checked for the six-line box. Set $A=t_C-L_0-d,\ B'=c+t_C-s-d,\ Z=AB'-q_0^2$. Then
$$
 R_C=Z/\big[(t_C-2L_0)Z-2(L_0^2 B'+2L_0 p_0 q_0+p_0^2 A)\big].
$$
Interval evaluation in `null_test` gives $R_C>0>R_D$, positive denominators in the scalar shift equations, and the following **Hermitian** predictions.

| Data domain | Predicted $C_2-D_1$ |
|---|---:|
| Wide six-line box | $0 < C_2-D_1 < 803$ Hz |
| Wide eight-line box | $0 < C_2-D_1 < 622$ Hz |
| ±2 kHz eight-line box, $d$ within ±0.1 kHz | $130 < C_2-D_1 < 174$ Hz |

The independent forward design gives 150.631 Hz to the shown precision. The squared amplitude of $C_2$ exceeds 0.35 throughout both wide boxes. This is a test with two strong lines recorded separately, so no sub-kHz doublet needs to be resolved in one scan. With Hermitian-equivalent center errors $e_C,e_D$, enlarge each predicted interval by $e_C+e_D$ at both ends. A discrepancy then rejects at least one of the common-field, model, labeling or error assumptions. Agreement alone cannot validate the inversion. Neither the width bound for selected lines nor the ten-sample bound below is automatically a bound on the errors in both scans.

## 6. Translating from line centers to an ideal signal

The previous sections take line frequencies as inputs. Even in a benign line-shape model the adjacent $C_2$ line makes a raw $C_1$ maximum a poor proxy. For the design matrices, sum four $y$-polarized profiles with heights given by the squared amplitudes, common half width 25 MHz, and centers at the eigenvalue differences. The local maximum near $C_1$ moves **up by 51.423 kHz**. The verifier differentiates this sum, proves strict concavity over the first 0.1 MHz to the right and isolates the derivative zero there. The problem remains even with perfect counting statistics.

Here is a conditional way of reducing that particular bias. On a given polarization assume the normalized signal has the form

$$
 S(\nu)=P_8(\nu)+\sum_j A_j L_{\gamma_j}(\nu-\nu_j),\quad
 L_\gamma(x)=\frac{\gamma^2}{x^2+\gamma^2},
 \qquad 24\le\gamma_j\le50\ {\rm MHz}.
$$

Assume $P_8$ has degree at most eight over the sampled window, $A_j\ge0$, $\sum A_j\le1$. Include every relevant neighboring line. For the Hermitian dipole strengths the sum bound follows by orthogonal projection since the probe operator is a partial swap of norm one. For observed heights this is an extra normalization and response assumption. Take the chosen line's height at least 0.063 and its separation from all others at least 290 MHz. For the weak $C_3$ use instead 0.026 and 1900 MHz. The eight-line certificate supplies these strength and separation margins for the ideal spectra, including $C_2$ (the unrounded $C_3$ gaps exceed 2000 MHz). A polynomial background does not stand in for a nearby unmodeled resonance.

**Proposition 2 (a local discriminator).** With $H=10$ MHz and $(w_1,\ldots,w_5)=(42,-48,27,-8,1)$ form
$$
 D_S(x)=\sum_{j=1}^5 w_j[S(x+jH)-S(x-jH)].
$$
There is exactly one zero within 0.1 MHz of the chosen line center. Its displacement is below 0.250 kHz, or below 1 Hz for the weak isolated case. This concerns a function that can be sampled at trial centers. It does not assume the root is already known to the final accuracy.

**Proof.** The stencil is the sum of two ninth forward differences with starts $x-5H,x-4H$. It annihilates $P_8$. At the center a unit-height target contributes zero. Its negative slope there is
$$
 K(\gamma)=4(9!)H^9\frac{\gamma^2}{\prod_{j=1}^5(\gamma^2+j^2H^2)}
 \sum_{j=1}^5\frac{1}{\gamma^2+j^2H^2}.
$$
For example, differentiate the partial fraction identity
$\sum_j w_j j/(y+j^2 H^2)=9!H^8/\prod_j(y+j^2H^2)$ with respect to $y$ and set $y=\gamma^2$. The identity follows by comparing residues at its five simple poles. The first fraction in $K$ decreases there since $1/y<1/(y+H^2)+1/(y+4H^2)$ for $y^2>4H^4$, and the sum also decreases. Thus use $K(50)$. The target discriminator is odd about the line. The partial fraction representation using poles $\pm i\gamma$ gives $|L'''_\gamma|\le6/\gamma^3$. Taylor's formula for its discriminator slope therefore allows the conservative lower bound
$$
 K_* = K(50)-24\sum_j|w_j|(0.1)^2/24^3 .
$$
Indeed the direct remainder bound uses only $6\sum_j|w_j|$ in place of $24\sum_j|w_j|$.

For a minimum separation $b_0$, set $l=b_0-50-0.1$. On every sampled interval a neighbor has
$|L_\gamma^{(n)}|\le(n+1)!\gamma^2/l^{n+2}$ by the product rule on its two linear denominators. Iterating the integral formula for a first difference, the total neighbor contribution is bounded by $T_0=2H^9 10!\,50^2/l^{11}$ and its slope by $11T_0/l$. Hence the negative slope is at least $m_*=A_{\min}K_*-11T_0/l$. The verifier obtains $m_*>0.0005$ per MHz and $T_0/m_*<0.000250$ MHz in the first case, and respectively $0.0002$ and $0.000001$ in the second. Strict monotonicity and opposite signs at the two ends prove the claim.

**Cost.** A pointwise signal error $\eta$ can give discriminator error as large as $252\eta$. A trial root with measured residual at most $\tau$ in this window obeys
$$
 |x-\nu_{\rm line}|\le (T_0+252\eta+\tau)/m_* .
$$
Even allowing 1 kHz of extra displacement, the conservative strong-line slope would demand roughly $2\times10^{-9}$ normalized worst-case sample accuracy if $\tau=0$. This bound is severe. The proposition isolates a systematic effect, without a claim of competitive shot noise. A joint fit, phase measurement or less conservative noise design would need its own validation. Line asymmetry, powers varying with frequency, coherent interference and field distributions need not obey the assumed profile. Compare the [observations of asymmetric microwave lines](https://doi.org/10.1103/PhysRevA.103.042805).

## 7. Why the chosen inverse is conditional

Two exact limitations clarify the experimental design.

* An arbitrary common additive displacement of *all four* zero-field $P$ entries cancels from (1). A separate unknown singlet diagonal displacement does not. Replacing $s$ by $s+\xi$ and that displacement by its old value minus $\xi$ keeps the full finite-field Hamiltonian fixed and moves the desired interval by $-\xi$. No single-field protocol can remove that ambiguity without external bounds or more structure.
* The weak-field spin-changing amplitude vanishes with magnetic mixing in the usual dipole model. At finite field the scheme instead pays for the uncertainty in the three magnetic matrix elements. Equations (7)–(10) quantify why a calibration of overall field alone is insufficient if their ratios can vary. Repeating the inversion at additional field values and checking the unused $C_2$ and strengths are independent consistency tests. A consistency test cannot exclude a hidden constant offset of the first kind.

## 8. A separate bound for complex poles

We give a conditional check on using Hermitian eigenvalue differences when levels decay. It does not derive Proposition 2's signal model. In each accessed block, after removal of a scalar imaginary term, take a perturbation $iW$ with $W$ Hermitian, block preserving, with no $S$–$P$ elements. Assume $\|W_P\|\le0.1$ MHz and $|W_S|\le30$ MHz whenever the single triplet $S$ basis state occurs. These are bounds on **half widths in frequency units relative to a common width**, treated as assumptions. Either sign convention for the imaginary part gives the same real bound.

For a unit eigenvector $u$ of the real matrix with eigenvalue $\lambda$ and gap $g>60$ MHz, turn on $iW$ continuously. The normal-matrix resolvent bound puts the corresponding pole $z$ within 30 MHz of $\lambda$. To see uniqueness, surround $\lambda$ by a circle of radius strictly between 30 and $g-30$ and use the Neumann series on the circle throughout the deformation. The number of roots inside stays one. Put $Q_u=I-uu^\dagger$ and $b_u=Q_u W u$. The scalar term $i u^\dagger W u$ has zero real part. The Schur complement and the same resolvent estimate on the orthogonal space give
$$
 |\operatorname{Re} z-\lambda|\le\frac{\|b_u\|^2}{g-60}.
$$
For a $P$-like root the numerator is at most $0.1^2+30^2|\langle S,u\rangle|^2$. For the initial $D$ root subtract $W_S I$ **only in computing $b_u$**, giving $(30.1)^2\|u_P\|^2$.

The narrowest in-block gap belongs to $C$. Bound a $C$ eigenvector's $S$ amplitude by $a_u=|f/\lambda|$ in the bare frame, using row five of (3). Separate the far $S$-like eigenvector with eigenvalue $\lambda_0$ from the other three $P$-like neighbors. A sharper bound on the numerator in the near subspace is
$$
 b_n^2=\left(0.1+30a_u\sqrt{\sum_{j\ne 0,u}|f/\lambda_j|^2}\right)^2,
$$
by orthogonal projection of the $S$ basis vector. The far one is at most $b_f^2=(0.1+30a_u)^2$. Let $R$ be the unperturbed complementary resolvent at $z$. In the eigenbasis factor the perturbed resolvent using two diagonal square roots of $R$ and a Neumann inverse in between. The middle perturbation has norm at most $30/(g-30)$. Both outer factors applied to the coupling vector have squared norm bounded by the same weighted sum. This gives the alternative bound
$$
 \frac{b_n^2/(g-30)+b_f^2/(|\lambda-\lambda_0|-30)}
      {1-30/(g-30)}.
$$

Adding the initial and worst final bound gives **below 98 Hz** for every required frequency on the wide eight-line box and **below 38 Hz** on the wide six-line box. The bounds are internal to the stipulated model. Complex residues can cause asymmetric profiles even when the real poles shift little.

## 9. Experimental interpretation and open work

An implementation would need to prepare the particular $D$ eigenstate and to preserve the polarization/field geometry during all scans. For instance, in the ideal selection model $x$- and $z$-polarized depletion near the $J=0$ region could be explored to remove the other triplet $S$ spin directions. The $D$ initial state has no such line in those polarizations. This observation gives a possible state-selection test. It does not demonstrate a preparation fidelity, especially with off-resonant losses and changing motional fields.

The main danger is mixing different velocity classes or different field directions. A distribution of $f$ values and orientations typically does not give spectra of the three matrices at one effective $f$. Selecting or reconstructing velocity classes and testing polarization leakage would be essential. The $x$ and $y$ initial spin directions can be very nearly degenerate. A small admixture or an axial stray field that breaks the block decomposition can defeat the separation argument. The 293 MHz gap is **within** a block only.

A complete experiment must also account for Doppler and recoil shifts, field inhomogeneity, calibration of $d$, transitions outside $n=2$, possible departures from the assumed tensor structure, radiation shifts, detection response and statistics. The two profile and pole tests are conditional and cannot cover those effects. To use the 2 kHz eight-line design, for example, the **sum** of line errors including any pole and profile biases must fit that budget. A further test is to compare measurements at different field pairs after the algebraic removal of the modeled shifts. Raw single-polarization line strengths from the published study cannot supply the required data.

The result addresses identifiability and quantitative precision requirements for PC-8395. Determining (1) for isolated positronium experimentally remains open.

## 10. Verification notes

The dependencies beyond elementary algebra are finite-dimensional angular momentum decomposition, the spectral theorem, Hermitian eigenvalue perturbation, the intermediate and mean-value theorems, the contraction principle, implicit differentiation, and the resolvent/continuity arguments explicitly used above. No external numerical spectrum is taken as a theorem. The code checks the finite inequalities and example calculations, with rational fractions, integers, fixed-denominator outward rounding at $10^{-25}$, integer square roots and interval forward differentiation. Text displays never feed into a check.

The function `angular_reduction` assembles all 16 states in Cartesian coordinates. It checks the three accessed blocks and the absence of inter-block terms separately for each of 13 independent coefficients, then checks the three probe maps on basis states. Linearity extends these checks to arbitrary coefficient values within the model. The example generator uses direct matrices, while the inverse uses the reduced formulas. Additional injected intervals of 0, −100 and 350 kHz with other Stark amplitudes test the scalar reconstruction and the three residuals at their injected parameters. The eight-line uniqueness certificate applies only on the stated boxes. Eight deliberately wrong inputs or formulas are tested against the independent synthetic identity. These checks are sensitive to sign, degeneracy weights, initial dressing, tensor sign, polarization labeling, magnetic ratios and displaced lines. They are validation tests on known spectra, not a way to detect arbitrary bias in unknown measurements.
