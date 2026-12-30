# Dependent instanton actions and stability bounds in the five KKLT candidates

**Partial Result for [Physics Commons PC-11323](https://openrsi.foundation/openrsi-physics/commons/p/PC-011323/)**

## Scope and main results

A numerical estimate for one divisor shift need not define a correction to a system of chiral coordinates. I first determine which shifts are independent in the five examples of [Candidate de Sitter Vacua](https://arxiv.org/pdf/2406.13751) (hereafter CDV, §5). I then bound the sign of the potential at finite displacement and the Hessian response to a specified class of corrections. All formulas use reduced Planck units.

* The small-action terms alone give a real basis in each example. Imposing the leading reciprocal-volume model with coefficient one independently on all rigid divisors fails a necessary linear identity. On the dependent terms the forced answer is over 2,530 times the separately assigned one. Even so, under the bounds below, the entire dependent part of the holomorphic superpotential, including its derivatives through order three in the specified coordinates, is below $10^{-199}$.
* In the finite region of §3, the additive uplift model has **positive energy at every point**, even for arbitrary phases and unrestricted derivatives of the corrections, subject to a positive kinetic metric. For Examples 4 and 5 the anti-D3 term alone suffices for this bound with an arbitrary positive mixed metric. Section 3 specifies the additional hypotheses needed in Examples 1–3.
* Sections 4–5 compute a first variation and **finite sufficient Hessian thresholds** in the frozen Kähler sector. In the class where the point stays fixed by matching lower derivatives, the stability problem reduces to a second derivative of the coordinate shift and a fourth derivative of a single real function. There are also explicit analytic deformations that destroy stability while keeping the shifts arbitrarily small in value.

These results are conditional. No orientifold amplitude is inferred from a power count. In particular, the finite sign test says what happens **if** a corrected extremum lies in its region. A positive lower bound alone does not produce an extremum.

## 1. Inputs and conventions

### 1.1 Physical hypotheses

I use the four-dimensional two-derivative supergravity formula as an external physical input,
$$
 V=e^K\left(G^{i\bar j}D_iW\,\overline{D_jW}-3|W|^2\right)+U,\quad
 G_{i\bar j}=K_{i\bar j}>0,\quad D_iW=W_i+K_iW .
$$
Here $G^{i\bar j}$ has the index placement for contraction with covectors. The real kinetic term has the conventional factor $1/2$, hence its metric for a real Hermitian block is $2G$. Additional positive terms can be dropped in lower bounds. Work in the CDV Kähler gauge and on a local branch of each condensate. For the reference model use CDV (2.63)–(2.74),
$$
 W=W_0+\sum_{j\ \mathrm{rigid}} A_j e^{-2\pi T_j/c_j},\qquad
 c_j\in\{1,6\},\qquad A_j=A_*=\sqrt{2/\pi}/(4\pi^2).
$$
Take $W_0=w>0$ by the phase convention of the released validation routine. The public data include an exponentially suppressed term on a conifold-intersecting divisor that CDV drops. I keep it for the bounds and identify it explicitly. It may instead be set to zero. No other nonperturbative sector is postulated. When using the holomorphic derivatives or the frozen-sector Hessian, the prefactors are constant in the Kähler fields.

Let $g=g_s$, $v=\mathcal V_E$ be the corrected Einstein volume and $\tilde v$ the mirror volume. Reference quantities at each candidate are
$$
 e_0=e^{K_0}=\frac{g}{128\tilde v\,v^2},\qquad
 U_1=\frac{u}{g^2 v^{4/3}},\qquad U_2=\frac{d}{v^2},\qquad E=3H^2>0 .
 \tag{1}
$$
Here $u$ is the released anti-D3 coefficient, $d$ the complex structure F-term coefficient, and $E$ the reference potential. In the **frozen** model $U=U_1+U_2$, holding spectators at the uplifted values. This follows the potential returned by [gradient_potential_km](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/blob/83c2eb2e24fddad696424cf851fb130c67321ffa/code/kahler_stabilisation.py) on the [verify_uplifted_minimum path](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/blob/83c2eb2e24fddad696424cf851fb130c67321ffa/code/validation.py). In string units $\mathcal V_s=g^{3/2}v$, so those two terms are $u/\mathcal V_s^{4/3}$ and $g^3 d/\mathcal V_s^2$. Only the rescaled F-term calculation receives the restoring factor $w^2/(128\tilde v)$ on that path. In a **mixed** calculation the spectator norm is inside the full positive square. Adding $U_2$ again would double count it.

Write $X_j=\operatorname{Re}T_j^{\rm lo}$ for the tree-level action coordinate including the specified $\alpha'$ effects. At fixed spectator fields the local map from two-cycle parameters to independent $X$ is assumed regular. A correction $h$ to this map means that the new chiral saxions are $Y=X+h(X)$. A real shift need not be holomorphic in the old fields. The corrected variables are by hypothesis holomorphic coordinates for the corrected theory. Keep the axion charges fixed, and include only changes induced by a common coordinate map in $h$. A change in an individual threshold or Pfaffian is distinct. A change in the chiral dilaton multiplying a divisor-dependent topological charge must also be separated first. The hypotheses below are on the remaining shifts at fixed dilaton. Section 3 allows spectator variation pointwise under explicit bounds.

### 1.2 Numerical hypotheses

The only numerical source is [the CDV data release](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/tree/83c2eb2e24fddad696424cf851fb130c67321ffa), file [data/dS_examples/data.p](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/blob/83c2eb2e24fddad696424cf851fb130c67321ffa/data/dS_examples/data.p), rows in paper order. The verifier embeds the necessary numerical facts as integers and decimal strings. There is no runtime file or package dependency. The following is a reconstruction key.

| Symbols or data | Source and treatment |
|---|---|
| $n$, $p_j$, $B_0$ | $n=h^{1,1}$. Use indices $1,\ldots,n+4$ of **points**, omitting the origin and later facet-interior points. The increasing **divisor basis** $B_0$ is stored by its four omitted labels. |
| rigid, $c_j$, conifold | **pure rigids dS** by complement, **dual coxeter numbers** by the list of sixes, **coni-deleted divisor**. Examples 1–3 use the same combinatorial data. |
| $X_j,t^b,\phi_b$ | **corrected divisor volumes dS**, **kahler dS** in Einstein units and **phi dS** in $B_0$. First two rounded to $10^{-10}$, axions to multiples of $1/24$. |
| $g,w,v,\tilde v,E,u,d,C_*,\mu$ | **gs**, absolute real part of **W0** (tiny imaginary part covered by the box for the magnitude), **corrected CY volume dS**, **volTilde**, **V dS**, **c uplift**, **CSFterm**, **smallest potent curve volume**, first **km mass spectrum in Hubble units**. |

Assume the scalar inputs in the last row lie within relative $10^{-7}$ of the stored values, $X_j$ within absolute $10^{-6}$ and $t^b$ within $10^{-7}$. For the reference $W$ use active phases within $10^{-6}$ cycles of the reconstructed phases and arbitrary phases for the remaining exponentials. For claims about minima take an exact stationary reference with the indicated data and frozen canonical minimum mass at least $\mu H$ using the mass box. These are explicit assumptions on the underlying solution. The chosen margins around published floating-point data are **not** rigorous error estimates for the original minimization, instanton truncation or spectrum. The finite sign bounds do not require stationarity or any mass input.

## 2. Which loop shifts are independent?

### 2.1 Divisor relations and the Euler offset

Use the toric divisor presentation over the reals for the favorable examples of CDV §§4–5. The rays $p_j$ give four relations $\sum_j p_jD_j=0$ componentwise. Indeed each lattice character has orders of vanishing given by its pairings with the rays, its principal divisor restricts to zero in divisor class, and the four rows are independent by the minors below. The supplied basis has rank $n$, so there can be no more independent relations. This uses the external geometric identification of the restricted prime divisors and the basis in the release. Integrality statements about indices refer to this presentation.

Let $A$ consist of rigid labels with $0.65<X_a/c_a<2.81$, $L$ the other rigid labels, and $I$ the nonrigid ones. Form the $4\times4$ matrix with rows $p_j$ for $j\in L\cup I$. Its determinant has nonzero absolute value in the table. Solve
$$
 p_a+\sum_{j\in L\cup I}Q_{ja}p_j=0,\qquad
 D_j=\sum_{a\in A} Q_{ja}D_a .
 \tag{2}
$$
The second identity follows by eliminating the four omitted divisors from the principal relations. The complement of $B_0$ has determinant of absolute value one, so $A$ is a real basis of index equal to the displayed determinant relative to $B_0$.

| Examples | $n$ | $I$ | $L$ (conifold first) | index | number of labels in relations after conifold deletion | phase image order |
|---|---:|---|---|---:|---:|---:|
| 1–3 | 150 | 1, 2 | 10, 56 | 3 | 133 | 3 |
| 4 | 93 | 1 | 8, 10, 30 | 4 | 92 | 24 |
| 5 | 93 | 1 | 13, 49, 74 | 3 | 92 | 3 |

For the support count take the union of nonzero entries of the rows for $L$ excluding the first row, counting each corresponding dependent label as well. For the last column set $R_{ja}=Q_{ja}c_a/c_j$. Shifts of the active imaginary exponent arguments by $2\pi$ times integers induce the image of $R\mathbb Z^n$ modulo $\mathbb Z^{|L|}$. The verifier generates this finite group by adjoining the rational columns one at a time, including the conifold row. This is a statement about phases on the chosen cover. It does not count inequivalent string vacua. The general idea of a leading and a subleading axion potential is familiar from [Axionic Band Structure](https://arxiv.org/abs/1510.06388).

There is a useful trap in applying (2). CDV (2.73) contains $-\chi(D)/(24g)$. For the smooth rigid divisors assume $\chi(\mathcal O_D)=1$ and the ordinary topological Euler number in that formula. Use the external adjunction and Noether formulas
$$
 \chi(D)=D^3+c_2(X_{\rm CY})\cdot D,\qquad
 12\chi(\mathcal O_D)=D^3+\chi(D).
$$
They give $\chi(D)=6+c_2(X_{\rm CY})\cdot D/2$. The other terms in (2.73) are linear pairings with $D$. Consequently
$$
 X_j-\sum_a Q_{ja}X_a=\frac{\sum_a Q_{ja}-1}{4g},\qquad
 h_j=\sum_a Q_{ja}h_a\quad(j\in L).
 \tag{3}
$$
The first identity is also checked to $10^{-6}$ after multiplication by $g$ on the rounded central data. The second is necessary for any common coordinate correction with the stated offset fixed. The two identities have different constant terms.

### 2.2 A functional obstruction and a quantitative exception for the superpotential

A general consequence holds on any open set of independent $X_a$. Suppose $h_i=f_i(X_i)$ with twice differentiable functions for every retained label. If $Q_{ja}Q_{jb}\ne0$ for $a\ne b$, differentiating (3) twice gives $Q_{ja}Q_{jb}f_j''=0$. Thus $f_j$ is locally affine, and one derivative then forces equal slopes on its support. In particular reciprocal-volume self terms alone cannot define such a map on a coupled row. Even at one point, for
$$
 s_j=\frac{c_j^2}{16\pi^2 X_j}
$$
the verifier obtains $2530<(\sum_a Q_{ja}s_a)/s_j<88476$ on every row of $L$. The obstruction concerns a literal simultaneous assignment. CDV (A.22) is a size model with unknown coefficients and ellipses. It need not be read as that assignment.

To obtain a positive result use the power count of [CDV (A.22)–(A.24)](https://arxiv.org/pdf/2406.13751) on **independent** coordinates only. Define the following test region, with subscript $0$ denoting any reference in the boxes of §1.2. Let $|X_j-X_{j0}|\le 0.01 c_j$ on every rigid label. Assume
$$
 \frac{2\pi|h_a|}{c_a}\le b_a=
 \frac{r_a}{2(1-r_a)}+\frac{2\pi\,1.01g_0}{0.99c_a C_{*0}},
 \qquad r_a=\frac{c_a}{4\pi(X_{a0}-0.01 c_a)} .
 \tag{4}
$$
For example, this follows for the explicit comparison functions
$$
 h_a(X)=\frac{c_a}{4\pi}\sum_{m\ge1} k_{am}(X)
 \left(\frac{c_a}{4\pi X_a}\right)^m+\ell_a(X)\frac{g}{C(X)}
 \tag{5}
$$
with coefficients bounded by one in modulus, $g\le1.01g_0$, $C\ge0.99 C_{*0}$. The sum of the absolute geometric series gives (4). There is one aggregate curve allowance per coordinate. Convergence and coefficient bounds are hypotheses, with no assertion of convergence for a string perturbation series. A constant threshold is handled in $A_j$. A logarithm, multiple enhancements or other terms outside (4) need a separate test. The vanishing of the toric intersection winding model is already in CDV Appendix A.2.1.

The corrected real exponent for any dependent term has lower bound
$$
 M_j=2\pi(X_{j0}/c_j-0.01)-\sum_a |R_{ja}| b_a .
 \tag{6}
$$
The loss is the exact support of the independent box for that row. For Examples 1 through 5, the minima of $M_j$ exceed 494, 655, 791, 483 and 697, respectively. The largest row one-norm is 805. For corrected chiral coordinates $Z_a=2\pi T_a/c_a$, at fixed spectators each holomorphic derivative of a dependent exponential brings down a factor $-R_{ja}$. For $0\le k\le3$ the order-$k$ derivative of their sum has absolute coefficient sum at most
$$
 3\cdot805^k e^{-483}<10^{-199}
$$
for $|A_j|\le1$. This dominates the multilinear norm on $\ell_\infty$ unit arguments. Indeed $\exp(461/200)>10$ by the degree-13 positive Taylor sum, and $209(461/200)<483$. This controls the dependent contribution to the chiral $W$ derivatives needed for a frozen Hessian. It places no bound on the inverse metric multiplying them.

## 3. Finite sign theorem, including a test with spectator mixing

This section allows arbitrary derivatives and does not use a Taylor extrapolation. In addition to (3)–(4), impose the following pointwise hypotheses. The tolerances define a region to test and are not deduced from an amplitude.

1. Write $z=v/v_0\in[0.99,1.01]$ for the ratio of tree-corrected geometric volumes. Require $e^K\le e_0 e^{0.02}/z^2$ and anti-D3 energy at least $0.995\,U_1/z^{4/3}$, using (1) at the reference. At fixed spectators the first bound allows a direct geometric correction to $K$ up to $+0.02$. With varying spectators it includes their effect.
2. Require a flux or background term of magnitude in $[0.999,1.001]w$ and active prefactor magnitudes in $[0.999,1.001]A_*$. The dependent terms obey §2. No other negative contribution is included. All these bounds refer to a common gauge.
3. In addition to the anti-D3 bound, require positive contributions at least $0.995\,fU_2/z^2$. In the additive frozen calculation set $f=1$. In the mixed theory count only energy actually available in the positive norm or separate positive terms. For example, on any spectator tangent subspace with basis matrix $J$ (writing $G$ for the Hermitian matrix in the tangent norm), the lower bound
$$
 e^K \|DW\|^2_{G^{-1}}\ \geq
 e^K\sup_{q\ne0}\frac{|DW(Jq)|^2}{q^\dagger J^\dagger GJ q}
$$
follows by Cauchy–Schwarz. This avoids replacing an inverse block of a mixed metric by a decoupled one. For $f=0$ no positive norm estimate is needed.

Use the following upper and lower magnitudes for the active terms,
$$
 p_a^+=1.001 A_*\exp[-2\pi(X_{a0}/c_a-0.01)+b_a],\quad
 p_a^-=0.999 A_*\exp[-2\pi(X_{a0}/c_a+0.01)-b_a].
$$
The triangle inequality gives $|W|\le W_{\rm any}=1.001w+\sum_a p_a^++10^{-50}$ where the last generous allowance follows from §2. For a second test, split the active set by the reference signs $\sigma_a=\exp(-2\pi i\phi_a/c_a)=\pm1$ at the rounded axion inputs. The verifier reconstructs $\phi$ by (2) with basis $B_0$ and no offset. The negative set is used only to formulate a phase neighborhood. Require, only on the negative set, that the unit phase relative to the background obey $|\exp(i\theta_a)+1|\le1/4$. The sum of the upper magnitudes on that set is smaller than $0.999w$. Subtract their actual magnitudes along the background direction, then restore the phase errors by the triangle inequality. This gives
$$
 W_{\rm near}=1.001w+\sum_{\sigma_a=+1}p_a^+
 -\sum_{\sigma_a=-1}p_a^-+\tfrac14\sum_{\sigma_a=-1}p_a^+ +10^{-50}
$$
as a second upper bound.

**Theorem.** For either bound $W_b$ and the indicated $f$, if the following numerator is positive then
$$
 \frac{V}{E}\ \geq
 \frac{0.995(0.99^{2/3}U_1+fU_2)-3e_0 e^{0.02}W_b^2}{1.01^2 E}.
 \tag{7}
$$
Indeed multiply the supergravity inequality by $z^2$, replace $z^{2/3}$ by its lower bound, and divide a positive lower bound by the upper bound on $z^2 E$. The verifier checks positivity before this division.

| Example | Arbitrary phases, additive $f=1$ | Near phases, mixed $f$ | Near phases, mixed lower bound | Arbitrary phases, $f=0$ |
|---|---:|---:|---:|---:|
| 1 | 0.317 | 0.55 | 0.091 | — |
| 2 | 0.030 | 0.55 | 0.130 | — |
| 3 | 0.223 | 0 | 0.166 | — |
| 4 | 0.519 | 0 | 0.558 | 0.250 |
| 5 | 0.771 | 0 | 0.422 | 0.293 |

The entries other than $f$ are strict lower bounds on $V/E$, rounded down. A dash means no conclusion here. In Examples 4 and 5 this gives a finite exclusion of a zero crossing anywhere in the stated region including with Kähler and spectator mixing. In Example 3 this works with the near-phase condition. In Examples 1 and 2 the extra positive norm hypothesis remains to be established in a mixed analysis. These conclusions hold for any displacement satisfying the hypotheses. No restriction to an axion extremum was used.

## 4. How the two loop functions enter the frozen potential

Return to fixed spectators and unchanged geometric uplift functions $U_1,U_2$. For derivatives use real affine saxion coordinates with axion partners, rescaled by a constant real matrix so that $G=1/2$ times the identity at the reference. Write $x$ for the canonical saxion displacement. A derivative of $h_a$ below uses $x$ as input but still has output in units of $X_a$. Assume real shifts, unchanged axions and an axion-independent perturbative Kähler potential.

There is a simplification that keeps the worldsheet terms. In basis $B_0$ put $s=\sqrt g\,t$ in string units and $\mathcal V_s=g^{3/2}v$. CDV (2.71)–(2.73) give
$$
 d\mathcal V_s=\tfrac12\sum_b s^b\,d(gX_b),\qquad
 dK_0=-\frac{\sum_b t^b\,dX_b}{v}=-\sum_a \omega_a dX_a,\qquad
 \omega_a=\frac{t^a+\sum_{j\in L\cup I}t^j Q_{ja}}{v} .
 \tag{8}
$$
Extend $t$ by zero off $B_0$. To see the first identity, the cubic gives $\frac12\kappa_{ijk}s^i s^j ds^k$ on both sides. For one instanton of charge $q$ write $y=q\cdot s$, $L_k=\operatorname{Li}_k(\pm e^{-2\pi y})$. Then $dL_k=-2\pi L_{k-1}dy$ and $d(L_3+2\pi y L_2)=2\pi y\,dL_2$. The respective coefficients in the volume and $gX_b$ are $N_q/[2(2\pi)^3]$ and $q_b N_q/(2\pi)^2$. The constant curvature offsets differentiate to zero. This uses a finite sum or a differentiable branch on which termwise differentiation is valid. Conversion of frames and (2) finish (8), since at fixed $g$ the offsets are constants even for nonrigid basis members.

If $\kappa(X)$ denotes a change of $K$ at fixed geometry, define the **effective** change at fixed corrected chiral argument by
$$
 k(Y)=(K_0+\kappa)((1+h)^{-1}Y)-K_0(Y),
$$
where $1+h$ here denotes the map $X\mapsto X+h(X)$. Use a dot for a first variation from zero along a smooth family. Equation (8) gives
$$
 \dot k=\dot\kappa+\sum_a\omega_a\dot h_a,\qquad
 \dot U=(\tfrac23 U_1+U_2)\sum_a\omega_a\dot h_a .
 \tag{9}
$$
Indeed $d\log v=\frac12\omega\cdot dX$, while the inverse map varies by $-\dot h$. In these coordinates $W$ has its original functional form. Inserting $\exp(-2\pi h_a/c_a)$ a second time in it would count the same shift twice. Conversely, one can specify $h,k$ and recover $\kappa(X)=(K_0+k)(X+h(X))-K_0(X)$ exactly. This is useful for stating conditions without assigning independent errors twice.

Let $m=e^{K_0/2}W$, $F^i=e^{K_0/2}G^{i\bar j}\overline{D_jW}$ and
$$
 B=F^\dagger G F= E-U_1-U_2+3|m|^2.
 \tag{10}
$$
In particular $\sum_i |F^i|^2=2B$ in the canonical frame. For a differentiable family of nearby critical points, the field displacement drops out of the first energy derivative by stationarity. Such a local family exists for a smooth perturbation of a nondegenerate point by the implicit function theorem. At the reference one obtains
$$
 \dot E=(E-U_1-U_2)\dot k+
 \operatorname{Re}(m F^i)\partial_{x_i}\dot k
 -\tfrac14 F^\dagger (D_x^2\dot k) F+
 (\tfrac23 U_1+U_2)\sum_a\omega_a\dot h_a .
 \tag{11}
$$
The three F-term pieces come from the exponential, the two covariant derivatives and the inverse metric, using $\delta G^{-1}=-G^{-1}\delta G G^{-1}$, $\partial_{T_i}=\partial_{x_i}/2$ on axion-independent functions in that frame. Complex coordinates here are $x_i+i y_i$.

Define the independent value allowances at the reference and the response factors
$$
 d_a^s=\frac{c_a^2}{16\pi^2 X_a}\frac{1}{1-c_a/(4\pi X_a)},\qquad d_a^p=g/C_*,
 \qquad \eta=(\tfrac23 U_1+U_2)/E,
$$
$$
 S=\eta\sum_a|\omega_a|d_a^s,\quad P=\eta\sum_a|\omega_a|d_a^p,\quad
 (R_0,R_1,R_2)=\frac{1}{E}\left(|E-U_1-U_2|,\sqrt{2|m|^2B}, B/2\right).
$$
For $|\dot h_a|\le d_a^s+d_a^p$, (11) implies
$$
 |\dot E|/E\le S+P+R_0|\dot k|+R_1\|D_x\dot k\|_2+R_2\|D_x^2\dot k\|_{\rm op}.
 \tag{12}
$$
$S+P$ is sharp for the explicit uplift contribution by choosing signs independently. The released phases have an interesting property. Exactly at their rounded values, $\sigma_a=-\operatorname{sign}(\omega_a)$ on every active term, with respectively $2,2,2,18,19$ negative weights. The verifier checks this without using the phases to set the weights.

| Example | $S$ upper | $P$ upper | $R_0$ upper | $R_1$ upper | $R_2$ upper |
|---|---:|---:|---:|---:|---:|
| 1 | .013072 | .068557 | 1.55748 | .15263 | .011061 |
| 2 | .012641 | .065775 | 2.53160 | .16224 | .007751 |
| 3 | .011861 | .040884 | 2.21954 | .12402 | .005175 |
| 4 | .011886 | .031964 | 1.26991 | .08718 | .004458 |
| 5 | .008420 | .026433 | .52895 | .07640 | .008032 |

Thus $S+P<0.082$ throughout the five reference boxes. With each effective $K$ quantity on the right of (12) bounded by $0.01$, the whole first derivative is below $0.11$ in units of $E$. These derivative statements alone give no finite error estimate at unit perturbation.

## 5. Finite Hessian theorem and a sharpness test

Assume a frozen nondegenerate minimum as in §1.2. Impose at it
$$
 h=Dh=0,\qquad k=Dk=D^2k=D^3k=0 .
 \tag{13}
$$
Here and below the functions have the indicated continuous derivatives locally. These are restrictions on the correction, useful also for comparing two models that agree to the indicated orders by taking one as reference. They do not follow from weak coupling. For a symmetric tensor use the multilinear operator norm on Euclidean unit vectors, allowing different arguments.

**Theorem.** Under (13), the point, energy, kinetic metric, mixed saxion-axion and axion-axion Hessian blocks are unchanged. For a real saxion vector $u'$ the exact change is
$$
 \Delta H_{xx}[u',u']=
 -\tfrac14 D^4 k[F,\bar F,u',u']
 +(\tfrac23 U_1+U_2)\sum_a\omega_a D^2h_a[u',u'] .
 \tag{14}
$$
The tensors extend complex multilinearly when needed. In particular, if
$$
 \|D^4 k\|\le L_k,\qquad
 \|D^2h_a\|\le L_h(d_a^s+d_a^p),\qquad
 R_2 L_k+(S+P)L_h<\mu^2/3 ,
 \tag{15}
$$
the positive-energy minimum is preserved.

**Proof.** In corrected coordinates, the perturbations of $K$ and $K_i$ vanish through second order in the potential expansion. The metric and its first derivatives match. In the second derivative of the inverse metric all terms built from first derivatives therefore cancel between models. Its remaining difference is exactly the inverse-metric variation with $\delta G$ replaced by $D^2\delta G[u',u']$. This gives the first term of (14). Any derivative with respect to an axion kills this contribution because $k$ is independent of axions. The inverse coordinate map has identity first derivative and second derivative $-D^2h$ at the point. Using $dU=-(\frac23 U_1+U_2)\omega\cdot dX$ gives the second term. Lower orders match as claimed. At a critical point the ordinary Hessian agrees with its covariant version. Writing $F=p+i q$, the first contraction is the sum of the contractions with $p,p$ and $q,q$. Its absolute value before the factor $1/4$ is at most $2B L_k\|u'\|^2$. Hence the spectral norm of the full change is bounded by $E[R_2 L_k+(S+P)L_h]$. The real Rayleigh quotient at the reference is at least $\mu^2 H^2=\mu^2 E/3$, proving the claim. No expansion in the magnitude of the unmatched derivatives is needed.

The following conservative bounds use (10) evaluated from the release. They give strict sufficient limits. The second numeric column applies to $L_h=0$, the third to $L_h,L_k$ both bounded by the same number.

| Example | interval containing $B/H^2$ | $L_k$ alone | common bound |
|---|---:|---:|---:|
| 1 | [.06633,.06636] | 2237 | 266 |
| 2 | [.04645,.04650] | 9241 | 831 |
| 3 | [.03100,.03104] | 16558 | 1478 |
| 4 | [.02671,.02674] | 51176 | 4721 |
| 5 | [.04817,.04819] | 3775 | 707 |

These numbers are in the specified canonical derivative norms. They cannot be compared directly to fractional divisor volume shifts. In particular the small positive residual in (10) is essential. Using the total supersymmetry-breaking scale including the separately added uplift in place of $B$ would give different thresholds.

### 5.1 Exact boundary with more local information

Let $H^0$ be the full frozen Hessian, with $y$ the axions, and set
$$
 \lambda=\lambda_{\min}\left(H^0_{xx}-H^0_{xy}(H^0_{yy})^{-1}H^0_{yx}\right).
$$
Completing the square in the axions shows that $\lambda$ can replace $\mu^2 E/3$ in the proof. It is at least that large. When $F$ is real up to a common phase, the resulting boundary
$$
 E[R_2 L_k+(S+P)L_h]=\lambda
$$
is exact for worst-case local corrections under (13). This extra phase condition is unnecessary for (15). The boundary for $L_k=0$ is exact even without the phase condition.

To prove it, choose a unit minimizing saxion $u'$ of the displayed Schur complement. Set
$$
 h_a(x)=-\tfrac12 L_h(d_a^s+d_a^p)\operatorname{sign}(\omega_a)(u'\cdot x)^2
$$
with the origin at the candidate, and extend by (3). This attains the negative endpoint of the second term. For nonzero phase-aligned $F$ write $F=e^{i\beta}\sqrt{2B}\,f$ with $f$ real unit. On the plane of $f,u'$ choose a complex linear coordinate on the real plane $\zeta(x)=f\cdot x+i e\cdot x$ with $e$ unit perpendicular to $f$, so $\zeta(u')=e^{i\alpha}$. For collinear vectors take any such $e$. Set
$$
 k(x)=\frac{L_k}{24}\operatorname{Re}\big(e^{-2i\alpha}\zeta(x)^4\big).
$$
The fourth derivative has norm at most $L_k$ by $|\zeta(x)|\le\|x\|$, and attains $L_k$ on $(f,f,u',u')$. This realizes the claimed boundary. Above it the quadratic form has a negative direction. At equality it is singular, with no claim about higher-order stability.

This also gives a concrete failure of a value-only Hessian test. Take $k=0$ and choose $L_h$ above its exact boundary. Replace $(u'\cdot x)^2/2$ by $(1-\cos(Nu'\cdot x))/N^2$. The second derivative is unchanged. The values and first derivatives of $h$ go uniformly to zero as $N$ increases, and the map is locally invertible. The direct geometric correction $\kappa=K_0(X+h)-K_0(X)$ also tends to zero on a compact regular neighborhood. The corrected metric in chiral coordinates is healthy and the stationary point remains positive, yet it now has a negative Hessian direction. These are local effective theories respecting the imposed translations. There is no evidence here that arbitrary rapid variation occurs in a string amplitude. Conversely (15) protects the same point for an entire family of nonzero functions. For generic lower derivatives the stationary point moves, and even the new Hessian need not have the form (14).

## 6. Verification and remaining physics

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py`. The script uses exact Cramer determinants, rational elimination of the four missing labels, and a fixed rational interval grid of spacing $10^{-65}$ with outward rounding. Products take all endpoint combinations. Reciprocals exclude zero, and roots are bracketed by integer powers. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by tangent addition with the angles in the first quadrant. The arctangents use 50 alternating terms and the next-term error. For $0<x<32$, the degree-30 alternating series for $e^{-x/64}$ has error at most $2^{-31}/31!$. Six interval squarings suffice. Large actions use the elementary logarithm comparison in §2. No floating-point transcendental calls are needed. For (10) the signed active sum receives the phase error $2\pi\,10^{-6}\sum_a|W_a|$ and a $10^{-50}$ tail allowance. The verifier prints enclosures for the **computed bounds**, not enclosures for the unknown physical corrections.

Nine corruptions are tested separately on Example 1. They duplicate a ray, change a Coxeter number, shift a dependent volume, change an axion phase, reverse the two-cycle coefficients, enlarge an exponent loss, insert an extra uplift normalization, reduce the reference mass and double the Kähler exponential for the finite test. Each must fail its named predicate. The code also tests scalar derivative normalization and the quartic construction on rational inputs. It expands a two-field metric inverse by its determinant through second order along a line, with off-diagonal entries and complex sources, then compares the exact change with (14). The analytic proofs above establish the tensor identities. The script checks their numerical consequences and selected algebraic tests. It does not verify the source data against a fresh compactification calculation.

**Relation to prior work.** The [overview](https://arxiv.org/abs/2505.00149) and [TASI lectures](https://arxiv.org/pdf/2512.17095) §5.4.2 and Chapter 8 discuss the missing physics. The lectures' (5.125)–(5.129) and (8.76)–(8.79), and [the later landscape analysis](https://arxiv.org/pdf/2612.06295) Appendix B, motivate the size tests. Field redefinitions in loop matching are a known issue, for example in [this one-loop analysis](https://arxiv.org/abs/1805.00817). The proposed advances here are the numerical compatibility and derivative bounds for the actual charge sets, the finite phase-uniform energy inequalities and the joint Hessian thresholds. The power counts, supergravity formula and source vacua are inputs.

**Open gap.** Neither the functions $k_{am},\ell_a$ nor the direct $\kappa$ have been computed from the open and closed string amplitudes in these smooth orientifolds. Extra threshold data, spectator redefinitions, mixing and corrections to the uplift can change the hypotheses. The genuine correction might lie outside the sign region or violate (13), and no continuation of the full critical point through such a correction is proved here. Determining the microscopic functions and testing the displaced full Hessian remain open.
