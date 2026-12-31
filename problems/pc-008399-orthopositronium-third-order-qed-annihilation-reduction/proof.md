# The absorptive vector form factor and the third-order orthopositronium width

**PC-8399 (PC-008399) · Partial Result · 2026-12-30, revised 2026-12-31**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

An electron box coupled to a virtual annihilation photon contributes to the three-photon width already at relative order $\alpha$. The **hard velocity slope** of its interference with the direct amplitude first contributes to the ground-state width at relative order $\alpha^3$. I extract that slope from a different observable, the absorptive massive singlet vector form factor. A subtraction at the moving pair threshold is essential. The subtraction below treats the corners of the three-photon phase space as well as its interior.

Use one-flavor electron QED with the pole mass, Thomson coupling, $x=\alpha/\pi$, $L=\ln(1/\alpha)$, $P=\pi^2$, $b=\ln 2$ and $Z=\zeta(3)$. Normalize to $\Gamma_0=2(P-9)m\alpha^6/(9\pi)$. Use dimensionally regulated NRQED, the spin-triplet current and subtractions specified in §§2–5, and $\overline{\rm MS}$ factorization at $\mu=m$ unless indicated. The main results are

$$
\begin{aligned}
G_{\rm ann}&\simeq 8.51383586, &
D_{\rm ann,derivative}&=-\frac P4G_{\rm ann}\simeq-21.0070480,\\
G&=\tfrac34 G_{\rm QCD}+G_{\rm ann}\simeq60.19859,\\
D_o &= H_3(m)+D_5+
 P\left[U-\frac{319}{180}-\frac{109P}{864}
            -\frac{19 A}{72}-\frac G4\right].
\end{aligned} \tag{1}
$$

Here $G$ multiplies $x\,\mathbf p^2/m^2$ in the **rate** for an on-shell S wave, before dividing out any leading radiative factor. $U$ is the QED ultrasoft constant in [the vector pole calculation, Eq. (14)](https://arxiv.org/pdf/1402.0876). $H_3$ is the leading-velocity hard three-photon **rate** coefficient, including hard one-loop times two-loop interference. $D_5$ multiplies $x^3$ in $\Gamma_{5\gamma}/\Gamma_0$. The bracket times $P$ in (1) gives **+34.66334** at central inputs. It has a conditional range $[34.63361,34.69308]$ under §8. The three terms before summing are approximately $156.40613$, $26.79127$, and $-148.53406$.

I further isolate the production-current and propagator factors of the virtual annihilation photon inside $H_3$. In the convention of §6 their net contribution $K$ lies in $[-47.668,-46.441]$ under the stated input bands. The part from dressing the propagator, keeping the production vertex in place, lies in $[-20.992,-20.613]$. A separate pole-product result in §7 is independent of this hard/soft split. These results **overlap**. Only the formulas for the respective decompositions should be summed.

Neither $H_3$ nor $D_5$ is determined here. No bound on their sum follows from these results. The numerical statements depend on published computations. The identities, subtraction, and inequalities are analytic within perturbative QED and the cited effective-theory framework.

**Revision of 2026-12-31.** The first version swapped the two rows of the table in §3.3. The row printed for $F_1$ came from the file `veF2`. The row printed for $F_2$ came from the file `veF1`. Section 3.3 now lists each row with its file and shows that `veF1` is $F_1$. The sums $f_{10}+f_{20}$, $f_{11}+f_{21}$ and $f_{12}+f_{22}$ do not change. Thus $A_{\rm ann}$, the free-Green check, $Y$, $X$, $K_{\rm VP}$, $K$ and (19) do not change. Only the term $-\frac43f_{10}-f_{20}$ in (5) changes. It raises $G_{\rm ann}$ by $N(f_{20}-f_{10})/3=1.47194815\ldots$, from $7.04188772$ to $8.51383586$. The derivative term moves by $-P/4$ times this, that is by $-3.63188647\ldots$. The offset in (1) goes from $38.29523$ to $34.66334$, and the last line of (18) moves by the same amount.

## 2. Rate convention and power counting

Write $u=\mathbf p^2/m^2$ for either particle's momentum in the center of mass. Average over the relative-momentum direction at the amplitude level. With nonrelativistic state normalization define the three-photon coefficient by matching the forward cut, or equivalently the spin-averaged integral of the hard amplitude squared. In units of its Born value its expansion is

$$
1+A x+H_2(\mu)x^2+H_3(\mu)x^3+
 u\,[V+xG(\mu)]+\cdots,\qquad
 V=\frac{132-19P}{12(P-9)}. \tag{2}
$$

The phase space is varied with $s=4m^2(1+u)$. The coefficient of $u$ includes the derivative on either side of the cut. For the triplet bound state the normalized matrix element of the derivative operator is

$$
v_{\rm DR}^2=E_1/m+O(\alpha^4)=-Px^2/4+O(\alpha^4).
$$

This follows by integrating the Coulomb Schrödinger equation against a local annihilator in dimensional regularization. The potential convolution contains the scaleless integral of $1/\mathbf k^2$. The first shift from the Coulomb energy is of order $m\alpha^4$ since there is no light charged flavor. This ratio of local matrix elements differs from the probabilistic mean kinetic energy. See [the equation of motion in §4.7, around Eq. (4.115)](https://arxiv.org/pdf/1312.4791) and [the derivative convention in Eqs. (1)–(2)](https://arxiv.org/pdf/1210.6337).

Let $W$ be the squared triplet matrix element of the leading Pauli current divided by its Coulomb value, with corrections to the initial state, including the real one-photon contact. The hard coefficients exclude propagation already in $W$. Through the order of interest the inclusive formula is

$$
\frac{\Gamma}{\Gamma_0}=
W\left[1+A x+H_2x^2+H_3x^3-\frac{Px^2}4(V+xG)\right]
+B_5 x^2+D_5 x^3+\cdots . \tag{3}
$$

The inputs here are the usual threshold expansion and NRQED factorization for annihilation into photons, as in [the logarithm calculation](https://arxiv.org/pdf/hep-ph/0004267) and [the width matching calculation, §§II and IV](https://www.icepp.s.u-tokyo.ac.jp/~asai/ETC/adkins_new.pdf). The following power counting specifies which terms enter.

* In the real Hamiltonian a relative $v^2$ perturbation and its one-loop correction suffice in addition to the spin-independent ultrasoft couplings. A triplet D wave cannot interfere with the isotropic leading current without an extra tensor insertion. The leading absorptive interaction is already $m\alpha^6$. Its iteration is beyond the requested accuracy.
* A second derivative costs $v^2$ for the local S wave. Corrections to its leading matrix element from the potential start at relative $\alpha^2$. With the equation of motion convention above there is no independent $O(\alpha^3)$ binding-energy shift to insert.
* A real photon of energy $O(m\alpha^2)$ has a phase-space fraction of order $\alpha^4$ at the linear soft spectrum. In the binding region the bound-state modification starts at that order in the integrated width. The narrow magnetic cascade has a transition rate scaling as $\alpha(m\alpha^4)^3/m^2$. See [the NRQED spectrum, §VI and the discussion of Fig. 6](https://arxiv.org/pdf/hep-ph/0311002). This counting permits a hard expansion of the integrated width through relative order three. Section 4 gives a direct endpoint argument for the new singlet calculation.
* Charge conjugation selects odd photon multiplicities. Two additional photons first cost $x^2$ in the rate. Since $W-1=O(\alpha^2)$, the only five-photon term needed in $D_o$ is its first radiative correction after subtracting the initial Coulomb iteration. In particular $D_5=B_5 A_5$ if $A_5$ is normalized to the five-photon Born width. There is no automatic $A B_5$ in (3).

I take this effective-theory framework as an input.

## 3. A cut through the singlet current

### 3.1 Observable and normalization

Take the three-loop vector vertex in which the unit current couples to a closed electron loop joined to the open line by three photons. Use the $F_1,F_2$ of [the massive form-factor calculation, Eqs. (2)–(5) and §4](https://arxiv.org/pdf/2207.00027), selecting only the equal-mass singlet term at order $x^3$ and suppressing $x^3$ in $F_i$ below. The symmetric trace squared divided by the external color dimension becomes one for a unit Abelian generator. The two orientations leave the symmetric trace, and the commutator terms vanish. A substitution $N_c=1$ in an $SU(N_c)$ polynomial would be incorrect. The vector singlet starts at three loops in that color decomposition, so it needs no lower-order infrared subtraction or coupling conversion. The word “singlet” here describes where the current attaches. The pair is spin triplet throughout.

On the upper rim, below the pair threshold, define

$$
z=\sqrt{4-s/m^2},\qquad
 \operatorname{Im}F_i=f_{i0}+z f_{i1}+z^2 f_{i2}+o(z^2).
$$

The $f_{ij}$ denote asymptotic coefficients. In particular $f_{i2}$ is taken **after** removing the square root. For the projected cut the expansion to this order follows in §4. The three real photons give the discontinuity below $4m^2$. A cut containing a charged pair requires at least $2m$, the two-photon vector state vanishes by charge conjugation, and the one-photon pole has no support here. Equivalently one continues the cut tree and box in the external pair momentum to $\mathbf p^2<0$, keeping the photons on shell. The external denominators are proportional to $k^0(E_p\pm\mathbf p\cdot\hat{\mathbf k})$ and encounter no angular pole there. The equal-mass box denominator in §4 is positive. Thus the subthreshold continuation isolates the required cut. For $s>4m^2$ a naive Taylor fit to the imaginary part would mix in other cuts.

The real Born one-photon potential has triplet coefficient $2\pi\alpha/m^2$. Its Coulomb energy shift is $m\alpha^4/4$. This also follows directly from [Eq. (7) in the two-loop decay calculation](https://arxiv.org/pdf/hep-ph/0003028). Insert the singlet vertex at either end and use $\Gamma=-2\operatorname{Im} E$. The factor multiplying the imaginary form factor in the relative $x$ correction is

$$
N =\frac{-2(m\alpha^4/4)\,2x^3}{\Gamma_0 x}
=-\frac9{2\pi(P-9)}. \tag{4}
$$

This procedure automatically includes the cut symmetry factor. There is no second multiplication by $3!$ or an interference factor.

### 3.2 S-wave projection

Set $w=E_p/m=\sqrt{1+u}$. With $u^\dagger_p u_p=1$ for the external spinor, the two spatial vertex coefficients after angular projection are

$$
j_1=\frac{2w+1}{3w},\qquad j_2=\frac{2+w}{3}.
$$

Indeed, averaging $(\boldsymbol\sigma\cdot\mathbf p)\sigma_i(\boldsymbol\sigma\cdot\mathbf p)$ gives $-\mathbf p^2\sigma_i/3$. The Dirac coefficient is $(1+w)[1+u/(3(1+w)^2)]/(2w)$. The Pauli term reverses the sign in the brackets and brings a factor $w$. This gives the magnetic sum $F_1+F_2$ at threshold. The Sachs form gives the same coefficients: the angular average of $G_M[\boldsymbol\sigma-\hat{\mathbf p}(\hat{\mathbf p}\cdot\boldsymbol\sigma)]+G_E\hat{\mathbf p}(\hat{\mathbf p}\cdot\boldsymbol\sigma)/w$ with $G_M=F_1+F_2$, $G_E=F_1+w^2F_2$ is $(j_1F_1+j_2F_2)\boldsymbol\sigma$. Thus $j_1$ multiplies $F_1$ and $j_2$ multiplies $F_2$. At the other end there is one tree factor $j_1$. The timelike propagator relative to its threshold value supplies $1/(1+u)$. The result for the interference is the analytic part of

$$
N\frac{j_1}{1+u}\operatorname{Im}\big(j_1 F_1+j_2 F_2\big).
$$

Both spin projections are independent, as appropriate for a local S-wave forward matrix element. There is no further phase-space derivative to add to the discontinuity. With $z^2=-4u$ this proves the reduction

$$
\boxed{a=A_{\rm ann}=N(f_{10}+f_{20}),\qquad
G_{\rm ann}=N\left[-4(f_{12}+f_{22})-\frac43f_{10}-f_{20}\right].} \tag{5}
$$

As a projection check, the dimensionless singlet derivative current has imaginary coefficient $f_{10}-f_{20}+24(f_{12}+f_{22})$ by [Eqs. (3.41)–(3.45)](https://arxiv.org/pdf/1312.4791). Multiplying it by $-1/6$ and adding $-7/6$ times the leading singlet current gives the same bracket.

### 3.3 Numerical inputs and checks

The following data are coefficients of the three powers, **not** form factors evaluated at nearby points. They can be read without running Mathematica by decompressing the two text files [veF1](https://gitlab.com/formfactors3l/formfactors3l/-/blob/1138368d886ef337d576586dd97e05d9926a6905/expansions/series-nhsing-ren-4-veF1.m.gz) and [veF2](https://gitlab.com/formfactors3l/formfactors3l/-/blob/1138368d886ef337d576586dd97e05d9926a6905/expansions/series-nhsing-ren-4-veF2.m.gz). Take the imaginary part of the nonlogarithmic entries inside the common color factor `d33[pR1, pR2]/nc` at powers 0, 1 and 2 of the variable spelled **sqrt4ms**. The [driver](https://gitlab.com/formfactors3l/formfactors3l/-/blob/1138368d886ef337d576586dd97e05d9926a6905/FormFactors3l.m) fixes its branch, `sqrt4ms -> Sign[4-s] Sqrt[4-s]`. The package is described in [§6 and Appendix E](https://arxiv.org/pdf/2302.00693).

| $i$ | file | $f_{i0}$ | $f_{i1}$ | $f_{i2}$ |
|---|---|---:|---:|---:|
| 1 | `veF1` | 1.5875324006618226 | −3.6346892507559607 | 5.114055757585343 |
| 2 | `veF2` | −1.0933196899611506 | 2.6810613147339377 | −4.077719270394479 |

**Which file is $F_1$.** The first version of this table had the two rows swapped. Two independent facts fix the assignment above.

* The driver says: “The symbol veF1 is used to identify the form factor F1 of the vector current.” It builds every file name from that symbol. The form factors are those of $\Gamma_\mu=F_1\gamma_\mu-\frac{i}{2m}F_2\sigma_{\mu\nu}q^\nu$ in [Eq. (2)](https://arxiv.org/pdf/2207.00027).
* The same commit has the low-energy series [veF1 at $s=0$](https://gitlab.com/formfactors3l/formfactors3l/-/blob/1138368d886ef337d576586dd97e05d9926a6905/expansions/series-nhsing-ren-0-veF1.m.gz) and [veF2 at $s=0$](https://gitlab.com/formfactors3l/formfactors3l/-/blob/1138368d886ef337d576586dd97e05d9926a6905/expansions/series-nhsing-ren-0-veF2.m.gz), with the same color factor. The `veF1` series has no constant term. This is $F_1(0)=0$, which charge conservation requires when the current attaches to a closed loop. The `veF2` series starts with $0.37100529210723376$. This is the electron-loop light-by-light term of the three-loop electron anomaly. Its closed form by Laporta and Remiddi, Phys. Lett. B 265 (1991) 182, reprinted in the subsection “Electron” on the anomalous magnetic moment of [the review hep-ph/9309327](https://arxiv.org/pdf/hep-ph/9309327), evaluates to $0.37100529210722084\ldots$. The difference is $1.3\cdot10^{-14}$. With the old labels, $F_1(0)$ would be $0.371$, which is not allowed.

The second fact is independent of the driver text and of the sign convention for $\sigma_{\mu\nu}$. It also agrees with the normalization of §3.1: the coefficient of the color factor reproduces the QED number with unit weight. The verifier evaluates the closed form with rigorous bounds and rejects the swapped assignment.

The finite-precision series also contains tiny spurious coefficients, including inverse powers. Evaluating that file arbitrarily close to zero would magnify them. The extraction uses the analytic expansion of the projected cut.

* Equation (5) gives $a=-0.8140570146\ldots$, consistent with $-0.8140573(3)$ in [Table I](https://arxiv.org/pdf/hep-ph/0003028). Also $(4/3)(A-a)\simeq-12.6301$, as expected for the open-line QCD correction.
* At the Coulomb pole $z=\alpha+O(\alpha^3)$. The *discarded* odd term gives $N\pi(f_{11}+f_{21})=4.93480220054\ldots=P/2$ to the displayed accuracy. This matches the free part of the reduced Green function in [Eq. (4) of the virtual-annihilation analysis](https://arxiv.org/pdf/hep-ph/9905553). It already occurs in the binding calculation. The odd term on its own would miss Coulomb exchanges of every higher multiplicity.
* The hard $u$ term gives $D_{\rm ann,derivative}=-P G_{\rm ann}/4$. For the other one-loop graphs the virtual gauge boson starts and ends on the open line. Their common QCD color factor in the normalized rate is $C_F=4/3$. There is no single-gluon annihilation from a color singlet. Thus one divides the open-line result $68.913$ in [Eqs. (1), (3) and the diagram list](https://arxiv.org/pdf/1210.6337) by $4/3$ and **adds** (5). The same open-line convention is given in [Eq. (28)](https://arxiv.org/pdf/2010.11896). With $t=\ln(\mu/m)$ this gives $G(\mu)=G(m)+8t/3$. The singlet contributes no factorization logarithm at this order.

## 4. Why the even threshold coefficient is hard

Here is a direct subtraction proof for the absorptive projection in (5). It supplies a convergent integral prescription for the slope even in the absence of the form-factor tables. The concern is that integration over a soft final photon could generate an analytic term at exactly the same order as the derivative.

Write $\delta=1-s/(4m^2)=-u$, $\tau=\delta/(1-\delta)$, and $X_i=2k_i^0/\sqrt{s}$, with $0<X_i<1$ and $\sum X_i=2$. Choose any ordering in the box with chords $0,k_1,k_1+k_2,Q_{\rm tot}$. For Feynman parameters $a_0,a_1,a_2,a_3$ summing to one, the mass polynomial divided by $m^2$ is

$$
1-4(1-\delta)\big[a_0 a_3+(1-X_3)a_0 a_2+(1-X_1)a_1 a_3\big].
$$

Put $q=(1+r)/2$ and $(a_0,a_1,a_2,a_3)=(q(1-h),qh,(1-q)l,(1-q)(1-l))$. The measure is $(1-r^2)\,dr\,dh\,dl/8$. The denominator becomes $(1-\delta)(\tau+D)$, with

$$
\begin{split}
 i=X_1,\quad j=X_3,\quad g=ih+jl-(i+j-1)hl,\\
 D=r^2+(1-r^2)g,\qquad R=r^2+ih+jl .
\end{split} \tag{6}
$$

Here $r\in[-1,1]$, $h,l\in[0,1]$. Since $0\le i+j-1\le\min(i,j)$, we have $(ih+jl)/2\le g\le ih+jl$, $R/4\le D\le R$ and $|R-D|\le C R(r^2+h+l)$. For the lower bound use $g\le1$ from the original positive chord expression, hence $D\ge\max(r^2,g)$.

**Numerator bounds.** Shift the loop variable before tensor integration, using one common dimensional regulator for the UV cancellation. The box has rank at most four. After symmetric integration the only nonpolynomial kernels needed are $(\tau+D)^{-2},(\tau+D)^{-1},\log(\tau+D)$. A local term from the regulated rank-four part is harmless. Use the unreduced numerator to avoid artificial Gram poles. At fixed energy fractions all dot products are smooth in $\delta$. The massless three-body measure is constant times $s\,dX_1\,dX_3$ after orientation integration. Transverse polarization vectors can be taken of unit spatial norm independently of $\delta$.

Let $y=\min_i X_i$. In each tree ordering the propagators contain the energies of two distinct photons and angular factors $1\pm(\mathbf p/E_p)\cdot\hat{\mathbf k}$. At most one energy can be small. The S-wave angular average is analytic in $u$ for sufficiently small $|u|$, by the uniformly convergent geometric expansion of the angular factors and parity. Its derivative is $O(1/y)$. At $\delta=0$ the numerator adjacent to a soft external-leg photon cancels the $1/y$ pole. In a physical transverse basis $(\not p+m)\not\epsilon\,u(p)=2p\cdot\epsilon\,u(p)=0$ at rest, and the leftover $\not k$ supplies the energy. The positron end gives the same bound. Thus the coefficients at zero and their parameter derivatives are uniformly bounded, and their first $\tau$ derivatives are $O(1/y)$. The factors $j_1/(1+u)$ and $(1-\delta)^{-k}$ obey these bounds too. Only the projected tensor, without separate kinematically singular form-factor projectors, is used here.

**The subtraction.** Consider a term $F(\tau,r,h,l,X)/(\tau+D)^2$, with the parameter Jacobian included in $F$. Symmetrize in $r$ and put $F_*=F(0,0,0,0,X)$. Then $|F(0)-F_*|\le C(r^2+h+l)$. Suppress $dX_1\,dX_3$ and any bounded angular measure. On the extended domain $\mathcal E=\mathbb R\times[0,\infty)^2$ subtract, from the change since $\tau=0$, the model

$$
F_*\int_{\mathcal E}\big[(\tau+R)^{-2}-R^{-2}\big]\,dr\,dh\,dl
 =-\frac{2\pi F_*}{ij}\sqrt{\tau}. \tag{7}
$$

Indeed, with $U_1=ih,U_2=jl$ the density in $R$ is $4R^{3/2}/(3ij)$. Differentiating at positive $\tau$ gives $-\pi/(ij\sqrt\tau)$ by the elementary beta integral. There is **no linear term** in (7).

The derivative of the remainder at zero is the absolutely convergent integral

$$
\int_{\mathcal E}
 \left\{\mathbf{1}_{\mathcal B}\left[\frac{\partial_\tau F(0)}{D^2}
             -\frac{2F(0)}{D^3}\right]+\frac{2F_*}{R^3}\right\}dr\,dh\,dl ,
 \qquad \mathcal B=[-1,1]\times[0,1]^2 . \tag{8}
$$

Combine the last two singular terms before integrating. Inside $\mathcal B$, the difference of the denominator derivatives with coefficients frozen at $\tau=0$ is bounded by $C\min(1,R/y)R^{-3}$ by (6) and $r^2+h+l\le R/y$. The same bound holds for the tail outside $\mathcal B$ since there $R\ge y$. These bounds also work at positive $\tau$ with the derivatives evaluated there. The change of numerator divided by $\tau$ has majorant $C/(yD^2)$ after including its kernel.

To check integrability uniformly in the Dalitz variables, the first bound integrates to at most $C/(ij\sqrt y)$ by the model density. Also

$$
\int_{\mathcal B}D^{-2}\,dr\,dh\,dl\le C/\sqrt y .
$$

For the latter bound one of $i,j$ is at least $1/2$. Integrate its parameter first, then bound the $r$ integral by $\int_{\mathbb R} dr/(r^2+yh)=\pi/\sqrt{yh}$ with $h$ the remaining parameter. Since $ij\ge y/2$ and the slice of the triangle at minimum energy $y$ has length $O(y)$ near zero, both bounds give at worst $C\,dy/\sqrt y$. The lower powers and logarithm need only these same or weaker estimates. This proves the interchange underlying (8), including soft corners. The model coefficient itself is integrable as well.

**Matching implication.** In the threshold expansion the Taylor integral for the hard derivative carries the power divergence of the last kernel in (8). Its homogeneous subtraction integrated over the whole tangent domain is scaleless. Equivalently, continue the radial power in $\int_0^\infty R^{-3/2}\,dR$ by splitting at a common positive radius. The two continued parts cancel, with no pole at the target exponent. This gives precisely (8) for dimensional finite part. For example one can multiply the denominator powers by an analytic regulator, continuing the model with the same power, and remove it after combining the integrands. The strict half-power margins above allow small changes of exponents in the remainder. For the dimensional box the exponent $2$ becomes $2+\epsilon$ and the model power becomes $\tau^{1/2-\epsilon}$ with a coefficient regular at zero. No evanescent residue times a logarithmic IR pole survives. Thus the analytic term linear in $\delta$ equals the hard derivative. The only lower-order nonanalytic term is the potential contribution proportional to $\sqrt\tau$. Since $\sqrt\tau=z/2+O(z^3)$ and $\tau=z^2/4+O(z^4)$, it cannot change (5). This argument concerns the three-photon discontinuity. It does not presume analyticity of the whole uncut three-loop vertex.

## 5. Restoring the initial-state matrix element

### 5.1 Scattering and ultrasoft terms

Let $t=\ln(\mu/m)$ and $n=L+t$ (here $n$ is a logarithm, with principal quantum number fixed to one). Work with the spin-triplet Pauli current for which [Eqs. (3.44)–(3.45), (5.9)](https://arxiv.org/pdf/1312.4791) hold. Apply [Eqs. (C.20)–(C.22)](https://arxiv.org/pdf/2409.05960) to the **scattering** problem with $C_F=T_F=1,\ C_A=n_{\rm light}=0$, one massive flavor and no running below $m$. One-gluon annihilation vanishes for a color singlet, so the QED one-photon potential has to be supplied separately. Terms involving light flavors and non-Abelian static corrections disappear. Keep the heavy polarization term $C_F^2T_F$ with no light-flavor multiplier. The powers $(\alpha/4\pi)^k$ require division by $4^k$.

Writing $W_s=1+Px^2 f_2+Px^3(f_3+f_{\rm us})$, the substitutions give

$$
\begin{aligned}
 f_2&=\frac23 n+\frac{89}{72},\\
 f_3&=\frac76 n^2+\frac{29}{30}n+\frac13 tn+\frac1{12}t^2+
 \frac{29}{60}t-\frac{1639}{180}-\frac{109P}{864},\\
 f_{\rm us}&=-\frac83 L^2-\frac13t^2-\frac83 Lt+
 \left(\frac{16}9-8b\right)L+(3-6b)t+U .
\end{aligned} \tag{9}
$$

For example the rational constant in $f_3$ is
$-44/9-25/6+35/12+3/2-14/3+7/6-7/6+1/15+4/15-2/15$.
The last line follows from the finite part of [the ultrasoft calculation, Eq. (13)](https://arxiv.org/pdf/0706.2733), where the auxiliary $H_1=-1$. The numerical constant $U=18.8646(17)$ comes from [the QED calculation after Eq. (14)](https://arxiv.org/pdf/1402.0876), **not** the QCD table. The $Lt$ terms cancel in $f_3+f_{\rm us}$.

A normalization and scheme check is available independently of any orthopositronium decay calculation. Multiply $W_s$ by

$$
c_v\left[c_v-\frac{E_1}m(c_v+d_v/3)\right],\qquad
c_v=1-2x+c_2(t)x^2+c_3(t)x^3,\quad
d_v=1+(-4/3-8t)x,
$$

using [the current coefficients, Eqs. (3.33)–(3.36) and (3.45)](https://arxiv.org/pdf/1312.4791),

$$
\begin{split}
c_2(t)&=\frac{23}8-\frac Z2-\frac{79P}{36}+Pb+\frac{22}9-\frac{2P}9-\frac{Pt}3,\\
c_3(t)-c_3(0)&=\frac P{64}\left[-40t^2+(-72+192b-32/5)t\right].
\end{split} \tag{10}
$$

The factor includes the $1/s$ in the vector correlator. It must be removed when using its pole to obtain the Pauli matrix element. The product has no $t$ dependence and gives

$$
\begin{split}
r_2&=\frac{527}{36}+P(2L/3-235/72+2b)-Z,\\
r_3-2c_3(0)&=-\frac{383}{18}+2Z-\frac{109P^2}{864}
 +P[-3L^2/2+(7/90-8b)L-1019/180-4b+U].
\end{split}
$$

These are exactly [Eqs. (11) and (14) of the QED pole calculation](https://arxiv.org/pdf/1402.0876). No numerical three-loop vector matching coefficient is used.

### 5.2 One-photon contact and the reduced propagator

Use $G_C=(H_C-E)^{-1}$ at the origin. This sign convention gives a negative first-order correction to the wave function for a positive contact. From [Eqs. (4.53)–(4.54)](https://arxiv.org/pdf/1312.4791), remove the ultraviolet pole in the modified minimal subtraction convention. In units $m^2\alpha/(4\pi)$ the remaining expression is

$$
-\frac1{2\lambda}+\ln\frac{\mu}{\sqrt{-4mE}}+\frac12
             -\gamma_E-\psi(1-\lambda),\qquad
 \lambda=\frac{\alpha}{2\sqrt{-E/m}}.
$$

For $y=(E-E_1)/E_1$, $1/(1-\lambda)=2/y+3/2+O(y)$. One must subtract the ground-state pole in **energy**. Removing only the pole in $\lambda$ loses a finite term. Therefore

$$
\frac{2\pi\alpha}{m^2} G_C^{\rm red,ren}=x^2 J,\qquad
 J=\frac P2(n+3/2). \tag{11}
$$

The contact in units $2\pi\alpha/m^2$ has coefficient $1+h_1 x$ with $h_1=2c-p=-44/9$, $c=-2$ from one current and $p=8/9$ from the on-shell polarization. This sign uses the denominator $1+\Pi$ as in [Eqs. (8)–(10)](https://arxiv.org/pdf/1402.0876). The Pauli spin trace of the leading contact on a triplet current is $\operatorname{tr}(\sigma_i\sigma_j)=2\delta_{ij}$. No average-dependent $O(\epsilon)$ coefficient is needed for this insertion. Relativistic insertions in the reduced propagator and iterated contacts first cost two more powers. There is no order-$\alpha$ correction to the Coulomb potential with a massless charged loop. The real contact thus multiplies $W_s$ by $1-2Jx^2(1+h_1x)$ to the required accuracy. The two comes from the two external wave functions.

Combining (9)–(11) gives $W=1+w_2 x^2+w_3 x^3$ with

$$
\boxed{\begin{aligned}
 w_2/P&=-\tfrac13(L+t)-19/72,\\
 w_3/P&=-\tfrac32 L^2+(229/30-8b)L+U-319/180-109P/864\\
 &\quad+\tfrac54 t^2+(1681/180-6b)t .
\end{aligned}} \tag{12}
$$

At $t=0$ the cross term $A w_2$ accounts for $-A/3$ in $C$. Equation (3) gives the double logarithm $-3/2$ and $C=-A/3+229/30-8b=5.51702749\ldots$, in the sign convention of [Eq. (21)](https://arxiv.org/pdf/hep-ph/0004267). For $A$ I use [Eq. (23)](https://arxiv.org/pdf/0806.4927), converting the logarithm convention for $C$. This proves (1). The order-two relation gives $B-H_2(m)-B_5=P(-19/72-V/4)=10.52373555\ldots$.

As constraints on any future hard calculation, cancellation of $t$ in (3) requires

$$
\begin{aligned}
 H_2(\mu)-H_2(m)&=Pt/3,\\
 H_3(\mu)-H_3(m)&=P\big[(A/3+6b-1561/180)t-5t^2/4\big].
\end{aligned} \tag{13}
$$

The difference $120/180$ between the linear rational constants in (12) and (13) comes from the running of $G$. These equations fix the scale dependence under these subtractions. They cannot determine the integration constant $H_3(m)$.

## 6. A finite part of the remaining hard calculation

The following result uses a factorization of **renormalized subamplitudes** at $\mu=m$. It is useful since the production of a virtual photon depends on no Dalitz variable. In particular the interference of the two-loop *decay* box with the Born amplitude suffices for its product with the one-loop *production* vertex. No two-loop differential box is needed for that product.

### 6.1 Subamplitude convention

Use the real inner product of amplitudes given by the real part of the polarization-summed, spin-averaged phase-space integral, divided by the corresponding Born norm. Denote the direct Born amplitude by $T$, $\|T\|=1$. At leading velocity separate the hard amplitude as

$$
\mathcal M=N_d+\frac{C_v}{1+\Pi_h}\,\mathcal S,\qquad
 N_d=T+xN_1+\cdots,\qquad \mathcal S=x S+x^2 S_2+\cdots . \tag{14}
$$

Here the distinguished photon carries the **whole** annihilation momentum. Cutting that one line separates the external pair from all three final photons. $N_d$ excludes these separable diagrams. $\mathcal S$ is the amputated current-to-three-photon block with the tree production vertex and bare kinematic propagator included, excluding vacuum polarization on this distinguished line. The loop inside the box is corrected in $S_2$. $C_v$ is the one-photon-irreducible pair current and $1+\Pi_h$ is the hard inverse propagator factor. Current conservation removes longitudinal terms. The on-shell transverse blocks can be separated before angular or phase-space integration.

This convention subtracts the pair part of the photon correlator and of the photon-to-final-state block in the same local Green function as (11). One way to see the relative signs is to use a dimensionless pair propagator $g$ in the normalization of (11). A local pair propagation adds $C_v^2 g$ to the inverse propagator and $-C_v g N_d$ to the decay block. In fact

$$
N_d+\frac{C_v(\mathcal S-C_v gN_d)}{1+\Pi_h+C_v^2 g}
 =\frac{N_d(1+\Pi_h)+C_v\mathcal S}{1+\Pi_h+C_v^2g}.
$$

This is just repeated insertion of the repulsive contact. It holds for a change in the subtraction of the local pair propagator too. In using (14), first subtract pair terms on the two blocks and use the ordinary scattering-current subtraction on the external pair. The finite products below are defined **after** these subtractions. Other hard terms, including any conversion if matching with another evanescent convention, are left in the remainder. Individual products of raw, divergent three-loop graphs would not have this interpretation.

Use $C_v=1+cx+c_2(0)x^2+\cdots$ and $\Pi_h=p x+p_{2h} x^2+\cdots$. In the regular polarization at the bound-state pole the $x^2$ coefficient is $P L/2+p_{20}$, where [Eq. (12)](https://arxiv.org/pdf/1402.0876) gives

$$
p_{20}=\tfrac34+\tfrac P2(27/16-b/2)-21Z/8 .
$$

The soft term is $J$ from (11), with one leading current on each side and the vector correlator normalization $e^2/(2m^2)$. Therefore $p_{2h}=p_{20}-3P/4=-3.19039607\ldots$. Energy variations in the analytic hard one-loop polarization are $O(x^3)$ in the propagator and enter (14) too late.

For the corrected decay block put $H=2(T,S_2)$. The class **h** result is $h_0=9.00739(88)$ with a single logarithm, from [Fig. 21, Table XIII and Eq. (4.67)](https://www.icepp.s.u-tokyo.ac.jp/~asai/ETC/adkins_new.pdf). That class corrects the closed loop. The initial vertex is separately **f9** in Table XI, the line polarization is **i6** in Table XIV, and the one-loop squares are **j**. In particular f9 in rate units gives $c a$, consistent with [the explicit vertex calculation](https://arxiv.org/pdf/hep-ph/9706523). These assignments matter for extracting $S_2$. As a numerical check, in units $m\alpha^8/\pi^3$ multiply $ca$ and $-pa$ by $2(P-9)/9$. They round respectively to 0.314626 and 0.139834 as in f9 and i6.

The complete bound-state contribution for class h, including the free and multiple-exchange terms, is $h_0-P-PL$ by [Eqs. (4)–(6)](https://arxiv.org/pdf/hep-ph/9905553). In the present scheme its potential contribution is $-2J$ from the term $-C_v g N_d$ interfering with the tree. Subtracting it once gives

$$
H=h_0-P-PL+2J\big|_{t=0}=h_0+P/2=13.9421922\ldots . \tag{15}
$$

In particular one cannot use the physical finite number near $-0.8622$ as the hard box coefficient.

### 6.2 Extraction and bounds

Define $M=N_1+S$, $A=2(T,M)$, $a=2(T,S)$, $j=\|M\|^2$, $B_s=\|S\|^2$, $Y=2(M,S)$ and $X=2(N_1,S)=Y-2B_s$. Expand $C_v/(1+\Pi_h)=1+k_1x+k_2x^2+\cdots$. The hard rate coefficient with the prefactor set to one in (14), keeping all the other terms fixed, will be called $H_3^{\rm stripped}$. The change in the amplitude at orders two and three is $k_1 S$ and $k_1S_2+k_2S$. Hence

$$
\boxed{\begin{aligned}
 k_1&=c-p,\quad k_2=c_2(0)-cp+p^2-p_{2h},\\
 K=H_3-H_3^{\rm stripped}&= k_2 a+k_1(H+Y),\\
 K_{\rm VP}&=(p^2-p_{2h}-cp)a-p(H+Y).
\end{aligned}} \tag{16}
$$

$K_{\rm VP}$ changes only the inverse propagator factor from one to $1+\Pi_h$ while retaining $C_v$. It is **included** in $K$. The terms in $K_{\rm VP}$ beyond the previously isolated triple-loop-count term $p^2a-2pB_s$ thus include $-p_{2h}a$, $-pc a$, $-pH$ and $-p X$. There is no dependence on a three-loop number from the production vertex. Its product with $x S$ is fourth order.

The unknown $Y$ admits a tight inequality. Project both vectors orthogonally to the real Born direction. Positivity of the residual $2\times2$ Gram matrix gives the sharp bound using only these norms and first moments,

$$
\left|Y-\frac{A a}{2}\right|
 \le 2\sqrt{(j-A^2/4)(B_s-a^2/4)} . \tag{17}
$$

Equality would require collinear residuals, and both signs are achievable in the abstract real inner product space. This leaves a small interval because the leading box is nearly parallel to the Born amplitude. The argument remains valid for complex amplitudes.

Inputs are $j=28.860(2)$ after the Coulomb subtraction in [Eqs. (85)–(90)](https://arxiv.org/pdf/hep-ph/0506213) and $B_s=0.17021(10)$ in [Eq. (50)](https://arxiv.org/pdf/hep-ph/9706523). At one loop the photon-mass regulated threshold ladder has only the power binding singularity after summing the diagrams. Subtracting $\pi/\lambda$ in the amplitude leaves the same hard term as the method of regions, since the threshold Coulomb integral with the photon mass is homogeneous of degree $-1$ and has no order-one part. The quoted square is taken on this finite amplitude. The box has no such subtraction at order one.

The conditional intervals in §8 then yield

$$
\begin{aligned}
 3.97557 &< Y <4.39832,\qquad 3.63495 < X <4.05810,\\
 -20.992 &< K_{\rm VP} <-20.613,\qquad -47.668 < K <-46.441,\\
 -13.034 &< D_o-H_3^{\rm stripped}-D_5 <-11.747 .
\end{aligned} \tag{18}
$$

For a check insensitive to the precision assigned to the two squares, positivity alone gives the same sign for $K$ whenever $2\sqrt{(j-A^2/4)(B_s-a^2/4)} < H+Aa/2+k_2a/k_1$ with $k_1<0$. The inequality (17) can be used with future revised inputs without changing the subtraction.

**Consistency diagnostic.** With identical finite one-loop amplitude conventions, the pure open-line QCD square would give $(16/9)\|M-S\|^2=(16/9)(j+B_s-Y)$. Equation (17) puts this in $[43.786,44.546]$ with our bands. The coefficient 45.28 in the NLO amplitude square of [Eq. (9) of the 2026 quarkonium calculation](https://arxiv.org/pdf/2603.26199) is outside this range. I do not use that coefficient to fix $Y$. A common finite amplitude convention, including any Born-proportional imaginary phase, and the numerical integrations would have to be checked before identifying the two squares. This conditional test leaves the source of the discrepancy open. The $34.66334$ offset in (1) uses neither one-loop square nor $h_0$.

## 7. A separate check from the complex pole

There is also a way to report a part of the answer without the hard split of §6. Continue the one-photon-irreducible transverse polarization to the resonance sheet, and denote its pole by $E_*$. Locally write

$$
e^2\Pi_{\rm irr}(E)=-\frac{\mathcal R}{E-E_*}
             +\mathcal P+O(E-E_*),\qquad
 \mathcal R_{\rm LO}=m\alpha^4/4 .
$$

Use **energy** as the pole coordinate. These are the dimensional residue and the regular part in the convention of [Eqs. (6)–(10)](https://arxiv.org/pdf/1402.0876). Give each joining single photon in the Dyson series a formal weight $\eta$. Multiplication of the inverse-propagator equation $1+\eta e^2\Pi_{\rm irr}=0$ by $E-E_*$ yields exactly

$$
E(\eta)-E_*=\eta\mathcal R-\eta^2\mathcal R\mathcal P+O(\eta^3).
$$

Terms with a derivative of the regular part cannot enter this identity at order $\eta^2$. The coefficients are gauge invariant since the current correlator is transverse and the photon-reducible terms can be removed recursively using products of the same correlator.

Consider specifically the contribution of $-\operatorname{Im}\mathcal R\,\operatorname{Re}\mathcal P$ in the quadratic pole shift. The coefficient of $\eta$ in the width is $I=-2\operatorname{Im}\mathcal R/\Gamma_0$. Counting one joining photon gives

$$
I=a x + x^2(h_0-P-PL+ca+X)+\cdots.
$$

At order two these are the corrected closed loop including its potential region, the production vertex, and the interference of the annihilation box with the direct one-loop amplitude. Equivalently, expand (14) with $\eta\mathcal S$ and $\eta\Pi_h$, and use an $\eta$ on the leading one-photon contact in (11). The linear part of the square is $X$, and $H-2J=h_0-P-PL$. This excludes both the line insertion and the square of the box, each of which carries two joining photons. Since $\operatorname{Re}\mathcal P=p x+(p_{20}+PL/2)x^2+\cdots$, the indicated term contributes

$$
\boxed{D_{\mathcal R_I\mathcal P_R}=-a p_{20}-p(h_0-P+ca+X)
  \ \in\ [-0.861,-0.482]\quad\text{under §8}.} \tag{19}
$$

The associated single-log coefficient is $p-a/2$ in the card's units. The other product $-\operatorname{Re}\mathcal R\,\operatorname{Im}\mathcal P$ contains, among other things, the interference of the leading and corrected boxes. It is **not** fixed by (19). The product in (19) is a part of the pole expansion with no factorization scale. Some of it is already in $W$ and some in $H_3$. Do not add it to (1) or (18).

For comparison, the highest power of the joining-photon marker at relative order three has coefficient $p^2 a-2pB_s$ from the square of (14). Two contact insertions start at relative order four, and one contact can give at most $\eta^2$ through order three. This reproduces the overlapping combination reported in [Physics Commons issue 12999](https://github.com/OpenRSI-Foundation/physics-commons/issues/12999). The joining-photon and closed-loop counts can differ in general.

## 8. Verification and limits

For a further check, the combination $r_2+4p+p^2-p_{20}-PL/2$ reduces to $1477/81+P(L/6-1183/288+9b/4)+13Z/8$, the two-loop hyperfine result in [Eq. (13)](https://arxiv.org/pdf/1402.0876). It tests the signs of both terms used to extract $p_{2h}$.

The standalone verifier carries out the polynomial equalities over the rationals, including both routes to the residue, the scale constraints and the Gram determinant. It checks the denominator parametrization, spin and derivative projections, the Sachs form of the spin projection, radial powers and normalization in (7). It also checks the file labels of §3.3 at $s=0$: the pinned `veF1` constant must vanish, and the pinned `veF2` constant must lie within $10^{-12}$ of the Laporta–Remiddi closed form. The analytic estimates, the unitarity and matching arguments and the external field-theory results are human proof steps. It does not solve multiloop integrals, verify numerical master integrals, or compute the ultrasoft constant from first principles.

Numerical bounds use rational outward rounding, Machin's formula with alternating remainders for $\pi$, a geometric tail for $2\operatorname{atanh}(1/3)$, and the Euler transforms of $\eta(3)=3\zeta(3)/4$ and $\eta(5)=15\zeta(5)/16$. The $k$th alternating forward difference of $1/(n+1)^s$ at zero is $\int_0^1(1-z)^k(-\ln z)^{s-1}\,dz/(s-1)!$ in $[0,1]$, so the omitted transformed tail after $N$ differences is at most $2^{-N}$. For $\operatorname{Li}_4(1/2)=\sum_n 2^{-n}n^{-4}$ the tail after $N$ terms is below $2^{-N}(N+1)^{-4}$. The square root uses integer bounds. No floating-point quadrature enters the enclosures.

The first numerical pass uses the displayed central values and retains the unknown angle in (17). The second propagates the following independent input boxes, without probabilistic claims.

| Quantity | Center | Half-width and basis |
|---|---:|---|
| $A$ | −10.286614808628262240150169210991 | $10^{-30}$, displayed precision of [Eq. (23)](https://arxiv.org/pdf/0806.4927) |
| Each $f_{ij}$ | §3.3 | $2\cdot10^{-8}$, sensitivity allowance chosen here |
| $G_{\rm QCD}$ | 68.913 | 0.007, rounded from the reported relative accuracy $10^{-4}$ |
| $U$ | 18.8646 | 0.0017, quoted uncertainty |
| $h_0$ | 9.00739 | 0.00088, quoted uncertainty |
| $j$ | 28.860 | 0.002, quoted uncertainty |
| $B_s$ | 0.17021 | 0.00010, quoted uncertainty |

The form-factor allowance is an explicit hypothesis about individual coefficients. Published precision diagnostics for values of form factors, including pole cancellations described in [§6.1](https://arxiv.org/pdf/2207.00027), do not certify their series coefficients. Nor are the other quoted uncertainties rigorous error bounds. The small interval widths for arithmetic at central inputs should not be read as physical accuracy. Eighteen mutations alter the denominator, the half-power subtraction, the spin or momentum factors, a scale or massive-loop coefficient, pole subtraction, Dyson sign, interference multiplicity, or numerical inputs. Two of them restore the error of the first version: one swaps the file labels, and one swaps only the threshold rows. Each mutation is run through the affected checks and must fail.

The remaining $H_3^{\rm stripped}$ requires the uncomputed hard three-photon matching, including direct three-loop diagrams, the higher corrected decay block, and the remaining one-loop by two-loop interferences. The first radiative correction to $5\gamma$ must still be calculated. The older [cutoff binding analysis](https://arxiv.org/pdf/hep-ph/0003277) and the known [logarithms](https://arxiv.org/pdf/hep-ph/0004267) do not supply these constants. No extrapolation from the size of the known terms is used here.
