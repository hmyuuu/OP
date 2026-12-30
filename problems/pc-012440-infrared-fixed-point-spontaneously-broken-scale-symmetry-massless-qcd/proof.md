# A scalar susceptibility constraint and a Euclidean trace test for a QCD dilaton

**PC-12440 · Partial Result**

## 1. Result and scope

Consider $SU(3)$ gauge theory with three massless fundamental quarks. Approach it at zero temperature and density through equal positive renormalized masses $m$, at fixed renormalization scale and fixed renormalized gauge coupling there. Take infinite volume before the chiral limit. Write

$$
 S=\bar u u+\bar d d+\bar s s,\qquad
 \Sigma(m)=-\langle S\rangle_m,\qquad \Theta=T^\mu{}_\mu .
$$

The normalization of $S$ is conjugate to the **common** mass. In particular $\Sigma$ is the sum over the three flavours. Vacuum pieces are removed from two-point functions. The singlet correlator includes quark-line disconnected graphs.

Here are two conditional results. The precise inputs are given below.

1. If $\Sigma(0+)$ is finite and the hard subtraction terms in the susceptibility are integrable in $m$, a nonvanishing amount of scalar spectral weight cannot persist at invariant mass squared $s\le C m$ for all small $m$. In particular the simultaneous one-particle, mass-term-saturated dilaton relations in §4 would give **at least $\Sigma(0+)\log 2$** in a positive susceptibility integral over $[a,2a]$ whose limit must be zero. There is also a real-spectrum version for a continuum.
2. With additional regularity only at **fixed positive** Euclidean momenta, a mixed massless stress-tensor–scalar residue can be recovered from a difference of limits of the trace with **any bounded multiple of $mS$ removed**. A five-momentum formula and a six-momentum lower bound on a positive integral of the residual trace spectrum are in §§5–7. No extrapolation of a resonance to a first-sheet pole is needed.

The first claim constrains the mass deformation of the putative phase. The second gives an independent test of a massless state even if it evades that constraint. Neither establishes the existence or absence of a zero of a QCD beta function.

## 2. Assumptions and conventions

These are hypotheses on continuum correlators. No constructive existence theorem for four-dimensional QCD is used.

**S1. Source response.** For $0<m\le m_*$, $\Sigma$ is locally absolutely continuous with finite limit $\Sigma_0$ at zero. The physically relevant case has $\Sigma_0>0$. Let $\Pi_{XY,m}(z)$ denote the Euclidean connected two-point function at $z=Q^2$, with the sign for which a scalar of residue $g^2$ contributes $g^2/(s+z)$. Assume

$$
 \Pi_{SS,m}(0)=\Sigma'(m)+b(m)
 \quad\text{a.e.}
$$

For one fixed $H>0$ of dimension mass squared assume

$$
 B(m)=b(m)-3\Pi_{SS,m}(H)+3\Pi_{SS,m}(2H)-\Pi_{SS,m}(3H)
 \ \in L^1(0,m_*).
 \tag{1}
$$

For example bounded hard correlators and an integrable contact term suffice. This is a genuine chiral regularity input. Finiteness at each $m>0$ alone would not imply (1).

The sign follows at a regulator with action $I_0+m\int S$ by differentiating the normalized expectation. Differentiating the weight gives $-\int\langle S(x)S(0)\rangle_c\,d^4x$ in $\partial_m\langle S\rangle$. Explicit source derivatives of the insertion and contact prescriptions are accounted for in $b$. We require the displayed response after taking the limits. Moving a local polynomial of degree at most two in $z$ into $\Pi_{SS}$ shifts $b$ by its constant term and leaves $B$ unchanged. Varying an additional coupling along the mass path would generally change the response.

**S2. Spectral input.** Assume the positive Källén–Lehmann representation in the following subtracted form. Let $d\rho_m=d\rho_{SS,m}\ge0$ on $s\ge0$. A linear combination of correlators annihilating polynomials in $z$ of degree $\le 2$ is the integral against this measure of the same combination of $1/(s+z)$, whenever used below. In particular this holds with the zero node in (2) at $m>0$, with finite result. This assumes the requisite UV subtractions and existence of the zero-momentum response. There is no zero-node assumption at $m=0$. All functions integrated over $m$ are assumed measurable.

For clarity, this rule follows, for instance, from a dispersion relation subtracted three times at $z_*>0$. In the integral subtract the Taylor polynomial of $1/(s+z)$ through degree two in $z-z_*$. The remainder is $-(z-z_*)^3/[(s+z_*)^3(s+z)]$. The polynomial terms cancel in the combination. We never apply a positivity inequality to a renormalized susceptibility with its contact terms still present.

S1–S2 suffice for Theorem 1. The applications in §4 specify additional state hypotheses. The matrix spectral hypotheses for the second result will be specified in §5. Standard results of analysis used below are the fundamental theorem for absolutely continuous functions, monotone and dominated convergence, Tonelli's theorem for nonnegative integrands, and Cauchy–Schwarz. All field-theoretic inputs including the optional soft relations are explicit assumptions.

## 3. A finite mass integral and its consequences

Define

$$
 h(s)=\prod_{j=1}^3\frac{jH}{s+jH},\qquad
 D(m)=\Pi_{SS,m}(0)-3\Pi_{SS,m}(H)+3\Pi_{SS,m}(2H)-\Pi_{SS,m}(3H).
$$

The coefficients annihilate $1,z,z^2$. Putting the four fractions over a common denominator gives

$$
 D(m)=\int_{[0,\infty)}\frac{h(s)}{s}\,d\rho_m(s)
      =\Sigma'(m)+B(m)\ge0.
 \tag{2}
$$

Finiteness excludes a scalar atom at zero for positive $m$ wherever (2) holds. Integrating from $\epsilon$ to $b_1\le m_*$ and then letting $\epsilon\downarrow0$ gives

$$
 \int_0^{b_1}D(m)\,dm=\Sigma(b_1)-\Sigma_0+\int_0^{b_1}B(m)\,dm<\infty.
$$

In particular, for $0<2a\le m_*$,

$$
 I(a):=\int_a^{2a}D(m)\,dm
 =\Sigma(2a)-\Sigma(a)+\int_a^{2a} B(m)\,dm\longrightarrow0.
 \tag{3}
$$

This involves no differentiation of an asymptotic expansion of the condensate.

**Theorem 1 (spectral concentration).** For any measurable $r(m)>0$,

$$
 \int_0^{m_*}\frac{h(r(m))}{r(m)}\,
       \rho_m([0,r(m)])\,dm\ \le\ \int_0^{m_*}D(m)\,dm .
 \tag{4}
$$

Indeed $h(s)/s$ decreases on $s>0$. Thus if $r(m)\to0$ and $\int_{0+}dm/r(m)=\infty$, a positive lower bound on this weight for almost every sufficiently small $m$ is impossible. This includes $r=Cm$ and even $r=Cm\log(m_*/m)$ near zero, with $C$ of dimension mass. For a quantitative statement put $\langle f\rangle_a=a^{-1}\int_a^{2a} f(m)\,dm$. Then

$$
 \left\langle \rho_m([0,Cm])\right\rangle_a
 \le \frac{2 C}{h(2Ca)} I(a).
 \tag{5}
$$

The exceptional masses where the weight exceeds any fixed positive threshold have finite $dm/m$ measure near zero by (4). There is no assertion of pointwise convergence on arbitrary mass sequences.

This treats all positive scalar strength together. A two-Goldstone continuum cannot cancel positive weight elsewhere. For comparison, a bounded spectral density up to fixed $s_0$ starting at $c m$ contributes at most a constant times $\log(s_0/(cm))$ to (2), integrable at zero. The familiar [one-loop scalar susceptibility in the pion theory](https://arxiv.org/abs/hep-ph/9511471) has a logarithmic singularity at zero temperature. We do not import that expansion into a theory with an extra light scalar.

## 4. Application to a specific dilaton prediction

Use Minkowski metric $(+---)$ and define the scalar-state convention

$$
 \langle 0|T_{\mu\nu}|D(p)\rangle
   =\tfrac13(\eta_{\mu\nu}s_D-p_\mu p_\nu) F_D,\qquad
 g_D=\langle0|S|D(p)\rangle,\qquad s_D=M_D^2 .
$$

The trace amplitude is $s_D F_D$. We test the following hypotheses, with all relative errors tending to zero along the **same** mass path.

$$
 s_D\longrightarrow0,\qquad
 s_D |F_D|^2=4m\Sigma_0(1+o(1)),\qquad
 s_D F_D=2m g_D(1+o(1)).
 \tag{6}
$$

These are the one-particle interpretation of the dilaton mass formula and saturation of the vacuum-to-dilaton trace by $(1+\gamma_*)mS$ at $\gamma_*=1$ in [arXiv:2312.13761, Eqs. (5.9), (5.11)–(5.12)](https://arxiv.org/pdf/2312.13761). The factor of three from the per-flavour condensate is already in $\Sigma_0$. We test the conjunction without assuming the validity of a double-soft theorem. In particular the forward trace condition in Eq. (1.1) of that work does not by itself imply (6).

For a stable, relativistically normalized state, take $|g_D|^2\delta_{s_D}$ as its contribution to $d\rho_m$. Direct elimination gives

$$
 \frac{m|g_D|^2}{s_D}=\frac{s_D|F_D|^2}{4m}(1+o(1))
 \longrightarrow\Sigma_0 .
$$

By (2), $\liminf_{m\downarrow0}mD(m)\ge\Sigma_0$ up to null sets, since $h(s_D)\to1$. Integrating the eventual lower bound $(\Sigma_0-\epsilon)/m$ yields

$$
 \liminf_{a\downarrow0} I(a)\ge\Sigma_0\log 2>0,
$$

contradicting (3). No separate nonzero limit of $F_D$ was needed. A uniform positive fraction of the same inverse spectral moment in a continuum shrinking to zero also suffices, directly by (2). A pole on an unphysical sheet by itself gives no such lower bound. If instead $\liminf_{m\downarrow0}|g_D|>0$ and $s_D=O(m)$ are postulated, (4) suffices without trace saturation.

This distinguishes the tested prediction from an effective theory with an independent breaking term, as in [arXiv:1306.4445, Eq. (33)](https://arxiv.org/pdf/1306.4445), or a massive chiral-limit scalar. Changing an effective potential parameter with $m$ to keep a chosen vacuum stationary requires checking which insertion differentiates that family. Equations (2) and (6) must refer to the same mass-conjugate operator for the contradiction to apply.

### An inclusive version for unstable states

Assume also spectral positivity for the pair $(S,\Theta)$ as in (8) below. On any measurable region $E_m\subset(0,r(m)]$, $r(m)\to0$, define finite moments

$$
 B_{\Theta S}(m)=\int_{E_m}\frac{d\rho_{\Theta S,m}}{s},\qquad
 B_{\Theta\Theta}(m)=\int_{E_m}\frac{d\rho_{\Theta\Theta,m}}{s}.
$$

No shape or width condition is imposed on the spectrum in this region. The inclusive analogue of the excluded prediction is

$$
 \liminf_{m\downarrow0}|B_{\Theta S}(m)|\ge 2\Sigma_0,\qquad
 \limsup_{m\downarrow0} B_{\Theta\Theta}(m)/m\le 4\Sigma_0 .
$$

Indeed a single atom obeying (6) alone in $E_m$ gives $B_{\Theta S}=F_Dg_D^*$ and $B_{\Theta\Theta}=s_D|F_D|^2$, attaining both limiting values. In general, spectral Cauchy–Schwarz and (2) give

$$
 h(r(m))|B_{\Theta S}(m)|^2
 \le h(r(m))B_{\Theta\Theta}(m)\int_{E_m}\frac{d\rho_m}{s}
 \le B_{\Theta\Theta}(m)D(m).
$$

Thus the two inclusive bounds reproduce $\liminf m D(m)\ge\Sigma_0$ and the same contradiction, even if the entire spectrum for every $m>0$ is continuous. More generally, any strictly positive first lower bound and finite second upper bound are incompatible. The bounds concern integrals of physical spectral functions. They cannot be inferred solely from the position and residue of a complex pole.

### A constraint on the forward trace without (6)

Suppose a stable scalar persists for all small positive $m$ with $\liminf |g_D|>0$, $s_D>0$ locally absolutely continuous and $s_D\to0$. Then (2) implies $\int_{0+} dm/s_D(m)<\infty$, since $h(s_D)|g_D|^2$ is bounded below. For example, if the pion satisfies $M_\pi^2=O(m)$, such a state cannot stay below the two-pion threshold $s_D\le4M_\pi^2$ throughout a neighbourhood of zero.

Assume additionally the vacuum-subtracted forward identities at zero momentum transfer

$$
 \langle D|\Theta|D\rangle=2s_D,\qquad
 \langle D|S|D\rangle=\frac{ds_D}{dm}.
$$

These are the translation normalization and Feynman–Hellmann inputs. We assume exact identities for the stable scalar. For the analogous leading-order pion calculation and state normalization see [arXiv:2306.06752, §2.3](https://arxiv.org/pdf/2306.06752). At rest, the energy derivative is the local scalar matrix element divided by $2M_D$, explaining the derivative of the squared mass. The identities are needed only a.e. in mass. We use no continuation to unstable states.

Fix a small $m_0>0$. With $m=m_0e^{-x}$ define the fraction left over after subtracting the proposed $2mS$ term,

$$
 \delta(x)=\frac{\langle D|\Theta-2mS|D\rangle}{2s_D}
 =1-\frac{m s_D'(m)}{s_D(m)},\qquad
 J_D(x)=\int_0^x\delta(v)\,dv .
$$

The logarithmic derivative with respect to $x$ of $s_D(m)/m$ is $\delta(x)$. Consequently

$$
 \int_0^{m_0}\frac{dm}{s_D(m)}
 =\frac{m_0}{s_D(m_0)}\int_0^\infty e^{-J_D(x)}\,dx<\infty .
 \tag{6a}
$$

In particular $J_D(x)-\log(1+x)$ must be unbounded above. Eventual $\delta(x)\le 1/(1+x)$ is impossible, since it gives an upper bound $\log(1+x)+\mathrm{const}$ on $J_D$. This excludes even power-suppressed fractional corrections to forward $2mS$ saturation. Mere $\delta\to0$ is inconclusive. For $s_D(m)=C m(1+x)^p$ one has $\delta=p/(1+x)$ and (6a) holds exactly for $p>1$. This last calculation establishes the threshold for the integrability test alone.

## 5. The missing information in the trace

**T1. Matrix spectral assumption.** Include $m=0$ in the positive-momentum spectral representations, in the vacuum selected by the positive mass path. Use the conserved symmetric stress tensor with a fixed choice of improvement. On the positive-energy mass shell let the mixed tensor–scalar measure be

$$
 d\rho_{T_{\mu\nu}S,m}(p)=
 \tfrac13(\eta_{\mu\nu}s-p_\mu p_\nu)d\nu_m(s),
 \qquad d\rho_{\Theta S,m}=s\,d\nu_m .
 \tag{7}
$$

The measures use the scalar propagator normalization of S2. In particular the on-shell factor at fixed spatial momentum $\mathbf k$ in Euclidean time is $e^{-E L}/(2E)$ with $E=\sqrt{|\mathbf k|^2+s}$. We assume the ordinary Lorentz-covariant spectral representation, with no connected distribution supported solely at four-momentum zero. In this representation the two tensor structures are $\eta_{\mu\nu}$ and $p_\mu p_\nu$. Conservation fixes their relative coefficient as in (7), also allowing a $p_\mu p_\nu$ term on the nonzero light cone. The coefficient of this last term would be lost on tracing.

For a fixed $k=|\mathbf k|>0$ project onto $U=-3T_{00}/k^2$ at that momentum, using the Minkowski energy density in the spectral representation. Since $p_0^2=k^2+s$, the $US$ measure is exactly $d\nu_m$. Write $d\tau_{m,k}$ for the $UU$ measure. Assume the positive matrix measures

$$
 \begin{pmatrix}d\rho_m&d\nu_m^*\\d\nu_m&d\tau_{m,k}\end{pmatrix}
 \succeq0
 \quad\text{and the corresponding positivity for }(S,\Theta).
 \tag{8}
$$

This is the spectral sum of outer products of amplitudes. Spin-two weight in $d\tau$ need not be separated. The complex conjugation convention is $d\rho_{XY}\sim\langle0|X|n\rangle\langle n|Y|0\rangle$. For example, (8) implies
$|\int f\bar g\,d\nu_m|^2\le\int |f|^2 d\tau_{m,k}\int |g|^2d\rho_m$
by positivity of the integrated quadratic form, first for simple functions and then by approximation. Assume S2's subtracted dispersion rule for the additional correlators used here at positive nodes, with finite moments as used below. For $U$ at fixed $k$ use $z=Q_4^2+k^2$ and the continuation of the energy-density insertion with the above sign.

**T2. Fixed positive probes.** For $0<t<H$ set

$$
 W_t(s)=h(s)\frac{t}{s+t},\qquad
 P_m(t)=\int W_t\,d\rho_m,\qquad R_m(t)=\int W_t\,d\nu_m .
$$

For each such fixed $t$ assume $P_m(t)\to P_0(t)$ and $R_m(t)\to R_0(t)$ as $m\downarrow0$, and a finite bound

$$
 \int W_t\,d\tau_{m,k}\le K_t
 \quad (k^2=t/2,\ m=0\text{ and all sufficiently small }m).
 \tag{9}
$$

Indeed each of these three moments uses just the nodes $t,H,2H,3H$ by §7. For the fixed-$k$ correlators the Euclidean frequencies are real at all four nodes. No uniformity in $t$ or convergence at a momentum following the mass is assumed.

The desired massless residues are

$$
 Z=\rho_0(\{0\}),\qquad R=\nu_0(\{0\}).
$$

For one massless dilaton with amplitudes $g_0,F_0$ and no other scalar atom these are $|g_0|^2,F_0g_0^*$, respectively. For multiple states they are the corresponding sums. In all cases $R\ne0$ implies $Z>0$ by (8). Dominated convergence gives

$$
 \lim_{t\downarrow0}(P_0(t),R_0(t))=(Z,R).
 \tag{10}
$$

For domination use $W_{t_0}$ at one fixed larger $t_0$ and (8)–(9), which also give $\int W_{t_0}|d\nu_0|<\infty$ by inserting a phase of modulus one that turns $d\nu_0$ into its total variation. This includes arbitrarily soft continuous spectra. An independent position-space interpretation at any one $k$ from (9) is

$$
 \lim_{L\to\infty}2k e^{kL}
 \big(C_{SS,0}(L,\mathbf k), C_{US,0}(L,\mathbf k)\big)=(Z,R),
 \tag{11}
$$

where $C$ is the spatial Fourier transform at positive Euclidean time separation $L$. The multiplier $k e^{-(E-k)L}/E$ tends to the indicator of $s=0$ and for $L\ge L_0>0$ is bounded by a constant times $W_{t_0}$ with $t_0=2k^2<H$. This proves (11) without a spectral gap above the Goldstones.

## 6. Recovering the residue with the explicit mass term removed

Let $A_m=\Theta-y(m)mS$ for any measurable real coefficient with $|y(m)|\le Y$. For the trace decomposition at a fixed scale one may choose the coefficient of the explicit mass term, if bounded. We use the word *residual* for $A_m$ without assuming that its matrix elements inherit a small beta-function factor. Define, for $0<u<t<H$,

$$
 X_m(u,t)=\int W_t\frac{s}{s+u}\,d\rho_m,\qquad
 L_m(u,t)=\int\frac{W_t}{s+u}\,d\rho_{A_m S,m}.
 \tag{12}
$$

Here $u,t,H$ have units of squared mass. Averages below keep $u$ fixed across each mass interval.

**Theorem 2 (two orders of limits).** Assume S1–S2 and T1–T2. For any $0<u_a\le c a$ with fixed $c>0$ of dimension mass, write $V_m=(X_m,L_m)$. At every fixed $0<t<H$,

$$
 \begin{aligned}
 \lim_{a\downarrow0}\langle V_m(u_a,t)\rangle_a
   &=(P_0(t),R_0(t)),\\
 \lim_{u\downarrow0}\lim_{m\downarrow0} V_m(u,t)
   &=(P_0(t)-Z,R_0(t)-R).
 \end{aligned}
 \tag{13}
$$

Thus **subtracting the second line from the first gives $(Z,R)$ at any such $t$**. Alternatively take $t\downarrow0$ in the first line alone. No $m=0$ trace insertion sees the mixed atom directly, since $s\,\delta_0=0$.

*Proof.* Set $u=u_a$. The following estimates quantify the error relative to the fixed probes at the same mass.

$$
 \begin{aligned}
 0\le P_m(t)-X_m(u,t)&\le u D(m),\\
 |L_m(u,t)-R_m(t)|&\le
 \sqrt{K_t\,uD(m)/4}+Y m D(m).
 \end{aligned}
 \tag{14}
$$

The first integrand difference has factor $u/(s+u)\le u/s$ on $s>0$ and $W_t\le h$. By (7), the second difference equals

$$
 -\int W_t\frac{u}{s+u}\,d\nu_m
 - y(m)m\int\frac{W_t}{s+u}\,d\rho_m .
$$

Use (8) on the first term, assigning the squared factor $u^2/(s+u)^2\le u/(4s)$ to the $SS$ measure. The inequality follows from $(s-u)^2\ge0$. Bound the second term directly by (2). Averaging and using Cauchy–Schwarz in $m$ bounds the two errors by

$$
 c I(a),\qquad
 \sqrt{K_t c I(a)/4}+2Y I(a),
 \tag{15}
$$

respectively. Both vanish by (3). T2 then gives the first line of (13). Even an integrable susceptibility can have narrow spikes. The average avoids a pointwise assumption on $mD(m)$.

For the second line, use

$$
 W_t(s)\frac{s}{s+u}=\frac{t}{t-u}\big(W_t(s)-W_u(s)\big).
 \tag{16}
$$

At fixed $u$ the explicit mass correction is bounded by $Y m P_m(t)/u\to0$. T2 and (16) therefore give the fixed-$u$ limit

$$
 \frac{t}{t-u}\big(P_0(t)-P_0(u), R_0(t)-R_0(u)\big).
$$

Equation (10) finishes the proof.

**A required size of the residual trace.** For $2u<t$ define the positive quantity

$$
 N_m(u,t)=\int\frac{W_t}{(s+u)(s+2u)}\,d\rho_{A_m A_m,m}.
 \tag{17}
$$

For $Z>0$,

$$
 \liminf_{t\downarrow0}\liminf_{a\downarrow0}
    \langle N_m(u_a,t)\rangle_a\ \ge\ \frac{|R|^2}{Z}.
 \tag{18}
$$

If the nonnegative average of $N_m$ is infinite the lower bound at that interval is automatic. Otherwise Cauchy–Schwarz for $(A_m,S)$ across the spectrum and the mass interval gives

$$
 |\langle L_m\rangle_a|^2 \le
 \langle N_m\rangle_a\,
 \left\langle\int W_t\,\frac{s+2u}{s+u}\,d\rho_m\right\rangle_a
 =\langle N_m\rangle_a\langle 2P_m(t)-X_m\rangle_a .
$$

By (13) the last factor tends to $P_0(t)\ge Z$ and the left side tends to $|R_0(t)|^2$. Now apply (10). For one massless scalar with $g_0\ne0$, the right side of (18) equals $|F_0|^2$. In particular, if the soft prediction $|R|=2\Sigma_0$ is imposed, (18) requires at least $4\Sigma_0^2/Z$. This bound is on a weighted integral in a specified order of limits. A small unweighted trace at zero transfer does not establish smallness of (17).

A useful sufficient condition for exclusion of a nonzero $R$ follows directly. Suppose the measures $(s+u_a)^{-1}(s+2u_a)^{-1}d\rho_{A_m A_m,m}$ averaged over $[a,2a]$ have uniformly vanishing mass near $s=0$ as the interval in $s$ shrinks, and bounded $W_{t_0}$ moment for some fixed $t_0$. Split (17) at $\epsilon>0$. Below $\epsilon$ use $W_t\le1$. Above it, $W_t/W_{t_0}\le t(1/t_0+1/\epsilon)$. Sending $a$ to zero, then $t$ to zero, then $\epsilon$ to zero gives zero on the left of (18). This rules out $R\ne0$ even without a mass law. For example a uniform density bound $d\rho_{A_m A_m,m}/ds\le C' s^{1+\delta}$ near zero with $\delta>0$ and no singular part there suffices for the small-interval condition. A bound of this kind **only at $m=0$** does not suffice.

## 7. Evaluation using only Euclidean two-point functions

No inversion for a spectral density is necessary. For distinct nodes $z_i$ and a polynomial $p$ the prescription is

$$
 \sum_i\frac{p(-z_i)}{\prod_{j\ne i}(z_j-z_i)}\,\Pi_{XY,m}(z_i)
 =\int\frac{p(s)}{\prod_i(s+z_i)}\,d\rho_{XY,m}(s).
 \tag{19}
$$

In every row below $\deg p\le n-4$ for $n$ nodes. To prove (19), first replace the correlator by $1/(s+z_i)$ and multiply by the common denominator. The resulting polynomials of degree at most $n-1$ agree at the $n$ points $-z_i$, proving equality. Expanding at $s=\infty$, the coefficients of $s^{-1},s^{-2},s^{-3}$ vanish on the right, so the weights on the left annihilate all contacts through quadratic degree. Now use the subtracted dispersion rule.

Put $J=(H,2H,3H)$ and $b_H=6H^3$. Each row lists the whole numerator, including normalization.

| Quantity | Correlator | Nodes | $p(s)$ |
|---|---|---|---|
| $D$ | $SS$ | $0,J$ | $b_H$ |
| $P_m(t),R_m(t),\int W_t\,d\tau_{m,k}$ | $SS,US,UU$ respectively | $t,J$ | $b_H t$ |
| $X_m(u,t)$ | $SS$ | $u,t,J$ | $b_H t s$ |
| $L_m(u,t)$ | $A_m S$ | $u,t,J$ | $b_H t$ |
| $N_m(u,t)$ | $A_m A_m$ | $u,2u,t,J$ | $b_H t$ |

Thus (13) can use just scalar and residual-trace correlators at five positive virtualities per measurement. Equation (11) gives a separate check with the energy density. The only zero node in the table occurs in the proof's susceptibility bound. A finite-volume or discretized implementation would need its own continuum, volume, mass-integration and statistical errors, especially for differences of nearby samples. The formulas here are continuum statements.

## 8. Sharpness and limits of the inference

Here are explicit spectral families, in fixed reference units, to test what follows from the assumptions. They are examples of two-point data and a source response, with no claim of a QCD realization.

Let $g,F$ be positive constants. Draw $r\in[1,2]$ with probability measure $d\lambda=(2r/3)dr$ and set $s=r\ell(m)$ for $m>0$. Use the pushforward of $d\lambda$ with amplitude vector

$$
 (S,U,\Theta,A_m)=(g,F,sF,sF-y(m)m g)
$$

to form all spectral outer products. The tensor amplitude is the conserved one in §4 at each $s$. At $m=0$ collapse the measure to $s=0$ with the same amplitudes evaluated there. Take unsubtracted propagator integrals at positive nodes and also at the zero node for $m>0$. Set

$$
 \Sigma(m)=\Sigma_0+\frac{2g^2}{3}\int_0^m\frac{dx}{\ell(x)} .
 \tag{20}
$$

Indeed $\int d\lambda/r=2/3$, so $\Pi_{SS,m}(0)=\Sigma'(m)$ a.e. For $\ell(m)>0$ tending to zero with $1/\ell$ integrable near zero and locally bounded away from the endpoint, S1–S2 and T1–T2 hold by direct integration. The hard terms are bounded. There are no positive-mass atoms for any $m>0$.

* With $\ell(m)=\sqrt m$, the massless residues are $Z=g^2$ and $R=Fg$ despite (4). One may take $Fg=2\Sigma_0$. On $m\in[a,2a]$, $s$ lies between $\sqrt a$ and $2\sqrt{2a}$. Both $u_a/s$ and $m/s$ tend to zero uniformly for $u_a\le ca$. At fixed $t$, $W_t\to1$ uniformly on this support. Thus the integrand of (17) against $d\lambda$ tends uniformly to $F^2$, attaining (18). The trace vanishes on the massless support. Hence even complete absence of the trace measure there at $m=0$ misses the required positive-mass contribution.
* The scale guarantee $u_a=O(a)$ in (13) is sharp for the stated class. Suppose $u_a\to0$ but $u_a/a$ is unbounded near zero. Pick $a_n\downarrow0$ with $u_{a_n}\ge 2^n a_n$ and the intervals $[a_n/2,3a_n]$ disjoint. Set $\ell=u_{a_n}$ throughout $[a_n,2a_n]$, use $\sqrt m$ outside the enlarged intervals, and interpolate on the two flanks by a continuous convex combination of $\sqrt m$ and $u_{a_n}$ matching the endpoints. Then $\ell\to0$ and $1/\ell$ is bounded by $1/\sqrt m$ plus $1/u_{a_n}$ on each enlarged interval, an integrable majorant since $\sum_n a_n/u_{a_n}<\infty$. On the chosen mass intervals $s/(s+u_{a_n})=r/(r+1)\le2/3$. Consequently $\langle X_m(u_{a_n},t)\rangle_{a_n}\le 2g^2/3$ while $P_0(t)=g^2$.
* To see why mass averaging matters even for $u=cm$, take $m_n=4^{-n}$ for $n\ge2$. Make the same interpolation with a plateau $\ell=m_n$ on $[m_n,m_n+m_n^2]$ and flanks of width $m_n^2$ at each end. The extra integral of $1/\ell$ is at most $3\sum_n m_n$. Yet $X_{m_n}(c m_n,t)\le 2g^2/(2+c)$. A pointwise version of the first line of (13) would fail.

The role of nonzero spectral overlap is also essential. A mass formula for a second-sheet resonance, a vanishing forward trace on massless particles, or a fit at nonzero quark masses such as [arXiv:2512.12315](https://arxiv.org/abs/2512.12315) does not determine $(Z,R)$ or (17). A positive result for $R$ would detect a massless scalar coupling to both insertions, but identifying it as the Goldstone of scale symmetry would require the corresponding Ward identities.

## 9. What is open and what is checked

The new claims proposed here are the mass-integrated real-spectrum obstruction, the residual-trace difference of limits with quantitative error bounds, and the sharpness statements under the specified inputs. The susceptibility identity, spectral positivity and dispersion subtractions are standard ingredients. No priority claim is made for the individual ingredients. The singlet response used here differs from the [flavour-adjoint scalar matching calculation](https://arxiv.org/pdf/2306.06752) and does not fix a mass anomalous dimension.

To decide the card one would still need nonperturbative control of the QCD limits, including the assumed regularity, and a link between the realized infrared running and the broken scale Ward identities. There is no deduction here that every emergent fixed point entails (6) or uniform suppression in (17). In particular the first example in §8 prevents that missing implication from being supplied by the two-point hypotheses alone.

The accompanying program checks the rational kernels, cancellation of contacts, the algebra of the estimates, the normalization in (6), and examples with exact arithmetic. It tests finite identities and explicit inequalities. The measure and limit arguments are in the proof above. The program neither simulates QCD nor verifies its dynamical hypotheses.
