# A crossed-diagram bound and a weak-coupling pairing benchmark for PC-2237

## Results and scope

The answer depends on which interaction and limit are used.

* **Full three-mode dielectric function.** At zero external frequency the omitted crossed interaction and the two end-vertex corrections all have the suppressing sign in the singlet gap kernel, pointwise in the scattering angle wherever the integrals exist. The same sign holds at all four combinations of the two lowest Matsubara frequencies at positive temperature. This sign test allows causal dressed normal lines and bubble screening. For free lines and full dynamical Lindhard screening I also bound the size. For example, at $10^{17}\ {\rm cm}^{-3}$ the crossed diagram alone contributes **less than $-4.28$** to the dimensionless static $s$-wave attraction (one-spin density of states times the kernel). This large term must be compared with the virtual pair iteration. At 2 K the corresponding finite-temperature bound is **less than $-3.59$** for each lowest-frequency entry. For a normalized trial gap supported on the two lowest frequencies and momenta up to $1.7 k_F $, the crossed contribution to the Rayleigh quotient is below $-1.08$ at the same 2 K point. These bounds alone do not determine the change in the full eigenvalue.
* **Onset in a specified limit.** I solve for the leading eigenvalue near one, including the virtual pair iteration, in the weak-coupling, zero-static-interaction polar limit. This includes the one-scale interaction of Appendix D of [Cui, Sous, Millis and Reichman](https://arxiv.org/abs/2607.18757) and a three-mode version. At fixed positive density, the two-line vertex extension of self-consistent GW changes the leading logarithm of the onset from $1/(g^2 b)$ to $1/(g^2 d)$. Both coefficients are strictly positive and $`d<b`$. At small dimensionless Fermi momentum $k$, $b$ tends to a constant while $d$ vanishes **linearly in $k$**. At the GW crossing the corrected eigenvalue tends, in successive weak-coupling and dilute limits, to $(\sqrt5-1)/2$. At the example density above the three-mode benchmark gives $`88<b/d<96`$. This ratio compares the logarithms of the two onset scales relative to the Fermi energy.

The second result is an asymptotic theorem for **specified diagram equations**, with a normal-state construction and an error estimate tending to zero on the crossing scale. It does not bound all higher irreducible skeletons of the physical many-body problem. In particular, neither result determines the shift in kelvins of the physical scGW dome. The order of limits matters.

### Relation to prior work

[The review by Gastiasoro, Ruhman and Fernandes, Sec. III A](https://doi.org/10.1016/j.aop.2020.168107) explains the difficulties with conventional retardation estimates. [Cui et al., Eqs. (1)–(12), Fig. 5 and Sec. IV](https://arxiv.org/pdf/2607.18757) give the baseline, parameters and vertex question. Their changes on dressing $G$ and updating the bubble are already in the baseline. Their finite-density calculation retains a nonzero static lattice factor. Their analytic one-mode limit sets that factor to zero. An important related precedent is [Das Sarma and Chou, Eq. (35)](https://arxiv.org/pdf/2610.22037), who combine a ladder and a crossed rung in a two-dimensional electron-hole bilayer. I use the same symmetrization principle. The three-dimensional polar coefficients, bounds, comparison with the residual static term and full-frequency eigenvalue analysis below are the results pertinent to this problem. The second-order cancellation itself should not be regarded as new.

## 1. Conventions and diagrams

Set $\hbar=k_B=1$. Measure energies in $`\Omega_*`$, momenta in $`q_*=\sqrt{2m\Omega_*}`$, and interactions in $`\Omega_*/q_*^3`$. Write $`k=k_F/q_*`$, $n=k^3/(3\pi^2)$ in scaled units, $\xi_p=p^2-k^2$, and

```math
 \rho=k/(4\pi^2),\qquad U(q)=4\pi/q^2,\qquad
 g=e^2 q_*/(\epsilon_\infty\Omega_*).
```

Here $e^2$ is the Coulomb coefficient in Gaussian units. $\rho$ is per spin. Uppercase letters denote momentum and Matsubara frequency together. Use $`\int_P=T\sum_\nu\int d^3p/(2\pi)^3`$ for a fermionic line, and $d\nu/(2\pi)$ at zero temperature. Frequencies in real arguments below represent imaginary-axis values. Write

```math
 F(\nu)=\prod_j\frac{\nu^2+\tau_j^2}{\nu^2+a_j^2}
 =f+D(\nu),\qquad D(\nu)=\sum_j c_j\frac{\nu^2}{\nu^2+a_j^2},
 \qquad
 c_j=\frac{\prod_i(a_j^2-\tau_i^2)}
 {a_j^2\prod_{i\ne j}(a_j^2-a_i^2)} .
```

Here $a_j$ are LO and $\tau_j$ TO frequencies. Partial fractions give $f=F(0)=1-\sum c_j$. The source poles interlace so $`c_j>0`$. Use $V=gUF$ for the full calculation and $V=gUD$ for the onset benchmark. The latter removes just the constant $f$, including at high frequency. More generally the benchmark takes any finite positive mixture $D$ with fixed positive poles. The one-mode case has $a=c=1$.

We use ordered opposite-spin scattering, with the sign of **attraction** positive in the equation for the anomalous self-energy. The time-reversed pair weight is $|G(K)|^2$. The following kernels act with this weight on the integration variable. Start with $-W(K-K')$. Add

```math
\begin{split}
 X(K,K')&=\int_P W(K-P)W(P-K')G(P)G(P-K-K'),\\
 Y(K,K')&=2W(K-K')\mathrm{Re}\int_P W(K-P)G(P)G(P-K+K').
\end{split}                                                    \tag{1}
```

The two terms in $Y$ dress the two ends. The middle cut is $X$. There is **no additional pair ladder** in (1). The gap equation generates it. In the singlet subspace the ordered kernel can equivalently be averaged over $K'$ and $-K'$. No extra spin multiplier occurs in (1). The integrals are symmetric under interchange of the external variables by translation of $P$ in $Y$, and $X$ is real by $P\mapsto K+K'-P$.

For clarity, the normal equations used below, with a switch $0\le z\le1$, are

```math
\begin{split}
 \Pi(Q)&=2\int_P G(P)G(P-Q)\\
 &\quad-2z\int_{P,R}V(P-R)G(P)G(P-Q)G(R)G(R-Q),\\
 W&=V/(1-V\Pi),\\
 \Sigma(K)&=-\int_P W(K-P)G(P)\\
 &\quad+z\int_{P,R} W(K-P)W(K-R)G(P)G(P+R-K)G(R).
\end{split}                                                     \tag{2}
```

A uniform Hartree potential is subtracted, the instantaneous exchange uses the occupation endpoint, and the density is refitted. The pairing kernel is $-W+z(X+Y)$. In the first polarization vertex I use $V$ for the internal line, sufficient through first order in the interaction in $\Pi$. Using $W$ there changes higher orders. The polarization vertex first feeds back at formal order $V^3$ in $W$. The direct bubble insertion at order $V^2$ and nested normal insertions are already generated by GW.

One way to check the signs and completeness through two interaction lines is to follow the electron line in the exchange self-energy. At two lines, disjoint and nested returns are generated by Dyson iteration and dressing $G$, and a separate closed two-propagator loop is generated by screening. This leaves the interleaved returns with internal momenta $P,P+R-K,R$. There is no closed fermion loop on this path and two exchange factors give the plus sign in (2). In Nambu notation its matrix product is

```math
 (\sigma_3{\cal G}_P\sigma_3)\,{\cal G}_{P+R-K}\,
 (\sigma_3{\cal G}_R\sigma_3).
```

The diagonal entries of ${\cal G}_P$ are $G(P),-G(-P)$, and its linear off-diagonal entry is $-|G(P)|^2\Phi(P)$. Inserting the latter at the middle gives $G(P)G(-R)$ multiplying the positive pair weight. Setting $K'=P+R-K$ gives $X$. The other two insertions give conjugate end terms. Density loops have zero first variation in the anomalous direction because one off-diagonal insertion has zero trace. In the normal density loop the first exchange between its two sides gives the second term of $\Pi$, with the two spin choices.

For an actual simple scGW eigenpair with real normalized $\Phi$ in the pair measure $d\mu=|G|^2dK$, the derivative at $z=0$, if it exists, is

```math
 \dot\lambda =
 \langle\Phi,(X+Y-\dot W)\Phi\rangle_\mu+
 2\lambda \int |\Phi|^2\mathrm{Re}\big[G(\dot\Sigma-\dot\mu_{\rm chem})\big]\,d\mu .
                                                               \tag{3}
```

Here $\dot W=W^2\dot\Pi$ and derivatives in (2) include the response of both $G$'s of the bubble, the GW self-energy and the fixed-density constraint. Equation (3) follows by conjugating the kernel with $|G|$ and differentiating on a fixed space. A transverse crossing moves by $-\dot\lambda/\partial_T\lambda$. A sign for one static matrix element alone would not justify using this formula with a definite sign.

## 2. A sign test that keeps the static repulsion

Set the two external frequencies to zero in the zero-temperature vertex. For a free internal energy $a$ write $G_a(\nu)=(i\nu-a)^{-1}$. The exact tail for any two real energies and $`t>0`$ is

```math
 S_{ab}(t)=-\int_{|\nu|>t}\mathrm{Re}(G_aG_b)\frac{d\nu}{2\pi}
 =\frac{\arctan(a/t)-\arctan(b/t)}{\pi(a-b)}
 =\int_0^1\frac{t\,ds}{\pi[t^2+(sa+(1-s)b)^2]}>0 .            \tag{4}
```

Use the continuous divided difference at equality. Subtraction of the two single propagators proves the formula. For any bounded nonnegative nondecreasing weight $w(|\nu|)$, the integral with $`-\mathrm{Re}G_aG_b`$ equals
$`w(0)S_{ab}(0+)+\int_{0+}^\infty S_{ab}\,dw`$ when convergent. Equivalently start at a positive lower cutoff with its endpoint term. Thus both (1) have nonpositive sign. This proof extends to products of causal normal lines by averaging (4) over their positive spectral measures, first with the lower cutoff. It applies when the indicated limits exist. Strict increase on an interval gives strict suppression for nonzero weights.

Indeed a causal bubble has $-\Pi(q,it)$ nonnegative and nonincreasing for $`t>0`$. Inserting the two spectral representations, the frequency sum gives a factor

```math
 (n_F(a)-n_F(b))(b-a)/[(b-a)^2+t^2]
```

in $-\Pi$, with positive measures and spin sum. This follows by partial fractions of the two fermionic denominators, or by summing their occupation endpoints. The lattice factor increases. Hence $W=(V^{-1}+|\Pi|)^{-1}$ increases and the weights in (1) meet the test. This uses the **bubble** baseline. It assumes a causal solution if applied to dressed scGW. It does not assume that a vertex-truncated polarization is itself causal.

## 3. Finite three-dimensional coefficients

The following free-line integrals have the static part removed from each interaction. They will also give the weak-coupling onset coefficients. Take $|{\bf k}|=|{\bf k}'|=k$, average their directions independently with unit total mass (brackets), and put

```math
 {\bf q}={\bf p}-{\bf k},\quad {\bf r}={\bf p}-{\bf k}',\quad
 a=p^2-k^2,\quad b'=|{\bf p}-{\bf k}-{\bf k}'|^2-k^2,\qquad
 H=U(q)U(r)D(\nu)^2 .
```

Use $\int_{p,\nu}$ for the zero-temperature measure. Define the angular kernels $B,C$ and their scalar coefficients by

```math
 B=\int_{p,\nu}\frac{H}{\nu^2+a^2},\qquad
 C=\int_{p,\nu}H\,\mathrm{Re}(G_aG_{b'}),\qquad
 b=\rho\langle B\rangle,\quad x=\rho\langle C\rangle,\quad d=b+x.
                                                               \tag{5}
```

The second $G$ in $C$ has the **same** frequency. Equation (4) gives $`C<0`$ almost everywhere. Reflecting ${\bf p}$ about $({\bf k}+{\bf k}')/2$ interchanges the two energies. Adding the symmetrized ladder gives

```math
 B+C=\int_{p,\nu}H
 \frac{(a+b')^2}{2(\nu^2+a^2)(\nu^2+b'^2)},\qquad
 a+b'=2{\bf q}\cdot{\bf r}.                                    \tag{6}
```

This is strictly positive and removes both Coulomb poles of the integrand. The separate kernels are integrable angularly as shown below. In particular $`0<d<b`$.

### Explicit enclosures

Define

```math
 J_s=\int_{\mathbb R}\frac{D(\nu)^2}{|\nu|^s}\frac{d\nu}{2\pi},
 \quad B_*=\tfrac12 J_2,\quad D_*=\frac{\sqrt2}{4\pi}J_{5/2},
 \quad R_*=\frac{J_{7/2}}{J_{5/2}} .
```

For every $`k>0`$,

```math
\begin{split}
 B_*-2kD_*(1+k^2R_*)&\le b\le B_*-2kD_*(1-2k^2R_*),\\
 kD_*(1-\tfrac{23}{2}k^2R_*)&\le d\le kD_*(1+3k^2R_*).
\end{split}                                                      \tag{7}
```

The possibly negative lower estimates can always be replaced by zero. In particular in the single-mode case

```math
 b=\tfrac18-k/(8\pi)+O(k^3),\qquad d=k/(16\pi)+O(k^3).
```

**Proof of the first line.** Replacing $\nu^2+a^2$ by $\nu^2$ gives $`B_*`$ after averaging and multiplying by $\rho$. Indeed
$\int d^3p/(2\pi)^3(q^2r^2)^{-1}=1/(8|{\bf k}-{\bf k}'|)$.
Combine denominators with $`\int_0^1 ds/[s q^2+(1-s)r^2]^2`$, shift the origin and integrate the radial variable to obtain $1/(8\pi\sqrt{s(1-s)}|{\bf k}-{\bf k}'|)$ before integrating $s$. The average reciprocal distance is $1/k$. The defect is

```math
 B_*-b=\frac{2k}{\pi^2}\int_0^\infty p^2dp\int\frac{d\nu}{2\pi}
 \frac{D^2}{\nu^2(\nu^2+a^2)}
 \left[\frac{p^2-k^2}{2pk}\log\frac{p+k}{|p-k|}\right]^2 .
```

The square is at most one, by $\mathrm{atanh}u\le u/(1-u^2)$ for $u=\min(p/k,k/p)$. For $`p>k`$ it is at least $1-2k^2/p^2$, since $\mathrm{atanh}u\ge u$. For the lower bound on the defect use $(1-2k^2/p^2)/(\nu^2+p^4)$ globally in place of the square divided by $\nu^2+a^2$. Wherever this is positive, $a^2\le p^4$.

For the upper bound use, with $v=|\nu|,\ y=k^2/v,\ s=\sqrt{1+y^2}$,

```math
 I(v)=\int_0^\infty\frac{p^2dp}{v^2+(p^2-k^2)^2}
 =\frac{\pi}{2\sqrt{2v}}\sqrt{s+y}.
```

This follows by rescaling $p=(v^2+k^4)^{1/4}u$ and using
$\int_0^\infty u^2du/(u^4+2hu^2+1)=\pi/(2\sqrt{2+2h})$, obtained by inversion and $u-1/u$ substitution. Use $\sqrt{s+y}\le1+y$. At $k=0$ the integral with numerator $1$ instead of $p^2$ is $I(v)/v$ by inversion. Substitution gives the first line of (7).

**Upper bound on the remainder.** In (6) the momentum factors reduce to $2(4\pi)^2\cos^2({\bf q},{\bf r})$. Bound the cosine square by one, use twice the product of the two reciprocal denominators bounded by the sum of their squares, and reflect. The resulting bound is

```math
 d\le \frac{4k}{\pi^2}\int\frac{d\nu}{2\pi}D^2
 \frac{-I'(v)}{2v}.
```

The differentiated factor is $`\pi\sqrt2\,v^{-5/2}(1+y/s)\sqrt{s+y}/16`$. Use $\sqrt{s+y}\le 1+y$ and $\sqrt{s+y}/s\le 2$.

**Lower bound on the remainder.** Write ${\bf l}=({\bf k}+{\bf k}')/2,\ {\bf h}=({\bf k}-{\bf k}')/2,\ {\bf u}={\bf p}-{\bf l}$. Then $a,b'=u^2-h^2\pm2{\bf u}\cdot{\bf l}$. The cosine square is at least $1-4h^2/u^2$ since its minimum at fixed $u,h$ is $(u^2-h^2)^2/(u^2+h^2)^2$. With $A=v^2+u^4$, the denominator product is at most $`[A+h^4+4({\bf u}\cdot{\bf l})^2]^2`$ by the arithmetic mean. The ratio of $A^2$ to this last square is at least
$1-h^2/u^2-8({\bf u}\cdot{\bf l})^2/u^4$.
Indeed $1-(1+t^2)^{-2}\le t$ for $t\ge0$ (use $t^2/(1+t^2)\le t/2$ twice), and the derivative magnitude of $(1+x)^{-2}$ is at most two. Add the two losses, using that both lower comparison factors before expansion lie in $[0,1]$. Directional averaging of ${\bf u}$ and then the external directions gives a loss at most $(5/2+4/3)k^2/u^2$ against $1/A^2$. Differentiating the two $k=0$ radial integrals above shows that removing $u^2$ from the numerator now multiplies the integral by $3/v$. This proves (7).

For computation the constants reduce to

```math
 B_*=\sum_{ij}\frac{c_i c_j}{4(a_i+a_j)},\qquad
 L_{ij}=\frac{c_i c_j}{(a_i+a_j)(\sqrt{a_i}+\sqrt{a_j})},\qquad
 D_*=\frac{\sum L_{ij}}{4\pi},\qquad
 R_*=\frac{\sum L_{ij}/\sqrt{a_i a_j}}{\sum L_{ij}} .             \tag{8}
```

For $J_2$ use partial fractions. For $J_{7/2}$ use the same decomposition and $\int_0^\infty v^{1/2}dv/(v^2+a^2)=\pi/\sqrt{2a}$ (substitute a square and use the quartic integral). For $J_{5/2}$ first write $`v^{3/2}/(v^2+a^2)=v^{-1/2}[1-a^2/(v^2+a^2)]`$ so the constant parts cancel. Equal poles follow by continuity.

## 4. A size bound with the full residual interaction and electronic screening

Here keep $F=f+D$ and use **free** normal lines and the full zero-temperature Lindhard bubble in Eq. (8) of [Cui et al.](https://arxiv.org/pdf/2607.18757). There is no small- $g$ approximation in this section's evaluation of the diagram. Let $x_{\rm RPA}=\rho\langle X\rangle$ at the same external momenta and zero external frequencies, including the factors $g^2$. Put

```math
 P_0=8\pi g n=\frac{8gk^3}{3\pi},\qquad H_0=\sum c_i/a_i^2 .
```

Then

```math
 \boxed{\displaystyle
 -x_{\rm RPA}\ \ge\
 \frac{g^2}{(1+P_0H_0)^3}
 \left[b-d-\frac92 P_0 f\,J_4\right].}       \tag{9}
```

The end diagrams can only strengthen the static suppression. Section 8 extends the bound to the lowest fermionic frequencies at positive temperature.

To see this, write $W=gU w_q$, $`w_q=F/(1+F h_q)`$, $`h_q=gU(q)|\Pi_0(q,it)|`$. With the spin sum included,

```math
 0\le h_q\le P_0/t^2 .
```

Indeed, in the spectral formula of Sec. 2 bound the energy denominator below by $t^2$, then shift the second occupied sphere. The energy second difference is $2q^2$ in the scaled dispersion. This gives $2nq^2/t^2$ for the bubble bound. Also $h'_q\le0$. Hence

```math
 (w_q w_r)'\ge \frac{(D^2)'}{(1+P_0H_0+P_0 f/t^2)^3}
 \ge\frac{(D^2)'}{(1+P_0 H_0)^3}(1-3P_0 f/t^2)
```

by differentiation and convexity. Integrate against (4). Drop the nonnegative endpoint for the full weight. The first term gives $b-d$ by (5). In the loss use $S_{ab'}(t)\le1/(\pi t)$, the Coulomb average $\rho\langle\int_p U(q)U(r)\rangle=1/2$, and

```math
 \int_0^\infty\frac{(D^2)'dt}{\pi t^3}=3J_4,\quad
 J_4=\int_0^\infty\left(\sum_i\frac{c_i}{t^2+a_i^2}\right)^2\frac{dt}{\pi}.
```

Partial fractions (or the equal-pole limit) give

```math
 J_4=\sum_{ij}\frac{c_i c_j}{2a_i a_j(a_i+a_j)} .                 \tag{10}
```

This proves (9). Convergence for the full free-line angular averages can be checked directly. For $`q<k/4`$, a cap with radial thickness proportional to $q$ just inside the Fermi sphere and direction cosine above $3/4$ has its translate outside, with energy difference comparable to $kq$. Restricting the bubble to that cap gives $`|\Pi_0|\ge c_k q^2/(q^2+t^2)`$. Thus on bounded momenta and $`0<t<1`$, $W\le C_{k,g}(1+t^2/q^2)$. Terms with a $t^2$ use $`|G_aG_{b'}|\le t^{-2}`$ and local Coulomb integrability including the averaged two-pole integral. For the bounded term change from ${\bf p}$ to its distances $u,v$ from $0$ and ${\bf k}+{\bf k}'$. The volume element after azimuthal integration is $`2\pi uv\,du\,dv/|{\bf k}+{\bf k}'|`$. The radial integrals cost at most $C_k(1+|\log t|)^2$ and the reciprocal distance is angularly integrable. The end graphs use the difference of the two external momenta in this argument. At large $p$, integration over frequency of the absolute propagator product costs $O(p^{-2})$, and there is at least one $O(p^{-2})$ line. On bounded momenta the high-frequency tail is integrable by $t^{-2}$. These bounds also justify using positive frequency cutoffs in the sign argument and passing to the limit.

## 5. Which eigenvalue crosses one?

Here and throughout Secs. 5–7 take $V=gUD$, **without** $f$. The frequency sum is infinite. To state precisely an unconditional self-consistent version, introduce the following regulators removed jointly with weak coupling. Put $M=2+|\log g|$, use $U_M(q)=4\pi/(q^2+M^{-2})$, and multiply each electron line by a smooth radial $\chi_M(p)$ equal to one up to $M$, zero above $2M$, between zero and one elsewhere, obtained by scaling a fixed smooth function. Use the same prescription in the density. Section 6 proves existence and the required estimates for (2) with these regulators. Section 7 proves that the leading answer is independent of them. It also gives the result directly without regulators for free lines with dynamical RPA screening, and a sufficient condition for unregulated dressed lines. No cutoff at $E_F$ or at a phonon frequency is taken.

**Onset theorem for (1)–(2).** Fix $`k>0`$ and let $g\downarrow0$. Consider the near-free normal solutions constructed in Sec. 6 at the target density. In a fixed small interval $`0<T\le T_0`$, the highest crossing obeys

```math
 \lim_{g\to0} g^2\log(E_F/T_z)=\frac{1}{b+zx},\qquad 0\le z\le1,    \tag{11}
```

where $E_F=k^2$ in the scaled units. This concerns pair formation only. It gives

```math
 \log(T_1/T_0^{\rm GW})=-g^{-2}(1/d-1/b)+o(g^{-2})
```

where $T_0^{\rm GW}$ denotes the $z=0$ crossing. The coefficient in parentheses is strictly positive. For $g^2\log(E_F/T)\to t$ with $`0<t\le1/(b+zx)`$, the **largest** eigenvalue tends to

```math
 \Lambda_z(t)=\tfrac12\left[tzx+\sqrt{(tzx)^2+4tb}\right].         \tag{12}
```

In particular at the GW crossing the slope of the limiting eigenvalue in the switch $z$ at zero is $`x/(2b)<0`$. This is a derivative of (12), with no interchange of differentiation and an uncontrolled remainder. The finite change at $z=1$ follows directly from (12). On the crossing scale one cannot simply perturb a scalar $s$-wave coupling linear in $g$. The leading off-shell block of the gap operator has size $g\sqrt{\log(E_F/T)}$, of order one.

## 6. Normal-state control for the joint limit

Here are details to delimit the normal-state assumption in (11). Write $C_M$ for bounds polynomial in $M$, possibly different at each occurrence, uniform in $`0<T\le T_0<1`$ and in a compact interval of positive radii $s$ containing $k$ in its interior. For definiteness take $[3k/4,5k/4]$. We first fix $s$, writing the electron line as

```math
 G({\bf p},i\nu)=
 \frac{\chi_M(p)}
 {i\nu-p^2+s^2-S({\bf p},i\nu)+\mathrm{Re}S(s,i\pi T)}.       \tag{13}
```

The chemical potential is $s^2+\mathrm{Re}S(s,i\pi T)$. Apply the right hand side of (2) to $S$ to obtain the next $S$. Work with bounded radial functions on the momentum ball of radius $2M$, with conjugation symmetry in frequency, norm the supremum plus the spatial Lipschitz constant plus the supremum of nearest-frequency differences divided by $2\pi T$. Use a fixed small ball about zero in this norm. The subtracted difference in the denominator is bounded by $`C_k\|S\|(|p^2-s^2|+|\nu|)`$ by symmetry and the Lipschitz bounds. Thus $G$ is dominated by a constant times the free absolute line, and the same estimate times $`\|\delta S\|`$ controls differences of two lines. All estimates below for the map hold also for its differences with this extra factor. We give the details since an unweighted $\int |G|^2$ estimate could cost a whole Cooper logarithm.

**Scale estimates.** Partition the fermion frequencies into smooth dyadic pieces of size $r=2^j\pi T,\ j\ge0$, with $|\nu|\asymp r$. For example use successive differences of a cutoff equal to one up to one and zero above two, starting with the lowest cutoff. Write $G_r$ for a piece, extended by zero outside the momentum ball. Then in the combined sum and integral,

```math
 \|G_r\|_2\le C_M\min(1,r^{-1/2}),\qquad
 \|G_r\|_{3/2}\le C_M\min(r^{1/3},r^{-1/3}).                       \tag{14}
```

Spatial derivatives or a nearest-frequency difference quotient cost at most a further $C_M(1+1/r)$ in these bounds. Indeed on the shell the absolute line is bounded by $C/(r+|p^2-s^2|)$, and the frequency measure is $O(r)$. Use $p^2-s^2$ as radial variable on the ball. Differencing the denominator or cutoff gives the extra factor, with a bounded enlargement of the frequency support even for the lowest shell. For differences of two inputs use $`G_1-G_2`$ written with the difference of the subtracted self-energies over the two denominators, times a single $\chi_M$. Differentiating that expression gives precisely the same bounds times $`\|\delta S\|`$. Spatial derivative estimates can equivalently be taken almost everywhere for Lipschitz functions.

**Screening.** For a bubble at transfer frequency $\Omega$ let $v=\max(\pi T,|\Omega|)$. The integral of the absolute pair of lines is bounded by $C_M A(v)$, where

```math
 A(v)=\begin{cases}1+|\log v|,&v\le1,\\(1+\log v)/v,&v>1.\end{cases}
```

The integrated bubble has spatial and discrete frequency derivative bounds $C_M(1+1/v)A(v)$. To check this, for comparable internal sizes $r\ge r'$ use (14) and sum $C_M\min(1,1/r)$ over $r\gtrsim v$. For widely separated sizes $r\gg r'$, $r\asymp v$. At a fixed internal frequency the spatial $L^2$ bound is $C_M\min(r^{-1/2},r^{-1})$, and likewise for $r'$. Multiply these by $O(r')$ for the overlap. Summing the smaller shells gives a geometric series up to size one and, for $`v>1`$, at most $O(1+\log v)$ terms of order $1/v$ above one. For a derivative, translate the loop variable in each pair of pieces to place the transfer on the larger line. The derivative cost is at most $C_M(1+1/v)$. For a nearest step both transfer sizes are comparable after the $\pi T$ floor, up to a fixed factor. The same proof applied to the two independent pairs of the polarization vertex gives $C_M g A(v)^2$, with the same derivative cost. When translating either variable the bounded $V$ may also be differenced, at cost $C_M g$.

Consequently $|V\Pi|\le C_M g$ uniformly because $D(\Omega)=O(\min(\Omega^2,1))$. At $\Omega=0$ set $W=0$ exactly. The denominator is bounded away from zero for small $g$. For $H=W-V=V^2\Pi/(1-V\Pi)$, the estimates just obtained give

```math
 |H|+|\nabla_{\bf q}H|+|\Delta_\Omega H|
 \le C_M g^2
 \begin{cases}
 1,&v\le1,\\
 (1+\log v)^2/v,&v>1 ,
 \end{cases}                                                     \tag{15}
```

where $\Delta$ denotes a divided difference. Near zero the two powers of $D$ absorb the logarithms and derivative loss, including a step out of zero. The difference estimates follow by expanding products, using the line estimates above and differencing reciprocal denominators. In particular $|W|\le C_M g\min(\Omega^2,1)$, its derivatives are $O(C_M g)$, and $W/V=1+O(C_M g)$ away from the zeros.

**Self-energy.** Split $`W=gU_M\sum c_j+(V-gU_M\sum c_j)+H`$. In the first term take the endpoint of the free line explicitly, $`\chi_M n_F(p^2-s^2)`$. The remainder $G-G_{\rm free}$ is absolutely summable after momentum integration, by the integrable low-frequency line bound and a $`C_M\|S\|/\nu^2`$ high-frequency bound. This applies to differences as well. The external spatial derivative acts on $U_M$. For the other two terms of the exchange use (15) and the decaying Lorentzians, putting derivatives on the interaction. The integral of $|G|$ below frequency one is bounded by $C_M$ by (14) or radial integration. Above one, Cauchy-Schwarz in frequency applies because both the integrated line bound $C_M/|\nu|$ and the transfer envelopes are square summable with the Matsubara measure, uniformly under translation. This bounds the exchange map by $C_M g$ in the stated norm.

In the interleaved term take pieces of the three lines with sizes $`r_1,r_2,r_3`$. Young's inequality and Hölder bound their absolute convolution at fixed external argument by the product of the three $L^{3/2}$ bounds in (14). The inequalities apply with the $T$-weighted counting measure by translation to the common frequency lattice. For a derivative write the constraint as $K=P+R-S'$, with $S'=P+R-K$. Use the two smaller legs as independent variables so that the largest, of scale $r$, takes the derivative. The interactions have transfers $S'-R,S'-P$. For $r\le1$ each costs at most $C_M g r^2$, including after a one-step shift. A differentiated interaction costs at most $C_M g$ and a differentiated electron costs the extra $C_M(1+1/r)$ in (14). Thus even with one derivative the multiplier of the three undifferentiated norm bounds is at most $C_M g^2$. For $`r>1`$ this is immediate from the global estimates. The three dyadic sums converge separately. The proof for differences uses the product rule with one changed factor and the previous difference bounds. In particular this diagram costs $C_M g^2$ in the normal-state norm.

These estimates give a self-map and a contraction with constant at most $C_M g=o(1)$, preserving radial and conjugation symmetry by changes of integration variables. The fixed point satisfies $`\|S\|\le C_M g`$. Hence on its support

```math
 G=\chi_M G_s^{\rm free}(1+O(C_M g)),\qquad
 W=gU_M D(1+O(C_M g)).                                         \tag{16}
```

The statements about relative errors mean bounds on the differences and include the zeros. In particular the normal corrections cannot be discarded merely because of the density. Here they enter subleadingly because the pole was recentered and (16) holds on the whole crossing scale.

**Number constraint.** The two-spin density from the endpoint differs from the corresponding cutoff free density at radius $s$ by $O(C_M g)$, by the same absolutely summable difference estimate. The free density tends uniformly to $s^3/(3\pi^2)$ as $T\to0,\ M\to\infty$, by integration of the Fermi function, splitting off an arbitrarily thin shell around $s$. Choose $T_0$ small so the target is bracketed at the two endpoint radii for all $T\le T_0$ and small $g$. For fixed positive $T$ the maps and fixed-point observables are continuous in $s,T$. For instance, iterate from zero, use dominated convergence on each finite iteration with frequency indices fixed and the endpoint subtraction, then the locally uniform geometric convergence of the iterations. On compact positive temperature intervals the high-frequency bounds used above are uniform and the lines are equicontinuous in momentum. Thus density solutions exist, and every such $s$ tends to $k$ when $T,g\to0$. We will not need uniqueness of the fitted radius.

## 7. Spectral proof, including removal of the regulators

Here $L=1+\log(1/T)$ and $g^2 L$ stays bounded. Constants in this section can depend on the compact positive interval of radii and on $D$. Work first on the free pair measure

```math
 d\mu_s=T\sum_\omega\frac{p^2dp}{2\pi^2}
             \frac{d\widehat p}{4\pi}\frac1{\omega^2+(p^2-s^2)^2}.
```

The notation means integration over all the displayed variables. Transfer a dressed gap equation to this space by multiplying both sides of its kernel by the respective external factors $|G|/|G_s^{\rm free}|$. This is unitary on the supported part after identifying functions with zero pair weight. Extend by zero on the rest. All operator comparisons below use absolute kernels, so they apply also before restricting the angular momentum or frequency parity.

**A uniform Coulomb bound.** Let $A$ have nonnegative kernel $U(|{\bf p}-{\bf p}'|)\min(1,|\omega-\omega'|^\alpha)$ for $\alpha=1$ or $2$, or with the frequency factor $D$. Then

```math
 \|A\|\le C\sqrt L .                                             \tag{17}
```

Cutting the momenta at a large radius and softening the pole by $q^2\mapsto q^2+\epsilon^2$ changes it by at most $e\sqrt L$ in norm, with $e\to0$ as the cuts are removed, uniformly in $s,T$. To prove this, at fixed radial variables and frequencies bound the angular operator by its absolute row integral (the column integral agrees). Apart from constants it is bounded by

```math
 J(p,p')=\frac1{pp'}\log\frac{p+p'}{|p-p'|}.
```

Use the Hilbert-Schmidt bound **after** this angular estimate. The squared frequency factor is at most $`C[\min(1,\omega^2)+\min(1,\omega'^2)]`$. With $a=|p^2-s^2|$, summation of the free pair weight gives at most $C/(a+T)$ and with the extra minimum gives $C/(1+a)$, by splitting the series at $\max(a,T)$ and at one. Thus it suffices to bound

```math
 \int_0^\infty\!\!\int_0^\infty
 \frac{\log^2((p+p')/|p-p'|)\,dp\,dp'}
 {(1+|p^2-s^2|)(T+|p'^2-s^2|)} .
```

The first denominator is comparable to $1+p^2$. Its integral against the logarithm squared is bounded uniformly in $p'$ since the unweighted logarithm squared integrates to $C p'$ by scaling, and using $1/p^2$ instead gives $C/p'$. Both constants are finite at zero, one and infinity in the scaled variable. The second denominator now gives $O(L)$. For the cut error use the same argument outside a fixed compact interval about the possible singular radii $p'=s$, with dominated convergence there. On that interval the first integral of the squared error tends to zero uniformly. A strip $`|p-p'|<\eta`$ costs $O(\eta(1+|\log\eta|^2))$, the tails are uniformly integrable, and the angular averages converge uniformly on the remaining compact set (using the continuous limit at $p=0$ for the radial expression with its Jacobian). This proves (17) and the cut estimate, also for external smooth cut factors.

**Bounds on the extra diagrams.** With the interactions divided by $g$ and free lines, the absolute crossed kernel is dominated by a constant times the kernel of $A^2$ with frequency factor $D$. Indeed use
$2|G(P)G(P-K-K')|\le |G(P)|^2+|G(P-K-K')|^2$
and reflect $P\mapsto K+K'-P$ in the second term. The analogous estimate for a change on one interaction leg uses one changed $A$ and one unchanged $A$, in either order. In particular its error after multiplication by $g^2$ is $O(e g^2 L)$ for the Coulomb softening. Cutting the internal electron legs of $X$ also gives an error tending to zero on this scale. In detail, the part with either external momentum larger than a quarter of the electron cutoff is bounded by the tail of $A$ times $`\|A\|`$, on one side or the other. Else, if either internal momentum exceeds the cutoff, both exceed half the cutoff, and the same tail estimate applies inside $A^2$. These arguments also handle external line cutoffs.

For the end graphs, the absolute kernel divided by $g^2$ is bounded by $C U(|{\bf k}-{\bf k}'|)\min(1,|\omega-\omega'|)$. Here is a direct proof. Uniformly in the center ${\bf k}$,

```math
 \int_{\bf p} U(|{\bf k}-{\bf p}|)|G_s^{\rm free}({\bf p},i\nu)|
 \le C\begin{cases}1+\log^2|\nu|,&0<|\nu|\le1,\\
 |\nu|^{-1/2},&|\nu|\ge1.\end{cases}
```

For low frequencies only the compact annulus about $s$ needs care. Its angular integral is bounded by a constant plus a logarithmic singularity in $p-|{\bf k}|$ when the center is in a slightly larger annulus. Against $1/(|\nu|+|p-s|)$ this costs $O(1+\log^2|\nu|)$ by splitting into dyadic intervals about $s$ and using that a logarithm integrates on length $h$ to at most $C h(1+|\log h|)$. Off that annulus the tail and the local pole are bounded by convolution of $1/(1+p^2)$ with $1/q^2$, uniformly by splitting $`q<1`$ and using Cauchy-Schwarz outside. The same convolution after rescaling by $\sqrt{|\nu|}$ proves the high-frequency bound. Put $`\delta=|\omega-\omega'|>0`$. Up to $|\nu|\le 2\max(1,\delta)$, at least one propagator in $Y$ is bounded by $2/\delta$. Use the displayed estimate on the other, translating if needed. The sum costs $C(1+\sqrt\delta)/\delta$. Beyond this range sum $C|\nu|^{-3/2}$. Multiply by the outer $D(\delta)$ and note that the graph is zero at $\delta=0$. This proves the claim, also for lines dominated by the same envelopes. Consequently $Y$ costs $O(g^2\sqrt L)=o(1)$.

By (16)–(17), replacing the normal propagators by free ones at the fitted radius and the screened lines by $gUD$, removing all regulators, changes the operator in norm by

```math
 O(C_M g)\,(g\sqrt L+g^2L)+o(1)=o(1).
```

In this argument the error from a relative change in $X$ is bounded by the absolute crossed-kernel estimate. This is why pointwise power counting without a norm estimate would be insufficient. The same comparison works directly for unregulated normal lines if after recentering their relative errors from free lines and the relative screening correction to $gUD$ are uniformly $o(1)$. Free lines with their finite-temperature Lindhard screening meet this screening criterion by the second-difference argument in Sec. 4 with Fermi occupations and $D(\nu)\le H_0\nu^2$. These free-line statements only concern the pairing operator with those prescribed inputs.

**Low and high blocks.** We can now use *fixed* large momentum and small pole regulators for the remaining spectral limit and then remove them, since the operator errors just proved are uniform. Denote the fixed cutoff function by $\chi$, take it to be one around the possible Fermi radii, and denote the softened potential by $U_c$. Include a $\chi$ on each external leg on the free measure and on each internal electron in (1). All constants in this block argument may depend on these fixed regulators. The angular kernels (5) with these cuts have $\chi(p)^2$ in $B$, $\chi(p)\chi(|{\bf p}-{\bf k}-{\bf k}'|)$ in $C$, and $U_c$ in both. They tend in angular row norm to (5) by dominated convergence, using the bound by the ladder and its reflection for the absolute crossed integral. These integrals with an external angle fixed away from the forward pole are finite since $D^2/\nu^2$ is integrable and the spatial two-pole integral is finite.

Take the low set ${\cal L}$ given by $`|\omega|,|p^2-s^2|<g`$ and the high set ${\cal H}$ its complement inside the support. When $`g^2\log(E_F/T)\to t>0`$, the low radial-frequency mass $m$ satisfies $g^2m\to \rho t$. Indeed its radial density in $p^2-s^2$ is $p/(4\pi^2)=s/(4\pi^2)+O(g)$, and

```math
 T\sum_{|\omega|<g}\int_{-g}^{g}\frac{du}{\omega^2+u^2}
 =\log(g/T)+O(1).
```

Replacing the integral by $\pi/|\omega|$ costs $O(1)$ in the sum, which then follows from the odd harmonic sum. The high mass is $O(1+|\log g|)$ by integrating outside the square (the large-frequency tail is summable). For $g^2L\to0$ all operator norms already tend to zero.

The low-low first-order block is $O(g^3m)=o(1)$. The high-high first-order block is $O(g(1+|\log g|))=o(1)$. The mixed first-order block can replace its low argument by $(s\widehat p,0)$ with uniform kernel error $O(g^2)$ including the prefactor, so its norm error tends to zero by the two mass bounds.

The crossed kernel divided by $g^2$ has uniformly bounded angular absolute row and column integrals when either external radius is near $s$. In general they are at most $C/\max(p,p')$. To see this use the distance-coordinate argument of Sec. 4 for the internal electron pair with shifted frequencies. Each radial integral costs at most

```math
 h(\nu)=C(1+|\log|\nu||)\quad (|\nu|\le1),\qquad
 h(\nu)=C/|\nu|\quad (|\nu|>1).
```

The shifted product sums to a bounded number by Cauchy-Schwarz, since the shift is bosonic and $T\sum h^2$ is bounded. The reciprocal center separation averages to $1/\max(p,p')$. It follows that the crossed high-high and mixed blocks vanish in norm after multiplication by $g^2$. Use the angular row estimate and then the radial Hilbert-Schmidt bound. When both radii are below half the lower Fermi radius, the summed radial measures are at most $C p^2dp$ and $C p'^2dp'$, making the squared reciprocal maximum integrable there.

On the low-low block the angular average of the absolute error in replacing $X/g^2$ by the cut $C$ at radius $k$ tends to zero uniformly. For a detailed limit, remove internal frequencies below $\eta$ and above $1/\eta$. The discarded angular integrals are uniformly small as $\eta\to0$ after $g,T\to0$, by the same $h$ bounds and Cauchy-Schwarz on the discarded part of the first factor. On the compact remainder both internal frequencies are separated from zero when $`2g<\eta/2`$. The shifted propagators and the cut interaction converge uniformly with the low arguments and $s\to k$, and Matsubara sums converge by ordinary Riemann integration. The angular norm error multiplied by $g^2 m$ still tends to zero.

**Limiting equation.** Identify functions on the unit sphere with low functions constant in the other two variables, normalized by $m^{-1/2}$. The orthogonal low complement contributes only an $o(1)$ error. On the retained low and high spaces the operator up to $o(1)$ has the form

```math
 \begin{pmatrix}z g^2m C_c&-J^\dagger\\-J&0\end{pmatrix},
 \qquad J^\dagger J\longrightarrow t\rho B_c .                    \tag{18}
```

Here subscript $c$ indicates the fixed cuts. In fact $J$ integrates a sphere function against $`g\sqrt m\,\chi(p)U_c(|{\bf p}-s\widehat k|)D(\omega)`$ on the high set. Multiplying out gives $B_c$ by Riemann summation with the free pair weight. The omitted low integral vanishes since $D^2/(\omega^2+\xi^2)\le C\omega^2$ there, and the infinite tail is bounded by $C/\omega^2$. This proves norm convergence of the product on the sphere. The same estimates show compactness of the cut operators at fixed $`T>0`$ by frequency truncation. In the uncut free-line case the cut approximation above gives compactness for the first and crossed terms. For the end terms, at fixed $`T>0`$, first truncate the two external radii and frequencies and exclude a strip about equal radii. The discarded part tends to zero in norm by the integrable radial bound in (17) for $\alpha=1$ and dominated convergence. The remaining kernel is bounded on a finite measure space, hence compact.

At any test level $`\lambda>0`$, completing a square in the high component shows that the largest eigenvalue in (18) is below the test level precisely when the largest eigenvalue of
$\lambda z g^2 m C_c+J^\dagger J$ is below $\lambda^2$, with the analogous strict-above test. This follows also by substituting the optimizing high component $-J\phi/\lambda$. Strict limiting margins give strict tests for the original operator, since $`\|J\|`$ is bounded and the discarded norm errors can be made arbitrarily small. Removing the cuts gives the sphere test

```math
 \lambda_{\max}\big(t\rho[B+\lambda z C]\big)
 \ \text{compared with}\ \lambda^2 .                              \tag{19}
```

For $`0<\lambda\le1`$, (4)–(6) show that the kernel in brackets is nonnegative pointwise. Its row integral is constant by rotations. The row bound is attained by the constant eigenfunction. Thus the left side is exactly $t(b+\lambda zx)$, in particular in the even singlet space. This proves (12) below the crossing by bracketing the positive root. At equality one can use a block operator on two copies of the sphere space. In the limiting block representation use $J=(t\rho B)^{1/2}$, possible because $B$ is a Gram kernel. This block has the same test (19) and depends continuously in norm on $t$. At $t=1/(b+zx)$ its top is exactly one by the completed square with the constant sphere mode. At larger $t$ it exceeds one.

Finally the fixed-density and crossing constraints can be met simultaneously. Choose two positive scaled logarithms bracketing $1/(b+zx)$ and use the associated temperatures as horizontal edges of a rectangle in $(s,g^2\log(E_F/T))$. On the edges of constant $s$ the density residual has opposite strict signs. On the other two edges the eigenvalue residual has opposite signs uniformly for $s$ sufficiently close to $k$. Indeed the same limiting computation uses that edge's limiting $s$ in all coefficients, continuous at $k$ by the cut integrals and the uniform cut estimates (or scaling momenta by $s$ in (5)). Shrink the fixed radius interval accordingly. The two continuous residuals have a joint zero by the rectangle intermediate value theorem. For example, scale to a unit square and orient the signs to be negative on the lower faces, positive on the upper faces. Subtract the residual vector and project coordinatewise back to the square. Brouwer's fixed point theorem gives an interior fixed point, hence a zero. At fixed regulators and positive $T$ eigenvalue continuity follows from the continuous fixed-point observables and frequency truncation in the compact kernel. A sequence of earlier crossings outside any such bracket would have a subsequence with $g^2L$ tending to a smaller nonnegative value, excluded by (17)–(19). This proves (11) for the highest crossing in the stated interval.

A sufficient remainder criterion for extending the proof is an $o(1)$ operator error on this scale. For example, on the regulated space a uniformly bounded additional irreducible kernel of size $C_M g^3$ costs at most $C_M g^3L=o(1)$ by the total pair mass. A proof that the entire omitted series satisfies a bound of this kind would be more than the two-line control proved here. Counting powers of the interaction alone would not establish it.


## 8. Finite temperature, including the physical static interaction

There is a sign result at actual fermionic frequencies, and a finite-temperature counterpart of (9). Write $\delta=\pi T,\ h=2\delta$. Take the external frequencies independently in $`\{+\delta,-\delta\}`$.

**All four lowest-frequency entries of both $X$ and $Y$ are nonpositive**, for arbitrary external momenta, under the causal bubble assumptions of Sec. 2 and convergence of the diagrams. This is an entrywise statement in the original momentum coordinates. In particular the projection against any nonnegative pair source supported on this doublet is suppressing. It is not a semidefinite order on arbitrary sign-changing functions.

To prove it, use the spectral representation as in Sec. 2. When the two internal fermionic arguments coincide, their positive absolute frequencies are $(2j+1)\delta$, $j\ge0$. Otherwise they are a pair centered at $y=mh,\ m\in\mathbb Z$, with shifts $+\delta,-\delta$ in either order. For two real energies $a,b'$, the sign of the negative real part of their product, ordered by increasing absolute center frequency, is the sign of

```math
 y^2-ab' \quad\text{or}\quad y^2-\delta^2-ab'
```

respectively, using $y=(2j+1)\delta$ in the first case. Thus the sequence has at most one change from negative to positive. Its complete sum with the Matsubara measure is nonnegative. In fact the free two-denominator sum by partial fractions, with the minus sign, has real part

```math
 \frac{[n_F(a)-n_F(b')](b'-a)}{(b'-a)^2+\sigma^2},
 \qquad \sigma=0\ \text{or}\ \pm h.
```

At equality with $\sigma=0$ use $-n_F'(a)$. Every tail ordered in absolute center frequency is therefore nonnegative. This property passes to positive spectral mixtures.

For $X$ with like external signs the two interaction arguments in absolute value both equal $|mh|$. With opposite signs the two arguments are $jh,(j+1)h$, averaged over both assignments after folding positive and negative internal frequencies. For $Y$ with like signs the inner weight averages the single interaction at $jh,(j+1)h$, and with opposite signs the argument is $|mh|$. The outer $W$ is nonnegative. All the folded weights are nondecreasing. Summing by parts against the nonnegative tails proves the sign. This also proves the sign of the diagonal $X(\omega,\omega)$ for any fermionic $\omega$, by replacing the two opposite internal shifts by $\pm\omega$ in the centered case. The corresponding argument works for $Y(\omega,-\omega)$.

### A quantitative bound at fixed density

Use free lines, now with the finite-temperature chemical potential $\mu_T$ adjusted to the same density $k^3/(3\pi^2)$, and their full dynamical RPA interaction $gUF/(1+gUF|\Pi_0|)$. Keep the external **radii** equal to the density-defined $k$, even when $`\mu_T<0`$. For each of the four pairs of signs let $x_{\rm RPA}(T)$ denote the angular average of $X$ times the same reference $\rho$. Then for $`0<T\le16 E_F`$,

```math
 \boxed{\displaystyle
 -x_{\rm RPA}(T)\ \ge\
 \frac{g^2}{(1+P_0H_0)^3}
 \left[b-d-\frac92P_0 f J_4-11\pi T\sqrt{2B_*J_4}\right].}       \tag{20}
```

The bound can be weak at large temperatures. There is no fit to the normal self-energy in it.

**Chemical potential.** The free number equation reads
$`\int_0^\infty\sqrt u\,n_F(u-\mu_T)du=2E_F^{3/2}/3`$.
The occupation loss below $E_F$ at $\mu=E_F$ is smaller than the gain above by monotonicity of the density of states. Hence $`\mu_T\le E_F`$. If $2T\le E_F$, testing at $\mu=E_F-2T$ gives at most $2\mu^{3/2}/3+T\sqrt{\mu+T}$, by bounding the positive tail by an exponential and applying concavity of the square root. This is no more than the target by integrating $\sqrt u$ on $`[E_F-T,E_F]`$. Otherwise using a Boltzmann upper bound on the entire occupation gives
$`\mu_T/T\ge\log[(4/(3\sqrt\pi))(E_F/T)^{3/2}]`$.
For $`1/2<T/E_F\le16`$ the argument of the logarithm is greater than $`1/96>e^{-5}`$. In all cases $`0\le E_F-\mu_T\le7T`$.

**Tail comparison.** Use the unshifted energies $a,b'$ of (5) in the continuum tail $S=S_{ab'}$ of (4). For the discrete sums use energies shifted up by $`E_F-\mu_T`$. Index folded weights by $y=mh,\ m\ge0$, the smaller interaction argument. Let ${\cal S}(t)$ be the discrete tail of the negative real propagator product for $mh\ge t$ with $`t>0`$. For like signs the two arguments of the propagators can be taken as $y+\delta,y-\delta$ up to exchange or overall reversal. For opposite signs both are $y+\delta$. The folded measure is $h/\pi$ for $m\ge1$. The possibly different multiplicity at zero is accounted for in the full nonnegative endpoint sum. We claim

```math
 {\cal S}(t)\ge S(t)-\frac{8\delta}{\pi t^2}.                    \tag{21}
```

For $t\le8\delta$ use positivity of the discrete tail and $S(t)\le 1/(\pi t)$. For larger $t$, center the two arguments at $y$ by removing the shifts. At a positive grid point the error in the product has magnitude at most
$(y-\delta)^{-2}-y^{-2}$ by the resolvent difference identity and $|G_a(y)|\le1/y$. Summing with step $h$ telescopes to an upper bound $h/(t-\delta)^2$ before division by $\pi$, since $y^{-2}\ge(y+h-\delta)^{-2}$. The centered rectangular sum differs from the integral on $`[t,\infty)`$ by at most $h/t^2$ before division by $\pi$. On each consecutive interval of length $h$ starting at $t$, the sample $\lceil t/h\rceil h+jh$ lies in that interval, and the absolute derivative is at most $2/u^3$. Finally changing both energies back in the integral costs at most $7T/t^2$, using the same $2/u^3$ bound for the common energy derivative. Since $`2(8/7)^2+2+7/\pi<8`$, (21) follows.

**Weights.** Use the continuous positive-frequency Lindhard formula with Fermi occupations to interpolate the nonzero Matsubara values of $w_q$ in Sec. 4. For $`q>0`$ the limit at zero is the static value by monotone convergence of the bubble integral (the coincident-energy plane has zero volume). The same $P_0/t^2$ bound holds by the fixed number equation. The folded weight after division by $g^2 U(q)U(r)$ is $`w_q(t)w_r(t)`$ for like signs. For opposite signs it is the average of $`w_q(t)w_r(t+h)`$ and $`w_q(t+h)w_r(t)`$. In both cases its derivative is at least

```math
 \frac{(D^2)'(t)}{(1+P_0H_0)^3}
 \left(1-\frac{3P_0 f}{t^2}-\frac{3\delta}{t}\right)_+ .          \tag{22}
```

Indeed the two denominators at $t+h$ admit the same upper bounds as at $t$. The undifferentiated $F(t+h)\ge D(t)$ and
$D'(t+h)\ge(1+h/t)^{-3}D'(t)$ termwise. Thus the two derivative contributions retain at least the fraction
$`[1+(1+h/t)^{-3}]/2\ge 1-3\delta/t`$. Combine this with the convexity estimate of Sec. 4, using nonnegativity when the bound is vacuous.

Summation by parts gives the weight at zero times the full tail plus the integral of the derivative against ${\cal S}(t)$. Discard the endpoint. Combine (21)–(22) using $`0<S(t)\le1/(\pi t)`$. Relative to the continuum comparison in Sec. 4 the extra loss in the integrand, after taking out the common denominator, is at most
$11\delta(D^2)'/(\pi t^2)$.
Integrating gives $22\delta J_3$ and the Coulomb average multiplies this by $1/2$. Cauchy-Schwarz gives $`J_3\le\sqrt{J_2J_4}`$, proving (20). The finite-temperature angular integrals in (20) are absolutely convergent. The spatial two-pole integral bounds $X$ after using the summable absolute frequency bound at fixed $T$. In the separate sign test for $Y$, the outer interaction at nonzero frequency can have a forward $1/q^2$ pole. The statement for that graph is pointwise wherever finite. No fixed-radius angular integral of that pole is needed. The full equation integrates the radial momentum too.

## 9. A normalized Rayleigh-quotient bound for the full interaction

A fixed-radius value does not specify the size of an operator. Here is a check that the crossed contribution can already be large on a finite volume of the actual pair measure. Continue with fixed-density free lines and dynamical Lindhard screening as in (20). In $`d\mu=|G_{\mu_T}^{\rm free}|^2dK`$, let $\psi$ be the indicator of $p\le R,\ |\omega|=\pi T$, divided by the square root of its mass $m_R$. Choose $`k\le R<L`$, with $L$ now a momentum. Define

```math
\begin{split}
 A_R&=\frac{k}{2R}-\frac{2k}{3\pi^2 L}
              \left(1+\frac{2}{1-(R/L)^2}\right),\\
 Q_R&=\frac{J_2^2}{J_2+3J_4(L+R)^4}
          -9P_0 f J_4-22\pi T\sqrt{J_2J_4}.
\end{split}
```

When both are positive,

```math
 -\langle\psi,(X+Y)\psi\rangle_\mu
 \ \ge\ -\langle\psi,X\psi\rangle_\mu
 \ \ge\ \frac{g^2 A_R Q_R}{(1+P_0H_0)^3}\,\frac{m_R}{\rho}.         \tag{23}
```

In particular the right side lower-bounds the operator norm of the explicit vertex correction on the doublet. The source in this test has no high-frequency tail. The internal integration in the diagrams still has its entire frequency range.

**Proof.** Take any two external momenta ${\bf a},{\bf b}$ in the ball. In (1) center the internal momentum as ${\bf u}={\bf p}-({\bf a}+{\bf b})/2$. Restrict to $|{\bf u}|\le L$ after summing over frequency, permissible by the sign test at each internal momentum. Both internal energies measured from $E_F$ have magnitude at most $(L+R)^2$. The tail (4) is at least $`1/[\pi t(1+(L+R)^4/t^2)]`$. In the proof of (20) use this estimate in the positive main term. The measure $(D^2)'dt/(\pi t)$ has mass $J_2$ and its $t^{-2}$ moment is $3J_4$ by integration by parts. Jensen's inequality for $1/(1+x)$ therefore gives the first term of $Q_R$. The other two terms are the same error bounds as in (20) before the spatial integration.

The angularly averaged integral of the two $U$'s, multiplied by $\rho$, is at least $k/(2R)$ before restriction, by the convolution in Sec. 3 and the mean reciprocal separation $1/\max(|{\bf a}|,|{\bf b}|)$. With ${\bf h}=({\bf a}-{\bf b})/2$, the product of the squared transfer lengths is at least $(u^2-h^2)^2$. The discarded outer integral thus costs at most

```math
 \frac{2k}{\pi^2}\int_L^\infty\frac{u^2du}{(u^2-R^2)^2}
 =\frac{2k}{\pi^2L}\sum_{j\ge0}\frac{j+1}{2j+1}(R/L)^{2j}.
```

For $j\ge1$ the coefficient is at most $2/3$, giving $A_R$. The bound on the angular average is uniform in the two external radii. Integrating twice in their pair measures and dividing by $m_R$ proves (23). The end terms are integrable on this ball at fixed positive temperature by local integrability of the external Coulomb pole, the internal frequency gap and the high-frequency convolution estimate of Sec. 7.

For the numerical lower bound put $w=E_F/T$. The estimates on $\mu_T$ in Sec. 8 give $`0\le (E_F-\mu_T)/T\le\gamma`$ with $\gamma=2$ for $w\ge1$ and $\gamma=5$ for $`1/16\le w<1`$. Indeed for $w\le2$ bound this difference by $`w-\log[4w^{3/2}/(3\sqrt\pi)]`$, a convex function, and test the endpoints of $[1/16,1]$ and $[1,2]$. For instance $`48\sqrt\pi<96<e^{4.9}`$ by the exponential series. With $s_i=iR/(128k)$,

```math
 \frac{m_R}{\rho}=\frac{4T}{k}\int_0^R\frac{p^2dp}{(\pi T)^2+(p^2-\mu_T)^2}
 \ \ge\ \frac{4w}{3}\sum_{i=0}^{127}
 \frac{s_{i+1}^3-s_i^3}
 {\pi^2+\max\{w(1-s_i^2),w(s_{i+1}^2-1)+\gamma\}^2}.                \tag{24}
```

This uses the maximum possible absolute energy displacement on each radial interval. The trial radii in the table were chosen to give useful lower bounds. There is no claim of optimization.

## 10. Numerical enclosures and interpretation

Take the [three-mode data of Cui et al., Eqs. (1)–(6)](https://arxiv.org/pdf/2607.18757), with $`m=2.1m_e,\ \epsilon_\infty=6.16`$, LO energies $(21.80,55.72,102.14)$ meV, TO energies $(1.24,22.39,73.24)$ meV and $`\Omega_*=84.26`$ meV. Compute $f$ directly from the rounded pole ratios. The unit inputs used here are $1$ hartree $=27.211386$ eV, $1$ bohr $`=5.2917721\,10^{-9}`$ cm and $k_B=0.08617333$ meV/K, taken as stated decimals. Thus $`q_*`$ in inverse bohr is $\sqrt{4.2(0.08426/27.211386)}$, $`k=(3\pi^2 n_{\rm cm})^{1/3}(5.2917721\,10^{-9})/q_*`$, and the physical $g$ lies between 5.978 and 5.979. Here $n_{\rm cm}$ denotes the numerical density in ${\rm cm}^{-3}$.

The finite computations give $`0.000268609469<f<0.000268609470`$, $`0.124779717961<B_*<0.124779717962`$, $`0.020298488730<D_*<0.020298488731`$ and $`1.102285220602<R_*<1.102285220603`$.

**Weak-coupling, zero-static benchmark.** The $b/d$ column bounds the limiting ratio of $`\log(E_F/T_1)`$ to $`\log(E_F/T_0^{\rm GW})`$. The last column encloses the limiting corrected eigenvalue at the GW crossing. The full expressions are (7), (11) and (12).

| Density in ${\rm cm}^{-3}$ | $E_F$ in meV, approximate | $b/d$ | $\Lambda_1(1/b)$ |
|---:|---:|---:|---:|
| $`1.6\,10^{13}`$ | 0.001103 | (1697, 1698) | (0.61819, 0.61820) |
| $10^{16}$ | 0.08060 | (196, 200) | (0.61940, 0.61947) |
| $10^{17}$ | 0.3741 | (88, 96) | (0.62075, 0.62134) |
| $10^{18}$ | 1.7364 | (38, 56) | (0.62126, 0.62713) |
| $`6.3\,10^{18}`$ | 5.9230 | (17, 198) | (0.60777, 0.64621) |

**Full $F$, physical $g$, free lines and dynamical RPA.** The two $x$ columns and the last column give strict **lower bounds on magnitudes** of the negative terms. Equations (9), (20) and (23) use different projections. The temperatures 0.17, 0.79 and 3.5 K include the approximate dilute and peak reference scales from [Cui et al., Fig. 5 and Sec. III E](https://arxiv.org/pdf/2607.18757). The other test points are illustrative.

| Density in ${\rm cm}^{-3}$ | $T$ in K | $-x_{\rm RPA}(0)$ | $-x_{\rm RPA}(T)$ | $R/k$ | $L$ | $-\langle\psi,X\psi\rangle_\mu$ |
|---:|---:|---:|---:|---:|---:|---:|
| $`1.6\,10^{13}`$ | 0.17 | 4.45 | 4.39 | 14 | 0.25 | 0.49 |
| $10^{16}$ | 0.79 | 4.38 | 4.11 | 2.5 | 0.27 | 1.09 |
| $10^{17}$ | 2 | 4.28 | 3.59 | 1.7 | 0.28 | 1.08 |
| $10^{18}$ | 3.5 | 3.91 | 2.75 | 1.2 | 0.31 | 1.05 |
| $`6.3\,10^{18}`$ | 3.5 | 2.72 | 1.85 | 1 | 0.39 | 0.42 |

**Verification.** Run `python3 -I -B -S verify_all.py` with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. The verifier uses rational endpoints, integer root brackets and the alternating Machin series for $\pi$. It checks the pole identity, the cancellation polynomial and a deliberately reversed sign, the one-mode constants and the numerical enclosures. The operator limits are analytic arguments. The verifier makes no test of convergence of the many-body expansion.

**What remains open.** At fixed $`f>0`$, the low-low first exchange is no longer zero at zero transfer frequency. The proof dropping that block fails, even if $f$ is numerically small. Also $g\simeq5.98$ is far from the proved limit. A large downward trial quotient with free lines cannot be transferred to the actual scGW eigenvector, which changes sign in frequency. The normal and screening response in (3) can matter at physical coupling. The physical onset shift still requires those terms, an evaluation on the full eigenproblem and higher-order control. No conclusion about phase coherence follows from this work.

