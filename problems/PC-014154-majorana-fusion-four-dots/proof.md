# PC-14154 · Matched Majorana pairing pulses in four dots

**Partial result.** In a closed four-dot model with fixed even total parity, a continuous pulse of duration $16\hbar/J$ gives a separation **greater than 0.49377** in the two odd-outcome probabilities. This holds for every static site detuning in $[-0.1J,0.1J]^4$, even with different errors on the two arms. The bound includes the full even sector, with no projection onto the two logical states in the dynamics. It holds both for a balanced hopping/pairing link and for a purely normal middle link. The verifier also encloses the Gaussian averages without sampling or cutting off the tails.

This is a conditional prediction. The problem asks for measurements on semiconductor devices. No new experimental data are reported here. In particular the pulse bandwidth, available link strength, isolation when off, initialization and measurement performance require device tests.

## Results one can test

Use the same preparation and the same physical chain-parity measurement in two arms. F prepares the inner and outer pairings before releasing the coupling. R prepares the left and right pairings. Write $q$ for the probability of odd parity on the left chain. In order $(ee,oo,eo,oe)$ the entire predicted distribution in each arm is

```math
(1-q,\ q,\ 0,\ 0).
```

The zero entries follow from the Hamiltonian and initialization. They provide an experimental check. Keep shots with unexpected outcomes. All probabilities include excited states unless a projector is specified. The intervals below are rounded outward. They are calculation bounds, with no statistical confidence level attached.

| Middle link | Arm | $q$ at independent Gaussian site noise, $\sigma=0.075J$ | $q$ for every static offset in the box | Gaussian mean leakage, upper bound | Gaussian mean infidelity, upper bound |
|---|---|---|---|---|---|
| Normal | F | [0.499377, 0.499388] | [0.493825775, 0.503752427] | 0.000202 | 0.000212 |
| Normal | R | [0.00000804, 0.00000811] | [0, 0.000046193] | 0.0000102 | 0.0000103 |
| Balanced | F | [0.499419, 0.499425] | [0.494759024, 0.503371359] | 0.00000658 | 0.0000157 |
| Balanced | R | [0.000000643, 0.000000656] | [0, 0.000001311] | 0.00000471 | 0.00000479 |

The F box bounds are close to optimal for these pulses. For instance, in site order and units of $0.1J$, the normal link gives $q\le 0.493833344$ at $(1,1,-1,-1)$ and $q\ge 0.503744858$ at $(1,-1,1,-1)$. Thus both extrema are pinned down to within $8\times10^{-6}$. The R maximum for that link is between 0.000046159 and 0.000046193. The high R witness has signs $(1,-1,-1,1)$. All witnesses in the transcript use the sum and difference coordinates defined below.

Two further checks address what the histogram can conceal.

* At time $12\hbar/J$, before the final release, the probability of failing the **joint** intended pair signs is below 0.0034 on both arms throughout the box. This is a diagnostic on the state. No intermediate measurement is inserted.
* At the end the infidelity to the intended pure state in the local energy bases is below 0.00029 throughout the box. In particular a completely dephased 50/50 mixture would fail this test. A parity histogram by itself cannot measure this fidelity.

## Relation to the sources

[Liu et al., Phys. Rev. B 108, 085437 (2023)](https://doi.org/10.1103/PhysRevB.108.085437), [full text and supplement](https://arxiv.org/pdf/2212.01653), Fig. 1 and Eqs. (2)–(6), already give the ideal crossed and reference statistics, an electrostatic protocol and numerical robustness studies. Their protocol orders a site-energy sweep and a middle-link cut differently. Their Fig. 3 uses sampled time-dependent noise and Fig. S2 studies sampled calibration errors including a 10% range. Here the nominal site potentials stay at zero. We steer the intrachain hopping/pairing imbalance and the middle coupling, with an exact finite-time turning condition. We give continuous-box extrema bounds and unbounded Gaussian expectation bounds for **this different pulse**, including actual chain parity and leakage. These results do not bound the original pulse under all the noise processes in that paper.

[Zatelli et al., Nature 660, 65–70 (2026)](https://doi.org/10.1038/s41586-026-11309-6), [arXiv version, Methods VII, Eq. (5) and Table 1](https://arxiv.org/pdf/2607.09511v2), measured coherent parity oscillations. Their simulation uses $`J=20\,\mu{\rm eV}`$ and site offset standard deviation $`1.5\,\mu{\rm eV}`$, motivating the ratio 0.075. The noise parameters there were chosen for qualitative agreement. Their intermediate dot is an extra degree of freedom. We assume a directly controllable effective bond and do not infer its attainable strength from that experiment. Their oscillations do not supply the two matched histograms computed here.

See also [Pita-Vidal et al., Sections 7.4.4–7.4.5](https://arxiv.org/abs/2512.23336v2) for the distinction between control and fusion tests, and [Tsintzis et al., Section VI.C and Appendix A](https://arxiv.org/abs/2306.16289) for the degeneracy-based ambiguity of fusion statistics. Even a successful experiment of this kind would not by itself establish topological protection, Majorana polarization or non-Abelian exchange. Ordinary two-level control can produce the same probabilities.

## Hamiltonian and controls

Measure energy in $J$ and time in $\hbar/J$. Use four spinless fermions in site order. Write $\delta_j$ for the actual fixed offset in these units. Up to a scalar the Hamiltonian is

```math
H=\sum_j\delta_j(n_j-\tfrac12)
 +\sum_{j=1}^3(t_j c^\dagger_{j+1}c_j+\Delta_j c_{j+1}c_j+{\rm h.c.}).
```

All amplitudes are real. Set

```math
t_1=t_3=1-z/2,\quad \Delta_1=\Delta_3=1+z/2,\qquad
t_2=x+y,\quad \Delta_2=x-y .
```

Take $y=x$ for a normal link or $y=0$ for a balanced one. Put $T=6$, $W=4$, $\omega=\pi/(4T)$ and $g=\pi\sqrt{63}/(8T)\simeq0.519492$. The time variable is $s$.

1. With $x=0,z=g$, prepare the product of the two lowest **even** states, including the actual offsets. For instance this assumes heralded even chain parities and relaxation within those parities. There is no assumption of an empty Fock vacuum or of noise resetting after preparation.
2. For $0\le s\le 2T$, use $x=g\sin\theta$, $z=g\cos\theta$. In the first half both arms have $\theta=\omega s$. In the second half F continues with $\theta=\omega s$ and R returns with $\theta=\omega(2T-s)$. After the common midpoint, the F and R schedules are related by interchanging $x$ and $z$.
3. For $2T\le s\le 2T+W$, multiply the values of $x,z$ at $2T$ by $1-(s-2T)/W$. This releases the prepared pairs into two nominal sweet-spot chains. Now fuse/read the two modes of each chain in the same way in both arms. With the middle bond off a common detuning or splitting ramp within each chain preserves its physical parity exactly. The reported state diagnostics are immediately before any such readout operations.

At $`20\,\mu{\rm eV}`$ this is about 0.53 ns excluding preparation and readout. The peak normal middle hopping is $`2gJ\simeq20.8\,\mu{\rm eV}`$ and the largest shifts of the outer bond amplitudes are about $`5.2\,\mu{\rm eV}`$. These are demanding design specifications. We allow changes of slope and assume no filtering delay.

## Exact pairing dynamics

Use Pauli operators with $`Z_j=1-2n_j`$ and $`c_j=(\prod_{k<j} Z_k)(X_j+iY_j)/2`$. A bond is $(t+\Delta)XX/2+(t-\Delta)YY/2$. Let

```math
B_L=-X_1X_2,\quad B_R=-X_3X_4,\quad
P_L=Z_1Z_2,\quad P_R=Z_3Z_4,\quad D_a=B_aP_a,
\qquad A=-X_2X_3,\quad C=Y_2Y_3 .
```

$B_a=+1$ selects the unexcited bond at its sweet spot. $P_a$ is physical parity everywhere. The four nominal end modes in order are $`X_1,Z_1Y_2,Z_1Z_2X_3,Z_1Z_2Z_3Y_4`$. Their bilinears $`i\gamma_j\gamma_k`$ for $12,34,23,14$ are respectively $`D_L,D_R,A,A D_LD_R`$. These identities follow by Pauli multiplication. In particular $D_a$ and $P_a$ agree on the sweet-spot ground space but can disagree during a pulse. All terms preserve $`P_LP_R`$. In the even sector $`P_L=P_R`$ and $`C=A Z_1 Z_4`$.

Label the eight states by the signs $(p,b,c)$ of $`(P_L,B_L,B_R)`$. Choose the all-positive vector as the product of $(|00\rangle-|11\rangle)/\sqrt2$ on the two bonds. Obtain the other signs by acting with $`A,Z_1,Z_4`$, respectively. These commute, each flips just its own sign and all squares are one. In this basis

```math
H=-(B_L+B_R)-\tfrac z2(D_L+D_R)-xA+yC
   -\tfrac12\sum_j\delta_j Z_j .
```

At zero detuning $`B_L B_R=+1`$ is invariant from the input. On that four-dimensional block, two independent Pauli pairs are $(A,D_L)$ and $(C,B_L)$. Within each pair the operators anticommute and across pairs they commute. The joint signs of $`D_L,B_L`$ label all four basis states once. With the above phases the Hamiltonian is the sum

```math
H_{\rm pair}=-x X-z Z,\qquad H_{\rm bulk}=y X-2 Z
```

on separate factors. This factorization is exact even when $y=x$. The initial state is $Z=+1$ on each.

On each turn use the rotating frame $\exp(-i\theta Y/2)$ for the first factor. Its Hamiltonian becomes $-gZ-\dot\theta Y/2$. The exponential over time $T$ equals $-I$ for **either direction** since

```math
(gT)^2+(\omega T/2)^2=\pi^2.
```

Thus the first factor tracks the intended eigenvector exactly at both turn endpoints. At $2T$ it has $A=+1$ in F or $D_L=+1$ in R, and the complementary pairing sign agrees because $`B_LB_R=+1`$. Release preserves that eigenvector. Since $`P_L=D_L B_L`$, F has $q=1/2$ regardless of bulk evolution. R has $q$ equal to the final bulk excitation probability, exactly zero for a balanced link. This also explains why modeling an arbitrary normal link by the logical spin alone could give a misleading reference. The turning argument generalizes to any $`T>0`$ with $gT=\pi\sqrt{m^2-1/64}$ for a positive integer $m$. The noise bounds below concern only the stated parameters.

## Certificate for detuning noise

The rest of the proof gives a reproducible finite computation. All inequalities used for the bounds in the verifier use integers and rational numbers. The state approximation is a polynomial with a rigorously bounded differential-equation residual. Evaluating only a grid of offsets or time points would not suffice here.

### Coordinates and observed events

Define

```math
u=(u_{L+},u_{L-},u_{R+},u_{R-})
=5(\delta_1+\delta_2,\delta_1-\delta_2,\delta_4+\delta_3,\delta_4-\delta_3).
```

The box becomes two independent diamonds $`|u_{a+}|+|u_{a-}|\le1`$. For independent centered Gaussian $\delta_j$ of standard deviation $3/40$, the four $u$'s are independent centered Gaussians of variance $v=9/32$. Their one-coordinate moment $m_k$ is zero for odd $k$, $m_0=1$ and $`m_{k+2}=(k+1)v m_k`$ by integration by parts. For a monomial $u^\alpha$ its Gaussian RMS is $`w_\alpha=\sqrt{\prod_j m_{2\alpha_j}}`$.

On the column $(p,b,c)$, the diagonal of $-H$ is $(b+c)(1+pz/2)$. The other entries go to the following signs.

| Destination | Entry of $-H$ |
|---|---|
| $(-p,b,c)$ | $x$ |
| $(-p,-b,-c)$ | $-y$ |
| $(p,-b,c)$ | $u_{Lp}/10$ |
| $(p,b,-c)$ | $u_{Rp}/10$ |

For example $`Z_2=P_L Z_1`$ and $`Z_3=P_R Z_4`$. The verifier independently applies ordered fermionic creation and annihilation operators to check the Hamiltonian columns. In a coefficient of degree $d$ in $u$, only $bc=(-1)^d$ is needed. This follows from the initial expansion below and the two single-sign flips in the table. Thus four coefficients per multi-index suffice, with the sign bits of $p,b$ in order $++,+-,-+,--$.

At $s=12$ the tested joint signs are $`(A,AD_LD_R)=(+,+)`$ in F and $`(D_L,D_R)=(+,+)`$ in R. Both fail on $bc=-1$. On $bc=+1$, F failure projects onto the antisymmetric combination of $p=\pm$ for each $b$, while R failure means $p\ne b$.

For the final diagnostics, in sector $p$ each separated chain has Hamiltonian $`-B_a-(u_{ap}/10)Z_{\rm outer}`$, with $Z_{\rm outer}$ the flip of the corresponding bond sign. Call the product of its two local lower eigenvectors $G_p(u)$, continued from the chosen positive-bond basis vector with positive overlap. Leakage means probability outside their two-dimensional span, including either local excitation. Infidelity means one minus squared overlap with $`(G_++G_-)/\sqrt2`$ in F or $G_+$ in R. The probabilities are computed per offset and then averaged where indicated. In particular this is a noise-dependent local basis. The physical event $oo$ just means $p=-$ in either basis. The certificate never renormalizes on the two lower states.

### Initial and final local rotations

In the ordered bond-sign basis the real orthogonal rotation to the eigenvectors of $-a B-r Z_{\rm outer}$, $`a>0`$, has columns $(\cos h,\sin h)$ and $(-\sin h,\cos h)$ for $h=\tfrac12\arctan(r/a)$. Here $a=1+g/2$ at preparation with $p=+$ and $a=1$ at the end. The inverse rotation on final amplitudes uses $-h$. The scalar generating function for the first column is

```math
f(t)=\exp(i\arctan(t)/2)=(1+it)^{1/4}(1-it)^{-1/4},\quad t=r/a .
```

Use continuous powers from zero. From $2(1+t^2)f'=if$, its coefficients $i^j a_j$ satisfy $a_0=1$, $a_1=1/2$, $`(j+1)a_{j+1}=a_j/2+(j-1)a_{j-1}`$. Taking the real part for even indices and the imaginary part for odd indices gives the signs in `amplitudes`.

Here is a global Taylor remainder bound, also valid in the Gaussian tails. For real $t$, Leibniz's formula gives

```math
|f^{(j)}(t)|/j! \le h_j=\binom{2j}{j}/4^j .
```

Indeed the two power moduli cancel in the product and each derivative contributes an inverse factor of modulus at most one. The absolute binomial coefficients for either exponent are bounded by the coefficients of $(1-s)^{-1/4}$. Multiplying these majorants gives $(1-s)^{-1/2}$. A real two-vector rotation acts as complex multiplication, so the derivative bound is also an operator-norm bound. Apply Taylor's theorem along the line scaling both rotation arguments from zero to $`(t_L,t_R)`$. The tensor-product remainder after orders $0,\ldots,n-1$ is bounded by

```math
\sum_{j=0}^n h_j h_{n-j}|t_L|^j |t_R|^{n-j},\qquad
\sum_{j=0}^n h_j h_{n-j}=1 .
```

Take total degree $M=10$. Initially $`1/(10+5g)<0.08`$, so for $n=11$ use $0.08^n$ on the box and $0.08^n\sqrt{m_{2n}}$ in Gaussian RMS. For a final monomial $u^\alpha$ use $n=M+1-|\alpha|$, $`t_a=u_{ap}/10`$. The box multiplier is $10^{-n}$. The Gaussian multiplier, including the monomial, is at most

```math
10^{-n}w_\alpha\sqrt{m_{2(L+n)}/m_{2L}},\qquad
L=\max(\alpha_{Lp},\alpha_{Rp}).
```

This follows by assigning each successive extra power to the largest available exponent, since a squared-norm moment ratio is $(2k+1)v$ at exponent $k$. After $j$ assignments no exponent can exceed $L+j$. Sum these bounds times absolute coefficient masses. The exact rotations are unitary, so the pre-existing state error adds without amplification.

### Continuous-time propagation and error

Use the Euclidean state norm, either uniformly on the box or in RMS over the Gaussian variables. For any continuous piecewise differentiable approximation $V$ to the solution of $\psi'=iK\psi$, $K=-H$, the error at the end is at most

```math
\|\psi(0)-V(0)\|+\int\|V'-iKV\|\,ds .
```

Indeed the difference propagated back by the exact unitary has derivative equal to the propagated residual up to sign. Integration and the triangle inequality give the claim in both norms. First replace the two controls by local polynomials, applying this same estimate to exact normalized solutions to bound the replacement. The remaining residual uses those polynomial controls.

On each of 16 unit intervals let $\tau\in[0,1]$ be local time. `step` builds $`V=\sum_{n=0}^{25} V_n(u)\tau^n`$ with the previous endpoint as $V_0$. For $`n<25`$ compute

```math
V_{n+1}=\mathrm{round}_Q
 \left[\frac{i}{n+1}\,\Pi_{\le10}\sum_{j=0}^{\min(n,12)} K_j V_{n-j}\right],
\qquad Q=10^{24}.
```

Here $K_j$ is the coefficient of $\tau^j$, $\Pi$ discards higher monomials and rounding is componentwise to within $1/Q$. The signs in the table give the sparse multiplications. The endpoint is summed exactly. The program covers every residual term as follows.

1. The matched coefficients leave rounding defects only. Multiplication by $n+1$ in the derivative is canceled on integration by $`\int_0^1\tau^n\,d\tau`$.
2. For a coefficient in $V_n$, the omitted time products with $j+n\ge25$ have deterministic column sum bounded by $`2|x_j|+|z_j|+2\,{\bf1}_{j=0}`$. Sum these bounds and multiply by the coefficient mass $|\Re|+|\Im|$ and $1/(n+1)$, which overbounds the time integral. Use $w_\alpha$ additionally in RMS. Include the two noise shifts for $n=25$, $`|\alpha|<10`$ with combined factor $1/5$ on the box and at most $3w_\alpha/5$ in RMS since $`(2M+1)v<9`$.
3. At $|\alpha|=10$ all noise shifts are omitted, counted once for the whole time polynomial of that entry. If its complex coefficients are $d_j$, the integrated absolute value is at most

```math
\left(\sum_{j,k=0}^{25}
\frac{\Re(d_j\overline{d_k})}{j+k+1}\right)^{1/2}
```

by Cauchy–Schwarz. `integrated_abs` evaluates the quadratic form with a common integer denominator and rounds the square root up. Multiply by $1/5$ for the box, or by $`w_\alpha\sum_{i=Lp,Rp}\sqrt{(2\alpha_i+1)v}/10`$ in RMS. This time integration avoids a large loss from bounding rapidly oscillating coefficients separately.

All weighted sums use upward integer bounds, including for square roots. More precisely, `roots` takes one plus the integer square root of the floored scaled square. The scale for monomial weights is $10^{12}$. Norm errors are accumulated as fractions.

For clarity, the additional $10^{-12}$ state allowance in each run covers the following small errors. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows from the tangent addition formula with the quarter-angle in $(0,\pi/2)$. The first 30 alternating terms have combined error below $10^{-39}$. The integer square root for $\sqrt{63}$ is accurate to $10^{-30}$, so the error in $g$ is below $10^{-30}$. The series through degree 35 for sine and cosine at a step start has remainder at most $1.6^{36}/36!$. Local degree 12 expansions of the controls have remainder below $0.14^{13}/13!$, as the frequency is below 0.14 and the amplitude below one. With coefficient rounding, either control differs by less than $10^{-20}$ uniformly, including the linear release. The corresponding generator norm error is at most three times this. The initial coefficient perturbation from $g$ is below $1/Q$ by differentiation of $(10+5g)^{-d}$ for $d\le10$ and is covered together with nearest rounding by the two-component allowance.

There are $L_s=4\binom{14}{4}$ stored slots per complex coefficient array. Every retained monomial has RMS below 46 by the same increasing moment ratios. The box bound is one. A common upper bound on rounding and control errors is

```math
\frac{46\cdot 2 L_s}{Q}
\left(16\cdot25+\binom{12}{2}+1\right)+48\cdot10^{-20}<10^{-12}.
```

Here the binomial counts possible final rotation terms per input coefficient. No floating-point ODE solver, random-number generator or external library enters these bounds.

### From states to certified ranges

For each event with orthogonal projector $E$, `polynomials` forms the polynomial $`\|EV\|^2`$, using the failure subspace for infidelity. With state error at most $\epsilon$, the square roots of the exact and approximate probabilities differ by at most $\epsilon$, by the reverse triangle inequality. This also holds for square roots of expectations in the combined RMS space. Therefore for approximate bounds $[l,h]$ one may use

```math
\left[\max(0,l-2\epsilon\sqrt{\max(l,0)}),\quad
h+2\epsilon\sqrt h+\epsilon^2\right].
```

For F parity use $\langle V,(E-I/2)V\rangle$ and add $1/2$ back. Since the operator norm is $1/2$ and the exact state is normalized, the error is at most $\epsilon+\epsilon^2/2$. This avoids assuming that $V$ is normalized.

`avg` integrates the degree-at-most-20 polynomials by the Gaussian moments above. `uniform` splits each diamond into four triangles by the signs of its two coordinates. On the positive triangle $(a,b)$, $a,b\ge0$, $a+b\le1$, use the Bernstein basis of degree $d=10$,

```math
\binom{d}{i,j,d-i-j}a^i b^j(1-a-b)^{d-i-j}.
```

These functions are nonnegative and sum to one. In the expansion of $a^k b^l$ in this basis, the coefficient at index $(i,j)$ is $`(i)_k(j)_l/(d)_{k+l}`$, with falling factorials and zero for insufficient indices. This follows by expanding $a^k b^l(a+b+1-a-b)^{d-k-l}$. Use the product basis for the two triangles, inserting coordinate signs in each monomial. Min and max of the resulting coefficients bound the range. The absolute sum of terms with degree above ten on either triangle is subtracted and added as a tail bound. The same calculation restricted to vertices gives attainable one-sided witnesses, since at a vertex just one basis function is one. This is a continuum enclosure. No convexity of the physical probability was assumed.

The printed box and Gaussian intervals follow by the stated probability inequalities. In particular, the minimum of the two F lower bounds minus the maximum of the R upper bounds exceeds 0.49377. This bounds total variation distance because only $ee$ and $oo$ occur.

## Other errors and a matched readout test

**Additional intrachain fluctuations.** Here is a separate, coarser extension for the physical parity histogram. After the same specified state preparation, add independent centered Gaussian offsets of equal standard deviation $s_0=0.07/20$ to the four outer $`t_j,\Delta_j`$ for the entire 16 time units, independent of the site offsets. This scale also comes from [Zatelli et al., Table 1](https://arxiv.org/pdf/2607.09511v2). The four resulting coefficients on the two $XX$ and two $YY$ terms are independent, each of variance $s_0^2/2$. More generally it suffices to assume independent centered coefficients in that Pauli basis of those variances.

To bound the change, vary one coefficient $\lambda$ of an operator of norm one with all others fixed. Differentiating the propagator integral equation inserts the operator once or twice between unitaries. At duration $L$ the state derivatives have norms at most $L$ and $`2\int_0^L s\,ds=L^2`$. For the expectation of $E-I/2$ the second derivative thus has absolute value at most $2L^2$. Taylor's theorem and centering give a change of the mean of at most $L^2\mathrm{Var}(\lambda)$. Average over coordinates in succession. The total per arm is at most $2\cdot16^2s_0^2=0.006272$. With either site-noise model the separation of the mean outcomes remains above 0.48122 (for the Gaussian case use its own, larger tabulated gap). This extension does not cover a change in preparation, a residual middle link, filtering, or errors correlated with the prepared state.

**Measurement design.** Randomly interleave F and R. Herald $ee$ before choosing the arm and apply the common first turn. After release, use one fixed parity-to-charge or capacitance ramp and one fixed classifier, calibrated on both parities. Record all attempts, herald failures, ambiguous outcomes and global parity changes by arm. Run hold-time, link-off and repeat-read controls to estimate assignment, drift, exchange and poisoning. Do not silently condition the final frequencies on the measured total parity. Report counts with flags separately. An excess of flags can invalidate the two-state description. The following count calculation is an example of testable performance requirements, with no claim that an instrument meets them.

Suppose that for the box model without the additional coupling fluctuations each final recorded $oo$ indicator has conditional mean within $0.01+\ell$ of its physical probability, where $\ell$ is that arm's box leakage upper bound. For example, a classical parity assignment channel on the two lower states with at most 1% error and arbitrary reports on excited states suffices if the measurement is block diagonal between those subspaces. The condition needs separate validation if coherences affect the meter. Each flag counts as zero for this indicator and is also tallied. Use 20,000 initialized trials per arm. With failure probability below 0.0005 the F frequency lies in $[0.468,0.530]$ and R is below 0.026.

Indeed, for any conditional Bernoulli variable $Y$ of conditional mean $p$, the conditional log moment generating function of $Y-p$ vanishes with its first derivative at zero and has second derivative at most $1/4$ (the variance of a tilted Bernoulli). Its value at $\lambda$ is at most $\lambda^2/8$. Iterating this bound and applying Markov's inequality at $\lambda=4a$ to either sign gives a two-sided deviation bound $2e^{-2na^2}$ around the average conditional means. Use $a=0.015$, $n=20000$, union bound over arms and $`4e^{-9}<0.0005`$. The intervals follow by adding the assignment and leakage allowances. This checks for a large contrast. Resolving the very small predicted R error itself would require much better calibration and many more trials.

Parity statistics alone leave a coherence ambiguity. A useful additional experimental control would be to map the crossed eigenbasis back to the chain basis before reading, with independently calibrated analysis pulses and an intentionally dephased comparison. At zero detuning with a balanced link one can start at $x=g,z=0$ by reversing the linear release and run the two turns from $\theta=\pi/2$ to $0$, then release $z$. The rotating-frame argument maps the F target to $ee$ up to phase. The equal incoherent mixture stays maximally mixed in the logical subspace. This ideal control does not claim noisy tomography or establish anyonic statistics uniquely.

## Reproduction and limitations

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -S -B verify_all.py` with Python 3.8 or newer. The accompanying `verification_output.txt` is standard output. All displayed interval endpoints round outward. The program rejects optimized mode. Besides the fermion-column checks, it requires the F criterion to reject two controls. Removing the middle coupling leaves $P_L$ conserved from $ee$ and forces $q=0$. Complete dephasing of the balanced F target yields $q=1/2$ but infidelity $1/2$. Both fail for the expected reasons.

The analysis is restricted to a quadratic, real four-site model, fixed total even parity, the specified preparation and controls, and the stated noise laws. It provides neither a general guarantee for arbitrary nominal couplings nor an inference from previously published shots. Establishing the matched distributions on a physical device remains open here.

STATUS: PARTIAL
