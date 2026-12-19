# PC-11381 — A force pulse, a heating budget and a joint quadrature test

**Partial result.** There is a constructive sufficient condition in a two-coordinate model. No joint motional data were supplied or taken. Whether an apparatus can meet the noise, control and measurement requirements together remains open.

## Results and comparison

Let $B=(|10\rangle+|01\rangle)/\sqrt2$ in the **bare local shallow** Fock basis. Throughout, fidelity means $F_B=\langle B|\rho|B\rangle$, without a square root or conditioning on excitation number. The construction uses equal masses, opposite charges, identical weak static cubic terms and two force channels programmed with the same waveform. No qubit, ideal input phonon, rotating-wave approximation, or number cutoff on the physical state is required.

* At $\omega=628\ {\rm rad/s}$, the force pulse lasts $56/\omega$ (about 89 ms). Including expansion, exact transverse Coulomb interaction and the error allowances below, the vacuum-input, zero-diffusion guarantee is $F_B\ge 0.977626$. The conservative bound with independent thermal inputs of mean at most 0.02 each is as follows. Rates count added **shallow** phonons per second per oscillator.

| Rate bound | 0 | 0.10 | 0.20 | 0.50 | 0.90 | 0.95 |
|---|---:|---:|---:|---:|---:|---:|
| Lower bound on $F_B$ | 0.939664 | 0.893724 | 0.847533 | 0.708603 | 0.527106 | 0.505085 |

* With 80% calibrated pure-loss readout, the paired quadrature test below lower-bounds the **pre-compression** fidelity without assuming weak leakage. Under the stated error model a sample score above 0.591 in 150,000 trials certifies $`F_B>1/2`$ at one-sided 99% confidence. At rate at most 0.15 and initial means at most 0.02 the model gives at least 99% probability of passing. These are prospective guarantees.
* An exclusion in the other direction holds for sufficiently noisy expansion, regardless of the subsequent deterministic force pulse. Separately, there is an exact heating threshold for a phase-corrected harmonic half swap supplied with one phonon. An uncorrected symmetric harmonic swap starting from a localized phonon cannot exceed $1/2$ fidelity with $B$.

[Grochowski and Romero-Isart, Secs. III, V and VI A, especially Fig. 5 and Eqs. (26)–(33)](https://arxiv.org/abs/2606.10042) already proposed direct cubic-plus-linear preparation and reported about 96% in a representative two-particle optimization with $\eta=0.04$, $g_\omega\simeq+0.5$ and duration $18\pi/\omega$. Their Fig. 4 noise curves concern single-mode Fock preparation. The pulse here has comparable duration and the same dimensionless cubic coefficient. **The sign and magnitude of the interaction differ** ($g_\omega=-0.6$ in their bare-frequency convention). There is no claim of beating the optimum for their parameters. The additions are a reproducible sufficient construction with a full-space error certificate, two-mode heating bounds and a test for the specified coherence. Equation (2) specifies the static potential even at large displacement.

The surrounding evidence has different scopes. [Penny, Pontin and Barker](https://doi.org/10.1103/PhysRevResearch.5.013070) measured sympathetic cooling and squeezing of Coulomb-coupled particles. [Li and Yin](https://doi.org/10.1088/1674-1056/ad3229) proposed cavity-assisted entanglement. [Pontin et al.](https://doi.org/10.1103/t33b-f1b2) studied optically mediated strong coupling, and [Deplano et al.](https://arxiv.org/abs/2602.03456) reported mechanical–optical entanglement. [Chou et al.](https://doi.org/10.1038/s41467-025-56454-0) used qubits with acoustic resonators. None of those demonstrations supplies the joint measurement requested in [PC-11381](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11381).

## 1. Model, scales and pulse

Use dimensionless time $t=\omega t_{\rm lab}$, energy $\hbar\omega$, length $X_\omega=\sqrt{\hbar/(m\omega)}$, and $`[x_i,p_j]=i\delta_{ij}`$. Write

```math
 Q=(x_1+x_2)/\sqrt2,\qquad Y=(x_1-x_2)/\sqrt2,
 \qquad M=Q^2+Y^2 .
```

For centered coordinates in the moving frame below use the same letters. $`B=|1\rangle_+|0\rangle_-`$, where both normal-mode Fock bases use the bare frequency. Thus the desired coherence can be made by directly exciting the symmetric oscillator with the relative mode participating in the nonlinear dynamics.

Fix $\alpha=\Omega/\omega=800$, $\eta=1/25$, $\delta=X_\omega/R\le36\cdot10^{-6}$, and $`|q_1 q_2|/(4\pi\epsilon_0 m\omega^2R^3)=3/10`$, with $`q_1q_2<0`$. After removing a constant the attractive transverse interaction is

```math
 U(Y)=\frac{3}{10\delta^2}\left[1-(1+2\delta^2Y^2)^{-1/2}\right],
 \qquad 0\le \tfrac3{10}Y^2-U(Y)\le\tfrac9{20}\delta^2 Y^4 .                  \tag{1}
```

The bounds follow from the first two Taylor remainders on the nonnegative real axis. Keeping the diagonal softening or stiffening together with the cross term is essential. Here the transverse squared frequencies in units of $\omega^2$ are 1 and 1.6 before the cubic is included. Longitudinal binding is an assumption. For example, equal longitudinal trap frequencies $\nu_z$ would require $`\nu_z^2>1.2\omega^2`$ for positive relative curvature at this equilibrium, by differentiating the attractive potential along the separation twice. The trap centers must also compensate the static attraction. Axial excitation, collisions and other modes are outside this reduction.

For orientation, $m=5.9\cdot10^{-19}$ kg and charges $\pm e$ give $`R\simeq14.90\,\mu{\rm m}`$, $X_\omega\simeq0.5335$ nm, $\Lambda=\eta\hbar\omega/X_\omega^3\simeq1.74\cdot10^{-5}\ {\rm N/m^2}$ and a unit of force of about $1.24\cdot10^{-22}$ N. Rounded SI values are illustrative. The dimensionless conditions define the calculation.

Start with a product of thermal states of the bare tight traps, means at most $\bar n$. Its joint vacuum weight is at least $(1+\bar n)^{-2}$. In expansion and compression the local Hamiltonian is $(p^2+\alpha x^2)/2$ for $`\tau=\pi/(2\sqrt\alpha)<0.056`$, with (1) present. Without (1), the phase-space map is $(x,p)\mapsto(p/\sqrt\alpha,-\sqrt\alpha x)$. It maps tight to shallow Fock states on expansion and shallow to tight on compression, giving identical quarter-turn phases on the two sites.

During preparation the local potential is

```math
 V_i(x,t)=x^2/2+\eta x^3 c(x)+f_i(t)x+b_i(x),\qquad
 |b_i(x)|\le10^{-10}|x|^4.                                                \tag{2}
```

Take a smooth static $0\le c\le1$ equal to one for $|x|\le36$ and zero for $|x|\ge40$. For definiteness allow smooth compactly supported $b_i$, including zero. This avoids specifying a quantum evolution down an unbounded cubic potential. The bound on higher terms is sufficient and quite stringent. Other completions or calibration errors are allowed when covered by the integrated norm budget below. The actual potential near the explored region would have to be established.

The two signed potential slopes are identical. The mechanical forces are $`-f_i\hbar\omega/X_\omega`$. The complete integer lists $S,V$ are given in the appendix and at the start of the accompanying verifier. To reproduce the waveform, for each segment $a=0,\ldots,69$ put $z=5t/4-a\in[0,1]$ and define

```math
 L_X(t)=10^{-7}\left[(1-z)^2X_a/2+(1/2+z-z^2)X_{a+1}+z^2X_{a+2}/2\right].
```

Use $s=L_S$, $v=L_V$, and

```math
 d=\frac{2s}{3\eta},\qquad f_1=f_2=v-d-3\eta d^2-\ddot d .                 \tag{3}
```

The piecewise quadratic $d$ is continuously differentiable with $d=\dot d=0$ at both ends. Its second derivative is piecewise constant. Values at isolated switches are immaterial. The spline weights are nonnegative and sum to one. Bounding each spline by its largest neighboring coefficient and using its exact second difference gives $`|d|<7`$ and $`|f_i|<28.797`$. Finite bandwidth and pulse rounding in hardware require separate calibration.

Translate both sites by $d$ and boost by $\dot d$. Substitution of $`x_i=y_i+d`$, $`p_i=p_{y_i}+\dot d`$ in the action and removal of a total time derivative gives the inertial potential $`\ddot d\,y_i`$. The linear coefficient becomes $v$, the additional quadratic coefficient is $3\eta d$, and $Y$ is unchanged. There is no physical modulation of the harmonic coefficient in (2). Define $`A=a_++a_+^\dagger=\sqrt2 Q`$, $`D_-=a_-+a_-^\dagger=\sqrt2 Y`$, and $`N=n_++n_-`$. Dropping scalars, using (1) to second order and initially setting $c=1,b_i=0$ gives the **trial** Hamiltonian

```math
 H_0=N-10+\tfrac3{20}D_-^2+\tfrac1{100}(A^3+3AD_-^2)
             +s(A^2+D_-^2)+vA .                                         \tag{4}
```

The constant $-10$ merely changes phase. The pulse was found by numerical optimization in this frame, penalizing high occupations. Only the fixed waveform is used in the proof.

## 2. Propagation and error certificate

The independent equal white-force noises add

```math
 -g(t)\sum_i [x_i,[x_i,\rho]],\qquad 0\le g(t)\le g_* = \Gamma/628
                                                                            \tag{5}
```

to the dimensionless master equation. Indeed $`-[x,[x,(x^2+p^2-1)/2]]=1`$, so $\Gamma$ is the added number per second in the **shallow** units. With the optical length in the denominator of Eq. (23) of [the proposal](https://arxiv.org/abs/2606.10042), the corresponding rate is $\Gamma/800$. Any scalar shift of a position operator cancels from its double commutator. Thus $M$ in the driven stage always uses centered coordinates. Heating due to the Hamiltonian itself is excluded from this rate definition.

### A comparison inequality

Let $w$ be any continuous piecewise smooth trial vector with correct unit initial vector. It need not stay normalized. Use the actual Hamiltonian $H$ in a consistent phase convention and let $B_f$ be the unit target with an arbitrary global phase. Write

```math
 e=\|w(T)-B_f\|+\int\|\dot w+iHw\|dt,\quad
 I=\int\|Mw\|dt,\quad J=\int\langle w,Mw\rangle dt .
```

For initial vacuum the unconditional output satisfies

```math
 F_{B_f}\ \ge\ \left[1-\tfrac12(e+g_* I)^2-g_*J\right]_+^2 .             \tag{6}
```

Here is a derivation, also specifying the white-noise limit used. Alternate Hamiltonian evolution over a short interval $h$ with independent Gaussian momentum kicks of variance $2g h$ per site in the centered frame. Their mean **amplitude** operator is $\exp(-g h M)$. Averaging squared overlaps dominates squaring the averaged amplitude by Cauchy–Schwarz. This selects a single contraction evolution without postselection. It suffices to prove the estimate for arbitrarily fine splittings. They yield (5) by Gaussian averaging. Equivalently one can take the trace-norm limit of the kick model as the noise convention. For (1)–(3) its existence can be seen by removing cumulative kicks by a momentum translation. The remaining harmonic oscillator has a time-dependent linear momentum term with stepwise Brownian coefficient. Under refinement that coefficient converges uniformly almost surely for continuous Brownian paths with time parameter $2\int g$. Forced harmonic propagators converge strongly since their displacements and phases are integrals of the coefficients and their products. The other potentials in the laboratory frame are bounded perturbations after the linear force is included in the harmonic propagator. The iterated interaction-picture series converges by the exponential series bound, giving the same strong limit. Bounded convergence then gives the averaged state limit, first for pure states and then for mixtures. Deterministic frame changes or scalar kick phases leave each random density operator unchanged.

In detail, let $C_k$ be the mean contraction per step, $`z_m=B_f`$, $`z_k=C_k^*z_{k+1}`$ and $`r_k=w_{k+1}-C_k w_k`$. On the smooth trial path,

```math
 r_k/h\to\dot w+iHw+gMw,\qquad
 (w_k-C_k^*w_{k+1})/h\to-\dot w-iHw+gMw .
```

Use steps split at all knots, with interval averages for the rate. The expansions hold in norm by first-order differentiation on the trial vectors (polynomials times Gaussians or harmonic images thereof). The remainders sum to zero in the limit by piecewise smoothness and bounded rates. Put $`b=\|\dot w+iHw\|+g_*\|Mw\|`$, $`d_f=\|B_f-w(T)\|`$. Backward contraction gives $`\|z(t)-w(t)\|\le d_f+\int_t^T b`$ in the limiting estimate. Telescoping gives the mean target amplitude as
$`\langle B_f,w(T)\rangle-\sum_k\langle z_{k+1},r_k\rangle`$.
Replacing $z_{k+1}$ by $w_{k+1}$ costs at most $d_f\int b+(\int b)^2/2$ in the limit. The real part of the remaining sum tends to $`(\|w(T)\|^2-1)/2+\int g\langle w,Mw\rangle`$. Combining terms proves (6). In particular coherent errors enter quadratically at zero noise.

### An exact trial polynomial calculation

The accompanying Python 3 verifier evaluates the bounds in this subsection. Its integer lists are part of the specification. The following construction explains how to regenerate and check the certificate independently.

Use the orthogonal, unnormalized basis

```math
 |i,j)=(a_+^\dagger)^i(a_-^\dagger)^j|00\rangle/4^{i+j},\qquad
 (i,j|i,j)=i!j!/16^{i+j}.
```

In either index $n$, the position ladder sum sends $|n)$ to $4|n+1)+(n/4)|n-1)$. Only even $j$ occur in (4). Let $P$ retain those indices with $i+j\le44$. A single multiplication by (4) needs all rows through 47. Matrix elements are taken **before** projection, which the verifier checks by applying the separate ladder words to every interior basis vector. Write $K_{ij}=\max(i+j-14,0)^3/2700$ on $P$. This numerical damping helps keep the trial smooth near the boundary. It is charged in full as a residual.

Begin at the shallow vacuum. Divide each segment into 16 steps of length $1/20$. In one step put $u=20(t-t_0)$ and expand (4) as $`H_0=H_{[0]}+uH_{[1]}+u^2H_{[2]}`$. Build $`w=\sum_{k=0}^{26}w_k u^k`$ starting at the preceding right endpoint. With negative subscripts zero use

```math
 w_{k+1}=\mathrm{floor}_{2^{-68}}\!
 \left(\frac{-iP\sum_{r=0}^2 H_{[r]}w_{k-r}-K w_k}{20(k+1)}\right)
 \quad (0\le k<26).
```

Floor each real and imaginary coefficient separately. The polynomial itself is the trial. For its residual take every coefficient through degree 28 of

```math
 R_k=20(k+1)w_{k+1}+i\sum_{r=0}^2 H_{[r]}w_{k-r} ,
```

using zero outside degrees 0–26 and **all** rows. Thus rounding, finite time order, damping and every omitted physical row are included. No assumption about convergence of the projected evolution is needed.

For clarity, the verifier bounds the integral of a vector-polynomial norm on $[0,1]$ by the square root of the integral of its squared norm. It uses the closed nine-point Newton–Cotes rule with weights
$(989,5888,-928,10496,-4540,10496,-928,5888,989)/28350$
at $r/8$. For either this rule or Simpson's rule, with nodes $u_r$ and weights $b_r$, put

```math
 G_k=\left|1/(k+1)-\sum_r b_r u_r^k\right|.
```

Add $`\sum_{i,j}G_{i+j}\|p_i\|\|q_j\|`$ to the quadrature of $\mathrm{Re}\langle p,q\rangle$ for an upper bound, directly by expansion. Use the nine-point rule for $p=q=Mw$ and for $p=q$ the rows of $R$ above total level 14. The lower residual rows use $`\sum_k\|R_k^{\rm low}\|/(k+1)`$. Use Simpson's rule for $p=w,q=Mw$. All grid values and norm squares use integers with common denominators. Square roots and positive error terms are rounded upwards in units of $10^{-15}$. Multiplying each integral bound by the dimensionless step length and summing gives

```math
 \int\|R\|dt<0.093,\qquad I_{\rm drive}<174.647,\qquad J_{\rm drive}<123.12.
```

The endpoint norm squared is about 0.99931504 and its squared Bell projection about 0.99805491. Choosing the target phase to maximize the real overlap gives endpoint distance below 0.036 by $`1+\|w\|^2-2|\langle B,w\rangle|<0.036^2`$. Those endpoint figures alone would overstate the guarantee.

### From the polynomial to the physical model

The norm of the trial is at most $`1+\int\|R\|<1.093`$ by differentiating its squared norm and using symmetry of (4) on finite Fock sums. The following estimates complete the accounting.

1. Prepend the ideal expanding vacuum path, choosing phases for continuity. The position variance of each normal mode during the rotation is at most $1/2$, by the harmonic solution with initial variances $1/(2\alpha),\alpha/2$. Thus $`\|Y^2w\|\le\sqrt3/2<0.867`$, $`\|Mw\|\le\sqrt2`$, $\langle M\rangle\le1$. The additional residual from (1) costs at most $0.3\cdot0.867\cdot0.056$.
2. For any unit-direction coordinate $X$, $`\|X\|`$ from total levels $\le n$ into the whole space is at most $\sqrt{2(n+1)}$ by the ladder rule and an orthogonal mode rotation. Consequently $`\|Y^4w\|\le96\|Y^2w\|\le96\|Mw\|`$. The drive correction from (1) costs at most $`0.45\delta^2\,96 I_{\rm drive}`$. For $`x_i=y_i+d`$ each of four successive multiplications costs less than 17 on the required levels. The two $b_i$ terms therefore cost at most $2\cdot10^{-10}17^4\cdot56\cdot1.093$.
3. Allow a further 0.004 in integrated vector norm, including the completion in (2). Indeed $|(1-c(x))x^3|\le |x|^{51}/36^{48}$, and each of 51 successive multiplications costs at most $`7+\sqrt{2(44+51)}<21`$. Thus the completion costs at most $`2\eta\,21^3(21/36)^{48}\cdot56\cdot1.093<3\cdot10^{-7}`$. As an example, a two-component dimensionless slope error of Euclidean norm at most $4\cdot10^{-5}$ throughout the drive would fit the remainder. Remove the scalar part and use $4\cdot10^{-5}\sqrt{56 J_{\rm drive}}$ by Cauchy–Schwarz. Errors beyond this budget are not covered.

Altogether $`e<0.15`$, $`I<175`$, $`J<125`$. Since non-vacuum thermal components contribute nonnegatively to target population, the claimed bound is

```math
 F_B\ \ge\ \frac{[1-(0.15+175g_*)^2/2-125g_*]_+^2}{(1+\bar n)^2}. \tag{7}
```

It concerns the shallow state immediately after the pulse. It is a sufficient lower bound. For example its value of 0.483269 at one phonon/s and $\bar n=0.02$ does not exclude successful preparation. An independently bounded trace distance error in the initial state may be subtracted from (7) by contractivity.

## 3. Heating scales and a pulse-independent exclusion

[Dania et al., Fig. 4 and dark ring-up measurement](https://arxiv.org/abs/2304.02408) report $(3.1\pm0.8)\cdot10^4$ phonons/s in the dark in a Paul trap, with a gas contribution estimated at $2.1\cdot10^3$ phonons/s. Their operating point and charge differ from the example here. A ring-up measurement around one frequency does not establish broadband Markov noise during a driven protocol. Neither their dark rate nor the illustrative 0.15 phonons/s is an established rate for the apparatus proposed here. In the one-sided white-force convention $S_{FF}=4m\hbar\omega\Gamma$ (integrate a white force over time to get momentum variance $`S_{FF}t_{\rm lab}/2`$), 0.15 corresponds to about $2.34\cdot10^{-50}\ {\rm N^2/Hz}$, or $9.1\cdot10^{-13}\ ({\rm V/m})^2/{\rm Hz}$ if entirely electric for charge $e$. Achieving it simultaneously with large cubic curvature and precise forces is a major open engineering condition.

For a stress test suppose the expansion itself has constant $25\le g\le65$, i.e. $15700$ to $40820$ shallow phonons/s. Even with an exact product vacuum initially, **any** subsequent mixture of unitaries on the pair has $`F_B<0.48`$. This includes deterministic force control and (5). Cooling, resetting or heralding afterward is outside this statement.

First omit $U$ during expansion. The two local outputs are then a product of centered Gaussians. Convolving the independent kicks with the oscillator Green function $(\sin(\sqrt\alpha t)/\sqrt\alpha,\cos(\sqrt\alpha t))$ gives the single-mode covariance

```math
 W=\tfrac12\mathbf 1+g
 \begin{pmatrix}\pi/(2\alpha^{3/2})&1/\alpha\\1/\alpha&\pi/(2\sqrt\alpha)\end{pmatrix}.
```

A rotation and reciprocal rescaling of quadratures diagonalize this to $`\sqrt{\det W}\,\mathbf 1`$ by unitary operations. This isotropic Gaussian is a thermal state with mean $\sqrt{\det W}-1/2$ (equivalently mix vacuum displacements with isotropic Gaussian weights, yielding geometric number probabilities). Since $`\det W\ge1/4+25\pi/(4\sqrt\alpha)>0.97^2`$, the product's largest eigenvalue is at most $(100/147)^2$.

Restore $U$ by variation of constants in trace distance. The change costs at most $`\int\sqrt{\mathrm{Tr}\rho_0 U^2}\,dt`$, with $\rho_0$ the uncoupled noisy path. Indeed half the trace norm of the commutator is bounded by this integrand by Hilbert–Schmidt Cauchy–Schwarz, and the subsequent channel is contractive. The relative variance is at most $1/2+65\pi/(2\alpha^{3/2})$ throughout, using the increasing integrated position noise and the ideal variance bound. By (1) and Gaussian fourth moments the new eigenvalue bound is

```math
 (100/147)^2+0.3\sqrt3\,[1/2+65\pi/(2\alpha^{3/2})]\,0.056 <0.477462 .
```

Unitary mixing cannot increase it, since every unit-vector expectation of each conjugate is bounded by that same number.

## 4. Certification from two local quadratures

A large single-excitation population alone is insufficient. Every product vector has squared overlap with $B$ at most $1/2$, by Cauchy–Schwarz on its local 0,1 components. Convexity and trace-norm continuity extend the bound to all separable states. Moreover

```math
 \mathrm{Re}\rho_{10,01}
 =F_B-(\rho_{10,10}+\rho_{01,01})/2\ \ge F_B-1/2.
```

Thus exceeding $1/2$ certifies the sign of the single-excitation coherence as well as entanglement. It also gives a local-basis partial-transpose check. In the test vector $(|00\rangle-|11\rangle)/\sqrt2$ the expectation of the partial transpose on site 2 equals $`(\rho_{00,00}+\rho_{11,11})/2-\mathrm{Re}\rho_{10,01}\le 1/2-F_B`$. This uses only a finite principal block even if arbitrarily many higher levels are populated. Finally the plus mode has odd-number probability at least $F_B$, so its mean parity is at most $1-2F_B$.

**Compression.** Let $F_{\rm out}$ denote the tight Bell population after compression. Under (1), harmonic compression and (5) with $\Gamma\le1$ we have $`|F_B-F_{\rm out}|<0.016`$ for **every** shallow input. To see this, propagate the ideal Bell projector $P(t)=|b(t)\rangle\langle b(t)|$ along the uncoupled compression. In $d\mathrm{Tr}P(t)\rho(t)/dt$ the harmonic terms cancel. The interaction contributes at most $`\|[U,P]\|\le\|Ub\|`$, by resolving $Ub$ along and perpendicular to $b$. Diffusion contributes at most $`2g(\langle M\rangle_b+\|Mb\|)`$ by expanding the double commutator. The relative mode is an ideal vacuum and the plus mode is a first excited state, each with a position scale at most its initial value. Hence $`\|Y^2 b\|<0.867`$, $\langle M\rangle_b\le2$, $`\|Mb\|\le\sqrt6<2.5`$. Integrate $0.3\cdot0.867+2(2+2.5)/628$ over less than 0.056. Additional imperfections require their own bounds. This step prevents entanglement generated by a nonlocal readout transfer from being attributed without justification to the shallow input.

**Measurements.** On each fresh copy choose one common uniform angle $`\theta\in[0,2\pi)`$ independently of the state. Measure local tight quadratures $`x_i\cos\theta+p_i\sin\theta`$ in tight oscillator units, for example by a calibrated rotation and position readout. Use both records on every trial. Assume identical independent pure loss of transmissivity $\lambda$ before ideal detection, meaning the observed quadrature equals $\sqrt\lambda$ times the input plus $\sqrt{1-\lambda}$ times an independent vacuum quadrature. Match the phases and calibrate the vacuum variance to $1/2$. Form $`x_+=(x_1^{\rm obs}+x_2^{\rm obs})/\sqrt2`$ and $`x_-=(x_1^{\rm obs}-x_2^{\rm obs})/\sqrt2`$. These are the two normal-mode quadratures after equal losses, since the same transformation leaves the two vacuum noises independent. No physical normal-mode beam splitter is needed.

For $k=0,1,2$ put

```math
 f_k(x)=\int_0^\infty e^{-t/2}L_k(t)\cos(\sqrt{2t}\,x)\,dt,\quad
 (L_0,L_1,L_2)=(1,1-t,1-2t+t^2/2).
```

These are number-pattern functions. For related homodyne sampling and optical fidelity witnesses see [Fiurášek and Ježek](https://doi.org/10.1103/PhysRevA.87.062115) and [Aolita et al.](https://doi.org/10.1038/ncomms9498). To verify the formula, common-angle averaging removes off-diagonals in **each marginal**. For number $n$ the cosine mean is $e^{-t/2}L_n(t)$ by normal ordering the displacement and expanding both exponentials, where $`L_n(t)=\sum_{j=0}^n\binom nj(-t)^j/j!`$. The integrals of $`e^{-t}L_n L_k`$ equal $\delta_{nk}$ by $e^{-t}L_n=(d/dt)^n(e^{-t}t^n)/n!$ and integration by parts, differentiating the lower-degree polynomial when $n\ne k$. Absolute integrability of each sampling kernel and bounded cosine justify averaging even with unbounded input energy. Thus $\mathbb E f_k$ is the post-loss marginal number probability.

**A lower estimator with controlled leakage.** Write $q=1-\lambda$ and compute

```math
 Z=\frac{f_1(x_+)}{\lambda}-\frac{2q}{\lambda^2}f_2(x_+)
   +f_0(x_-)-\frac q\lambda f_1(x_-)-1 .                                \tag{8}
```

Loss mixes the input creation operator with a vacuum creation operator in amplitudes $\sqrt\lambda,\sqrt q$, giving binomial thinning by the binomial theorem. For input normal occupations $n,m$ the contributions before subtracting 1 have means

```math
 h_+(n)=n(2-n)q^{n-1},\qquad h_-(m)=(1-m)q^m
```

with $h_+(0)=0$ and $`0<\lambda<1`$. For arbitrary states the score expectation is the diagonal average of their sum minus one. In particular
$`h_+(n)\le\mathbf1_{n=1}`$ and $`h_-(m)\le\mathbf1_{m=0}`$. Adding and subtracting one lower-bounds the indicator of $(1,0)$, so $\mu=\mathbb E Z\le F_{\rm out}$. Independent setting choices between the sites are unnecessary. No product of marginal probabilities is used.

At $\lambda=4/5$, $h_+\ge-3/25$ and $h_-\ge-1/25$. The respective minima are at 3 and 2, since the magnitudes of the negative terms decrease thereafter by taking ratios. The score on the target has mean 1. It follows that

```math
 1-\tfrac{54}{25}(1-F_{\rm out})\ \le\ \mu\ \le\ F_{\rm out}.
```

The lower bound is attained by mixing the target with the normal number state $(3,2)$. For these losses the two combined kernels multiplying $e^{-t/2}$ in (8) are $5/8-5t^2/16$ and $3/4+t/4$. Triangle integration gives $|Z+1|\le 8.75$. This supplies an energy-independent score range.

One way to score digitized records with a deterministic error check uses

```math
 T_k(x)=\int_0^\infty t^k e^{-t/2}\cos(\sqrt{2t}\,x)\,dt
 =2^{k+1}\sum_{j=0}^\infty \frac{(-4x^2)^j(k+j)!}{(2j)!}.
```

Termwise integration is valid by the ratio test on the integrated absolute terms. For rational $x$ one can sum exactly until the first omitted term has absolute value below 0.001 including the prefactor, with successive magnitude ratio $`4x^2(k+j+1)/[(2j+1)(2j+2)]`$ below one and decreasing. For $x=0$ use the constant term. Combine $`5T_0(x_+)/8-5T_2(x_+)/16+3T_0(x_-)/4+T_1(x_-)/4-1`$. The alternating remainder contributes less than 0.002. Also $\sqrt{2t}\le1+t/2$ in the differentiated kernels bounds the two absolute score derivatives by 22.5 and 6, respectively. If both normal records are rounded within $10^{-4}$ quadrature units, their combined rounding error is at most 0.00285. This example covers numerical evaluation and rounding only. Saturation, phase uncertainty and incorrect loss calibration need to be accounted for separately.

**Decision rule.** Assume 150,000 independent copies of the same state with the stated calibration. Allow at most 0.005 absolute systematic shift in the mean score, including integration error, and maintain the bounded range by clipping calculated scores to $[-9.75,7.75]$. Such a calibration bound must be supplied independently. For instance a per-shot absolute integration error below 0.005 suffices with otherwise exact detection. For bounded variables of range length 17.5 the one-sided tail for the sample mean at 0.07 is at most
$`\exp[-2\cdot150000\,(0.07/17.5)^2]<0.01`$.
Indeed the log moment generating function of the centered score has second derivative equal to a tilted variance at most $17.5^2/4$ by the midpoint bound. Integrate twice and optimize the exponential Markov inequality. Therefore a one-sided 99% lower confidence bound on $F_B$ is

```math
 \overline Z-0.070-0.005-0.016 .
```

Pass strictly above $1/2$, equivalently $`\overline Z>0.591`$. Separately, (7) at $\Gamma=0.15,\bar n=0.02$ implies $\mu\ge0.686051$ including transfer. Even subtracting 0.005 and the downward 0.07 sampling margin leaves a passing score. This proves the prospective power statement. A 50:50 incoherent mixture of $|10\rangle,|01\rangle$ has score expectation zero, as does the same mixture expressed in normal modes. Neither observing a position fringe nor accepting only one-count events implements this test.

## 5. Exact swap benchmark and its phase obstruction

This section isolates the proposed swap entry point. It assumes an already prepared $|10\rangle$, a purely harmonic local potential and the quadratic transverse interaction. The additional phase gate below is assumed perfect and separate. None of these substitutions is made in (7).

With equal local frequencies and no drive the plus mode is free. Its marginal starts as an equal mixture of vacuum and one phonon. Its one-phonon probability bounds $F_B$ from above, irrespective of relative dynamics. Even adding arbitrary prescribed linear forces and classical momentum kicks cannot raise this upper bound above $1/2$ while the plus mode only rotates and displaces. For a displacement of squared complex amplitude $r$ the one-phonon probability is $`e^{-r}[r+(1-r)^2]/2`$. Its derivative has zeros at 1 and 2, and its value at 2 is below its value at 0. Averaging over forces preserves the bound. This also works for the full central interaction acting only on $Y$.

For a concrete corrected swap choose relative frequency $\ell\omega=(4/3)\omega$ by adjusting the attraction ($g_\omega=-7/9$ in the source convention). Wait $T_s=3\pi/(2\omega)$ in laboratory time. The relative oscillator makes a full turn, acting as a scalar on its whole Hilbert space even though its natural width differs from the bare width. The plus one-phonon component gains phase $i$ relative to vacuum. Thus the output from $|10\rangle$ is

```math
 [(1+i)|10\rangle+(i-1)|01\rangle]/2
```

up to global phase. Apply $\exp(-i\pi n_2/2)$ to obtain $B$. No weak-coupling approximation is involved.

Under (5) with constant independent equal rates during the wait put $`s_h=\Gamma T_s`$. Pull each random displacement back through the ideal oscillator map to the initial frame. The plus and minus displacement covariances in bare $(x,p)$ units are

```math
 G_+=s_h\begin{pmatrix}1&-c_0\\-c_0&1\end{pmatrix},\qquad
 G_-=s_h\mathrm{diag}(\ell^{-2},1),\qquad c_0=2/(3\pi).
```

Integrate $2g$ times the outer product of $(-\sin(\nu t)/\nu,\cos(\nu t))$ for $\nu=1,\ell$ from 0 to $3\pi/2$. The cross integral for the plus oscillator survives the three-quarter turn.

For the initial localized one-phonon state and a realized local quadrature displacement vector $`\xi=(\xi_1,\xi_2)`$, the squared survival amplitude is $`e^{-\|\xi\|^2/2}(1-\|\xi_1\|^2/2)^2`$ by the same number-state characteristic function used above. The exponential factor reweights the two independent normal Gaussians to covariances $`C_\pm=I_2-(I_2+G_\pm)^{-1}`$ and multiplies the normalization by $`[\det(I_2+G_+)\det(I_2+G_-)]^{-1/2}`$. The reweighted particle-1 covariance is $`A_1=(C_++C_-)/2`$. Diagonalizing this two-dimensional covariance and using the Gaussian fourth moment gives the exact answer

```math
 F_{\rm swap}(s_h)=
 \frac{1-\mathrm{tr} A_1+
       [(\mathrm{tr} A_1)^2+2\mathrm{tr}(A_1^2)]/4}
      {\sqrt{\det(I_2+G_+)\det(I_2+G_-)}}.                              \tag{9}
```

This decreases strictly from 1 to 0. Indeed the centered displacement-averaging channels $\mathcal G_s$ in the initial frame form a self-adjoint semigroup on Hilbert–Schmidt operators by Gaussian convolution and reflection symmetry. They contract the Hilbert–Schmidt norm by convexity. The survival probability of the input projector $P$ is $`\|\mathcal G_{s_h/2}(P)\|_2^2`$, hence nonincreasing. Formula (9) is analytic and nonconstant, excluding any constant interval. The exact $1/2$ crossing satisfies

```math
 0.22808259<s_h<0.22808260 ,
```

about 30.396 shallow phonons/s at the chosen frequency. The bracket uses rational interval arithmetic on the square of (9) and the alternating arctangent series in $\pi=16\arctan(1/5)-4\arctan(1/239)$ (by the tangent addition law). At rates 1, 30, 31, 2100 and 31000 the fidelities are respectively about 0.973763, 0.503842, 0.494216, 0.004110 and 0.00002469. This threshold omits the cost of preparing the input phonon and of the phase correction. It should not be used for the complete waveform.

## Reproduction and remaining work

Run the following in the deliverable directory with Python 3. The implementation is serial and uses only the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_all.py
```

The supplied stdout records an actual run. The code refuses optimized mode, checks the ladder algebra by an independent word expansion, computes the drive residual on every step and verifies the margins. It deliberately attempts and rejects certification of the zero-score population mixture and the strict threshold. Numerical entries marked as bounds are rounded outward. The waveform search need not be repeated. The finite calculations check the inequalities used in the proof, including examples of thinning up through 19 phonons. The all-level statements use the analytic arguments above.

Experimental work still includes simultaneous cooling at the stated charge configuration, maintaining equilibrium and isolation of the selected modes, measuring broadband and correlated noise, realizing the signed forces and higher-order potential tolerances, and supplying a calibrated optical transfer, quadrature data and independent systematic-error budget. None follows from the dimensionless example. The witness can be applied independently of the preparation model if its readout and compression assumptions are verified.

## Appendix — waveform integers for (3)

The two lists are ordered by increasing spline index starting at zero.

```python
S = (
    0, 0, -2792976, 2625142, 3456415, 772338, -394446, -285589,
    185366, -1167060, -422262, -208323, -480067, -1797835, 95947, -540365,
    1146323, -2117737, 383124, -867162, -196149, -1342145, -1596867, 265529,
    -189791, 342077, -1306615, 202786, -580259, -462500, -1690020, 75152,
    -129226, 631361, -1703299, 984959, -1181559, 353460, -2348805, -6184,
    -613841, 521855, -888922, -99035, 757054, -1868697, 1500758, 2160266,
    2504493, -1572787, -732728, 529012, -2017401, -772486, 863175, 3137126,
    2202865, -1961440, 402599, -2453323, -1142378, -844076, -1837141, -983,
    4144365, 3549811, 24734, -2435042, 1010393, -2774092, 0, 0,
)
V = (
    -815440, -1384493, -1582612, -1278517, -581449, 25884, 42524, -419934,
    -1064446, -1542315, -1476608, -1035082, -856287, -805226, -668244, -492730,
    -432992, -490519, -697825, -1095621, -1274177, -1212861, -1031141, -775037,
    -698433, -908011, -1168200, -1178805, -1175965, -1321451, -1256086, -1031578,
    -832100, -899427, -968772, -1126267, -1386879, -1492369, -1425021, -1260420,
    -1111150, -989310, -1019312, -1309301, -1220135, -1026931, -773254, -471363,
    -506137, -845169, -1214517, -1406631, -1349469, -1014663, -471328, -190008,
    -484236, -992208, -1512259, -1830401, -1716909, -1371571, -866932, -360068,
    -225331, -731400, -1340925, -1679950, -1636488, -1246414, -738498, -651032,
)
```
